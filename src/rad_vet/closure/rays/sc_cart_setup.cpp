//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_cart_setup.cpp
//! \brief Cartesian short characteristics: keys, direction sets, buffers of several
//! MeshBlocks.
//!
//!  called from: rad_vet.cpp, rad_vet_closure_faces.cpp,
//!    rad_vet_params_implicit.cpp, rad_vet_closure.cpp, rad_vet_restart.cpp,
//!    rays/sc_cs_sweep.cpp, rays/sc_sph_sweep.cpp
//!  calls into: rad_vet_geometry.cpp, rad_vet_params_closure.cpp, rays/sc_directions.cpp

#include <math.h>

#include <algorithm>
#include <iterator>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <type_traits>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "rad_vet/closure/rays/sc_trk_box.hpp"
#include "parameter_input.hpp"
#include "mesh/mesh.hpp"
#include "bvals/bvals.hpp"
#include "coordinates/cell_locations.hpp"
#include "coordinates/grid_stretch.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/closure/rays/sc_cart_sum.hpp"
#include "rad_vet/closure/rays/sc_booklite.hpp"
#include "rad_vet/closure/rays/sc_foot.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

namespace radvet {

extern Real g_vgd_tab_alpha;   // rays/sc_tables.cpp

static inline void VetFatal(const std::string &msg) {
  std::cout << "### FATAL ERROR in rad_vet/closure/rays/sc_cart_setup.cpp" << std::endl
            << msg << std::endl;
  std::exit(EXIT_FAILURE);
}

namespace {

// writer of the slab's face sums of shell i (one pass): the sums of the ray's own cell
// (f2) to (k, j, i), those of its upwind cell (fn) to (k, j, iu); slots as the
// Cartesian sweep's: F2, F1, FX, F3
struct ScSlabFaceW {
  DvceArray5D<Real> cs;
  int m, k, j, i, iu;
  int ix = -1;   // (a fine side above a 1:2 x1 interface: its exits to FX of cell ix)
  KOKKOS_INLINE_FUNCTION
  void operator()(const int kind, const int, const int n, const Real v) const {
    if (ix >= 0 && n >= 4 && n < 8) {cs(m,CLN_FX+n-4,k,j,ix) += v; return;}
    const int c = (n < 4) ? CLN_F2 + n : ((n < 8) ? CLN_F1 + n - 4
                : ((n < 12) ? CLN_FX + n - 8 : CLN_F3 + n - 12));
    if (c < CLN_FH) {cs(m,c,k,j,(kind == VSS_FN) ? iu : i) += v;}   // (no CLN_F1 here)
  }
};

}  // namespace

namespace {

// Gauss-Legendre nodes and weights on [0,1] (weights sum to 1)
void GaussLegendre01(const int n, std::vector<double> &x, std::vector<double> &w) {
  x.resize(n);
  w.resize(n);
  for (int i = 0; i < n; ++i) {
    double z = std::cos(M_PI*(i + 0.75)/(n + 0.5));
    double pp = 1.0;
    for (int it = 0; it < 200; ++it) {
      double p1 = 1.0, p2 = 0.0;
      for (int jj = 1; jj <= n; ++jj) {
        double p3 = p2;
        p2 = p1;
        p1 = ((2.0*jj - 1.0)*z*p2 - (jj - 1.0)*p3)/jj;
      }
      pp = n*(z*p1 - p2)/(z*z - 1.0);
      double z1 = z;
      z = z1 - p1/pp;
      if (std::fabs(z - z1) < 1.0e-15) break;
    }
    x[i] = 0.5*(1.0 + z);
    w[i] = 1.0/((1.0 - z*z)*pp*pp);
  }
}

}  // namespace

//----------------------------------------------------------------------------------------
//! \fn Real RadiationVet::VetBathLo
//! \brief isotropic intensity entering the sweep at the inner x1 face when VetBcEmit:
//! Marshak bath, 4 F/c of a flux face, 0 at outflow; -1 = diffusion

Real RadiationVet::VetBathLo() const {
  if (!VetBcEmit()) {return -1.0;}
  if (ibc_x1min == VET_IBC_OUTFLOW) return 0.0;
  return (ibc_x1min == VET_IBC_FLUX) ? 4.0*iflux_x1min/c_light : iebath_x1min;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScCartInit
//! \brief read the vet_sc keys, build the angle set and the sweep buffers

void RadiationVet::ScCartInit(ParameterInput *pin) {
  Mesh *pm = pmy_pack->pmesh;
  if (!trans_on) {
    VetFatal("<rad_vet>/closure = sc needs transport = implicit on a MULTI-D mesh");
  }
  // several MeshBlocks or ranks: fixed x1-periodic passes by default
  const bool mbpath = (pm->nmb_total != 1 || global_variable::nranks != 1);
  // a non-periodic x2 (x3) boundary is a vacuum face of the formal solution (I = 0
  // entering)
  vet_x2open = (pm->mesh_bcs[BoundaryFace::inner_x2] != BoundaryFlag::periodic ||
                pm->mesh_bcs[BoundaryFace::outer_x2] != BoundaryFlag::periodic);
  vet_x3open = trans_x3 &&
               (pm->mesh_bcs[BoundaryFace::inner_x3] != BoundaryFlag::periodic ||
                pm->mesh_bcs[BoundaryFace::outer_x3] != BoundaryFlag::periodic);
  // the moment solve's transverse faces must be the same vacuum (marshak | outflow)
  auto vac = [](const int b) {return b == VET_IBC_MARSHAK || b == VET_IBC_OUTFLOW;};
  if ((vet_x2open && !(vac(ibc_x2min) && vac(ibc_x2max))) ||
      (vet_x3open && !(vac(ibc_x3min) && vac(ibc_x3max)))) {
    VetFatal("<rad_vet>/closure = sc on a non-periodic x2 (x3) mesh needs "
             "implicit_bc_x2min = implicit_bc_x2max (x3min, x3max) = marshak: the "
             "vacuum face of both the formal solution and the moment solve");
  }
  // (the deck's own slab set, read before GetOrAdd names vet_nmu, vet_nphi)
  bool own = false;
  for (const char *k : {"vet_ring", "vet_sc_set", "vet_nmu", "vet_nphi"}) {
    own = own || pin->DoesParameterExist("rad_vet", k);
  }
  vet_nmu = pin->GetOrAddInteger("rad_vet", "vet_nmu", 4);
  vet_nphi = pin->GetOrAddInteger("rad_vet", "vet_nphi", 8);
  // the x1 ends' entering rays (VetBcInit): an x1 end with implicit_bc = marshak gives
  // its entering rays the bath implicit_ebath
  VetBcInit(pin, false);
  vet_full = true;
  if (vet_nmu < 1 || vet_nphi < 1) {VetFatal("<rad_vet>/vet_nmu, vet_nphi must be >= 1");}
  // vet_x1per: periodic x1 sweep, up to vet_x1_npass passes, each entering from
  // the exit plane of the pass before; only the last pass accumulates
  vet_x1per = false;
  vet_x1npass = 1;
  // on a periodic x1 mesh
  vet_x1per = (pm->mesh_bcs[BoundaryFace::inner_x1] == BoundaryFlag::periodic);
  if (vet_x1per) {
    const bool np_named = pin->DoesParameterExist("rad_vet", "vet_x1_npass");
    vet_x1npass = pin->GetOrAddInteger("rad_vet", "vet_x1_npass", 64);
    if (vet_x1npass < 1) {VetFatal("<rad_vet>/vet_x1_npass must be >= 1");}
    // vet_x1_ptol: adaptive passes.  d_p = max|I_p - I_{p-1}|/max I_p of the exit plane,
    // q = d_p/d_{p-1}; stop when d_p/(1 - q) < vet_x1_ptol (at most vet_x1_npass).
    // 0 = exactly vet_x1_npass passes.  Later builds start from the last exit plane.
    const bool fixed = np_named || mbpath;
    vet_x1ptol = pin->GetOrAddReal("rad_vet", "vet_x1_ptol", fixed ? 0.0 : 1.0e-6);
    if (vet_x1ptol < 0.0) {VetFatal("<rad_vet>/vet_x1_ptol must be >= 0");}
    if (global_variable::my_rank == 0) {
      std::cout << "<rad_vet> vet_sc periodic x1 sweep: "
                << ((vet_x1ptol > 0.0) ? "adaptive, vet_x1_ptol=" : "fixed passes")
                << ((vet_x1ptol > 0.0) ? std::to_string(vet_x1ptol) : std::string())
                << ", vet_x1_npass=" << vet_x1npass
                << ((vet_x1ptol > 0.0) ? " (cap)" : "") << std::endl;
    }
    // the first pass's entry intensity: both directions enter with the face source S
    // (uniform state: I = S, H = 0 exactly)
    vet_x1src = true;
  }
  vet_nray = 2*vet_nmu*vet_nphi;
  // vet_ring = N: the 2-D ring of N in-plane directions theta = (l + 1/2) 2 pi/N from +x1
  // toward +x2 (N a multiple of 4), equal weights.  vet_ring_groups = 2 adds the tilted
  // rings sqrt(1/3) (cos, sin) theta, +-sqrt(2/3) in x3 (weights 1/2 : 1/4 : 1/4), giving
  // f = 1/3 for an isotropic field.
  int vring = 0, vrgrp = 1;
  if (pin->DoesParameterExist("rad_vet", "vet_ring")) {
    vring = pin->GetInteger("rad_vet", "vet_ring");
    vrgrp = pin->GetOrAddInteger("rad_vet", "vet_ring_groups", 1);
    if (vring < 4 || vring % 4 != 0)
      VetFatal("<rad_vet>/vet_ring must be a multiple of 4");
    if (vrgrp != 1 && vrgrp != 2) VetFatal("<rad_vet>/vet_ring_groups must be 1 or 2");
    vet_nray = vring*((vrgrp == 2) ? 3 : 1);
  }

  // vet_sc_set = gd: the vet_gd direction set (product, ls or geodesic) with its pole on
  // x1; vet_gd's z rotation then turns it about x1
  // ray_local = true (read only when named) on the Cartesian slab: the local frame is
  // the global one, so the light never turns and ray_local is today's slab sweep; only
  // its set is ray_local's own: the 126 GLL rings in mu = n . x1 (poles +-x1, the
  // slab's r), as vet_sc_set = gd with the set keys vet_gd_gl_* / vet_gd_geo not read
  // ray_jiang_lean = true there is the same: the 126 directions at fixed local indices in
  // a frame that never turns along a line, so Jiang's angular term is zero (its mu term
  // too: n . x1 is constant on a line) and lean is this slab sweep with that set, bit
  // for bit.  Its keys are read in the one block of every geometry (ReadClosureKeys):
  // here _walk applies (the slab sweep's ScSegFinish, sc_sph_sweep_shell.inc); _limb,
  // _turn (no core) and _wrap (no theta wedge) do not: refused only when named true.
  // The default on a Cartesian mesh too (USER 12-19, as sp and cs): today's slab set
  // misses a glowing body that a near-lateral ray crosses inside one x1 shell (feet up
  // to 14 cells aside), the walk reads it (geo_clump_cart rays' J beside the body 0.51-
  // 0.61 -> 0.93-0.98 of exact); named false: today's rays
  // a deck that names its own slab set (vet_ring, vet_sc_set, vet_nmu, vet_nphi) keeps it:
  // the default lean off there (one line); named true with them: lean's set wins
  {
    if (vgd_jlx && (vgd_jlx_mu & 4096) && own) {
      if (global_variable::my_rank == 0) {
        std::cout << "<rad_vet> ray_jiang_lean (default) off: the deck names its slab set "
                  << "(vet_ring, vet_sc_set, vet_nmu or vet_nphi)" << std::endl;
      }
      vgd_jlx = false;
    } else if (vgd_jlx && (vgd_jlx_mu & 4096)) {
      // (the default kept: named in the run's parameters, so a restart, whose dump names
      // vet_nmu and vet_nphi, takes the same set)
      pin->SetBoolean("rad_vet", "ray_jiang_lean", true);
    }
  }
  const bool llean = vgd_jlx;
  const bool lloc = pin->DoesParameterExist("rad_vet", "ray_local") &&
                    pin->GetBoolean("rad_vet", "ray_local");
  // (_limb and _turn are on by default with lean (spherical geometries): only a named
  // true one is refused here)
  auto nt = [&](const char *k) {
    return pin->DoesParameterExist("rad_vet", k) && pin->GetBoolean("rad_vet", k);
  };
  if (vgd_jlx_mu & 8192) {vgd_jlx_mu &= ~(256 | 8192);}   // (_wrap's default: no wedge)
  if (llean && ((vgd_jlx_mu & 256) || nt("ray_jiang_lean_limb") ||
                nt("ray_jiang_lean_turn"))) {
    VetFatal("<rad_vet>/ray_jiang_lean_limb, _turn, _wrap: not on a Cartesian mesh (no "
             "core, no theta wedge)");
  }
  // (the slab reads only lean's walk bits, with vgd_locset; vgd_jlx off: no sp lean code)
  vgd_jlx_mu = llean ? (vgd_jlx_mu & (7 << 5)) : 0;
  vgd_jlx = false;
  const bool lset = lloc || llean;
  if (lset) {
    if (vring > 0) VetFatal("<rad_vet>/ray_local replaces vet_ring");
    vsc_gd = true;
    vgd_locset = true;
    vgd_locf = 3;
    vgd_gl_nmu = 0;
    vgd_ls = 0;
    vet_nphi = 1;   // (a rotation about x1: a full turn)
  } else if (pin->DoesParameterExist("rad_vet", "vet_sc_set") &&
      pin->GetString("rad_vet", "vet_sc_set").compare("gd") == 0) {
    if (vring > 0) VetFatal("<rad_vet>/vet_sc_set = gd replaces vet_ring");
    vsc_gd = true;
    vgd_gl_nmu = pin->GetOrAddInteger("rad_vet", "vet_gd_gl_nmu", 0);
    vgd_gl_nphi = pin->GetOrAddInteger("rad_vet", "vet_gd_gl_nphi", vgd_gl_nphi);
    vgd_gl_stag = pin->GetOrAddBoolean("rad_vet", "vet_gd_gl_stagger", vgd_gl_stag);
    vgd_ls = 0;
    // default: geodesic vet_gd_geo = 4 (162 directions; HEALPix's equator ring would lie
    // in the layers)
    const int geo = pin->GetOrAddInteger("rad_vet", "vet_gd_geo",
                                         (vgd_gl_nmu > 0 || vgd_ls != 0) ? 0 : 4);
    if (geo > 0) vgd_ls = -geo;
    // period of the rotation about x1: C_nphi of the product set, else a full turn
    vet_nphi = (vgd_gl_nmu > 0) ? vgd_gl_nphi : 1;
  }
  vet_ring_n = vring;
  vet_ring_g = vrgrp;
  ScCartAngles(0.0);
  if (vsc_gd && vsc_gdmir < 0 && vet_bc_mirror_hi && ibc_x1max == VET_IBC_REFLECT) {
    VetFatal("<rad_vet>/vet_sc_set = gd: a mirrored x1 end needs a set with x1 mirror "
             "pairs (e.g. vet_gd_gl_stagger = false)");
  }
  if (vsc_gd && global_variable::my_rank == 0) {
    auto ah = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), vet_ang);
    Real mn = 1.0;
    for (int r = 0; r < vet_nray; ++r) {mn = std::min(mn, std::fabs(ah(r,0)));}
    std::cout << "<rad_vet> vet_sc_set = gd: " << vet_nray << " rays, min |mu1| " << mn
              << ", x1 mirror pairs " << ((vsc_gdmir > 0) ? "yes" : "no") << std::endl;
  }

  auto &indcs = pm->mb_indcs;
  int nmb = std::max((pmy_pack->nmb_thispack), (pm->nmb_maxperrank));
  int ncells1 = indcs.nx1 + 2*(indcs.ng);
  int ncells2 = (indcs.nx2 > 1)? (indcs.nx2 + 2*(indcs.ng)) : 1;
  int ncells3 = (indcs.nx3 > 1)? (indcs.nx3 + 2*(indcs.ng)) : 1;
  // the slab's raw moments J, K, H for the vet_sc outputs (ClosureFromSc): only where an
  // output reads them (vet_cello; 2 x 28 Reals per cell with dt_retry's copy otherwise)
  if (vet_cello) {
    RV_REALLOC(vet_cell, nmb, VETRAY_NC, ncells3, ncells2, ncells1);
    Kokkos::deep_copy(vet_cell, 0.0);
    vet_cellz = false;
  } else {
    vet_cell = DvceArray5D<Real>();
    vet_cellz = true;
  }
  // the adaptive x1-periodic sweep's exit planes (ScSweepX1, restart files)
  if (vet_x1per && vet_x1ptol > 0.0) {
    RV_REALLOC(vet_x1ent, nmb, vet_nray, ncells3, ncells2);
  }
  if (global_variable::my_rank == 0) {
    std::cout << "<rad_vet> closure = sc: short characteristics, " << vet_nray
              << (vsc_gd ? " rays (vet_sc_set = gd: the vet_gd set, pole on x1"
                         : " rays (double-Gauss nmu=" + std::to_string(vet_nmu) +
                           " x nphi=" + std::to_string(vet_nphi))
              << ")" << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::VetCellMake
//! \brief vet_cell at the slab's shape, zeros (what ScCartInit makes for an output): a
//! restart's mode-4 signal-speed tensor needs it

void RadiationVet::VetCellMake() {
  if (vet_cell.extent(0) > 0) return;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb = std::max((pmy_pack->nmb_thispack), (pmy_pack->pmesh->nmb_maxperrank));
  const int ncells1 = indcs.nx1 + 2*(indcs.ng);
  const int ncells2 = (indcs.nx2 > 1)? (indcs.nx2 + 2*(indcs.ng)) : 1;
  const int ncells3 = (indcs.nx3 > 1)? (indcs.nx3 + 2*(indcs.ng)) : 1;
  RV_REALLOC(vet_cell, nmb, VETRAY_NC, ncells3, ncells2, ncells1);
  Kokkos::deep_copy(vet_cell, 0.0);
  vet_cellz = false;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScCartAngles
//! \brief the vet_sc angle set (mu1, mu2, mu3, weight), up hemisphere first, turned by
//! beta about x1 (beta = 0: the fixed set)

void RadiationVet::ScCartAngles(const Real beta) {
  if (vsc_gd) {
    ScGdAngles(beta);
    return;
  }
  const int vring = vet_ring_n, vrgrp = vet_ring_g;
  // the angle set: (mu1, mu2, mu3, weight), upward hemisphere first
  std::vector<double> xg, wg;
  GaussLegendre01(vet_nmu, xg, wg);
  if (vet_ang.extent_int(0) != vet_nray) {RV_REALLOC(vet_ang, vet_nray, 4);}
  auto ah = Kokkos::create_mirror_view(vet_ang);
  int r = 0;
  for (int h = 0; h < ((vring > 0) ? 0 : 2); ++h) {
    for (int a = 0; a < vet_nmu; ++a) {
      double m1 = (h == 0) ? xg[a] : -xg[a];
      double st = std::sqrt(1.0 - m1*m1);
      for (int l = 0; l < vet_nphi; ++l) {
        double ph = 2.0*M_PI*(l + 0.5)/vet_nphi;
        if (beta != 0.0) {ph += beta;}
        ah(r, 0) = m1;
        ah(r, 1) = st*std::cos(ph);
        ah(r, 2) = st*std::sin(ph);
        ah(r, 3) = 0.5*wg[a]/vet_nphi;
        ++r;
      }
    }
  }
  if (vring > 0) {   // the 2-D ring (up rays first, ray r + nray/2 its
                     // x1 mirror)
    std::vector<std::array<double, 4>> up, dn;
    for (int g = 0; g < ((vrgrp == 2) ? 3 : 1); ++g) {
      const double sz = (g == 0) ? 0.0 : std::sqrt(2.0/3.0)*((g == 1) ? 1.0 : -1.0);
      const double sp = (g == 0) ? 1.0 : std::sqrt(1.0/3.0);
      const double wg0 = (vrgrp == 1) ? 1.0 : ((g == 0) ? 0.5 : 0.25);
      for (int l = 0; l < vring; ++l) {
        double th = 2.0*M_PI*(l + 0.5)/vring;
        if (beta != 0.0) {th += beta;}
        if (std::cos(th) > 0.0) {
          up.push_back({sp*std::cos(th), sp*std::sin(th), sz, wg0/vring});
        } else {
          dn.push_back({sp*std::cos(th), sp*std::sin(th), sz, wg0/vring});
        }
      }
    }
    const int nhu = static_cast<int>(up.size());
    if (beta != 0.0 && static_cast<int>(dn.size()) != nhu) {
      VetFatal("<rad_vet>/vet_ring: the rotated ring lost its up/down balance");
    }
    for (int q = 0; q < nhu; ++q) {
      for (int c = 0; c < 4; ++c) {
        ah(q, c) = up[q][c];
        // fixed ring: down ray = x1 mirror of the up ray; rotated ring: its own down rays
        ah(q + nhu, c) = (beta != 0.0) ? dn[q][c] : ((c == 0) ? -up[q][c] : up[q][c]);
      }
    }
  }
  Kokkos::deep_copy(vet_ang, ah);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScGdAngles
//! \brief vet_sc_set = gd: the vet_gd set with its pole on x1, (mu1, mu2, mu3) =
//! (z, x, y), turned about x1 by beta; up rays first, then ray r + nray/2 the x1 mirror
//! of ray r where the set has them (vsc_gdmir = 1), else the down rays (vsc_gdmir = -1)

void RadiationVet::ScGdAngles(const Real beta) {
  std::vector<double> d;
  ScBuildSet(d);
  const int n = static_cast<int>(d.size()/4);
  if (vgd_locset) {
    // ray_local's set (mu, mu_2, mu_3): its pole to z, so (mu1, mu2, mu3) below are
    // (mu, mu_2, mu_3) at beta = 0; kept in its own order (rings from +x1), no mirror
    // reordering (vsc_gdmir = -1)
    for (int q = 0; q < n; ++q) {
      const double a = d[4*q], b = d[4*q+1], c = d[4*q+2];
      d[4*q] = b;
      d[4*q+1] = c;
      d[4*q+2] = a;
    }
  }
  // pole: the set's z axis, or, when a ray lies in z = 0, the axis p of a 4096-point
  // Fibonacci grid maximising min |n . p| (no ray along the x1 layers)
  double e[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0} }, best = 0.0;
  bool tilt = false;
  for (int q = 0; q < n; ++q) {tilt = tilt || (std::fabs(d[4*q+2]) < 1.0e-9);}
  for (int g = 0; g < 4096 && tilt; ++g) {
    const double z = 1.0 - (g + 0.5)/4096.0, rz = std::sqrt(1.0 - z*z);
    const double ph = g*M_PI*(3.0 - std::sqrt(5.0));
    const double pg[3] = {rz*std::cos(ph), rz*std::sin(ph), z};
    double mn = 1.0;
    for (int q = 0; q < n; ++q) {
      mn = std::min(mn, std::fabs(d[4*q]*pg[0] + d[4*q+1]*pg[1] + d[4*q+2]*pg[2]));
    }
    if (mn <= best + 1.0e-12) continue;
    best = mn;
    const double a = (std::fabs(pg[0]) < 0.9) ? 1.0 : 0.0, b = 1.0 - a;
    const double h = a*pg[0] + b*pg[1], u[3] = {a - h*pg[0], b - h*pg[1], -h*pg[2]};
    const double un = std::sqrt(u[0]*u[0] + u[1]*u[1] + u[2]*u[2]);
    for (int c = 0; c < 3; ++c) {
      e[0][c] = u[c]/un;
      e[2][c] = pg[c];
    }
    for (int c = 0; c < 3; ++c) {
      e[1][c] = e[2][(c+1)%3]*e[0][(c+2)%3] - e[2][(c+2)%3]*e[0][(c+1)%3];
    }
  }
  for (int q = 0; q < n && tilt; ++q) {
    double t[3];
    for (int b = 0; b < 3; ++b) {
      t[b] = e[b][0]*d[4*q] + e[b][1]*d[4*q+1] + e[b][2]*d[4*q+2];
    }
    for (int b = 0; b < 3; ++b) {d[4*q+b] = t[b];}
  }
  const double cb = std::cos(beta), sb = std::sin(beta);
  std::vector<std::array<double, 4>> up, dn;
  for (int q = 0; q < n; ++q) {
    const double *u = &d[4*q];
    const std::array<double, 4> a = {u[2], cb*u[0] - sb*u[1], sb*u[0] + cb*u[1], u[3]};
    if (std::fabs(a[0]) < 1.0e-9) {
      VetFatal("<rad_vet>/vet_sc_set = gd: a ray along the x1 layers");
    }
    ((a[0] > 0.0) ? up : dn).push_back(a);
  }
  const int nh = static_cast<int>(up.size());
  if (2*nh != n) VetFatal("<rad_vet>/vet_sc_set = gd: the set is not half up, half down");
  vsc_gdmir = vgd_locset ? -1 : 1;
  std::vector<std::array<double, 4>> dm;
  for (int q = 0; q < nh && vsc_gdmir > 0; ++q) {
    for (const auto &b : dn) {
      if (std::fabs(b[0] + up[q][0]) + std::fabs(b[1] - up[q][1]) +
          std::fabs(b[2] - up[q][2]) < 1.0e-12) {dm.push_back(b);}
    }
    if (static_cast<int>(dm.size()) != q + 1) vsc_gdmir = -1;
  }
  if (vsc_gdmir > 0) dn = dm;
  vet_nray = n;
  if (vet_ang.extent_int(0) != n) {RV_REALLOC(vet_ang, n, 4);}
  auto ah = Kokkos::create_mirror_view(vet_ang);
  for (int r = 0; r < n; ++r) {
    for (int c = 0; c < 4; ++c) {ah(r, c) = (r < nh) ? up[r][c] : dn[r - nh][c];}
  }
  Kokkos::deep_copy(vet_ang, ah);
}

//----------------------------------------------------------------------------------------
//! \fn Real RadiationVet::VetRotBeta
//! \brief vet_sc set rotation of block blk

Real RadiationVet::VetRotBeta(const int64_t blk) const {
  // a mirrored x1 end needs x1 mirror pairs: a turned ring has none, so it stays fixed
  if (vet_ring_n > 0 && !vet_x1per && vet_bc_mirror_hi && ibc_x1max == VET_IBC_REFLECT) {
    return 0.0;
  }
  const Real q = static_cast<Real>(RotPhase(blk));   // (a rotating set: the EMA's)
  return (vet_ring_n > 0) ? 0.8*(q - 0.5)*2.0*M_PI/vet_ring_n : q*2.0*M_PI/vet_nphi;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::VetRotSet
//! \brief vet_sc set turned by beta

void RadiationVet::VetRotSet(const Real beta) {
  vsc_beta = beta;
  ScCartAngles(beta);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ImplBeamInit
//! \brief boundary-injected collimated beams (Jiang et al. 2012 / Jiang 2021 beam and
//! shadow tests).  implicit_beam_n = 1 or 2; beam b: implicit_beam<b>_e (E_b),
//! _ang (degrees from +x1 toward +x2, |ang| < 90), _y0 / _y1 (x2 patch of the x1min
//! face).  Carried by the up ray nearest the beam direction (2-D: plus its mu3 mirror),
//! entering intensity frac E_b/(n w_r) added to the face's own; the moment solve takes
//! F_in = c frac E_b mu1 as an imposed flux there.  Needs vet_sc, implicit_bc_x1min =
//! marshak, no periodic x1 sweep.

void RadiationVet::ImplBeamInit(ParameterInput *pin) {
  ibm_n = 0;
  if (!pin->DoesParameterExist("rad_vet", "implicit_beam_n")) return;
  ibm_n = pin->GetInteger("rad_vet", "implicit_beam_n");
  if (ibm_n <= 0) {ibm_n = 0; return;}
  if (ibm_n > 2) VetFatal("<rad_vet>/implicit_beam_n must be 0, 1 or 2");
  if (!vet_sc) VetFatal("<rad_vet>/implicit_beam_n needs closure = sc");
  if (ibc_x1min != VET_IBC_MARSHAK)
    VetFatal("<rad_vet>/implicit_beam_n needs implicit_bc_x1min = marshak");
  if (vet_x1per) VetFatal("<rad_vet>/implicit_beam_n is not for a periodic x1 sweep");
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = trans_x3 ? indcs.nx3 : 1;
  const int nmb = pmy_pack->nmb_thispack;
  auto ah = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), vet_ang);
  int nray = vet_nray;
  if (vgd_trk) {   // (the lines' directions upwards, mu then azimuth: trk::Build)
    TrkBoxSet();
    std::vector<double> mu, wm;
    trk::Gauss01(trk_set[0], mu, wm);
    nray = trk_set[0]*trk_set[1];
    ah = HostArray2D<Real>("trk_ang", nray, 4);
    for (int r = 0; r < nray; ++r) {
      const double z = mu[r/trk_set[1]], s = std::sqrt((1.0 - z)*(1.0 + z));
      const double v = trk::Azimuth(!trans_x3, r % trk_set[1], trk_set[1]);
      ah(r,0) = z; ah(r,1) = s*std::cos(v); ah(r,2) = s*std::sin(v);
      ah(r,3) = 0.5*wm[r/trk_set[1]]/trk_set[1];
    }
  }
  ibm_nr = 0;
  RV_REALLOC(ibm_i, nmb, 4, nx3, nx2);
  RV_REALLOC(ibm_f, nmb, nx3, nx2);
  RV_REALLOC(ibm_s, nmb, 3, nx3, nx2);
  auto hi = Kokkos::create_mirror_view(ibm_i);
  auto hf = Kokkos::create_mirror_view(ibm_f);
  auto hs = Kokkos::create_mirror_view(ibm_s);
  Kokkos::deep_copy(hi, 0.0);
  Kokkos::deep_copy(hf, 0.0);
  Kokkos::deep_copy(hs, 0.0);
  auto &msz = pmy_pack->pmb->mb_size;
  for (int b = 0; b < ibm_n; ++b) {
    const std::string p = "implicit_beam" + std::to_string(b) + "_";
    const Real eb = pin->GetReal("rad_vet", p + "e");
    const Real ang = pin->GetReal("rad_vet", p + "ang")*M_PI/180.0;
    const Real y0 = pin->GetReal("rad_vet", p + "y0");
    const Real y1 = pin->GetReal("rad_vet", p + "y1");
    int rb = -1;
    Real best = 1.0e30;
    for (int r = 0; r < nray; ++r) {
      if (!(ah(r,0) > 0.0)) continue;
      // ray nearest the in-plane beam direction (cos ang, sin ang, 0)
      const Real d = -(ah(r,0)*std::cos(ang) + ah(r,1)*std::sin(ang))
                     + 1.0e-9*std::fabs(ah(r,2));
      if (d < best - 1.0e-12) {best = d; rb = r;}
    }
    int rs[2] = {rb, -1};
    int nr = 1;
    if (!trans_x3) {
      for (int r = 0; r < nray; ++r) {
        if (r != rb && std::fabs(ah(r,0) - ah(rb,0)) < 1.0e-12 &&
            std::fabs(ah(r,1) - ah(rb,1)) < 1.0e-12 &&
            std::fabs(ah(r,2) + ah(rb,2)) < 1.0e-12) {
          rs[1] = r;
          nr = 2;
          break;
        }
      }
    }
    for (int q = 0; q < nr; ++q) {
      const int qq = ibm_nr++;
      ibm_ray[qq] = rs[q];
      const Real wr = ah(rs[q],3);
      if (vgd_trk) {ibm_t.push_back({static_cast<Real>(rs[q]), eb/(nr*wr), y0, y1});}
      for (int m = 0; m < nmb; ++m) {
        // beams enter through the x1min face of the mesh
        auto bf = pmy_pack->pmb->mb_bcs.h_view(m,BoundaryFace::inner_x1);
        if (bf == BoundaryFlag::block) continue;
        // (no layers: the cell's global row on the mesh's width, any split bitwise)
        Mesh *pm = pmy_pack->pmesh;
        const bool one = !pm->layered;
        const int j0 = one ? pm->lloc_eachmb[pmy_pack->gids + m].lx2*nx2 : 0;
        const Real x2a = one ? pm->mesh_size.x2min : msz.h_view(m).x2min;
        const Real dx2 = one ? MeshBlock0Dx(1) : msz.h_view(m).dx2;
        for (int k = 0; k < nx3; ++k) {
          for (int j = 0; j < nx2; ++j) {
            const Real ya = x2a + (j0 + j)*dx2, yb = ya + dx2;
            const Real fr = std::fmax(std::fmin(yb, y1) - std::fmax(ya, y0), 0.0)/dx2;
            if (!(fr > 0.0)) continue;
            hi(m,qq,k,j) += fr*eb/(nr*wr);
            hf(m,k,j) += c_light*wr*ah(rs[q],0)*fr*eb/(nr*wr);
            for (int a = 0; a < 3; ++a) {
              hs(m,a,k,j) += c_light*wr*ah(rs[q],a)*ah(rs[q],0)*fr*eb/(nr*wr);
            }
          }
        }
      }
    }
    if (global_variable::my_rank == 0) {
      std::cout << "  implicit_beam" << b << ": E_b=" << eb << " requested ang="
                << ang*180.0/M_PI << " deg -> ray " << rb << " (mu1 mu2 mu3) = ("
                << ah(rb,0) << " " << ah(rb,1) << " " << ah(rb,2) << "), in-plane ang="
                << std::atan2(ah(rb,1), ah(rb,0))*180.0/M_PI << " deg, " << nr
                << " ray(s), x2 patch [" << y0 << ", " << y1 << "]" << std::endl;
    }
  }
  Kokkos::deep_copy(ibm_i, hi);
  Kokkos::deep_copy(ibm_f, hf);
  Kokkos::deep_copy(ibm_s, hs);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScSlabSelect
//! \brief the Cartesian sc rays at the first build: the curved shell sweep as a slab
//! (x1 plays r, rays/sc_sph_sweep.cpp); what it does not cover stops the run

void RadiationVet::ScSlabSelect() {
  Mesh *pm = pmy_pack->pmesh;
  int nb1 = 1;
  for (int g = 0; g < pm->nmb_total; ++g) {
    nb1 = std::max(nb1, pm->lloc_eachmb[g].lx1 + 1);
  }
  std::string lack;
  auto need = [&](const bool ok, const char *what) {
    if (!ok) {lack += what;}
  };
  need(vet_x1per == (ibc_x1min == VET_IBC_PERIODIC),
       " a periodic x1 mesh needs the periodic x1 sweep;");
  need(pm->multi_d && pm->mb_indcs.nx1 >= 3, " a multi-D mesh, MeshBlock nx1 >= 3;");
  if (!lack.empty()) {
    VetFatal("<rad_vet>/closure = sc on a Cartesian mesh (the slab sweep) does not "
             "cover:" + lack);
  }
  vgd_slab = 1;
  // the foot's PLM remap reads one cell beyond the 2x2 stencil (sc_foot.hpp)
  vgd_xr = 1;
  // the halo (compact masks, exact lists, IPC, band ring) with sp's defaults, on the
  // slab's read boxes (ScCand) and branch (ScHaloKeepTP)
  vgd_hcomp = 2;
#if defined(KOKKOS_ENABLE_CUDA) || defined(KOKKOS_ENABLE_HIP)
  vgd_ipc_on = true;
#endif
  // passes (x1 periodic, a mirrored top) read the exit shells' band of the pass before,
  // which the band ring would have handed back: no ring there
  if (vet_x1per || (vet_bc_mirror_hi && ibc_x1max == VET_IBC_REFLECT)) {
    vgd_ring_par = false;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScSlabGeom
//! \brief the slab's x1 centres and faces (in the role of r, r_f) and the cell volumes
//! and face areas, with ghosts (ScInit)

void RadiationVet::ScSlabGeom() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, is = indcs.is;
  const int c1 = indcs.nx1 + 2*indcs.ng;
  const int c2 = (indcs.nx2 > 1) ? (indcs.nx2 + 2*indcs.ng) : 1;
  const int c3 = (indcs.nx3 > 1) ? (indcs.nx3 + 2*indcs.ng) : 1;
  RV_REALLOC(vgd_sx1v, nmb, c1);
  RV_REALLOC(vgd_sx1f, nmb, c1 + 1);
  RV_REALLOC(vgd_svol, nmb, c3, c2, c1);
  for (int d = 0; d < 3; ++d) {Kokkos::realloc(vgd_sar[d], nmb, c3 + 1, c2 + 1, c1 + 1);}
  auto v_ = vgd_sx1v, f_ = vgd_sx1f;
  auto vl_ = vgd_svol;
  auto a0 = vgd_sar[0], a1 = vgd_sar[1], a2 = vgd_sar[2];
  RV_REALLOC(vgd_x1hw, 2);
  auto hw_ = vgd_x1hw;
  auto &mbs = pmy_pack->pmb->mb_size;
  // x1 by the cell's index in the mesh: the same bits for any split along x1; a
  // stretched x1 (Mesh::cart_str1): the Coordinates' x1 faces, centres and widths (also
  // by the global index)
  Mesh *pm = pmy_pack->pmesh;
  const bool str1 = pm->cart_str1;
  auto px1v = pmy_pack->pcoord->x1v, px1f = pmy_pack->pcoord->xx1f;
  const Real ma = pm->mesh_size.x1min, mb = pm->mesh_size.x1max;
  const int mn = pm->mesh_indcs.nx1;
  // (the widths too, no layers: a MeshBlock's own differ by round-off between splits)
  const bool mw = !pm->layered;
  const Real w1 = MeshBlock0Dx(0), w2 = MeshBlock0Dx(1), w3 = MeshBlock0Dx(2);
  par_for("vet_vgd_slab_geom", DevExeSpace(), 0, nmb - 1, 0, c3, 0, c2, 0, c1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const int ic = (i < c1) ? i : c1 - 1;
    const Real d1 = str1 ? px1f(m,ic+1) - px1f(m,ic) : (mw ? w1 : mbs.d_view(m).dx1);
    const Real d2 = mw ? w2 : mbs.d_view(m).dx2, d3 = mw ? w3 : mbs.d_view(m).dx3;
    if (k == 0 && j == 0) {
      const int g = static_cast<int>(Kokkos::round((mbs.d_view(m).x1min - ma)
                                                   /mbs.d_view(m).dx1)) + i - is;
      f_(m,i) = str1 ? px1f(m,i) : LeftEdgeX(g, mn, ma, mb);
      if (i < c1) {v_(m,i) = str1 ? px1v(m,i) : CellCenterX(g, mn, ma, mb);}
      if (m == 0 && i == 0) {
        hw_(0) = CellCenterX(0, mn, ma, mb) - LeftEdgeX(0, mn, ma, mb);
        hw_(1) = LeftEdgeX(mn, mn, ma, mb) - CellCenterX(mn - 1, mn, ma, mb);
      }
    }
    if (k < c3 && j < c2 && i < c1) {vl_(m,k,j,i) = d1*d2*d3;}
    a0(m,k,j,i) = d2*d3;
    a1(m,k,j,i) = d1*d3;
    a2(m,k,j,i) = d1*d2;
  });
  if (str1) {   // the end cells' centre to face distances, as CoordCartesianStretch's
    Real x[4] = {LeftEdgeX(0, mn, ma, mb), LeftEdgeX(1, mn, ma, mb),
                 LeftEdgeX(mn - 1, mn, ma, mb), LeftEdgeX(mn, mn, ma, mb)};
    for (Real &y : x) {
      ApplyRStretch(pm->use_grid_stretch_r, pm->fStretchR, pm->use_grid_stretch_r_poly,
                    pm->fStretchRPoly, ma, mb, y);
    }
    auto h = Kokkos::create_mirror_view(vgd_x1hw);
    h(0) = 0.5*(x[0] + x[1]) - x[0];
    h(1) = x[3] - 0.5*(x[2] + x[3]);
    Kokkos::deep_copy(vgd_x1hw, h);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScSlabArgs
//! \brief the slab's geometry in the arguments of ClosureFromSc and RayFaceSums

void RadiationVet::ScSlabArgs(SolveArgs &x) const {
  if (vgd_slab != 1) {return;}
  x.vol = vgd_svol;
  for (int d = 0; d < 3; ++d) {x.area[d] = vgd_sar[d];}
  x.x1v = vgd_sx1v;
  x.x1f = vgd_sx1f;
}

//----------------------------------------------------------------------------------------
//! \fn Real RadiationVet::ScSlabKey
//! \brief the slab's set of rotation block blk: key = its turn beta about x1 (VetRotBeta)
//! in [0, 2 pi), the set kept for ScRotate (ScSlabSetOf); vet_ang is then the key's set

Real RadiationVet::ScSlabKey(const int64_t blk) {
  const Real beta = (vsc_rot && ScRotOn()) ? VetRotBeta(blk) : 0.0;
  const Real tp = 2.0*M_PI, key = beta - tp*std::floor(beta/tp);
  ScSlabSetOf(key);
  if (vsc_beta != key) VetRotSet(key);
  return key;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScSlabSetOf
//! \brief the slab's set turned by key about x1 into vgd_slabset, made from the key
//! alone (a restart remakes I^n's set, HrTdRemapTable, bitwise); vet_ang is kept. Sets
//! that no table or I^n holds are dropped

void RadiationVet::ScSlabSetOf(const Real key) {
  if (vgd_slabset.count(key) > 0) return;
  if (vgd_slabset.size() > 32) {
    for (auto it = vgd_slabset.begin(); it != vgd_slabset.end();) {
      const Real k = it->first;
      const bool held = k == vgd_alpha || k == g_vgd_tab_alpha || k == vgd_tda;
      it = held ? std::next(it) : vgd_slabset.erase(it);
    }
  }
  const Real b0 = vsc_beta;
  VetRotSet(key);
  auto ah = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vet_ang);
  std::vector<double> d(4*vet_nray);
  for (int q = 0; q < 4*vet_nray; ++q) {d[q] = ah(q/4, q%4);}
  vgd_slabset[key] = d;
  if (b0 != key) VetRotSet(b0);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScSweepX1
//! \brief the slab's sweep of one set; x1 periodic: up to vet_x1_npass passes, the first
//! from vet_x1_periodic_inflow (source: the face S; boundary: the ends' intensities) or,
//! adaptive after the first build, from the last build's exit planes (vet_x1ent, kept in
//! restart files), each later one from the periodic image of the pass before; adaptive
//! (vet_x1_ptol): stop when d_p/(1 - d_p/d_{p-1}) < vet_x1_ptol, d_p the largest change
//! of the exit planes over their largest value

void RadiationVet::ScSweepX1() {
  // a mirrored top (vet_bc_reflect = mirror) enters from the pass before (ScTopMirror):
  // exact in 2 passes
  const bool tmir = (vgd_slab == 1) && !vet_x1per && vet_bc_mirror_hi &&
                    ibc_x1max == VET_IBC_REFLECT;
  if (vgd_slab != 1 || vgd_trk || !(vet_x1per || tmir)) {   // (ray_trk: TrkPass's mirrors)
    ScSweep();
    return;
  }
  if (tmir) {
    for (int p = 0; p < 2; ++p) {ScSweep();}
    return;
  }
  const bool adapt = vet_x1ptol > 0.0 && vet_x1ent.extent_int(1) == vgd_n;
  // (a rotated set starts from the plane the set before left: only the start)
  const bool warm = adapt && vet_x1_warm;
  if (warm) {ScX1Load();}
  Real dprev = -1.0;
  int np = 0;
  bool conv = false;
  for (int p = 0; p < vet_x1npass && !conv; ++p) {
    vgd_x1p = (p > 0 || warm) ? 2 : 1;
    // several MeshBlocks along x1: the other end's exit shells to the end levels' x1
    // ghosts (the wrap links of vgd_x1nb), read as the periodic image
    if (vgd_x1p == 2 && vgd_nb1 > 1) {
      ScX1Hand(false);
      ScX1Hand(true);
    }
    ScSweep();
    ++np;
    if (!adapt) {continue;}
    Real amax = 0.0;
    const Real dmax = ScX1Exit(p > 0, amax);
    if (p == 0) {continue;}
    const Real d = (amax > 0.0) ? dmax/amax : 0.0;
    const Real q = (dprev > 0.0) ? fmin(d/dprev, 0.999) : 0.999;
    conv = (d == 0.0) || (d/(1.0 - q) < vet_x1ptol);
    dprev = d;
  }
  vgd_x1p = 0;
  if (adapt) {
    vet_x1_nbuild += 1.0;
    vet_x1_warm = true;
    vet_x1_npsum += static_cast<Real>(np);
    vet_x1_npmax = std::max(vet_x1_npmax, np);
    if (!conv) {
      if (vet_x1_ncap == 0.0 && global_variable::my_rank == 0) {
        std::cout << "<rad_vet> WARNING slab periodic x1 sweep: vet_x1_npass="
                  << vet_x1npass << " reached before vet_x1_ptol=" << vet_x1ptol
                  << " (first time; counted in the final report)" << std::endl;
      }
      vet_x1_ncap += 1.0;
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn Real RadiationVet::ScX1Exit
//! \brief the exit planes of the pass just swept (inward directions at the first shell,
//! outward at the last) into vet_x1ent; returns max |change| (cmp) and amax = max value
//! (all ranks)

Real RadiationVet::ScX1Exit(const bool cmp, Real &amax) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, ks = indcs.ks, js = indcs.js, w = vgd_w;
  const int nk = indcs.nx3, nj = indcs.nx2, n = vgd_n;
  const int ntot = pmy_pack->nmb_thispack*n*nk*nj;
  auto vi_ = vgd_i;
  auto dir_ = vgd_dir;
  auto ent_ = vet_x1ent;
  auto xf_ = vgd_x1f;
  Real dmax = 0.0;
  amax = 0.0;
  Kokkos::parallel_reduce("vet_vgd_x1exit", Kokkos::RangePolicy<>(DevExeSpace(), 0, ntot),
  KOKKOS_LAMBDA(const int t, Real &dl, Real &al) {
    const int j = t % nj, k = (t/nj) % nk, d = (t/(nj*nk)) % n, m = t/(nj*nk*n);
    const Real v = vi_(m,d,k+w,j+w,(dir_(d,0) < 0.0) ? is : ie);
    // (several MeshBlocks along x1: only the mesh's ends are exit planes)
    if (!(xf_(m) & ((dir_(d,0) < 0.0) ? 1 : 2))) {return;}
    if (cmp) {dl = fmax(dl, fabs(v - ent_(m,d,k+ks,j+js)));}
    al = fmax(al, v);
    ent_(m,d,k+ks,j+js) = v;
  }, Kokkos::Max<Real>(dmax), Kokkos::Max<Real>(amax));
#if MPI_PARALLEL_ENABLED
  Real a[2] = {dmax, amax};
  MPI_Allreduce(MPI_IN_PLACE, a, 2, MPI_ATHENA_REAL, MPI_MAX, MPI_COMM_WORLD);
  dmax = a[0];
  amax = a[1];
#endif
  return dmax;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScX1Load
//! \brief the last build's exit planes (vet_x1ent) into the exit shells and their
//! lateral bands: the first pass's periodic image

void RadiationVet::ScX1Load() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, ks = indcs.ks, js = indcs.js, w = vgd_w;
  const int n = vgd_n;
  auto vi_ = vgd_i;
  auto dir_ = vgd_dir;
  auto ent_ = vet_x1ent;
  par_for("vet_vgd_x1load", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0, n - 1, 0,
          indcs.nx3 - 1, 0, indcs.nx2 - 1,
  KOKKOS_LAMBDA(const int m, const int d, const int k, const int j) {
    vi_(m,d,k+w,j+w,(dir_(d,0) < 0.0) ? is : ie) = ent_(m,d,k+ks,j+js);
  });
  for (int p = 0; p < 2; ++p) {
    vgd_hinw = (p == 0);
    ScHalo(vgd_i, n, (p == 0) ? is : ie, (p == 0) ? is : ie, vgd_w, true);
  }
  Kokkos::fence();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScSlabFaceZero
//! \brief before a slab sweep pass with closure_consistency: the face-sum slots zeroed,
//! the rays' scalar buffer sized

void RadiationVet::ScSlabFaceZero() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n = vgd_n;
  if (vgd_rgs.extent_int(0) != 2*nmb || vgd_rgs.extent_int(1) != 7*n) {
    RV_REALLOC(vgd_rgs, 2*nmb, 7*n, indcs.nx3, indcs.nx2);
  }
  auto cs = cln_s;
  // (and the x1 ghosts, which collect the next level's sums, ScSlabFaceX1)
  par_for("vet_vgd_slab_fz", vgd_cur, 0, nmb - 1, indcs.ks, indcs.ke, indcs.js, indcs.je,
          indcs.is - 1, indcs.ie + 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    for (int q = 0; q < 4; ++q) {
      cs(m,CLN_F2+q,k,j,i) = 0.0;
      cs(m,CLN_FX+q,k,j,i) = 0.0;
      cs(m,CLN_F3+q,k,j,i) = 0.0;
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScSlabFaceSum
//! \brief the face sums of slab shell i (pass inw).  (1) One thread per (block, ray,
//! cell): the x2 (x3) scalar, the upwind shell's intensity the ray's constant foot shift
//! sh carries across the low face, the x3 (x2) part halved (S2 and S3 commute), plus
//! the foot's PLM remap flux (sc_foot.hpp), read from the shell iu the sweep read (the
//! periodic image at an x1 end), into vgd_rgs beside the shell kernel's x1 scalars
//! (entry, crossing, exit).  (2) One thread
//! per (cell, component): the sums in ray order (VetScSum's face groups), entry, exit
//! and the outward rays' crossing to the cell, the inward rays' crossing and every
//! foot-shift flux to the upwind cell.  Only the MeshBlocks of x1 level lv (the one
//! being swept)

void RadiationVet::ScSlabFaceSum(const int i, const int l, const int lv, const bool inw) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, ks = indcs.ks, js = indcs.js;
  const int nmb = pmy_pack->nmb_thispack, n = vgd_n, ib = l & 1, n1 = indcs.nx1;
  const int wb = vgd_w, nx2b = indcs.nx2, nx3b = indcs.nx3;
  // the upwind cell of the shell's rays: the next shell, the periodic image, at the x1
  // end of the mesh the cell itself (only zeros: entries), else the x1 ghost (several
  // MeshBlocks along x1: handed to the next level after the pass, ScSlabFaceX1)
  const bool per = vet_x1per, x1m = (vgd_nb1 > 1);
  const int upi = inw ? ((i < ie) ? i + 1 : ((per && !x1m) ? is : -1))
                      : ((i > is) ? i - 1 : ((per && !x1m) ? ie : -1));
  // the rays of the sweep's typ 1 branch (no entry at an x1 end), their upwind shell,
  // chord and foot as the shell kernel's
  const int lcut = vgd_scut, x1p = vgd_x1p;
  auto x1f_ = vgd_x1f;
  auto fi_ = vgd_x1fi;
  auto cx1v = vgd_sx1v;
  auto cx1f = vgd_sx1f;
  auto hw_ = vgd_x1hw;
  auto &mbsize = pmy_pack->pmb->mb_size;
  const ScLG lg_ = vgd_lg;
  auto dir_ = vgd_dir;
  auto rg_ = vgd_rgs;
  auto vi_ = vgd_i;
  auto hl_ = vgd_hloc;
  auto own_ = vgd_own;
  const bool raw_ = vgd_raw;
  auto wl_ = vgd_wall;
  auto mp_ = vgd_map;
  auto cs = cln_s;
  auto cs_ = vgd_cs;
  const bool dop_ = cln_feedback && vray_bf.extent_int(0) > 0;
  const int wkl = ((vgd_jlx || vgd_locset) && ((vgd_jlx_mu >> 5) & 7) != 0) ?
                  ((vgd_jlx_mu >> 5) & 7) : (cln_walk ? 1 : 0);
  const bool blt_ = vgd_blite && wkl >= 2;
  // (1) the rays' x2 / x3 scalars, slots 3 and 4 of vgd_rgs (ray_book_lite: 5, 6 the
  // own shell's x2 / x3)
  par_for("vet_vgd_slab_phi", vgd_cur, 0, nmb - 1, 0, n - 1, indcs.ks, indcs.ke,
          indcs.js, indcs.je,
  KOKKOS_LAMBDA(const int m, const int r, const int kc, const int jc) {
    if ((x1f_(m) >> 3) != lv) {return;}   // (the x1 level being swept)
    const Real m1 = dir_(r,0), m2 = dir_(r,1), m3 = dir_(r,2);
    if ((m1 < 0.0) != inw) {return;}
    const int k = kc - ks + wb, j = jc - js + wb;   // (band index space)
    const int lcb = (x1f_(m) & 1) ? lcut : -1;
    const bool img = (x1p == 2) && (inw ? ((l == n1 - 1) && (x1f_(m) & 2)) : (l == lcb));
    const bool ent = inw ? ((l == n1 - 1) && (x1f_(m) & 2) && !img)
                         : ((l == lcb) && !img);
    const int iu = img ? (inw ? (x1m ? (ie + 1) : is) : (x1m ? (is - 1) : ie))
                       : (inw ? (i + 1) : (i - 1));
    const Real r0 = cx1v(m,i);
    const int sj_ = lg_.Sj(m, wb), sk_ = lg_.Sk(m, wb);
    // the sweep's band read of shell iu (rays/sc_sph_sweep_body.inc rd; the slab has
    // identity wall maps and no pole)
    auto rd = [&](int kk, const int jj, const int dq) -> Real {
      if (wl_(m,kk,jj) >= 8) {return 0.0;}   // beyond a vacuum face
      int dd = dq;
      if (!raw_ && nx3b == 1 && kk != wb) {
        dd = mp_(m,kk,wb,dd);
        kk = wb;
      }
      const int ek = (kk < wb) ? -1 : ((kk >= wb + nx3b) ? 1 : 0);
      const int ej = (jj < wb) ? -1 : ((jj >= wb + nx2b) ? 1 : 0);
      if (ek == 0 && ej == 0) {return vi_(m,dd,kk,jj,iu);}
      const int oo = 3*(ek + 1) + (ej + 1);
      const int sl = 8*m + ((oo < 4) ? oo : (oo - 1));
      const int ow = raw_ ? own_(m,kk,jj,0) : 0;
      const int nl = raw_ ? ((ow < 0) ? m : ow) : hl_(sl);
      if (nl < 0) {return vi_(m,dd,kk,jj,iu);}
      const int jn = raw_ ? ((ow < 0) ? jj : own_(m,kk,jj,2)) : (jj - ej*nx2b);
      const int kn = raw_ ? ((ow < 0) ? kk : own_(m,kk,jj,1)) : (kk - ek*nx3b);
      const int de = (wl_(m,kk,jj) != 0) ? mp_(m,kk,jj,dd) : dd;
      return vi_(nl,de,kn,jn,iu);
    };
    Real g12[2] = {0.0, 0.0}, gq5[2] = {0.0, 0.0};
    if (!ent) {
      const Real wd = dir_(r,3), amr = fabs(m1);
      const Real ds = img ? (fabs(cx1f(m,inw ? (ie + 1) : is) - r0)/amr +
                             hw_(inw ? 0 : 1)/amr)
                          : fabs(cx1v(m,iu) - r0)/amr;
      const Real fjg = (j + sj_) - ds*m2/lg_.Dx2(mbsize, m);
      const Real fkg = (k + sk_) - ((nx3b > 1) ? ds*m3/lg_.Dx3(mbsize, m) : 0.0);
      const Real fj = fjg - sj_, fk = fkg - sk_, dxl = ds*amr;
      const bool thr = (nx3b > 1);
      const Real sh2 = fj - j, sh3 = thr ? (fk - k) : 0.0;
      const int o2 = static_cast<int>(floor(sh2));
      const int o3 = static_cast<int>(floor(sh3));
      const Real a2 = sh2 - o2, a3 = sh3 - o3;
      auto ipq = [&](const int dk, const int dj) {return rd(k + dk, j + dj, r);};
      auto g2f = [&](const int q) {
        return thr ? 0.5*(ipq(0,q) + (1.0 - a3)*ipq(o3,q) + a3*ipq(o3+1,q))
                   : ipq(0,q);
      };
      auto g3f = [&](const int q) {
        return 0.5*(ipq(q,0) + (1.0 - a2)*ipq(q,o2) + a2*ipq(q,o2+1));
      };
      // the foot's PLM remap: its own flux across the low face (sc_foot.hpp), on the
      // cells the shell kernel's foot read
      // (the sweep's window, rad_vet/closure/rays/sc_sph_sweep_shell.inc jlo .. khi; its
      // foot base j0 = j + o2, k0 = k + o3: the same decision, ScPlmIn)
      Real flp[2] = {0.0, 0.0};
      if (ScPlmIn(j + o2, k + o3, 0, nx2b + 2*wb - 2, 0, nx3b + 2*wb - 2, thr) &&
          ScFootPlain([&](const int dk, const int dj) {
            const int w = wl_(m,k + o3 + dk,j + o2 + dj);
            return w == 0 || w >= 8;
          }, thr)) {
        ScPlmFoot([&](const int dk, const int dj) {return ipq(o3 + dk, o2 + dj);},
                  a2, a3, thr, flp);
      }
      for (int c = 0; c < (thr ? 2 : 1); ++c) {
        const Real sh = (c == 0) ? sh2 : sh3, s = fabs(sh), fl = floor(s);
        const int nn = static_cast<int>(fl), sg = (sh < 0.0) ? 1 : -1;
        auto g = [&](const int q) {return (c == 0) ? g2f(q) : g3f(q);};
        Real p = (s - fl)*g((sg > 0) ? (-1 - nn) : nn);
        for (int q = 0; q < nn; ++q) {p += g((sg > 0) ? (-1 - q) : q);}
        g12[c] = wd*amr*((c == 0) ? lg_.Dx2(mbsize, m)
                                  : lg_.Dx3(mbsize, m))/dxl*(sg*p + flp[c]);
      }
      // ray_book_lite: the walked readers' lines (ScLineWalk, the line ScSegFinish's
      // walk sums) booked on this cell's low x2 / x3 faces in shells iu and i and its x1
      // crossing, gathered from the readers whose line crosses them (each recomputed
      // from the band, as the sweep: no atomics, every layout alike).  Per crossing of
      // a reader's line: + its light there (shell iu or i), - its foot light in shell
      // iu (the slab's remap books every member's light over the faces from its cell
      // to the reader's, g12, and the PLM shift's flux into the reader's column; the
      // walk carries both from the foot's cell along the line); the x1 crossing at the
      // line's column, not the reader's
      if (blt_) {
        const Real c2 = wd*amr*lg_.Dx2(mbsize, m)/dxl;
        const Real c3 = thr ? wd*amr*lg_.Dx3(mbsize, m)/dxl : 0.0;
        const Real dso = img ? fabs(cx1f(m,inw ? (ie + 1) : is) - r0)/amr
                             : fmin(fabs(cx1f(m,inw ? (i + 1) : i) - r0)/amr, ds);
        const Real sf = ds - dso;
        const int nk = nx3b + 2*wb, nj = nx2b + 2*wb;
        // (the sweep's foot: integer part at its global magnitude, fractions ugj, ugk;
        // the line's offsets as ScSegFinish's Interp of the corners' offsets: bitwise
        // the same on every layout)
        const Real ugj = fjg - floor(fjg), ugk = thr ? (fkg - floor(fkg)) : 0.0;
        const int jb = static_cast<int>(floor(fjg)) - sj_ - j;
        const int kb = thr ? (static_cast<int>(floor(fkg)) - sk_ - k) : 0;
        const Real fjw = Real(jb) + ugj, fkw = thr ? (Real(kb) + ugk) : 0.0;
        // reader (kr, jr)'s foot light (the sweep's: bilinear corners, the PLM remap's
        // shift), its linear part il; false: no walk (as the sweep: outside the band)
        auto foot = [&](const int kr, const int jr, Real &iv, Real &il) -> bool {
          if (kr < 0 || kr >= nk || jr < 0 || jr >= nj || wl_(m,kr,jr) >= 8) {return false;}
          const int j0r = jr + jb, k0r = kr + kb;
          if (j0r - 1 < 0 || j0r + 2 >= nj || (thr && (k0r - 1 < 0 || k0r + 2 >= nk))) {
            return false;
          }
          auto ip = [&](const int dk, const int dj) {return rd(k0r + dk, j0r + dj, r);};
          const int k1r = thr ? 1 : 0;
          // (ScLerp's expression, as ScUpwindI's Interp: bitwise the sweep's foot)
          auto lp = [](const Real a, const Real b, const Real u) {return a + u*(b - a);};
          il = lp(lp(ip(0,0), ip(0,1), ugj), lp(ip(k1r,0), ip(k1r,1), ugj), ugk);
          if (!(il >= 0.0)) {return false;}
          iv = il;
          if (ScFootPlain([&](const int dk, const int dj) {
                const int w = wl_(m,k0r + dk,j0r + dj);
                return w == 0 || w >= 8;
              }, thr)) {
            Real fq[2];
            const Real dv = ScPlmFoot(ip, ugj, ugk, thr, fq);
            if (dv < 0.0) {
              iv = (il > 0.0) ? il*(ScPos(il + dv)/il) : 0.0;
            } else {
              iv = il + dv;
            }
          }
          return true;
        };
        Real gx = 0.0, gl[4] = {0.0, 0.0, 0.0, 0.0};   // (x1; x2 iu, x3 iu, x2 i, x3 i)
        bool self = false;
        {
          Real a, b;
          self = foot(k, j, a, b);
        }
        for (int e = 0; e < 64; ++e) {
          ScLineEv ev;
          if (!ScLineWalk(fjw, fkw, ds, sf, false, 0.0, [](int, int, int, bool) {
                return 0.0;}, e, 128, ev)) {break;}
          // (the reader whose event e lands on this cell's face)
          const int kr = k - ((ev.kind == 3) ? ((ev.k1 > ev.k0) ? ev.k1 : ev.k0) : ev.k0);
          const int jr = j - ((ev.kind == 2) ? ((ev.j1 > ev.j0) ? ev.j1 : ev.j0) : ev.j0);
          Real ivr, ilr;
          if (!foot(kr, jr, ivr, ilr)) {continue;}
          bool inb = true;
          auto fcr = [&](const int c, const int dk, const int dj, const bool own) {
            const int kk = kr + dk, jj = jr + dj;
            if (kk < 0 || kk >= nk || jj < 0 || jj >= nj) {inb = false; return 0.0;}
            return ScLab(cs_, dop_, c, m, kk, jj, own ? i : iu, m1, m2, m3);
          };
          ScLineEv el;
          if (!ScLineWalk(fjw, fkw, ds, sf, true, ivr, fcr, e, 128, el) || !inb) {continue;}
          if (ev.kind == 1) {
            gx += wd*m1*el.I;
          } else {
            const int sgn = (ev.kind == 2) ? ((ev.j1 > ev.j0) ? 1 : -1)
                                           : ((ev.k1 > ev.k0) ? 1 : -1);
            const int ax = ev.kind - 2;
            const Real cc = (ax == 0) ? c2 : c3;
            gl[ax + (ev.own ? 2 : 0)] += cc*sgn*el.I;
            gl[ax] -= cc*sgn*ivr;
          }
        }
        g12[0] += gl[0];
        g12[1] += gl[1];
        gq5[0] = gl[2];
        gq5[1] = gl[3];
        Real &x1s = rg_(ib*nmb + m,1*n + r,kc-ks,jc-js);
        x1s = (self ? 0.0 : x1s) + gx;
      }
    }
    rg_(ib*nmb + m,3*n + r,kc-ks,jc-js) = g12[0];
    rg_(ib*nmb + m,4*n + r,kc-ks,jc-js) = g12[1];
    rg_(ib*nmb + m,5*n + r,kc-ks,jc-js) = gq5[0];
    rg_(ib*nmb + m,6*n + r,kc-ks,jc-js) = gq5[1];
  });
  // (2) the sums per (cell, component c), VetScFaceSum; its scalars q = 0..4
  // (entry, x2, x3, crossing, exit) at the slots 0, 3, 4, 1, 2 of vgd_rgs
  par_for("vet_vgd_slab_fs", vgd_cur, 0, nmb - 1, 0, 3, indcs.ks, indcs.ke, indcs.js,
          indcs.je,
  KOKKOS_LAMBDA(const int m, const int c, const int kc, const int jc) {
    if ((x1f_(m) >> 3) != lv) {return;}
    VetScFaceSum(c, dir_, n, [&](const int r) {return (dir_(r,0) < 0.0) == inw;},
                 [&](const int q, const int r) {
                   const int sq = (q == 0) ? 0 : ((q == 1) ? 3 : ((q == 2) ? 4
                                : ((q == 3) ? 1 : ((q == 4) ? 2 : q))));
                   return rg_(ib*nmb + m,sq*n + r,kc-ks,jc-js);
                 },
                 ScSlabFaceW{cs, m, kc, jc, i, (upi >= 0) ? upi
                             : (((x1f_(m) & (inw ? 2 : 1)) && !per) ? i
                                : (inw ? (ie + 1) : (is - 1))),
                             (inw && i == is && (fi_(m) & 1)) ? is : -1});
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScSlabFaceX1
//! \brief several MeshBlocks along x1, after a slab pass: the face sums its rays put in
//! the x1 ghost cells (their upwind cells in the next level) added to that level's
//! boundary cells, after their own (the order of one MeshBlock's sweep)

void RadiationVet::ScSlabFaceX1(const bool inw) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1, nx2 = indcs.nx2, nk = indcs.nx3*nx2;
  const int ks = indcs.ks, js = indcs.js;
  const int isrc = inw ? (indcs.ie + 1) : (indcs.is - 1);
  const int idst = inw ? indcs.is : indcs.ie;
  // the slots of the upwind cell's sums (VSS_FN): x2, x1 crossing, x3
  const Kokkos::Array<int, 12> s_ = {CLN_F2, CLN_F2 + 1, CLN_F2 + 2, CLN_F2 + 3, CLN_FX,
                                     CLN_FX + 1, CLN_FX + 2, CLN_FX + 3, CLN_F3,
                                     CLN_F3 + 1, CLN_F3 + 2, CLN_F3 + 3};
  auto cs = cln_s;
  auto b_ = vgd_x1b;
  auto r_ = vgd_x1r;
  auto xf_ = vgd_x1f;
  const bool per = vet_x1per;
  par_for("vet_vgd_slab_x1pack", vgd_cur, 0, nmb1, 0, 11, 0, nk - 1,
  KOKKOS_LAMBDA(const int m, const int q, const int t) {
    b_(m,q*nk + t) = cs(m,s_[q],ks + t/nx2,js + t % nx2,isrc);
  });
  ScX1Pass(inw, 12, true);   // (inward: to the level above)
  par_for("vet_vgd_slab_x1add", vgd_cur, 0, nmb1, 0, 11, 0, nk - 1,
  KOKKOS_LAMBDA(const int m, const int q, const int t) {
    // (a level with one before it: inward the levels below send up, outward down;
    // x1 periodic: the end levels too, over the wrap links)
    if (!per && (xf_(m) & (inw ? 1 : 2))) {return;}
    cs(m,s_[q],ks + t/nx2,js + t % nx2,idst) += r_(m,q*nk + t);
  });
}

}  // namespace radvet
