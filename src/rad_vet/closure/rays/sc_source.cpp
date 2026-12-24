//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_source.cpp
//! \brief curved-mesh rays: set-up, and extinction and source (ln chi, ln S) of every
//! cell.
//!
//!  called from: rad_vet_closure.cpp, rad_vet_tasks.cpp, rays/sc_build.cpp
//!  calls into: rad_vet_closure_rays.cpp, rad_vet_imex.cpp, rays/sc_setup.cpp

#include <vector>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#include "athena.hpp"
#include "rad_vet/matter/rad_vet_opacity.hpp"
#include "tasklist/task_list.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "bvals/bvals.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_kirch.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/solve/rad_vet_faces.hpp"
#include "utils/par_for_lb.hpp"

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

namespace radvet {

// the rays' least optical depth per cell (VetRaySource's chi floor; was chi >= 1e-300,
// whose S = E0 + X/chi overflowed in a void, BOARD 1c)
constexpr Real kVetRayTauMin = 1.0e-10;

namespace {

void VrayFatal(const std::string &msg) {
  std::cout << "### FATAL ERROR in " << __FILE__ << std::endl
            << "<rad_vet> rays: " << msg << std::endl;
  std::exit(EXIT_FAILURE);
}

}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::VetRayInit
//! \brief checks, buffers, exchange objects and the direction set (ScInit)

void RadiationVet::VetRayInit() {
  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  if (!trans_on) {VrayFatal("needs <rad_vet>/transport = implicit on a MULTI-D mesh");}
  if (ibc_x1min == VET_IBC_PERIODIC && !(vgd_slab == 1 && vet_x1per)) {
    VrayFatal("a periodic x1 boundary has no top");
  }
  // a stretched theta and the full sphere take the node table
  if (!pm->use_cubed_sphere) {
    vgd_pol = pm->use_polar_boundary;
    vgd_sth = pm->use_grid_stretch_theta || vgd_pol;
  }
  // the SC upwind interpolation is bilinear in lateral INDEX space: exact only for
  // uniform lateral spacing (radial stretch is fine).  Refuse a theta stretch, the
  // Athena++ ratio keys, and any non-uniform built xx2f / xx3f (cs panel coordinates
  // and a Cartesian slab are uniform by construction).
  if (vgd_slab != 1) {
    if (!vray_rat_keys.empty()) {
      VrayFatal("needs a laterally UNIFORM mesh; this input sets" + vray_rat_keys +
                " (Athena++ ratio keys: AthenaK does not read them, its theta/phi grid "
                "stays uniform -- remove them, or set 1)");
    }
    auto &ix = pm->mb_indcs;
    auto f2 = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pmy_pack->pcoord->xx2f);
    auto f3 = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pmy_pack->pcoord->xx3f);
    // per direction: min and max face spacing over every active face of every block
    double dmin[2] = {1.0e300, 1.0e300}, dmax[2] = {-1.0e300, -1.0e300};
    for (int m = 0; m < pmy_pack->nmb_thispack; ++m) {
      // (a layered mesh: uniform within each row, over its lateral factor)
      const double fl = pm->LayF(pm->lloc_eachmb[pmy_pack->gids + m].lx1);
      for (int j = ix.js; j <= ix.je; ++j) {
        const double d = (f2(m,j+1) - f2(m,j))/fl;
        dmin[0] = std::min(dmin[0], d); dmax[0] = std::max(dmax[0], d);
      }
      for (int k = ix.ks; k <= ix.ke; ++k) {
        const double d = (f3(m,k+1) - f3(m,k))/(pm->three_d ? fl : 1.0);   // (2-D: one)
        dmin[1] = std::min(dmin[1], d); dmax[1] = std::max(dmax[1], d);
      }
    }
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, dmin, 2, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, dmax, 2, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
#endif
    for (int a = (vgd_sth ? 1 : 0); a < 2; ++a) {   // theta via the table
      const double rtol = (sizeof(Real) == 4) ? 1.0e-3 : 1.0e-9;  // LeftEdgeX round-off
      if (!(dmin[a] > 0.0) || dmax[a] - dmin[a] > rtol*dmax[a]) {
        char buf[256];
        std::snprintf(buf, sizeof(buf), "%s cell widths range %.17g .. %.17g",
                      (a == 0) ? "x2 (theta)" : "x3 (phi)", dmin[a], dmax[a]);
        VrayFatal(std::string("needs a laterally UNIFORM mesh; the built grid has ") +
                  buf + " (the SC upwind interpolation is bilinear in (theta, phi) index "
                  "space; only radial stretches are supported)");
      }
    }
  }
  if (indcs.nx1 < 3) {VrayFatal("needs at least 3 cells along x1");}
  const int nmb = pmy_pack->nmb_thispack;
  const int c1 = indcs.nx1 + 2*indcs.ng;
  const int c2 = (indcs.nx2 > 1) ? (indcs.nx2 + 2*indcs.ng) : 1;
  const int c3 = (indcs.nx3 > 1) ? (indcs.nx3 + 2*indcs.ng) : 1;
  // (a moving gas: also beta, each ray cell its own Gamma, ScLab)
  // (by the fluid, not gas_feedback: a steady relaxation turns that off around here)
  // (ray_trk_sf: + ln E, dS/dE; TRK_LD: + ln kappa, VetRhoSlope)
  const int ncs = trk_sf ? (trk_ld ? 9 : 7) : FluidRef::Get(pmy_pack).on ? 5 : 2;
  // (a shape: MemArenaTail allocates it)
  vray_cs = DvceArray5D<Real>(static_cast<Real *>(nullptr), nmb, ncs, c3, c2, c1);
  RV_REALLOC(vray_cs_c, nmb, ncs, 1, 1, 1);
  // (3: diffusion face intensities clipped; 4: vgd_i's out-of-slab reads, copied in at
  // each build: ScPost)
  RV_REALLOC(vray_cnt, 5);
  Kokkos::deep_copy(vray_cnt, 0.0);
  pbval_vs = new MeshBoundaryValuesCC(pmy_pack, nullptr, false);
  pbval_vs->InitializeBuffers(ncs);
  pbval_vs->SetVectorPairs(ncs, {});   // (beta: global Cartesian, scalars)
  // follow <mesh>/cs_seam_blockend as pbval_u does
  pbval_vs->cs_blockend_ext_ = pbval_u->cs_blockend_ext_;
  vray_ready = true;
  ScHeadCut();
  ScInit();
}

//----------------------------------------------------------------------------------------
//! \fn void S1Write
//! \brief (TEST) env S1DUMP: ln chi, ln S of the last build's cells to $S1DUMP.RANK: 4
//! int32 (blocks, nx1, nx2, nx3), then a block: 4 int32 (lx1, lx2, lx3, panel), float64
//! ln chi, ln S, each [k][j][i]

static HostArray5D<Real> s1_cs;
void S1Write(MeshBlockPack *pk) {
  const char *fn = std::getenv("S1DUMP");
  if (fn == nullptr || s1_cs.extent_int(0) < pk->nmb_thispack) return;
  auto &x = pk->pmesh->mb_indcs;
  std::FILE *f = std::fopen((std::string(fn) + "." +
                             std::to_string(global_variable::my_rank)).c_str(), "wb");
  if (f == nullptr) VrayFatal("S1DUMP: cannot write");
  const int hd[4] = {pk->nmb_thispack, x.nx1, x.nx2, x.nx3};
  std::fwrite(hd, sizeof(int), 4, f);
  std::vector<double> o(static_cast<size_t>(x.nx1)*x.nx2*x.nx3);
  for (int m = 0; m < hd[0]; ++m) {
    const auto &l = pk->pmesh->lloc_eachmb[pk->gids + m];
    const int lo[4] = {l.lx1, l.lx2, l.lx3, l.panel};
    std::fwrite(lo, sizeof(int), 4, f);
    for (int q = 0; q < 2; ++q) {
      size_t c = 0;
      for (int k = x.ks; k <= x.ke; ++k) {
        for (int j = x.js; j <= x.je; ++j) {
          for (int i = x.is; i <= x.ie; ++i) o[c++] = s1_cs(m,q,k,j,i);
        }
      }
      std::fwrite(o.data(), sizeof(double), o.size(), f);
    }
  }
  std::fclose(f);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FzSlope
//! \brief (a28ad916b344f0794, kb_rst 5ddb016e4; here TEST TRK_SE, ray_trk_sf, all gas) s = dS/dE between a cell's centre and its faces (slot 5
//! of fz, slot 6 of vray_cs), from S and E of the cell and its neighbours:
//!   s = sum w dS dE / sum w dE^2 in [0, 1],
//! w the neighbour's share of the depth between the two centres.  Gas that has had the
//! time to follow the light has S = E there, s = 1; gas that has not keeps its own T,
//! s = 0 or its scattered share; no time step and no age in it.  A clear neighbour says
//! nothing about the cell's own gas (w = 0).  No neighbour with another E: s = 1, times
//! E_face - E = 0.  Read back by neighbours: S (0), E (1), chi (2)

void RadiationVet::FzSlope(DvceArray5D<Real> fz) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nd = pmy_pack->pmesh->three_d ? 3 : (pmy_pack->pmesh->multi_d ? 2 : 1);
  GhostFill(fz, 0, 3);
  auto cs_ = vray_cs;
  const bool bnd = vray_cs.extent_int(1) > 6;
  SolveArgs x = MakeArgs();
  par_for("fz_slope", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke, id.js,
          id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real s0 = fz(m,0,k,j,i), e0 = fz(m,1,k,j,i), c0 = fz(m,2,k,j,i);
    if (!(e0 > 0.0)) return;
    Real a = 0.0, b = 0.0;
    for (int d = 0; d < nd; ++d) {
      for (int q = 0; q < 2; ++q) {
        const int kf = k + q*(d == 2), jf = j + q*(d == 1), f = i + q*(d == 0);
        if (IsBoundaryFace(x, d, m, kf, jf, f)) continue;
        const int g = 2*q - 1;
        const int kn = k + g*(d == 2), jn = j + g*(d == 1), in = i + g*(d == 0);
        Real wl, wr, tg[4], hw[2];
        HcTauW(x, d, m, kf, jf, f, wl, wr, tg, hw);
        const Real tn = fz(m,2,kn,jn,in)*hw[q], tc = c0*hw[1-q];
        const Real w = tn/(tn + tc);
        const Real de = (fz(m,1,kn,jn,in) - e0)/e0, ds = (fz(m,0,kn,jn,in) - s0)/e0;
        // (1e-10: E equal but for round-off is no evidence)
        const Real r = SQR(1.0e-10);
        a += w*(ds*de + r);
        b += w*(de*de + r);
      }
    }
    if (!(b > 0.0)) return;
    const Real s = fmin(fmax(a/b, 0.0), 1.0);
    fz(m,5,k,j,i) = s;
    if (bnd) cs_(m,6,k,j,i) = s;
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::VetRaySourceEnd
//! \brief ghosts of vray_cs, then (cut) the ray cut (after VetRaySource's source
//! kernel)

void RadiationVet::VetRaySourceEnd(const bool cut) {
  // (PackAndSendCC: all)
  pbval_vs->ExchangeNow(vray_cs, vray_cs_c, vray_cs.extent_int(1));
  if (std::getenv("S1DUMP") != nullptr) {   // (TEST: kept for S1Write)
    s1_cs = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vray_cs);
  }
  // (a layered mesh: the ghosts across its x1 interfaces, which the exchange leaves; a
  // finer side the coarse cell's ln chi, ln S, a coarser one its children's mean)
  if (pmy_pack->pmesh->layered) {
    pmy_pack->pmesh->play->FillCC(vray_cs, nullptr, -1, nullptr, 0, -1, false);
  }
  if (cut) {RayCut();}
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::VetRayBeta
//! \brief a moving gas: beta = v/c (global Cartesian, vray_bf) for the rays
//! (VetRaySource, ScGam) and the thin measure (FaceCoefficients), from the active cells
//! (ghosts: only across the x1 interfaces of a layered mesh), of the state each build
//! traces: a solve's start gas (SolveBegin), the stage-1 iterate's (it: u0 + DM, as
//! CLW_BT; ClosureIterate) and the step-end gas (HrTdAccept).  A beta frozen at t^n lags
//! the stage and accept sets by O(dt): the step first order.  Each is of the stored
//! state, so a restart makes the same; |beta| >= 1/2 stops the run (ScPost)

void RadiationVet::VetRayBeta(const bool it) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke;
  const int nmb = pmy_pack->nmb_thispack;
  if (vray_cs.extent_int(1) < 5) {   // (VetRayInit: beta slots with a fluid)
    VrayFatal("a moving gas needs the beta slots of the ray source (a fluid)");
  }
  // (remade every step: not in dt_retry; the other ghosts keep the allocation's 0)
  if (vray_bf.extent_int(0) != nmb) {
    RV_REALLOC(vray_bf, nmb, 3, vray_cs.extent_int(2), vray_cs.extent_int(3),
                    vray_cs.extent_int(4));
  }
  SolveArgs x = MakeArgs();
  auto bv = vray_bf;
  auto x3v = pmy_pack->pcoord->x3v;
  auto uh = FluidRef::Get(pmy_pack).u0;
  auto cnt = vray_cnt;
  const Real ic = 1.0/c_light;
  Kokkos::deep_copy(DevExeSpace(), Kokkos::subview(cnt, 1), 0.0);
  par_for("cln_thinbeta", DevExeSpace(), 0, nmb - 1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    Real p[3], f[3][3], b2 = 0.0;
    FaceFrameGasMomentum(x, uh, m, k, j, i, p);   // (cs: Cartesian)
    if (it) {for (int n = 0; n < 3; ++n) p[n] += x.w(m,CLW_DM+n,k,j,i);}
    if (x.sph) {LocalBasis(x.x2v(m,j), x3v(m,k), f);}
    for (int c = 0; c < 3; ++c) {
      Real b = 0.0;
      for (int a = 0; a < 3; ++a) {b += (x.sph ? f[a][c] : (a == c ? 1.0 : 0.0))*p[a];}
      bv(m,c,k,j,i) = b*ic/uh(m,IDN,k,j,i);
      b2 += SQR(bv(m,c,k,j,i));
    }
    // |beta| < 1/2 keeps Gamma^-4 bounded: else ScPost stops the run (a NaN:
    // VetRaySource)
    if (b2 >= 0.25) {Kokkos::atomic_max(&cnt(1), b2);}
  });
  if (pmy_pack->pmesh->layered) {
    pmy_pack->pmesh->play->FillCC(vray_bf, nullptr, -1, nullptr, 0, -1, false);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::SourceSlope
//! \brief s = dS/dE between a cell's centre and its faces (slot 5
//! of fz, slot 6 of vray_cs), from S and E of the cell and its neighbours:
//!   s = sum w dS dE / sum w dE^2 in [0, 1],
//! w the neighbour's share of the depth between the two centres.  Gas that has had the
//! time to follow the light has S = E there, s = 1; gas that has not keeps its own T,
//! s = 0 or its scattered share; no time step and no age in it.  A clear neighbour says
//! nothing about the cell's own gas (w = 0).  No neighbour with another E: s = 1, times
//! E_face - E = 0.  Read back by neighbours: S (0), E (1), chi (2)

void RadiationVet::SourceSlope(DvceArray5D<Real> fz) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nd = pmy_pack->pmesh->three_d ? 3 : (pmy_pack->pmesh->multi_d ? 2 : 1);
  GhostFill(fz, 0, 3);
  auto cs_ = vray_cs;
  const bool bnd = vray_cs.extent_int(1) > 6;
  SolveArgs x = MakeArgs();
  par_for("vet_src_slope", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke, id.js,
          id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real s0 = fz(m,0,k,j,i), e0 = fz(m,1,k,j,i), c0 = fz(m,2,k,j,i);
    if (!(e0 > 0.0)) return;
    Real a = 0.0, b = 0.0;
    for (int d = 0; d < nd; ++d) {
      for (int q = 0; q < 2; ++q) {
        const int kf = k + q*(d == 2), jf = j + q*(d == 1), f = i + q*(d == 0);
        if (IsBoundaryFace(x, d, m, kf, jf, f)) continue;
        const int g = 2*q - 1;
        const int kn = k + g*(d == 2), jn = j + g*(d == 1), in = i + g*(d == 0);
        Real wl, wr, tg[4], hw[2];
        HcTauW(x, d, m, kf, jf, f, wl, wr, tg, hw);
        const Real tn = fz(m,2,kn,jn,in)*hw[q], tc = c0*hw[1-q];
        const Real w = tn/(tn + tc);
        const Real de = (fz(m,1,kn,jn,in) - e0)/e0, ds = (fz(m,0,kn,jn,in) - s0)/e0;
        // (1e-10: E equal but for round-off is no evidence)
        const Real r = SQR(1.0e-10);
        a += w*(ds*de + r);
        b += w*(de*de + r);
      }
    }
    if (!(b > 0.0)) return;
    const Real s = fmin(fmax(a/b, 0.0), 1.0);
    fz(m,5,k,j,i) = s;
    if (bnd) cs_(m,6,k,j,i) = s;
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::VetRaySource
//! \brief source of a vet_gd build: ln chi, ln S of every active cell, their ghosts and
//! the ray cut (cut); an input or S that is not finite is marked (ScPost), not floored

void RadiationVet::VetRaySource(const bool cut) {
  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  const int is = indcs.is, ie = indcs.ie;
  const int js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  auto iw_ = iw;
  auto opac_ = opac;
  auto cs_ = vray_cs;

  const bool thermal = fl_on && coupling && !opac_zero;
  // (the steady start, steady_init = steady: the gas is frozen, so the rays take the
  // radiative-equilibrium source kP B' = kE J', S = J' >= 0; after a steady start the
  // rays take the thermal source from cycle 0: the gas is not in radiative equilibrium
  // with the steady field)
  const bool rea = cln_insteady;
  // ray_gas_root: a build from the Newton iterate takes the T that balances this stage's
  // gas row, e(T) + h c kP a T^4 = eint + kick heat + h c kE E0, at the E0 and the
  // opacities of S below.  kP B - kE E0 is a small difference of large terms where
  // kP/chi >> 1 (2000 at a red giant's photosphere); the iterate's T, the root at the
  // last pass's flux and opacities, left a false source there: E swung step by step
  const bool gx = ray_groot && cln_iwiter && cln_feedback && !rea;
  FluidRef fl = FluidRef::Get(pmy_pack);
  auto uh = fl.u0;
  auto eos = fl.eos;
  const Real hc = dt_sub*c_light, rtol = cln_trtol;
  const Real ar = arad, efl = e_floor;
  // a moving gas (Ma et al. 2025, mixed frame): the rays see chi Gamma and S Gamma^-4
  // (ScGam) of the step's beta (vray_bf, VetRayBeta), and the scattered share takes
  // the comoving E0 = E (1 + beta.(beta + D beta)) - 2 beta.F/c, as the E rows (sb): in
  // opaque gas F ~ beta c E and both parts are O(beta^2).  D: the closure the solve took;
  // a build from the state alone (q = 0: I^0, a ring reset) I/3, so a restart makes the
  // same
  const bool dop = cln_feedback && vray_bf.extent_int(0) > 0;
  const bool dcl = vgd_tdq > 0.0;
  auto bv_ = vray_bf;
  auto x3v = pmy_pack->pcoord->x3v;
  SolveArgs x = MakeArgs();
  const Real ic = 1.0/c_light;
  const bool opac_zero_ = opac_zero, sfe = trk_sf;
  const bool fbk = cln_feedback;
  // ray_trk_sf: a crossing of extinction chi absorbs and emits chi at most.  Where the
  // absorption mean kE is above chi (lines, dust: 2000 x at a red giant's surface) S = E +
  // (kP B - kE E)/chi FALLS by (kE/chi - 1) for a rise of E, a pass late: the light of thin
  // gas went up and down at every step.  The gas's own rows keep kP, kE.  (env TRK_ALB = 0:
  // without)
  const char *alb_ = std::getenv("TRK_ALB");
  const bool alb = sfe && (alb_ == nullptr || std::atoi(alb_) != 0);
  if (sfe && trk_fz.extent_int(0) != vray_cs.extent_int(0)) {
    trk_fz = DvceArray5D<Real>("trk_fz", vray_cs.extent(0),
                               std::getenv("TRK_JF") ? 13 : 6, vray_cs.extent(2),
                               vray_cs.extent(3), vray_cs.extent(4));
    Kokkos::deep_copy(trk_fz, 1.0);
  }
  auto fz = trk_fz;
  // TEST TRK_LD: slots 7, 8, what the depth between two centres asks of a cell (VetKirch)
  const bool kd = trk_ld, kph = kd && KirchPhi();
  DvceArray5D<Real> rs;
  if (kph) rs = KirchShare();
  const int otype = opacity_type;
  const VetOpacTab ot = otab;
  const Real kpp = kappa_p, kpe = kappa_e, kpf = kappa_f, kps = kappa_s;
  const Real rref = opac_rho_ref, tref = opac_t_ref, oaa = opac_a, obb = opac_b;
  auto cnt = vray_cnt;
  Kokkos::deep_copy(DevExeSpace(), Kokkos::subview(cnt, 2), 0.0);
  // (merged lateral groups: one T root per group, as NewtonUpdate's; a first pass leaves
  // the heat of the row, eint + kick heat + h c kE E0, for the group's mean)
  const bool ml = gx && thermal && MlatSolve();
  DvceArray5D<Real> mq;
  if (ml) mq = ScratchView<DvceArray5D<Real>>("cln_mlt", nmb1 + 1, 1, uh.extent_int(2),
                                              uh.extent_int(3), uh.extent_int(4));
  const int ni = ie - is + 1, nji = (je - js + 1)*ni, nkji = (ke - ks + 1)*nji;
  // the radial width: face radii where MakeArgs sets them (sph, str1, cub); a uniform
  // Cartesian mesh leaves x.x1f unset, there the MeshBlock's dx1
  const bool fx1 = x.sph || x.str1 || x.cub;
  auto &mbsize = pmy_pack->pmb->mb_size;
  for (int pass = ml ? 0 : 1; pass < 2; ++pass) {
  const bool heat = (pass == 0);
  par_for_lb("vet_ray_src", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    // chi_r: the rays' chi floored at an optical depth kVetRayTauMin per cell (radial
    // width): a void (kF = ks = 0, pure streaming) keeps S = E0 + X/chi_r finite and
    // chi_r S = chi_r E0 + X carries the emissivity X exactly (the segment weights' dtau
    // -> 0 limit gives X ds); the void's extinction error is <= kVetRayTauMin per cell
    const Real dr = fx1 ? (x.x1f(m,i+1) - x.x1f(m,i)) : mbsize.d_view(m).dx1;
    Real chi = fmax(iw_(m,VET_IW_KT,k,j,i), kVetRayTauMin/dr);
    Real e = fmax(iw_(m,VET_IW_EN,k,j,i), efl);
    Real z = iw_(m,VET_IW_KT,k,j,i) + iw_(m,VET_IW_EN,k,j,i);
    if (dop) {
      Real fx[3] = {0.0, 0.0, 0.0}, f[3][3];
      if (x.sph) {LocalBasis(x.x2v(m,j), x3v(m,k), f);}
      if (x.cub) {CsFrame(x, m, k, j, i, f);}   // iw F: the ThickFrame components
      for (int c = 0; c < 3; ++c) {
        for (int a = 0; a < 3; ++a) {
          fx[c] += ((x.sph || x.cub) ? f[a][c] : (a == c ? 1.0 : 0.0))*
                   iw_(m,VET_IW_F1+a,k,j,i);
        }
      }
      Real bf = 0.0, ba = 0.0, b[3] = {0.0, 0.0, 0.0};
      for (int c = 0; c < 3; ++c) {
        bf += bv_(m,c,k,j,i)*fx[c]*ic;
        // (b: beta in D's frame, sp the local basis, else Cartesian)
        for (int a = 0; a < 3; ++a) b[a] += (x.sph ? f[a][c] : (a == c))*bv_(m,c,k,j,i);
      }
      for (int c = 0; c < 3; ++c) {
        ba += b[c]*b[c]*(dcl ? 1.0 : 4.0/3.0);
        for (int a = 0; a < 3 && dcl; ++a) ba += b[a]*b[c]*DiagD(x, a, c, m, k, j, i);
      }
      // E0 >= 0, as sb's: a cut only past 2 beta.F/c > E (1 + beta.a/c) (none at |F| ~
      // c E; no opacity: no emission, S stays E as the static rays')
      z += bf + ba;
      if (2.0*bf > (1.0 + ba)*e) {
        bf = 0.5*(1.0 + ba)*e;
        if (!heat) ClampCount(x.ccnt, VET_CC_YR);
      }
      if (!opac_zero_) {e += ba*e - 2.0*bf;}
    }
    Real s = e, dse = 1.0, tkd = iw_(m,VET_IW_TP,k,j,i);
    if (thermal) {
      Real tg = iw_(m,VET_IW_TP,k,j,i);
      if (gx) {
        Real ei = x.w(m,CLW_EI,k,j,i);
        for (int c = 0; c < 3; ++c) ei += 0.5*SQR(x.w(m,CLW_DM+c,k,j,i))/uh(m,IDN,k,j,i);
        ei += hc*opac_(m,VET_OP_E,k,j,i)*e;
        if (heat) {
          mq(m,0,k,j,i) = ei;
          return;
        }
        tg = ExchangeTemperature(eos, uh(m,IDN,k,j,i), hc*opac_(m,VET_OP_P,k,j,i)*ar,
                                 ml ? mq(m,0,k,j,i) : ei, tg, rtol);
      }
      tkd = tg;
      Real t2 = tg*tg;
      z += tg + opac_(m,VET_OP_P,k,j,i) + opac_(m,VET_OP_E,k,j,i);
      // rt:I (Ma et al. 2025, eq. rt:I): the comoving source rho [(kP B' - kE J') + (kF +
      // ks)(J' - I')], i.e. chi S = chi E0 + kP B - kE E0, J' = E0 and B' = a T^4 of the
      // stage (the energy row's, Sr), chi = rho (kF + ks); unclipped: kP/chi > 1 where
      // the table's Planck mean is (floor gas: kP -> kR by the mass above dfloor, S = B)
      // (as ((chi - kE) E + kP B)/chi, not E + (kP B - kE E)/chi: in thin gas under a
      // bright field (kE = chi, B << E) the latter cancels to B with E's round-off left
      // over, 1e-16 E/B of S itself, which the foot's ln-S interpolation then carried
      // into the bright corners' light; chi - kE is exact, 0 for pure absorption)
      const Real ke = opac_(m,VET_OP_E,k,j,i), fa = (alb && ke > chi) ? chi/ke : 1.0;
      s = rea ? e : ((chi - fa*ke)*e + fa*opac_(m,VET_OP_P,k,j,i)*ar*t2*t2)/chi;
      if (!(s > 0.0)) ClampCount(x.ccnt, VET_CC_RS);   // (counted, not silent: the start)
      if (sfe && !rea && !fbk) {   // (T held: only the scattered part follows E)
        dse = fmin(fmax((chi - fa*ke)/chi, 0.0), 1.0);
      }
    }
    if (sfe) {
      fz(m,0,k,j,i) = fmax(s, 0.0);
      fz(m,1,k,j,i) = e;
      fz(m,2,k,j,i) = chi;   // (until TrkFaceLight writes beta there)
      fz(m,5,k,j,i) = dse;
      cs_(m,5,k,j,i) = log(fmax(e, 1.0e-300));
      cs_(m,6,k,j,i) = dse;
    }
    if (kd) {
      const Real d = uh(m,IDN,k,j,i);
      cs_(m,7,k,j,i) = log(fmax(iw_(m,VET_IW_KT,k,j,i), 1.0e-300)/d);
      cs_(m,8,k,j,i) = VetKapSlope(otype, ot, eos, d, tkd, kpp, kpe, kpf, kps, rref, tref,
                                   oaa, obb);
      if (kph) {
        cs_(m,8,k,j,i) = VetRhoSlope(cs_(m,8,k,j,i), rs(m,0,k,j,i), rs(m,1,k,j,i));
      }
    }
    cs_(m,0,k,j,i) = log(chi);
    // floor relative to the cell's E: a clipped S (cold gas under hot light) must not
    // scale a neighbouring foot by (1e-300/S)^w through the ln-S interpolation
    const Real sfl = (e > 0.0) ? fmax(1.0e-12*e, 1.0e-300) : 1.0e-300;
    cs_(m,1,k,j,i) = log(fmax(s, sfl));
    for (int c = 0; dop && c < 3; ++c) {cs_(m,2+c,k,j,i) = bv_(m,c,k,j,i);}
    if (!Kokkos::isfinite(z + s)) {
      Kokkos::atomic_max(&cnt(2), m*nkji + (k-ks)*nji + (j-js)*ni + i - is + 1.0);
    }
  });
  if (heat) MlatMean(mq, 0);
  }
  if (sfe && std::getenv("TRK_SE") != nullptr) {FzSlope(trk_fz);}
  if (const char *trk = std::getenv("TRK_DUMP")) {   // TEST (ray_trk): active cells of
    static int ncall = 0;                            // ln chi, ln S, beta, E, F to a file
    if (cut) {
      auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vray_cs);
      auto w = Kokkos::create_mirror_view_and_copy(HostMemSpace(), iw);
      const int i0 = std::max(is, ie - 105), nc = h.extent_int(1);
      std::FILE *f = std::fopen((std::string(trk) + "." + std::to_string(global_variable::
                                 my_rank)).c_str(), "wb");
      int hd[8] = {nmb1 + 1, ke - ks + 1, je - js + 1, ie - i0 + 1, i0 - is, nc + 4,
                   ncall, 0};
      std::fwrite(hd, 4, 8, f);
      std::vector<double> b(ie - i0 + 1);
      for (int m = 0; m <= nmb1; ++m) {
        double xm[2] = {mbsize.h_view(m).x2min, mbsize.h_view(m).x3min};
        std::fwrite(xm, 8, 2, f);
        for (int n = 0; n < nc + 4; ++n) for (int k = ks; k <= ke; ++k)
          for (int j = js; j <= je; ++j) {
            for (int i = i0; i <= ie; ++i) {
              b[i-i0] = (n < nc) ? h(m,n,k,j,i)
                      : (n == nc) ? w(m,VET_IW_EN,k,j,i) : w(m,VET_IW_F1+n-nc-1,k,j,i);
            }
            std::fwrite(b.data(), 8, b.size(), f);
          }
      }
      std::fclose(f);
      ++ncall;
    }
  }
  // (all gas: a held T that lies on the light, S = E = B(x) in the depth, follows it from
  // cell to cell as a coupled one does; with s = 0 there the faces' flux was .75 x the
  // cell's depth too large.  env TRK_SE = 0: s = 1 where gas heats and cools, else the
  // scattered share)
  if (sfe) {
    const char *se = std::getenv("TRK_SE");
    if (se == nullptr || std::atoi(se) != 0) {SourceSlope(trk_fz);}
  }
  VetRaySourceEnd(cut);
}

}  // namespace radvet
