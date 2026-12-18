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

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>

#include "athena.hpp"
#include "rad_vet/matter/rad_vet_opacity.hpp"
#include "tasklist/task_list.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "bvals/bvals.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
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
  const int ncs = FluidRef::Get(pmy_pack).on ? 5 : 2;
  // (a shape: MemArenaTail allocates it)
  vray_cs = DvceArray5D<Real>(static_cast<Real *>(nullptr), nmb, ncs, c3, c2, c1);
  RV_REALLOC(vray_cs_c, nmb, ncs, 1, 1, 1);
  RV_REALLOC(vray_cnt, 4);   // (3: diffusion face intensities clipped, ScPost)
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
//! \fn void RadiationVet::VetRaySourceEnd
//! \brief ghosts of vray_cs, then (cut) the ray cut (after VetRaySource's source
//! kernel)

void RadiationVet::VetRaySourceEnd(const bool cut) {
  // (PackAndSendCC: all)
  pbval_vs->ExchangeNow(vray_cs, vray_cs_c, vray_cs.extent_int(1));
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
  // ray_source (cln_rsrc): chi_abs, the rays' extinction >= kE; exchange, the net
  // emission of the Newton iterate's gas row (NewtonUpdate's root: e(T) + h c kP G a T^4
  // = e_old + dm^2/(2 rho) + h c kE E_k + EP), where iw holds that iterate
  const int rsrc = cln_rsrc;
  const bool xq = (rsrc == 2) && cln_iwiter && thermal && cln_feedback && !cln_tfix &&
                  !MlatSolve() && dt_sub > 0.0;
  auto wk = cln_w;
  auto ux = FluidRef::Get(pmy_pack).u0;
  auto eox = FluidRef::Get(pmy_pack).eos;
  const Real hcx = dt_sub*c_light;
  // grey: the scattering share os/(of + os) of the stage's rho (kF + ks), from the
  // opacity law at the state's density and T
  const bool gry = (rsrc == 3) && fl_on;
  // rosseland: the rays absorb and emit with kR - ks (kP = kE = kR - ks for them alone),
  // extinction rho kR = the solve's flux extinction rho (kF + ks), so S = (1 - fs) B' +
  // fs E0', fs = ks/kR the scattering share: a convex mixture; the solve keeps kP, kE
  const bool ros = (rsrc == 5) && fl_on;
  const int otype = opacity_type;
  const VetOpacTab otb = otab;
  const Real okp = kappa_p, oke = kappa_e, okf = kappa_f, oks = kappa_s;
  const Real orr = opac_rho_ref, otr = opac_t_ref, oaa = opac_a, obb = opac_b;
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
  const bool opac_zero_ = opac_zero;
  auto cnt = vray_cnt;
  Kokkos::deep_copy(DevExeSpace(), Kokkos::subview(cnt, 2), 0.0);
  const int ni = ie - is + 1, nji = (je - js + 1)*ni, nkji = (ke - ks + 1)*nji;
  // the radial width: face radii where MakeArgs sets them (sph, str1, cub); a uniform
  // Cartesian mesh leaves x.x1f unset, there the MeshBlock's dx1
  const bool fx1 = x.sph || x.str1 || x.cub;
  auto &mbsize = pmy_pack->pmb->mb_size;
  par_for_lb("vet_ray_src", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    // chi_r: the rays' chi floored at an optical depth kVetRayTauMin per cell (radial
    // width): a void (kF = ks = 0, pure streaming) keeps S = E0 + X/chi_r finite and
    // chi_r S = chi_r E0 + X carries the emissivity X exactly (the segment weights' dtau
    // -> 0 limit gives X ds); the void's extinction error is <= kVetRayTauMin per cell
    const Real dr = fx1 ? (x.x1f(m,i+1) - x.x1f(m,i)) : mbsize.d_view(m).dx1;
    Real chi = fmax(iw_(m,VET_IW_KT,k,j,i), kVetRayTauMin/dr);
    if (rsrc == 1 && thermal) chi = fmax(chi, opac_(m,VET_OP_E,k,j,i));
    Real fs = 0.0;   // (grey, rosseland: the scattering share ks/(kF + ks))
    if ((gry || ros) && thermal) {
      const Real d = ux(m,IDN,k,j,i), t = iw_(m,VET_IW_TP,k,j,i);
      Real op, oe, of, os;
      if (otype == VET_OPAC_TABLE) {
        VetTableOpacities(otb, d, t, op, oe, of, os);
        VetScatterEos(otb, eox, d, t, of, os);
      } else {
        VetOpacities(otype, d, t, okp, oke, okf, oks, orr, otr, oaa, obb, op, oe, of, os);
      }
      fs = (of + os > 0.0) ? os/(of + os) : 0.0;
      if (gry) {
        chi = fmax(opac_(m,VET_OP_E,k,j,i) + fs*opac_(m,VET_OP_T,k,j,i),
                   kVetRayTauMin/dr);
      }
    }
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
        ClampCount(x.ccnt, VET_CC_YR);
      }
      if (!opac_zero_) {e += ba*e - 2.0*bf;}
    }
    Real s = e;
    if (thermal) {
      Real tg = iw_(m,VET_IW_TP,k,j,i);
      Real t2 = tg*tg;
      z += tg + opac_(m,VET_OP_P,k,j,i) + opac_(m,VET_OP_E,k,j,i);
      // rt:I (Ma et al. 2025, eq. rt:I): the comoving source rho [(kP B' - kE J') + (kF +
      // ks)(J' - I')], i.e. chi S = chi E0 + kP B - kE E0, J' = E0 and B' = a T^4 of the
      // stage (the energy row's, Sr), chi = rho (kF + ks); unclipped: kP/chi > 1 where
      // the table's Planck mean is (floor gas: kP -> kR by the mass above dfloor, S = B)
      Real xex = opac_(m,VET_OP_P,k,j,i)*ar*t2*t2 - opac_(m,VET_OP_E,k,j,i)*e;
      if (xq) {   // (iw's T is the iterate's CLW_T: IterateState)
        const Real d = ux(m,IDN,k,j,i);
        Real hf = 0.0, eg, p, cr, ct, cv;
        for (int c = 0; c < 3; ++c) hf += 0.5*SQR(wk(m,CLW_DM+c,k,j,i))/d;
        eox.ThermoAt(d, tg, eg, p, cr, ct, cv);
        xex = (wk(m,CLW_EI,k,j,i) + hf + wk(m,CLW_EP,k,j,i) - eg)/
              (hcx*wk(m,CLW_GM,k,j,i));
      }
      // mixed: Ma et al. 2025 eq. (53), rho Gamma^-3 [(kP B' - kE J') + (kF + ks)(J' -
      // I')], J' = E0' (the solve's comoving E0, eq. 72 by the moments), I' = Gamma^4 I
      // (eq. 73): the sweep's chi Gamma (S Gamma^-4 - I) with chi S the bracket's
      // emissivity eta = kP B' + (chi - kE) E0', made term by term (algebraically
      // today's E0 + X/chi)
      if (ros) {
        s = rea ? e : (1.0 - fs)*ar*t2*t2 + fs*e;
      } else if (rsrc == 4) {
        s = rea ? e : (opac_(m,VET_OP_P,k,j,i)*ar*t2*t2 +
                       (chi - opac_(m,VET_OP_E,k,j,i))*e)/chi;
      } else {
        s = rea ? e : e + xex/chi;
      }
      if (!(s > 0.0)) ClampCount(x.ccnt, VET_CC_RS);   // (counted, not silent: the start)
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
  VetRaySourceEnd(cut);
}

}  // namespace radvet
