//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file hydro_wball.cpp
//! \brief <hydro|mhd>/wb_dirs = all: the x2/x3 background cache with the validity
//! weight (BuildWBCacheAll), the shared well-balanced gravity source (AddWbGravity) on
//! Cartesian, spherical-polar and cubed-sphere grids, and the cubed-sphere seam face
//! states. See hydro_wball.hpp for the scheme.

#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "eos/eos.hpp"
#include "hydro.hpp"
#include "hydro_wball.hpp"
#include "hydro_am.hpp"
#include "rad_vet/rad_vet.hpp"

namespace hydro {

// the context's members under the names the Hydro / MHD members carry, so the shared
// bodies below read as fluid member code
#define WBALL_ALIASES \
  MeshBlockPack *pmy_pack = c.pmbp; (void) pmy_pack; \
  auto &w0 = c.w0; auto &u0 = c.u0; auto &wder = c.wder; (void) wder; \
  auto &wbq0 = c.wbq0; auto &wbq2 = c.wbq2; auto &wbq3 = c.wbq3; auto &wbw = c.wbw; \
  auto &phicc0 = c.phicc; auto &wtemp = c.wtemp; auto &pwb = c.pwb; (void) pwb; \
  auto rr = c.rr; (void) rr; \
  struct WbPhiF {DvceArray4D<Real> x1f, x2f, x3f;}; \
  WbPhiF phi0{c.phi1f, c.phi2f, c.phi3f}; \
  AmModule *pam = c.pam; (void) pam; \
  const WBOption wb_option = c.wbo; (void) wb_option; \
  const bool wb_guard_ideal = c.wbgi; \
  const bool use_wellbalance_static = c.wbs; (void) use_wellbalance_static; \
  (void) wb_guard_ideal; (void) wbq0; (void) wbq2; (void) wbq3; (void) wbw; \
  (void) phicc0; (void) wtemp; (void) phi0; (void) u0; (void) w0


//----------------------------------------------------------------------------------------
//! \fn void WbAllBuild
//! \brief the x2 and x3 local hydrostatic backgrounds of every cell whose 3-point stencil
//! lies inside the arrays (wbq2 / wbq3, the layout of wbq0) and the weights wbw(0..2)
//! (wbw(0) = 1: x1 stays the global scheme). Built once per stage, after ConsToPrim.

void WbAllBuild(WbAllCtx &c) {
  WBALL_ALIASES;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int ng = indcs.ng;
  const int n1 = indcs.nx1 + 2*ng;
  const int n2 = (indcs.nx2 > 1) ? (indcs.nx2 + 2*ng) : 1;
  const int n3 = (indcs.nx3 > 1) ? (indcs.nx3 + 2*ng) : 1;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  auto eos = c.eos;
  const WBOption wbo = wb_option;
  const bool gen = eos.IsGeneral();
  auto &w0_ = w0;
  auto &phicc = phicc0;
  auto &wt = wtemp;
  auto &ww = wbw;
  const Real phimx = c.phimax;
  auto pw = c.phiwb;
  // the validity weight's thresholds: residual ramp r0..r1, Mach ramp m0..m1, pressure
  // regulariser eta
  const Real r0 = 0.1, r1 = 0.3, m0 = 0.2, m1 = 0.5, eta = 1.0e-4;
  const bool wbgi = wb_guard_ideal;
  const Real gam = eos.gamma, gm1 = eos.gamma - 1.0;
  auto gc = c.wbg;   // (before the loop's cache view c)
  Kokkos::deep_copy(Kokkos::subview(ww, Kokkos::ALL, 0, Kokkos::ALL, Kokkos::ALL,
                                    Kokkos::ALL), 1.0);
  // one thermo evaluation per cell per stage, shared by the two walks and the
  // two weights (wbw channels 3 = the weight's pressure, 4,5,6 = the anchor's p, chi_rho,
  // chi_T); the same table values as evaluating each of them in place
  const int ith0 = indcs.is - 1, ith1 = indcs.ie + 1;
  if (gen) {
    par_for("wball_thermo", DevExeSpace(), 0, nmb1, 0, n3 - 1, 0, n2 - 1, ith0, ith1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const Real d = w0_(m,IDN,k,j,i), e = w0_(m,IEN,k,j,i);
      const Real tc = WBT(wt,m,k,j,i);
      const Real t = (tc > 0.0) ? tc : eos.Temperature(d, e);
      Real et, p, chir, chit, cv;
      eos.ThermoAt(d, t, et, p, chir, chit, cv);
      // the weight's pressure: the same table value as eos.Pressure(d,e,T)
      ww(m,3,k,j,i) = p;
    });
  }
  for (int dir = 2; dir <= 3; ++dir) {
    if (dir == 2 && n2 == 1) continue;
    if (dir == 3 && n3 == 1) continue;
    auto c = (dir == 2) ? wbq2 : wbq3;
    auto phif = (dir == 2) ? phi0.x2f : phi0.x3f;
    const int dk = (dir == 3) ? 1 : 0, dj = (dir == 2) ? 1 : 0;
    // the sweep's cells only: along dir the whole interior + ghost rows it
    // always covered; transverse and in x1 the +-1 rows the sweeps, seam faces and AM
    // read
    const int kl = (n3 > 1) ? (dk ? 1 : indcs.ks - 1) : 0;
    const int ku = (n3 > 1) ? (dk ? n3 - 2 : indcs.ke + 1) : 0;
    const int jl = dj ? 1 : indcs.js - 1, ju = dj ? n2 - 2 : indcs.je + 1;
    const int il = indcs.is - 1, iu = indcs.ie + 1;
    // general EOS: the weights first (table free: the shared pressures), then
    // the walk only where a reader can use it (w > 0 here or at a +-1 neighbour along
    // dir): the sweeps and the force read a cell's cache through w_face = min(w, w_nb),
    // the AM background only for a cell with w > 0 from its +-1 neighbours; other caches
    // stay stale
    if (gen) {
      par_for("wball_weight", DevExeSpace(), 0, nmb1, kl, ku, jl, ju, il, iu,
      KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
        const int km = k - dk, kp = k + dk, jm = j - dj, jp = j + dj;
        Real w = 1.0;
        const Real dc = w0_(m,IDN,k,j,i);
        const Real pm = ww(m,3,km,jm,i), pc = ww(m,3,k,j,i), pp = ww(m,3,kp,jp,i);
        const Real cs2 = gam*pc/dc;   // the Mach ramp only needs the order of magnitude
        Real fm = phicc(m,km,jm,i), fmh = 0.0, fph = 0.0, fp = phicc(m,kp,jp,i);
        WbRadPhi(rr, dir, m, k, j, i, fm, fmh, fph, fp);
        const Real dpr = pp - pm, dph = fp - fm;
        const Real rd = fabs(dpr + dc*dph)/
                        (dc*fabs(dph) + fabs(dpr) + eta*pc + 1.0e-300);
        const Real v2 = w0_(m,IVX,k,j,i)*w0_(m,IVX,k,j,i) +
                        w0_(m,IVY,k,j,i)*w0_(m,IVY,k,j,i) +
                        w0_(m,IVZ,k,j,i)*w0_(m,IVZ,k,j,i);
        const Real mach = sqrt(v2/fmax(cs2, 1.0e-300));
        w = WbRamp(rd, r0, r1)*WbRamp(mach, m0, m1);
        if (phimx < 1.0e299) {
          const int ia = (i > 0) ? i - 1 : 0, ib = (i < n1 - 1) ? i + 1 : n1 - 1;
          if (fmax(fmax(pw(m,km,jm,i), pw(m,k,j,i)), pw(m,kp,jp,i)) > phimx ||
              fmax(pw(m,k,j,ia), pw(m,k,j,ib)) > phimx) w = 0.0;
        }
        ww(m,dir-1,k,j,i) = w;
      });
    }
    const int ias = indcs.is, ies = indcs.ie, jas = indcs.js, jes = indcs.je;
    const int kas = indcs.ks, kes = indcs.ke;
    const bool cm = eos.wb_cellmean, iso = (wbo == WBOption::isothermal);
    const bool sp = pmy_pack->pmesh->use_spherical_polar;
    auto xv = dj ? pmy_pack->pcoord->x2v_rec : pmy_pack->pcoord->x3v;
    auto xf = dj ? pmy_pack->pcoord->xx2f : pmy_pack->pcoord->xx3f;
    par_for("wball_cache", DevExeSpace(), 0, nmb1, kl, ku, jl, ju, il, iu,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const int km = k - dk, kp = k + dk, jm = j - dj, jp = j + dj;
      if (gen && !(ww(m,dir-1,k,j,i) > 0.0 || ww(m,dir-1,km,jm,i) > 0.0 ||
                   ww(m,dir-1,kp,jp,i) > 0.0)) return;
      const Real dm = w0_(m,IDN,km,jm,i), dc = w0_(m,IDN,k,j,i), dp = w0_(m,IDN,kp,jp,i);
      const Real em = w0_(m,IEN,km,jm,i), ec = w0_(m,IEN,k,j,i), ep = w0_(m,IEN,kp,jp,i);
      Real fm = phicc(m,km,jm,i), fp = phicc(m,kp,jp,i);
      Real fmh = phif(m,k,j,i), fph = phif(m,kp,jp,i);
      const Real fc = phicc(m,k,j,i);
      WbRadPhi(rr, dir, m, k, j, i, fm, fmh, fph, fp);
      if (cm) {   // utils/wb_cellmean.hpp
        const Real d3[3] = {dm, dc, dp};
        const Real p3[3] = {gen ? ww(m,3,km,jm,i) : gm1*em, gen ? ww(m,3,k,j,i) : gm1*ec,
                            gen ? ww(m,3,kp,jp,i) : gm1*ep};
        if (!WBCellBuild(c, WBCellWidths(sp, xv, xf, m, dj ? j : k), iso, m, k, j, i, d3,
                         p3, ec, fc - fmh, fph - fc) && i >= ias && i <= ies &&
            j >= jas && j <= jes && k >= kas && k <= kes) {
          Kokkos::atomic_add(&gc(dc > 1.01*eos.dfloor ? 0 : 1), 1.0);
        }
      } else if (gen) {
        WBState s_m, s_mh, s_c, s_ph, s_p;
        WBBackgroundStencil(eos, wbo, dm, dc, dp, em, ec, ep, fm, fmh, fc, fph, fp,
                            s_m, s_mh, s_c, s_ph, s_p, WBT(wt,m,km,jm,i), WBT(wt,m,k,j,i),
                            WBT(wt,m,kp,jp,i));
        c(m,0,k,j,i) = s_m.d; c(m,1,k,j,i) = s_mh.d; c(m,2,k,j,i) = s_c.d;
        c(m,3,k,j,i) = s_ph.d; c(m,4,k,j,i) = s_p.d;
        c(m,5,k,j,i) = s_m.e; c(m,6,k,j,i) = s_mh.e; c(m,7,k,j,i) = s_c.e;
        c(m,8,k,j,i) = s_ph.e; c(m,9,k,j,i) = s_p.e;
        c(m,10,k,j,i) = s_m.p; c(m,11,k,j,i) = s_mh.p; c(m,12,k,j,i) = s_c.p;
        c(m,13,k,j,i) = s_ph.p; c(m,14,k,j,i) = s_p.p;
      } else {
        for (int var=0; var<2; ++var) {
          Real a, b, cc, d, e;
          Hydro::getWBq0(eos, wbo, var, dm, dc, dp, em, ec, ep, fm, fmh, fc, fph, fp,
                         a, b, cc, d, e, -1.0, -1.0, -1.0, false);
          c(m,5*var,k,j,i) = a; c(m,5*var+1,k,j,i) = b; c(m,5*var+2,k,j,i) = cc;
          c(m,5*var+3,k,j,i) = d; c(m,5*var+4,k,j,i) = e;
        }
        for (int q=0; q<5; ++q) c(m,10+q,k,j,i) = gm1*c(m,5+q,k,j,i);
        if (wbgi) {
          WBState s[5];
          for (int q=0; q<5; ++q) {
            s[q].d = c(m,q,k,j,i); s[q].e = c(m,5+q,k,j,i); s[q].p = c(m,10+q,k,j,i);
          }
          WBGuard(s[0], s[1], s[2], s[3], s[4]);
          for (int q=0; q<5; ++q) {
            c(m,q,k,j,i) = s[q].d; c(m,5+q,k,j,i) = s[q].e; c(m,10+q,k,j,i) = s[q].p;
          }
        }
      }
      // wb_guard (WBSteep): the active cells whose walk it flattened (CLEAN FALLBACK)
      Real q[15];
      for (int n = 0; n < 15; ++n) q[n] = c(m,n,k,j,i);
      if (!cm && WBSteep(q) && i >= ias && i <= ies && j >= jas && j <= jes && k >= kas &&
          k <= kes) {
        Kokkos::atomic_add(&gc(q[2] > 1.01*eos.dfloor ? 0 : 1), 1.0);
      }
      for (int n = 0; n < 15; ++n) c(m,n,k,j,i) = q[n];
      if (gen) return;   // the weight is already stored
      // the validity weight of this cell in this direction
      Real w = 1.0;
      Real pm, pc, pp, cs2;
      pm = gm1*em; pc = gm1*ec; pp = gm1*ep; cs2 = gam*pc/dc;
      const Real dpr = pp - pm, dph = fp - fm;
      const Real rd = fabs(dpr + dc*dph)/(dc*fabs(dph) + fabs(dpr) + eta*pc + 1.0e-300);
      const Real v2 = w0_(m,IVX,k,j,i)*w0_(m,IVX,k,j,i) +
                      w0_(m,IVY,k,j,i)*w0_(m,IVY,k,j,i) +
                      w0_(m,IVZ,k,j,i)*w0_(m,IVZ,k,j,i);
      const Real mach = sqrt(v2/fmax(cs2, 1.0e-300));
      w = WbRamp(rd, r0, r1)*WbRamp(mach, m0, m1);
      // no WB above wb_phimax (dhj Roche: the L1 equipotential), measured on phiwb;
      // x1 neighbours too, since the AM background reads their wbq0
      if (phimx < 1.0e299) {
        const int ia = (i > 0) ? i - 1 : 0, ib = (i < n1 - 1) ? i + 1 : n1 - 1;
        if (fmax(fmax(pw(m,km,jm,i), pw(m,k,j,i)), pw(m,kp,jp,i)) > phimx ||
            fmax(pw(m,k,j,ia), pw(m,k,j,ib)) > phimx) w = 0.0;
      }
      ww(m,dir-1,k,j,i) = w;
    });
    if (!cm) continue;
    // the states of the cells a sweep takes them from (w > 0; there the neighbours'
    // profiles are built too)
    const int nx = (ng > 2) ? 1 : 0;
    par_for("wball_state", DevExeSpace(), 0, nmb1, kl + dk*nx, ku - dk*nx, jl + dj*nx,
            ju - dj*nx, il, iu,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      if (!(ww(m,dir-1,k,j,i) > 0.0)) return;
      const WBNear nb = (nx > 0) ? WBNear() : WBNeighbours(phicc, phif, rr, sp, xv, xf,
                                                          iso, dir, m, k, j, i);
      Real d3[3], p3[3], e3[3];
      for (int q=0; q<3; ++q) {
        const int kq = k + (q - 1)*dk, jq = j + (q - 1)*dj;
        d3[q] = w0_(m,IDN,kq,jq,i);
        e3[q] = w0_(m,IEN,kq,jq,i);
        p3[q] = gen ? ww(m,3,kq,jq,i) : gm1*e3[q];
      }
      WBCellStates(c, WBCellWidths(sp, xv, xf, m, dj ? j : k), m, k, j, i, dk, dj, 0,
                   nx > 0, d3, p3, e3, nb, 0);
    });
  }
}

//----------------------------------------------------------------------------------------
//! \fn DvceArray5D<Real> WbRadRef
//! \brief <rad_vet>/force_reference = wb_level, once set: its reference
//! (WbRadPhi)

DvceArray5D<Real> WbRadRef(MeshBlockPack *pp) {
  const radvet::RadiationVet *pr = pp->pradvet;
  return (pr != nullptr && pr->fref_lvl && pr->cln_fref_set) ?
         pr->cln_fref : DvceArray5D<Real>();
}

bool WbRadRefLevels(MeshBlockPack *pp) {
  const radvet::RadiationVet *pr = pp->pradvet;
  return (pr != nullptr && pr->fref_lvl_phi);
}

//----------------------------------------------------------------------------------------
//! \fn void WbAllGravity
//! \brief the shared well-balanced gravitational MOMENTUM source of <hydro>/wb_dirs =
//! all, the face-sum form of hydro_wball.hpp (Cartesian: A/V = 1/dx). x2, x3 always;
//! x1 (wbq0, w = 1, the pgen's own fg form) when with_x1. wb_dirs = x1 (no x2/x3 caches):
//! x1 alone, the lateral potential force the caller's. The energy is the caller's
//! (etotgrav, or its own v.(-rho grad Phi)). Reads the caches of THIS stage: call it
//! from the user source of the stage whose fluxes built them.

void WbAllGravity(WbAllCtx &c, const Real bdt, const bool with_x1) {
  WBALL_ALIASES;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  const bool x2 = c.lat && (indcs.nx2 > 1), x3 = c.lat && (indcs.nx3 > 1);
  auto u0_ = u0;
  auto w0_ = w0;
  auto c1 = wbq0, c2 = wbq2, c3 = wbq3;
  auto ww = wbw;
  auto phicc = phicc0;
  auto f2 = phi0.x2f, f3 = phi0.x3f;
  auto &size = pmy_pack->pmb->mb_size;
  const int n2 = (indcs.nx2 > 1) ? (indcs.nx2 + 2*indcs.ng) : 1;
  const int n3 = (indcs.nx3 > 1) ? (indcs.nx3 + 2*indcs.ng) : 1;
  const bool am = c.lat && (pam != nullptr) && pam->am_transport &&
                  (pmy_pack->pmesh->use_cubed_sphere ||
                   pmy_pack->pmesh->use_spherical_polar);
  if (am) WbAllAmBackground(c);
  auto amu = *c.wbam_u;
  if (pmy_pack->pmesh->use_cubed_sphere) {
    // the cubed sphere: the face-sum form on the covariant (e_xi, e_eta) components, the
    // angular faces carrying their own sin factor exactly as the flux conversion
    // (GnomonicEquiangleFluxX2/X3) and the coordinate source x_ov_rD / y_ov_rC take it:
    // S_a = [A+ s+ (p_bg,+ - p_c) - A- s- (p_bg,- - p_c)]/V (+ the linearised analytic
    // part with the same weights)
    auto vol = pmy_pack->pcoord->volume;
    auto a1 = pmy_pack->pcoord->area.x1f, a2 = pmy_pack->pcoord->area.x2f;
    auto a3 = pmy_pack->pcoord->area.x3f;
    auto sx = pmy_pack->pcoord->sin_face_xi, se = pmy_pack->pcoord->sin_face_eta;
    par_for("wball_grav_cs", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const Real d = w0_(m,IDN,k,j,i);
      const Real phc = phicc(m,k,j,i);
      const Real iv = 1.0/vol(m,k,j,i);
      auto rp = [&](const int c) {return (rr.extent_int(0) > 0) ? rr(m,c,k,j,i) : 0.0;};
      if (with_x1) {
        const Real pc = c1(m,12,k,j,i);
        u0_(m,IM1,k,j,i) += bdt*iv*(a1(m,k,j,i+1)*(c1(m,13,k,j,i) - pc) +
                                    a1(m,k,j,i)*(pc - c1(m,11,k,j,i)));
      }
      if (x2) {
        const Real pc = c2(m,12,k,j,i);
        const Real wc = ww(m,1,k,j,i);
        const int jp = (j + 1 > n2 - 1) ? n2 - 1 : j + 1;
        const Real wp = fmin(wc, ww(m,1,k,jp,i)), wm = fmin(wc, ww(m,1,k,j-1,i));
        const Real sp = wp*(c2(m,13,k,j,i) - pc) +
                        (1.0 - wp)*(-d*(f2(m,k,j+1,i) - phc - rp(6)));
        const Real sm = wm*(c2(m,11,k,j,i) - pc) +
                        (1.0 - wm)*(-d*(f2(m,k,j,i) - (phc - rp(5))));
        u0_(m,IM2,k,j,i) += bdt*iv*(a2(m,k,j+1,i)*sx(m,k,j+1)*sp -
                                    a2(m,k,j,i)*sx(m,k,j)*sm);
      }
      if (x3) {
        const Real pc = c3(m,12,k,j,i);
        const Real wc = ww(m,2,k,j,i);
        const int kp = (k + 1 > n3 - 1) ? n3 - 1 : k + 1;
        const Real wp = fmin(wc, ww(m,2,kp,j,i)), wm = fmin(wc, ww(m,2,k-1,j,i));
        const Real sp = wp*(c3(m,13,k,j,i) - pc) +
                        (1.0 - wp)*(-d*(f3(m,k+1,j,i) - phc - rp(8)));
        const Real sm = wm*(c3(m,11,k,j,i) - pc) +
                        (1.0 - wm)*(-d*(f3(m,k,j,i) - (phc - rp(7))));
        u0_(m,IM3,k,j,i) += bdt*iv*(a3(m,k+1,j,i)*se(m,k+1,j)*sp -
                                    a3(m,k,j,i)*se(m,k,j)*sm);
      }
      if (am) {   // minus the AM correction of the background fluxes, x the cell weight
        const Real wa = fmin(ww(m,1,k,j,i), ww(m,2,k,j,i));
        u0_(m,IM2,k,j,i) -= bdt*wa*amu(m,IM2,k,j,i);
        u0_(m,IM3,k,j,i) -= bdt*wa*amu(m,IM3,k,j,i);
      }
    });
    return;
  }
  if (pmy_pack->pmesh->use_spherical_polar) {
    // the face-sum form with the sp areas: S_d = [A+ s+ - A- s-]/V, s = w (p_bg,f - p_c)
    // + (1 - w)(-rho (Phi_f - Phi_c)); the sp coordinate source adds p_c (A+ - A-)/V
    // (x_ov_rD, z_ov_rE), so a background state balances to round-off
    auto vol = pmy_pack->pcoord->volume;
    auto a1 = pmy_pack->pcoord->area.x1f, a2 = pmy_pack->pcoord->area.x2f;
    auto a3 = pmy_pack->pcoord->area.x3f;
    par_for("wball_grav_sp", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const Real d = w0_(m,IDN,k,j,i);
      const Real phc = phicc(m,k,j,i);
      const Real iv = 1.0/vol(m,k,j,i);
      auto rp = [&](const int c) {return (rr.extent_int(0) > 0) ? rr(m,c,k,j,i) : 0.0;};
      if (with_x1) {
        const Real pc = c1(m,12,k,j,i);
        u0_(m,IM1,k,j,i) += bdt*iv*(a1(m,k,j,i+1)*(c1(m,13,k,j,i) - pc) +
                                    a1(m,k,j,i)*(pc - c1(m,11,k,j,i)));
      }
      if (x2) {
        const Real pc = c2(m,12,k,j,i);
        const Real wc = ww(m,1,k,j,i);
        const int jp = (j + 1 > n2 - 1) ? n2 - 1 : j + 1;
        const Real wp = fmin(wc, ww(m,1,k,jp,i)), wm = fmin(wc, ww(m,1,k,j-1,i));
        const Real sp = wp*(c2(m,13,k,j,i) - pc) +
                        (1.0 - wp)*(-d*(f2(m,k,j+1,i) - phc - rp(6)));
        const Real sm = wm*(c2(m,11,k,j,i) - pc) +
                        (1.0 - wm)*(-d*(f2(m,k,j,i) - (phc - rp(5))));
        u0_(m,IM2,k,j,i) += bdt*iv*(a2(m,k,j+1,i)*sp - a2(m,k,j,i)*sm);
      }
      if (x3) {
        const Real pc = c3(m,12,k,j,i);
        const Real wc = ww(m,2,k,j,i);
        const int kp = (k + 1 > n3 - 1) ? n3 - 1 : k + 1;
        const Real wp = fmin(wc, ww(m,2,kp,j,i)), wm = fmin(wc, ww(m,2,k-1,j,i));
        const Real sp = wp*(c3(m,13,k,j,i) - pc) +
                        (1.0 - wp)*(-d*(f3(m,k+1,j,i) - phc - rp(8)));
        const Real sm = wm*(c3(m,11,k,j,i) - pc) +
                        (1.0 - wm)*(-d*(f3(m,k,j,i) - (phc - rp(7))));
        u0_(m,IM3,k,j,i) += bdt*iv*(a3(m,k+1,j,i)*sp - a3(m,k,j,i)*sm);
      }
      if (am) {
        const Real wa = x3 ? fmin(ww(m,1,k,j,i), ww(m,2,k,j,i)) : ww(m,1,k,j,i);
        u0_(m,IM2,k,j,i) -= bdt*wa*amu(m,IM2,k,j,i);
        u0_(m,IM3,k,j,i) -= bdt*wa*amu(m,IM3,k,j,i);
      }
    });
    return;
  }
  auto dx1a = pmy_pack->pcoord->dx1;   // (a stretched Cartesian x1: its widths)
  const bool str1 = pmy_pack->pmesh->cart_str1;
  par_for("wball_grav", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real d = w0_(m,IDN,k,j,i);
    const Real phc = phicc(m,k,j,i);
    auto rp = [&](const int c) {return (rr.extent_int(0) > 0) ? rr(m,c,k,j,i) : 0.0;};
    if (with_x1) {
      // x1: the global scheme, (p_bg,i+1/2 - p_bg,i-1/2)/dx1
      u0_(m,IM1,k,j,i) += bdt*(c1(m,13,k,j,i) - c1(m,11,k,j,i))/
                          (str1 ? dx1a(m,k,j,i) : size.d_view(m).dx1);
    }
    if (x2) {
      const Real pc = c2(m,12,k,j,i);
      const Real wc = ww(m,1,k,j,i);
      const int jp = (j + 1 > n2 - 1) ? n2 - 1 : j + 1;
      const Real wp = fmin(wc, ww(m,1,k,jp,i)), wm = fmin(wc, ww(m,1,k,j-1,i));
      const Real sp = wp*(c2(m,13,k,j,i) - pc) +
                      (1.0 - wp)*(-d*(f2(m,k,j+1,i) - phc - rp(6)));
      const Real sm = wm*(c2(m,11,k,j,i) - pc) +
                      (1.0 - wm)*(-d*(f2(m,k,j,i) - (phc - rp(5))));
      u0_(m,IM2,k,j,i) += bdt*(sp - sm)/size.d_view(m).dx2;
    }
    if (x3) {
      const Real pc = c3(m,12,k,j,i);
      const Real wc = ww(m,2,k,j,i);
      const int kp = (k + 1 > n3 - 1) ? n3 - 1 : k + 1;
      const Real wp = fmin(wc, ww(m,2,kp,j,i)), wm = fmin(wc, ww(m,2,k-1,j,i));
      const Real sp = wp*(c3(m,13,k,j,i) - pc) +
                      (1.0 - wp)*(-d*(f3(m,k+1,j,i) - phc - rp(8)));
      const Real sm = wm*(c3(m,11,k,j,i) - pc) +
                      (1.0 - wm)*(-d*(f3(m,k,j,i) - (phc - rp(7))));
      u0_(m,IM3,k,j,i) += bdt*(sp - sm)/size.d_view(m).dx3;
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn void WbAllAmBackground
//! \brief <hydro>/am_transport (or am_vector) corrects the zonal momentum update of the
//! ACTUAL fluxes by T_cons - T_code (hydro_am.hpp). For a background state the fluxes are
//! the background face pressures, and that correction is a part of the discrete pressure
//! force the WB source must cancel. Here: the background momentum fluxes of every face
//! (the mean of the two cells' walked face pressures; cs: on the covariant face basis,
//! p sin on the normal component), a static copy of w0 (v = 0), and AmTransportProbe on
//! them (bdt = 1) into wbam_u. AddWbGravity subtracts it (x the cell weight).

void WbAllAmBackground(WbAllCtx &c) {
  WBALL_ALIASES;
  DvceFaceFld5D<Real> *&wbam_f = *c.wbam_f;
  DvceArray5D<Real> &wbam_u = *c.wbam_u, &wbam_w = *c.wbam_w;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  const bool cs = pmy_pack->pmesh->use_cubed_sphere;
  const bool x3 = (indcs.nx3 > 1);
  if (wbam_f == nullptr) {
    const int n1 = indcs.nx1 + 2*indcs.ng;
    const int n2 = (indcs.nx2 > 1) ? (indcs.nx2 + 2*indcs.ng) : 1;
    const int n3 = (indcs.nx3 > 1) ? (indcs.nx3 + 2*indcs.ng) : 1;
    const int nv = u0.extent_int(1);
    wbam_f = new DvceFaceFld5D<Real>("wbam_f", nmb1 + 1, nv, n3, n2, n1);
    wbam_u = DvceArray5D<Real>("wbam_u", nmb1 + 1, nv, n3, n2, n1);
    wbam_w = DvceArray5D<Real>("wbam_w", nmb1 + 1, w0.extent_int(1), n3, n2, n1);
  }
  Kokkos::deep_copy(wbam_u, 0.0);
  Kokkos::deep_copy(wbam_f->x1f, 0.0);
  Kokkos::deep_copy(wbam_f->x2f, 0.0);
  if (x3) Kokkos::deep_copy(wbam_f->x3f, 0.0);
  Kokkos::deep_copy(wbam_w, w0);
  auto ws = wbam_w;
  const int n1 = indcs.nx1 + 2*indcs.ng;
  const int n2 = (indcs.nx2 > 1) ? (indcs.nx2 + 2*indcs.ng) : 1;
  const int n3 = (indcs.nx3 > 1) ? (indcs.nx3 + 2*indcs.ng) : 1;
  par_for("wbam_static", DevExeSpace(), 0, nmb1, 0, n3 - 1, 0, n2 - 1, 0, n1 - 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    ws(m,IVX,k,j,i) = 0.0; ws(m,IVY,k,j,i) = 0.0; ws(m,IVZ,k,j,i) = 0.0;
  });
  auto c1 = wbq0, c2 = wbq2, c3 = wbq3;
  auto f1 = wbam_f->x1f, f2 = wbam_f->x2f, f3 = wbam_f->x3f;
  auto sx = pmy_pack->pcoord->sin_face_xi, se = pmy_pack->pcoord->sin_face_eta;
  par_for("wbam_f1", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie+1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    f1(m,IM1,k,j,i) = 0.5*(c1(m,13,k,j,i-1) + c1(m,11,k,j,i));
  });
  par_for("wbam_f2", DevExeSpace(), 0, nmb1, ks, ke, js, je+1, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real p = 0.5*(c2(m,13,k,j-1,i) + c2(m,11,k,j,i));
    f2(m,IM2,k,j,i) = cs ? p*sx(m,k,j) : p;
  });
  if (x3) {
    par_for("wbam_f3", DevExeSpace(), 0, nmb1, ks, ke+1, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const Real p = 0.5*(c3(m,13,k-1,j,i) + c3(m,11,k,j,i));
      f3(m,IM3,k,j,i) = cs ? p*se(m,k,j) : p;
    });
  }
  AmFluid fl{wbam_u, wbam_u, wbam_w, wder, DvceArray5D<Real>(), *wbam_f, c.eos,
             false, use_wellbalance_static, pwb};
  pam->AmTransportProbe(fl, &wbw);
}

//----------------------------------------------------------------------------------------
//! \fn void WbAllSeamFaces
//! \brief the cs shared-seam face states (Hydro/MHD::CsSeamFaceStates) under wb_dirs =
//! all: each edge cell's own face state is the one the sweep forms (WbAllPLM: the WB
//! deviation blended with the plain PLM already in fs by the face weight), density and
//! energy (and the derived pressure of a general EOS, record slot nvh + IDPR). Rows
//! ia..ib.

void WbAllSeamFaces(WbAllCtx &c, DvceFaceFld5D<Real> &fs, const int nvh, const int nder,
                    const bool wrho, const int ia, const int ib) {
  WBALL_ALIASES;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int js = indcs.js, je = indcs.je, ks = indcs.ks, ke = indcs.ke;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  auto f2 = fs.x2f, f3 = fs.x3f;
  auto q_ = w0, qd_ = wder;
  auto c2 = wbq2, c3 = wbq3, ww = wbw;
  const bool cm = c.eos.wb_cellmean;
  auto &size = pmy_pack->pmb->mb_size;
  par_for("cs_seamfs_wb2", DevExeSpace(), 0, nmb1, ks, ke, 0, 1, ia, ib,
  KOKKOS_LAMBDA(const int m, const int k, const int sd, const int i) {
    const bool lo = (sd == 0);
    if (lo && !(size.d_view(m).x2min <= -1.0 + 1.0e-12)) return;
    if (!lo && !(size.d_view(m).x2max >= 1.0 - 1.0e-12)) return;
    const int jc = lo ? js : je, jf = lo ? js : je+1, jn = lo ? jc - 1 : jc + 1;
    const Real w = fmin(ww(m,1,k,jc,i), ww(m,1,k,jn,i));
    for (int n = 0; n < 2; ++n) {
      const int nv = (n == 0) ? IDN : IEN;
      if (nv == IDN && !wrho) continue;
      f2(m,nv,k,jf,i) = WbSeamBlend(q_(m,nv,k,jc-1,i), q_(m,nv,k,jc,i), q_(m,nv,k,jc+1,i),
                                    c2, (nv == IEN) ? WBVar::wb_eint : WBVar::wb_dens,
                                    m, k, jc, i, lo, w, f2(m,nv,k,jf,i), cm);
    }
    if (nder > 0) {
      f2(m,nvh+IDPR,k,jf,i) = WbSeamBlend(qd_(m,IDPR,k,jc-1,i), qd_(m,IDPR,k,jc,i),
                                          qd_(m,IDPR,k,jc+1,i), c2, WBVar::wb_pres,
                                          m, k, jc, i, lo, w, f2(m,nvh+IDPR,k,jf,i), cm);
    }
  });
  par_for("cs_seamfs_wb3", DevExeSpace(), 0, nmb1, 0, 1, js, je, ia, ib,
  KOKKOS_LAMBDA(const int m, const int sd, const int j, const int i) {
    const bool lo = (sd == 0);
    if (lo && !(size.d_view(m).x3min <= -1.0 + 1.0e-12)) return;
    if (!lo && !(size.d_view(m).x3max >= 1.0 - 1.0e-12)) return;
    const int kc = lo ? ks : ke, kf = lo ? ks : ke+1, kn = lo ? kc - 1 : kc + 1;
    const Real w = fmin(ww(m,2,kc,j,i), ww(m,2,kn,j,i));
    for (int n = 0; n < 2; ++n) {
      const int nv = (n == 0) ? IDN : IEN;
      if (nv == IDN && !wrho) continue;
      f3(m,nv,kf,j,i) = WbSeamBlend(q_(m,nv,kc-1,j,i), q_(m,nv,kc,j,i), q_(m,nv,kc+1,j,i),
                                    c3, (nv == IEN) ? WBVar::wb_eint : WBVar::wb_dens,
                                    m, kc, j, i, lo, w, f3(m,nv,kf,j,i), cm);
    }
    if (nder > 0) {
      f3(m,nvh+IDPR,kf,j,i) = WbSeamBlend(qd_(m,IDPR,kc-1,j,i), qd_(m,IDPR,kc,j,i),
                                          qd_(m,IDPR,kc+1,j,i), c3, WBVar::wb_pres,
                                          m, kc, j, i, lo, w, f3(m,nvh+IDPR,kf,j,i), cm);
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn WbAllCtx Hydro::WbCtx
//! \brief the fluid-independent view of this Hydro for the shared wb_dirs = all routines

WbAllCtx Hydro::WbCtx() {
  WbAllCtx c;
  c.pmbp = pmy_pack; c.eos = peos->eos_data; c.wbo = wb_option;
  c.wbgi = wb_guard_ideal; c.wbs = use_wellbalance_static;
  c.w0 = w0; c.u0 = u0; c.wder = wder; c.wbq0 = wbq0; c.wbq2 = wbq2; c.wbq3 = wbq3;
  c.wbg = wbg_cnt;
  c.wbw = wbw; c.phicc = phicc0; c.wtemp = wtemp; c.pwb = pwb;
  c.phi1f = phi0.x1f; c.phi2f = phi0.x2f; c.phi3f = phi0.x3f; c.pam = pam;
  c.wbam_u = &wbam_u; c.wbam_w = &wbam_w; c.wbam_f = &wbam_f;
  c.phimax = wb_phimax; c.phiwb = phicc_wb; c.rr = WbRadRef(pmy_pack); c.lat = wb_all;
  return c;
}
//----------------------------------------------------------------------------------------
//! \fn void Hydro::BuildWBCacheAll
//! \brief the x2/x3 background caches and weights (WbAllBuild)

void Hydro::BuildWBCacheAll() {
  WbAllCtx c = WbCtx();
  WbAllBuild(c);
}

//----------------------------------------------------------------------------------------
//! \fn void Hydro::AddWbGravity
//! \brief the well-balanced gravitational momentum source (WbAllGravity)

void Hydro::AddWbGravity(const Real bdt, const bool with_x1) {
  WbAllCtx c = WbCtx(); WbAllGravity(c, bdt, with_x1);
}

}  // namespace hydro
