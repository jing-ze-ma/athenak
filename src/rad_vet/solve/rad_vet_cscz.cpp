//========================================================================================
// AthenaK astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_cscz.cpp
//! \brief <rad_vet>/csc_zones (FELIM3 stage C2, read only when named; needs csc): the
//! mesh is split once, at the first solve, into the DOM zone, whose state is C1's
//! intensities (rays/sc_csc.cpp), and the MOM zone, the staggered E rows with no thin
//! share (w = 0) and F = F^H per face (the F solve without dissipation).  DOM where the
//! rays' cell measure g exceeds closure_w_c0 (w_c > 0) and tau_c = chi_T V/A_x1 <
//! csc_tau_s.
//!  - Interface face (MOM cell m, DOM cell q): one-sided, J+ = c h+-_f E_m out of m (the
//!    rays' half range: w = 1 with q's share 0), no momentum state (its F^H share of m
//!    undone); m's gas takes the half-cell force h A/V (D_nn E_m nu - T_face.nu).
//!  - G: the DOM outflow into m of the last step (exact buffer), m's esrc.
//!  - DOM gas: frozen in C2, as in C1 (absorption booked).
//! Per step: energy and momentum ledgers (CSCZ budget): residual of the MOM radiation
//! (E, face momenta of MOM-MOM faces) + gas against esrc, the interface and the physical
//! faces.
//!
//!  called from: rad_vet_tasks.cpp (StageSolve), solve/rad_vet_solver.cpp
//!  calls into: grid/rad_vet_bvals.cpp

#include <cstdio>
#include <string>
#include <utility>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/grid/rad_vet_reduce.hpp"
#include "utils/repro_sum.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscZones
//! \brief once per run: what C2 covers (named FATAL otherwise); the fixed zones from
//! the first closure (a restart: the file's)

void RadiationVet::CscZones() {
  std::string lack;
  if (cln_consist) lack += " closure_consistency = true (no bracket);";
  if (cln_fcone) lack += " flux_cone = true;";
  if (esrc_on) lack += " a problem's esrc (it carries G);";
  if (force_ref != VET_FREF_NONE) lack += " force_reference;";
  if (!lack.empty()) RadVetFatal("<rad_vet>/csc_zones: C2 does not cover" + lack);
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack;
  const int c3 = u0.extent_int(2), c2 = u0.extent_int(3), c1 = u0.extent_int(4);
  Kokkos::realloc(esrc, nmb, c3, c2, c1);
  esrc_on = true;
  auto z = cscz_z;
  const Real c0 = cln_c0, ts = cscz_taus;
  if (cscz_z.extent_int(0) != nmb) {
    Kokkos::realloc(cscz_z, nmb, 5, c3, c2, c1);
    z = cscz_z;
    const SolveArgs *px = DevArgs(MakeArgs(), 0);
    SolveFor("cscz_zone", nmb - 1, id.ks, id.ke, id.js, id.je, id.is, id.ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const SolveArgs &x = *px;
      const Real tau = x.op(m,VET_OP_T,k,j,i)/DivW(x, 0, m, k, j, i, 0);
      z(m,0,k,j,i) = (ThinG(x, 0, m, k, j, i, k, j, i) > c0 && tau < ts) ? 1.0 : 0.0;
    });
  }
  GhostFill(cscz_z, 0, 1);
  const int nf = MakeArgs().nf;
  const auto n = GlobalSums(pmy_pack, "cscz_count", 2,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &s0, Real &s1) {
    s0 += z(m,0,k,j,i);
    for (int d = 0; d < nf; ++d) {
      s1 += (z(m,0,k,j,i) != z(m,0,k-(d == 2),j-(d == 1),i-(d == 0))) ? 1.0 : 0.0;
    }
  });
  if (global_variable::my_rank == 0) {
    std::printf("<rad_vet> csc_zones: %.0f DOM cells (g > %.3g, tau_c < %.3g), %.0f "
                "interface faces (lower faces)\n", n[0], c0, ts, n[1]);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscZFaces
//! \brief end of FaceCoefficients: w = 0 (MOM), an interface face w = 1 with the DOM
//! side's half range 0: its energy flux is c h+-_f E_m of the MOM cell alone

void RadiationVet::CscZFaces() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nf = MakeArgs().nf;
  auto z = cscz_z;
  for (int dir = 0; dir < nf; ++dir) {
    auto fc = (dir == 0) ? cln_fc1 : ((dir == 1) ? cln_fc2 : cln_fc3);
    const int di = (dir == 0), dj = (dir == 1), dk = (dir == 2);
    SolveFor("cscz_faces", pmy_pack->nmb_thispack - 1, id.ks, id.ke+dk, id.js, id.je+dj,
             id.is, id.ie+di,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const Real zl = z(m,0,k-dk,j-dj,i-di), zr = z(m,0,k,j,i);
      fc(m,CLF_W,k,j,i) = (zl != zr) ? 1.0 : 0.0;
      if (zl > zr) fc(m,CLF_HP,k,j,i) = 0.0;
      if (zr > zl) fc(m,CLF_HM,k,j,i) = 0.0;
    });
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscZBefore
//! \brief after the stage closure: the zones (first solve of a run); at a new step
//! start, the G buffer (the last DOM step's outflow) as esrc of the MOM cells (a retry
//! keeps it: dt_retry restores esrc); the gas, radiation and face momenta at the solve
//! start (ledger, DOM gas)

void RadiationVet::CscZBefore() {
  if (cscz_t == -1.0) CscZones();
  auto &id = pmy_pack->pmesh->mb_indcs;
  if (pmy_pack->pmesh->time > cscz_t) {
    auto z = cscz_z;
    auto es = esrc;
    const Real cl = c_light;
    par_for("cscz_esrc", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke,
            id.js, id.je, id.is, id.ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      es(m,k,j,i) = (z(m,0,k,j,i) > 0.0) ? 0.0 : cl*z(m,1,k,j,i);
    });
    cscz_t = pmy_pack->pmesh->time;
  }
  FluidRef fl = FluidRef::Get(pmy_pack);
  for (auto &a : {std::make_pair(&cscz_u, fl.u0), std::make_pair(&cscz_r, u0)}) {
    if (!a.first->is_allocated()) {
      Kokkos::realloc(*a.first, a.second.extent_int(0), a.second.extent_int(1),
                      a.second.extent_int(2), a.second.extent_int(3),
                      a.second.extent_int(4));
    }
    Kokkos::deep_copy(DevExeSpace(), *a.first, a.second);
  }
  const DvceArray4D<Real> f0[3] = {f0x1, f0x2, f0x3};
  for (int d = 0; d < MakeArgs().nf; ++d) {
    if (!cscz_f[d].is_allocated()) {
      Kokkos::realloc(cscz_f[d], f0[d].extent_int(0), f0[d].extent_int(1),
                      f0[d].extent_int(2), f0[d].extent_int(3));
    }
    Kokkos::deep_copy(DevExeSpace(), cscz_f[d], f0[d]);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscZAfter
//! \brief after the write-back: a DOM cell's gas and radiation back to the solve start
//! (C2 until C1's zone sweep: the DOM is frozen, J+ booked as its inflow); a MOM cell's
//! interface faces: m's share of their F^H term undone, the half-cell force
//! h A/V D_nn E_m nu (its work paid by E_m); the ledgers

void RadiationVet::CscZAfter() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, js = id.js, ks = id.ks;
  const int nx1 = id.nx1, nx2 = id.nx2, nx3 = id.nx3, nkji = nx3*nx2*nx1;
  SolveArgs x = MakeArgs(), xh = x;
  xh.hi = cln_split;   // (the write-back's face terms: stored F^H and CLF_PT)
  xh.fs = true;
  xh.fa = true;
  const SolveArgs *px = DevArgs(x, 0), *pxh = DevArgs(xh, 1);
  FluidRef fl = FluidRef::Get(pmy_pack);
  auto uh = fl.u0, ug = cscz_u, ur = cscz_r, u0_ = u0, z = cscz_z;
  auto es = esrc;
  const DvceArray4D<Real> fn[3] = {f0x1, f0x2, f0x3};
  const DvceArray4D<Real> fo[3] = {cscz_f[0], cscz_f[1], cscz_f[2]};
  const int nu = uh.extent_int(1), nr = u0.extent_int(1);
  const Real h = dt_sub, ci2 = 1.0/(c_light*c_light);
  // s: 0 energy residual, 1..3 momentum residuals, 4 J+ out, 5 G in, 6 the scale
  // sum V (E + IEN), 7 sum V |p| (gas + MOM faces), 8 the half-cell work, 9 cells where
  // E was short of it
  constexpr int NS = 10;
  repro::ReproVal<NS> v;
  Kokkos::parallel_reduce("cscz_after", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          pmy_pack->nmb_thispack*nkji),
  KOKKOS_LAMBDA(const int idx, repro::ReproVal<NS> &a) {
    const SolveArgs &x = *px, &xh = *pxh;
    int t = idx;
    const int i = t % nx1 + is;
    t /= nx1;
    const int j = t % nx2 + js;
    t /= nx2;
    const int k = t % nx3 + ks;
    const int m = t/nx3;
    if (z(m,0,k,j,i) > 0.0) {   // DOM: back to the solve start
      for (int n = 0; n < nu; ++n) uh(m,n,k,j,i) = ug(m,n,k,j,i);
      for (int n = 0; n < nr; ++n) u0_(m,n,k,j,i) = ur(m,n,k,j,i);
      return;
    }
    const Real vol = CellVolume(x, m, k, j, i), e = x.w(m,CLW_X,k,j,i);
    Real re = -h*vol*es(m,k,j,i);
    Real dp[3] = {0.0, 0.0, 0.0}, rp[3] = {0.0, 0.0, 0.0}, jo = 0.0;
    for (int n = 0; n < x.nf; ++n) {
      const int dk = (n == 2), dj = (n == 1), di = (n == 0);
      Real cf[2], wf[2];
      FaceMomentumChange<true>(xh, CLW_X, n, m, k, j, i, nullptr, cf, wf);
      for (int s = 0; s < 2; ++s) {
        const int kf = k + s*dk, jf = j + s*dj, iff = i + s*di;
        const Real nu_ = s ? 1.0 : -1.0, aw = DivW(x, n, m, k, j, i, s);
        const bool bf = IsBoundaryFace(x, n, m, kf, jf, iff);
        const bool itf = !bf && z(m,0,k+(2*s-1)*dk,j+(2*s-1)*dj,i+(2*s-1)*di) > 0.0;
        if (!bf && !itf) continue;
        // energy out of m through the face (physical: the boundary's net flux)
        const Real o = h*aw*nu_*FaceFlux(x, CLW_X, n, m, kf, jf, iff, true)*vol;
        re += o;
        const Real st = h*aw*nu_*FaceDnn(x, n, m, kf, jf, iff, k, j, i)*e;
        if (itf) {   // no momentum state: m's F^H share undone, the half-cell force
          jo += o;
          dp[n] += st - cf[s];
        } else {     // a wall's book: its stress and the boundary flux's absorption
          rp[n] -= vol*(cf[s] - st);
        }
      }
      // the lower face's momentum, MOM-MOM faces only (each inner face once)
      if (!IsBoundaryFace(x, n, m, k, j, i) && !(z(m,0,k-dk,j-dj,i-di) > 0.0)) {
        const Real vf = 0.5*(vol + CellVolume(x, m, k-dk, j-dj, i-di));
        rp[n] += vf*(fn[n](m,k,j,i) - fo[n](m,k,j,i))*ci2;
        a.s[7].Add(vf*fabs(fn[n](m,k,j,i))*ci2);
      }
    }
    // the half-cell force on the gas; its work at the solved velocity paid by m's E (by
    // the gas eint where E is short: counted)
    Real wk = 0.0;
    for (int n = 0; n < 3; ++n) {
      wk += (uh(m,IM1+n,k,j,i) + 0.5*dp[n])*dp[n]/uh(m,IDN,k,j,i);
      if (!x.vzero) uh(m,IM1+n,k,j,i) += dp[n];
      rp[n] += vol*(uh(m,IM1+n,k,j,i) - ug(m,IM1+n,k,j,i));
      a.s[7].Add(vol*fabs(uh(m,IM1+n,k,j,i)));
    }
    if (x.vzero) wk = 0.0;
    if (wk <= u0_(m,VET_E,k,j,i)) {
      u0_(m,VET_E,k,j,i) -= wk;
      uh(m,IEN,k,j,i) += wk;
    } else {
      a.s[9].Add(1.0);
    }
    re += vol*(uh(m,IEN,k,j,i) - ug(m,IEN,k,j,i) + u0_(m,VET_E,k,j,i) -
               ur(m,VET_E,k,j,i));
    a.s[0].Add(re);
    for (int n = 0; n < 3; ++n) a.s[1+n].Add(rp[n]);
    a.s[4].Add(jo);
    a.s[5].Add(h*vol*es(m,k,j,i));
    a.s[6].Add(vol*(ur(m,VET_E,k,j,i) + fabs(ug(m,IEN,k,j,i))));
    a.s[8].Add(vol*wk);
  }, repro::ReproRed<NS, Kokkos::HostSpace>(v));
  repro::AllMerge(v.s, NS);
  Real s[NS];
  for (int n = 0; n < NS; ++n) s[n] = v.s[n].Value();
  const Real re = s[0]/fmax(s[6], 1.0e-300);
  Real rp = 0.0;
  for (int n = 0; n < 3; ++n) rp = fmax(rp, fabs(s[1+n])/fmax(s[7], 1.0e-300));
  cscz_res[0] = fmax(cscz_res[0], fabs(re));
  cscz_res[1] = fmax(cscz_res[1], rp);
  if (global_variable::my_rank == 0) {
    std::printf("CSCZ budget cycle %d: J+ out %.6e G in %.6e work %.3e (E short %g) "
                "res_E %.3e res_p (%.3e %.3e %.3e) (max %.3e %.3e)\n",
                pmy_pack->pmesh->ncycle, s[4], s[5], s[8], s[9], re, s[1], s[2], s[3],
                cscz_res[0], cscz_res[1]);
  }
}

}  // namespace radvet
