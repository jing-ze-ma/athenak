//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_rhs.cpp
//! \brief the right-hand side of the E solve: exchange, work, face sources; the old
//! vector of a stage and the lagged donor form of the off-diagonal stress flux
//! (OldVector, FaceDonor).
//!
//!  called from: rad_vet_tasks.cpp
//!  calls into: rad_vet_bvals.cpp, rad_vet_seam.cpp, rad_vet_init.cpp,
//!    rad_vet_ledger.cpp, rad_vet_reference.cpp

#include <cmath>
#include <cstdio>
#include <limits>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "eos/eos.hpp"
#include "hydro/hydro.hpp"
#include "hydro/hydro_mergelat.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/solve/rad_vet_faces.hpp"
#include "utils/p_ledger.hpp"
#include "utils/scratch_view.hpp"

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

namespace radvet {

// cln_rhs's CUDA blocks of 256 per SM (build override as ATHENA_LB_* in
// rad_vet_args.hpp; a cap changes only register allocation and occupancy: bitwise)
#ifndef ATHENA_LB_RHS
#define ATHENA_LB_RHS 3
#endif

// 4-D par_for (same index flattening) at MB blocks of 256 per SM
template <int MB, typename F>
static void ParForLb(const char *name, const int nmb1, const int ks, const int ke,
                     const int js, const int je, const int is, const int ie,
                     const F &f) {
  const int ni = ie - is + 1, nji = (je - js + 1)*ni, nkji = (ke - ks + 1)*nji;
#if defined(KOKKOS_ENABLE_HIP)
  constexpr int mb = 2;   // HIP: cln_rhs at 2 waves per SIMD (faster despite spills)
#else
  constexpr int mb = SolveLbMb(MB);
#endif
  Kokkos::parallel_for(name, Kokkos::RangePolicy<DevExeSpace, Kokkos::LaunchBounds<256,
                       mb>>(DevExeSpace(), 0, (nmb1 + 1)*nkji),
  KOKKOS_LAMBDA(const int idx) {
    const int m = idx/nkji, k = (idx - m*nkji)/nji, j = (idx - m*nkji - k*nji)/ni;
    f(m, ks + k, js + j, is + idx - m*nkji - k*nji - j*ni);
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RhsCells
//! \brief RightHandSide's kernel over the cells: B, the exchange's share r, the gas row's
//! parts and, bud, the budget's scales.  px: xh in device memory, SphArgs where it is
//! that case (one case a kernel: the general one, 211 KB, waited for its own code)

template <bool bud, typename SA>
void RadiationVet::RhsCells(const SA *px, const SolveArgs &xh, const bool faces) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke, nmb1 = pmy_pack->nmb_thispack - 1;
  const Real arad_ = arad;
  FluidRef fl = FluidRef::Get(pmy_pack);
  auto uh = fl.u0;
  auto eos = fl.eos;
  auto op = opac;
  // wb_arad: the reference work rides the row (force_reference_work = split)
  const int fref = FrefKind();
  const bool wsp = (fref == VET_FREF_WB_ARAD || fref == VET_FREF_VEC) && !xh.vzero;
  auto fr = cln_fref;
  auto aref = arad_ref;
  // backward-Euler step, FrefWaccOn: E pays exactly the reference work the gas got in the
  // hydro stages, its share of fref_wacc (FrefWaccShare)
  const bool wpa = wsp && FrefWaccOn() && !FrefWaccNow();
  auto wc = wpa ? FrefWacc() : DvceArray4D<Real>();
  const Real fra = FrefWaccShare();
  // explicit energy source esrc: h esrc joins the old E (the slope of E carries it)
  const bool eso = esrc_on;
  auto es = esrc;
  // ray_fvc: the rays' emission beyond the cell's own S, sum_d w_d chi_d (sbar_d - S_c,d)
  // (the pieces' linear S; fvc_dsb, latest pass), as a factor on the implicit emission:
  // kP a T^4 (1 + r), r = fvc_dsb/(kP a T_o^4) at the old vector's T (OldVector, fvc_er).
  // Exact at T = T_o; the gas pays it through the implicit exchange (an explicit h c
  // fvc_dsb paid by the gas drove thin hot gas negative: geo_clump star_off |v|/c FATAL).
  // With the memory sum_d w_d X^n_d (OldVector) and the booked face sums a converged row
  // gives E = J of the rays (the rest is sigma (J - J_old))
  const bool fvo = vgd_fvc && fvc_er.extent_int(0) > 0;
  auto fer = fvc_er;
  // SteadyStart's equilibrium relax (icr_fmeas): h -> infinity
  const bool eqr = icr_fmeas && xh.vzero && xh.feedback;
  const bool lay = xh.fsf && pmy_pack->pmesh->layered;
  auto rl = lay ? pmy_pack->pmesh->play->Roles() : DvceArray2D<int>();
  const auto *peos = SolveDev(eos, 2);
  const bool xte = xh.feedback;   // CLW_XA, CLW_XW
  const bool gpic = cln_gpic;   // (a stalled solve: Picard gas row)
  // sdirk2's stage 2: the chord, CLW_RR holds the last pass's T
  const bool gsc = t2_solve == VET_T2S_STAGE2;
  const bool pdv = cln_pdv && !xh.vzero;   // (CLW_EI changed after T: PdvStage)
  const Real eps_ = std::numeric_limits<Real>::epsilon();
  const Real ekfl = 1.0e-300;   // (wq's /E_k: a subnormal E_k gave Inf, then NaN)
  ParForLb<ATHENA_LB_RHS>("cln_rhs", nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SA &x = *px;   // in device memory: no per-thread copy
    const auto &eos = *peos;
    const Real t = x.w(m,CLW_T,k,j,i);
    const Real hcke = x.h*x.c*op(m,VET_OP_E,k,j,i);
    Real rr = 0.0, work = 0.0, gm = 1.0, sb = 0.0, dop = 0.0, ek = 0.0, gres = 0.0;
    Real eg = 0.0, wq = 0.0, hf = 0.0, xch = 0.0;
    bool gr = false, xok = false;
    if (x.feedback) {
      Real b2 = 0.0, ba = 0.0, by = 0.0, fs[3];
      // (the cell F rows' F, which the gas takes; their a E the cell's, bp below)
      for (int d = 0; d < 3; ++d) fs[d] = 2.0*x.fcell(m,d,k,j,i);
      for (int n = 0; n < 3; ++n) {
        const Real bt = x.w(m,CLW_BT+n,k,j,i);
        by += bt*0.5*fs[n]/x.c;   // (all three: a 2-D flow may turn)
        b2 += SQR(bt);
        ba += bt*x.w(m,CLW_A1+n,k,j,i)/x.c;
      }
      // the comoving E the gas exchanges with, E (1 - beta^2/2 + beta.a/c) - 2 beta.y >=
      // 0: a cut only past that bound, |y| > E/(2 |beta|) (none at |y| ~ E, a free
      // stream); the gas eint takes the same sb (CLW_EP): energy exact
      ek = fmax(x.w(m,CLW_EK,k,j,i), 0.0);
      gm = 1.0 - 0.5*b2;
      if (2.0*by > (gm + ba)*ek) {
        by = 0.5*(gm + ba)*ek;
        ClampCount(x.ccnt, VET_CC_Y);
      }
      // sb = hcke [dop E + 2 beta.F'/c] with the comoving flux F' = F - a E
      dop = 0.5*b2 + ba;
      const Real bp = ba*x.w(m,CLW_EK,k,j,i);
      sb = hcke*(dop*x.w(m,CLW_EK,k,j,i) + 2.0*(by - bp));
      x.w(m,CLW_JV+1,k,j,i) = hcke*dop;   // d sb/dE (NewtonUpdate)
      gr = pdv || sb != -x.w(m,CLW_EP,k,j,i);   // T took the last pass's sb, EI
    }
    // (ray_fvc: kP a T^4 (gm + r), r = the rays' extra emission over kP a T_o^4, fvc_er)
    const Real hckp = x.h*x.c*op(m,VET_OP_P,k,j,i)*
                      (fvo ? fmax(gm + fer(m,k-ks,j-js,i-is), 0.0) : gm);
    x.w(m,CLW_GM,k,j,i) = gm;
    x.w(m,CLW_EP,k,j,i) = -sb;
    if (x.feedback) {
      const Real d = uh(m,IDN,k,j,i);
      Real p, chi_rho, chi_t, cv;
      eos.ThermoAt(d, t, eg, p, chi_rho, chi_t, cv);
      // the kick's heat dm.dm/(2 rho) (its work less the kinetic gain (p + dm/2).dm/rho):
      // the gas row's eint target, as the write-back's, so the root's T is the final T
      for (int n = 0; n < 3; ++n) hf += 0.5*SQR(x.w(m,CLW_DM+n,k,j,i))/d;
      const Real eih = x.w(m,CLW_EI,k,j,i) + hf;
      // exchange slopes: the tangent at the iterate's T (Newton, quadratic) where the
      // exchange in B, EO + (1 - r) hc kP a T^4 - r (e(T) - eint), is >= 0; else the
      // secant through T_o (the old vector's gas T) and T, exact at T, so the solution is
      // the same and the exchange in B is EO + (1 - r) hc kP a T_o^4 >= 0 by construction
      // (the tangent overshoots the root of the concave E -> e map when radiation heats
      // cold gas, giving E < 0).
      Real s = 4.0*hckp*arad_*t*t*t, cg = d*cv;
      // a carried deficit eint < 0 takes the chord's T_o at 0
      const Real ei = fmax(eih, 0.0), eo = x.w(m,CLW_EO,k,j,i);
      const bool sec = eg > ei && eo*(cg + s) + cg*hckp*arad_*SQR(SQR(t)) < s*(eg - ei);
      const Real to = sec ? eos.Temperature(d, ei, t) : t;
      if (sec && t - to > 1.0e-6*t) {
        cg = (eg - ei)/(t - to);
        s = hckp*arad_*(t + to)*(t*t + to*to);
      }
      // stage 2: elsewhere the chord through the last pass's T (the tangent at
      // a c_v jump, e.g. H ionisation, cycles across the jump); the root is unchanged
      const Real tp = x.w(m,CLW_RR,k,j,i);
      // The chord only where it exceeds the tangent d cv by more than the round-off
      // of e(T) - e(T_p) (Newton where e(T) is smooth; bitwise tangent for an ideal gas)
      if (gsc && !sec && tp > 0.0 && tp != t) {
        Real ep, pp, crp, ctp, cvp;
        eos.ThermoAt(d, tp, ep, pp, crp, ctp, cvp);
        const Real dx = (eg - ep - cg*(t - tp))*(t - tp);
        if (dx > 16.0*eps_*(fabs(eg) + fabs(ep) + fabs(cg*(t - tp)))*fabs(t - tp)) {
          cg = (eg - ep)/(t - tp);
          s = hckp*arad_*(t + tp)*(t*t + tp*tp);
        }
      }
      rr = (s > 0.0) ? s/(cg + s) : 0.0;   // no exchange where T = 0
      // 1 - r = cg/(cg + s) without cancellation
      x.w(m,CLW_RY,k,j,i) = (s > 0.0) ? cg/(cg + s) : 1.0;
      // a stalled solve's remaining passes drop the gas Newton
      // slope (Picard on the bracketed root T of the gas row)
      if (gpic) {
        rr = 0.0;
        x.w(m,CLW_RY,k,j,i) = 1.0;
      }
      // the gas row's residual at the iterate with these sb, share r: a change of sb
      // between passes enters E with 1 - r (taken whole it contracts only ~0.5 per pass
      // in radiation-dominated opaque gas)
      if (gr) gres = rr*(eih + hcke*ek - sb - eg -
                         hckp*arad_*SQR(SQR(t)));
      // the Doppler part hcke dop E of sb is taken in the Newton step as the
      // exchange (r -> r + dop (1 - r), sb kept at E_k), not lagged: where hcke dop >> 1
      // the lagged term diverges
      const Real dc = fmin(fmax(dop, 0.0), 1.0);
      // the exchange part of B, hckp a T^4 - r hcke E + gres, as (1 - r) hckp a T^4 +
      // r (EI - e(T) - sb) - dc (1 - r) hcke E (r before the Doppler share; at the gas
      // row's root T the residual gres is 0): the same in exact arithmetic, without the
      // two ~ hcke E terms that cancel in opaque gas (h c kappa >> 1: their round-off,
      // eps h c kappa E, was 1e-7 of E in a star's interior)
      {
        const Real ry0 = x.w(m,CLW_RY,k,j,i);
        xch = ry0*hckp*arad_*SQR(SQR(t)) + rr*(eih - sb - eg) - dc*ry0*hcke*ek;
        xok = true;
      }
      rr += dc*(1.0 - rr);
      x.w(m,CLW_RY,k,j,i) *= 1.0 - dc;
      // work of the radiation force on the gas at the stage velocity, (v_old + dm/rho).dm
      // (the stage value an SDIRK2 slope needs; the midpoint form left the step first
      // order in T); with wb_arad also the reference force's work
      // h rho arad_ref.v at the iterate's velocity
      Real pg[3], rf[3] = {0.0, 0.0, 0.0};
      FaceFrameGasMomentum(x, uh, m, k, j, i, pg);
      if (wsp) RefForce(x, fref, fr, aref, d, m, k, j, i, rf);
      Real wb = 0.0;   // (the kick's own part dm.dm/rho)
      for (int n = 0; n < 3; ++n) {
        const Real dm = x.w(m,CLW_DM+n,k,j,i);
        work += (pg[n] + dm)*dm/d;
        wb += dm*dm/d;
        if (wsp && !wpa) work += x.h*rf[n]*(pg[n] + dm)/d;
      }
      if (wpa) work += fra*wc(m,k,j,i);
      // a drain W > 0 goes on the diagonal as q X with its Newton slope: the kick moves
      // with E (dm ~ E), W = a X + b X^2, so q = (W + b E_k^2)/E_k and B takes b E_k^2 >=
      // 0 (same fixed point, b >= 0, X > 0; the write-back books q X); a source stays in
      // B
      if (work > 0.0 && ek > ekfl) {
        wq = (work + wb)/ek;
        work = -wb;
      }
    }
    x.w(m,CLW_RR,k,j,i) = gsc ? t : rr;
    // eqr: the exchange via the gas row of the root T, hckp a T^4 - r hcke E =
    // EI - e(T) - sb + (1 - r) hcke E, avoiding the cancellation of two ~ hcke E terms
    // (round-off at h -> infinity exceeds E in opaque cells)
    const Real sdv = (x.fsf || !faces) ? 0.0 : SourceDivergence(x, m, k, j, i);
    const Real hes = eso ? x.h*es(m,k,j,i) : 0.0;
    x.w(m,CLW_B,k,j,i) = eqr ?
        x.w(m,CLW_EO,k,j,i) + x.w(m,CLW_EI,k,j,i) + hf - eg - work
        + x.w(m,CLW_RY,k,j,i)*hcke*fmax(x.w(m,CLW_EK,k,j,i), 0.0) - sdv + hes :
        (xok ? x.w(m,CLW_EO,k,j,i) + xch - work - sdv + sb + hes :
               x.w(m,CLW_EO,k,j,i) + hckp*arad_*SQR(SQR(t))
               - rr*hcke*fmax(x.w(m,CLW_EK,k,j,i), 0.0) - work - sdv + sb + gres + hes);
    x.w(m,CLW_PD,k,j,i) = wq;
    if (x.fsf) {   // (E* = B/d of the row without transport; CLW_Y: what E* may take of B)
      const Real d = 1.0 + hcke*(x.feedback ? x.w(m,CLW_RY,k,j,i) : 1.0) + wq -
                     BookSource(x, m, k, j, i);
      x.w(m,CLW_ES,k,j,i) = fmax(x.w(m,CLW_B,k,j,i), 0.0)/d;
      x.w(m,CLW_ED,k,j,i) = d;
      Real v = 0.0, tg[4];
      for (int n = 0; n < x.nf; ++n) {
        for (int sd = 0; sd < 2; ++sd) {
          const int kf = k + sd*(n == 2), jf = j + sd*(n == 1), iff = i + sd*(n == 0);
          if (IsBoundaryFace(x, n, m, kf, jf, iff)) continue;
          // (a coarse layer interface face: its sub-faces' SurfaceCap is at most this)
          if (lay && n == 0 && i == (sd ? ie : is) && rl(2*m + sd,0) == 2) {
            v += 1.0/(3.0*x.nf);
            continue;
          }
          int lt;
          const Real b = SurfaceShare(x, n, m, kf, jf, iff, lt, tg);
          const Real dn = fmax(FaceDnn(x, n, m, kf, jf, iff, k, j, i), 1.0e-10);
          if (lt == sd) v += SurfaceCap(x, b, tg[1-lt], dn);
        }
      }
      x.w(m,CLW_Y,k,j,i) = v;
    }
    // the row's exchange as linearised (B less its rest) and its work
    if (xte) {
      x.w(m,CLW_XA,k,j,i) = eqr ? 0.0 : x.w(m,CLW_B,k,j,i) - (x.w(m,CLW_EO,k,j,i) - work
          - sdv + hes);
      x.w(m,CLW_XW,k,j,i) = work;
    }
    x.w(m,CLW_X,k,j,i) = x.w(m,CLW_EK,k,j,i);
    if (!bud) {return;}   // the budget: the gross terms of the E and gas rows
    const Real xc = hcke*fmax(x.w(m,CLW_EK,k,j,i), 0.0) + hckp*arad_*SQR(SQR(t)) +
                    fabs(work) + fabs(sb);
    // face flux scale: the old vector's, at least what the cell's E can stream through
    // it in h, c theta E, theta = 1/(1 + h c chi); a physical boundary face takes the
    // cell's streaming alone
    Real fl = eso ? fabs(es(m,k,j,i)) : 0.0;
    const Real eo = fabs(x.w(m,CLW_EO,k,j,i));
    const Real cs = x.c*eo/(1.0 + x.h*x.c*op(m,VET_OP_T,k,j,i));
    for (int n = 0; n < x.nf; ++n) {
      for (int sd = 0; sd < 2; ++sd) {
        const int kf = k + sd*(n == 2), jf = j + sd*(n == 1), iff = i + sd*(n == 0);
        const auto &f = x.fc[n];
        fl += DivW(x, n, m, k, j, i, sd)*(IsBoundaryFace(x, n, m, kf, jf, iff) ?
              cs : fmax(fabs(f(m,CLF_G,kf,jf,iff)),
                        x.c*FaceTheta(x, n, m, kf, jf, iff, true)*eo));
      }
    }
    x.w(m,CLW_SE,k,j,i) = eo + xc + x.h*fl;
    x.w(m,CLW_SG,k,j,i) = fabs(x.w(m,CLW_EI,k,j,i)) + xc;
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RightHandSide
//! \brief B = E_old + h c kP a T^4 - r h c kE E_k - W - h div F_source + h esrc, the
//! exchange linearised about the iterate (r = s/(d cv + s), s = 4 h c kP a T^3), and the
//! initial guess X = E_k.  W: the work of the iterate's radiation force on the gas (with
//! wb_arad also the reference work h d arad_ref.v); esrc: the explicit energy source.
//! With gas coupling, the beta terms of Ma et al. (2025, eq. 56): emission takes
//! G = 1 - beta^2/2 (CLW_GM) and B adds the lagged hc kE [(beta^2/2 - beta.a/c) E_k +
//! 2 beta.y_k] (y_k = F/c of the iterate; the gas eint takes its opposite, CLW_EP), with
//! beta = v/c (CLW_BT) and hc kP a T^4 (CLW_RE) for the face fluxes (eq. 57).
//! faces = false: the cells' gas rows only (PassRows' first T), B without its faces

void RadiationVet::RightHandSide(const bool beta, const bool lat, const bool faces) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  SolveArgs x = MakeArgs();
  const Real arad_ = arad;
  FluidRef fl = FluidRef::Get(pmy_pack);
  auto uh = fl.u0;
  auto eos = fl.eos;
  auto op = opac;
  const bool bud = cln_bon;

  if (x.feedback) {
    const bool rx = x.cub;
    CLEAN_HIPX(const SolveArgs *pxb = DevArgs(x, 0);)
    SolveFor<0, 3>("cln_beta", nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      CLEAN_HIPX(const SolveArgs &x = *pxb;)   // in device memory: no per-thread copy
      Real p[3];
      FaceFrameGasMomentum(x, uh, m, k, j, i, p);
      for (int n = 0; n < 3; ++n) {
        x.w(m,CLW_BT+n,k,j,i) = (p[n] + x.w(m,CLW_DM+n,k,j,i))/(uh(m,IDN,k,j,i)*x.c);
        x.w(m,CLW_BC+n,k,j,i) = x.w(m,CLW_BT+n,k,j,i);   // (FaceCross)
      }
      if (x.cub) {   // (FaceCross: the cell's own lever, CsTorque)
        Real qf[3][3];
        const Real rc = CsFrame(x, m, k, j, i, qf);
        const Real vp = x.c*(qf[2][0]*x.w(m,CLW_BT,k,j,i) +
                             qf[2][1]*x.w(m,CLW_BT+1,k,j,i))/rc;
        x.w(m,CLW_VP,k,j,i) = vp;
        x.w(m,CLW_VP+1,k,j,i) = x.x1v(m,i)*qf[0][0]*vp;
        x.w(m,CLW_VP+2,k,j,i) = x.x1v(m,i)*qf[0][1]*vp;
      }
      x.w(m,CLW_RE,k,j,i) = x.h*x.c*op(m,VET_OP_P,k,j,i)*arad_*
                            SQR(SQR(x.w(m,CLW_T,k,j,i)));
      // r of the exchange, for the face beta terms (FaceWeights, FaceSource)
      const Real d = uh(m,IDN,k,j,i), t = x.w(m,CLW_T,k,j,i);
      Real b2 = 0.0, e, pg, chi_rho, chi_t, cv;
      for (int n = 0; n < 3; ++n) b2 += SQR(x.w(m,CLW_BT+n,k,j,i));
      eos.ThermoAt(d, t, e, pg, chi_rho, chi_t, cv);
      const Real s = 4.0*x.h*x.c*op(m,VET_OP_P,k,j,i)*(1.0 - 0.5*b2)*arad_*t*t*t;
      x.w(m,CLW_GX,k,j,i) = (s > 0.0) ? s/(d*cv + s) : 0.0;
      if (rx) x.w(m,CLW_JV+2,k,j,i) = d;   // FaceDrag's rho: a seam ghost's own
    });
    // E_k's ghosts are those of its last change; BT, RE, GX in one exchange before the
    // lateral sums
    GhostDefer(cln_w, CLW_BT, 4, 1);   // (depth 1: read by the faces' cells)
    GhostFill(cln_w, rx ? CLW_JV+2 : CLW_GX, rx ? 2 : 1, 0, 1);
    {   // (FaceCross: a layer ghost is the coarse cell's own beta, unsloped)
      const bool lc = cln_layc;
      cln_layc = true;
      GhostFill(cln_w, CLW_BC, rx ? 6 : 3, 0, 1);
      cln_layc = lc;
    }
    if (lat) CsLateralStress(CLW_EK);
    if (cln_pdv && !x.vzero) PdvStage(beta);   // (implicit pdv: CLW_EI of T, beta)
  }
  if (beta) return;
  const bool fsf = x.fsf;   // (face_surface: the faces take E* of the cells' rows)
  if (!fsf && faces) RhsFaces();
  const bool lay = fsf && pmy_pack->pmesh->layered;
  const SolveArgs *px = DevArgs(x, 0);
  if (UseSphArgs(x)) {
    bud ? RhsCells<true>(AsSph(px), x, faces) : RhsCells<false>(AsSph(px), x, faces);
  } else {
    bud ? RhsCells<true>(px, x, faces) : RhsCells<false>(px, x, faces);
  }
  if (fsf && faces) {
    if (lay) GhostFlush();
    cln_layc = true;   // (layers: constant ghosts, so sub-faces share the coarse row's B)
    GhostDefer(cln_w, CLW_Y, 1, 1);
    GhostFill(cln_w, CLW_ES, 2, 0, 1);
    cln_layc = false;
    RhsFaces();
    SolveFor("cln_rhsdiv", nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      px->w(m,CLW_B,k,j,i) -= SourceDivergence(*px, m, k, j, i);
    });
  }
  if (faces) LayerSlopeRHS();   // (every pass: not only the budget passes)
  MlatMean(CLW_B);
  if (x.feedback) {   // (the gas rows of a group: one)
    MlatMean(CLW_EP);
    MlatMean(CLW_GM);
    MlatMean(CLW_JV + 1);
  }
  if (!bud) return;
  MlatMean(CLW_SE);
  if (x.feedback) MlatMean(CLW_SG);
  // an empty cell (no energy, no flux): its rows at 1e-12 of the largest scale
  auto w = cln_w;
  Real smax[2] = {0.0, 0.0};
  // flat range reduction
  const int n1 = ie - is + 1, n2 = je - js + 1, nji = n2*n1, nkji = (ke - ks + 1)*nji;
  Kokkos::parallel_reduce("cln_smax", SolveRp256(DevExeSpace(), 0, (nmb1 + 1)*nkji),
  KOKKOS_LAMBDA(const int idx, Real &se, Real &sg) {
    const int m = idx/nkji, k = ks + (idx%nkji)/nji, j = js + (idx%nji)/n1;
    const int i = is + idx%n1;
    se = fmax(se, w(m,CLW_SE,k,j,i));
    sg = fmax(sg, w(m,CLW_SG,k,j,i));
  }, Kokkos::Max<Real>(smax[0]), Kokkos::Max<Real>(smax[1]));
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, smax, 2, MPI_ATHENA_REAL, MPI_MAX, MPI_COMM_WORLD);
#endif
  const Real fse = 1.0e-12*smax[0];
  const Real fsg = fmax(1.0e-12*smax[1], 1.0e-300);
  SolveFor("cln_sfloor", nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    w(m,CLW_SE,k,j,i) = fmax(w(m,CLW_SE,k,j,i), fmax(fse, 1.0e-300));
    w(m,CLW_SG,k,j,i) = fmax(w(m,CLW_SG,k,j,i), fsg);
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RhsFaceBody
//! \brief RhsFaces' work on face (k,j,i) normal to n: args x, F^H state xh, source args xr

template <int n, typename SA, typename SH, typename SR>
KOKKOS_FORCEINLINE_FUNCTION
void RhsFaceBody(const SA &x, const SH &xh, const SR &xr, const int m, const int k,
                 const int j, const int i) {
  const bool xsp = (x.xq >= 0);   // (the donor split)
  Real al, ar, u[3] = {0.0, 0.0, 0.0};   // (the sources of FaceWeights, once)
  // (the face's w- and variant-free terms, once for xr's and xh's evaluations)
  FacePre pre;
  FacePreFill(x, n, m, k, j, i, pre);
  if (xsp || x.fsf) FaceWeights(xr, n, m, k, j, i, al, ar, u, &pre);
  if (xsp) XSplit(x, xr, n, m, k, j, i, u, &pre);
  // (the operator's face weights, FaceWeights of x = those of xr plus the donor
  // q XSplit just set; ar in CLF_QL + 2, as CLF_QL + 1 holds CLF_SR until the rows
  // read it: PreconditionerSetup moves it)
  if (xsp) {
    const bool bf = IsBoundaryFace(x, n, m, k, j, i);
    x.fc[n](m,CLF_QL,k,j,i) = bf ? al : al + x.fc[n](m,x.xq,k,j,i);
    x.fc[n](m,CLF_QL+2,k,j,i) = bf ? ar : ar + x.fc[n](m,x.xq+1,k,j,i);
  }
  x.fc[n](m,CLF_SR,k,j,i) = FaceSource(x, n, m, k, j, i,
                                       (xsp || x.fsf) ? u : nullptr, &pre);
  if (x.feedback) {
    x.fc[n](m,CLF_N,k,j,i) = FaceFluxBody<n>(xh, CLW_EK, n, m, k, j, i, true, &pre);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RhsFacesDir, RhsFacesEnd
//! \brief RhsFaces' kernels for faces normal to n, n a template argument: one face body
//! per kernel (a run-time switch over the three directions left two of the bodies as
//! device calls with their spill frames).  RhsFacesDir: the faces inside the MeshBlocks,
//! on args with inr; RhsFacesEnd: the blocks' two end planes, which may be physical
//! boundaries.  In one kernel (400 KB) half of the stalls waited for instructions

struct RhsFaceGrid {int nmb1, ks, ke, js, je, is, ie;};

template <int n, typename SA, typename SH, typename SR>
static void RhsFacesDir(const SA *px, const SH *pxh, const SR *pxr,
                        const RhsFaceGrid &g) {
  static_assert(SA::inr && SH::inr && SR::inr, "inner faces' args");
  SolveFor<4, ATHENA_LB_RHSAF>("cln_rhsaf", g.nmb1, g.ks+(n == 2), g.ke, g.js+(n == 1),
                               g.je, g.is+(n == 0), g.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    RhsFaceBody<n>(*px, *pxh, *pxr, m, k, j, i);   // (args in device memory)
  });
}

template <int n, typename SA, typename SH, typename SR>
static void RhsFacesEnd(const SA *px, const SH *pxh, const SR *pxr,
                        const RhsFaceGrid &g) {
  const int lo = (n == 0) ? g.is : ((n == 1) ? g.js : g.ks);
  const int hi = (n == 0) ? g.ie + 1 : ((n == 1) ? g.je + 1 : g.ke + 1);
  SolveFor<4, ATHENA_LB_RHSAF>("cln_rhsafe", g.nmb1, (n == 2) ? 0 : g.ks,
                               (n == 2) ? 1 : g.ke, (n == 1) ? 0 : g.js,
                               (n == 1) ? 1 : g.je, (n == 0) ? 0 : g.is,
                               (n == 0) ? 1 : g.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const int s = (n == 0) ? i : ((n == 1) ? j : k), f = s ? hi : lo;
    RhsFaceBody<n>(*px, *pxh, *pxr, m, (n == 2) ? f : k, (n == 1) ? f : j,
                   (n == 0) ? f : i);
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RhsFaces
//! \brief the right-hand side's face sources (CLF_SR) and F^H of the iterate (CLF_N)

void RadiationVet::RhsFaces() {
  hostpump::Poke(30.0);   // (the launches of RhsFacesDir)
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke, nmb1 = pmy_pack->nmb_thispack - 1;
  SolveArgs x = MakeArgs();
  SolveArgs xh = x;   // face momentum state
  xh.hi = true;
  // a pass without the F solve's F: its F^H, each face once in cln_rhsaf into CLF_N
  xh.fs = true;
  const SolveArgs *px = DevArgs(x, 0), *pxh = DevArgs(xh, 1);
  SolveArgs xr = x;   // the face sources with the central cross flux
  xr.xq = -1;
  xr.fsl = false;
  const SolveArgs *pxr = DevArgs(xr, 3);
  // each face's source once, for its two cells (CLF_SR)
  const int nf = x.nf;
  // one launch per direction, its face code for a compile-time direction (RhsFacesDir)
  const RhsFaceGrid g{nmb1, ks, ke, js, je, is, ie};
  // (the pass's operator face weights too, where the donor split is on: cln_fwq)
  cln_fwq = (x.xq >= 0);
  if (UseSphArgs(x)) {   // (the three args differ in SphArgs' constants only: one copy)
    const auto *q = AsSph<0, true>(px);
    const auto *qh = AsSph<1, true>(px);
    const auto *qr = AsSph<2, true>(px);
    RhsFacesDir<0>(q, qh, qr, g);
    RhsFacesDir<1>(q, qh, qr, g);
    RhsFacesDir<2>(q, qh, qr, g);
    RhsFacesEnd<0>(AsSph(px), AsSph<1>(px), AsSph<2>(px), g);
    RhsFacesEnd<1>(AsSph(px), AsSph<1>(px), AsSph<2>(px), g);
    RhsFacesEnd<2>(AsSph(px), AsSph<1>(px), AsSph<2>(px), g);
  } else {
    const auto *q = AsInner(px), *qh = AsInner(pxh), *qr = AsInner(pxr);
    RhsFacesDir<0>(q, qh, qr, g);
    if (nf > 1) RhsFacesDir<1>(q, qh, qr, g);
    if (nf > 2) RhsFacesDir<2>(q, qh, qr, g);
    RhsFacesEnd<0>(px, pxh, pxr, g);
    if (nf > 1) RhsFacesEnd<1>(px, pxh, pxr, g);
    if (nf > 2) RhsFacesEnd<2>(px, pxh, pxr, g);
  }
  LayerMatch(cln_fc1, CLF_SR);   // (layered mesh: the sources' divergence telescopes)
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LayerSlopeRHS
//! \brief layered mesh: the right-hand side takes the coarse cells' limited slope.
//! The Krylov operator's ghosts across an interface are piecewise constant (a linear
//! M-matrix); the pass's E (CLW_EK) with the minmod slope of the coarse cells moves
//! each fine sub-face's flux by c (E sloped - E constant) of its ghost, the coarse row
//! the mean of its sub-faces' (as LayerOperatorMatch); no-op otherwise

void RadiationVet::LayerSlopeRHS() {
  Mesh *pm = pmy_pack->pmesh;
  if (!pm->layered) return;
  auto &id = pm->mb_indcs;
  const int is = id.is, ie = id.ie, js = id.js, je = id.je, ks = id.ks, ke = id.ke;
  const int nmb = pmy_pack->nmb_thispack;
  const int n3 = id.nx3 + 2*id.ng*pm->three_d, n2 = id.nx2 + 2*id.ng;
  const int n1 = id.nx1 + 2*id.ng;
  cln_lay = ScratchView<DvceArray5D<Real>>("cln_lay", nmb, 2, n3, n2, n1 + 1);
  cln_lays = ScratchView<DvceArray5D<Real>>("cln_lays", nmb, 2, n3, n2, n1);
  auto w = cln_w;
  auto es = cln_lays;
  par_for("cln_laysc", DevExeSpace(), 0, nmb - 1, 0, n3 - 1, 0, n2 - 1, 0, n1 - 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    es(m,0,k,j,i) = w(m,CLW_EK,k,j,i);
    es(m,1,k,j,i) = w(m,CLW_EK,k,j,i);
  });
  // (one exchange: component 0 sloped ghosts, 1 constant ghosts)
  pm->play->FillCC(cln_lays, nullptr, -1, nullptr, 0, 2, true, -1, true, 1);
  SolveArgs x = MakeArgs();
  const SolveArgs *px = DevArgs(x, 0);
  auto lay = cln_lay;
  auto rl = pm->play->Roles();
  Kokkos::deep_copy(DevExeSpace(), lay, 0.0);
  par_for("cln_laysf", DevExeSpace(), 0, nmb - 1, 0, 1, ks, ke, js, je,
  KOKKOS_LAMBDA(const int m, const int s, const int k, const int j) {
    if (rl(2*m + s, 0) != 1) return;
    const int f = s ? ie + 1 : is, g = s ? ie + 1 : is - 1;   // the face, its ghost cell
    Real al, ar;
    FaceWeights(*px, 0, m, k, j, f, al, ar);
    lay(m,0,k,j,f) = (s ? ar : al)*(es(m,0,k,j,g) - es(m,1,k,j,g));
  });
  pm->play->FixFlux(cln_lay, 0, 1);   // the coarse faces: their sub-faces' mean
  const Real h = x.h;
  par_for("cln_laysb", DevExeSpace(), 0, nmb - 1, 0, 1, ks, ke, js, je,
  KOKKOS_LAMBDA(const int m, const int s, const int k, const int j) {
    if (rl(2*m + s, 0) == 0) return;
    const int i = s ? ie : is, f = s ? ie + 1 : is;
    w(m,CLW_B,k,j,i) -= (s ? h : -h)*DivW(*px, 0, m, k, j, i, s)*lay(m,0,k,j,f);
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::OldVector
//! \brief E and gas state the stage starts from (stage increments added), with the gas
//! internal energy and temperature

void RadiationVet::OldVector() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  const bool stage = (t2_solve == VET_T2S_STAGE1 || t2_solve == VET_T2S_STAGE2);
  const bool feedback = cln_feedback;
  FluidRef fl = FluidRef::Get(pmy_pack);
  const bool fluid = fl.on;
  auto uh = fl.u0;
  auto eos = fl.eos;
  auto u0_ = u0;
  auto inc = t2inc;
  auto w = cln_w;
  SolveArgs x = MakeArgs();

  // counted: gas eint < 0 at the stage start (taken as 0 by the exchange), E < 0, and a
  // non-finite start (a NaN max(e0, 0) would hide: the solve fails, the step is redone).
  // A flat range; the counts are integers, exact in any order.
  // A stage start's E below th E^n (th = t2_ffct_emin, the face limiter's floor: sdirk2's
  // explicit stage-2 start E^n + (1 - g) dt K2 extrapolates the stage-1 change by
  // (1 - g)/g = 2.41, so a stiff drain that a limited inflow no longer covers overshoots
  // below 0) is raised to th E^n with the gas energy of the same cell, down to its
  // e(rho, tfloor): energy exact, momentum kept (counted); what the gas cannot cover is
  // raised by the write-back's floor (implicit_pos_floor: gas, then column; counted).
  // E^n = u1: Time2FormStage(1) copies U^n there at each stage-1 start (also of a cycle
  // that dt_retry retakes); only Time2Restore reads it back, and a backward-Euler redo
  // has no stage start
  auto un_ = u1;
  const Real eth = t2_ffct_emin;
  // ray_fvc: the n-level E of the E rows' memory is the rays' own, sum_d w_d X^n_d (the
  // pieces' memory, ScTdK, stored at the last accept): with it and the booked face sums
  // and sbar (RightHandSide) a converged E row gives E = J of the rays exactly.  Stage 1
  // and backward Euler only (stage 2 starts from the stage-1 solution, made from it);
  // only where every direction holds its X^n in the swept set (else E^n)
  // (the stored ray memory is valid, FvcMemReady: not ScTd().q, which is non-zero only
  // inside a sweep, so OldVector always saw q = 0 and kept E^n)
  const ScTdK tdk_ = ScTd();
  const bool fvg = FvcMemReady() && t2_solve != VET_T2S_STAGE2;
  // fvm: the rays' memory used in the E rows (else measured only: the ledger's gap)
  const bool fvm = fvg && kFvcMemRays;
  auto dir_ = vgd_dir;
  const int ndir = vgd_n;
  // (the pieces' memory per direction is X^n_d + (sbar_d - S_c,d), each pair anchored as
  // S: fvc_xn = sum_d w_d (xbar_d - X^n_d) of the latest pass, the shift to add)
  const bool fxs = vgd_fvc && fvc_xn.extent_int(0) > 0;
  auto xns = fvc_xn;
  Real nm[2] = {0.0, 0.0};   // cells without X^n; sum V (sum_d w_d X^n_d - E^n)
  const bool fve = vgd_fvc && fvc_dsb.extent_int(0) > 0;
  if (fve) RV_REALLOC(fvc_er, nmb1 + 1, ke - ks + 1, je - js + 1, ie - is + 1);
  auto dsb = fvc_dsb;
  auto fer = fvc_er;
  auto op = opac;
  const Real arad_ = arad;
  if (fvg) {
    Kokkos::parallel_reduce("cln_fvc_mem", SolveRp256(DevExeSpace(), 0, (nmb1 + 1)*
        (ke - ks + 1)*(je - js + 1)*(ie - is + 1)),
    KOKKOS_LAMBDA(const int idx, Real &nn, Real &dm) {
      const int ni = ie - is + 1, nji = (je - js + 1)*ni, nkji = (ke - ks + 1)*nji;
      const int m = idx/nkji, k = ks + (idx - m*nkji)/nji;
      const int j = js + (idx - m*nkji - (k - ks)*nji)/ni, i = is + idx%ni;
      const int ms = tdk_.s(m);
      w(m,CLW_EO,k,j,i) = 0.0;   // (no memory: E^n)
      // (no stored shell below the ray cut's base: E^n)
      if (ms < 0 || i < tdk_.b) {nn += 1.0; return;}
      Real s = 0.0;
      for (int d = 0; d < ndir; ++d) {
        const Real g = tdk_.a(ms, i - tdk_.b, j - js, k - ks, d);
        if (!(g >= 0.0)) {nn += 1.0; return;}   // (not swept at the last accept)
        s += dir_(d,3)*g;
      }
      // (CLW_EO is set below from u0 + inc: the shift rides in u0's place)
      if (fxs) s += xns(m,k-ks,j-js,i-is);
      const Real g = s - u0_(m,VET_E,k,j,i);
      dm += CellVolume(x, m, k, j, i)*g;
      if (fvm) w(m,CLW_EO,k,j,i) = g;
    }, Kokkos::Sum<Real>(nm[0]), Kokkos::Sum<Real>(nm[1]));
  }
  Real nn[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
  const int ni = ie - is + 1, nji = (je - js + 1)*ni, nkji = (ke - ks + 1)*nji;
  Kokkos::parallel_reduce("cln_old", SolveRp256(DevExeSpace(), 0, (nmb1 + 1)*nkji),
  KOKKOS_LAMBDA(const int idx, Real &ng, Real &ne, Real &nf, Real &na, Real &nu) {
    const int m = idx/nkji, k = ks + (idx - m*nkji)/nji;
    const int j = js + (idx - m*nkji - (k - ks)*nji)/ni, i = is + idx%ni;
    Real t = 0.0;
    Real eo = u0_(m,VET_E,k,j,i) + (stage ? inc(m,VET_T2_E,k,j,i) : 0.0);
    if (fvm) eo += w(m,CLW_EO,k,j,i);   // ray_fvc: sum_d w_d X^n_d - E^n (cln_fvc_mem)
    if (fluid) {
      if (feedback && stage) {
        for (int n = 0; n < 3; ++n) uh(m,IM1+n,k,j,i) += inc(m,VET_T2_M1+n,k,j,i);
        uh(m,IEN,k,j,i) += inc(m,VET_T2_EN,k,j,i);
      }
      const Real d = uh(m,IDN,k,j,i);
      Real p[3];
      GasMomentum(x, uh, m, k, j, i, p);
      const Real ekin = 0.5*(SQR(p[0]) + SQR(p[1]) + SQR(p[2]))/d;
      // a deficit eint < 0 stays in the gas row, paid by its implicit exchange (e(T) > 0)
      Real eint = GasEint(x, uh, ekin, m, k, j, i);
      const Real en = eth*fmax(un_(m,VET_E,k,j,i), 0.0);
      if (feedback && stage && eo < en) {
        Real ef = 0.0, pr, chi_rho, chi_t, cv;
        if (eos.tfloor > 0.0) eos.ThermoAt(d, eos.tfloor, ef, pr, chi_rho, chi_t, cv);
        const Real dq = fmax(fmin(en - eo, eint - ef), 0.0);
        if (eint - ef < en - eo) nu += 1.0;
        inc(m,VET_T2_E,k,j,i) += dq;
        inc(m,VET_T2_EN,k,j,i) -= dq;
        uh(m,IEN,k,j,i) -= dq;
        eint -= dq;
        eo += dq;
        na += 1.0;
      }
      if (eint < 0.0) ng += 1.0;
      if (!(Kokkos::isfinite(eint) && Kokkos::isfinite(d))) nf += 1.0;
      t = eos.Temperature(d, fmax(eint, 0.0));
      w(m,CLW_EI,k,j,i) = eint;
    }
    w(m,CLW_T,k,j,i) = t;
    w(m,CLW_EO,k,j,i) = eo;
    if (fve) {   // (ray_fvc: r = fvc_dsb/(kP a T_o^4); none where kP a T_o^4 = 0)
      const Real em = op(m,VET_OP_P,k,j,i)*arad_*SQR(SQR(t));
      fer(m,k-ks,j-js,i-is) = (em > 0.0) ? dsb(m,k-ks,j-js,i-is)/em : 0.0;
    }
    if (eo < 0.0) ne += 1.0;
    if (!Kokkos::isfinite(eo)) nf += 1.0;
  }, Kokkos::Sum<Real>(nn[0]), Kokkos::Sum<Real>(nn[1]), Kokkos::Sum<Real>(nn[2]),
     Kokkos::Sum<Real>(nn[3]), Kokkos::Sum<Real>(nn[4]));
  if (fvc_wire) {   // (dbg_fvc_wire: this rank's cells that took fvc_dsb, fvc_xn)
    const Real nc = static_cast<Real>((nmb1 + 1)*nkji);
    if (fve) {fvc_wrh[0] += nc;}
    if (fvg && fxs) {fvc_wrh[1] += nc - nm[0];}   // (nm[0]: cells without X^n, local)
  }
  if (MlatSolve()) {   // (merged groups: one old E, eint and T)
    MlatMean(CLW_EO);
    if (fluid) {
      MlatMean(CLW_EI);
      auto fi = pmy_pack->phydro->pmlat->fi;
      par_for("cln_oldml", DevExeSpace(), 0, nmb1, ks, ke, js, je, is,
              pmy_pack->phydro->pmlat->imax_loc,
      KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
        if (fi(m,i) <= 1) return;
        w(m,CLW_T,k,j,i) = eos.Temperature(uh(m,IDN,k,j,i),
                                           fmax(w(m,CLW_EI,k,j,i), 0.0));
      });
    }
  }
  SumOverRanks(nn, 5);   // (counts: one reduction)
  cln_fvc_dm = 0.0;
  cln_fvc_dg = 0.0;
  if (fvg) {
    SumOverRanks(nm, 2);
    // the ledger: the E rows' memory adds sum V (J^n - E^n) to this solve's energy
    // (HrBooks: mem_E); measured as gap_E where the memory stays E^n
    if (fvm) cln_fvc_dm = nm[1];
    cln_fvc_dg = nm[1];
    if (global_variable::my_rank == 0 && cln_verbose > 0 && nm[0] > 0.0) {
      std::printf("CLEAN FVCMEM cycle %d t2s %d: %.0f cells without the rays' X^n (E rows "
                  "keep E^n there)\n", pmy_pack->pmesh->ncycle, t2_solve, nm[0]);
    }
  }
  t2_spos_n += nn[3];
  t2_spos_un += nn[4];
  if (global_variable::my_rank == 0 && cln_verbose > 0 && nn[4] > 0.0) {
    std::printf("CLEAN STAGEPOS cycle %d t2s %d: %.0f cells' gas at e(rho, tfloor) "
                "left E below %.2f E^n (the write-back floor raises it, counted)\n",
                pmy_pack->pmesh->ncycle, t2_solve, nn[4], eth);
  }
  // the increment's L_z, of the slopes' sums (Time2FormStage)
  if (cln_lzbook && fluid && feedback && stage) {
    LzBook(cln_lzc, true, cln_lzr[3], cln_lzi[3]);
  }
  // p_ledger: the increment's gas momentum withheld (cone cut, fwb, reference force)
  if (fluid && feedback && stage && !cln_vzero) p_ledger::Start();
  if (global_variable::my_rank == 0 && nn[2] > 0.0) {
    std::printf("CLEAN WARNING cycle %d t2s %d: stage start not finite in %.0f cells "
                "(gas or E; the solve fails and the step is redone)\n",
                pmy_pack->pmesh->ncycle, t2_solve, nn[2]);
  }
  if (global_variable::my_rank == 0 && cln_verbose > 0 && (nn[0] > 0.0 || nn[1] > 0.0)) {
    std::printf("CLEAN OLDVEC cycle %d t2s %d eint<0 %.0f (carried) E<0 %.0f\n",
                pmy_pack->pmesh->ncycle, t2_solve, nn[0], nn[1]);
  }
  if (global_variable::my_rank == 0 && cln_verbose > 0 && nn[3] > 0.0) {
    std::printf("CLEAN STAGEPOS cycle %d t2s %d E raised to %.2f E^n from the gas: %.0f "
                "cells\n", pmy_pack->pmesh->ncycle, t2_solve, eth, nn[3]);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FaceDonor
//! \brief the off-diagonal stress flux of each face,
//! C = -(1-w) theta h c^2 d_t(D_nt E) (FaceCross), of the iterate E_k enters the
//! pass as a donor-cell coefficient, C(E) -> q E_donor, q = C(E_k)/E_k,donor, |q| <= c.
//! q adds to al (>= 0) or ar (<= 0) only, so the operator stays an M-matrix for any D, h:
//! a non-negative right-hand side gives a non-negative solution, without a mask.  At the
//! fixed point q E_donor = C(E) where |C| <= c E_donor; beyond, the cross flux is limited
//! at free streaming.  The gas momentum keeps the central stress.
//! Lagged C alternates pass to pass where nothing else holds E (optically thin), so a
//! face whose change turns back, d = l x the last (l < 0), takes d/(1 - l), the fixed
//! point of that mode.  first: a solve's first iterate, no history.

void RadiationVet::FaceDonor(const bool first, const bool lat) {
  if (!pmy_pack->pmesh->multi_d) return;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  cln_xd_on = false;
  GhostDefer(cln_w, CLW_EK, 1, 1);   // one exchange, depth 1
  GhostFill(cln_w, CLW_EO, 1, 0, 1);   // donors' E_old of the lag split
  if (lat) CsLateralStress(CLW_EK);
  SolveArgs x = MakeArgs();   // x.xq = -1: the central cross flux
  const int xq = cln_xqs;
  for (int dir = 0; dir < x.nf; ++dir) {
    const int di = (dir == 0), dj = (dir == 1), dk = (dir == 2);
    auto fc = x.fc[dir];
    // zero every face (one flat range); the pass's split (XSplit) sets the
    // active ones
    const int n4 = fc.extent_int(4), n34 = fc.extent_int(3)*n4;
    const int n234 = fc.extent_int(2)*n34;
    AthFor("cln_xdonor", Kokkos::RangePolicy<DevExeSpace>(DevExeSpace(), 0,
                         (nmb1 + 1)*n234),
    KOKKOS_LAMBDA(const int idx) {
      const int m = idx/n234, k = (idx - m*n234)/n34;
      const int j = (idx - m*n234 - k*n34)/n4, i = idx%n4;
      for (int q = 0; q < 3; ++q) fc(m,xq+q,k,j,i) = 0.0;
      if (k < ks || k > ke+dk || j < js || j > je+dj || i < is || i > ie+di) return;
      const Real cn = FaceCross(x, CLW_EK, dir, m, k, j, i);
      const Real cp = fc(m,CLF_XC,k,j,i), d = cn - cp, dp = fc(m,CLF_XC+1,k,j,i);
      // l < 0 where C turns back: step d/(1 - l), the fixed point of a mode C -> l C;
      // continuous in l
      const Real l = (d*dp < 0.0) ? d/dp : 0.0;
      const Real cu = first ? cn : cp + d/(1.0 - l);
      fc(m,CLF_XC,k,j,i) = cu;
      fc(m,CLF_XC+1,k,j,i) = first ? 0.0 : cu - cp;
    });
  }
  cln_xd_on = true;
}

}  // namespace radvet
