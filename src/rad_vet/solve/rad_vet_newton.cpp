//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_newton.cpp
//! \brief the Newton / Picard passes on the gas coupling: first iterate, gas temperature
//! and velocity updates, opacity of the iterate, face bracket, counts of the solution.
//!
//!  called from: rad_vet_tasks.cpp
//!  calls into: rad_vet_bvals.cpp, rad_vet_flux.cpp, rad_vet_seam.cpp,
//!    rad_vet_init.cpp, rad_vet_solver.cpp

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <string>
#include <utility>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "bvals/bvals.hpp"
#include "eos/eos.hpp"
#include "hydro/hydro.hpp"
#include "hydro/hydro_mergelat.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_opacity.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/rad_vet_phase.hpp"

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void ReduceMax
//! \brief the maxima of a, b, c over all ranks, one reduction (GlobalReduce)

static void ReduceMax(Real &a, Real &b, Real &c) {
  Real v[3] = {a, b, c};
  MaxOverRanks(v, 3);
  a = v[0];
  b = v[1];
  c = v[2];
}

//----------------------------------------------------------------------------------------
//! \fn Real NanInf
//! \brief a pass's change term c for the max reductions: +inf where the iterate (a, b) or
//! c is not finite, since fmax drops a NaN (a diverged iterate must not read as settled)

KOKKOS_INLINE_FUNCTION
static Real NanInf(const Real c, const Real a, const Real b) {
  return (Kokkos::isfinite(c) && Kokkos::isfinite(a) && Kokkos::isfinite(b)) ? c
         : INFINITY;
}

//----------------------------------------------------------------------------------------
//! \fn void VelocityCell
//! \brief VelocityUpdate's cell (k,j,i): the momentum change (CLW_DM) and the maxima of
//! |dv|, |v| and the force scale

template <typename SA, typename SH>
KOKKOS_INLINE_FUNCTION
static void VelocityCell(const SA &x, const SH &xh,
                         const DvceArray5D<Real> &uh,
                         const int fref, const DvceArray5D<Real> &fr,
                         const DvceArray4D<Real> &aref, const bool cap,
                         const DvceArray5D<Real> &op, const Real arad_, const Real efl,
                         const int m, const int k, const int j, const int i,
                         Real &dv_max, Real &v_max, Real &fv_max) {
  const Real d = uh(m,IDN,k,j,i);
  Real v2 = 0.0, dmv[3], mg[3], pg[3], rf[3];
  CellMomentumChange(xh, CLW_EK, m, k, j, i, dmv, mg);
  FaceFrameGasMomentum(x, uh, m, k, j, i, pg);
  RefForce(x, fref, fr, aref, d, m, k, j, i, rf);
  // every component: the write-back gives the gas all three of the cell F rows' dm
  Real dn[3];
  for (int dir = 0; dir < 3; ++dir) {
    const Real mag = mg[dir];
    Real dm = dmv[dir];
    v_max = fmax(v_max, mag/d);   // |v| floor: size of the stage's force terms
    // force_reference = clean: the first coupled solve's force is the reference,
    // withheld from the gas (as wb_arad's)
    if (cap) fr(m,dir,k,j,i) = dm/x.h;
    if (fref != VET_FREF_NONE) dm -= cap ? dm : x.h*rf[dir];
    if (x.vzero) dm = 0.0;
    dn[dir] = dm;
    // force scale relative to E in the stress (E floored at 1e-12 x the global max E:
    // a cell with E << E_old or << kP a T^4 must not set the round-off level)
    const Real e = fmax(fabs(x.w(m,CLW_EK,k,j,i)), efl), hc = x.h*x.c;
    fv_max = fmax(fv_max, mag/d*(2.0 + (e*hc*op(m,VET_OP_E,k,j,i) + fabs(x.w(m,
             CLW_EO,k,j,i)) + hc*op(m,VET_OP_P,k,j,i)*arad_*SQR(SQR(x.w(m,CLW_T,k,j,
             i))))/e));
  }
  // the gas velocity eliminated from the cell F rows exactly: the
  // rows' dm(v) = dmv - G P A (v - v_k), A = 1 + D (cs: P CsDragDir), so
  // rho v = p + dm(v) is the 3x3 local solve (d + G P A) dv = dm - dm_k; the stiff drag
  // at any R in one pass
  const Real gs = (cap || x.vzero) ? 0.0 : DragSlope(xh, CLW_EK, m, k, j, i);
  if (gs > 0.0) {
    Real a[3][3], r[3];
    for (int c = 0; c < 3; ++c) {   // (column c: G P A e_c + d e_c)
      Real pa[3];
      for (int b = 0; b < 3; ++b) pa[b] = (b == c) + DiagD(xh, b, c, m, k, j, i);
      if (xh.cub) CsDragDir(xh, m, k, j, i, pa);
      for (int b = 0; b < 3; ++b) a[b][c] = gs*pa[b] + ((b == c) ? d : 0.0);
      r[c] = dn[c] - x.w(m,CLW_DM+c,k,j,i);
    }
    const Real c0 = a[1][1]*a[2][2] - a[1][2]*a[2][1], c1 = a[1][2]*a[2][0] -
                    a[1][0]*a[2][2], c2 = a[1][0]*a[2][1] - a[1][1]*a[2][0];
    const Real id = d/(a[0][0]*c0 + a[0][1]*c1 + a[0][2]*c2);   // (d det^-1, Cramer)
    const Real s[3] = {
        id*(r[0]*c0 + r[1]*(a[0][2]*a[2][1] - a[0][1]*a[2][2]) +
            r[2]*(a[0][1]*a[1][2] - a[0][2]*a[1][1])),
        id*(r[0]*c1 + r[1]*(a[0][0]*a[2][2] - a[0][2]*a[2][0]) +
            r[2]*(a[0][2]*a[1][0] - a[0][0]*a[1][2])),
        id*(r[0]*c2 + r[1]*(a[0][1]*a[2][0] - a[0][0]*a[2][1]) +
            r[2]*(a[0][0]*a[1][1] - a[0][1]*a[1][0]))};
    for (int b = 0; b < 3; ++b) dn[b] = x.w(m,CLW_DM+b,k,j,i) + s[b];
  }
  for (int dir = 0; dir < 3; ++dir) {
    const Real dm = dn[dir];
    dv_max = fmax(dv_max, NanInf(fabs(dm - x.w(m,CLW_DM+dir,k,j,i))/d, dm, 0.0));
    x.w(m,CLW_DM+dir,k,j,i) = dm;
    v2 += SQR((pg[dir] + dm)/d);
  }
  v_max = fmax(v_max, std::sqrt(v2));
}

//----------------------------------------------------------------------------------------
//! \fn void VelocityCells
//! \brief VelocityUpdate's reduction over the cells, the args' type a template argument
//! (CaseArgs' one case or the general one); q: the maxima of the star's cells and of the
//! floor gas (rho < frho)

template <typename SA, typename SH>
static void VelocityCells(const SA *px, const SH *pxh, const DvceArray5D<Real> &uh,
                          const int fref, const DvceArray5D<Real> &fr,
                          const DvceArray4D<Real> &aref, const bool cap,
                          const DvceArray5D<Real> &op, const Real arad_, const Real efl,
                          const Real frho, const bool ml, const DvceArray2D<int> &mfi,
                          const int nmb, const int nx1, const int nji, const int nkji,
                          Real q[6]) {
  auto u = uh, f = fr, o = op;   // (the lambda's own views)
  auto ar = aref;
  auto mf = mfi;
  AthReduce("cln_velocity", SolveRpLb2(DevExeSpace(), 0, nmb*nkji),
  KOKKOS_LAMBDA(const int idx, Real &dv_max, Real &v_max, Real &fv_max, Real &dv_f,
                Real &v_f, Real &fv_f) {
    const SA &x = *px;   // device memory
    const SH &xh = *pxh;
    const int m = idx/nkji, k = (idx%nkji)/nji + x.ks, j = (idx%nji)/nx1 + x.js;
    const int i = idx%nx1 + x.is;
    const bool fc = u(m,IDN,k,j,i) < frho;
    Real dz = 0.0;
    const bool mg = ml && mf(m,i) > 1;
    VelocityCell(x, xh, u, fref, f, ar, cap, o, arad_, efl, m, k, j, i,
                 mg ? dz : (fc ? dv_f : dv_max), fc ? v_f : v_max, fc ? fv_f : fv_max);
  }, Kokkos::Max<Real>(q[0]), Kokkos::Max<Real>(q[1]), Kokkos::Max<Real>(q[2]),
     Kokkos::Max<Real>(q[3]), Kokkos::Max<Real>(q[4]), Kokkos::Max<Real>(q[5]));
}

//----------------------------------------------------------------------------------------
//! \fn SolvePass RadiationVet::PassSetup
//! \brief what the passes of this stage solve iterate on, their cap and tolerances

SolvePass RadiationVet::PassSetup() {
  SolvePass p;
  // Newton iteration on the gas coupling, Picard passes on the lagged slopes; one linear
  // solve without these.  closure_form = extrap1: the stage-1 solve takes the closure
  // of its own first iterate once (pass 1), else the step is first order in time; so
  // does the stage-2 solve (a stage that follows its closure quasi-statically takes the
  // line's O(dt^2) every step: first order), its sweep the rays' stage 2 (I^{n+1}).
  // The qd HO-LO iteration: pass 1 takes the rays swept with pass 0's source, the rays'
  // TD stage 1 or 2 (ClosureIterate).
  // An SDIRK2 stage iterates without feedback too: the lagged pieces the passes refresh
  // (donor q, nda w, cross flux) at the first iterate left it first order.
  const bool l1 = !HrTdLateReady();   // (the one build is stage 2's: no sweep)
  p.clos1 = cln_extrap && ((t2_solve == VET_T2S_STAGE1 && l1) ||
                           (t2_solve == VET_T2S_STAGE2 && (HrTdStage2Ok() ||
                                                           HrTdLate2())));
  // (a stage 1 that sweeps has no valid line in time: its closure goes as soon as there is
  // an iterate)
  p.cpass = (t2_solve == VET_T2S_STAGE1) ? 1 : 2;
  p.iterate = cln_feedback || p.clos1 || t2_solve != VET_T2S_NONE;
  p.t2stage = (t2_solve == VET_T2S_STAGE1 || t2_solve == VET_T2S_STAGE2);
  p.converged = !p.iterate;
  p.nmax = p.iterate ? cln_maxnl : 1;
  // passes without the gas coupling (the closure pass; the steady start's frozen
  // gas): T stays the first iterate's, the gas row is not solved (no Picard on it)
  cln_tfix = p.iterate && !cln_feedback;
  // lagged slopes settle only to the linear tolerance.  The budget: the pass's
  // tolerance (NewtonUpdate), the first solve's from the floor (restarts bitwise)
  p.tol_nl = fmax(cln_tol_nl, 10.0*cln_tol);
  cln_tolb = p.tol_nl;
  // budget norm and time error only in gas-coupled Newton passes with K1 = f(U^n) known;
  // otherwise the strict test (a closure pass's change is no time error)
  cln_bon = p.iterate && cln_feedback && (t2_ok || cln_k1ok) &&
            t2_solve != VET_T2S_NONE && !cln_vzero &&
            t2k1.extent_int(0) >= pmy_pack->nmb_thispack;
  cln_ewr = -1.0;
  return p;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FirstPass
//! \brief the first iterate: E, T, opacity, beta, donor fluxes; resets of the
//! solve's passes

void RadiationVet::FirstPass() {
  const radvet::PhaseMark ph_mark("ph:mom_start");
  const bool opu = PassCoefs();
  FirstIterate();
  if (opu) StageOpacity();
  FluxCeiling();
  if (cln_feedback) AdvectiveCoefficients();
  // the first iterate's beta (a restart, failed stage or discarded attempt does not carry
  // the last solve's) and E_k's lateral sums, which FaceDonor reads
  if (cln_feedback) RightHandSide(true);
  FaceDonor(true, !cln_feedback);
  cln_gpic = false;   // (the stall switch: the solve's history)
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FirstIterate
//! \brief first Newton iterate: E of the old vector, the momentum change of the last
//! slope (none without one), gas T in local exchange equilibrium with that E.
//! implicit_predictor: E + h K1_E instead (K1 the slope of U^n), less the reference work
//! this solve pays, where that changes the radiation temperature by less than
//! implicit_predictor_tcap.  Only the starting point: the solution does not move.

void RadiationVet::FirstIterate() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  const bool feedback = cln_feedback;
  const Real hc = dt_sub*c_light, arad_ = arad;
  FluidRef fl = FluidRef::Get(pmy_pack);
  auto uh = fl.u0;
  auto eos = fl.eos;
  auto op = opac;
  auto w = cln_w;
  auto k1 = t2k1;
  // sdirk2's stage 2 from (K1 + z K2^{n-1})/(1 + z), z = h (ch kE +
  // 4 c kP a T^4/e) the exchange stiffness: stiff cells follow the last step's stage-2
  // slope (the slow manifold's drift), slow ones the latest slope
  const bool pxc = t2_solve == VET_T2S_STAGE2;
  auto ks1 = t2k2, ks2 = t2k1;   // sdirk2 stage 2: K1 of this step, K2 of the last
  const Real ch = chat;
  const bool pred = (t2_ok || cln_k1ok) &&
                    t2_solve != VET_T2S_NONE && !cln_vzero && t2k1.extent_int(0) > nmb1;
  const bool pdm = pred && feedback;   // (the passes' first dm: the last slope's)
  const Real h = dt_sub, ecap = SQR(SQR(kPredTcap)), rtol = cln_trtol;
  const Real cl = c_light;
  SolveArgs x = MakeArgs();   // (GasMomentum: the metric |m|^2 on the cubed sphere)

  // the reference work this solve pays (RightHandSide): the slopes do not hold it, so E +
  // h K alone starts h W too high, and the one ray sweep takes pass 0's E and T
  const int fref = FrefKind();
  const bool wsp = pred && feedback && fref_wstage && !cln_vzero &&
                   (fref == VET_FREF_WB_ARAD || fref == VET_FREF_VEC);
  const bool wpa = wsp && FrefWaccOn() && !FrefWaccNow();
  auto wc = wpa ? FrefWacc() : DvceArray4D<Real>();
  const Real fra = FrefWaccShare();
  auto fr = cln_fref;
  auto aref = arad_ref;

  cln_ysl = -1;   // (a new E_k)
  SolveFor("cln_iter0", nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real eo = fmax(w(m,CLW_EO,k,j,i), 0.0);
    Real ep = pred ? eo + h*k1(m,VET_T2_E,k,j,i) : eo;
    if (pred && pxc) {
      const Real ei = feedback ? w(m,CLW_EI,k,j,i) : 0.0;
      const Real tk = (ei > 0.0) ? eos.Temperature(uh(m,IDN,k,j,i), ei) : 0.0;
      const Real z = h*ch*op(m,VET_OP_E,k,j,i) +
                     ((ei > 0.0) ? 4.0*hc*op(m,VET_OP_P,k,j,i)*arad_*SQR(SQR(tk))/ei
                                 : 0.0);
      ep = eo + h*(ks1(m,VET_T2_E,k,j,i) + z*ks2(m,VET_T2_E,k,j,i))/(1.0 + z);
    }
    w(m,CLW_RR,k,j,i) = 0.0;
    // (the momentum change too, h K: pass 0's E pays its work (v + dm/rho).dm, and the
    // stage-2 sweep takes that E: at dm = 0 the rays' source lagged by O(dt))
    Real dk[3] = {0.0, 0.0, 0.0};
    if (pdm) FaceFrameGasMomentum(x, pxc ? ks1 : k1, m, k, j, i, dk);
    for (int n = 0; n < 3; ++n) w(m,CLW_DM+n,k,j,i) = h*dk[n];
    if (wpa) {
      ep -= fra*wc(m,k,j,i);
    } else if (wsp) {
      const Real d = uh(m,IDN,k,j,i);
      Real p[3], rf[3];
      FaceFrameGasMomentum(x, uh, m, k, j, i, p);
      RefForce(x, fref, fr, aref, d, m, k, j, i, rf);
      for (int n = 0; n < 3; ++n) ep -= h*rf[n]*(p[n] + h*dk[n])/d;
    }
    const Real e = (ep > eo/ecap && ep < eo*ecap) ? ep : eo;
    w(m,CLW_EK,k,j,i) = e;
    if (feedback) {
      w(m,CLW_EP,k,j,i) = 0.0;   // beta terms of this T (RightHandSide)
      Real pg[3];   // (cubed sphere: the metric |m|^2, GasMomentum)
      GasMomentum(x, uh, m, k, j, i, pg);
      const Real gm = 1.0 - 0.5*(SQR(pg[0]) + SQR(pg[1]) + SQR(pg[2]))/
                      SQR(uh(m,IDN,k,j,i)*cl);
      w(m,CLW_T,k,j,i) = ExchangeTemperature(eos, uh(m,IDN,k,j,i),
                             hc*op(m,VET_OP_P,k,j,i)*arad_*gm,
                             w(m,CLW_EI,k,j,i) + hc*op(m,VET_OP_E,k,j,i)*e,
                             w(m,CLW_T,k,j,i), rtol);
    }
  });
  // ghosts of E_k for the gas terms, with the next exchange
  if (feedback) GhostDefer(cln_w, CLW_EK, 1, cln_edep);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::PassClosure
//! \brief pass p.n: closure, opacities and donor fluxes of the iterate, in the passes
//! that take them.  There is one sweep per step, so its state must be the stage's to
//! O(dt^2).  Pass 0's is not where gas moves fast (its E row takes the force's work and
//! the lagged pieces of the first iterate): E, T and F were first order in time there.
//! One pass follows the sweep's: the pieces lagged in that pass, F's most of
//! all, see the new closure

void RadiationVet::PassClosure(SolvePass &p) {
  const radvet::PhaseMark ph_mark("ph:mom_coef");
  const bool opu = PassCoefs();
  // (from pass p.cpass: moving_order2)
  p.clos = p.clos1 && p.n == p.cpass;
  // opacities of the iterate's T, in passes < gas_opac_passes
  p.opr = opu && p.n > 0 && p.n < cln_optn;
  // the lines see the opacities of the T their own S is of.  The faces' coefficients once,
  // after the lines, which read none
  const bool opf = p.clos && p.opr;
  if (opf) {IterateOpacity();}
  if (p.clos) {
    ClosureIterate();
    if (!p.opr) FaceCoefficients();   // (else in StageOpacity)
    if (!p.opr) FluxCeiling();
    if (!p.opr) FaceBracket();
    if (cln_feedback && !p.opr) AdvectiveCoefficients();   // (else once, below)
  }
  if (p.opr) {
    StageOpacity(!opf);
    FluxCeiling();
    AdvectiveCoefficients();
  }
  // FaceDonor: q of the iterate; CLW_L holds E_k's lateral sums unless the
  // closure, bracket or opacity refresh rewrote them (and on the cubed sphere)
  const bool made = p.clos || p.opr;
  if (p.n > 0) FaceDonor(false, made || !cln_feedback, made);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::StageOpacity
//! \brief the active cells' opacities at the Newton iterate's gas temperature (stage
//! density; where they depend on it) and the thin measure's beta of the iterate's
//! velocity, then the face coefficients and bracket that use them.  (A beta kept from
//! the solve's start lacks the stage's momentum change, in stage 2 also 1 - g of the
//! step: the blend weight w lagged by O(dt) in moving gas).  op = false: the opacities are
//! of this iterate already (IterateOpacity)

void RadiationVet::StageOpacity(const bool op) {
  if (op) {IterateOpacity();}
  FaceCoefficients(cln_opt);
  FaceBracket();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::IterateOpacity
//! \brief StageOpacity's cells: opacities at the iterate's T, the faces' depths that follow
//! them, beta of the iterate's velocity (all that a ray build reads of them)

void RadiationVet::IterateOpacity() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  FluidRef fl = FluidRef::Get(pmy_pack);
  auto uh = fl.u0;
  auto eos = fl.eos;
  auto op = opac;
  auto w = cln_w;
  const int otype = opacity_type;
  const VetOpacTab ot = otab;
  const Real kp = kappa_p, kev = kappa_e, kf = kappa_f, ks_ = kappa_s;
  const Real rref = opac_rho_ref, tref = opac_t_ref, aa = opac_a, bb = opac_b;
  if (cln_opt) {
    par_for("cln_opac", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const Real d = uh(m,IDN,k,j,i);
      Real o[4];
      VetCellOpacities(otype, ot, eos, d, w(m,CLW_T,k,j,i), kp, kev, kf, ks_, rref, tref,
                       aa, bb, o[0], o[1], o[2], o[3]);
      op(m,VET_OP_P,k,j,i) = d*o[0];
      op(m,VET_OP_E,k,j,i) = d*o[1];
      op(m,VET_OP_T,k,j,i) = d*(o[2] + o[3]);
    });
  }
  KirchFaces();   // (a constant kappa too: the depth follows the density)
  if (vray_ready) {
    VetRayBeta(true);
    vray_bft = -1.0;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::PassRows
//! \brief a pass's linear system: right-hand side, operator rows, preconditioner

void RadiationVet::PassRows(const SolvePass &p) {
  const radvet::PhaseMark ph_mark("ph:mom_rows");
  // after FaceDonor the lateral sums of E_k are its.  Pass 0's first row: FirstPass has
  // made beta, its lateral sums and p dV of this very iterate (cln_bkeep)
  cln_bkeep = p.n == 0 && !p.clos && !p.opr;
  RightHandSide(false, !(p.n > 0 && cln_xd_on), p.n > 0 || !cln_feedback);
  cln_bkeep = false;
  // the first iterate's T from the pass's gas row, then its RHS
  if (p.n == 0 && cln_feedback) {
    NewtonUpdate();   // (X is E_k: E_k and its lateral sums stay)
    RightHandSide();
  }
  PreconditionerSetup();
}

//----------------------------------------------------------------------------------------
//! \fn void AdvCoefCells
//! \brief AdvectiveCoefficients' cells, the args' type a template argument (as
//! VelocityCells); cubed sphere: v and a Cartesian (FaceFrameGasMomentum;
//! pxa: the args without the cells' frame)

template <typename SA>
static void AdvCoefCells(const SA *px, const SA *pxa, const DvceArray5D<Real> &u0,
                         const int nmb1, const int ks, const int ke, const int js, const int je,
                         const int is, const int ie) {
  auto uh = u0;
  SolveFor("cln_advcoef", nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SA &x = *px;
    const Real d = uh(m,IDN,k,j,i);
    Real v[3], a[3];
    if (x.cub) {
      FaceFrameGasMomentum(x, uh, m, k, j, i, v);
    } else {
      GasMomentum(x, uh, m, k, j, i, v);
    }
    for (int n = 0; n < 3; ++n) v[n] = (v[n] + x.w(m,CLW_DM+n,k,j,i))/d;
    AdvectCoeff(*pxa, m, k, j, i, v, a);
    for (int n = 0; n < 3; ++n) x.w(m,CLW_A1+n,k,j,i) = a[n];
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::AdvectiveCoefficients
//! \brief a_d = v_d + D_db v_b, the advective flux per unit E, v the gas velocity of the
//! old vector plus the iterate's momentum change

void RadiationVet::AdvectiveCoefficients() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  FluidRef fl = FluidRef::Get(pmy_pack);
  const SolveArgs x = MakeArgs();
  const SolveArgs *px = DevArgs(x, 0);
  SolveArgs xa = x;
  xa.cub = false;   // cubed sphere: Cartesian (FaceFrameGasMomentum)
  if (UseCase<false>(x)) {
    const auto *p = StarCase<false>::As(px);
    AdvCoefCells(p, p, fl.u0, nmb1, ks, ke, js, je, is, ie);
  } else {
    AdvCoefCells(px, DevArgs(xa, 1), fl.u0, nmb1, ks, ke, js, je, is, ie);
  }
  // their ghosts are first read after the next exchange (the RHS's); depth 1
  GhostDefer(cln_w, CLW_A1, 3, 1);
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::PassSolve
//! \brief a pass's linear solve for E; false: the passes end here (no iteration, or a
//! failed linear solve)

bool RadiationVet::PassSolve(SolvePass &p) {
  // budget: a pass whose iterate gives the next closure is solved in the strict norm;
  // pass 0 always (the budget's row scale holds the streaming c dt/dx E of thin cells,
  // which would leave their E unconverged)
  const bool cnext = p.n == 0 || (p.clos1 && p.n == p.cpass - 1);
  // (a stage's pass 0 without a closure pass too: in the budget norm to the closure
  // pass's tolerance, 0.1 newton_conv_max; H200 c491: Krylov -15/-20 %)
  if (cnext) cln_ewr = -3.0;
  cln_last = !cnext && p.n > (p.clos1 ? p.cpass : 1);
  cln_layc = true;    // (layered mesh: the Krylov vectors' ghosts piecewise constant)
  hostpump::Poke(15.0);
  p.nit = SolveBiCGStab();
  // one linear solve (no passes: no gas coupling, no closure pass) at its cap goes on
  // from its iterate, as a pass would (p.lp): the Krylov count of a thin grid grows with
  // the cells light crosses in dt, the cap does not; at most newton_maxit restarts.
  // Either way the cap is reported (VerdictSolve), never silent
  if (p.nit == -cln_maxit) ++p.ncap;
  for (int r = 1, n = p.nit; !p.iterate && n == -cln_maxit && r < cln_maxnl; ++r) {
    p.ncap += (r > 1);   // (the first: above)
    n = SolveBiCGStab();
    p.nit = (n < 0) ? n - r*cln_maxit : n + r*cln_maxit;
  }
  cln_layc = false;
  if (cnext) cln_ewr = -1.0;
  p.nit_sum += std::abs(p.nit);
  ++p.nsolve;
  if (p.nit < 0) p.dnl = std::numeric_limits<Real>::infinity();
  // a linear solve that ends at its cap leaves its iterate to the
  // pass, which is then not the last one
  p.lp = p.nit < 0 && p.n + 1 < p.nmax;
  return p.iterate && (p.nit >= 0 || p.lp);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::PassUpdate
//! \brief a pass's updates: E and gas temperature (change p.de), then face fluxes, gas
//! momentum and drag (change p.dv)

void RadiationVet::PassUpdate(SolvePass &p) {
  const radvet::PhaseMark ph_mark("ph:mom_newton");
  if (!p.t2stage && p.n + 1 == p.nmax) {   // for WorstCell
    auto sv = Kokkos::subview(cln_w.s, Kokkos::ALL, std::make_pair(CLW_EK,
                              CLW_EK + 1), Kokkos::ALL, Kokkos::ALL, Kokkos::ALL);
    RV_REALLOC(cln_wci, sv.extent(0), 1, sv.extent(2), sv.extent(3),
                    sv.extent(4));
    Kokkos::deep_copy(cln_wci, sv);
  }
  cln_ysl = -1;   // (a new E_k)
  if (cln_verbose > 1 && cln_bon) NetChange(p.n);
  p.de = NewtonUpdate();
  if (cln_bon) p.tol_nl = cln_tolb;
  p.dv = 0.0;
  if (cln_feedback) p.dv = VelocityUpdate();
  // (a stalled solve holds E and T, so its velocity settles wherever they are: the way E
  // and T still have to go, over themselves, is judged with it)
  if (cln_gpic) p.dv = fmax(p.dv, cln_dgas);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::NetChange
//! \brief verbose >= 2: the largest |X - E_k|/E of the pass, its x1 index and there the
//! row's scale over E and h c kappa_E; the largest scale over E of any cell

void RadiationVet::NetChange(const int n) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int ni = id.nx1, nji = id.nx2*ni, nkji = id.nx3*nji, is = id.is, js = id.js;
  const int ks = id.ks;
  auto w = cln_w;
  auto op = opac;
  const Real hc = dt_sub*c_light;
  Kokkos::MaxLoc<Real,int>::value_type ml;
  Real sx = 0.0;
  Kokkos::parallel_reduce("cln_net", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          pmy_pack->nmb_thispack*nkji),
  KOKKOS_LAMBDA(const int q, Kokkos::MaxLoc<Real,int>::value_type &v, Real &s) {
    const int m = q/nkji, k = ks + (q%nkji)/nji, j = js + (q%nji)/ni, i = is + q%ni;
    const Real e = fmax(fabs(w(m,CLW_EK,k,j,i)), 1.0e-300);
    const Real d = fabs(w(m,CLW_X,k,j,i) - w(m,CLW_EK,k,j,i))/e;
    if (d > v.val) {v.val = d; v.loc = q;}
    s = fmax(s, w(m,CLW_SE,k,j,i)/e);
  }, Kokkos::MaxLoc<Real,int>(ml), Kokkos::Max<Real>(sx));
  const Real gmx = GlobalReduce(ml.val, true);
  sx = GlobalReduce(sx, true);
  if (!(ml.loc >= 0 && ml.val >= gmx)) return;
  const int q = ml.loc, m = q/nkji, k = ks + (q%nkji)/nji, j = js + (q%nji)/ni;
  const int i = is + q%ni;
  DvceArray1D<Real> cv("cln_net_cell", 2);
  par_for("cln_net_cell", DevExeSpace(), 0, 0, KOKKOS_LAMBDA(const int) {
    cv(0) = w(m,CLW_SE,k,j,i)/fmax(fabs(w(m,CLW_EK,k,j,i)), 1.0e-300);
    cv(1) = hc*op(m,VET_OP_E,k,j,i);
  });
  auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), cv);
  std::printf("CLEAN NET cycle %d t2s %d pass %d dE/E %.3e at gid %d k %d j %d i %d "
              "S/E %.3e hck %.3e, largest S/E %.3e\n", pmy_pack->pmesh->ncycle, t2_solve,
              n, ml.val, pmy_pack->pmb->mb_gid.h_view(m), k - ks, j - js, i - is, h(0),
              h(1), sx);
}

//----------------------------------------------------------------------------------------
//! \fn Real RadiationVet::NewtonUpdate
//! \brief new iterate E_k = X and the gas temperature in exchange equilibrium with it
//! (absorption of max(X, 0)).
//! Returns max |dE|/E, |dT|/T.

Real RadiationVet::NewtonUpdate() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, js = indcs.js, ks = indcs.ks;
  int nx1 = indcs.nx1, nx2 = indcs.nx2, nx3 = indcs.nx3;
  int nmb = pmy_pack->nmb_thispack;
  const int nkji = nx3*nx2*nx1, nji = nx2*nx1;
  const Real hc = dt_sub*c_light, arad_ = arad;
  FluidRef fl = FluidRef::Get(pmy_pack);
  auto uh = fl.u0;
  auto eos = fl.eos;
  auto op = opac;
  auto w = cln_w;
  const bool gfd = cln_feedback;
  const bool tfix = cln_tfix;
  const bool gpic = cln_gpic && gfd && !tfix;   // (this pass's rows: no gas slope)
  // the budget: changes over the rows' gross terms, and the time error
  // h/2 |f(Y) - f(U^n)| of the iterate (Heun against Euler, K1 = f(U^n))
  const bool bud = cln_bon;
  const bool net = bud && cln_acc > 0.0;   // (newton_acc: over E and T themselves)
  const bool kok = bud && !net && (t2_ok || cln_k1ok) && t2_solve != VET_T2S_NONE &&
                   !cln_vzero && t2k1.extent_int(0) >= nmb;
  const Real h = dt_sub, rtol = cln_trtol;
  auto k1 = t2k1;

  // (merged groups: one T root per group, of the group's mean eint + kick heat; the other
  // terms of its row are group values already, RightHandSide)
  const bool ml = MlatSolve() && gfd && !tfix;
  DvceArray5D<Real> mq;
  if (ml) {
    mq = ScratchView<DvceArray5D<Real>>("cln_mlt", nmb, 1, uh.extent_int(2),
                                        uh.extent_int(3), uh.extent_int(4));
    SolveFor("cln_newton_ml", nmb - 1, ks, ks+nx3-1, js, js+nx2-1, is, is+nx1-1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      Real hf = 0.0;
      for (int c = 0; c < 3; ++c) hf += 0.5*SQR(w(m,CLW_DM+c,k,j,i))/uh(m,IDN,k,j,i);
      mq(m,0,k,j,i) = w(m,CLW_EI,k,j,i) + hf;
    });
    MlatMean(mq, 0);
  }
  // relative floors (NORMAUDIT A3/A4, as the budget's SE/SG floors in rhs.cpp): the
  // per-cell |dE|/|E|, |dT|/T and the round-off level over 1e-12 x the global max |E|
  // and T of the iterate, so faint cells (shadows, the outer atmosphere) neither stall
  // the strict test nor inflate cln_fe
  {
    Real emx = 0.0, tmx = 0.0;
    Kokkos::parallel_reduce("cln_newton_ref", SolveRp256(DevExeSpace(), 0, nmb*nkji),
    KOKKOS_LAMBDA(const int idx, Real &ea, Real &ta) {
      const int m = idx/nkji, k = ks + (idx%nkji)/nji, j = js + (idx%nji)/nx1;
      const int i = is + idx%nx1;
      ea = fmax(ea, fabs(w(m,CLW_EK,k,j,i)));
      ta = fmax(ta, w(m,CLW_T,k,j,i));
    }, Kokkos::Max<Real>(emx), Kokkos::Max<Real>(tmx));
    Real v[2] = {emx, tmx};
    MaxOverRanks(v, 2);
    cln_efl = fmax(1.0e-12*v[0], 1.0e-300);
    cln_tfl = fmax(1.0e-12*v[1], 1.0e-300);
  }
  const Real efl = cln_efl, tfl = cln_tfl;
  Real change = 0.0, femax = 0.0, ermax = 0.0, gasmax = 0.0, more = 0.0;
  const Real tgas = fmax(cln_dvtol, cln_tolb);   // (what p.dv is tested with)
  // CUDA: 4 blocks of 256 per SM; the reduction keeps its blocks and grid (bitwise)
  using NewtonRp =
      Kokkos::RangePolicy<DevExeSpace, Kokkos::LaunchBounds<256, SolveLbMb(4)>>;
  AthReduce("cln_newton", NewtonRp(DevExeSpace(), 0, nmb*nkji),
  KOKKOS_LAMBDA(const int idx, Real &dmax, Real &fe_max, Real &er_max, Real &dg_max,
                Real &pmore) {
    int m = idx/nkji;
    int k = (idx - m*nkji)/nji;
    int j = (idx - m*nkji - k*nji)/nx1;
    int i = idx - m*nkji - k*nji - j*nx1;
    k += ks;
    j += js;
    i += is;
    const Real e_old = w(m,CLW_EK,k,j,i);
    const Real t_old = w(m,CLW_T,k,j,i);
    // (the iterate unclipped: a clip re-opens a floor cell's whole row residual every
    // pass, and Eisenstat-Walker's forcing stays at 0.1)
    const Real e = w(m,CLW_X,k,j,i), ex = fmax(e, 0.0), g = w(m,CLW_GM,k,j,i);
    // the gas takes the Doppler part hc kE dop E of sb at X, as the E row in r
    // (lagged at E_k, T and E drifted apart pass by pass in moving opaque cells)
    if (gfd) w(m,CLW_EP,k,j,i) -= w(m,CLW_JV+1,k,j,i)*(e - e_old);
    const Real hcke = hc*op(m,VET_OP_E,k,j,i);
    // (the gas also takes the kick's heat dm.dm/(2 rho), as the write-back's root)
    Real hf = 0.0;
    for (int c = 0; gfd && c < 3; ++c) hf += 0.5*SQR(w(m,CLW_DM+c,k,j,i))/uh(m,IDN,k,j,i);
    const Real t = tfix ? t_old : ExchangeTemperature(eos, uh(m,IDN,k,j,i),
        hc*op(m,VET_OP_P,k,j,i)*g*arad_,
        (ml ? mq(m,0,k,j,i) : w(m,CLW_EI,k,j,i) + hf) + hcke*ex + w(m,CLW_EP,k,j,i),
        t_old, rtol);
    w(m,CLW_EK,k,j,i) = e;
    w(m,CLW_T,k,j,i) = t;
    // (without the gas Newton slope a pass leaves r = s/(cg + s) of the way to the root, s
    // and cg the slopes of the exchange and of the gas energy: the change over 1 - r is
    // what the slope would take.  In opaque gas 1 - r ~ 1e-7: a stalled solve's change was
    // nothing there, and it read as settled far from its root)
    Real rem = 1.0;
    if (gpic) {
      const Real d = uh(m,IDN,k,j,i);
      Real e1, p, chi_rho, chi_t, cv;
      eos.ThermoAt(d, t, e1, p, chi_rho, chi_t, cv);
      rem += 4.0*hc*op(m,VET_OP_P,k,j,i)*g*arad_*t*t*t/(d*cv);
    }
    const Real de = rem*fabs(e - e_old)/fmax(fmax(fabs(e), fabs(e_old)), efl);
    const Real dt = rem*fabs(t - t_old)/fmax(fmax(t, t_old), tfl);
    if (gpic) {
      const Real way = NanInf(fmax(de, dt), e, t);
      dg_max = fmax(dg_max, way);
      if (way > tgas) pmore = fmax(pmore, rem*log(way/tgas));   // (passes at 1 - 1/rem)
    }
    if (bud && !net) {
      const Real d = uh(m,IDN,k,j,i), se = w(m,CLW_SE,k,j,i);
      Real e1, e0, p, chi_rho, chi_t, cv;
      eos.ThermoAt(d, t, e1, p, chi_rho, chi_t, cv);
      eos.ThermoAt(d, t_old, e0, p, chi_rho, chi_t, cv);
      dmax = fmax(dmax, NanInf(rem*fmax(fabs(e - e_old)/se,
                                        fabs(e1 - e0)/w(m,CLW_SG,k,j,i)), e, t));
      if (kok) er_max = fmax(er_max, 0.5*fabs(e - w(m,CLW_EO,k,j,i) -
                                              h*k1(m,VET_T2_E,k,j,i))/se);
    } else {
      dmax = fmax(dmax, NanInf(fmax(de, dt), e, t));
    }
    // round-off level of E (its terms over E)
    fe_max = fmax(fe_max, (fabs(e)*(1.0 + hc*op(m,VET_OP_E,k,j,i)) +
        fabs(w(m,CLW_EO,k,j,i)) + hc*op(m,VET_OP_P,k,j,i)*arad_*SQR(SQR(t)))/
        fmax(fabs(e), efl));
  }, Kokkos::Max<Real>(change), Kokkos::Max<Real>(femax), Kokkos::Max<Real>(ermax),
     Kokkos::Max<Real>(gasmax), Kokkos::Max<Real>(more));
  // one reduction over the ranks
  Real mx[5] = {change, femax, ermax, gasmax, more};
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, mx, 5, MPI_ATHENA_REAL, MPI_MAX, MPI_COMM_WORLD);
#endif
  change = mx[0]; femax = mx[1]; ermax = mx[2];
  cln_dgas = mx[3];
  cln_pmore = mx[4];
  cln_fe = std::numeric_limits<Real>::epsilon()*femax;
  if (net) {
    cln_tolb = cln_acc;
  } else if (bud) {   // (the tolerance of the next test and solve; for settled, the level of a
    // change the linear solve fixes at the floor, its 0.1 tfl in the budget's norm)
    // (a step dt_retry redoes keeps it: a cut dt need not lower the change; the time
    // error goes down to newton_tol)
    const Real tfl = fmax(cln_tol_nl, 10.0*cln_tol);
    cln_tolb = kok ? fmin(fmax(ermax, cln_tol_nl), cln_bmax) : tfl;
    cln_fe = 0.1*tfl;
  }
  // the ghosts of the new E_k, for the velocity update, the next RHS and the write-back's
  // cross flux (without feedback too: a stage's passes change E_k)
  GhostFill(cln_w, CLW_EK, 1, 0, cln_edep);
  return change;
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::MlatSolve
//! \brief true where the solve takes each merged lateral group (<hydro>/merge_lat) as ONE
//! cell: with P the volume mean over a group it solves P A P E = P B (MlatMean of B, of
//! A x and of M^-1 x, so E is uniform in a group: nothing crosses its inner faces and the
//! outer ones are summed), and the gas rows of a group get one pdv work, one heating, one
//! T and one momentum change (the hydro's group value).  The average after the solve then
//! finds round-off only, and the stage's slopes are the merged system's.

bool RadiationVet::MlatSolve() const {
  hydro::Hydro *ph = pmy_pack->phydro;
  if (ph == nullptr || ph->pmlat == nullptr || !ph->pmlat->on || !ph->pmlat->one) {
    return false;
  }
  ph->pmlat->Build();
  return ph->pmlat->imax_loc >= 0;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::MlatMean
//! \brief a(m,n,k,j,i) of every merged group to its volume mean, in a fixed order

void RadiationVet::MlatMean(const DvceArray5D<Real> &a, const int n) {
  if (!MlatSolve()) return;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int js = id.js, ks = id.ks;
  auto fi = pmy_pack->phydro->pmlat->fi;
  auto vol = pmy_pack->pcoord->volume;
  auto q = a;
  par_for("cln_mlmean", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, ks, id.ke, js,
          id.je, id.is, pmy_pack->phydro->pmlat->imax_loc,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const int f = fi(m,i);
    if (f <= 1 || (j - js) % f != 0 || (k - ks) % f != 0) return;
    Real v = 0.0, s = 0.0;
    for (int kk = k; kk < k + f; ++kk) {
      for (int jj = j; jj < j + f; ++jj) {
        v += vol(m,kk,jj,i);
        s += vol(m,kk,jj,i)*q(m,n,kk,jj,i);
      }
    }
    s /= v;
    for (int kk = k; kk < k + f; ++kk) {
      for (int jj = j; jj < j + f; ++jj) q(m,n,kk,jj,i) = s;
    }
  });
}

void RadiationVet::MlatMean(const int slot) {
  if (MlatSolve()) MlatMean(cln_w.Arr(slot), cln_w.Idx(slot));
}

//----------------------------------------------------------------------------------------
//! \fn Real RadiationVet::MlatMomentum
//! \brief the iterate's momentum change (CLW_DM) of every merged group as the hydro
//! merges it (MergeLat::Average's velocity modes; rho is uniform in a group); returns its
//! largest change |dv| from old (this rank)

Real RadiationVet::MlatMomentum(const DvceArray5D<Real> &old) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, il = id.is;
  const int iu = pmy_pack->phydro->pmlat->imax_loc;
  auto uh = FluidRef::Get(pmy_pack).u0;
  auto q = ScratchView<DvceArray5D<Real>>("cln_mlq", nmb, 4, uh.extent_int(2),
                                          uh.extent_int(3), uh.extent_int(4));
  SolveArgs x = MakeArgs();
  const SolveArgs *px = DevArgs(x, 0);
  auto fi = pmy_pack->phydro->pmlat->fi;
  par_for("cln_mlm0", DevExeSpace(), 0, nmb - 1, id.ks, id.ke, id.js, id.je, il, iu,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SolveArgs &x = *px;
    Real dy[3], dh[3];
    for (int n = 0; n < 3; ++n) dy[n] = dh[n] = x.w(m,CLW_DM+n,k,j,i);
    if (x.cub) {
      ToHydroFrame(x, m, k, j, i, dy);
      GasChange(x, m, k, j, i, dy, dh);
    }
    q(m,IDN,k,j,i) = 1.0;
    for (int n = 0; n < 3; ++n) q(m,IM1+n,k,j,i) = dh[n];
  });
  DvceArray4D<Real> nophi;
  pmy_pack->phydro->pmlat->Average(q, VET_NVAR, VET_NVAR, 1, nophi, false);
  Real dv = 0.0;
  const int nj = id.nx2, nk = id.nx3, ni = iu - il + 1, js = id.js, ks = id.ks;
  Kokkos::parallel_reduce("cln_mlm1", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          nmb*nk*nj*ni),
  KOKKOS_LAMBDA(const int idx, Real &mx) {
    const SolveArgs &x = *px;
    const int m = idx/(nk*nj*ni), k = ks + (idx/(nj*ni)) % nk, j = js + (idx/ni) % nj;
    const int i = il + idx % ni;
    if (fi(m,i) <= 1) return;
    Real p[3];
    FaceFrameGasMomentum(x, q, m, k, j, i, p);
    for (int n = 0; n < 3; ++n) {
      x.w(m,CLW_DM+n,k,j,i) = p[n];
      mx = fmax(mx, fabs(p[n] - old(m,n,k,j,i))/uh(m,IDN,k,j,i));
    }
  }, Kokkos::Max<Real>(dv));
  return dv;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::MlatSlopes
//! \brief a stage's slopes (VET_T2_*: E, the gas's momenta and energy) of every merged
//! group as its group values: the next stage starts from the group's increments (the
//! solve's old gas, OldVector, is not averaged after they are added)

void RadiationVet::MlatSlopes(const DvceArray5D<Real> &sl) {
  if (!MlatSolve()) return;
  MlatMean(sl, VET_T2_E);
  MlatMean(sl, VET_T2_EN);
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, iu = pmy_pack->phydro->pmlat->imax_loc;
  auto q = ScratchView<DvceArray5D<Real>>("cln_mlq", nmb, 4, sl.extent_int(2),
                                          sl.extent_int(3), sl.extent_int(4));
  auto k1 = sl;
  par_for("cln_mls0", DevExeSpace(), 0, nmb - 1, id.ks, id.ke, id.js, id.je, id.is, iu,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    q(m,0,k,j,i) = 1.0;
    for (int n = 0; n < 3; ++n) q(m,1+n,k,j,i) = k1(m,VET_T2_M1+n,k,j,i);
  });
  DvceArray4D<Real> nophi;
  pmy_pack->phydro->pmlat->Average(q, VET_NVAR, VET_NVAR, 1, nophi, false);
  auto fi = pmy_pack->phydro->pmlat->fi;
  par_for("cln_mls1", DevExeSpace(), 0, nmb - 1, id.ks, id.ke, id.js, id.je, id.is, iu,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    if (fi(m,i) <= 1) return;
    for (int n = 0; n < 3; ++n) k1(m,VET_T2_M1+n,k,j,i) = q(m,1+n,k,j,i);
  });
}

//----------------------------------------------------------------------------------------
//! \fn Real RadiationVet::VelocityUpdate
//! \brief momentum change of the new iterate less force_reference's reference force, and
//! the new velocity's advective coefficients.  Returns max |dv| over max |v|.

Real RadiationVet::VelocityUpdate() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, js = indcs.js, ks = indcs.ks;
  int nx1 = indcs.nx1, nx2 = indcs.nx2, nx3 = indcs.nx3;
  int nmb = pmy_pack->nmb_thispack;
  const int nkji = nx3*nx2*nx1, nji = nx2*nx1;
  CsLateralStress(CLW_EK);   // E_k's ghosts: NewtonUpdate
  SolveArgs x = MakeArgs(), xh = x;
  xh.hi = true;
  // the cell F rows of E_k, so the gas momentum of the iterate takes their
  // h chi_T (F - a E_k)/c, not the last write-back's F
  HrCellFlux(CLW_EK, false);
  FluidRef fl = FluidRef::Get(pmy_pack);
  auto uh = fl.u0;
  auto op = opac;
  const Real arad_ = arad, efl = cln_efl;   // (this pass's NewtonUpdate)
  const int fref = FrefKind();
  const bool cap = (fref == VET_FREF_CLEAN) && !cln_fref_set && !cln_vzero;
  auto fr = cln_fref;
  auto aref = arad_ref;

  // floor gas (rho < floorcap_rho) against its own |v| max, the rest against theirs: the
  // floor's fast gas does not loosen the star's test (no floorcap: unchanged)
  Real dvmax = 0.0, vmax = 0.0, fvmax = 0.0, dvf = 0.0, vf = 0.0, fvf = 0.0;
  // (a merged group's change: of its group value, MlatMomentum)
  const bool ml = MlatSolve();
  auto mfi = ml ? pmy_pack->phydro->pmlat->fi : DvceArray2D<int>();
  DvceArray5D<Real> dmo;
  if (ml) {
    // (3 slots of the write-back's)
    dmo = ScratchView<DvceArray5D<Real>>("cln_mlb", nmb, 7, uh.extent_int(2),
                                         uh.extent_int(3), uh.extent_int(4));
    auto w = cln_w;
    SolveFor("cln_mldm0", nmb - 1, ks, ks+nx3-1, js, js+nx2-1, is, is+nx1-1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      for (int n = 0; n < 3; ++n) dmo(m,n,k,j,i) = w(m,CLW_DM+n,k,j,i);
    });
  }
  const Real frho = fcap_rho;
  const SolveArgs *px = DevArgs(x, 0), *pxh = DevArgs(xh, 1);
  Real q[6];
  auto cells = [&](const auto *pa, const auto *ph) {
    VelocityCells(pa, ph, uh, fref, fr, aref, cap, op, arad_, efl, frho, ml, mfi, nmb,
                  nx1, nji, nkji, q);
  };
  WithCase(x, [&](auto c) {cells(c.As(px), c.template As<4>(pxh));});
  dvmax = q[0], vmax = q[1], fvmax = q[2], dvf = q[3], vf = q[4], fvf = q[5];
  if (ml) dvmax = fmax(dvmax, MlatMomentum(dmo));
  ReduceMax(dvmax, vmax, fvmax);
  ReduceMax(dvf, vf, fvf);
  AdvectiveCoefficients();
  vmax = fmax(vmax, 1.0e-300);
  vf = fmax(vf, 1.0e-300);
  cln_fv = std::numeric_limits<Real>::epsilon()*fmax(fvmax/vmax, fvf/vf);
  return fmax(dvmax/vmax, dvf/vf);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CopyIterate
//! \brief the solution is the last Newton iterate

void RadiationVet::CopyIterate() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  auto w = cln_w;
  if (cln_ysl == CLW_EK) cln_ysl = CLW_X;   // (the same E)
  SolveFor("cln_copy", nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    w(m,CLW_X,k,j,i) = w(m,CLW_EK,k,j,i);
  });
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::PassSettled
//! \brief the stop test of the passes; also the stall switch of the gas Newton slope

bool RadiationVet::PassSettled(SolvePass &p) {
  const radvet::PhaseMark ph_mark("ph:mom_newton");
  p.dnl0 = (p.n + 1 == p.nmax) ? p.dnl : -1.0;
  p.dnl = fmax(p.de, p.dv);
  // a change that is not finite (a diverged iterate) settles at no later pass: the solve
  // ends here unconverged, printed and counted (the stage then takes its BE redo)
  if (!std::isfinite(p.dnl)) {
    cln_nnfin += 1.0;
    if (global_variable::my_rank == 0) {
      std::printf("CLEAN WARNING cycle %d t2s %d pass %d: the pass change is not finite, "
                  "the solve stops unconverged (%.0f so far)\n", pmy_pack->pmesh->ncycle,
                  t2_solve, p.n, cln_nnfin);
    }
    if (p.nit >= 0) p.nit = -1;
    return true;
  }
  // a stalled solve whose gas has more passes to go than are left ends here, unconverged
  if (cln_gpic && cln_pmore > p.nmax - 1 - p.n) {
    if (global_variable::my_rank == 0) {
      std::printf("CLEAN WARNING cycle %d t2s %d pass %d: stalled, E and T still %.1e of "
                  "themselves away, %.1e passes: the solve stops unconverged\n",
                  pmy_pack->pmesh->ncycle, t2_solve, p.n, cln_dgas, cln_pmore);
    }
    if (p.nit >= 0) p.nit = -1;
    return true;
  }
  // a stalled solve (pass + 1 >= 6, the minimum over the last 4 passes >= 1/2 the one
  // before, up at least twice in the window) drops the gas Newton slope for its
  // remaining passes: the gas T takes the bracketed root of its row, a contraction
  // (Newton cycles where c_v jumps, e.g. H ionisation).  Deterministic: restarts bitwise.
  if (!cln_gpic) {
    p.rhist.push_back(p.dnl);
    constexpr int nw = 4;
    if (p.n + 1 >= 6) {
      Real mwin = 1.0e300, mpre = 1.0e300;
      int nup = 0;
      for (int q = 0; q <= p.n; ++q) {
        if (q > p.n - nw) {
          mwin = fmin(mwin, p.rhist[q]);
          if (p.rhist[q] > p.rhist[q-1]) ++nup;
        } else {
          mpre = fmin(mpre, p.rhist[q]);
        }
      }
      if (mwin >= 0.5*mpre && nup >= 2) {
        cln_gpic = true;
        cln_ngnsw += 1.0;
        if (global_variable::my_rank == 0) {
          std::printf("CLEAN GNSW cycle %d t2s %d pass %d: stalled, the gas Newton "
                      "slope off (%.0f so far)\n", pmy_pack->pmesh->ncycle, t2_solve,
                      p.n, cln_ngnsw);
        }
      }
    }
  }
  // strict test: stop at 0.1 x the first pass's change, at most 1e-4
  if (!cln_bon && p.n == 0) p.trel = fmin(0.1*p.dnl, 1.0e-4);
  p.tol_nl = fmax(p.tol_nl, p.trel);
  // verbose >= 2: each pass's changes against the tolerance it is tested with
  if (cln_verbose > 1 && global_variable::my_rank == 0) {
    std::printf("CLEAN PASS cycle %d t2s %d pass %d it %d de %.3e dv %.3e tol %.3e "
                "fe %.3e fv %.3e%s%s\n", pmy_pack->pmesh->ncycle, t2_solve, p.n,
                p.nit, p.de, p.dv, p.tol_nl, cln_fe, cln_fv, p.clos ? " clos" : "",
                p.opr ? " opac" : "");
  }
  if (p.lp) {
    p.de0 = p.de;
    p.dv0 = p.dv;
    return false;
  }
  // (budget passes: also settled when the remaining correction the contraction
  // r = d/d0 < 1/2 predicts, d r/(1 - r), is below the time-error tolerance; from the
  // third pass on and past the sweep's: a new closure and opacities make d/d0 no
  // contraction; nor is it one without the gas Newton slope, where a pass goes 1 - r of the
  // way at any d/d0)
  const bool ct = cln_bon && !cln_gpic && p.n > (p.clos1 ? p.cpass : 1);
  auto rem = [&](const Real d, const Real d0, const Real t) {
    return ct && d < 0.5*d0 && d*d < t*(d0 - d);
  };
  // the velocity test at max(tol_nl, newton_dv_tol) (unnamed: tol_nl, bitwise)
  const Real tv = fmax((cln_bon && cln_acc > 0.0) ? fmin(p.tol_nl, cln_bmax) : p.tol_nl,
                       cln_dvtol);
  const bool lo = (p.Settled(p.de, p.de0, cln_fe) || rem(p.de, p.de0, p.tol_nl)) &&
                  (p.Settled(p.dv, p.dv0, cln_fv, tv) || rem(p.dv, p.dv0, tv)) &&
                  !(p.clos1 && p.n <= p.cpass) &&
                  !(cln_bon && cln_acc > 0.0 && !(cln_rlin <= cln_acc));
  if (lo) {
    p.converged = true;
    return true;
  }
  p.de0 = p.de;
  p.dv0 = p.dv;
  return false;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::WorstCell
//! \brief CLEAN WORST diagnostic of an unconverged backward-Euler solve: its kind from
//! the last two changes (STALL: fell less than 2x) and the cell of the largest |dE|/S

void RadiationVet::WorstCell(const Real dnl, const Real dnl0) {
  const bool ok = std::isfinite(dnl) && dnl0 >= 0.0 && cln_bon;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int ni = id.nx1, nji = id.nx2*ni, nkji = id.nx3*nji, is = id.is, js = id.js;
  const int ks = id.ks;
  auto w = cln_w;
  auto ci = cln_wci;
  auto op = opac;
  Kokkos::MaxLoc<Real,int>::value_type ml;
  Kokkos::parallel_reduce("cln_worst", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          ok ? pmy_pack->nmb_thispack*nkji : 0),
  KOKKOS_LAMBDA(const int q, Kokkos::MaxLoc<Real,int>::value_type &v) {
    const int m = q/nkji, k = ks + (q%nkji)/nji, j = js + (q%nji)/ni, i = is + q%ni;
    const Real d = fabs(w(m,CLW_EK,k,j,i) - ci(m,0,k,j,i))/w(m,CLW_SE,k,j,i);
    if (d > v.val) {v.val = d; v.loc = q;}
  }, Kokkos::MaxLoc<Real,int>(ml));
  const Real gmx = GlobalReduce(ml.val, true);
  if (ok ? !(ml.loc >= 0 && ml.val >= gmx) : global_variable::my_rank != 0) return;
  const int q = std::max(ml.loc, 0), m = q/nkji, k = ks + (q%nkji)/nji;
  const int j = js + (q%nji)/ni, i = is + q%ni;
  DvceArray1D<Real> cv("cln_worst", 5);
  if (ok) {
    par_for("cln_worst_cell", DevExeSpace(), 0, 0, KOKKOS_LAMBDA(const int) {
      cv(0) = w(m,CLW_EK,k,j,i);
      cv(1) = w(m,CLW_EO,k,j,i);
      cv(2) = w(m,CLW_T,k,j,i);
      cv(3) = w(m,CLW_SE,k,j,i);
      cv(4) = op(m,VET_OP_T,k,j,i);
    });
  }
  auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), cv);
  std::printf("CLEAN WORST cycle %d %s last change %.3e (before %.3e) gid %d k %d j %d "
              "i %d E %.6e E_old %.6e T %.6e S %.3e chi_T %.3e\n",
              pmy_pack->pmesh->ncycle,
              !std::isfinite(dnl) ? "BREAKDOWN" : (dnl0 < 0.0 ? "?" : (dnl > 2.0*dnl0 ?
              "DIVERGE" : (dnl > 0.5*dnl0 ? "STALL" : "SLOW"))), dnl, dnl0,
              ok ? pmy_pack->pmb->mb_gid.h_view(m) : -1, k, j, i, h(0), h(1), h(2), h(3),
              h(4));
}

//----------------------------------------------------------------------------------------
//! \fn void RealFacesDir
//! \brief CountUnrealizable's faces normal to n (n and the args' type template arguments,
//! as RhsFacesDir): the flux of X into CLF_PT; n1, n2 += the counts R1 (n = 0), R2

template <int n, typename SA>
static void RealFacesDir(const SA *px, const int nmb, const int nx1, const int nx2,
                         const int nx3, const Real zero, Real &n1, Real &n2,
                         const bool phr) {
  constexpr int di = (n == 0), dj = (n == 1), dk = (n == 2);
  const int f1 = nx1 + di, f2 = nx2 + dj, f3 = nx3 + dk, fji = f2*f1, fkji = f3*fji;
  Real r1 = 0.0, r2 = 0.0;
  Kokkos::parallel_reduce("cln_real", SolveRpLb2(DevExeSpace(), 0, nmb*fkji),
  KOKKOS_LAMBDA(const int idx, Real &q1, Real &q2) {
    const SA &x = *px;   // in device memory: no per-thread copy
    const int m = idx/fkji, kr = (idx%fkji)/fji, jr = (idx%fji)/f1, ir = idx%f1;
    const bool cell = (ir < nx1 && jr < nx2 && kr < nx3);   // its low face
    const int k = kr + x.ks, j = jr + x.js, i = ir + x.is;
    const Real el = x.w(m,CLW_X,k-dk,j-dj,i-di), er = x.w(m,CLW_X,k,j,i);
    if (n == 0 && cell && !(er >= -zero)) q1 += 1.0;
    const bool bf = IsBoundaryFace(x, n, m, k, j, i);
    Real f = 0.0;
    if (phr) {   // phi_rows: al X_L + ar X_R + source of the rows (PreconditionerSetup)
      const Real al = x.fc[n](m,CLF_QL,k,j,i), ar = x.fc[n](m,CLF_QL+1,k,j,i);
      const int z = EndFace(x, n, m, k, j, i);
      f = x.fc[n](m,CLF_QL+2,k,j,i) +
          (al != 0.0 ? al*((z > 0) ? x.w(m,CLW_X,k,j,i+1) : el) : 0.0) +
          (ar != 0.0 ? ar*((z < 0) ? x.w(m,CLW_X,k,j,i-2) : er) : 0.0);
      if (bf) x.fc[n](m,CLF_PT,k,j,i) = f;
    }
    if (bf) return;
    if (!phr) f = FaceFluxBody<n>(x, CLW_X, n, m, k, j, i, true);
    x.fc[n](m,CLF_PT,k,j,i) = f;   // for WriteBack, next (QL is free)
    const Real ed = (f > 0.0) ? el : er;
    const bool r = !(fabs(f) <= (1.0 + 1.0e-12)*x.c*ed + x.c*zero);
    if (r) q2 += 1.0;
    // the telegraph branch at its bound c E in the last pass (FluxCeiling), where used
    if (x.fc[n](m,CLF_TH,k,j,i) < 0.0 && x.fc[n](m,CLF_W,k,j,i) < 1.0) {
      ClampCount(x.ccnt, VET_CC_KM);
    }
  }, Kokkos::Sum<Real>(r1), Kokkos::Sum<Real>(r2));
  n1 += r1;
  n2 += r2;
}

//----------------------------------------------------------------------------------------
//! \fn int RadiationVet::CountUnrealizable
//! \brief realizability of the solution X beyond the solver tolerance (10
//! solver_tol max|B|).  R1: cells with E < 0 (cln_nr1); R2: interior faces whose flux
//! exceeds c E of the donor (cln_nr2).  Returns cln_nr1 + cln_nr2.

int RadiationVet::CountUnrealizable() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, js = indcs.js, ks = indcs.ks;
  int nx1 = indcs.nx1, nx2 = indcs.nx2, nx3 = indcs.nx3;
  int nmb = pmy_pack->nmb_thispack;
  const int nkji = nx3*nx2*nx1, nji = nx2*nx1;
  GhostFill(cln_w, CLW_X, 1);
  CsLateralStress(CLW_X);
  SolveArgs x = MakeArgs();
  Real bmax = 0.0;
  Kokkos::parallel_reduce("cln_bmax", Kokkos::RangePolicy<>(DevExeSpace(), 0, nmb*nkji),
  KOKKOS_LAMBDA(const int idx, Real &b_max) {
    int m = idx/nkji;
    int k = (idx - m*nkji)/nji;
    int j = (idx - m*nkji - k*nji)/nx1;
    int i = idx - m*nkji - k*nji - j*nx1;
    b_max = fmax(b_max, fabs(x.w(m,CLW_B,k+ks,j+js,i+is)));
  }, Kokkos::Max<Real>(bmax));
  const Real zero = 10.0*cln_tol*GlobalReduce(bmax, true);
  Real n1 = 0.0, n2 = 0.0;
  const SolveArgs *px = DevArgs(x, 0);
  const bool phr = cln_phir;
  WithCase(x, [&](auto c) {
    RealFacesDir<0>(c.As(px), nmb, nx1, nx2, nx3, zero, n1, n2, phr);
    if (x.nf > 1) RealFacesDir<1>(c.As(px), nmb, nx1, nx2, nx3, zero, n1, n2, phr);
    if (x.nf > 2) RealFacesDir<2>(c.As(px), nmb, nx1, nx2, nx3, zero, n1, n2, phr);
  });
  Real nr[2] = {n1, n2};
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, nr, 2, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
  cln_nr1 = static_cast<int>(nr[0]);
  cln_nr2 = static_cast<int>(nr[1]);
  return cln_nr1 + cln_nr2;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::SolveEnd
//! \brief the solution of the passes: its iterate, realizability and positivity counts

void RadiationVet::SolveEnd(SolvePass &p) {
  const radvet::PhaseMark ph_mark("ph:mom_end");
  if (p.iterate) CopyIterate();
  // R1, R2 of the solution, counted
  CountUnrealizable();
  p.nfirst = {cln_nr1, cln_nr2};
  if (!p.converged) {
    p.nit = -std::abs(p.nit) - 1;
  }
  // its rays were not finite (RaysBad): as an unconverged solve; no dt_retry: the end
  if (cln_raybad) {
    if (!dtr_on && !p.t2stage && !cln_insteady) RadVetFatal("the rays are not finite");
    if (p.nit >= 0) p.nit = -p.nit - 1;
    p.dnl = std::numeric_limits<Real>::infinity();
    cln_raybad = false;
  }

  // positivity of the solution: E < 0 beyond 10 tol max|B|, CountUnrealizable's R1
  // (WriteBack raises those within it to zero, counted)
  p.nneg = cln_nr1;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::VerdictSolve
//! \brief what an unconverged solve means (a failed stage, dt_retry, FATAL or a warning),
//! and the CLEAN line of the solve

void RadiationVet::VerdictSolve(const SolvePass &p) {
  if (p.nit < 0) cln_nfail += 1.0;
  if (p.nneg > 0) cln_nneg += 1.0;
  // an unconverged backward-Euler solve fails the cycle: with <time>/dt_retry it is
  // retaken at a smaller dt (a failed stage is redone by backward Euler via t2_fail);
  // without, the run stops if the last change exceeds implicit_resid_fatal
  if (p.nit < 0 && !p.t2stage) {
    const bool fatal = !dtr_on && impl_res_fatal > 0.0 && !(p.dnl <= impl_res_fatal);
    if (dtr_on) {
      if (!dtr_fail) {
        dtr_why = 1;
        dtr_resid = -1.0;
      }
      dtr_fail = true;
    }
    if (global_variable::my_rank == 0) {
      std::printf("CLEAN WARNING cycle %d: backward-Euler solve not converged (%s, %d "
                  "so far; last change %.3e)\n", pmy_pack->pmesh->ncycle,
                  dtr_on ? "dt_retry" : (fatal ? "no dt_retry: > 1e-2" :
                  "no dt_retry: accepted"), static_cast<int>(cln_nfail), p.dnl);
    }
    WorstCell(p.dnl, p.dnl0);
    if (fatal) RadVetFatal("<rad_vet> clean: a backward-Euler solve did not converge and "
                           "its last change exceeds 1e-2 (turn on time/dt_retry)");
  }
  // linear solves that met solver_maxit and went on from their iterate: a warning only
  // where the solve did not end converged (a steady pass, h -> infinity, takes more
  // iterations than a cycle's; its solution does not depend on the cap)
  if (p.ncap > 0 && global_variable::my_rank == 0) {
    std::printf("CLEAN %s cycle %d t2s %d: %d of %d linear solves at solver_maxit %d "
                "(the last |r| %.3e, tol %.3e) went on from their iterate: %s after %d "
                "iterations\n", (p.nit < 0) ? "WARNING" : "NOTE", pmy_pack->pmesh->ncycle,
                t2_solve, p.ncap, p.nsolve, cln_maxit, cln_capr[0], cln_capr[1],
                (p.nit < 0) ? "not converged" : "converged", p.nit_sum);
  }
  if (dtr_redo && p.nit >= 0 && global_variable::my_rank == 0) {
    std::printf("CLEAN RETRY cycle %d t2s %d: the redone step's solve converged (last "
                "change %.3e, tolerance %.3e)\n", pmy_pack->pmesh->ncycle, t2_solve,
                p.dnl, cln_tolb);
  }
  if (global_variable::my_rank == 0) {
    std::printf("CLEAN cycle %d t2s %d it %d (sum %d) pos 0 mark 0 all 0 neg %d "
                "r1 %d r2 %d first %d %d guard %d solves %d caps %d\n",
                pmy_pack->pmesh->ncycle, t2_solve, p.nit, p.nit_sum, p.nneg, cln_nr1,
                cln_nr2, p.nfirst[0], p.nfirst[1], cln_nguard, p.nsolve,
                p.ncap);
  }
  // the silent clamps since the last report (VET_CC_*): rhs cells x passes, faces x
  // brackets, the telegraph branch's faces at c E at this solve's end, opacity
  // evaluations (with ghosts)
  if (cln_ccnt.extent_int(0) == VET_CC_N) {
    auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), cln_ccnt);
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, h.data(), VET_CC_N, MPI_ATHENA_REAL, MPI_SUM,
                  MPI_COMM_WORLD);
#endif
    if (global_variable::my_rank == 0) {
      std::printf("CLEAN CLAMP cycle %d t2s %d: y|E %.0f rays %.0f h+- %.0f g+- %.0f "
                  "kmem %.0f opac table %.0f nan %.0f eint %.0f ray S %.0f\n",
                  pmy_pack->pmesh->ncycle, t2_solve, h(0), h(1), h(2), h(3), h(4), h(5),
                  h(6), h(7), h(8));
    }
    if (h(VET_CC_NAN) > 0.0) {   // (no silent fallback: the table's corner opacity)
      RadVetFatal("opacity table read with T or rho not finite in " +
                  std::to_string(static_cast<int64_t>(h(VET_CC_NAN))) + " evaluations");
    }
    Kokkos::deep_copy(DevExeSpace(), cln_ccnt, 0.0);
  }
}

}  // namespace radvet
