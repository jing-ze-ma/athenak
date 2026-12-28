//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_passes.cpp
//! \brief the passes of a solve in the order of a pass: first iterate, closure and
//! opacities of the iterate, the rows, the linear solve, the update, the test whether the
//! iterate has settled, and what the solve ends with.
//!
//!  called from: rad_vet_tasks.cpp, rad_vet_newton.cpp (AdvectiveCoefficients)
//!  calls into: rad_vet_facecoef.cpp, rad_vet_rhs.cpp, rad_vet_reference.cpp,
//!  rad_vet_closure_td.cpp and others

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
  p.clos1 = (t2_solve == VET_T2S_STAGE1 && l1) ||
            (t2_solve == VET_T2S_STAGE2 && (HrTdStage2Ok() || HrTdLate2()));
  // (a stage 1 that sweeps has no valid line in time: its closure goes as soon as there
  // is an iterate)
  p.cpass = (t2_solve == VET_T2S_STAGE1) ? 1 : 2;
  // (closure = m1 | fld: of the iterate's own E and F, in every pass from the second on)
  if (cln_loc) p.clos1 = false;
  p.iterate = cln_feedback || p.clos1 || cln_loc || t2_solve != VET_T2S_NONE;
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
  cln_xop = false;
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
  const bool hld = GasHeld();   // (icr_hold: cells whose gas keeps its T, OldVector's)
  auto hd = icr_hold;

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
      if (hld && hd(m,k,j,i) > 0.0) return;
      Real pg[3];   // (cubed sphere: the metric |m|^2, GasMomentum)
      GasMomentum(x, uh, m, k, j, i, pg);
      const Real gm = sqrt(fmax(1.0 - (SQR(pg[0]) + SQR(pg[1]) + SQR(pg[2]))/
                                      SQR(uh(m,IDN,k,j,i)*cl), 0.25));   // (ComovingE's)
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
  p.clos = (p.clos1 && p.n == p.cpass) ||
           (cln_loc && p.n > 0);
  // opacities of the iterate's T, in passes < gas_opac_passes
  p.opr = opu && p.n > 0 && p.n < cln_optn;
  // the lines see the opacities of the T their own S is of.  The faces' coefficients
  // once, after the lines, which read none
  const bool opf = p.clos && p.opr;
  if (opf) {IterateOpacity();}
  if (p.clos) {
    if (cln_loc) {
      LocalClosure(true);
    } else {
      ClosureIterate();
    }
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
//! step: the blend weight w lagged by O(dt) in moving gas).  op = false: the opacities
//! are of this iterate already (IterateOpacity)

void RadiationVet::StageOpacity(const bool op) {
  if (op) {IterateOpacity();}
  FaceCoefficients(cln_opt);
  FaceBracket();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::IterateOpacity
//! \brief StageOpacity's cells: opacities at the iterate's T, the faces' depths that
//! follow them, beta of the iterate's velocity (all that a ray build reads of them)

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
//! \fn void AdvCoefCells
//! \brief AdvectiveCoefficients' cells, the args' type a template argument (as
//! VelocityCells); cubed sphere: v and a Cartesian (FaceFrameGasMomentum;
//! pxa: the args without the cells' frame)

template <typename SA>
static void AdvCoefCells(const SA *px, const SA *pxa, const DvceArray5D<Real> &u0,
                         const int nmb1, const int ks, const int ke, const int js,
                         const int je, const int is, const int ie) {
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
  // newton_acc: a row cannot be solved below the round-off of its own terms, the largest
  // of them its diagonal times E: (c dt/dx)^2 theta of E in thin gas, which the gross
  // terms of RhsCells do not hold.  Without it a long step's solves never end.  The
  // accuracy reached is then 16 eps |A0| of E where that is above newton_acc
  if (cln_bon && cln_acc > 0.0) {
    auto &indcs = pmy_pack->pmesh->mb_indcs;
    auto w = cln_w;
    const Real ro = 16.0*std::numeric_limits<Real>::epsilon()/cln_acc;
    SolveFor("cln_acc_floor", pmy_pack->nmb_thispack - 1, indcs.ks, indcs.ke, indcs.js,
             indcs.je, indcs.is, indcs.ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      w(m,CLW_SE,k,j,i) = fmax(w(m,CLW_SE,k,j,i),
                               ro*fabs(w(m,CLW_A0,k,j,i)*w(m,CLW_EK,k,j,i)));
    });
    MlatMean(CLW_SE);          // (one number for a merged group, as in RhsCells)
  }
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
  // pass's tolerance, 0.1 newton_conv_max: about a fifth fewer Krylov steps)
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
//! \brief the stop test of the passes; also the switches of a stalled solve:
//! the cross flux into the operator, then the gas Newton slope off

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
  if (!cln_gpic) p.rhist.push_back(p.dnl);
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
  // contraction; nor is it one without the gas Newton slope, where a pass goes 1 - r of
  // the way at any d/d0)
  const bool ct = cln_bon && !cln_gpic && p.n > (p.clos1 ? p.cpass : 1);
  auto rem = [&](const Real d, const Real d0, const Real t) {
    return ct && d < 0.5*d0 && d*d < t*(d0 - d);
  };
  // the velocity test at max(tol_nl, newton_dv_tol) (unnamed: tol_nl, bitwise)
  const Real tv = fmax((cln_bon && cln_acc > 0.0) ? fmin(p.tol_nl, cln_bmax) : p.tol_nl,
                       cln_dvtol);
  // (closure = m1 | fld, renewed in every pass: a change d that falls by r a pass leaves
  // up to d/(1 - r) to come, tested in place of d; below the linear solve's own
  // tolerance, or round-off, no change tells anything)
  const Real dlin = cln_bon ? 0.1*cln_tolb : 10.0*cln_tol;
  auto left = [&](const Real d, const Real d0, const Real f, const Real t) {
    return d <= fmax(dlin, fmin(100.0*f, t)) || (d < d0 && d*d0 <= t*(d0 - d));
  };
  bool loc = !cln_loc ||
                   (p.n > 0 && left(p.de, p.de0, cln_fe, p.tol_nl) &&
                    left(p.dv, p.dv0, cln_fv, tv));
  // the faces' light of m1 (M1FaceLight) is a correction to upwind faces that are first
  // order in dx: made at the stage's start and twice from the iterate, each time once f
  // moves a tenth of what the last one moved it, it is second order
  if (loc_n0 == 2) loc_r0 = loc_r2;
  if (cln_loc == CLN_M1 && loc_nr < 2 && (loc || (loc_n0 > 1 && loc_r2 < 0.01*loc_r0))) {
    loc_ren = true;
    loc = false;
  }
  // (and what the linear solve left of the rows, which the write-back puts into the cells'
  // E, to the same tolerance: new opacities change the rows by far more than the iterate,
  // and a solve that ended on the iterate's change alone left thin steep edges 3e-3 of E)
  const bool lo = loc && (p.Settled(p.de, p.de0, cln_fe) || rem(p.de, p.de0, p.tol_nl)) &&
                  (p.Settled(p.dv, p.dv0, cln_fv, tv) || rem(p.dv, p.dv0, tv)) &&
                  !(p.clos1 && p.n <= p.cpass) &&
                  !(cln_bon && !(cln_rlin <= ((cln_acc > 0.0) ? cln_acc : cln_tolb)));
  if (lo) {
    p.converged = true;
    return true;
  }
  // a stalled solve: from 6 changes on, the minimum over the last 4 >= 1/2 the one before,
  // up at least twice in the window.  A term that the passes find by substitution moves the
  // rows.  First the cross flux, which is linear in E: from here on in the rows themselves
  // (CrossOperator), and the changes counted anew.  In a solve that stalls with it too the
  // gas Newton slope goes for the remaining passes: the gas T takes the bracketed root of
  // its row, a contraction (Newton cycles where c_v jumps, e.g. H ionisation).
  // Deterministic: restarts bitwise.  (closure = m1 | fld: neither, the closure's own
  // passes are not monotonic)
  constexpr int nw = 4;
  const int nh = static_cast<int>(p.rhist.size());
  if (!cln_gpic && !cln_loc && nh >= 6) {
    Real mwin = 1.0e300, mpre = 1.0e300;
    int nup = 0;
    for (int q = 0; q < nh; ++q) {
      if (q >= nh - nw) {
        mwin = fmin(mwin, p.rhist[q]);
        if (p.rhist[q] > p.rhist[q-1]) ++nup;
      } else {
        mpre = fmin(mpre, p.rhist[q]);
      }
    }
    const bool cross = cln_xd_on && !cln_xop, out = global_variable::my_rank == 0;
    if (mwin >= 0.5*mpre && nup >= 2) {
      const int nc = pmy_pack->pmesh->ncycle;
      if (cross) {
        cln_xop = true;
        p.rhist.clear();
        if (out && cln_verbose > 1) {
          std::printf("CLEAN CROSS cycle %d t2s %d pass %d: stalled, the cross flux in "
                      "the operator\n", nc, t2_solve, p.n);
        }
      } else {
        cln_gpic = true;
        cln_ngnsw += 1.0;
        if (out) {
          std::printf("CLEAN GNSW cycle %d t2s %d pass %d: stalled, the gas Newton "
                      "slope off (%.0f so far)\n", nc, t2_solve, p.n, cln_ngnsw);
        }
      }
    }
  }
  p.de0 = p.de;
  p.dv0 = p.dv;
  return false;
}

//----------------------------------------------------------------------------------------
//! \fn void RealFacesDir
//! \brief CountUnrealizable's faces normal to n (n and the args' type template arguments,
//! as RhsFacesDir): the flux of X into CLF_PT (xop: the rows took the cross
//! flux itself); n1, n2 += the counts R1 (n = 0), R2

template <int n, typename SA, typename SX>
static void RealFacesDir(const SA *px, const SX *pxc, const bool xop, const int nmb,
                         const int nx1, const int nx2, const int nx3, const Real zero,
                         Real &n1, Real &n2, const bool phr) {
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
    if (xop) f += CrossRest(*pxc, CLW_X, n, m, k, j, i);   // (CrossOperator)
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
  SolveArgs xc = x;
  xc.xq = -1;   // (the central cross flux)
  const SolveArgs *pxc = DevArgs(xc, 4);
  const bool xop = cln_xop;
  WithCase(x, [&](auto c) {
    const auto *p = c.As(px);
    const auto *r = c.template As<2>(px, pxc);
    RealFacesDir<0>(p, r, xop, nmb, nx1, nx2, nx3, zero, n1, n2, phr);
    if (x.nf > 1) RealFacesDir<1>(p, r, xop, nmb, nx1, nx2, nx3, zero, n1, n2, phr);
    if (x.nf > 2) RealFacesDir<2>(p, r, xop, nmb, nx1, nx2, nx3, zero, n1, n2, phr);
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

}  // namespace radvet
