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
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <string>
#include <utility>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "bvals/bvals.hpp"
#include "eos/eos.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_opacity.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"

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

KOKKOS_INLINE_FUNCTION
static void VelocityCell(const SolveArgs &x, const SolveArgs &xh,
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
  // the gas velocity eliminated from the cell F rows exactly (as FaceDrag's faces): the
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
    if (x.fz & 16) dn[dir] = x.w(m,CLW_DM+dir,k,j,i);
    const Real dm = dn[dir];
    dv_max = fmax(dv_max, NanInf(fabs(dm - x.w(m,CLW_DM+dir,k,j,i))/d, dm, 0.0));
    x.w(m,CLW_DM+dir,k,j,i) = dm;
    v2 += SQR((pg[dir] + dm)/d);
  }
  v_max = fmax(v_max, std::sqrt(v2));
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
  const bool l1 = cln_ldiag || !HrTdLateReady();   // (closure_one = late: no sweep)
  p.clos1 = cln_extrap && ((t2_solve == VET_T2S_STAGE1 && l1) ||
                           (t2_solve == VET_T2S_STAGE2 && (HrTdStage2Ok() ||
                                                           HrTdLate2())));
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
//! \brief the first iterate: E, T, opacity, beta, drag, donor fluxes; resets of the
//! solve's passes

void RadiationVet::FirstPass() {
  const bool opu = cln_opt && cln_feedback;
  FirstIterate();
  if (opu) StageOpacity();
  if (cln_feedback) AdvectiveCoefficients();
  // the drag's face flux from the first iterate's beta and emission (a restart, failed
  // stage or discarded attempt does not carry the last solve's)
  if (cln_feedback) RightHandSide(true);
  if (cln_feedback) FaceDrag(true);
  // FaceDonor: q of the first iterate with its drag share b (CLW_L holds E_k's
  // lateral sums after the first drag)
  FaceDonor(true, !cln_feedback);
  cln_gpic = false;   // (the stall switch: the solve's history)
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FirstIterate
//! \brief first Newton iterate: E of the old vector, the momentum change of the last
//! slope (none without one), gas T in local exchange equilibrium with that E.
//! implicit_predictor: E + h K1_E instead (K1 the slope of U^n), where that changes the
//! radiation temperature by less than implicit_predictor_tcap.  Only the starting point:
//! the solution does not move.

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
  const bool pdm = pred && feedback && cln_dmk;   // (newton_dm_start)
  const Real h = dt_sub, ecap = SQR(SQR(kPredTcap)), rtol = cln_trtol;
  const Real cl = c_light;
  SolveArgs x = MakeArgs();   // (GasMomentum: the metric |m|^2 on the cubed sphere)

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
    const Real e = (ep > eo/ecap && ep < eo*ecap) ? ep : eo;
    w(m,CLW_EK,k,j,i) = e;
    w(m,CLW_RR,k,j,i) = 0.0;
    // (the momentum change too, h K: pass 0's E pays its work (v + dm/rho).dm, and the
    // stage-2 sweep takes that E: at dm = 0 the rays' source lagged by O(dt))
    Real dk[3] = {0.0, 0.0, 0.0};
    if (pdm) FaceFrameGasMomentum(x, pxc ? ks1 : k1, m, k, j, i, dk);
    for (int n = 0; n < 3; ++n) w(m,CLW_DM+n,k,j,i) = h*dk[n];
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
  if (feedback) GhostDefer(cln_w, CLW_EK, 1, 1);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::PassClosure
//! \brief pass p.n: closure, opacities and donor fluxes of the iterate, in the passes
//! that take them

void RadiationVet::PassClosure(SolvePass &p) {
  const bool opu = cln_opt && cln_feedback;
  // (a rotating set's stage 1 across a switch: passes 1..kRotClosPasses, cln_rotx)
  const int nc = (cln_rotx && t2_solve == VET_T2S_STAGE1) ? kRotClosPasses : 1;
  p.clos = p.clos1 && p.n >= 1 && p.n <= nc;
  // opacities of the iterate's T, in passes < gas_opac_passes
  p.opr = opu && p.n > 0 && p.n < cln_optn;
  if (p.clos) {
    ClosureIterate();
    if (!p.opr) FaceCoefficients();   // (else in StageOpacity)
    if (!p.opr) FaceBracket();
    if (cln_feedback) AdvectiveCoefficients();
  }
  if (p.opr) {
    StageOpacity();
    FaceDrag(false);
    AdvectiveCoefficients();
  }
  // FaceDonor: q of the iterate; CLW_L holds E_k's lateral sums unless the
  // closure, bracket or opacity refresh rewrote them (and on the cubed sphere)
  if (p.n > 0) FaceDonor(false, p.clos || p.opr || !cln_feedback);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::StageOpacity
//! \brief the active cells' opacities at the Newton iterate's gas
//! temperature (stage density), then the face coefficients and bracket that use them

void RadiationVet::StageOpacity() {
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
  par_for("cln_opac", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real d = uh(m,IDN,k,j,i);
    Real o[4];
    VetCellOpacities(otype, ot, eos, d, w(m,CLW_T,k,j,i), kp, kev, kf, ks_, rref, tref,
                     aa,
                    bb, o[0], o[1], o[2], o[3]);
    op(m,VET_OP_P,k,j,i) = d*o[0];
    op(m,VET_OP_E,k,j,i) = d*o[1];
    op(m,VET_OP_T,k,j,i) = d*(o[2] + o[3]);
  });
  FaceCoefficients(true);
  FaceBracket();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::PassRows
//! \brief a pass's linear system: right-hand side, operator rows, preconditioner

void RadiationVet::PassRows(const SolvePass &p) {
  // after FaceDonor the lateral sums of E_k are its
  RightHandSide(false, !(p.n > 0 && cln_xd_on));
  // the first iterate's T from the pass's gas row, then its RHS
  if (p.n == 0 && cln_feedback) {
    NewtonUpdate();
    RightHandSide();
  }
  PreconditionerSetup();
  PassTraceRows(p);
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
  auto uh = fl.u0;
  auto w = cln_w;
  SolveArgs x = MakeArgs(), xa = x;
  // cubed sphere: Cartesian (FaceFrameGasMomentum)
  const bool sc = x.cub;
  xa.cub = false;

  SolveFor("cln_advcoef", nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real d = uh(m,IDN,k,j,i);
    Real v[3], a[3];
    if (sc) {
      FaceFrameGasMomentum(x, uh, m, k, j, i, v);
    } else {
      GasMomentum(x, uh, m, k, j, i, v);
    }
    for (int n = 0; n < 3; ++n) v[n] = (v[n] + w(m,CLW_DM+n,k,j,i))/d;
    AdvectCoeff(xa, m, k, j, i, v, a);
    for (int n = 0; n < 3; ++n) w(m,CLW_A1+n,k,j,i) = a[n];
  });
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
  const bool cnext = p.n == 0;
  if (cnext) cln_ewr = (p.clos1 || cln_p0b) ? -3.0 : -2.0;   // (newton_first_norm)
  cln_layc = true;    // (layered mesh: the Krylov vectors' ghosts piecewise constant)
  hostpump::Poke(15.0);
  p.nit = SolveBiCGStab();
  // one linear solve (no passes: no gas coupling, no closure pass) at its cap goes on
  // from its iterate, as a pass would (p.lp): the Krylov count of a thin grid grows with
  // the cells light crosses in dt, the cap does not; at most newton_maxit restarts.
  // Either way the cap is reported (once per solve), never silent
  if (p.nit == -cln_maxit && p.ncap++ == 0 && global_variable::my_rank == 0) {
    std::printf("CLEAN WARNING cycle %d t2s %d pass %d: linear solve at solver_maxit "
                "%d (|r| %.3e, tol %.3e) goes on from its iterate (at most %d %s)\n",
                pmy_pack->pmesh->ncycle, t2_solve, p.n, cln_maxit, cln_capr[0],
                cln_capr[1], cln_maxnl - 1, p.iterate ? "passes" : "restarts");
  }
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
  if (!p.t2stage && p.n + 1 == p.nmax) {   // for WorstCell
    auto sv = Kokkos::subview(cln_w.s, Kokkos::ALL, std::make_pair(CLW_EK,
                              CLW_EK + 1), Kokkos::ALL, Kokkos::ALL, Kokkos::ALL);
    RV_REALLOC(cln_wci, sv.extent(0), 1, sv.extent(2), sv.extent(3),
                    sv.extent(4));
    Kokkos::deep_copy(cln_wci, sv);
  }
  p.de = NewtonUpdate();
  if (cln_bon) p.tol_nl = cln_tolb;
  p.dv = 0.0;
  const bool fzv = (pt_fz & 1) && t2_solve != VET_T2S_NONE && p.n >= pt_fn;
  if (cln_feedback && !fzv) p.dv = VelocityUpdate();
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
  // the budget: changes over the rows' gross terms, and the time error
  // h/2 |f(Y) - f(U^n)| of the iterate (Heun against Euler, K1 = f(U^n))
  const bool bud = cln_bon;
  const bool kok = bud && (t2_ok || cln_k1ok) && t2_solve != VET_T2S_NONE &&
                   !cln_vzero && t2k1.extent_int(0) >= nmb;
  const Real h = dt_sub, rtol = cln_trtol;
  auto k1 = t2k1;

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
  Real change = 0.0, femax = 0.0, ermax = 0.0;
  // CUDA: 4 blocks of 256 per SM; the reduction keeps its blocks and grid (bitwise)
  using NewtonRp =
      Kokkos::RangePolicy<DevExeSpace, Kokkos::LaunchBounds<256, SolveLbMb(4)>>;
  AthReduce("cln_newton", NewtonRp(DevExeSpace(), 0, nmb*nkji),
  KOKKOS_LAMBDA(const int idx, Real &dmax, Real &fe_max, Real &er_max) {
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
        w(m,CLW_EI,k,j,i) + hf + hcke*ex + w(m,CLW_EP,k,j,i), t_old, rtol);
    w(m,CLW_EK,k,j,i) = e;
    w(m,CLW_T,k,j,i) = t;
    const Real de = fabs(e - e_old)/fmax(fmax(fabs(e), fabs(e_old)), efl);
    const Real dt = fabs(t - t_old)/fmax(fmax(t, t_old), tfl);
    if (bud) {
      const Real d = uh(m,IDN,k,j,i), se = w(m,CLW_SE,k,j,i);
      Real e1, e0, p, chi_rho, chi_t, cv;
      eos.ThermoAt(d, t, e1, p, chi_rho, chi_t, cv);
      eos.ThermoAt(d, t_old, e0, p, chi_rho, chi_t, cv);
      dmax = fmax(dmax, NanInf(fmax(fabs(e - e_old)/se, fabs(e1 - e0)/w(m,CLW_SG,k,j,i)),
                               e, t));
      if (kok) er_max = fmax(er_max, 0.5*fabs(e - w(m,CLW_EO,k,j,i) -
                                              h*k1(m,VET_T2_E,k,j,i))/se);
    } else {
      dmax = fmax(dmax, NanInf(fmax(de, dt), e, t));
    }
    // round-off level of E (its terms over E)
    fe_max = fmax(fe_max, (fabs(e)*(1.0 + hc*op(m,VET_OP_E,k,j,i)) +
        fabs(w(m,CLW_EO,k,j,i)) + hc*op(m,VET_OP_P,k,j,i)*arad_*SQR(SQR(t)))/
        fmax(fabs(e), efl));
  }, Kokkos::Max<Real>(change), Kokkos::Max<Real>(femax), Kokkos::Max<Real>(ermax));
  // one reduction over the ranks
  Real mx[3] = {change, femax, ermax};
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, mx, 3, MPI_ATHENA_REAL, MPI_MAX, MPI_COMM_WORLD);
#endif
  change = mx[0]; femax = mx[1]; ermax = mx[2];
  cln_fe = std::numeric_limits<Real>::epsilon()*femax;
  if (bud) {   // (the tolerance of the next test and solve; for settled, the level of a
    // change the linear solve fixes at the floor, its 0.1 tfl in the budget's norm)
    // (a step dt_retry redoes keeps it: a cut dt need not lower the change; the time
    // error goes down to newton_tol)
    const Real tfl = fmax(cln_tol_nl, 10.0*cln_tol);
    cln_tolb = kok ? fmin(fmax(ermax, cln_tol_nl), cln_bmax) : tfl;
    cln_fe = 0.1*tfl;
  }
  // the ghosts of the new E_k, for the velocity update, the next RHS and the write-back's
  // cross flux (without feedback too: a stage's passes change E_k)
  GhostFill(cln_w, CLW_EK, 1, 0, 1);
  return change;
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
  xh.mcl = true;
  if (cln_mclc.extent_int(0) != 1) RV_REALLOC(cln_mclc, 1);
  Kokkos::deep_copy(DevExeSpace(), cln_mclc, 0.0);   // (stream order: no fence)
  xh.mclc = cln_mclc;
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
  const Real frho = fcap_rho;
  CLEAN_HIPX(const SolveArgs *px = DevArgs(x, 0), *pxh = DevArgs(xh, 1);)
  auto cell = KOKKOS_LAMBDA(const int idx, int &m, int &k, int &j, int &i) {
    m = idx/nkji;
    k = (idx - m*nkji)/nji + ks;
    j = (idx - m*nkji - (k - ks)*nji)/nx1 + js;
    i = idx - m*nkji - (k - ks)*nji - (j - js)*nx1 + is;
  };
  AthReduce("cln_velocity", SolveRpLb2(DevExeSpace(), 0, nmb*nkji),
  KOKKOS_LAMBDA(const int idx, Real &dv_max, Real &v_max, Real &fv_max, Real &dv_f,
                Real &v_f, Real &fv_f) {
    CLEAN_HIPX(const SolveArgs &x = *px, &xh = *pxh;)   // device memory
    int m, k, j, i;
    cell(idx, m, k, j, i);
    const bool fc = uh(m,IDN,k,j,i) < frho;
    VelocityCell(x, xh, uh, fref, fr, aref, cap, op, arad_, efl, m, k, j, i,
                 fc ? dv_f : dv_max, fc ? v_f : v_max, fc ? fv_f : fv_max);
  }, Kokkos::Max<Real>(dvmax), Kokkos::Max<Real>(vmax), Kokkos::Max<Real>(fvmax),
     Kokkos::Max<Real>(dvf), Kokkos::Max<Real>(vf), Kokkos::Max<Real>(fvf));
  ReduceMax(dvmax, vmax, fvmax);
  ReduceMax(dvf, vf, fvf);
  FaceDrag(false, false, false);   // this dm's coefficients
  AdvectiveCoefficients();
  vmax = fmax(vmax, 1.0e-300);
  vf = fmax(vf, 1.0e-300);
  cln_fv = std::numeric_limits<Real>::epsilon()*fmax(fvmax/vmax, fvf/vf);
  return fmax(dvmax/vmax, dvf/vf);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FaceDrag
//! \brief gas coupling: the gas velocity implicit in the
//! face momentum, eliminated face by face so the E solve stays scalar.  A change dm_f of
//! face f's momentum moves its two half cells (mass rho_c/2, share wt_c = chi_c/(chi_L +
//! chi_R)) by dv_c = 2 wt_c dm_f/rho_c, and the advective flux by (1 - theta) dA_f =
//! beta c^2 dm_f, beta = (1 - theta) sum_c wt_c (1 + D_nn,c) E_c/(rho_c c^2).  So
//!   F = (1 - b) F^H(E) + b [Q - h c^2 d_n(D E)],  b = beta/(1 + beta),
//!   Q = F^k + h c^2 d_n(D E^k) = G - c^2 dm_f^k (CLF_DB, CLF_DQ),
//! and the energy flux takes the same increment; at convergence F = F^H (the lagged
//! velocity's solution).  first: dm_f^k = 0, Q = G (with a reference force: Q of E^k, no
//! drag kick); b = 0 while the gas momentum is frozen.  vel (VelocityUpdate with the
//! F solve's F): first the face's FaceMomentumChange term less its share wt (CLF_PT).

void RadiationVet::FaceDrag(const bool first, const bool vel, const bool lat) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  // cubed sphere: the lateral stress of the iterate (lat false: the caller's)
  if (lat) CsLateralStress(CLW_EK);
  // no drag slots (CLF_DB, CLF_DQ: InitArrays) and no vel: the faces store nothing
  if (cln_fc1.s.extent_int(1) <= CLF_DB && !vel) return;
  SolveArgs x = MakeArgs(), xh = x;
  xh.hi = true;
  auto uh = FluidRef::Get(pmy_pack).u0;
  const bool off = cln_vzero || (first && force_ref == VET_FREF_CLEAN && !cln_fref_set);
  const bool lag = !first || (force_ref != VET_FREF_NONE);
  const int nf = x.nf;   // one launch for the faces of all directions
  const SolveArgs *px = DevArgs(x, 0), *pxh = DevArgs(xh, 1);
  SolveFor<0, ATHENA_LB_DRAG>("cln_drag", nmb1, ks, ke+(nf > 2), js, je+(nf > 1), is,
                              ie+1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SolveArgs &x = *px, &xh = *pxh;   // in device memory: no per-thread copy
    for (int dir = 0; dir < nf; ++dir) {
      const int di = (dir == 0), dj = (dir == 1), dk = (dir == 2);
      if (i > ie+di || j > je+dj || k > ke+dk) continue;
      auto &fc = x.fc[dir];
      if (IsBoundaryFace(x, dir, m, k, j, i)) continue;   // no F equation
      const Real s = (vel || lag) ? FaceStress(x, CLW_EK, dir, m, k, j, i, true)
                                  : 0.0;
      // vel: the F solve's fs0 just took F^H of E_k with these weights (CLF_PT)
      const Real fq = (vel && lag) ? fc(m,CLF_PT,k,j,i) : 0.0;
      if (vel) {
        fc(m,CLF_PT,k,j,i) = (fc(m,CLF_N,k,j,i) - fc(m,CLF_G,k,j,i))/(x.c*x.c) + x.h*s -
                             x.h*fc(m,CLF_N+1,k,j,i);
      }
      const Real q = !lag ? fc(m,CLF_G,k,j,i) :
                     (vel ? fq : FaceFlux(xh, CLW_EK, dir, m, k, j, i, true)) +
                     x.h*x.c*x.c*s;
      // cubed sphere: n.D.n, the owners' half-cell V (as FaceMomentumChange) and the
      // exchange's rho (CLW_JV + 2: a seam ghost's own cell), so both sides build one b
      auto vo = [&](const int kk, const int jj, const int ii) {
        return x.cub ? x.g(m,CLG_F+3,kk,jj,ii) : 1.0;
      };
      const Real vl = vo(k-dk, j-dj, i-di), vr = vo(k, j, i);
      const Real xl = x.op(m,VET_OP_T,k-dk,j-dj,i-di)*vl;
      const Real xs = xl + x.op(m,VET_OP_T,k,j,i)*vr, wl = (xs > 0.0) ? xl/xs : 0.5;
      auto ce = [&](const int kk, const int jj, const int ii) {
        const Real d = FaceDnn(x, dir, m, k, j, i, kk, jj, ii);
        return (1.0 + d)*fmax(x.w(m,CLW_EK,kk,jj,ii), 0.0)*0.5*(vl + vr)/
               (vo(kk, jj, ii)*(x.cub ? x.w(m,CLW_JV+2,kk,jj,ii) : uh(m,IDN,kk,jj,ii)));
      };
      const Real bt = off ? 0.0 : (1.0 - fc(m,CLF_TH,k,j,i))*(wl*ce(k-dk, j-dj, i-di) +
                      (1.0 - wl)*ce(k, j, i))/(x.c*x.c);
      if (fc.s.extent_int(1) <= CLF_DB) continue;   // (not held, InitArrays)
      fc(m,CLF_DB,k,j,i) = bt/(1.0 + bt);
      fc(m,CLF_DQ,k,j,i) = q;
    }
  });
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
  SolveFor("cln_copy", nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    w(m,CLW_X,k,j,i) = w(m,CLW_EK,k,j,i);
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::PassTraceSave, PassTrace
//! \brief DIAG: the iterate before a pass's updates; the limiting cells of the pass

// the cells' slots of pt_q: what drives the pass at E_k, as parts of the row's residual
// r = B - A E_k over its scale SE: the change since the last pass, at this E_k, of the
// face weights (advection, beta, theta: PT_DW), of the donor cross flux and the lagged
// face sources (PT_DX), of the work of the force (PT_DK); what the last pass's linear
// solve left (PT_LR, from PT_L0); PT_RS the rest (the exchange, its beta terms); the state code of the faces (per face:
// 1 donor part on the low cell, 2 on the high cell, 4 al = 0, 8 ar = 0) now and before;
// the bounds in force now and before (PT_SN, PT_SO: per face 1 a lagged flux (cross,
// source) at c E of its donor, 2 the memory theta F_v at c E, both where w < 1; 4096 the
// cell's y | E clamp); the last pass's W as a row (XW, PD), its changes of dm (3) and of E, the mask of the
// cells above the tolerance (1 E, 2 v)
enum {PT_DW, PT_DX, PT_DK, PT_LR, PT_RS, PT_CN, PT_CO, PT_XW, PT_PD, PT_V1, PT_V2, PT_V3, PT_E1,
      PT_MK, PT_L0, PT_SN, PT_SO, PT_N};

void RadiationVet::PassTraceInit() {
  if (pt_on < 0) {
    auto gi = [](const char *s, const int d) {
      const char *c = std::getenv(s);
      return c ? std::atoi(c) : d;
    };
    pt_on = std::max(gi("RV_PT", 0), (cln_verbose >= 3) ? 1 : 0);
    pt_fz = gi("RV_FZ", 0);
    pt_fn = gi("RV_FN", 3);
  }
}

void RadiationVet::PassTraceSave(const int n) {
  PassTraceInit();
  if (!pt_on) return;
  auto &u = cln_w.s;
  if (pt_s.extent_int(0) == 0) {
    pt_s = DvceArray5D<Real>("pt_s", u.extent(0), 6, u.extent(2), u.extent(3),
                             u.extent(4));
  }
  auto w = cln_w;
  auto s = pt_s;
  par_for("pt_save", DevExeSpace(), 0, u.extent_int(0)-1, 0, u.extent_int(2)-1, 0,
          u.extent_int(3)-1, 0, u.extent_int(4)-1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    s(m,0,k,j,i) = w(m,CLW_EK,k,j,i);
    s(m,1,k,j,i) = w(m,CLW_T,k,j,i);
    for (int c = 0; c < 3; ++c) s(m,2+c,k,j,i) = w(m,CLW_DM+c,k,j,i);
  });
  // what the linear solve left, B - A X (here: cln_st's memory is others' after it)
  if (t2_solve == VET_T2S_NONE || pt_q.extent_int(0) == 0) return;
  GhostFill(cln_w, CLW_X, 1, 0, 1);
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, js = id.js, ks = id.ks;
  auto qt = pt_q, st = cln_st;
  par_for("pt_lin", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0, id.nx3 - 1, 0,
          id.nx2 - 1, 0, id.nx1 - 1,
  KOKKOS_LAMBDA(const int m, const int kr, const int jr, const int ir) {
    const int k = kr + ks, j = jr + js, i = ir + is;
    Real r = w(m,CLW_B,k,j,i);
    for (int o = 0; o < 7; ++o) {
      int dk, dj, di;
      StOff(o, dk, dj, di);
      r -= st(m,o,kr,jr,ir)*w(m,CLW_X,k+dk,j+dj,i+di);
    }
    qt(m,PT_L0,kr,jr,ir) = r;
  });
}


void RadiationVet::PassTraceRows(const SolvePass &p) {
  PassTraceInit();
  if (!pt_on || t2_solve == VET_T2S_NONE) return;
  auto &id = pmy_pack->pmesh->mb_indcs;
  auto &u = cln_w.s;
  const int nmb = u.extent_int(0), xq = cln_xqs, is = id.is, js = id.js, ks = id.ks;
  if (pt_q.extent_int(0) == 0) {
    pt_q = DvceArray5D<Real>("pt_q", nmb, PT_N, id.nx3, id.nx2, id.nx1);
    pt_f = DvceArray5D<Real>("pt_f", nmb, 15, id.nx3 + 1, id.nx2 + 1, id.nx1 + 1);
  }
  auto q = pt_q, f = pt_f, st = cln_st;
  auto w = cln_w;
  const SolveArgs *px = DevArgs(MakeArgs(), 0);
  const bool hist = p.n > 0;
  par_for("pt_rows", DevExeSpace(), 0, nmb - 1, 0, id.nx3 - 1, 0, id.nx2 - 1, 0,
          id.nx1 - 1,
  KOKKOS_LAMBDA(const int m, const int kr, const int jr, const int ir) {
    const SolveArgs &x = *px;
    const int k = kr + ks, j = jr + js, i = ir + is;
    const Real se = w(m,CLW_SE,k,j,i), ek = w(m,CLW_EK,k,j,i);
    Real r = w(m,CLW_B,k,j,i), dw = 0.0, dx = 0.0;
    for (int s = 0; s < 7; ++s) {
      int dk, dj, di;
      StOff(s, dk, dj, di);
      r -= st(m,s,kr,jr,ir)*w(m,CLW_EK,k+dk,j+dj,i+di);
    }
    int cn = 0, sn = 0;
    for (int n = 0; n < 3; ++n) {
      const int dk = (n == 2), dj = (n == 1), di = (n == 0);
      for (int s = 0; s < 2; ++s) {
        const int kf = kr + s*dk, jf = jr + s*dj, iff = ir + s*di;
        const auto &fc = x.fc[n];
        auto c = [&](const int t) {return fc(m,t,kf+ks,jf+js,iff+is);};
        const Real el = w(m,CLW_EK,k-(1-s)*dk,j-(1-s)*dj,i-(1-s)*di);
        const Real er = w(m,CLW_EK,k+s*dk,j+s*dj,i+s*di);
        const Real a = x.h*(s ? 1.0 : -1.0)*DivW(x, n, m, k, j, i, s);
        const Real ql = c(xq), qr = c(xq+1);
        const Real gl = c(CLF_QL) - ql, gr = c(CLF_QL+1) - qr;
        dw += a*((gl - f(m,5*n,kf,jf,iff))*el + (gr - f(m,5*n+1,kf,jf,iff))*er);
        dx += a*((ql - f(m,5*n+2,kf,jf,iff))*el + (qr - f(m,5*n+3,kf,jf,iff))*er +
                 c(xq+2) - f(m,5*n+4,kf,jf,iff));
        const int b = (ql != 0.0) + 2*(qr != 0.0) + 4*(gl <= 1.0e-12*x.c) +
                      8*(gr >= -1.0e-12*x.c);
        cn += b << (4*(2*n + s));
        const Real lim = x.c*(1.0 - 1.0e-12), fv = c(CLF_N+3);
        const bool t1 = c(CLF_W) < 1.0;
        const Real eu = (fv > 0.0) ? el : er;
        sn += ((t1 && (ql >= lim || -qr >= lim)) + 2*(t1 && fabs(fv) >= lim*eu &&
               fv != 0.0)) << (2*(2*n + s));
      }
    }
    Real by = 0.0, ba = 0.0, b2 = 0.0;   // (RightHandSide's clamp of beta.y)
    for (int n = 0; n < 3; ++n) {
      const Real bt = w(m,CLW_BT+n,k,j,i);
      by += bt*x.fcell(m,n,k,j,i)/x.c;
      b2 += SQR(bt);
      ba += bt*w(m,CLW_A1+n,k,j,i)/x.c;
    }
    if (2.0*by > (1.0 - 0.5*b2 + ba)*fmax(ek, 0.0)) sn += 4096;
    q(m,PT_SO,kr,jr,ir) = hist ? q(m,PT_SN,kr,jr,ir) : sn;
    q(m,PT_SN,kr,jr,ir) = sn;
    const Real wk = w(m,CLW_XW,k,j,i) + w(m,CLW_PD,k,j,i)*ek;
    const Real dr = wk - (q(m,PT_XW,kr,jr,ir) + q(m,PT_PD,kr,jr,ir)*ek);
    q(m,PT_DW,kr,jr,ir) = hist ? dw/se : 0.0;
    q(m,PT_DX,kr,jr,ir) = hist ? dx/se : 0.0;
    q(m,PT_DK,kr,jr,ir) = hist ? dr/se : 0.0;
    const Real lr = hist ? q(m,PT_L0,kr,jr,ir) : 0.0;
    q(m,PT_LR,kr,jr,ir) = lr/se;
    q(m,PT_RS,kr,jr,ir) = hist ? (r + dw + dx + dr - lr)/se : r/se;
    q(m,PT_CO,kr,jr,ir) = hist ? q(m,PT_CN,kr,jr,ir) : cn;
    q(m,PT_CN,kr,jr,ir) = cn;
    q(m,PT_XW,kr,jr,ir) = w(m,CLW_XW,k,j,i);
    q(m,PT_PD,kr,jr,ir) = w(m,CLW_PD,k,j,i);
    for (int c = 0; c < 4 && !hist; ++c) q(m,PT_V1+c,kr,jr,ir) = 0.0;
  });
  for (int n = 0; n < 3; ++n) {
    auto fc = MakeArgs().fc[n];
    par_for("pt_faces", DevExeSpace(), 0, nmb - 1, 0, id.nx3 - (n != 2), 0,
            id.nx2 - (n != 1), 0, id.nx1 - (n != 0),
    KOKKOS_LAMBDA(const int m, const int kf, const int jf, const int iff) {
      auto c = [&](const int t) {return fc(m,t,kf+ks,jf+js,iff+is);};
      f(m,5*n,kf,jf,iff) = c(CLF_QL) - c(xq);
      f(m,5*n+1,kf,jf,iff) = c(CLF_QL+1) - c(xq+1);
      for (int t = 0; t < 3; ++t) f(m,5*n+2+t,kf,jf,iff) = c(xq+t);
    });
  }
}

void RadiationVet::PassTrace(const SolvePass &p) {
  if (!pt_on || t2_solve == VET_T2S_NONE) return;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int ni = id.nx1, nji = id.nx2*ni, nkji = id.nx3*nji, is = id.is, js = id.js;
  const int ks = id.ks, nt = pmy_pack->nmb_thispack*nkji;
  auto w = cln_w;
  auto s = pt_s;
  auto op = opac;
  auto uh = FluidRef::Get(pmy_pack).u0;
  auto eos = FluidRef::Get(pmy_pack).eos;
  SolveArgs x = MakeArgs();
  const Real frho = fcap_rho;
  const bool bon = cln_bon;
  const char *nm[4] = {"E ", "eg", "vS", "vF"};
  auto qt = pt_q;
  Kokkos::deep_copy(DevExeSpace(), Kokkos::subview(pt_q, Kokkos::ALL, static_cast<int>(
                    PT_MK), Kokkos::ALL, Kokkos::ALL, Kokkos::ALL), 0.0);
  for (int t = 0; t < 4; ++t) {
    Kokkos::MaxLoc<Real,int>::value_type ml;
    Real cnt = 0.0;
    const Real tol = (t < 2) ? p.tol_nl : fmax(p.tol_nl, cln_dvtol);
    Real vm = 1.0;
    auto val = KOKKOS_LAMBDA(const int q, const bool ref) {
      const int m = q/nkji, k = ks + (q%nkji)/nji, j = js + (q%nji)/ni, i = is + q%ni;
      const Real d = uh(m,IDN,k,j,i);
      if (t == 0) {
        return fabs(w(m,CLW_EK,k,j,i) - s(m,0,k,j,i))/
               (bon ? w(m,CLW_SE,k,j,i) : fmax(fabs(w(m,CLW_EK,k,j,i)), 1.0e-300));
      }
      if (t == 1) {
        Real e1, e0, pp, cr, ct, cv;
        eos.ThermoAt(d, w(m,CLW_T,k,j,i), e1, pp, cr, ct, cv);
        eos.ThermoAt(d, s(m,1,k,j,i), e0, pp, cr, ct, cv);
        return fabs(e1 - e0)/(bon ? w(m,CLW_SG,k,j,i) : fmax(e1, e0));
      }
      if ((d < frho) != (t == 3)) return 0.0;
      Real a = 0.0, pg[3];
      FaceFrameGasMomentum(x, uh, m, k, j, i, pg);
      for (int c = 0; c < 3; ++c) {
        a = ref ? a + SQR((pg[c] + w(m,CLW_DM+c,k,j,i))/d)
                : fmax(a, fabs(w(m,CLW_DM+c,k,j,i) - s(m,2+c,k,j,i))/d);
      }
      return ref ? sqrt(a) : a;
    };
    if (t >= 2) {
      Kokkos::parallel_reduce("pt_v", Kokkos::RangePolicy<>(DevExeSpace(), 0, nt),
      KOKKOS_LAMBDA(const int q, Real &a) {a = fmax(a, val(q, true));},
      Kokkos::Max<Real>(vm));
      vm = fmax(GlobalReduce(vm, true), 1.0e-300);
    }
    Kokkos::parallel_reduce("pt_l", Kokkos::RangePolicy<>(DevExeSpace(), 0, nt),
    KOKKOS_LAMBDA(const int q, Kokkos::MaxLoc<Real,int>::value_type &v, Real &n) {
      const Real d = val(q, false)/vm;
      if (d > v.val) {v.val = d; v.loc = q;}
      if (d > tol) {
        n += 1.0;
        const int m = q/nkji, kr = (q%nkji)/nji, jr = (q%nji)/ni, ir = q%ni;
        if (t != 1) qt(m,PT_MK,kr,jr,ir) += (t == 0) ? 1.0 : 2.0;
      }
    }, Kokkos::MaxLoc<Real,int>(ml), cnt);
    const Real gm = GlobalReduce(ml.val, true);
    cnt = GlobalReduce(cnt, false);
    if (ml.loc < 0 || ml.val < gm || !(gm > 0.0)) continue;
    const int q = ml.loc, m = q/nkji, k = ks + (q%nkji)/nji, j = js + (q%nji)/ni;
    const int i = is + q%ni;
    DvceArray1D<Real> cv("pt_c", 46);
    par_for("pt_cell", DevExeSpace(), 0, 0, KOKKOS_LAMBDA(const int) {
      cv(0) = uh(m,IDN,k,j,i);
      cv(1) = w(m,CLW_T,k,j,i);
      cv(2) = w(m,CLW_EK,k,j,i);
      cv(3) = w(m,CLW_EO,k,j,i);
      cv(4) = x.h*x.c*op(m,VET_OP_T,k,j,i);
      cv(5) = x.h*x.c*op(m,VET_OP_E,k,j,i);
      cv(6) = op(m,VET_OP_T,k,j,i)*(x.x1f(m,i+1) - x.x1f(m,i));
      cv(7) = x.fc[0](m,CLF_W,k,j,i);
      cv(8) = x.fc[1](m,CLF_W,k,j,i);
      cv(9) = w(m,CLW_RY,k,j,i);
      cv(10) = w(m,CLW_PD,k,j,i);
      for (int c = 0; c < 3; ++c) cv(11+c) = (w(m,CLW_DM+c,k,j,i) - s(m,2+c,k,j,i))/
                                             cv(0);
      const int kr = k - ks, jr = j - js, ir = i - is;
      for (int c = 0; c < PT_N; ++c) cv(14+c) = qt(m,c,kr,jr,ir);
      for (int c = 0; c < 7; ++c) {   // (the cell and its neighbours: dE/E of the pass)
        int dk, dj, di;
        StOff(c, dk, dj, di);
        cv(31+c) = w(m,CLW_EK,k+dk,j+dj,i+di)/s(m,0,k+dk,j+dj,i+di) - 1.0;
      }
      cv(38) = x.fc[2](m,CLF_W,k,j,i);
      for (int c = 0; c < 3; ++c) {
        cv(39+c) = x.fc[c](m,CLF_W,k+(c == 2),j+(c == 1),i+(c == 0));
        cv(42+c) = x.fcell(m,c,k,j,i)/(x.c*w(m,CLW_EK,k,j,i));
      }
      cv(45) = w(m,CLW_T,k,j,i)/s(m,1,k,j,i) - 1.0;
    });
    auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), cv);
    std::printf("PT c %d s %d p %d it %d %s%s | %s %.2e n>tol %.0f (tol %.1e) | g %d k %d j %d i %d "
                "rho %.2e T %.3e E/Eo-1 %.1e hcX %.1e hcE %.1e tau %.1e w1 %.2f w2 %.2f "
                "RY %.2e PD %.1e dv %.1e %.1e %.1e vm %.1e\n",
                pmy_pack->pmesh->ncycle, t2_solve, p.n, p.nit, p.clos ? "C" : "-",
                p.opr ? "O" : "-", nm[t], gm, cnt, tol, pmy_pack->pmb->mb_gid.h_view(m),
                k-ks, j-js, i-is, h(0), h(1), h(2)/h(3) - 1.0, h(4), h(5), h(6), h(7),
                h(8), h(9), h(10), h(11), h(12), h(13), vm);
    std::printf("PT+ %s row/SE: weights %.1e cross %.1e work %.1e linres %.1e rest %.1e | face code %06x "
                "was %06x bounds %04x was %04x | last dv %.1e %.1e %.1e dE/SE %.1e | dE/E %.1e nb %.1e %.1e %.1e "
                "%.1e %.1e %.1e dT/T %.1e | w3 %.2f hi %.2f %.2f %.2f | F/cE %.2f %.2f "
                "%.2f\n", nm[t], h(14+PT_DW), h(14+PT_DX), h(14+PT_DK), h(14+PT_LR), h(14+PT_RS),
                static_cast<int>(h(14+PT_CN)), static_cast<int>(h(14+PT_CO)),
                static_cast<int>(h(14+PT_SN)), static_cast<int>(h(14+PT_SO)), h(14+PT_V1),
                h(14+PT_V2), h(14+PT_V3), h(14+PT_E1), h(31), h(32), h(33), h(34), h(35),
                h(36), h(37), h(45), h(38), h(39), h(40), h(41), h(42), h(43), h(44));
  }
  // the cells above the tolerance, sorted: g = 1 those of E, 2 of v (3 all cells)
  const char *cn[24] = {"cells", "turned back (change . last < 0)", "|change| > last/2",
      "drive: weights", "cross", "work", "linear residual", "rest", "face code changed", "tau > 10", "0.3-10",
      "1e-3-0.3", "< 1e-3", "w = 1 all faces", "0 < w < 1 some", "w = 0 all", "floor gas",
      "|F| > 0.99 c E", "a lagged flux at c E",
      "in/out since", "the memory at c E", "in/out since", "y|E clamp", "in/out since"};
  for (int g = 1; g < 4; ++g) {
    std::string ln;
    array_sum::GlobalSum sm;   // (one launch for the 24 counts)
    Kokkos::parallel_reduce("pt_cls", Kokkos::RangePolicy<>(DevExeSpace(), 0, nt),
    KOKKOS_LAMBDA(const int q, array_sum::GlobalSum &a) {
      const int m = q/nkji, kr = (q%nkji)/nji, jr = (q%nji)/ni, ir = q%ni;
      const int mk = static_cast<int>(qt(m,PT_MK,kr,jr,ir));
      if (g < 3 && !(mk & g)) return;
      const int k = kr + ks, j = jr + js, i = ir + is;
      for (int c = 0; c < 24; ++c) {
        bool y = (c == 0);
        if (c == 1 || c == 2) {
          const Real d = uh(m,IDN,k,j,i);
          Real ab = 0.0, aa = 0.0, bb = 0.0;
          for (int e = 0; e < 3 && g != 1; ++e) {
            const Real v = (w(m,CLW_DM+e,k,j,i) - s(m,2+e,k,j,i))/d;
            const Real o = qt(m,PT_V1+e,kr,jr,ir);
            ab += v*o;
            aa += v*v;
            bb += o*o;
          }
          if (g == 1) {
            const Real v = (w(m,CLW_EK,k,j,i) - s(m,0,k,j,i))/w(m,CLW_SE,k,j,i);
            const Real o = qt(m,PT_E1,kr,jr,ir);
            ab = v*o, aa = v*v, bb = o*o;
          }
          y = (c == 1) ? (ab < 0.0) : (bb > 0.0 && aa > 0.25*bb);
        } else if (c > 2 && c < 8) {
          int b = 0;
          for (int e = 1; e < 5; ++e) {
            if (fabs(qt(m,e,kr,jr,ir)) > fabs(qt(m,b,kr,jr,ir))) b = e;
          }
          y = (b == c - 3);
        } else if (c == 8) {
          y = (qt(m,PT_CN,kr,jr,ir) != qt(m,PT_CO,kr,jr,ir));
        } else if (c > 8 && c < 13) {
          const Real t = op(m,VET_OP_T,k,j,i)*(x.x1f(m,i+1) - x.x1f(m,i));
          y = (c == 9) ? t > 10.0 : ((c == 10) ? (t <= 10.0 && t > 0.3) :
              ((c == 11) ? (t <= 0.3 && t > 1.0e-3) : t <= 1.0e-3));
        } else if (c > 12 && c < 16) {
          Real lo = 1.0, hi = 0.0;
          for (int e = 0; e < 6; ++e) {
            const int o = e%2, n = e/2;
            const Real wf = x.fc[n](m,CLF_W,k+o*(n == 2),j+o*(n == 1),i+o*(n == 0));
            lo = fmin(lo, wf);
            hi = fmax(hi, wf);
          }
          y = (c == 13) ? (lo >= 1.0) : ((c == 15) ? (hi <= 0.0) : (lo < 1.0 && hi > 0.0));
        } else if (c == 16) {
          y = uh(m,IDN,k,j,i) < frho;
        } else if (c == 17) {
          Real f2 = 0.0;
          for (int e = 0; e < 3; ++e) f2 += SQR(x.fcell(m,e,k,j,i));
          y = sqrt(f2) > 0.99*x.c*fabs(w(m,CLW_EK,k,j,i));
        } else if (c > 17) {
          const int bit = (c < 20) ? 0x555 : ((c < 22) ? 0xaaa : 4096);
          const int n1 = static_cast<int>(qt(m,PT_SN,kr,jr,ir)) & bit;
          const int n0 = static_cast<int>(qt(m,PT_SO,kr,jr,ir)) & bit;
          y = (c%2 == 0) ? (n1 != 0) : (n1 != n0);
        }
        if (y) a.the_array[c] += 1.0;
      }
    }, Kokkos::Sum<array_sum::GlobalSum>(sm));
    for (int c = 0; c < 24; ++c) {
      const Real n = GlobalReduce(sm.the_array[c], false);
      char b[80];
      std::snprintf(b, sizeof(b), " | %s %.0f", cn[c], n);
      ln += b;
    }
    if (global_variable::my_rank == 0) {
      std::printf("PTC c %d s %d p %d %s%s\n", pmy_pack->pmesh->ncycle, t2_solve, p.n,
                  (g == 1) ? "E" : ((g == 2) ? "v" : "all"), ln.c_str());
    }
  }
  par_for("pt_last", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0, id.nx3 - 1, 0,
          id.nx2 - 1, 0, ni - 1,
  KOKKOS_LAMBDA(const int m, const int kr, const int jr, const int ir) {
    const int k = kr + ks, j = jr + js, i = ir + is;
    for (int c = 0; c < 3; ++c) {
      qt(m,PT_V1+c,kr,jr,ir) = (w(m,CLW_DM+c,k,j,i) - s(m,2+c,k,j,i))/uh(m,IDN,k,j,i);
    }
    qt(m,PT_E1,kr,jr,ir) = (w(m,CLW_EK,k,j,i) - s(m,0,k,j,i))/w(m,CLW_SE,k,j,i);
  });
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::PassSettled
//! \brief the stop test of the passes; also the stall switch of the gas Newton slope

bool RadiationVet::PassSettled(SolvePass &p) {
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
  // third pass on: the second one's new closure and opacities make d/d0 no contraction)
  const bool ct = cln_bon && p.n > 1;
  auto rem = [&](const Real d, const Real d0, const Real t) {
    return ct && d < 0.5*d0 && d*d < t*(d0 - d);
  };
  // the velocity test at max(tol_nl, newton_dv_tol) (unnamed: tol_nl, bitwise)
  const Real tv = fmax(p.tol_nl, cln_dvtol);
  const bool lo = (p.Settled(p.de, p.de0, cln_fe) || rem(p.de, p.de0, p.tol_nl)) &&
                  (p.Settled(p.dv, p.dv0, cln_fv, tv) || rem(p.dv, p.dv0, tv)) &&
                  !(p.clos1 && p.n == 0) &&
                  !(p.clos1 && cln_rotx && t2_solve == VET_T2S_STAGE1 &&
                    p.n < kRotClosPasses);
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
  CLEAN_HIPX(const SolveArgs *px = DevArgs(x, 0);)
  for (int dir = 0; dir < x.nf; ++dir) {
    const int di = (dir == 0), dj = (dir == 1), dk = (dir == 2);
    const int f1 = nx1 + di, f2 = nx2 + dj, f3 = nx3 + dk, fji = f2*f1, fkji = f3*fji;
    Real r1 = 0.0, r2 = 0.0;
    Kokkos::parallel_reduce("cln_real", SolveRpLb2(DevExeSpace(), 0, nmb*fkji),
    KOKKOS_LAMBDA(const int idx, Real &q1, Real &q2) {
      CLEAN_HIPX(const SolveArgs &x = *px;)   // in device memory: no per-thread copy
      int m = idx/fkji;
      int k = (idx - m*fkji)/fji;
      int j = (idx - m*fkji - k*fji)/f1;
      int i = idx - m*fkji - k*fji - j*f1;
      const bool cell = (i < nx1 && j < nx2 && k < nx3);   // its low face
      k += ks;
      j += js;
      i += is;
      const Real el = x.w(m,CLW_X,k-dk,j-dj,i-di), er = x.w(m,CLW_X,k,j,i);
      if (dir == 0 && cell && !(er >= -zero)) q1 += 1.0;
      if (IsBoundaryFace(x, dir, m, k, j, i)) return;
      const Real f = FaceFlux(x, CLW_X, dir, m, k, j, i, true);
      x.fc[dir](m,CLF_PT,k,j,i) = f;   // for WriteBack, next (QL is free)
      const Real ed = (f > 0.0) ? el : er;
      const bool r2 = !(fabs(f) <= (1.0 + 1.0e-12)*x.c*ed + x.c*zero);
      if (r2) q2 += 1.0;
      // the memory's kappa at its cap c in the last pass (MemoryUpwind)
      const Real fv = x.fc[dir](m,CLF_N+3,k,j,i);
      const Real eu = x.w(m,CLW_EK,k-(fv > 0.0)*dk,j-(fv > 0.0)*dj,i-(fv > 0.0)*di);
      if (fv != 0.0 && !(fabs(fv) <= x.c*eu)) ClampCount(x.ccnt, VET_CC_KM);
    }, Kokkos::Sum<Real>(r1), Kokkos::Sum<Real>(r2));
    n1 += r1;
    n2 += r2;
  }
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
  if (cln_mclc.extent_int(0) == 1) {   // last pass's face momentum terms at the cap
    auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), cln_mclc);
    const Real n = GlobalReduce(h(0), false);
    if (global_variable::my_rank == 0 && cln_verbose > 0 && n > 0.0) {
      std::printf(
          "CLEAN MCAP cycle %d t2s %d: %.0f face momentum terms at the cap h chi_f "
          "E in the last pass\n", pmy_pack->pmesh->ncycle, t2_solve, n);
    }
  }
  // the silent clamps since the last report (VET_CC_*): rhs cells x passes, faces x
  // brackets, the memory's faces at this solve's end, opacity evaluations (with ghosts)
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
