//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_rhs.cpp
//! \brief the old vector of a stage (OldVector), the lagged donor form of the
//! off-diagonal stress flux (FaceDonor), and the right-hand side of a pass
//! (RightHandSide): its cells and its faces' sources.
//!
//!  called from: rad_vet_passes.cpp, rad_vet_tasks.cpp (OldVector)
//!  calls into: rad_vet_newton.cpp, rad_vet_bvals.cpp, rad_vet_init.cpp (DevArgs),
//!  rad_vet_reference.cpp and others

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
  const bool fve = fvc_dsb.extent_int(0) > 0;
  if (fve) RV_REALLOC(fvc_er, nmb1 + 1, ke - ks + 1, je - js + 1, ie - is + 1);
  auto dsb = fvc_dsb;
  auto fer = fvc_er;
  auto op = opac;
  const Real arad_ = arad;
  Real nn[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
  const int ni = ie - is + 1, nji = (je - js + 1)*ni, nkji = (ke - ks + 1)*nji;
  Kokkos::parallel_reduce("cln_old", SolveRp256(DevExeSpace(), 0, (nmb1 + 1)*nkji),
  KOKKOS_LAMBDA(const int idx, Real &ng, Real &ne, Real &nf, Real &na, Real &nu) {
    const int m = idx/nkji, k = ks + (idx - m*nkji)/nji;
    const int j = js + (idx - m*nkji - (k - ks)*nji)/ni, i = is + idx%ni;
    Real t = 0.0;
    Real eo = u0_(m,VET_E,k,j,i) + (stage ? inc(m,VET_T2_E,k,j,i) : 0.0);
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
//! \fn void DonorDir
//! \brief FaceDonor's kernel for the faces normal to n (n a template argument, as
//! RhsFacesDir): C(E_k) into CLF_XC, its last change into CLF_XC + 1.  The donor split
//! itself (slots xq) is XSplit's, of every face a pass reads, before it is read.  xop: the
//! rows take C itself (CrossOperator): C whole, its factor into CLF_XC + 1

template <int n, typename SA>
static void DonorDir(const SA *px, const FaceGrid &g, const bool first,
                     const bool made, const bool xop) {
  SolveFor("cln_xdonor", g.nmb1, g.ks, g.ke+(n == 2), g.js, g.je+(n == 1), g.is,
           g.ie+(n == 0),
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SA &x = *px;
    const auto &f = x.fc[n];
    if (xop) {
      Real cg = 0.0, cn = 0.0;
      if (!IsBoundaryFace(x, n, m, k, j, i)) {
        cg = CrossFactor(x, n, m, k, j, i);
        cn = CrossFlux(x, CLW_EK, n, m, k, j, i, cg);
      }
      // past free streaming the flux is c E_donor, and C's slope is not in the rows: the
      // light on the far side of a shadow's axis made C change sides, 5 c E_donor one
      // way, 4 the other, in every pass for ever.  A C that has turned over (its factor,
      // <= 0, stored > 0) goes in there as t C(X), the same flux at X = E_k (XSplit)
      if (cn*f(m,CLF_XC,k,j,i) < 0.0) cg = -cg;
      f(m,CLF_XC,k,j,i) = cn;
      f(m,CLF_XC+1,k,j,i) = cg;
      return;
    }
    const Real cn = FaceCross(x, CLW_EK, n, m, k, j, i);
    const Real cp = f(m,CLF_XC,k,j,i), d = cn - cp, dp = f(m,CLF_XC+1,k,j,i);
    // l < 0 where C turns back: step d/(1 - l), the fixed point of a mode C -> l C;
    // continuous in l.  (made: d holds what the new coefficients change, whole; the next
    // change over this one is the mode's l again)
    const Real l = (!made && d*dp < 0.0) ? d/dp : 0.0;
    const Real cu = first ? cn : cp + d/(1.0 - l);
    f(m,CLF_XC,k,j,i) = cu;
    f(m,CLF_XC+1,k,j,i) = first ? 0.0 : cu - cp;
  });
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
//! point of that mode.  first: a solve's first iterate, no history.  made: the pass has
//! made the closure or the opacities anew; C's change is then theirs, no mode of the
//! passes, and goes in whole.  (Over a last change at the digits it gave an l of -1e4
//! wherever the two signs differed: half of the faces kept the old C in the solve's last
//! passes).  In clear gas beside a shadow's edge no such step is enough: PassSettled's
//! cln_xop

void RadiationVet::FaceDonor(const bool first, const bool lat, const bool made) {
  if (!pmy_pack->pmesh->multi_d) return;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  cln_xd_on = false;
  GhostDefer(cln_w, CLW_EK, 1, cln_edep);   // one exchange
  GhostFill(cln_w, CLW_EO, 1, 0, 1);   // donors' E_old of the lag split
  if (lat) CsLateralStress(CLW_EK);
  SolveArgs x = MakeArgs();   // x.xq = -1: the central cross flux
  const SolveArgs *px = DevArgs(x, 0);
  const FaceGrid g{nmb1, ks, ke, js, je, is, ie};
  const bool xop = cln_xop;
  SolveArgs xs = x;
  xs.xq = cln_xqs;
  WithCase(xs, [&](auto c) {
    const auto *p = c.template As<2>(px);
    DonorDir<0>(p, g, first, made, xop);
    if (x.nf > 1) DonorDir<1>(p, g, first, made, xop);
    if (x.nf > 2) DonorDir<2>(p, g, first, made, xop);
  });
  cln_xd_on = true;
}

//----------------------------------------------------------------------------------------
//! \fn void CrossFaces
//! \brief CrossOperator's kernel for the faces normal to n: CrossRest of vector e into v

template <int n, typename SA>
static void CrossFaces(const SA *px, const FaceGrid &g, const int e,
                       const DvceArray5D<Real> &v) {
  auto v_ = v;
  SolveFor("cln_crossf", g.nmb1, g.ks, g.ke+(n == 2), g.js, g.je+(n == 1), g.is,
           g.ie+(n == 0),
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    v_(m,n,k,j,i) = CrossRest(*px, e, n, m, k, j, i);
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CrossOperator
//! \brief w(dst) += h div CrossRest(w(e)), over w(div) where div >= 0; e's ghosts are
//! filled.  C is linear in E.  Its donor form alone finds the C of the solution
//! by substitution: 15 to 20 passes in clear gas beside a shadow's edge, and where that
//! did not contract the solve failed.  With cln_xop (PassSettled) a pass solves
//! (A + D) X = B, D this operator, D E_k = 0: the same fluxes at the fixed point, and a
//! change that is Newton's in C.  The preconditioner stays A's, an M-matrix

void RadiationVet::CrossOperator(const int e, const int dst, const int div) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const FaceGrid g{pmy_pack->nmb_thispack - 1, id.ks, id.ke, id.js, id.je, id.is, id.ie};
  cln_ysl = -1;   // (a slot of the Krylov vectors: another E at each call)
  CsLateralStress(e);
  cln_ysl = -1;
  SolveArgs x = MakeArgs();
  x.xq = -1;
  const SolveArgs *px = DevArgs(x, 4);
  // (WriteBack's scratch, which nothing holds in a linear solve)
  auto v = ScratchView<DvceArray5D<Real>>("cln_xf", g.nmb1 + 1, 3, cln_w.s.extent_int(2),
                                          cln_w.s.extent_int(3), cln_w.s.extent_int(4));
  SolveArgs xs = x;
  xs.xq = cln_xqs;
  WithCase(xs, [&](auto c) {
    const auto *p = c.template As<2>(px);
    CrossFaces<0>(p, g, e, v);
    if (x.nf > 1) CrossFaces<1>(p, g, e, v);
    if (x.nf > 2) CrossFaces<2>(p, g, e, v);
  });
  // (a coarser cell's face at a layer's edge: its sub-faces' mean, LayerOperatorMatch)
  if (pmy_pack->pmesh->layered) pmy_pack->pmesh->play->FixFlux(v, 0, 1);
  SolveFor("cln_crossd", g.nmb1, g.ks, g.ke, g.js, g.je, g.is, g.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SolveArgs &x = *px;
    Real d = 0.0;
    for (int n = 0; n < x.nf; ++n) {
      d += DivF(x, n, m, k, j, i, v(m,n,k,j,i), v(m,n,k+(n == 2),j+(n == 1),i+(n == 0)));
    }
    x.w(m,dst,k,j,i) += x.h*d/((div >= 0) ? x.w(m,div,k,j,i) : 1.0);
  });
}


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
//! parts and, bud, the budget's scales.  px: xh in device memory, CaseArgs where it is
//! that case (one case a kernel: the general one is too large to run fast)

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
  // fvc_dsb would drive the energy of thin hot gas below 0).
  // With the memory sum_d w_d X^n_d (OldVector) and the booked face sums a converged row
  // gives E = J of the rays (the rest is sigma (J - J_old))
  const bool fvo = fvc_er.extent_int(0) > 0;
  auto fer = fvc_er;
  // SteadyStart's equilibrium relax (icr_fmeas): h -> infinity
  const bool stw = StageWorkOn();   // (CLW_EI changed after T: StageWork)
  const bool eqr = icr_fmeas && xh.vzero && xh.feedback;
  const bool hld = GasHeld();   // (icr_hold: cells whose gas keeps its T)
  auto hd = icr_hold;
  const auto *peos = SolveDev(eos, 2);
  const bool xte = xh.feedback;   // CLW_XA, CLW_XW
  const bool gpic = cln_gpic;   // (a stalled solve: Picard gas row)
  // sdirk2's stage 2: the chord, CLW_RR holds the last pass's T
  const bool gsc = t2_solve == VET_T2S_STAGE2;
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
      // the comoving E the gas exchanges with (ComovingE), >= 0 for |y| <= E/(2 |beta|),
      // any realisable flux: past it only counted; the gas eint takes the same sb
      // (CLW_EP): energy exact
      ek = fmax(x.w(m,CLW_EK,k,j,i), 0.0);
      Real f2, ex;
      ComovingE(b2, ba, gm, dop, f2, ex);
      if (2.0*by > ex*ek) ClampCount(x.ccnt, VET_CC_Y);
      // sb = hcke [dop E + 2 gamma beta.F'/c] with F' = F - a E
      const Real bp = ba*x.w(m,CLW_EK,k,j,i);
      sb = hcke*(dop*x.w(m,CLW_EK,k,j,i) + f2*(by - bp));
      x.w(m,CLW_JV+1,k,j,i) = hcke*dop;   // d sb/dE (NewtonUpdate)
      gr = stw || sb != -x.w(m,CLW_EP,k,j,i);   // T took the last pass's sb, EI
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
      // slope (Picard on the bracketed root T of the gas row); held gas has none
      if (gpic || (hld && hd(m,k,j,i) > 0.0)) {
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
    const Real sdv = !faces ? 0.0 : SourceDivergence(x, m, k, j, i);
    const Real hes = eso ? x.h*es(m,k,j,i) : 0.0;
    // (held gas: its emission and absorption at its T, no gas row)
    x.w(m,CLW_B,k,j,i) = (eqr && !(hld && hd(m,k,j,i) > 0.0)) ?
        x.w(m,CLW_EO,k,j,i) + x.w(m,CLW_EI,k,j,i) + hf - eg - work
        + x.w(m,CLW_RY,k,j,i)*hcke*fmax(x.w(m,CLW_EK,k,j,i), 0.0) - sdv + hes :
        (xok ? x.w(m,CLW_EO,k,j,i) + xch - work - sdv + sb + hes :
               x.w(m,CLW_EO,k,j,i) + hckp*arad_*SQR(SQR(t))
               - rr*hcke*fmax(x.w(m,CLW_EK,k,j,i), 0.0) - work - sdv + sb + gres + hes);
    x.w(m,CLW_PD,k,j,i) = wq;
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
    // (the face flux scale: FaceCoefficients)
    const Real fl = (eso ? fabs(es(m,k,j,i)) : 0.0) + x.w(m,CLW_FB,k,j,i);
    const Real eo = fabs(x.w(m,CLW_EO,k,j,i));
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
//! With gas coupling, the beta terms of Ma et al. (2025, eq. 56) in their exact form
//! (ComovingE): emission takes G = 1/gamma (CLW_GM) and B adds hc kE [dop E_k + 2 gamma
//! beta.(y_k - a E_k/c)] (y_k = F/c of the iterate; the gas eint takes its opposite,
//! CLW_EP), with beta = v/c (CLW_BT) and the emission with these terms (CLW_RE) for the
//! face fluxes (eq. 57).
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

  if (x.feedback && !cln_bkeep) {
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
      const Real d = uh(m,IDN,k,j,i), t = x.w(m,CLW_T,k,j,i);
      Real b2 = 0.0, ba = 0.0, by = 0.0, gm, dop, f2, ex, e, pg, chi_rho, chi_t, cv;
      for (int n = 0; n < 3; ++n) {
        const Real bt = x.w(m,CLW_BT+n,k,j,i);
        b2 += SQR(bt);
        ba += bt*x.w(m,CLW_A1+n,k,j,i)/x.c;
        by += bt*x.fcell(m,n,k,j,i)/x.c;
      }
      ComovingE(b2, ba, gm, dop, f2, ex);
      // (hc kP a T^4 and the exchange's beta terms: RE - hc kE E is the E row's exchange,
      // whose momentum HrBeta and the faces' beta term carry)
      const Real ek = x.w(m,CLW_EK,k,j,i);
      x.w(m,CLW_RE,k,j,i) = x.h*x.c*(op(m,VET_OP_P,k,j,i)*arad_*gm*SQR(SQR(t)) +
                                     op(m,VET_OP_E,k,j,i)*(dop*ek + f2*(by - ba*ek)));
      // r of the exchange, for the face beta terms (FaceWeights, FaceSource)
      eos.ThermoAt(d, t, e, pg, chi_rho, chi_t, cv);
      const Real s = 4.0*x.h*x.c*op(m,VET_OP_P,k,j,i)*gm*arad_*t*t*t;
      x.w(m,CLW_GX,k,j,i) = (s > 0.0) ? s/(d*cv + s) : 0.0;
    });
    // E_k's ghosts are those of its last change; BT, RE, GX in one exchange before the
    // lateral sums
    GhostDefer(cln_w, CLW_BT, 4, 1);   // (depth 1: read by the faces' cells)
    GhostFill(cln_w, CLW_GX, 1, 0, 1);
    {   // (FaceCross: a layer ghost is the coarse cell's own beta, unsloped)
      const bool lc = cln_layc;
      cln_layc = true;
      static_assert(CLW_VP == CLW_BC + 3, "beta and the lever: one exchange");
      GhostFill(cln_w, CLW_BC, rx ? 6 : 3, 0, 1);
      cln_layc = lc;
    }
    if (StageWorkOn()) StageWork(beta);
    if (lat) CsLateralStress(CLW_EK);
  }
  if (beta) return;
  if (faces) RhsFaces();
  const SolveArgs *px = DevArgs(x, 0);
  WithCase(x, [&](auto c) {
    if (bud) {
      RhsCells<true>(c.As(px), x, faces);
    } else {
      RhsCells<false>(c.As(px), x, faces);
    }
  });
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
  // newton_acc: the E row's scale is its right side B itself (T eliminated), at least the
  // round-off of the gross terms over the accuracy asked for
  const bool net = (cln_acc > 0.0);
  const Real ro = net ? 16.0*std::numeric_limits<Real>::epsilon()/cln_acc : 0.0;
  Real smax[2] = {0.0, 0.0};
  // flat range reduction
  const int n1 = ie - is + 1, n2 = je - js + 1, nji = n2*n1, nkji = (ke - ks + 1)*nji;
  Kokkos::parallel_reduce("cln_smax", SolveRp256(DevExeSpace(), 0, (nmb1 + 1)*nkji),
  KOKKOS_LAMBDA(const int idx, Real &se, Real &sg) {
    const int m = idx/nkji, k = ks + (idx%nkji)/nji, j = js + (idx%nji)/n1;
    const int i = is + idx%n1;
    se = fmax(se, net ? fabs(w(m,CLW_EK,k,j,i)) : w(m,CLW_SE,k,j,i));
    sg = fmax(sg, w(m,CLW_SG,k,j,i));
  }, Kokkos::Max<Real>(smax[0]), Kokkos::Max<Real>(smax[1]));
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, smax, 2, MPI_ATHENA_REAL, MPI_MAX, MPI_COMM_WORLD);
#endif
  const Real fse = 1.0e-12*smax[0];
  const Real fsg = fmax(1.0e-12*smax[1], 1.0e-300);
  SolveFor("cln_sfloor", nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real s = net ? fmax(w(m,CLW_B,k,j,i), ro*w(m,CLW_SE,k,j,i)) : w(m,CLW_SE,k,j,i);
    w(m,CLW_SE,k,j,i) = fmax(s, fmax(fse, 1.0e-300));
    w(m,CLW_SG,k,j,i) = fmax(w(m,CLW_SG,k,j,i), fsg);
  });
}

// the face kernels, compiled in rad_vet_rhs_faces_any.cpp, _star.cpp: not here again
template <int n, typename SA, typename SR>
void RhsFacesDir(const SA *px, const SR *pxr, const FaceGrid &g);

template <int n, typename SA, typename SR>
void RhsFacesEnd(const SA *px, const SR *pxr, const FaceGrid &g);

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RhsFaces
//! \brief the right-hand side's face sources (CLF_SR)

void RadiationVet::RhsFaces() {
  hostpump::Poke(30.0);   // (the launches of RhsFacesDir)
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke, nmb1 = pmy_pack->nmb_thispack - 1;
  SolveArgs x = MakeArgs();
  const SolveArgs *px = DevArgs(x, 0);
  SolveArgs xr = x;   // the face sources with the central cross flux
  xr.xq = -1;
  const SolveArgs *pxr = DevArgs(xr, 3);
  // each face's source once, for its two cells (CLF_SR)
  const int nf = x.nf;
  // one launch per direction, its face code for a compile-time direction (RhsFacesDir)
  const FaceGrid g{nmb1, ks, ke, js, je, is, ie};
  // (the pass's operator face weights too, where the donor split is on: cln_fwq)
  cln_fwq = (x.xq >= 0);
  WithCase(x, [&](auto c) {   // (its two args differ in CaseArgs' constants only: px)
    const auto *q = c.template As<0, true>(px);
    const auto *qr = c.template As<2, true>(px, pxr);
    RhsFacesDir<0>(q, qr, g);
    if (nf > 1) RhsFacesDir<1>(q, qr, g);
    if (nf > 2) RhsFacesDir<2>(q, qr, g);
    const auto *e = c.As(px);
    const auto *er = c.template As<2>(px, pxr);
    RhsFacesEnd<0>(e, er, g);
    if (nf > 1) RhsFacesEnd<1>(e, er, g);
    if (nf > 2) RhsFacesEnd<2>(e, er, g);
  });
  LayerMatch(cln_fc1, CLF_SR);   // (layered mesh: the sources' divergence telescopes)
}

}  // namespace radvet
