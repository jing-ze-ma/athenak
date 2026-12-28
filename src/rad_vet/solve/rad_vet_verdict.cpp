//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_verdict.cpp
//! \brief what a step is taken back for: a solve that has not converged (VerdictSolve) or
//! a new state that is not physical (VerdictState), and the step's retry (RejectStep)
//!
//!  called from: rad_vet_tasks.cpp, rad_vet_update.cpp (DbgReject)
//!  calls into: rad_vet_ledger.cpp (LzBook)

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <string>
#include <type_traits>
#include <utility>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "coordinates/coordinates.hpp"
#include "eos/eos.hpp"
#include "hydro/hydro.hpp"
#include "hydro/hydro_mergelat.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_ekinpay.hpp"
#include "rad_vet/grid/rad_vet_reduce.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/solve/rad_vet_flux.hpp"
#include "rad_vet/rad_vet_phase.hpp"
#include "utils/imex_sdirk2.hpp"
#include "utils/p_ledger.hpp"
#include "utils/repro_sum.hpp"
#include "utils/scratch_view.hpp"

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

namespace radvet {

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

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::VerdictState
//! \brief what the new state means: gas eint below its floor (a failed stage, dt_retry or
//! a warning); K1 and the reference force of an accepted solve

void RadiationVet::VerdictState(const SolvePass &p) {
  // a write-back that leaves gas eint < 0 is rejected like a failed solve (stage redone
  // by backward Euler, a backward-Euler step by dt_retry)
  if (cln_feedback && cln_neint > 0 && !p.t2stage && dtr_on) {
    if (!dtr_fail) {
      dtr_why = 4;   // reason eint<=0
      dtr_resid = cln_neint;
    }
    dtr_fail = true;
  }
  if (cln_feedback && cln_neint > 0 && !p.t2stage && !dtr_on &&
      global_variable::my_rank == 0) {
    std::printf("CLEAN WARNING cycle %d t2s %d: backward-Euler step accepted with %d "
                "cells of gas eint below 0 / its floor, E < 0 or not finite (no "
                "dt_retry)\n", pmy_pack->pmesh->ncycle, t2_solve, cln_neint);
  }
  if (cln_wbrej > 0 && !p.t2stage) RejectStep();   // (a stage: t2_fail)
  if (t2_solve == VET_T2S_STAGE1 || t2_solve == VET_T2S_STAGE2) {
    // (an E < 0 that the write-back's floor raised does not fail the stage: counted)
    t2_fail = (p.nit < 0) || (cln_feedback && cln_neint > 0) || cln_wbrej > 0;
    if (cln_lzbook && cln_feedback && t2_solve == VET_T2S_STAGE2 && !t2_fail) {
      LzBook(0.0, false);   // the accepted stage 2's L_z, pending until here
    }
  }
  // K1 = f(U^n) for the next predictor and time error: from an accepted backward-Euler
  // or stage-2 solve; a failed one leaves none (BE redo and auto-BE steps keep the last)
  if (t2_solve == VET_T2S_BESTORE || t2_solve == VET_T2S_STAGE2) {
    cln_k1ok = (p.nit >= 0) && !dtr_fail && !(t2_solve == VET_T2S_STAGE2 && t2_fail);
  }
  // force_reference = clean: the reference is the force of the converged, accepted first
  // coupled solve (each iterate recaptures it; a failed one is redone)
  if (force_ref == VET_FREF_CLEAN && cln_feedback && !cln_vzero && p.nit >= 0 &&
      p.nneg == 0 && !(p.t2stage && t2_fail) && !dtr_fail) {
    cln_fref_set = true;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RejectStep
//! \brief a rejected state (cln_wbrej) fails the cycle: dt_retry takes it again

void RadiationVet::RejectStep() {
  if (!dtr_on) {
    RadVetFatal("a rejected step (CLEAN WARNING ... rejected) needs <time>/dt_retry; "
                "mesh refinement has none: restart with a smaller dt there");
  }
  if (!dtr_fail) {
    dtr_why = cln_wbrej;
    dtr_resid = cln_wbres;
  }
  dtr_fail = true;
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::DbgReject
//! \brief dbg_reject (test): true once, in its cycle, at the check `at` of its solve

bool RadiationVet::DbgReject(const int at) {
  const bool r = cln_dbgrej == pmy_pack->pmesh->ncycle && at + t2_solve == 2;
  if (r) cln_dbgrej = -1;
  return r;
}

}  // namespace radvet
