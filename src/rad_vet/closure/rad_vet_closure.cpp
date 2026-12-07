//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_closure.cpp
//! \brief Closure of the clean implicit radiation solve: the formal solution on the
//! predicted end-of-step state gives each cell's Eddington tensor D, half-range factors
//! h+- and non-locality C1.
//!
//!  called from: rad_vet_tasks.cpp
//!  calls into: rad_vet_bvals.cpp, rad_vet_closure_faces.cpp, rad_vet_closure_rays.cpp,
//!    rad_vet_closure_ring.cpp, rad_vet_init.cpp, rays/sc_build.cpp,
//!    rays/sc_directions.cpp, rays/sc_source.cpp,
//!    rays/sc_sph_walls.cpp

#include <math.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <utility>

#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "eos/eos.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_opacity.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "utils/imex_sdirk2.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::BuildClosure
//! \brief builds the closure for t^{n+1}, once per step and dt (all stage solves end
//! there); closure_form = eddington: isotropic

void RadiationVet::BuildClosure() {
  if (cln_sphere) {
    if (!cln_havec) ClosureSphere();
    if (!cln_havec && csc_hr) HrShapes();   // (hrflux: the faces' analytic half ranges)
    cln_havec = true;
    return;
  }
  const Real time = pmy_pack->pmesh->time;
  const Real dt = pmy_pack->pmesh->dt;
  if (cln_havec && time == cln_tc && dt == cln_dtb) return;

  if (cln_edd) {
    ClosureEddington();
    if (csc_hr) HrShapes();
  } else if (csc_hr && !hr_gd && pmy_pack->pmesh->ncycle > 0 && !cln_insteady) {
    // (hrflux: the rays of the last step's HrSweep, no sweep; its source (C1) again, as
    // it is no restart state)
    PredictState(false);
    CscReady();
    CscSource();
    if (!csc_bal) {   // (a restart: the x1 shares csc_lh balanced as a run's, the balance's
      const int ic = vray_icut;   // sweeps on csc_in, not on the restart's rays; no cut)
      vray_icut = 0;
      ScCutSet();
      CscKSet();
      csc_k.nx = csc_in;
      CscBalance();
      vray_icut = ic;
      ScCutSet();
    }
    ClosureFromSc();
    if (cln_opsaved) Kokkos::deep_copy(opac, cln_opb);
    ClosureFill();
  } else {
    PredictState(!csc_hr);   // (hrflux: a steady sweep of the current state)
    csc_q0 = csc_hr;
    TraceRays();
    csc_q0 = false;
    if (cln_opsaved) Kokkos::deep_copy(opac, cln_opb);
    ClosureFill();
  }
  GhostFill(cln_s, 0, cln_s.extent_int(1));

  cln_tc = time;
  cln_dtb = dt;
  cln_havec = true;
  cln_cip = true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ClosureEddington
//! \brief closure_form = eddington: D = I/3, h+- = +-1/4, k+ = I/6, C1 = 0

void RadiationVet::ClosureEddington() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  auto cs = cln_s;
  const int kb = KpSlot(pmy_pack->pmesh->use_cubed_sphere);
  SolveFor("cln_edd", nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    for (int a = 0; a < 3; ++a) {
      cs(m,CLN_D11+a,k,j,i) = 1.0/3.0;
      cs(m,CLN_D11+3+a,k,j,i) = 0.0;
      cs(m,CLN_HP+a,k,j,i) = 0.25;
      cs(m,CLN_HM+a,k,j,i) = -0.25;
    }
    for (int a = 0; a < 9 && kb + a < cs.extent_int(1); ++a) {
      cs(m,kb+a,k,j,i) = (a%4 == 0) ? 1.0/6.0 : 0.0;
    }
    cs(m,CLN_C1,k,j,i) = 0.0;
    cs(m,CLN_J,k,j,i) = 0.0;
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ClosureIterate
//! \brief closure from the formal solution of the current iterate's E, T and F (extrap1:
//! the stage-1 solve's pass 1)

void RadiationVet::ClosureIterate() {
  IterateState();
  // (hrflux_rays_td: the rays' stage 1 from I^n, q = 1/(c g dt): the trunk's stage-1
  // set; SDIRK2 rays keep its stage vector, HrTdKeep)
  if (hr_td) vgd_tdq = 1.0/(c_light*pmy_pack->pmesh->dt*imex_sdirk2::Gamma());
  vgd_tds1 = hr_td;
  TraceRays();
  vgd_tds1 = false;
  vgd_tdq = 0.0;
  ClosureFill();
  GhostFill(cln_s, 0, cln_s.extent_int(1));
  cln_havec = false;
  cln_cip = true;
}

// (the rays' state: the Newton iterate's E and T, u0's F)
void RadiationVet::IterateState() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  auto iw_ = iw;
  auto u0_ = u0;
  auto w = cln_w;
  par_for("cln_clositer", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    iw_(m,VET_IW_EN,k,j,i) = fmax(w(m,CLW_EK,k,j,i), 0.0);
    iw_(m,VET_IW_TP,k,j,i) = w(m,CLW_T,k,j,i);
    iw_(m,VET_IW_F1,k,j,i) = u0_(m,VET_F1,k,j,i);
    iw_(m,VET_IW_F2,k,j,i) = u0_(m,VET_F1+1,k,j,i);
    iw_(m,VET_IW_F3,k,j,i) = u0_(m,VET_F1+2,k,j,i);
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrSweep
//! \brief hrflux: the step's last HO sweep, from the step's I^n with the source of the
//! new state, re-anchored to its E (CscStep): the rays the next step's closure reads

void RadiationVet::HrSweep() {
  RayBuild();
}

// a formal solution of the current state; hrflux_rays_td's I^{n+1} build (q > 0) of the
// Newton iterate's (IterateState, as the trunk's re-trace), not of u0, whose write-back
// of the solve's residual the rays would keep in I^n
void RadiationVet::RayBuild() {
  const bool it = hr_td && vgd_tdq > 0.0;
  if (it) {IterateState();} else {PredictState(false);}
  TraceRays();
  if (!it && cln_opsaved) Kokkos::deep_copy(opac, cln_opb);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RayMoments
//! \brief ray moments J, K, H+-, <|I - S|> and face fluxes (CLN_*, not normalised) into
//! dst: of a new formal solution of the current state, or (solve = false) of the closure
//! in place

void RadiationVet::RayMoments(DvceArray5D<Real> dst, const bool solve) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;

  if (solve) RayBuild();

  auto cs = cln_s;
  const int kb = KpSlot(pmy_pack->pmesh->use_cubed_sphere);
  SolveFor("cln_raymom", nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real jr = cs(m,CLN_J,k,j,i);
    for (int n = 0; n < cs.extent_int(1); ++n) {
      dst(m,n,k-ks,j-js,i-is) = ((CellMoment(n, kb) && n != CLN_J) ? jr : 1.0)*
                                cs(m,n,k,j,i);
    }
  });
  cln_havec = false;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ClosureAfterSolve
//! \brief closure_form = extrap1: store the stage-1 closure's moments at
//! t^n + (a21 + g) dt, and a backward-Euler solve's at t^{n+1}

void RadiationVet::ClosureAfterSolve() {
  const Real time = pmy_pack->pmesh->time;
  const Real dt = pmy_pack->pmesh->dt;
  if (t2_solve == VET_T2S_STAGE2) return;
  if (t2_solve == VET_T2S_STAGE1) {
    RayMoments(cln_mc, false);
    const imex_sdirk2::Tableau tb = imex_sdirk2::Make();
    cln_tm = time + (tb.a21 + tb.g)*dt;
    cln_have_c = true;
    cln_cand_be = false;
    RingJump();
    return;
  }
  RayMoments(cln_mc);
  cln_tm = time + dt;
  cln_have_c = true;
  cln_cand_be = (t2_solve != VET_T2S_STAGE2);
  RingJump();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RingSolveSet
//! \brief ring = jump: the face half ranges use the swept set of the step's
//! rotation block

void RadiationVet::RingSolveSet() {
  if (cln_cssc) return;   // (cubed-sphere sc rays: RingUnion's two sets)
  const int64_t bs = RotBlock(pmy_pack->pmesh->ncycle);
  const int ns = static_cast<int>(cln_fvblk.size());
  for (int q = 0; q < ns && ns > 1; ++q) {
    if (cln_fvblk[q] == bs) Kokkos::deep_copy(cln_fvd, cln_fvdm[q]);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RingJump
//! \brief ring = jump: at a rotation-block end the moments jump to the next
//! block's; the next step does not extrapolate through it

void RadiationVet::RingJump() {
  if (!cln_rjump) return;
  Kokkos::deep_copy(cln_mc, cln_rnew);
  cln_cand_be = true;
  cln_rjump = false;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ClosureExtrap
//! \brief closure_form = extrap(2): the closure at the stage time from ray moments of
//! converged solutions, extrapolated linearly in time (exact for S and inflow linear in
//! t).  The line runs through t^{n-1} and t^n, or (stage 2, extrap2) t^n and stage 1.
//! Cells whose extrapolate is not realisable keep the latest moments (counted); first
//! step, restart and backward Euler use t^n alone (or build it).  extrap1 with stage 1
//! before t^{n+1} (sdirk2): stage 1 uses the last step's moments, stage 2 the
//! line through the last and this step's stage-1 sets, weighted 1/(1 + z), z = c dt/dx
//! (no over-relaxation where the field is quasi-static)

void RadiationVet::ClosureExtrap() {
  const Real time = pmy_pack->pmesh->time;
  const Real dt = pmy_pack->pmesh->dt;
  cln_nguard = 0;
  // (stage 2: the line through two stage-1 sets, the last not from backward Euler, a
  // restart or a ring jump)
  const bool usec = t2_solve == VET_T2S_STAGE2 && cln_have_c && !cln_cand_be &&
                    cln_have_n && cln_tn < time && cln_tm > cln_tn;
  if (t2_solve == VET_T2S_STAGE2 && !usec) return;

  // a new step: the last stage-1 set (before t^n+1) becomes t^n's
  if (cln_have_c && cln_tm <= time) {
    std::swap(cln_mn, cln_mc);
    cln_tn = cln_tm;
    cln_have_n = true;
    cln_have_c = false;
  }
  if (!cln_have_n || !(cln_tn <= time)) {
    BuildClosure();
    // (hrflux, a fresh start's backward-Euler step: the moments it takes, ClosureRedo)
    if (csc_hr && !hr_td && pmy_pack->pmesh->ncycle == 0 && !cln_insteady &&
        t2_solve < VET_T2S_STAGE1
        && hr_c0n >= 0) {
      if (!dtr_on && global_variable::my_rank == 0) {
        std::printf("<rad_vet> NOTE hrflux: no first-step closure redo without "
                    "<time>/dt_retry\n");
      }
      if (!dtr_on) hr_c0n = -1;
      if (dtr_on && hr_c0b.size() != cln_mc.size()) {
        hr_c0b = DvceArray5D<Real>("vet_hr_c0b", cln_mc.layout());
      }
      if (dtr_on) RayMoments(hr_c0b, false);
    }
    return;
  }

  // the line M(t) = Mb + (t - tb)/(tb - ta) (Mb - Ma) at the stage time ts
  const bool stage = (t2_solve == VET_T2S_STAGE1 || t2_solve == VET_T2S_STAGE2);
  Real ts = time + dt;
  if (t2_solve == VET_T2S_STAGE1) {
    const imex_sdirk2::Tableau tb = imex_sdirk2::Make();
    ts = time + (tb.a21 + tb.g)*dt;
  }
  const bool line = stage && usec;
  auto ma = cln_mn;
  auto mb = usec ? cln_mc : cln_mn;
  const Real wx = line ? (ts - cln_tm)/(cln_tm - cln_tn) : 0.0;
  auto mn = usec ? cln_mc : cln_mn;   // (a guarded cell: the latest moments)

  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  const int ni = ie - is + 1, nj = je - js + 1, nk = ke - ks + 1;
  auto cs = cln_s;
  const int ns = cs.extent_int(1);
  const bool hk = ns > CLN_KMC;   // (cs hrflux: k- held)
  auto valid = cln_v;
  SolveArgs x = MakeArgs();
  int nguard = 0;
  Kokkos::parallel_reduce("cln_extrap",
                          Kokkos::RangePolicy<DevExeSpace>(0, (nmb1 + 1)*nk*nj*ni),
  KOKKOS_LAMBDA(const int t, int &ng) {
    const int i = is + t%ni;
    const int j = js + (t/ni)%nj;
    const int k = ks + (t/(ni*nj))%nk;
    const int m = t/(ni*nj*nk);
    // (stage 2 of sx: the line times 1/(1 + z), z = c dt/dx of the thinnest direction)
    Real z = 0.0;
    for (int d = 0; d < x.nf && line; ++d) {
      z = fmax(z, x.c*dt*DivF(x, d, m, k, j, i, 0.0, 1.0));
    }
    const Real wc = wx/(1.0 + z);
    Real q[CLN_NQ];   // (cs hrflux: and k-, CLN_KMC)
    const int kr = k - ks, jr = j - js, ir = i - is;
    for (int n = 0; n < CLN_NQ; ++n) {
      q[n] = (n >= ns) ? 0.0 :
             mb(m,n,kr,jr,ir) + wc*(mb(m,n,kr,jr,ir) - ma(m,n,kr,jr,ir));
    }
    // the extrapolated moments must be those of a non-negative intensity
    const bool ok = line && ma(m,CLN_J,kr,jr,ir) > 0.0 && q[CLN_J] > 0.0 &&
                    Realizable(x, q, m, k, j, i, hk);
    if (!ok) {
      if (line && mn(m,CLN_J,kr,jr,ir) > 0.0) ++ng;
      // (cubed sphere: face sums, held on both sides, stay extrapolated alike)
      for (int n = 0; n < ns; ++n) {
        if (!x.cub || CellMoment(n)) q[n] = mn(m,n,kr,jr,ir);
      }
    }
    StoreMoments(cs, valid, q, m, k, j, i, KpSlot(x.cub), CLN_NQ);
  }, Kokkos::Sum<int>(nguard));
  cln_nguard = static_cast<int>(GlobalReduce(nguard, false));
  cln_nguard_sum += cln_nguard;
  if (line) cln_next_sum += 1.0;

  // (hrflux_rays_td, a restart before its first build: iw's E^n is the file's, HrTdRst)
  if (hr_td && vgd_tdr.extent_int(1) > 2 && !vgd_tds.is_allocated()) {
    auto iw_ = iw;
    auto vr = vgd_tdr;
    const int c = vgd_tdr.extent_int(1) - 2;
    par_for("vet_hr_tdiw", DevExeSpace(), 0, vr.extent_int(0) - 1, 0, vr.extent_int(2) - 1,
            0, vr.extent_int(3) - 1, 0, vr.extent_int(4) - 1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      iw_(m,VET_IW_EN,k,j,i) = vr(m,c,k,j,i);
    });
  }
  ClosureFill();
  GhostFill(cln_s, 0, cln_s.extent_int(1));
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::PredictState
//! \brief predict the t^{n+1} state for the formal solution (iw: E, T, F; opac if
//! T-dependent), O(dt^2), from the hydro's explicit stage and K1 = f(U^n) (FSAL):
//!  1. momentum: hydro + dt K1_M (cancels the explicit gravity kick where supported);
//!  2. transport: dt (K1_E + K1_EN), losses beyond the content at constant relative rate;
//!  3. exchange: implicit local relaxation of (eint, E) over dt.
//! No valid K1 (first step, backward Euler): only 3.  No feedback: gas fixed.
//! use_k1 = false: the current state itself

void RadiationVet::PredictState(const bool use_k1) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int n1 = indcs.nx1 + 2*indcs.ng;
  int n2 = (indcs.nx2 > 1) ? (indcs.nx2 + 2*indcs.ng) : 1;
  int n3 = (indcs.nx3 > 1) ? (indcs.nx3 + 2*indcs.ng) : 1;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  Real dt = pmy_pack->pmesh->dt;

  FluidRef fl = FluidRef::Get(pmy_pack);
  const bool fluid = fl.on;
  const bool exch = use_k1;
  const bool rates = exch && t2_ok && (t2k1.extent_int(0) > nmb1);

  // opacities at the predicted state; the solve itself uses those of the stage
  cln_opsaved = fluid && !opac_zero && (opacity_type != VET_OPAC_CONST);
  if (cln_opsaved) {
    if (cln_opb.extent_int(1) != opac.extent_int(1)) {
      Kokkos::realloc(cln_opb, opac.extent_int(0), opac.extent_int(1),
                      opac.extent_int(2), opac.extent_int(3), opac.extent_int(4));
    }
    Kokkos::deep_copy(cln_opb, opac);
  }
  const bool new_opac = cln_opsaved;

  auto iw_ = iw;
  auto u0_ = u0;
  auto uh = fl.u0;
  auto eos = fl.eos;
  auto k1 = t2k1;
  auto opac_ = opac;
  int otype = opacity_type;
  Real kp = kappa_p, ke_ = kappa_e, kf = kappa_f, ksc = kappa_s;
  Real rref = opac_rho_ref, tref = opac_t_ref, aa = opac_a, bb = opac_b;
  VetOpacTab otab_ = otab;
  bool scat = vscat;
  Real arad_ = arad, cl = c_light;
  const bool feedback = cln_feedback;
  SolveArgs x = MakeArgs();

  SolveFor("cln_predict", nmb1, 0, n3-1, 0, n2-1, 0, n1-1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    // K1 is stored on active cells only; ghost cells take the explicit state
    const bool active = (k >= ks && k <= ke && j >= js && j <= je && i >= is && i <= ie);
    const bool use_rates = rates && active;
    const bool relax = exch && feedback && active;
    const Real e0 = u0_(m,VET_E,k,j,i);
    Real e = e0, d = 1.0, t = 0.0;
    if (fluid) {
      d = uh(m,IDN,k,j,i);
      Real mom[3] = {uh(m,IM1,k,j,i), uh(m,IM2,k,j,i), uh(m,IM3,k,j,i)};
      // (cubed sphere: covariant m_a, the metric KE through the frame of y)
      Real pv[3];
      GasVector(x, m, k, j, i, mom, pv);
      const Real ekin = 0.5*(SQR(pv[0]) + SQR(pv[1]) + SQR(pv[2]))/d;
      const Real eint_h = fmax(GasEint(x, uh, ekin, m, k, j, i), 0.0);
      t = eos.Temperature(d, eint_h);
      if (use_rates && !feedback) {
        // gas held fixed: E advances at its own rate, which includes the exchange
        const Real de = dt*k1(m,VET_T2_E,k,j,i);
        e = PredictE(e0, de);
      } else if (relax) {
        // transport over dt (valid K1) less the radiation force's work, then the
        // implicit local exchange of (eint, E)
        if (use_rates) {
          for (int n = 0; n < 3; ++n) mom[n] += dt*k1(m,VET_T2_M1+n,k,j,i);
          GasVector(x, m, k, j, i, mom, pv);
          const Real ekin_new = 0.5*(SQR(pv[0]) + SQR(pv[1]) + SQR(pv[2]))/d;
          const Real de = dt*(k1(m,VET_T2_E,k,j,i) + k1(m,VET_T2_EN,k,j,i))
                          - (ekin_new - ekin);
          e = PredictE(e0, de);
        }
        // E (1 + h c kE) = e + h c kP a T^4,  eint(T) + E = eint_h + e
        const Real hce = dt*cl*opac_(m,VET_OP_E,k,j,i);
        const Real hcp = dt*cl*opac_(m,VET_OP_P,k,j,i)*arad_;
        t = ExchangeTemperature(eos, d, hcp/(1.0 + hce), eint_h + e*hce/(1.0 + hce),
                                t);
        e = (e + hcp*SQR(SQR(t)))/(1.0 + hce);
      }
    } else if (use_rates) {
      const Real de = dt*k1(m,VET_T2_E,k,j,i);
      e = PredictE(e0, de);
    }

    if (active) {
      iw_(m,VET_IW_EN,k,j,i) = e;
      iw_(m,VET_IW_TP,k,j,i) = t;
      iw_(m,VET_IW_F1,k,j,i) = u0_(m,VET_F1,k,j,i);
      iw_(m,VET_IW_F2,k,j,i) = u0_(m,VET_F1+1,k,j,i);
      iw_(m,VET_IW_F3,k,j,i) = u0_(m,VET_F1+2,k,j,i);
    }
    if (new_opac) {
      Real op, oe, of, os;
      if (otype == VET_OPAC_TABLE) {
        VetTableOpacities(otab_, d, t, op, oe, of, os);
        VetScatterEos(otab_, eos, d, t, of, os);
      } else {
        VetOpacities(otype, d, t, kp, ke_, kf, ksc, rref, tref, aa, bb, op, oe, of, os);
      }
      opac_(m,VET_OP_P,k,j,i) = d*op;
      opac_(m,VET_OP_E,k,j,i) = d*oe;
      opac_(m,VET_OP_T,k,j,i) = d*(of + os);
      if (scat) opac_(m,VET_OP_S,k,j,i) = d*os;
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ClosureSphere
//! \brief exact closure of a uniformly bright sphere of radius R = closure_sphere_radius
//! in vacuum.  Outside, the cone mu > mu_c = sqrt(1 - R^2/r^2): D_rr = (1 + mu_c +
//! mu_c^2)/3, D_tt = D_pp = (1 - D_rr)/2, h+_r = (1 + mu_c)/2, h-_r = 0, h+-_t = h+-_p =
//! +-S/(pi (1 - mu_c)), S = int_{mu_c}^1 sqrt(1 - mu^2) dmu, C1 = 1; k+^r = (D_rr, 0, 0),
//! k+^t = (k, D_tt/2, 0), k+^p = (k, 0, D_pp/2), k = (R/r)(1 + mu_c)/(3 pi).  Inside:
//! isotropic.  Cubed sphere: Cartesian about r_hat and the lateral family normals n_d

void RadiationVet::ClosureSphere() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  const Real rs = cln_sph_r;
  const bool cub = pmy_pack->pmesh->use_cubed_sphere;
  auto x1v = pmy_pack->pcoord->x1v;
  auto cs = cln_s;
  SolveArgs x = MakeArgs();

  SolveFor("cln_sphere", nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real r = x1v(m,i);
    Real drr = 1.0/3.0, hpr = 0.25, hmr = -0.25, ht = 0.25, c1 = 0.0, kr = 0.0,
         krr = 1.0/6.0;
    if (r > rs) {
      const Real q = rs/r;
      const Real mc = std::sqrt(fmax(1.0 - q*q, 0.0));
      drr = (1.0 + mc + mc*mc)/3.0;
      hpr = 0.5*(1.0 + mc);
      hmr = 0.0;
      // S/(pi (1 - mu_c)) with 1 - mu_c = q^2/(1 + mu_c); S ~ 2 q^3/3 for small q
      const Real s = 0.5*(std::asin(q) - mc*q);
      ht = (q > 1.0e-4) ? s*(1.0 + mc)/(M_PI*q*q) : 2.0*q/(3.0*M_PI);
      c1 = 1.0;
      kr = q*(1.0 + mc)/(3.0*M_PI);
      krr = drr;
    }
    cs(m,CLN_D11,k,j,i) = drr;
    cs(m,CLN_D11+1,k,j,i) = 0.5*(1.0 - drr);
    cs(m,CLN_D11+2,k,j,i) = 0.5*(1.0 - drr);
    for (int a = 3; a < 6; ++a) cs(m,CLN_D11+a,k,j,i) = 0.0;
    cs(m,CLN_HP,k,j,i) = hpr;
    cs(m,CLN_HM,k,j,i) = hmr;
    for (int a = 1; a < 3; ++a) {
      cs(m,CLN_HP+a,k,j,i) = ht;
      cs(m,CLN_HM+a,k,j,i) = -ht;
    }
    cs(m,CLN_C1,k,j,i) = c1;
    cs(m,CLN_J,k,j,i) = 1.0;
    const int kb = KpSlot(cub);
    const bool kp = cs.extent_int(1) > kb + 8;   // (k+, not CLN_HO)
    if (kp) {
      for (int a = 0; a < 9; ++a) cs(m,kb+a,k,j,i) = 0.0;
      cs(m,kb,k,j,i) = krr;
      cs(m,kb+3,k,j,i) = kr;
      cs(m,kb+4,k,j,i) = 0.25*(1.0 - drr);
      cs(m,kb+6,k,j,i) = kr;
      cs(m,kb+8,k,j,i) = 0.25*(1.0 - drr);
    }
    if (!cub) return;
    const Real dt = 0.5*(1.0 - drr);
    Real nd[3][3];
    CsFamily(x, m, k, j, i, nd);
    const int ab[6][2] = {{0, 0}, {1, 1}, {2, 2}, {0, 1}, {0, 2}, {1, 2}};
    for (int a = 0; a < 6; ++a) {
      cs(m,CLN_D11+a,k,j,i) = (drr - dt)*nd[0][ab[a][0]]*nd[0][ab[a][1]] +
                              ((a < 3) ? dt : 0.0);
    }
    for (int b = 0; b < 3 && kp; ++b) {
      cs(m,kb+b,k,j,i) = krr*nd[0][b];
      for (int d = 1; d < 3; ++d) {
        cs(m,kb+3*d+b,k,j,i) = kr*nd[0][b] + 0.5*dt*nd[d][b];
      }
    }
  });
  GhostFill(cln_s, 0, cln_s.extent_int(1));
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TraceRays
//! \brief formal solution of the state in iw (chi from opac) and its closure: vet_sc,
//! or vet_gd on curved meshes; the state's own source (no dt-dependent relaxation)

void RadiationVet::TraceRays() {
  // (the closure's time; a step of at least one rotation block takes its start's sets)
  const Real dt = pmy_pack->pmesh->dt, tc = pmy_pack->pmesh->time +
                  ((vgd_rot_dt > 0.0 && dt >= vgd_rot_dt) ? 0.0 : dt);
  // (a Cartesian mesh: the slab, rays/sc_cart_setup.cpp)
  if (!vgd_on && vgd_slab < 0) ScSlabSelect();
  if (!vray_ready) VetRayInit();
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  auto iw_ = iw;
  auto opac_ = opac;
  par_for("cln_gd_chi", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, indcs.ks, indcs.ke,
          indcs.js, indcs.je, indcs.is, indcs.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    iw_(m,VET_IW_KT,k,j,i) = opac_(m,VET_OP_T,k,j,i);
  });
  if (cln_ring) {   // (the sc rays: each set's sweep in RingMoments)
    if (hr_td) HrTdStart();   // (hrflux_rays_td: I^n, kept at the current set's sweep)
    ScSource();
    RingSets(tc, pmy_pack->pmesh->ncycle);
  } else if (csc_hr && !hr_gd) {
    CscStep();   // (hrflux: the time-dependent csc step of the closure rays)
  } else {
    if (hr_td) HrTdStart();   // (hrflux_rays_td: I^n)
    ScBuild();
    if (hr_td) HrTdKeep();
    if (vgd_tdq < 0.0) vgd_tdq = 0.0;
    if (cln_scmem) ScTopCopy();
  }
  if (cln_ring) {
    RingMoments();
    if (vgd_tdq < 0.0) vgd_tdq = 0.0;
    if (hr_gd) HrShapes();   // (hrflux: the faces' shares of the ring's mixture)
  } else if (!vgd_tdnm) {   // (hrflux_rays_td: an sdirk2 accept needs no moments)
    ClosureFromSc();
    // (cubed-sphere sc rays: also the face half ranges from cln_fvi, FaceHalf)
    // (Cartesian slab: the face sums are made in the sweep)
    if (((cln_consist || hr_gdc) && vgd_slab != 1) || cln_cssc) RayFaceSums();
    if (cln_cssc && !cln_rfh) FaceHalf(vgd_dir, 0, true, 0);
    if (cln_cssc) cln_fvi = DvceArray5D<Real>();   // (build scratch)
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdStart
//! \brief hrflux_rays_td, before a build: the ray state I^n (vgd_tds, stored shells only;
//! BDF2 also I^{n-1}, vgd_tdp; HrTdInit), outside the mem_arena (the sweep's vgd_i is
//! scratch over it, HrTdAccept): made once, the first build's static sweep of the start
//! state or a restart's file (HrTdInit); BDF2's weights of an accepted step's sweep

void RadiationVet::HrTdStart() {
  Mesh *pm = pmy_pack->pmesh;
  // (I^n is made at the first sweep, once the ray cut is known: HrTdInit from ScSweepPost)
  if (!vgd_tds.is_allocated()) {
    hr_tdf = !hr_tdi && vgd_tdr.extent_int(0) == 0;
    if (hr_tdb && vgd_tdr.extent_int(1) == HrTdNch()) {   // (a restart: dt_{n-1})
      auto &id = pm->mb_indcs;
      Kokkos::deep_copy(vgd_tdh, Kokkos::subview(vgd_tdr, 0, 2*vgd_n, id.ks, id.js, id.is));
    }
  }
  // (a build that is not an accepted step's, e.g. the first step's closure, once I^n
  // exists: the moments of I^n itself, the sweep's tdq < 0, TraceRays resets it)
  if (!(vgd_tdq > 0.0) && !hr_tdf && !cln_insteady) vgd_tdq = -1.0;
  // (an accepted step's sweep, HrTdAccept: BDF2 once I^{n-1} exists)
  Real om = (hr_tdb && vgd_tdh > 0.0 && vgd_tdq > 0.0 && !vgd_tds1) ? pm->dt/vgd_tdh : 0.0;
  // (BDF2 is zero-stable for dt_n/dt_{n-1} < 1 + sqrt 2: above hr_tdom the rays take a
  // backward-Euler step, counted and named)
  if (om > hr_tdom) {
    vgd_tdnbe += 1.0;
    if (global_variable::my_rank == 0) {
      std::printf("<rad_vet> NOTE hrflux_rays_td_bdf2 cycle %d: dt ratio %.3e > "
                  "hrflux_rays_td_bdf2_ratio %.3e, the rays take backward Euler (%.0f so "
                  "far)\n", pm->ncycle, om, hr_tdom, vgd_tdnbe);
    }
    om = 0.0;
  }
  vgd_tdw[0] = (om > 0.0) ? (1.0 + 2.0*om)/(1.0 + om) : 0.0;
  vgd_tdw[1] = 1.0 + om;
  vgd_tdw[2] = om*om/(1.0 + om);
}

void RadiationVet::HrTdInit() {
  Mesh *pm = pmy_pack->pmesh;
  auto fatal = [](const std::string &w) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "<rad_vet>/hrflux_rays_td: " << w << std::endl;
    std::exit(EXIT_FAILURE);
  };
  const int nmb = pmy_pack->nmb_thispack, n = vgd_n;
  // (a file without I^n, e.g. a trunk or hrflux run's, is refused after cycle 0 unless
  // hrflux_rays_td_init is named: the rays then start from the restart state as a fresh
  // run's; one written before the first build starts as a fresh run)
  const bool rf = vgd_tdr.extent_int(0) == nmb && vgd_tdr.extent_int(1) == HrTdNch();
  if (pm->ncycle > 0 && !rf && !hr_tdin) {
    fatal("the restart file has no I^n (name hrflux_rays_td_init = static | local to "
          "start the rays from the restart state)");
  }
  if (pm->ncycle > 0 && !rf && global_variable::my_rank == 0) {
    std::cout << "<rad_vet> NOTE hrflux_rays_td: the restart file has no I^n, the rays "
              << "start from the restart state (hrflux_rays_td_init = "
              << (hr_tdi ? "local" : "static") << ")" << std::endl;
  }
  if (hr_tds2 && t2_beonly) {   // (SDIRK2 rays follow the moments' stages)
    if (hr_tds2n) fatal("hrflux_rays_td_sdirk2 needs time_scheme = sdirk2");
    hr_tds2 = false;
  }
  if (!vgd_i.d.is_allocated()) fatal("no ray layout (ScInit) before the first build");
  HrTdBase();
  hr_tdf = !rf && !hr_tdi;   // (static: I^0 the first build's sweep, TraceRays)
  auto &id = pm->mb_indcs;
  const int w = vgd_w, b0 = id.is + vgd_tdb0, ks = id.ks, js = id.js;
  auto ts = vgd_tds;
  auto tp = vgd_tdp;
  auto vr = vgd_tdr;
  auto u0_ = u0;
  const bool b = hr_tdb, loc = !rf && hr_tdi;
  if (rf || loc) {   // (a restart's file; init = local: I^0_d = E of the cell, isotropic)
    par_for("vet_hr_tdi", DevExeSpace(), 0, nmb - 1, 0, ts.extent_int(1) - 1, 0,
            id.nx2 - 1, 0, id.nx3 - 1, 0, n - 1,
    KOKKOS_LAMBDA(const int m, const int i, const int j, const int k, const int d) {
      ts(m,i,j,k,d) = loc ? fmax(u0_(m,VET_E,k+ks,j+js,i+b0), 0.0) : vr(m,d,k+ks,j+js,i+b0);
      if (b) tp(m,i,j,k,d) = loc ? ts(m,i,j,k,d) : vr(m,n+d,k+ks,j+js,i+b0);
    });
  }
  // (a restart: the sweep's own lagged reads (slab) and a reflecting top's cln_top
  // (ScTopMirror) as after the build the file holds: the swept shells of I^n, the band
  // exchanged shell by shell, both passes)
  vgd_tdal = loc;   // (isotropic: I^0 of any set, HrTdKeep)
  if (rf) {   // (I^n's set and iw's E^n, the last two channels)
    Kokkos::deep_copy(vgd_tda, Kokkos::subview(vgd_tdr, 0, HrTdNch() - 1, ks, js, id.is));
  }
  if (rf) {
    auto vi = HrTdVi();
    par_for("vet_hr_tdvi", DevExeSpace(), 0, nmb - 1, 0, ts.extent_int(1) - 1, 0,
            id.nx2 - 1, 0, id.nx3 - 1, 0, n - 1,
    KOKKOS_LAMBDA(const int m, const int i, const int j, const int k, const int d) {
      vi(m,d,k+w,j+w,i+b0) = ts(m,i,j,k,d);
    });
    const bool hw = vgd_hinw;
    // (the cubed sphere and a lent band (vet_gd_band_ring): the sweep reads no lagged band)
    for (int i = b0; i <= id.ie && !vgd_csg && vgd_i.offc.extent(0) == 0; ++i) {
      for (int p = 0; p < 2; ++p) {
        vgd_hinw = (p == 0);
        ScHalo(vgd_i, n, i, i, w, true);
      }
    }
    vgd_hinw = hw;
  }
  if (rf && cln_scmem) ScTopCopy();
  if (hr_tdb || hr_tds2) Kokkos::realloc(vgd_tdl, 1);
  vgd_tdr = DvceArray5D<Real>();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdAccept
//! \brief hrflux_rays_td, an accepted step (after the dt_retry check, so a discarded
//! attempt leaves I^n): the extrap1 build of the new state (ClosureAfterSolve) as the
//! rays' backward-Euler (BDF2) step from I^n, q = 1/(c dt); its vgd_i is then I^{n+1}

void RadiationVet::HrTdAccept() {
  if (!hr_td) return;
  Mesh *pm = pmy_pack->pmesh;
  // (hrflux_rays_td_sdirk2: stage 2 from this step's stage-1 vector, else backward Euler)
  // (an sdirk2 step's closure sets are the stage-1 ones, ClosureIterate: the rays only
  // advance; a backward-Euler step's build is the trunk's t^{n+1} set)
  const bool sd = hr_tds2ok && vgd_tdst[0] == pm->time && vgd_tdst[1] == pm->dt;
  const bool s2 = sd && hr_tds2;
  vgd_tdq = 1.0/(c_light*pm->dt*(s2 ? imex_sdirk2::Gamma() : 1.0));
  if (s2) std::swap(vgd_tds, vgd_tdp);
  // (SDIRK2 rays: vgd_tdp, now I^n or an unused stage vector, is dead: HrTdStage1Vec
  // makes it again, so the dump and the builds hold one array)
  if (!hr_tdb) vgd_tdp = DvceArray5D<Real>();
  if (sd) {
    vgd_tdnm = !cln_ring;   // (the next stage closure rewrites cln_s: ClosureExtrap)
    RayBuild();
    vgd_tdnm = false;
    cln_havec = false;
  } else {
    ClosureAfterSolve();
  }
  vgd_tdq = 0.0;
  vgd_tdst[0] = vgd_tdst[1] = -1.0;
  hr_tds2ok = false;
  if ((hr_tdb || hr_tds2) && cln_verbose > 1) {
    Real nl = 0.0;
    Kokkos::deep_copy(nl, Kokkos::subview(vgd_tdl, 0));
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, &nl, 1, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
    if (global_variable::my_rank == 0) {
      std::printf("hrflux_rays_td cycle %d: BDF2 history clipped at %.0f points\n", pm->ncycle, nl);
    }
    Kokkos::deep_copy(vgd_tdl, 0.0);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdKeep
//! \brief hrflux_rays_td, after the sweep of I^n's set (TraceRays; ring: the current set's
//! in RingMoments): a fresh run's static sweep is I^0; HrTdStage1's sweep leaves the
//! stage vector; an accepted step's sweep (q > 0) is I^{n+1}.  A rotated set (vgd_alpha
//! != vgd_tda) was swept steady (ScTd): I^n follows the set as its static sweep
//! (CSCCOV's R1), BDF2 takes BE next

void RadiationVet::HrTdKeep() {
  Mesh *pm = pmy_pack->pmesh;
  if (vgd_tdal) vgd_tda = vgd_alpha;   // (local I^0: isotropic, any set's)
  vgd_tdal = false;
  if (hr_tdf || cln_insteady) {   // (I^0)
    HrTdCopy();
    if (hr_tdb && hr_tdf) Kokkos::deep_copy(vgd_tdp, vgd_tds);
    hr_tdf = false;
    vgd_tda = vgd_alpha;
    return;
  }
  if (vgd_tds1) {HrTdStage1Vec(); return;}
  if (!(vgd_tdq > 0.0)) return;
  const bool nset = vgd_alpha != vgd_tda;
  vgd_tda = vgd_alpha;
  if (hr_tdb) {   // (I^{n-1}: the step before's I^n)
    std::swap(vgd_tds, vgd_tdp);
    vgd_tdh = nset ? 0.0 : pm->dt;
  }
  HrTdCopy();
}

// (hrflux_rays_td_sdirk2: vgd_tdp = I^n + (1 - g)/g (Y1 - I^n), clipped at 0, counted;
// the stamp marks this step's stage 1)
void RadiationVet::HrTdStage1Vec() {
  Mesh *pm = pmy_pack->pmesh;
  vgd_tdst[0] = pm->time;
  vgd_tdst[1] = pm->dt;
  hr_tds2ok = false;
  if (!hr_tds2) return;
  if (!vgd_tdp.is_allocated()) {   // (written whole below)
    vgd_tdp = DvceArray5D<Real>(Kokkos::view_alloc("vet_hr_tds",
                                                   Kokkos::WithoutInitializing),
                                vgd_tds.layout());
  }
  const Real g = imex_sdirk2::Gamma();
  auto &id = pm->mb_indcs;
  auto ts = vgd_tds;
  auto tp = vgd_tdp;
  auto vi = HrTdVi();
  auto x1f_ = vgd_x1f;
  auto tdl_ = vgd_tdl;
  const int tc = vray_icut, n1 = id.nx1, b0 = vgd_tdb0, is = id.is, w = vgd_w;
  const Real f = (1.0 - g)/g;
  // (the clips counted by a reduction, not one atomic address)
  const int nd = vgd_n, nk3 = id.nx3, nj2 = id.nx2, ni1 = ts.extent_int(1);
  Real ncl = 0.0;
  Kokkos::parallel_reduce("vet_hr_tds1", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          static_cast<int64_t>(pmy_pack->nmb_thispack)*ni1*nj2*nk3*nd),
  KOKKOS_LAMBDA(const int64_t t, Real &c) {
    const int d = t % nd, k = (t/nd) % nk3, j = (t/(nd*nk3)) % nj2;
    const int i = (t/(static_cast<int64_t>(nd)*nk3*nj2)) % ni1;
    const int m = t/(static_cast<int64_t>(nd)*nk3*nj2*ni1);
    const Real in = ts(m,i,j,k,d);
    if ((x1f_(m) >> 3)*n1 + b0 + i < tc || !(in >= 0.0)) {
      tp(m,i,j,k,d) = -1.0;
      return;
    }
    Real v = in + f*(vi(m,d,k+w,j+w,is+b0+i) - in);
    if (v < 0.0) {v = 0.0; c += 1.0;}
    tp(m,i,j,k,d) = v;
  }, Kokkos::Sum<Real>(ncl));
  if (ncl > 0.0) {
    par_for("vet_hr_tds1n", DevExeSpace(), 0, 0, KOKKOS_LAMBDA(const int) {tdl_(0) += ncl;});
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdCopy
//! \brief hrflux_rays_td: the build's swept cells into I^n, -1 on its stored shells below
//! the ray cut (mesh shell vray_icut): there the next sweep takes S, not the arena's
//! scratch

void RadiationVet::HrTdCopy() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  auto ts = vgd_tds;
  auto vi = HrTdVi();
  auto x1f_ = vgd_x1f;
  const int tc = vray_icut, n1 = id.nx1, b0 = vgd_tdb0, is = id.is, w = vgd_w;
  par_for("vet_hr_tdcp", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0,
          ts.extent_int(1) - 1, 0, id.nx2 - 1, 0, id.nx3 - 1, 0, vgd_n - 1,
  KOKKOS_LAMBDA(const int m, const int i, const int j, const int k, const int d) {
    ts(m,i,j,k,d) = ((x1f_(m) >> 3)*n1 + b0 + i >= tc) ? vi(m,d,k+w,j+w,is+b0+i) : -1.0;
  });
}

// (hrflux_rays_td: vgd_i's interior; vet_gd_band_ring: through its compact slabs, where
// every sweep leaves it, not the lent wide slots)
RadiationVet::ScIView RadiationVet::HrTdVi() {
  ScIView v = vgd_i;
  if (v.offc.extent(0) == 0) return v;
  if (vgd_tdwi.extent_int(0) != v.c1) vgd_tdwi = DvceArray1D<int>("vet_hr_tdwi", v.c1);
  v.off = v.offc;
  v.wi = vgd_tdwi;
  return v;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdBase
//! \brief hrflux_rays_td, before a sweep (after the ray cut): I^n (and BDF2's I^{n-1})
//! stored from shell vgd_tdb0 = the lowest block cut - 4 (>= 0) up; re-made (the kept
//! shells copied, new ones -1) when the cut moves below it or 8 shells above it

void RadiationVet::HrTdBase() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n1 = id.nx1;
  int lc = n1 - 1;
  for (int m = 0; m < nmb; ++m) {
    lc = std::min(lc, std::max(vray_icut - vgd_x1lv[m]*n1, 0));
  }
  const int bn = std::max(lc - 4, 0), bo = vgd_tdb0;
  if (vgd_tds.is_allocated() && lc >= bo && bn <= bo + 8) return;
  for (DvceArray5D<Real> *a : {&vgd_tds, &vgd_tdp}) {
    // (SDIRK2 rays: the stage vector only while it is live, HrTdStage1Vec)
    if (a == &vgd_tdp && !hr_tdb && !a->is_allocated()) continue;
    DvceArray5D<Real> nw("vet_hr_tds", nmb, n1 - bn, id.nx2, id.nx3, vgd_n);
    auto o = *a;
    const bool keep = a->is_allocated();
    par_for("vet_hr_tdbase", DevExeSpace(), 0, nmb - 1, 0, n1 - bn - 1, 0, id.nx2 - 1, 0,
            id.nx3 - 1, 0, vgd_n - 1,
    KOKKOS_LAMBDA(const int m, const int i, const int j, const int k, const int d) {
      const int io = i + bn - bo;
      nw(m,i,j,k,d) = (keep && io >= 0) ? o(m,io,j,k,d) : -1.0;
    });
    *a = nw;
  }
  vgd_tdb0 = bn;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrTdRst
//! \brief hrflux_rays_td: the restart's channels, cell-sized (-1 off the stored shells):
//! I^n (vgd_tds); BDF2: then I^{n-1} (vgd_tdp) and dt_{n-1} in channel 2 n.  mb >= 0 (a
//! dump's writer, HrTdRstTo): MeshBlock mb's channels c0 .. c0 + nc - 1 alone

void RadiationVet::HrTdRst(const int mb, const int c0, const int nc) {
  if (!vgd_tds.is_allocated()) return;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n = vgd_n;
  const int js = id.js, ks = id.ks, is0 = id.is, b0 = id.is + vgd_tdb0;
  const bool b = hr_tdb;
  const int na = HrTdNch() - 1;   // (the last channels: iw's E^n, vgd_tda I^n's set)
  const int m0 = (mb < 0) ? 0 : mb, q0 = (mb < 0) ? 0 : c0, nq = (mb < 0) ? na + 1 : nc;
  Kokkos::realloc(vgd_tdr, (mb < 0) ? nmb : 1, nq, u0.extent_int(2), u0.extent_int(3),
                  u0.extent_int(4));
  Kokkos::deep_copy(vgd_tdr, -1.0);
  auto vr = vgd_tdr;
  auto ts = vgd_tds;
  auto tp = vgd_tdp;
  const Real dd = vgd_tdh, da = vgd_tda;
  auto iw_ = iw;
  par_for("vet_hr_tdrw", DevExeSpace(), 0, vr.extent_int(0) - 1, 0, u0.extent_int(2) - 1, 0,
          u0.extent_int(3) - 1, 0, u0.extent_int(4) - 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    if (na - 1 >= q0 && na - 1 < q0 + nq) vr(m,na-1-q0,k,j,i) = iw_(m+m0,VET_IW_EN,k,j,i);
    if (na >= q0 && na < q0 + nq) vr(m,na-q0,k,j,i) = da;
  });
  par_for("vet_hr_tdr", DevExeSpace(), 0, vr.extent_int(0) - 1, 0, ts.extent_int(1) - 1, 0,
          id.nx2 - 1, 0, id.nx3 - 1, 0, nq - 1,
  KOKKOS_LAMBDA(const int m, const int i, const int j, const int k, const int q) {
    const int c = q + q0, ms = m + m0;
    if (c < n) vr(m,q,k+ks,j+js,i+b0) = ts(ms,i,j,k,c);
    if (b && c >= n && c < 2*n) vr(m,q,k+ks,j+js,i+b0) = tp(ms,i,j,k,c-n);
    if (b && c == 2*n && i == 0 && j == 0 && k == 0) vr(m,q,ks,js,is0) = dd;
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ClosureFill
//! \brief cells without ray radiation take the mean closure (D, h+-, k+) of their valid
//! neighbours, one layer per pass (clean_fill_passes passes).  face_thin: the
//! first layer's, next to the rays, weighted by their E, so that a neighbour the rays
//! hardly light does not count as much as a beam; the deeper layers hold no radiation

void RadiationVet::ClosureFill() {
  cln_sout = true;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  const int dj = pmy_pack->pmesh->multi_d ? 1 : 0;
  const int dk = pmy_pack->pmesh->three_d ? 1 : 0;
  auto cs = cln_s;
  auto valid = cln_v;
  // (D, h+- and, where held, k+ (cs hrflux: and k-, CLN_KMC = CLN_KP + 9): the slots
  // t < CLN_C1, then kb + t - CLN_C1)
  const int kb = KpSlot(pmy_pack->pmesh->use_cubed_sphere);
  const int nfl = CLN_C1 + std::max(std::min(cln_s.extent_int(1) - kb, 18), 0);
  auto iw_ = iw;
  const bool thf = cln_thinf;
  const Real efl = fmax(e_floor, 1.0e-300);
  // (no cell without rays: the passes would change nothing)
  const int ni = ie - is + 1, nji = (je - js + 1)*ni, nkji = (ke - ks + 1)*nji;
  Real nbad = 0.0;
  Kokkos::parallel_reduce("cln_fill_n", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          (nmb1 + 1)*nkji),
  KOKKOS_LAMBDA(const int idx, Real &a) {
    const int m = idx/nkji, k = (idx - m*nkji)/nji, j = (idx - m*nkji - k*nji)/ni;
    if (!(valid(m,0,ks+k,js+j,is+idx-m*nkji-k*nji-j*ni) > 0.0)) a += 1.0;
  }, Kokkos::Sum<Real>(nbad));
  if (GlobalReduce(nbad, false) == 0.0) return;
  if (thf) {   // the weight, E
    par_for("cln_fill_w", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      valid(m,2,k,j,i) = fmax(iw_(m,VET_IW_EN,k,j,i), efl);
    });
    GhostFill(cln_v, 2, 1);
  }

  constexpr int npass = 8;   // fill layers
  for (int pass = 0; pass < npass; ++pass) {
    // (only what cln_fill reads: D, h+- (and the held k+ or HO), valid(0), at depth 1;
    // callers exchange all of cln_s afterwards; the last pass also valid(1))
    GhostDefer(cln_s, 0, CLN_C1, 1);
    if (nfl > CLN_C1) GhostDefer(cln_s, kb, nfl - CLN_C1, 1);
    GhostFill(cln_v, 0, (pass + 1 < npass) ? 1 : 2, true, 0, 1);
    // valid(1) marks the cells filled in this pass; only cells valid before it are read
    par_for("cln_fill", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      valid(m,1,k,j,i) = valid(m,0,k,j,i);
      if (valid(m,0,k,j,i) > 0.0) return;
      Real sum[CLN_C1 + 18] = {0.0}, nv = 0.0;
      for (int kk = k-dk; kk <= k+dk; ++kk) {
        for (int jj = j-dj; jj <= j+dj; ++jj) {
          for (int ii = i-1; ii <= i+1; ++ii) {
            if (valid(m,0,kk,jj,ii) <= 0.0) continue;
            const Real wt = (thf && pass == 0) ? valid(m,2,kk,jj,ii) : 1.0;
            nv += wt;
            for (int t = 0; t < nfl; ++t) {
              sum[t] += wt*cs(m,(t < CLN_C1) ? t : kb + t - CLN_C1,kk,jj,ii);
            }
          }
        }
      }
      if (nv == 0.0) return;
      valid(m,1,k,j,i) = 1.0;
      for (int t = 0; t < nfl; ++t) {
        cs(m,(t < CLN_C1) ? t : kb + t - CLN_C1,k,j,i) = sum[t]/nv;
      }
    });
    par_for("cln_fill_mark", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      valid(m,0,k,j,i) = valid(m,1,k,j,i);
    });
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::StageClosure
//! \brief the closure a stage solve starts with

void RadiationVet::StageClosure() {
  // from the gas before the stage increments
  if (cln_extrap) {
    ClosureExtrap();
    if (hr_gdx) HrShapes();   // (hrflux: the faces' shares of the extrapolated closure)
  } else {
    BuildClosure();
  }
  if (cln_ring == 2) RingSolveSet();
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::ClosureRedo
//! \brief hrflux: a fresh start's backward-Euler step (cycle 0, no closure history) took
//! the closure of its start state; at c dt/dx >> 1 the field it ends in has other rays
//! (large_step: the thin share's g).  Before the step is accepted, the moments of its end
//! state are compared with those it took; while D, H+- or J differ by more than 1e-3
//! (each over its max), at most 20 times, the step is redone (dt_retry, reason closure,
//! same dt) with them: backward Euler's closure at t^n+1.  The builds lie between solves
//! only (mem_arena).  Not with hrflux_rays_td: its rays from the static I^0 amplify the
//! redone step's round-off asymmetry (wedge_sym fphi 1e-10 -> 1e-7)

bool RadiationVet::ClosureRedo() {
  if (!hr_c0b.is_allocated() || hr_c0n < 0) return false;
  auto a = cln_mc, b = hr_c0b;
  Real d = 0.0;
  for (int n = CLN_D11; n <= CLN_J; ++n) {   // (D, H+-, J: the closure's moments)
    if (n == CLN_J - 1) continue;
    Real r[2] = {0.0, 0.0};
    Kokkos::parallel_reduce("cln_c0d", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            b.extent(0)*b.extent(2)*b.extent(3)*b.extent(4)),
    KOKKOS_LAMBDA(const int q, Real &x, Real &y) {
      const int n4 = b.extent(4), n3 = b.extent(3), n2 = b.extent(2);
      const int i = q%n4, j = (q/n4)%n3, k = (q/(n4*n3))%n2, m = q/(n4*n3*n2);
      x = fmax(x, fabs(a(m,n,k,j,i) - b(m,n,k,j,i)));
      y = fmax(y, fabs(b(m,n,k,j,i)));
    }, Kokkos::Max<Real>(r[0]), Kokkos::Max<Real>(r[1]));
    r[0] = GlobalReduce(r[0], true);
    r[1] = GlobalReduce(r[1], true);
    if (r[1] > 0.0) d = fmax(d, r[0]/r[1]);
  }
  const bool redo = d > 1.0e-3 && hr_c0n < 20;
  if (global_variable::my_rank == 0) {
    std::printf("HRFLUX first-step closure %d: end state's moments change %.3e%s\n", hr_c0n,
                d, redo ? ", redone with them" : ((d > 1.0e-3) ? " (NOT settled after 20 "
                "redos, kept)" : ""));
  }
  if (!redo) {
    hr_c0b = DvceArray5D<Real>();
    hr_c0n = -1;
    return false;
  }
  Kokkos::deep_copy(hr_c0b, cln_mc);
  hr_c0n += 1;
  return true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ClosureRedoSet
//! \brief after the put-back of a closure redo: the step's closure is hr_c0b, as the
//! extrap1 line's moments at t^n (ClosureExtrap at backward Euler takes them as they are)

void RadiationVet::ClosureRedoSet() {
  cln_mn = hr_c0b;   // (cycle 0 has no t^n set; a put-back drops this handle again)
  cln_tn = pmy_pack->pmesh->time;
  cln_have_n = true;
  cln_have_c = false;
}

}  // namespace radvet
