//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_closure.cpp
//! \brief closure of the implicit radiation solve: the ray formal solution gives each
//! cell's Eddington tensor D, half-range factors h+- and non-locality C1; the
//! first-step closure redo (the time-dependent ray state: rad_vet_closure_td.cpp).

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
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "utils/imex_sdirk2.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::BuildClosure
//! \brief builds the closure once per step and dt: a steady sweep of the current state

void RadiationVet::BuildClosure() {
  const Real time = pmy_pack->pmesh->time;
  const Real dt = pmy_pack->pmesh->dt;
  if (cln_havec && time == cln_tc && dt == cln_dtb) return;

  PredictState();
  TraceRays();
  if (cln_opsaved) Kokkos::deep_copy(opac, cln_opb);
  ClosureFill();
  GhostFill(cln_s, 0, cln_s.extent_int(1));

  cln_tc = time;
  cln_dtb = dt;
  cln_havec = true;
  cln_cip = true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ClosureIterate
//! \brief closure from the formal solution of the current Newton iterate's E, T and F
//! (extrap1: pass 1 of the stage-1 solve)

void RadiationVet::ClosureIterate() {
  IterateState(cln_feedback);
  // the rays' stage 1 from I^n, q = 1/(c g dt); SDIRK2 rays keep its stage vector
  // (HrTdKeep). Stage 2: the rays' stage 2 from that vector (in vgd_tds for the sweep,
  // HrTdKeep writes I^{n+1} there), kept in vgd_tdp for HrTdAccept
  // (only with this step's stage-1 vector: else the stage-1 path, I^n untouched)
  // closure_one = late: stage 2's BDF2 sweep from I^n, I^{n-1} (HrTdBdfVec sets q)
  const bool l2 = (t2_solve == VET_T2S_STAGE2) && HrTdLate2();
  const bool s2 = ((t2_solve == VET_T2S_STAGE2) && HrTdStage2Ok()) || l2;
  vgd_tdq = 1.0/(c_light*pmy_pack->pmesh->dt*imex_sdirk2::Gamma());
  if (l2) HrTdBdfVec();
  if (cln_feedback && vray_ready) {VetRayBeta(true); vray_bft = -1.0;}   // (iterate)
  vgd_tds1 = !s2;
  if (s2) {   // (with their sets: the stage vector's is the swept set's)
    std::swap(vgd_tds, vgd_tdp);
    std::swap(vgd_tda, vgd_tdpa);
  }
  TraceRays();
  if (s2) {
    std::swap(vgd_tds, vgd_tdp);
    std::swap(vgd_tda, vgd_tdpa);
    vgd_td2st[0] = pmy_pack->pmesh->time;
    vgd_td2st[1] = pmy_pack->pmesh->dt;
  }
  vgd_tds1 = false;
  vgd_tdq = 0.0;
  // closure_one = late: the t^{n+1} set (stage 2's sweep) is the next line's
  if (s2 && cln_late) {
    RayMoments(cln_mc, false);
    cln_tm = pmy_pack->pmesh->time + pmy_pack->pmesh->dt;
    cln_have_c = true;
    cln_cand_be = cln_rjump;
    cln_rjump = false;
  }
  ClosureFill();
  HrShapes();   // (the filled cells' too, as StageClosure)
  GhostFill(cln_s, 0, cln_s.extent_int(1));
  cln_havec = false;
  cln_cip = true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::IterateState
//! \brief the rays' state in iw: the Newton iterate's E and T, u0's F or (fit, inside the
//! gas-coupled passes) the iterate's, the cell F rows' of E_k: u0 still holds F^n there,
//! which would lag the rays' E0 and the cut's I by O(dt) (as the beta of VetRayBeta)

void RadiationVet::IterateState(const bool fit) {
  cln_iwiter = true;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  auto iw_ = iw;
  auto u0_ = u0;
  auto w = cln_w;
  SolveArgs x = MakeArgs();
  par_for("cln_clositer", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    iw_(m,VET_IW_EN,k,j,i) = ScPos(w(m,CLW_EK,k,j,i));
    iw_(m,VET_IW_TP,k,j,i) = w(m,CLW_T,k,j,i);
    Real f[3];
    for (int c = 0; c < 3; ++c) f[c] = fit ? x.fcell(m,c,k,j,i) : u0_(m,VET_F1+c,k,j,i);
    if (fit) ToHydroFrame(x, m, k, j, i, f);   // (cs: cln_fcell Cartesian)
    for (int c = 0; c < 3; ++c) iw_(m,VET_IW_F1+c,k,j,i) = f[c];
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RayBuild
//! \brief a formal solution of the current state; the I^{n+1} build (q > 0) traces the
//! Newton iterate (IterateState), not u0, whose residual write-back would enter I^n

void RadiationVet::RayBuild() {
  const bool it = vgd_tdq > 0.0;
  if (it) {IterateState();} else {PredictState();}
  TraceRays();
  if (!it && cln_opsaved) Kokkos::deep_copy(opac, cln_opb);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RayMoments
//! \brief ray moments J, K, H+-, <|I - S|> and face fluxes (CLN_*, not normalised) into
//! dst: of a new formal solution, or (solve = false) of the closure in place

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
  if (cln_hbx.is_allocated()) {   // RingHb: the x1 bath sums times J, as the moments
    const int s = HbSlot(dst);
    auto hx = cln_hbx;
    auto hin = vgd_hin;
    par_for("cln_raymom_hb", DevExeSpace(), 0, nmb1, ks, ke, js, je, 0, 7,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int c) {
      hx(s,m,k-ks,j-js,c) = cs(m,CLN_J,k,j,(c < 4) ? is : ie)*hin(m,k,j,c);
    });
    cln_hbw[s] = true;
  }
  cln_havec = false;
}

//----------------------------------------------------------------------------------------
//! \fn int RadiationVet::HbSlot
//! \brief cln_hbx's slot of moment buffer b, by its data (the buffers' handles move
//! between cln_mn, cln_mc, cln_mo, cln_redo_c): a new buffer takes a slot no live buffer
//! holds, empty (cln_hbw) until RayMoments or a restart writes it

int RadiationVet::HbSlot(const DvceArray5D<Real> &b) {
  const Real *live[4] = {cln_mn.data(), cln_mc.data(), cln_mo.data(), cln_redo_c.data()};
  int f = -1;
  for (int n = 0; n < 4; ++n) {
    if (cln_hbk[n] == b.data()) return n;
    bool used = false;
    for (const Real *p : live) used = used || (p != nullptr && p == cln_hbk[n]);
    if (!used && f < 0) f = n;
  }
  cln_hbk[f] = b.data();
  cln_hbw[f] = false;
  return f;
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
    if (cln_late) return;   // (its sets are stage 2's, ClosureIterate)
    RayMoments(cln_mc, false);
    const imex_sdirk2::Tableau tb = imex_sdirk2::Make();
    cln_tm = time + (tb.a21 + tb.g)*dt;
    cln_have_c = true;
    cln_cand_be = cln_rjump;   // a ring reset in this step: no line base
    cln_rjump = false;
    return;
  }
  RayMoments(cln_mc);
  cln_tm = time + dt;
  cln_have_c = true;
  cln_cand_be = (t2_solve != VET_T2S_STAGE2);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ClosureExtrap
//! \brief the stage closure from ray moments of converged solutions, extrapolated
//! linearly in time (exact for S and inflow linear in t).
//! sdirk2: stage 1 the line through the last two steps' stage-1 sets, stage 2 the line
//! through the last and this step's: a time difference of two converged sets of one kind
//! (not a backward-Euler set, not across a ring reset), reaching at most kLineReach set
//! spacings ahead, else the latest set is held. One weight for the whole mesh, the line's
//! halved until every ray-holding cell's extrapolate is realisable, so the closure is
//! everywhere the moments of one ray state (cell D and the rays' face sums agree);
//! cells without rays keep the latest moments (counted); first step, restart and
//! backward Euler use t^n alone (or build it)

void RadiationVet::ClosureExtrap() {
  const Real time = pmy_pack->pmesh->time;
  const Real dt = pmy_pack->pmesh->dt;
  cln_nguard = 0;
  if (t2_solve == VET_T2S_STAGE1) cln_used1 = false;
  // stage 2: the line through two stage-1 sets, the last not from backward Euler, a
  // restart or a ring jump
  const bool usec = t2_solve == VET_T2S_STAGE2 && cln_have_c && !cln_cand_be &&
                    cln_have_n && cln_tn < time && cln_tm > cln_tn;
  if (t2_solve == VET_T2S_STAGE2 && !usec) return;

  // a new step: the last stage-1 set (before t^n+1) becomes t^n's, t^n's moves to
  // cln_mo for stage 1's line, and this step's set is written into the third buffer, so
  // a dt_retry (which puts back the handles, not the contents) finds both sets intact
  const Real tprev = cln_tn;
  const bool pok = cln_have_n && !cln_cand_be;
  bool shifted = false;
  if (cln_have_c && cln_tm <= time) {
    shifted = true;
    DvceArray5D<Real> spare = cln_mo;
    cln_mo = cln_mn;
    cln_mn = cln_mc;
    cln_mc = spare;
    cln_tn = cln_tm;
    cln_have_n = true;
    cln_have_c = false;
  }
  if (!cln_have_n || !(cln_tn <= time)) {
    BuildClosure();
    // a fresh start's backward-Euler step: keep the moments it takes (ClosureRedo); a
    // redo's I^0 is made again by the build above, then the redo's closure is set
    if (pmy_pack->pmesh->ncycle == 0 && !cln_insteady && t2_solve < VET_T2S_STAGE1 &&
        cln_redo_n >= 0) {
      if (cln_redo_n > 0) {
        ClosureRedoSet();
        ClosureExtrap();
        return;
      }
      if (!dtr_on && global_variable::my_rank == 0) {
        std::printf("<rad_vet> NOTE hrflux: no first-step closure redo without "
                    "<time>/dt_retry\n");
      }
      if (!dtr_on) cln_redo_n = -1;
      // (over cln_mo, which holds no set before the second step; ClosureRedoSet)
      if (dtr_on && cln_redo_c.size() != cln_mc.size()) {
        cln_redo_c = (cln_mo.size() == cln_mc.size()) ? cln_mo
                     : DvceArray5D<Real>("vet_hr_c0b", cln_mc.layout());
      }
      if (dtr_on) RayMoments(cln_redo_c, false);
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
  // stage 1: the line through the last two stage-1 sets (no hold of a step-old set)
  const bool use1 = t2_solve == VET_T2S_STAGE1 && shifted && pok && tprev < cln_tn &&
                    ts - cln_tn <= kLineReach*(cln_tn - tprev);
  const bool line = (stage && usec) || use1;
  if (use1) cln_used1 = true;
  auto ma = use1 ? cln_mo : cln_mn;
  auto mb = usec ? cln_mc : cln_mn;
  const Real wx = use1 ? (ts - cln_tn)/(cln_tn - tprev) :
                  (line ? (ts - cln_tm)/(cln_tm - cln_tn) : 0.0);
  auto mn = usec ? cln_mc : cln_mn;   // a guarded cell: the latest moments

  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  const int ni = ie - is + 1, nj = je - js + 1, nk = ke - ks + 1;
  auto cs = cln_s;
  const int ns = cs.extent_int(1);
  const bool hk = ns > CLN_KMC;   // cs: k- held
  auto valid = cln_v;
  SolveArgs x = MakeArgs();
  Real wm = wx;
  // RingHb: the x1 bath sums on the line of the same buffers (a file before version 11
  // holds none: the last build's stay, NOTE)
  const bool hbx = cln_hbx.is_allocated();
  const int sa = hbx ? HbSlot(ma) : 0, sb = hbx ? HbSlot(mb) : 0, sn = hbx ? HbSlot(mn) : 0;
  const bool hbo = hbx && cln_hbw[sb] && cln_hbw[sn] && (!line || cln_hbw[sa]);
  if (hbx && !hbo && global_variable::my_rank == 0) {
    std::cout << "<rad_vet> NOTE: the ring's x1 bath sums of this stage are the last "
              << "build's (a restart file before version 11 holds none)" << std::endl;
  }
  auto hx = cln_hbx;
  auto hin = vgd_hin;
  int nguard = 0, nbad = 0;
  // first the line at wx itself (one pass, the common case); only if a cell fails there
  // the halvings and a second pass
  for (int tr = 0; tr < 2; ++tr) {
    // the mesh's weight: wx 2^-h, h the fewest halvings (kLineHalvings: hold) at which
    // every cell with rays in both sets has a realisable extrapolate
    if (tr == 1) {
      int hmax = 0;
      Kokkos::parallel_reduce("cln_extrap_w",
                              Kokkos::RangePolicy<DevExeSpace>(0, (nmb1 + 1)*nk*nj*ni),
      KOKKOS_LAMBDA(const int t, int &hm) {
        const int i = is + t%ni, j = js + (t/ni)%nj, k = ks + (t/(ni*nj))%nk;
        const int m = t/(ni*nj*nk), kr = k - ks, jr = j - js, ir = i - is;
        if (!(ma(m,CLN_J,kr,jr,ir) > 0.0 && mb(m,CLN_J,kr,jr,ir) > 0.0)) return;
        int h = 0;
        for (Real w = wx; h < kLineHalvings; ++h, w *= 0.5) {
          Real q[CLN_NQ];
          for (int n = 0; n < CLN_NQ; ++n) {
            q[n] = (n >= ns) ? 0.0 :
                   mb(m,n,kr,jr,ir) + w*(mb(m,n,kr,jr,ir) - ma(m,n,kr,jr,ir));
          }
          if (q[CLN_J] > 0.0 && Realizable(x, q, m, k, j, i, hk)) break;
        }
        hm = (h > hm) ? h : hm;
      }, Kokkos::Max<int>(hmax));
      hmax = static_cast<int>(GlobalReduce(static_cast<Real>(hmax), true));
      wm = (hmax >= kLineHalvings) ? 0.0 : std::ldexp(wx, -hmax);
    }
    Kokkos::parallel_reduce("cln_extrap",
                            Kokkos::RangePolicy<DevExeSpace>(0, (nmb1 + 1)*nk*nj*ni),
    KOKKOS_LAMBDA(const int t, int &ng, int &nb) {
      const int i = is + t%ni;
      const int j = js + (t/ni)%nj;
      const int k = ks + (t/(ni*nj))%nk;
      const int m = t/(ni*nj*nk);
      Real q[CLN_NQ];   // cs: also k- (CLN_KMC)
      const int kr = k - ks, jr = j - js, ir = i - is;
      for (int n = 0; n < CLN_NQ; ++n) {
        q[n] = (n >= ns) ? 0.0 :
               mb(m,n,kr,jr,ir) + wm*(mb(m,n,kr,jr,ir) - ma(m,n,kr,jr,ir));
      }
      // the extrapolated moments must be those of a non-negative intensity
      const bool ok = line && ma(m,CLN_J,kr,jr,ir) > 0.0 && q[CLN_J] > 0.0 &&
                      Realizable(x, q, m, k, j, i, hk);
      // (a cell the halvings are for: rays in both sets, not realisable at wm)
      if (line && !ok && ma(m,CLN_J,kr,jr,ir) > 0.0 && mb(m,CLN_J,kr,jr,ir) > 0.0) ++nb;
      Real z = 0.0;   // (moments not finite are not replaced: StoreMoments)
      for (int n = 0; n < CLN_NQ; ++n) z += CellMoment(n, KpSlot(x.cub)) ? q[n] : 0.0;
      const bool rep = !ok && Kokkos::isfinite(z);
      if (rep) {
        if (line && mn(m,CLN_J,kr,jr,ir) > 0.0) ++ng;
        // cubed sphere: face sums, held on both sides, stay extrapolated alike
        for (int n = 0; n < ns; ++n) {
          if (!x.cub || CellMoment(n)) q[n] = mn(m,n,kr,jr,ir);
        }
      }
      for (int t = 0; t < 2 && hbo && q[CLN_J] > 1.0e-300; ++t) {
        if (i != (t ? ie : is)) continue;
        for (int c = 4*t; c < 4*t + 4; ++c) {
          const Real hb = rep ? hx(sn,m,kr,jr,c) : hx(sb,m,kr,jr,c) +
                          (line ? wm*(hx(sb,m,kr,jr,c) - hx(sa,m,kr,jr,c)) : 0.0);
          hin(m,k,j,c) = hb/q[CLN_J];
        }
      }
      StoreMoments(cs, valid, q, m, k, j, i, KpSlot(x.cub), CLN_NQ);
    }, Kokkos::Sum<int>(nguard), Kokkos::Sum<int>(nbad));
    if (!line || !(GlobalReduce(static_cast<Real>(nbad), true) > 0.0)) break;
  }
  cln_nguard = static_cast<int>(GlobalReduce(nguard, false));

  // a restart before its first ray build: iw's E^n is the file's (HrTdRst)
  if (vgd_tdr.extent_int(1) > 2 && !vgd_tds.is_allocated()) {
    auto iw_ = iw;
    auto vr = vgd_tdr;
    const int c = vgd_tdr.extent_int(1) - 2;
    par_for("vet_hr_tdiw", DevExeSpace(), 0, vr.extent_int(0) - 1, 0,
            vr.extent_int(2) - 1, 0, vr.extent_int(3) - 1, 0, vr.extent_int(4) - 1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      iw_(m,VET_IW_EN,k,j,i) = vr(m,c,k,j,i);
    });
  }
  ClosureFill();
  GhostFill(cln_s, 0, cln_s.extent_int(1));
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::PredictState
//! \brief the current state for the formal solution in iw (E, T, F; opac if
//! T-dependent)

void RadiationVet::PredictState() {
  cln_iwiter = false;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int n1 = indcs.nx1 + 2*indcs.ng;
  int n2 = (indcs.nx2 > 1) ? (indcs.nx2 + 2*indcs.ng) : 1;
  int n3 = (indcs.nx3 > 1) ? (indcs.nx3 + 2*indcs.ng) : 1;
  int nmb1 = pmy_pack->nmb_thispack - 1;

  FluidRef fl = FluidRef::Get(pmy_pack);
  const bool fluid = fl.on;

  // opacities at this state; the solve itself uses those of the stage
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
  auto opac_ = opac;
  int otype = opacity_type;
  Real kp = kappa_p, ke_ = kappa_e, kf = kappa_f, ksc = kappa_s;
  Real rref = opac_rho_ref, tref = opac_t_ref, aa = opac_a, bb = opac_b;
  VetOpacTab otab_ = otab;
  SolveArgs x = MakeArgs();

  SolveFor("cln_predict", nmb1, 0, n3-1, 0, n2-1, 0, n1-1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const bool active = (k >= ks && k <= ke && j >= js && j <= je && i >= is && i <= ie);
    Real e = u0_(m,VET_E,k,j,i), d = 1.0, t = 0.0;
    if (fluid) {
      d = uh(m,IDN,k,j,i);
      Real mom[3] = {uh(m,IM1,k,j,i), uh(m,IM2,k,j,i), uh(m,IM3,k,j,i)};
      // cubed sphere: covariant m_a, the metric KE through the frame of y
      Real pv[3];
      GasVector(x, m, k, j, i, mom, pv);
      const Real ekin = 0.5*(SQR(pv[0]) + SQR(pv[1]) + SQR(pv[2]))/fmax(d, eos.dfloor);
      // (the gas at its tfloor where its eint is below that, counted: CLEAN CLAMP eint)
      const Real ef = eos.EnergyFromTemperature(d, eos.tfloor);
      Real eint_h = GasEint(x, uh, ekin, m, k, j, i);
      if (!(eint_h >= ef)) {   // (counted once per cell: the active ones)
        if (active) ClampCount(x.ccnt, VET_CC_EI);
        eint_h = ef;
      }
      t = eos.Temperature(d, eint_h);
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
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TraceRays
//! \brief formal solution of the state in iw (chi from opac) and its closure; the
//! state's own source (no dt-dependent relaxation)

void RadiationVet::TraceRays() {
  vet_ncall += 1.0;   // (the steady start's count of formal solutions)
  // the closure's time; a step of at least one rotation block takes its start's sets
  const Real dt = pmy_pack->pmesh->dt, tc = pmy_pack->pmesh->time +
                  ((vgd_rot_dt > 0.0 && dt >= vgd_rot_dt) ? 0.0 : dt);
  // Cartesian mesh: the slab (rays/sc_cart_setup.cpp)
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
  if (cln_ring) {   // each set's sweep in RingMoments
    HrTdStart();   // I^n, kept at the current set's sweep
    ScSource();
    RingSets(tc, pmy_pack->pmesh->ncycle);
  } else {
    HrTdStart();
    ScBuild();
    HrTdKeep();
    if (vgd_tdq < 0.0) vgd_tdq = 0.0;
    if (cln_scmem) ScTopCopy();
  }
  if (cln_ring) {
    RingMoments();
    if (vgd_tdq < 0.0) vgd_tdq = 0.0;
    HrShapes();   // the faces' shares of the ring's mixture
  } else if (!vgd_tdnm) {   // an sdirk2 accept needs no moments
    ClosureFromSc();
    // cubed-sphere sc rays: also the face half ranges from cln_fvi (FaceHalf);
    // Cartesian slab: the face sums are made in the sweep
    if (vgd_slab != 1 || cln_cssc) RayFaceSums();
    if (cln_cssc) FaceHalf(vgd_dir, 0, true, 0);
    if (cln_cssc) cln_fvi = DvceArray5D<Real>();   // build scratch
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RaysBad
//! \brief a ray build with values that are not finite: the solve that uses it fails
//! (SolveEnd: dt_retry, or the run stops); c: 1 + such a cell of this rank, 0 none

void RadiationVet::RaysBad(const int c, const char *what) {
  cln_raybad = true;
  if (c <= 0) return;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int q = c - 1, nji = id.nx2*id.nx1, nkji = id.nx3*nji;
  std::printf("CLEAN WARNING cycle %d t2s %d: rays: %s not finite, gid %d k %d j %d i "
              "%d\n", pmy_pack->pmesh->ncycle, t2_solve, what,
              pmy_pack->pmb->mb_gid.h_view(q/nkji), id.ks + (q%nkji)/nji,
              id.js + (q%nji)/id.nx1, id.is + q%id.nx1);
}

//----------------------------------------------------------------------------------------
//! \fn Real RadiationVet::CellsWithoutRays
//! \brief the number of cells marked for the fill, over all ranks; NaN if a cell's
//! moments are not finite (StoreMoments): RaysBad

Real RadiationVet::CellsWithoutRays() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, js = id.js, ks = id.ks, ni = id.nx1, nji = id.nx2*ni;
  const int nkji = id.nx3*nji;
  auto valid = cln_v;
  const Kokkos::RangePolicy<> pol(DevExeSpace(), 0, pmy_pack->nmb_thispack*nkji);
  Real n = 0.0;
  Kokkos::parallel_reduce("cln_fill_n", pol, KOKKOS_LAMBDA(const int q, Real &a) {
    a += 1.0 - valid(q/nkji,0,ks+(q%nkji)/nji,js+(q%nji)/ni,is+q%ni);
  }, Kokkos::Sum<Real>(n));
  n = GlobalReduce(n, false);
  if (!std::isnan(n)) return n;
  int c = 0;
  Kokkos::parallel_reduce("cln_fill_bad", pol, KOKKOS_LAMBDA(const int q, int &a) {
    const Real v = valid(q/nkji,0,ks+(q%nkji)/nji,js+(q%nji)/ni,is+q%ni);
    if (v != v && q >= a) a = q + 1;
  }, Kokkos::Max<int>(c));
  RaysBad(c, "ray moments");
  return n;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ClosureFill
//! \brief cells without ray radiation take the mean closure (D, h+-, k+) of their valid
//! neighbours, one layer per pass. face_thin: the first layer weights by E, so that a
//! barely lit neighbour does not count as much as a beam.  Moments not finite (the mark
//! NaN) are not filled: the solve fails (RaysBad).  A partly lit cell (mark 0 < s < 1,
//! closure_ray_min's smooth share, StoreMoments) takes s (its rays' closure) + (1 - s)
//! (the fill's mean); every neighbour counts with its mark s as a weight, so the closure
//! is C1 in each cell's J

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
  // D, h+- and, where held, k+ (cs: and k-, CLN_KMC = CLN_KP + 9; else k-^1 before
  // it): the slots t < CLN_C1, then kb + t - CLN_C1
  const int kb = KmSlot(KpSlot(pmy_pack->pmesh->use_cubed_sphere));
  const int nfl = CLN_C1 + std::max(std::min(cln_s.extent_int(1) - kb, 18), 0);
  auto iw_ = iw;
  const Real efl = fmax(e_floor, 1.0e-300);
  // no cell without rays: the passes would change nothing
  if (!(CellsWithoutRays() > 0.0)) return;
  // the first pass's weight: E
  par_for("cln_fill_w", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    valid(m,2,k,j,i) = fmax(iw_(m,VET_IW_EN,k,j,i), efl);
  });
  GhostFill(cln_v, 2, 1);

  if (cln_fsc.extent_int(1) != nfl || cln_fsc.extent_int(0) != cln_s.extent_int(0)) {
    Kokkos::realloc(cln_fsc, cln_s.extent_int(0), nfl, cln_s.extent_int(2),
                    cln_s.extent_int(3), cln_s.extent_int(4));
  }
  auto fsc = cln_fsc;
  constexpr int npass = 8;   // fill layers
  for (int pass = 0; pass < npass; ++pass) {
    // only what cln_fill reads: D, h+- (and the held k+), valid(0), at depth 1; callers
    // exchange all of cln_s afterwards; the last pass also valid(1)
    GhostDefer(cln_s, 0, CLN_C1, 1);
    if (nfl > CLN_C1) GhostDefer(cln_s, kb, nfl - CLN_C1, 1);
    GhostFill(cln_v, 0, (pass + 1 < npass) ? 1 : 2, true, 0, 1);
    // valid(1) marks the cells filled in this pass; only cells valid before it are read
    par_for("cln_fill", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const Real v0 = valid(m,0,k,j,i);
      valid(m,1,k,j,i) = v0;
      if (!(v0 < 1.0)) return;   // (lit, or NaN)
      Real sum[CLN_C1 + 18] = {0.0}, nv = 0.0;
      for (int kk = k-dk; kk <= k+dk; ++kk) {
        for (int jj = j-dj; jj <= j+dj; ++jj) {
          for (int ii = i-1; ii <= i+1; ++ii) {
            const Real vn = valid(m,0,kk,jj,ii);
            if (!(vn > 0.0) || (kk == k && jj == j && ii == i)) continue;
            const Real wt = ((pass == 0) ? valid(m,2,kk,jj,ii) : 1.0)*fmin(vn, 1.0);
            nv += wt;
            for (int t = 0; t < nfl; ++t) {
              sum[t] += wt*cs(m,(t < CLN_C1) ? t : kb + t - CLN_C1,kk,jj,ii);
            }
          }
        }
      }
      if (nv == 0.0) return;
      valid(m,1,k,j,i) = 1.0;
      // (a partly lit cell is read by its neighbours in this kernel: into fsc first)
      for (int t = 0; t < nfl; ++t) {
        const int n = (t < CLN_C1) ? t : kb + t - CLN_C1;
        const Real f = sum[t]/nv;
        if (v0 > 0.0) fsc(m,t,k,j,i) = v0*cs(m,n,k,j,i) + (1.0 - v0)*f;
        else cs(m,n,k,j,i) = f;
      }
    });
    par_for("cln_fill_mark", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const Real v0 = valid(m,0,k,j,i);
      if (v0 > 0.0 && v0 < 1.0 && valid(m,1,k,j,i) == 1.0) {
        for (int t = 0; t < nfl; ++t) {
          cs(m,(t < CLN_C1) ? t : kb + t - CLN_C1,k,j,i) = fsc(m,t,k,j,i);
        }
      }
      valid(m,0,k,j,i) = valid(m,1,k,j,i);
    });
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::StageClosure
//! \brief the closure a stage solve starts with

void RadiationVet::StageClosure() {
  if (t2_solve == VET_T2S_STAGE1) HrTdLatePrep();   // (closure_one = late, restart)
  // from the gas before the stage increments
  ClosureExtrap();
  HrShapes();   // the faces' shares of the extrapolated closure
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::ClosureRedo
//! \brief a fresh start's backward-Euler step took the closure of its start state; at
//! c dt/dx >> 1 its end state has other rays (large_step).  The end state's moments are
//! the accepted step's own sweep (HrTdAccept, not repeated); while its D, H+- or J differ
//! from those the step took by > 1e-3 (each over its max, at least 1e-8 of its tensor's
//! max: a component zero by symmetry was round-off over round-off), at most 20 times (a
//! cap reached is a CLEAN WARNING), the step is redone (dt_retry, same dt) with them:
//! backward Euler's closure at t^n+1.  A redo starts the rays from I^0 again (the ray
//! state is not in the dt_retry checkpoint)

bool RadiationVet::ClosureRedo() {
  if (!cln_redo_c.is_allocated() || cln_redo_n < 0) return false;
  HrTdAccept();
  auto a = cln_mc, b = cln_redo_c;
  Real d = 0.0, rn[CLN_J + 1][2] = {};
  for (int n = CLN_D11; n <= CLN_J; ++n) {   // D, H+-, J: the closure's moments
    if (n == CLN_C1) continue;
    Real *r = rn[n];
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
  }
  for (int n = CLN_D11; n <= CLN_J; ++n) {
    if (n == CLN_C1) continue;
    const int n0 = (n < CLN_HP) ? CLN_D11 : ((n < CLN_C1) ? CLN_HP : CLN_J);
    const int n1 = (n < CLN_HP) ? CLN_HP : ((n < CLN_C1) ? CLN_C1 : CLN_J + 1);
    Real s = 0.0;
    for (int t = n0; t < n1; ++t) s = fmax(s, rn[t][1]);
    s = fmax(rn[n][1], 1.0e-8*s);
    if (s > 0.0) d = fmax(d, rn[n][0]/s);
  }
  const bool redo = d > 1.0e-3 && cln_redo_n < 20;
  if (global_variable::my_rank == 0) {
    std::printf("%sHRFLUX first-step closure %d: end state's moments change %.3e%s\n",
                (!redo && d > 1.0e-3) ? "CLEAN WARNING " : "", cln_redo_n, d,
                redo ? ", redone with them" :
                ((d > 1.0e-3) ? " (NOT settled after 20 redos, kept)" : ""));
  }
  if (!redo) {
    cln_redo_c = DvceArray5D<Real>();
    cln_redo_n = -2;   // HrTdAccept done
    return false;
  }
  vgd_tds = DvceArray5D<Real>();
  vgd_tdp = DvceArray5D<Real>();
  Kokkos::deep_copy(cln_redo_c, cln_mc);
  if (cln_hbx.is_allocated()) {   // (RingHb: and its x1 bath sums)
    const int a = HbSlot(cln_redo_c), b = HbSlot(cln_mc);
    Kokkos::deep_copy(Kokkos::subview(cln_hbx, a, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL,
                                      Kokkos::ALL),
                      Kokkos::subview(cln_hbx, b, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL,
                                      Kokkos::ALL));
    cln_hbw[a] = cln_hbw[b];
  }
  cln_redo_n += 1;
  return true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ClosureRedoSet
//! \brief a closure redo's step (after its I^0 build): its closure is cln_redo_c, held
//! as the moments at t^n (ClosureExtrap at backward Euler takes them as they are)

void RadiationVet::ClosureRedoSet() {
  // (cln_redo_c over cln_mo: cln_mo takes cln_mn's buffer, the three stay distinct)
  if (cln_redo_c.data() == cln_mo.data()) cln_mo = cln_mn;
  cln_mn = cln_redo_c;   // cycle 0 has no t^n set; a put-back drops this handle again
  cln_tn = pmy_pack->pmesh->time;
  cln_have_n = true;
  cln_have_c = false;
}

}  // namespace radvet
