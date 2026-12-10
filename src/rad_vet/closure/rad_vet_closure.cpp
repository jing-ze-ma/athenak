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
#include <cstdlib>
#include <string>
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
// STUDY, never merge: isolation switches. Letters: w the faces' blend weight, g their
// half-range factors, m the branch's flux memory F_v, o opacities, d the diagonal of D
// and k+-, x its off-diagonal, h the cells' h+-, J and ray face fluxes, c C1 (as w reads it).
// HOLD = letters: from HOLDN cycles (default 15) after the start on, what the solve reads
// of them is its mean over those cycles; w, the rays and the stored moments stay live.
// LINE1, LINE2 = letters (d x h c, or none): the stage's line for these alone

namespace {
bool StudyHas(const char *var, const char c) {
  const char *e = std::getenv(var);
  return e != nullptr && std::string(e) != "none" &&
         std::string(e).find(c) != std::string::npos;
}
std::uint64_t StudySlots(const char *var, const int ns) {
  std::uint64_t b = 0;
  for (int n = 0; n < ns; ++n) {
    const char c = (n < CLN_D11 + 3 || n >= CLN_FH) ? 'd' : ((n < CLN_HP) ? 'x' :
                   ((n == CLN_C1) ? 'c' : 'h'));
    if (StudyHas(var, c)) b |= std::uint64_t(1) << n;
  }
  return b;
}
} // namespace

void RadiationVet::HoldOut() {
  auto AL = Kokkos::ALL;
  if (hld_c1in) {
    Kokkos::deep_copy(Kokkos::subview(cln_s, AL, CLN_C1, AL, AL, AL), hld_c1);
    hld_c1in = false;
  }
  if (!hld_in) return;
  hld_in = false;
  for (std::size_t q = 0; q < hld_n.size(); ++q) {
    Kokkos::deep_copy(Kokkos::subview(cln_s, AL, hld_n[q], AL, AL, AL),
                      Kokkos::subview(hld_t, AL, static_cast<int>(q), AL, AL, AL));
  }
}

void RadiationVet::HoldVar(const int id, const DvceArray5D<Real> &a, const int n) {
  auto AL = Kokkos::ALL;
  auto v = Kokkos::subview(a, AL, n, AL, AL, AL);
  if (static_cast<int>(hld_r.size()) <= id) hld_r.resize(id + 1);
  auto &r = hld_r[id];
  if (!r.is_allocated()) {
    r = DvceArray4D<Real>("hld_r", a.extent(0), a.extent(2), a.extent(3), a.extent(4));
  }
  auto rr = r;
  if (hld_done) {
    Kokkos::deep_copy(v, rr);
    return;
  }
  const Real f = 1.0/hld_c;   // (running mean)
  par_for("hld_mean", DevExeSpace(), 0, a.extent_int(0) - 1, 0, a.extent_int(2) - 1, 0,
          a.extent_int(3) - 1, 0, a.extent_int(4) - 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    rr(m,k,j,i) += f*(v(m,k,j,i) - rr(m,k,j,i));
  });
}

void RadiationVet::HoldIn(const bool op) {
  static const bool on = std::getenv("HOLD") != nullptr;
  if (!on || cln_insteady) return;
  static const bool bad = std::string(std::getenv("HOLD")).empty() ||
      std::string(std::getenv("HOLD")).find_first_not_of("wgmodxhc") != std::string::npos;
  if (bad) RadVetFatal("STUDY HOLD: letters of wgmodxhc");
  static const int nc = std::getenv("HOLDN") ? std::atoi(std::getenv("HOLDN")) : 15;
  static const int n0 = pmy_pack->pmesh->ncycle;
  if (op) {   // (the opacities, before the faces take them)
    const bool d = pmy_pack->pmesh->ncycle - n0 >= nc;
    if (global_variable::my_rank == 0 && (hld_c == 0 || d != hld_done)) {
      std::printf("STUDY HOLD = %s: %s\n", std::getenv("HOLD"),
                  d ? "held from this cycle on" : "taking the mean");
    }
    hld_done = d;
    ++hld_c;
    for (int n = 0; n < opac.extent_int(1) && StudyHas("HOLD", 'o'); ++n) {
      HoldVar(n, opac, n);
    }
    if (StudyHas("HOLD", 'c')) {   // (the live value back: HoldOut)
      auto AL = Kokkos::ALL;
      if (d && !hld_c1.is_allocated()) {
        hld_c1 = DvceArray4D<Real>("hld_c1", cln_s.extent(0), cln_s.extent(2),
                                   cln_s.extent(3), cln_s.extent(4));
      }
      if (d) Kokkos::deep_copy(hld_c1, Kokkos::subview(cln_s, AL, CLN_C1, AL, AL, AL));
      HoldVar(opac.extent_int(1), cln_s, CLN_C1);
      hld_c1in = d;
    }
    return;
  }
  int id = opac.extent_int(1) + 1;
  for (int d = 0; d < 3; ++d, id += 4) {
    if ((d > 0 && !pmy_pack->pmesh->multi_d) || (d > 1 && !pmy_pack->pmesh->three_d)) {
      continue;
    }
    auto &fc = (d == 0) ? cln_fc1 : ((d == 1) ? cln_fc2 : cln_fc3);
    if (StudyHas("HOLD", 'w')) HoldVar(id, fc.o, CLF_W - CLF_NS);
    if (StudyHas("HOLD", 'g')) HoldVar(id + 1, fc.o, CLF_HP - CLF_NS);
    if (StudyHas("HOLD", 'g')) HoldVar(id + 2, fc.o, CLF_HM - CLF_NS);
    if (StudyHas("HOLD", 'm')) HoldVar(id + 3, fc.s, CLF_N + 3);
  }
  const int ns = cln_s.extent_int(1);
  static const std::uint64_t sl = StudySlots("HOLD", ns) & ~(std::uint64_t(1) << CLN_C1);
  if (hld_n.empty()) {
    for (int n = 0; n < ns; ++n) if ((sl >> n) & 1) hld_n.push_back(n);
  }
  const int nh = static_cast<int>(hld_n.size());
  if (nh == 0) return;
  if (hld_done && !hld_t.is_allocated()) {
    hld_t = DvceArray5D<Real>("hld_t", cln_s.extent(0), nh, cln_s.extent(2),
                              cln_s.extent(3), cln_s.extent(4));
  }
  auto AL = Kokkos::ALL;
  for (int q = 0; q < nh; ++q) {
    if (hld_done) {
      Kokkos::deep_copy(Kokkos::subview(hld_t, AL, q, AL, AL, AL),
                        Kokkos::subview(cln_s, AL, hld_n[q], AL, AL, AL));
    }
    HoldVar(id + q, cln_s, hld_n[q]);
  }
  hld_in = hld_done;
}

std::uint64_t RadiationVet::HoldBits(const DvceArray5D<Real> &a, const int n) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, js = id.js, ks = id.ks, ni = id.nx1, nj = id.nx2, nk = id.nx3;
  std::uint64_t h = 0;
  Kokkos::parallel_reduce("hld_chk", Kokkos::RangePolicy<DevExeSpace>(0,
                          pmy_pack->nmb_thispack*nk*nj*ni),
  KOKKOS_LAMBDA(const int t, std::uint64_t &b) {
    const std::uint64_t v = Kokkos::bit_cast<std::uint64_t>(
        a(t/(nk*nj*ni),n,ks + (t/(nj*ni))%nk,js + (t/ni)%nj,is + t%ni));
    b += v*(2*static_cast<std::uint64_t>(t) + 1);
  }, h);
  return h*(2*n + 3);
}

// HOLDCHK: rank 0's bits of each group (active cells) as a pass's rows read them, and of
// the live C1: a held group keeps one number, the others are the run's without HOLD
void RadiationVet::HoldCheck(const int pass) {
  static const bool on = std::getenv("HOLDCHK") != nullptr;
  if (!on || cln_insteady || global_variable::my_rank != 0) return;
  auto bits = [&](const DvceArray5D<Real> &a, const int n) {return HoldBits(a, n);};
  std::uint64_t g[8] = {0, 0, 0, 0, 0, 0, 0, 0};
  for (FaceVars *f : {&cln_fc1, &cln_fc2, &cln_fc3}) {
    if (f->s.extent_int(0) == 0) continue;
    g[0] = 3*g[0] + bits(f->o, CLF_W - CLF_NS);
    g[1] = 3*g[1] + bits(f->o, CLF_HP - CLF_NS) + bits(f->o, CLF_HM - CLF_NS);
    g[2] = 3*g[2] + bits(f->s, CLF_N + 3);
  }
  for (int n = 0; n < opac.extent_int(1); ++n) g[3] += bits(opac, n);
  for (int n = 0; n < cln_s.extent_int(1); ++n) {
    g[(n < CLN_D11 + 3 || n >= CLN_FH) ? 4 : ((n < CLN_HP) ? 5 :
      ((n == CLN_C1) ? 7 : 6))] += bits(cln_s, n);
  }
  std::printf("HOLDCHK cycle %d t2s %d pass %d", pmy_pack->pmesh->ncycle,
              static_cast<int>(t2_solve), pass);
  for (int n = 0; n < 8; ++n) {
    std::printf(" %c %016llx", "wgmodxhc"[n], static_cast<unsigned long long>(g[n]));
  }
  std::printf("\n");
}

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
  IterateState();
  // the rays' stage 1 from I^n, q = 1/(c g dt); SDIRK2 rays keep its stage vector
  // (HrTdKeep)
  vgd_tdq = 1.0/(c_light*pmy_pack->pmesh->dt*imex_sdirk2::Gamma());
  vgd_tds1 = true;
  TraceRays();
  vgd_tds1 = false;
  vgd_tdq = 0.0;
  ClosureFill();
  GhostFill(cln_s, 0, cln_s.extent_int(1));
  cln_havec = false;
  cln_cip = true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::IterateState
//! \brief the rays' state in iw: the Newton iterate's E and T, u0's F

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

  HoldOut();   // (STUDY)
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
  HoldOut();   // (STUDY)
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
  // STUDY, never merge: NOLINE1 = 1: stage 1 holds the last stage-1 set
  static const bool nol1 = std::getenv("NOLINE1") != nullptr;
  static bool said = false;
  if (nol1 && !said && global_variable::my_rank == 0) {
    std::printf("STUDY NOLINE1: stage 1 without its line\n");
  }
  if (!said && global_variable::my_rank == 0 && std::getenv("STEADYRAYS")) {
    std::printf("STUDY STEADYRAYS: the rays without their time term\n");
  }
  said = true;
  const bool use1 = !nol1 && t2_solve == VET_T2S_STAGE1 && shifted && pok &&
                    tprev < cln_tn &&
                    ts - cln_tn <= kLineReach*(cln_tn - tprev);
  const bool line = (stage && usec) || use1;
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
  // the mesh's weight: wx 2^-h, h the fewest halvings (kLineHalvings: hold) at which
  // every cell with rays in both sets has a realisable extrapolate
  Real wm = wx;
  if (line) {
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
  // STUDY: LINE1, LINE2 (above)
  static const bool ls[2] = {std::getenv("LINE1") != nullptr,
                             std::getenv("LINE2") != nullptr};
  static const std::uint64_t lm[2] = {StudySlots("LINE1", ns), StudySlots("LINE2", ns)};
  static bool lsaid[2] = {false, false};
  const int l2 = usec;
  const bool lsel = line && ls[l2];
  const std::uint64_t lmk = lm[l2];
  if (lsel && !lsaid[l2] && global_variable::my_rank == 0) {
    std::printf("STUDY LINE%d = %s\n", l2 + 1, std::getenv(l2 ? "LINE2" : "LINE1"));
  }
  lsaid[l2] = lsaid[l2] || lsel;
  static const bool lw = std::getenv("LINEW") != nullptr;
  if (lw && line && global_variable::my_rank == 0) {
    std::printf("STUDY LINEW cycle %d stage %d weight %.4f of %.4f\n",
                pmy_pack->pmesh->ncycle, l2 + 1, wm, wx);
  }
  const int kbs = KpSlot(x.cub);
  int nguard = 0;
  Kokkos::parallel_reduce("cln_extrap",
                          Kokkos::RangePolicy<DevExeSpace>(0, (nmb1 + 1)*nk*nj*ni),
  KOKKOS_LAMBDA(const int t, int &ng) {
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
    if (!ok) {
      if (line && mn(m,CLN_J,kr,jr,ir) > 0.0) ++ng;
      // cubed sphere: face sums, held on both sides, stay extrapolated alike
      for (int n = 0; n < ns; ++n) {
        if (!x.cub || CellMoment(n)) q[n] = mn(m,n,kr,jr,ir);
      }
    }
    StoreMoments(cs, valid, q, m, k, j, i, KpSlot(x.cub), CLN_NQ);
    if (lsel && mb(m,CLN_J,kr,jr,ir) > 0.0) {   // (the other slots as without the line)
      const Real ij = 1.0/mb(m,CLN_J,kr,jr,ir);
      for (int n = 0; n < ns; ++n) {
        if ((lmk >> n) & 1) continue;
        Real v = mb(m,n,kr,jr,ir);
        if (CellMoment(n, kbs) && n != CLN_J) v *= ij;
        if ((n >= CLN_HP && n < CLN_HM) || n == CLN_C1) v = fmax(v, 0.0);
        if (n >= CLN_HM && n < CLN_C1) v = fmin(v, 0.0);
        cs(m,n,k,j,i) = v;
      }
    }
  }, Kokkos::Sum<int>(nguard));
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
  bool scat = vscat;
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
      const Real ekin = 0.5*(SQR(pv[0]) + SQR(pv[1]) + SQR(pv[2]))/d;
      const Real eint_h = fmax(GasEint(x, uh, ekin, m, k, j, i), 0.0);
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
      if (scat) opac_(m,VET_OP_S,k,j,i) = d*os;
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TraceRays
//! \brief formal solution of the state in iw (chi from opac) and its closure; the
//! state's own source (no dt-dependent relaxation)

void RadiationVet::TraceRays() {
  HoldOut();   // (STUDY)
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
//! \fn void RadiationVet::ClosureFill
//! \brief cells without ray radiation take the mean closure (D, h+-, k+) of their valid
//! neighbours, one layer per pass. face_thin: the first layer weights by E, so that a
//! barely lit neighbour does not count as much as a beam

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
  // D, h+- and, where held, k+ (cs: and k-, CLN_KMC = CLN_KP + 9): the slots
  // t < CLN_C1, then kb + t - CLN_C1
  const int kb = KpSlot(pmy_pack->pmesh->use_cubed_sphere);
  const int nfl = CLN_C1 + std::max(std::min(cln_s.extent_int(1) - kb, 18), 0);
  auto iw_ = iw;
  const Real efl = fmax(e_floor, 1.0e-300);
  // no cell without rays: the passes would change nothing
  const int ni = ie - is + 1, nji = (je - js + 1)*ni, nkji = (ke - ks + 1)*nji;
  Real nbad = 0.0;
  Kokkos::parallel_reduce("cln_fill_n", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          (nmb1 + 1)*nkji),
  KOKKOS_LAMBDA(const int idx, Real &a) {
    const int m = idx/nkji, k = (idx - m*nkji)/nji, j = (idx - m*nkji - k*nji)/ni;
    if (!(valid(m,0,ks+k,js+j,is+idx-m*nkji-k*nji-j*ni) > 0.0)) a += 1.0;
  }, Kokkos::Sum<Real>(nbad));
  if (GlobalReduce(nbad, false) == 0.0) return;
  // the first pass's weight: E
  par_for("cln_fill_w", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    valid(m,2,k,j,i) = fmax(iw_(m,VET_IW_EN,k,j,i), efl);
  });
  GhostFill(cln_v, 2, 1);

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
      valid(m,1,k,j,i) = valid(m,0,k,j,i);
      if (valid(m,0,k,j,i) > 0.0) return;
      Real sum[CLN_C1 + 18] = {0.0}, nv = 0.0;
      for (int kk = k-dk; kk <= k+dk; ++kk) {
        for (int jj = j-dj; jj <= j+dj; ++jj) {
          for (int ii = i-1; ii <= i+1; ++ii) {
            if (valid(m,0,kk,jj,ii) <= 0.0) continue;
            const Real wt = (pass == 0) ? valid(m,2,kk,jj,ii) : 1.0;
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
  ClosureExtrap();
  HrShapes();   // the faces' shares of the extrapolated closure
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::ClosureRedo
//! \brief a fresh start's backward-Euler step took the closure of its start state; at
//! c dt/dx >> 1 its end state has other rays (large_step).  The end state's moments are
//! the accepted step's own sweep (HrTdAccept, not repeated); while its D, H+- or J differ
//! from those the step took by > 1e-3 (each over its max), at most 20 times, the step is
//! redone (dt_retry, same dt) with them: backward Euler's closure at t^n+1.  A redo
//! starts the rays from I^0 again (the ray state is not in the dt_retry checkpoint)

bool RadiationVet::ClosureRedo() {
  if (!cln_redo_c.is_allocated() || cln_redo_n < 0) return false;
  HrTdAccept();
  auto a = cln_mc, b = cln_redo_c;
  Real d = 0.0;
  for (int n = CLN_D11; n <= CLN_J; ++n) {   // D, H+-, J: the closure's moments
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
  const bool redo = d > 1.0e-3 && cln_redo_n < 20;
  if (global_variable::my_rank == 0) {
    std::printf("HRFLUX first-step closure %d: end state's moments change %.3e%s\n",
                cln_redo_n, d, redo ? ", redone with them" :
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
