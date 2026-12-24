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
#include <cstdlib>
#include <cstdint>
#include <cstdio>
#include <utility>

#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "coordinates/coordinates.hpp"
#include "eos/eos.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rad_vet_closure.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_opacity.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_wall_table.hpp"
#include "rad_vet/rad_vet_phase.hpp"
#include "utils/deep_copy_across.hpp"
#include "utils/imex_sdirk2.hpp"
#include "utils/repro_sum.hpp"

using deep_copy_across::DeepCopyAcross;

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::StageClosure
//! \brief the closure a stage solve starts with

void RadiationVet::StageClosure() {
  const radvet::PhaseMark ph_mark("ph:mom_closure");
  if (t2_solve == VET_T2S_STAGE1) HrTdLatePrep();   // (the one build, restart)
  if (t2_solve == VET_T2S_STAGE1) DbgSums("s1");     // (dbg_rst_sums)
  // from the gas before the stage increments
  ClosureExtrap();
  if (t2_solve == VET_T2S_STAGE1) DbgSums("s1x");
  if (t2_solve == VET_T2S_STAGE1) StageScratch(false);
  HrShapes();   // the faces' shares of the extrapolated closure
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ClosureExtrap
//! \brief the stage closure from ray moments of converged solutions, extrapolated
//! linearly in time (exact for S and inflow linear in t).
//! sdirk2: stage 1 the line through the last two steps' stage-1 sets, stage 2 the line
//! through the last and this step's (the one build: stage 1's line to t^{n+1}): a
//! time difference of two converged sets of one kind
//! (not a backward-Euler set, not across a ring reset), reaching at most cln_reach set
//! spacings ahead, else the latest set is held. The line's weight is halved until the
//! ray-holding cells' extrapolates are realisable, the fewest halvings taken over a scope
//! (closure_line_scope: 0 the mesh, 1 each cell, 2 each x1 shell; at no halving the line
//! itself);
//! cells without rays keep the latest moments (counted); first step, restart and
//! backward Euler use t^n alone (or build it)

void RadiationVet::ClosureExtrap() {
  const Real time = pmy_pack->pmesh->time;
  const Real dt = pmy_pack->pmesh->dt;
  cln_nguard = 0;
  if (t2_solve == VET_T2S_STAGE1) {cln_used1 = false; cln_rotx = false;}
  if (t2_solve != VET_T2S_STAGE2) cln_tp = 1.0e300;
  // stage 2: the line through two stage-1 sets, the last not from backward Euler, a
  // restart or a ring jump
  const bool usec = t2_solve == VET_T2S_STAGE2 && cln_have_c && !cln_cand_be &&
                    cln_have_n && cln_tn < time && cln_tm > cln_tn;
  // the one build, stage 2: the line through the t^{n-1}, t^n sets to t^{n+1}, for
  // the solve before the sweep, whose E and F are the rays' source (stage 1's closure
  // would be (1 - g) dt too old: first order in thin moving gas)
  const bool use2 = t2_solve == VET_T2S_STAGE2 && !usec && HrTdLate2() &&
                    cln_to < cln_tn && LineReaches(time + dt, cln_tn, cln_to);
  if (t2_solve == VET_T2S_STAGE2 && !usec && !use2) return;

  // a new step: the last stage-1 set (before t^n+1) becomes t^n's, t^n's moves to
  // cln_mo for stage 1's line, and this step's set is written into the third buffer, so
  // a dt_retry (which puts back the handles, not the contents) finds both sets intact
  const Real tprev = cln_tn;
  const bool pok = cln_have_n && !cln_cand_be;
  bool shifted = false;
  if (cln_have_c && cln_tm <= time) {
    shifted = true;
    HistArr5D spare = cln_mo;
    cln_mo = cln_mn;
    cln_mn = cln_mc;
    cln_mc = spare;
    std::swap(cln_ln, cln_lc);
    cln_tn = cln_tm;
    cln_have_n = true;
    cln_have_c = false;
  }
  if (cln_hsmo && t2_solve == VET_T2S_STAGE1) {   // (StageScratch)
    if (!shifted) RadVetFatal("U* lies in a moment set that this stage reads");
    cln_hsmo = false;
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
                     : HistArr5D("vet_hr_c0b", cln_mc.layout());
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
                    LineReaches(ts, cln_tn, tprev);
  const bool line = (stage && usec) || use1 || use2;
  if (use1) cln_used1 = true;
  if (t2_solve == VET_T2S_STAGE1) {
    cln_tp = (shifted && pok && tprev < cln_tn) ? tprev : 1.0e300;
  }
  if (t2_solve == VET_T2S_STAGE1) cln_to = use1 ? tprev : 1.0e300;
  // a rotating set: an anchor of stage 1's closure in another rotation block (set)
  if (t2_solve == VET_T2S_STAGE1 && ScRotOn()) {
    auto blk = [&](const Real t) {return std::floor(t/vgd_rot_dt);};
    cln_rotx = (blk(cln_tn) != blk(ts)) || (use1 && blk(tprev) != blk(ts));
  }
  auto ma = (use1 || use2) ? cln_mo : cln_mn;
  auto mb = usec ? cln_mc : cln_mn;
  const Real wx = (use1 || use2) ? (ts - cln_tn)/(cln_tn - cln_to) :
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
  const bool hk = pmy_pack->pmesh->use_cubed_sphere && ns > CLN_KMC;   // cs: k- held
  const bool rat = cln_lrat && line;   // (closure_line_ratio)
  // closure_line_limit: the line's step past the last set at the share its trend holds
  const bool lim = cln_llim && line;
  auto lg = cln_lg;
  if (lim && (use1 || usec)) {
    auto ln = usec ? cln_lc : cln_ln;
    par_for("cln_line_share", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      lg(m,0,k,j,i) = ln(m,k-ks,j-js,i-is);
      lg(m,1,k,j,i) = ma(m,CLN_J,k-ks,j-js,i-is);
      lg(m,2,k,j,i) = mb(m,CLN_J,k-ks,j-js,i-is);
    });
    GhostFill(cln_lg, 0, 3);
  }
  auto valid = cln_v;
  SolveArgs x = MakeArgs();
  // the line's realisability halvings h (weight wx 2^-h, kLineHalvings: hold, w = 0),
  // the fewest at which the cells with rays in both sets have a realisable extrapolate,
  // taken over each x1 shell, by the global x1 cell index lx1 nx1 + i (any MeshBlocks
  // along x1, a layered mesh's rows too; SMR/AMR: the mesh, scope 0): the weight smooth
  // laterally, the thick shells at wx (the mesh's scope held thick gas at one bad thin
  // cell; each cell's own made the weight jump between neighbouring thin cells, c444).
  // First the line at wx itself; only if a cell fails there a second pass, over the
  // shells with a halving
  int scope = 2;
  if (scope == 2 && pmy_pack->pmesh->multilevel) scope = 0;
  int nb1 = 1;   // (MeshBlocks, or a layered mesh's rows, along x1)
  for (int g = 0; scope == 2 && g < pmy_pack->pmesh->nmb_total; ++g) {
    nb1 = std::max(nb1, pmy_pack->pmesh->lloc_eachmb[g].lx1 + 1);
  }
  const int nsh = (scope == 2) ? nb1*ni : 1;
  if (line && !cln_scope_said && global_variable::my_rank == 0) {   // (once: which ran)
    std::printf("<rad_vet> closure line halvings: scope %d (%s)\n",
                scope, (scope == 0) ? "mesh" : "x1 shell");
  }
  if (line) cln_scope_said = true;
  DvceArray1D<int> hsh, shx;   // (the shells' halvings; each MeshBlock's lx1 nx1)
  if (scope == 2) {
    shx = DvceArray1D<int>("cln_line_x1", nmb1 + 1);
    auto h = Kokkos::create_mirror_view(shx);
    for (int m = 0; m <= nmb1; ++m) {
      h(m) = pmy_pack->pmesh->lloc_eachmb[pmy_pack->gids + m].lx1*ni;
    }
    Kokkos::deep_copy(shx, h);
  }
  int nguard = 0, nbad = 0, nh = 0;
  bool halved = false;
  // (each cell that fails at wx asks for its halvings in the first pass itself)
  if (line) hsh = DvceArray1D<int>("cln_line_h", nsh);
  for (int tr = 0; tr < 2; ++tr) {
    if (tr == 1) {
      nh = nbad;
#if MPI_PARALLEL_ENABLED
      auto hh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), hsh);
      MPI_Allreduce(MPI_IN_PLACE, hh.data(), nsh, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
      Kokkos::deep_copy(hsh, hh);
#endif
    }
    halved = (tr == 1);
    auto hs = hsh;
    auto sx = shx;
    Kokkos::parallel_reduce("cln_extrap",
                            SolveRpLb2(DevExeSpace(), 0, (nmb1 + 1)*nk*nj*ni),
    KOKKOS_LAMBDA(const int t, int &ng, int &nb) {
      const int i = is + t%ni;
      const int j = js + (t/ni)%nj;
      const int k = ks + (t/(ni*nj))%nk;
      const int m = t/(ni*nj*nk);
      const int kr = k - ks, jr = j - js, ir = i - is;
      const bool both = ma(m,CLN_J,kr,jr,ir) > 0.0 && mb(m,CLN_J,kr,jr,ir) > 0.0;
      Real wm = wx;
      if (tr == 1) {   // (the mesh's or the shell's)
        const int h = hs(nsh > 1 ? sx(m) + ir : 0);
        if (h == 0 && both) return;   // (the first pass's: same weight)
        wm = (h >= kLineHalvings) ? 0.0 : wx;
        for (int c = 0; c < h && c < kLineHalvings; ++c) wm *= 0.5;
      }
      const int kb = KpSlot(x.cub);
      MomentLine q{ma, mb, mn, m, kr, jr, ir, ns, kb, wm};
      if (lim) q.sh = LineShare(lg, x.cub, m, k, j, i);
      if (rat) q.Sizes();
      // the extrapolated moments must be those of a non-negative intensity
      const bool ok = line && ma(m,CLN_J,kr,jr,ir) > 0.0 && q[CLN_J] > 0.0 &&
                      Realizable(x, q, m, k, j, i, hk);
      // (a cell the halvings are for: rays in both sets, not realisable at wm)
      if (line && !ok && both) {
        ++nb;
        if (tr == 0) {
          int h = 1;
          MomentLine y = q;
          for (y.Weight(0.5*wx); h < kLineHalvings; ++h, y.Weight(0.5*y.w)) {
            if (y[CLN_J] > 0.0 && Realizable(x, y, m, k, j, i, hk)) break;
          }
          Kokkos::atomic_max(&hs(nsh > 1 ? sx(m) + ir : 0), h);
        }
      }
      if (!ok) {
        Real z = 0.0;   // (moments not finite are not replaced: StoreMoments)
        for (int n = 0; n < ns; ++n) z += CellMoment(n, kb) ? q[n] : 0.0;
        if (Kokkos::isfinite(z)) {
          if (line && mn(m,CLN_J,kr,jr,ir) > 0.0) ++ng;
          // cubed sphere: face sums, held on both sides, stay extrapolated alike
          q.rep = true;
          q.all = !x.cub;
        }
      }
      StoreMoments(cs, valid, q, m, k, j, i, kb, CLN_NQ);
    }, Kokkos::Sum<int>(nguard), Kokkos::Sum<int>(nbad));
    if (tr == 1 || !line || !(GlobalReduce(static_cast<Real>(nbad), true) > 0.0)) break;
  }
  if (halved && cln_verbose > 0) {   // (verbose: the halvings)
    nh = static_cast<int>(GlobalReduce(static_cast<Real>(nh), false));
    int nsc = 0, hmax = 0;   // (the shells, or 1: the mesh, at a halving)
    auto hh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), hsh);
    for (int s = 0; s < nsh; ++s) {
      nsc += (hh(s) > 0);
      hmax = std::max(hmax, hh(s));
    }
    if (global_variable::my_rank == 0) {
      std::printf("<rad_vet> closure line cycle %d t2s %d scope %d: %d cells asked for "
                  "halvings, at most %d (weight %.3e); %d of %d shells halved\n",
                  pmy_pack->pmesh->ncycle, t2_solve, scope, nh, hmax, wx, nsc, nsh);
    }
  }
  cln_nguard = static_cast<int>(GlobalReduce(nguard, false));

  // a restart before its first ray build: iw's E^n is the file's (HrTdRst)
  if (vgd_tdrh.extent_int(1) > 2 && !vgd_tds.is_allocated()) {
    const int c = vgd_tdrh.extent_int(1) - 2;   // (vgd_tdrh: on the host)
    for (int m = 0; m < vgd_tdrh.extent_int(0); ++m) {
      DeepCopyAcross(Kokkos::subview(iw, m, VET_IW_EN, Kokkos::ALL, Kokkos::ALL,
                                     Kokkos::ALL),
                     Kokkos::subview(vgd_tdrh, m, c, Kokkos::ALL, Kokkos::ALL,
                                     Kokkos::ALL));
    }
  }
  ClosureFill();
  GhostFill(cln_s, 0, cln_s.extent_int(1));
  cln_ysl = -1;   // (a new D)
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ClosureTrend
//! \brief closure_line_limit: with the set at t^{n+1} (cln_mc), each cell's share phi of
//! the line's step past it.  The closure answers the light with a gain of the other sign:
//! the line at full weight turns that into a swing of period 2 already at a gain of 1/3,
//! the held closure at 1.  With d1 the last step's change of the vector (K/J, H+-/J), d0
//! the one before, both per time:  r = (d0.d1)/(d1.d1) in [0, 1], phi = r (2 - r):  0
//! where the change turns back; 1 - (1 - r)^2, so that a smooth trend, 1 - r = O(dt),
//! loses O(dt^2) of the step (phi = r itself lost O(dt): as large as the line's own
//! error).  One share a cell, of the whole vector: single components sit at round-off or
//! turn somewhere all the time, and a cell's moments stay those of one line.  Until three
//! sets of rays are there (a start; a restart file without shares) the whole line, as
//! without the key: a swing needs three sets to show, a held step costs a whole one

void RadiationVet::ClosureTrend() {
  if (!cln_llim) return;
  if (!(cln_have_n && cln_tp < cln_tn && cln_tn < cln_tm)) {
    Kokkos::deep_copy(DevExeSpace(), cln_lc, 1.0f);
    return;
  }
  auto &id = pmy_pack->pmesh->mb_indcs;
  auto ma = cln_mo, mb = cln_mn, mc = cln_mc;
  auto lc = cln_lc;
  const Real s = (cln_tm - cln_tn)/(cln_tn - cln_tp);
  const int n1 = id.nx1, n2 = id.nx2, n3 = id.nx3;
  // (TEST TRK_LT: 1 the low faces' light sums over J in that vector too: with TRK_FF they are
  // the faces' whole flux; 2 every cell held)
  const char *lt_ = std::getenv("TRK_LT");
  const int ltk = (lt_ != nullptr) ? std::atoi(lt_) : 0;
  Real sum = 0.0, nh = 0.0;
  Kokkos::parallel_reduce("cln_trend", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          pmy_pack->nmb_thispack*n3*n2*n1),
  KOKKOS_LAMBDA(const int t, Real &sm, Real &nz) {
    const int i = t%n1, j = (t/n1)%n2, k = (t/(n1*n2))%n3, m = t/(n1*n2*n3);
    const Real ja = ma(m,CLN_J,k,j,i), jb = mb(m,CLN_J,k,j,i), jc = mc(m,CLN_J,k,j,i);
    Real d01 = 0.0, d11 = 0.0;
    if (ja > 0.0 && jb > 0.0 && jc > 0.0) {
      for (int n = CLN_D11; n < CLN_C1; ++n) {
        const Real b = mb(m,n,k,j,i)/jb;
        const Real d1 = mc(m,n,k,j,i)/jc - b, d0 = s*(b - ma(m,n,k,j,i)/ja);
        const Real g = (n >= CLN_D11 + 3 && n < CLN_HP) ? 2.0 : 1.0;   // (D12 = D21 ..)
        d01 += g*d0*d1;
        d11 += g*d1*d1;
      }
      for (int c = 0; ltk == 1 && c < 3; ++c) {
        const int n = (c == 0) ? CLN_FX : ((c == 1) ? CLN_F2 : CLN_F3);
        const Real b = mb(m,n,k,j,i)/jb;
        const Real d1 = mc(m,n,k,j,i)/jc - b, d0 = s*(b - ma(m,n,k,j,i)/ja);
        d01 += d0*d1;
        d11 += d1*d1;
      }
    }
    const Real r = (d11 > 0.0 && d01 > 0.0 && ltk != 2) ? fmin(d01/d11, 1.0) : 0.0;
    lc(m,k,j,i) = static_cast<float>(r*(2.0 - r));
    sm += lc(m,k,j,i);
    nz += (d11 > 0.0 && !(d01 > 0.0)) ? 1.0 : 0.0;
  }, sum, nh);
  if (cln_verbose > 0) {
    const Real sa = GlobalReduce(sum, false), na = GlobalReduce(nh, false);
    if (global_variable::my_rank == 0) {
      std::printf("<rad_vet> closure line cycle %d: mean share %.4f, %.0f cells turned "
                  "back (held)\n", pmy_pack->pmesh->ncycle,
                  sa/(static_cast<Real>(pmy_pack->pmesh->nmb_total)*n1*n2*n3), na);
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::BuildClosure
//! \brief builds the closure once per step and dt: a steady sweep of the current state

void RadiationVet::BuildClosure() {
  const radvet::PhaseMark ph_mark("ph:mom_closure");
  const Real time = pmy_pack->pmesh->time;
  const Real dt = pmy_pack->pmesh->dt;
  if (cln_havec && time == cln_tc && dt == cln_dtb) return;

  PredictState();
  trk_frt[2] = time;
  TraceRays();
  if (cln_opsaved) Kokkos::deep_copy(opac, cln_opb);
  ClosureFill(true);
  GhostFill(cln_s, 0, cln_s.extent_int(1));
  cln_ysl = -1;   // (a new D)

  cln_tc = time;
  cln_dtb = dt;
  cln_havec = true;
  cln_cip = true;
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
      RV_REALLOC(cln_opb, opac.extent_int(0), opac.extent_int(1),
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
//! \fn void RadiationVet::ClosureIterate
//! \brief closure from the formal solution of the current Newton iterate's E, T and F
//! (extrap1: pass 1 of the stage-1 solve)

void RadiationVet::ClosureIterate() {
  const radvet::PhaseMark ph_mark("ph:mom_closure");
  IterateState(cln_feedback);
  // the rays' stage 1 from I^n, q = 1/(c g dt); SDIRK2 rays keep its stage vector
  // (HrTdKeep). Stage 2: the rays' stage 2 from that vector (in vgd_tds for the sweep,
  // HrTdKeep writes I^{n+1} there), kept in vgd_tdp for HrTdAccept
  // (only with this step's stage-1 vector: else the stage-1 path, I^n untouched)
  // the one build: stage 2's BDF2 sweep from I^n, I^{n-1} (HrTdBdfVec sets q)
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
  trk_s2 = s2 && vgd_trk;
  if (trk_sf) {
    const imex_sdirk2::Tableau tb = imex_sdirk2::Make();
    trk_frt[2] = pmy_pack->pmesh->time +
                 ((t2_solve == VET_T2S_STAGE1) ? tb.a21 + tb.g : 1.0)*pmy_pack->pmesh->dt;
  }
  TraceRays();
  trk_s2 = false;
  if (s2) {
    std::swap(vgd_tds, vgd_tdp);
    std::swap(vgd_tda, vgd_tdpa);
    vgd_td2st[0] = pmy_pack->pmesh->time;
    vgd_td2st[1] = pmy_pack->pmesh->dt;
  }
  vgd_tds1 = false;
  vgd_tdq = 0.0;
  // the t^{n+1} set (stage 2's sweep) is the next line's
  if (s2) {
    RayMoments(cln_mc, false);
    cln_tm = pmy_pack->pmesh->time + pmy_pack->pmesh->dt;
    ClosureTrend();
    cln_have_c = true;
    cln_cand_be = false;   // (no ring jump since ROTFIX2)
    TrkDelay();
  }
  ClosureFill(true);
  HrShapes();   // (the filled cells' too, as StageClosure)
  GhostFill(cln_s, 0, cln_s.extent_int(1));
  cln_ysl = -1;   // (a new D)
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
//! \fn void RadiationVet::TraceRays
//! \brief formal solution of the state in iw (chi from opac) and its closure; the
//! state's own source (no dt-dependent relaxation)

void RadiationVet::TraceRays() {
  const radvet::PhaseMark ph_mark("ph:ray");
  vet_ncall += 1.0;   // (the steady start's count of formal solutions)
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
  HrTdStart();
  const bool sfj = trk_sf && std::getenv("TRK_JF") != nullptr;   // (TEST: S_f = J_f)
  const bool frn = sfj && trk_frt[1] < -1.0e299;   // (no light at the faces yet)
  if (sfj) {TrkFaceLine();}
  if (cln_bth && !vgd_tdnm) {RaysNoBath();}
  ScBuild();
  HrTdKeep();
  if (vgd_tdnl) {   // (that was the static sweep, now I^n: the step's own)
    vgd_tdnl = false;
    vgd_tdq = vgd_tdnq;
    vgd_tds1 = vgd_tdn1;
    ScBuild();
    HrTdKeep();
  }
  if (vgd_tdq < 0.0) vgd_tdq = 0.0;
  if (cln_scmem && !vgd_trk) ScTopCopy();   // (ray_trk: TrkMirrors)
  if (!vgd_tdnm) {   // an sdirk2 accept needs no moments
    if (vgd_trk) {TrkClosure();} else {ClosureFromSc();}
    if (sfj) {
      Real d = TrkFaceLight();
      // the first light at the faces: the same state's again until it stands (TEST TRK_RN:
      // that many times)
      const char *rn = std::getenv("TRK_RN");
      const int nr = !frn ? 0 : rn ? std::atoi(rn) : 20;
      for (int n = 0; n < nr && (rn || d > 1.0e-6); ++n) {
        TrkFaceLine();
        ScBuild();
        TrkClosure();
        d = TrkFaceLight();
        if (global_variable::my_rank == 0) {
          std::printf("RAYTRK faces: light again %d, largest change of r %.3e\n", n + 1, d);
        }
      }
    }
    if (cln_bth) {BathRows();}
    // (ray_fvc under the ray cut, line-3y: the faces below the walk are today's, face_in
    // as cln_fin (FvcBelow) and RayFaceSums's sums there, the walk's rows untouched)
    const bool fwc = vgd_fvc && fvc_cut;
    if (cln_fin && (!(cln_rfown && (cln_rfmask & 2)) || fwc)) RayFaceIn();   // (ray_face_own: off)
    // cubed-sphere sc rays: also the face half ranges from cln_fvi (FaceHalf);
    // Cartesian slab: the face sums are made in the sweep; ray_fvc (slab, sp and cs): the
    // walk books every face itself (each cell its low faces, a MeshBlock's high faces in
    // the ghost slots, cs: in CLN_FH, seams once in ScFvcCsSeam): RayFaceSums would
    // overwrite them with upwind sums of the cells' mean intensities (vacuum
    // geo_exact_sp: r^2 F_face +2..7 %, O(dx)); cs also no FaceHalf (as sp: cln_fh is
    // read by no row, only stored; it needs RayFaceSums's ghost layers cln_gdgl)
    if ((vgd_slab != 1 || cln_cssc) && (!vgd_fvc || fwc)) RayFaceSums();
    // (several MeshBlocks along x1 with the walk's base on a block face: the block below
    // walks no cell, its high x1 face is the walk's, booked by the block above in its own
    // low face: to the block below's ghost slot, as every rank decides alike)
    if (fwc && fvc_cutx1) {GhostFill(cln_s, CLN_FX, 4);}
    // (a layered mesh, the walk's base on a 2:1 interface (line-3L): the plain ghost
    // exchange stops there; ScX1Layer's sums rule through LayerBV: a finer block below
    // takes the coarse face (its x1 ghost slot ie + 1 = the coarser block's low-face slot
    // is: FillCC without slopes, the first ghost layer), a coarser block below the area
    // mean of its fine sub-faces (FixFlux; the walk's pass did it already, again after
    // the fill's volume mean)
    if (fwc && fvc_cutx1 && fvc_lay) {
      pmy_pack->pmesh->play->FillCC(cln_s, nullptr, -1, nullptr, CLN_FX, 4, false, -1,
                                    true, -1, 1);
      pmy_pack->pmesh->play->FixFlux(cln_s, CLN_FX, 4);
    }
    if (cln_cssc && !vgd_fvc) FaceHalf(vgd_dir, 0, true, 0);
    if (cln_cssc) cln_fvi = DvceArray5D<Real>();   // build scratch
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RaysNoBath
//! \brief light falls on an x1 end: the steady light of the same state without it, for the
//! outflow per J of the end cells that the cells alone send, h_c = H_c/J_c (cln_bcf).
//! Summed as such, not as a difference: under a strong bath the cells' light is a small
//! rest.  The build leaves nothing else: its closure has an array of its own, old light is
//! neither read nor kept

void RadiationVet::RaysNoBath() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, nmb = pmy_pack->nmb_thispack;
  const Real e0 = iebath_x1min, e1 = iebath_x1max, q = vgd_tdq, rm = cln_raymin;
  const bool s1 = vgd_tds1, tf = vgd_tdf, had = vgd_tds.is_allocated();
  const int nb = ibm_nr;
  auto cs0 = cln_s, tp0 = cln_top;
  MakeArgs();   // (makes the clamp counts)
  auto cc = Kokkos::create_mirror_view_and_copy(HostMemSpace(), cln_ccnt);
  cln_nbon = true;
  cln_nbe[0] = e0;
  cln_nbe[1] = e1;
  iebath_x1min = iebath_x1max = vgd_tdq = 0.0;
  cln_raymin = 0.0;   // (any light of the cells, however small beside the bath's)
  vgd_tds1 = vgd_tdf = false;
  ibm_nr = 0;
  cln_s = DvceArray5D<Real>("cln_nobath", cs0.layout());
  if (tp0.extent_int(0) > 0) {cln_top = DvceArray5D<Real>("cln_topnb", tp0.layout());}
  ScBuild();
  if (vgd_trk) {TrkClosure();} else {ClosureFromSc();}
  if (cln_bcf.extent_int(0) != nmb) {
    RV_REALLOC(cln_bcf, nmb, indcs.nx3 + 2*indcs.ng, indcs.nx2 + 2*indcs.ng, 2);
  }
  auto bc = cln_bcf;
  SolveArgs x = MakeArgs();
  par_for("cln_nobath_h", DevExeSpace(), 0, nmb - 1, indcs.ks, indcs.ke, indcs.js,
          indcs.je, 0, 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int s) {
    const int i = s ? ie : is;
    const bool on = IsBoundaryFace(x, 0, m, k, j, i + s) && IsOpenFace(x, m, s) &&
                    x.cs(m,CLN_J,k,j,i) > 0.0;
    bc(m,k,j,s) = on ? EndOut(x, 0, m, k, j, i + s, s) : 0.0;
  });
  Kokkos::deep_copy(cln_ccnt, cc);
  cln_s = cs0;
  cln_top = tp0;
  cln_raymin = rm;
  iebath_x1min = e0;
  iebath_x1max = e1;
  vgd_tdq = q;
  vgd_tds1 = s1;
  if (had) {vgd_tdf = tf;}   // (else the sweep has just made the old light: its own)
  ibm_nr = nb;
  cln_nbon = false;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::BathRows
//! \brief light falls on an x1 end: the light out of an open x1 face, H, in two parts,
//!   H = H_b + h_c (E - J_b),   h_c = (H - H_b)/(J - J_b),
//! H_b, J_b the incident light that goes straight through (it does not follow the cells'
//! E), J the end cell's.  As one ratio, H/J E, the share of incident light in H and J
//! differs, the ratio carried on in time answers a change of E with the wrong sign, and on
//! steps many times a light-crossing it grows (thin cells, bath >> flux).  Without a bath
//! this is H/J E.  Stored: h_c (RaysNoBath) and (H - h_c J)/J, the closure's moments in time
//! and in the restart files; H the row's own at E = J.  The rays may hold light at the far
//! end before the cells do (static rays: at once): of the part that does not follow E no
//! more leaves than has arrived, the share min(E/J, 1), carried on in time as the moments
//! are and cut to 0 .. 1 (EndGiven)

void RadiationVet::BathRows() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int is = indcs.is, ie = indcs.ie;
  auto bc = cln_bcf;
  auto cs = cln_s;
  auto iw_ = iw;
  SolveArgs x = MakeArgs();
  const int b0 = x.bsl;
  par_for("cln_bathrows", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, indcs.ks, indcs.ke,
          indcs.js, indcs.je,
  KOKKOS_LAMBDA(const int m, const int k, const int j) {
    for (int s = 0; s < 2; ++s) {
      const int i = s ? ie : is;
      const Real h = bc(m,k,j,s);
      const bool on = (h != 0.0 && x.cs(m,CLN_J,k,j,i) > 0.0);   // (else the one ratio)
      cs(m,b0,k,j,i) = on ? h : 0.0;
      cs(m,b0+1,k,j,i) = on ? EndOut(x, 0, m, k, j, i + s, s) - h : 0.0;
      cs(m,b0+2,k,j,i) = on ? fmin(fmax(iw_(m,VET_IW_EN,k,j,i), 0.0)/x.cs(m,CLN_J,k,j,i),
                                   1.0) : 0.0;
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RayBuild
//! \brief a formal solution of the current state; the I^{n+1} build (q > 0) traces the
//! Newton iterate (IterateState), not u0, whose residual write-back would enter I^n

void RadiationVet::RayBuild() {
  const bool it = vgd_tdq > 0.0;
  if (it) {IterateState();} else {PredictState();}
  trk_frt[2] = pmy_pack->pmesh->time + (it ? pmy_pack->pmesh->dt : 0.0);
  TraceRays();
  if (!it && cln_opsaved) Kokkos::deep_copy(opac, cln_opb);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RayMoments
//! \brief ray moments J, K, H+-, <|I - S|> and face fluxes (CLN_*, not normalised) into
//! dst: of a new formal solution, or (solve = false) of the closure in place

void RadiationVet::RayMoments(HistArr5D dst, const bool solve) {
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
//! \fn void RadiationVet::ClosureFill
//! \brief cells without ray radiation take the mean closure (D, h+-, k+) of their valid
//! neighbours, one layer per pass. face_thin: the first layer weights by E, so that a
//! barely lit neighbour does not count as much as a beam.  Moments not finite (the mark
//! NaN) are not filled: the solve fails (RaysBad).  A partly lit cell (mark 0 < s < 1,
//! closure_ray_min's smooth share, StoreMoments) takes s (its rays' closure) + (1 - s)
//! (the fill's mean); every neighbour counts with its mark s as a weight, so the closure
//! is C1 in each cell's J

void RadiationVet::ClosureFill(const bool built) {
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
  const int nfl = CLN_C1 + std::max(std::min(NumClosureSlots(
                                  pmy_pack->pmesh->use_cubed_sphere, true) - kb, 18), 0);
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

  // a per-call View (holding it across calls cost 3.4 GB per GPU for 0.2 %, H200 c467);
  // after a build in cln_w.o's own allocation (dead there; its values are only read in
  // the same pass that wrote them), -1.2 GB at the cart walk's peak (line-3o)
  const size_t nfsc = static_cast<size_t>(cln_s.extent(0))*nfl*cln_s.extent(2)*
                      cln_s.extent(3)*cln_s.extent(4);
  // (in the mem_arena: its build scratch above the intensities, which every build's
  // RayFaceSums rewrites, so nothing there lives across a build; within its size only)
  const bool fwo = built && cln_w.o.data() != nullptr && !MemArenaIn(cln_w.o.data()) &&
                   cln_w.o.span() >= nfsc;
  // (mem_arena: over the intensities themselves, dead once TraceRays is done -- the
  // keep, ClosureFromSc, RayFaceIn / RayFaceSums all read them inside it -- and rewritten
  // by the next build; else the build scratch above them, which every RayFaceSums
  // rewrites)
  // The extrap path too (ClosureExtrap, built false): its caller StageClosure is a build
  // point (ClosureExtrap builds there itself on a first step, restart or backward-Euler
  // step), so nothing bound over the intensities lives across it; only K2, when bound
  // there (marena_k2: stage 2 does not sweep), lives from stage 1's write-back on
  // (line-3o #2: -1.2 GB at the stage-1 peak once I^{n-1} is off the device)
  const bool fin = (built || !marena_k2) && !fwo && marena_on &&
                   marena.data() != nullptr && static_cast<int64_t>(nfsc) <= marena_sw;
  Real *const fpa = fwo ? cln_w.o.data() : (fin ? marena.data() :
      ((built && static_cast<int64_t>(nfsc) <= MemArenaBuildNeed()) ?
       MemArenaBuild(nfsc) : nullptr));
  const DvceArray5D<Real> fsc = (fpa != nullptr) ?
      DvceArray5D<Real>(fpa, cln_s.extent_int(0), nfl, cln_s.extent_int(2),
                        cln_s.extent_int(3), cln_s.extent_int(4)) :
      DvceArray5D<Real>(Kokkos::view_alloc("cln_fsc", Kokkos::WithoutInitializing),
                        cln_s.extent_int(0), nfl, cln_s.extent_int(2),
                        cln_s.extent_int(3), cln_s.extent_int(4));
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
        if (v0 > 0.0) {
          fsc(m,t,k,j,i) = v0*cs(m,n,k,j,i) + (1.0 - v0)*f;
        } else {
          cs(m,n,k,j,i) = f;
        }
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
//! \fn void RadiationVet::ClosureAfterSolve
//! \brief closure_form = extrap1: store the stage-1 closure's moments at
//! t^n + (a21 + g) dt, and a backward-Euler solve's at t^{n+1}

void RadiationVet::ClosureAfterSolve() {
  const radvet::PhaseMark ph_mark("ph:mom_closure");
  const Real time = pmy_pack->pmesh->time;
  const Real dt = pmy_pack->pmesh->dt;
  // (an sdirk2 stage's sets are stage 2's, ClosureIterate)
  if (t2_solve == VET_T2S_STAGE1 || t2_solve == VET_T2S_STAGE2) return;
  RayMoments(cln_mc);
  cln_tm = time + dt;
  cln_have_c = true;
  cln_cand_be = (t2_solve != VET_T2S_STAGE2);
  if (cln_llim) Kokkos::deep_copy(DevExeSpace(), cln_lc, 1.0f);   // (no trend yet)
}

//----------------------------------------------------------------------------------------
//! \fn Real RadiationVet::RedoMix
//! \brief the share th of the last redo's end state in the next redo's closure (the
//! rest is this one's).  With the residuals r (end state's moments - closure) of the
//! two, th makes |(1 - th) r + th r_old| least: th = <r, r - r_old>/|r - r_old|^2
//! (Aitken's factor; two states of Anderson's mixing).  It is positive only where the
//! redo overshot; 0, the end state as it is, where the residual shrinks without turning
//! back, or grows along itself (th >= 1).  The moments count over the scales 1/sc of
//! ClosureRedo's test; exact sums: the same on every layout.  Both states must be of one
//! map: with wb_level the try and redo 1 take the pgen's reference, the later redos a
//! measured one (ClosureRedo), so the mix starts with redos 2 and 3

Real RadiationVet::RedoMix(const Real sc[]) {
  if (cln_redo_n < (fref_lvl ? 3 : 1)) return 0.0;
  auto a = cln_mc, b = cln_redo_c;
  const int n4 = b.extent(4), n3 = b.extent(3), n2 = b.extent(2);
  // (the last residual cln_redo_r on the host: one (m, slot) slab at a time through the
  // device; exact sums, so the slabs' order leaves the value as one pass made it)
  Kokkos::View<HistReal***, Kokkos::LayoutRight, DevMemSpace> o(Kokkos::view_alloc("cln_redo_sr",
                                           Kokkos::WithoutInitializing), n2, n3, n4);
  repro::ReproVal<2> v;
  for (int q = 0; q < 2; ++q) v.s[q].Init();
  v.mx = 0.0;
  for (int m = 0; m < static_cast<int>(b.extent(0)); ++m) {
    for (int n = CLN_D11; n <= CLN_J; ++n) {
      // (the (m, slot) slab is contiguous: a plain host view over it, as the device's)
      Kokkos::deep_copy(o, Kokkos::View<HistReal***, Kokkos::LayoutRight, HostMemSpace,
                                        Kokkos::MemoryUnmanaged>(&cln_redo_r(m,n,0,0,0),
                                                                 n2, n3, n4));
      const Real s = sc[n];
      repro::ReproVal<2> u;
      Kokkos::parallel_reduce("cln_redo_mix", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                              n2*n3*n4),
      KOKKOS_LAMBDA(const int q, repro::ReproVal<2> &t) {
        const int i = q%n4, j = (q/n4)%n3, k = (q/(n4*n3))%n2;
        const Real r = s*(Real(a(m,n,k,j,i)) - Real(b(m,n,k,j,i)));
        const Real dr = r - s*Real(o(k,j,i));
        t.s[0].Add(r*dr);
        t.s[1].Add(dr*dr);
      }, repro::ReproRed<2, Kokkos::HostSpace>(u));
      for (int q = 0; q < 2; ++q) v.s[q].Join(u.s[q]);
    }
  }
  repro::AllMerge(v.s, 2);
  const Real th = v.s[0].Value()/v.s[1].Value();
  return (th > 0.0 && th < 1.0) ? th : 0.0;   // (0 for a NaN: no difference at all)
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::ClosureRedo
//! \brief a fresh start's backward-Euler step took the closure of its start state; at
//! c dt/dx >> 1 its end state has other rays (large_step).  The end state's moments are
//! the accepted step's own sweep (HrTdAccept, not repeated); while its D, H+- or J differ
//! from those the step took by > 1e-3 (each over its max, at least 1e-8 of its tensor's
//! max: a component zero by symmetry was round-off over round-off; a difference the
//! stored rays do not resolve, kRayRound J of each side, counts 0: no redo removes it),
//! at most 20 times (a cap reached is a CLEAN WARNING), the step is redone (dt_retry,
//! same dt) with them: backward Euler's closure at t^n+1.  A redo starts the rays from
//! the same I^0 (the ray state is not in the dt_retry checkpoint: kept on the host
//! here).  Made again from the state it is another one after a steady start, whose passes
//! hold the gas at rest, or a restart at t = 0: the light's flux then jumps at t = 0
//! and E keeps an error of first order in dt.  A redo takes the end state's closure,
//! mixed with the last redo's where the redo map overshoots (RedoMix: else a period-2);
//! closure_redo_relax w < 1: closure + w (end state's - closure) for each of the two.
//! The first redo is always made (closure_redo_min): where the change (~ dt^2) falls
//! below 1e-3 from one step size to the next, the constant of the time error would jump

bool RadiationVet::ClosureRedo() {
  if (!cln_redo_c.is_allocated() || cln_redo_n < 0) {
    g_vgd_wkept = ScWallKept();
    return false;
  }
  if (cln_redo_n == 0) {
    vgd_td0h = Kokkos::create_mirror(HostMemSpace(), vgd_tds);
    Kokkos::deep_copy(vgd_td0h, vgd_tds);
    vgd_td0b = vgd_tdb0;
    vgd_td0m = vgd_tdm;
    vgd_td0mh = vgd_tdmh;
    if (vgd_trk) {TrkRedo(true);}
  }
  HrTdAccept();
  auto start = [&]() {   // I^0 back
    vgd_tdp = RayArr5D();
    vgd_tds = RayArr5D();
    vgd_tds = RayArr5D(Kokkos::view_alloc("vet_hr_tds", Kokkos::WithoutInitializing),
                       vgd_td0h.layout());
    Kokkos::deep_copy(vgd_tds, vgd_td0h);
    vgd_tdb0 = vgd_td0b;   // (with its layout: the cut may have moved in between)
    vgd_tdm = vgd_td0m;
    vgd_tdmh = vgd_td0mh;
    if (pin_rcut_ != nullptr) pin_rcut_->SetInteger("rad_vet", "ray_td_base", vgd_tdb0);
    if (vgd_trk) {TrkRedo(false);}
  };
  if (vgd_trk && TrkLower() && cln_redo_n == 0) {   // (the first try once more, as the first)
    start();
    return true;
  }
  auto a = cln_mc, b = cln_redo_c;
  Real d = 0.0, rn[CLN_J + 1][2] = {}, sc[CLN_J + 1] = {};
  for (int n = CLN_D11; n <= CLN_J; ++n) {   // D, H+-, J: the closure's moments
    if (n == CLN_C1) continue;
    Real *r = rn[n];
    Kokkos::parallel_reduce("cln_c0d", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            b.extent(0)*b.extent(2)*b.extent(3)*b.extent(4)),
    KOKKOS_LAMBDA(const int q, Real &x, Real &y) {
      const int n4 = b.extent(4), n3 = b.extent(3), n2 = b.extent(2);
      const int i = q%n4, j = (q/n4)%n3, k = (q/(n4*n3))%n2, m = q/(n4*n3*n2);
      x = fmax(x, fabs(Real(a(m,n,k,j,i)) - Real(b(m,n,k,j,i))) -
                  kRayRound*(Real(a(m,CLN_J,k,j,i)) + Real(b(m,CLN_J,k,j,i))));
      y = fmax(y, fabs(Real(b(m,n,k,j,i))));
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
    sc[n] = (s > 0.0) ? 1.0/s : 0.0;
  }
  if (cln_fin || cln_book) {
    // face_in's (ray_book's) slots (the S/E of a cell dark at the start is the end state's): each over
    // the cell's own half ranges and itself, not over the mesh, where they are round-off
    // beside round-off in a laterally uniform star
    const int f0 = FiSlot(pmy_pack->pmesh->use_cubed_sphere);
    const int n4 = b.extent(4), n3 = b.extent(3), n2 = b.extent(2);
    auto rel = KOKKOS_LAMBDA(const int q) {
      const int i = q%n4, j = (q/n4)%n3, k = (q/(n4*n3))%n2, m = q/(n4*n3*n2);
      Real h = 0.0, r = 0.0;
      for (int n = CLN_HP; n < CLN_C1; ++n) h = fmax(h, fabs(Real(b(m,n,k,j,i))));
      for (int n = f0; n < f0 + CLN_NFI; ++n) {
        h = fmax(h, fabs(Real(b(m,n,k,j,i))));
        r = fmax(r, fabs(Real(a(m,n,k,j,i)) - Real(b(m,n,k,j,i))));
      }
      return (h > 0.0) ? r/h : 0.0;
    };
    Kokkos::MaxLoc<Real, int>::value_type w;
    Kokkos::parallel_reduce("cln_c0f", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            b.extent(0)*n2*n3*n4),
    KOKKOS_LAMBDA(const int q, Kokkos::MaxLoc<Real, int>::value_type &x) {
      const Real v = rel(q);
      if (v > x.val) {
        x.val = v;
        x.loc = q;
      }
    }, Kokkos::MaxLoc<Real, int>(w));
    const Real fm = GlobalReduce(w.val, true);
    if (cln_verbose > 0 && fm == w.val && w.val > 0.0) {
      const int q = w.loc, i = q%n4, j = (q/n4)%n3, k = (q/(n4*n3))%n2;
      const int m = q/(n4*n3*n2);
      // (the cell's slots are strided, which CUDA can't copy to the host: gathered first)
      DvceArray2D<Real> c("cln_c0fl", 2, b.extent_int(1));
      par_for("cln_c0fl", DevExeSpace(), 0, b.extent_int(1) - 1,
      KOKKOS_LAMBDA(const int n) {
        c(0,n) = a(m,n,k,j,i);
        c(1,n) = b(m,n,k,j,i);
      });
      auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), c);
      std::printf("<rad_vet> face_in redo %d: change %.3e of the cell's own, gid %d "
                  "(%d,%d,%d), J %.3e -> %.3e, slots", cln_redo_n, w.val,
                  pmy_pack->gids + m, k, j, i, h(1,CLN_J), h(0,CLN_J));
      for (int n = f0; n < f0 + CLN_NFI; ++n) {
        std::printf(" %.2e>%.2e", h(1,n), h(0,n));
      }
      std::printf("\n");
    }
    d = fmax(d, fm);
  }
  // (wb_level: two redos, the last one with the reference the one before it measured)
  const bool lvl = fref_lvl && cln_redo_m > 0;
  const bool redo = (d > 1.0e-3 && cln_redo_n < 20) ||
                    ((d > 0.0 || lvl) && cln_redo_n < (lvl ? std::max(cln_redo_m, 2) :
                                                              cln_redo_m));
  const Real th = redo ? RedoMix(sc) : 0.0;
  if (global_variable::my_rank == 0) {
    std::printf("%sHRFLUX first-step closure %d: end state's moments change %.3e%s",
                (!redo && d > 1.0e-3) ? "CLEAN WARNING " : "", cln_redo_n, d,
                redo ? ", redone with them" :
                ((d > 1.0e-3) ? " (NOT settled after 20 redos, kept)" : ""));
    if (th > 0.0) std::printf(", %.3f of the last ones", th);
    std::printf("\n");
  }
  if (!redo) {
    cln_redo_c = HistArr5D();
    cln_redo_o = cln_redo_r = decltype(cln_redo_r)();
    cln_redo_n = -2;   // HrTdAccept done
    g_vgd_wkept = ScWallKept();
    vgd_td0h = RayArr5D::HostMirror();
    vgd_td0m = DvceArray1D<int>();
    return false;
  }
  start();
  if (cln_redo_r.size() != b.size()) {
    cln_redo_o = decltype(cln_redo_o)(Kokkos::view_alloc("vet_hr_redo_o",
                                      Kokkos::WithoutInitializing), b.layout());
    cln_redo_r = decltype(cln_redo_r)(Kokkos::view_alloc("vet_hr_redo_r",
                                      Kokkos::WithoutInitializing), b.layout());
  }
  // force_reference = wb_level: a redo takes the reference the redo before it measured,
  // as every later step takes a measured one (the pgen's a_ref0 for one step of dt left
  // dt times the two references' difference in the well-balanced pressure: first order in
  // time).  Never the first try's: where gas was set moving at the start its force is off
  // by an amount that does not shrink with dt (t9 plume: 25 of 120 cm/s^2).
  // The table is not in the checkpoint: FrefLevel(false) applies it to the redone step
  if (fref_lvl && fref_lvl_meas && cln_redo_n > 0) {
    if (fref_lvl_phi) {
      FrefLevelPhi(1, fref_te);
    } else {
      FrefMeasure(fref_te);
    }
    fref_ts.assign(fref_te.size(), 0.0);
    fref_try = true;   // (at the redo's own end time: no rate from the two)
  }
  // (the last redo's closure and residual on the host, one (m, slot) slab at a time
  // through the device: the same arithmetic per value; read only where th > 0)
  const Real w = cln_redo_w;
  const int e2 = b.extent_int(2), e3 = b.extent_int(3), e4 = b.extent_int(4);
  Kokkos::View<HistReal***, Kokkos::LayoutRight, DevMemSpace> so(Kokkos::view_alloc("cln_redo_so",
                                            Kokkos::WithoutInitializing), e2, e3, e4);
  Kokkos::View<HistReal***, Kokkos::LayoutRight, DevMemSpace> sr(Kokkos::view_alloc("cln_redo_sr",
                                            Kokkos::WithoutInitializing), e2, e3, e4);
  for (int m = 0; m < b.extent_int(0); ++m) {
    for (int n = 0; n < b.extent_int(1); ++n) {
      // (the (m, slot) slab is contiguous: plain host views over it, as the device's)
      using HSlab = Kokkos::View<HistReal***, Kokkos::LayoutRight, HostMemSpace,
                                 Kokkos::MemoryUnmanaged>;
      HSlab ho(&cln_redo_o(m,n,0,0,0), e2, e3, e4), hr(&cln_redo_r(m,n,0,0,0), e2, e3, e4);
      if (th > 0.0) {
        Kokkos::deep_copy(so, ho);
        Kokkos::deep_copy(sr, hr);
      }
      par_for("cln_redo_next", DevExeSpace(), 0, e2 - 1, 0, e3 - 1, 0, e4 - 1,
      KOKKOS_LAMBDA(const int k, const int j, const int i) {
        const Real g = a(m,n,k,j,i), c = b(m,n,k,j,i), r = g - c;
        Real x = (w < 1.0) ? c + w*r : g;
        if (th > 0.0) x += th*(Real(so(k,j,i)) + w*Real(sr(k,j,i)) - x);
        so(k,j,i) = c;
        sr(k,j,i) = r;
        b(m,n,k,j,i) = x;
      });
      Kokkos::deep_copy(ho, so);
      Kokkos::deep_copy(hr, sr);
    }
  }
  Kokkos::fence();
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
