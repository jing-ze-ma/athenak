//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file lc_pass.cpp
//! \brief one build of the rays by the lines: the source, the walk batch by batch, the
//! sums over the ranks (LcPass)
//!
//!  called from: rad_vet_closure_redo.cpp, rays/lc_ends.cpp, rays/lc_tables.cpp
//!  (LcLeaves), rays/lc_stretch.cpp (LcWalkOn) and others
//!  calls into: rays/lc_stretch.cpp, rays/lc_lag.cpp, rays/lc_ends.cpp,
//!  rays/lc_memory.cpp and others

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <functional>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "coordinates/coordinates.hpp"
#include "driver/dt_retry.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/closure/rays/lc_data.hpp"
#include "rad_vet/closure/rays/lc_ranks.hpp"
#include "utils/scratch_view.hpp"

typedef array_sum::array_type<Real, 8> LcSum8;   // (8 sums of one loop: LcLagTell)

namespace Kokkos {
template<>
struct reduction_identity<LcSum8> {
  KOKKOS_FORCEINLINE_FUNCTION static LcSum8 sum() {return LcSum8();}
};
}  // namespace Kokkos

namespace radvet {

// a build's phases as Kokkos regions, one after the other (nothing without a tool)
void LcPhase(const char *s) {
  static bool open = false;
  if (open) {Kokkos::Profiling::popRegion();}
  open = (s != nullptr);
  if (open) {Kokkos::Profiling::pushRegion(s);}
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcHin
//! \brief the baths' inflow per unit intensity (FaceSource, FaceBracket): the lines' own,
//! so a cell's outflow there is its exits' light, never of the wrong sign.  Before a
//! fresh start's cut or edge is known, and at an inner face below the lines, the
//! isotropic light's

void RadiationVet::LcHin() {
  const bool wait = (lcs == nullptr && ((cln_rcut_on && cln_rcut < 0) ||
                                        LcNoRim()));
  if (lcs == nullptr && !wait) {LcSetup();}
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int js = id.js, ks = id.ks;
  auto hin = vgd_hin;
  if (wait) {
    par_for("lc_hin0", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0, id.nx3 - 1, 0,
            id.nx2 - 1, 0, 7,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int s) {
      hin(m,ks+k,js+j,s) = (s % 4 == 0) ? 0.25 : 0.0;
    });
    return;
  }
  LcData &D = *lcs;
  const int n1 = D.n1, n3 = D.n3, i0 = D.i0;
  const LcCells ce = D.ce;
  auto org = D.org;
  auto bis = D.biso;
  auto ar = D.ar;
  const Real w4 = D.w/(4.0*M_PI);
  const bool kn = (D.mn != nullptr);   // (each end's mean, as the outflow: LcShellTell)
  const Real a0 = D.hin[0], a1 = D.hin[1];
  par_for("lc_hin", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0, id.nx3 - 1, 0,
          id.nx2 - 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j) {
    const int gj = org(m,1) + j, gk = org(m,2) + k;
    for (int s = 0; s < 8; ++s) {hin(m,ks+k,js+j,s) = 0.0;}
    // (read at the mesh's ends only: by MeshBlocks of the end shells' layers)
    const LcShell a = ce.sh(0), b = ce.sh(n1 - 1);
    hin(m,ks+k,js+j,0) = (i0 > 0 || a.n2 != org(m,3)) ? 0.25 :
        kn ? w4*a0 : w4*bis(1,ce.Num(0, gj, gk)/n3)/ar(ce.sl(ce.Num(0, gj, gk)/n3).r).r0;
    hin(m,ks+k,js+j,4) = (b.n2 != org(m,3)) ? 0.25 :
        kn ? w4*a1 : w4*bis(1,b.hr + ce.Num(n1 - 1, gj, gk)/n3 - b.c0)/
                     ar(ce.sl(ce.Num(n1 - 1, gj, gk)/n3).r).r1;
  });
}

// the mesh's own walk and tallies (lc_walk.hpp)
void RadiationVet::LcWalkOn(LcData &D, const bool dop, const bool td, const int ib,
                            const bool first) {
  if (D.win && D.wall) {LcWindow(D, dop, ib);}
  LcWithKind(D.ce.g, [&](auto g) {
    LcWalkAs<decltype(g)::value>(D, dop, td, ib, first);
  });
}

void RadiationVet::LcBookOn(LcData &D, const int ib, const Real top, const int lv,
                            const bool sides) {
  LcWithKind(D.ce.g, [&](auto g) {LcBook<decltype(g)::value>(D, ib, top, lv, sides);});
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcLeaves
//! \brief the own batches, walked and booked, the leaves added as a tree: this rank's
//! sums in us, bus at D.at (one, at 0, where the ranks are a power of two)

void RadiationVet::LcLeaves(LcData &D, const Real top,
                            const std::function<void(int)> &walk, const bool sides) {
  std::vector<int> up;   // the open sums' heights
  D.wi[0] = D.wi[1] = -1;   // (D.q held other light since)
  LcRanges(D);
  auto phase = [&](const char *x) {LcPhase(D.kd == 0 ? "ph:lc_shell" : x);};
  auto add = [&](const int a, const int b) {   // (tally b into a)
    auto x = D.us[a], y = D.us[b];
    auto v = D.bus[a], w = D.bus[b];
    Kokkos::parallel_for("lc_leaf", Kokkos::RangePolicy<DevExeSpace,
                         Kokkos::IndexType<int64_t>>(0, x.size()),
    KOKKOS_LAMBDA(const int64_t t) {x(t) += y(t);});
    Kokkos::parallel_for("lc_leafb", Kokkos::RangePolicy<DevExeSpace>(0, v.extent(1)),
    KOKKOS_LAMBDA(const int t) {for (int r = 0; r < 5; ++r) {v(r,t) += w(r,t);}});
  };
  const int nlf = D.lf.size() - 1, l0 = D.lo[D.me];
  // (the leaves done; of two at once the second's tally lies behind the first's)
  int nd = 0;
  std::vector<char> on(nlf, 0);
  for (int b = 0; b < D.nb; ++b) {
    const int f = D.rg[b].f, lv = static_cast<int>(up.size()) + f - nd;
    if (!on[f]) {Kokkos::deep_copy(D.bus[lv], 0.0);}
    on[f] = 1;
    phase("ph:lc_walk");
    walk(b);
    phase("ph:lc_book");
    LcBookOn(D, b, top, lv, sides);
    if (!D.rg[b].last) {continue;}
    phase("ph:lc_tree");
    ++nd;
    int h = 0;   // (only the right half of a branch is added, to the left one)
    for (int g = l0 + f; (g & 1) && !up.empty() && up.back() == h; ++h, g >>= 1) {
      up.pop_back();
      add(up.size(), up.size() + 1);
    }
    up.push_back(h);
  }
}

namespace {

//----------------------------------------------------------------------------------------
//! \fn void LcLagTell
//! \brief to the log: at how many of the held numbers the lag is not 0, and its size over
//! the cell's source

void LcLagTell(const LcData &D, const int cyc) {
  const LcCells ce = D.ce;
  const int n3 = D.n3, cc = D.hs[std::min(D.ic, D.n1)].c0;
  const int64_t nh = D.nh;
  auto e = D.lac;
  auto cs = D.cs;
  auto sg = D.sg;
  auto pq = D.pt.q;
  const int64_t rw = D.pt.Row();
  const int nr = e.size()/(rw*nh);
  // (a sum on each thread: atomics on 8 numbers would serialise the kernel)
  LcSum8 y;
  Kokkos::parallel_reduce(
      "lc_tell",
      Kokkos::RangePolicy<DevExeSpace, Kokkos::IndexType<int64_t>>(
          0, 2*static_cast<int64_t>(D.pt.n)*n3),
      KOKKOS_LAMBDA(const int64_t t, LcSum8 &w) {
        const int64_t r = t/n3;
        const int a = t % n3;
        const LcSpan u = pq(r/2);
        const LcSeg g = sg(u.s);
        int b = 0;   // (0: its first crossing is below the ray cut)
        if (u.p >= nr) {return;}
        if (g.c >= cc) {
          const int k = ce.Lane(a, g.dk);
          const Real x = fabs(e((rw*u.p + 2*(r % 2))*nh + a))/
                         cs(static_cast<int64_t>(g.c)*n3 + k).s;
          // (the light itself: its lag is the larger one of the two)
          b = LcIsLight(e((rw*u.p + 2*(r % 2) + 1)*nh + a)) ? 7
              : !(x > 0.0)                                         ? 1
              : (x < 1.0e-6)                                       ? 2
              : (x < 1.0e-4)                                       ? 3
              : (x < 1.0e-3)                                       ? 4
              : (x < 1.0e-2)                                       ? 5
              : (x < 0.1)                                          ? 6
                                                                   : 7;
        }
        w.the_array[b] += 1.0;
      },
      Kokkos::Sum<LcSum8>(y));
  Real big = 4.0e-9*D.lac.size();
#if MPI_PARALLEL_ENABLED
  if (D.nr > 1) {
    MPI_Allreduce(MPI_IN_PLACE, y.the_array, 8, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &big, 1, MPI_ATHENA_REAL, MPI_MAX, MPI_COMM_WORLD);
  }
#endif
  Real n = 0.0;
  for (int b = 1; b < 8; ++b) {n += y.the_array[b];}
  const Real f = 100.0/std::max(n, 1.0);
  if (D.me != 0) {return;}
  std::printf(
      "RAYLAG cycle %d: %.3e held above the cut, %.3e below, %.3f GB a state on the "
      "fullest GPU; |lag|/S in %%: 0 %.3g, < 1e-6 %.3g, < 1e-4 %.3g, < 1e-3 %.3g, < "
      "1e-2 %.3g, < .1 %.3g, more %.3g\n",
      cyc, n, y.the_array[0], big, f*y.the_array[1], f*y.the_array[2],
      f*y.the_array[3], f*y.the_array[4], f*y.the_array[5], f*y.the_array[6],
      f*y.the_array[7]);
}

}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcPass
//! \brief one ray build: the tallies, then the face sums in cln_s (each cell its low
//! faces, a MeshBlock's high faces in its ghost slots) and X in fvc_dsb

void RadiationVet::LcPass(const HostArray5D<Real> &old) {
  if (lcs == nullptr) {LcFatal("no lines");}
  lc_inb = true;
  LcPhase("ph:lc_setup");
  if (vgd_slab != 1) {LcRimMove();}
  // (the cut near the lines' base, or far above it; the first step the lowest one its
  // tries needed, LcLower; static lines: the base a repeated step began with)
  const bool low = lc_low >= 0 && pmy_pack->pmesh->ncycle == 0;
  const int j0 = low ? lc_low : (lc_old == 0 && lc_i0 >= 0) ? lc_i0 : lcs->i0;
  const bool base = (j0 > 0 && vray_icut < j0 + 2) ||
                    (!low && LcBase() > j0 + 2*std::max(cln_rcut_pad, 1));
  const bool moved = base || j0 != lcs->i0 || lcs->rim != lc_rim;
  bool lag = false;
  if (moved) {
    for (auto &p : lc_lags) {lag = lag || p.second.size() > 0;}
    LcMove(base ? LcBase() : j0);
  }
  LcData &D = *lcs;
  LcScratch();
#if MPI_PARALLEL_ENABLED
  if (moved && D.nr > 1) {
    MPI_Allreduce(MPI_IN_PLACE, &lag, 1, MPI_CXX_BOOL, MPI_LOR, MPI_COMM_WORLD);
  }
#endif
  if (lag && !vgd_tdf && !cln_insteady) {
    LcCut(D, vray_icut - D.i0);
    bool ok = false;
    LcAllLight([&]() {ok = LcLagNew();});
    ++lc_nnew[ok ? 0 : 1];
    if (global_variable::my_rank == 0 && (!ok || cln_verbose > 0)) {
      std::printf(
          ok ? "CLEAN ray TD cycle %d: the old light on the new lines from the "
               "cells' two states (so far %d)\n"
             : "CLEAN WARNING ray TD cycle %d: OLD LIGHT LOST with the old lines, one "
               "state only: taken as settled (so far %d)\n",
          pmy_pack->pmesh->ncycle, lc_nnew[ok ? 0 : 1]);
    }
  }
  // (a build that HrTdKeep does not keep, the moments of I^n itself, writes no state)
  lc_put = lc_old != 0 && (vgd_tdq > 0.0 || vgd_tdf || cln_insteady || vgd_tds1);
  if (lc_put) {LcTdSpare();}
  // (light itself held: other stretches need the past states' steady light, walked before
  // this build's cells are loaded.  A longer step's too: the step before had no build
  // left for it)
  if (lc_put && vgd_tdq > 0.0 && lc_dim && LcLights() > 0.0) {
    const int m = LcHoldNow();
    if (D.pt.m > m || D.pt.m < m - 1) {LcHoldTo(m);}
  }
  if (lc_old != 0 && vgd_tdq < 0.0 && !vgd_tdf && !cln_insteady) {
    // the light at t^n: the static one of the cells it was made of (they may have changed
    // since), and its lag
    const LcPast p = {vgd_tds, vgd_tds, 0.0};
    LcLoad(&p);
  } else {
    LcLoad();
  }
  const bool put = lc_put;
  lc_put = false;
  LcPhase("ph:lc_setup");
  const int icl = vray_icut - D.i0;
  LcCut(D, icl);
  // (a start with the light of the cells alone: its lag behind the static light is held)
  D.loc = lc_old != 0 && vgd_tdloc && vgd_tdf && !cln_insteady;
  // (before the tally takes D.be's place)
  if (D.mn != nullptr) {LcShellStar(D, RayDop());}
  LcSpent(D.us[0]);   // (D.gd and D.be with it)
  Kokkos::deep_copy(DevExeSpace(), D.cnt, 0.0);
  const Real top = ((ibc_x1max == VET_IBC_MARSHAK) ? iebath_x1max : 0.0);
  if (lc_old != 0) {
    for (LcData *p : {&D, D.mn.get()}) {
      if (p != nullptr) {
        p->la0 = p->la1 = p->lac = DvceArray1D<float>();
        p->xa = p->xb = p->xc = DvceArray1D<Real>();
      }
    }
    const bool old = vgd_tdq != 0.0 && !vgd_tdf && !cln_insteady;
    const bool two = old && vgd_tdq > 0.0 && lc_s2;
    // (a shorter step at once, a longer one from two powers on and once it is accepted,
    // LcThin: a step tried again finds the lags it began with)
    if (put && vgd_tdq > 0.0 && D.pt.m > LcHoldNow()) {LcHoldTo(LcHoldNow());}
    // (mirrors: several passes read the past.  The one build a step: vgd_tds is I^{n-1},
    // which a step tried again reads once more)
    if (put && two && !D.Turns() && !SameLight(vgd_tds, vgd_tdo)) {
      D.lac = LcLagOver();
    }
    const bool over = D.lac.size() > 0;
    D.la0 = old ? LcLag(two ? vgd_tdp : vgd_tds, false) : DvceArray1D<float>();
    D.la1 = over ? D.lac : (two && !D.one) ? LcLag(vgd_tds, false) : D.la0;
    if (old) {
      D.xa = LcEnds(two ? vgd_tdp : vgd_tds, false);
      D.xb = two ? LcEnds(vgd_tds, false) : D.xa;
      if (D.xb.size() == 0) {D.xa = D.xb;}
    }
    if (put) {D.xc = LcEnds(lc_cur, true);}
    if (cln_verbose > 0 && D.me == 0) {
      std::printf(
          "RAYLAG cycle %d q %.3e: past states %d (walked %d), their lags held %d %d; "
          "kept %d, m %d\n",
          pmy_pack->pmesh->ncycle, vgd_tdq, old + two, old + (two && !D.one),
          D.la0.size() > 0, D.la1.size() > 0, put, D.pt.m);
    }
    // (a settled start: no lag, no memory)
    if (put && !over && (vgd_tdq != 0.0 || D.loc)) {D.lac = LcLag(lc_cur, true);}
    if (put && lc_cur.data() == lc_np) {lc_np = nullptr;}
    if (D.mn != nullptr) {
      LcData &N = *D.mn;
      N.la0 = D.la0; N.la1 = D.la1; N.lac = D.lac;
      N.xa = D.xa; N.xb = D.xb; N.xc = D.xc;
      N.loc = D.loc;
    }
  }
  D.dim = D.loc || lc_dim;
  if (D.mn != nullptr) {D.mn->dim = D.dim;}
  const bool dop = RayDop(), td = lc_old != 0 && (vgd_tdq != 0.0 || D.loc);
  if (D.mn != nullptr) {LcTurns(*D.mn, dop, td, -1.0);}   // (before D's sums and counts)
  const bool done = LcTurns(D, dop, td, cln_laydbg ? -1.0 : top);
  DvceArray1D<Real> own;   // (dbg_lay_book)
  if (cln_laydbg && D.nld > 0) {
    own = DvceArray1D<Real>("lc_layown", 2*static_cast<size_t>(D.nc)*D.n3);
  }
  if (!done) {
    LcLeaves(D, top, [&](const int b) {
      LcWalkOn(D, dop, td, b, false);
      if (own.size() > 0) {LcLayOwn(b, own);}
    });
  }
  if (cln_verbose > 0 && D.lac.size() > 0) {LcLagTell(D, pmy_pack->pmesh->ncycle);}
  LcPhase("ph:lc_reduce");
  LcReduce(D);
  LcSpent(D.rv);
  LcPhase("ph:lc_shell");
  if (D.mn != nullptr) {   // the same lines through the shell-mean star (lc_shell.cpp)
    LcData &M = *D.mn;
    LcLeaves(M, top, [&](const int b) {LcWalkOn(M, dop, td, b, false);});
    LcShellTell(D, top);
    LcSpent(D.rv);
  }
  {
    auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), D.cnt);
    for (int a = 0; a < 5; ++a) {
      D.nneg[a] = 0.0;
      for (int i = 0; i < D.NCNT; ++i) {D.nneg[a] += h(i,a);}
    }
  }
#if MPI_PARALLEL_ENABLED
  if (D.nr > 1) {
    MPI_Allreduce(MPI_IN_PLACE, D.nneg, sizeof(D.nneg)/sizeof(Real), MPI_ATHENA_REAL,
                  MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  lc_dim = D.nneg[4] > 0.0 || (D.dim && LcLights() > 0.0);
  // (from here on cln_s is written: what is read of the walk's arrays lies before it,
  // LcScratchKeep; the other tallies, summed, may lie under it)
  for (size_t q = 1; q < D.us.size(); ++q) {LcSpent(D.us[q]);}
  if (D.nr > 1 && MemArenaIn(D.us[0].data())) {
    D.rv = DvceArray1D<Real>(D.us[0].data() + LcAlign(D.nu), D.nv);
  }
  if (old.size() > 0 && (vgd_tdnm || vgd_tdnl)) {
    Kokkos::deep_copy(cln_s, old);
  } else if (cln_nbon) {   // (RaysNoBath: J = 0 where no line goes)
    Kokkos::deep_copy(cln_s, 0.0);
  } else {
    if (cln_poisonon) {Kokkos::deep_copy(cln_s, cln_poison);}
    if (D.ce.g == LC_CS) {   // (written in the cells at a panel's edge only, LcFaces)
      auto a = Kokkos::ALL;
      Kokkos::deep_copy(DevExeSpace(), Kokkos::subview(cln_s, a,
                        std::make_pair(CLN_FH, CLN_KP), a, a, a), 0.0);
    }
  }
  if (D.me == 0 && cln_verbose > 0 &&
      D.nneg[0] + D.nneg[1] + D.nneg[2] + D.nneg[3] + D.nneg[4] > 0.0) {
    const double nc = 2.0*D.nsg*D.n3;
    std::printf(
        "RAYLC cycle %d q %.3e: time order 1 instead of 2 in %.2g %% of all crossings "
        "(%.0f of %.0f); held old light < 0 in %.0f; mean light < 0 in %.0f, S < 0 in "
        "%.0f\n",
        pmy_pack->pmesh->ncycle, vgd_tdq, 100.0*D.nneg[2]/nc, D.nneg[2], nc,
        D.nneg[3], D.nneg[0], D.nneg[1]);
    if (D.nneg[4] > 0.0) {
      std::printf(
          "RAYLC cycle %d: light below half the steady light at %.3g crossings\n",
          pmy_pack->pmesh->ncycle, D.nneg[4]);
    }
  }
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, js = id.js, ks = id.ks, nx1 = id.nx1, nx2 = id.nx2, nx3 = id.nx3;
  const int n1 = D.n1, n3 = D.n3, nct = D.nct, nbu = D.nbu;
  const LcCells ce = D.ce;
  auto org = D.org;
  auto u = D.us[0];
  auto iso = D.iso, bu = D.bus[0], bis = D.biso;
  const LcMap mp = D.mp;
  const int i0 = D.i0, nf = std::max(nx2*nx3, nx1*std::max(nx2, nx3));
  const int nsd = D.nsd;
  auto fb = D.rv;   // (the ranks' parts are summed)
  auto vs = vray_cs;
  LcPhase("ph:lc_sides");
  if (D.nr > 1) {   // the light through every MeshBlock's low sides, to all ranks
    auto org_ = mp.org;
    const int g0 = mp.g0;
    par_for(
        "lc_sides", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0, nsd - 1, 0, nf - 1,
        KOKKOS_LAMBDA(const int m, const int s, const int a) {
          // (side s: the low ones along r, theta, phi; cs: r, then all four lateral ones,
          // as a low face of the lanes' frame can be a high one of the mesh)
          const int d = (nsd > 3) ? (s + 1)/2 : s;
          const int g = m + g0, nq = (d == 2) ? nx2 : nx3, np = (d == 0) ? nx2 : nx1;
          const int p = a/nq, q = a % nq;
          if (p >= np) {return;}
          // (shells of the MeshBlock's own count: the first ones may lie below the lines)
          const int i = ((d == 0) ? 0 : p) - (nx1 - org_(g,3));
          if (i < 0) {return;}
          const bool up = (nsd > 3 && d > 0 && s % 2 == 0);
          const int j = (d == 0) ? p : ((d == 1) ? (up ? nx2 - 1 : 0) : q);
          const int k = (d == 2) ? (up ? nx3 - 1 : 0) : q;
          const int gi = org_(g,0) + i, gj = org_(g,1) + j, gk = org_(g,2) + k;
          int l = 2*d;
          if (nsd > 3 && d > 0) {l = ce.OfMesh(2*d + up, ce.At(gi, gj, gk).a);}
          const int64_t t = mp.At(LC_N, g, gi, gj, gk);
          for (int r = 0; r < 5; ++r) {
            fb(((static_cast<int64_t>(g)*nsd + s)*5 + r)*nf + a) =
                (l & 1) ? 0.0 : u(t + (LC_F+5*(l/2)+r)*mp.Num(g));
          }
        });
    std::vector<int64_t> o, ob;
    for (int q = 0; q < D.nr; ++q) {
      o.push_back(static_cast<int64_t>(pmy_pack->pmesh->gids_eachrank[q])*5*nsd*nf);
      ob.push_back(static_cast<int64_t>(D.so[q])*5*nbu*n3);
    }
    o.push_back(static_cast<int64_t>(pmy_pack->pmesh->nmb_total)*5*nsd*nf);
    ob.push_back(static_cast<int64_t>(D.ts.n)*5*nbu*n3);
    LcAll(fb, o, D);
    // the light no cell keeps: a sum over the ranks
    const DvceArray1D<Real> bb(D.rv.data() + D.nfb, D.nv - D.nfb);
    const LcSums ts = D.ts;
    const int64_t nn = 5*static_cast<int64_t>(nbu)*n3;
    for (size_t y = 0; y < D.at.size(); ++y) {
      const int64_t o0 = (D.so[D.me] + y)*nn;
      auto by = D.bus[D.at[y]];
      Kokkos::parallel_for("lc_bb0", Kokkos::RangePolicy<DevExeSpace>(0, nbu*n3),
      KOKKOS_LAMBDA(const int t) {
        for (int r = 0; r < 5; ++r) {bb(o0 + static_cast<int64_t>(t)*5 + r) = by(r,t);}
      });
    }
    LcAll(bb, ob, D);
    Kokkos::parallel_for("lc_bb1", Kokkos::RangePolicy<DevExeSpace>(0, nbu*n3),
    KOKKOS_LAMBDA(const int t) {
      for (int r = 0; r < 5; ++r) {
        Real x[kLcRanks];
        for (int q = 0; q < ts.n; ++q) {x[q] = bb(q*nn + static_cast<int64_t>(t)*5 + r);}
        bu(r,t) = ts(x);
      }
    });
  }
  auto ar = D.ar;
  auto cl = cln_s;
  const int ic = D.ic;
  auto cs = D.cs;
  auto sb = fvc_dsb;
  const Real w4 = D.w/(4.0*M_PI);
  LcPhase("ph:lc_faces");
  LcHin();
  const bool per = D.per, x0 = D.mir[0] && !per, x1 = D.mir[1] && !per;
  // the same faces of one lane's light: uniform, and the shell-mean star's
  const LcEdges eg = {ce, ar, n1, nct, x0, x1};
  const LcSide si = {eg, iso, bis};
  const bool kn = (D.mn != nullptr);
  const LcSide sm = kn ? LcSide{eg, D.kt, D.kb} : si;
  auto kf = D.kf;
  const bool cub = (ce.g == LC_CS), flat = ce.flat;
  auto la = D.la, fr = D.fr;
  auto gn = cln_gn;
  auto ga0 = cln_ga[0], ae0 = pmy_pack->pcoord->area.x1f;
  DvceArray4D<Real> raw;   // (dbg_lay_book: the x1 faces' net light before that)
  const bool lb = (own.size() > 0);
  if (lb) {
    raw = DvceArray4D<Real>("lc_layraw", pmy_pack->nmb_thispack, nx3, nx2, 2);
  }
  par_for("lc_faces", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0, nx3, 0, nx2, 0,
          nx1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const int hi = (i == nx1) + (j == nx2) + (k == nx3);
    if (hi > 1 || (flat && k == nx3)) {return;}   // (flat: x3 has no faces)
    const int gi = org(m,0) + i, gj = org(m,1) + j, gk = org(m,2) + k;
    const int n2 = org(m,3);   // (the MeshBlock's layer)
    if (hi == 0) {
      sb(m,k,j,i) = 0.0;   // (no exchange outside the row: file head)
    }
    for (int dir = 0; dir < 3; ++dir) {
      if (hi == 1 && !((dir == 0) ? i == nx1 : ((dir == 1) ? j == nx2 : k == nx3))) {
        continue;
      }
      // the MeshBlock's own cell beside the face, and the layer across it
      LcFaceAt at(ce, n1, n2, per, dir, hi, gi, gj, gk);
      const int io = at.io, f_ = at.f_, cj = at.cj, ck = at.ck;
      const bool in = at.in, edge = at.edge;
      const int no = in ? ce.sh(io == gi ? gi - 1 : gi).n2 : n2;
      int n0 = (dir == 0) ? CLN_FX : ((dir == 1) ? CLN_F2 : CLN_F3), kn_ = ks + k,
          jn_ = js + j;
      auto put = [&](const Real *y) {
        for (int c = 0; c < 4; ++c) {cl(m,n0+c,kn_,jn_,is+i) = y[c];}
        if (edge) {   // (and in its ghost slot, as every MeshBlock's high face)
          for (int c = 0; c < 4; ++c) {
            cl(m,CLN_FH+4*(dir-1)+c,ks+k-(dir == 2),js+j-(dir == 1),is+i) = y[c];
          }
        }
      };
      // cs: the exact face vector over the rows' area (rad_vet_geometry.cpp)
      Real nv[3] = {0.0, 0.0, 0.0};
      if (cub) {
        const int a = is + i, b = js + j, c = ks + k;
        const Real q = (dir == 0) ? ga0(m,c,b,a)/ae0(m,c,b,a) : 1.0;
        for (int e = 0; e < 3; ++e) {nv[e] = q*gn.At<CLG_N>(m,3*dir+e,c,b,a);}
      }
      if (gi < ic) {   // (below the ray cut: of the isotropic cells beside the face)
        Real el, er;
        if (gi > 0 || i0 == 0) {
          const LcPos p = ce.At(io, cj, ck);
          auto of = [&](const int ii) {
            const int nn = ce.sh(ii).n2;
            LcPos a = p;
            a.i = ii;
            if (nn == n2) {return static_cast<Real>(cs(ce.Cell(a)).s);}
            if (nn < n2) {
              a.j = p.j*nn/n2;
              a.k = flat ? p.k : p.k*nn/n2;
              return static_cast<Real>(cs(ce.Cell(a)).s);
            }
            const int q = nn/n2, q3 = flat ? 1 : q;
            Real v = 0.0;
            for (int b = 0; b < q*q3; ++b) {
              a.j = p.j*q + b/q3;
              a.k = p.k*q3 + b % q3;
              v += cs(ce.Cell(a)).s;
            }
            return v/(q*q3);
          };
          if (dir == 0) {
            er = of(gi);
            el = (gi == 0) ? er : of(gi - 1);
          } else {
            const Real a = cs(ce.Cell(p)).s,
                       b = cs(ce.Cell(ce.Next(p, ce.OfMesh(f_, p.a)))).s;
            er = (f_ & 1) ? b : a;
            el = (f_ & 1) ? a : b;
          }
        } else {   // (below the lines: the MeshBlock's own ghosts)
          const bool lo = (dir == 0 && gi == -i0) ||
                          (dir == 1 && gj == 0 && ce.w[0] != 0);
          const bool up = (dir == 1 && gj == n2 && ce.w[1] != 0);
          const int a = is + i, b = js + j, c = ks + k;
          er = exp(vs(m,1,c,up ? b - 1 : b,a));
          el = lo ? er : exp(vs(m,1,c-(dir == 2),b-(dir == 1),a-(dir == 0)));
        }
        Real y[4] = {0.25*(el - er), 0.0, 0.0, 0.0};
        for (int c = 0; c < 3; ++c) {
          y[1+c] = cub ? (el + er)/6.0*nv[c] : ((c == dir) ? (el + er)/6.0 : 0.0);
        }
        put(y);
        continue;
      }
      if (no > n2) {   // (the coarser side: LayerBV::FixFlux, below)
        const Real y[4] = {0.0, 0.0, 0.0, 0.0};
        put(y);
        continue;
      }
      Real f[5], o[5];
      at.Frame(ce);
      const int64_t tc = at.tc;
      const int lf = at.lf, ld = lf/2;   // (in the lane's frame)
      si.Sum(lf, tc, 1.0, si, o);
      eg.Sum(lf, tc,
             [&](const int r, const int, const int64_t z) {
               const LcPos c_ = ce.Mesh(z);
               const int ci = c_.i, cj = c_.j, ck = c_.k, g = mp.Gid(ci, cj, ck);
               if (g >= mp.g0 && g < mp.g1) {
                 return u(mp.At(LC_N, g, ci, cj, ck) + (LC_F+5*ld+r)*mp.Num(g));
               }
               const int li = (ci + i0) % nx1, lj = cj % nx2, lk = ck % nx3;
               const int e = cub ? ce.ToMesh(2*ld, z % n3) : 2*ld, d = e/2;
               const int a = (d == 0) ? lj*nx3 + lk
                                      : ((d == 1) ? li*nx3 + lk : li*nx2 + lj);
               return fb(
                   ((static_cast<int64_t>(g)*nsd + ((cub && e > 0) ? e - 1 : d))*5 +
                    r)*
                       nf +
                   a);
             },
             [&](const int r, const int y, const int64_t t) {
               return bu(r, static_cast<int64_t>(y)*n3 + t % n3);
             },
             [&](const int r, const int y) {return (r == 0) ? 0.0 : top*bis(r, y);}, f);
      const Real sf = eg.Area(lf, tc/n3);
      const Real wa = (sf > 0.0) ? w4/sf : 0.0;   // (0: the axis)
      Real y[5];
      LcFace(f, o, wa, ld, y);
      if (lb && dir == 0 && (i == 0 || i == nx1)) {raw(m,k,j,i == nx1) = y[0];}
      if (kn) {   // less what the lines add to the shell-mean star's light
        Real g[5], v[5];
        sm.Sum(lf, tc, top, si, g);
        LcFace(g, o, wa, ld, v);
        if (v[1] > 0.0) {
          const int t = (dir == 0) ? 0 : 2, e = (dir == 0) ? gi : io;
          const Real b = LcCommon(y[1], v[1]);
          y[0] -= b*(v[0] - kf(t,e));
          for (int c = 0; c < 3; ++c) {
            y[2+c] -= b*(v[2+c] - ((c == ld) ? kf(t+1,e) : 0.0));
          }
        }
      }
      if (cub) {   // (to Cartesian, uniform light along the exact face vector)
        const Real sg = ((lf ^ f_) & 1) ? -1.0 : 1.0, p = y[1]/3.0;
        const int g = tc % n3, q = ce.sl(tc/n3).o, a0 = (lf > 1) ? 9*(lf - 1) : 0;
        Real w[3] = {0.0, 0.0, 0.0};
        y[2+ld] -= p;
        for (int a = 0; a < 3; ++a) {
          for (int c = 0; c < 3; ++c) {w[c] += fr(a0+3*a+c,q)*y[2+a];}
        }
        y[0] *= sg;
        for (int c = 0; c < 3; ++c) {
          y[2+c] = sg*(la(g,3*c)*w[0] + la(g,3*c+1)*w[1] + la(g,3*c+2)*w[2]) + p*nv[c];
        }
      }
      y[1] = y[0];
      put(y + 1);
    }
  });
  LcSpent(D.rv);
  if (lb) {LcLayBook(own, raw);}
  if (D.nld > 0) {pmy_pack->pmesh->play->FixFlux(cln_s, CLN_FX, 4);}
  EdgeKeep();   // (the finer cells' top faces, whose slots are ghosts)
  LcPhase(nullptr);
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::LcLower
//! \brief a fresh start's first step: has the ray cut fallen below the lines the try
//! began with?  Two bases have two sets of lines through the gas above (the light between
//! their radii comes along other ones), so the closure the try took is not that of the
//! lines it ended with; the first step then begins again on the lower ones.  (Not if I^0
//! has a lag: it lies on the lines it was made on)

bool RadiationVet::LcLower() {
  if (lcs == nullptr || pmy_pack->pmesh->ncycle != 0) {return false;}
  if (lc_old != 0 && !lc_low0) {return false;}
  const int j0 = (lc_low >= 0) ? lc_low : lc_i00;
  if (j0 < 0 || lcs->i0 >= j0) {return false;}
  lc_low = lc_0[0] = lcs->i0;
  if (global_variable::my_rank == 0) {
    std::printf(
        "HRFLUX first step: the ray cut fell below the lines' first shell %d; begun "
        "again on lines from shell %d\n",
        j0, lc_low);
  }
  return true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcRedo
//! \brief the first step's redos (ClosureRedo) take I^0 again: on the lines and with the
//! ray cut it was made with

void RadiationVet::LcRedo(const bool save) {
  if (save) {
    lc_0[0] = lcs->i0;
    lc_0[1] = lcs->ic;
    lc_0e = lcs->rim;
    lc_0[2] = lcs->pt.m;
    auto e = LcLag(vgd_tds, false);
    lc_0x = LcEnds(vgd_tds, false);   // (I^0's: no build writes over it)
    lc_0l = HostArray1D<float>("lc_0l", e.size());
    Kokkos::deep_copy(lc_0l, e);
    bool lag = e.size() > 0;
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, &lag, 1, MPI_CXX_BOOL, MPI_LOR, MPI_COMM_WORLD);
#endif
    lc_low0 = !lag;
    return;
  }
  lc_lags.clear();
  lc_ends.clear();
  if (lc_0x.size() > 0) {lc_ends.push_back({vgd_tds, lc_0x});}
  if (lc_rimk) {
    lc_rim = lc_0e;
    LcRimTell();
  }
  if (lcs->i0 != lc_0[0] || lcs->rim != lc_rim) {
    lcs = nullptr;
    LcSetup(lc_0[0]);
  }
  if (lc_old != 0 && lcs->pt.m != lc_0[2]) {LcHold(*lcs, lc_0[2]);}
  if (lc_0l.size() > 0) {
    DvceArray1D<float> e = LcLagMem(lc_0l.size());
    Kokkos::deep_copy(e, lc_0l);
    lc_lags.push_back({vgd_tds, e, lcs->pt.m});
  }
  lc_dim = lc_dim || LcLights() > 0.0;   // (I^0's own, whatever the try left)
  LcCut(*lcs, lc_0[1]);
  if (cln_rcut_on) {
    vgd_tdb0_rst = lcs->i0;
    pin_rcut_->SetInteger("rad_vet", "ray_td_base", lcs->i0);
  }
}

}  // namespace radvet
