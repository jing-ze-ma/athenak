//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file lc_memory.cpp
//! \brief the lines' working memory, which they share with the solver's: how much a build
//! needs, what lies where, and what is given back
//!
//!  called from: rays/lc_pass.cpp, rad_vet_memory.cpp, rays/lc_source.cpp,
//!  rays/lc_tables.cpp and others
//!  calls into: rad_vet_memory.cpp

#include <cstdio>
#include <algorithm>
#include <string>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/lc_data.hpp"
#include "utils/scratch_view.hpp"

namespace radvet {

namespace {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcScratch
//! \brief the rays' source, the tallies and a batch's light, dead outside a build: over
//! the mem_arena behind the rays' sources (the solver's and the hydro's scratch, dead in
//! a build), each in its own memory where there is no room or no build is on (the lines'
//! tallies of I = 1)

// the other ranks' parts (nv) lie in a sum that is free once the leaves are added: the
// second tally, or with one leaf a rank the batch's light, as large as the larger of
// both. (not where it is one of several own sums)
bool LcSecond(const LcData &D) {
  return D.us.size() > 1 && D.at.size() == 1 && D.nu >= D.nv;
}

// the cells' source, slopes and velocity; the lines' light at the ends of pieces and at
// the mesh's inner face
template <class T> int64_t LcReals(const int64_t n) {
  return LcAlign((n*static_cast<int64_t>(sizeof(T)) + sizeof(Real) - 1)/sizeof(Real));
}

int64_t LcScratchLight(const LcData &D) {
  return LcSecond(D) ? D.nq : std::max(D.nq, D.nv);
}

// (the depth's part of a batch's crossings, LcData::qs: one number beside LcLight's
// three)
int64_t LcScratchMean(const LcData &D) {
  return D.nq*static_cast<int64_t>(sizeof(Real))/
             static_cast<int64_t>(sizeof(LcLight)) +
         1;
}

int64_t LcScratchSource(const LcData &D, const bool td) {
  const int64_t nt = static_cast<int64_t>(D.nc)*D.n3,
                nl = static_cast<int64_t>(D.nl)*D.n3;
  return LcReals<LcCell>(nt) + LcReals<LcOne>(nt) + LcReals<LcCell>(2*nl) +
         LcReals<LcCell>(static_cast<int64_t>(D.bent.size())*D.n3) +
         LcReals<LcReal>(LcScratchMean(D)) +
         (td ? LcReals<Real>(2*nt) + LcReals<float>(6*nt) + LcReals<LcRate>(nt) +
                   LcReals<float>(4*nl) + LcReals<float>(10*nl) +
                   LcReals<float>(6*nl)
             : 0);
}

}  // namespace

// (the arena's Reals with it, from the arena's start)
int64_t RadiationVet::LcScratchNeed() const {
  if (lcs == nullptr) {return 0;}
  const int64_t nus = lcs->us.size();
  return LcAlign(MemArenaTailNeed()) +
         nus*LcAlign(lcs->nu) + LcAlign(LcScratchLight(*lcs)) +
         LcScratchSource(*lcs, lc_old != 0);
}

// (of these the first ones, which LcPass reads after the walk: the sources, the cells'
// S, the first tally and behind it the ranks' parts; from there on cln_s may lie,
// MemArenaBind)
int64_t RadiationVet::LcScratchKeep() const {
  if (lcs == nullptr) {return 0;}
  return LcAlign(MemArenaTailNeed()) +
         LcReals<LcCell>(static_cast<int64_t>(lcs->nc)*lcs->n3) + LcAlign(lcs->nu) +
         ((lcs->nr > 1) ? LcAlign(lcs->nv) : 0);
}

void RadiationVet::LcScratch() {
  LcData &D = *lcs;
  const bool in = lc_inb && marena_in;
  int64_t off = LcAlign(MemArenaTailNeed());
  const int64_t need = LcScratchNeed();
  if (in && (need > static_cast<int64_t>(marena.extent(0)) ||
             LcScratchKeep() > MemArenaFree())) {
    MemArenaRemake(need);
  }
  const int64_t have = in ? marena.extent(0) : 0;
  D.ow.resize(D.us.size() + 14);
  auto set = [&](const size_t j, const char *nm, const int64_t n) {
    if (off + n <= have) {
      DvceArray1D<Real> x(marena.data() + off, n);
      off += LcAlign(n);
      return x;
    }
    if (static_cast<int64_t>(D.ow[j].size()) < n) {
      if (in && D.me == 0) {   // (one array short, and the last one, 4 GB, lies outside)
        std::printf(
            "CLEAN WARNING ray scratch: %s (%.2f GB) beside the arena, LcScratchNeed "
            "counts too little\n",
            nm, n*sizeof(Real)/1.0e9);
      }
      D.ow[j] = DvceArray1D<Real>();
      D.ow[j] = DvceArray1D<Real>(Kokkos::view_alloc(std::string(nm),
                                                     Kokkos::WithoutInitializing), n);
    }
    return DvceArray1D<Real>(D.ow[j].data(), n);
  };
  {
    const int64_t nt = static_cast<int64_t>(D.nc)*D.n3,
                  nw = static_cast<int64_t>(D.nl)*D.n3;
    size_t j = D.us.size() + 1;
    auto src = [&](auto &a, const char *nm, const int64_t n) {
      using T = std::remove_reference_t<decltype(*a.data())>;
      a = DvceArray1D<T>(reinterpret_cast<T *>(set(j++, nm, LcReals<T>(n)).data()), n);
    };
    src(D.cs, "lc_cs", nt);
    for (size_t q = 0; q < D.us.size(); ++q) {D.us[q] = set(q, "lc_u", D.nu);}
    src(D.co, "lc_co", nt);   // (from here on: dead after the walk, LcScratchKeep)
    src(D.st, "lc_st", 2*nw);
    src(D.b0, "lc_b0", static_cast<int64_t>(D.bent.size())*D.n3);
    if (lc_old != 0) {
      src(D.rt, "lc_rt", nt);
      src(D.sr, "lc_sr", 4*nw);
      src(D.se, "lc_se", 10*nw);
      src(D.sl, "lc_sl", 6*nw);
    }
    if (D.win) {
      // (the shared values lie behind a batch's light, LcWindow, made of E and dS/dE
      // batch after batch: those outlive the first tally's use as scratch.  So does the
      // mean S)
      src(D.eg, "lc_eg", 2*nt);
      src(D.gs, "lc_gs", 6*nt);
    } else {
      src(D.qs, "lc_qs", LcScratchMean(D));
      if (D.mn != nullptr) {D.mn->qs = D.qs;}
    }
  }
  // (win: the crossings' mean S with it, and in the arena all that is left: LcRanges
  // parts it)
  const int64_t nl = LcScratchLight(D),
                ns = D.win ? LcReals<LcReal>(LcScratchMean(D)) : 0;
  const int64_t nm = LcAlign(nl) + ns;
  const int64_t left = (D.win && off + nm <= have) ? (have - off - nm)/64*64 : 0;
  const DvceArray1D<Real> q = set(D.us.size(), "lc_q", (D.win ? nm : nl) + left);
  D.nqb = D.win ? static_cast<int64_t>(q.size()) : 0;
  D.nqs = LcAlign(nl)*static_cast<int64_t>(sizeof(Real))/
          static_cast<int64_t>(sizeof(LcReal));
  D.q = DvceArray1D<LcReal>(reinterpret_cast<LcReal *>(q.data()),
                            q.size()*sizeof(Real)/sizeof(LcReal));
  if (D.mn != nullptr) {   // (one lane, after the others')
    D.mn->q = D.q;
    if (D.win) {D.mn->qs = DvceArray1D<LcReal>(D.q.data() + D.nqs, LcScratchMean(D));}
  }
  // (the slopes and the velocity, 7 Reals a cell, E and dS/dE: only to make LcOne and
  // the shared values, before the first tally is cleared; behind them the cells on their
  // way between the ranks, LcLoad)
  {
    const int64_t nt = static_cast<int64_t>(D.nc)*D.n3;
    D.gd = DvceArray1D<LcSlope>(reinterpret_cast<LcSlope *>(D.us[0].data()), nt);
    D.be = DvceArray1D<LcVec>(reinterpret_cast<LcVec *>(D.us[0].data() + 3*nt), nt);
    D.nge = D.win ? 2 : 4;
    if (!D.win) {D.eg = DvceArray1D<Real>(D.us[0].data() + 7*nt, D.nge*nt);}
  }
  if (D.nr > 1) {D.rv = LcSecond(D) ? D.us[1] : DvceArray1D<Real>(q.data(), D.nv);}
  D.rm = DvceArray1D<float>();   // (what is left of the arena, LcNodes)
  if (!D.win && off < have) {
    D.rm = DvceArray1D<float>(reinterpret_cast<float *>(marena.data() + off),
                              (have - off)*(sizeof(Real)/sizeof(float)));
  }
}

// dbg_poison: shared memory whose user is done with it, before the next one's
void RadiationVet::LcSpent(const DvceArray1D<Real> &a) {
  if (cln_poisonon && a.size() > 0) {Kokkos::deep_copy(a, cln_poison);}
}

void RadiationVet::LcScratchDrop() {
  if (lcs == nullptr) {return;}
  for (auto &v : lcs->us) {v = DvceArray1D<Real>();}
  lcs->q = DvceArray1D<LcReal>();
  if (lcs->mn != nullptr) {lcs->mn->q = lcs->q;}
  lcs->rv = DvceArray1D<Real>();
  lcs->nw = lcs->nt = lcs->rm = DvceArray1D<float>();
  lcs->eg = DvceArray1D<Real>();
  lcs->dp = lcs->gs = DvceArray1D<float>();
  lcs->qs = DvceArray1D<LcReal>();
  if (lcs->mn != nullptr) {lcs->mn->qs = lcs->qs;}
  lcs->cs = lcs->st = lcs->b0 = DvceArray1D<LcCell>();
  lcs->gd = DvceArray1D<LcSlope>();
  lcs->be = DvceArray1D<LcVec>();
  lcs->co = DvceArray1D<LcOne>();
  lcs->rt = DvceArray1D<LcRate>();
  lcs->sr = lcs->se = lcs->sl = DvceArray1D<float>();
  lcs->ow.clear();
}

}  // namespace radvet
