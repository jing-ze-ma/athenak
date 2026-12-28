//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file lc_batches.cpp
//! \brief the order of the walk: the shells below the ray cut left out, the rest in
//! batches whose light fits into the store (ray_lc_store)
//!
//!  called from: rays/lc_pass.cpp, rays/lc_stretch.cpp, rays/lc_tables.cpp (LcRanges),
//!  rays/lc_ends.cpp (LcRanges) and others

#include <cstdio>
#include <algorithm>
#include <array>
#include <utility>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/lc_data.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void LcCut
//! \brief the lines' parts below the ray cut

void LcCut(LcData &D, const int ic) {
  D.ic = ic;
}

namespace {

//----------------------------------------------------------------------------------------
//! \fn void LcRanges
//! \brief the batches (LcRange) for the present ray cut: as many shells as the store
//! holds the light of, and the pieces of lines in each.  With old light the store (D.nqb)
//! holds the light, the crossings' mean S and the cells' shared values: those of all
//! cells (LcWindow) if that saves more than its smaller batches cost, else those of each
//! batch's own shells

// (their floats)
int64_t LcAllNodes(const LcData &D, const int i0) {
  return static_cast<int64_t>(D.hs[std::max(D.Below(), i0)].c0 - D.hs[i0].c0 +
                              D.hs[D.n1].c0 - D.hs[D.Above()].c0)*D.n3*LC_NTD;
}

}  // namespace

void LcRanges(LcData &D) {
  const int64_t rl = static_cast<int64_t>(sizeof(LcLight))*D.n3, re = sizeof(Real);
  const int64_t row0 = D.nq*re/rl;
  // (the store's parts: the light's rows, its mean S, all cells' values at the end)
  auto part = [&]() {
    if (!D.win || D.nqb == 0) {return;}
    LcReal *q = D.q.data();
    const int64_t m = D.rgq*D.n3;
    D.qs = DvceArray1D<LcReal>(D.rgw ? q + 3*m : q + D.nqs, D.rgw ? m : row0*D.n3);
    const int64_t n = LcAllNodes(D, D.nti);
    D.nt = DvceArray1D<float>();
    if (D.rgw) {
      D.nt = LcAtEnd(q, D.nqb, n);
    }
  };
  const int it = std::min(D.it, D.n1), iz = std::min(D.iz, D.n1);
  if (D.rgc == D.ic && D.rgb == D.nqb && D.rgl == row0 && D.rgt == it &&
      D.rgz == iz) {part(); return;}
  D.rgc = D.ic; D.rgb = D.nqb; D.rgl = row0; D.rgt = it; D.rgz = iz;
  D.rg.clear();
  int64_t rows = row0;
  bool win = D.win;   // (the shared values lie in the light's part)
  const int n1 = D.n1, ic = std::min(D.ic, n1), nlf = D.lf.size() - 1;
  // (outwards: the exits of the shell below the cut)
  const int up = std::max(ic - 1, 0);
  // the shells [a, b) and one more each side fit for every leaf both ways, with their
  // cells' shared values (LcWindow) behind the light, in rows of it
  auto from = [&](const int a) {return (a == ic) ? up : a;};
  auto fit = [&](const int a, const int b) {
    int64_t n = 0, v = 0;
    for (int q = 0; q < 2*nlf; ++q) {
      const unsigned *e = &D.pe[q*(n1 + 1)];
      n = std::max(n, static_cast<int64_t>(e[b] - e[(q & 1) ? from(a) : a]));
    }
    if (win && (a < it || b > iz)) {
      const int64_t c = D.hs[std::min(b + 1, n1)].c0 - D.hs[std::max(from(a) - 1, 0)].c0;
      v = (c*LC_NTD*static_cast<int64_t>(sizeof(float)) + 15)/
          static_cast<int64_t>(sizeof(LcLight)) + 1;
    }
    return n + v <= rows;
  };
  // (two halves of a branch at once, below: they share a window)
  auto mate = [&](const int f) {
    return ((D.lo[D.me] + f) % 2 == 0) ? std::min(f + 2, nlf) : f + 1;
  };
  // the shells [lo, hi) in batches, from the top down
  using Part = std::pair<int, int>;
  auto cut = [&](const int lo, const int hi) {
    std::vector<Part> p;
    for (int b = hi, a; b > lo; b = a) {
      // (thin ones apart)
      for (a = b - 1; a > lo && a != it && a != iz && fit(a - 1, b); ) {--a;}
      p.push_back({a, b});
    }
    return p;
  };
  if (D.win && D.nqb > 0) {
    D.nti = std::max(from(ic) - 1, 0);
    // (the cells whose values the windows of a pass make: a window for each
    // range on the way in and out, the turn's once, for every two halves)
    int64_t made = 0;
    auto num = [&]() {   // (-1: a shell alone does not fit)
      int n = 0;
      made = 0;
      for (const Part &p : cut(ic, n1)) {
        if (!fit(p.first, p.second)) {return -1;}
        const bool thin = (p.first >= it && p.first < iz);
        const int64_t c =
            thin ? 0
                 : static_cast<int64_t>(D.hs[std::min(p.second + 1, n1)].c0 -
                                        D.hs[std::max(from(p.first) - 1, 0)].c0)*
                       D.n3;
        made += (p.first == ic) ? c : 2*c;
        ++n;
      }
      return n;
    };
    const int n0 = num();
    int64_t mw = 0;
    for (int f = 0; f < nlf; f = mate(f)) {mw += made;}
    win = false;
    rows = (D.nqb*re - 16 - LcAllNodes(D, D.nti)*static_cast<int64_t>(sizeof(float)))/
           (rl + D.n3*static_cast<int64_t>(sizeof(LcReal)));
    const int na = (rows > 0) ? num() : -1;
    // (a batch's launches cost about what the values of 1e4 cells do)
    const int64_t all = LcAllNodes(D, D.nti)/LC_NTD;
    if (na < 0 || (n0 >= 0 && all + int64_t{20000}*nlf*(na - n0) > mw)) {
      win = true;
      rows = row0;
    }
    if (D.me == 0 && D.whole != static_cast<int>(!win)) {
      std::printf(
          "<rad_vet> ray_lc: the cells' shared values (%.2f GB of a store of %.2f) made "
          "once %s, %d ranges of shells (otherwise %d)\n",
          LcAllNodes(D, D.nti)*sizeof(float)/1.0e9, D.nqb*re/1.0e9,
          win ? "a range" : "a pass", win ? n0 : na, win ? na : n0);
      D.whole = !win;
    }
  }
  D.rgq = rows;
  D.rgw = D.win && !win;
  part();
  // way go of the leaves [f0, f1), shell range by shell range: they share a window
  auto put = [&](const std::vector<Part> &p, const int f0, const int f1, const int go) {
    for (size_t j = 0; j < p.size(); ++j) {
      const Part &r = p[go ? p.size() - 1 - j : j];
      const int a = go ? from(r.first) : r.first, w = std::max(from(r.first) - 1, 0);
      for (int f = f0; f < f1; ++f) {
        D.rg.push_back({f, go, a, r.second, D.pe[(2*f + go)*(n1 + 1) + a], 0, 0, false,
                        w, std::min(r.second + 1, n1), r.first >= it && r.first < iz});
      }
    }
  };
  {   // (two halves of a branch at once: no more open sums than one by one)
    std::vector<Part> p = cut(ic, n1);
    if (p.empty()) {p.push_back({n1, n1});}   // (the cut at the top: the exits below it)
    for (int f = 0, g; f < nlf; f = g) {
      g = mate(f);
      if (ic < n1) {put(p, f, g, 0);}
      put(p, f, g, 1);
    }
  }
  std::vector<char> z(nlf, 0);
  for (int b = static_cast<int>(D.rg.size()) - 1; b >= 0; --b) {
    if (!z[D.rg[b].f]) {D.rg[b].last = true;}
    z[D.rg[b].f] = 1;
  }
  D.nb = D.rg.size();
  // the pieces: along a way's part the shells do not turn, so a batch's are one run
  std::vector<int> q = {0};
  for (LcRange &r : D.rg) {q.push_back(q.back() + 2*(D.lf[r.f+1] - D.lf[r.f]));}
  auto s0 = D.s0, tu = D.tu, tv = D.tv;
  auto sg = D.sg;
  const bool pts = (D.pt.p0.size() > 0);
  auto p0_ = D.pt.p0, ps = D.pt.s, px = D.pt.x;
  const LcReal xu = D.xu;
  for (int fill = 0; fill < 2; ++fill) {
    int at = 0;
    if (fill == 1) {
      const int n = D.rg.empty() ? 0 : D.rg.back().p1;
      D.pc = DvceArray1D<LcPiece>();
      D.pc = DvceArray1D<LcPiece>("lc_pc", n);
    }
    auto pc = D.pc;
    for (LcRange &r : D.rg) {
      const int l0 = D.lf[r.f], go = r.go, p0 = at;
      const int cc = D.hs[ic].c0, ca = std::max(D.hs[r.i0].c0, cc), cb = D.hs[r.i1].c0;
      int n = 0;
      Kokkos::parallel_scan("lc_piece", Kokkos::RangePolicy<DevExeSpace>(
                            0, 2*(D.lf[r.f+1] - l0)),
      KOKKOS_LAMBDA(const int t, int &k, const bool last) {
        const int l = l0 + t/2, d = t % 2, sa = s0(l), se = s0(l+1);
        // the part [x0, x1), walked from its j = 0 on
        const int x0 = (go == d) ? sa : (go ? tu(l) : tv(l));
        const int x1 = (go == d) ? (go ? tv(l) : tu(l)) : se;
        const int m = x1 - x0, st = d ? -1 : 1, b0 = d ? x1 - 1 : x0;
        // (j: the first whose shell is not before the range, and not in it)
        auto first = [&](const bool past) {
          int a = 0, b = m;
          while (a < b) {
            const int j = (a + b)/2, c = sg(b0 + st*j).c;
            const bool out = go ? c >= (past ? cb : ca) : c < (past ? ca : cb);
            if (out) {b = j;} else {a = j + 1;}
          }
          return a;
        };
        const int j0 = first(false), j1 = first(true);
        if (j1 <= j0) {return;}
        if (last && fill == 1) {
          const int s = b0 + st*j0;
          const bool way = (s == (d ? se - 1 : sa));
          const int kind = way ? 1 : ((go && sg(s - st).c < cc) ? 2 : 0);
          int x = 0, h = 0;
          if (pts) {   // (its stretch, then on to s)
            int a = p0_(l), b = p0_(l+1);
            while (b - a > 1) {
              const int q = (a + b)/2;
              if (ps(q) <= s) {a = q;} else {b = q;}
            }
            h = a;
            x = px(a) + LcLen(sg(ps(a)).len, xu);
            for (int q = ps(a); q < s; ++q) {
              x += LcLen(sg(q).len, xu) + LcLen(sg(q+1).len, xu);
            }
          }
          pc(p0 + k) = LcPiece{l, s, j1 - j0, 2*kind + d, x, h};
        }
        ++k;
      }, n);
      r.p0 = at;
      at += n;
      r.p1 = at;
    }
  }
  // the longest first: none of them is left to run alone at a batch's end, and the pieces
  // of a block of threads end together
  auto pc = D.pc;
  auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc);
  std::vector<LcPiece> x;
  std::vector<int> at;
  for (const LcRange &r : D.rg) {
    int m = 0;
    for (int p = r.p0; p < r.p1; ++p) {m = std::max(m, h(p).n);}
    at.assign(m + 2, 0);
    for (int p = r.p0; p < r.p1; ++p) {++at[m - h(p).n + 1];}
    for (int q = 0; q <= m; ++q) {at[q+1] += at[q];}
    x.resize(r.p1 - r.p0);
    for (int p = r.p0; p < r.p1; ++p) {x[at[m - h(p).n]++] = h(p);}
    std::copy(x.begin(), x.end(), h.data() + r.p0);
  }
  Kokkos::deep_copy(pc, h);
}

}  // namespace radvet
