//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file lc_ranks.cpp
//! \brief the lines over the ranks: the leaves (runs of lines) and who has which,
//! messages between device memories, and the ranks' sums added in the leaves' order
//!
//!  called from: rays/lc_setup.cpp, rays/lc_tables.cpp (LcTreeHost), rays/lc_shell.cpp
//!  (LcSumRanks), rays/lc_pass.cpp (LcReduce) and others

#include <algorithm>
#include <array>
#include <cmath>
#include <string>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/lc_ranks.hpp"
#include "utils/scratch_view.hpp"

namespace radvet {

// the ranks of one node, np of them one after the other on every node (else all count as
// one node's: one step).  What crosses between nodes goes there once: rank r = np m + l
// deals with the ranks np m' + l of the other nodes, and with those of its own node
int LcNode(const int nr, const int ask) {
  int np = nr;
#if MPI_PARALLEL_ENABLED
  if (nr > 1) {
    MPI_Comm c;
    MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &c);
    int me, lo;
    MPI_Comm_rank(MPI_COMM_WORLD, &me);
    MPI_Comm_size(c, &np);
    MPI_Allreduce(&me, &lo, 1, MPI_INT, MPI_MIN, c);
    MPI_Comm_free(&c);
    if (ask > 0) {np = ask; lo = me - me % np;}   // (dbg_lc_node)
    int x[3] = {np, -np, (lo != me - me % np || nr % np != 0) ? 1 : 0};
    MPI_Allreduce(MPI_IN_PLACE, x, 3, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if (x[0] != -x[1] || x[2] != 0) {np = nr;}
  }
#endif
  return np;
}

// the leaves' lines: runs of about equal numbers of segments (6 GB of light, the same
// ones on any number of ranks).  The lines come family by family and a family's crossings
// cost their own time, so the leaves take the runs in turn, up and down: each holds some
// of every kind.  ns: each line's segments, nsg of all; od: the lines leaf after leaf;
// lf: the leaves' first ones there.  Returns the number of runs
int LcDeal(const std::vector<int> &ns, const size_t nsg, const int n3, const int ng,
           std::vector<int> &od, std::vector<int> &lf) {
  const int nlg = ns.size();
  const double b = 2.0*n3*sizeof(LcLight)*nsg/ng;
  const int nbl = std::max(1, static_cast<int>(std::ceil(b/6.0e9)));
  std::vector<std::vector<int>> of(ng);   // (each leaf's lines)
  // (fewer lines than leaves: a line each)
  const int nru = std::min(nbl*ng, std::max(ng, nlg/ng*ng));
  std::vector<int> c = {0};   // (the runs' first lines)
  size_t s = 0;
  for (int l = 1; l < nlg; ++l) {
    s += ns[l-1];
    const int left = nru - static_cast<int>(c.size());
    if (left > 0 && (nlg - l <= left || static_cast<double>(s)*nru >=
                                        static_cast<double>(nsg)*c.size())) {
      c.push_back(l);
    }
  }
  c.resize(nru + 1, nlg);
  for (int r = 0; r < nru; ++r) {
    const int q = r/ng, f = (q % 2 == 0) ? r % ng : ng - 1 - r % ng;
    for (int l = c[r]; l < c[r+1]; ++l) {of[f].push_back(l);}
  }
  od.clear();
  lf.clear();
  for (const auto &l : of) {
    lf.push_back(od.size());
    od.insert(od.end(), l.begin(), l.end());
  }
  return nru;
}

// the leaves over the ranks and the branches of the tree that each rank's make: from its
// first leaf on the widest that begins there and ends inside.  Returns how many sums are
// open at once
int LcShare(LcData &D) {
  const int ng = D.ng, nr = D.nr;
  std::vector<std::array<int, 2>> q;   // (a branch: its first leaf, how many)
  D.lo = {0}; D.so = {0};
  for (int r = 0; r < nr; ++r) {
    D.lo.push_back(static_cast<int>(static_cast<int64_t>(r + 1)*ng/nr));
    for (int f = D.lo[r], w; f < D.lo[r+1]; f += w) {
      for (w = 1; f % (2*w) == 0 && f + 2*w <= D.lo[r+1]; ) {w *= 2;}
      q.push_back({f, w});
    }
    D.so.push_back(q.size());
  }
  D.ts.n = q.size();
  if (D.ts.n > kLcRanks) {LcFatal("ray_lc_leaves: more than 64 sums of the ranks");}
  std::vector<std::array<int, 3>> up;
  int k = 0;
  for (int i = 0; i < D.ts.n; ++i) {
    up.push_back({q[i][0], q[i][1], i});
    while (up.size() > 1) {   // (two halves of one branch)
      const auto y = up.back();
      auto &x = up[up.size()-2];
      if (x[1] != y[1] || x[0] % (2*x[1]) != 0) {break;}
      D.ts.a[k] = x[2]; D.ts.b[k++] = y[2];
      x[1] *= 2;
      up.pop_back();
    }
  }
  // (a leaf a rank, no power of two: what is left)
  for (; up.size() > 1; up.pop_back()) {
    D.ts.a[k] = up[up.size()-2][2]; D.ts.b[k++] = up.back()[2];
  }
  int n = 0, open = 0;   // (this rank's stack, LcLeaves)
  for (int f = D.lo[D.me]; f < D.lo[D.me+1]; ++f) {
    open = std::max(open, ++n);
    for (int g = f, w = 1; (g & 1) && f + 1 - 2*w >= D.lo[D.me]; g >>= 1, w *= 2) {--n;}
  }
  return open;
}

namespace {

// the messages of one exchange, in the order both ends name them.  MPI sees one piece of
// memory only, made once: what it has sent from stays mapped on the other ranks after it
// is freed, and lines made anew, or the arena they grow, would leave theirs behind each
// time. They go through its two halves by pieces: while one is under way the piece before
// is taken out and the next one put in
constexpr int64_t kLcPiece = 1 << 24;   // (bytes of a piece)

int LcWires(const LcData &D) {   // (messages at once)
  const int nn = (D.nr + D.np - 1)/D.np;
  return 2*std::max({(D.np - 1)*nn, nn - 1, D.nr - 1});
}

DvceArray1D<Real> LcWireMem(const LcData &D) {
  return ScratchView<DvceArray1D<Real>>("lc_wire", 2*LcWires(D)*kLcPiece/sizeof(Real));
}

}  // namespace

void LcWire(const std::vector<LcMsg> &q, const LcData &D) {
#if MPI_PARALLEL_ENABLED
  if (q.empty()) {return;}
  const int64_t c = kLcPiece;
  const int ns = LcWires(D);
  auto w = LcWireMem(D);
  std::vector<int> at(q.size());   // (one run to several ranks: once)
  int64_t mx = 0;
  int k = 0;
  for (size_t a = 0; a < q.size(); ++a) {
    size_t b = 0;
    while (b < a && (q[a].in || q[b].in || q[b].x != q[a].x || q[b].n != q[a].n)) {++b;}
    at[a] = (b < a) ? at[b] : k++;
    mx = std::max(mx, q[a].n);
  }
  if (k > ns) {LcFatal("more messages at once than their memory holds");}
  const int64_t np = (mx + c - 1)/c;
  auto slot = [&](const int64_t p, const size_t a) {
    return reinterpret_cast<char *>(w.data()) + ((p % 2)*ns + at[a])*c;
  };
  auto num = [&](const int64_t p, const size_t a) {
    return static_cast<int>(std::max<int64_t>(std::min(c, q[a].n - p*c), 0));
  };
  using Raw = Kokkos::View<char *, DevMemSpace, Kokkos::MemoryUnmanaged>;
  auto copy = [&](const int64_t p, const bool in) {
    int d = -1;
    for (size_t a = 0; a < q.size() && p >= 0 && p < np; ++a) {
      const int n = num(p, a);
      if (q[a].in != in || n == 0 || at[a] <= d) {continue;}
      d = at[a];
      const Raw x(q[a].x + p*c, n), y(slot(p, a), n);
      if (in) {
        Kokkos::deep_copy(DevExeSpace(), x, y);
      } else {
        Kokkos::deep_copy(DevExeSpace(), y, x);
      }
    }
  };
  std::vector<MPI_Request> rq;
  copy(0, false);
  for (int64_t p = 0; p < np; ++p) {
    Kokkos::fence();
    rq.clear();
    for (const bool in : {true, false}) {
      for (size_t a = 0; a < q.size(); ++a) {
        const int n = num(p, a);
        if (q[a].in != in || n == 0) {continue;}
        rq.emplace_back();
        if (in) {
          MPI_Irecv(slot(p, a), n, MPI_BYTE, q[a].r, 7171, MPI_COMM_WORLD, &rq.back());
        } else {
          MPI_Isend(slot(p, a), n, MPI_BYTE, q[a].r, 7171, MPI_COMM_WORLD, &rq.back());
        }
      }
    }
    copy(p - 1, true);
    copy(p + 1, false);
    MPI_Waitall(rq.size(), rq.data(), MPI_STATUSES_IGNORE);
  }
  copy(np - 1, true);
  Kokkos::fence();
#endif
}

// the ranks' parts of the own cells' tallies, summed into us[0], in the leaves' tree
// order: this node's ranks sum the cells of rank r on their rank r mod np, then the
// nodes' sums go to rank r.  It goes by runs of D.rp Reals, so that the others' parts
// need little memory
void LcReduce(LcData &D) {
  if (D.nr == 1) {return;}
  const int nr = D.nr, me = D.me, np = D.np, l = me % np, n0 = me - l;
  auto u = D.us[0];
  auto v = D.rv;
  std::vector<LcMsg> q;
  auto msg = [&](Real *x, const int64_t n, const int r, const bool in) {
    q.push_back(
        {reinterpret_cast<char *>(x), static_cast<int64_t>(n*sizeof(Real)), r, in});
  };
  int64_t t0 = 0, mx = 0;
  int ms = 0;   // (the most sums of a rank)
  for (int r = 0; r < nr; ++r) {
    mx = std::max(mx, LC_N*(D.rb[r+1] - D.rb[r]));
    ms = std::max(ms, D.so[r+1] - D.so[r]);
  }
  auto at = [&](const int r) {return LC_N*D.rb[r] + t0;};
  auto num = [&](const int r) {
    return std::min(std::max<int64_t>(LC_N*(D.rb[r+1] - D.rb[r]) - t0, 0), D.rp);
  };
  // u's run of rank r: the sum of nx ranks' parts, ix of them the own, the others in v
  // from o on, n apart
  auto sum = [&](const int r, const int nx, const int ix, const int64_t o) {
    const int64_t o0 = at(r), n = num(r);
    Kokkos::parallel_for("lc_reduce", Kokkos::RangePolicy<DevExeSpace,
                         Kokkos::IndexType<int64_t>>(0, n),
    KOKKOS_LAMBDA(const int64_t t) {
      Real x[kLcRanks];
      for (int p = 0; p < nx; ++p) {
        x[p] = (p == ix) ? u(o0 + t) : v(o + (p - (p > ix))*n + t);
      }
      u(o0 + t) = LcTree(x, nx);
    });
  };
  for (; t0 < mx; t0 += D.rp) {
    q.clear();
    if (np == nr) {   // in one step: all ranks' sums of the own cells
      const int s0 = D.so[me], s1 = D.so[me+1];
      const int64_t n = num(me), o0 = at(me);
      auto to = [&](const int s) {return (s < s0) ? s : s - (s1 - s0);};
      for (int j = 0; j < ms; ++j) {   // (a rank's sums one after the other)
        q.clear();
        for (int r = 0; r < nr; ++r) {
          if (r != me && D.so[r] + j < D.so[r+1]) {
            msg(v.data() + to(D.so[r] + j)*n, n, r, true);
          }
        }
        for (int r = 0; r < nr; ++r) {
          if (r != me && s0 + j < s1) {
            msg(D.us[D.at[j]].data() + at(r), num(r), r, false);
          }
        }
        LcWire(q, D);
      }
      const LcSums ts = D.ts;
      Kokkos::Array<Real *, kLcOpen> own;
      for (int j = 0; j < s1 - s0; ++j) {own[j] = D.us[D.at[j]].data() + o0;}
      Kokkos::parallel_for("lc_reduce", Kokkos::RangePolicy<DevExeSpace,
                           Kokkos::IndexType<int64_t>>(0, n),
      KOKKOS_LAMBDA(const int64_t t) {
        Real x[kLcRanks];
        for (int s = 0; s < ts.n; ++s) {
          x[s] = (s < s0)   ? v(s*n + t)
                 : (s < s1) ? own[s-s0][t]
                            : v((s - (s1 - s0))*n + t);
        }
        u(o0 + t) = ts(x);
      });
      continue;
    }
    if (np > 1) {   // on the node (the ranks a power of two)
      int64_t o = 0;
      for (int r = l; r < nr; r += np) {
        for (int p = 0; p < np; ++p) {
          if (p != l) {msg(v.data() + o, num(r), n0 + p, true); o += num(r);}
        }
      }
      for (int r = 0; r < nr; ++r) {
        if (r % np != l) {msg(u.data() + at(r), num(r), n0 + r % np, false);}
      }
      LcWire(q, D);
      q.clear();
      o = 0;
      for (int r = l; r < nr; r += np) {sum(r, np, l, o); o += (np - 1)*num(r);}
    }
    if (np < nr) {   // between the nodes
      int k = 0;
      for (int r = l; r < nr; r += np) {
        if (r != me) {msg(v.data() + (k++)*num(me), num(me), r, true);}
      }
      for (int r = l; r < nr; r += np) {
        if (r != me) {msg(u.data() + at(r), num(r), r, false);}
      }
      LcWire(q, D);
      sum(me, nr/np, me/np, 0);
    }
  }
}

// a small array's parts of all ranks, summed on every rank
// (a: the own sums'; the whole one into the first)
void LcTreeHost(const LcData &D, const std::vector<DvceArray2D<Real>> &a) {
#if MPI_PARALLEL_ENABLED
  if (D.nr == 1) {return;}
  const int n = a[0].size();
  std::vector<Real> g(static_cast<size_t>(n)*D.ts.n);
  auto h = Kokkos::create_mirror_view(a[0]);
  for (size_t j = 0; j < a.size(); ++j) {
    Kokkos::deep_copy(h, a[j]);
    std::copy(h.data(), h.data() + n, g.data() + static_cast<size_t>(D.so[D.me] + j)*n);
  }
  std::vector<int> num, at;
  for (int r = 0; r < D.nr; ++r) {
    num.push_back((D.so[r+1] - D.so[r])*n);
    at.push_back(D.so[r]*n);
  }
  MPI_Allgatherv(MPI_IN_PLACE, 0, MPI_DATATYPE_NULL, g.data(), num.data(), at.data(),
                 MPI_ATHENA_REAL, MPI_COMM_WORLD);
  for (int q = 0; q < n; ++q) {
    Real x[kLcRanks];
    for (int s = 0; s < D.ts.n; ++s) {x[s] = g[static_cast<size_t>(s)*n + q];}
    h.data()[q] = D.ts(x);
  }
  Kokkos::deep_copy(a[0], h);
#endif
}

//----------------------------------------------------------------------------------------
//! \fn void LcSumRanks
//! \brief all ranks' sums a (the own ones), added as the leaves are, on every rank into
//! a[0]

void LcSumRanks(LcData &D, const std::vector<DvceArray2D<Real>> &a) {
#if MPI_PARALLEL_ENABLED
  if (D.nr == 1) {return;}
  const int nr = D.nr, n = a[0].size();
  auto v = D.rv;
  for (size_t j = 0; j < a.size(); ++j) {
    const int64_t o = static_cast<int64_t>(D.so[D.me] + j)*n;
    const DvceArray1D<Real> y(a[j].data(), n);
    Kokkos::parallel_for("lc_ts0", Kokkos::RangePolicy<DevExeSpace>(0, n),
    KOKKOS_LAMBDA(const int q) {v(o + q) = y(q);});
  }
  std::vector<int64_t> at(nr + 1);
  for (int r = 0; r <= nr; ++r) {at[r] = static_cast<int64_t>(D.so[r])*n;}
  LcAll(v, at, D);
  const DvceArray1D<Real> z(a[0].data(), n);
  const LcSums ts = D.ts;
  Kokkos::parallel_for("lc_ts1", Kokkos::RangePolicy<DevExeSpace>(0, n),
  KOKKOS_LAMBDA(const int q) {
    Real x[kLcRanks];
    for (int s = 0; s < ts.n; ++s) {x[s] = v(static_cast<int64_t>(s)*n + q);}
    z(q) = ts(x);
  });
#endif
}

}  // namespace radvet
