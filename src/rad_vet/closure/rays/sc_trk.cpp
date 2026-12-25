//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_trk.cpp
//! \brief rad_vet/ray_trk: the rays as shared straight tracks through a spherical-polar
//! wedge (periodic phi, any MeshBlock layout, lines over ranks: sc_trk.hpp), in place of the sweep.
//!
//! The discrete E row with them (h: the stage's c dt; V, A: the true volumes and areas,
//! which a cell's crossings sample exactly; <> the mean over them; T the lines' source):
//!   V (E - E^n)/h + sum_f A_f g_f E_donor = V [kP a T^4 - kE E]
//! g_f = the lines' face flux F_f over the donor's told light J' (FaceBracket).  The
//! lines' own balance is sum_f A_f F_f = V <chi_l (T - I)> + V q (J^n - J), so with
//!   J' = <I> - <chi_l (T - S_c)>/chi_c
//! (S_c the cell's own source, the row's) E = J' solves the row: a crossing's source that
//! does not average to S_c is no exchange with the gas (of scattered light it was some
//! 1/kP of it), only ratios are told.  T is the cell's own linear S at every depth (its
//! mean is S_c to the crossings' mean place in the cell).  Its small steps at the faces of
//! opaque cells would spoil the lines' face flux there; those faces are the diffusion
//! branch's (their thin share, TRK_C1, is 0) and take only P = J/3 from the lines
//! The tallied moments and face stresses are taken exact for isotropic light: P = P(I -
//! m) + m P_iso, m the mean light of the cell or face (the sampled set's own second
//! moments are 1/3 to a per cent only); energy fluxes need none of it.
//!
//!  called from: rays/sc_sph_sweep.cpp (ScSweep), rad_vet_closure.cpp (TraceRays),
//!    rad_vet_closure_td.cpp

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <functional>
#include <limits>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "outputs/io_wrapper.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_kirch.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_opacity.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_trk.hpp"
#include "rad_vet/closure/rays/sc_trk_geo.hpp"
#include "rad_vet/closure/rays/sc_trk_box.hpp"
#include "utils/deep_copy_across.hpp"
#include "utils/imex_sdirk2.hpp"
#include "utils/repro_sum.hpp"
#include "utils/scratch_view.hpp"
#include "utils/x1_rows.hpp"

namespace radvet {

namespace {
[[noreturn]] void TrkFatal(const std::string &msg) {
  ScFatalAt(__FILE__, "<rad_vet>/ray_trk: ", msg);
}
template <class V>
void Put(V &d, const char *nm, const std::vector<typename V::non_const_value_type> &h) {
  d = V(std::string(nm), std::max<size_t>(h.size(), 1));
  auto m = Kokkos::create_mirror_view(d);
  for (size_t q = 0; q < h.size(); ++q) {m(q) = h[q];}
  Kokkos::deep_copy(d, m);
}

// a build's phases as Kokkos regions, one after the other (nothing without a tool)
void TrkPhase(const char *s) {
  static bool open = false;
  if (open) {Kokkos::Profiling::popRegion();}
  open = (s != nullptr);
  if (open) {Kokkos::Profiling::pushRegion(s);}
}

// the ranks of one node, np of them one after the other on every node (else all count as one
// node's: one step).  What crosses between nodes goes there once: rank r = np m + l deals with
// the ranks np m' + l of the other nodes, and with those of its own node
int TrkNode(const int nr, const int ask) {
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
    if (ask > 0) {np = ask; lo = me - me % np;}   // (dbg_trk_node)
    int x[3] = {np, -np, (lo != me - me % np || nr % np != 0) ? 1 : 0};
    MPI_Allreduce(MPI_IN_PLACE, x, 3, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if (x[0] != -x[1] || x[2] != 0) {np = nr;}
  }
#endif
  return np;
}

// the leaves over the ranks and the branches of the tree that each rank's make: from its first
// leaf on the widest that begins there and ends inside.  Returns how many sums are open at once
int TrkShare(TrkData &D) {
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
  if (D.ts.n > kTrkRanks) {TrkFatal("ray_trk_leaves: more than 64 sums of the ranks");}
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
  int n = 0, open = 0;   // (this rank's stack, TrkLeaves)
  for (int f = D.lo[D.me]; f < D.lo[D.me+1]; ++f) {
    open = std::max(open, ++n);
    for (int g = f, w = 1; (g & 1) && f + 1 - 2*w >= D.lo[D.me]; g >>= 1, w *= 2) {--n;}
  }
  return open;
}

// n bytes at x to or from rank r
struct TrkMsg {
  char *x;
  int64_t n;
  int r;
  bool in;
};

// the messages of one exchange, in the order both ends name them.  MPI sees one piece of
// memory only, made once: what it has sent from stays mapped on the other ranks after it is
// freed, and lines made anew, or the arena they grow, would leave theirs behind each time.
// They go through its two halves by pieces: while one is under way the piece before is
// taken out and the next one put in
constexpr int64_t kTrkPiece = 1 << 24;   // (bytes of a piece)
int TrkWires(const TrkData &D) {   // (messages at once)
  const int nn = (D.nr + D.np - 1)/D.np;
  return 2*std::max({(D.np - 1)*nn, nn - 1, D.nr - 1});
}
DvceArray1D<Real> TrkWireMem(const TrkData &D) {
  return ScratchView<DvceArray1D<Real>>("trk_wire", 2*TrkWires(D)*kTrkPiece/sizeof(Real));
}

void TrkWire(const std::vector<TrkMsg> &q, const TrkData &D) {
#if MPI_PARALLEL_ENABLED
  if (q.empty()) {return;}
  const int64_t c = kTrkPiece;
  const int ns = TrkWires(D);
  auto w = TrkWireMem(D);
  std::vector<int> at(q.size());   // (one run to several ranks: once)
  int64_t mx = 0;
  int k = 0;
  for (size_t a = 0; a < q.size(); ++a) {
    size_t b = 0;
    while (b < a && (q[a].in || q[b].in || q[b].x != q[a].x || q[b].n != q[a].n)) {++b;}
    at[a] = (b < a) ? at[b] : k++;
    mx = std::max(mx, q[a].n);
  }
  if (k > ns) {TrkFatal("more messages at once than their memory holds");}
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

// every rank's run [o[r], o[r+1]) of a device array to all ranks, in place: to the partners
// on the other nodes, then all that this rank has to the ranks of its node
template <class T>
void TrkAll(const DvceArray1D<T> &a, const std::vector<int64_t> &o, const TrkData &D) {
  std::vector<TrkMsg> q;
  const int nr = o.size() - 1, me = D.me, np = D.np;
  auto run = [&](const int r, const int to, const bool in) {   // r's run, from or to rank to
    q.push_back({reinterpret_cast<char *>(a.data() + o[r]),
                 static_cast<int64_t>((o[r+1] - o[r])*sizeof(T)), to, in});
  };
  const int l = me % np, n0 = me - l;
  for (int r = l; r < nr; r += np) {if (r != me) {run(r, r, true);}}
  for (int r = l; r < nr; r += np) {if (r != me) {run(me, r, false);}}
  TrkWire(q, D);
  q.clear();
  for (int p = 0; p < np; ++p) {
    for (int r = p; r < nr && p != l; r += np) {run(r, n0 + p, true);}
  }
  for (int p = 0; p < np; ++p) {
    for (int r = l; r < nr && p != l; r += np) {run(r, n0 + p, false);}
  }
  TrkWire(q, D);
}

// the ranks' parts of the own cells' tallies in the shells [lo, hi), which no batch adds to any
// more, summed into us[0] (one node, a leaf a rank: TrkEarly): in a stream of its own, so that
// the lines above go on meanwhile
void TrkReduceShells(TrkData &D, const int lo, const int hi) {
#if MPI_PARALLEL_ENABLED
  const int nr = D.nr, me = D.me;
  const int64_t ar = static_cast<int64_t>(D.mp.nx2)*D.mp.nx3;
  auto u = D.us[0];
  auto w = TrkWireMem(D);
  struct Run {int64_t at, n, num;};   // (a MeshBlock's cells there: the first one's place)
  std::vector<std::vector<Run>> run(nr);
  std::vector<int64_t> len(nr, 0);
  for (int r = 0; r < nr; ++r) {
    for (int g = D.rg0[r]; g < D.rg0[r+1]; ++g) {
      const int64_t *b = D.mbh[g].data();   // (first shell, shells, cells before it)
      const int64_t a = std::max<int64_t>(lo, b[0]), e = std::min<int64_t>(hi, b[0] + b[1]);
      if (e <= a) {continue;}
      run[r].push_back({TRK_N*b[2] + (a - b[0])*ar, (e - a)*ar, b[1]*ar});
      len[r] += TRK_N*(e - a)*ar;
    }
  }
  using Pol = Kokkos::RangePolicy<DevExeSpace, Kokkos::IndexType<int64_t>>;
  const DevExeSpace ex = D.ex2;
  int64_t o = (nr - 1)*len[me];   // (what comes in, then what goes out)
  std::vector<int64_t> to(nr, 0);
  for (int r = 0; r < nr; ++r) {
    to[r] = o;
    for (const Run &x : run[r]) {
      if (r == me) {continue;}
      const int64_t q = o, a = x.at, n = x.n, m = x.num;
      Kokkos::parallel_for("trk_reduce_out", Pol(ex, 0, TRK_N*n),
      KOKKOS_LAMBDA(const int64_t t) {w(q + t) = u(a + (t/n)*m + t % n);});
      o += TRK_N*x.n;
    }
  }
  if (o > static_cast<int64_t>(w.size())) {TrkFatal("no room for the tallies on their way");}
  ex.fence();
  std::vector<MPI_Request> rq;
  for (int r = 0, a = 0; r < nr; ++r) {
    if (r == me) {continue;}
    if (len[me] > 0) {
      rq.emplace_back();
      MPI_Irecv(w.data() + (a++)*len[me], len[me], MPI_ATHENA_REAL, r, 7172, MPI_COMM_WORLD,
                &rq.back());
    }
  }
  for (int r = 0; r < nr; ++r) {
    if (r != me && len[r] > 0) {
      rq.emplace_back();
      MPI_Isend(w.data() + to[r], len[r], MPI_ATHENA_REAL, r, 7172, MPI_COMM_WORLD,
                &rq.back());
    }
  }
  MPI_Waitall(rq.size(), rq.data(), MPI_STATUSES_IGNORE);
  const int64_t one = len[me];
  int64_t q = 0;
  for (const Run &x : run[me]) {
    const int64_t a = x.at, n = x.n, m = x.num;
    Kokkos::parallel_for("trk_reduce_in", Pol(ex, 0, TRK_N*n),
    KOKKOS_LAMBDA(const int64_t t) {
      Real &z = u(a + (t/n)*m + t % n);
      Real y[kTrkRanks];
      for (int p = 0; p < nr; ++p) {y[p] = (p == me) ? z : w((p - (p > me))*one + q + t);}
      z = TrkTree(y, nr);
    });
    q += TRK_N*x.n;
  }
  ex.fence();
#endif
}

// merged lines go layer by layer, so a layer's tallies are ready while those above are walked:
// they cross then, and only the last layer's have to be waited for.  How many shells at once
// (0: not here, all cross at the end)
int TrkEarly(const TrkData &D) {
  if (D.nr == 1 || D.np != D.nr || D.ng != D.nr || D.rn.n == 0) {return 0;}
  int64_t m = 1;
  for (int r = 0; r < D.nr; ++r) {
    std::vector<int64_t> n(D.n1, 0);
    for (int g = D.rg0[r]; g < D.rg0[r+1]; ++g) {
      for (int64_t i = 0; i < D.mbh[g][1]; ++i) {m = std::max(m, ++n[D.mbh[g][0] + i]);}
    }
  }
  const int64_t a = m*TRK_N*D.mp.nx2*D.mp.nx3*static_cast<int64_t>(sizeof(Real));
  return 2*TrkWires(D)*kTrkPiece/(2*(D.nr - 1)*a);
}

// the ranks' parts of the own cells' tallies, summed into us[0], in the leaves' tree order:
// this node's ranks sum the cells of rank r on their rank r mod np, then the nodes' sums go
// to rank r.  It goes by runs of D.rp Reals, so that the others' parts need little memory
void TrkReduce(TrkData &D) {
  if (D.nr == 1) {return;}
  if (D.rdo >= 0) {   // (what TrkLeaves has left)
    Kokkos::fence();
    for (int i = D.rdo; i < D.n1; i += D.rst) {
      TrkReduceShells(D, i, std::min(i + D.rst, D.n1));
    }
    D.rdo = -1;
    return;
  }
  const int nr = D.nr, me = D.me, np = D.np, l = me % np, n0 = me - l;
  auto u = D.us[0];
  auto v = D.rv;
  std::vector<TrkMsg> q;
  auto msg = [&](Real *x, const int64_t n, const int r, const bool in) {
    q.push_back({reinterpret_cast<char *>(x), static_cast<int64_t>(n*sizeof(Real)), r, in});
  };
  int64_t t0 = 0, mx = 0;
  int ms = 0;   // (the most sums of a rank)
  for (int r = 0; r < nr; ++r) {
    mx = std::max(mx, TRK_N*(D.rb[r+1] - D.rb[r]));
    ms = std::max(ms, D.so[r+1] - D.so[r]);
  }
  auto at = [&](const int r) {return TRK_N*D.rb[r] + t0;};
  auto num = [&](const int r) {
    return std::min(std::max<int64_t>(TRK_N*(D.rb[r+1] - D.rb[r]) - t0, 0), D.rp);
  };
  // u's run of rank r: the sum of nx ranks' parts, ix of them the own, the others in v from
  // o on, n apart
  auto sum = [&](const int r, const int nx, const int ix, const int64_t o) {
    const int64_t o0 = at(r), n = num(r);
    Kokkos::parallel_for("trk_reduce", Kokkos::RangePolicy<DevExeSpace,
                         Kokkos::IndexType<int64_t>>(0, n),
    KOKKOS_LAMBDA(const int64_t t) {
      Real x[kTrkRanks];
      for (int p = 0; p < nx; ++p) {
        x[p] = (p == ix) ? u(o0 + t) : v(o + (p - (p > ix))*n + t);
      }
      u(o0 + t) = TrkTree(x, nx);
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
          if (r != me && D.so[r] + j < D.so[r+1]) {msg(v.data() + to(D.so[r] + j)*n, n, r, true);}
        }
        for (int r = 0; r < nr; ++r) {
          if (r != me && s0 + j < s1) {msg(D.us[D.at[j]].data() + at(r), num(r), r, false);}
        }
        TrkWire(q, D);
      }
      const TrkSums ts = D.ts;
      Kokkos::Array<Real *, kTrkOpen> own;
      for (int j = 0; j < s1 - s0; ++j) {own[j] = D.us[D.at[j]].data() + o0;}
      Kokkos::parallel_for("trk_reduce", Kokkos::RangePolicy<DevExeSpace,
                           Kokkos::IndexType<int64_t>>(0, n),
      KOKKOS_LAMBDA(const int64_t t) {
        Real x[kTrkRanks];
        for (int s = 0; s < ts.n; ++s) {
          x[s] = (s < s0) ? v(s*n + t) : (s < s1) ? own[s-s0][t] : v((s - (s1 - s0))*n + t);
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
      TrkWire(q, D);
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
      TrkWire(q, D);
      sum(me, nr/np, me/np, 0);
    }
  }
}

// a small array's parts of all ranks, summed on every rank
// (a: the own sums'; the whole one into the first)
void TrkTreeHost(const TrkData &D, const std::vector<DvceArray2D<Real>> &a) {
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
    Real x[kTrkRanks];
    for (int s = 0; s < D.ts.n; ++s) {x[s] = g[static_cast<size_t>(s)*n + q];}
    h.data()[q] = D.ts(x);
  }
  Kokkos::deep_copy(a[0], h);
#endif
}

// x1 mirrors: a line enters with the light that left the same surface cell towards the
// mirrored direction ((mu, -t) beside its own (mu, t) outwards), here the mean of the
// three nearest exits.  Inner face: the line of the same p, psi + pi, exactly.  A periodic
// x1: with the light that left the same cell of the other end in its own direction (of its
// twin, so what leaves an end enters at the other to round-off)
void TrkMirrors(TrkData &D, const std::vector<trk::Line> &ln) {   // (all ranks' lines)
  if (!D.mir[0] && !D.mir[1]) {return;}
  const int nl = ln.size(), n3 = D.n3;
  D.eo = DvceArray2D<TrkReal>("trk_eo", 2*nl, 4*n3);
  D.ei = DvceArray2D<TrkReal>("trk_ei", 2*nl, 4*n3);
  D.mw = DvceArray2D<TrkReal>("trk_mw", 2*nl, 3);
  D.ms = DvceArray2D<int>("trk_ms", 2*nl, 3);
  D.md = DvceArray2D<int>("trk_md", 2*nl, 3);
  auto mw = Kokkos::create_mirror_view(D.mw);
  auto ms = Kokkos::create_mirror_view(D.ms), md = Kokkos::create_mirror_view(D.md);
  std::vector<std::vector<int>> at(D.nct + D.nc);   // the ends in a surface cell's slot
  for (int e = 0; e < 2*nl; ++e) {
    const bool in = (e % 2 == 0 && ln[e/2].core);
    const int *c = ln[e/2].e[e % 2];
    at[(in ? 0 : D.nct) + D.hs[c[0]].c0 + c[1]].push_back(e);
  }
  for (size_t x = 0; x < at.size(); ++x) {
    // (the cells whose exits feed cell x's ends; way: the exit's lateral direction, turned)
    const int nc0 = D.hs[D.n1-1].c0, up = D.nct + nc0;
    if (D.per && static_cast<int>(x) >= D.nct && static_cast<int>(x) < up) {continue;}
    const auto &v = at[!D.per ? x : (static_cast<int>(x) < D.nct ? x + up : x - up)];
    const double way = D.per ? -1.0 : 1.0;
    for (int e : at[x]) {
      const double *u = ln[e/2].ue[e % 2];
      int b[3] = {e, e, e};
      double d[3] = {1.0e300, 1.0e300, 1.0e300};
      for (int o : v) {
        const double *w = ln[o/2].ue[o % 2];
        double q = SQR(w[0] - way*u[0]) + SQR(w[1] + u[1]) + SQR(w[2] + u[2]);
        int c = o;
        for (int a = 0; a < 3; ++a) {
          if (q < d[a]) {std::swap(q, d[a]); std::swap(c, b[a]);}
        }
      }
      double sw = 0.0, g[3];
      for (int a = 0; a < 3; ++a) {
        g[a] = (d[a] < 1.0e299) ? ln[b[a]/2].wd/(d[a] + 1.0e-14) : 0.0;
        sw += g[a];
      }
      for (int a = 0; a < 3; ++a) {
        mw(e,a) = g[a]/sw;
        ms(e,a) = b[a];
        const int x = ln[e/2].e[e % 2][2], y = ln[b[a]/2].e[b[a] % 2][2];
        if (D.ce.g == TRK_CART) {
          const int l3 = D.ce.l3, l2 = n3/l3, m = (1 << trk::kBoxBits) - 1;
          md(e,a) = ((((x >> trk::kBoxBits) - (y >> trk::kBoxBits) + l2) % l2) << trk::kBoxBits) |
                    (((x & m) - (y & m) + l3) % l3);
          continue;
        }
        md(e,a) = (D.ce.g == TRK_CS) ? trk::MeshCs::Lanes().div[x][y] : ((x - y) % n3 + n3) % n3;
      }
    }
  }
  Kokkos::deep_copy(D.mw, mw); Kokkos::deep_copy(D.ms, ms); Kokkos::deep_copy(D.md, md);
}

// the mirrors' entering light from the last pass's exits; its largest change
Real TrkTurn(TrkData &D, const bool first) {
  auto eo = D.eo, ei = D.ei, mw = D.mw;
  auto ms = D.ms, md = D.md;
  const TrkCells ce = D.ce;
  const int n3 = D.n3;
  Real dm = 0.0, vm = 0.0;
  if (D.nr > 1) {   // (the ends of all lines)
    std::vector<int64_t> o;
    for (int l : D.lr) {o.push_back(static_cast<int64_t>(8*l)*n3);}
    TrkAll(DvceArray1D<TrkReal>(eo.data(), eo.size()), o, D);
  }
  const int e0 = 2*D.lr[D.me];
  Kokkos::parallel_reduce("trk_turn", Kokkos::RangePolicy<DevExeSpace>(e0*n3,
                          (e0 + 2*D.nl)*n3),
  KOKKOS_LAMBDA(const int t, Real &d, Real &v) {
    const int e = t/n3, a = t % n3;
    TrkReal x = 0.0;
    for (int b = 0; b < 3; ++b) {x += mw(e,b)*eo(ms(e,b),ce.Lane(a, md(e,b)));}
    d = fmax(d, first ? fabs(x) : fabs(x - ei(e,a)));
    v = fmax(v, fabs(x));
    ei(e,a) = x;
    for (int q = 1; q < 4; ++q) {   // (its pasts and lag go with it)
      x = 0.0;
      for (int b = 0; b < 3; ++b) {x += mw(e,b)*eo(ms(e,b),q*n3+ce.Lane(a, md(e,b)));}
      ei(e,q*n3+a) = x;
    }
  }, Kokkos::Max<Real>(dm), Kokkos::Max<Real>(vm));
#if MPI_PARALLEL_ENABLED
  if (D.nr > 1) {
    Real x[2] = {dm, vm};
    MPI_Allreduce(MPI_IN_PLACE, x, 2, MPI_ATHENA_REAL, MPI_MAX, MPI_COMM_WORLD);
    dm = x[0]; vm = x[1];
  }
#endif
  return (vm > 0.0) ? dm/vm : 0.0;
}
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void TrkSumRanks
//! \brief all ranks' sums a (the own ones), added as the leaves are, on every rank into a[0]

void TrkSumRanks(TrkData &D, const std::vector<DvceArray2D<Real>> &a) {
#if MPI_PARALLEL_ENABLED
  if (D.nr == 1) {return;}
  const int nr = D.nr, n = a[0].size();
  auto v = D.rv;
  for (size_t j = 0; j < a.size(); ++j) {
    const int64_t o = static_cast<int64_t>(D.so[D.me] + j)*n;
    const DvceArray1D<Real> y(a[j].data(), n);
    Kokkos::parallel_for("trk_ts0", Kokkos::RangePolicy<DevExeSpace>(0, n),
    KOKKOS_LAMBDA(const int q) {v(o + q) = y(q);});
  }
  std::vector<int64_t> at(nr + 1);
  for (int r = 0; r <= nr; ++r) {at[r] = static_cast<int64_t>(D.so[r])*n;}
  TrkAll(v, at, D);
  const DvceArray1D<Real> z(a[0].data(), n);
  const TrkSums ts = D.ts;
  Kokkos::parallel_for("trk_ts1", Kokkos::RangePolicy<DevExeSpace>(0, n),
  KOKKOS_LAMBDA(const int q) {
    Real x[kTrkRanks];
    for (int s = 0; s < ts.n; ++s) {x[s] = v(static_cast<int64_t>(s)*n + q);}
    z(q) = ts(x);
  });
#endif
}

//----------------------------------------------------------------------------------------
//! \fn void TrkPorts
//! \brief the merged lines' starts and the ends of lines that meet there (TrkRungs); all: the
//! lines leaf by leaf, leaf f's from lf[f] on; tn: an own line's two ends, 1 where the way in
//! begins with the cell it turns in

void TrkPorts(TrkData &D, const trk::Rungs &g, const std::vector<trk::Line> &all,
              const std::vector<int> &lf, const std::vector<char> &tn) {
  TrkRungs &N = D.rn;
  N = TrkRungs();
  if (g.f0 < 0) {return;}
  const int ng = D.ng, nr = D.nr, l0 = D.lo[D.me], nf = D.lo[D.me+1] - l0;
  const int nl = D.nl, la = D.lr[D.me];
  if (ng > kTrkRanks) {TrkFatal("ray_trk_merge: at most 64 leaves");}
  size_t ni = 0;
  for (auto &l : all) {ni = std::max<size_t>(ni, l.id + 1);}
  std::vector<int> port(ni, -1), c;
  std::vector<TrkReal> w, lw;
  N.p = {0}; N.m = {0}; N.t = {0};
  std::vector<int> r, dk, tl;
  std::vector<TrkEnd> e(2*static_cast<size_t>(nl), TrkEnd{-1, 0, 0});
  for (int k = g.f0; k < D.n1; ++k) {
    if (!g.on[k]) {continue;}
    const int p0 = c.size();
    N.k.push_back(k);
    for (int f = 0, a = 0; f <= ng; ++f) {
      N.f.push_back(static_cast<int>(c.size()) - p0);
      if (f == D.lo[a]) {N.o.push_back(c.size() - p0); ++a;}
      for (int l = (f < ng) ? lf[f] : 0; f < ng && l < lf[f+1]; ++l) {
        const trk::Line &q = all[l];
        if (q.core < 2 || q.c0[0] != k) {continue;}
        port[q.id] = c.size();
        if (l >= la && l < la + nl) {
          e[2*static_cast<size_t>(l-la)] = {static_cast<int>(c.size()), 0, -1};
        }
        c.push_back(D.hs[k].c0 + q.e[0][1]);
        w.push_back(q.wd/D.w);
      }
    }
    N.p.push_back(c.size());
    N.mp = std::max(N.mp, N.p.back() - p0);
    const int64_t *o = &N.o[N.o.size() - (nr + 1)];
    N.mo = std::max(N.mo, static_cast<int>(o[D.me+1] - o[D.me]));
    // the own ends that meet here: leaf by leaf, port by port, in the lines' order
    const int np = N.p.back() - p0;
    for (int f = 0; f < nf; ++f) {
      std::vector<std::vector<std::array<int, 2>>> at(np);
      for (int l = lf[l0+f]; l < lf[l0+f+1]; ++l) {
        for (int d = 0; d < 2; ++d) {
          const int t = all[l].to[d];
          if (t >= 0 && all[l].e[d][0] == k - 1) {at[port[t]-p0].push_back({l, d});}
        }
      }
      for (int p = 0; p < np; ++p) {
        r.push_back(lw.size());
        for (auto &x : at[p]) {
          const trk::Line &q = all[x[0]];
          e[2*static_cast<size_t>(x[0]-la) + x[1]] = {p0 + p, q.e[x[1]][2],
                                                      static_cast<int>(lw.size())};
          const int z = 2*(x[0] - la) + x[1];
          if (tn[z]) {tl.push_back(z);}
          dk.push_back(q.e[x[1]][2]);
          lw.push_back(q.wd/D.w);
        }
      }
    }
    N.m.push_back(lw.size());
    N.t.push_back(tl.size());
    N.mr = std::max(N.mr, N.m[N.m.size()-1] - N.m[N.m.size()-2]);
  }
  r.push_back(lw.size());
  N.n = N.k.size();
  Put(N.c, "trk_pc_", c); Put(N.w, "trk_pw", w); Put(N.e, "trk_pe", e); Put(N.r, "trk_pr", r);
  Put(N.dk, "trk_pdk", dk); Put(N.lw, "trk_plw", lw); Put(N.tl, "trk_ptl", tl);
}

//----------------------------------------------------------------------------------------
//! \fn void TrkPassOn
//! \brief the light at rung q on its way: down to every rank (go = 0), or up, from the own ends
//! through the leaves' sums to the own ports, w I/w'.  All of it is I - S of the port's cell;
//! td: beside it what it is above the past states' light, and the lag (TrkPort), as they are

template <int G, bool TD>
void TrkPassUp(TrkData &D, const int q) {
  const TrkRungs &N = D.rn;
  const int n3 = D.n3, nr = D.nr, me = D.me, l0 = D.lo[me], nf = D.lo[me+1] - l0, ng = D.ng;
  const int np = N.p[q+1] - N.p[q], p0 = N.p[q], m0 = N.m[q];
  const int64_t *o = &N.o[q*(nr + 1)];
  const TrkPort x(N.x.data(), n3, TD);
  const int64_t l = x.l;
  auto r = N.r, dk = N.dk;
  auto lw = N.lw;
  auto w = N.w;
  const TrkStep<G> st = TrkLaneStep<G>(D);
  const int64_t up = N.Up(1), sm = N.Sum(1), al = N.All(nf, 1);   // (rows)
  // (the leaves' sums for rank a's ports: nf runs of them from nf o[a] on)
  auto rk = Kokkos::View<int *, DevMemSpace>("trk_ro_", nr + 1);
  auto rh = Kokkos::create_mirror_view(rk);
  for (int a = 0; a <= nr; ++a) {rh(a) = o[a];}
  Kokkos::deep_copy(rk, rh);
  const int64_t r0 = static_cast<int64_t>(p0)*nf;
  Kokkos::parallel_for("trk_rung_sum", Kokkos::RangePolicy<DevExeSpace,
                       Kokkos::IndexType<int64_t>>(0, static_cast<int64_t>(np)*n3),
  KOKKOS_LAMBDA(const int64_t t) {
    const int p = t/n3, a = t % n3;
    int b = 0;
    while (rk(b+1) <= p) {++b;}
    for (int f = 0; f < nf; ++f) {
      Real s = 0.0;
      Real v[3] = {0.0, 0.0, 0.0};
      const int64_t y = r0 + static_cast<int64_t>(f)*np + p;
      for (int e = r(y); e < r(y+1); ++e) {
        const int k = st.From(a, dk(e));
        s += lw(e)*x.D(e - m0, k);
        if constexpr (TD) {for (int c = 0; c < 3; ++c) {v[c] += lw(e)*x.F(e - m0, c, k);}}
      }
      const int64_t to = sm + static_cast<int64_t>(nf)*rk(b) + f*(rk(b+1) - rk(b)) + p - rk(b);
      x.D(to, a) = s;
      if constexpr (TD) {for (int c = 0; c < 3; ++c) {x.F(to, c, a) = static_cast<float>(v[c]);}}
    }
  });
  const int64_t mo = o[me+1] - o[me];
  std::vector<TrkMsg> q_;
  for (int a = 0; a < nr; ++a) {
    if (a != me) {
      q_.push_back({reinterpret_cast<char *>(x.x + (al + D.lo[a]*mo)*l),
                    static_cast<int64_t>((D.lo[a+1] - D.lo[a])*mo*l*sizeof(Real)), a, true});
    }
  }
  for (int a = 0; a < nr; ++a) {
    if (a != me) {
      q_.push_back({reinterpret_cast<char *>(x.x + (sm + nf*o[a])*l),
                    static_cast<int64_t>(nf*(o[a+1] - o[a])*l*sizeof(Real)), a, false});
    }
  }
  TrkWire(q_, D);
  const int64_t mine = sm + nf*o[me], pm = p0 + o[me];
  Kokkos::parallel_for("trk_rung_up", Kokkos::RangePolicy<DevExeSpace,
                       Kokkos::IndexType<int64_t>>(0, mo*n3),
  KOKKOS_LAMBDA(const int64_t t) {
    const int64_t p = t/n3;
    const int k = t % n3;
    Real y[kTrkRanks];
    auto from = [&](const int f) {
      return ((f >= l0 && f < l0 + nf) ? mine + (f - l0)*mo : al + f*mo) + p;
    };
    for (int f = 0; f < ng; ++f) {y[f] = x.D(from(f), k);}
    x.D(up + p, k) = TrkTree(y, ng)/w(pm + p);
    if constexpr (TD) {
      for (int c = 0; c < 3; ++c) {
        for (int f = 0; f < ng; ++f) {y[f] = x.F(from(f), c, k);}
        x.F(up + p, c, k) = static_cast<float>(TrkTree(y, ng)/w(pm + p));
      }
    }
  });
}

// the light down for the tangents of TrkRungs::tl
template <int G, bool TD>
void TrkPassTurn(TrkData &D, const int q) {
  const TrkRungs &N = D.rn;
  const int n3 = D.n3, t0 = N.t[q];
  const int64_t x0 = N.Dn(q, 1) - N.p[q];
  const TrkStep<G> st = TrkLaneStep<G>(D);
  const TrkPort x(N.x.data(), n3, TD);
  auto tl = N.tl, c = N.c;
  auto e = N.e;
  auto co = D.co;
  auto s = D.st;
  auto sr = D.sr, se = D.se;
  Kokkos::parallel_for("trk_rung_turn", Kokkos::RangePolicy<DevExeSpace>(0, (N.t[q+1] - t0)*n3),
  KOKKOS_LAMBDA(const int t) {
    (void) sr; (void) se;
    const int y = tl(t0 + t/n3), a = t % n3;
    const TrkEnd z = e(y);
    const int k = st.To(a, z.dk);
    const size_t sl = static_cast<size_t>(y)*n3 + a;
    s(sl) = TrkCell{x.D(x0 + z.g, k), co(static_cast<int64_t>(c(z.g))*n3 + k).s};
    if constexpr (TD) {   // (and a stretch that begins)
      sr(2*sl) = x.F(x0 + z.g, 0, k);
      sr(2*sl+1) = x.F(x0 + z.g, 1, k);
      se(3*sl) = x.F(x0 + z.g, 2, k);
      se(3*sl+1) = se(3*sl+2) = 0.0f;
    }
  });
}

template <bool TD>
void TrkPassOn(TrkData &D, const int q, const bool go) {
  const TrkRungs &N = D.rn;
  if (go) {
    if (D.ce.g == TRK_CS) {TrkPassUp<TRK_CS, TD>(D, q);} else {TrkPassUp<TRK_SP, TD>(D, q);}
    return;
  }
  if (D.nr > 1) {
    const int64_t l = TrkPort::Row(D.n3, TD);
    std::vector<int64_t> o(D.nr + 1);
    for (int r = 0; r <= D.nr; ++r) {o[r] = N.o[q*(D.nr + 1) + r]*l;}
    TrkAll(DvceArray1D<Real>(N.x.data() + N.Dn(q, l), o[D.nr]), o, D);
  }
  if (D.ce.g == TRK_CS) {TrkPassTurn<TRK_CS, TD>(D, q);} else {TrkPassTurn<TRK_SP, TD>(D, q);}
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkBoxSet
//! \brief a Cartesian mesh's lines from the one angle: as far apart in azimuth as in mu

void RadiationVet::TrkBoxSet() {
  if (trk_ncn) {return;}
  trk_set[1] = 4*std::max(1, static_cast<int>(std::ceil(0.5*M_PI/trk_ang - 1.0e-9)));
  trk_set[0] = trk_set[1]/4;
}

// the beams (ImplBeamInit) on the lines of their directions: the light a line starts with,
// from the share of its first cell's bottom face inside the beam's x2 patch
void TrkBeams(TrkData &D, const std::vector<trk::Line> &ln, const Mesh *pm,
              const std::vector<std::array<Real, 4>> &bt, const int per) {   // (per: lines a direction)
  if (bt.empty()) {return;}
  const int nl = D.lr[D.me+1] - D.lr[D.me], n3 = D.n3, la = D.lr[D.me];
  const int f = pm->LayF(0);
  D.bm = DvceArray2D<TrkReal>("trk_bm", nl, n3);
  auto bm = D.bm;
  auto s0 = D.s0;
  auto sg = D.sg;
  const TrkCells ce = D.ce;
  const TrkStep<TRK_CART> st = TrkLaneStep<TRK_CART>(D);
  const Real xa = pm->mesh_size.x2min, dx = (pm->mesh_size.x2max - xa)/(pm->mesh_indcs.nx2/f);
  for (const auto &b : bt) {
    std::vector<int> on(nl);
    for (int l = 0; l < nl; ++l) {on[l] = (ln[la+l].id/per == static_cast<int>(b[0]));}
    DvceArray1D<int> o;
    Put(o, "trk_bmo", on);
    const Real in = b[1], y0 = b[2], y1 = b[3];
    par_for("trk_beam", DevExeSpace(), 0, nl - 1, 0, n3 - 1,
    KOKKOS_LAMBDA(const int l, const int a) {
      if (!o(l)) {return;}
      const TrkSeg g = sg(s0(l));
      const int64_t t = static_cast<int64_t>(g.c)*n3 + st.To(a, g.dk);
      if (ce.Off(ce.Pos(t))) {return;}
      const Real ya = xa + ce.Mesh(t).j*dx, yb = ya + dx;
      bm(l,a) += in*fmax(fmin(yb, y1) - fmax(ya, y0), 0.0)/dx;
    });
  }
}

//----------------------------------------------------------------------------------------
//! \fn Real RadiationVet::TrkColumn
//! \brief a sphere of one cell along x3: the width in phi of the column that the lines cross
//! (through its phi faces they go on in it): a whole part of the cell's, about as wide as
//! the cell is along theta.  In the whole width a line's direction, held in the frame of the
//! cell's centre, would turn against the radius by up to half of it

Real RadiationVet::TrkColumn() const {
  const auto &m = pmy_pack->pmesh->mesh_size;
  const Real w = m.x3max - m.x3min;
  const Real d = (m.x2max - m.x2min)/pmy_pack->pmesh->mesh_indcs.nx2;
  return w/std::max(1L, std::lround(w/d));
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkSetup
//! \brief the lines of the global mesh from shell i0 up and the tables of the own ones.
//! i0: ray_cut_pad shells under the ray cut, so that it can move; none below it
//! is walked.  i0 < 0: the restart file's, else chosen here

void RadiationVet::TrkSetup(int i0) {
  Mesh *pm = pmy_pack->pmesh;
  auto &id = pm->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack;
  const bool cub = pm->use_cubed_sphere, box = (vgd_slab == 1);
  const bool flat = !cub && !pm->three_d;   // (one cell along x3)
  if (!cub && !box &&
      (!pm->use_spherical_polar || !pm->multi_d || pm->use_grid_stretch_theta)) {
    TrkFatal("the cubed sphere, a spherical-polar wedge with uniform theta or a "
             "Cartesian mesh");
  }
  if (cub && pm->mesh_indcs.nx2 != pm->mesh_indcs.nx3) {TrkFatal("square panels only");}
  for (auto f : {BoundaryFace::inner_x3, BoundaryFace::outer_x3}) {
    if (cub || box || flat) {break;}   // (flat: a line through a phi face goes on in its cell)
    if (pm->mesh_bcs[f] != BoundaryFlag::periodic) {TrkFatal("periodic x3 only");}
  }
  // the theta ends: periodic, a mirror (a line goes on in the same cell with u_theta
  // turned) or the pole (a line passes the axis into the cells across it)
  int wt[2] = {0, 0};
  for (int e = 0; e < 2 && !cub && !box; ++e) {
    const auto f = pm->mesh_bcs[e ? BoundaryFace::outer_x2 : BoundaryFace::inner_x2];
    wt[e] = (f == BoundaryFlag::periodic) ? 0 : ((f == BoundaryFlag::reflect) ? 1 :
            ((f == BoundaryFlag::polar) ? 2 : -1));
    if (wt[e] < 0) {TrkFatal("periodic, reflecting or polar x2 only");}
    if (wt[e] == 2 && (pm->mesh_indcs.nx3 % 2 != 0 ||
        fabs(pm->mesh_size.x3max - pm->mesh_size.x3min - 2.0*M_PI) > 1.0e-9)) {
      TrkFatal("a pole: an even number of cells over 2 pi in x3 only");
    }
  }
  if (ibm_n > 0 && !box) {TrkFatal("beams at the x1 faces of a Cartesian mesh only");}
  // TEST TRK_REF=n (16; 0: none), with TRK_ONE: the shell-mean star's light by lines of its own,
  // a tangent family at every shell in 1 of n columns, one lane (TrkData::mr)
  std::shared_ptr<TrkData> ref;
  Real rhin[2] = {0.0, 0.0};
  const int nref = (std::getenv("TRK_REF") != nullptr) ? atoi(std::getenv("TRK_REF")) : 16;
  if (std::getenv("TRK_ONE") != nullptr && nref > 0 && trk_shell && !box && !trk_ref) {
    if (trk_set0[0] < 0) {trk_set0[0] = trk_set[0]; trk_set0[1] = trk_set[1];}
    trk_ref = true;
    TrkSetup(i0);
    trk_ref = false;
    i0 = trk->i0;
    ref = trk->mn;
    ref->kt = trk->kt;   // (its first sum's memory)
    // (in this star's own units of a line's weight, made up for below)
    for (int e = 0; e < 2; ++e) {rhin[e] = trk->hin[e]*ref->w;}
    trk = nullptr;
  }
  trk = std::make_shared<TrkData>();
  TrkData &D = *trk;
  auto &mi = pm->mesh_indcs;
  if (i0 < 0) {i0 = (vgd_tdb0_rst >= 0) ? vgd_tdb0_rst : TrkBase();}
  if (cln_rcut_on) {   // (a restart has the same lines)
    vgd_tdb0_rst = i0;
    pin_rcut_->SetInteger("rad_vet", "ray_td_base", i0);
  }
  D.i0 = trk_i0 = i0;
  if (trk_i00 < 0) {trk_i00 = i0;}
  const int nsh = pm->layered ? pm->lay_nrow*id.nx1 : mi.nx1;   // the mesh's shells
  const int n1 = nsh - i0, n2 = mi.nx2, n3f = mi.nx3*pm->npanels;   // (its finest cells)
  int fm = 1;   // the coarsest layer (of the whole mesh: the same lanes for any i0)
  for (int r = 0; r < nsh/id.nx1; ++r) {fm = std::max(fm, pm->LayF(r));}
  if (flat && !box && fm > 1) {TrkFatal("no layers on a sphere of one cell along x3");}
  // (Cartesian: the finest layer's cells, open sides)
  trk::MeshBox Mb;
  Mb.n1 = n1; Mb.n[0] = n2; Mb.n[1] = n3f; Mb.m = fm;
  Mb.open[0] = vet_x2open; Mb.open[1] = vet_x3open;
  auto f3 = [&](const int f) {return flat ? 1 : f;};   // (x3 of one cell: no layers there)
  const int l3 = box ? Mb.Lanes(1) : 1;
  const int n3 = cub ? 24 : (box ? Mb.Lanes(0)*l3 : n3f/fm);   // (lanes)
  if (box && std::max(Mb.Lanes(0), l3) >= (1 << trk::kBoxBits)) {
    TrkFatal("fewer than 4096 cells of the coarsest layer along x2 and x3");
  }
  if (cub && (n2/fm) % 2 != 0) {TrkFatal("an even number of cells along a panel's edge");}
  D.n1 = n1; D.n3 = n3;
  D.nr = global_variable::nranks; D.me = global_variable::my_rank;
  D.ng = trk_leaves;
  if (D.ng < 1 || (D.ng & (D.ng - 1)) != 0 || D.nr > D.ng) {
    TrkFatal("ray_trk_leaves a power of two, not less than the " + std::to_string(D.nr) +
             " ranks");
  }
  const int nop = TrkShare(D);
  // (a node's ranks' sums are a branch of the tree where the ranks are a power of two)
  D.np = ((D.nr & (D.nr - 1)) == 0) ? TrkNode(D.nr, trk_node) : D.nr;
  D.ce.g = cub ? TRK_CS : (box ? TRK_CART : TRK_SP);
  D.ce.l3 = l3; D.ce.flat = flat;
  for (int d = 0; d < 2; ++d) {D.ce.op[d] = box && Mb.open[d];}
  D.ce.w[0] = wt[0]; D.ce.w[1] = wt[1];
  D.rf.assign(D.n1 + 1, 0.0);
  D.tf.assign(n2 + 1, 0.0);
  auto &ms = pm->mesh_size;
  // the MeshBlocks of all ranks: where their cells are
  TrkMap &P = D.mp;
  P.nx1 = id.nx1; P.nx2 = id.nx2; P.nx3 = id.nx3; P.i0 = i0;
  P.row = DvceArray2D<int>("trk_grow", nsh/id.nx1, 2);
  P.g0 = pmy_pack->gids; P.g1 = P.g0 + nmb;
  P.gid = DvceArray1D<int>("trk_gid", pm->nmb_total);
  P.org = DvceArray2D<int>("trk_gorg", pm->nmb_total, 4);
  P.base = DvceArray1D<int64_t>("trk_base", pm->nmb_total + 1);
  D.org = DvceArray2D<int>("trk_org", nmb, 5);
  {
    auto gh = Kokkos::create_mirror_view(P.gid);
    auto go = Kokkos::create_mirror_view(P.org);
    auto bh = Kokkos::create_mirror_view(P.base);
    auto oh = Kokkos::create_mirror_view(D.org);
    auto rh = Kokkos::create_mirror_view(P.row);
    for (int r = 0, a = 0; r < nsh/id.nx1; ++r) {
      const int f = pm->LayF(r);
      rh(r,0) = a;
      rh(r,1) = n2/f/id.nx2;
      a += rh(r,1)*(n3f/f3(f)/id.nx3);
    }
    Kokkos::deep_copy(P.row, rh);
    P.dv = DvceArray2D<int>("trk_gdv", 3, std::max({n1, n2, n3f}));
    auto dh = Kokkos::create_mirror_view(P.dv);
    for (int q = 0; q < static_cast<int>(dh.extent(1)); ++q) {
      dh(0,q) = std::min((q + i0)/id.nx1, nsh/id.nx1 - 1);
      dh(1,q) = q/id.nx2;
      dh(2,q) = q/id.nx3;
    }
    Kokkos::deep_copy(P.dv, dh);
    bh(0) = 0;
    for (int g = 0; g < pm->nmb_total; ++g) {
      auto &l = pm->lloc_eachmb[g];
      // (cs: the panels one after the other along x3)
      const int l3 = l.lx3 + (cub ? l.panel*(mi.nx3/pm->LayF(l.lx1)/id.nx3) : 0);
      gh(rh(l.lx1,0) + l3*rh(l.lx1,1) + l.lx2) = g;
      const int a = l.lx1*id.nx1 - i0;
      go(g,0) = std::max(a, 0);
      go(g,1) = l.lx2*id.nx2;
      go(g,2) = l3*id.nx3;
      go(g,3) = std::max(a + id.nx1 - go(g,0), 0);
      bh(g+1) = bh(g) + static_cast<int64_t>(go(g,3))*id.nx2*id.nx3;
      if (g >= P.g0 && g < P.g1) {
        oh(g-P.g0,0) = a; oh(g-P.g0,1) = go(g,1); oh(g-P.g0,2) = go(g,2);
        oh(g-P.g0,3) = n2/pm->LayF(l.lx1); oh(g-P.g0,4) = n3f/f3(pm->LayF(l.lx1));
      }
    }
    Kokkos::deep_copy(P.gid, gh); Kokkos::deep_copy(P.org, go);
    Kokkos::deep_copy(P.base, bh); Kokkos::deep_copy(D.org, oh);
    for (int r = 0; r < D.nr; ++r) {
      D.rb.push_back(bh(pm->gids_eachrank[r]));
      D.rg0.push_back(pm->gids_eachrank[r]);
    }
    D.rg0.push_back(pm->nmb_total);
    for (int g = 0; g < pm->nmb_total; ++g) {D.mbh.push_back({go(g,0), go(g,3), bh(g)});}
    if (D.nr > 1) {D.ex2 = Kokkos::Experimental::partition_space(DevExeSpace(), 1)[0];}
    D.rb.push_back(bh(pm->nmb_total));
  }
  // the radial faces of all shells (each from the one MeshBlock that names it first)
  std::vector<Real> rfa;
  {
    std::vector<Real> x(nsh + 1, -std::numeric_limits<Real>::max());
    auto xf = Kokkos::create_mirror_view_and_copy(HostMemSpace(),
                                                  box ? vgd_sx1f : pmy_pack->pcoord->xx1f);
    for (int m = 0; m < nmb; ++m) {
      const int a = pm->lloc_eachmb[P.g0 + m].lx1*id.nx1;
      for (int i = 0; i <= id.nx1; ++i) {
        x[a+i] = std::max(x[a+i], static_cast<Real>(xf(m, id.is + i)));
      }
    }
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, x.data(), nsh + 1, MPI_ATHENA_REAL, MPI_MAX,
                  MPI_COMM_WORLD);
#endif
    for (int i = 0; i <= D.n1; ++i) {D.rf[i] = x[i0 + i];}
    rfa.assign(x.begin(), x.end());
  }
  // the ladder: the faces nearest to r_top cos(ang)^(2 n), each between two shells of one
  // layer.  Lines merge at them (ray_trk_merge) from the lowest active one (trk_rung) on
  trk::Rungs rg;
  if (!box && (TrkPhoto() || cln_rcut_on) && trk_faces.empty()) {
    auto same = [&](const int i) {return pm->LayF((i - 1)/id.nx1) == pm->LayF(i/id.nx1);};
    for (int n = 1; ; ++n) {
      const Real r = rfa[nsh]*pow(cos(trk_ang), 2*n);
      if (r < rfa[0]) {break;}
      int i = std::lower_bound(rfa.begin(), rfa.end(), r) - rfa.begin();
      if (i > 0 && r - rfa[i-1] < rfa[i] - r) {--i;}
      while (i > 0 && i < nsh && !same(i)) {++i;}
      if (i > 0 && i < nsh && (trk_faces.empty() || i < trk_faces.front())) {
        trk_faces.insert(trk_faces.begin(), i);
      }
    }
  }
  if (TrkPhoto() && trk_rung < -1) {TrkRungStart(rfa);}
  D.rung = trk_rung;
  if (TrkPhoto()) {
    if (trk_rungl > -2) {D.rung = trk_rungl;}
    trk_rungl = -2;
    pin_trk_->SetInteger("rad_vet", "ray_trk_rung_line", D.rung);
  }
  // under a ray cut the core lines hang on a face of the ladder above the base, so that a
  // moved base draws no line anew until it passes a rung (trk::Rungs).  It is the next one
  // up and of the base alone: lines that depended on where the base was before gave another
  // answer at the same base (4e-4 of E in dt_retry's cut_pad)
  rg.base = i0;
  // TEST TRK_BAL, TRK_COL: trk::Rungs' bal and col (a power of 2)
  rg.bal = (std::getenv("TRK_BAL") != nullptr);
  rg.col = (std::getenv("TRK_COL") != nullptr) ? std::max(1, atoi(std::getenv("TRK_COL"))) : 1;
  rg.ccol = (std::getenv("TRK_CCOL") != nullptr) ? std::max(1, atoi(std::getenv("TRK_CCOL"))) : 1;
  // TEST TRK_ONE=fam,nc,npsi,nta: one set for every column: trk::Rungs' fam and mix, the lines' counts
  int one[4] = {0, 0, 0, 0};
  if (trk_ref) {
    trk_set[0] = trk_set0[0]; trk_set[1] = trk_set0[1];
    rg.col = rg.ccol = nref;
    while (rg.col > 1 && (n2/fm) % rg.col != 0) {rg.col = rg.ccol = rg.col/2;}
  } else if (std::getenv("TRK_ONE") != nullptr && !box) {   // (a box: TrkBoxSet)
    if (std::sscanf(std::getenv("TRK_ONE"), "%d,%d,%d,%d", one, one+1, one+2, one+3) != 4) {TrkFatal("TRK_ONE");}
    rg.fam = one[0]; rg.mix = 1;
    rg.band = (std::getenv("TRK_BAND") == nullptr || atoi(std::getenv("TRK_BAND")) != 0);
    if (rg.fam == 0) {   // (0: by the angle)
      rg.fam = -1;
      rg.fd = SQR(trk_ang)/8.0;
      // (TEST TRK_CKA: the whole ladder so many times coarser, the edge as its light asks)
      if (std::getenv("TRK_CKA") != nullptr) {rg.fd *= atof(std::getenv("TRK_CKA"));}
      // the star's edge finer (trk::Edges; TEST TRK_DI: the largest error of J, 0: none)
      trk_fd = rg.fd;
      trk_dI = (std::getenv("TRK_DI") != nullptr) ? atof(std::getenv("TRK_DI")) : 0.0125;
      trk_rfa = rfa;
      if (box) {trk_dI = 0.0;}
      if (trk_dI > 0.0 && !trk_rimk) {TrkRimMove();}
      for (int i : trk_rim) {if (i > i0 && i < i0 + n1) {rg.edge.push_back(i - i0);}}
      D.rim = trk_rim;
    }
  }
  if ((rg.col & (rg.col - 1)) || (rg.ccol & (rg.ccol - 1))) {
    TrkFatal("TRK_COL, TRK_CCOL: a power of 2");
  }
  if (cln_rcut_on) {
    const int nk = trk_faces.size();
    int q = 0;
    while (q < nk && trk_faces[q] < i0 + 2) {++q;}
    rg.hang = (q < nk) ? trk_faces[q] - i0 : 0;
  }
  if (trk_merge && D.rung >= 0 && trk_shell && ibc_x1min != VET_IBC_REFLECT &&
      ibc_x1max != VET_IBC_REFLECT) {
    rg.on.assign(n1 + 1, 0);
    for (int i : trk_faces) {
      if (i >= D.rung && i - i0 > 1) {
        rg.on[i-i0] = 1;
        if (rg.f0 < 0) {rg.f0 = i - i0;}
      }
    }
    if (trk_thin) {   // (three rungs below the first: two below the photosphere's at least)
      const int q = std::lower_bound(trk_faces.begin(), trk_faces.end(), D.rung) -
                    trk_faces.begin();
      rg.thin = (q >= 3) ? trk_faces[q-3] - i0 : 0;
    }
    rg.nc = trk_set[0]; rg.npsi = trk_set[1];
    rg.um = sin(0.5*trk_ang); rg.da = trk_ang*2.0/3.0; rg.dl = -2.0*log(cos(trk_ang));
    rg.nz = std::max(1, static_cast<int>(lround(0.5*M_PI/rg.da)));
  }
  // Two shells that share a family of tangents are sampled at different places: its chords
  // fill the upper half of the lower one and the lower half of the upper one.  Where S
  // changes from shell to shell and the gas is opaque enough to show it, the light then
  // goes up and down from one shell to the next.  There every shell has a family (ray_trk_own)
  // (no rung with t < 1 on the ladder: at every shell)
  const int so = (trk_own >= 0) ? trk_own : (D.rung >= 0) ? D.rung : i0 + n1;
  if (so > i0) {rg.own = std::min(so - i0 + (so & 1), n1);}   // (pairs on even shells)
  if (trk_ref) {rg.own = n1;}
  trk::Mesh M;
  trk::MeshCs Mc;
  M.n1 = n1; M.n2 = n2; M.n3 = n3f; M.m = fm;
  for (int i = 0; i < n1 && pm->layered; ++i) {M.f.push_back(pm->LayF((i0 + i)/id.nx1));}
  Mc.n1 = n1; Mc.n2 = n2; Mc.n3 = n3f; Mc.f = M.f; Mc.rf = D.rf;
  Mc.N2 = n2/2; Mc.h = 0.5*M_PI/n2;
  for (int j = 0; j <= n2/2; ++j) {Mc.tn.push_back(j == n2/2 ? 1.0 : tan(0.25*M_PI*(2.0*j)/n2));}
  M.ta = ms.x2min;
  M.dt = (ms.x2max - ms.x2min)/n2;
  M.dp = (flat && !box) ? TrkColumn() : (ms.x3max - ms.x3min)/n3f;
  M.rf = D.rf;
  Mb.h[0] = M.dt; Mb.h[1] = M.dp;
  Mb.f = M.f; Mb.rf = D.rf;
  for (int j = 0; j <= n2; ++j) {
    D.tf[j] = ms.x2min + j*M.dt;
    M.cf.push_back(cos(D.tf[j]));
  }
  M.tf = D.tf;
  M.wt[0] = wt[0]; M.wt[1] = wt[1];
  if (box) {TrkBoxSet();}
  if (!trk_ntn && !box) {   // the tangent lines from the mesh and one angle, ray_trk_ang
    // x: the shells' mean dr/r.  Lines tangent to one shell rise to sqrt(2 x) above the
    // horizon inside it: two shells share a family where both stay below the angle, else a
    // family a shell.  A cell sees the families of the ang^2/(2 x) shells below it within
    // the angle: together their azimuths are 2 pi/ang
    const Real x = log(M.rf[M.n1]/M.rf[0])/M.n1;
    if (!trk_angn && sqrt(4.0*x) < 0.2) {
      TrkFatal("the " + std::to_string(M.n1) + " shells are thin (dr/r = " +
               std::to_string(x) + "): name the angle between the lines, rad_vet/ray_trk_ang "
               "(0.3 on a star; the default 2 pi/192 is for coarse test meshes and would not "
               "fit in the memory here), or name the lines, ray_trk_nt and ray_trk_nta");
    }
    const Real two = (sqrt(4.0*x) < trk_ang) ? 2.0 : 1.0;
    const Real nf = std::max(1.0, SQR(trk_ang)/(2.0*two*x));
    const int mlt = 4;   // (the images in the mirrors)
    trk_set[2] = (two > 1.5) ? 0 : -1;
    trk_set[3] = mlt*std::max(1, static_cast<int>(lround(2.0*M_PI/(trk_ang*nf*mlt))));
    // Where the shells are so many that fewer azimuths than the least, mlt, would do, the same
    // count of azimuths a cell sees comes from lines in fewer columns (trk::Rungs::col)
    // (TEST TRK_COL=0: this rule; n: n; without: a line in every column)
    if (std::getenv("TRK_COL") != nullptr && atoi(std::getenv("TRK_COL")) == 0) {
      for (rg.col = 1; 2*rg.col*2.0*M_PI <= mlt*trk_ang*nf; ) {rg.col *= 2;}
    }
  }
  if (rg.fam != 0) {
    trk_set[0] = one[1]; trk_set[1] = one[2]; trk_set[3] = one[3];
    if (one[3] == 0 && rg.fam < 0) {
      // As many azimuths that a line stands for the same solid angle in every mesh.  Seen from
      // a cell at the angle mu to the radius a family w = d ln r wide takes 2 pi w/mu: 4 azimuths
      // for the ladder's, more where shells are thicker than that, up to lines trk_ang apart
      int nf = 1;
      for (int i = M.n1 - 1; i > 0; --i) {nf += trk::Step(M.rf, SQR(trk_ang)/8.0, i) ? 1 : 0;}
      const Real w = log(M.rf[M.n1]/M.rf[0])/nf;
      trk_set[3] = 4*static_cast<int>(lround(std::min(2.0*M_PI/trk_ang,
                                      std::max(4.0, 4.0*w/(SQR(trk_ang)/8.0)))/4.0));
    }
  }
  const int nth = std::min(std::max(1u, std::thread::hardware_concurrency()/D.nr), 16u);
  // Every rank makes its share of the lines to count their crossings and forgets them; a
  // line's record (trk::Line) is on every rank, its crossings on the one that walks it
  auto share = [&](std::vector<trk::Line> &v, const size_t n0) {
#if MPI_PARALLEL_ENABLED
    if (D.nr > 1) {   // (the records of the other ranks' lines are zeros)
      char *x = reinterpret_cast<char *>(v.data() + n0);
      const size_t n = (v.size() - n0)*sizeof(trk::Line), mx = size_t{1} << 30;
      for (size_t a = 0; a < n; a += mx) {
        MPI_Allreduce(MPI_IN_PLACE, x + a, static_cast<int>(std::min(mx, n - a)), MPI_BYTE,
                      MPI_BOR, MPI_COMM_WORLD);
      }
    }
#else
    (void) v; (void) n0;
#endif
  };
  auto make = [&](const auto &m) {
    auto v = trk::Build(m, trk_set[0], trk_set[1], trk_set[2], nth, trk_set[3], trk_set[4], rg,
                        D.me, D.nr);
    share(v, 0);
    // (starts in the finer cells of a coarser shell: none)
    v.erase(std::remove_if(v.begin(), v.end(), [](const trk::Line &l) {return l.ns == 0;}),
            v.end());
    for (size_t l = 0; l < v.size(); ++l) {v[l].id = l; v[l].to[0] = v[l].to[1] = -1;}
    if (rg.f0 >= 0) {trk::Merge(m, v, rg, nth, D.me, D.nr, share);}
    return v;
  };
  std::vector<trk::Line> all;
  if (box) {
    all = trk::BoxLines(Mb, trk_set[0], trk_set[1], nth, nullptr, D.me, D.nr).ln;
    share(all, 0);
    for (auto &l : all) {l.to[0] = l.to[1] = -1;}
  } else {
    all = cub ? make(Mc) : make(M);
  }
  // the slots, the rows (i, j) and the layers' face frames
  std::vector<TrkSlt> sl;
  std::vector<int> fr(2*fm, -1), lof;   // (ro's first column of a layer; its F)
  int nrw = 0, nro = 0;
  for (int i = 0; i <= n1; ++i) {
    TrkShell h = {static_cast<int>(sl.size()), nrw, 1, 0, 0, {-1, -1}, -1, -1};
    if (i < n1) {
      const int F = M.F(i);
      h.u = fm/F; h.n2 = n2/F; h.n3 = n3f/f3(F);
      // (cs: every slot its own areas and frames)
      // (Cartesian: u by u slots with one row of areas, frames)
      const int nj = cub ? h.n2/2 : (box ? h.u : h.n2), nk = cub ? nj : (flat ? 1 : h.u);
      const int no = cub ? nj*nk : (box ? 1 : nj);
      if (cub) {h.u = 1;}
      if (fr[F] < 0) {
        fr[F] = nro;
        nro += no;
        lof.push_back(F);
      }
      for (int j = 0; j < nj; ++j) {
        for (int k = 0; k < nk; ++k) {
          const int r = cub ? j*nk + k : (box ? 0 : j);
          sl.push_back({i, j, k, nrw + r, fr[F] + r});
        }
      }
      nrw += no;
      for (int f = 0; f < 2; ++f) {
        const int o = i + 2*f - 1;
        if (o >= 0 && o < n1 && M.F(o) > F) {
          h.ld[f] = D.nld;
          D.nld += nj*nk;
        }
      }
    }
    D.hs.push_back(h);
  }
  D.nct = D.hs[1].c0;
  D.nbu = D.nct + D.nld;
  std::vector<int> hc;
  for (int i = 0; i < n1; ++i) {
    TrkShell &h = D.hs[i];
    D.hz.push_back(hc.size());
    if (i == n1 - 1 || M.F(i+1) > M.F(i)) {
      h.hr = D.nbu + hc.size();
      for (int q = h.c0; q < D.hs[i+1].c0; ++q) {hc.push_back(q);}
    }
    if (cub) {   // (the last xi faces, the last eta faces)
      const int nh = h.n2/2, nc = sl.size();
      h.ht = D.nbu + hc.size();
      for (int k = 0; k < nh; ++k) {hc.push_back(nc + h.c0 + (nh - 1)*nh + k);}
      for (int j = 0; j < nh; ++j) {hc.push_back(2*nc + h.c0 + j*nh + nh - 1);}
    }
    if (box && (D.ce.op[0] || D.ce.op[1])) {   // (the last x2 faces, the last x3 faces)
      const int u = h.u, v = flat ? 1 : u, nc = sl.size();
      h.ht = D.nbu + hc.size();
      for (int k = 0; k < v && D.ce.op[0]; ++k) {hc.push_back(nc + h.c0 + (u - 1)*v + k);}
      for (int j = 0; j < u && D.ce.op[1]; ++j) {hc.push_back(2*nc + h.c0 + j*v + v - 1);}
    }
    if (wt[1] != 0) {
      h.ht = D.nbu + hc.size();
      for (int k = 0; k < h.u; ++k) {hc.push_back(sl.size() + h.c0 + (h.n2 - 1)*h.u + k);}
    }
  }
  D.hz.push_back(hc.size());
  D.nbu += hc.size();
  Put(D.hc, "trk_hc", hc);
  D.ce.n = n3;
  Put(D.ce.sh, "trk_sh", D.hs); Put(D.ce.sl, "trk_sl", sl);
  if (cub) {
    const trk::CsLanes &G = trk::MeshCs::Lanes();
    std::vector<unsigned char> gr(1152);
    D.la = DvceArray2D<Real>("trk_la", 24, 9);
    auto la_h = Kokkos::create_mirror_view(D.la);
    for (int a = 0; a < 24; ++a) {
      for (int b = 0; b < 24; ++b) {gr[24*a+b] = G.mul[a][b]; gr[576+24*a+b] = G.div[a][b];}
      for (int b = 0; b < 9; ++b) {la_h(a,b) = G.L[a][b/3][b%3];}
    }
    Kokkos::deep_copy(D.la, la_h);
    Put(D.ce.gr, "trk_gr", gr);
    for (int f = 0; f < 4; ++f) {D.ce.ov[f] = G.over[f];}
  }
  auto cid = [&](const trk::Seg &g) {return D.hs[g.i].c0 + g.j;};
  auto lan = [&](const trk::Seg &g) {return g.dk;};
  size_t nsg = 0;
  for (auto &l : all) {l.s0 = nsg; nsg += l.ns;}
  D.nsg = nsg; D.nc = sl.size(); D.w = all[0].wd;
  const int nlg = all.size(), nc = D.nc;
  // the leaves' lines: runs of about equal numbers of segments (6 GB of light, the same ones
  // on any number of ranks).  The lines come family by family and a family's crossings cost
  // their own time, so the leaves take the runs in turn, up and down: each holds some of
  // every kind.  Merged lines: every rung waits for all leaves, so the lines are shared out
  // kind by kind, those that end at one rung (tangents, merged ones) alike to all leaves
  std::vector<int> lf;   // the leaves' first lines
  {
    const double b = 2.0*n3*sizeof(TrkLight)*nsg/D.ng;
    const int nbl = std::max(1, static_cast<int>(std::ceil(b/6.0e9)));
    if (nlg < D.ng) {TrkFatal("fewer lines than leaves");}
    auto kind = [&](const trk::Line &l) {
      return (rg.f0 < 0) ? 0 : 2*l.e[1][0] + (l.core > 1 ? 1 : 0);
    };
    if (rg.f0 >= 0) {
      std::stable_sort(all.begin(), all.end(), [&](const trk::Line &x, const trk::Line &y) {
        return kind(x) < kind(y);
      });
    }
    std::vector<std::vector<int>> of(D.ng);   // (each leaf's lines)
    D.nru = 0;
    for (int l0 = 0, l1 = 0; l0 < nlg; l0 = l1) {
      size_t ns = 0;
      while (l1 < nlg && kind(all[l1]) == kind(all[l0])) {ns += all[l1++].ns;}
      const int nl = l1 - l0, nr = std::max(1, static_cast<int>(std::ceil(
                                   static_cast<double>(nbl)*ns/nsg)));
      const int nru = std::min(nr*D.ng, std::max(D.ng, nl/D.ng*D.ng));
      // (runs l0 + c[r] .. of a kind; fewer lines than leaves: a line each)
      std::vector<int> c = {0};
      size_t s = 0;
      for (int l = 1; l < nl; ++l) {
        s += all[l0+l-1].ns;
        const int left = nru - static_cast<int>(c.size());
        if (left > 0 && (nl - l <= left || static_cast<double>(s)*nru >=
                                           static_cast<double>(ns)*c.size())) {
          c.push_back(l);
        }
      }
      c.resize(nru + 1, nl);
      for (int r = 0; r < nru; ++r) {
        const int q = r/D.ng, f = (q % 2 == 0) ? r % D.ng : D.ng - 1 - r % D.ng;
        for (int l = c[r]; l < c[r+1]; ++l) {of[f].push_back(l0 + l);}
      }
      D.nru += nru;
    }
    std::vector<trk::Line> T;
    T.reserve(nlg);
    size_t n = 0;
    for (int f = 0; f < D.ng; ++f) {
      lf.push_back(T.size());
      for (int l : of[f]) {
        T.push_back(all[l]);
        T.back().s0 = n;
        n += all[l].ns;
      }
    }
    std::swap(all, T);
  }
  lf.push_back(nlg);
  const int lf0 = D.lo[D.me], nlf = D.lo[D.me+1] - lf0;   // (the own leaves)
  for (int r = 0; r <= D.nr; ++r) {D.lr.push_back(lf[D.lo[r]]);}
  const int la = D.lr[D.me], nl = D.lr[D.me+1] - la;
  const size_t s1 = all[la].s0, nw = all[la+nl-1].s0 + all[la+nl-1].ns - s1;
  const std::vector<trk::Line> mine(all.begin() + la, all.begin() + la + nl);
  // (the own lines, segments from 0 on)
  trk::Set S = box ? trk::BoxLines(Mb, trk_set[0], trk_set[1], nth, &mine) :
               cub ? trk::Segments(Mc, nth, rg, mine) : trk::Segments(M, nth, rg, mine);
  if (rg.band && cub) {trk::BandPaths(Mc, S);} else if (rg.band) {trk::BandPaths(M, S);}
  // dbg_trk_edge: segments of no line before the own ones, so many that the held light's
  // place 2^32 is in the middle of the own ones (a small run then sees what a large one does)
  const int no = trk_edge ? static_cast<int>((int64_t{1} << 31)/n3 -
                                             static_cast<int64_t>(nw/2)) : 0;
  if (no < 0) {TrkFatal("dbg_trk_edge: the lines hold 2^32 numbers without it");}
  const size_t ns = nw + no;
  D.nl = nl; D.ns = ns; D.sa = s1; D.no = no;
  {   // what the kernels and tables count in 32 bits (all else in 64)
    const int64_t n_ = n3;
    const std::pair<const char *, int64_t> q[] = {
      {"crossings of this rank's lines, two ways", 2*static_cast<int64_t>(ns)},
      {"line ends x lanes", 2*static_cast<int64_t>(nlg)*n_},
      {"cells held x lanes", static_cast<int64_t>(sl.size())*n_},
      {"entering light's slots x lanes x 5", 5*static_cast<int64_t>(D.nbu)*n_}};
    for (auto &x : q) {
      if (x.second > std::numeric_limits<int>::max()) {
        TrkFatal(std::string(x.first) + ": " + std::to_string(x.second) + " is more than " +
                 "the 2^31 - 1 a 32-bit count holds; fewer lines (ray_trk_ang, ray_trk_n) "
                 "or, for this rank's, more ranks");
      }
    }
  }
  // the volume the lines sample, line by line in one order on any number of ranks: rank
  // after rank adds its own
  // TrkPlace's sums, leaf by leaf (each on its rank), then the leaves' in their order
  const size_t np = 4*TRK_PN*static_cast<size_t>(nc);
  std::vector<std::vector<double>> pf(nlf, std::vector<double>(np, 0.0));
  for (int f = 0; f < nlf; ++f) {
    for (int l = lf[lf0+f] - la; l < lf[lf0+f+1] - la; ++l) {
      for (int64_t s = S.ln[l].s0; s < S.ln[l].s0 + S.ln[l].ns; ++s) {
        const trk::Seg &g = S.sg[s];
        const double w = 2.0*S.ln[l].wd*S.wl[s];
        double x[3];   // (the middle, by the digits of the tallies' record)
        for (int a = 0; a < 3; ++a) {
          x[a] = 0.5*(static_cast<float>(g.xi[a]) + static_cast<float>(g.xi[3+a]));
        }
        double *q = &pf[f][4*TRK_PN*static_cast<size_t>(cid(g))];
        TrkProducts(g.n, TRK_PM, [&](const int e, const Real y, int, int, int) {
          const double z = w*y;
          q[4*e] += z;
          for (int a = 0; a < 3; ++a) {q[4*e+1+a] += z*x[a];}
        });
      }
    }
  }
  std::vector<double> vs(nc + np, 0.0), vt(nc);   // (the volumes, then those)
#if MPI_PARALLEL_ENABLED
  if (D.me > 0) {
    MPI_Recv(vs.data(), vs.size(), MPI_DOUBLE, D.me - 1, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
  }
#endif
  for (auto &l : S.ln) {
    for (int64_t s = l.s0; s < l.s0 + l.ns; ++s) {vs[cid(S.sg[s])] += 2.0*l.wd*S.wl[s];}
  }
  for (auto &p : pf) {
    for (size_t i = 0; i < np; ++i) {vs[nc+i] += p[i];}
  }
#if MPI_PARALLEL_ENABLED
  if (D.me + 1 < D.nr) {
    MPI_Send(vs.data(), vs.size(), MPI_DOUBLE, D.me + 1, 0, MPI_COMM_WORLD);
  }
  if (D.nr > 1) {MPI_Bcast(vs.data(), vs.size(), MPI_DOUBLE, D.nr - 1, MPI_COMM_WORLD);}
#endif
  // (TrkData::mr: its lines sample a shell's volume, not each cell's)
  std::vector<double> sv(n1, 1.0);
  for (int i = 0; i < n1 && trk_ref; ++i) {
    double a = 0.0, b = 0.0;
    for (int c = D.hs[i].c0; c < D.hs[i+1].c0; ++c) {
      const int F = M.F(i), j0 = sl[c].j*F;
      a += vs[c];
      b += cub ? Mc.Solid(j0, sl[c].k*F, F) : (M.cf[j0] - M.cf[j0+F])*M.dp*F;
    }
    const double ra = D.rf[i], rb = D.rf[i+1];
    sv[i] = a/(4.0*M_PI*b*(rb - ra)*(rb*rb + rb*ra + ra*ra)/3.0);
  }
  std::vector<TrkReal> hr(D.n1);
  std::vector<TrkReal> iv(nc);
  std::vector<TrkArea> ar(nrw);
  double r0 = 1.0e300, r1 = 0.0;
  // (cs: the arc of a cell's face t between its edges a and b)
  auto arc = [](const double t, const double a, const double b) {
    const double q = 1.0/sqrt(1.0 + t*t);
    return atan(b*q) - atan(a*q);
  };
  for (int i = 0; i < n1; ++i) {
    const double ra = D.rf[i], rb = D.rf[i+1], h = 0.5*(rb - ra)*(rb + ra);
    const int F = M.F(i);
    hr[i] = rb - ra;
    for (int c = D.hs[i].c0; c < D.hs[i+1].c0; ++c) {
      const int j0 = sl[c].j*F, j1 = j0 + F;
      double dc, dp;   // (their product: the solid angle)
      if (cub) {
        const int k0 = sl[c].k*F, k1 = k0 + F;
        const double *x = Mc.tn.data();
        dc = Mc.Solid(j0, sl[c].k*F, F);
        dp = 1.0;
        ar[sl[c].r] = {SQR(ra)*dc, SQR(rb)*dc, h*arc(x[j0], x[k0], x[k1]), h*arc(x[j1], x[k0], x[k1]),
                       h*arc(x[k0], x[j0], x[j1]), h*arc(x[k1], x[j0], x[j1])};
      } else if (box) {
        dc = M.dt*F;
        dp = M.dp*f3(F);
        const double w = rb - ra;
        ar[sl[c].r] = {dc*dp, dc*dp, w*dp, w*dp, w*dc, w*dc};
      } else {
        dc = M.cf[j0] - M.cf[j1];
        dp = M.dp*F;
        ar[sl[c].r] = {SQR(D.rf[i])*dc*dp, SQR(D.rf[i+1])*dc*dp, h*sin(D.tf[j0])*dp,
                       h*sin(D.tf[j1])*dp, h*(M.dt*F), h*(M.dt*F)};
      }
      vt[c] = box ? 4.0*M_PI*dc*dp*(rb - ra) :
                    4.0*M_PI*dc*dp*(rb - ra)*(rb*rb + rb*ra + ra*ra)/3.0;
      if (trk_ref) {vs[c] = vt[c]*sv[i];}
      if (!(vs[c] > 0.0)) {TrkFatal("a cell without a line: a finer set (ray_trk_n)");}
      iv[c] = 1.0/vt[c];   // (the crossings' lengths are scaled to it, below)
      r0 = std::min(r0, vs[c]/vt[c]);
      r1 = std::max(r1, vs[c]/vt[c]);
    }
  }
  Put(D.iv, "trk_iv", iv); Put(D.hr, "trk_hr", hr);
  {
    D.pl.t = DvceArray2D<Real>("trk_pl", 4*TRK_PN, nc);
    auto h = Kokkos::create_mirror_view(D.pl.t);
    const double one[3] = {1.0, 1.0, 1.0};
    TrkProducts(one, TRK_PM, [&](const int e, const Real, int i, int j, int k) {
      const Real q = TrkFactor(i, j, k);
      for (int c = 0; c < nc; ++c) {
        for (int a = 0; a < 4; ++a) {
          h(4*e+a,c) = q*(vs[nc + 4*(TRK_PN*static_cast<size_t>(c) + e) + a]/vs[c]);
        }
      }
    });
    Kokkos::deep_copy(D.pl.t, h);
  }
  // a direction's components in the frame at the middle of a lateral face, from those at the
  // cell's centre
  D.ro = DvceArray2D<TrkReal>("trk_ro", 36, nro);
  auto ro = Kokkos::create_mirror_view(D.ro);
  if (cub) {
    D.fr = DvceArray2D<Real>("trk_fr", 45, nro);
    D.ne = DvceArray2D<TrkReal>("trk_nu", 2, nro);
  }
  auto frh = Kokkos::create_mirror_view(D.fr);
  // (TrkAtPlace: what r turns by, along the frame's two level axes, a half cell either way)
  D.tn = DvceArray2D<TrkReal>("trk_tn", 4, nro);
  auto tnh = Kokkos::create_mirror_view(D.tn);
  Kokkos::deep_copy(tnh, 0.0);
  auto nuh = Kokkos::create_mirror_view(D.ne);
  for (int i = 0; i < n1 && cub; ++i) {
    const int F = M.F(i);
    if (i > 0 && F == M.F(i-1)) {continue;}
    for (int c = D.hs[i].c0; c < D.hs[i+1].c0; ++c) {
      const int o = sl[c].o;
      double e[6][3][3];   // (the cell's, -, faces 2 .. 5)
      for (int f : {0, 2, 3, 4, 5}) {
        Mc.Frame(f, sl[c].j, sl[c].k, F, e[f]);
        for (int a = 0; a < 9; ++a) {frh(9*(f ? f - 1 : 0) + a,o) = e[f][a/3][a%3];}
        for (int a = 0; a < 9 && f > 0; ++a) {
          const double *x = e[f][a/3], *y = e[0][a%3];
          ro(9*(f-2)+a,o) = x[0]*y[0] + x[1]*y[1] + x[2]*y[2];
        }
      }
      const double *z = e[0][0], at[2] = {atan2(z[0], z[2]), atan2(z[1], z[2])};
      for (int d = 0; d < 2; ++d) {
        double v[3] = {0.0, 0.0, 0.0};   // (d r/d xi, d r/d eta there)
        for (int y = -1; y < 2; y += 2) {
          const double t0 = tan(at[0] + (d == 0 ? y*1.0e-4 : 0.0));
          const double t1 = tan(at[1] + (d == 1 ? y*1.0e-4 : 0.0));
          const double w = y/(2.0e-4*sqrt(1.0 + t0*t0 + t1*t1));
          v[0] += w*t0; v[1] += w*t1; v[2] += w;
        }
        for (int a = 0; a < 2; ++a) {
          const double *y = e[0][1+a];
          tnh(2*d+a,o) = 0.5*Mc.h*F*(v[0]*y[0] + v[1]*y[1] + v[2]*y[2]);
        }
      }
      const double q = Mc.h*F*(sl[c].k + 0.5), n[3] = {0.0, cos(q), -sin(q)};
      for (int a = 0; a < 2; ++a) {
        const double *y = e[0][1+a];
        nuh(a,o) = y[1]*n[1] + y[2]*n[2];
      }
    }
  }
  if (cub) {Kokkos::deep_copy(D.fr, frh); Kokkos::deep_copy(D.ne, nuh);}
  for (int o = 0; o < nro && box; ++o) {   // (one frame)
    for (int q = 0; q < 36; ++q) {ro(q,o) = (q % 9 % 4 == 0) ? 1.0 : 0.0;}
  }
  for (int o = 0; o < nro && !cub && !box; ++o) {
    auto frame = [](const double t, const double p, double (&e)[3][3]) {
      const double st = sin(t), ct = cos(t), sp = sin(p), cp = cos(p);
      const double x[3][3] = {{st*cp, st*sp, ct}, {ct*cp, ct*sp, -st}, {-sp, cp, 0.0}};
      for (int a = 0; a < 9; ++a) {e[a/3][a%3] = x[a/3][a%3];}
    };
    int F = 1;
    for (int q : lof) {if (o >= fr[q] && o < fr[q] + n2/q) {F = q;}}
    const double t0 = D.tf[(o - fr[F])*F], t1 = D.tf[(o - fr[F])*F + F], hp = 0.5*M.dp*F;
    const double tv = trk::ThetaV(t0, t1);
    const double at[4][2] = {{t0, 0.0}, {t1, 0.0}, {tv, -hp}, {tv, hp}};
    double e0[3][3], e1[3][3];
    frame(tv, 0.0, e0);
    tnh(0,o) = 0.5*(t1 - t0);
    tnh(3,o) = sin(tv)*hp;
    for (int f = 0; f < 4; ++f) {
      frame(at[f][0], at[f][1], e1);
      for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
          ro(9*f+3*a+b,o) = e1[a][0]*e0[b][0] + e1[a][1]*e0[b][1] + e1[a][2]*e0[b][2];
        }
      }
    }
  }
  Kokkos::deep_copy(D.ro, ro);
  Kokkos::deep_copy(D.tn, tnh);
  Put(D.ar, "trk_ar", ar);
  for (int f = 0; f <= nlf; ++f) {D.lf.push_back(lf[lf0 + f] - la);}
  D.mir[0] = (ibc_x1min == VET_IBC_REFLECT);
  D.mir[1] = (ibc_x1max == VET_IBC_REFLECT);
  if (box && vet_x1per) {
    D.per = D.mir[0] = D.mir[1] = true;
    if (M.F(0) != M.F(n1-1)) {TrkFatal("a periodic x1: both ends of one layer");}
  }
  TrkMirrors(D, all);
  // the lines' deepest shells, and the places of their crossings (TrkSeg)
  std::vector<int> tu(nl), tv(nl);
  for (int l = 0; l < nl; ++l) {
    const int a = S.ln[l].s0 + no, b = a + S.ln[l].ns;
    auto sh = [&](const int s) {return S.sg[s-no].i;};
    int u = a, v = a;
    if (!S.ln[l].core) {
      for (int s = a; s < b; ++s) {u = (sh(s) < sh(u)) ? s : u;}
      for (v = u; v < b && sh(v) == sh(u); ) {++v;}
    }
    tu[l] = u; tv[l] = v;
    for (int s = a; s + 1 < b; ++s) {
      if ((s + 1 < v && s + 1 <= u) ? sh(s+1) > sh(s) : (s + 1 >= v && sh(s+1) < sh(s))) {
        TrkFatal("a line that turns twice");
      }
    }
  }
  Put(D.tu, "trk_tu", tu); Put(D.tv, "trk_tv", tv);
  std::vector<TrkSeg> sg(ns, TrkSeg{});
  std::vector<unsigned> off(12*static_cast<size_t>(nc)*nlf + 1, 0);
  // (a way's part and exit face)
  auto key = [&](const int f, const int l, const size_t s, const int d) {
    const trk::Seg &g = S.sg[s-no];
    const int go = d ? static_cast<int>(s) < tv[l] : static_cast<int>(s) >= tu[l];
    const int x = d ? g.xb : g.xf;
    if (x == (go ? 0 : 1)) {TrkFatal("light inwards through an r+ face, or outwards through "
                                     "an r- face");}
    return (static_cast<size_t>(nc)*(2*f + go) + cid(g))*6 + x;
  };
  for (int f = 0; f < nlf; ++f) {
    for (int l = D.lf[f]; l < D.lf[f+1]; ++l) {
      const size_t a = S.ln[l].s0 + no, b = a + S.ln[l].ns;
      for (size_t s = a; s < b; ++s) {
        const trk::Seg &g = S.sg[s-no];
        TrkSeg &o = sg[s];
        for (int d = 0; d < 2; ++d) {++off[key(f, l, s, d)+1];}
        // (one scale per cell, so that its crossings sample its true volume)
        o.c = cid(g); o.len = S.wl[s-no]*(vt[cid(g)]/vs[cid(g)]);
        o.dk = lan(g);
        for (int c = 0; c < 3; ++c) {o.n[c] = g.n[c];}
        for (int c = 0; c < 6; ++c) {o.xi[c] = g.xi[c];}
      }
    }
  }
  for (size_t q = 1; q < off.size(); ++q) {off[q] += off[q-1];}
  const bool tab = cub ? TrkStep<TRK_CS>::rec : TrkStep<TRK_SP>::rec;   // (box: as sp)
  {
    std::vector<unsigned> at(off.begin(), off.end() - 1);
    std::vector<TrkRec> rc(tab ? 2*nw : 0);
    std::vector<TrkReal> rw(tab ? 2*nw : 0);
    std::vector<unsigned> sx(tab ? 0 : 2*nw);
    for (int f = 0; f < nlf; ++f) {
      for (int l = D.lf[f]; l < D.lf[f+1]; ++l) {
        const size_t a = S.ln[l].s0 + no, b = a + S.ln[l].ns;
        for (size_t s = a; s < b; ++s) {
          TrkSeg &g = sg[s];
          for (int d = 0; d < 2; ++d) {
            const unsigned e = at[key(f, l, s, d)]++;
            (d ? g.e1 : g.e0) = e;
            if (!tab) {sx[e] = 2*s + d; continue;}
            TrkRec &r = rc[e];
            const float z = d ? -1.0f : 1.0f;
            rw[e] = static_cast<TrkReal>(S.ln[l].wd/D.w);
            r.wl = rw[e]*g.len;
            for (int c = 0; c < 3; ++c) {r.n[c] = z*g.n[c]; r.x[c] = g.xi[c] + g.xi[c+3];}
          }
        }
      }
    }
    Put(D.rc, "trk_rc", rc); Put(D.rw, "trk_rw", rw); Put(D.sx, "trk_sx", sx);
  }
  size_t mxs = 0;   // (places in two neighbour shells: the smallest store, TrkRanges)
  for (int f = 0; f < 2*nlf; ++f) {
    for (int i = 0; i <= n1; ++i) {
      D.pe.push_back(off[6*static_cast<size_t>(nc)*f + 6*static_cast<size_t>(D.hs[i].c0)]);
      if (i > 0) {
        const size_t q = D.pe.size() - 1;
        mxs = std::max(mxs, static_cast<size_t>(D.pe[q] - D.pe[i > 1 ? q - 2 : q - 1]));
      }
    }
  }
  if (D.nld > 0) {   // the exits that enter a finer cell, by the slot they land in
    std::vector<int> ldi(D.nld);
    for (int i = 0; i < n1; ++i) {
      for (int f = 0; f < 2; ++f) {
        for (int z = 0; z < D.hs[i+1].c0 - D.hs[i].c0 && D.hs[i].ld[f] >= 0; ++z) {
          ldi[D.hs[i].ld[f]+z] = 2*i + f;
        }
      }
    }
    std::vector<unsigned> lo(static_cast<size_t>(D.nld)*nlf + 1, 0);
    std::vector<std::array<size_t, 3>> x;   // (leaf and slot, exit, where it enters)
    for (int f = 0; f < nlf; ++f) {
      for (int l = D.lf[f]; l < D.lf[f+1]; ++l) {
        const size_t a = S.ln[l].s0 + no, b = a + S.ln[l].ns;
        for (size_t s = a; s < b; ++s) {
          for (int d = 0; d < 2; ++d) {
            if (d ? s == a : s + 1 == b) {continue;}
            const trk::Seg &g = S.sg[s-no], &h = S.sg[s-no+1-2*d];
            if (M.F(h.i) >= M.F(g.i)) {continue;}
            const int z = D.hs[h.i].ld[h.i < g.i] + cid(h) - D.hs[h.i].c0;
            x.push_back({static_cast<size_t>(D.nld)*f + z, d ? sg[s].e1 : sg[s].e0,
                         2*(s + 1 - 2*d) + d});
          }
        }
      }
    }
    std::stable_sort(x.begin(), x.end(), [](const std::array<size_t, 3> &a,
                     const std::array<size_t, 3> &b) {return a[0] < b[0];});
    D.le = DvceArray2D<unsigned>("trk_le", std::max<size_t>(x.size(), 1), 2);
    auto le = Kokkos::create_mirror_view(D.le);
    for (size_t q = 0; q < x.size(); ++q) {
      ++lo[x[q][0]+1];
      le(q,0) = x[q][1];
      le(q,1) = x[q][2];
    }
    Kokkos::deep_copy(D.le, le);
    for (size_t q = 1; q < lo.size(); ++q) {lo[q] += lo[q-1];}
    Put(D.lof, "trk_lof", lo); Put(D.ldi, "trk_ldi", ldi);
  }
  const int nct = D.nct, nbu = D.nbu;
  std::vector<int> s0(nl + 1), bdk;
  std::vector<int> core(nl);   // (1 + its place in bent; 0: a tangent)
  std::vector<TrkReal> lw(nl);
  std::vector<unsigned> bo(nlf*nct + 1, 0), bent;
  std::vector<TrkReal> bwq;
  std::vector<std::vector<int>> bj(nlf*nct);
  for (int l = 0, f = 0; l < nl; ++l) {
    const trk::Line &q = S.ln[l];
    while (la + l >= lf[lf0 + f + 1]) {++f;}
    s0[l] = q.s0 + no; core[l] = (q.core == 1);
    lw[l] = q.wd/D.w;
    for (int s = 0; s < q.ns; ++s) {sg[s0[l]+s].l = l;}
    if (core[l]) {bj[f*nct + sg[s0[l]].c].push_back(l);}
  }
  s0[nl] = ns;
  for (int j = 0; j < nlf*nct; ++j) {
    for (int l : bj[j]) {
      bent.push_back(l);
      core[l] = bent.size();
      bdk.push_back(sg[s0[l]].dk);
      bwq.push_back(S.ln[l].wd/D.w);
    }
    bo[j+1] = bent.size();
  }
  D.bf = DvceArray2D<TrkReal>("trk_bf", std::max<size_t>(bent.size(), 1), 3);
  auto bfh = Kokkos::create_mirror_view(D.bf);
  for (size_t e = 0; e < bent.size(); ++e) {
    for (int a = 0; a < 3; ++a) {bfh(e,a) = S.sg[s0[bent[e]]-no].fe[a];}
  }
  Kokkos::deep_copy(D.bf, bfh);
  Put(D.sg, "trk_sg", sg); Put(D.off, "trk_off", off);
  Put(D.lw, "trk_lw", lw);
  Put(D.s0, "trk_s0", s0);
  Put(D.core, "trk_core", core); Put(D.boff, "trk_boff", bo);
  Put(D.bent, "trk_bent", bent); Put(D.bdk, "trk_bdk", bdk); Put(D.bwq, "trk_bwq", bwq);
  const size_t nt = static_cast<size_t>(nc)*n3;
  D.nq = (std::max(std::min(static_cast<int64_t>(trk_store*1.0e9),
                            2*static_cast<int64_t>(nw)*n3*static_cast<int64_t>(sizeof(TrkLight))),
                   static_cast<int64_t>(mxs*n3*sizeof(TrkLight))) + sizeof(Real) - 1)/sizeof(Real);
  if (ref != nullptr) {   // (its one lane's light fits in the same store)
    D.nq = std::max(D.nq, std::min(ref->nq, (2*static_cast<int64_t>(ref->ns)*static_cast<int64_t>(
                    sizeof(TrkLight)) + 8)/static_cast<int64_t>(sizeof(Real)) + 1));
  }
  D.win = trk_wall && trk_old != 0;
  D.nwt = trk_sf ? TRK_NTD : TRK_NT;
  if (D.win) {   // (room for a batch of the fewest shells with the shared values of its cells)
    int64_t c4 = 0;
    for (int i = 0; i < n1; ++i) {c4 = std::max<int64_t>(c4, D.hs[std::min(i + 4, n1)].c0 - D.hs[i].c0);}
    D.nq = std::max(D.nq, static_cast<int64_t>((mxs*sizeof(TrkLight) + c4*D.nwt*sizeof(float))*n3/
                                               sizeof(Real) + 1));
  }
  std::vector<char> tn(2*static_cast<size_t>(nl), 0);
  for (int l = 0; l < nl; ++l) {
    tn[2*l] = (S.ln[l].core == 0 && tu[l] == s0[l]);
    tn[2*l+1] = (S.ln[l].core == 0 && tv[l] == s0[l+1]);
  }
  TrkPorts(D, rg, all, lf, tn);
  // a length's units: a power of two, twice the longest line below 2^30 of them
  D.xu = std::pow(2.0, 30 - std::ceil(std::log2(4.1*D.rf[n1])));
  D.hor = trk_holdr;
  if (trk_old != 0) {TrkHold(D, TrkHoldNow());}
  // (leaf after leaf the sums of a tree's open branches; with rungs every leaf's own)
  for (int q = (D.rn.n > 0) ? nlf : nop; q > 0; --q) {
    D.us.push_back(DvceArray1D<Real>());
    D.bus.push_back(DvceArray2D<Real>("trk_bu", 5, nbu*n3));
  }
  for (int s = D.so[D.me], f = 0; s < D.so[D.me+1]; ++s) {   // (the own sums' places)
    D.at.push_back((D.rn.n > 0) ? f : s - D.so[D.me]);
    int w = 1;
    while ((lf0 + f) % (2*w) == 0 && f + 2*w <= nlf) {w *= 2;}
    f += w;
  }
  if (D.at.size() > static_cast<size_t>(kTrkOpen)) {TrkFatal("too many open sums");}
  D.nu = TRK_N*nt;
  if (D.nr > 1) {
    const int nf = std::max(id.nx2*id.nx3, id.nx1*std::max(id.nx2, id.nx3));
    // (TrkReduce: the parts of the node's ranks, then of the nodes, by runs that fit into
    // what is free then: the second tally or a batch's light; whole messages of TrkWire)
    const int64_t w = 1 << 21, nn = (D.nr + D.np - 1)/D.np;
    int64_t sp = (D.us.size() > 1 && D.at.size() == 1) ? std::max(D.nq, D.nu) : D.nq;
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, &sp, 1, MPI_INT64_T, MPI_MIN, MPI_COMM_WORLD);
#endif
    int64_t in = std::max<int64_t>((D.np - 1)*nn, nn - 1);   // (the most parts that come in)
    if (D.np == D.nr) {
      in = 0;
      for (int r = 0; r < D.nr; ++r) {in = std::max<int64_t>(in, D.ts.n - (D.so[r+1] - D.so[r]));}
    }
    D.rp = std::max(sp/in/w*w, w);
    auto num = [&](const int r) {return std::min(TRK_N*(D.rb[r+1] - D.rb[r]), D.rp);};
    int64_t nv = 0;
    for (int r = D.me % D.np; r < D.nr; r += D.np) {nv += (D.np - 1)*num(r);}
    nv = std::max(nv, (D.nr/D.np - 1)*num(D.me));
    if (D.np == D.nr) {nv = (D.ts.n - (D.so[D.me+1] - D.so[D.me]))*num(D.me);}
    // (what else crosses lies there too, a thing at a time: TrkData::rv)
    D.nsd = cub ? 5 : 3;
    D.nfb = static_cast<int64_t>(pm->nmb_total)*5*D.nsd*nf;
    const int64_t nbb = static_cast<int64_t>(D.ts.n)*5*nbu*n3;
    const int64_t nhv = static_cast<int64_t>(D.ts.n)*std::max(TRK_N*nc, 5*nbu);
    D.nv = std::max({nv, D.nfb + nbb, nhv});
  }
  TrkScratch();
  TrkRanges(D);
  RV_REALLOC(fvc_dsb, nmb, id.nx3, id.nx2, id.nx1);
  RV_REALLOC(fvc_xn, nmb, id.nx3, id.nx2, id.nx1);
  D.ev = std::max(1.0 - r0, r1 - 1.0);
  if (D.me == 0 && trk_old == 0) {
    std::printf("<rad_vet> ray_trk: STATIC lines (ray_trk_old = 0): light crosses the grid "
                "at once in the closure, the moments keep dE/dt and dF/dt; no rate "
                "of change; for light fronts (shock breakout) take ray_trk_old = 3\n");
  }
  if (D.me == 0) {
    std::printf("<rad_vet> ray_trk: set %d %d %d (tangent azimuths %d, columns 1 in %d, 1 in %d from the base; shells a family %d) from shell "
                "%d up, "
                "%d lines, %zu segments x %d lanes, %d leaves on %d ranks (%d a node); rank 0: %zu "
                "segments, %d batches (%.2f GB light), %zu open tallies of %.2f GB, "
                "sampled/true volume %.4f .. %.4f; shell-mean light %s\n", trk_set[0],
                trk_set[1], trk_set[2], trk_set[3], rg.col, rg.ccol, rg.fam, i0, nlg,
                nsg, n3, D.ng, D.nr, D.np, ns, D.nb,
                D.nq*sizeof(Real)/1.0e9, D.us.size(),
                D.nu*sizeof(Real)/1.0e9, r0, r1,
                (trk_shell && !box) ? "told" : "not told");
  }
  size_t own = 0;
  auto add = [&](const auto &... v) {((own += v.span()*sizeof(*v.data())), ...);};
  add(D.hc, D.sg, D.rc, D.rw, D.sx, D.off, D.lw, D.s0, D.tu, D.tv, D.core, D.boff, D.bent,
      D.bdk, D.bwq);
  for (auto &v : D.bus) {add(v);}
  // the tallies of I = 1: the same for every lane, of all lines on every rank
  {
    TrkRanges(D);
    const TrkStore q = {D.q, n3};
    // (all rows a batch may have, whole ones: a row's exits lie behind its lanes' light, those
    // of a part of one beyond the store's end)
    const int64_t nq = D.rgq*n3;
    Kokkos::parallel_for("trk_q1", Kokkos::RangePolicy<DevExeSpace,
                         Kokkos::IndexType<int64_t>>(0, nq),
    KOKKOS_LAMBDA(const int64_t t) {q.Put(t/n3, t % n3, TrkLight{1.0, 0.0, 1.0});});
  }
  if (box) {TrkBeams(D, all, pm, ibm_t, Mb.Coarse(0)*Mb.Coarse(1));}
  Kokkos::deep_copy(D.b0, TrkCell{0.0, 1.0});
  Kokkos::deep_copy(D.cs, TrkCell{0.0, 0.0});
  Kokkos::deep_copy(D.gd, TrkSlope{0.0, 0.0, 0.0});
  TrkPack(D, false);
  TrkLeaves(D, 0.0, [](const int) {});
  const TrkMap mp = D.mp;
  const TrkCells ce = D.ce;
  std::vector<DvceArray2D<Real>> isos, bisos;   // (the own sums')
  for (const int y : D.at) {
  auto u = D.us[y];
  DvceArray2D<Real> iso("trk_iso", TRK_N, nc), bu = D.bus[y], bis("trk_biso", 5, nbu);
  isos.push_back(iso);
  bisos.push_back(bis);
  par_for("trk_iso", DevExeSpace(), 0, nc - 1, 0, TRK_N - 1,
  KOKKOS_LAMBDA(const int c, const int v) {
    const TrkPos a = ce.Mesh(static_cast<int64_t>(c)*n3);
    const int g = mp.Gid(a.i, a.j, a.k);
    iso(v,c) = u(mp.At(TRK_N, g, a.i, a.j, a.k) + v*mp.Num(g));
  });
  par_for("trk_isob", DevExeSpace(), 0, nbu - 1, 0, 4,
  KOKKOS_LAMBDA(const int j, const int v) {bis(v,j) = bu(v,j*n3);});
  }
  TrkTreeHost(D, isos);
  TrkTreeHost(D, bisos);
  D.iso = isos[0];
  D.biso = bisos[0];
  // (a box's cells are sampled alike: no such error there)
  if (trk_shell && !box) {
    TrkShellSet(D);
    if (ref != nullptr) {
      D.mr = ref;
      ref->nq = D.nq;   // (one lane's light, in the same store)
      if (trk_old != 0) {
        if (!trk_wall) {TrkFatal("TRK_REF: old light with ray_trk_wall only");}
        TrkHold(*ref, 0);
        ref->nh = 1;
      }
      ref->rgc = -1;
      for (int e = 0; e < 2; ++e) {D.hin[e] = rhin[e]/D.w;}
    }
    const TrkData &M = *D.mn;
    add(M.cs, M.gd, M.be, M.rt, M.co, M.sr, M.se, M.b0, M.st, D.kt, D.ks, D.kf);
    for (size_t q = 0; q < M.us.size(); ++q) {add(M.us[q], M.bus[q]);}
  }
  D.own = 1.0e-9*own;
  if (D.me == 0 && cln_verbose > 0) {
    std::printf("<rad_vet> ray_trk tables, cycle %d: %.2f GB on rank 0\n", pm->ncycle, D.own);
  }
  if (!trk_inb) {TrkScratchDrop();}   // (the shared scratch is made next: not both at once)
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkLoad
//! \brief the rays' source (VetRaySource's, unchanged) on the global cells, S's slopes and
//! the rates of S and chi: q (x - V), V the step's old value from the two past states as the
//! moments' (x that falls more than 4 x in a step goes over to backward Euler: V >= 0), 0
//! for a state that stands still, to the last bit.  A build that keeps its state
//! writes its cells into trk_cur, all of the mesh: the lines may move

void RadiationVet::TrkLoad(const TrkPast *o) {
  TrkPhase("ph:trk_fill");
  TrkData &D = *trk;
  TrkScratch();
  D.wall = trk_wall && !cln_nbon;
  D.ld = D.wall && trk_sf;
  if (D.mn != nullptr) {
    D.mn->wall = D.wall;
    D.mn->ld = D.ld;
    D.mn->nge = D.nge;
  }
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int n1 = D.n1, n3 = D.n3;
  const TrkCells ce = D.ce;
  auto cs = D.cs;
  auto be = D.be;
  auto gd = D.gd;
  auto hr = D.hr;
  auto org = D.org;
  auto v = vray_cs;
  auto x2v = pmy_pack->pcoord->x2v, x3v = pmy_pack->pcoord->x3v;
  auto la = D.la, fr = D.fr;
  const bool dop = ScDop(), cub = (ce.g == TRK_CS), box = (ce.g == TRK_CART);
  // (q < 0, the light at t^n itself: the rates of the step that ended there)
  const bool td = (trk_old != 0), was = (o != nullptr), put = td && trk_put && !was;
  Real q = 0.0, v0 = 0.0;
  RayArr5D h0, h1;   // (I^n's cells; x's)
  if (was) {
    q = o->q;
    h0 = h1 = o->y;
  } else if (td && !vgd_tdf && !cln_insteady) {
    if (vgd_tdq > 0.0) {
      q = vgd_tdq;
      h0 = trk_s2 ? vgd_tdp : vgd_tds;
      h1 = vgd_tds;
      if (trk_s2) {v0 = trk_b[0];}
    } else if (vgd_tdq < 0.0 && vgd_tdook && vgd_tdo.is_allocated() &&
               vgd_tdot < pmy_pack->pmesh->time) {
      q = 1.0/(c_light*(pmy_pack->pmesh->time - vgd_tdot));
      h0 = h1 = vgd_tdo;
    }
  }
  if (q != 0.0 && !h0.is_allocated()) {TrkFatal("no past state of the cells");}
  D.qr = q;
  D.wv = v0;
  D.rbe = (v0 != 0.0) ? 1.0/(c_light*pmy_pack->pmesh->dt*q) : 1.0;
  auto cur = was ? o->x : trk_cur;   // (written, or a state held before: read)
  auto rt = D.rt;
  // (RaysNoBath: what an end cell sends per its own J, S level or on its own slope.  The
  // shared values follow E, in which the bath's light is: that is not the cells' own)
  D.wall = trk_wall && !cln_nbon;
  D.wi[0] = D.wi[1] = -1;
  const bool sfe = trk_sf, wtd = D.wall && td;   // (wtd: with the pasts' shared values)
  if (sfe) {TrkFaceRise(D);}
  // (a start with the cells' E for light: E/S - 1 to the walk in the place of a past chi's)
  const bool loc = td && !was && vgd_tdloc && vgd_tdf && !cln_insteady;
  auto iw_ = iw;
  const bool ldt = td && trk_sf;   // (rho and T beside chi, S, v/c, E and dS/dE: TrkData::gs)
  auto gs = D.gs;
  if (trk_sf) {D.kap = VetKapLaw(this, FluidRef::Get(pmy_pack).eos);}
  auto eg = D.eg;
  if (ce.op[0] || ce.op[1]) {   // the black cells beyond an open end
    Kokkos::parallel_for("trk_off", Kokkos::RangePolicy<DevExeSpace>(0, D.nc*n3),
    KOKKOS_LAMBDA(const int t) {
      if (!ce.Off(ce.Pos(t))) {return;}
      cs(t) = TrkCell{1.0e30, 0.0};
      gd(t) = TrkSlope{0.0, 0.0, 0.0};
      be(t) = TrkVec{0.0, 0.0, 0.0, 1.0};
      if (td) {rt(t) = TrkRate();}
      for (int e = 0; ldt && e < 6; ++e) {gs(6*static_cast<int64_t>(t)+e) = 1.0f;}
    });
  }
  par_for("trk_load", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke, id.js,
          id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    if (put) {
      for (int c = 0; c < 2; ++c) {   // (and what its stored digits leave out)
        const Real x = exp(v(m,c,k,j,i)), a = static_cast<RayReal>(x);
        cur(m,i-id.is,j-id.js,k-id.ks,c) = static_cast<RayReal>(x);
        cur(m,i-id.is,j-id.js,k-id.ks,5+c) = static_cast<RayReal>(x - a);
      }
      for (int c = 2; c < 5; ++c) {   // (v/c, as vray_cs has it)
        cur(m,i-id.is,j-id.js,k-id.ks,c) = dop ? static_cast<RayReal>(v(m,c,k,j,i)) :
                                                 static_cast<RayReal>(0.0);
      }
      if (sfe) {
        const Real x = exp(v(m,5,k,j,i)), a = static_cast<RayReal>(x);
        cur(m,i-id.is,j-id.js,k-id.ks,7) = static_cast<RayReal>(x);
        cur(m,i-id.is,j-id.js,k-id.ks,8) = static_cast<RayReal>(x - a);
        cur(m,i-id.is,j-id.js,k-id.ks,9) = static_cast<RayReal>(v(m,6,k,j,i));
      }
      if (ldt) {
        cur(m,i-id.is,j-id.js,k-id.ks,10) = static_cast<RayReal>(exp(v(m,7,k,j,i)));
        cur(m,i-id.is,j-id.js,k-id.ks,11) = static_cast<RayReal>(exp(0.25*v(m,8,k,j,i)));
      }
    }
    if (org(m,0) + i < id.is) {return;}   // (below the lines)
    const int64_t t = ce.Num(org(m,0) + i - id.is, org(m,1) + j - id.js,
                             org(m,2) + k - id.ks);
    // chi or S of a held state: its error, the same for all lines through the cell, is
    // divided by c dt
    auto two = [&](const RayArr5D &y, const int c) {   // (c: 0 chi, 1 S, 7 E)
      return static_cast<Real>(y(m,i-id.is,j-id.js,k-id.ks,c)) +
             static_cast<Real>(y(m,i-id.is,j-id.js,k-id.ks,(c < 2) ? 5+c : c+1));
    };
    auto now = [&](const int c) {return was ? two(cur, c) : exp(v(m,c,k,j,i));};
    cs(t).chi = now(0);
    cs(t).s = now(1);
    if (td) {
      TrkRate y;
      for (int c = 0; c < 2 && q != 0.0; ++c) {
        const Real z = now(c), z0 = static_cast<RayReal>(z);
        const Real x = z0 + static_cast<Real>(static_cast<RayReal>(z - z0));   // (as the past)
        const Real a = two(h0, c), b = two(h1, c);
        ((c == 0) ? y.a.c : y.a.s) = static_cast<float>((x - a)/x);
        ((c == 0) ? y.b.c : y.b.s) = static_cast<float>((x - b)/x);
      }
      if (loc && cs(t).s > 0.0) {
        y.b.c = static_cast<float>(iw_(m,VET_IW_EN,k,j,i)/cs(t).s - 1.0);
      }
      if (sfe && was) {
        eg(2*t) = two(cur, 7);
        eg(2*t+1) = cur(m,i-id.is,j-id.js,k-id.ks,9);
      }
      if (wtd && q != 0.0) {
        const Real z = eg(2*t), z0 = static_cast<RayReal>(z);
        const Real x = z0 + static_cast<Real>(static_cast<RayReal>(z - z0));
        const float s = static_cast<float>(eg(2*t+1));
        y.a.g[0] = static_cast<float>((x - two(h0, 7))/x);
        y.b.g[0] = static_cast<float>((x - two(h1, 7))/x);
        y.a.g[1] = s - static_cast<float>(h0(m,i-id.is,j-id.js,k-id.ks,9));
        y.b.g[1] = s - static_cast<float>(h1(m,i-id.is,j-id.js,k-id.ks,9));
      }
      rt(t) = y;
      if (ldt) {
        for (int e = 0; e < 3; ++e) {   // (now, at I^n, at x)
          float d, tg;
          if (e == 0 || q == 0.0) {
            d = static_cast<float>(was ? static_cast<Real>(cur(m,i-id.is,j-id.js,k-id.ks,10)) :
                                         exp(v(m,7,k,j,i)));
            tg = static_cast<float>(was ? static_cast<Real>(cur(m,i-id.is,j-id.js,k-id.ks,11)) :
                                          exp(0.25*v(m,8,k,j,i)));
          } else {
            d = static_cast<float>((e == 1 ? h0 : h1)(m,i-id.is,j-id.js,k-id.ks,10));
            tg = static_cast<float>((e == 1 ? h0 : h1)(m,i-id.is,j-id.js,k-id.ks,11));
          }
          gs(6*t+2*e) = d;
          gs(6*t+2*e+1) = tg;
        }
      }
    }
    if (dop) {
      Real u[3], z[3];
      for (int c = 0; c < 3; ++c) {
        u[c] = was ? static_cast<Real>(cur(m,i-id.is,j-id.js,k-id.ks,2+c)) : v(m,2+c,k,j,i);
      }
      // (from the mesh's axes into the cell's frame; cs: by the lane's axes; a Cartesian
      // mesh's axes are the cell's)
      auto turn = [&](const Real bx, const Real by, const Real bz) {
        if (box) {
          z[0] = bx; z[1] = by; z[2] = bz;
          return;
        }
        if (cub) {
          const int g = t % ce.n, o = ce.sl(t/ce.n).o;
          Real w[3];
          for (int c = 0; c < 3; ++c) {w[c] = la(g,c)*bx + la(g,3+c)*by + la(g,6+c)*bz;}
          for (int a = 0; a < 3; ++a) {
            z[a] = fr(3*a,o)*w[0] + fr(3*a+1,o)*w[1] + fr(3*a+2,o)*w[2];
          }
          return;
        }
        const Real st = sin(x2v(m,j)), ct = cos(x2v(m,j));
        const Real sp = sin(x3v(m,k)), cp = cos(x3v(m,k));
        z[0] = st*(cp*bx + sp*by) + ct*bz;
        z[1] = ct*(cp*bx + sp*by) - st*bz;
        z[2] = cp*by - sp*bx;
      };
      be(t).d = 1.0/sqrt(1.0 - (u[0]*u[0] + u[1]*u[1] + u[2]*u[2]));
      turn(u[0], u[1], u[2]);
      be(t).a = z[0]; be(t).b = z[1]; be(t).c = z[2];
      if (td && q != 0.0) {
        for (int e = 0; e < 2; ++e) {
          Real d[3];
          for (int c = 0; c < 3; ++c) {
            const Real o = e ? h1(m,i-id.is,j-id.js,k-id.ks,2+c) :
                               h0(m,i-id.is,j-id.js,k-id.ks,2+c);
            d[c] = static_cast<Real>(static_cast<RayReal>(u[c])) - o;
          }
          turn(d[0], d[1], d[2]);
          TrkWas &r = e ? rt(t).b : rt(t).a;
          for (int c = 0; c < 3; ++c) {r.b[c] = static_cast<float>(z[c]);}
        }
      }
    }
  });
  if (D.nr > 1) {   // the other ranks' cells
    TrkPhase("ph:trk_gather");
    const int nl = (dop ? 5 : 2) + (wtd ? 2 : 0);   // (a past state's)
    const int np = (dop ? 6 : 2) + (td ? nl : 0);
    const int nc = dop ? 6 : 2, ng = trk_sf ? D.nge : 0,
              nv = np + ng + (ldt ? 3 : 0);
    // (in the first tally, behind the slopes and the velocity: TrkScratch)
    static_assert(TRK_N >= 11 + 22, "no room for the cells of all ranks");
    const DvceArray1D<Real> gb(D.us[0].data() + (7 + D.nge)*static_cast<size_t>(D.nc)*n3,
                               nv*D.rb[D.nr]);
    if (gb.data() + gb.size() > D.us[0].data() + D.us[0].size()) {
      TrkFatal("no room for the cells of all ranks");
    }
    const TrkMap mp = D.mp;
    auto copy = [&](const bool out) {
      Kokkos::parallel_for("trk_gather", Kokkos::RangePolicy<DevExeSpace>(0, D.nc*n3),
      KOKKOS_LAMBDA(const int t) {
        const TrkPos p = ce.Mesh(t);
        if (ce.Off(p)) {return;}
        const int i = p.i, j = p.j, k = p.k;
        const int g = mp.Gid(i, j, k);
        if ((g >= mp.g0 && g < mp.g1) != out) {return;}
        const int64_t a = mp.At(nv, g, i, j, k), n = mp.Num(g);
        // (the past states' floats, two to a Real)
        auto fl = [&](const int l) -> float & {
          return reinterpret_cast<float *>(&gb(a + (nc + l/2)*n))[l % 2];
        };
        if (out) {
          gb(a) = cs(t).chi;
          gb(a+n) = cs(t).s;
          if (td) {
            const TrkRate y = rt(t);
            for (int e = 0; e < 2; ++e) {   // (S, chi and beta: 2 or 5; E and dS/dE)
              const TrkWas w = e ? y.b : y.a;
              const int l = e*nl;
              for (int d = 0; wtd && d < 2; ++d) {fl(l+nl-2+d) = w.g[d];}
              fl(l) = w.s; fl(l+1) = w.c;
              for (int d = 0; nc > 2 && d < 3; ++d) {fl(l+2+d) = w.b[d];}
            }
          }
          for (int l = 0; l < ng; ++l) {
            gb(a + (np + l)*n) = eg(ng*static_cast<int64_t>(t) + l);
          }
          for (int l = 0; ldt && l < 6; ++l) {
            fl(2*(np + ng - nc) + l) = gs(6*static_cast<int64_t>(t) + l);
          }
          if (nc > 2) {
            gb(a+2*n) = be(t).a; gb(a+3*n) = be(t).b;
            gb(a+4*n) = be(t).c; gb(a+5*n) = be(t).d;
          }
        } else {
          for (int l = 0; l < ng; ++l) {
            eg(ng*static_cast<int64_t>(t) + l) = gb(a + (np + l)*n);
          }
          for (int l = 0; ldt && l < 6; ++l) {
            gs(6*static_cast<int64_t>(t) + l) = fl(2*(np + ng - nc) + l);
          }
          cs(t).chi = gb(a);
          cs(t).s = gb(a+n);
          if (td) {
            TrkRate y;
            for (int e = 0; e < 2; ++e) {
              TrkWas &w = e ? y.b : y.a;
              const int l = e*nl;
              for (int d = 0; wtd && d < 2; ++d) {w.g[d] = fl(l+nl-2+d);}
              w.s = fl(l); w.c = fl(l+1);
              for (int d = 0; nc > 2 && d < 3; ++d) {w.b[d] = fl(l+2+d);}
            }
            rt(t) = y;
          }
          if (nc > 2) {
            be(t).a = gb(a+2*n); be(t).b = gb(a+3*n);
            be(t).c = gb(a+4*n); be(t).d = gb(a+5*n);
          }
        }
      });
    };
    copy(true);
    std::vector<int64_t> o;
    for (int64_t r : D.rb) {o.push_back(nv*r);}
    TrkAll(gb, o, D);
    copy(false);
    TrkSpent(gb);
  }
  TrkPhase("ph:trk_grad");
  // S's change over half a cell along r, theta, phi: the two one-sided slopes per optical
  // depth, each weighted by its neighbour's optical depth (exact for S linear in optical
  // depth; an opaque body beside a vacuum keeps its own S)
  // Neighbours together thinner than the cell do not resolve its slope: they count over the
  // cell's own depth.  S >= 0 at every place of the cell if the three changes add up to <=
  // S: the slope is scaled to that where it exceeds it, elsewhere it stays the linear one
  // An x1 end: a mirror's cell has itself beyond, a periodic one the other end's, an open
  // one nothing (its cell's slope is that to the inner one; what the solver takes of it at
  // that face: EndSlope)
  // (w: the cells as they are; as they were at the step's I^n; at x)
  auto iv = D.iv;
  const TrkPlace pl = D.pl;
  const bool per = D.per, m0 = D.mir[0], m1 = D.mir[1];
  auto grad = [&](const int w) {
  Kokkos::parallel_for("trk_grad", Kokkos::RangePolicy<DevExeSpace>(0, D.nc*n3),
  KOKKOS_LAMBDA(const int t) {
    auto cell = [&](const int64_t e) {
      TrkCell x = cs(e);
      if (w > 0) {
        x.chi *= 1 - static_cast<TrkReal>((w == 1) ? rt(e).a.c : rt(e).b.c);
        x.s *= 1 - static_cast<TrkReal>((w == 1) ? rt(e).a.s : rt(e).b.s);
      }
      return x;
    };
    const TrkPos p = ce.Pos(t);
    if (ce.Off(p)) {return;}
    const int i = p.i, j = p.j, k = p.k;
    const TrkShell h = ce.sh(i);
    const TrkCell c = cell(t), z = {0.0, c.s};
    auto sl = [&](const TrkCell l, const TrkReal hl, const TrkReal h, const TrkCell u,
                  const TrkReal hu) {return TrkRise(c, l, hl, h, u, hu);};
    auto next = [&](const TrkPos &o, const int f) {
      const TrkPos a = ce.Next(o, f);
      return ce.Off(a) ? TrkCell{0.0, 0.0} : cell(ce.Cell(a));
    };
    // the cell below or above: across layers the finer cells' volume mean, or the coarser
    // cell's own lateral slope taken to this column
    auto nb = [&](const int ii) {
      const int n2 = ce.sh(ii).n2;
      TrkPos a = p;
      a.i = ii;
      if (n2 == h.n2) {return cell(ce.Cell(a));}
      TrkCell o = {0.0, 0.0};
      if (n2 > h.n2) {
        const int q = n2/h.n2, q3 = ce.flat ? 1 : q;
        TrkReal v = 0.0;
        for (int b = 0; b < q*q3; ++b) {
          a.j = j*q + b/q3;
          a.k = k*q3 + b % q3;
          const int64_t e = ce.Cell(a);
          const TrkCell x = cell(e);
          const TrkReal y = 1/iv(e/n3);
          v += y;
          o.chi += y*x.chi;
          o.s += y*x.s;
        }
        o.chi /= v;
        o.s /= v;
        return o;
      }
      const int q = h.n2/n2;
      a.j = j/q;
      a.k = ce.flat ? k : k/q;
      o = cell(ce.Cell(a));
      const TrkReal b = TrkRise(o, next(a, 2), 1.0, 1.0, next(a, 3), 1.0);
      const TrkReal d = TrkRise(o, next(a, 4), 1.0, 1.0, next(a, 5), 1.0);
      const TrkReal y = TrkReal(2*(j - a.j*q) + 1)/q - 1, x = TrkReal(2*(k - a.k*q) + 1)/q - 1;
      const TrkReal f = o.s/(Kokkos::fabs(b) + Kokkos::fabs(d) + TrkReal(1e-35));
      o.s += Kokkos::fmin(f, TrkReal(1.0))*(y*b + x*d);
      return o;
    };
    TrkSlope g;
    const bool lo = (i == 0), hi = (i == n1 - 1);
    const int im = lo ? (per ? n1 - 1 : 0) : i - 1, ip = hi ? (per ? 0 : i) : i + 1;
    g.a = sl((!lo || per) ? nb(im) : (m0 ? c : z), hr(im), hr(i),
             (!hi || per) ? nb(ip) : (m1 ? c : z), hr(ip));
    g.b = sl(next(p, 2), 1.0, 1.0, next(p, 3), 1.0);
    g.c = sl(next(p, 4), 1.0, 1.0, next(p, 5), 1.0);
    // (from the crossings' mean place on, TrkPlace)
    float v[3] = {0.0f, 0.0f, 0.0f};
    if (dop) {
      const TrkVec b = be(t);
      const TrkWas r = (w == 0) ? TrkWas() : ((w == 1) ? rt(t).a : rt(t).b);
      v[0] = static_cast<float>(b.a) - r.b[0];
      v[1] = static_cast<float>(b.b) - r.b[1];
      v[2] = static_cast<float>(b.c) - r.b[2];
    }
    Real X[3];
    pl(t/n3, v, X);
    const TrkReal f = TrkReal(1 - 1e-6)*c.s/(Kokkos::fabs(g.a)*(1 + Kokkos::fabs(X[0])) +
                                             Kokkos::fabs(g.b)*(1 + Kokkos::fabs(X[1])) +
                                             Kokkos::fabs(g.c)*(1 + Kokkos::fabs(X[2])) +
                                             TrkReal(1e-35));
    if (f < 1) {g.a *= f; g.b *= f; g.c *= f;}
    if (w == 0) {
      gd(t) = g;
      return;
    }
    const TrkSlope n = gd(t);
    // (S/gamma^4 as the walk has it, TrkPack; y1: what the past state's 1/gamma^4 is above)
    Real y = 1.0, y1 = 0.0;
    TrkWas &r = (w == 1) ? rt(t).a : rt(t).b;
    if (dop) {
      const TrkVec b = be(t);
      const Real u = 1.0/(static_cast<Real>(b.d)*b.d), a = TrkGamWas(b, r);
      y = u*u;
      y1 = y*a*(2.0 - a)/((1.0 - a)*(1.0 - a));
    }
    r.g[0] = static_cast<float>(y*(n.a - g.a) - y1*g.a);
    r.g[1] = static_cast<float>(y*(n.b - g.b) - y1*g.b);
    r.g[2] = static_cast<float>(y*(n.c - g.c) - y1*g.c);
  });
  };
  grad(0);
  if (q != 0.0) {
    if (wtd) {   // (comoving, before TrkWalkRate)
      Kokkos::parallel_for("trk_ratec", Kokkos::RangePolicy<DevExeSpace>(0, D.nc*n3),
      KOKKOS_LAMBDA(const int t) {rt(t).a.g[2] = rt(t).a.c; rt(t).b.g[2] = rt(t).b.c;});
    } else {
      grad(1);
      if (v0 != 0.0) {grad(2);}
    }
    if (dop) {TrkWalkRate(D);}
  }
  if (D.mn != nullptr) {TrkShellLanes(D, dop);}   // (S about the cells' centres)
  // (cln_nbon: what an end cell sends per its own J, RaysNoBath: S level or on its own slope.
  // The shared values follow E, in which the bath's light is: that is not the cells' own)
  if (D.wall) {
    if (!D.told && D.me == 0 && cln_verbose > 0) {TrkNodesCount(D);}
    D.told = true;
    if (!td) {TrkNodes(D, dop);}   // (td: batch by batch, TrkWindow)
  }
  TrkPack(D, dop);
}

//----------------------------------------------------------------------------------------
//! \fn void TrkWalkRate
//! \brief the past states' S and chi (TrkWas) as TrkOne has them: S/gamma^4 and chi gamma

void TrkWalkRate(TrkData &D) {
  auto be = D.be;
  auto rt = D.rt;
  Kokkos::parallel_for("trk_rate", Kokkos::RangePolicy<DevExeSpace,
                       Kokkos::IndexType<int64_t>>(0, static_cast<int64_t>(D.nc)*D.n3),
  KOKKOS_LAMBDA(const int64_t t) {
    const TrkVec b = be(t);
    TrkRate y = rt(t);
    for (int e = 0; e < 2; ++e) {
      TrkWas &r = e ? y.b : y.a;
      const Real a = TrkGamWas(b, r), g = 1.0 - a, h = a/(1.0 + sqrt(g));   // (1 - gamma_V/gamma)
      r.c = static_cast<float>(r.c + (1.0 - r.c)*h);
      r.s = static_cast<float>(r.s - (1.0 - r.s)*(a*(2.0 - a)/(g*g)));
    }
    rt(t) = y;
  });
}

namespace {
// what the values shared at a cell's 27 places are above its own (TrkNodes), of the cells at(t)
// = (chi, S or E).  go: at the lines' two ends and at an open side no cell lies beyond, the
// value goes on as it came to the cell's middle (level there, the light of an opaque end cell
// held no flux: first order)
// with ray_trk_sf (go) one S at a shared place, the cells' own values
// S + s (E_n - E) there by their depths; each cell goes to it by 1 - e^-t of its own depth t: an
// opaque cell's surface is its own beside a thin one, which keeps its own S.  Else each cell
// holds its S - E at all its faces: between opaque cells a step of S there, 3/4 step/(dB/dtau) of
// the flux
struct TrkHolds {   // (s: what is shared, S or E; o, g: S, dS/dE)
  Real chi, s, o, g;
};
struct TrkGas {Real x, d, s;};   // (ln chi, ln rho, 4 ln T)
struct TrkSharer {
  int n1;
  bool one, per, m0, m1, go;   // (per: with both m)
  TrkCells ce;
  DvceArray1D<TrkReal> hr, iv;
  VetKapLaw kap;
  TrkSharer(const TrkData &D, const bool go_) :
    n1(D.n1), one(D.kd == 0), per(D.per), m0(D.mir[0]), m1(D.mir[1]), go(go_),
    ce(D.ce), hr(D.hr), iv(D.iv), kap(D.kap) {}
  KOKKOS_INLINE_FUNCTION TrkPos Pos(const int64_t t) const {return ce.Pos(one ? t*ce.n : t);}
  template <class A>
  KOKKOS_INLINE_FUNCTION
  void Get(const int64_t t, const TrkPos &p, const A &at, Real (&s)[TRK_NW]) const {
    const TrkHolds c0 = at(t);
    Real wm[TRK_NW], sm[TRK_NW], gm[TRK_NW];   // of delta, delta (S - s E), delta s
    Real en[TRK_NW], cl[TRK_NW], w1[TRK_NW];   // (a cell's own E, e^-delta/delta, 1/delta)
    Real rm[TRK_NW], dm[TRK_NW];   // of delta E; the largest delta
    auto cell = [&](const TrkPos &x) {return at(one ? ce.Cell(x)/ce.n : ce.Cell(x));};
    // the cell of shell ii in the column of x (a place of shell p.i)
    auto column = [&](const TrkPos &x, const int ii) {
      TrkPos a = x;
      a.i = ii;
      const int n0 = ce.sh(p.i).n2, n2 = ce.sh(ii).n2;
      if (n2 == n0) {return cell(a);}
      if (n2 < n0) {
        const int q = n0/n2;
        a.j = x.j/q;
        a.k = ce.flat ? x.k : x.k/q;
        return cell(a);
      }
      const int q = n2/n0, q3 = ce.flat ? 1 : q;
      TrkHolds o = {0.0, 0.0, 0.0, 0.0};
      Real v = 0.0;
      for (int b = 0; b < q*q3; ++b) {
        a.j = x.j*q + b/q3;
        a.k = x.k*q3 + b % q3;
        const TrkHolds e = cell(a);
        const Real y = 1.0/iv(ce.Cell(a)/ce.n);
        v += y;
        o.chi += y*e.chi;
        o.s += y*e.s;
        o.o += y*e.o;
        o.g += y*e.g;
      }
      o.chi /= v;
      o.s /= v;
      o.o /= v;
      o.g /= v;
      return o;
    };
    Real w[TRK_NW];   // sums of 1/delta, S/delta
    for (int b = 0; b < 3; ++b) {
      for (int c = 0; c < 3; ++c) {
        TrkPos x = p;
        bool on = true;
        if (!one) {
          const int fb = (b == 2) ? 3 : 2, fc = (c == 2) ? 5 : 4;
          if (b != 1) {x = ce.Next(p, fb);}
          if (c != 1) {
            // (behind a quarter's edge theta and phi have changed places)
            const bool ov = (b != 1) && ce.Over(p, fb);
            x = ce.Next(x, ov ? fc - 2 : fc);
            if (b != 1 && ce.g == TRK_CS) {
              const int64_t z = ce.Cell(x);
              on = (z != ce.Cell(ce.Next(p, fb)) && z != ce.Cell(ce.Next(p, fc)));
            }
          }
          on = on && !ce.Off(x);
        } else {
          on = (b == 1 && c == 1);
        }
        for (int a = 0; a < 3; ++a) {
          const int e = 9*a + 3*b + c, i_ = p.i + a - 1;
          const int ii = !per ? i_ : ((i_ < 0) ? n1 - 1 : ((i_ == n1) ? 0 : i_));
          w[e] = s[e] = wm[e] = sm[e] = gm[e] = 0.0;
          en[e] = cl[e] = w1[e] = rm[e] = dm[e] = 0.0;
          if (!on || ii < 0 || ii >= n1) {continue;}
          const TrkHolds y = column(x, ii);
          w[e] = TrkNodeW(y.chi, 0.5*hr(ii));
          s[e] = w[e]*(y.s - c0.s);
          if (go) {
            wm[e] = 1.0/w[e];
            gm[e] = wm[e]*y.g;
            sm[e] = wm[e]*(y.o - c0.o) - gm[e]*(y.s - c0.s);
            en[e] = y.s - c0.s;
            cl[e] = w[e]*Kokkos::exp(-wm[e]);
            w1[e] = w[e];
            rm[e] = wm[e]*en[e];
            dm[e] = wm[e];
          }
        }
      }
    }
    for (int d = 1; d <= 9; d *= 3) {   // (a side takes in the middle: phi, theta, r)
      for (int e = 0; e < TRK_NW; ++e) {
        const int m = (e/d) % 3;
        if (m != 1) {
          const int o = e + (1 - m)*d;
          w[e] += w[o];
          s[e] += s[o];
          wm[e] += wm[o];
          sm[e] += sm[o];
          gm[e] += gm[o];
          rm[e] += rm[o];
          dm[e] = Kokkos::fmax(dm[e], dm[o]);
        }
      }
    }
    // Light that only crosses a clear cell does not fall on an opaque one beside it: what a cell
    // is brighter than the gas at the place (E there by the depths themselves) counts there less
    // the share that crosses it and not the deepest cell at the place, e^-delta - e^-D (cells
    // alike in depth: all of it, a smooth field keeps its second order).  One value for all
    // cells there
    for (int e = 0; go && e < TRK_NW; ++e) {
      const Real r = rm[e]/wm[e], g = Kokkos::exp(-dm[e]);
      const int a = e/9, b = (e/3) % 3, c = e % 3;
      Real o = 0.0;
      for (int z = 0; z < 8; ++z) {   // (its cells: along each axis the side's and the middle's)
        if (((z & 4) && a == 1) || ((z & 2) && b == 1) || ((z & 1) && c == 1)) {continue;}
        const int n = 9*((z & 4) ? 1 : a) + 3*((z & 2) ? 1 : b) + ((z & 1) ? 1 : c);
        o += Kokkos::fmax(en[n] - r, 0.0)*(cl[n] - g*w1[n]);
      }
      s[e] -= o;
    }
    for (int e = 0; e < TRK_NW; ++e) {s[e] /= w[e];}
    for (int e = 0; go && e < 9 && n1 > 1; ++e) {
      if (p.i == 0 && !m0) {s[e] = 2.0*s[9+e] - s[18+e];}
      if (p.i == n1 - 1 && !m1) {s[18+e] = 2.0*s[9+e] - s[e];}
    }
    for (int f = 2; go && f < 6 && (ce.op[0] || ce.op[1]); ++f) {
      if (one || !ce.Off(ce.Next(p, f))) {continue;}
      const int d = (f < 4) ? 3 : 1, g = (f & 1) ? -d : d;   // (inwards)
      for (int e = 0; e < TRK_NW; ++e) {
        if ((e/d) % 3 == ((f & 1) ? 2 : 0)) {s[e] = 2.0*s[e+g] - s[e+2*g];}
      }
    }
    const Real q = go ? -Kokkos::expm1(-c0.chi*hr(p.i)) : 0.0;
    for (int e = 0; e < TRK_NW; ++e) {   // (of what is shared to the cell's S)
      const Real y = c0.g*s[e];
      s[e] = go ? y + q*((sm[e] + gm[e]*s[e])/wm[e] - y) : y;
    }
  }
  // (D.ld) one over the depths from cell t at p to the six neighbours' centres, those over
  // t_a + t_b (VetKirch; no cell there: 1), of the gas own(cell)
  template <class A>
  KOKKOS_INLINE_FUNCTION
  void Depths(const int64_t t, const TrkPos &p, const A &own, float (&ph)[6]) const {
    auto gas = [&](const TrkPos &x) {return own(one ? ce.Cell(x)/ce.n : ce.Cell(x));};
    auto side = [&](const TrkPos &x) {   // (as column: finer cells by their mean)
      TrkPos a = x;
      const int n0 = ce.sh(p.i).n2, n2 = ce.sh(x.i).n2;
      if (n2 <= n0) {
        a.j = x.j/(n0/n2);
        a.k = x.k/(n0/n2);
        return gas(a);
      }
      const int q = n2/n0;
      TrkGas o = {0.0, 0.0, 0.0};
      for (int b = 0; b < q*q; ++b) {
        a.j = x.j*q + b/q;
        a.k = x.k*q + b % q;
        const TrkGas e = gas(a);
        o.x += e.x/(q*q);
        o.d += e.d/(q*q);
        o.s += e.s/(q*q);
      }
      return o;
    };
    // the cell m cells from p through its face f, whether there is one
    auto to = [&](const int f, const int m, TrkPos &x) {
      x = p;
      if (f < 2) {
        x.i = p.i + m*(2*f - 1);
        if (per) {x.i = (x.i + 2*n1) % n1;}
        return x.i >= 0 && x.i < n1;
      }
      if (one) {return false;}
      const int e = ce.Over(p, f) ? f ^ 7 : f;   // (its far face)
      x = ce.Next(p, f);
      if (m == 2) {
        if (ce.End(p, f) || ce.End(x, e)) {return false;}
        x = ce.Next(x, e);
      }
      return !ce.Off(x);
    };
    const TrkGas g0 = own(t);
    const Real o0 = kap(g0.d, g0.s);
    TrkGas gn[6];
    TrkPos xn[6];
    bool on[6];
    for (int f = 0; f < 6; ++f) {
      on[f] = to(f, 1, xn[f]);
      if (on[f]) {gn[f] = (f < 2) ? side(xn[f]) : gas(xn[f]);}
    }
    for (int f = 0; f < 6; ++f) {
      ph[f] = 1.0f;
      if (!on[f]) {continue;}
      const TrkPos x = xn[f];
      const TrkGas g = gn[f];
      // (in one shell the widths are alike)
      const Real h0 = (f < 2) ? hr(p.i) : 1.0, h1 = (f < 2) ? hr(x.i) : 1.0;
      Real p0 = 0.0, p1 = 0.0;   // (VetRhoPart, as KirchFaces)
      if (g.d != g0.d) {
        const int o = f ^ 1;
        const Real e = (g.d - g0.d)/(h0 + h1);
        Real a = e, b = e;
        if (on[o] && !ce.End(p, o)) {
          a = (g0.d - gn[o].d)/(h0 + ((f < 2) ? hr(xn[o].i) : 1.0));
        }
        TrkPos y;
        if (to(f, 2, y)) {
          b = (((f < 2) ? side(y) : gas(y)).d - g.d)/(h1 + ((f < 2) ? hr(y.i) : 1.0));
        }
        p0 = VetRhoPart(a, e);
        p1 = VetRhoPart(e, b);
      }
      ph[f] = static_cast<float>(1.0/VetKirch(kap, {g0.d, g0.s, g0.x - g0.d, o0, p0},
         {g.d, g.s, g.x - g.d, (g.d == g0.d) ? o0 : kap(g.d, g.s), p1}, h0*exp(g0.x),
         h1*exp(g.x)));
    }
  }
};
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void TrkNodes
//! \brief ray_trk_wall: the values of S that the cells share (TrkNodeW), of every cell of the
//! star (each rank holds them all: no exchange).  Between shells of finer and coarser
//! columns a cell sees the finer ones' mean, so there the two sides' values differ; at a
//! pole an edge is shared with the cell across it, not by all around it; at a corner of the
//! cube three cells touch.  The shell-mean star (kd = 0): along r alone.  Beyond a mirror
//! at an x1 end lies the cell itself, beyond a periodic one the other end's shell, beyond an
//! open end or side nothing.
//! ray_trk_sf (D.eg): E is shared, a cell's S follows it by its dS/dE (sc_trk_face.cpp)

void TrkNodes(TrkData &D, const bool dop) {
  const int64_t nt = static_cast<int64_t>(D.nc)*D.n3;
  if (static_cast<int64_t>(D.nw.size()) != nt*TRK_NW) {
    D.nw = DvceArray1D<float>();
    D.nw = DvceArray1D<float>("trk_nw", nt*TRK_NW);
  }
  D.nw0 = 0;
  D.nws = TRK_NW;
  const bool sfe = (D.eg.size() > 0);
  const TrkSharer sh(D, sfe);
  auto cs = D.cs;
  auto be = D.be;
  auto nw = D.nw;
  auto eg = D.eg;
  auto hr = D.hr;
  const int n1 = D.n1, n3 = D.n3;
  const bool one = (D.kd == 0), per = D.per, ld = D.ld;
  const TrkCells ce = D.ce;
  const int64_t ne = D.nge;
  if (ld && static_cast<int64_t>(D.dp.size()) != 6*nt) {
    D.dp = DvceArray1D<float>("trk_dp", 6*nt);
  }
  auto dp = D.dp;
  Kokkos::parallel_for("trk_nodes", Kokkos::RangePolicy<DevExeSpace,
                       Kokkos::IndexType<int64_t>>(0, nt),
  KOKKOS_LAMBDA(const int64_t t) {
    const TrkPos p = sh.Pos(t);
    if (sh.ce.Off(p)) {   // (outside a box's open sides: lines cross these places too; the
                          // memory is the build's, what another left in it)
      for (int e = 0; e < TRK_NW; ++e) {nw(TrkNodeNum(t, e, n3)) = 0.0f;}
      for (int f = 0; ld && f < 6; ++f) {dp((t/n3*6 + f)*n3 + t % n3) = 1.0f;}
      return;
    }
    auto at = [&](const int64_t c) {
      const TrkCell o = cs(c);
      return sfe ? TrkHolds{o.chi, eg(ne*c), o.s, eg(ne*c+1)} : TrkHolds{o.chi, o.s, o.s, 1.0};
    };
    if (ld) {
      float ph[6];
      sh.Depths(t, p, [&](const int64_t c) {
        const TrkCell y = cs(c);
        return TrkGas{log(static_cast<Real>(y.chi)), eg(ne*c+2), eg(ne*c+3)};
      }, ph);
      for (int f = 0; f < 6; ++f) {dp((t/n3*6 + f)*n3 + t % n3) = ph[f];}
    }
    Real s[TRK_NW];
    sh.Get(t, p, at, s);
    Real f = 1.0;
    if (dop) {
      const TrkVec b = be(t);
      const Real g = 1.0/(static_cast<Real>(b.d)*b.d);
      f = g*g;
    }
    if (sfe) {
      const Real lo = -(1.0 - 1.0e-6)*cs(t).s;
      for (int e = 0; e < TRK_NW; ++e) {
        nw(TrkNodeNum(t, e, n3)) = static_cast<float>(f*Kokkos::fmax(s[e], lo));
      }
      return;
    }
    for (int e = 0; e < TRK_NW; ++e) {nw(TrkNodeNum(t, e, n3)) = static_cast<float>(f*s[e]);}
  });
}

//----------------------------------------------------------------------------------------
//! \fn void TrkNodesOf
//! \brief ray_trk_sf with old light: the shared values (TrkNodes) of the cells of the shells [i0,
//! i1), from D.nw0 on, and what they are above those of the two past states, each of its own E,
//! dS/dE and chi (TrkRate) by the same rule: 0 to the last bit in a cell that has not changed
//! and whose neighbours have not

void TrkNodesOf(TrkData &D, const bool dop, const int i0, const int i1) {
  const int nv = D.nwt;
  D.nws = nv;
  const TrkSharer sh(D, true);
  const bool ld = D.ld;
  auto gs = D.gs;
  auto cs = D.cs;
  auto co = D.co;
  auto rt = D.rt;
  auto nw = D.nw;
  auto eg = D.eg;
  const int ns = (D.qr == 0.0) ? 1 : ((D.wv != 0.0) ? 3 : 2);
  const int64_t n = D.n3, w0 = D.nw0;
  Kokkos::parallel_for("trk_nodes_td", Kokkos::RangePolicy<DevExeSpace,
                       Kokkos::IndexType<int64_t>>(D.hs[i0].c0*n, D.hs[i1].c0*n),
  KOKKOS_LAMBDA(const int64_t t) {
    const TrkPos p = sh.Pos(t);
    const int64_t o = ((t - w0)/n*nv)*n + t % n;   // (a slot's lanes side by side)
    for (int e = 0; e < nv; ++e) {nw(o + e*n) = (e < TRK_NT) ? 0.0f : 1.0f;}
    if (sh.ce.Off(p)) {return;}
    const TrkOne x = co(t);   // (its S is S/gamma^4)
    Real v[TRK_NW];
    for (int q = 0; q < ns; ++q) {
      auto at = [&](const int64_t c) {
        TrkHolds y = {cs(c).chi, eg(2*c), cs(c).s, eg(2*c+1)};
        if (q > 0) {
          const TrkRate r = rt(c);
          const TrkWas &z = (q == 1) ? r.a : r.b;
          y.chi *= 1 - static_cast<TrkReal>(z.g[2]);
          y.s *= 1 - static_cast<TrkReal>(z.g[0]);
          y.o *= 1 - static_cast<TrkReal>(z.s);
          y.g -= z.g[1];
        }
        return y;
      };
      if (ld) {   // (of rho and T as held, floats: a cell that has not changed gives the same bits)
        float ph[6];
        sh.Depths(t, p, [&](const int64_t c) {
          const Real d = gs(6*c + 2*q), tg = gs(6*c + 2*q + 1);
          return TrkGas{log(at(c).chi), log(d), 4.0*log(tg)};
        }, ph);
        // (a past not asked for: as now)
        for (int l = q; l < ((q == ns - 1) ? 3 : q + 1); ++l) {
          for (int f = 0; f < 6; ++f) {nw(o + (TRK_NT + 6*l + f)*n) = ph[f];}
        }
      }
      Real s[TRK_NW];
      sh.Get(t, p, at, s);
      TrkWas z;
      if (q > 0) {z = (q == 1) ? rt(t).a : rt(t).b;}
      Real f = 1.0;
      if (dop) {
        for (int a = 0; a < 3; ++a) {
          const Real u = static_cast<Real>(x.b[a]) - z.b[a];
          f -= u*u;
        }
        f *= f;
      }
      const Real lo = -(1.0 - 1.0e-6)*x.s*(1.0 - z.s);
      for (int e = 0; e < TRK_NW; ++e) {
        const Real y = Kokkos::fmax(f*s[e], lo);
        if (q == 0) {v[e] = y;}
        nw(o + (q*TRK_NW + e)*n) = static_cast<float>((q == 0) ? y : v[e] - y);
      }
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn void TrkWindow
//! \brief TrkNodesOf for batch ib: its shells and one more each side (a crossing asks the next one
//! for S at their face), in the end of the store of the batch's light (TrkRanges leaves room;
//! what goes between the ranks lies elsewhere).  The next batch keeps those of its own shells.
//! Every pair of leaves and both ways ask for the same shells again: where all of them fit
//! (TrkRanges: D.nt) they are made once a pass

void TrkWindow(TrkData &D, const bool dop, const int ib) {
  int i0 = D.rg[ib].w0, i1 = D.rg[ib].w1;
  const bool all = (D.nt.size() > 0);
  if (all) {i0 = D.nti; i1 = D.n1;}
  if (D.wi[0] == i0 && D.wi[1] == i1) {return;}
  const int64_t n = static_cast<int64_t>(D.hs[i1].c0 - D.hs[i0].c0)*D.n3*D.nwt;
  if (all) {
    D.nw = D.nt;
  } else {
    const int64_t at = D.nq*static_cast<int64_t>(sizeof(Real)/sizeof(float)) - n;
    D.nw = DvceArray1D<float>(reinterpret_cast<float *>(D.q.data()) + at, n);
  }
  D.nw0 = static_cast<int64_t>(D.hs[i0].c0)*D.n3;
  TrkNodesOf(D, dop, i0, i1);
  D.wi[0] = i0;
  D.wi[1] = i1;
}

// the crossings in cells where the shared values are approximate (TrkNodes)
void TrkNodesCount(const TrkData &D) {
  auto sg = D.sg;
  auto sl = D.ce.sl;
  auto sh = D.ce.sh;
  const int n1 = D.n1, g = D.ce.g, w0 = D.ce.w[0], w1 = D.ce.w[1];
  int64_t n[3] = {0, 0, 0};
  Kokkos::parallel_reduce("trk_nodes_n", Kokkos::RangePolicy<DevExeSpace,
                          Kokkos::IndexType<int64_t>>(0, sg.size()),
  KOKKOS_LAMBDA(const int64_t s, int64_t &a, int64_t &b, int64_t &c) {
    const TrkSlt p = sl(sg(s).c);
    const int m = sh(p.i).n2;
    a += (p.i > 0 && sh(p.i-1).n2 != m) || (p.i < n1 - 1 && sh(p.i+1).n2 != m);
    b += (g != TRK_CS) && ((p.j == 0 && w0 == 2) || (p.j == m - 1 && w1 == 2));
    c += (g == TRK_CS) && (p.j == m/2 - 1 && p.k == m/2 - 1);
  }, n[0], n[1], n[2]);
  const Real x = 100.0/std::max<Real>(sg.size(), 1.0);
  std::printf("<rad_vet> ray_trk_wall: %lld crossings a lane; %% of them in cells beside "
              "another layer %.4f, at a pole %.4f, at the cube's corners %.4f\n",
              static_cast<long long>(sg.size()), n[0]*x, n[1]*x, n[2]*x);
}

//----------------------------------------------------------------------------------------
//! \fn void TrkPack
//! \brief the cells as the walk and the tallies read them (TrkOne), S about their crossings'
//! mean place (TrkPlace), and with it the past states' S (TrkWas): (S - S_V less the change of
//! what the place takes off)/(the new S)

void TrkPack(TrkData &D, const bool dop) {
  const int64_t nt = static_cast<int64_t>(D.nc)*D.n3;
  auto cs = D.cs;
  auto gd = D.gd;
  auto be = D.be;
  auto co = D.co;
  const TrkPlace pl = D.pl;
  auto rt = D.rt;
  const bool wall = D.wall;
  const bool old = (D.qr != 0.0 && rt.size() > 0) && !wall;   // (wall: S_c is the cell's)
  const int n3 = D.n3;
  Kokkos::parallel_for("trk_pack", Kokkos::RangePolicy<DevExeSpace,
                       Kokkos::IndexType<int64_t>>(0, nt),
  KOKKOS_LAMBDA(const int64_t t) {
    const TrkCell c = cs(t);
    const TrkSlope g = gd(t);
    TrkOne o = {c.chi, c.s, {0.0f, 0.0f, 0.0f}, {0.0f, 0.0f, 0.0f}};
    Real f = 1.0;
    if (dop) {
      const TrkVec b = be(t);
      const Real w = 1.0/(static_cast<Real>(b.d)*b.d);
      f = w*w;
      o.chi = c.chi*b.d;
      o.s = c.s*f;
      o.b[0] = static_cast<float>(b.a);
      o.b[1] = static_cast<float>(b.b);
      o.b[2] = static_cast<float>(b.c);
    }
    o.g[0] = static_cast<float>(f*g.a);
    o.g[1] = static_cast<float>(f*g.b);
    o.g[2] = static_cast<float>(f*g.c);
    const int s = t/n3;
    const Real s0 = o.s;
    Real X[3];
    pl(s, o.b, X);
    o.o = wall ? 0.0 : o.g[0]*X[0] + o.g[1]*X[1] + o.g[2]*X[2];
    o.s = s0 - o.o;
    if (old) {
      TrkRate y = rt(t);
      const Real i = (o.s > 0.0) ? 1.0/o.s : 0.0;
      y.a.s = static_cast<float>((s0*y.a.s - TrkShift(pl, s, o, X, y.a))*i);
      y.b.s = static_cast<float>((s0*y.b.s - TrkShift(pl, s, o, X, y.b))*i);
      rt(t) = y;
    }
    co(t) = o;
  });
}

//----------------------------------------------------------------------------------------
//! \fn void TrkCut
//! \brief the lines' parts below the ray cut

void TrkCut(TrkData &D, const int ic) {
  D.ic = ic;
}

//----------------------------------------------------------------------------------------
//! \fn void TrkHold
//! \brief the crossings that hold the lag (TrkPts) for the interval m, both stars'

// f(s, x, e) of a line's stretches (TrkPts): as many crossings each as fit into the length h
// (twice, in the lines' units; 1: every crossing its own) and into the largest one, mr, of
// their slots
template <class S, class R, class F>
KOKKOS_INLINE_FUNCTION
void TrkHoldLine(const S &sg, const R &mr, const int a, const int e, const TrkReal xu,
                 const int h, const F &f) {
  int l = 0, b = a, x0 = 0;
  for (int s = a; s < e; ++s) {
    const auto g = sg(s);
    const int n = 2*TrkLen(g.len, xu), o = mr(g.c), k = (o < h) ? o : h;
    if (s > a && (k <= 1 || l + n > k)) {
      f(b, x0, 2*x0 + l);
      b = s;
      x0 += l;
      l = 0;
    }
    l += n;
  }
  if (e > a) {f(b, x0, 2*x0 + l);}
}

void TrkHold(TrkData &D, const int m) {
  TrkPts P;
  P.m = m;
  const int hm = static_cast<int>(std::floor(std::pow(2.0, 0.25*m)));
  const TrkReal xu = D.xu;
  auto sg = D.sg;
  auto s0 = D.s0;
  // (a line turns against the radius within r, and the lag with it, however long c dt is; in
  // a box it does not turn)
  DvceArray1D<int> mr("trk_pr", D.nc);
  {
    auto h = Kokkos::create_mirror_view(mr);
    for (int i = 0; i < D.n1; ++i) {
      const Real y = D.hor * (D.rf[i] + D.rf[i+1])*xu;   // (2 hr_ r)
      const int k = (D.ce.g == TRK_CART) ? 1000000000 :
                    static_cast<int>(std::min(std::max(y, Real(1.0)), Real(1.0e9)));
      for (int c = D.hs[i].c0; c < D.hs[i+1].c0; ++c) {h(c) = k;}
    }
    Kokkos::deep_copy(mr, h);
  }
  P.p0 = DvceArray1D<int>("trk_p0", D.nl + 1);
  auto p0 = P.p0;
  Kokkos::parallel_scan("trk_hold0", Kokkos::RangePolicy<DevExeSpace>(0, D.nl + 1),
  KOKKOS_LAMBDA(const int l, int &k, const bool last) {
    if (last) {p0(l) = k;}
    if (l == p0.extent_int(0) - 1) {return;}
    int c = 0;
    TrkHoldLine(sg, mr, s0(l), s0(l+1), xu, hm, [&](const int, const int, const int) {++c;});
    k += c;
  });
  int e = 0;
  Kokkos::deep_copy(e, Kokkos::subview(P.p0, D.nl));
  P.n = e;
  P.s = DvceArray1D<int>("trk_ps", e);
  P.x = DvceArray1D<int>("trk_px", e);
  P.e = DvceArray1D<int>("trk_pe", e);
  P.v = DvceArray1D<float>("trk_pv", e);
  P.w = DvceArray1D<float>("trk_pw", e);
  P.q = DvceArray1D<TrkSpan>("trk_pq", e);
  auto s_ = P.s, x_ = P.x, e_ = P.e;
  auto v_ = P.v, w_ = P.w;
  auto q_ = P.q;
  Kokkos::parallel_for("trk_hold", Kokkos::RangePolicy<DevExeSpace>(0, D.nl),
  KOKKOS_LAMBDA(const int l) {
    int k = p0(l);
    TrkHoldLine(sg, mr, s0(l), s0(l+1), xu, hm, [&](const int s, const int x, const int y) {
      s_(k) = s;
      x_(k) = x;
      e_(k++) = y;
    });
    for (int j = p0(l); j < k; ++j) {
      const int b = (j + 1 < k) ? s_(j+1) : s0(l+1);
      Real v = 0.0, w = 0.0;
      int X = x_(j);
      for (int i = s_(j); i < b; ++i) {
        const Real f = sg(i).len;
        const int n = TrkLen(sg(i).len, xu);
        const Real z = 2*(X + n) - e_(j);
        X += 2*n;
        v += f;
        w += f*z*z;
      }
      v_(j) = static_cast<float>(1.0/v);
      w_(j) = (b - s_(j) > 1 && w > 0.0) ? static_cast<float>(1.0/w) : 0.0f;
      const int ca = sg(s_(j)).c, cb = sg(b-1).c;
      q_(j) = {s_(j), b - 1, e_(j), (ca > cb) ? ca : cb, v_(j), w_(j), 0, 0};
    }
  });
  {   // (the rows)
    auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), P.q);
    std::vector<int> sh(D.nc);
    for (int i = 0; i < D.n1; ++i) {
      for (int c = D.hs[i].c0; c < D.hs[i+1].c0; ++c) {sh[c] = i;}
    }
    P.up.assign(D.n1 + 1, 0);
    for (int j = 0; j < P.n; ++j) {++P.up[sh[h(j).c]];}
    for (int i = D.n1; i > 0; --i) {P.up[i-1] += P.up[i];}
    std::vector<int> at(P.up.begin() + 1, P.up.end());
    for (int j = 0; j < P.n; ++j) {h(j).p = at[sh[h(j).c]]++;}
    Kokkos::deep_copy(P.q, h);
  }
  int64_t n = P.n;
  P.na = n;
#if MPI_PARALLEL_ENABLED
  if (D.nr > 1) {
    MPI_Allreduce(&n, &P.na, 1, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
    MPI_Exscan(&n, &P.a0, 1, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
    if (D.me == 0) {P.a0 = 0;}
  }
#endif
  D.pt = P;
  D.nh = D.n3 + 1;
  D.ah = 0;
  D.rgc = -1;   // (the pieces know their places)
  if (D.mn != nullptr) {
    D.mn->pt = P;
    D.mn->nh = D.nh;
    D.mn->ah = D.n3;
    D.mn->rgc = -1;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void TrkRanges
//! \brief the batches (TrkRange) for the present ray cut: as many shells as the store holds
//! the light of, and the pieces of lines in each.  With old light the store (D.nqb) holds the
//! light, the crossings' mean S and the cells' shared values: those of all cells (TrkWindow)
//! if that adds no more batches than it saves windows, else those of each batch's own shells

// (their floats)
static int64_t TrkAllNodes(const TrkData &D, const int i0) {
  return static_cast<int64_t>(D.hs[D.n1].c0 - D.hs[i0].c0)*D.n3*D.nwt;
}

void TrkRanges(TrkData &D) {
  const int64_t rl = static_cast<int64_t>(sizeof(TrkLight))*D.n3, re = sizeof(Real);
  const int64_t row0 = D.nq*re/rl;
  // (the store's parts: the light's rows, its mean S, all cells' values at the end)
  auto part = [&]() {
    if (!D.win || D.nqb == 0) {return;}
    TrkReal *q = D.q.data();
    const int64_t m = D.rgq*D.n3;
    D.qs = DvceArray1D<TrkReal>(D.rgw ? q + 3*m : q + D.nqs, D.rgw ? m : row0*D.n3);
    const int64_t n = TrkAllNodes(D, D.nti);
    D.nt = DvceArray1D<float>();
    if (D.rgw) {D.nt = DvceArray1D<float>(reinterpret_cast<float *>(q) +
                                          D.nqb*(re/static_cast<int64_t>(sizeof(float))) - n, n);}
  };
  if (D.rgc == D.ic && D.rgb == D.nqb && D.rgl == row0) {part(); return;}
  D.rgc = D.ic; D.rgb = D.nqb; D.rgl = row0;
  D.rg.clear();
  int64_t rows = row0;
  bool win = D.win;   // (the shared values lie in the light's part)
  const int n1 = D.n1, ic = std::min(D.ic, n1), nlf = D.lf.size() - 1;
  const int up = std::max(ic - 1, 0);   // (outwards: the exits of the shell below the cut)
  // the shells [a, b) and one more each side fit for every leaf both ways, with their cells'
  // shared values (TrkWindow) behind the light, in rows of it
  auto from = [&](const int a) {return (a == ic) ? up : a;};
  auto fit = [&](const int a, const int b) {
    int64_t n = 0, v = 0;
    for (int q = 0; q < 2*nlf; ++q) {
      const unsigned *e = &D.pe[q*(n1 + 1)];
      n = std::max(n, static_cast<int64_t>(e[b] - e[(q & 1) ? from(a) : a]));
    }
    if (win) {
      const int64_t c = D.hs[std::min(b + 1, n1)].c0 - D.hs[std::max(from(a) - 1, 0)].c0;
      v = (c*D.nwt*static_cast<int64_t>(sizeof(float)) - 1)/
          static_cast<int64_t>(sizeof(TrkLight)) + 1;
    }
    return n + v <= rows;
  };
  const TrkRungs &N = D.rn;
  // (two halves of a branch at once, below: they share a window)
  auto mate = [&](const int f) {
    return ((D.lo[D.me] + f) % 2 == 0) ? std::min(f + 2, nlf) : f + 1;
  };
  auto low = [&](const int y) {return (y > 0) ? N.k[y-1] : ic;};
  auto high = [&](const int y) {return (y < N.n) ? N.k[y] : n1;};
  // the shells [lo, hi) in batches, from the top down
  using Part = std::pair<int, int>;
  auto cut = [&](const int lo, const int hi) {
    std::vector<Part> p;
    for (int b = hi, a; b > lo; b = a) {
      for (a = b - 1; a > lo && fit(a - 1, b); ) {--a;}
      p.push_back({a, b});
    }
    return p;
  };
  if (D.win && D.nqb > 0) {
    D.nti = std::max(from(ic) - 1, 0);
    auto num = [&]() {   // (-1: a shell alone does not fit)
      int n = 0;
      for (int y = 0; y <= N.n; ++y) {
        for (const Part &p : cut(low(y), high(y))) {
          if (!fit(p.first, p.second)) {return -1;}
          ++n;
        }
      }
      return n;
    };
    const int n0 = num();
    win = false;
    rows = (D.nqb*re - TrkAllNodes(D, D.nti)*static_cast<int64_t>(sizeof(float)))/
           (rl + D.n3*static_cast<int64_t>(sizeof(TrkReal)));
    const int na = (rows > 0) ? num() : -1;
    int nw = 0;   // (a window for each range on the way in and out, the turn's once)
    for (int f = 0; f < nlf; f = (N.n == 0) ? mate(f) : nlf) {nw += std::max(2*n0 - 1, 0);}
    if (na < 0 || (n0 >= 0 && 2*nlf*(na - n0) > nw - 1)) {win = true; rows = row0;}
    if (D.me == 0 && D.whole != static_cast<int>(!win)) {
      std::printf("<rad_vet> ray_trk: the cells' shared values (%.2f GB of a store of %.2f) made "
                  "once %s, %d ranges of shells (otherwise %d)\n",
                  TrkAllNodes(D, D.nti)*sizeof(float)/1.0e9, D.nqb*re/1.0e9,
                  win ? "a range" : "a pass", win ? n0 : na, win ? na : n0);
      D.whole = !win;
    }
  }
  D.rgq = rows;
  D.rgw = D.win && !win;
  part();
  // way go of the leaves [f0, f1), shell range by shell range: they share a window
  auto put = [&](const std::vector<Part> &p, const int f0, const int f1, const int go,
                 const int y, int op) {
    for (size_t j = 0; j < p.size(); ++j) {
      const Part &r = p[go ? p.size() - 1 - j : j];
      const int a = go ? from(r.first) : r.first, w = std::max(from(r.first) - 1, 0);
      for (int f = f0; f < f1; ++f) {
        D.rg.push_back({f, go, a, r.second, D.pe[(2*f + go)*(n1 + 1) + a], 0, 0, y, op, false,
                        w, std::min(r.second + 1, n1)});
        op = -1;
      }
    }
  };
  if (N.n == 0) {   // (two halves of a branch at once: no more open sums than one by one)
    std::vector<Part> p = cut(ic, n1);
    if (p.empty()) {p.push_back({n1, n1});}   // (the cut at the top: the exits below it)
    for (int f = 0, g; f < nlf; f = g) {
      g = mate(f);
      if (ic < n1) {put(p, f, g, 0, 0, -1);}
      put(p, f, g, 1, 0, -1);
    }
  } else {   // layer by layer: all lines down to a rung, its light handed on, the next layer
    if (N.k[0] < ic + 2) {TrkFatal("ray_trk_merge: a rung at the ray cut");}
    for (int go = 0; go < 2; ++go) {
      for (int q = 0; q <= N.n; ++q) {
        const int y = go ? q : N.n - q;
        put(cut(low(y), high(y)), 0, nlf, go, y,
            (q == 0) ? -1 : go ? y - 1 : y);
      }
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
  for (TrkRange &r : D.rg) {q.push_back(q.back() + 2*(D.lf[r.f+1] - D.lf[r.f]));}
  auto s0 = D.s0, tu = D.tu, tv = D.tv;
  auto sg = D.sg;
  auto pe = D.rn.e;
  const bool rung = (D.rn.n > 0);
  const bool pts = (D.pt.p0.size() > 0);
  auto p0_ = D.pt.p0, ps = D.pt.s, px = D.pt.x;
  const TrkReal xu = D.xu;
  for (int fill = 0; fill < 2; ++fill) {
    int at = 0;
    if (fill == 1) {
      const int n = D.rg.empty() ? 0 : D.rg.back().p1;
      D.pc = DvceArray1D<TrkPiece>();
      D.pc = DvceArray1D<TrkPiece>("trk_pc", n);
    }
    auto pc = D.pc;
    for (TrkRange &r : D.rg) {
      const int l0 = D.lf[r.f], go = r.go, p0 = at;
      const int cc = D.hs[ic].c0, ca = std::max(D.hs[r.i0].c0, cc), cb = D.hs[r.i1].c0;
      int n = 0;
      Kokkos::parallel_scan("trk_piece", Kokkos::RangePolicy<DevExeSpace>(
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
          // (3 also where a merged line starts; a tangent's way in that starts outwards: st)
          const TrkEnd z = rung ? pe(2*l + d) : TrkEnd{-1, 0, 0};
          const int kind = way ? ((z.g >= 0) ? ((go && z.w >= 0) ? 0 : 3) : 1) :
                                 ((go && sg(s - st).c < cc) ? 2 : 0);
          int x = 0, h = 0;
          if (pts) {   // (its stretch, then on to s)
            int a = p0_(l), b = p0_(l+1);
            while (b - a > 1) {
              const int q = (a + b)/2;
              if (ps(q) <= s) {a = q;} else {b = q;}
            }
            h = a;
            x = px(a) + TrkLen(sg(ps(a)).len, xu);
            for (int q = ps(a); q < s; ++q) {x += TrkLen(sg(q).len, xu) + TrkLen(sg(q+1).len, xu);}
          }
          pc(p0 + k) = TrkPiece{l, s, j1 - j0, 2*kind + d, x, h};
        }
        ++k;
      }, n);
      r.p0 = at;
      at += n;
      r.p1 = at;
    }
  }
  // the longest first: none of them is left to run alone at a batch's end, and the pieces of
  // a block of threads end together
  auto pc = D.pc;
  auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc);
  std::vector<TrkPiece> x;
  std::vector<int> at;
  for (const TrkRange &r : D.rg) {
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

// the mesh's own walk and tallies (sc_trk_walk.hpp)
void RadiationVet::TrkWalkOn(TrkData &D, const bool dop, const bool td, const int ib,
                             const bool first) {
  if (D.win && D.wall) {TrkWindow(D, dop, ib);}
  if (D.rg[ib].op >= 0) {
    const bool up = (D.rg[ib].go == 1);
    if (td) {TrkPassOn<true>(D, D.rg[ib].op, up);} else {TrkPassOn<false>(D, D.rg[ib].op, up);}
  }
  if (D.ce.g == TRK_CART) {
    TrkWalkAs<TRK_CART>(D, dop, td, ib, first);
  } else if (D.ce.g == TRK_CS) {
    TrkWalkAs<TRK_CS>(D, dop, td, ib, first);
  } else {
    TrkWalkAs<TRK_SP>(D, dop, td, ib, first);
  }
}

void RadiationVet::TrkBookOn(TrkData &D, const int ib, const Real top, const int lv,
                             const bool sides) {
  if (D.ce.g == TRK_CART) {
    TrkBook<TRK_CART>(D, ib, top, lv, sides);
  } else if (D.ce.g == TRK_CS) {
    TrkBook<TRK_CS>(D, ib, top, lv, sides);
  } else {
    TrkBook<TRK_SP>(D, ib, top, lv, sides);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkScratch
//! \brief the rays' source, the tallies and a batch's light, dead outside a build: over the
//! mem_arena behind the rays' sources (the solver's and the hydro's scratch, dead in a
//! build), each in its own memory where there is no room or no build is on (the lines'
//! tallies of I = 1)

// the other ranks' parts (nv) lie in a sum that is free once the leaves are added: the
// second tally, or with one leaf a rank the batch's light, as large as the larger of both.
// (not where it is one of several own sums)
static bool TrkSecond(const TrkData &D) {
  return D.us.size() > 1 && D.at.size() == 1 && D.nu >= D.nv;
}
static int64_t TrkScratchLight(const TrkData &D) {
  return TrkSecond(D) ? D.nq : std::max(D.nq, D.nv);
}

static int64_t TrkAlign(const int64_t n) {return n + (64 - n % 64) % 64;}

// the cells' source, slopes and velocity; the lines' light at the ends of pieces and at the
// mesh's inner face
template <class T> static int64_t TrkReals(const int64_t n) {
  return TrkAlign((n*static_cast<int64_t>(sizeof(T)) + sizeof(Real) - 1)/sizeof(Real));
}
// (the light at two rungs; td: with what of it is of the past)
static int64_t TrkRungLight(const TrkData &D, const bool td) {
  return (D.rn.n > 0) ? D.rn.Num(D.lo[D.me+1] - D.lo[D.me], D.ng, TrkPort::Row(D.n3, td)) : 0;
}
// (ray_trk_wall: a batch's crossings' mean S, one number beside TrkLight's three)
static int64_t TrkScratchMean(const TrkData &D) {
  return D.nq*static_cast<int64_t>(sizeof(Real))/static_cast<int64_t>(sizeof(TrkLight)) + 1;
}
static int64_t TrkScratchSource(const TrkData &D, const bool td, const bool wall,
                                const bool ld) {
  const int64_t nt = static_cast<int64_t>(D.nc)*D.n3, nl = static_cast<int64_t>(D.nl)*D.n3;
  return TrkReals<TrkCell>(nt) +
         TrkReals<TrkOne>(nt) +
         TrkReals<TrkCell>(2*nl) +
         TrkReals<TrkCell>(static_cast<int64_t>(D.bent.size())*D.n3) + TrkAlign(TrkRungLight(D, td)) +
         (wall ? (D.win ? TrkReals<Real>(2*nt) : TrkReals<float>(TRK_NW*nt)) +
                 TrkReals<TrkReal>(TrkScratchMean(D)) : 0) +
         (ld ? TrkReals<float>((td ? 9 : 6)*nt) : 0) +
         (td ? TrkReals<TrkRate>(nt) + TrkReals<float>(4*nl) + TrkReals<float>(6*nl) : 0);
}

// (the arena's Reals with it, from the arena's start)
int64_t RadiationVet::TrkScratchNeed() const {
  if (!vgd_trk || trk == nullptr) {return 0;}
  const int64_t nus = trk->us.size();
  return TrkAlign(marena_sw + MemArenaBuildNeed() + MemArenaTailNeed()) +
         nus*TrkAlign(trk->nu) + TrkAlign(TrkScratchLight(*trk)) +
         TrkScratchSource(*trk, trk_old != 0, trk_wall, trk_sf);
}

void RadiationVet::TrkScratch() {
  TrkData &D = *trk;
  const bool in = trk_inb && marena_on && marena_gl >= 0;
  int64_t off = TrkAlign(marena_sw + MemArenaBuildNeed() + MemArenaTailNeed());
  const int64_t need = TrkScratchNeed();
  if (in && need > static_cast<int64_t>(marena.extent(0))) {
    MemArenaRemake(need);
  }
  const int64_t have = in ? marena.extent(0) : 0;
  D.ow.resize(D.us.size() + 13);
  auto set = [&](const size_t j, const char *nm, const int64_t n) {
    if (off + n <= have) {
      DvceArray1D<Real> x(marena.data() + off, n);
      off += TrkAlign(n);
      return x;
    }
    if (static_cast<int64_t>(D.ow[j].size()) < n) {
      D.ow[j] = DvceArray1D<Real>();
      D.ow[j] = DvceArray1D<Real>(Kokkos::view_alloc(std::string(nm),
                                                     Kokkos::WithoutInitializing), n);
    }
    return DvceArray1D<Real>(D.ow[j].data(), n);
  };
  {
    const int64_t nt = static_cast<int64_t>(D.nc)*D.n3, nw = static_cast<int64_t>(D.nl)*D.n3;
    size_t j = D.us.size() + 1;
    auto src = [&](auto &a, const char *nm, const int64_t n) {
      using T = std::remove_reference_t<decltype(*a.data())>;
      a = DvceArray1D<T>(reinterpret_cast<T *>(set(j++, nm, TrkReals<T>(n)).data()), n);
    };
    src(D.cs, "trk_cs", nt);
    src(D.co, "trk_co", nt);
    src(D.st, "trk_st", 2*nw);
    src(D.b0, "trk_b0", static_cast<int64_t>(D.bent.size())*D.n3);
    if (trk_old != 0) {
      src(D.rt, "trk_rt", nt);
      src(D.sr, "trk_sr", 4*nw);
      src(D.se, "trk_se", 6*nw);
    }
    if (trk_wall) {
      // (win: the shared values lie behind a batch's light, TrkWindow, made of E and dS/dE
      // batch after batch: those outlive the first tally's use as scratch)
      if (D.win) {src(D.eg, "trk_eg", 2*nt);} else {src(D.nw, "trk_nw", TRK_NW*nt);}
      if (trk_sf && D.win) {src(D.gs, "trk_gs", 6*nt);}
      if (trk_sf && !D.win) {src(D.dp, "trk_dp", 6*nt);}
      if (!D.win) {src(D.qs, "trk_qs", TrkScratchMean(D));}
      for (auto &m : {D.mn, D.mr}) {if (m != nullptr) {m->qs = D.qs;}}
    }
    if (D.rn.n > 0) {
      D.rn.x = set(j++, "trk_px", TrkRungLight(D, trk_old != 0));
      for (auto &m : {D.mn, D.mr}) {if (m != nullptr) {m->rn.x = D.rn.x;}}
    }
  }
  for (size_t j = 0; j < D.us.size(); ++j) {D.us[j] = set(j, "trk_u", D.nu);}
  // (win: the crossings' mean S with it, and in the arena all that is left: TrkRanges parts it)
  const bool one = D.win && trk_wall;
  const int64_t nl = TrkScratchLight(D), ns = one ? TrkReals<TrkReal>(TrkScratchMean(D)) : 0;
  const int64_t nm = TrkAlign(nl) + ns;
  const int64_t left = (one && off + nm <= have) ? (have - off - nm)/64*64 : 0;
  const DvceArray1D<Real> q = set(D.us.size(), "trk_q", (one ? nm : nl) + left);
  D.nqb = one ? static_cast<int64_t>(q.size()) : 0;
  D.nqs = TrkAlign(nl)*static_cast<int64_t>(sizeof(Real))/static_cast<int64_t>(sizeof(TrkReal));
  D.q = DvceArray1D<TrkReal>(reinterpret_cast<TrkReal *>(q.data()),
                             q.size()*sizeof(Real)/sizeof(TrkReal));
  for (auto &m : {D.mn, D.mr}) {   // (one lane, after the others')
    if (m == nullptr) {continue;}
    m->q = D.q;
    if (one) {m->qs = DvceArray1D<TrkReal>(D.q.data() + D.nqs, TrkScratchMean(D));}
  }
  {   // (the slopes and the velocity, 7 Reals a cell, E and dS/dE: only to make TrkOne and the
      // shared values, before the first tally is cleared; behind them the cells on their way
      // between the ranks, TrkLoad)
    const int64_t nt = static_cast<int64_t>(D.nc)*D.n3;
    D.gd = DvceArray1D<TrkSlope>(reinterpret_cast<TrkSlope *>(D.us[0].data()), nt);
    D.be = DvceArray1D<TrkVec>(reinterpret_cast<TrkVec *>(D.us[0].data() + 3*nt), nt);
    D.nge = (trk_sf && !D.win) ? 4 : 2;
    if (trk_sf && !D.win) {D.eg = DvceArray1D<Real>(D.us[0].data() + 7*nt, D.nge*nt);}
  }
  if (D.nr > 1) {D.rv = TrkSecond(D) ? D.us[1] : DvceArray1D<Real>(q.data(), D.nv);}
}

// dbg_poison: shared memory whose user is done with it, before the next one's
void RadiationVet::TrkSpent(const DvceArray1D<Real> &a) {
  if (cln_poisonon && a.size() > 0) {Kokkos::deep_copy(a, cln_poison);}
}

void RadiationVet::TrkScratchDrop() {
  if (trk == nullptr) {return;}
  for (auto &v : trk->us) {v = DvceArray1D<Real>();}
  trk->q = DvceArray1D<TrkReal>();
  for (auto &m : {trk->mn, trk->mr}) {if (m != nullptr) {m->q = trk->q;}}
  trk->rv = DvceArray1D<Real>();
  trk->nw = trk->nt = DvceArray1D<float>();
  trk->eg = DvceArray1D<Real>();
  trk->dp = trk->gs = DvceArray1D<float>();
  trk->qs = DvceArray1D<TrkReal>();
  for (auto &m : {trk->mn, trk->mr}) {if (m != nullptr) {m->qs = trk->qs;}}
  trk->cs = trk->st = trk->b0 = DvceArray1D<TrkCell>();
  trk->gd = DvceArray1D<TrkSlope>();
  trk->be = DvceArray1D<TrkVec>();
  trk->co = DvceArray1D<TrkOne>();
  trk->rt = DvceArray1D<TrkRate>();
  trk->sr = trk->se = DvceArray1D<float>();
  trk->rn.x = DvceArray1D<Real>();
  for (auto &m : {trk->mn, trk->mr}) {if (m != nullptr) {m->rn.x = trk->rn.x;}}
  trk->ow.clear();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkLeaves
//! \brief the own batches, walked and booked, the leaves added as a tree: this rank's sums
//! in us, bus at D.at (one, at 0, where the ranks are a power of two)

void RadiationVet::TrkLeaves(TrkData &D, const Real top,
                             const std::function<void(int)> &walk, const bool sides) {
  std::vector<int> up;   // the open sums' heights
  D.wi[0] = D.wi[1] = -1;   // (D.q held other light since)
  TrkRanges(D);
  auto phase = [&](const char *x) {TrkPhase(D.kd == 0 ? "ph:trk_shell" : x);};
  auto add = [&](const int a, const int b) {   // (tally b into a)
    auto x = D.us[a], y = D.us[b];
    auto v = D.bus[a], w = D.bus[b];
    Kokkos::parallel_for("trk_leaf", Kokkos::RangePolicy<DevExeSpace,
                         Kokkos::IndexType<int64_t>>(0, x.size()),
    KOKKOS_LAMBDA(const int64_t t) {x(t) += y(t);});
    Kokkos::parallel_for("trk_leafb", Kokkos::RangePolicy<DevExeSpace>(0, v.extent(1)),
    KOKKOS_LAMBDA(const int t) {for (int r = 0; r < 5; ++r) {v(r,t) += w(r,t);}});
  };
  const bool all = (D.rn.n > 0);   // (all leaves at once: each its tally to the end)
  const int nlf = D.lf.size() - 1, l0 = D.lo[D.me];
  int e0 = 0, e1 = 1, r0 = 0, nc = 0;   // (a layer's batches; the runs of shells ready then)
  int nd = 0;   // (the leaves done; of two at once the second's tally lies behind the first's)
  std::vector<char> on(nlf, 0);
  for (int f = 0; f < nlf && all; ++f) {Kokkos::deep_copy(D.bus[f], 0.0);}
  for (int b = 0; b < D.nb; ++b) {
    const int f = D.rg[b].f, lv = all ? f : static_cast<int>(up.size()) + f - nd;
    if (!all && !on[f]) {Kokkos::deep_copy(D.bus[lv], 0.0);}
    on[f] = 1;
    phase("ph:trk_walk");
    walk(b);
    phase("ph:trk_book");
    TrkBookOn(D, b, top, lv, sides);
    if (D.rdo >= 0 && D.rg[b].go == 1 && D.rg[b].y > 0) {   // (the layers below are done)
      if (D.rg[b].op >= 0) {
        for (e0 = b, e1 = b + 1; e1 < D.nb && D.rg[e1].y == D.rg[b].y; ) {++e1;}
        r0 = D.rdo;
        nc = std::max(D.rn.k[D.rg[b].y - 1] - r0, 0)/D.rst;
      }
      const int to = r0 + D.rst*((nc*(b + 1 - e0) + e1 - e0 - 1)/(e1 - e0));
      for (; D.rdo < to; D.rdo += D.rst) {TrkReduceShells(D, D.rdo, D.rdo + D.rst);}
    }
    if (all || !D.rg[b].last) {continue;}
    phase("ph:trk_tree");
    ++nd;
    int h = 0;   // (only the right half of a branch is added, to the left one)
    for (int g = l0 + f; (g & 1) && !up.empty() && up.back() == h; ++h, g >>= 1) {
      up.pop_back();
      add(up.size(), up.size() + 1);
    }
    up.push_back(h);
  }
  phase("ph:trk_tree");
  for (int m = 1; all && m < nlf; m *= 2) {
    for (int f = (2*m - l0 % (2*m)) % (2*m); f + 2*m <= nlf; f += 2*m) {add(f, f + m);}
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkHin
//! \brief the baths' inflow per unit intensity (FaceSource, FaceBracket): the lines' own,
//! so a cell's outflow there is its exits' light, never of the wrong sign.  Before a fresh
//! start's cut or first rung is known, and at an inner face below the lines, the isotropic
//! light's

void RadiationVet::TrkHin() {
  const bool wait = (trk == nullptr && ((cln_rcut_on && cln_rcut < 0) ||
                                        (TrkPhoto() && trk_rung < -1)));
  if (trk == nullptr && !wait) {TrkSetup();}
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int js = id.js, ks = id.ks;
  auto hin = vgd_hin;
  if (wait) {
    par_for("trk_hin0", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0, id.nx3 - 1, 0,
            id.nx2 - 1, 0, 7,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int s) {
      hin(m,ks+k,js+j,s) = (s % 4 == 0) ? 0.25 : 0.0;
    });
    return;
  }
  TrkData &D = *trk;
  const int n1 = D.n1, n3 = D.n3, i0 = D.i0;
  const TrkCells ce = D.ce;
  auto org = D.org;
  auto bis = D.biso;
  auto ar = D.ar;
  const Real w4 = D.w/(4.0*M_PI);
  const bool kn = (D.mn != nullptr);   // (each end's mean, as the outflow: TrkShellTell)
  const Real a0 = D.hin[0], a1 = D.hin[1];
  par_for("trk_hin", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0, id.nx3 - 1, 0,
          id.nx2 - 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j) {
    const int gj = org(m,1) + j, gk = org(m,2) + k;
    for (int s = 0; s < 8; ++s) {hin(m,ks+k,js+j,s) = 0.0;}
    // (read at the mesh's ends only: by MeshBlocks of the end shells' layers)
    const TrkShell a = ce.sh(0), b = ce.sh(n1 - 1);
    hin(m,ks+k,js+j,0) = (i0 > 0 || a.n2 != org(m,3)) ? 0.25 :
        kn ? w4*a0 : w4*bis(1,ce.Num(0, gj, gk)/n3)/ar(ce.sl(ce.Num(0, gj, gk)/n3).r).r0;
    hin(m,ks+k,js+j,4) = (b.n2 != org(m,3)) ? 0.25 :
        kn ? w4*a1 : w4*bis(1,b.hr + ce.Num(n1 - 1, gj, gk)/n3 - b.c0)/
                     ar(ce.sl(ce.Num(n1 - 1, gj, gk)/n3).r).r1;
  });
}

//----------------------------------------------------------------------------------------
//! \fn int RadiationVet::TrkBase
//! \brief the lines' first shell for the present cut

int RadiationVet::TrkBase() const {
  const int c = cln_rcut_on ? cln_rcut : 0;
  return std::max(0, c - 1 - std::max(cln_rcut_pad, 1)) & ~1;   // (even: Rungs::base)
}

static bool SameLight(const RayArr5D &a, const RayArr5D &b) {
  return a.is_allocated() && b.is_allocated() && a.data() == b.data();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkMove
//! \brief the lines anew, from shell i0 up: they cross the cells elsewhere.  Nothing they
//! need of the past lies on them (TrkLoad)

void RadiationVet::TrkMove(const int i0) {
  const int j0 = trk->i0;
  trk = nullptr;
  trk_lags.clear();   // (they lie on the old lines)
  TrkSetup(i0);
  if (global_variable::my_rank == 0 && cln_verbose > 0) {
    std::printf("CLEAN ray TD re-make cycle %d base %d -> %d (cut %d): new lines\n",
                pmy_pack->pmesh->ncycle, j0, i0, vray_icut);
  }
}

// the numbers held of the MeshBlocks' cells (TrkNpast)
RayArr5D RadiationVet::TrkMake(const char *n) const {
  auto &id = pmy_pack->pmesh->mb_indcs;
  return RayArr5D(Kokkos::view_alloc(std::string(n), Kokkos::WithoutInitializing),
                  pmy_pack->nmb_thispack, id.nx1, id.nx2, id.nx3, TrkNpast());
}

// the lag held with the state x of the cells (none: a settled light); make: x's own, 0
DvceArray1D<float> RadiationVet::TrkLag(const RayArr5D &x, const bool make) {
  const TrkPts &P = trk->pt;
  const size_t n = P.up.empty() ? 0 : 4*static_cast<size_t>(P.Up(trk->ic))*trk->nh;
  std::vector<TrkLagOf> k;
  DvceArray1D<float> o;
  if (!x.is_allocated()) {return o;}
  for (auto &p : trk_lags) {
    const bool own = SameLight(p.first, x);
    // (of a light no build reads any more: its memory, if it is the right size)
    if (!own && !SameLight(p.first, vgd_tds) && !SameLight(p.first, vgd_tdp) &&
        !SameLight(p.first, vgd_tdo)) {
      if (make && p.second.size() == n) {o = p.second;}
      continue;
    }
    if (own && (p.m != P.m || (make && p.second.size() != n))) {continue;}
    if (own) {o = p.second;}
    k.push_back(p);
    if (own && !make) {return o;}
  }
  if (!make) {return DvceArray1D<float>();}
  bool in = false;
  for (auto &p : k) {in = in || SameLight(p.first, x);}
  if (in) {
    for (auto &p : k) {if (SameLight(p.first, x)) {o = p.second; p.cut = trk->ic;}}
    trk_lags = k;
    Kokkos::deep_copy(o, 0.0f);
    return o;
  }
  trk_lags = k;
  if (o.size() == n && n > 0) {
    Kokkos::deep_copy(o, 0.0f);
  } else {
    o = DvceArray1D<float>("trk_lag", n);
  }
  trk_lags.push_back({x, o, trk->ic, P.m});
  return o;
}

// the same on the lines of TrkData::mr, every crossing's own: few enough that all states' stay
static DvceArray1D<float> TrkRefLag(TrkData &R, const RayArr5D &x, const bool make) {
  DvceArray1D<float> o;
  if (!x.is_allocated()) {return o;}
  auto &v = R.ol;
  v.erase(std::remove_if(v.begin(), v.end(), [&](const std::pair<RayArr5D, DvceArray1D<float>> &p) {
    const bool own = SameLight(p.first, x);
    if (own && !make) {o = p.second;}
    return own ? make : p.first.use_count() < 2;
  }), v.end());
  if (make) {
    o = DvceArray1D<float>("trk_rlag", 4*static_cast<size_t>(R.pt.n)*R.nh);
    v.push_back({x, o});
  }
  return o;
}

// the lag of the stage 1 light (vgd_tds in a stage 2 build, the only one that reads it), as
// that of the light being made (trk_cur): written over it, a stretch once it is walked.  None
// if there is none of this size (a settled light; the ray cut has moved)
DvceArray1D<float> RadiationVet::TrkLagOver() {
  const TrkPts &P = trk->pt;
  const size_t n = 4*static_cast<size_t>(P.Up(trk->ic))*trk->nh;
  std::vector<TrkLagOf> k;
  DvceArray1D<float> o;
  for (auto &p : trk_lags) {
    if (SameLight(p.first, vgd_tds) && p.m == P.m && p.second.size() == n) {o = p.second;}
  }
  if (o.size() == 0) {return o;}
  for (auto &p : trk_lags) {
    if (SameLight(p.first, trk_cur) || SameLight(p.first, vgd_tds)) {continue;}
    k.push_back(p);
  }
  k.push_back({trk_cur, o, trk->ic, P.m});
  trk_lags = k;
  return o;
}

// TrkPts::m for this step: stretches of ray_trk_hold c dt, down to the next power of 2^(1/4).
// (0: every crossing).  Before the first step's dt is known a settled start holds 0, on the
// longest ones, a local start every crossing
int RadiationVet::TrkHoldNow() const {
  const Real dt = pmy_pack->pmesh->dt, x = 2.0*trk_hold*c_light*dt*trk->xu;
  if (!(trk_hold > 0.0)) {return 0;}
  if (!(dt > 0.0) || !(x < 1.0e9)) {return vgd_tdloc ? 0 : 4*29;}
  return std::max(static_cast<int>(std::floor(4.0*std::log2(std::max(x, 1.0)))), 0);
}

// the held lags on other stretches: what the walk would read at every crossing, held anew.
// No light is lost, and nothing is added to the sum of len e^2
void RadiationVet::TrkHoldTo(const int m) {
  TrkData &D = *trk;
  if (m == D.pt.m) {return;}
  const TrkPts P = D.pt;
  TrkHold(D, m);
  if (D.me == 0 && cln_verbose > 0) {
    std::printf("<rad_vet> ray_trk cycle %d: the light's lag held at %lld of %zu crossings (was "
                "%lld), %.3f GB a GPU and state\n", pmy_pack->pmesh->ncycle,
                static_cast<long long>(D.pt.na), D.nsg, static_cast<long long>(P.na),
                16.0e-9*D.pt.Up(D.ic)*D.nh);
  }
  const int nh = D.nh;
  auto aq = P.q, bq = D.pt.q;
  auto a0 = P.p0, as = P.s, ae = P.e, b0 = D.pt.p0, bs = D.pt.s, bx = D.pt.x, be = D.pt.e;
  auto bv = D.pt.v, bw = D.pt.w;
  auto sg = D.sg;
  auto s0 = D.s0;
  const TrkReal xu = D.xu;
  // (first the memory of the lags no build reads any more: an old and a new one lie side by
  // side below.  Those of I^n and I^{n-1} stay, the next step's one build reads both)
  for (TrkData *p : {&D, D.mn.get()}) {
    if (p != nullptr) {p->la0 = p->la1 = p->lac = DvceArray1D<float>();}
  }
  std::vector<TrkLagOf> in;
  for (auto &p : trk_lags) {
    if (SameLight(p.first, vgd_tds) || SameLight(p.first, vgd_tdp) ||
        SameLight(p.first, vgd_tdo)) {
      in.push_back(p);
    }
  }
  trk_lags = in;
  in.clear();
  for (auto &p : trk_lags) {
    if (p.m != P.m) {continue;}
    auto u = p.second;
    const int nu = u.size()/(4*nh), nv = D.pt.Up(p.cut);
    DvceArray1D<float> v("trk_lag", 4*static_cast<size_t>(nv)*nh);
    Kokkos::parallel_for("trk_holdto", Kokkos::TeamPolicy<DevExeSpace>(D.pt.n, Kokkos::AUTO),
    KOKKOS_LAMBDA(const Kokkos::TeamPolicy<DevExeSpace>::member_type &t) {
      const int k = t.league_rank(), s = bs(k), l = sg(s).l;
      if (bq(k).p >= nv) {return;}
      int a = a0(l), b = a0(l+1);
      while (b - a > 1) {
        const int j = (a + b)/2;
        if (as(j) <= s) {a = j;} else {b = j;}
      }
      const int up = a0(l+1), se = (k + 1 < b0(l+1)) ? bs(k+1) : s0(l+1);
      const int64_t w = 4*static_cast<int64_t>(nh);
      Kokkos::parallel_for(Kokkos::TeamThreadRange(t, 2*nh), [&](const int q) {
        const int o = 2*(q/nh)*nh + q % nh;   // (the mean's; the slope's nh on)
        int j = a, X = bx(k);
        float e0 = 0.0f, e1 = 0.0f;
        for (int i = s; i < se; ++i) {
          if (j + 1 < up && as(j+1) == i) {++j;}
          const float f = sg(i).len;
          const int n = TrkLen(f, xu);
          const int64_t r = w*aq(j).p + o;
          const float y = (aq(j).p < nu) ? f*Kokkos::fma(u(r + nh),
                          static_cast<float>(2*(X + n) - ae(j)), u(r)) : 0.0f;
          e0 += y;
          e1 = Kokkos::fma(y, static_cast<float>(2*(X + n) - be(k)), e1);
          X += 2*n;
        }
        v(w*bq(k).p + o) = e0*bv(k);
        v(w*bq(k).p + o + nh) = e1*bw(k);
      });
    });
    p.second = v;
    p.m = m;
  }
}

void RadiationVet::TrkThin() {
  if (trk == nullptr || trk_old == 0 || trk->pt.m >= TrkHoldNow() - 1) {return;}
  TrkHoldTo(TrkHoldNow());
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::TrkLower
//! \brief static lines, a fresh start's first step: has the ray cut fallen below the lines the
//! try began with?  Two bases have two sets of lines through the gas above (the light between
//! their radii comes along other ones), so the closure the try took is not that of the lines
//! it ended with; the first step then begins again on the lower ones

bool RadiationVet::TrkLower() {
  if (trk_old != 0 || trk == nullptr || pmy_pack->pmesh->ncycle != 0) {return false;}
  const int j0 = (trk_low >= 0) ? trk_low : trk_i00;
  if (j0 < 0 || trk->i0 >= j0) {return false;}
  trk_low = trk_0[0] = trk->i0;
  if (global_variable::my_rank == 0) {
    std::printf("HRFLUX first step: the ray cut fell below the lines' first shell %d; begun "
                "again on lines from shell %d\n", j0, trk_low);
  }
  return true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkRedo
//! \brief the first step's redos (ClosureRedo) take I^0 again: on the lines and with the
//! ray cut it was made with

void RadiationVet::TrkRedo(const bool save) {
  if (save) {
    trk_0[0] = trk->i0;
    trk_0[1] = trk->ic;
    trk_0[2] = trk->rung;
    trk_0e = trk->rim;
    trk_0[3] = trk->pt.m;
    auto e = TrkLag(vgd_tds, false);
    trk_0l = HostArray1D<float>("trk_0l", e.size());
    Kokkos::deep_copy(trk_0l, e);
    if (trk->mr != nullptr) {
      auto r = TrkRefLag(*trk->mr, vgd_tds, false);
      trk->mr->o0 = DvceArray1D<float>("trk_rlag0", r.size());
      Kokkos::deep_copy(trk->mr->o0, r);
    }
    return;
  }
  trk_lags.clear();
  if (TrkPhoto()) {TrkRungSet(trk_0[2]);}
  if (trk_rimk) {
    trk_rim = trk_0e;
    TrkRimTell();
  }
  if (trk->i0 != trk_0[0] || trk->rung != trk_rung || trk->rim != trk_rim) {
    trk = nullptr;
    TrkSetup(trk_0[0]);
  }
  if (trk_old != 0 && trk->pt.m != trk_0[3]) {TrkHold(*trk, trk_0[3]);}
  if (trk_0l.size() > 0) {
    DvceArray1D<float> e("trk_lag", trk_0l.size());
    Kokkos::deep_copy(e, trk_0l);
    // (all rows, of a restart file: of an unknown cut)
    const bool all = (e.size() == 4*static_cast<size_t>(trk->pt.n)*trk->nh);
    trk_lags.push_back({vgd_tds, e, all ? 0 : trk_0[1], trk->pt.m});
  }
  if (trk->mr != nullptr) {
    TrkData &R = *trk->mr;
    R.ol.clear();
    if (R.o0.size() > 0) {
      auto r = TrkRefLag(R, vgd_tds, true);
      Kokkos::deep_copy(r, R.o0);
    }
  }
  TrkCut(*trk, trk_0[1]);
  if (cln_rcut_on) {
    vgd_tdb0_rst = trk->i0;
    pin_rcut_->SetInteger("rad_vet", "ray_td_base", trk->i0);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkRungSet
//! \brief the first rung of the next build, also for the restart file

void RadiationVet::TrkRungSet(const int k) {
  if (k != trk_rung && global_variable::my_rank == 0 && cln_verbose > 0) {
    std::printf("CLEAN ray merge cycle %d first rung %d -> %d\n", pmy_pack->pmesh->ncycle,
                trk_rung, k);
  }
  trk_rung = k;
  pin_trk_->SetInteger("rad_vet", "ray_trk_rung_now", k);
}

//----------------------------------------------------------------------------------------
//! \fn std::vector<Real> RadiationVet::TrkShellChi
//! \brief the shell-mean opacity (1/length) of the rays' source, on the whole mesh's nsh shells

std::vector<Real> RadiationVet::TrkShellChi(const int nsh) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, ie = id.ie, nx1 = id.nx1;
  auto row = x1rows::Of(pmy_pack);
  auto v = vray_cs;
  auto vol = pmy_pack->pcoord->volume;
  std::vector<Real> s;
  repro::ShellSums("trk_rung0", 2, is + nsh, pmy_pack->nmb_thispack, id.ks, id.ke, id.js,
                   id.je, is, is + nsh - 1,
                   KOKKOS_LAMBDA(const int q, const int m, const int k, const int j,
                                 const int g) {
    const int i = g - nx1*row(m);
    if (i < is || i > ie) {return 0.0;}
    return (q == 0) ? vol(m,k,j,i)*exp(v(m,0,k,j,i)) : vol(m,k,j,i);
  }, s, true);
  std::vector<Real> x(nsh);
  for (int i = 0; i < nsh; ++i) {x[i] = s[is+i]/s[is+nsh+is+i];}
  return x;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkRungStart
//! \brief the first rung of the first lines, by the same rule (t < 1) from the rays' source
//! itself: no lines are made without it.  rf: the mesh's radial faces

void RadiationVet::TrkRungStart(const std::vector<Real> &rf) {
  const int nsh = rf.size() - 1;
  const std::vector<Real> x = TrkShellChi(nsh);
  int f = -1;
  Real t = 0.0;
  for (int i = nsh - 1; i > trk_i0; --i) {
    t += x[i]*(rf[i+1] - rf[i]);
    if (!(t < 1.0)) {break;}
    if (std::binary_search(trk_faces.begin(), trk_faces.end(), i)) {f = i;}
  }
  TrkRungSet(f);
}

//----------------------------------------------------------------------------------------
//! \fn std::vector<Real> RadiationVet::TrkEdgeLight
//! \brief the mean light of the lines tangent to each shell (1: opaque), 0 at the top.  The
//! edge of an uneven star is wider than one column's, and its shells' mean opacity is their
//! clumps', whose edge lies further out: the light is averaged, not the opacity.  A cell's
//! line has the depth chi l, l the path that the typical column (the mean of ln chi) gives
//! a line tangent to that shell

std::vector<Real> RadiationVet::TrkEdgeLight() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const std::vector<Real> &rf = trk_rfa;
  const int is = id.is, ie = id.ie, nx1 = id.nx1, nsh = rf.size() - 1;
  auto row = x1rows::Of(pmy_pack);
  auto v = vray_cs;
  auto vol = pmy_pack->pcoord->volume;
  DvceArray1D<Real> l("trk_edge_l", nsh);
  std::vector<Real> s, x(nsh);
  for (int n = 0; n < 2; ++n) {
    const bool lit = (n == 1);
    repro::ShellSums("trk_edge_sum", 2, is + nsh, pmy_pack->nmb_thispack, id.ks, id.ke,
                     id.js, id.je, is, is + nsh - 1,
                     KOKKOS_LAMBDA(const int q, const int m, const int k, const int j,
                                   const int g) {
      const int i = g - nx1*row(m);
      if (i < is || i > ie) {return 0.0;}
      const Real c = v(m,0,k,j,i);
      return vol(m,k,j,i)*((q == 1) ? 1.0 : lit ? 1.0 - exp(-exp(c)*l(g-is)) : c);
    }, s, true);
    if (lit) {break;}
    for (int i = 0; i < nsh; ++i) {x[i] = exp(s[is+i]/s[is+nsh+is+i]);}
    auto h = Kokkos::create_mirror_view(l);
    for (int i = 0; i < nsh; ++i) {
      const Real y = rf[i]*rf[i];
      Real d = 0.0;
      for (int q = i; q < nsh; ++q) {
        d += 2.0*x[q]*(sqrt(rf[q+1]*rf[q+1] - y) - sqrt(std::max(0.0, rf[q]*rf[q] - y)));
      }
      h(i) = d/x[i];
    }
    Kokkos::deep_copy(l, h);
  }
  std::vector<Real> I(nsh + 1, 0.0);
  for (int i = 0; i < nsh; ++i) {I[i] = s[is+i]/s[is+nsh+is+i];}
  return I;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkRimMove
//! \brief where families of tangents start at the star's edge for the next lines (trk::Edges),
//! from the opacity of the light now made.  Those held stay until the light changes by twice
//! the step over one of their families: a photosphere that breathes does not draw new lines
//! at every breath.  In the restart file: the held ones are not a function of the state

void RadiationVet::TrkRimMove() {
  const std::vector<Real> &rf = trk_rfa;
  std::vector<double> I = TrkEdgeLight();
  // TEST TRK_RIMF=c,s: from cycle c on as if the edge lay s shells further out
  int fc = 0, fs = 0;
  if (std::getenv("TRK_RIMF") != nullptr &&
      std::sscanf(std::getenv("TRK_RIMF"), "%d,%d", &fc, &fs) == 2 &&
      pmy_pack->pmesh->ncycle >= fc) {
    const std::vector<double> x = I;
    const int n = I.size() - 1;
    for (int i = 0; i <= n; ++i) {I[i] = x[std::min(n, std::max(0, i - fs))];}
  }
  const Real m = trk_rimk ? trk::EdgeStep(rf, I, trk_rim) : 1.0;
  if (trk_rimk && m <= 2.0*trk_dI) {
    TrkRimTell();   // (a repeated step has its own back)
    return;
  }
  trk_rim = trk::Edges(rf, I, trk_fd, trk_dI);
  trk_rimk = true;
  TrkRimTell();
  if (global_variable::my_rank == 0 && cln_verbose > 0) {
    std::printf("CLEAN ray edge cycle %d (J of a family wrong by up to %.4f): starts%s\n",
                pmy_pack->pmesh->ncycle, m,
                pin_trk_->GetString("rad_vet", "ray_trk_rim_now").c_str());
    std::printf("CLEAN ray edge light, shells with .02 to .98:");
    for (size_t i = 0; i < I.size(); ++i) {
      if (I[i] > 0.02 && I[i] < 0.98) {std::printf(" %d:%.2f", static_cast<int>(i), I[i]);}
    }
    std::printf("\n");
  }
}

// the starts at the edge into the restart file
void RadiationVet::TrkRimTell() {
  std::string s = "at";
  for (int i : trk_rim) {s += "_" + std::to_string(i);}
  pin_trk_->SetString("rad_vet", "ray_trk_rim_now", s);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkRungMove
//! \brief the first rung of the next build, from the shell-mean star's depth t outside a face:
//! out to the lowest one with t < 1 when its own t > 1, one further in only when the second
//! one below has t < 1 too, so that a photosphere at a face does not move it back and forth

void RadiationVet::TrkRungMove() {
  const TrkData &D = *trk;
  const int nk = trk_faces.size();
  auto cs = D.mn->cs;
  auto hr = D.hr;
  const TrkCells ce = D.ce;
  DvceArray1D<Real> td("trk_rtau", D.n1 + 1);
  Kokkos::parallel_for("trk_rtau", Kokkos::RangePolicy<DevExeSpace>(0, D.n1),
  KOKKOS_LAMBDA(const int i) {td(i) = cs(ce.sh(i).c0).chi*hr(i);});
  auto t = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), td);
  for (int i = D.n1 - 1; i >= 0; --i) {t(i) += t(i+1);}
  auto thin = [&](const int q) {
    return q >= 0 && trk_faces[q] > D.i0 && t(trk_faces[q] - D.i0) < 1.0;
  };
  int q = 0, lo = 0;
  while (q < nk && trk_faces[q] < trk_rung) {++q;}
  while (lo < nk && !thin(lo)) {++lo;}
  if (trk_rung < 0 || q == nk || !thin(q)) {
    q = lo;
  } else if (thin(q - 2)) {
    --q;
  }
  TrkRungSet(q < nk ? trk_faces[q] : -1);
}

//----------------------------------------------------------------------------------------
//! \fn void TrkLagTell
//! \brief to the log: at how many of the held numbers the lag is not 0, and its size over the
//! cell's source

void TrkLagTell(const TrkData &D, const int cyc) {
  const TrkCells ce = D.ce;
  const int n3 = D.n3, cc = D.hs[std::min(D.ic, D.n1)].c0;
  const int64_t nh = D.nh;
  auto e = D.lac;
  auto cs = D.cs;
  auto sg = D.sg;
  auto pq = D.pt.q;
  const int nr = e.size()/(4*nh);
  // (a sum on each thread, not atomics on 8 numbers: 1.1 s a step on t9)
  TrkSum8 y;
  Kokkos::parallel_reduce("trk_tell", Kokkos::RangePolicy<DevExeSpace,
                          Kokkos::IndexType<int64_t>>(0, 2*static_cast<int64_t>(D.pt.n)*n3),
  KOKKOS_LAMBDA(const int64_t t, TrkSum8 &w) {
    const int64_t r = t/n3;
    const int a = t % n3;
    const TrkSpan u = pq(r/2);
    const TrkSeg g = sg(u.s);
    int b = 0;   // (0: its first crossing is below the ray cut)
    if (u.p >= nr) {return;}
    if (g.c >= cc) {
      const int k = ce.Lane(a, g.dk);
      const Real x = fabs(e((4*static_cast<int64_t>(u.p) + 2*(r % 2))*nh + a))/
                     cs(static_cast<int64_t>(g.c)*n3 + k).s;
      b = !(x > 0.0) ? 1 : (x < 1.0e-6) ? 2 : (x < 1.0e-4) ? 3 : (x < 1.0e-3) ? 4 :
          (x < 1.0e-2) ? 5 : (x < 0.1) ? 6 : 7;
    }
    w.the_array[b] += 1.0;
  }, Kokkos::Sum<TrkSum8>(y));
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
  std::printf("RAYLAG cycle %d: %.3e held above the cut, %.3e below, %.3f GB a state on the "
              "fullest GPU; |lag|/S in %%: 0 %.3g, < 1e-6 %.3g, < 1e-4 %.3g, < 1e-3 %.3g, < "
              "1e-2 %.3g, < .1 %.3g, more %.3g\n", cyc, n, y.the_array[0], big,
              f*y.the_array[1], f*y.the_array[2], f*y.the_array[3], f*y.the_array[4],
              f*y.the_array[5], f*y.the_array[6], f*y.the_array[7]);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkTurns
//! \brief passes until the mirrors' light stays, from S each time (so that a restart repeats
//! them)

void RadiationVet::TrkTurns(TrkData &D, const bool dop, const bool td) {
  if (!D.mir[0] && !D.mir[1]) {return;}
  D.wi[0] = D.wi[1] = -1;
  const int npm = 64;
  const Real tol = 1.0e-10;
  Real d0 = 0.0;
  int np = 0;
  bool ok = false;
  TrkRanges(D);
  while (!ok && np < npm) {
    for (int b = 0; b < D.nb; ++b) {TrkWalkOn(D, dop, td, b, np == 0);}
    const Real d = TrkTurn(D, np == 0);
    const Real g = (np > 1 && d0 > 0.0) ? std::min(d/d0, 0.999) : 0.5;
    ok = (np > 0 && d/(1.0 - g) < tol);
    d0 = d;
    ++np;
  }
  if (!ok && cln_verbose > 0 && D.me == 0) {
    std::printf("RAYTRK cycle %d: mirrors, last change %.1e after %d passes\n",
                pmy_pack->pmesh->ncycle, d0, np);
  }
  Kokkos::deep_copy(DevExeSpace(), D.cnt, 0.0);
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::TrkLagNew
//! \brief the past states' lags on new lines, from the cells alone: the lag that rests,
//! de/ds = -chi e - R with the rates between the two states.  What it leaves out is the
//! lag's own change while light crosses its path; the old lines' is not carried over

bool RadiationVet::TrkLagNew() {
  TrkData &D = *trk;
  const Real t0 = pmy_pack->pmesh->time;
  // (I^n; I^{n-1}, or else the step's stage 1 light; a stage's vector has its own time)
  const RayArr5D a = trk_s2 ? vgd_tdp : vgd_tds;
  std::vector<std::pair<RayArr5D, Real>> b;
  if (vgd_tdook && vgd_tdo.is_allocated() && vgd_tdot < t0) {b.push_back({vgd_tdo, vgd_tdot});}
  if (trk_s2 && (b.empty() || !SameLight(vgd_tds, vgd_tdo))) {
    b.push_back({vgd_tds, t0 + imex_sdirk2::Gamma()*pmy_pack->pmesh->dt});
  }
  if (b.empty() || !a.is_allocated()) {return false;}
  const bool dop = ScDop();
  auto make = [&](const RayArr5D &x, const RayArr5D &y, const Real dt) {
    const TrkPast p = {x, y, 1.0/(c_light*dt)};
    TrkLoad(&p);
    D.la0 = D.la1 = DvceArray1D<float>();
    D.lac = TrkLag(x, true);
    D.loc = false;
    D.rest = true;
    TrkTurns(D, dop, true);
    TrkRanges(D);
    for (int q = 0; q < D.nb; ++q) {TrkWalkOn(D, dop, true, q, false);}
    if (D.mn != nullptr) {
      TrkData &M = *D.mn;
      TrkShellStar(D, dop);
      M.la0 = M.la1 = D.la0;
      M.lac = D.lac;
      M.loc = false;
      M.rest = true;
      TrkTurns(M, dop, true);
      TrkRanges(M);
      for (int q = 0; q < M.nb; ++q) {TrkWalkOn(M, dop, true, q, false);}
      M.rest = false;
      if (D.mr != nullptr) {
        TrkData &R = *D.mr;
        R.la0 = R.la1 = DvceArray1D<float>();
        R.lac = TrkRefLag(R, x, true);
        R.loc = false;
        R.rest = true;
        TrkTurns(R, dop, true);
        TrkRanges(R);
        for (int q = 0; q < R.nb; ++q) {TrkWalkOn(R, dop, true, q, false);}
        R.rest = false;
      }
    }
    D.rest = false;
  };
  make(a, b[0].first, t0 - b[0].second);
  for (auto &x : b) {make(x.first, a, x.second - t0);}
  return true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkPass
//! \brief one ray build: the tallies, then the face sums in cln_s (each cell its low
//! faces, a MeshBlock's high faces in its ghost slots) and X in fvc_dsb

void RadiationVet::TrkPass() {
  if (trk == nullptr) {TrkFatal("no lines");}
  trk_inb = true;
  TrkPhase("ph:trk_setup");
  // (a first step tried again begins before its rung was known: the lines, with I^0's lag on
  // them, stay)
  if (TrkPhoto() && trk_rung < -1) {TrkRungSet(trk->rung);}
  if (TrkPhoto() && trk_rung >= 0) {   // (never at the cut)
    int k = -1;
    for (int i : trk_faces) {if (k < 0 && i >= trk_rung && i > vray_icut + 1) {k = i;}}
    TrkRungSet(k);
  }
  if (trk_dI > 0.0) {TrkRimMove();}
  // (the cut near the lines' base, or far above it; static lines: the base a repeated step
  // began with, the first step the lowest one its tries needed, TrkLower)
  const bool low = trk_old == 0 && trk_low >= 0 && pmy_pack->pmesh->ncycle == 0;
  const int j0 = low ? trk_low : (trk_old == 0 && trk_i0 >= 0) ? trk_i0 : trk->i0;
  const bool base = (j0 > 0 && vray_icut < j0 + 2) ||
                    (!low && TrkBase() > j0 + 2*std::max(cln_rcut_pad, 1));
  const bool moved = base || j0 != trk->i0 ||
                     (TrkPhoto() && trk->rung != trk_rung) || trk->rim != trk_rim;
  bool lag = false;
  if (moved) {
    for (auto &p : trk_lags) {lag = lag || p.second.size() > 0;}
    TrkMove(base ? TrkBase() : j0);
  }
  TrkData &D = *trk;
  TrkScratch();
#if MPI_PARALLEL_ENABLED
  if (moved && D.nr > 1) {
    MPI_Allreduce(MPI_IN_PLACE, &lag, 1, MPI_CXX_BOOL, MPI_LOR, MPI_COMM_WORLD);
  }
#endif
  if (lag && !vgd_tdf && !cln_insteady) {
    TrkCut(D, vray_icut - D.i0);
    const Real e0 = iebath_x1min, e1 = iebath_x1max;
    const bool nb = cln_nbon;
    if (nb) {   // (all the light also when the lines move in RaysNoBath)
      cln_nbon = false;
      iebath_x1min = cln_nbe[0];
      iebath_x1max = cln_nbe[1];
    }
    const bool ok = TrkLagNew();
    cln_nbon = nb;
    iebath_x1min = e0;
    iebath_x1max = e1;
    ++trk_nnew[ok ? 0 : 1];
    if (global_variable::my_rank == 0 && (!ok || cln_verbose > 0)) {
      std::printf(ok ? "CLEAN ray TD cycle %d: the old light on the new lines from the "
                       "cells' two states (so far %d)\n" :
                       "CLEAN WARNING ray TD cycle %d: OLD LIGHT LOST with the old lines, one "
                       "state only: taken as settled (so far %d)\n",
                  pmy_pack->pmesh->ncycle, trk_nnew[ok ? 0 : 1]);
    }
  }
  // (a build that HrTdKeep does not keep, the moments of I^n itself, writes no state)
  trk_put = trk_old != 0 && (vgd_tdq > 0.0 || vgd_tdf || cln_insteady || vgd_tds1);
  if (trk_put) {TrkTdSpare();}
  if (trk_old != 0 && vgd_tdq < 0.0 && !vgd_tdf && !cln_insteady) {
    // the light at t^n: the static one of the cells it was made of (they may have changed
    // since), and its lag
    const TrkPast p = {vgd_tds, vgd_tds, 0.0};
    TrkLoad(&p);
  } else {
    TrkLoad();
  }
  const bool put = trk_put;
  trk_put = false;
  TrkPhase("ph:trk_setup");
  const int icl = vray_icut - D.i0;
  TrkCut(D, icl);
  if (D.mn != nullptr) {TrkShellStar(D, ScDop());}   // (before the tally takes D.be's place)
  TrkSpent(D.us[0]);   // (D.gd and D.be with it)
  Kokkos::deep_copy(DevExeSpace(), D.cnt, 0.0);
  const Real top = ((ibc_x1max == VET_IBC_MARSHAK) ? iebath_x1max : 0.0);
  // (a start with the light of the cells alone: its lag behind the static light is held)
  D.loc = trk_old != 0 && vgd_tdloc && vgd_tdf && !cln_insteady;
  if (trk_old != 0) {
    for (TrkData *p : {&D, D.mn.get(), D.mr.get()}) {
      if (p != nullptr) {p->la0 = p->la1 = p->lac = DvceArray1D<float>();}
    }
    const bool old = vgd_tdq != 0.0 && !vgd_tdf && !cln_insteady;
    const bool two = old && vgd_tdq > 0.0 && trk_s2;
    // (a shorter step at once, a longer one from two powers on and once it is accepted, TrkThin:
    // a step tried again finds the lags it began with)
    if (put && vgd_tdq > 0.0 && D.pt.m > TrkHoldNow()) {TrkHoldTo(TrkHoldNow());}
    // (mirrors: several passes read the past.  The one build a step: vgd_tds is I^{n-1}, which
    // a step tried again reads once more)
    if (put && two && !D.mir[0] && !D.mir[1] && !SameLight(vgd_tds, vgd_tdo)) {
      D.lac = TrkLagOver();
    }
    const bool over = D.lac.size() > 0;
    D.la0 = old ? TrkLag(two ? vgd_tdp : vgd_tds, false) : DvceArray1D<float>();
    D.la1 = over ? D.lac : two ? TrkLag(vgd_tds, false) : D.la0;
    if (cln_verbose > 0 && D.me == 0) {
      std::printf("RAYLAG cycle %d q %.3e: past states %d, their lags held %d %d; kept %d, m %d\n",
                  pmy_pack->pmesh->ncycle, vgd_tdq, old + two, D.la0.size() > 0,
                  D.la1.size() > 0, put, D.pt.m);
    }
    // (a settled start: no lag, no memory)
    if (put && !over && (vgd_tdq != 0.0 || D.loc)) {D.lac = TrkLag(trk_cur, true);}
    if (D.mn != nullptr) {
      TrkData &N = *D.mn;
      N.la0 = D.la0; N.la1 = D.la1; N.lac = D.lac;
      N.loc = D.loc;
    }
    if (D.mr != nullptr) {   // (its own lines' lags, never written over: TrkRefLag)
      TrkData &R = *D.mr;
      if (old) {R.la0 = TrkRefLag(R, two ? vgd_tdp : vgd_tds, false);}
      R.la1 = two ? TrkRefLag(R, vgd_tds, false) : R.la0;
      if (put && (vgd_tdq != 0.0 || D.loc)) {R.lac = TrkRefLag(R, trk_cur, true);}
      R.loc = D.loc;
    }
  }
  const bool dop = ScDop(), td = trk_old != 0 && (vgd_tdq != 0.0 || D.loc);
  TrkTurns(D, dop, td);
  if (D.mn != nullptr) {TrkTurns(*D.mn, dop, td);}   // (before the count of the crossings)
  if (D.mr != nullptr) {TrkTurns(*D.mr, dop, td);}
  DvceArray1D<Real> own;   // (dbg_lay_book)
  if (cln_laydbg && D.nld > 0) {
    own = DvceArray1D<Real>("trk_layown", 2*static_cast<size_t>(D.nc)*D.n3);
  }
  D.rst = TrkEarly(D);
  D.rdo = (D.rst > 0) ? D.ic : -1;
  TrkLeaves(D, top, [&](const int b) {
    TrkWalkOn(D, dop, td, b, false);
    if (own.size() > 0) {TrkLayOwn(b, own);}
  });
  if (cln_verbose > 0 && D.lac.size() > 0) {TrkLagTell(D, pmy_pack->pmesh->ncycle);}
  TrkPhase("ph:trk_reduce");
  TrkReduce(D);
  TrkSpent(D.rv);
  TrkSpent(D.rn.x);
  TrkPhase("ph:trk_shell");
  if (D.mn != nullptr) {   // the same lines through the shell-mean star (sc_trk_shell.cpp)
    TrkData &M = *D.mn;
    TrkLeaves(M, top, [&](const int b) {TrkWalkOn(M, dop, td, b, false);});
    if (D.mr != nullptr) {
      TrkData &R = *D.mr;
      TrkLeaves(R, top, [&](const int b) {TrkWalkOn(R, dop, td, b, false);});
    }
    TrkShellTell(D, top);
    TrkSpent(D.rv);
    TrkSpent(D.rn.x);
    if (TrkPhoto()) {TrkRungMove();}
  }
  {
    auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), D.cnt);
    for (int a = 0; a < 4; ++a) {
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
  if (D.me == 0 && cln_verbose > 0 && D.nneg[0] + D.nneg[1] + D.nneg[2] + D.nneg[3] > 0.0) {
    const double nc = 2.0*D.nsg*D.n3;
    std::printf("RAYTRK cycle %d q %.3e: time order 1 instead of 2 in %.2g %% of all crossings "
                "(%.0f of %.0f); held old light < 0 in %.0f; mean light < 0 in %.0f, S < 0 in "
                "%.0f\n",
                pmy_pack->pmesh->ncycle, vgd_tdq, 100.0*D.nneg[2]/nc, D.nneg[2], nc,
                D.nneg[3], D.nneg[0], D.nneg[1]);
  }
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, js = id.js, ks = id.ks, nx1 = id.nx1, nx2 = id.nx2, nx3 = id.nx3;
  const int n1 = D.n1, n3 = D.n3, nct = D.nct, nbu = D.nbu;
  const TrkCells ce = D.ce;
  auto org = D.org;
  auto u = D.us[0];
  auto iso = D.iso, bu = D.bus[0], bis = D.biso;
  const TrkMap mp = D.mp;
  const int i0 = D.i0, nf = std::max(nx2*nx3, nx1*std::max(nx2, nx3));
  const int nsd = D.nsd;
  auto fb = D.rv;   // (the ranks' parts are summed)
  auto vs = vray_cs;
  TrkPhase("ph:trk_sides");
  if (D.nr > 1) {   // the light through every MeshBlock's low sides, to all ranks
    auto org_ = mp.org;
    const int g0 = mp.g0;
    par_for("trk_sides", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0, nsd - 1, 0, nf - 1,
    KOKKOS_LAMBDA(const int m, const int s, const int a) {
      // (side s: the low ones along r, theta, phi; cs: r, then all four lateral ones, as
      // a low face of the lanes' frame can be a high one of the mesh)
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
      const int64_t t = mp.At(TRK_N, g, gi, gj, gk);
      for (int r = 0; r < 5; ++r) {
        fb(((static_cast<int64_t>(g)*nsd + s)*5 + r)*nf + a) =
            (l & 1) ? 0.0 : u(t + (TRK_F+5*(l/2)+r)*mp.Num(g));
      }
    });
    std::vector<int64_t> o, ob;
    for (int q = 0; q < D.nr; ++q) {
      o.push_back(static_cast<int64_t>(pmy_pack->pmesh->gids_eachrank[q])*5*nsd*nf);
      ob.push_back(static_cast<int64_t>(D.so[q])*5*nbu*n3);
    }
    o.push_back(static_cast<int64_t>(pmy_pack->pmesh->nmb_total)*5*nsd*nf);
    ob.push_back(static_cast<int64_t>(D.ts.n)*5*nbu*n3);
    TrkAll(fb, o, D);
    // the light no cell keeps: a sum over the ranks
    const DvceArray1D<Real> bb(D.rv.data() + D.nfb, D.nv - D.nfb);
    const TrkSums ts = D.ts;
    const int64_t nn = 5*static_cast<int64_t>(nbu)*n3;
    for (size_t y = 0; y < D.at.size(); ++y) {
      const int64_t o0 = (D.so[D.me] + y)*nn;
      auto by = D.bus[D.at[y]];
      Kokkos::parallel_for("trk_bb0", Kokkos::RangePolicy<DevExeSpace>(0, nbu*n3),
      KOKKOS_LAMBDA(const int t) {
        for (int r = 0; r < 5; ++r) {bb(o0 + static_cast<int64_t>(t)*5 + r) = by(r,t);}
      });
    }
    TrkAll(bb, ob, D);
    Kokkos::parallel_for("trk_bb1", Kokkos::RangePolicy<DevExeSpace>(0, nbu*n3),
    KOKKOS_LAMBDA(const int t) {
      for (int r = 0; r < 5; ++r) {
        Real x[kTrkRanks];
        for (int q = 0; q < ts.n; ++q) {x[q] = bb(q*nn + static_cast<int64_t>(t)*5 + r);}
        bu(r,t) = ts(x);
      }
    });
  }
  auto ar = D.ar;
  auto cl = cln_s;
  const int ic = D.ic;
  auto cs = D.cs;
  auto sb = fvc_dsb, xn = fvc_xn;
  const Real w4 = D.w/(4.0*M_PI);
  TrkPhase("ph:trk_faces");
  TrkHin();
  const bool per = D.per, x0 = D.mir[0] && !per, x1 = D.mir[1] && !per;
  // the same faces of one lane's light: uniform, and the shell-mean star's
  const TrkEdges eg = {ce, ar, n1, nct, x0, x1};
  const TrkSide si = {eg, iso, bis};
  const bool kn = (D.mn != nullptr);
  const TrkSide sm = kn ? TrkSide{eg, D.kt, D.kb} : si;
  auto kf = D.kf;
  const bool cub = (ce.g == TRK_CS), flat = ce.flat;
  auto la = D.la, fr = D.fr;
  auto gn = cln_gn;
  auto ga0 = cln_ga[0], ae0 = pmy_pack->pcoord->area.x1f;
  DvceArray4D<Real> raw;   // (dbg_lay_book: the x1 faces' net light before that)
  const bool lb = (own.size() > 0);
  if (lb) {
    raw = DvceArray4D<Real>("trk_layraw", pmy_pack->nmb_thispack, nx3, nx2, 2);
  }
  par_for("trk_faces", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0, nx3, 0, nx2, 0,
          nx1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const int hi = (i == nx1) + (j == nx2) + (k == nx3);
    if (hi > 1 || (flat && k == nx3)) {return;}   // (flat: x3 has no faces)
    const int gi = org(m,0) + i, gj = org(m,1) + j, gk = org(m,2) + k;
    const int n2 = org(m,3);   // (the MeshBlock's layer)
    if (hi == 0) {
      sb(m,k,j,i) = 0.0;   // (no exchange outside the row: file head)
      xn(m,k,j,i) = 0.0;
    }
    for (int dir = 0; dir < 3; ++dir) {
      if (hi == 1 && !((dir == 0) ? i == nx1 : ((dir == 1) ? j == nx2 : k == nx3))) {
        continue;
      }
      // the MeshBlock's own cell beside the face, and the layer across it
      // (a periodic x1's last face: its first one)
      const bool wrap = (per && dir == 0 && gi == n1);
      const int io = wrap ? 0 : ((dir == 0 && i == nx1) ? gi - 1 : gi);
      const bool in = (dir == 0 && gi > 0 && gi < n1);
      const int no = in ? ce.sh(io == gi ? gi - 1 : gi).n2 : n2;
      // cs: a panel's high face lies in its last cells' slots, any other high one is the low
      // one of the cell beside it, from the same numbers
      const bool edge = cub && dir > 0 && hi && ((dir == 1) ? gj : gk % n2) % n2 == 0;
      const int back = (cub && !edge) ? 0 : 1;
      const int f_ = 2*dir + (((dir == 0 || back) && !wrap) ? hi : 0);
      const int cj = gj - (dir == 1 && hi && back), ck = gk - (dir == 2 && hi && back);
      int n0 = (dir == 0) ? CLN_FX : ((dir == 1) ? CLN_F2 : CLN_F3), kn_ = ks + k, jn_ = js + j;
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
          const TrkPos p = ce.At(io, cj, ck);
          auto of = [&](const int ii) {
            const int nn = ce.sh(ii).n2;
            TrkPos a = p;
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
            const Real a = cs(ce.Cell(p)).s, b = cs(ce.Cell(ce.Next(p, ce.OfMesh(f_, p.a)))).s;
            er = (f_ & 1) ? b : a;
            el = (f_ & 1) ? a : b;
          }
        } else {   // (below the lines: the MeshBlock's own ghosts)
          const bool lo = (dir == 0 && gi == -i0) || (dir == 1 && gj == 0 && ce.w[0] != 0);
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
      const int64_t tc = ce.Num(io, cj, ck);
      const int lf = ce.OfMesh(f_, cub ? tc % n3 : 0), ld = lf/2;   // (in the lane's frame)
      si.Sum(lf, tc, 1.0, si, o);
      eg.Sum(lf, tc,
             [&](const int r, const int, const int64_t z) {
               const TrkPos c_ = ce.Mesh(z);
               const int ci = c_.i, cj = c_.j, ck = c_.k, g = mp.Gid(ci, cj, ck);
               if (g >= mp.g0 && g < mp.g1) {
                 return u(mp.At(TRK_N, g, ci, cj, ck) + (TRK_F+5*ld+r)*mp.Num(g));
               }
               const int li = (ci + i0) % nx1, lj = cj % nx2, lk = ck % nx3;
               const int e = cub ? ce.ToMesh(2*ld, z % n3) : 2*ld, d = e/2;
               const int a = (d == 0) ? lj*nx3 + lk : ((d == 1) ? li*nx3 + lk : li*nx2 + lj);
               return fb(((static_cast<int64_t>(g)*nsd + ((cub && e > 0) ? e - 1 : d))*5 + r)*nf +
                         a);
             },
             [&](const int r, const int y, const int64_t t) {
               return bu(r, static_cast<int64_t>(y)*n3 + t % n3);
             },
             [&](const int r, const int y) {return (r == 0) ? 0.0 : top*bis(r, y);}, f);
      const Real sf = eg.Area(lf, tc/n3);
      const Real wa = (sf > 0.0) ? w4/sf : 0.0;   // (0: the axis)
      Real y[5];
      TrkFace(f, o, wa, ld, y);
      if (lb && dir == 0 && (i == 0 || i == nx1)) {raw(m,k,j,i == nx1) = y[0];}
      if (kn) {   // less what the lines add to the shell-mean star's light
        Real g[5], v[5];
        sm.Sum(lf, tc, top, si, g);
        TrkFace(g, o, wa, ld, v);
        if (v[1] > 0.0) {
          const int t = (dir == 0) ? 0 : 2, e = (dir == 0) ? gi : io;
          const Real b = TrkCommon(y[1], v[1]);
          y[0] -= b*(v[0] - kf(t,e));
          for (int c = 0; c < 3; ++c) {y[2+c] -= b*(v[2+c] - ((c == ld) ? kf(t+1,e) : 0.0));}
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
  TrkSpent(D.rv);
  if (lb) {TrkLayBook(own, raw);}
  if (D.nld > 0) {pmy_pack->pmesh->play->FixFlux(cln_s, CLN_FX, 4);}
  TrkPhase(nullptr);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkLayOwn
//! \brief dbg_lay_book: the energy through the faces between a coarse and a finer shell,
//! summed by the coarse cell from the lines' own segments in it (own(2 t + side), t its
//! slot and lane, + along r), both ways of every line of batch ib: apart from the
//! solver's tallies, which sort the same light by the fine cells

void RadiationVet::TrkLayOwn(const int ib, const DvceArray1D<Real> &own) {
  TrkData &D = *trk;
  const int n3 = D.n3;
  const TrkRange R = D.rg[ib];
  const int p0 = R.p0;
  const unsigned eb = R.e0;
  auto pc = D.pc;
  auto sg = D.sg;
  auto s0 = D.s0;
  auto lw = D.lw;
  const TrkStore q = {D.q, n3};
  const TrkCells ce = D.ce;
  const DvceArray1D<Real> o = own;
  Kokkos::parallel_for("trk_layown", Kokkos::RangePolicy<DevExeSpace>(0, (R.p1 - p0)*n3),
  KOKKOS_LAMBDA(const int t) {
    const TrkPiece P = pc(p0 + t/n3);
    const int a = t % n3, d = P.f & 1, st = d ? -1 : 1, e1 = d ? s0(P.l) - 1 : s0(P.l+1);
    // (with the crossing below the ray cut, whose exit the walk made)
    for (int j = (P.f >> 1) == 2 ? -1 : 0; j < P.n; ++j) {
      const int s = P.s + st*j;
      if (s + st == e1) {continue;}
      const TrkSeg g = sg(s), h = sg(s+st);
      const int ig = ce.sl(g.c).i, ih = ce.sl(h.c).i;
      if (ig == ih || ce.sh(ig).n2 == ce.sh(ih).n2) {continue;}
      const bool gc = ce.sh(ig).n2 < ce.sh(ih).n2;   // (g is the coarse one)
      const TrkSeg c = gc ? g : h;
      const int side = (gc ? ih > ig : ig > ih) ? 1 : 0;
      const Real up = (ih > ig) ? 1.0 : -1.0;
      const Real f = q.X((d ? g.e1 : g.e0) - eb, ce.Lane(a, g.dk)).d;
      const int64_t z = static_cast<int64_t>(c.c)*n3 + ce.Lane(a, c.dk);
      Kokkos::atomic_add(&o(2*z + side), up*lw(P.l)*f);
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkLayBook
//! \brief dbg_lay_book: TrkLayOwn's sums, all ranks', per area to LayerBook, with the
//! fine faces' own sums raw(m,k,j,side): the lines' light on both sides, before the fine
//! faces are cleared of the shell-mean star's error (sc_trk_shell.cpp; the coarse face
//! then takes their mean, FixFlux, so the rows have one flux: LAYROW)

void RadiationVet::TrkLayBook(const DvceArray1D<Real> &sum, const DvceArray4D<Real> &raw) {
  TrkData &D = *trk;
#if MPI_PARALLEL_ENABLED
  if (D.nr > 1) {
    auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), sum);
    MPI_Allreduce(MPI_IN_PLACE, h.data(), static_cast<int>(h.size()), MPI_ATHENA_REAL,
                  MPI_SUM, MPI_COMM_WORLD);
    Kokkos::deep_copy(sum, h);
  }
#endif
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, js = id.js, ks = id.ks, nx1 = id.nx1, nx2 = id.nx2, nx3 = id.nx3;
  const int ic = D.ic;
  const Real w4 = D.w/(4.0*M_PI);
  const TrkCells ce = D.ce;
  auto org = D.org;
  auto ar = D.ar;
  auto cl = cln_s;
  auto ro = pmy_pack->pmesh->play->Roles();
  DvceArray5D<Real> own("lay_own", pmy_pack->nmb_thispack, 1, cl.extent_int(2),
                        cl.extent_int(3), cl.extent_int(4));
  par_for("trk_laybook", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0, 1, 0, nx3 - 1,
          0, nx2 - 1,
  KOKKOS_LAMBDA(const int m, const int s, const int k, const int j) {
    const int i = s ? nx1 : 0, gi = org(m,0) + (s ? nx1 - 1 : 0);
    const int gj = org(m,1) + j, gk = org(m,2) + k;
    Real &y = own(m,0,ks+k,js+j,is+i);
    if (ro(2*m + s,0) != 2) {
      y = raw(m,k,j,s);
    } else if (gi + s < ic || gi < 0) {
      y = NAN;
    } else {
      const int64_t t = ce.Num(gi, gj, gk);
      const TrkArea A = ar(ce.sl(t/ce.n).r);
      y = w4*sum(2*t + s)/(s ? A.r1 : A.r0);
    }
  });
  LayerBook(own);
}

// a cell's stored moments, per its J (Realizable)
struct CellSet {
  DvceArray5D<Real> cs;
  int m, k, j, i;
  KOKKOS_INLINE_FUNCTION
  Real operator[](const int c) const {return (c == CLN_J) ? 1.0 : cs(m,c,k,j,i);}
};

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkClosure
//! \brief ClosureFromSc's cell moments from the tallies

void RadiationVet::TrkClosure() {
  TrkPhase("ph:trk_closure");
  TrkData &D = *trk;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int n3 = D.n3;
  const TrkCells ce = D.ce;
  auto org = D.org;
  auto u = D.us[0];
  auto iso = D.iso;
  const TrkMap mp = D.mp;
  auto cs = cln_s;
  auto sc = D.cs;
  auto ar = D.ar;
  const int n1 = D.n1, ic = D.ic, i00 = D.i0;
  const Real w4 = D.w/(4.0*M_PI);
  auto valid = cln_v;
  auto iw_ = iw;
  const Real ray_min = cln_raymin;
  const bool kn = (D.mn != nullptr);
  auto kt = D.ks;
  auto ke = D.kt, kh = D.kb;   // (the mean star's own exits)
  auto bu = D.bus[0], bis = D.biso;
  const Real a0 = D.end[0], a1 = D.end[1], b0 = D.end[2], b1 = D.end[3];
  const bool cub = (ce.g == TRK_CS);
  auto la = D.la, fr = D.fr;
  auto ne = D.ne;
  auto gn = cln_gn;
  const int kb = KpSlot(cub);
  const bool per = D.per;
  const bool opn = (ibc_x1min != VET_IBC_REFLECT && ibc_x1min != VET_IBC_FLUX && !per);
  // (vet_vsc's J, K, H: as the slab sweep's)
  auto vc = vet_cell;
  const bool jo = (ce.g == TRK_CART && vc.extent_int(0) >= pmy_pack->nmb_thispack);
  const int sfs = trk_fl ? cs.extent_int(1) - CLN_NSF : -1;
  auto fz = trk_fz;
  auto bv = vray_bf;
  const bool dop = cln_feedback && vray_bf.extent_int(0) > 0;
  if (cln_verbose > 0) {
    Real nj = 0.0, sj[2] = {1.0e9, 1.0e9};   // (cells; minus their last shell, their first)
    Kokkos::parallel_reduce("trk_nj", Kokkos::RangePolicy<DevExeSpace>(D.hs[D.ic].c0*n3,
                                                                      D.nc*n3),
    KOKKOS_LAMBDA(const int t, Real &a, Real &hi, Real &lo) {
      const TrkPos p = ce.Mesh(t);
      if (ce.Off(p)) {return;}
      const int i = p.i, j = p.j, k = p.k;
      const int g = mp.Gid(i, j, k);
      if (g < mp.g0 || g >= mp.g1) {return;}
      const int64_t q = mp.At(TRK_N, g, i, j, k), n = mp.Num(g);
      if (!(u(q + TRK_J*n)/iso(TRK_J,t/n3) > u(q + TRK_X*n)/sc(t).chi)) {
        a += 1.0;
        hi = fmin(hi, -1.0*(i + i00));
        lo = fmin(lo, 1.0*(i + i00));
      }
    }, Kokkos::Sum<Real>(nj), Kokkos::Min<Real>(sj[0]), Kokkos::Min<Real>(sj[1]));
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, &nj, 1, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, sj, 2, MPI_ATHENA_REAL, MPI_MIN, MPI_COMM_WORLD);
#endif
    if (nj > 0.0 && D.me == 0) {
      std::printf("RAYTRK cycle %d: told J <= 0 in %.0f cells of shells %.0f .. %.0f\n",
                  pmy_pack->pmesh->ncycle, nj, sj[1], -sj[0]);
    }
  }
  const bool rz = (std::getenv("TRK_RZ") != nullptr);   // (TEST)
  const SolveArgs *px = DevArgs(MakeArgs(), 3);
  auto x3v = pmy_pack->pcoord->x3v;
  const Real ic_ = 1.0/c_light;
  auto hr = D.hr;
  Kokkos::View<Real *, DevMemSpace> rs("trk_rs", rz ? 80 + 192 : 1);
  par_for("trk_closure", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke,
          id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const int gi = org(m,0) + i - id.is, gj = org(m,1) + j - id.js;
    Real q[CLN_N] = {0.0}, km[3] = {0.0, 0.0, 0.0};   // (km: k- of the r family)
    for (int a = CLN_FH; a < CLN_KP && cub && a < cs.extent_int(1); ++a) {q[a] = cs(m,a,k,j,i);}
    for (int a = 0; a < 4; ++a) {
      q[CLN_F2+a] = cs(m,CLN_F2+a,k,j,i);
      q[CLN_FX+a] = cs(m,CLN_FX+a,k,j,i);
      q[CLN_F3+a] = cs(m,CLN_F3+a,k,j,i);
    }
    const Real en = iw_(m,VET_IW_EN,k,j,i);
    // (ray_trk_sf: the sweep's S and E over its J, beta, dS/dE for the faces, FaceLight)
    auto face = [&]() {
      if (sfs < 0) {return;}
      const Real jr = cs(m,CLN_J,k,j,i);
      for (int a = 0; a < 2; ++a) {cs(m,sfs+a,k,j,i) = (jr > 0.0) ? fz(m,a,k,j,i)/jr : 1.0;}
      for (int a = 0; a < 3; ++a) {cs(m,sfs+2+a,k,j,i) = dop ? bv(m,a,k,j,i) : 0.0;}
      cs(m,sfs+5,k,j,i) = fz(m,5,k,j,i);
    };
    const int gk = org(m,2) + k - id.ks, gm = m + mp.g0;
    if (gi < ic) {   // below the ray cut: the diffusion limit, P = E/3, no thin share
      // (I = J + 3 n . H of the cell's E and F, as today's rays: ThickI.  With H = 0 the
      // light of moving gas, 4/3 beta J, looked like a flux against the gas and gave the
      // faces a thin share.  H at most J/3: no light below 0)
      Real e[3][3], h[3] = {0.0, 0.0, 0.0}, kc[9], v2 = 0.0;
      ThickFrame(*px, x3v, m, k, j, i, e);
      for (int b = 0; b < 3; ++b) {
        const Real y = ic_*iw_(m,VET_IW_F1+b,k,j,i);
        v2 += y*y;
        if (cub) {
          for (int c = 0; c < 3; ++c) {h[c] += y*e[b][c];}
        } else {
          h[b] = y;
        }
      }
      if (9.0*v2 > en*en) {
        for (int b = 0; b < 3; ++b) {h[b] *= en/(3.0*sqrt(v2));}
      }
      q[CLN_J] = q[CLN_JR] = en;
      for (int a = 0; a < 3; ++a) {
        q[CLN_D11+a] = en/3.0;
        if (cub) {continue;}
        q[CLN_HP+a] = 0.25*en + 0.5*h[a];
        q[CLN_HM+a] = -0.25*en + 0.5*h[a];
        for (int b = 0; b < 3; ++b) {
          q[kb+3*a+b] = (a == b) ? en/6.0 + 0.375*h[a] : 0.1875*h[b];
        }
        q[CLN_KMX+a] = (a == 0) ? en/6.0 - 0.375*h[0] : -0.1875*h[a];
      }
      if (cub) {   // (half ranges about the face families' normals, CsFamily's)
        for (int f = 0; f < 3; ++f) {
          Real n[3], w = 0.0, hn = 0.0;
          for (int c = 0; c < 3; ++c) {
            n[c] = (f == 0) ? gn.At<CLG_R>(m,c,k,j,i) :
                   gn.At<CLG_N>(m,3*f+c,k,j,i) + gn.At<CLG_N>(m,3*f+c,k+(f == 2),j+(f == 1),i);
            w += n[c]*n[c];
          }
          for (int c = 0; c < 3; ++c) {n[c] /= sqrt(w); hn += h[c]*n[c];}
          q[CLN_HP+f] = 0.25*en + 0.5*hn;
          q[CLN_HM+f] = -0.25*en + 0.5*hn;
          for (int c = 0; c < 3; ++c) {
            const Real y = 0.1875*(hn*n[c] + h[c]);
            q[kb+3*f+c] = en/6.0*n[c] + y;
            kc[3*f+c] = en/6.0*n[c] - y;
          }
        }
        StoreMoments(cs, valid, q, m, k, j, i, kb, CLN_N, en, ray_min);
        const bool on = (cs(m,CLN_J,k,j,i) > 0.0);
        for (int a = 0; a < 9; ++a) {
          cs(m,CLN_KMC+a,k,j,i) = on ? kc[a]/en : ((a % 4 == 0) ? 1.0/6.0 : 0.0);
        }
        face();
        return;
      }
      StoreMoments(cs, valid, q, m, k, j, i, kb, CLN_N, en, ray_min);
      face();
      return;
    }
    const int64_t t = ce.Num(gi, gj, gk);
    const int c = t/n3;
    // cs: the cell's axes in the mesh's Cartesian frame: r, the lane's xi normal, r x this
    Real ax[3][3] = {{0.0}}, n3_[2] = {0.0, 1.0};
    const TrkPos at = ce.At(gi, gj, gk);
    auto csput = [&]() {   // (q: in those axes, the half ranges about the lane's normals)
      Real K[3][3], P[3][3], M[3][3], N[3][3], V[3][3];
      const int s[3][3] = {{0, 3, 4}, {3, 1, 5}, {4, 5, 2}};
      for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
          K[a][b] = 0.0;
          for (int c = 0; c < 3; ++c) {
            for (int d = 0; d < 3; ++d) {K[a][b] += ax[c][a]*q[CLN_D11+s[c][d]]*ax[d][b];}
          }
        }
      }
      // (the third family's own axes: r, the direction level with r and the normal, it)
      for (int c = 0; c < 3; ++c) {
        N[0][c] = ax[0][c]; N[1][c] = ax[1][c];
        N[2][c] = n3_[0]*ax[1][c] + n3_[1]*ax[2][c];
        V[0][c] = ax[0][c]; V[2][c] = N[2][c];
        V[1][c] = n3_[1]*ax[1][c] - n3_[0]*ax[2][c];
      }
      for (int f = 0; f < 3; ++f) {
        for (int c = 0; c < 3; ++c) {
          P[f][c] = M[f][c] = 0.0;
          for (int a = 0; a < 3; ++a) {
            P[f][c] += q[kb+3*f+a]*((f == 2) ? V[a][c] : ax[a][c]);
            M[f][c] += (f == 0) ? km[a]*ax[a][c] : N[f][a]*K[a][c];
          }
          if (f > 0) {M[f][c] -= P[f][c];}
        }
      }
      q[CLN_D11] = K[0][0]; q[CLN_D11+1] = K[1][1]; q[CLN_D11+2] = K[2][2];
      q[CLN_D11+3] = K[0][1]; q[CLN_D11+4] = K[0][2]; q[CLN_D11+5] = K[1][2];
      Real hp[3], hm[3], kc[9];
      for (int f = 0; f < 3; ++f) {   // the mesh's families: a quarter's may be turned
        const int l = ce.OfMesh(2*f + 1, at.a), e = l/2;
        const bool up = (l & 1);
        hp[f] = up ? q[CLN_HP+e] : -q[CLN_HM+e];
        hm[f] = up ? q[CLN_HM+e] : -q[CLN_HP+e];
        for (int c = 0; c < 3; ++c) {
          q[kb+3*f+c] = up ? P[e][c] : -M[e][c];
          kc[3*f+c] = up ? M[e][c] : -P[e][c];
        }
      }
      for (int f = 0; f < 3; ++f) {q[CLN_HP+f] = hp[f]; q[CLN_HM+f] = hm[f];}
      StoreMoments(cs, valid, q, m, k, j, i, kb, CLN_N, en, ray_min);
      const bool on = (cs(m,CLN_J,k,j,i) > 0.0);
      for (int a = 0; a < 9; ++a) {   // (k-, as rad_vet_closure_rays.cpp)
        cs(m,CLN_KMC+a,k,j,i) = on ? kc[a]/q[CLN_J] : ((a % 4 == 0) ? 1.0/6.0 : 0.0);
      }
    };
    if (cub) {
      const int o = ce.sl(c).o;
      for (int a = 0; a < 3; ++a) {
        for (int c = 0; c < 3; ++c) {
          for (int b = 0; b < 3; ++b) {ax[a][c] += la(at.a,3*c+b)*fr(3*a+b,o);}
        }
      }
      n3_[0] = ne(0,o); n3_[1] = ne(1,o);
    }
    const TrkArea A = ar(ce.sl(c).r);
    const int64_t ua = mp.At(TRK_N, gm, gi, gj, gk), un = mp.Num(gm);
    auto ut = [&](const int s) {return u(ua + s*un);};
    const Real jm = ut(TRK_J)/iso(TRK_J,c);   // (the shares' float sum taken out)
    // (a moment: the sampled one of I - J, J's exact)
    // (ray_trk_shell: less what the lines add to the shell-mean light's)
    // (each half range takes off the share of the round star's error that it holds of that
    // star's light, TrkCommon.  One share for all, the darkest pair's, fell from .04 to .004 in
    // the clear cells above a star, where next to no light comes back in, with any small change of
    // that: J 12 % off with the lines' own light right)
    Real sh_[3][2] = {}, ck[3] = {0.0, 0.0, 0.0}, b = 0.0;   // (up, down; K's part; J's share)
    if (kn && TrkCommon(ut(TRK_J), ke(TRK_J,c)) > 0.0) {
      Real w = 0.0;
      for (int a = 0; a < 3; ++a) {
        const int p = TRK_KP + 4*a, z = (a == 0) ? TRK_KM : TRK_K + a - 1;
        const Real gp = ke(p,c), gm_ = (a == 0) ? ke(z,c) : ke(z,c) - gp;
        const Real kp = kt(p,c), km_ = (a == 0) ? kt(z,c) : kt(z,c) - kp;
        sh_[a][0] = TrkCommon(ut(p), gp);
        sh_[a][1] = fmax(TrkCommon((a == 0) ? ut(z) : ut(z) - ut(p), gm_), 0.0);
        ck[a] = sh_[a][0]*kp + sh_[a][1]*km_;
        b += sh_[a][0]*gp + sh_[a][1]*gm_;
        w += gp + gm_;
      }
      b = (w > 0.0) ? b/w : 0.0;
    }
    // (what a moment loses of the star's error)
    auto off = [&](const int s) {
      if (s == TRK_K || s == TRK_K + 1) {return ck[s-TRK_K+1];}
      Real f = b;
      if (s >= TRK_HP && s < TRK_HP + 3) {f = sh_[s-TRK_HP][0];}
      if (s >= TRK_HM && s < TRK_HM + 3) {f = sh_[s-TRK_HM][1];}
      if (s >= TRK_KP && s < TRK_KP + 9) {f = sh_[(s-TRK_KP)/3][0];}
      if (s >= TRK_KM && s < TRK_KM + 3) {f = sh_[0][1];}
      return f*kt(s,c);
    };
    // (J': file head; what it takes out of J, the isotropic share of K and H+- loses too,
    // so that D's trace is 1 and the flux in thick gas is S's own difference)
    const Real xj = ut(TRK_X)/static_cast<Real>(sc(t).chi);
    const Real xk = kn ? xj - b*kt(TRK_X,c) : xj;
    const Real ju = TrkUniform(ut, [&](const int s) {return iso(s,c);}, jm);
    auto mo = [&](const int s) {
      const Real y = ut(s) + ju*(TrkEven(s) - iso(s,c)) - xk*TrkEven(s);
      return kn ? y - off(s) : y;
    };
    q[CLN_J] = q[CLN_JR] = jm - xj - (kn ? ck[0] + ck[1] + ck[2] - b*kt(TRK_X,c) : 0.0);
    if (rz && jm > 0.0) {   // TEST TRK_RZ: half ranges below 0 after each step they are made in
      const int is_[9] = {TRK_HP, TRK_HP+1, TRK_HP+2, TRK_HM, TRK_HM+1, TRK_HM+2, TRK_KM,
                          TRK_KP, TRK_KP+4};
      Real lo[4] = {0.0, 0.0, 0.0, 0.0};
      for (int a = 0; a < 9; ++a) {
        const int s = is_[a];
        const Real sg = (a > 2 && a < 6) ? -1.0 : 1.0;
        Real y = ut(s);
        lo[0] = fmin(lo[0], sg*y);
        y += ju*(TrkEven(s) - iso(s,c));
        lo[1] = fmin(lo[1], sg*y);
        y -= xk*TrkEven(s);
        lo[2] = fmin(lo[2], sg*y);
        if (kn) {y -= off(s);}
        lo[3] = fmin(lo[3], sg*y);
      }
      const Real d = static_cast<Real>(sc(t).chi)*2.0*hr(gi);
      const int y = 10*((d > 1.0e-6) + (d > 1.0e-4) + (d > 0.01) + (d > 0.1) + (d > 1.0) +
                        (d > 10.0) + (d > 100.0));
      Kokkos::atomic_add(&rs(y), 1.0);
      if (!(q[CLN_J] > 0.0)) {Kokkos::atomic_add(&rs(y+9), 1.0);}
      // (the lowest eigenvalue of K/J - H H^T/J^2 after each step: how many below 0 by > 1e-12,
      // 1e-3, 1e-2, 1e-1, the lowest, and the largest share of J that the step moves)
      for (int st = 0; st < 4; ++st) {
        auto mv = [&](const int s) {
          Real v = ut(s);
          if (st > 0) {v += ju*(TrkEven(s) - iso(s,c));}
          if (st > 1) {v -= ((st > 2) ? xk : xj)*TrkEven(s);}
          return (st > 2 && kn) ? v - off(s) : v;
        };
        const Real jj = (st < 2) ? jm : (st < 3) ? jm - xj : q[CLN_J];
        if (!(jj > 0.0)) {continue;}
        Real h[3], d[6];
        for (int a = 0; a < 3; ++a) {h[a] = (mv(TRK_HP+a) + mv(TRK_HM+a))/jj;}
        for (int a = 0; a < 6; ++a) {d[a] = TrkKat(mv, a)/jj;}
        const Real e0 = d[0] - h[0]*h[0], e1 = d[1] - h[1]*h[1], e2 = d[2] - h[2]*h[2];
        const Real o0 = d[3] - h[0]*h[1], o1 = d[4] - h[0]*h[2], o2 = d[5] - h[1]*h[2];
        const Real tr = (e0 + e1 + e2)/3.0;
        const Real p2 = SQR(e0 - tr) + SQR(e1 - tr) + SQR(e2 - tr) +
                        2.0*(o0*o0 + o1*o1 + o2*o2), pp = sqrt(p2/6.0);
        Real lw = tr;
        if (pp > 0.0) {
          const Real x = (e0 - tr)/pp, yy = (e1 - tr)/pp, zz = (e2 - tr)/pp;
          const Real w0 = o0/pp, w1 = o1/pp, w2 = o2/pp;
          const Real r = 0.5*(x*(yy*zz - w2*w2) - w0*(w0*zz - w2*w1) + w1*(w0*w2 - yy*w1));
          lw = tr + 2.0*pp*cos(acos(fmax(-1.0, fmin(1.0, r)))/3.0 + 2.0*M_PI/3.0);
        }
        const int o = 80 + 6*(4*(y/10) + st);
        const Real lm[4] = {1.0e-12, 1.0e-3, 1.0e-2, 1.0e-1};
        for (int a = 0; a < 4; ++a) {if (lw < -lm[a]) {Kokkos::atomic_add(&rs(o+a), 1.0);}}
        Kokkos::atomic_min(&rs(o+4), lw);
        const Real mvd = (st == 0) ? fabs(iso(TRK_J,c) - 1.0) : (st == 1) ? ju/jm :
                         (st == 2) ? fabs(xj)/jm : fabs(jm - xj - q[CLN_J])/jm;
        Kokkos::atomic_max(&rs(o+5), mvd);
      }
      for (int a = 0; a < 4; ++a) {
        if (lo[a] < -1.0e-12*jm) {Kokkos::atomic_add(&rs(y+1+a), 1.0);}
        if (lo[a] < -1.0e-3*jm) {Kokkos::atomic_add(&rs(y+5+a), 1.0);}
      }
    }
    for (int a = 0; a < 6; ++a) {q[CLN_D11+a] = TrkKat(mo, a);}
    for (int a = 0; a < 3; ++a) {
      q[CLN_HP+a] = mo(TRK_HP+a);
      q[CLN_HM+a] = mo(TRK_HM+a);
      km[a] = mo(TRK_KM+a);
      for (int b = 0; b < 3; ++b) {q[kb+3*a+b] = mo(TRK_KP+3*a+b);}
    }
    // the end cells' outward half ranges: the light the lines take out through the mesh's
    // x1 face (read by that face only; the face slots beyond the top are x1 ghosts)
    // Their momentum likewise (HrPi: div Pi, the flux that pushes the gas): the cell's mean
    // holds less of its outward light the thicker it is.  By the lines' own sum for
    // uniform light, so that this one is exact: 1/6 along r, 0 across
    if (gi == 0 && opn && i00 == 0) {
      q[CLN_HM] = -w4*ut(TRK_F+1)/A.r0;
      const Real g = ut(TRK_F+2)/iso(TRK_F+2,c);
      for (int a = 0; a < 3; ++a) {
        km[a] = (a == 0) ? g/6.0 : w4*(ut(TRK_F+2+a) - g*iso(TRK_F+2+a,c))/A.r0;
      }
      const Real v = kn ? ke(TRK_F+2,c)/iso(TRK_F+2,c) : 0.0;
      if (v > 0.0) {
        q[CLN_HM] += sh_[0][1]*w4*(ke(TRK_F+1,c)/A.r0 - a0);
        for (int a = 0; a < 3; ++a) {
          km[a] -= sh_[0][1]*((a == 0) ? (v - b0)/6.0 :
                             w4*(ke(TRK_F+2+a,c) - v*iso(TRK_F+2+a,c))/A.r0);
        }
      }
    }
    if (gi == n1 - 1 && !per) {
      const int y = ce.sh(gi).hr + c - ce.sh(gi).c0, z = y*n3 + t % n3;
      q[CLN_HP] = w4*bu(1,z)/A.r1;
      const Real g = bu(2,z)/bis(2,y);
      for (int a = 0; a < 3; ++a) {
        q[kb+a] = (a == 0) ? g/6.0 : w4*(bu(2+a,z) - g*bis(2+a,y))/A.r1;
      }
      const Real v = kn ? kh(2,y)/bis(2,y) : 0.0;
      if (v > 0.0) {
        q[CLN_HP] -= sh_[0][0]*w4*(kh(1,y)/A.r1 - a1);
        for (int a = 0; a < 3; ++a) {
          q[kb+a] -= sh_[0][0]*((a == 0) ? (v - b1)/6.0 :
                        w4*(kh(2+a,y) - v*bis(2+a,y))/A.r1);
        }
      }
    }
    q[CLN_C1] = ut(TRK_C1) - (kn ? b*kt(TRK_C1,c) : 0.0);
    if (cub) {csput(); face(); return;}
    if (jo) {
      vc(m,VETRAY_J,k,j,i) = q[CLN_J];
      for (int a = 0; a < 6; ++a) {vc(m,VETRAY_J+1+a,k,j,i) = q[CLN_D11+a];}
      for (int a = 0; a < 3; ++a) {vc(m,VETRAY_J+7+a,k,j,i) = mo(TRK_HP+a) + mo(TRK_HM+a);}
    }
    for (int a = 0; a < 3; ++a) {q[CLN_KMX+a] = km[a];}
    StoreMoments(cs, valid, q, m, k, j, i, kb, CLN_N, en, ray_min);
    face();
  });
  if (rz) {
    auto z = Kokkos::create_mirror_view_and_copy(HostMemSpace(), rs);
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, z.data(), 80, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
    for (int b = 0; b < 8 && D.me == 0; ++b) {
      if (!(z(10*b) > 0.0)) {continue;}
      for (int st = 0; st < 4; ++st) {   // (rank 0's cells)
        const int o = 80 + 6*(4*b + st);
        std::printf("TRKRE cycle %d depth bin %d after %s: lowest eigenvalue below 0 by > 1e-12 "
                    "%.0f, 1e-3 %.0f, .01 %.0f, .1 %.0f; lowest %.3e; largest share of J %.3e\n",
                    pmy_pack->pmesh->ncycle, b,
                    (st == 0) ? "sum" : (st == 1) ? "iso" : (st == 2) ? "source" : "star",
                    z(o), z(o+1), z(o+2), z(o+3), z(o+4), z(o+5));
      }
      std::printf("TRKRS cycle %d depth bin %d (1e-6 1e-4 .01 .1 1 10 100): cells %.0f, a half "
                  "range below 0 after sum | iso | source | mean star: %.0f %.0f %.0f %.0f, by "
                  "> 1e-3 J %.0f %.0f %.0f %.0f, J' <= 0 %.0f\n", pmy_pack->pmesh->ncycle, b,
                  z(10*b), z(10*b+1), z(10*b+2), z(10*b+3), z(10*b+4), z(10*b+5), z(10*b+6),
                  z(10*b+7), z(10*b+8), z(10*b+9));
    }
  }
  if (rz) {   // TEST: the cells whose moments no light can
    const SolveArgs x = MakeArgs();          // have (Realizable's conditions), by depth
    const SolveArgs *px = DevArgs(x, 0);
    auto op = opac;
    Kokkos::View<Real *, DevMemSpace> nb("trk_rz", 8*12);
    par_for("trk_rz", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke,
            id.js, id.je, id.is, id.ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const SolveArgs &y = *px;
      if (org(m,0) + i - id.is < ic || !(cs(m,CLN_J,k,j,i) > 0.0)) {return;}
      const Real dr = y.geo ? y.x1f(m,i+1) - y.x1f(m,i) : 1.0/InvDx(y, 0, m);
      const Real t = op(m,VET_OP_T,k,j,i)*dr;
      const int b = (t > 1.0e-6) + (t > 1.0e-4) + (t > 0.01) + (t > 0.1) + (t > 1.0) +
                    (t > 10.0) + (t > 100.0);
      auto add = [&](const int n) {Kokkos::atomic_add(&nb(12*b+n), 1.0);};
      add(0);
      const CellSet q{cs, m, k, j, i};   // (the check that the closure's line asks)
      if (Realizable(y, q, m, k, j, i, cub)) {return;}
      add(1);
      Real s[3], h[3], a[3][3], w = 0.0;
      for (int c = 0; c < 3; ++c) {
        s[c] = cs(m,CLN_HP+c,k,j,i) + cs(m,CLN_HM+c,k,j,i);
      }
      RayFlux(y, m, k, j, i, s, h);
      const int e[3][3] = {{0, 3, 4}, {3, 1, 5}, {4, 5, 2}};
      for (int c = 0; c < 3; ++c) {
        for (int d = 0; d < 3; ++d) {a[c][d] = cs(m,CLN_D11+e[c][d],k,j,i) - h[c]*h[d];}
        w = fmax(w, -a[c][c]);
      }
      const Real eps = 1.0e-12;
      const Real m01 = a[0][0]*a[1][1] - a[0][1]*a[0][1];
      const Real m02 = a[0][0]*a[2][2] - a[0][2]*a[0][2];
      const Real m12 = a[1][1]*a[2][2] - a[1][2]*a[1][2];
      const Real det = a[0][0]*m12 - a[0][1]*(a[0][1]*a[2][2] - a[1][2]*a[0][2]) +
                       a[0][2]*(a[0][1]*a[1][2] - a[1][1]*a[0][2]);
      bool bad = false;
      if (h[0]*h[0] + h[1]*h[1] + h[2]*h[2] > 1.0 + eps) {add(2); bad = true;}
      if (w > eps) {add(3); bad = true;}
      if (m01 < -eps || m02 < -eps || m12 < -eps || det < -eps) {add(4); bad = true;}
      if (cub) {
        Real nd[3][3], v[4] = {0.0, 0.0, 0.0, 0.0};
        CsFamily(y, m, k, j, i, nd);
        for (int c = 0; c < 3; ++c) {
          Real pp = 0.0, pm = 0.0;
          for (int d = 0; d < 3; ++d) {
            pp += cs(m,CLN_KP+3*c+d,k,j,i)*nd[c][d];
            pm += cs(m,CLN_KMC+3*c+d,k,j,i)*nd[c][d];
          }
          v[0] = fmax(v[0], -fmin(pp, pm));
          v[1] = fmax(v[1], fmax(pp - cs(m,CLN_HP+c,k,j,i), pm + cs(m,CLN_HM+c,k,j,i)));
        }
        if (v[0] > eps) {add(5); bad = true;}
        if (v[1] > eps) {add(6); bad = true;}
        if (v[0] > 1.0e-3 || v[1] > 1.0e-3) {add(7);}
      }
      if (bad) {
        if (sfs >= 0 && cs(m,sfs,k,j,i) < 1.0) {add(8);}   // (S below its J)
        if (w > 1.0e-3) {add(9);}
      }
    });
    auto z = Kokkos::create_mirror_view_and_copy(HostMemSpace(), nb);
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, z.data(), 96, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
    const char *nm[8] = {"<1e-6", "<1e-4", "<.01", "<.1", "<1", "<10", "<100", ">100"};
    for (int b = 0; b < 8 && D.me == 0; ++b) {
      if (!(z(12*b) > 0.0)) {continue;}
      std::printf("TRKRZ cycle %d depth %s: cells %.0f bad %.0f | |H|>J %.0f diag %.0f minor "
                  "%.0f k+-<0 %.0f k+->h+- %.0f | those > 1e-3 %.0f, diag > 1e-3 %.0f | S < J "
                  "%.0f\n", pmy_pack->pmesh->ncycle, nm[b], z(12*b), z(12*b+1), z(12*b+2),
                  z(12*b+3), z(12*b+4), z(12*b+5), z(12*b+6), z(12*b+7), z(12*b+9),
                  z(12*b+8));
    }
  }
  for (auto &v : D.us) {TrkSpent(v);}
  HrShapes();
  TrkPhase(nullptr);
  trk_inb = false;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkTdInit
//! \brief the old light (one value per held crossing, way and lane) made at the
//! first build: the cells' E (rays_td_init = local), else the first build's static light

void RadiationVet::TrkTdInit() {
  if (t2_beonly) {vgd_tds2 = false;}
  if (trk == nullptr) {   // (a redo of the start makes I^0 again)
    // (in a build: the uniform light is walked in the shared scratch, not in another one)
    const bool in = trk_inb;
    trk_inb = true;
    TrkSetup();
    trk_inb = in;
  }
  TrkData &D = *trk;
  const int n3 = D.n3;
  const TrkCells ce = D.ce;
  const bool rf = vgd_tdrh.extent_int(0) == pmy_pack->nmb_thispack &&
                  vgd_tdrh.extent_int(1) == HrTdNch();
  if (pmy_pack->pmesh->ncycle > 0 && !rf && trk_old != 0 && D.me == 0) {
    std::printf("<rad_vet> NOTE ray_trk: the restart file has no old light of these lines, "
                "they start from the restart state\n");
  }
  if (trk_old == 0) {   // (static lines: none held)
    vgd_tds = RayArr5D("trk_old", 1, 1, 1, 1, 1);
    trk_cur = RayArr5D("trk_cur", 1, 1, 1, 1, 1);
  } else {
    vgd_tds = TrkMake("trk_old");
    // (HrTdRst's layout: every MeshBlock, from its first shell on)
    vgd_tdmh.resize(pmy_pack->nmb_thispack);
    for (int m = 0; m < pmy_pack->nmb_thispack; ++m) {vgd_tdmh[m] = m;}
    vgd_tdm = DvceArray1D<int>("vet_hr_tdm", pmy_pack->nmb_thispack);
    Kokkos::deep_copy(vgd_tdm, HostArray1D<int>(vgd_tdmh.data(), vgd_tdmh.size()));
  }
  if (cln_poisonon && trk_old != 0) {Kokkos::deep_copy(vgd_tds, RayReal(cln_poison));}
  vgd_tdb0 = 0;
  // (static lines need no first light: every build is made from its state alone)
  vgd_tdf = !rf && trk_old != 0;   // (I^0: the first build, static or local, TrkPass)
  vgd_tdal = false;
  vgd_tdook = false;
  vgd_tdoa = -1.0e300;
  if (rf) {   // the file's light and its cut, as after the build that made them
    auto &id = pmy_pack->pmesh->mb_indcs;
    if (trk_old != 0) {TrkRstLoad(vgd_tds, 0);}
    TrkCut(D, std::max((cln_rcut_on ? cln_rcut : 0) - D.i0, 0));
    vgd_tda = vgd_tdrh(0, HrTdNch() - 1, id.ks, id.js, id.is);
    const Real lt = vgd_tdrh(0, 2*HrTdNd(), id.ks, id.js, id.is);
    if (lt > -1.0e299) {
      HrTdOldSync();
      vgd_tdo = TrkMake("trk_tdo");
      if (trk_old != 0) {TrkRstLoad(vgd_tdo, 1);}
      vgd_tdohv = false;
      vgd_tdot = lt;
      vgd_tdoa = vgd_tda;
      vgd_tdook = true;
    }
    if (trk_old != 0) {TrkLagRead();}
    vgd_tdrcyc = pmy_pack->pmesh->ncycle;   // (a redo of this step: HrTdRedo)
    vgd_tdrta = vgd_tda;
    vgd_tdrok = vgd_tdook;
    vgd_tdrot = vgd_tdot;
    vgd_tdroa = vgd_tdoa;
  }
  vgd_tdr = DvceArray5D<Real>();
  vgd_tdrh = HostArray5D<Real>();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkRstLoad
//! \brief the cells' chi and S of I^n (q = 0) or I^{n-1} from a restart's channels (HrTdRst)

void RadiationVet::TrkRstLoad(const RayArr5D &x, const int q) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  auto h = Kokkos::create_mirror_view(x);
  auto f = vgd_tdrh;
  const int np = TrkNpast();
  for (int m = 0; m < pmy_pack->nmb_thispack; ++m) {
    for (int i = 0; i < id.nx1; ++i) {
      for (int j = 0; j < id.nx2; ++j) {
        for (int k = 0; k < id.nx3; ++k) {
          for (int d = 0; d < np; ++d) {
            h(m,i,j,k,d) = static_cast<RayReal>(f(m,np*q+d,k+id.ks,j+id.js,i+id.is));
          }
        }
      }
    }
  }
  Kokkos::deep_copy(x, h);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkLagWrite, TrkLagRead
//! \brief the light's lag in the restart file, behind all MeshBlocks' records: a header, then
//! the lag of I^n and of I^{n-1} (none of a settled light) by global point, way and lane,
//! every rank its own lines' run: any number of ranks and any MeshBlocks read it back.
//! (That of I^{n-1}: the step's one build is a BDF2 step from both, HrTdBdfVec)

namespace {
constexpr int kTrkHd = 512;                    // the header's bytes
constexpr int64_t kTrkIo = int64_t{1} << 26;   // values at a time through the host

// (l: 1 the lag of I^n is there, 2 that of I^{n-1})
void TrkLagHead(const TrkData &D, const int *set, const int64_t l, int64_t *h) {
  const int64_t v[] = {0x4b52545941524d56, 9, l, D.pt.m, D.pt.na, D.i0, D.n1, D.nct, D.n3,
                       static_cast<int64_t>(D.nsg), set[0], set[1], set[2], set[3], set[4],
                       D.nru, D.ng, D.nh};
  std::fill(h, h + kTrkHd/8, 0);
  std::copy(std::begin(v), std::end(v), h);
}
}  // namespace

void RadiationVet::TrkLagWrite(IOWrapper &f, const IOWrapperSizeT at, const bool one) {
  if (!vgd_trk || trk == nullptr || trk_old == 0 || !vgd_tds.is_allocated()) {return;}
  TrkData &D = *trk;
  DvceArray1D<float> e[2] = {TrkLag(vgd_tds, false), DvceArray1D<float>()};
  if (vgd_tdook) {e[1] = TrkLag(vgd_tdo, false);}
  int has = (e[0].size() > 0 ? 1 : 0) + (e[1].size() > 0 ? 2 : 0);
  int64_t n = 4*static_cast<int64_t>(D.pt.n)*D.nh, nm = n;
#if MPI_PARALLEL_ENABLED   // (a rank without lines; packed files: as many flushes everywhere)
  MPI_Allreduce(MPI_IN_PLACE, &has, 1, MPI_INT, MPI_BOR, MPI_COMM_WORLD);
  if (!one) {MPI_Allreduce(MPI_IN_PLACE, &nm, 1, MPI_INT64_T, MPI_MAX, MPI_COMM_WORLD);}
#endif
  int64_t h[kTrkHd/8];
  TrkLagHead(D, trk_set, has, h);
  auto put = [&](const void *p, const IOWrapperSizeT m, const IOWrapperSizeT o) {
    if (f.Write_any_type_at(p, m, o, "byte", one) != m) {
      TrkFatal("the light's lag was not written to the restart file");
    }
    f.PackFlush();   // (p is used again)
  };
  if (D.me == 0 || one) {put(h, kTrkHd, at);} else {f.PackFlush();}
  const IOWrapperSizeT z = sizeof(float);
  const int64_t nt = one ? n : 4*D.pt.na*D.nh, s0 = one ? 0 : 4*D.pt.a0*D.nh;
  const int64_t w = 4*D.nh, io = kTrkIo/w*w;   // (whole rows)
  auto pq = D.pt.q;
  DvceArray1D<float> d("trk_iod", has ? std::min(n, io) : 0);
  HostArray1D<float> b("trk_io", has ? std::min(n, io) : 0);
  int64_t o = at + kTrkHd;
  for (int q = 0; q < 2; ++q) {
    if (!(has & (q + 1))) {continue;}
    for (int64_t c = 0; c < nm; c += io) {
      const int64_t m = std::min(io, n - c);
      if (m <= 0) {f.PackFlush(); continue;}
      const auto u = e[q];
      const int nr = u.size()/w;
      Kokkos::parallel_for("trk_io", Kokkos::RangePolicy<DevExeSpace,
                           Kokkos::IndexType<int64_t>>(0, m),
      KOKKOS_LAMBDA(const int64_t t) {   // (by line; not held: 0)
        const int p = pq((c + t)/w).p;
        d(t) = (p < nr) ? u(p*w + t % w) : 0.0f;
      });
      Kokkos::deep_copy(b, d);
      if (f.Packed()) {
        f.PackAdd(b.data(), z, D.nh, 1, m/D.nh, o + (s0 + c)*z);
        f.PackFlush();
      } else {
        put(b.data(), m*z, o + (s0 + c)*z);
      }
    }
    o += nt*z;
  }
}

void RadiationVet::TrkLagRead() {
  if (trk_rstf.empty()) {return;}
  TrkData &D = *trk;
  int64_t h[kTrkHd/8], g[kTrkHd/8] = {0};
  IOWrapper f;
  f.Open(trk_rstf.c_str(), IOWrapper::FileMode::read, trk_rst1);
  bool ok = f.Read_bytes_at(g, 1, kTrkHd, trk_rsta, trk_rst1) == kTrkHd && g[1] == 9 &&
            g[3] >= 0 && g[3] <= 4*30;
  if (ok) {   // (the file's choice of points)
    if (g[3] != D.pt.m) {TrkHold(D, g[3]);}
    TrkLagHead(D, trk_set, g[2], h);
    if (trk_rst1) {h[4] = g[4];}
    ok = std::equal(h, h + kTrkHd/8, g);
  }
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, &ok, 1, MPI_CXX_BOOL, MPI_LAND, MPI_COMM_WORLD);
#endif
  if (!ok && D.me == 0) {
    std::printf("<rad_vet> NOTE ray_trk: the restart file has no lag of the light on these "
                "lines: it starts settled\n");
  }
  const int64_t n = 4*static_cast<int64_t>(D.pt.n)*D.nh;
  const int64_t nt = trk_rst1 ? n : 4*D.pt.na*D.nh, s0 = trk_rst1 ? 0 : 4*D.pt.a0*D.nh;
  const IOWrapperSizeT z = sizeof(float);
  const int64_t w = 4*D.nh, io = kTrkIo/w*w;
  auto pq = D.pt.q;
  HostArray1D<float> b("trk_io", (ok && g[2]) ? std::min(n, io) : 0);
  DvceArray1D<float> d("trk_iod", b.size());
  int64_t o = trk_rsta + kTrkHd;
  for (int q = 0; q < 2 && ok; ++q) {
    if (!(g[2] & (q + 1))) {continue;}
    const RayArr5D &x = q ? vgd_tdo : vgd_tds;
    if (n > 0 && x.is_allocated()) {
      DvceArray1D<float> e("trk_lag", n);
      for (int64_t c = 0; c < n; c += io) {
        const int64_t m = std::min(io, n - c);
        if (f.Read_bytes_at(b.data(), 1, m*z, o + (s0 + c)*z, trk_rst1) != m*z) {
          TrkFatal("the light's lag in the restart file is not complete");
        }
        Kokkos::deep_copy(d, b);
        Kokkos::parallel_for("trk_io", Kokkos::RangePolicy<DevExeSpace,
                             Kokkos::IndexType<int64_t>>(0, m),
        KOKKOS_LAMBDA(const int64_t t) {e(pq((c + t)/w).p*w + t % w) = d(t);});
      }
      trk_lags.push_back({x, e, 0, D.pt.m});   // (all rows: its cut is not in the file)
    }
    o += nt*z;
  }
  f.Close(trk_rst1);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkDelay
//! \brief static lines drop (1/c) dI/dt: the next term is the change of the light while it
//! crosses its path, |dJ/dt|/(c J) min(1/chi, r), from the ray sets of t^n and t^{n+1}, of
//! the shells' means (a cell's own flicker cancels along a ray; cell by cell this is 50 times
//! the true error on m35). The worst shell goes to the log, with a warning where it passes the lines' own
//! error (their worst volume error, TrkSetup)

void RadiationVet::TrkDelay() {
  if (!vgd_trk || trk_old != 0 || trk == nullptr || !cln_have_n || !(cln_tn < cln_tm)) {
    return;
  }
  const TrkData &D = *trk;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, js = id.js, ks = id.ks, nx1 = id.nx1, nx2 = id.nx2, nx3 = id.nx3;
  const int ic = D.ic, n1 = D.n1, nji = nx3*nx2;
  const Real q = 1.0/(c_light*(cln_tm - cln_tn));
  std::vector<double> rm(n1);
  for (int i = 0; i < n1; ++i) {rm[i] = 0.5*(D.rf[i] + D.rf[i+1]);}
  DvceArray1D<Real> r("trk_dr", n1), s("trk_ds", 4*n1);
  auto rh = Kokkos::create_mirror_view(r);
  const bool box = (D.ce.g == TRK_CART);   // (its height for the radius)
  for (int i = 0; i < n1; ++i) {rh(i) = box ? D.rf[n1] - D.rf[0] : rm[i];}
  Kokkos::deep_copy(r, rh);
  auto org = D.org;
  auto a = cln_mn, b = cln_mc;
  auto op = opac;
  Kokkos::parallel_for("trk_delay", Kokkos::TeamPolicy<DevExeSpace>(
                       pmy_pack->nmb_thispack*nx1, Kokkos::AUTO),
  KOKKOS_LAMBDA(const Kokkos::TeamPolicy<DevExeSpace>::member_type &t) {
    const int m = t.league_rank()/nx1, i = t.league_rank() % nx1, g = org(m,0) + i;
    if (g < ic || g >= n1) {return;}
    for (int l = 0; l < 4; ++l) {
      Real v = 0.0;
      Kokkos::parallel_reduce(Kokkos::TeamThreadRange(t, nji),
      [&](const int c, Real &v_) {
        const int k = c/nx2, j = c % nx2;
        const Real ja = a(m,CLN_J,k,j,i), jb = b(m,CLN_J,k,j,i);
        if (!(ja > 0.0 && jb > 0.0)) {return;}
        const Real x = op(m,VET_OP_T,k+ks,j+js,i+is);
        v_ += (l == 0) ? jb - ja : (l == 1) ? jb : (l == 2) ? 1.0 :
              (x*r(g) > 1.0) ? 1.0/x : r(g);
      }, v);
      Kokkos::atomic_add(&s(4*g+l), v);
    }
  });
  auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), s);
#if MPI_PARALLEL_ENABLED
  if (D.nr > 1) {
    MPI_Allreduce(MPI_IN_PLACE, h.data(), 4*n1, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  double w = 0.0;
  int at = ic;
  for (int i = ic; i < n1; ++i) {
    const double e = (h(4*i+2) > 0.0) ?
                     q*std::abs(h(4*i))/h(4*i+1)*h(4*i+3)/h(4*i+2) : 0.0;
    if (e > w) {w = e; at = i;}
  }
  const bool up = w > D.ev;
  if (D.me == 0 && (cln_verbose > 0 || (up && !trk_dl))) {
    std::printf("<rad_vet> ray_trk static, cycle %d: light changes by %.2e over its path "
                "(shell %d, r %.4e; the lines' own error %.2e)%s\n",
                pmy_pack->pmesh->ncycle, w, at + D.i0, rm[at], D.ev,
                !up ? "" : " WARNING: the delay of light matters more than the lines: "
                "ray_trk_old = 3 keeps it");
  }
  trk_dl = up;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkTdPoison
//! \brief dbg_poison: a discarded attempt's light, which no redo may read

void RadiationVet::TrkTdPoison() {
  for (const RayArr5D &a : {vgd_tdp, trk_cur}) {
    if (!a.is_allocated() || SameLight(a, vgd_tds) || SameLight(a, vgd_tdo)) {continue;}
    Kokkos::deep_copy(a, RayReal(cln_poison));
    for (auto &p : trk_lags) {
      if (SameLight(p.first, a)) {Kokkos::deep_copy(p.second, static_cast<float>(cln_poison));}
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkTdCopy, TrkTdSpare, TrkTdVec
//! \brief the held states of the cells, of I^n (vgd_tds), one more, x, and the one a build
//! writes (chi and S: TrkMake).
//! TrkTdVec: x (vgd_tdp) beside I^n for the second-order build, whose old light V = b0 x +
//! b1 I^n gives the rates (TrkLoad): x = I^{n-1} (BDF2) or the stage 1 light
//! (SDIRK2).  TrkTdSpare: where a build writes, never over I^n, x or I^{n-1}: a step tried
//! again takes the same light.  TrkTdCopy: the last build's light is I^{n+1}

void RadiationVet::TrkTdCopy() {
  if (trk_old == 0) {return;}   // (static lines: vgd_tds is one empty handle)
  std::swap(vgd_tds, trk_cur);
  if (SameLight(vgd_tds, trk_cur)) {trk_cur = RayArr5D();}
}

void RadiationVet::TrkTdSpare() {
  // (x: ClosureIterate and HrTdAccept swap it into vgd_tds for the build)
  if (!trk_s2) {vgd_tdp = vgd_tdo = RayArr5D();}
  trk_cur = RayArr5D();
  for (const RayArr5D &a : trk_free) {
    if (!SameLight(a, vgd_tds) && !SameLight(a, vgd_tdp) && !SameLight(a, vgd_tdo)) {
      trk_cur = a;
    }
  }
  if (trk_cur.is_allocated()) {return;}
  trk_cur = TrkMake("trk_cur");
  // (the ones in use and this)
  std::vector<RayArr5D> f = {trk_cur};
  for (const RayArr5D &a : {vgd_tds, vgd_tdp, vgd_tdo}) {
    bool in = !a.is_allocated();
    for (const RayArr5D &b : f) {in = in || SameLight(a, b);}
    if (!in) {f.push_back(a);}
  }
  trk_free = f;
}

void RadiationVet::TrkTdVec(const bool bdf, const Real b0, const Real b1) {
  if (trk_old == 0) {vgd_tdp = vgd_tds; return;}   // (nothing to combine)
  if (bdf) {
    trk_cur = RayArr5D();
    vgd_tdp = vgd_tdo;
  } else {
    vgd_tdp = trk_cur;
    trk_cur = RayArr5D();
  }
  trk_b[0] = b0;
  trk_b[1] = b1;
}

}  // namespace radvet
