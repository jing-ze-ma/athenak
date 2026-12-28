#ifndef UTILS_REPRO_SUM_HPP_
#define UTILS_REPRO_SUM_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file repro_sum.hpp
//! \brief an ORDER-INDEPENDENT sum of doubles.
//!
//! A plain floating-point sum depends on the order of its terms, so every global or
//! shell sum taken in (MeshBlock, k, j, i) order changes in the last bits with the
//! MeshBlock layout and the rank count.  ReproSum is an exact binned accumulator
//! (ReproBLAS idea, truncation variant): the terms are split on a GLOBAL exponent grid
//! (multiples of RS_W bits) into RS_K integer folds; fold f of the accumulator with top
//! grid exponent g counts units of 2^(g - f RS_W).  A term x (|x| < 2^(g + RS_W)) is
//! deposited by truncation: y = x 2^-g, q0 = trunc(y), y = (y - q0) 2^RS_W, q1 = ...;
//! every step is exact (power-of-two scaling, the fraction of a double is exact), the
//! split of x depends only on (x, g), and a larger g only adds zero folds on top and
//! drops the lowest (whose parts the larger g truncates away anyway).  The int64 fold
//! sums are therefore the same for ANY order of the terms and any way of merging
//! partial accumulators: the converted value depends only on the multiset of terms.
//! Bits below 2^(g - RS_K RS_W) of each term are dropped (~2^-95 of the largest term);
//! the int64 folds take 2^31 deposits of 2^32 units.  Non-finite terms go to a plain
//! side sum (inf/nan propagate).  Usable on host and device (Kokkos reducer below).

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <map>
#include <string>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "utils/scratch_view.hpp"
#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

namespace repro {
//! <mesh>/layout_invariant_mode: true = "tile" (DEFAULT; tile_n 0: the MeshBlock is the
//! tile, the former "block"): every sum is taken
//! per MeshBlock in a FIXED order set by the code (independent of how many MeshBlocks a
//! rank holds and of the launch configuration), and only the per-MeshBlock partials go
//! into the exact accumulator below (a restart changes the rank assignment of the
//! MeshBlocks, never the MeshBlocks themselves).  false = "exact": every cell term
//! deposited exactly.  Set once by the Mesh constructor.
inline bool block_mode = true;
//! layout_invariant_mode = tile (<mesh>/layout_tile N): block mode with the partials
//! of fixed N x N (x2, x3) tiles of the mesh in place of MeshBlocks (VetLayReduce,
//! HistSums, ShellSums): the same for every layout of whole-tile MeshBlocks, and a tile
//! of the MeshBlock's size is the MeshBlock (block mode, bitwise); tile_nx2: the
//! MeshBlock's nx2 (the Mesh constructor)
inline int tile_n = 0, tile_nx2 = 0;
//! <mesh>/layout_tile_x1 L: the tiles cut into x1 segments of L cells (VetLayReduce,
//! the mg's x1 lines), so several MeshBlocks along x1 give the answer of one; 0: the
//! MeshBlock's x1 extent
inline int tile_n1 = 0;
//! <mesh>/layout_invariant: the history sums (HistSums) deposit their per-MeshBlock
//! partials exactly and merge them over the ranks, so the history does not change with
//! the rank count either (rank 0 holds the global value, the others 0: the history
//! output's rank sum then adds zeros).  Set once by the Mesh constructor.
inline bool hist_exact = false;

constexpr int RS_K = 3;      // folds
constexpr int RS_W = 32;     // bits per fold
// the lowest top grid exponent: every fold scale 2^(g - f RS_W) and every remainder
// stays a NORMAL double (2^(-960 - 64) > 2^-1022 + 53 bits margin for the remainders)
constexpr int RS_GMIN = -960;

struct ReproSum {
  int g;                      // top grid exponent (a multiple of RS_W)
  std::int64_t f[RS_K];       // fold f counts units of 2^(g - f RS_W)
  Real sp;                    // the non-finite terms (plain)

  KOKKOS_INLINE_FUNCTION void Init() {
    g = RS_GMIN;
    for (int q = 0; q < RS_K; ++q) {f[q] = 0;}
    sp = 0.0;
  }
  // shift the folds to a higher top grid exponent gn (> g)
  KOKKOS_INLINE_FUNCTION void Raise(const int gn) {
    const int s = (gn - g)/RS_W;
    for (int q = RS_K - 1; q >= 0; --q) {f[q] = (q >= s) ? f[q - s] : 0;}
    g = gn;
  }
  KOKKOS_INLINE_FUNCTION void Add(const Real x) {
    if (x == 0.0) {return;}
    if (!(fabs(x) <= 1.0e308)) {sp += x; return;}   // inf / nan
    int ex;
    (void) frexp(x, &ex);      // |x| < 2^ex
    // the smallest grid g >= ex - RS_W (ceil division towards +inf)
    int gn = ex - RS_W;
    gn = (gn >= 0) ? ((gn + RS_W - 1)/RS_W)*RS_W : -((-gn)/RS_W)*RS_W;
    if (gn < RS_GMIN) {gn = RS_GMIN;}
    if (gn > g) {Raise(gn);}
    Real y = ldexp(x, -g);    // exact, |y| < 2^RS_W
    for (int q = 0; q < RS_K; ++q) {
      const std::int64_t n = static_cast<std::int64_t>(y);   // truncation
      f[q] += n;
      y = (y - static_cast<Real>(n))*4294967296.0;   // exact: fraction x 2^32
    }
  }
  KOKKOS_INLINE_FUNCTION void Join(const ReproSum &o) {
    ReproSum b = o;
    if (b.g > g) {Raise(b.g);}
    if (g > b.g) {b.Raise(g);}
    for (int q = 0; q < RS_K; ++q) {f[q] += b.f[q];}
    sp += b.sp;
  }
  // the value: carries normalised from the lowest fold up (exact integer arithmetic,
  // a function of the exact sum only), then a fixed sequence of double operations
  KOKKOS_INLINE_FUNCTION Real Value() const {
    std::int64_t c[RS_K];
    for (int q = 0; q < RS_K; ++q) {c[q] = f[q];}
    for (int q = RS_K - 1; q > 0; --q) {
      const std::int64_t hi = c[q] >> RS_W;   // floor division by 2^32
      c[q] -= hi*(static_cast<std::int64_t>(1) << RS_W);
      c[q-1] += hi;
    }
    Real v = 0.0;
    for (int q = RS_K - 1; q >= 0; --q) {
      v += ldexp(static_cast<Real>(c[q]), g - q*RS_W);
    }
    return v + sp;
  }
};

//! N sums and one max (the shape of the VET Krylov reductions)
template <int N>
struct ReproVal {
  ReproSum s[N];
  Real mx;
};

//! Kokkos reducer of ReproVal<N> (same shape as Kokkos::Sum); 0 is the identity of mx
//! (the reduced maxima are of non-negative quantities)
template <int N, class Space>
struct ReproRed {
 public:
  using reducer = ReproRed<N, Space>;
  using value_type = ReproVal<N>;
  using result_view_type = Kokkos::View<value_type, Space>;

 private:
  result_view_type value;
  bool refs;

 public:
  KOKKOS_INLINE_FUNCTION
  explicit ReproRed(value_type &v) : value(&v), refs(true) {}
  KOKKOS_INLINE_FUNCTION
  void join(value_type &d, const value_type &s) const {
    for (int q = 0; q < N; ++q) {d.s[q].Join(s.s[q]);}
    d.mx = (s.mx > d.mx) ? s.mx : d.mx;
  }
  KOKKOS_INLINE_FUNCTION
  void init(value_type &v) const {
    for (int q = 0; q < N; ++q) {v.s[q].Init();}
    v.mx = 0.0;
  }
  KOKKOS_INLINE_FUNCTION
  value_type &reference() const {return *value.data();}
  KOKKOS_INLINE_FUNCTION
  result_view_type view() const {return value;}
  KOKKOS_INLINE_FUNCTION
  bool references_scalar() const {return refs;}
};

#if MPI_PARALLEL_ENABLED
//! MPI reduction of exact accumulators: a record is n ReproSums plus (mx) one max of a
//! non-negative Real as its bit pattern, n from the record's size.  Join is exact
//! (integer folds), so any reduction tree gives the same bits on every rank
template <bool MX>
inline void ReproMpiJoin(void *in, void *io, int *len, MPI_Datatype *dt) {
  constexpr int nw = static_cast<int>(sizeof(ReproSum)/sizeof(std::int64_t));
  int sz;
  MPI_Type_size(*dt, &sz);
  const int nt = sz/static_cast<int>(sizeof(std::int64_t)), n = (nt - (MX ? 1 : 0))/nw;
  auto *a = static_cast<const std::int64_t *>(in);
  auto *b = static_cast<std::int64_t *>(io);
  for (int r = 0; r < *len; ++r, a += nt, b += nt) {
    for (int q = 0; q < n; ++q) {
      ReproSum x, y;
      std::memcpy(&x, a + q*nw, sizeof(ReproSum));
      std::memcpy(&y, b + q*nw, sizeof(ReproSum));
      y.Join(x);
      std::memcpy(b + q*nw, &y, sizeof(ReproSum));
    }
    if (!MX) {continue;}
    Real u, v;
    std::memcpy(&u, a + n*nw, sizeof(Real));
    std::memcpy(&v, b + n*nw, sizeof(Real));
    if (u > v) {std::memcpy(b + n*nw, &u, sizeof(Real));}
  }
}

//! one MPI_Allreduce of n accumulators (+ mx): a contiguous record type per size, kept
inline void ReproAllreduce(void *buf, const int n, const bool mx) {
  static_assert(sizeof(ReproSum) % sizeof(std::int64_t) == 0, "ReproSum padding");
  static MPI_Op op[2] = {MPI_OP_NULL, MPI_OP_NULL};
  static std::map<int, MPI_Datatype> ty;
  if (op[mx] == MPI_OP_NULL) {
    MPI_Op_create(mx ? &ReproMpiJoin<true> : &ReproMpiJoin<false>, 1, &op[mx]);
  }
  // (no max: n records of one accumulator, so that MPI may split a long merge)
  const int nw = static_cast<int>(sizeof(ReproSum)/sizeof(std::int64_t));
  const int nt = mx ? n*nw + 1 : nw;
  auto it = ty.find(nt);
  if (it == ty.end()) {
    MPI_Datatype t;
    MPI_Type_contiguous(nt, MPI_INT64_T, &t);
    MPI_Type_commit(&t);
    it = ty.emplace(nt, t).first;
  }
  MPI_Allreduce(MPI_IN_PLACE, buf, mx ? 1 : n, it->second, op[mx], MPI_COMM_WORLD);
}
#endif

//! merge n accumulators over all MPI ranks in place (one Allreduce of exact Joins: the
//! rank order and the tree do not matter), and with mx the global max of *mx >= 0 in
//! the same call (its bit pattern rides in the record); nothing to do on one rank
inline void AllMerge(ReproSum *v, const int n, Real *mx = nullptr) {
#if MPI_PARALLEL_ENABLED
  int nr = 1;
  MPI_Comm_size(MPI_COMM_WORLD, &nr);
  if (nr <= 1 || (n <= 0 && !mx)) {return;}
  if (!mx) {
    ReproAllreduce(v, n, false);
    return;
  }
  const int nw = static_cast<int>(sizeof(ReproSum)/sizeof(std::int64_t));
  std::vector<std::int64_t> b(n*nw + 1);
  std::memcpy(b.data(), v, static_cast<std::size_t>(n)*sizeof(ReproSum));
  std::memcpy(b.data() + n*nw, mx, sizeof(Real));
  ReproAllreduce(b.data(), n, true);
  std::memcpy(v, b.data(), static_cast<std::size_t>(n)*sizeof(ReproSum));
  std::memcpy(mx, b.data() + n*nw, sizeof(Real));
#else
  (void) v; (void) n; (void) mx;
#endif
}

//! EXACT counters of a kernel over many faces or cells: SlotScratch(name, nc), nc
//! counters of SLOT_NS slots each (one counter's atomics serialise the threads of a
//! GPU).  SlotAdd splits a term exactly into three 32-bit integer parts on a FIXED grid
//! of exponents (fold q counts units of 2^(32 q + SLOT_E0); the SLOT_NF folds hold every
//! finite double) and adds them by int64 atomics (a non-finite term counts in fold
//! SLOT_NF: the sum is then NaN).  Integer sums do not depend on the order of the terms,
//! so SlotSum's value (the ranks' folds merged exactly; rank 0 adds it to dst(n), the
//! others 0, so a rank sum of dst is exact) is the same for every run, thread order and
//! rank count.  < 2^31 terms per call.
constexpr int SLOT_NS = 256, SLOT_NF = 69, SLOT_E0 = -1184;
using SlotView = DvceArray1D<std::int64_t>;

inline SlotView SlotScratch(const char *name, const int nc) {
  auto v = ScratchView<SlotView>(name, nc*SLOT_NS*(SLOT_NF + 1));
  Kokkos::deep_copy(DevExeSpace(), v, 0);
  return v;
}

KOKKOS_INLINE_FUNCTION
void SlotAdd(const SlotView &v, const int n, const int m, const int k, const int j,
             const int i, const Real a) {
  if (a == 0.0) return;
  std::int64_t *s = &v((n*SLOT_NS + ((i + 61*j + 1021*k + 131*m) & (SLOT_NS - 1)))*
                       (SLOT_NF + 1));
  if (!Kokkos::isfinite(a)) {Kokkos::atomic_add(&s[SLOT_NF], std::int64_t(1)); return;}
  int ex;
  (void) frexp(a, &ex);   // |a| < 2^ex
  const int q0 = (ex - 32 - SLOT_E0 + 31)/32;   // the top fold
  Real y = ldexp(a, -(32*q0 + SLOT_E0));   // exact, |y| < 2^32
  for (int q = q0; q > q0 - 3; --q) {   // (96 bits: all of a's)
    const std::int64_t t = static_cast<std::int64_t>(y);   // truncation
    if (t != 0) Kokkos::atomic_add(&s[q], t);
    y = (y - static_cast<Real>(t))*4294967296.0;
  }
}

template <typename T>
void SlotSum(const SlotView &v, const T &dst, const int nc) {
  constexpr int nf = SLOT_NF + 1;
  auto w = v;
  auto f = ScratchView<SlotView>("repro_slf", nc*nf);
  Kokkos::parallel_for("repro_slot", Kokkos::RangePolicy<>(DevExeSpace(), 0, nc*nf),
  KOKKOS_LAMBDA(const int idx) {
    const int n = idx/nf, q = idx - n*nf;
    std::int64_t s = 0;
    for (int p = 0; p < SLOT_NS; ++p) s += w((n*SLOT_NS + p)*nf + q);
    f(idx) = s;
  });
  auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), f);
  std::vector<std::int64_t> c(h.data(), h.data() + nc*nf);
  const auto carry = [&]() {   // (each fold but the top in [0, 2^32))
    for (int n = 0; n < nc; ++n) {
      for (int q = 0; q < SLOT_NF - 1; ++q) {
        const std::int64_t hi = c[n*nf + q] >> 32;
        c[n*nf + q] -= hi*(static_cast<std::int64_t>(1) << 32);
        c[n*nf + q + 1] += hi;
      }
    }
  };
  carry();
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, c.data(), nc*nf, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
#endif
  carry();
  if (global_variable::my_rank != 0) return;
  auto hd = Kokkos::create_mirror_view_and_copy(HostMemSpace(), dst);
  for (int n = 0; n < nc; ++n) {
    Real s = 0.0;   // (a fixed sequence of double operations on the exact folds)
    for (int q = SLOT_NF - 1; q >= 0; --q) s += ldexp(static_cast<Real>(c[n*nf + q]),
                                                       32*q + SLOT_E0);
    hd(n) += (c[n*nf + SLOT_NF] > 0) ? std::numeric_limits<Real>::quiet_NaN() : s;
  }
  Kokkos::deep_copy(dst, hd);
}

//! convenience: n plain values -> n order-independent sums over all ranks, where each
//! rank deposits its terms with Add; Values() writes the results
struct ReproVec {
  std::vector<ReproSum> a;
  explicit ReproVec(const int n) : a(n) {
    for (auto &x : a) {x.Init();}
  }
  void Add(const int q, const Real x) {a[q].Add(x);}
  void Merge() {AllMerge(a.data(), static_cast<int>(a.size()));}
  Real Value(const int q) const {return a[q].Value();}
};

//! per-shell order-independent sums over all ranks: out[q*c1 + i] = sum over the
//! cells (m, k, j) of this rank and every other of f(q, m, k, j, i), i in [ilo, ihi]
//! (0 elsewhere).  One device thread per (q, i), serial over (m, k, j) (any order would
//! do: the accumulator is exact), then the exact rank merge on the host.
//! f is a device functor Real f(int q, int m, int k, int j, int i).
//! block_mode: one thread per (q, m, i) sums its MeshBlock's (k, j) cells in
//! increasing (k, j) order (a plain double sum: a function of the MeshBlock alone); one
//! thread per (q, i) then deposits the nmb per-MeshBlock partials exactly, and the exact
//! rank merge follows.  The result depends only on the set of MeshBlock partials.
//! rows: each x2 row of a unit first by a thread of its own, then the unit's rows in
//! increasing k (one thread for a unit's N^2 cells waits ~10 ms for memory on a GPU at
//! N = 128): as fixed an order, other last bits than without it
//! row, nr: the x1 row of each MeshBlock, of nr rows (x1rows::Of): each row its own sums,
//! out[(q nr + row)*c1 + i], a cell's f formed once and not once for every row
template <class F>
void ShellSums(const char *name, const int nq, const int c1, const int nmb,
               const int ks, const int ke, const int js, const int je, const int ilo,
               const int ihi, const F &f, std::vector<Real> &out,
               const bool rows = false, const DvceArray1D<int> &row = {},
               const int nr = 1) {
  const int nqr = nq*nr;
  // (persistent scratch, ScratchView: every element is written below before it is read)
  auto rs = ScratchView<Kokkos::View<ReproSum**, DevMemSpace>>(std::string(name),
                                                               nqr, c1);
  if (block_mode) {
    // (tile mode: the units are the tiles, (k, j) in increasing order in the tile)
    const int nk = ke - ks + 1, nj = je - js + 1;
    const int t2 = (tile_n > 0 && nj > 1) ? tile_n : nj;
    const int t3 = (tile_n > 0 && nk > 1) ? tile_n : nk, nt2 = nj/t2,
        nu = nmb*nt2*(nk/t3);
    auto bp = ScratchView<Kokkos::View<Real***, DevMemSpace>>(std::string(name) + "_blk",
                                                              nq, nu, c1);
    const int nqm = nq*nu;
    if (rows) {
      auto rp = ScratchView<Kokkos::View<Real***, DevMemSpace>>(std::string(name) +
                                                                "_row", nqm, t3, c1);
      Kokkos::parallel_for(std::string(name) + "_row",
                           Kokkos::RangePolicy<DevExeSpace>(DevExeSpace(), 0, nqm*t3*c1),
      KOKKOS_LAMBDA(const int idx) {
        const int i = idx % c1, kr = (idx/c1) % t3, qm = idx/(c1*t3);
        const int q = qm/nu, mu = qm - q*nu, m = mu/(nu/nmb), u = mu - m*(nu/nmb);
        const int k = ks + (u/nt2)*t3 + kr, j0 = js + (u%nt2)*t2;
        Real a = 0.0;
        if (i >= ilo && i <= ihi) {
          for (int j = j0; j < j0 + t2; ++j) {a += f(q, m, k, j, i);}
        }
        rp(qm, kr, i) = a;
      });
      Kokkos::parallel_for(std::string(name) + "_blk",
                           Kokkos::RangePolicy<DevExeSpace>(DevExeSpace(), 0, nqm*c1),
      KOKKOS_LAMBDA(const int idx) {
        const int i = idx % c1, qm = idx/c1;
        Real a = 0.0;
        for (int kr = 0; kr < t3; ++kr) {a += rp(qm, kr, i);}
        bp(qm/nu, qm % nu, i) = a;
      });
    } else {
      // (the cells' values first, all at once, each unit's side by side in the order of
      // the sum; then one thread a unit adds them, 16 loads in flight.  Shells in pieces
      // of at most 2^23 values)
      const int nc = t2*t3, i0 = std::max(ilo, 0), i1 = std::min(ihi, c1 - 1);
      const int np = std::min(std::max(i1 - i0 + 1, 1), std::max(1, (1 << 23)/(nqm*nc)));
      if (i0 > 0 || i1 < c1 - 1) Kokkos::deep_copy(DevExeSpace(), bp, 0.0);
      auto cv = ScratchView<Kokkos::View<Real*, DevMemSpace>>(std::string(name) + "_cell",
                                                             nqm*np*nc);
      for (int ip = i0; ip <= i1; ip += np) {
        const int n = std::min(np, i1 - ip + 1);
        Kokkos::parallel_for(std::string(name) + "_cell",
                             Kokkos::RangePolicy<DevExeSpace>(DevExeSpace(), 0, nqm*n*nc),
        KOKKOS_LAMBDA(const int idx) {
          const int i = idx % n, c = (idx/n) % nc, qm = idx/(n*nc);
          const int q = qm/nu, mu = qm - q*nu, m = mu/(nu/nmb), u = mu - m*(nu/nmb);
          const int k = ks + (u/nt2)*t3 + c/t2, j = js + (u%nt2)*t2 + c%t2;
          cv((qm*n + i)*nc + c) = f(q, m, k, j, ip + i);
        });
        Kokkos::parallel_for(std::string(name) + "_blk",
                             Kokkos::RangePolicy<DevExeSpace>(DevExeSpace(), 0, nqm*n),
        KOKKOS_LAMBDA(const int idx) {
          const int qm = idx/n, i = idx - qm*n;
          const Real *v = &cv(idx*nc);
          Real a = 0.0;
          int c = 0;
          for (; c + 16 <= nc; c += 16) {
            Real t[16];
            for (int l = 0; l < 16; ++l) {t[l] = v[c + l];}
            for (int l = 0; l < 16; ++l) {a += t[l];}
          }
          for (; c < nc; ++c) {a += v[c];}
          bp(qm/nu, qm % nu, ip + i) = a;
        });
      }
    }
    Kokkos::parallel_for(std::string(name) + "_dep",
                         Kokkos::RangePolicy<DevExeSpace>(DevExeSpace(), 0, nqr*c1),
    KOKKOS_LAMBDA(const int idx) {
      const int qr = idx/c1, i = idx % c1, q = qr/nr, ir = qr - q*nr;
      ReproSum acc;
      acc.Init();
      for (int m = 0; m < nu; ++m) {
        if (nr == 1 || row(m/(nu/nmb)) == ir) {acc.Add(bp(q, m, i));}
      }
      rs(qr, i) = acc;
    });
  } else {
  // one team per (q, i), its threads over the (m, k, j) cells: the exact accumulator
  // makes the team's combination order irrelevant (a serial loop per shell was
  // latency-bound on the GPU: +7 % per cycle on the BSG deck with the vet_gd twin /
  // half-range means)
  const int nk = ke - ks + 1, nj = je - js + 1;
  const int ncell = nmb*nk*nj;
  using TP = Kokkos::TeamPolicy<DevExeSpace>;
  Kokkos::parallel_for(std::string(name), TP(DevExeSpace(), nqr*c1, Kokkos::AUTO),
  KOKKOS_LAMBDA(const TP::member_type &tm) {
    const int qr = tm.league_rank()/c1, i = tm.league_rank() % c1;
    const int q = qr/nr, ir = qr - q*nr;
    ReproVal<1> acc;
    acc.s[0].Init();
    acc.mx = 0.0;
    if (i >= ilo && i <= ihi) {
      Kokkos::parallel_reduce(Kokkos::TeamThreadRange(tm, ncell),
      [&](const int n, ReproVal<1> &a) {
        const int m = n/(nk*nj), r = n - m*nk*nj;
        const int k = ks + r/nj, j = js + r % nj;
        if (nr == 1 || row(m) == ir) {a.s[0].Add(f(q, m, k, j, i));}
      }, ReproRed<1, Kokkos::HostSpace>(acc));
    }
    Kokkos::single(Kokkos::PerTeam(tm), [&]() {rs(qr, i) = acc.s[0];});
  });
  }
  auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), rs);
  std::vector<ReproSum> v(static_cast<std::size_t>(nqr)*c1);
  for (int q = 0; q < nqr; ++q) {
    for (int i = 0; i < c1; ++i) {v[static_cast<std::size_t>(q)*c1 + i] = h(q, i);}
  }
  AllMerge(v.data(), static_cast<int>(v.size()));
  out.resize(v.size());
  for (std::size_t n = 0; n < v.size(); ++n) {out[n] = v[n].Value();}
}

//! the history sums in a FIXED order: the drop-in for Kokkos::parallel_reduce(name,
//! RangePolicy(0, nmb nkji), fn, Kokkos::Sum<GlobalSum>(out)), fn(idx, acc) adding the
//! terms of cell idx = m nkji + (k nx2 + j) nx1 + i into acc.  One thread per (m, k, j)
//! row sums its nx1 cells in increasing i, one thread per (q, m) its MeshBlock's rows in
//! order, the host the MeshBlocks in order: the result is a function of this rank's
//! MeshBlocks alone (the reduce's join order changes with the thread count / backend);
//! with hist_exact: the global sum of the MeshBlock partials (rank 0; any rank count);
//! and not block_mode (layout_invariant_mode = exact): of every cell's terms, deposited
//! exactly, so the history is also the same for every MeshBlock layout.
template <class F>
void HistSums(const char *name, const int nmb, const int nkji, const int nx1, const F &fn,
              array_sum::GlobalSum &out) {
  constexpr int nq = NREDUCTION_VARIABLES;
  const int nr = nkji/nx1;
  if (hist_exact && !block_mode) {
    // one team per row: its lanes take the terms of nq cells at a time into team
    // scratch, then lane q deposits quantity q of those cells in increasing i; the rows'
    // accumulators are joined in row order on the device (one thread per q), and only
    // the nq totals come to the host: the same Add and Join sequence per quantity as
    // one thread per row with a host join (bitwise), ~nq times the parallelism
    const int nrow = nmb*nr;
    auto rx = ScratchView<Kokkos::View<ReproSum**, DevMemSpace>>(std::string(name) +
                                                                 "_rx", nrow, nq);
    auto vx = ScratchView<Kokkos::View<ReproSum*, DevMemSpace>>(std::string(name) +
                                                                "_vx", nq);
    using TP = Kokkos::TeamPolicy<DevExeSpace>;
    using SV = Kokkos::View<Real*, DevExeSpace::scratch_memory_space,
                            Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
    Kokkos::parallel_for(std::string(name) + "_rx",
                         TP(DevExeSpace(), nrow, Kokkos::AUTO)
                             .set_scratch_size(0, Kokkos::PerTeam(SV::shmem_size(nq*nq))),
    KOKKOS_LAMBDA(const TP::member_type &tm) {
      const int r = tm.league_rank();
      SV sc(tm.team_scratch(0), nq*nq);
      Kokkos::parallel_for(Kokkos::TeamThreadRange(tm, nq), [&](const int q) {
        rx(r, q).Init();
      });
      for (int i0 = 0; i0 < nx1; i0 += nq) {
        const int nc = (nx1 - i0 < nq) ? (nx1 - i0) : nq;
        tm.team_barrier();
        Kokkos::parallel_for(Kokkos::TeamThreadRange(tm, nc), [&](const int c) {
          array_sum::GlobalSum t;   // (zeroed: 0 + term = term)
          fn(r*nx1 + i0 + c, t);
          for (int q = 0; q < nq; ++q) {sc(c*nq + q) = t.the_array[q];}
        });
        tm.team_barrier();
        Kokkos::parallel_for(Kokkos::TeamThreadRange(tm, nq), [&](const int q) {
          for (int c = 0; c < nc; ++c) {rx(r, q).Add(sc(c*nq + q));}
        });
      }
    });
    Kokkos::parallel_for(std::string(name) + "_vx",
                         Kokkos::RangePolicy<DevExeSpace>(DevExeSpace(), 0, nq),
    KOKKOS_LAMBDA(const int q) {
      ReproSum a;
      a.Init();
      for (int r = 0; r < nrow; ++r) {a.Join(rx(r, q));}
      vx(q) = a;
    });
    auto hv = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), vx);
    ReproSum v[nq];  // NOLINT(runtime/arrays): nq is constexpr
    for (int q = 0; q < nq; ++q) {v[q] = hv(q);}
    AllMerge(v, nq);
    const bool r0 = (global_variable::my_rank == 0);
    for (int q = 0; q < nq; ++q) {out.the_array[q] = r0 ? v[q].Value() : 0.0;}
    return;
  }
  // (tile mode: the units are the tiles, their rows in increasing order; layout_tile_x1:
  // each row cut into x1 segments, one unit per tile and segment)
  const int n2 = (tile_n > 0) ? tile_nx2 : nr, n3 = nr/n2;
  const int t2 = (tile_n > 0 && n2 > 1) ? tile_n : n2;
  const int t3 = (tile_n > 0 && n3 > 1) ? tile_n : n3, nt2 = n2/t2, ntb = nt2*(n3/t3);
  // (rows shorter than tile_n1, the x1 face sums with nx1 = 1: one unit per tile; a
  // MeshBlock's nx1 is a multiple of tile_n1, mesh.cpp)
  const int ns1 = (tile_n1 > 0 && nx1 % tile_n1 == 0) ? nx1/tile_n1 : 1;
  const int l1 = nx1/ns1, nu = ntb*ns1;
  auto rp = ScratchView<DvceArray2D<Real>>(std::string(name) + "_row", nmb*nr*ns1, nq);
  auto bp = ScratchView<DvceArray2D<Real>>(std::string(name) + "_blk", nq, nmb*nu);
  Kokkos::parallel_for(std::string(name) + "_row",
                       Kokkos::RangePolicy<DevExeSpace>(DevExeSpace(), 0, nmb*nr*ns1),
  KOKKOS_LAMBDA(const int idx) {
    const int r = idx/ns1, i0 = (idx - r*ns1)*l1;
    array_sum::GlobalSum a;
    for (int i = i0; i < i0 + l1; ++i) {fn(r*nx1 + i, a);}
    for (int q = 0; q < nq; ++q) {rp(idx, q) = a.the_array[q];}
  });
  Kokkos::parallel_for(std::string(name) + "_blk",
                       Kokkos::RangePolicy<DevExeSpace>(DevExeSpace(), 0, nq*nmb*nu),
  KOKKOS_LAMBDA(const int idx) {
    const int q = idx/(nmb*nu), mu = idx - q*nmb*nu, m = mu/nu, w = mu - m*nu;
    const int u = w/ns1, sg = w - u*ns1;
    const int r0 = m*nr + (u/nt2)*t3*n2 + (u%nt2)*t2;
    Real a = 0.0;
    for (int k = 0; k < t3; ++k) {
      for (int j = 0; j < t2; ++j) {a += rp((r0 + k*n2 + j)*ns1 + sg, q);}
    }
    bp(q, mu) = a;
  });
  auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), bp);
  if (hist_exact) {
    ReproSum v[nq];  // NOLINT(runtime/arrays): nq is constexpr
    for (int q = 0; q < nq; ++q) {
      v[q].Init();
      for (int m = 0; m < nmb*nu; ++m) {v[q].Add(h(q, m));}
    }
    AllMerge(v, nq);
    const bool r0 = (global_variable::my_rank == 0);
    for (int q = 0; q < nq; ++q) {out.the_array[q] = r0 ? v[q].Value() : 0.0;}
    return;
  }
  for (int q = 0; q < nq; ++q) {
    out.the_array[q] = 0.0;
    for (int m = 0; m < nmb*nu; ++m) {out.the_array[q] += h(q, m);}
  }
}

}  // namespace repro

#endif  // UTILS_REPRO_SUM_HPP_
