#ifndef RAD_VET_GRID_RAD_VET_REDUCE_HPP_
#define RAD_VET_GRID_RAD_VET_REDUCE_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_reduce.hpp
//! \brief global sums over the active cells, layout-invariant on request.

#include <array>
#include <cstdint>
#include <type_traits>
#include <utility>

#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "rad_vet/rad_vet.hpp"
#include "utils/repro_sum.hpp"

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

namespace radvet {

//! up to three sums and two maxima (VetLayReduce; m2 stays rank-local)
struct VetBcgVal {
  Real s0, s1, s2, mx, m2;
};
constexpr int VET_LB_NV = 5;   // (the values per partial)

constexpr int VET_DR_NT = 256;    // slots per team (a power of 2)

// block mode: level-1 slots per MeshBlock (fills the GPU)
constexpr int VET_LB_NS = 32768;

// the most cells of a sum's unit: 8 a slot.  A larger MeshBlock or tile is cut along x1
// (VetLayPiece), so its sums run on as many threads a cell as a small one's
constexpr int VET_LB_NC = 8*VET_LB_NS;

//! the x1 length of the pieces of a unit of n1 x nlat cells: n1 over its smallest divisor
//! that leaves at most VET_LB_NC cells (at least 1 cell).  Of the unit's own shape only,
//! so the sums stay the same for every rank count and layout that keeps the unit
inline int VetLayPiece(const int n1, const int nlat) {
  int d = 1;
  while (d < n1 && (n1 % d != 0 || static_cast<int64_t>(n1/d)*nlat > VET_LB_NC)) ++d;
  return n1/d;
}

//----------------------------------------------------------------------------------------
//! \fn VetLayReduce
//! \brief <mesh>/layout_invariant: the VetBcgVal reduction of fn(m, k, j, i, v) over
//! the cells idx = ((m nx3 + k) nx2 + j) nx1 + i in [0, n) (MeshBlock m, active indices
//! from 0; nxb = nx1, nx2, nx3) and all ranks with exact order-independent sums
//! (repro::ReproSum).  The cells' (m, k, j, i) are carried from slot to slot, not
//! divided out of idx (the same cells in the same order).
//! Cell mode: every cell term deposited exactly (independent of layout and backend).
//! Block mode (default): each MeshBlock's (or tile's) partial in a fixed order
//! (VET_LB_NS strided slots, then a fixed pairwise tree), partials summed exactly on the
//! host and merged over ranks.  bpart / hpart: device / host scratch.

template <class F>
void VetLayReduce(const char *name, const int n, const int nkji, DvceArray1D<Real> &bpart,
                 Kokkos::View<Real*, Kokkos::HostSpace> &hpart, const F &fn,
                 VetBcgVal &out, const int *nxb) {
  if (repro::block_mode) {
    // level 1: slot s of VET_LB_NS sums q = s, s + VET_LB_NS, ...; level 2: one team per
    // unit sums slots t, t + VET_DR_NT, ..., then the pairwise tree.  Tile mode (nxb):
    // the units are N x N (x2, x3) tiles (a MeshBlock-sized tile is bitwise the block),
    // with layout_tile_x1 L each cut into x1 segments of L cells; a unit of more than
    // VET_LB_NC cells into x1 pieces (the sums only, not the preconditioner's tiles)
    const int lt2 = (repro::tile_n > 0 && nxb[1] > 1) ? repro::tile_n : nxb[1];
    const int lt3 = (repro::tile_n > 0 && nxb[2] > 1) ? repro::tile_n : nxb[2];
    const int un1 = (repro::tile_n1 > 0) ? repro::tile_n1 : nxb[0];
    const int pn1 = VetLayPiece(un1, lt2*lt3);
    const bool tl = (repro::tile_n > 0 || repro::tile_n1 > 0 || pn1 < un1);
    const int bx = nxb[0], bxj = nxb[1]*nxb[0], by = nxb[1];   // (block mode's cells)
    const int t2 = tl ? lt2 : 1, t3 = tl ? lt3 : 1;
    const int nx = tl ? nxb[0] : 1, n1 = tl ? pn1 : nx;
    const int n2 = tl ? nxb[1] : 1, nt2 = n2/t2, nt1 = nx/n1;
    const int ntb = tl ? nt1*nt2*(nxb[2]/t3) : 1;
    const int nmb = (n/nkji)*ntb;   // (the units)
    const int ntc = n1*t2*t3;   // (tile mode: the tile's cells)
    const int ns = (tl && ntc < VET_LB_NS) ? ntc : VET_LB_NS;
    const int off2 = VET_LB_NV*nmb*ns;
    if (bpart.extent_int(0) < off2 + VET_LB_NV*nmb) {
      bpart = DvceArray1D<Real>(
          Kokkos::view_alloc("vet_lay_part", Kokkos::WithoutInitializing),
          off2 + VET_LB_NV*nmb);
    }
    if (hpart.extent_int(0) < VET_LB_NV*nmb) {
      hpart = Kokkos::View<Real*, Kokkos::HostSpace>("vet_lay_part_h", VET_LB_NV*nmb);
    }
    auto part = bpart;
    Kokkos::parallel_for(name, Kokkos::RangePolicy<DevExeSpace>(DevExeSpace(), 0, nmb*ns),
    KOKKOS_LAMBDA(const int idx) {
      const int m = idx/ns, sl = idx - m*ns;
      VetBcgVal v;
      v.s0 = v.s1 = v.s2 = v.mx = v.m2 = 0.0;
      if (tl) {
        const int b = m/ntb, u = (m - b*ntb)/nt1, i0 = (m - b*ntb - u*nt1)*n1;
        const int k0 = (u/nt2)*t3, j0 = (u%nt2)*t2;
        // q = sl, sl + ns, ...: row r = q/n1 (cell i0 + q - r n1) at (k0 + r/t2,
        // j0 + r%t2); r, its (rk, rj) and the cell ii carried by ns = dr n1 + di
        int r = sl/n1, ii = sl - r*n1, rk = r/t2, rj = r - rk*t2;
        const int dr = ns/n1, di = ns - dr*n1, dk = dr/t2, dj = dr - dk*t2;
#pragma unroll 4
        for (int q = sl; q < ntc; q += ns) {
          fn(b, k0 + rk, j0 + rj, i0 + ii, v);
          ii += di;
          const int c = (ii >= n1) ? 1 : 0;
          ii -= c*n1;
          rj += dj + c;
          rk += dk;
          if (rj >= t2) {rj -= t2; ++rk;}
        }
      } else {
        // q = sl, sl + ns, ... of MeshBlock m: (k, j, i) carried as above
        int kk = sl/bxj, jj = (sl - kk*bxj)/bx, ii = sl - kk*bxj - jj*bx;
        const int dk = ns/bxj, dj = (ns - dk*bxj)/bx, di = ns - dk*bxj - dj*bx;
#pragma unroll 4
        for (int q = sl; q < nkji; q += ns) {
          fn(m, kk, jj, ii, v);
          ii += di;
          const int c = (ii >= bx) ? 1 : 0;
          ii -= c*bx;
          jj += dj + c;
          const int c2 = (jj >= by) ? 1 : 0;
          jj -= c2*by;
          kk += dk + c2;
        }
      }
      part(VET_LB_NV*idx) = v.s0;
      part(VET_LB_NV*idx + 1) = v.s1;
      part(VET_LB_NV*idx + 2) = v.s2;
      part(VET_LB_NV*idx + 3) = v.mx;
      part(VET_LB_NV*idx + 4) = v.m2;
    });
    using TP = Kokkos::TeamPolicy<DevExeSpace>;
    using Mem = Kokkos::View<Real*, ScratchMemSpace,
                             Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
    // level 2: one team per (unit, value) of VET_DR_NT threads: thread t sums value c of
    // slots t, t + VET_DR_NT, ... in the slot order, then the pairwise tree, each value's
    // own (the values never mix: bitwise the one-team-per-unit form, which ran 2 slots
    // per thread at the AUTO team size 128 with 5 values each: 32 serial load rounds)
    const size_t sb = Mem::shmem_size(VET_DR_NT);
    // (the host: the team size Kokkos picks; any size gives each t the same chain)
    constexpr bool host = std::is_same_v<DevExeSpace, Kokkos::DefaultHostExecutionSpace>;
    auto pol = host ? TP(DevExeSpace(), nmb*VET_LB_NV, Kokkos::AUTO)
                    : TP(DevExeSpace(), nmb*VET_LB_NV, VET_DR_NT);
    Kokkos::parallel_for("vet_lay_red2", pol.set_scratch_size(0, Kokkos::PerTeam(sb)),
    KOKKOS_LAMBDA(const TP::member_type &tm) {
      Mem sh(tm.team_scratch(0), VET_DR_NT);
      const int m = tm.league_rank()/VET_LB_NV, c = tm.league_rank() - m*VET_LB_NV;
      const bool mxv = (c >= 3);   // (values 3, 4: maxima)
      Kokkos::parallel_for(Kokkos::TeamThreadRange(tm, VET_DR_NT), [&](const int t) {
        Real a = 0.0;
        // (kU slots' values loaded at once, then taken in the slot order)
        constexpr int kU = 16;
        int q = t;
        for (; q + (kU - 1)*VET_DR_NT < ns; q += kU*VET_DR_NT) {
          Real p[kU];
          for (int u = 0; u < kU; ++u) {
            p[u] = part(VET_LB_NV*(m*ns + q + u*VET_DR_NT) + c);
          }
          for (int u = 0; u < kU; ++u) {a = mxv ? ((p[u] > a) ? p[u] : a) : a + p[u];}
        }
        for (; q < ns; q += VET_DR_NT) {
          const Real p = part(VET_LB_NV*(m*ns + q) + c);
          a = mxv ? ((p > a) ? p : a) : a + p;
        }
        sh(t) = a;
      });
      tm.team_barrier();
      for (int w = VET_DR_NT/2; w > 0; w /= 2) {
        Kokkos::parallel_for(Kokkos::TeamThreadRange(tm, w), [&](const int t) {
          sh(t) = mxv ? ((sh(t + w) > sh(t)) ? sh(t + w) : sh(t)) : sh(t) + sh(t + w);
        });
        tm.team_barrier();
      }
      Kokkos::single(Kokkos::PerTeam(tm), [&]() {part(off2 + VET_LB_NV*m + c) = sh(0);});
    });
    auto hp = Kokkos::subview(hpart, Kokkos::make_pair(0, VET_LB_NV*nmb));
    // (stream-ordered copy + one fence)
    Kokkos::deep_copy(DevExeSpace(), hp, Kokkos::subview(part, Kokkos::make_pair(off2,
                      off2 + VET_LB_NV*nmb)));
    DevExeSpace().fence();
    repro::ReproSum rs[3];
    for (int c = 0; c < 3; ++c) {rs[c].Init();}
    Real mx = 0.0, m2 = 0.0;
    for (int m = 0; m < nmb; ++m) {
      for (int c = 0; c < 3; ++c) {rs[c].Add(hp(VET_LB_NV*m + c));}
      mx = (hp(VET_LB_NV*m + 3) > mx) ? hp(VET_LB_NV*m + 3) : mx;
      m2 = (hp(VET_LB_NV*m + 4) > m2) ? hp(VET_LB_NV*m + 4) : m2;
    }
    repro::AllMerge(rs, 3, &mx);
    out.s0 = rs[0].Value();
    out.s1 = rs[1].Value();
    out.s2 = rs[2].Value();
    out.mx = mx;
    out.m2 = m2;
    return;
  }
  repro::ReproVal<3> rv;
  const int bx = nxb[0], bxj = nxb[1]*nxb[0], bkji = nxb[2]*bxj;
  Kokkos::parallel_reduce(name, Kokkos::RangePolicy<DevExeSpace>(DevExeSpace(), 0, n),
  KOKKOS_LAMBDA(const int idx, repro::ReproVal<3> &a) {
    VetBcgVal t;
    t.s0 = t.s1 = t.s2 = t.mx = t.m2 = 0.0;
    const int m = idx/bkji, k = (idx - m*bkji)/bxj, j = (idx - m*bkji - k*bxj)/bx;
    fn(m, k, j, idx - m*bkji - k*bxj - j*bx, t);
    a.s[0].Add(t.s0);
    a.s[1].Add(t.s1);
    a.s[2].Add(t.s2);
    a.mx = (t.mx > a.mx) ? t.mx : a.mx;
  }, repro::ReproRed<3, Kokkos::HostSpace>(rv));
  repro::AllMerge(rv.s, 3, &rv.mx);
  out.s0 = rv.s[0].Value();
  out.s1 = rv.s[1].Value();
  out.s2 = rv.s[2].Value();
  out.mx = rv.mx;
  out.m2 = -1.0;   // (cell mode: m2 not formed)
}

//----------------------------------------------------------------------------------------
//! \fn std::array<Real, 2> GlobalSums
//! \brief the n <= 2 sums f(m, k, j, i, s0, s1) adds over the active cells and ranks
//! (f may also update vectors); layout_invariant: via VetLayReduce

template <typename F>
std::array<Real, 2> GlobalSums(MeshBlockPack *pp, const char *name, const int n,
                               const F &f) {
  auto &indcs = pp->pmesh->mb_indcs;
  int is = indcs.is, js = indcs.js, ks = indcs.ks;
  int nx1 = indcs.nx1, nx2 = indcs.nx2, nx3 = indcs.nx3;
  int nmb = pp->nmb_thispack;
  const int nkji = nx3*nx2*nx1, nji = nx2*nx1;
  std::array<Real, 2> d = {0.0, 0.0};
  if (pp->pmesh->layout_invariant) {
    VetBcgVal v;
    auto *r = pp->pradvet;
    const int nxb[3] = {nx1, nx2, nx3};   // (layout_invariant_mode = tile)
    VetLayReduce(name, nmb*nkji, nkji, r->lay_part, r->lay_part_h,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, VetBcgVal &a) {
      f(m, k+ks, j+js, i+is, a.s0, a.s1);
    }, v, nxb);
    return {v.s0, v.s1};
  }
  Kokkos::parallel_reduce(name, Kokkos::RangePolicy<>(DevExeSpace(), 0, nmb*nkji),
  KOKKOS_LAMBDA(const int idx, Real &s0, Real &s1) {
    int m = idx/nkji;
    int k = (idx - m*nkji)/nji;
    int j = (idx - m*nkji - k*nji)/nx1;
    int i = idx - m*nkji - k*nji - j*nx1;
    f(m, k+ks, j+js, i+is, s0, s1);
  }, Kokkos::Sum<Real>(d[0]), Kokkos::Sum<Real>(d[1]));
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, d.data(), n, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
  return d;
}

//----------------------------------------------------------------------------------------
//! \fn std::array<Real, 4> GlobalSumsMax
//! \brief GlobalSums' n <= 2 sums of f and the max over the active cells and ranks of
//! g(m, k, j, i) >= 0, read after f updated the cell.  layout_invariant: one pass and one
//! reduction (VetLayReduce's max slot rides in the same merge; the sums are those of
//! GlobalSums); else GlobalSums, then the max in a pass of its own.  [3]: with hq, the
//! RANK-LOCAL max of h(m, k, j, i) >= 0 from the same pass (block mode only; else -1)

template <typename F, typename G, typename H>
std::array<Real, 4> GlobalSumsMax(MeshBlockPack *pp, const char *name, const int n,
                                  const F &f, const G &g, const H &h, const bool hq) {
  auto &indcs = pp->pmesh->mb_indcs;
  int is = indcs.is, js = indcs.js, ks = indcs.ks;
  int nx1 = indcs.nx1, nx2 = indcs.nx2, nx3 = indcs.nx3;
  int nmb = pp->nmb_thispack;
  const int nkji = nx3*nx2*nx1, nji = nx2*nx1;
  if (pp->pmesh->layout_invariant) {
    VetBcgVal v;
    auto *r = pp->pradvet;
    const int nxb[3] = {nx1, nx2, nx3};   // (layout_invariant_mode = tile)
    VetLayReduce(name, nmb*nkji, nkji, r->lay_part, r->lay_part_h,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i0, VetBcgVal &a) {
      const int i = i0 + is;
      f(m, k+ks, j+js, i, a.s0, a.s1);
      a.mx = fmax(a.mx, g(m, k+ks, j+js, i));
      if (hq) a.m2 = fmax(a.m2, h(m, k+ks, j+js, i));
    }, v, nxb);
    return {v.s0, v.s1, v.mx, hq ? v.m2 : -1.0};
  }
  const auto d = GlobalSums(pp, name, n, f);
  Real mx = 0.0;
  Kokkos::parallel_reduce(name, Kokkos::RangePolicy<>(DevExeSpace(), 0, nmb*nkji),
  KOKKOS_LAMBDA(const int idx, Real &a) {
    const int m = idx/nkji, k = (idx - m*nkji)/nji, j = (idx - m*nkji - k*nji)/nx1;
    a = fmax(a, g(m, k+ks, j+js, idx - m*nkji - k*nji - j*nx1 + is));
  }, Kokkos::Max<Real>(mx));
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, &mx, 1, MPI_ATHENA_REAL, MPI_MAX, MPI_COMM_WORLD);
#endif
  return {d[0], d[1], mx, -1.0};
}

//----------------------------------------------------------------------------------------
//! \fn Real SumExact
//! \brief GlobalSums' s0 by the exact accumulator (utils/repro_sum.hpp): no round-off of
//! the sum, the same for every layout and rank count

template <typename F>
Real SumExact(MeshBlockPack *pp, const char *name, const F &f) {
  auto &indcs = pp->pmesh->mb_indcs;
  const int is = indcs.is, js = indcs.js, ks = indcs.ks;
  const int nx1 = indcs.nx1, nji = indcs.nx2*nx1, nkji = indcs.nx3*nji;
  repro::ReproVal<1> v;
  Kokkos::parallel_reduce(name, Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          pp->nmb_thispack*nkji),
  KOKKOS_LAMBDA(const int idx, repro::ReproVal<1> &a) {
    const int m = idx/nkji, k = (idx%nkji)/nji, j = (idx%nji)/nx1;
    Real s0 = 0.0, s1 = 0.0;
    f(m, k+ks, j+js, idx%nx1 + is, s0, s1);
    a.s[0].Add(s0);
  }, repro::ReproRed<1, Kokkos::HostSpace>(v));
  repro::AllMerge(v.s, 1);
  return v.s[0].Value();
}

}  // namespace radvet

#endif  // RAD_VET_GRID_RAD_VET_REDUCE_HPP_
