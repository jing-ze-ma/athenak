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

//----------------------------------------------------------------------------------------
//! \fn VetLayReduce
//! \brief <mesh>/layout_invariant: the VetBcgVal reduction of fn(idx, v) over idx in
//! [0, n) and all ranks with exact order-independent sums (repro::ReproSum).
//! Cell mode: every cell term deposited exactly (independent of layout and backend).
//! Block mode (default): each MeshBlock's (or tile's) partial in a fixed order
//! (VET_LB_NS strided slots, then a fixed pairwise tree), partials summed exactly on the
//! host and merged over ranks.  bpart / hpart: device / host scratch.

template <class F>
void VetLayReduce(const char *name, const int n, const int nkji, DvceArray1D<Real> &bpart,
                 Kokkos::View<Real*, Kokkos::HostSpace> &hpart, const F &fn,
                 VetBcgVal &out, const int *nxb = nullptr) {
  if (repro::block_mode) {
    // level 1: slot s of VET_LB_NS sums q = s, s + VET_LB_NS, ...; level 2: one team per
    // unit sums slots t, t + VET_DR_NT, ..., then the pairwise tree.  Tile mode (nxb):
    // the units are N x N (x2, x3) tiles (a MeshBlock-sized tile is bitwise the block),
    // with layout_tile_x1 L each cut into x1 segments of L cells
    const bool tl = (repro::tile_n > 0 || repro::tile_n1 > 0) && nxb != nullptr;
    const int t2 = (tl && nxb[1] > 1) ? (repro::tile_n > 0 ? repro::tile_n : nxb[1]) : 1;
    const int t3 = (tl && nxb[2] > 1) ? (repro::tile_n > 0 ? repro::tile_n : nxb[2]) : 1;
    const int nx = tl ? nxb[0] : 1, n1 = (tl && repro::tile_n1 > 0) ? repro::tile_n1 : nx;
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
#pragma unroll 4
        for (int q = sl; q < ntc; q += ns) {
          const int r = q/n1, k = k0 + r/t2, j = j0 + r%t2;
          fn(b*nkji + (k*n2 + j)*nx + i0 + q - r*n1, v);
        }
      } else {
#pragma unroll 4
        for (int q = sl; q < nkji; q += ns) {fn(m*nkji + q, v);}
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
    const size_t sb = Mem::shmem_size(VET_LB_NV*VET_DR_NT);
    Kokkos::parallel_for("vet_lay_red2", TP(DevExeSpace(), nmb, Kokkos::AUTO)
                         .set_scratch_size(0, Kokkos::PerTeam(sb)),
    KOKKOS_LAMBDA(const TP::member_type &tm) {
      Mem sh(tm.team_scratch(0), VET_LB_NV*VET_DR_NT);
      const int m = tm.league_rank();
      Kokkos::parallel_for(Kokkos::TeamThreadRange(tm, VET_DR_NT), [&](const int t) {
        Real a0 = 0.0, a1 = 0.0, a2 = 0.0, a3 = 0.0, a4 = 0.0;
        // (kU slots' values loaded at once, then added in the slot order: bitwise)
        constexpr int kU = 8;
        int q = t;
        for (; q + (kU - 1)*VET_DR_NT < ns; q += kU*VET_DR_NT) {
          Real p[kU][VET_LB_NV];
          for (int u = 0; u < kU; ++u) {
            for (int c = 0; c < VET_LB_NV; ++c) {
              p[u][c] = part(VET_LB_NV*(m*ns + q + u*VET_DR_NT) + c);
            }
          }
          for (int u = 0; u < kU; ++u) {
            a0 += p[u][0];
            a1 += p[u][1];
            a2 += p[u][2];
            a3 = (p[u][3] > a3) ? p[u][3] : a3;
            a4 = (p[u][4] > a4) ? p[u][4] : a4;
          }
        }
        for (; q < ns; q += VET_DR_NT) {
          const int b = VET_LB_NV*(m*ns + q);
          a0 += part(b);
          a1 += part(b + 1);
          a2 += part(b + 2);
          a3 = (part(b + 3) > a3) ? part(b + 3) : a3;
          a4 = (part(b + 4) > a4) ? part(b + 4) : a4;
        }
        sh(VET_LB_NV*t) = a0;
        sh(VET_LB_NV*t + 1) = a1;
        sh(VET_LB_NV*t + 2) = a2;
        sh(VET_LB_NV*t + 3) = a3;
        sh(VET_LB_NV*t + 4) = a4;
      });
      tm.team_barrier();
      for (int w = VET_DR_NT/2; w > 0; w /= 2) {
        Kokkos::parallel_for(Kokkos::TeamThreadRange(tm, w), [&](const int t) {
          const int a = VET_LB_NV*t, b = VET_LB_NV*(t + w);
          sh(a) += sh(b);
          sh(a + 1) += sh(b + 1);
          sh(a + 2) += sh(b + 2);
          sh(a + 3) = (sh(b + 3) > sh(a + 3)) ? sh(b + 3) : sh(a + 3);
          sh(a + 4) = (sh(b + 4) > sh(a + 4)) ? sh(b + 4) : sh(a + 4);
        });
        tm.team_barrier();
      }
      Kokkos::single(Kokkos::PerTeam(tm), [&]() {
        for (int c = 0; c < VET_LB_NV; ++c) {part(off2 + VET_LB_NV*m + c) = sh(c);}
      });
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
  Kokkos::parallel_reduce(name, Kokkos::RangePolicy<DevExeSpace>(DevExeSpace(), 0, n),
  KOKKOS_LAMBDA(const int idx, repro::ReproVal<3> &a) {
    VetBcgVal t;
    t.s0 = t.s1 = t.s2 = t.mx = t.m2 = 0.0;
    fn(idx, t);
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
    KOKKOS_LAMBDA(const int idx, VetBcgVal &a) {
      int m = idx/nkji, k = (idx - m*nkji)/nji, j = (idx - m*nkji - k*nji)/nx1;
      f(m, k+ks, j+js, idx - m*nkji - k*nji - j*nx1 + is, a.s0, a.s1);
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
    KOKKOS_LAMBDA(const int idx, VetBcgVal &a) {
      int m = idx/nkji, k = (idx - m*nkji)/nji, j = (idx - m*nkji - k*nji)/nx1;
      const int i = idx - m*nkji - k*nji - j*nx1 + is;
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
