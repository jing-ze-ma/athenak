#ifndef RAD_VET_CLOSURE_RAYS_SC_BOOK_SPH_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_BOOK_SPH_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_book_sph.hpp
//! \brief <rad_vet>/ray_book on spherical polar: the books' slots, a cell's light
//! (ScBkCell) and the arrays ray_book_local keeps (sc_book_sph.cpp, sc_book_loc.inc;
//! docs/vet_clean/RAY_BOOK.md)

#include <vector>

#include "athena.hpp"
#include "mesh/meshblock.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"
#include "rad_vet/closure/rays/sc_overlap.hpp"
#include "rad_vet/closure/rays/sc_cs.hpp"

namespace radvet {

//! the books of the shells in work: 64-bit integers, so that the sums do not depend on the
//! order of the rays, the threads, the blocks or the ranks.  (slot s: shell i at i % kP;
//! np band cells each), 0 the standing light x its length, 1 .. 6 the light that leaves
//! the cell through its low, high x1 | x2 | x3 face
constexpr int BKS_J = 0, BKS_X1 = 1, BKS_X2 = 3, BKS_X3 = 5;
// (7, 8: unused slots)
// a mesh end's bath: the rays' weights that enter the cell through the end's face, per unit
// of the bath's light (its incoming flux in the books' measure, as their outflow)
constexpr int BKS_I = 9;
// light that the remap of the shells and the walls' maps made (> 0) or lost (< 0) at a
// stem's end: what the readers took of a ray less what it gave (a wall that turns the
// directions brings a donor's light back c(r) != 1 times, sc_wall_table.cpp); the cells'
// source, so that the books' face fluxes balance to round-off
constexpr int BKS_S = 10, BKS_N = 11;
struct ScBkAdd {
  DvceArray2D<int64_t> b;
  Real sc;     // units per light
  bool on;     // false: a sweep whose moments nobody reads
  KOKKOS_INLINE_FUNCTION
  void operator()(const int c, const int v, const Real a) const {
    if (on) {Kokkos::atomic_add(&b(c,v), static_cast<int64_t>(a*sc));}
  }
};

//! a shell whose stems do not cover its cells alike in every direction (the mesh's ends):
//! each direction's own coverage, so that J = sum_d w_d <I>_d (e < 0: one factor a cell)
struct ScBkVd {
  DvceArray2D<Real> f;   // (block x band cell, end x direction) 1 / (W v_d): a cell's
                         // directions side by side (a warp's rays read one line)
  int e = -1, n = 1;
  bool dm = false;       // (ray_book_geo 2) f is (end x direction, block x band cell): a
                         // warp of one direction in neighbouring cells reads one line
  // a band cell beyond a wall that turns the directions holds its owner's light of the
  // directions the map takes: a track there is the owner's track of those directions
  ScOvRd rd;
  bool img = false;
  int nc = 1, c2 = 1, wb = 0, nx2 = 1, nx3 = 1;
  KOKKOS_INLINE_FUNCTION
  Real operator()(const int d, const int c) const {
    if (e < 0) {return 1.0;}
    if (img) {
      const int m = c/nc, k = (c % nc)/c2, j = c % c2;
      if (k < wb || k >= wb + nx3 || j < wb || j >= wb + nx2) {
        if (rd.bd(m, k, j).wall) {
          Real x = 0.0;
          rd.Reads(m, d, k, j, [&](const ScOvAt &, const int ee, const Real y, const Real) {
            x += y*(dm ? f(e*n + ee, c) : f(c, e*n + ee));
          });
          return x;
        }
      }
    }
    return dm ? f(e*n + d, c) : f(c, e*n + d);
  }
};

//! light a through depth x with S linear from sa to sb; me: the mean of I - S on the way;
//! w0: the share of the mean light that the way's own S made (0 thin, 1 thick)
KOKKOS_INLINE_FUNCTION
void ScBkCell(const Real x, const Real sa, const Real sb, Real &a, Real &me, Real &ex,
              Real &w0) {
  Real wu;
  VetSegW(x, ex, w0, wu);
  const Real o = a*ex + wu*sa + w0*sb, sm = 0.5*(sa + sb);
  me = (x < 1.0e-3) ? a*(1.0 - x*(0.5 - x/6.0)) + x*(sa/3.0 + sb/6.0) - sm : (a - o)/x;
  a = o;
}

//! the spherical sweep's books (made and kept by sc_book_sph.cpp)
//! a band cell's number in a block's books and gas (kk, jj: band indices): kk c2 + jj
struct ScBkIx {
  int c2 = 1, c3 = 1;
  KOKKOS_INLINE_FUNCTION int operator()(const int kk, const int jj) const {
    return kk*c2 + jj;
  }
  KOKKOS_INLINE_FUNCTION void KJ(const int c, int &kk, int &jj) const {
    kk = c/c2;
    jj = c % c2;
  }
};

struct ScBkSph;
ScBkIx ScBkIxOf(const ScBkSph &B, const int c2, const int c3);

struct ScBkSph {
  double alpha = -9.0;        // the set and cut of the volume factors
  ScBkIx ix;                  // (the band cells' numbering, ScBkLocBegin)
  int cut = -1;
  ScBkAdd add;
  DvceArray2D<Real> gas;      // (two shells x band cells, 0..7)
  DvceArray3D<Real> vf;       // (shell kind, block, band cell) volume factor
  DvceArray1D<int> vk;        // (shell) its kind
  ScBkVd vd;                  // the ends' coverage by direction (ray_book_vd)
  DvceArray2D<Real> cov;      // (kind x direction, block x band cell) v_d (ray_book_jc 2)
  DvceArray1D<int> ved;       // (shell) 1: J by direction already (vd)
  std::vector<int> ve;        // (shell) its place in vd | -1
  std::vector<int> vkh;       // the same on the host
  // several ranks: the band cells whose owner is elsewhere (li: their place | -1; addresses
  // of all blocks x band cells, by the partners pr with offsets so, ro)
  DvceArray1D<int> li, ls, lr;
  std::vector<int> pr, so, ro;
  std::vector<int> sd, rd;     // (partner, depth): how many of its list lie within it
  DvceArray1D<int> rov;
  DvceArray1D<int64_t> sb, rb;
  DvceArray1D<Real> sf, rf;
  Kokkos::View<int, DevMemSpace> bad;
  // a fold whose messages wait (ScBkFoldPost | End), a close (ScBkClose | End)
  ScCsEv ev;
  bool fp = false, cp = false, cinw = false;
  int fs = 0, fv0 = 0, fv1 = 0, fdep = 0, ci = 0;
  DvceArray1D<int> lmd;        // (depth, partner) ScBkFoldEnd's limits
  double tmpi = 0.0;          // the books' messages, s (rank 0's wait included)
  int nsw = 0;   // books beyond the lists (must stay 0)
};

//! the books' numbering at band widths c2, c3
inline ScBkIx ScBkIxOf(const ScBkSph &B, const int c2, const int c3) {
  ScBkIx x;
  x.c2 = c2;
  x.c3 = c3;
  return x;
}

}  // namespace radvet

#endif  // RAD_VET_CLOSURE_RAYS_SC_BOOK_SPH_HPP_
