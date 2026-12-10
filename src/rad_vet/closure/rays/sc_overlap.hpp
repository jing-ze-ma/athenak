#ifndef RAD_VET_CLOSURE_RAYS_SC_OVERLAP_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_OVERLAP_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_overlap.hpp
//! \brief <rad_vet>/ray_foot = overlap: the table of sc_overlap.cpp

#include <string>
#include <vector>

#include "athena.hpp"

namespace radvet {
//! the table of one pass as the sweep reads it: entries st(c) .. st(c+1) of the reader
//! with the code c, for every ratio of the two shells' radii that has a table; shell i of
//! block m: the rows at the shell list's code + na(m,i,0..1), times cf(m,i,0..1)
struct ScOvK {
  DvceArray1D<int> st, of;   // of: the entry's donor
  DvceArray2D<Real> w, q;    // (entry, 0..2): area, moments; (donor, 0..2): I, slopes
  DvceArray3D<int> na;
  DvceArray3D<Real> cf;
  KOKKOS_INLINE_FUNCTION
  Real Sum(const int c) const {
    Real x = 0.0;
    const int e1 = st(c+1);
    for (int e = st(c); e < e1; ++e) {
      const int o = of(e);
      x += w(e,0)*q(o,0);
      x += w(e,1)*q(o,1) + w(e,2)*q(o,2);
    }
    return x;
  }
  KOKKOS_INLINE_FUNCTION
  Real Foot(const int c0, const int m, const int i) const {
    Real x = cf(m,i,0)*Sum(c0 + na(m,i,0));
    if (cf(m,i,1) != 0.0) {x += cf(m,i,1)*Sum(c0 + na(m,i,1));}
    return fmax(x, 0.0);   // (a sum of terms >= 0 up to the last bit)
  }
};

//! are a table's donors read in full?  (The readers' cover can't show a lost donor:
//! turned light fills its place.)  Add takes the donors in any portions, End prints and
//! stops.  cell: the area of the largest cell of the donors' shell
struct ScOvFull {
  double cell;
  int64_t nd = 0, full = 0, far = 0, lost = 0;
  double worst = 0.0, worstc = 0.0;   // (of the donor's own area | of cell)
  explicit ScOvFull(const double c) : cell(c) {}
  void Add(std::vector<double> &got, std::vector<double> &area,
           const std::vector<char> &in, std::vector<char> &ok);
  int64_t End(const std::string &what) const;
};

//! the table of this rank's readers, made once (ScOvTable); index p: the pass, 0 inward
struct ScOverlap {
  bool check = false;                     // the light balance's line (verbose >= 2)
  std::vector<double> lam;                // the tables' ratios, upper over lower radius
  double lmx = 1.0;                       // the shells' largest ratio
  bool lat = false;                       // the ratios: a lattice, not the shells' own
  std::vector<char> use;                  // (level along x1, table): read by a shell
  DvceArray3D<int> na[2];                 // ScOvK's
  DvceArray3D<Real> cf[2];
  DvceArray1D<int> sh;                    // (block): from its codes to its column's
  DvceArray2D<int> mc;                    // (level along x1, column): block | -1
  DvceArray1D<int> st[2], of[2], dl[2];   // row starts; donor per entry; donors
  DvceArray2D<int> ad[2];                 // cubed sphere: (donor, 0..4) itself, the cells
                                          // beside it (m, k, j in the band); 5: direction
  DvceArray2D<char> br;                   // cubed sphere: (cell, d) branch, + 2: slopes
  int nsw = 0;                            // its rays on another branch than n.r_hat's
  int nd[2][2] = {{0, 0}, {0, 0}};        // donors of the shell before | turned light
  DvceArray2D<Real> w[2], q;              // ScOvK's
  DvceArray1D<Real> ar, cv;               // check: facet area per code; donors in full
  std::vector<double> H;                  // check: sums (class, shell, what, d)
  double mn = 0.0;                        // check: the lowest foot before the guard
  void Ratios(const std::vector<double> &r, const std::vector<int> &lev, const int n1,
              const int is, const int n1t, const double dth, const std::vector<int> &sh,
              const int nc);
  ScOvK Get(const int p) const {return {st[p], of[p], w[p], q, na[p], cf[p]};}
};
}  // namespace radvet
#endif  // RAD_VET_CLOSURE_RAYS_SC_OVERLAP_HPP_
