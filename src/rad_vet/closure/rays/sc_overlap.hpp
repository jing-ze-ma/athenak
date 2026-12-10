#ifndef RAD_VET_CLOSURE_RAYS_SC_OVERLAP_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_OVERLAP_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_overlap.hpp
//! \brief <rad_vet>/ray_foot = overlap1 | overlap2: the table of sc_overlap.cpp

#include <vector>

#include "athena.hpp"

namespace radvet {
//! the table of one pass as the sweep reads it: entries st(c) .. st(c+1) of the reader
//! with the shell list's code c
struct ScOvK {
  DvceArray1D<int> st, of;   // of: the entry's donor
  DvceArray2D<Real> w, q;    // (entry, 0..2): area, moments; (donor, 0..2): I, slopes
  bool o2 = false;
  KOKKOS_INLINE_FUNCTION
  Real Foot(const int c) const {
    Real x = 0.0;
    const int e1 = st(c+1);
    for (int e = st(c); e < e1; ++e) {
      const int o = of(e);
      x += w(e,0)*q(o,0);
      if (o2) {x += w(e,1)*q(o,1) + w(e,2)*q(o,2);}
    }
    return fmax(x, 0.0);   // (a sum of terms >= 0 up to the last bit)
  }
};

//! the table of this rank's readers, made once (ScOvTable); index p: the pass, 0 inward
struct ScOverlap {
  bool check = false;                     // the light balance's line (verbose >= 2)
  double lam = 1.0;                       // the shells' radius ratio
  DvceArray1D<int> st[2], of[2], dl[2];   // row starts; donor per entry; donors
  int nd[2][2] = {{0, 0}, {0, 0}};        // donors of the shell before | turned light
  DvceArray2D<Real> w[2], q;              // ScOvK's
  DvceArray1D<Real> ar, cv;               // facet area per code; check: the donors' cover
  std::vector<double> H;                  // check: sums (class, shell, what, d)
  double mn = 0.0;                        // check: the lowest foot before the guard
  ScOvK Get(const int p) const {return {st[p], of[p], w[p], q, q.extent_int(1) == 3};}
};
}  // namespace radvet
#endif  // RAD_VET_CLOSURE_RAYS_SC_OVERLAP_HPP_
