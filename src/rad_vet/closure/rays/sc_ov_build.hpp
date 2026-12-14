#ifndef RAD_VET_CLOSURE_RAYS_SC_OV_BUILD_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_OV_BUILD_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_ov_build.hpp
//! \brief <rad_vet>/ray_foot = overlap: the overlap tables' rows, made on the device for
//! any grid.  A grid describes its shell along one ray direction (ScOvShell); the builder
//! cuts the readers' cells with the donors' (sc_ov_build.cpp)

#include <vector>

#include "athena.hpp"

namespace radvet {
//! a sum of two doubles (about 32 digits)
struct ScDd {
  double h, l;
  KOKKOS_INLINE_FUNCTION ScDd(const double a = 0.0, const double b = 0.0)  // NOLINT
      : h(a), l(b) {}
  KOKKOS_INLINE_FUNCTION static ScDd Quick(const double a, const double b) {
    const double s = a + b;
    return ScDd(s, b - (s - a));
  }
  KOKKOS_INLINE_FUNCTION static ScDd Two(const double a, const double b) {
    const double s = a + b, t = s - a;
    return ScDd(s, (a - (s - t)) + (b - t));
  }
  KOKKOS_INLINE_FUNCTION ScDd operator-() const {return ScDd(-h, -l);}
  KOKKOS_INLINE_FUNCTION ScDd operator+(const ScDd &b) const {
    ScDd s = Two(h, b.h);
    const ScDd t = Two(l, b.l);
    s = Quick(s.h, s.l + t.h);
    return Quick(s.h, s.l + t.l);
  }
  KOKKOS_INLINE_FUNCTION ScDd operator-(const ScDd &b) const {return *this + (-b);}
  KOKKOS_INLINE_FUNCTION ScDd operator*(const ScDd &b) const {
    const double p = h*b.h;
    return Quick(p, Kokkos::fma(h, b.h, -p) + (h*b.l + l*b.h));
  }
  KOKKOS_INLINE_FUNCTION ScDd operator/(const ScDd &b) const {
    const double q = h/b.h;
    ScDd e = *this - b*ScDd(q);
    const double q2 = e.h/b.h;
    e = e - b*ScDd(q2);
    return Quick(q, q2) + ScDd(e.h/b.h);
  }
  KOKKOS_INLINE_FUNCTION bool operator>=(const ScDd &b) const {
    return h > b.h || (h == b.h && l >= b.l);
  }
};

//! v with at least these extents, its values undefined; kept if it has them
template <class V, class... I>
void ScOvFit(V &v, const int n, const I... i) {
  if (v.extent_int(0) < n) {
    v = V();
    v = V(Kokkos::view_alloc(Kokkos::WithoutInitializing, "vet_ov"), n, i...);
  }
}

//! a shell of radius 1 seen along one direction (the arrays serve all directions).  The
//! grid fills the first part, the same values on every layout; every piece of the surface
//! belongs to one cell
struct ScOvShell {
  int nc = 0;              // cells, numbered by the grid
  double cell = 0.0;       // the area of a whole cell (about the largest)
  DvceArray2D<Real> P;     // (corner, 0..3): x, y in the plane, then their low parts
  DvceArray1D<int> ps;     // (cell): its first piece; ps(nc): their number
  DvceArray2D<int> pc;     // (piece, 0..3): its corners, counter-clockwise, convex; a
                           // triangle names one twice
  DvceArray1D<int> br;     // (cell): 0 inward, 1 outward, -1 neither read nor reader
  DvceArray2D<Real> fr;    // (cell, 0..3): the two index steps (x, y, x, y), 0 without
                           // slopes; Finish makes it the map from (x, y) to them
  // the sphere moments: the cell's grid corners by label 2 (I + 1/2) +
  // (J + 1/2) (-1: none), I, J its index offsets along the slopes' j, k; the corners'
  // components along the direction (their true sides)
  DvceArray2D<int> qd;
  DvceArray1D<Real> zq;
  // (sp: its facets' corners lie off the sphere, outside it; empty on cs) the corners on
  // the unit sphere along the axes (x, y, n): the true sphere's (OvLift, OvSphIndex)
  DvceArray2D<Real> pu;
  // Finish:
  DvceArray2D<Real> S;     // (cell, 0..2): area, centroid from its first corner
  DvceArray2D<Real> bx;    // (cell, 0..3): x and y from, to
  DvceArray1D<int> bs, bl; // bins of the plane: start, cells
  DvceArray1D<int> at;
  int nb = 0;              // bins per side
  int nflat = 0, nkap = 0; // Finish: cells whose slopes it drops | narrows (kap > 1.01)
  void Finish();
};

//! two axes across direction n (0..2, 3..5); corner c of g at the point x seen along n
inline Kokkos::Array<Real, 6> ScOvAxes(const Real *n) {
  const bool z = fabs(n[2]) < 0.9;
  const Real u[3] = {z ? -n[1] : 0.0, z ? n[0] : -n[2], z ? 0.0 : n[1]};
  const Real s = 1.0/sqrt(u[0]*u[0] + u[1]*u[1] + u[2]*u[2]);
  Kokkos::Array<Real, 6> a;
  for (int e = 0; e < 3; ++e) {a[e] = s*u[e];}
  for (int e = 0; e < 3; ++e) {a[3+e] = n[(e+1)%3]*a[(e+2)%3] - n[(e+2)%3]*a[(e+1)%3];}
  return a;
}

KOKKOS_INLINE_FUNCTION
void ScOvAcross(const ScOvShell &g, const int c, const Kokkos::Array<Real, 6> &a,
                const ScDd *x) {
  for (int q = 0; q < 2; ++q) {
    const ScDd s = ScDd(a[3*q])*x[0] + ScDd(a[3*q+1])*x[1] + ScDd(a[3*q+2])*x[2];
    g.P(c,q) = s.h;
    g.P(c,2+q) = s.l;
  }
}

//! the rows of one pass, gathered over directions and blocks
struct ScOvBuild {
  //! nk: tables; nc1: codes per table; n: directions; nx: donor positions (the caller's)
  ScOvBuild(const int nk_, const int nc1_, const int n_, const int nx_)
      : nk(nk_), nc1(nc1_), n(n_), nx(nx_), st0("vet_ov_st0", nk*nc1 + 1),
        pos("vet_ov_pos", nk*nc1) {}
  //! no rows yet (the arrays stay)
  void Clear() {
    ne = 0;
    Kokkos::deep_copy(st0, 0);
  }
  //! the tables that the next readers need, with the ratios lam (upper over lower radius)
  void Tables(const std::vector<int> &ka, const std::vector<double> &lam);
  //! direction d's readers rd (cells of gc, -1: none) with the codes (r0 + r)*n + d, from
  //! the shell gu; only those of pass p.  mu, mc: the positions of gu's, gc's cells as
  //! donors, -1 if one or a cell of its slopes isn't at hand (read all the same: stops)
  void Add(const ScOvShell &gc, const ScOvShell &gu, const DvceArray1D<int> &rd,
           const int p, const int d, const int r0, const DvceArray1D<int> &mu,
           const DvceArray1D<int> &mc);
  //! the table: row starts by code, donors dl = position*n + d, first the shell before's
  //! (nd[0]), then the turned light's (nd[1]), and per entry its donor and weights (w:
  //! area and the two moments; with sw then the surface share, the mean index offsets,
  //! the mean chord: OvRow::Over)
  void End(DvceArray1D<int> &st, DvceArray1D<int> &of, DvceArray2D<Real> &w,
           DvceArray1D<int64_t> &dl, int nd[2]);
  int nk, nc1, n, nx;
  double fill = 1.0;          // share of the (table, code) that the caller adds
  double rim = 0.0;           // > 0: donors may be missing; rows not scaled to the sum 1,
                              // no turned light for readers within sqrt(rim) radii of gu
  double worst = 0.0;         // a reader's |cover - 1| before its scaling
  bool sw = false;            // + the entries' reader-surface moments (OvRow::Over)
  int wc = 3;                 // the weights per entry: 3, 7 with sw
  int sq = 0;                 // with sw: the mixed rows by OvRow::Sphere, sq x sq
  int longest = 0;            // entries of a row
  int64_t ne = 0, rows = 0, fine = 0;   // entries; rows; those made with ScDd
  // (public: nvcc's lambdas)
  int nl = 0;
  DvceArray1D<int> ka;        // the tables at work, their ratios
  DvceArray1D<Real> lm;
  DvceArray1D<int> st0, pos;  // (table, code): entries, where they are in of0, w0
  DvceArray1D<int64_t> of0;   // (the donors by position: codes up to 2 nx n, int64)
  DvceArray2D<Real> w0;
  DvceArray1D<int> ct, ls, so;   // scratch of a portion of rows
  DvceArray1D<int64_t> uo;
  DvceArray2D<Real> wo;
  bool Rows(const ScOvShell &gc, const ScOvShell &gu, const DvceArray1D<int> &rd,
            const int p, const int d, const int r0, const int x0, const int nw,
            const DvceArray1D<int> &mu, const DvceArray1D<int> &mc, const int me);
};
}  // namespace radvet
#endif  // RAD_VET_CLOSURE_RAYS_SC_OV_BUILD_HPP_
