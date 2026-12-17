//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_ov_build.cpp
//! \brief the rows of the overlap tables (sc_ov_build.hpp), on the device.
//!
//! A row: the pieces of reader c's cell cut with the donors' of its branch on the other
//! radius; an outward reader beyond the donors' silhouette takes the rest from the inward
//! cells of its own shell (turned light).  Differences of corners are taken with ScDd and
//! then rounded.  That gives areas to about 1e-16 of a cell; so rows with a cell below
//! EDGE of a whole one (seen edge-on), or whose cover is off by COVER, are made again
//! with ScDd throughout: readers and donors to better than 1e-12 of their own area.

#include <algorithm>
#include <cmath>
#include <vector>

#include "athena.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"
#include "rad_vet/closure/rays/sc_halo.hpp"
#include "rad_vet/closure/rays/sc_ov_build.hpp"

namespace radvet {
namespace {
constexpr double EDGE = 3.0e-3, COVER = 5.0e-13;

template <class T> struct OvPt {T x, y;};
template <class T> struct OvPoly {int n; OvPt<T> p[12];};   // (a quadrilateral cut twice)
template <class T> struct OvMom {T a, x, y;};

KOKKOS_INLINE_FUNCTION double OvD(const double a) {return a;}
KOKKOS_INLINE_FUNCTION double OvD(const ScDd &a) {return a.h + a.l;}
KOKKOS_INLINE_FUNCTION void OvSet(const ScDd &a, double &x) {x = a.h + a.l;}
KOKKOS_INLINE_FUNCTION void OvSet(const ScDd &a, ScDd &x) {x = a;}

template <class T>
KOKKOS_INLINE_FUNCTION
T OvCross(const OvPt<T> &a, const OvPt<T> &b, const OvPt<T> &c) {
  return (b.x - a.x)*(c.y - a.y) - (b.y - a.y)*(c.x - a.x);
}

template <class T>
KOKKOS_INLINE_FUNCTION
void OvAdd(OvMom<T> &m, const OvPoly<T> &q, const double s) {
  for (int e = 2; e < q.n; ++e) {
    const T t = T(0.5*s)*OvCross(q.p[0], q.p[e-1], q.p[e]);
    m.a = m.a + t;
    m.x = m.x + t*(q.p[0].x + q.p[e-1].x + q.p[e].x)/T(3.0);
    m.y = m.y + t*(q.p[0].y + q.p[e-1].y + q.p[e].y)/T(3.0);
  }
}

// the sphere chord at the perp point (px, py), units of the lower radius: direct (t 0)
// from the reader sphere rc down to the donor sphere ru, turned (t 1) across rc
KOKKOS_INLINE_FUNCTION
double OvChord(const double px, const double py, const double rc, const double ru,
               const int t) {
  const double p2 = px*px + py*py;
  const double zr = sqrt(fmax(rc*rc - p2, 0.0));
  return t ? 2.0*zr : zr - sqrt(fmax(ru*ru - p2, 0.0));
}

// the chord's integral over q (corners about (ox, oy)): q's fan triangles, each split
// 4 x 4, the edge-midpoint rule on each (the chord is smooth away from the limb)
template <class T>
KOKKOS_INLINE_FUNCTION
double OvChordInt(const OvPoly<T> &q, const double ox, const double oy, const double rc,
                  const double ru, const int t) {
  double sum = 0.0;
  constexpr int NS = 4;
  for (int e = 2; e < q.n; ++e) {
    const double ax = OvD(q.p[0].x), ay = OvD(q.p[0].y);
    const double ux = (OvD(q.p[e-1].x) - ax)/NS, uy = (OvD(q.p[e-1].y) - ay)/NS;
    const double vx = (OvD(q.p[e].x) - ax)/NS, vy = (OvD(q.p[e].y) - ay)/NS;
    const double ar = 0.5*(ux*vy - uy*vx);   // (one sub-triangle, signed)
    auto L = [&](const double a, const double b) {
      return OvChord(ox + ax + a*ux + b*vx, oy + ay + a*uy + b*vy, rc, ru, t);
    };
    for (int i = 0; i < NS; ++i) {
      for (int j = 0; i + j < NS; ++j) {   // (up (i, j), (i+1, j), (i, j+1))
        sum += ar*(L(i + 0.5, j) + L(i + 0.5, j + 0.5) + L(i, j + 0.5))/3.0;
        if (i + j + 1 < NS) {   // (down (i+1, j), (i+1, j+1), (i, j+1))
          sum += ar*(L(i + 1.0, j + 0.5) + L(i + 0.5, j + 1.0) + L(i + 0.5, j + 0.5))/3.0;
        }
      }
    }
  }
  return sum;
}

// piece f of cell u of g: the affine map from the plane (unit radius) to the cell's index
// offsets from its node (corners at +-1/2, labelled by the signs of the cell's map g.fr);
// false if the cell has no map or the piece is degenerate
KOKKOS_INLINE_FUNCTION
bool OvIndexMap(const ScOvShell &g, const int u, const int f, double M[6]) {
  if (g.fr(u,0) == 0.0 && g.fr(u,1) == 0.0) {return false;}
  const int c0 = g.pc(g.ps(u),0);
  const double cx = g.P(c0,0) + g.S(u,1), cy = g.P(c0,1) + g.S(u,2);
  double X[3], Y[3], I[3], J[3];
  int n = 0;
  for (int e = 0; e < 4 && n < 3; ++e) {
    const int c = g.pc(f,e);
    bool dup = false;
    for (int d = 0; d < e; ++d) {dup = dup || (g.pc(f,d) == c);}
    if (dup) {continue;}
    X[n] = g.P(c,0);
    Y[n] = g.P(c,1);
    const double dx = X[n] - cx, dy = Y[n] - cy;
    I[n] = (g.fr(u,0)*dx + g.fr(u,1)*dy >= 0.0) ? 0.5 : -0.5;
    J[n] = (g.fr(u,2)*dx + g.fr(u,3)*dy >= 0.0) ? 0.5 : -0.5;
    ++n;
  }
  if (n < 3) {return false;}
  const double a1 = X[1] - X[0], b1 = Y[1] - Y[0], a2 = X[2] - X[0], b2 = Y[2] - Y[0];
  const double D = a1*b2 - a2*b1;
  if (!(fabs(D) > 1.0e-14*(a1*a1 + b1*b1 + a2*a2 + b2*b2))) {return false;}
  // (index = M0 + M1 x + M2 y, M3 + M4 x + M5 y)
  const double i1 = I[1] - I[0], i2 = I[2] - I[0], j1 = J[1] - J[0], j2 = J[2] - J[0];
  M[1] = (i1*b2 - i2*b1)/D;
  M[2] = (a1*i2 - a2*i1)/D;
  M[0] = I[0] - M[1]*X[0] - M[2]*Y[0];
  M[4] = (j1*b2 - j2*b1)/D;
  M[5] = (a1*j2 - a2*j1)/D;
  M[3] = J[0] - M[4]*X[0] - M[5]*Y[0];
  return true;
}

// piece a of the reader gc on its sphere rc: its surface per perp area (its plane through
// three corners lifted onto the sphere's near side)
KOKKOS_INLINE_FUNCTION
double OvSurf(const ScOvShell &g, const int a, const double rc) {
  double x[3], y[3], z[3];
  int n = 0;
  for (int e = 0; e < 4 && n < 3; ++e) {
    const int c = g.pc(a,e);
    if (e > 0 && c == g.pc(a,e-1)) {continue;}
    x[n] = (g.P(c,0) + g.P(c,2))*rc;
    y[n] = (g.P(c,1) + g.P(c,3))*rc;
    z[n] = sqrt(fmax(rc*rc - x[n]*x[n] - y[n]*y[n], 0.0));
    ++n;
  }
  const double ax = x[1] - x[0], ay = y[1] - y[0], az = z[1] - z[0];
  const double bx = x[2] - x[0], by = y[2] - y[0], bz = z[2] - z[0];
  const double cx = ay*bz - az*by, cy = az*bx - ax*bz, cz = ax*by - ay*bx;
  return (fabs(cz) > 0.0) ? sqrt(cx*cx + cy*cy + cz*cz)/fabs(cz) : 1.0;
}

// the sphere moments: the true-sphere quadrature of a mixed row.  Corner i of g lifted
// onto the unit sphere, on the side s (+1 facing the direction, -1 away)
KOKKOS_INLINE_FUNCTION
void OvLift(const ScOvShell &g, const int i, const double s, double X[3]) {
  if (g.pu.extent_int(0) > i) {   // (sp: the true corner, on its true side)
    for (int e = 0; e < 3; ++e) {X[e] = g.pu(i,e);}
    return;
  }
  X[0] = g.P(i,0) + g.P(i,2);
  X[1] = g.P(i,1) + g.P(i,3);
  X[2] = s*sqrt(fmax(1.0 - X[0]*X[0] - X[1]*X[1], 0.0));
}

KOKKOS_INLINE_FUNCTION
double OvDet(const double a[3], const double b[3], const double c[3]) {
  return a[0]*(b[1]*c[2] - b[2]*c[1]) + a[1]*(b[2]*c[0] - b[0]*c[2]) +
         a[2]*(b[0]*c[1] - b[1]*c[0]);
}

// the unit vector Q in cell u of g (side s): inside a piece bounded by the great circles
// through its corners (the cells' edges on the sphere, not their planar facets)
KOKKOS_INLINE_FUNCTION
bool OvInSph(const ScOvShell &g, const int u, const double s, const double Q[3]) {
  for (int f = g.ps(u); f < g.ps(u+1); ++f) {
    double C[4][3];
    for (int e = 0; e < 4; ++e) {OvLift(g, g.pc(f,e), s, C[e]);}
    // (the orientation: the corners' fan about corner 0)
    const double o = OvDet(C[0], C[1], C[2]) + OvDet(C[0], C[2], C[3]);
    if (o == 0.0) {continue;}
    bool in = true;
    for (int e = 0; e < 4 && in; ++e) {
      if (g.pc(f,e) == g.pc(f,(e+1)%4)) {continue;}
      in = (OvDet(C[e], C[(e+1)%4], Q)*o >= -1.0e-15);
    }
    if (in) {return true;}
  }
  return false;
}

// the index offsets (from the node, corners at +-1/2, labelled by the signs of the
// cell's map g.fr) of the unit vector Q in cell u of g (side s): the cell's corners and Q
// projected onto the plane tangent at the cell's centre (great circles stay straight),
// bilinear in the corners there (an affine map of three if the cell has no four);
// false: the cell has no map (no slopes)
KOKKOS_INLINE_FUNCTION
bool OvSphIndex(const ScOvShell &g, const int u, const double s, const double Q[3],
                double &oi, double &oj) {
  oi = oj = 0.0;
  int id[4] = {-1, -1, -1, -1}, nd = 0;   // (distinct corners by label (I, J) -> 2 I + J)
  double C[4][3], I[4], J[4];
  int nc = 0;
  // (the cell's own grid corners, labelled by the grid, on their true sides; every cell,
  // limb cells too)
  const bool grid = (g.qd.extent_int(0) > u && g.qd(u,0) >= 0);
  if (grid) {
    for (int l = 0; l < 4; ++l) {
      const int c = g.qd(u,l);
      if (g.pu.extent_int(0) > c) {
        OvLift(g, c, 1.0, C[l]);
      } else {
        C[l][0] = g.P(c,0) + g.P(c,2);
        C[l][1] = g.P(c,1) + g.P(c,3);
        C[l][2] = g.zq(c);
      }
      I[l] = (l/2) ? 0.5 : -0.5;
      J[l] = (l % 2) ? 0.5 : -0.5;
    }
    nc = 4;
  } else if (g.fr(u,0) == 0.0 && g.fr(u,1) == 0.0) {
    return false;
  }
  const int c0 = g.pc(g.ps(u),0);
  const double cx = g.P(c0,0) + g.S(u,1), cy = g.P(c0,1) + g.S(u,2);
  for (int f = g.ps(u); !grid && f < g.ps(u+1) && nc < 4; ++f) {
    for (int e = 0; e < 4 && nc < 4; ++e) {
      const int c = g.pc(f,e);
      bool dup = false;
      for (int d = 0; d < nc; ++d) {dup = dup || (id[d] == c);}
      if (dup) {continue;}
      id[nc] = c;
      OvLift(g, c, s, C[nc]);
      const double dx = g.P(c,0) - cx, dy = g.P(c,1) - cy;
      I[nc] = (g.fr(u,0)*dx + g.fr(u,1)*dy >= 0.0) ? 0.5 : -0.5;
      J[nc] = (g.fr(u,2)*dx + g.fr(u,3)*dy >= 0.0) ? 0.5 : -0.5;
      ++nc;
    }
  }
  if (nc < 3) {return false;}
  double m[3] = {0.0, 0.0, 0.0};
  for (int d = 0; d < nc; ++d) {
    for (int e = 0; e < 3; ++e) {m[e] += C[d][e];}
  }
  const double mn = sqrt(m[0]*m[0] + m[1]*m[1] + m[2]*m[2]);
  if (!(mn > 0.0)) {return false;}
  for (int e = 0; e < 3; ++e) {m[e] /= mn;}
  // (a tangent basis at m)
  double a[3] = {fabs(m[0]) < 0.9 ? 1.0 : 0.0, fabs(m[0]) < 0.9 ? 0.0 : 1.0, 0.0};
  const double am = a[0]*m[0] + a[1]*m[1];
  for (int e = 0; e < 3; ++e) {a[e] -= am*m[e];}
  const double an = sqrt(a[0]*a[0] + a[1]*a[1] + a[2]*a[2]);
  for (int e = 0; e < 3; ++e) {a[e] /= an;}
  const double b[3] = {m[1]*a[2] - m[2]*a[1], m[2]*a[0] - m[0]*a[2],
                       m[0]*a[1] - m[1]*a[0]};
  auto pr = [&](const double V[3], double &x, double &y) {
    const double h = V[0]*m[0] + V[1]*m[1] + V[2]*m[2];
    x = (V[0]*a[0] + V[1]*a[1] + V[2]*a[2])/h;
    y = (V[0]*b[0] + V[1]*b[1] + V[2]*b[2])/h;
  };
  if (Q[0]*m[0] + Q[1]*m[1] + Q[2]*m[2] <= 0.0) {return false;}
  double X[4], Y[4], qx, qy;
  for (int d = 0; d < nc; ++d) {pr(C[d], X[d], Y[d]);}
  pr(Q, qx, qy);
  int lab[4] = {-1, -1, -1, -1};   // (corner of label 2 (I + 1/2) + (J + 1/2))
  for (int d = 0; d < nc; ++d) {
    const int l = 2*static_cast<int>(I[d] + 0.5) + static_cast<int>(J[d] + 0.5);
    if (lab[l] < 0) {lab[l] = d; ++nd;}
  }
  if (nc == 4 && nd == 4) {   // bilinear: p(i, j), i, j in [-1/2, 1/2], Newton
    const double x00 = X[lab[0]], x01 = X[lab[1]], x10 = X[lab[2]], x11 = X[lab[3]];
    const double y00 = Y[lab[0]], y01 = Y[lab[1]], y10 = Y[lab[2]], y11 = Y[lab[3]];
    double i = 0.0, j = 0.0;
    for (int it = 0; it < 8; ++it) {
      const double s0 = 0.5 - i, s1 = 0.5 + i, t0 = 0.5 - j, t1 = 0.5 + j;
      const double fx = s0*t0*x00 + s0*t1*x01 + s1*t0*x10 + s1*t1*x11 - qx;
      const double fy = s0*t0*y00 + s0*t1*y01 + s1*t0*y10 + s1*t1*y11 - qy;
      const double xi = t0*(x10 - x00) + t1*(x11 - x01);
      const double yi = t0*(y10 - y00) + t1*(y11 - y01);
      const double xj = s0*(x01 - x00) + s1*(x11 - x10);
      const double yj = s0*(y01 - y00) + s1*(y11 - y10);
      const double D = xi*yj - xj*yi;
      if (!(fabs(D) > 0.0)) {return false;}
      i -= (fx*yj - fy*xj)/D;
      j -= (xi*fy - yi*fx)/D;
    }
    oi = i;
    oj = j;
    return (fabs(i) < 4.0 && fabs(j) < 4.0);
  }
  // (affine through the first three corners)
  const double a1 = X[1] - X[0], b1 = Y[1] - Y[0], a2 = X[2] - X[0], b2 = Y[2] - Y[0];
  const double D = a1*b2 - a2*b1;
  if (!(fabs(D) > 1.0e-14*(a1*a1 + b1*b1 + a2*a2 + b2*b2))) {return false;}
  const double dx = qx - X[0], dy = qy - Y[0];
  const double u1 = (dx*b2 - dy*a2)/D, u2 = (a1*dy - b1*dx)/D;
  oi = I[0] + u1*(I[1] - I[0]) + u2*(I[2] - I[0]);
  oj = J[0] + u1*(J[1] - J[0]) + u2*(J[2] - J[0]);
  return true;
}

// q cut by the piece c
template <class T>
KOKKOS_INLINE_FUNCTION
void OvClip(OvPoly<T> &q, const OvPoly<T> &c) {
  const T z(0.0);
  for (int e = 0; e < 4 && q.n > 2; ++e) {
    OvPoly<T> o;
    o.n = 0;
    const OvPt<T> a = c.p[e], b = c.p[(e + 1) % 4];
    const T s0 = OvCross(a, b, q.p[0]);
    T su = s0;
    for (int i = 0; i < q.n; ++i) {
      const bool last = (i + 1 == q.n);
      const OvPt<T> &u = q.p[i], &v = q.p[last ? 0 : (i + 1)];
      const T sv = last ? s0 : OvCross(a, b, v);
      if (su >= z && o.n < 12) {o.p[o.n++] = u;}
      if ((su >= z) != (sv >= z) && o.n < 12) {
        const T t = su/(su - sv);
        o.p[o.n].x = u.x + t*(v.x - u.x);
        o.p[o.n++].y = u.y + t*(v.y - u.y);
      }
      su = sv;
    }
    q = o;
  }
  if (q.n < 3) {q.n = 0;}
}

// corner i of shell g on radius r; its piece t about o
KOKKOS_INLINE_FUNCTION
OvPt<ScDd> OvCor(const ScOvShell &g, const int i, const double r) {
  const double x = g.P(i,0)*r, y = g.P(i,1)*r;
  return {ScDd::Quick(x, Kokkos::fma(g.P(i,0), r, -x) + g.P(i,2)*r),
          ScDd::Quick(y, Kokkos::fma(g.P(i,1), r, -y) + g.P(i,3)*r)};
}

template <class T>
KOKKOS_INLINE_FUNCTION
void OvPiece(const ScOvShell &g, const int t, const double r, const OvPt<ScDd> &o,
             OvPoly<T> &q) {
  q.n = 4;
  for (int e = 0; e < 4; ++e) {
    const OvPt<ScDd> c = OvCor(g, g.pc(t,e), r);
    OvSet(c.x - o.x, q.p[e].x);
    OvSet(c.y - o.y, q.p[e].y);
  }
}

// piece s of g on radius r and piece t of h on radius q surely don't touch: one lies
// outside an edge of the other by more than rounding (cheap; most candidates end here)
KOKKOS_INLINE_FUNCTION
bool OvApart(const ScOvShell &g, const int s, const double r, const ScOvShell &h,
             const int t, const double q) {
  const double ox = g.P(g.pc(s,0),0)*r, oy = g.P(g.pc(s,0),1)*r;
  double x[2][4], y[2][4];
  for (int e = 0; e < 4; ++e) {
    x[0][e] = g.P(g.pc(s,e),0)*r - ox;
    y[0][e] = g.P(g.pc(s,e),1)*r - oy;
    x[1][e] = h.P(h.pc(t,e),0)*q - ox;
    y[1][e] = h.P(h.pc(t,e),1)*q - oy;
  }
  for (int a = 0; a < 2; ++a) {
    for (int e = 0; e < 4; ++e) {
      const int f = (e + 1) % 4;
      const double ex = x[a][f] - x[a][e], ey = y[a][f] - y[a][e];
      bool out = true;
      for (int v = 0; v < 4; ++v) {
        out = out && ex*(y[1-a][v] - y[a][e]) - ey*(x[1-a][v] - x[a][e]) < -1.0e-15;
      }
      if (out) {return true;}
    }
  }
  return false;
}

KOKKOS_INLINE_FUNCTION
int OvBin(const ScOvShell &g, const double x) {
  const int i = static_cast<int>(floor((x/1.0001 + 1.0)*0.5*g.nb));
  return (i < 0) ? 0 : ((i > g.nb - 1) ? (g.nb - 1) : i);
}

// cell c in the bins under it: counted in at, or listed in g.bl
KOKKOS_INLINE_FUNCTION
void OvPut(const ScOvShell &g, const DvceArray1D<int> &at, const int c, const bool put) {
  if (g.br(c) < 0 || g.ps(c+1) == g.ps(c)) {return;}
  for (int j = OvBin(g, g.bx(c,2)); j <= OvBin(g, g.bx(c,3)); ++j) {
    for (int i = OvBin(g, g.bx(c,0)); i <= OvBin(g, g.bx(c,1)); ++i) {
      const int h = (g.br(c)*g.nb + j)*g.nb + i, z = Kokkos::atomic_fetch_add(&at(h), 1);
      if (put) {g.bl(g.bs(h) + z) = c;}
    }
  }
}

// one reader's row: entries from row on, at most me, of U (2 x donor + 1 if turned) and W
template <class T>
struct OvRow {
  const DvceArray1D<int64_t> &U;
  const DvceArray2D<Real> &W;
  int row, me;
  int n = 0;
  bool full = false, edge = false;   // too many entries; a cell for ScDd
  T sum = T(0.0);
  bool sw = false;   // + the entries' reader-surface moments, W(k,3..6)
  int sq = 0;        // the sphere moments: the samples per reader edge (Sphere)

  KOKKOS_INLINE_FUNCTION
  void Put(const int k, const int u, const Real a, const Real x, const Real y,
           const Real *m = nullptr) const {
    U(k) = u;
    W(k,0) = a;
    W(k,1) = x;
    W(k,2) = y;
    for (int e = 0; sw && e < 4; ++e) {W(k,3+e) = m ? m[e] : 0.0;}
  }

  // cell c of gc on radius rc over g's cells of branch b on radius r, entries t; the
  // entries before n0 (of gu on radius ru) are taken away.  look: only for small cells
  KOKKOS_INLINE_FUNCTION
  void Over(const ScOvShell &gc, const ScOvShell &g, const ScOvShell &gu, const int c,
            const double rc, const int b, const double r, const double ru, const int t,
            const T &A, const int n0, const bool look) {
    const double q = rc/r, tol = 1.0e-12;
    const double x0 = gc.bx(c,0)*q - tol, x1 = gc.bx(c,1)*q + tol;
    const double y0 = gc.bx(c,2)*q - tol, y1 = gc.bx(c,3)*q + tol;
    const int i0 = OvBin(g, x0), i1 = OvBin(g, x1), j0 = OvBin(g, y0), j1 = OvBin(g, y1);
    const OvPt<ScDd> o = OvCor(gc, gc.pc(gc.ps(c),0), rc);
    for (int j = j0; j <= j1; ++j) {
      for (int i = i0; i <= i1; ++i) {
        const int h = (b*g.nb + j)*g.nb + i;
        for (int z = g.bs(h); z < g.bs(h+1); ++z) {
          const int u = g.bl(z);
          if (g.bx(u,0) > x1 || g.bx(u,1) < x0 || g.bx(u,2) > y1 || g.bx(u,3) < y0 ||
              i != Kokkos::max(OvBin(g, g.bx(u,0)), i0) ||     // (in its first bin only)
              j != Kokkos::max(OvBin(g, g.bx(u,2)), j0)) {continue;}
          if (sizeof(T) == sizeof(double) && g.S(u,0) < EDGE*g.cell) {
            edge = true;
            return;
          }
          if (look) {continue;}
          OvMom<T> s = {T(0.0), T(0.0), T(0.0)};
          // sw: the entry over the reader's surface (perp area times om): its area, index
          // offsets (by its donor facets' exact maps) and sphere chord
          const double ox = OvD(o.x), oy = OvD(o.y);
          double eA = 0.0, eI = 0.0, eJ = 0.0, eL = 0.0;
          bool eok = true;
          for (int a = gc.ps(c); a < gc.ps(c+1); ++a) {
            const double om = sw ? OvSurf(gc, a, rc) : 1.0;
            for (int f = g.ps(u); f < g.ps(u+1); ++f) {
              if (OvApart(gc, a, rc, g, f, r)) {continue;}
              OvPoly<T> Y, Z;
              OvPiece(gc, a, rc, o, Z);
              OvPiece(g, f, r, o, Y);
              OvClip(Z, Y);
              if (Z.n == 0) {continue;}
              OvAdd(s, Z, 1.0);
              double M[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
              if (sw) {eok = OvIndexMap(g, u, f, M) && eok;}
              auto addS = [&](const OvPoly<T> &P, const double sg) {
                OvMom<T> d = {T(0.0), T(0.0), T(0.0)};
                OvAdd(d, P, 1.0);
                const double ad = OvD(d.a);
                if (ad == 0.0) {return;}
                const double cx = (ox + OvD(d.x)/ad)/r, cy = (oy + OvD(d.y)/ad)/r;
                eA += sg*om*ad;
                eI += sg*om*ad*(M[0] + M[1]*cx + M[2]*cy);
                eJ += sg*om*ad*(M[3] + M[4]*cx + M[5]*cy);
                eL += sg*om*OvChordInt(P, ox, oy, rc, ru, t);
              };
              if (sw) {addS(Z, 1.0);}
              for (int e = 0; e < n0; ++e) {
                const int q0 = U(row+e)/2;
                for (int v = gu.ps(q0); v < gu.ps(q0+1); ++v) {
                  if (OvApart(g, f, r, gu, v, ru)) {continue;}
                  OvPoly<T> W = Z;
                  OvPiece(gu, v, ru, o, Y);
                  OvClip(W, Y);
                  OvAdd(s, W, -1.0);
                  if (sw) {addS(W, -1.0);}
                }
              }
            }
          }
          // (doubles: rounding, <= 1e-13 of any cell here; ScDd: 1e-16 of the smaller)
          const double small = (sizeof(T) == sizeof(double)) ? 3.0*g.cell*r*r :
                               fmin(OvD(A), g.S(u,0)*r*r);
          if (!(OvD(s.a) > 1.0e-16*small)) {continue;}
          if (n == me) {
            full = true;
            return;
          }
          // the moments about the donor's centroid, in its index steps
          const OvPt<ScDd> w = OvCor(g, g.pc(g.ps(u),0), r);
          T dx, dy;
          OvSet(o.x - w.x, dx);
          OvSet(o.y - w.y, dy);
          const Real X = OvD((s.x + s.a*(dx - T(r*g.S(u,1))))/(T(r)*A));
          const Real Y = OvD((s.y + s.a*(dy - T(r*g.S(u,2))))/(T(r)*A));
          const T f = s.a/A;
          sum = sum + f;
          int k = row + n++;
          for (; k > row + n0 && U(k-1)/2 > u; --k) {   // (sums by cell)
            U(k) = U(k-1);
            for (int e = 0; e < (sw ? 7 : 3); ++e) {W(k,e) = W(k-1,e);}
          }
          // (sw, a cell without a map: the offsets of its linear map at the centroid)
          const Real fx = g.fr(u,0)*X + g.fr(u,1)*Y, fy = g.fr(u,2)*X + g.fr(u,3)*Y;
          const bool hs = eA > 0.0, mp = hs && eok;
          const Real mo[4] = {hs ? eA/OvD(A) : OvD(f),
                              mp ? eI/eA : ((OvD(f) > 0.0) ? fx/OvD(f) : 0.0),
                              mp ? eJ/eA : ((OvD(f) > 0.0) ? fy/OvD(f) : 0.0),
                              hs ? eL/eA : 0.0};
          Put(k, 2*u + t, OvD(f), fx, fy, mo);
        }
      }
    }
  }

  // the sphere moments (sq > 0, a mixed row of the outward pass; see below): the entries'
  // moments W(k,3..6) by quadrature on the true spheres.  The reader cell c of gc (radius
  // rc) sampled sq x sq per piece (bilinear in its corners on the sphere, the surface
  // element as weight), each point carried along -n onto the donor sphere ru (direct) or
  // across its own shell (turned), its donor found by the cell edges' great circles among
  // the row's entries (else the nearest of its kind), its index offsets by OvSphIndex,
  // its chord exact.  A: the reader's perp area (the scale of W(k,3), as Over's)
  KOKKOS_INLINE_FUNCTION
  void Sphere(const ScOvShell &gc, const ScOvShell &gu, const int c, const double rc,
              const double ru, const double A, const bool lim) const {
    // (also a pure row of turned light, or one with a donor without a map (g.fr = 0, a
    // limb cell: Over's moments would read its value without slopes), or a pure direct
    // row of a reader within a cell width of the limb (lim): a mixed reader between two
    // lattice ratios blends it with the other ratio's mixed row, and Over's moments there
    // left the nearly direct mixed readers first order)
    bool h1 = false, nm = false;
    for (int k = row; k < row + n; ++k) {
      const int t = static_cast<int>(U(k) % 2), u = static_cast<int>(U(k)/2);
      const ScOvShell &g = t ? gc : gu;
      h1 = h1 || (t == 1);
      nm = nm || (g.fr(u,0) == 0.0 && g.fr(u,1) == 0.0);
    }
    if (!(h1 || nm || lim) || !(A > 0.0)) {return;}
    for (int k = row; k < row + n; ++k) {
      for (int e = 3; e < 7; ++e) {W(k,e) = 0.0;}
    }
    const double ds = 1.0/sq;
    for (int a = gc.ps(c); a < gc.ps(c+1); ++a) {
      double C[4][3];
      for (int e = 0; e < 4; ++e) {OvLift(gc, gc.pc(a,e), 1.0, C[e]);}
      for (int is = 0; is < sq; ++is) {
        for (int js = 0; js < sq; ++js) {
          const double s = (is + 0.5)*ds, t = (js + 0.5)*ds;
          double B[3], Bs[3], Bt[3];
          for (int e = 0; e < 3; ++e) {
            B[e] = (1.0 - s)*(1.0 - t)*C[0][e] + s*(1.0 - t)*C[1][e] + s*t*C[2][e] +
                   (1.0 - s)*t*C[3][e];
            Bs[e] = (1.0 - t)*(C[1][e] - C[0][e]) + t*(C[2][e] - C[3][e]);
            Bt[e] = (1.0 - s)*(C[3][e] - C[0][e]) + s*(C[2][e] - C[1][e]);
          }
          const double bn = sqrt(B[0]*B[0] + B[1]*B[1] + B[2]*B[2]);
          if (!(bn > 0.0)) {continue;}
          double X[3];
          for (int e = 0; e < 3; ++e) {X[e] = B[e]/bn;}
          const double xs = X[0]*Bs[0] + X[1]*Bs[1] + X[2]*Bs[2];
          const double xt = X[0]*Bt[0] + X[1]*Bt[1] + X[2]*Bt[2];
          double Ts[3], Tt[3];
          for (int e = 0; e < 3; ++e) {
            Ts[e] = Bs[e] - xs*X[e];
            Tt[e] = Bt[e] - xt*X[e];
          }
          const double cx = Ts[1]*Tt[2] - Ts[2]*Tt[1], cy = Ts[2]*Tt[0] - Ts[0]*Tt[2],
                       cz = Ts[0]*Tt[1] - Ts[1]*Tt[0];
          const double w = sqrt(cx*cx + cy*cy + cz*cz)/(bn*bn)*rc*rc*ds*ds;
          if (!(w > 0.0) || X[2] <= 0.0) {continue;}
          const double px = rc*X[0], py = rc*X[1], p2 = px*px + py*py, zr = rc*X[2];
          const int ty = (p2 < ru*ru) ? 0 : 1;
          const double rq = ty ? rc : ru;
          const double Q[3] = {px/rq, py/rq,
                               ty ? -zr/rc : sqrt(fmax(ru*ru - p2, 0.0))/ru};
          const double L = ty ? 2.0*zr : zr - sqrt(fmax(ru*ru - p2, 0.0));
          const ScOvShell &g = ty ? gc : gu;
          const double sd = ty ? -1.0 : 1.0;
          int hit = -1;
          double best = 1.0e300;
          for (int k = row; k < row + n && hit < 0; ++k) {
            if (U(k) % 2 != ty) {continue;}
            if (OvInSph(g, static_cast<int>(U(k)/2), sd, Q)) {hit = k;}
          }
          // (outside every entry's cell: the nearest centroid of its kind)
          if (hit < 0) {
            int nb = -1;
            for (int k = row; k < row + n; ++k) {
              if (U(k) % 2 != ty) {continue;}
              const int u = static_cast<int>(U(k)/2), q0 = g.pc(g.ps(u),0);
              double M[3] = {g.P(q0,0) + g.S(u,1), g.P(q0,1) + g.S(u,2), 0.0};
              M[2] = sd*sqrt(fmax(1.0 - M[0]*M[0] - M[1]*M[1], 0.0));
              const double d2 = (M[0] - Q[0])*(M[0] - Q[0]) +
                                (M[1] - Q[1])*(M[1] - Q[1]) +
                                (M[2] - Q[2])*(M[2] - Q[2]);
              if (d2 < best) {
                best = d2;
                nb = k;
              }
            }
            hit = nb;
          }
          if (hit < 0) {continue;}
          double oi, oj;
          OvSphIndex(g, static_cast<int>(U(hit)/2), sd, Q, oi, oj);
          if (g.pu.extent_int(0) > 0) {   // (sp: within the donor cell, as its slopes
            oi = fmin(fmax(oi, -0.5), 0.5);   // limit it: no value below its range)
            oj = fmin(fmax(oj, -0.5), 0.5);
          }
          W(hit,3) += w;
          W(hit,4) += w*oi;
          W(hit,5) += w*oj;
          W(hit,6) += w*L;
        }
      }
    }
    for (int k = row; k < row + n; ++k) {
      const double a = W(k,3);
      W(k,4) = (a > 0.0) ? W(k,4)/a : 0.0;
      W(k,5) = (a > 0.0) ? W(k,5)/a : 0.0;
      W(k,6) = (a > 0.0) ? W(k,6)/a : 0.0;
      W(k,3) = a/A;
    }
  }

  // reader c of pass p at the ratio l; false: to be made with ScDd
  KOKKOS_INLINE_FUNCTION
  bool Make(const ScOvShell &gc, const ScOvShell &gu, const int c, const int p,
            const double l, const double rim) {
    constexpr bool dbl = (sizeof(T) == sizeof(double));
    if (l == 1.0) {   // (the same shell: every cell from itself)
      Put(row, 2*c, 1.0, 0.0, 0.0);
      n = 1;
      sum = T(1.0);
      return true;
    }
    if (dbl && gc.S(c,0) < EDGE*gc.cell) {return false;}
    const double rc = p ? l : 1.0, ru = p ? 1.0 : l;
    const OvPt<ScDd> o = OvCor(gc, gc.pc(gc.ps(c),0), rc);
    OvMom<T> m = {T(0.0), T(0.0), T(0.0)};
    for (int a = gc.ps(c); a < gc.ps(c+1); ++a) {
      OvPoly<T> X;
      OvPiece(gc, a, rc, o, X);
      OvAdd(m, X, 1.0);
    }
    Over(gc, gu, gu, c, rc, p, ru, ru, 0, m.a, 0, false);
    double far = 0.0;   // (the reader's farthest corner from the axis, squared)
    const bool sph = sw && sq > 0 && p == 1 && !edge && !full;
    for (int a = gc.ps(c); (rim > 0.0 || sph) && a < gc.ps(c+1); ++a) {
      for (int e = 0; e < 4; ++e) {
        const double x = gc.P(gc.pc(a,e),0), y = gc.P(gc.pc(a,e),1);
        far = fmax(far, (x*x + y*y)*rc*rc);
      }
    }
    if (p == 1 && !edge && !full && far >= rim*ru*ru) {
      const bool rest = (OvD(T(1.0) - sum) > (dbl ? 1.0e-14 : 1.0e-26));
      if (rest || dbl) {Over(gc, gc, gu, c, rc, 0, rc, ru, 1, m.a, n, !rest);}
    }
    if (sph) {
      const double wl = ru*(1.0 - sqrt(gc.cell));   // (one cell width inside the limb)
      Sphere(gc, gu, c, rc, ru, OvD(m.a), far >= wl*wl);
    }
    return !dbl || full || (!edge && fabs(OvD(sum) - 1.0) <= COVER);
  }
};

// a made row (unit: scaled to the sum 1), its donors now by position; its entries, or < 0
template <class T>
KOKKOS_INLINE_FUNCTION
int OvKeep(const OvRow<T> &r, const DvceArray1D<int> &mu, const DvceArray1D<int> &mc,
           const int nx, const int n, const int d, const bool unit, Real &cov) {
  if (r.full) {return -2;}
  cov = fmax(cov, fabs(OvD(r.sum - T(1.0))));
  Real s = 0.0;
  for (int i = r.row; i < r.row + r.n; ++i) {s += r.W(i,0);}
  if (!unit) {s = 1.0;}
  for (int i = r.row; i < r.row + r.n; ++i) {
    const int t = r.U(i) % 2, x = t ? mc(r.U(i)/2) : mu(r.U(i)/2);
    if (x < 0) {return -3;}
    r.U(i) = (static_cast<int64_t>(t)*nx + x)*n + d;
    for (int z = 0; z < 3; ++z) {r.W(i,z) /= s;}
  }
  return r.n;
}
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void ScOvShell::Finish
//! \brief areas, centroids, boxes, the slopes' maps and the bins

void ScOvShell::Finish() {
  ScOvShell g = *this;
  ScOvFit(g.S, nc, 3);
  ScOvFit(g.bx, nc, 4);
  const int nc_ = nc;
  int nfl = 0, nkp = 0;   // (slopes dropped: map of the wrong sign; narrowed by kap)
  Kokkos::parallel_reduce("vet_ov_cells", Kokkos::RangePolicy<>(DevExeSpace(), 0, nc_),
  KOKKOS_LAMBDA(const int c, int &nf, int &nk) {
    OvMom<ScDd> m = {ScDd(0.0), ScDd(0.0), ScDd(0.0)};
    Real b[4] = {9.0, -9.0, 9.0, -9.0};
    const int t0 = g.ps(c), t1 = g.ps(c+1);
    if (g.br(c) < 0 || t1 == t0) {
      for (int e = 0; e < 4; ++e) {g.fr(c,e) = 0.0;}
      for (int e = 0; e < 3; ++e) {g.S(c,e) = 0.0;}
      return;
    }
    const OvPt<ScDd> o = OvCor(g, g.pc(t0,0), 1.0);
    for (int t = t0; t < t1; ++t) {
      OvPoly<ScDd> X;
      OvPiece(g, t, 1.0, o, X);
      OvAdd(m, X, 1.0);
      for (int e = 0; e < 4; ++e) {
        const Real x = g.P(g.pc(t,e),0), y = g.P(g.pc(t,e),1);
        b[0] = fmin(b[0], x);
        b[1] = fmax(b[1], x);
        b[2] = fmin(b[2], y);
        b[3] = fmax(b[3], y);
      }
    }
    g.S(c,0) = OvD(m.a);
    g.S(c,1) = OvD(m.x/m.a);
    g.S(c,2) = OvD(m.y/m.a);
    for (int e = 0; e < 4; ++e) {g.bx(c,e) = b[e];}
    // I = I_c + s.fr.(x - centroid), s the two limited differences; the steps widened so
    // that the cell lies within half a step (no new extremum)
    const Real jx = g.fr(c,0), jy = g.fr(c,1), kx = g.fr(c,2), ky = g.fr(c,3);
    const Real D = jx*ky - jy*kx;
    Real kap = 1.0;
    const bool ok = (g.br(c) == 0) ? (D < 0.0) : (D > 0.0);
    for (int t = t0; ok && t < t1; ++t) {
      OvPoly<double> X;
      OvPiece(g, t, 1.0, o, X);
      for (int e = 0; e < 4; ++e) {
        const Real x = X.p[e].x - g.S(c,1), y = X.p[e].y - g.S(c,2);
        kap = fmax(kap, 2.0*fmax(fabs((ky*x - kx*y)/D), fabs((jx*y - jy*x)/D)));
      }
    }
    g.fr(c,0) = ok ? ky/(D*kap) : 0.0;
    g.fr(c,1) = ok ? -kx/(D*kap) : 0.0;
    g.fr(c,2) = ok ? -jy/(D*kap) : 0.0;
    g.fr(c,3) = ok ? jx/(D*kap) : 0.0;
    nf += !ok;
    nk += (kap > 1.01);
  }, Kokkos::Sum<int>(nfl), Kokkos::Sum<int>(nkp));
  g.nb = std::min(1024, std::max(8, static_cast<int>(2.0/sqrt(g.cell))));
  const int nt = 2*g.nb*g.nb;
  ScOvFit(g.bs, nt + 1);
  ScOvFit(g.at, nt);
  Kokkos::deep_copy(g.at, 0);
  auto at = g.at;
  auto bs_ = g.bs;
  Kokkos::parallel_for("vet_ov_bin", Kokkos::RangePolicy<>(DevExeSpace(), 0, nc_),
  KOKKOS_LAMBDA(const int c) {OvPut(g, at, c, false);});
  int tot = 0;
  Kokkos::parallel_scan("vet_ov_bins", Kokkos::RangePolicy<>(DevExeSpace(), 0, nt + 1),
  KOKKOS_LAMBDA(const int h, int &s, const bool fin) {
    if (fin) {bs_(h) = s;}
    s += (h < nt) ? at(h) : 0;
  }, tot);
  Kokkos::deep_copy(at, 0);
  ScOvFit(g.bl, tot + tot/8 + 1);   // (grows with the angle)
  const ScOvShell q = g;
  Kokkos::parallel_for("vet_ov_list", Kokkos::RangePolicy<>(DevExeSpace(), 0, nc_),
  KOKKOS_LAMBDA(const int c) {OvPut(q, at, c, true);});
  // (by cell: the same sums on every layout)
  Kokkos::parallel_for("vet_ov_sort", Kokkos::RangePolicy<>(DevExeSpace(), 0, nt),
  KOKKOS_LAMBDA(const int h) {
    for (int i = q.bs(h) + 1; i < q.bs(h+1); ++i) {
      const int c = q.bl(i);
      int j = i;
      for (; j > q.bs(h) && q.bl(j-1) > c; --j) {q.bl(j) = q.bl(j-1);}
      q.bl(j) = c;
    }
  });
  DevExeSpace().fence();
  *this = q;
  nflat = nfl;
  nkap = nkp;
}

//----------------------------------------------------------------------------------------
//! \fn bool ScOvBuild::Rows
//! \brief the rows x0 .. x0 + nw - 1 (table, reader), with room for me entries each;
//! false if one needs more

bool ScOvBuild::Rows(const ScOvShell &gc, const ScOvShell &gu, const DvceArray1D<int> &rd,
                     const int p, const int d, const int r0, const int x0, const int nw,
                     const DvceArray1D<int> &mu, const DvceArray1D<int> &mc,
                     const int me) {
  const int nr = rd.extent_int(0), n_ = n, nx_ = nx, nc1_ = nc1;
  ScOvFit(ct, nw);
  ScOvFit(so, nw);
  ScOvFit(ls, nw);
  ScOvFit(uo, nw*me);
  const int wc_ = wc = sw ? 7 : 3;
  ScOvFit(wo, nw*me, wc_);
  const auto ct_ = ct, so_ = so, ls_ = ls, ka_ = ka, st_ = st0, pos_ = pos;
  const auto uo_ = uo;
  const auto wo_ = wo;
  const double rim_ = rim;
  const bool sw_ = sw;
  const int sq_ = sq;
  const auto lm_ = lm;
  // ct: a row's entries, or -1: to be made with ScDd, -2: too long, -3: a donor is not at
  // hand
  Real c1 = 0.0, c2 = 0.0;
  Kokkos::parallel_reduce("vet_ov_row", Kokkos::RangePolicy<>(DevExeSpace(), 0, nw),
  KOKKOS_LAMBDA(const int y, Real &v) {
    const int x = x0 + y, c = rd(x % nr);
    ct_(y) = 0;
    if (c < 0 || gc.br(c) != p) {return;}
    OvRow<double> r{uo_, wo_, y*me, me};
    r.sw = sw_;
    r.sq = sq_;
    ct_(y) = r.Make(gc, gu, c, p, lm_(x/nr), rim_) ?
             OvKeep(r, mu, mc, nx_, n_, d, rim_ == 0.0, v) : -1;
  }, Kokkos::Max<Real>(c1));
  int nf = 0;
  Kokkos::parallel_scan("vet_ov_fine", Kokkos::RangePolicy<>(DevExeSpace(), 0, nw),
  KOKKOS_LAMBDA(const int y, int &s, const bool fin) {
    if (ct_(y) != -1) {return;}
    if (fin) {ls_(s) = y;}
    ++s;
  }, nf);
  if (nf > 0) {
    Kokkos::parallel_reduce("vet_ov_row2", Kokkos::RangePolicy<>(DevExeSpace(), 0, nf),
    KOKKOS_LAMBDA(const int l, Real &v) {
      const int y = ls_(l), x = x0 + y;
      OvRow<ScDd> r{uo_, wo_, y*me, me};
      r.sw = sw_;
      r.sq = sq_;
    r.sq = sq_;
      r.Make(gc, gu, rd(x % nr), p, lm_(x/nr), rim_);
      ct_(y) = OvKeep(r, mu, mc, nx_, n_, d, rim_ == 0.0, v);
    }, Kokkos::Max<Real>(c2));
  }
  int low = 0, top = 0, nz = 0, sum = 0;
  Kokkos::parallel_reduce("vet_ov_ends", Kokkos::RangePolicy<>(DevExeSpace(), 0, nw),
  KOKKOS_LAMBDA(const int y, int &a, int &b, int &z) {
    a = Kokkos::min(a, ct_(y));
    b = Kokkos::max(b, ct_(y));
    z += (ct_(y) > 0);
  }, Kokkos::Min<int>(low), Kokkos::Max<int>(top), nz);
  if (low == -2) {return false;}
  if (low == -3) {
    ScFatal("ray_foot: a donor or a cell of its slopes is beyond the band: the swept "
            "shells nearest the inner wall are too far apart for the lateral cells (more "
            "cells along x1, a larger x1min, fewer lateral cells; on the cubed "
            "sphere also larger MeshBlocks)");
  }
  Kokkos::parallel_scan("vet_ov_start", Kokkos::RangePolicy<>(DevExeSpace(), 0, nw),
  KOKKOS_LAMBDA(const int y, int &s, const bool fin) {
    if (fin) {so_(y) = s;}
    s += ct_(y);
  }, sum);
  if (ne + sum >= (int64_t{1} << 31)) {
    ScFatal("ray_foot: more than 2^31 entries on a rank");
  }
  if (ne + sum > of0.extent_int(0)) {   // (about 4.2 entries per row, half of the rows)
    const int64_t m = std::max(ne + sum + (ne + sum)/4,
                               static_cast<int64_t>(ne > 0 ? 0.0 : 2.3*fill*nk*nc1));
    const int m1 = static_cast<int>(std::min<int64_t>(m, (int64_t{1} << 31) - 1));
    Kokkos::resize(Kokkos::WithoutInitializing, of0, m1);
    Kokkos::resize(Kokkos::WithoutInitializing, w0, m1, wc_);
  }
  const int e0 = static_cast<int>(ne);
  const auto of_ = of0;
  const auto w_ = w0;
  Kokkos::parallel_for("vet_ov_pack", Kokkos::RangePolicy<>(DevExeSpace(), 0, nw),
  KOKKOS_LAMBDA(const int y) {
    if (ct_(y) == 0) {return;}
    const int x = x0 + y, s = e0 + so_(y);
    const int c = ka_(x/nr)*nc1_ + (r0 + x % nr)*n_ + d;
    st_(c) = ct_(y);
    pos_(c) = s;
    for (int e = 0; e < ct_(y); ++e) {
      of_(s+e) = uo_(y*me + e);
      for (int z = 0; z < wc_; ++z) {w_(s+e,z) = wo_(y*me + e,z);}
    }
  });
  ne += sum;
  rows += nz;
  fine += nf;
  longest = std::max(longest, top);
  worst = fmax(worst, fmax(c1, c2));
  return true;
}

//----------------------------------------------------------------------------------------
//! \fn void ScOvBuild::Tables
//! \brief the tables of the next readers

void ScOvBuild::Tables(const std::vector<int> &k, const std::vector<double> &lam) {
  nl = static_cast<int>(k.size());
  ka = DvceArray1D<int>("vet_ov_ka", nl);
  lm = DvceArray1D<Real>("vet_ov_lm", nl);
  auto kh = Kokkos::create_mirror_view(ka);
  auto lh = Kokkos::create_mirror_view(lm);
  for (int a = 0; a < nl; ++a) {
    kh(a) = k[a];
    lh(a) = lam[a];
  }
  Kokkos::deep_copy(ka, kh);
  Kokkos::deep_copy(lm, lh);
}

//----------------------------------------------------------------------------------------
//! \fn void ScOvBuild::Add
//! \brief one direction's rows of one block

void ScOvBuild::Add(const ScOvShell &gc, const ScOvShell &gu, const DvceArray1D<int> &rd,
                    const int p, const int d, const int r0, const DvceArray1D<int> &mu,
                    const DvceArray1D<int> &mc) {
  const int nt = nl*rd.extent_int(0), mx = 1 << 16;
  for (int x0 = 0; x0 < nt; x0 += mx) {
    const int nw = std::min(nt - x0, mx);
    if (Rows(gc, gu, rd, p, d, r0, x0, nw, mu, mc, 64)) {continue;}
    // (a cell at a pole can have a ring of donors and more)
    for (int y = 0; y < nw; y += mx/16) {
      int me = 320;
      while (!Rows(gc, gu, rd, p, d, r0, x0 + y, std::min(nw - y, mx/16), mu, mc, me)) {
        me *= 4;
        if (me > 20480) {ScFatal("ray_foot: a cell has more than 20480 donors");}
      }
    }
  }
  DevExeSpace().fence();
}

//----------------------------------------------------------------------------------------
//! \fn void ScOvBuild::End
//! \brief the rows in the order of their codes; the builder's arrays are given up

void ScOvBuild::End(DvceArray1D<int> &st, DvceArray1D<int> &of, DvceArray2D<Real> &w,
                    DvceArray1D<int64_t> &dl, int nd[2]) {
  const int nt = nk*nc1, ne_ = static_cast<int>(ne);
  const int64_t half = static_cast<int64_t>(nx)*n;
  ct = ls = so = DvceArray1D<int>();
  uo = DvceArray1D<int64_t>();
  wo = DvceArray2D<Real>();
  const auto pos_ = pos, st_ = st0;
  const auto of_ = of0;
  const auto w_ = w0;
  DvceArray1D<int> id("vet_ov_id", 2*half + 1);
  Kokkos::parallel_for("vet_ov_read", Kokkos::RangePolicy<>(DevExeSpace(), 0, ne_),
  KOKKOS_LAMBDA(const int e) {Kokkos::atomic_store(&id(of_(e)), 1);});
  int tot = 0;
  Kokkos::parallel_scan("vet_ov_ids", Kokkos::RangePolicy<Kokkos::IndexType<int64_t>>(
                        DevExeSpace(), 0, 2*half + 1),
  KOKKOS_LAMBDA(const int64_t c, int &s, const bool fin) {
    const int k = id(c);
    if (fin) {id(c) = s;}
    s += k;
  }, tot);
  int all = 0;
  Kokkos::parallel_scan("vet_ov_codes", Kokkos::RangePolicy<>(DevExeSpace(), 0, nt + 1),
  KOKKOS_LAMBDA(const int c, int &s, const bool fin) {
    const int k = st_(c);
    if (fin) {st_(c) = s;}
    s += k;
  }, all);
  of = DvceArray1D<int>("vet_ov_of", std::max(ne_, 1));
  auto ofn = of;
  Kokkos::parallel_for("vet_ov_order", Kokkos::RangePolicy<>(DevExeSpace(), 0, nt),
  KOKKOS_LAMBDA(const int c) {
    for (int e = st_(c); e < st_(c+1); ++e) {ofn(e) = id(of_(pos_(c) + e - st_(c)));}
  });
  const int wc_ = wc;
  w = DvceArray2D<Real>("vet_ov_w", std::max(ne_, 1), wc_);
  auto wn = w;
  Kokkos::parallel_for("vet_ov_order_w", Kokkos::RangePolicy<>(DevExeSpace(), 0, nt),
  KOKKOS_LAMBDA(const int c) {
    for (int e = st_(c); e < st_(c+1); ++e) {
      for (int z = 0; z < wc_; ++z) {wn(e,z) = w_(pos_(c) + e - st_(c),z);}
    }
  });
  dl = DvceArray1D<int64_t>("vet_ov_dl", std::max(tot, 1));
  auto dl_ = dl;
  Kokkos::parallel_for("vet_ov_donors", Kokkos::RangePolicy<Kokkos::IndexType<int64_t>>(
                       DevExeSpace(), 0, 2*half),
  KOKKOS_LAMBDA(const int64_t c) {
    if (id(c+1) > id(c)) {dl_(id(c)) = c % half;}
  });
  DevExeSpace().fence();
  st = st0;
  Kokkos::deep_copy(nd[0], Kokkos::subview(id, half));
  nd[1] = tot - nd[0];
  st0 = pos = DvceArray1D<int>();
  of0 = DvceArray1D<int64_t>();
  w0 = DvceArray2D<Real>();
}
}  // namespace radvet
