#ifndef RAD_VET_CLOSURE_RAYS_SC_FVC_GEO_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_FVC_GEO_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_fvc_geo.hpp
//! \brief the exact-crossing walk's cell geometry (ray_fvc, design note
//! l3_1220/o2/DESIGN_walk.md sections 0, 3): a cell's six exact outward vector areas
//! a_f = int_f dA (the integral of n.dA over face f for a fixed direction n is n.a_f),
//! closed in every geometry, so sum_f a_f = 0 to round-off:
//!  - Cartesian: planes;
//!  - spherical polar: r spheres, theta cones, phi half planes (closed forms, as
//!    FaceVector in rad_vet_moments.hpp);
//!  - cubed sphere: r spheres and lateral planes through the origin (great-circle planes
//!    of the gnomonic face lines, as CsGeometry: a lateral face is the annular sector
//!    (r2^2 - r1^2) th / 2 along its plane's normal, th the angle between its edge
//!    points; the r faces close the cone, r^2 times minus half the sum of th n_out).
//! From the projections p_f = n.a_f: the tube A = sum of the inflow |p_f| (p_f < 0),
//! equal to the outflow sum (closed cell), the length L = V/A and the inflow / outflow
//! face fractions.  A face of zero area (a pole's theta cone, a degenerate axis face)
//! projects to 0.  Face order: 0, 1 the low / high x1 face, 2, 3 x2, 4, 5 x3.  Theta
//! mirror / vacuum walls are carried as a flag mask (FvcCell::wall, bit f), set by the
//! caller (FvcSpWalls); the geometry itself is that of the face.  Cubed sphere: the
//! box cell's (entry, exit) face sub-tubes come in closed form from FvcBoxPairs; the
//! seam map FvcCsAcross gives, for a lateral face of a panel-edge cell, the neighbour
//! cell (panel, indices), its face, and whether the along-seam index runs reversed.
//!
//! Header only, KOKKOS_INLINE_FUNCTIONs, no state; host unit test
//! tests/vet_clean/unit/fvc_geo.cpp (closure, Monte Carlo line counts, seam map).

#include <math.h>

#include "athena.hpp"
#include "coordinates/cubed_sphere.hpp"

namespace radvet {

//! a cell's six outward vector areas, its volume and wall flags (bit f: face f a theta
//! mirror / vacuum wall)
struct FvcCell {
  Real a[6][3];
  Real vol = 0.0;
  int wall = 0;
};

//----------------------------------------------------------------------------------------
//! \fn FvcCellCart
//! \brief a Cartesian cell of widths d1, d2, d3

KOKKOS_INLINE_FUNCTION
void FvcCellCart(const Real d1, const Real d2, const Real d3, FvcCell &c) {
  const Real ar[3] = {d2*d3, d1*d3, d1*d2};
  for (int f = 0; f < 6; ++f) {
    for (int q = 0; q < 3; ++q) {
      c.a[f][q] = (q == f/2) ? ((f & 1) ? ar[q] : -ar[q]) : 0.0;
    }
  }
  c.vol = d1*d2*d3;
  c.wall = 0;
}

//----------------------------------------------------------------------------------------
//! \fn FvcCellSp
//! \brief a spherical-polar cell r1..r2, theta t1..t2, phi p1..p2 (radians)

KOKKOS_INLINE_FUNCTION
void FvcCellSp(const Real r1, const Real r2, const Real t1, const Real t2,
               const Real p1, const Real p2, FvcCell &c) {
  const Real hr = 0.5*(r2*r2 - r1*r1), dt = t2 - t1, dp = p2 - p1;
  const Real sp1 = sin(p1), cp1 = cos(p1), sp2 = sin(p2), cp2 = cos(p2);
  // r sphere at R (+r_hat): R^2 (s2 (sin p2 - sin p1), s2 (cos p1 - cos p2),
  // (sin^2 t2 - sin^2 t1)/2 dp), s2 = int sin^2 theta dtheta
  const Real s2 = 0.5*dt - 0.25*(sin(2.0*t2) - sin(2.0*t1));
  const Real sz = 0.5*(sin(t2)*sin(t2) - sin(t1)*sin(t1))*dp;
  const Real ur[3] = {s2*(sp2 - sp1), s2*(cp1 - cp2), sz};
  // theta cone at t (+theta_hat): hr sin t (cos t (sin p2 - sin p1),
  // cos t (cos p1 - cos p2), -sin t dp)
  auto cone = [&](const Real t, Real v[3]) {
    const Real st = sin(t), ct = cos(t);
    v[0] = hr*st*ct*(sp2 - sp1);
    v[1] = hr*st*ct*(cp1 - cp2);
    v[2] = -hr*st*st*dp;
  };
  Real v1[3], v2[3];
  cone(t1, v1);
  cone(t2, v2);
  for (int q = 0; q < 3; ++q) {
    c.a[0][q] = -r1*r1*ur[q];
    c.a[1][q] = r2*r2*ur[q];
    c.a[2][q] = -v1[q];
    c.a[3][q] = v2[q];
  }
  // phi half plane at p (+phi_hat): hr dt (-sin p, cos p, 0)
  c.a[4][0] = hr*dt*sp1;
  c.a[4][1] = -hr*dt*cp1;
  c.a[4][2] = 0.0;
  c.a[5][0] = -hr*dt*sp2;
  c.a[5][1] = hr*dt*cp2;
  c.a[5][2] = 0.0;
  c.vol = (r2*r2*r2 - r1*r1*r1)/3.0*(cos(t1) - cos(t2))*dp;
  c.wall = 0;
}

//! theta walls of a spherical-polar cell: bit 2 (3) where its low (high) theta face lies
//! on the mesh's theta boundary tmin (tmax) and that boundary is a wall (mirror or vacuum)
KOKKOS_INLINE_FUNCTION
int FvcSpWalls(const bool lo, const bool hi, const bool wall) {
  return wall ? ((lo ? 4 : 0) | (hi ? 8 : 0)) : 0;
}

//----------------------------------------------------------------------------------------
//! \fn FvcCsPoint
//! \brief the cube point a x + b y + n of panel p at gnomonic tangents (x, y)

KOKKOS_INLINE_FUNCTION
void FvcCsPoint(const int p, const Real x, const Real y, Real q[3]) {
  Real a[3], b[3], n[3];
  cubed_sphere::PanelFrame(p, a, b, n);
  for (int c = 0; c < 3; ++c) {q[c] = a[c]*x + b[c]*y + n[c];}
}

//! the gnomonic tangent of face s of np per panel edge (0 .. np): exactly +-1 at the
//! panel's edges, as CsGeometry's tq
KOKKOS_INLINE_FUNCTION
Real FvcCsTan(const int s, const int np) {
  const int u = 2*s - np;
  return (u == np || u == -np) ? static_cast<Real>(u/np)
                               : tan(0.25*M_PI*static_cast<Real>(u)/np);
}

//----------------------------------------------------------------------------------------
//! \fn FvcCellCs
//! \brief a cubed-sphere cell of panel p, r1..r2, between the x2 face lines x = x0, x1
//! and the x3 face lines y = y0, y1 (gnomonic tangents, FvcCsTan)

KOKKOS_INLINE_FUNCTION
void FvcCellCs(const int p, const Real r1, const Real r2, const Real x0, const Real x1,
               const Real y0, const Real y1, FvcCell &c) {
  const Real al = 0.5*(r2*r2 - r1*r1);
  Real ctr[3];
  FvcCsPoint(p, 0.5*(x0 + x1), 0.5*(y0 + y1), ctr);
  // lateral face f: the plane through the origin and its edge points P, P'; its
  // sector's angle th and outward unit normal (away from the cell's centre ray)
  Real sv[3] = {0.0, 0.0, 0.0};
  for (int f = 2; f < 6; ++f) {
    Real P[3], Q[3];
    if (f < 4) {
      const Real x = (f == 2) ? x0 : x1;
      FvcCsPoint(p, x, y0, P);
      FvcCsPoint(p, x, y1, Q);
    } else {
      const Real y = (f == 4) ? y0 : y1;
      FvcCsPoint(p, x0, y, P);
      FvcCsPoint(p, x1, y, Q);
    }
    Real nv[3] = {P[1]*Q[2] - P[2]*Q[1], P[2]*Q[0] - P[0]*Q[2], P[0]*Q[1] - P[1]*Q[0]};
    const Real s = sqrt(nv[0]*nv[0] + nv[1]*nv[1] + nv[2]*nv[2]);
    const Real th = atan2(s, P[0]*Q[0] + P[1]*Q[1] + P[2]*Q[2]);
    const Real o = nv[0]*ctr[0] + nv[1]*ctr[1] + nv[2]*ctr[2];
    const Real g = (s > 0.0) ? ((o > 0.0) ? -1.0 : 1.0)/s : 0.0;
    for (int q = 0; q < 3; ++q) {
      const Real u = g*nv[q];
      c.a[f][q] = al*th*u;
      sv[q] -= 0.5*th*u;
    }
  }
  // r faces: the cone's closure, r^2 times the vector solid angle sv
  for (int q = 0; q < 3; ++q) {
    c.a[0][q] = -r1*r1*sv[q];
    c.a[1][q] = r2*r2*sv[q];
  }
  // volume: the gnomonic cell's solid angle, F(x, y) = atan(x y / sqrt(1 + x^2 + y^2))
  auto F = [](const Real x, const Real y) {return atan(x*y/sqrt(1.0 + x*x + y*y));};
  const Real om = F(x1, y1) - F(x0, y1) - F(x1, y0) + F(x0, y0);
  c.vol = (r2*r2*r2 - r1*r1*r1)/3.0*om;
  c.wall = 0;
}

//----------------------------------------------------------------------------------------
//! \fn FvcFaceProj
//! \brief the exact integral of n.dA over each face: p_f = n.a_f (n need not be unit)

KOKKOS_INLINE_FUNCTION
void FvcFaceProj(const FvcCell &c, const Real n[3], Real p[6]) {
  for (int f = 0; f < 6; ++f) {p[f] = n[0]*c.a[f][0] + n[1]*c.a[f][1] + n[2]*c.a[f][2];}
}

//! the tube of direction n through the cell: A = sum of the inflow |p_f| (and of the
//! outflow, closed cell: aout), L = V / A, the inflow fractions fi_f = max(-p_f, 0)/A and
//! the outflow fractions fo_f = max(p_f, 0)/aout; false: no tube (A = 0)
struct FvcTube {
  Real A = 0.0, aout = 0.0, L = 0.0;
  Real fi[6], fo[6];
};
KOKKOS_INLINE_FUNCTION
bool FvcTubeOf(const FvcCell &c, const Real n[3], FvcTube &t) {
  Real p[6];
  FvcFaceProj(c, n, p);
  t.A = 0.0;
  t.aout = 0.0;
  for (int f = 0; f < 6; ++f) {
    if (p[f] < 0.0) {t.A -= p[f];} else {t.aout += p[f];}
  }
  if (!(t.A > 0.0) || !(t.aout > 0.0)) {
    for (int f = 0; f < 6; ++f) {t.fi[f] = t.fo[f] = 0.0;}
    t.L = 0.0;
    return false;
  }
  for (int f = 0; f < 6; ++f) {
    t.fi[f] = (p[f] < 0.0) ? -p[f]/t.A : 0.0;
    t.fo[f] = (p[f] > 0.0) ? p[f]/t.aout : 0.0;
  }
  t.L = c.vol/t.A;
  return true;
}

//----------------------------------------------------------------------------------------
//! \struct FvcPair
//! \brief one (entry face g, exit face f) sub-tube of a cell for one direction: the
//! lines that enter through g and leave through f.  a: their projected area
//! (int |n.dA| over the part of f they leave by, the same over the part of g they enter
//! by); V: their volume; l = V/a their mean length; xi, xe: the area-weighted entry
//! centroid on g and exit centroid on f (each line weighted by its tube area: uniform
//! over the projected area), relative to the cell's centre.  Face indices as FvcCell's
struct FvcPair {
  int g = 0, f = 0;
  Real a = 0.0, V = 0.0, l = 0.0;
  Real xi[3], xe[3];
};

//! (FvcBoxPairs) a convex polygon in a face's two coordinates, clipped by half planes
struct FvcPoly {
  static constexpr int kN = 12;
  Real x[kN], y[kN];
  int n = 0;
  //! keep c0 + c1 x + c2 y <= 0
  KOKKOS_INLINE_FUNCTION
  void Clip(const Real c0, const Real c1, const Real c2) {
    Real nx[kN], ny[kN];
    int m = 0;
    for (int q = 0; q < n; ++q) {
      const int r = (q + 1) % n;
      const Real vq = c0 + c1*x[q] + c2*y[q], vr = c0 + c1*x[r] + c2*y[r];
      if (vq <= 0.0 && m < kN) {nx[m] = x[q]; ny[m] = y[q]; ++m;}
      if (((vq < 0.0) && (vr > 0.0)) || ((vq > 0.0) && (vr < 0.0))) {
        const Real t = vq/(vq - vr);
        if (m < kN) {nx[m] = x[q] + t*(x[r] - x[q]); ny[m] = y[q] + t*(y[r] - y[q]); ++m;}
      }
    }
    n = m;
    for (int q = 0; q < n; ++q) {x[q] = nx[q]; y[q] = ny[q];}
  }
  //! area and centroid (shoelace)
  KOKKOS_INLINE_FUNCTION
  Real Area(Real &cx, Real &cy) const {
    Real a = 0.0, sx = 0.0, sy = 0.0;
    for (int q = 0; q < n; ++q) {
      const int r = (q + 1) % n;
      const Real w = x[q]*y[r] - x[r]*y[q];
      a += w;
      sx += (x[q] + x[r])*w;
      sy += (y[q] + y[r])*w;
    }
    if (a == 0.0) {cx = cy = 0.0; return 0.0;}
    cx = sx/(3.0*a);
    cy = sy/(3.0*a);
    return 0.5*fabs(a);
  }
};

//----------------------------------------------------------------------------------------
//! \fn FvcBoxPairs
//! \brief a box cell of widths d (d[0..2]) and direction n: its (entry g, exit f)
//! sub-tubes in closed form (exact to round-off), into p[0..np), np <= 9 (7 nonzero at
//! most).  Mirrored so that n >= 0: a line entering the low face of axis g at Y (the
//! face's two other coordinates) leaves through the first face it reaches, at time
//! t_g = d_g/n_g (the far face of g) or t_q = (d_q - Y_q)/n_q (axis q != g), each t
//! depending on one coordinate only: the region of g's face whose lines leave through f
//! is the rectangle clipped by t_f <= t_q, i.e. n_q (d_f - Y_f) <= n_f (d_q - Y_q) (the
//! multiplied form holds for n_q or n_f = 0 too), a convex polygon.  On it the chord
//! l = t_f is linear in Y, so V_gf = n_g area l(centroid), the entry centroid is the
//! polygon's and the exit centroid entry + l(centroid) n.  Per direction once: a
//! Cartesian mesh is translation invariant

KOKKOS_INLINE_FUNCTION
int FvcBoxPairs(const Real d[3], const Real nv[3], FvcPair p[9]) {
  Real n[3];
  for (int q = 0; q < 3; ++q) {n[q] = fabs(nv[q]);}
  int np = 0;
  for (int g = 0; g < 3; ++g) {
    if (!(n[g] > 0.0)) {continue;}
    const int q1 = (g + 1) % 3, q2 = (g + 2) % 3;
    const Real tg = d[g]/n[g];
    for (int f = 0; f < 3; ++f) {
      if (!(n[f] > 0.0)) {continue;}
      FvcPoly P;
      P.n = 4;
      P.x[0] = 0.0;    P.y[0] = 0.0;
      P.x[1] = d[q1];  P.y[1] = 0.0;
      P.x[2] = d[q1];  P.y[2] = d[q2];
      P.x[3] = 0.0;    P.y[3] = d[q2];
      // the polygon's coordinates (x, y) = (Y_q1, Y_q2); t_q as c0 + c1 x + c2 y over
      // a positive scale: keep t_f <= t_o for the two other exits o
      for (int o = 0; o < 3; ++o) {
        if (o == f) {continue;}
        // t_f <= t_o  <=>  n_o (d_f - Y_f) - n_f (d_o - Y_o) <= 0 (Y_g = 0 on g's face,
        // the far face of g: t_g = d_g/n_g, i.e. "Y_g" = 0 in the same formula)
        Real c0 = n[o]*d[f] - n[f]*d[o], c1 = 0.0, c2 = 0.0;
        if (f == q1) {c1 -= n[o];} else if (f == q2) {c2 -= n[o];}
        if (o == q1) {c1 += n[f];} else if (o == q2) {c2 += n[f];}
        P.Clip(c0, c1, c2);
        if (P.n < 3) {break;}
      }
      if (P.n < 3) {continue;}
      Real cx, cy;
      const Real ar = P.Area(cx, cy);
      if (!(ar > 0.0)) {continue;}
      const Real lc = (f == g) ? tg : (d[f] - ((f == q1) ? cx : cy))/n[f];
      FvcPair &r = p[np++];
      // (face indices: entry the low face of g in the mirrored frame, exit the high
      // face of f; unmirrored by the signs of n)
      r.g = 2*g + ((nv[g] < 0.0) ? 1 : 0);
      r.f = 2*f + ((nv[f] < 0.0) ? 0 : 1);
      r.a = n[g]*ar;
      r.V = r.a*lc;
      r.l = lc;
      Real xi[3];
      xi[g] = 0.0;
      xi[q1] = cx;
      xi[q2] = cy;
      for (int q = 0; q < 3; ++q) {
        const Real e = xi[q] + lc*n[q];
        const Real s = (nv[q] < 0.0) ? -1.0 : 1.0;
        r.xi[q] = s*(xi[q] - 0.5*d[q]);
        r.xe[q] = s*(e - 0.5*d[q]);
      }
    }
  }
  return np;
}

//----------------------------------------------------------------------------------------
//! \fn FvcCellPairs
//! \brief a curved cell's (entry, exit) sub-tubes on the fly: FvcBoxPairs of its local
//! box (widths d, e.g. dr, r dth, r sin th dph, axes the rows of the cell frame e: the
//! direction's local components n_loc = e n), then made to tile the exact cell: the
//! pair areas balanced (40 deterministic row / column scalings) so that each entry
//! face's sum is its exact inflow |n.a_g| and each exit face's its exact outflow n.a_f
//! (FvcFaceProj of c; equal totals, the cell is closed), the volumes scaled to the exact
//! V, l = V/a.  Conservation exact, the split itself second order; centroids the box's,
//! in the cell frame.  A pair the box has but the exact cell's faces do not carry (an
//! inflow face that is an outflow one on the curved cell) is dropped; a face the exact
//! cell carries but the box does not gets no pair (its |n.a_f| / A, the test's
//! FvcPairsMiss, is the approximation's error there)
KOKKOS_INLINE_FUNCTION
int FvcCellPairs(const FvcCell &c, const Real e[3][3], const Real d[3], const Real n[3],
                 FvcPair p[9]) {
  Real nl[3];
  for (int q = 0; q < 3; ++q) {nl[q] = e[q][0]*n[0] + e[q][1]*n[1] + e[q][2]*n[2];}
  int np = FvcBoxPairs(d, nl, p);
  Real pf[6];
  FvcFaceProj(c, n, pf);
  // drop pairs whose faces the exact cell does not use that way
  int m = 0;
  for (int q = 0; q < np; ++q) {
    if (pf[p[q].g] < 0.0 && pf[p[q].f] > 0.0) {p[m++] = p[q];}
  }
  np = m;
  // balance: rows (entry g) to |pf_g|, columns (exit f) to pf_f
  for (int it = 0; it < 40; ++it) {
    for (int side = 0; side < 2; ++side) {
      Real sm[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
      for (int q = 0; q < np; ++q) {sm[side ? p[q].f : p[q].g] += p[q].a;}
      for (int q = 0; q < np; ++q) {
        const int h = side ? p[q].f : p[q].g;
        if (sm[h] > 0.0) {p[q].a *= fabs(pf[h])/sm[h];}
      }
    }
  }
  Real vs = 0.0;
  for (int q = 0; q < np; ++q) {vs += p[q].V;}
  for (int q = 0; q < np; ++q) {
    p[q].V *= (vs > 0.0) ? c.vol/vs : 0.0;
    p[q].l = (p[q].a > 0.0) ? p[q].V/p[q].a : 0.0;
  }
  return np;
}

//----------------------------------------------------------------------------------------
//! \fn FvcCsAcross
//! \brief the cubed sphere's seam map: lateral face f (2..5) of cell (j, k) (global
//! indices 0 .. np - 1 along x2, x3) of panel p, from the cell's side.  Out: the cell on
//! the other side (panel pn, jn, kn: on panel p itself inside it), its face fn holding
//! the same plane (outward normals opposite), and rev: its along-face index runs against
//! this one's.  The neighbour is found geometrically (the face's mid point stepped a
//! hundredth of a cell outward, the panel whose normal it lies closest to, its gnomonic
//! indices), the face by the antiparallel normal: the same answer as the halo lists'
//! (Mesh::panel_neighbors frames), checked in the unit test

KOKKOS_INLINE_FUNCTION
void FvcCsAcross(const int p, const int np, const int j, const int k, const int f,
                 int &pn, int &jn, int &kn, int &fn, bool &rev) {
  FvcCell c;
  FvcCellCs(p, 0.5, 1.0, FvcCsTan(j, np), FvcCsTan(j + 1, np), FvcCsTan(k, np),
            FvcCsTan(k + 1, np), c);
  Real P[3], Q[3];
  if (f < 4) {
    const Real x = FvcCsTan((f == 2) ? j : j + 1, np);
    FvcCsPoint(p, x, FvcCsTan(k, np), P);
    FvcCsPoint(p, x, FvcCsTan(k + 1, np), Q);
  } else {
    const Real y = FvcCsTan((f == 4) ? k : k + 1, np);
    FvcCsPoint(p, FvcCsTan(j, np), y, P);
    FvcCsPoint(p, FvcCsTan(j + 1, np), y, Q);
  }
  Real ip = 0.0, iq = 0.0, an = 0.0;
  for (int q = 0; q < 3; ++q) {ip += P[q]*P[q]; iq += Q[q]*Q[q]; an += c.a[f][q]*c.a[f][q];}
  ip = 1.0/sqrt(ip);
  iq = 1.0/sqrt(iq);
  an = 1.0/sqrt(an);
  const Real h = 0.01*0.5*M_PI/np;
  Real X[3];
  for (int q = 0; q < 3; ++q) {X[q] = 0.5*(P[q]*ip + Q[q]*iq) + h*c.a[f][q]*an;}
  // the panel: largest X.n
  pn = 0;
  Real best = -1.0e30;
  for (int s = 0; s < 6; ++s) {
    Real a[3], b[3], n[3];
    cubed_sphere::PanelFrame(s, a, b, n);
    const Real d = X[0]*n[0] + X[1]*n[1] + X[2]*n[2];
    if (d > best) {best = d; pn = s;}
  }
  Real a[3], b[3], n[3];
  cubed_sphere::PanelFrame(pn, a, b, n);
  const Real xn = X[0]*n[0] + X[1]*n[1] + X[2]*n[2];
  const Real xi = atan((X[0]*a[0] + X[1]*a[1] + X[2]*a[2])/xn);
  const Real et = atan((X[0]*b[0] + X[1]*b[1] + X[2]*b[2])/xn);
  auto idx = [&](const Real u) {
    const int v = static_cast<int>(floor((u/(0.25*M_PI) + 1.0)*0.5*np));
    return (v < 0) ? 0 : ((v > np - 1) ? np - 1 : v);
  };
  jn = idx(xi);
  kn = idx(et);
  FvcCell d;
  FvcCellCs(pn, 0.5, 1.0, FvcCsTan(jn, np), FvcCsTan(jn + 1, np), FvcCsTan(kn, np),
            FvcCsTan(kn + 1, np), d);
  fn = 2;
  Real dm = 1.0e30;
  for (int g = 2; g < 6; ++g) {
    const Real v = c.a[f][0]*d.a[g][0] + c.a[f][1]*d.a[g][1] + c.a[f][2]*d.a[g][2];
    if (v < dm) {dm = v; fn = g;}
  }
  // along-face direction: P -> Q here, the same edge's ends there
  Real P2[3], Q2[3];
  if (fn < 4) {
    const Real x = FvcCsTan((fn == 2) ? jn : jn + 1, np);
    FvcCsPoint(pn, x, FvcCsTan(kn, np), P2);
    FvcCsPoint(pn, x, FvcCsTan(kn + 1, np), Q2);
  } else {
    const Real y = FvcCsTan((fn == 4) ? kn : kn + 1, np);
    FvcCsPoint(pn, FvcCsTan(jn, np), y, P2);
    FvcCsPoint(pn, FvcCsTan(jn + 1, np), y, Q2);
  }
  Real dot = 0.0;
  for (int q = 0; q < 3; ++q) {dot += (Q[q]*iq - P[q]*ip)*(Q2[q] - P2[q]);}
  rev = (dot < 0.0);
}

}  // namespace radvet

#endif  // RAD_VET_CLOSURE_RAYS_SC_FVC_GEO_HPP_
