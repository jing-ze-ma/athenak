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
//! Curved cells' (entry, exit) sub-tubes on the fly (no table): FvcCellLocal once per
//! cell, FvcCellPairs per direction (the cell's affine box via FvcBoxPairsEach, balanced
//! exactly to the exact face projections and V).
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
//! \fn FvcBoxPairsFast
//! \brief FvcBoxPairs in closed form without polygons (the on-the-fly path of curved
//! cells, FvcCellPairs): mirrored so that n >= 0, with the rates s_k = n_k/d_k, a line
//! entering the low face of g at normalised position w_q = 1 - Y_q/d_q (uniform on
//! [0, 1]) reaches axis q's far face at time w_q/s_q and g's at 1/s_g; it leaves by the
//! earliest.  Over the (w_q1, w_q2) square, with c = 1/max(s_g, s_q1, s_q2):
//!  exit q1: area fraction s1 c (1 - s2 c/2), volume / a_g s1 c^2 (1/2 - s2 c/3),
//!           mean w_q1 = s1 l, mean w_q2 = s1 (c - s2^2 c^3/3) / (2 fraction);
//!  exit g:  fraction (1 - s1/s_g)+ (1 - s2/s_g)+, l = 1/s_g, mean w_q = (1 + s_q/s_g)/2
//! (q2 by symmetry).  The same pairs, areas, volumes and centroids as FvcBoxPairs to
//! round-off (unit test); about 3x fewer flops, no clipping loops.  np <= 9 (7 nonzero)

//! \fn FvcCleanDir
//! \brief the one rule for a direction's round-off components, every geometry: a
//! component below 1e-12 of the largest is exactly 0 (a set's cos 90 deg = 6e-17, a
//! pole direction's phi part 1e-19: else a 1e14-cell pair through that face, and an
//! order/octant that flips with round-off).  Pairs (FvcBoxPairsEach), octants and the
//! walk's order all take the cleaned components
KOKKOS_INLINE_FUNCTION
void FvcCleanDir(const Real nv[3], Real nc[3]) {
  const Real nm = fmax(fabs(nv[0]), fmax(fabs(nv[1]), fabs(nv[2])));
  for (int k = 0; k < 3; ++k) {nc[k] = (fabs(nv[k]) < 1.0e-12*nm) ? 0.0 : nv[k];}
}

//! the pairs one by one: emit(g, f, a, l, xi[3], xe[3]) (FvcBoxPairsFast, FvcCellPairs)
template <class Emit>
KOKKOS_INLINE_FUNCTION
void FvcBoxPairsEach(const Real d[3], const Real nv0[3], Emit &&emit) {
  Real nv[3];
  FvcCleanDir(nv0, nv);
  Real n[3], s[3], sg[3];
  for (int q = 0; q < 3; ++q) {
    n[q] = fabs(nv[q]);
    s[q] = n[q]/d[q];
    sg[q] = (nv[q] < 0.0) ? -1.0 : 1.0;
  }
  // (c is the same for every entry axis; the side exits' 1/(1 - s_o c/2) depend on the
  // other exit axis o only: 1 + 3 + 3 divisions per direction, not up to 12)
  const Real smx = fmax(s[0], fmax(s[1], s[2]));
  if (!(smx > 0.0)) {return;}
  const Real c = 1.0/smx;
  Real is[3], ho[3];
  for (int q = 0; q < 3; ++q) {
    is[q] = (s[q] > 0.0) ? 1.0/s[q] : 0.0;
    ho[q] = 1.0/(1.0 - 0.5*s[q]*c);
  }
  for (int g = 0; g < 3; ++g) {
    if (!(s[g] > 0.0)) {continue;}
    const int q1 = (g + 1) % 3, q2 = (g + 2) % 3;
    const Real ag = n[g]*d[q1]*d[q2];
    for (int f = 0; f < 3; ++f) {
      Real fr, l, w[3];   // area fraction, chord, mean normalised entry positions
      w[g] = 0.0;
      if (f == g) {
        const Real ig = is[g];
        fr = fmax(1.0 - s[q1]*ig, 0.0)*fmax(1.0 - s[q2]*ig, 0.0);
        if (!(fr > 0.0)) {continue;}
        l = ig;
        w[q1] = 0.5*(1.0 + s[q1]*ig);
        w[q2] = 0.5*(1.0 + s[q2]*ig);
      } else {
        const int o = (f == q1) ? q2 : q1;   // the other exit axis
        const Real sf = s[f], so = s[o], sfc = sf*c, soc = so*c;
        fr = sfc*(1.0 - 0.5*soc);
        if (!(fr > 0.0)) {continue;}
        // (sfc cancels: l = c (1/2 - soc/3)/(1 - soc/2), w_o = (1 - soc^2/3)/(2 (1 - soc/2)))
        l = c*(0.5 - soc*(1.0/3.0))*ho[o];
        w[f] = sf*l;
        w[o] = 0.5*(1.0 - soc*soc*(1.0/3.0))*ho[o];
      }
      Real xi[3], xe[3];
      for (int q = 0; q < 3; ++q) {
        // entry Y_q = d_q (1 - w_q) (Y_g = 0), relative to the centre, unmirrored
        const Real y = (q == g) ? -0.5*d[q] : d[q]*(0.5 - w[q]);
        xi[q] = sg[q]*y;
        xe[q] = sg[q]*(y + l*n[q]);
      }
      emit(2*g + ((nv[g] < 0.0) ? 1 : 0), 2*f + ((nv[f] < 0.0) ? 0 : 1), ag*fr, l, xi, xe);
    }
  }
}

KOKKOS_INLINE_FUNCTION
int FvcBoxPairsFast(const Real d[3], const Real nv[3], FvcPair p[9]) {
  int np = 0;
  FvcBoxPairsEach(d, nv, [&](const int g, const int f, const Real a, const Real l,
                             const Real xi[3], const Real xe[3]) {
    FvcPair &r = p[np++];
    r.g = g;
    r.f = f;
    r.a = a;
    r.l = l;
    r.V = a*l;
    for (int q = 0; q < 3; ++q) {r.xi[q] = xi[q]; r.xe[q] = xe[q];}
  });
  return np;
}

//----------------------------------------------------------------------------------------
//! \fn FvcCellLocal
//! \brief once per cell: its vector areas in its local frame e (rows e_r, e_1, e_2, as
//! sc_loc_frame.hpp), so that the walk's local-frame direction index projects directly
//! (FvcCellPairs then needs only nl.a_f per direction)

KOKKOS_INLINE_FUNCTION
void FvcCellLocal(const FvcCell &c, const Real e[3][3], FvcCell &cl) {
  for (int f = 0; f < 6; ++f) {
    for (int u = 0; u < 3; ++u) {
      cl.a[f][u] = e[u][0]*c.a[f][0] + e[u][1]*c.a[f][1] + e[u][2]*c.a[f][2];
    }
  }
  cl.vol = c.vol;
  cl.wall = c.wall;
}

//----------------------------------------------------------------------------------------
//! \fn FvcCellPairs
//! \brief a curved (sp, cs) cell's (entry g, exit f) sub-tubes for one direction, on the
//! fly (no table): cl the cell (any frame; FvcCellLocal for the local frame), nl the
//! direction in the same frame.
//!  1. the exact face projections p_f = nl.a_f (FvcFaceProj): entry areas al_g =
//!     max(-p_g, 0), exit areas be_f = max(p_f, 0) scaled to the same total A;
//!  2. the cell's parallelepiped (its affine box): the one whose face vector areas are
//!     the cell's mean ones S_k = (a_2k+1 - a_2k)/2.  An affine map x = M x' of the unit
//!     cube keeps lines, arc length t (with M n' = n) and the area fractions inside a
//!     face, and with S = det(M) M^-T, n' = M^-1 n = (S_k.n)/det M: so its pairs are the
//!     unit cube's (FvcBoxPairsFast, d = 1) for the direction n'_k = pbar_k / V,
//!     pbar_k = (p_2k+1 - p_2k)/2 (det M taken as V: the lengths are rescaled in 4.).
//!     This carries the cell's skew (cs panel corners: lateral faces at 60 / 120 deg) and
//!     taper exactly to first order, at the cost of the 3 pbar; an orthogonal local box
//!     (dr, r dth, r sin th dph) does not (area errors 0.3 A at cs corners);
//!     prior area = the box pair's, where the box has it, plus kFvcEps al_g be_f / A on
//!     every (inflow, outflow) pair of the exact cell (at most 9: k x (6-k)), so faces the
//!     box does not use the way the curved cell does (both phi faces inflow near the pole)
//!     get pairs; length = the box's, else half the mean box length into the same exit;
//!  3. balance: kFvcSweeps (1: more changes nothing measurable) row / column scalings, then the rows closed exactly by
//!     a_gf += r_g be_f / A (r_g the row residual; the columns stay exact since sum_g r_g
//!     = 0); if that made any a < 0, a deterministic blend with al be^T / A (exact
//!     marginals, positive) to the smallest weight that clears it;
//!  4. volumes V = a l, the lengths scaled so that sum V = V_cell exactly;
//!  5. centroids xi, xe in the cell's LOGICAL coordinates (the unit cube, [-1/2, 1/2]^3,
//!     axis k = index direction x_k+1; on a Cartesian cell times d_k is the physical
//!     offset): the box's (filler pairs: the face centres); each entry face's set shifted
//!     in its plane so that its a-weighted mean is the face centre (conservative face
//!     slopes in index space; the exit centroids need no tiling: the exit-anchored piece
//!     conserves with any anchor).
//! Exact (round-off): sum_f a_gf = |p_g|, sum_g a_gf = p_f A/aout, sum V = V; only the
//! split's accuracy depends on the parallelepiped (unit test vs Monte Carlo).
//! Deterministic, no atomics, fixed-size arrays.  Returns the number of pairs with a > 0
//! (<= 9)

#ifndef FVC_SWEEPS
constexpr int kFvcSweeps = 1;
#else
constexpr int kFvcSweeps = FVC_SWEEPS;   // (unit test only; >= 1)
#endif
constexpr Real kFvcEps = 1.0e-3;

KOKKOS_INLINE_FUNCTION
int FvcCellPairs(const FvcCell &cl, const Real nl[3], FvcPair p[9]) {
  Real pf[6];
  FvcFaceProj(cl, nl, pf);
  Real A = 0.0, aout = 0.0;
  for (int f = 0; f < 6; ++f) {
    if (pf[f] < 0.0) {A -= pf[f];} else {aout += pf[f];}
  }
  if (!(A > 0.0) || !(aout > 0.0)) {return 0;}
  const Real iA = 1.0/A, so = A/aout;
  // targets (entry |p_g|, exit p_f A/aout) and the slots: inflow rank x outflow count
  Real tg[6];
  int rk[6], ni = 0, no = 0;
  for (int f = 0; f < 6; ++f) {
    tg[f] = (pf[f] < 0.0) ? -pf[f] : pf[f]*so;
    rk[f] = (pf[f] < 0.0) ? ni++ : ((pf[f] > 0.0) ? no++ : -1);
  }
  const int np = ni*no;
  {
    int q = 0;
    for (int g = 0; g < 6; ++g) {
      if (!(pf[g] < 0.0)) {continue;}
      for (int f = 0; f < 6; ++f) {
        if (!(pf[f] > 0.0)) {continue;}
        FvcPair &r = p[q++];
        r.g = g;
        r.f = f;
        r.a = kFvcEps*tg[g]*tg[f]*iA;
        r.l = -1.0;   // (no box pair yet)
        for (int u = 0; u < 3; ++u) {   // face centres
          r.xi[u] = (u == g/2) ? ((g & 1) ? 0.5 : -0.5) : 0.0;
          r.xe[u] = (u == f/2) ? ((f & 1) ? 0.5 : -0.5) : 0.0;
        }
      }
    }
  }
  // the parallelepiped's pairs: the unit cube's for n'_k = pbar_k / V, areas times V;
  // the mean box length into each exit (filler lengths)
  const Real iV = 1.0/cl.vol;
  const Real d1[3] = {1.0, 1.0, 1.0};
  Real nb3[3] = {0.5*(pf[1] - pf[0])*iV, 0.5*(pf[3] - pf[2])*iV, 0.5*(pf[5] - pf[4])*iV};
  // (round-off components: FvcCleanDir inside FvcBoxPairsEach)

  Real lf[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, af[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  FvcBoxPairsEach(d1, nb3, [&](const int g, const int f, const Real a, const Real l,
                               const Real xi[3], const Real xe[3]) {
    const Real av = a*cl.vol;
    lf[f] += av*l;
    af[f] += av;
    if (pf[g] < 0.0 && pf[f] > 0.0) {
      FvcPair &r = p[rk[g]*no + rk[f]];
      r.a += av;
      r.l = l;
      for (int u = 0; u < 3; ++u) {r.xi[u] = xi[u]; r.xe[u] = xe[u];}
    }
  });
  const Real L = cl.vol*iA;
  bool fil = false;
  for (int q = 0; q < np; ++q) {fil = fil || (p[q].l < 0.0);}
  if (fil) {   // (filler lengths: one division per exit face, not per pair)
    for (int f = 0; f < 6; ++f) {lf[f] = (af[f] > 0.0) ? 0.5*lf[f]/af[f] : L;}
    for (int q = 0; q < np; ++q) {
      if (p[q].l < 0.0) {p[q].l = lf[p[q].f];}
    }
  }
  // balance: rows (entry g), then columns (exit f); the last sweep leaves columns exact
  Real sm[6];
  for (int it = 0; it < kFvcSweeps; ++it) {
    for (int side = 0; side < 2; ++side) {
      for (int f = 0; f < 6; ++f) {sm[f] = 0.0;}
      for (int q = 0; q < np; ++q) {sm[side ? p[q].f : p[q].g] += p[q].a;}
      for (int f = 0; f < 6; ++f) {   // (this side's faces only: no idle divisions)
        const bool on = side ? (pf[f] > 0.0) : (pf[f] < 0.0);
        sm[f] = (on && sm[f] > 0.0) ? tg[f]/sm[f] : 0.0;
      }
      for (int q = 0; q < np; ++q) {p[q].a *= sm[side ? p[q].f : p[q].g];}
    }
  }
  // close the rows exactly: a_gf += r_g be_f / A (column sums unchanged)
  for (int f = 0; f < 6; ++f) {sm[f] = 0.0;}
  for (int q = 0; q < np; ++q) {sm[p[q].g] += p[q].a;}
  for (int f = 0; f < 6; ++f) {sm[f] = (tg[f] - sm[f])*iA;}
  Real lam = 0.0;
  for (int q = 0; q < np; ++q) {
    p[q].a += sm[p[q].g]*tg[p[q].f];
    if (p[q].a < 0.0) {
      const Real m0 = tg[p[q].g]*tg[p[q].f]*iA;
      lam = fmax(lam, -p[q].a/(m0 - p[q].a));
    }
  }
  if (lam > 0.0) {   // (rare) blend with the independent split, exact marginals
    for (int q = 0; q < np; ++q) {
      p[q].a = fmax((1.0 - lam)*p[q].a + lam*tg[p[q].g]*tg[p[q].f]*iA, 0.0);
    }
  }
  // volumes: lengths scaled to the exact V
  Real vs = 0.0;
  for (int q = 0; q < np; ++q) {vs += p[q].a*p[q].l;}
  const Real ls = (vs > 0.0) ? cl.vol/vs : 0.0;
  for (int q = 0; q < np; ++q) {
    p[q].l *= ls;
    p[q].V = p[q].a*p[q].l;
  }
  // entry centroids: each entry face's a-weighted in-plane mean shifted to its centre
  // (sum_f a_gf (xi_gf - c_g) = 0: conservative face slopes); exit centroids the box's
  Real cx[6][2];
  for (int f = 0; f < 6; ++f) {cx[f][0] = 0.0; cx[f][1] = 0.0;}
  for (int q = 0; q < np; ++q) {
    const int g = p[q].g, u1 = (g/2 + 1) % 3, u2 = (g/2 + 2) % 3;
    cx[g][0] += p[q].a*p[q].xi[u1];
    cx[g][1] += p[q].a*p[q].xi[u2];
  }
  for (int f = 0; f < 6; ++f) {
    const Real it = (pf[f] < 0.0) ? 1.0/tg[f] : 0.0;
    cx[f][0] *= it;
    cx[f][1] *= it;
  }
  int m = 0;
  for (int q = 0; q < np; ++q) {
    const int g = p[q].g, u1 = (g/2 + 1) % 3, u2 = (g/2 + 2) % 3;
    p[q].xi[u1] -= cx[g][0];
    p[q].xi[u2] -= cx[g][1];
    if (p[q].a > 0.0) {p[m++] = p[q];}   // drop empty pairs (order kept)
  }
  return m;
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
