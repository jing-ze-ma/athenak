#ifndef RAD_VET_RAYS_SC_OVERLAP_HPP_
#define RAD_VET_RAYS_SC_OVERLAP_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_overlap.hpp
//! \brief the curved (sp) ray foot as an exact photon remap, per ordinate n.
//!
//! Project along n onto the plane perpendicular to it: the photon measure of a surface
//! element, |n . dA|, is its projected area, and a straight ray is a point p.  A shell's
//! cells are the facets of the polyhedron circumscribed to its sphere (each facet in the
//! tangent plane at its cell centre: the vertex shared by centre rows ta, tb and columns
//! pa, pb is at polar angle (ta + tb)/2, azimuth (pa + pb)/2, radius
//! R / (cos((tb - ta)/2) cos((pb - pa)/2)) in the cylinder sense).  The polyhedron is
//! convex, so the facets facing n (n . r_hat_c > 0: exactly the cells whose centre is on
//! the outward branch) tile its silhouette, and so do the facets facing away.  The
//! silhouette of shell i - 1 is that of shell i scaled by r_{i-1} / r_i, inside it.  An
//! outward reader c of shell i is then covered by the outward facets of shell i - 1
//! (rays from that shell) and, outside their silhouette, the inward facets of shell i
//! (rays turned inside shell i's layer); an inward reader by the inward facets of shell
//! i + 1.  The foot I_c |Q_c| = sum_u I_u |Q_c ∩ Q_u| then conserves the photons of
//! every donor exactly, keeps a uniform field uniform and is positive.

#include "athena.hpp"

namespace radvet {

constexpr int SC_OV_NV = 16;   // (a quad clipped by two quads: at most 12 vertices)

// a convex polygon in the plane
struct ScOvPoly {
  int n = 0;
  Real x[SC_OV_NV], y[SC_OV_NV];
  KOKKOS_INLINE_FUNCTION Real Area() const {
    Real a = 0.0;
    for (int e = 0; e < n; ++e) {
      const int f = (e + 1 == n) ? 0 : (e + 1);
      a += x[e]*y[f] - x[f]*y[e];
    }
    return 0.5*a;
  }
  // bounding boxes apart (no overlap)
  KOKKOS_INLINE_FUNCTION bool Apart(const ScOvPoly &c) const {
    Real b[4] = {x[0], x[0], y[0], y[0]}, e[4] = {c.x[0], c.x[0], c.y[0], c.y[0]};
    for (int v = 1; v < n; ++v) {
      b[0] = fmin(b[0], x[v]); b[1] = fmax(b[1], x[v]);
      b[2] = fmin(b[2], y[v]); b[3] = fmax(b[3], y[v]);
    }
    for (int v = 1; v < c.n; ++v) {
      e[0] = fmin(e[0], c.x[v]); e[1] = fmax(e[1], c.x[v]);
      e[2] = fmin(e[2], c.y[v]); e[3] = fmax(e[3], c.y[v]);
    }
    return b[1] <= e[0] || e[1] <= b[0] || b[3] <= e[2] || e[3] <= b[2];
  }
  // this polygon clipped by the convex counter-clockwise polygon c (Sutherland-Hodgman)
  KOKKOS_INLINE_FUNCTION void Clip(const ScOvPoly &c) {
    for (int e = 0; e < c.n && n > 0; ++e) {
      const int f = (e + 1 == c.n) ? 0 : (e + 1);
      const Real ex = c.x[f] - c.x[e], ey = c.y[f] - c.y[e];
      // (a collapsed edge, the apex of a polar facet to round-off, cuts nothing)
      if (ex*ex + ey*ey <= 1.0e-24*(c.x[e]*c.x[e] + c.y[e]*c.y[e])) {continue;}
      ScOvPoly o;
      for (int a = 0; a < n; ++a) {
        const int b = (a + 1 == n) ? 0 : (a + 1);
        const Real sa = ex*(y[a] - c.y[e]) - ey*(x[a] - c.x[e]);
        const Real sb = ex*(y[b] - c.y[e]) - ey*(x[b] - c.x[e]);
        if (sa >= 0.0 && o.n < SC_OV_NV) {o.x[o.n] = x[a]; o.y[o.n++] = y[a];}
        if ((sa >= 0.0) != (sb >= 0.0) && o.n < SC_OV_NV) {
          const Real t = sa/(sa - sb);
          o.x[o.n] = x[a] + t*(x[b] - x[a]);
          o.y[o.n++] = y[a] + t*(y[b] - y[a]);
        }
      }
      *this = o;
    }
  }
};

// the plane perpendicular to the ordinate n: orthonormal basis (a, b)
struct ScOvPlane {
  Real a[3], b[3];
  KOKKOS_INLINE_FUNCTION ScOvPlane(const Real nx, const Real ny, const Real nz) {
    // a = (z_hat or x_hat) x n, normalised; b = n x a
    const bool zh = fabs(nz) < 0.9;
    const Real u0 = zh ? -ny : 0.0, u1 = zh ? nx : -nz, u2 = zh ? 0.0 : ny;
    const Real s = 1.0/sqrt(u0*u0 + u1*u1 + u2*u2);
    a[0] = u0*s; a[1] = u1*s; a[2] = u2*s;
    b[0] = ny*a[2] - nz*a[1]; b[1] = nz*a[0] - nx*a[2]; b[2] = nx*a[1] - ny*a[0];
  }
  // the polygon of a facet with unit-radius nodes v(e) (e = 0..3 around it) on the
  // polyhedron of radius rr, counter-clockwise in the plane
  template <class VN>
  KOKKOS_INLINE_FUNCTION ScOvPoly Facet(const Real rr, const VN &v) const {
    ScOvPoly q;
    q.n = 4;
    for (int e = 0; e < 4; ++e) {
      q.x[e] = rr*(a[0]*v(e,0) + a[1]*v(e,1) + a[2]*v(e,2));
      q.y[e] = rr*(b[0]*v(e,0) + b[1]*v(e,1) + b[2]*v(e,2));
    }
    if (q.Area() < 0.0) {   // (a facet facing away from n is mirrored in the plane)
      for (int e = 0; e < 2; ++e) {
        const Real tx = q.x[e], ty = q.y[e];
        q.x[e] = q.x[3 - e]; q.y[e] = q.y[3 - e];
        q.x[3 - e] = tx; q.y[3 - e] = ty;
      }
    }
    return q;
  }
};

// unit-radius node shared by the cells of centre rows ta < tb and columns pa < pb
KOKKOS_INLINE_FUNCTION
void ScOvNode(const Real ta, const Real tb, const Real pa, const Real pb, Real *v) {
  const Real tm = 0.5*(ta + tb), pm = 0.5*(pa + pb);
  const Real rz = 1.0/cos(0.5*(tb - ta));
  const Real rho = rz*sin(tm)/cos(0.5*(pb - pa));
  v[0] = rho*cos(pm);
  v[1] = rho*sin(pm);
  v[2] = rz*cos(tm);
}

}  // namespace radvet

#endif  // RAD_VET_RAYS_SC_OVERLAP_HPP_
