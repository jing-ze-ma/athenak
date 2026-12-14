#ifndef RAD_VET_CLOSURE_RAYS_SC_CS_UNFOLD_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_CS_UNFOLD_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_cs_unfold.hpp
//! \brief cubed sphere: a panel's unfolded lattice (ScCsUnfold, ScCsFold) and the foot
//! of an upwind point on the global (panel, xi, eta) lattice (ScCsFoot), for the cs
//! sweeps and halos.

#include <cmath>

#include "athena.hpp"
#include "coordinates/cubed_sphere.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"
#include "rad_vet/params/rad_vet_defs.hpp"

namespace radvet {

KOKKOS_INLINE_FUNCTION
static Real ScCsDet3(const Real *a, const Real *b, const Real *c) {
  return a[0]*(b[1]*c[2] - b[2]*c[1]) - a[1]*(b[0]*c[2] - b[2]*c[0])
         + a[2]*(b[0]*c[1] - b[1]*c[0]);
}

// global cell (panel q, xi index a, eta index t) in panel p's unfolded lattice (jg, kg)
// (cm row pp: p's, or a layered row's); false: not next to p (the opposite panel)
template <class CM>
static KOKKOS_INLINE_FUNCTION
bool ScCsUnfold(const CM &cm, const int pp, const int p, const int q, const int a,
                const int t, int &jg, int &kg) {
  if (q == p) {
    jg = a;
    kg = t;
    return true;
  }
  if (cm(pp,q,0) == 0) {return false;}
  jg = cm(pp,q,1)*a + cm(pp,q,2)*t + cm(pp,q,3);
  kg = cm(pp,q,4)*a + cm(pp,q,5)*t + cm(pp,q,6);
  return true;
}

// the inverse: position (A, T) of panel p's unfolded lattice (one coordinate beyond its
// edge at most) -> the global cell (panel q, xi index a, eta index t) (cm rows po + p:
// a layered row's)
template <class CM, class NB>
static KOKKOS_INLINE_FUNCTION
void ScCsFold(const CM &cm, const NB &nb, const int p, const int A, const int T,
              const int n, int &q, int &a, int &t, const int po = 0) {
  const int s = (A < 0) ? 0 : ((A >= n) ? 1 : ((T < 0) ? 2 : ((T >= n) ? 3 : -1)));
  if (s < 0) {
    q = p;
    a = A;
    t = T;
    return;
  }
  q = nb(p, s);
  const int r = po + p, x = A - cm(r,q,3), y = T - cm(r,q,6);
  const int det = cm(r,q,1)*cm(r,q,5) - cm(r,q,2)*cm(r,q,4);
  a = (cm(r,q,5)*x - cm(r,q,2)*y)/det;
  t = (cm(r,q,1)*y - cm(r,q,4)*x)/det;
}

// the global cells around unit vector x on a mesh of nc x nc cells per panel (h = the
// angular width): panel qc, xi index qa, eta index qt, weight qw; bilinear in the
// panel's centre lattice, linear across a seam strip, barycentric at a cube vertex.
// Returns their count (4 or 3)
template <class NB>
static KOKKOS_INLINE_FUNCTION
int ScCsFoot(const Real x[3], const int nc, const Real h, const NB &nb, int qc[4],
             int qa[4], int qt[4], Real qw[4]) {
  int nq = 0;
  const Real q4 = 0.25*M_PI;
  const Real nm1 = static_cast<Real>(nc - 1);
  const int c = cubed_sphere::FindPanel(x);
  Real xi, eta;
  cubed_sphere::CartToPanel(c, x, xi, eta);
  const Real fa = (xi + q4)/h - 0.5, ft = (eta + q4)/h - 0.5;
  const bool ina = (fa >= 0.0 && fa <= nm1), intt = (ft >= 0.0 && ft <= nm1);
  if (ina && intt) {
    // inside c's centre lattice: bilinear in native indices
    int a0 = static_cast<int>(floor(fa));
    int t0 = static_cast<int>(floor(ft));
    a0 = (a0 > nc - 2) ? (nc - 2) : a0;
    t0 = (t0 > nc - 2) ? (nc - 2) : t0;
    const Real ua = fa - a0, ut = ft - t0;
    for (int q = 0; q < 4; ++q) {
      const int da = q % 2, dt = q/2;
      qc[q] = c;
      qa[q] = a0 + da;
      qt[q] = t0 + dt;
      qw[q] = (da ? ua : (1.0 - ua))*(dt ? ut : (1.0 - ut));
    }
    nq = 4;
  } else if (ina != intt) {
    // seam strip: c's edge column and the neighbour's, linear across the seam
    const bool sa = !ina;                    // seam normal is c's a axis
    const Real fn = sa ? fa : ft;
    const Real fg = sa ? ft : fa;            // in [0, nc - 1]
    const bool hi = (fn > nm1);
    const int s = sa ? (hi ? 1 : 0) : (hi ? 3 : 2);
    const Real dist = hi ? (fn - nm1) : -fn;
    const int ne = hi ? (nc - 1) : 0;
    int g0 = static_cast<int>(floor(fg));
    g0 = (g0 > nc - 2) ? (nc - 2) : g0;
    const Real ug = fg - g0;
    const Real wc = 1.0 - dist;
    for (int q = 0; q < 2; ++q) {
      qc[q] = c;
      qa[q] = sa ? ne : (g0 + q);
      qt[q] = sa ? (g0 + q) : ne;
      qw[q] = wc*(q ? ug : (1.0 - ug));
    }
    const int c2p = nb(c, s);
    Real xi2, eta2;
    cubed_sphere::CartToPanel(c2p, x, xi2, eta2);
    const Real fa2 = (xi2 + q4)/h - 0.5, ft2 = (eta2 + q4)/h - 0.5;
    const Real oa = fmax(fmax(-fa2, fa2 - nm1), 0.0);
    const Real ot = fmax(fmax(-ft2, ft2 - nm1), 0.0);
    const bool na = (oa >= ot);             // seam normal is c2p's a axis
    const Real f2n = na ? fa2 : ft2;
    Real f2g = na ? ft2 : fa2;
    const int ne2 = (f2n > 0.5*nm1) ? (nc - 1) : 0;
    f2g = fmin(fmax(f2g, 0.0), nm1);
    int g2 = static_cast<int>(floor(f2g));
    g2 = (g2 > nc - 2) ? (nc - 2) : g2;
    const Real u2 = f2g - g2;
    for (int q = 0; q < 2; ++q) {
      qc[2+q] = c2p;
      qa[2+q] = na ? ne2 : (g2 + q);
      qt[2+q] = na ? (g2 + q) : ne2;
      qw[2+q] = dist*(q ? u2 : (1.0 - u2));
    }
    nq = 4;
  } else {
    // vertex corner: the three cells around the cube vertex, barycentric
    const int ae = (fa > nm1) ? (nc - 1) : 0, te = (ft > nm1) ? (nc - 1) : 0;
    const int ca = nb(c, (fa > nm1) ? 1 : 0), ct = nb(c, (ft > nm1) ? 3 : 2);
    Real fa_[3], fb_[3], n0[3], n1[3], n2[3], vv[3];
    cubed_sphere::PanelFrame(c, fa_, fb_, n0);
    cubed_sphere::PanelFrame(ca, fa_, fb_, n1);
    cubed_sphere::PanelFrame(ct, fa_, fb_, n2);
    for (int e = 0; e < 3; ++e) {vv[e] = n0[e] + n1[e] + n2[e];}
    Real xv, ev;
    cubed_sphere::CartToPanel(ca, vv, xv, ev);
    const int aa = (xv > 0.0) ? (nc - 1) : 0, ta = (ev > 0.0) ? (nc - 1) : 0;
    cubed_sphere::CartToPanel(ct, vv, xv, ev);
    const int ab = (xv > 0.0) ? (nc - 1) : 0, tb = (ev > 0.0) ? (nc - 1) : 0;
    Real c1[3], c2c[3], c3c[3];
    cubed_sphere::PanelToCart(c, -q4 + (ae + 0.5)*h, -q4 + (te + 0.5)*h, c1);
    cubed_sphere::PanelToCart(ca, -q4 + (aa + 0.5)*h, -q4 + (ta + 0.5)*h, c2c);
    cubed_sphere::PanelToCart(ct, -q4 + (ab + 0.5)*h, -q4 + (tb + 0.5)*h, c3c);
    const Real dd = ScCsDet3(c1, c2c, c3c);
    Real l1 = ScCsDet3(x, c2c, c3c)/dd;
    Real l2 = ScCsDet3(c1, x, c3c)/dd;
    Real l3 = ScCsDet3(c1, c2c, x)/dd;
    l1 = fmax(l1, 0.0);
    l2 = fmax(l2, 0.0);
    l3 = fmax(l3, 0.0);
    const Real ls = l1 + l2 + l3;
    if (ls > 0.0) {
      l1 /= ls;
      l2 /= ls;
      l3 /= ls;
    } else {
      l1 = 1.0;
    }
    qc[0] = c; qa[0] = ae; qt[0] = te; qw[0] = l1;
    qc[1] = ca; qa[1] = aa; qt[1] = ta; qw[1] = l2;
    qc[2] = ct; qa[2] = ab; qt[2] = tb; qw[2] = l3;
    nq = 3;
  }
  return nq;
}

}  // namespace radvet

#endif  // RAD_VET_CLOSURE_RAYS_SC_CS_UNFOLD_HPP_
