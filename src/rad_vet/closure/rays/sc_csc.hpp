#ifndef RAD_VET_RAYS_SC_CSC_HPP_
#define RAD_VET_RAYS_SC_CSC_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_csc.hpp
//! \brief <rad_vet>/csc (FELIM3 C1, TDRAYS P2): time-dependent intensities as the state,
//! transported by conservative short characteristics.  Per direction, backward Euler,
//!   I_c (q + chi_c + L_c) = q I_c^n + B_c + sum_u (w_cu/ds_c) I_u,   q = 1/(c dt),
//! with w_cu >= 0 the bilinear weights of the sweep's upwind point (renormalised over the
//! corners of the reading branch), ds_c its chord, B_c the boundary inflow and L_u the
//! adjoint column sum (1/V_u) sum_c V_c w_cu/ds_c plus the outflow to the cells beyond
//! the mesh.  The interior transport telescopes (energy and, along the fixed n_d,
//! momentum exact); diagonal > 0, off-diagonals >= 0: I >= 0 by construction.
//! CscFoot is the one gather rule of the sweep (sc_sph_sweep_body.inc) and of the loss
//! table (rays/sc_csc.cpp), on global lateral indices (layout_invariant_mode).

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
// edge at most) -> the global cell (panel q, xi index a, eta index t)
template <class CM, class NB>
static KOKKOS_INLINE_FUNCTION
void ScCsFold(const CM &cm, const NB &nb, const int p, const int A, const int T,
              const int n, int &q, int &a, int &t) {
  const int s = (A < 0) ? 0 : ((A >= n) ? 1 : ((T < 0) ? 2 : ((T >= n) ? 3 : -1)));
  if (s < 0) {
    q = p;
    a = A;
    t = T;
    return;
  }
  q = nb(p, s);
  const int x = A - cm(p,q,3), y = T - cm(p,q,6);
  const int det = cm(p,q,1)*cm(p,q,5) - cm(p,q,2)*cm(p,q,4);
  a = (cm(p,q,5)*x - cm(p,q,2)*y)/det;
  t = (cm(p,q,1)*y - cm(p,q,4)*x)/det;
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

// the global lateral geometry: sp (theta, phi) or the slab's (x2, x3), uniform
struct CscGeo {
  int slab = 0, z3 = 1;          // Cartesian slab; an x3 extent
  int n2 = 1, n3 = 1;            // global cells along x2, x3
  int p2 = 0, p3 = 1;            // periodic along x2, x3 (else vacuum beyond)
  int sm = 0;                    // a phi wedge: its seams turn the directions (CscK mu),
                                 // shifts up to sm periods (0: 2 pi or the slab)
  int sx = 0;                    // a cell split between two upwind shells: 8 x 8
                                 // sub-rays (0), or from all its corners' spread, at
                                 // least sx (2..8)
  int tg = 0;                    // sp theta-periodic: the band depth of the seam's
                                 // interpolated ghosts (CscK ta, te, tw; 0: none)
  Real x2a = 0.0, dx2 = 1.0, x3a = 0.0, dx3 = 1.0;
  // the cubed sphere (C5): jg the xi index, kg = p n2 + the eta index on panel p (n3 =
  // 6 n2, p2 = p3 = 1: no edge), x2a = -pi/4, dx2 the angular width; the panels across
  // each side nb (vgd_csnb, ScCsFoot), the unfolding of a panel's lattice into its
  // neighbours' cm (vgd_cscm, the cs band's); the components Cartesian
  int cs = 0;
  DvceArray2D<int> nb;
  DvceArray3D<int> cm;
  // sp: sin, cos of the theta rows' (J = tj0 + row) and the phi columns' (K = tk0 + row)
  // angles as CscVisit forms them (CscTrig): slot 0 the centre, 1 and 2 the lower and
  // upper corner, To(S, s) sub-ray s of S; empty or out of range: computed inline (the
  // same expressions, so the same bits)
  int tj0 = 0, tk0 = 0;
  DvceArray2D<Real> tj, tk;
  DvceArray2D<Real> rq;   // cs: Rh(jg, kg, 0, 0) of global cell (jg, kg), row kg n2 + jg
  // a layered mesh (1:2 x1 interfaces): lf(m, 0 / 1 / 2) the level (log2 of the lateral
  // factor) of the rows below / of / above block m (local shells < is, is .. ie, > ie;
  // empty: one grid); lv: this geometry's level (Row: n2, n3 >> lv, dx2, dx3 << lv, the
  // trig tables the finest row's only)
  DvceArray2D<int> lf;
  int lv = 0, is = 0, ie = 0;
  KOKKOS_INLINE_FUNCTION int Lv(const int m, const int i) const {
    return lf.extent(0) ? lf(m,(i < is) ? 0 : ((i > ie) ? 2 : 1)) : 0;
  }
  KOKKOS_INLINE_FUNCTION CscGeo Row(const int l) const {
    CscGeo r = *this;
    if (l == lv) return r;
    const int u = (l > lv) ? l - lv : lv - l;   // (powers of 2: exact)
    r.n2 = (l > lv) ? (n2 >> u) : (n2 << u);
    r.n3 = (l > lv) ? (n3 >> u) : (n3 << u);
    r.dx2 = (l > lv) ? dx2*(1 << u) : dx2/(1 << u);
    r.dx3 = (l > lv) ? dx3*(1 << u) : dx3/(1 << u);
    r.tj = r.tk = DvceArray2D<Real>();
    r.lv = l;
    return r;
  }
  KOKKOS_INLINE_FUNCTION static int To(const int S, const int s) {
    return S*(S - 1)/2 + 2 + s;
  }
  KOKKOS_INLINE_FUNCTION static void Sc(const DvceArray2D<Real> &t, const int r,
                                        const int e, const Real x, Real &s, Real &c) {
    if (r >= 0 && r < t.extent_int(0)) {
      s = t(r,2*e);
      c = t(r,2*e+1);
      return;
    }
    s = sin(x);
    c = cos(x);
  }
  // cs: the unit vector at the offsets (a, b) of cell (jg, kg), in cells
  KOKKOS_INLINE_FUNCTION void Rh(const int jg, const int kg, const Real a, const Real b,
                                 Real q[3]) const {
    cubed_sphere::PanelToCart(kg/n2, x2a + (static_cast<Real>(jg) + 0.5 + a)*dx2,
                              x2a + (static_cast<Real>(kg % n2) + 0.5 + b)*dx2, q);
  }
  // cs: unit vector q at fractional (fj, fk) in row kg's panel's lattice, unfolded
  // across its seams as the cs band (cm: the lattice of q's panel, an isometry; far
  // beyond: 1e9, the opposite panel)
  KOKKOS_INLINE_FUNCTION void Chart(const int kg, const Real q[3], Real &fj,
                                    Real &fk) const {
    const int p = kg/n2, c = cubed_sphere::FindPanel(q);
    Real xi, eta;
    cubed_sphere::CartToPanel(c, q, xi, eta);
    const Real a = (xi - x2a)/dx2 - 0.5, t = (eta - x2a)/dx2 - 0.5;
    const bool o = (c == p) || cm(p,c,0) != 0;
    fj = (c == p) ? a : (o ? cm(p,c,1)*a + cm(p,c,2)*t + cm(p,c,3) : 1.0e9);
    fk = p*n2 + ((c == p) ? t : (o ? cm(p,c,4)*a + cm(p,c,5)*t + cm(p,c,6) : 1.0e9));
  }
  // the lateral distance in cells of donor (J, K) from cell (jg, kg) (cs: in its panel's
  // unfolded lattice, the band's)
  KOKKOS_INLINE_FUNCTION int Dist(const int jg, const int kg, const int J,
                                  const int K) const {
    Real fj = J, fk = K;
    if (cs && K/n2 != kg/n2) {
      Real q[3];
      Rh(J, K, 0.0, 0.0, q);
      Chart(kg, q, fj, fk);
    }
    const int xj = static_cast<int>(fabs(fj - jg) + 0.5);
    const int xk = static_cast<int>(fabs(fk - kg) + 0.5);
    return (xj > xk) ? xj : xk;
  }
  // cs: the cells of panel pc within X + 1 of cell (jg, kg)'s centre in pc's unfolded
  // lattice (from j0, k0, nj x nk; each cell once); false: none
  KOKKOS_INLINE_FUNCTION bool Box(const int pc, const int jg, const int kg, const int X,
                                  int &j0, int &nj, int &k0, int &nk) const {
    Real q[3], fj, fk;
    Rh(jg, kg, 0.0, 0.0, q);
    Chart(pc*n2, q, fj, fk);   // (1e9 on the opposite panel: none)
    const int ja = static_cast<int>(floor(fmin(fmax(fj, -2.0*n2), 3.0*n2)));
    const int ka = static_cast<int>(floor(fmin(fmax(fk - pc*n2, -2.0*n2), 3.0*n2)));
    j0 = (ja - X > 0) ? (ja - X) : 0;
    k0 = (ka - X > 0) ? (ka - X) : 0;
    nj = ((ja + X + 1 < n2 - 1) ? (ja + X + 1) : (n2 - 1)) - j0 + 1;
    nk = ((ka + X + 1 < n2 - 1) ? (ka + X + 1) : (n2 - 1)) - k0 + 1;
    k0 += pc*n2;
    return nj > 0 && nk > 0;
  }
  KOKKOS_INLINE_FUNCTION Real Th(const int jg) const {
    return x2a + (static_cast<Real>(jg) + 0.5)*dx2;
  }
  // rows: the unit vectors of the hydro components at (jg, kg), Cartesian (sp: r, theta,
  // phi; the slab: the identity)
  KOKKOS_INLINE_FUNCTION void Frame(const int jg, const int kg, Real q[3][3]) const {
    const Real th = Th(jg), ph = Ph(kg);
    const Real st = sin(th), ct = cos(th), sp = sin(ph), cp = cos(ph);
    const Real qq[3][3] = {{st*cp, st*sp, ct}, {ct*cp, ct*sp, -st}, {-sp, cp, 0.0}};
    for (int r = 0; r < 3; ++r) {
      for (int c = 0; c < 3; ++c) {
        q[r][c] = (slab || cs) ? ((r == c) ? 1.0 : 0.0) : qq[r][c];
      }
    }
  }
  KOKKOS_INLINE_FUNCTION Real Ph(const int kg) const {
    return x3a + (static_cast<Real>(kg) + 0.5)*dx3;
  }
  KOKKOS_INLINE_FUNCTION static int Wrap(const int a, const int n) {
    const int b = a % n;
    return (b < 0) ? b + n : b;
  }
  // a global cell beyond a non-periodic lateral edge (vacuum)
  KOKKOS_INLINE_FUNCTION bool Out(const int jg, const int kg) const {
    return (!p2 && (jg < 0 || jg >= n2)) || (!p3 && (kg < 0 || kg >= n3));
  }
  KOKKOS_INLINE_FUNCTION int J(const int jg) const {return p2 ? Wrap(jg, n2) : jg;}
  KOKKOS_INLINE_FUNCTION int K(const int kg) const {return p3 ? Wrap(kg, n3) : kg;}
  // n . r_hat at a global cell (the sweep's pass test; a wedge: at the image's true phi)
  KOKKOS_INLINE_FUNCTION Real Mr(const Real nx, const Real ny, const Real nz,
                                 const int jg, const int kg) const {
    if (slab) {return nx;}
    if (cs) {
      Real q[3];
      if (rq.extent(0) && jg >= 0 && jg < n2 && kg >= 0 && kg < n3) {
        for (int c = 0; c < 3; ++c) {q[c] = rq(kg*n2 + jg, c);}
      } else {
        Rh(jg, kg, 0.0, 0.0, q);
      }
      return nx*q[0] + ny*q[1] + nz*q[2];
    }
    const int jq = tg ? jg : J(jg), kq = sm ? kg : K(kg);
    Real st, ct, sp, cp;
    Sc(tj, jq - tj0, 0, Th(jq), st, ct);
    Sc(tk, kq - tk0, 0, Ph(kq), sp, cp);
    return nx*st*cp + ny*st*sp + nz*ct;
  }
  // the cell volume (the slab's per unit cross-section dx2 dx3 of its x1 width; cs: the
  // hydro's exact solid angle)
  template <class VF>
  KOKKOS_INLINE_FUNCTION Real Vol(const VF &x1f, const int m, const int i,
                                  const int jg, const int kg = 0) const {
    const Real a = x1f(m,i), b = x1f(m,i+1);
    if (slab) {return b - a;}
    if (cs) {
      auto x = [&](const int l) {return tan(x2a + static_cast<Real>(l)*dx2);};
      const int t = kg % n2;
      return (b*b*b - a*a*a)/3.0*cubed_sphere::GnomonicSolidAngle(x(jg), x(jg + 1), x(t),
                                                                  x(t + 1));
    }
    const Real t0 = x2a + static_cast<Real>(jg)*dx2, t1 = t0 + dx2;
    // (|.|: a reader beyond the mesh past a pole, outflow only)
    return (b*b*b - a*a*a)/3.0*fabs(cos(t0) - cos(t1))*dx3;
  }
};

// a share of a sub-ray (CscVisitF): donor (iu, J, K) read with coefficient a, its value v
constexpr int kCscLanes = 16;   // (CscBin: the lanes of one S > 1 item)
struct CscShare {
  int iu = 0, J = 0, K = 0;
  Real a = 0.0, v = 0.0;
};

// this thread's lane among the VN consecutive threads of one item (CUDA; 0 elsewhere)
template <int VN>
KOKKOS_INLINE_FUNCTION int CscLane() {
#if defined(__CUDA_ARCH__)
  return (threadIdx.x + blockDim.x*(threadIdx.y + blockDim.y*threadIdx.z)) % VN;
#else
  return 0;
#endif
}

// n sub-rays of one item over its VN lanes: sub(s, sh) gives sub-ray s's shares (at most
// 5, their donors read); every lane then takes all shares in sub-ray order, f(iu, J, K,
// a, v), so each lane sums the same terms in the same order as one thread would
template <int VN, typename SUB, typename FN>
KOKKOS_INLINE_FUNCTION void CscLanes(const int n, const SUB &sub, const FN &f) {
#if defined(__CUDA_ARCH__)
  const int lin = threadIdx.x + blockDim.x*(threadIdx.y + blockDim.y*threadIdx.z);
  const int L = lin % VN;
  const unsigned mk = (VN >= 32) ? 0xffffffffu
                                 : (((1u << VN) - 1u) << (((lin % 32)/VN)*VN));
  for (int r0 = 0; r0 < n; r0 += VN) {
    CscShare sh[5];
    const int ns = (r0 + L < n) ? sub(r0 + L, sh) : 0;
    const int nq = (n - r0 < VN) ? (n - r0) : VN;
    for (int q = 0; q < nq; ++q) {
      const int c = __shfl_sync(mk, ns, q, VN);
      for (int e = 0; e < c; ++e) {
        f(__shfl_sync(mk, sh[e].iu, q, VN), __shfl_sync(mk, sh[e].J, q, VN),
          __shfl_sync(mk, sh[e].K, q, VN), __shfl_sync(mk, sh[e].a, q, VN),
          __shfl_sync(mk, sh[e].v, q, VN));
      }
    }
  }
#else
  for (int s = 0; s < n; ++s) {
    CscShare sh[5];
    const int ns = sub(s, sh);
    for (int e = 0; e < ns; ++e) {f(sh[e].iu, sh[e].J, sh[e].K, sh[e].a, sh[e].v);}
  }
#endif
}

// a corner (J, K) of the reader's grid on a donor row of the other level gu (cu: gu
// coarser): in the inward branch when every donor of the band's P U there is (the
// coarse parent, or all its 2 x 2 (2) children; ScX1Layer).  A theta seam's ghost there
// (an interpolation of other directions across the seam): not read
KOKKOS_INLINE_FUNCTION bool CscIn(const CscGeo &gu, const Real nx, const Real ny,
                                  const Real nz, const int J, const int K,
                                  const bool cu) {
  const int ju = cu ? (J >> 1) : 2*J;
  if (gu.tg && (ju < 0 || ju >= gu.n2)) return false;
  if (cu) return gu.Mr(nx, ny, nz, J >> 1, K >> 1) < 0.0;
  for (int c = 0; c < ((gu.slab && !gu.z3) ? 2 : 4); ++c) {
    if (!(gu.Mr(nx, ny, nz, 2*J + c % 2, 2*K + c/2) < 0.0)) return false;
  }
  return true;
}

// the gather of cell (i, jg, kg) of block m in direction n (first: the mesh's inner
// shell, top: its outer shell), as f(iu, J, K, a): a donor (J, K) of shell iu read with
// coefficient a (per unit length), or a share without a donor: iu = -1 none swept, -2
// the inner face, -3 the top face, -4 beyond a theta wall (inflow 0, the face's, the
// bath's, the mirror's).  The cell's lateral extent is split into S x S sub-rays (S = 1 where the
// back-projection of its corners spans at most a cell: the sweep's bilinear stencil; up
// to 8 where it stretches, so every upstream cell lies under some reader); each sub-ray,
// share 1/S^2, is traced back along n to the upwind shell (an outward one above the
// first shell to the shell below where its line reaches it, else to its own, turned) and
// read bilinearly in (theta, phi) index space (cs: ScCsFoot on global (panel, xi, eta))
// over the donors already swept (renormalised; the outward branch is not swept yet in
// the inward pass and on the own shell).
// jb, kb: the 2 x 2 base of the centre's foot (the halo's read box).  Sg: the sub-ray
// count S of this (cell, direction) when known (CscK sv, the same rule's), 0: from the
// corners; -1: only S, returned, nothing visited.  fr: the S x S sub-rays' feet of this
// (cell, direction) (CscFeet: iu, t, then fj, fk or cs the unit vector xf; 5 each),
// read instead of traced; fw: they are traced into it, nothing visited
// (g: the reader's row, g0 the finest one; a layered mesh, CscVisitF)
template <int VN = 0, typename VX, typename FN, typename PR = int>
KOKKOS_INLINE_FUNCTION
int CscVisitB(const CscGeo &g, const CscGeo &g0, const Real nx, const Real ny,
              const Real nz, const int m, const int i, const int jg, const int kg,
              const bool first, const bool top, const VX &cx1v, const VX &cx1f,
              const int Sg, const Real *fr, Real *fw, int &jb, int &kb, const FN &f,
              const PR &pre = 0) {
  const Real r = cx1v(m,i);
  const Real dmin = 0.5*(cx1f(m,i+1) - cx1f(m,i));   // (the floor of a chord)
  Real th = 0.0, ph = 0.0, mr = nx, s0 = 0.0, c0 = 0.0, s1 = 0.0, c1 = 0.0;
  if (g.cs) {
    mr = g.Mr(nx, ny, nz, jg, kg);
  } else if (!g.slab) {
    th = g.Th(jg);
    ph = g.Ph(kg);
    CscGeo::Sc(g.tj, jg - g.tj0, 0, th, s0, c0);
    CscGeo::Sc(g.tk, kg - g.tk0, 0, ph, s1, c1);
    mr = nx*s0*c1 + ny*s0*s1 + nz*c0;
  }
  const bool inw = (mr < 0.0);
  // one (sub-)ray at lateral offsets (a, b) of the cell, share w: its upwind shell
  // (-2 / -3: a face), chord t; with feet (fj, fk) when tr (cs: in the cell's chart, the
  // foot's unit vector xf)
  const Real twopi = 2.0*M_PI;
  // (tr, sp: sin, cos of its theta and phi given, so the corners share them)
  Real xf[3] = {0.0, 0.0, 0.0};
  auto tr = [&](const Real a, const Real b, const Real sq, const Real cq, const Real sp,
                const Real cp, int &iu, Real &t, Real &fj, Real &fk) {
    if (g.slab) {
      const Real amr = fabs(nx);
      iu = inw ? (top ? -3 : i + 1) : (first ? -2 : i - 1);
      const Real rf = inw ? cx1f(m,i+1) : cx1f(m,i);
      t = (iu < 0) ? 2.0*fabs(rf - r)/amr : fabs(cx1v(m,iu) - r)/amr;
      fj = jg + a - t*ny/g.dx2;
      fk = kg + b - (g.z3 ? t*nz/g.dx3 : 0.0);
      return;
    }
    Real x0, y0, z0;
    if (g.cs) {
      g.Rh(jg, kg, a, b, xf);
      x0 = r*xf[0];
      y0 = r*xf[1];
      z0 = r*xf[2];
    } else {
      x0 = r*sq*cp;
      y0 = r*sq*sp;
      z0 = r*cq;
    }
    const Real sn = x0*nx + y0*ny + z0*nz;   // x . n
    if (inw) {   // back along n outward: the shell above, or the top face
      const Real ru = top ? cx1f(m,i+1) : cx1v(m,i+1);
      t = sn + sqrt(fmax(sn*sn + ru*ru - r*r, 0.0));
      iu = top ? -3 : i + 1;
      if (top) {t *= 2.0;}
    } else if (!(sn > 0.0)) {   // an outward cell's sub-ray pointing in: turned, here
      t = 0.0;
      iu = i;
    } else {
      const Real rl = first ? cx1f(m,i) : cx1v(m,i-1);
      const Real dc = sn*sn - (r*r - rl*rl);
      if (dc >= 0.0) {
        t = sn - sqrt(dc);
        iu = first ? -2 : i - 1;
        if (first) {t *= 2.0;}
      } else {
        t = 2.0*sn;
        iu = i;
      }
    }
    if (iu < 0) {return;}
    const Real x = x0 - t*nx, y = y0 - t*ny, z = z0 - t*nz;
    const Real rr = sqrt(x*x + y*y + z*z);
    if (g.cs) {
      for (int c = 0; c < 3; ++c) {xf[c] = ((c == 0) ? x : ((c == 1) ? y : z))/rr;}
      g.Chart(kg, xf, fj, fk);
      return;
    }
    Real dph = atan2(y, x) - ph;
    dph -= twopi*floor((dph + M_PI)/twopi);
    fj = jg + (acos(fmin(fmax(z/rr, -1.0), 1.0)) - th)/g.dx2;
    fk = kg + dph/g.dx3;
  };
  // (sub-ray sa, sb of S)
  auto trace = [&](const Real a, const Real b, const int S, const int sa, const int sb,
                   int &iu, Real &t, Real &fj, Real &fk) {
    if (g.slab || g.cs) {
      tr(a, b, 0.0, 0.0, 0.0, 0.0, iu, t, fj, fk);
      return;
    }
    const Real tq = th + a*g.dx2, pq = ph + b*g.dx3;
    Real sq, cq, sp, cp;
    CscGeo::Sc(g.tj, jg - g.tj0, CscGeo::To(S, sa), tq, sq, cq);
    CscGeo::Sc(g.tk, kg - g.tk0, CscGeo::To(S, sb), pq, sp, cp);
    tr(a, b, sq, cq, sp, cp, iu, t, fj, fk);
  };
  int iu;
  Real t, fj, fk;
  tr(0.0, 0.0, s0, c0, s1, c1, iu, t, fj, fk);
  jb = static_cast<int>(floor(fj));
  kb = static_cast<int>(floor(fk));
  const int iu0 = iu;
  const Real t0 = t, fj0 = fj, fk0 = fk, xf0[3] = {xf[0], xf[1], xf[2]};
  // the sub-ray count from the corners' spread
  int S = (Sg > 0) ? Sg : 1;
  if (!g.slab && Sg <= 0) {
    Real ja = fj, jz = fj, ka = fk, kz = fk;
    // (sx: the spread over the centre and the corners with a donor shell; a face ray
    // has no foot, so jx > jy until one is seen)
    Real jx = (iu >= 0) ? fj : 1.0e30, jy = (iu >= 0) ? fj : -1.0e30;
    Real kx = (iu >= 0) ? fk : 1.0e30, ky = (iu >= 0) ? fk : -1.0e30;
    Real sq[2] = {0.0, 0.0}, cq[2] = {0.0, 0.0}, sp[2] = {0.0, 0.0}, cp[2] = {0.0, 0.0};
    if (!g.cs) {
      const Real tl = th - 0.5*g.dx2, th1 = th + 0.5*g.dx2;
      const Real pl = ph - 0.5*g.dx3, ph1 = ph + 0.5*g.dx3;
      CscGeo::Sc(g.tj, jg - g.tj0, 1, tl, sq[0], cq[0]);
      CscGeo::Sc(g.tj, jg - g.tj0, 2, th1, sq[1], cq[1]);
      CscGeo::Sc(g.tk, kg - g.tk0, 1, pl, sp[0], cp[0]);
      CscGeo::Sc(g.tk, kg - g.tk0, 2, ph1, sp[1], cp[1]);
    }
    for (int q = 0; q < 4; ++q) {
      int iq;
      Real tq, fjq, fkq;
      tr((q % 2) ? 0.5 : -0.5, (q < 2) ? -0.5 : 0.5, sq[q % 2], cq[q % 2], sp[q/2],
         cp[q/2], iq, tq, fjq, fkq);
      if (iq >= 0) {
        jx = fmin(jx, fjq); jy = fmax(jy, fjq); kx = fmin(kx, fkq); ky = fmax(ky, fkq);
      }
      if (iq != iu) {S = 8;}   // (a cell split between two upwind shells)
      if (iq < 0 || iq != iu) {continue;}
      ja = fmin(ja, fjq); jz = fmax(jz, fjq); ka = fmin(ka, fkq); kz = fmax(kz, fkq);
    }
    const Real ext = fmax(jz - ja, kz - ka), exs = fmax(fmax(jy - jx, ky - kx), 0.0);
    S = (S < 8) ? ((ext > 1.5) ? ((ext >= 7.0) ? 8 : static_cast<int>(ceil(ext)) + 1) : 1)
                : (g.sx ? ((exs >= 7.0) ? 8 : ((static_cast<int>(ceil(exs)) + 1 > g.sx) ?
                                                   static_cast<int>(ceil(exs)) + 1 : g.sx))
                        : 8);
  }
  if (Sg < 0) {return S;}
  const Real w0 = 1.0/(S*S);
  // one sub-ray (sa, sb): its shares emit(iu, J, K, a) in the visit's order
  auto sub = [&](const int sa, const int sb, const auto &emit) {
    int iu;
    Real t, fj, fk;
    const Real a = (S == 1) ? 0.0 : (sa + 0.5)/S - 0.5;
    const Real b = (S == 1) ? 0.0 : (sb + 0.5)/S - 0.5;
    const Real w = (g.slab && !g.z3) ? 1.0/S : w0;
    if (S == 1) {
      iu = iu0; t = t0; fj = fj0; fk = fk0;
      for (int c = 0; c < 3; ++c) {xf[c] = xf0[c];}
    } else if (fr != nullptr) {
      const Real *e = fr + 5*(sa*S + sb);
      iu = static_cast<int>(e[0]);
      t = e[1];
      fj = e[2];
      fk = e[3];
      if (g.cs) {for (int c = 0; c < 3; ++c) {xf[c] = e[2+c];}}
    } else {
      trace(a, b, S, sa, sb, iu, t, fj, fk);
      if (fw != nullptr) {
        Real *e = fw + 5*(sa*S + sb);
        e[0] = iu;
        e[1] = t;
        e[2] = g.cs ? xf[0] : fj;
        e[3] = g.cs ? xf[1] : fk;
        e[4] = xf[2];
        return;
      }
    }
    if (iu < 0) {
      emit(iu, 0, 0, w/fmax(t, dmin));
      return;
    }
    const Real d = fmax(t, dmin);
    // the foot's corners (J, K): bilinear in index space; cs: ScCsFoot's (seam strip,
    // vertex triangle) on global (panel, xi, eta)
    int Jq[4], Kq[4], nq = 4;
    Real wq[4];
    if (g.cs) {
      int qc[4];
      nq = ScCsFoot(xf, g.n2, g.dx2, g.nb, qc, Jq, Kq, wq);
      for (int q = 0; q < nq; ++q) {Kq[q] += qc[q]*g.n2;}
    } else {
      const int j0 = static_cast<int>(floor(fj)), k0 = static_cast<int>(floor(fk));
      const Real uj = fj - j0, uk = (g.slab && !g.z3) ? 0.0 : fk - k0;
      for (int q = 0; q < 4; ++q) {
        Jq[q] = j0 + (q % 2);
        Kq[q] = k0 + (q/2);
        wq[q] = ((q % 2) ? uj : 1.0 - uj)*((q < 2) ? 1.0 - uk : uk);
      }
    }
    const bool win = inw || (iu == i);
    const int lu = (iu == i) ? g.lv : g0.Lv(m, iu);   // (the donor row's level)
    Real ws = 0.0, wv = 0.0;
    for (int q = 0; q < nq; ++q) {
      const int J = Jq[q], K = Kq[q];
      if (!(wq[q] > 0.0)) {continue;}
      if (g.Out(J, K)) {
        ws += wq[q];
        wv += wq[q];
        wq[q] = 0.0;
      } else if (!win || ((lu == g.lv) ? (g.Mr(nx, ny, nz, J, K) < 0.0) :
                          CscIn(g0.Row(lu), nx, ny, nz, J, K, lu > g.lv))) {
        ws += wq[q];
      } else {
        wq[q] = 0.0;
      }
    }
    if (!(ws > 0.0)) {
      emit(-1, 0, 0, w/d);
      return;
    }
    if (wv > 0.0) {emit(-4, 0, 0, w*wv/(ws*d));}
    for (int q = 0; q < nq; ++q) {
      if (wq[q] > 0.0) {emit(iu, Jq[q], Kq[q], w*wq[q]/(ws*d));}
    }
  };
  if constexpr (VN == 0) {
    for (int sa = 0; sa < S; ++sa) {
      for (int sb = 0; sb < ((g.slab && !g.z3) ? 1 : S); ++sb) {sub(sa, sb, f);}
    }
  } else {
    // VN lanes (one item): lane L traces sub-rays L, L + VN, ..., reads their donors
    // (pre), then every lane takes all shares in the visit's order (f with the donor's
    // value): the same terms in the same order as VN = 0
    CscLanes<VN>(S*S, [&](const int s, CscShare *sh) {
      int ns = 0;
      sub(s/S, s % S, [&](const int iu, const int J, const int K, const Real a) {
        sh[ns].iu = iu;
        sh[ns].J = J;
        sh[ns].K = K;
        sh[ns].a = a;
        sh[ns].v = pre(iu, J, K);
        ++ns;
      });
      return ns;
    }, f);
  }
  return S;
}

// a layered mesh: the reader's row level (CscGeo Row; the donors across a 1:2 x1
// interface are the band's P U in the reader's grid, ScX1Layer)
template <int VN = 0, typename VX, typename FN, typename PR = int>
KOKKOS_INLINE_FUNCTION
int CscVisitF(const CscGeo &g, const Real nx, const Real ny, const Real nz, const int m,
              const int i, const int jg, const int kg, const bool first, const bool top,
              const VX &cx1v, const VX &cx1f, const int Sg, const Real *fr, Real *fw,
              int &jb, int &kb, const FN &f, const PR &pre = 0) {
  if (g.lf.extent(0) == 0) {
    return CscVisitB<VN>(g, g, nx, ny, nz, m, i, jg, kg, first, top, cx1v, cx1f, Sg, fr,
                         fw, jb, kb, f, pre);
  }
  return CscVisitB<VN>(g.Row(g.Lv(m, i)), g, nx, ny, nz, m, i, jg, kg, first, top, cx1v,
                       cx1f, Sg, fr, fw, jb, kb, f, pre);
}

template <typename VX, typename FN>
KOKKOS_INLINE_FUNCTION
int CscVisitS(const CscGeo &g, const Real nx, const Real ny, const Real nz, const int m,
              const int i, const int jg, const int kg, const bool first, const bool top,
              const VX &cx1v, const VX &cx1f, const int Sg, int &jb, int &kb,
              const FN &f) {
  return CscVisitF(g, nx, ny, nz, m, i, jg, kg, first, top, cx1v, cx1f, Sg, nullptr,
                   nullptr, jb, kb, f);
}

template <typename VX, typename FN>
KOKKOS_INLINE_FUNCTION
void CscVisit(const CscGeo &g, const Real nx, const Real ny, const Real nz, const int m,
              const int i, const int jg, const int kg, const bool first, const bool top,
              const VX &cx1v, const VX &cx1f, int &jb, int &kb, const FN &f) {
  CscVisitS(g, nx, ny, nz, m, i, jg, kg, first, top, cx1v, cx1f, 0, jb, kb, f);
}

// the sweep's capture (sc_sph_sweep_shell.inc): I^n and the new state, the loss table,
// the inflow source, the balance factor phi, q = 1/(c dt) and the geometry; on = false:
// the static closure sweep.  mode 0: a step (the ray array holds P = phi I); 1: phi
// (q = chi = 0, unit inflow, the unbalanced gather); 2: the balance check (q = chi = 0,
// unit inflow: I = 1); 3: sdirk2 stage 2's old vector (CscStep)
struct CscK {
  bool on = false;
  // hrflux: each cell's outflow I_o = kappa I + (1 - kappa) I_in (the steady
  // characteristic's linear relation, h-free), read by its readers and in its loss
  bool o2 = false;
  Real k2 = 2.0;           // (o2: kappa's bound, hrflux_kappa_max)
  int oo = 0;              // (o2: the channel of I_o in nx, oo + d: restart state)
  DvceArray1D<Real> o2n;   // (o2: the (cell, direction)s whose kappa I_o >= 0 limited)
  bool mir = false;   // mirror theta walls: channels n + d of in carry the re-entering
  int n = 0;          // energy (the directions)
  int mode = 0;
  Real q = 0.0;
  // (hrflux, time_scheme = sdirk2: sg, stage 1 keeps its transport in, gs (st, d); mode 3
  // of stage 2 limits its old vector I^n + t2a (I1 - I^n) in place in in (no donor below
  // the ray cut, global shell icut) and leaves R I_o in gs, CscStep)
  bool sg = false;
  Real t2a = 0.0;
  int icut = 0;
  DvceArray2D<Real> gs;
  int ks = 0, js = 0;             // band k, j + (ks, js): the cell index of the maps
  // the arrays packed (slot, d) over the slot maps (m, k, j, i, cells with ghosts; -1:
  // none): sd the DOM cells, st these and the MOM cells within the reach of one (CscPack)
  DvceArray4D<int> sd, st;
  DvceArray2D<Real> in, nx;       // (st) I^n, the new state (a MOM cell: its gather G)
  DvceArray2D<Real> lt, bt, ph;   // (sd)
  CscGeo g;
  // a phi wedge W (g.sm > 0): mu(s + sm, d) the set direction R_z(-s W) n_d, the one a
  // reader s periods across the seam sees as d (CscBuild; exact, or FATAL)
  DvceArray2D<int> mu;
  // sp theta-periodic: the adjoint of the theta ghosts' interpolation (vgd_m3, vgd_w3) on
  // global ghost columns (J, K): entries ta(c) .. ta(c + 1) - 1 of
  // c = (T (n3 + 2 tg) + K + tg) n + d, T = J + tg below the mesh, J - n2 + tg above, are
  // the reader directions te whose ghost value holds d with weight tw
  DvceArray1D<int> ta, te;
  DvceArray1D<Real> tw;
  // (hrflux: the forward lists, 3 per (c, d): the image's directions tm, weights tv;
  // -1: none, HrShapesSph)
  DvceArray1D<int> tm;
  DvceArray1D<Real> tv;
  // route (C) zones (C2): the global zone map (1 DOM, 0 MOM; empty: all DOM) on global
  // (shell, row, column), each block's first global shell; a MOM cell's given value P
  // (ps, st; read as I, phi = 1); the DOM cells' isotropic source sr (m, k, j, i cells
  // with ghosts, in units of chi I; empty: none)
  Kokkos::View<int8_t*, DevMemSpace> zg;
  DvceArray1D<int> ox;
  int n1g = 1;
  DvceArray2D<int> rx;   // (global shell, d): the farthest donor column (CscReaders)
  DvceArray2D<Real> ps;
  DvceArray4D<Real> sr;
  // O(v/c) (C2): Cartesian beta(m, 3, k, j, i), cells with ghosts (empty: static); a
  // direction sees chi (1 - n.beta) and the source (1 + n.beta)^3 S (Beta)
  DvceArray5D<Real> bv;
  // csc_emit (C3): T^n of the cell tl (m, k, j, i active); the sweep emits at T^n,
  // beta^n, chi_a = op(VET_OP_P) (1 - n.beta), S = (1 + n.beta)^3 arad tl^4
  bool em = false;
  Real arad = 0.0;
  DvceArray4D<Real> tl;
  DvceArray5D<Real> op;
  // mirror theta walls: the balance's wall inflow per cell (m, k, j, i active), the
  // ratio of its wall outflow to its wall shares (CscBalance)
  DvceArray4D<Real> rw;
  KOKKOS_INLINE_FUNCTION void Beta(const int m, const int k, const int j, const int i,
                                   const Real nx, const Real ny, const Real nz, Real &cb,
                                   Real &sb) const {
    cb = sb = 1.0;
    if (bv.extent(0) == 0) {return;}
    const Real nb = nx*bv(m,0,k,j,i) + ny*bv(m,1,k,j,i) + nz*bv(m,2,k,j,i);
    cb = 1.0 - nb;
    sb = (1.0 + nb)*(1.0 + nb)*(1.0 + nb);
  }
  DvceArray1D<int> x1f;           // (m): 1 the mesh's inner, 2 its outer shell (vgd_x1f)
  // the sub-ray count S of each active (m, k, j, i, d), CscVisit's (CscTrig; empty: from
  // the corners in every visit)
  Kokkos::View<uint8_t *****, LayoutWrapper, DevMemSpace> sv;
  Kokkos::View<int **, DevMemSpace> so;   // (m, 0 / 1): the first global (jg, kg)
  // (CscTrig) the block of this rank holding global lateral cell (J, K) in x1 row gr(m):
  // gm(gr(m), K, J), -1 none
  DvceArray1D<int> gr;
  Kokkos::View<int ***, DevMemSpace> gm;
  KOKKOS_INLINE_FUNCTION int Mb(const int m, const int J, const int K) const {
    if (gm.extent(0) == 0 || J < 0 || K < 0 || K >= gm.extent_int(1) ||
        J >= gm.extent_int(2)) {return m;}
    const int b = gm(gr(m),K,J);
    return (b < 0) ? m : b;
  }
  // the sub-ray feet (CscFeet) of the (cell, direction)s with S > 1: foot fh(i) + fo(m,
  // k, j, i, d) of local shell i (fo -1: S = 1), held in ft (5 per foot) for feet fw(0)
  // .. fw(1) - 1 (the window; outside it traced inline)
  Kokkos::View<int *****, LayoutWrapper, DevMemSpace> fo;
  Kokkos::View<int64_t *, DevMemSpace> fh, fw;
  DvceArray1D<Real> ft;
  KOKKOS_INLINE_FUNCTION const Real *Feet(const int m, const int k, const int j,
                                          const int i, const int d, const int S) const {
    if (S < 2 || ft.extent(0) == 0) {return nullptr;}
    const int o = fo(m,k,j,i,d);
    if (o < 0) {return nullptr;}
    const int64_t a = fh(i) + o;
    if (a < fw(0) || a + S*S > fw(1)) {return nullptr;}
    return &ft(5*(a - fw(0)));
  }
  // (CscBuild only) the donors' box of each active (m, k, j, i, d)'s gather, rb(.., 5 d +
  // e): J - jg low, high, K - kg low, high, the donor shells' bits (iu - i + 1); e = 0
  // of -128: unknown (empty: none)
  Kokkos::View<int8_t *****, LayoutWrapper, DevMemSpace> rb;
  // false: reader (m, k, j, i, d) of this block cannot read donor (iu, J, K) of a raw
  // (wj, wk: wrapped along a periodic direction, as CscReaders compares) global column
  KOKKOS_INLINE_FUNCTION bool Can(const int m, const int k, const int j, const int i,
                                  const int d, const int jg, const int kg, const int iu,
                                  const int J, const int K, const bool wj,
                                  const bool wk) const {
    if (rb.extent(0) == 0 || k < 0 || j < 0 || i < 0 || k >= rb.extent_int(1) ||
        j >= rb.extent_int(2) || i >= rb.extent_int(3)) {return true;}
    const int o = 5*d;
    if (rb(m,k,j,i,o) == -128) {return true;}
    if (iu - i + 1 < 0 || iu - i + 1 > 2 || !((rb(m,k,j,i,o+4) >> (iu - i + 1)) & 1)) {
      return false;
    }
    auto hit = [](const int lo, const int hi, const int v, const int n, const bool w) {
      if (!w) {return lo <= v && v <= hi;}
      if (hi - lo + 1 >= n) {return true;}
      return lo + CscGeo::Wrap(v - lo, n) <= hi;
    };
    return hit(jg + rb(m,k,j,i,o), jg + rb(m,k,j,i,o+1), J, g.n2, wj) &&
           hit(kg + rb(m,k,j,i,o+2), kg + rb(m,k,j,i,o+3), K, g.n3, wk);
  }
  // (the table's shell flags are the mesh's inner / outer shell: other flags, 0)
  KOKKOS_INLINE_FUNCTION int Sv(const int m, const int k, const int j, const int i,
                                const int d, const bool first, const bool top) const {
    if (sv.extent(0) == 0 || k < 0 || j < 0 || i < 0 || k >= sv.extent_int(1) ||
        j >= sv.extent_int(2) || i >= sv.extent_int(3)) {return 0;}
    if (first != (((x1f(m) & 1) != 0) && i == 0) ||
        top != (((x1f(m) & 2) != 0) && i == sv.extent_int(3) - 1)) {return 0;}
    return sv(m,k,j,i,d);
  }
  KOKKOS_INLINE_FUNCTION bool Dom(const int ig, const int jg, const int kg) const {
    return zg.extent(0) == 0 ||
           zg((static_cast<int64_t>(g.K(kg))*g.n2 + g.J(jg))*n1g + ig) != 0;
  }
};

// the step of one (cell, direction) in a sweep (sp, slab: sc_sph_sweep_body.inc; cs:
// sc_cs_shell.inc): the balanced conservative backward-Euler update of the intensity
// state, I (q + chi + L') = q I^n + B + sum_u (w_u/ds) P_u with P = phi I the value the
// ray array carries; returns P.  Band cell (k, j) (+ c.ks, c.js: the slot maps' cell),
// global (jg, kg), the active cell (ck, cj, ci); lc ln chi; rd(iu, J, K) the donor's P
// (dfd: it waits, nothing is written)
template <typename VX, typename RD>
KOKKOS_INLINE_FUNCTION
Real CscCell(const CscK &csc_, const Real nx, const Real ny, const Real nz, const int m,
             const int k, const int j, const int i, const int d, const int jg,
             const int kg, const int ck, const int cj, const int ci, const bool first,
             const bool top, const Real wd, const Real lnc, const VX &cx1v,
             const VX &cx1f, const RD &rd, bool &dfd, const bool vec = false) {
  const bool m3 = (csc_.mode == 3), unit = (csc_.mode > 0) && !m3;
  const int ig0 = csc_.ox(m) - (i - ci);   // (global shell of shell i: ig0 + i)
  // a MOM cell (C2): P = its given value, phi = 1 (1 in the balance); its gather from
  // the DOM donors is the back-flow G (in nx)
  const bool dom = csc_.Dom(ig0 + i, jg, kg);
  // (the slots; a MOM cell without one has no DOM reader nor donor)
  const int st = csc_.st(m,k+csc_.ks,j+csc_.js,i);
  const int sd = csc_.sd(m,k+csc_.ks,j+csc_.js,i);
  if (!dom && unit) {return 1.0;}
  if (st < 0) {return 0.0;}
  Real cb, sb;   // (O(v/c): chi (1 - n.beta), source (1 + n.beta)^3)
  csc_.Beta(m, k + csc_.ks, j + csc_.js, i, nx, ny, nz, cb, sb);
  const bool src = !unit && !m3 && dom;
  const Real sl = (src && csc_.sr.extent(0)) ? csc_.sr(m,k+csc_.ks,j+csc_.js,i)*sb :
                  0.0;   // (the local source)
  Real g = src ? csc_.bt(sd,d) + sl : 0.0;
  if (csc_.em && src) {   // (csc_emit: emission at T^n)
    const Real t2 = csc_.tl(m,ck,cj,ci)*csc_.tl(m,ck,cj,ci);
    g += csc_.op(m,VET_OP_P,k+csc_.ks,j+csc_.js,i)*cb*sb*csc_.arad*t2*t2;
  }
  if (csc_.mir && src) {   // (mirror walls: last step's energy in; hrflux: its
    // rate, CscStep)
    g += csc_.in(st,csc_.n+d)*(csc_.o2 ? 1.0 : csc_.q)/
         (csc_.g.Vol(cx1f, m, i, jg, kg)*wd);
  }
  int jb, kb;
  Real ga = 0.0, gi = (unit || !dom) ? 0.0 : csc_.bt(sd,d);   // (o2: inflow)
  const int Sg = csc_.Sv(m, ck, cj, ci, d, first, top);
  if (vec) {   // (an S > 1 item on CscLanes' lanes, CscBin: the same terms in order)
    CscVisitF<kCscLanes>(csc_.g, nx, ny, nz, m, i, jg, kg, first, top, cx1v, cx1f, Sg,
                         csc_.Feet(m, ck, cj, ci, d, Sg), nullptr, jb, kb,
                         [&](const int iu, const int J, const int K, const Real a,
                             const Real v) {
      ga += a;
      if (iu < 0) {
        if (unit) {g += (iu == -4 && csc_.mir) ? a*csc_.rw(m,ck,cj,ci) : a;}
        return;
      }
      if ((!dom && !csc_.Dom(ig0 + iu, J, K)) || (m3 && ig0 + iu < csc_.icut)) {return;}
      if (!dfd) {
        g += a*v;
        gi += a*v;
      }
    }, [&](const int iu, const int J, const int K) -> Real {
      if (iu < 0 || (!dom && !csc_.Dom(ig0 + iu, J, K)) ||
          (m3 && ig0 + iu < csc_.icut)) {return 0.0;}
      return rd(iu, J, K);
    });
  } else {
    CscVisitF(csc_.g, nx, ny, nz, m, i, jg, kg, first, top, cx1v, cx1f, Sg,
              csc_.Feet(m, ck, cj, ci, d, Sg), nullptr, jb, kb,
              [&](const int iu, const int J, const int K, const Real a) {
      ga += a;
      if (iu < 0) {   // (inflow: in B, unit in the balance; mirror walls: rw)
        if (unit) {g += (iu == -4 && csc_.mir) ? a*csc_.rw(m,ck,cj,ci) : a;}
        return;
      }
      if ((!dom && !csc_.Dom(ig0 + iu, J, K)) || (m3 && ig0 + iu < csc_.icut)) {return;}
      const Real v = rd(iu, J, K);
      if (!dfd) {
        g += a*v;
        gi += a*v;
      }
    });
  }
  if (dfd) {return 0.0;}
  if (!dom) {
    csc_.nx(st,d) = g;
    return csc_.ps(st,d);
  }
  const Real lc = csc_.lt(sd,d);
  if (m3) {   // (Q less the limited donors' deficit, P; ph (1 - R) I_o out)
    const Real a = csc_.t2a, q = csc_.q, io = csc_.nx(st,csc_.oo+d);
    const Real x = csc_.nx(st,d) - csc_.in(st,d) + (lc*io - csc_.gs(st,d))/q;
    const Real p = a*(lc*io/q + fmax(-x, 0.0));
    const Real qn = csc_.in(st,d) + a*((csc_.gs(st,d) - g)/q + fmax(x, 0.0));
    const Real r = (p > qn) ? (1.0 - 1.0e-12)*qn/p : 1.0;
    // (nothing limited here nor upwind: the unlimited form, Q - P to round-off)
    const Real v = csc_.in(st,d) + a*(csc_.nx(st,d) - csc_.in(st,d));
    csc_.in(st,d) = (r < 1.0 || g != 0.0 || v < 0.0) ? qn - r*p : v;
    csc_.gs(st,d) = r*io;
    return csc_.ph(sd,d)*(1.0 - r)*io;
  }
  if (csc_.sg && !unit) {csc_.gs(st,d) = g - sl;}   // (sdirk2 stage 1)
  if (csc_.mode == 1) {
    const Real ph = (lc > 0.0) ? g/lc : 0.0;
    csc_.ph(sd,d) = ph;
    return ph;
  }
  const Real ex = exp(lnc)*cb;
  const Real v = unit ? ((lc > 0.0) ? g/lc : 1.0) :
                 (csc_.q*csc_.in(st,d) + g)/(csc_.q + ex + lc);
  if (!csc_.o2 || unit || !(ga > 0.0)) {
    csc_.nx(st,d) = v;
    if (csc_.o2 && !unit) csc_.nx(st,csc_.oo+d) = v;
    return csc_.ph(sd,d)*v;
  }
  // (o2: I_o = kp I + (1 - kp) I_in, I_in = gi/ga the gathered inflow, kp of the
  // chord's steady optical depth t = chi/ga in [1, 2], limited to the largest kp >= 1
  // with I_o >= 0: (q + chi + L kp) I_o = a0 + kp (a1 - a0) is linear in kp, a1 = q I^n
  // + g >= 0 its value at kp = 1 (continuous)
  const Real ii = gi/ga, t = ex/ga, et = -expm1(-t);
  const Real kt = fmin((t < 1.0e-3) ? 2.0 - t/3.0 + t*t/36.0 : et/(1.0 - et/t),
                       csc_.k2);
  const Real a0 = ii*(csc_.q + ex), a1 = csc_.q*csc_.in(st,d) + g;
  const Real kp = (a1 < a0) ? fmin(kt, a0/(a0 - a1)) : kt;
  if (kp < kt && (!vec || CscLane<kCscLanes>() == 0)) {
    Kokkos::atomic_add(&csc_.o2n(0), 1.0);
  }
  const Real v2 = (a1 - lc*(1.0 - kp)*ii)/(csc_.q + ex + lc*kp);
  csc_.nx(st,d) = v2;
  csc_.nx(st,csc_.oo+d) = fmax(kp*v2 + (1.0 - kp)*ii, 0.0);
  return csc_.ph(sd,d)*csc_.nx(st,csc_.oo+d);
}

// the reads of the csc gather of (m, k, j, d) at shell i (band k, j; l = i - is) in
// ScCand's form, f(iu, kk, kk, jj, jj, d) per donor (band index): the exact halo lists'
// and the band's marks
template <typename VX, typename TD, typename FN>
KOKKOS_INLINE_FUNCTION
void CscCand(const CscK &c, const ScLG &lg, const VX &cx1v, const VX &cx1f, const TD &dir,
             const int m, const int k, const int j, const int d, const int i, const int l,
             const int n1, const int js, const int ks, const int lcut, const FN &f) {
  const int sj = lg.Sj(m, js), sk = lg.Sk(m, ks);
  int jb, kb;
  CscVisit(c.g, dir(d,0), dir(d,1), dir(d,2), m, i, j + sj, k + sk,
           l == 0 && (c.x1f(m) & 1), l == n1 - 1 && (c.x1f(m) & 2), cx1v, cx1f, jb, kb,
           [&](const int iu, const int J, const int K, const Real) {
    if (iu >= 0) {f(iu, K - sk, K - sk, J - sj, J - sj, d);}
  });
}

}  // namespace radvet

#endif  // RAD_VET_RAYS_SC_CSC_HPP_
