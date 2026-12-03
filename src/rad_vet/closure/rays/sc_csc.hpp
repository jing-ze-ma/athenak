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
#include "rad_vet/closure/rays/sc_ray.hpp"

namespace radvet {

// the global lateral geometry: sp (theta, phi) or the slab's (x2, x3), uniform
struct CscGeo {
  int slab = 0, z3 = 1;          // Cartesian slab; an x3 extent
  int n2 = 1, n3 = 1;            // global cells along x2, x3
  int p2 = 0, p3 = 1;            // periodic along x2, x3 (else vacuum beyond)
  Real x2a = 0.0, dx2 = 1.0, x3a = 0.0, dx3 = 1.0;
  KOKKOS_INLINE_FUNCTION Real Th(const int jg) const {
    return x2a + (static_cast<Real>(jg) + 0.5)*dx2;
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
  // n . r_hat at a global cell (the sweep's pass test)
  KOKKOS_INLINE_FUNCTION Real Mr(const Real nx, const Real ny, const Real nz,
                                 const int jg, const int kg) const {
    if (slab) {return nx;}
    const Real th = Th(J(jg)), ph = Ph(K(kg));
    const Real st = sin(th), ct = cos(th), sp = sin(ph), cp = cos(ph);
    return nx*st*cp + ny*st*sp + nz*ct;
  }
  // the cell volume (the slab's per unit cross-section dx2 dx3 of its x1 width)
  template <class VF>
  KOKKOS_INLINE_FUNCTION Real Vol(const VF &x1f, const int m, const int i,
                                  const int jg) const {
    const Real a = x1f(m,i), b = x1f(m,i+1);
    if (slab) {return b - a;}
    const Real t0 = x2a + static_cast<Real>(jg)*dx2, t1 = t0 + dx2;
    return (b*b*b - a*a*a)/3.0*(cos(t0) - cos(t1))*dx3;
  }
};

// the gather of one (cell, direction): kind 1 shell iu (typ 1, or 3 turned),
// 2 inner-face inflow, 3 top inflow; chord ds (inflow: to the image cell centre); the
// corners (k0 + q/2*dk, j0 + q%2) on global unwrapped indices, weights w (0: not read),
// wv the weight of the corners beyond a vacuum edge (inflow)
struct CscSt {
  int kind = 0, iu = 0, j0 = 0, k0 = 0, dk = 1;
  Real ds = 1.0, wv = 0.0;
  Real w[4] = {0.0, 0.0, 0.0, 0.0};
};

// the sweep's chord and upwind point of cell (i, jg, kg) of block m (sc_sph_sweep_body.inc
// with layout_invariant_mode: the same arithmetic, so the same reads); first: the mesh's
// inner shell, top: its outer shell
template <typename VX>
KOKKOS_INLINE_FUNCTION
void CscFoot(const CscGeo &g, const Real nx, const Real ny, const Real nz, const int m,
             const int i, const int jg, const int kg, const bool first, const bool top,
             const VX &cx1v, const VX &cx1f, CscSt &s) {
  s.kind = 0;
  const Real r = cx1v(m,i);
  Real th = 0.0, ph = 0.0, st = 0.0, ct = 0.0, sp = 0.0, cp = 1.0, mr = nx;
  if (!g.slab) {
    th = g.Th(jg);
    ph = g.Ph(kg);
    st = sin(th); ct = cos(th); sp = sin(ph); cp = cos(ph);
    mr = nx*st*cp + ny*st*sp + nz*ct;
  }
  const bool inw = (mr < 0.0);
  const Real amr = fabs(mr), zr = r*amr, p2 = fmax(r*r - zr*zr, 0.0);
  if (inw && top) {
    const Real rt = cx1f(m,i+1);
    s.ds = 2.0*(g.slab ? (rt - r)/amr : (sqrt(fmax(rt*rt - p2, 0.0)) - zr));
    s.kind = 3;
    return;
  }
  // no upstream cell: the tangent at the centre, or every corner of the other branch
  // (below): the ray enters as from a vacuum edge (inflow 0; unit in the balance)
  auto none = [&](const Real dsn) {
    s.kind = 1;
    s.iu = i;
    s.ds = dsn;
    s.wv = 1.0;
  };
  if (!g.slab && !inw && zr < 1.0e-12*r) {   // tangent at the centre
    none(cx1f(m,i+1) - cx1f(m,i));
    return;
  }
  int typ, iu;
  Real ds, dso;
  if (g.slab) {
    typ = (!inw && first) ? 2 : 1;
    iu = inw ? (i + 1) : ((typ == 2) ? i : (i - 1));
    ds = fabs(((typ == 2) ? cx1f(m,i) : cx1v(m,iu)) - r)/amr;
  } else {
    ScRayChord(inw, first ? 0 : 1, 0, m, i, zr, p2, cx1v, cx1f, false, typ, iu, ds, dso);
  }
  if (typ == 2) {
    s.kind = 2;
    s.ds = 2.0*ds;
    return;
  }
  Real fjg, fkg;
  if (g.slab) {
    fjg = jg - ds*ny/g.dx2;
    fkg = kg - (g.z3 ? ds*nz/g.dx3 : 0.0);
  } else {
    const Real xu = r*st*cp - ds*nx, yu = r*st*sp - ds*ny, zu = r*ct - ds*nz;
    const Real ru = sqrt(xu*xu + yu*yu + zu*zu);
    const Real thu = acos(fmin(fmax(zu/ru, -1.0), 1.0));
    const Real twopi = 2.0*M_PI;
    Real dph = atan2(yu, xu) - ph;
    dph -= twopi*floor((dph + M_PI)/twopi);
    fjg = jg + (thu - th)/g.dx2;
    fkg = kg + dph/g.dx3;
  }
  s.j0 = static_cast<int>(floor(fjg));
  s.k0 = static_cast<int>(floor(fkg));
  s.dk = (g.slab && !g.z3) ? 0 : 1;
  const Real uj = fjg - floor(fjg), uk = fkg - floor(fkg);
  // a corner not yet swept is dropped and the rest renormalised: the outward branch
  // when the ray reads in the inward pass or its own shell (turned); an outward ray from
  // the shell below reads both branches (the inward one is final after pass 1), so the
  // near-tangent cells keep their readers.  A corner beyond a vacuum edge keeps its
  // weight and reads 0
  const bool want_in = inw || (typ == 3);
  Real ws = 0.0, wv = 0.0;
  for (int q = 0; q < 4; ++q) {
    const int jq = s.j0 + (q % 2), kq = s.k0 + (q/2)*s.dk;
    Real wq = ((q % 2) ? uj : 1.0 - uj)*((q < 2) ? 1.0 - uk : uk);
    if (g.Out(jq, kq)) {
      ws += wq;
      wv += wq;
      wq = 0.0;
    } else {
      if (!want_in || g.Mr(nx, ny, nz, jq, kq) < 0.0) {
        ws += wq;
      } else {
        wq = 0.0;
      }
    }
    s.w[q] = wq;
  }
  if (!(ws > 0.0)) {
    none(ds);
    return;
  }
  for (int q = 0; q < 4; ++q) {s.w[q] /= ws;}
  s.wv = wv/ws;
  s.kind = 1;
  s.iu = iu;
  s.ds = ds;
}

// the sweep's capture (sc_sph_sweep_shell.inc): I^n and the new state, the loss table,
// the inflow source, the balance factor phi, q = 1/(c dt) and the geometry; on = false:
// the static closure sweep.  mode 0: a step (the ray array holds P = phi I); 1: phi
// (q = chi = 0, unit inflow, the unbalanced gather); 2: the balance check (q = chi = 0,
// unit inflow: I = 1)
struct CscK {
  bool on = false;
  int mode = 0;
  Real q = 0.0;
  int ks = 0, js = 0;             // band k, j + (ks, js): the cell index of in, nx
  DvceArray5D<Real> in, nx;       // (m, d, k, j, i) cells with ghosts
  DvceArray5D<Real> lt, bt, ph;   // (m, d, k, j, i) active cells
  CscGeo g;
};

}  // namespace radvet

#endif  // RAD_VET_RAYS_SC_CSC_HPP_
