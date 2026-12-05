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
  int sm = 0;                    // a phi wedge: its seams turn the directions (CscK mu),
                                 // shifts up to sm periods (0: 2 pi or the slab)
  int tg = 0;                    // sp theta-periodic: the band depth of the seam's
                                 // interpolated ghosts (CscK ta, te, tw; 0: none)
  Real x2a = 0.0, dx2 = 1.0, x3a = 0.0, dx3 = 1.0;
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
      for (int c = 0; c < 3; ++c) {q[r][c] = slab ? ((r == c) ? 1.0 : 0.0) : qq[r][c];}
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
    const Real th = Th(tg ? jg : J(jg)), ph = Ph(sm ? kg : K(kg));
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
    // (|.|: a reader beyond the mesh past a pole, outflow only)
    return (b*b*b - a*a*a)/3.0*fabs(cos(t0) - cos(t1))*dx3;
  }
};

// the gather of cell (i, jg, kg) of block m in direction n (first: the mesh's inner
// shell, top: its outer shell), as f(iu, J, K, a): a donor (J, K) of shell iu read with
// coefficient a (per unit length), or a share without a donor: iu = -1 none swept, -2
// the inner face, -3 the top face, -4 beyond a theta wall (inflow 0, the face's, the
// bath's, the mirror's).  The cell's lateral extent is split into S x S sub-rays (S = 1 where the
// back-projection of its corners spans at most a cell: the sweep's bilinear stencil; up
// to 8 where it stretches, so every upstream cell lies under some reader); each sub-ray,
// share 1/S^2, is traced back along n to the upwind shell (an outward one above the
// first shell to the shell below where its line reaches it, else to its own, turned) and
// read bilinearly in (theta, phi) index space over the donors already swept (renormal-
// ised; the outward branch is not swept yet in the inward pass and on the own shell).
// jb, kb: the 2 x 2 base of the centre's foot (the halo's read box)
template <typename VX, typename FN>
KOKKOS_INLINE_FUNCTION
void CscVisit(const CscGeo &g, const Real nx, const Real ny, const Real nz, const int m,
              const int i, const int jg, const int kg, const bool first, const bool top,
              const VX &cx1v, const VX &cx1f, int &jb, int &kb, const FN &f) {
  const Real r = cx1v(m,i);
  const Real dmin = 0.5*(cx1f(m,i+1) - cx1f(m,i));   // (the floor of a chord)
  Real th = 0.0, ph = 0.0, mr = nx;
  if (!g.slab) {
    th = g.Th(jg);
    ph = g.Ph(kg);
    mr = nx*sin(th)*cos(ph) + ny*sin(th)*sin(ph) + nz*cos(th);
  }
  const bool inw = (mr < 0.0);
  // one (sub-)ray at lateral offsets (a, b) of the cell, share w: its upwind shell
  // (-2 / -3: a face), chord t; with feet (fj, fk) when tr
  const Real twopi = 2.0*M_PI;
  auto trace = [&](const Real a, const Real b, int &iu, Real &t, Real &fj, Real &fk) {
    if (g.slab) {
      const Real amr = fabs(nx);
      iu = inw ? (top ? -3 : i + 1) : (first ? -2 : i - 1);
      const Real rf = inw ? cx1f(m,i+1) : cx1f(m,i);
      t = (iu < 0) ? 2.0*fabs(rf - r)/amr : fabs(cx1v(m,iu) - r)/amr;
      fj = jg + a - t*ny/g.dx2;
      fk = kg + b - (g.z3 ? t*nz/g.dx3 : 0.0);
      return;
    }
    const Real tq = th + a*g.dx2, pq = ph + b*g.dx3, sq = sin(tq), cq = cos(tq);
    const Real x0 = r*sq*cos(pq), y0 = r*sq*sin(pq), z0 = r*cq;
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
    Real dph = atan2(y, x) - ph;
    dph -= twopi*floor((dph + M_PI)/twopi);
    fj = jg + (acos(fmin(fmax(z/rr, -1.0), 1.0)) - th)/g.dx2;
    fk = kg + dph/g.dx3;
  };
  int iu;
  Real t, fj, fk;
  trace(0.0, 0.0, iu, t, fj, fk);
  jb = static_cast<int>(floor(fj));
  kb = static_cast<int>(floor(fk));
  // the sub-ray count from the corners' spread
  int S = 1;
  if (!g.slab) {
    Real ja = fj, jz = fj, ka = fk, kz = fk;
    for (int q = 0; q < 4; ++q) {
      int iq;
      Real tq, fjq, fkq;
      trace((q % 2) ? 0.5 : -0.5, (q < 2) ? -0.5 : 0.5, iq, tq, fjq, fkq);
      if (iq != iu) {S = 8;}   // (a cell split between two upwind shells)
      if (iq < 0 || iq != iu) {continue;}
      ja = fmin(ja, fjq); jz = fmax(jz, fjq); ka = fmin(ka, fkq); kz = fmax(kz, fkq);
    }
    const Real ext = fmax(jz - ja, kz - ka);
    S = (S < 8) ? ((ext > 1.5) ? ((ext >= 7.0) ? 8 : static_cast<int>(ceil(ext)) + 1) : 1)
                : 8;
  }
  const Real w0 = 1.0/(S*S);
  for (int sa = 0; sa < S; ++sa) {
    for (int sb = 0; sb < ((g.slab && !g.z3) ? 1 : S); ++sb) {
      const Real a = (S == 1) ? 0.0 : (sa + 0.5)/S - 0.5;
      const Real b = (S == 1) ? 0.0 : (sb + 0.5)/S - 0.5;
      const Real w = (g.slab && !g.z3) ? 1.0/S : w0;
      trace(a, b, iu, t, fj, fk);
      if (iu < 0) {
        f(iu, 0, 0, w/fmax(t, dmin));
        continue;
      }
      const Real d = fmax(t, dmin);
      const int j0 = static_cast<int>(floor(fj)), k0 = static_cast<int>(floor(fk));
      const Real uj = fj - j0, uk = (g.slab && !g.z3) ? 0.0 : fk - k0;
      const bool win = inw || (iu == i);
      Real wq[4], ws = 0.0, wv = 0.0;
      for (int q = 0; q < 4; ++q) {
        const int J = j0 + (q % 2), K = k0 + (q/2);
        wq[q] = ((q % 2) ? uj : 1.0 - uj)*((q < 2) ? 1.0 - uk : uk);
        if (!(wq[q] > 0.0)) {continue;}
        if (g.Out(J, K)) {
          ws += wq[q];
          wv += wq[q];
          wq[q] = 0.0;
        } else if (!win || g.Mr(nx, ny, nz, J, K) < 0.0) {
          ws += wq[q];
        } else {
          wq[q] = 0.0;
        }
      }
      if (!(ws > 0.0)) {
        f(-1, 0, 0, w/d);
        continue;
      }
      if (wv > 0.0) {f(-4, 0, 0, w*wv/(ws*d));}
      for (int q = 0; q < 4; ++q) {
        if (wq[q] > 0.0) {f(iu, j0 + (q % 2), k0 + (q/2), w*wq[q]/(ws*d));}
      }
    }
  }
}

// the sweep's capture (sc_sph_sweep_shell.inc): I^n and the new state, the loss table,
// the inflow source, the balance factor phi, q = 1/(c dt) and the geometry; on = false:
// the static closure sweep.  mode 0: a step (the ray array holds P = phi I); 1: phi
// (q = chi = 0, unit inflow, the unbalanced gather); 2: the balance check (q = chi = 0,
// unit inflow: I = 1)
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
  KOKKOS_INLINE_FUNCTION bool Dom(const int ig, const int jg, const int kg) const {
    return zg.extent(0) == 0 ||
           zg((static_cast<int64_t>(g.K(kg))*g.n2 + g.J(jg))*n1g + ig) != 0;
  }
};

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
           l == lcut && (c.x1f(m) & 1), l == n1 - 1 && (c.x1f(m) & 2), cx1v, cx1f, jb, kb,
           [&](const int iu, const int J, const int K, const Real) {
    if (iu >= 0) {f(iu, K - sk, K - sk, J - sj, J - sj, d);}
  });
}

}  // namespace radvet

#endif  // RAD_VET_RAYS_SC_CSC_HPP_
