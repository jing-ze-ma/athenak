#ifndef RAD_VET_RAYS_SC_FV_HPP_
#define RAD_VET_RAYS_SC_FV_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_fv.hpp
//! \brief <rad_vet>/ray_fv: the FV-DO cell and face rules (ScFv), shared by the sweeps
//! and the face sums (rays/sc_fv_sweep.cpp; the face and shape rules are documented
//! there).  Made by RadiationVet::ScFvMake.

#include "athena.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"

namespace radvet {

// the FV-DO cell and face rules, shared by the sweep and the face sums
struct ScFv {
  RadiationVet::ScIView vi;
  RadiationVet::ScTdK td;
  DvceArray5D<Real> cs, iw;   // ln chi, ln S (band); the rays' state E, F
  DvceArray5D<Real> bv;       // a moving gas's beta (VetRayBeta; dop)
  DvceArray2D<Real> dir;
  DvceArray4D<Real> bmi;      // the inner x1 face's beams (ImplBeamInit)
  Kokkos::Array<int, 4> bmr;
  Kokkos::Array<Real, 3> dx;
  Kokkos::Array<int, 3> nx;
  Kokkos::Array<bool, 3> per;
  int is = 0, js = 0, ks = 0, i0 = 0, wb = 0, nax = 2, bmn = 0;   // (i0: vgd_scut)
  bool emi = false, bfc = false, slp = true, dop = false;
  Real iemit = 0.0, ihi = 0.0, alpha = 0.0, ic = 1.0;

  KOKKOS_INLINE_FUNCTION
  Real I(const int d, const int c[3]) const {
    return vi(0,d,c[2] + wb,c[1] + wb,c[0] + is);
  }
  KOKKOS_INLINE_FUNCTION
  Real Chi(const int c[3]) const {return exp(cs(0,0,c[2] + wb,c[1] + wb,c[0] + is));}
  KOKKOS_INLINE_FUNCTION
  Real S(const int c[3]) const {return exp(cs(0,1,c[2] + wb,c[1] + wb,c[0] + is));}
  // a moving gas: direction d sees chi Gamma and S Gamma^-4 (ScGam, ScGam4)
  KOKKOS_INLINE_FUNCTION
  Real Gam(const int d, const int c[3], const bool s4) const {
    const int k = c[2] + ks, j = c[1] + js, i = c[0] + is;
    return s4 ? ScGam4(bv, dop, 0, k, j, i, dir(d,0), dir(d,1), dir(d,2))
              : ScGam(bv, dop, 0, k, j, i, dir(d,0), dir(d,1), dir(d,2));
  }
  // the neighbour of c on side hi of axis a; false at a mesh face (x1, open) or the cut
  KOKKOS_INLINE_FUNCTION
  bool Nb(const int a, const int hi, int c[3]) const {
    c[a] += hi ? 1 : -1;
    if (c[a] >= ((a == 0) ? i0 : 0) && c[a] < nx[a]) return true;
    if (!per[a]) return false;
    c[a] = (c[a] < 0) ? nx[a] - 1 : 0;
    return true;
  }
  KOKKOS_INLINE_FUNCTION
  Real E(const int c[3]) const {
    return fmax(iw(0,VET_IW_EN,c[2] + ks,c[1] + js,c[0] + is), 0.0);
  }
  // theta of cell c toward its face on side s (+1 high, -1 low) of axis a
  KOKKOS_INLINE_FUNCTION
  Real Th(const int c[3], const int a, const Real s) const {
    int lo[3] = {c[0], c[1], c[2]}, hi[3] = {c[0], c[1], c[2]};
    if (!slp || !Nb(a, 0, lo) || !Nb(a, 1, hi)) return 0.0;
    const Real p0 = E(c), dl = p0 - E(lo), dr = E(hi) - p0;
    if (!(dl*dr > 0.0) || !(p0 > 0.0)) return 0.0;
    const Real sg = fmin(fmin(2.0*fabs(dl), 2.0*fabs(dr)), 0.5*fabs(dl + dr));
    return fmin(sg/(2.0*p0), 1.0)*((dl > 0.0) ? s : -s);
  }
  KOKKOS_INLINE_FUNCTION
  Real W(const Real ca, const Real cb, const int a) const {
    return 1.0/(1.0 + alpha*fmin(ca, cb)*dx[a]);
  }
  // the coefficient of I_U in the face value (U = u, D = w; axis a, side s of u)
  KOKKOS_INLINE_FUNCTION
  Real Fc(const int u[3], const int w[3], const int a, const Real s,
          const Real ww) const {
    const Real eu = E(u), q = (eu > 0.0) ? E(w)/eu : 1.0;
    return 0.5*(1.0 + ww)*(1.0 + Th(u, a, s)) + 0.5*(1.0 - ww)*q*(1.0 + Th(w, a, -s));
  }
  // the direction's own slope: face = A x + B sigma(x) of the cell's intensity x,
  // sigma = minmod(x - p, 2 m) >= -x, m = the larger of e and r x in x - p's direction
  // (p = I_U, e = I_U - I_UU of the upwind cells along the axis, this sweep; r x = the
  // downwind difference as the moments see it, r = E_D/E_U - 1); the thick blend in A
  struct Lf {Real a = 1.0, b = 0.0, p = 0.0, e = 0.0, r = 0.0;};
  KOKKOS_INLINE_FUNCTION
  static Real V(const Lf &l, const Real x) {
    const Real dl = x - l.p, m = 2.0*((dl > 0.0) ? fmax(l.e, l.r*x) : fmin(l.e, l.r*x));
    if (!(dl*m > 0.0)) return l.a*x;
    return l.a*x + l.b*fmax((fabs(dl) < fabs(m)) ? dl : m, -x);
  }
  // the face of cell u toward side s of axis a in direction d (no downwind cell: I_u)
  KOKKOS_INLINE_FUNCTION
  Lf Ff(const int d, const int u[3], const int a, const Real s) const {
    Lf l;
    int w[3] = {u[0], u[1], u[2]}, v[3] = {u[0], u[1], u[2]};
    if (!Nb(a, s > 0.0, w)) return l;
    const Real ww = W(Chi(u), Chi(w), a), eu = E(u), q = (eu > 0.0) ? E(w)/eu : 1.0;
    l.a = 0.5*(1.0 + ww) + 0.5*(1.0 - ww)*q*(1.0 + Th(w, a, -s));
    if (slp && Nb(a, s < 0.0, v)) {
      l.p = I(d, v);
      l.b = 0.25*(1.0 + ww);
      l.r = q - 1.0;
      if (Nb(a, s < 0.0, v)) l.e = l.p - I(d, v);
    }
    return l;
  }
  // the sweep's cell (a1, a2, a3) of direction d's upwind order (a1 from the cut): the
  // outflow faces are piecewise linear in I (the slope's branches), so
  // G(x) = (q + chi) x + sum_a ca (Phi_out,a(x) - Phi_in,a) - chi S - q g rises with x:
  // its root is bracketed between the branch points, linear in between
  KOKKOS_INLINE_FUNCTION
  void Cell(const int d, const int a1, const int a2, const int a3) const {
    if (a1 < 0 || a1 >= nx[0] - i0) return;
    const Real nv[3] = {dir(d,0), dir(d,1), dir(d,2)};
    const int c[3] = {(nv[0] < 0.0) ? nx[0] - 1 - a1 : i0 + a1,
                      (nv[1] < 0.0) ? nx[1] - 1 - a2 : a2,
                      (nv[2] < 0.0) ? nx[2] - 1 - a3 : a3};
    const Real chi = Chi(c)*Gam(d, c, false);
    const int kb = c[2] + wb, jb = c[1] + wb, ib = c[0] + is;
    const Real s0 = S(c)*Gam(d, c, true), g = td.In(s0, 0, d, kb, jb, ib);
    Real iv = g;
    if (!(td.q < 0.0)) {
      const Real num = chi*s0 + td.q*g, den = td.q + chi;
      Lf lf[3];
      Real ca[3] = {0.0, 0.0, 0.0}, fin = 0.0;
      for (int a = 0; a < nax; ++a) {
        if (nv[a] == 0.0) continue;
        const int up = (nv[a] > 0.0);   // the downwind side is high
        const Real s = up ? 1.0 : -1.0;
        int u[3] = {c[0], c[1], c[2]};
        ca[a] = fabs(nv[a])/dx[a];
        fin += ca[a]*(Nb(a, 1 - up, u) ? V(Ff(d, u, a, s), I(d, u))
                                         : Bc(d, a, 1 - up, c));
        lf[a] = Ff(d, c, a, s);
      }
      auto gx = [&](const Real x) {
        Real r = den*x - num - fin;
        for (int a = 0; a < nax; ++a) r += ca[a]*V(lf[a], x);
        return r;
      };
      Real xl = 0.0, gl = -num - fin, xh = -1.0, gh = 0.0;
      for (int a = 0; a < nax; ++a) {
        const Real p = lf[a].p, e = 2.0*lf[a].e, r = 2.0*lf[a].r;   // (the branch points)
        const Real bp[6] = {p, 0.5*p, p + e, -e, e/r, p/(1.0 - r)};
        for (int k = 0; k < 6 && lf[a].b > 0.0; ++k) {
          const Real x = bp[k];
          if (!(x > 0.0) || !isfinite(x)) continue;
          const Real gv = gx(x);
          if (gv <= 0.0 && x > xl) {xl = x; gl = gv;}
          if (gv > 0.0 && (xh < 0.0 || x < xh)) {xh = x; gh = gv;}
        }
      }
      if (xh < 0.0) {xh = xl + fmax(xl, (num + fin)/den); gh = gx(xh);}
      iv = (gl < 0.0) ? xl - gl*(xh - xl)/(gh - gl) : xl;
    }
    vi(0,d,kb,jb,ib) = iv;
  }
  // inflow through the mesh face of axis a (hi: the high face) of boundary cell c:
  // x1 below: at a ray cut the diffusion-limit intensity E + 3 n . F/c (ThickI) of the
  // cell below (one value for the sweep and the face sums); at the mesh face the
  // emission, else ScInnerFace's S_f + |n_1| (-dS/dx)/chi, plus beams; the bath above
  // (RayFaceSums); vacuum elsewhere
  KOKKOS_INLINE_FUNCTION
  Real Bc(const int d, const int a, const int hi, const int c[3]) const {
    if (a != 0) return 0.0;
    if (hi) return ihi;
    if (i0 > 0) {
      constexpr Real e[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
      const int k = c[2] + ks, j = c[1] + js, i = i0 - 1 + is;
      const Real f[3] = {iw(0,VET_IW_F1,k,j,i), iw(0,VET_IW_F2,k,j,i),
                         iw(0,VET_IW_F3,k,j,i)};
      const Real n[3] = {dir(d,0), dir(d,1), dir(d,2)};
      return ThickI(e, f, fmax(iw(0,VET_IW_EN,k,j,i), 0.0), ic, n);
    }
    Real v = iemit;
    if (!emi) {
      const int b[3] = {i0 + 1, c[1], c[2]};
      const Real s0 = S(c)*Gam(d, c, true), sb = S(b)*Gam(d, b, true);
      const Real ch = Chi(c)*Gam(d, c, false);
      v = fmax((bfc ? 1.5*s0 - 0.5*sb : s0) + fabs(dir(d,0))*(s0 - sb)/(dx[0]*ch),
               0.0);
    }
    for (int q = 0; q < bmn; ++q) {
      if (d == bmr[q]) v += bmi(0,q,(bmi.extent_int(2) > 1) ? c[2] : 0,c[1]);
    }
    return v;
  }
};

}  // namespace radvet

#endif  // RAD_VET_RAYS_SC_FV_HPP_
