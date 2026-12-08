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

namespace radvet {

// the FV-DO cell and face rules, shared by the sweep and the face sums
struct ScFv {
  RadiationVet::ScIView vi;
  RadiationVet::ScTdK td;
  DvceArray5D<Real> cs, iw;   // ln chi, ln S (band); the rays' state E, F
  DvceArray2D<Real> dir;
  DvceArray4D<Real> bmi;      // the inner x1 face's beams (ImplBeamInit)
  Kokkos::Array<int, 4> bmr;
  Kokkos::Array<Real, 3> dx;
  Kokkos::Array<int, 3> nx;
  Kokkos::Array<bool, 3> per;
  int is = 0, js = 0, ks = 0, i0 = 0, wb = 0, nax = 2, bmn = 0;   // (i0: vgd_scut)
  bool emi = false, bfc = false, slp = true;
  Real iemit = 0.0, ihi = 0.0, alpha = 0.0, ic = 1.0;

  KOKKOS_INLINE_FUNCTION
  Real I(const int d, const int c[3]) const {
    return vi(0,d,c[2] + wb,c[1] + wb,c[0] + is);
  }
  KOKKOS_INLINE_FUNCTION
  Real Chi(const int c[3]) const {return exp(cs(0,0,c[2] + wb,c[1] + wb,c[0] + is));}
  KOKKOS_INLINE_FUNCTION
  Real S(const int c[3]) const {return exp(cs(0,1,c[2] + wb,c[1] + wb,c[0] + is));}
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
      const Real s0 = S(c), sb = S(b);
      v = fmax((bfc ? 1.5*s0 - 0.5*sb : s0) + fabs(dir(d,0))*(s0 - sb)/(dx[0]*Chi(c)),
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
