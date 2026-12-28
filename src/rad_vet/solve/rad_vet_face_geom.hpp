#ifndef RAD_VET_SOLVE_RAD_VET_FACE_GEOM_HPP_
#define RAD_VET_SOLVE_RAD_VET_FACE_GEOM_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_face_geom.hpp
//! \brief device functions on faces: areas, metric, seams and slots

#include <cmath>

#include "reconstruct/wb_recon.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn Real DirDuu
//! \brief u.D.u of the Eddington tensor along u = g(m, gs..gs+2, k,j,i), for
//! <hydro>/rad_signal_speed

KOKKOS_INLINE_FUNCTION
Real DirDuu(const DvceArray5D<Real> &s, const CsGeoArrays &g, const int gs,
            const int m, const int k, const int j, const int i) {
  Real d = 0.0;
  for (int a = 0; a < 3; ++a) {
    for (int b = 0; b < 3; ++b) {
      d += g(m,gs+a,k,j,i)*g(m,gs+b,k,j,i)*s(m,CLN_D11+((a == b) ? a : 2 + a + b),k,j,i);
    }
  }
  return d;
}

//! \brief DirDuu along the cell's face normal of the sweep a = 1 (xi) or 2 (eta) on the
//! cubed sphere: nhat_xi = (e_xi - c e_eta)/s, nhat_eta = (e_eta - c e_xi)/s from the
//! unit tangents CLG_E (the signal speed's direction is the face normal, not the tangent)
KOKKOS_INLINE_FUNCTION
Real DirDuuNormal(const DvceArray5D<Real> &s, const CsGeoArrays &g, const int a,
                  const int m, const int k, const int j, const int i) {
  const int p = CLG_E + 3*(a - 1), q = CLG_E + 3*(2 - a);
  Real c = 0.0, n[3];
  for (int b = 0; b < 3; ++b) c += g(m,p+b,k,j,i)*g(m,q+b,k,j,i);
  const Real is = 1.0/sqrt(1.0 - c*c);
  for (int b = 0; b < 3; ++b) n[b] = (g(m,p+b,k,j,i) - c*g(m,q+b,k,j,i))*is;
  Real d = 0.0;
  for (int x = 0; x < 3; ++x) {
    for (int y = 0; y < 3; ++y) d += n[x]*n[y]*
                                    s(m,CLN_D11+((x == y) ? x : 2 + x + y),k,j,i);
  }
  return d;
}

//----------------------------------------------------------------------------------------
//! \fn Real SphFaceFactor
//! \brief spherical-polar metric of face (k,j,i) normal to dir: q = 0 inverse centre
//! distance, q = 1 inverse radius, q = 2, 3 curvature coefficient h of cell L, R in
//! d_n(D_nn E) + transverse + (h_L E_L + h_R E_R)/(2 r):
//!   r faces:     h = 2 D_rr - D_thth - D_phph + cot(theta) D_rth
//!   theta faces: h = cot(theta_f) (D_thth - D_phph) + 3 D_rth
//!   phi faces:   none (torque form, so L_z changes only by boundary torques)
//! q = 4: s = 1/r_f (r), cot(theta_f)/(2 r) (theta), so P enters as (1/dx +- s) P_R,L,
//! the discrete (1/A) d_n(A P).  D = I/3 uniform is exactly steady

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real SphFaceFactor(const SA &x, const int q, const int dir, const int m,
                   const int k, const int j, const int i) {
  if (q == 0) {
    return (dir == 2) ? x.area[2](m,k,j,i)/x.vol(m,k,j,i) : 1.0/x.dxf[dir](m,k,j,i);
  }
  if (dir == 2 && q >= 2) return 0.0;   // (phi faces: torque form, FaceStress)
  // (a theta-periodic seam face takes one cot in both copies: single-valued flux)
  const BoundaryFlag pf = BoundaryFlag::periodic;
  const bool sm = (dir == 1) &&
                  ((j == x.js && x.mbc(m,BoundaryFace::inner_x2) == pf) ||
                   (j == x.je + 1 && x.mbc(m,BoundaryFace::outer_x2) == pf));
  if (q == 4) {
    return (dir == 0) ? 1.0/x.x1f(m,i) :
           (sm ? 0.5*x.cseam/x.x1v(m,i) : 0.5/(x.tg(m,1,j)*x.x1v(m,i)));
  }
  if (q == 1) return 1.0/((dir == 0) ? x.x1f(m,i) : x.x1v(m,i));
  const int kc = (q == 2) ? k - (dir == 2) : k, jc = (q == 2) ? j - (dir == 1) : j;
  const int ic = (q == 2) ? i - (dir == 0) : i;
  auto d = [&](const int n) {return x.cs(m,CLN_D11+n,kc,jc,ic);};
  if (dir == 0) {
    return 2.0*d(0) - d(1) - d(2) + (x.multi_d ? d(3)/x.tg(m,0,jc) : 0.0);
  }
  if (sm) return (d(1) - d(2))*x.cseam + 3.0*d(3);
  return (d(1) - d(2))/x.tg(m,1,j) + 3.0*d(3);
}

//----------------------------------------------------------------------------------------
//! \fn Real DivW
//! \brief weight of the low (side 0) or high (side 1) face flux in the divergence of
//! cell (k,j,i): 1/dx_d; A_f/V on curved meshes, on the cubed sphere with the hydro's
//! curved radial area (not the closed vector areas of CsGeometry)

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real DivW(const SA &x, const int dir, const int m, const int k, const int j,
          const int i, const int side) {
  if (!x.geo) return InvDx(x, dir, m);
  const auto &a = (x.cub && dir == 0) ? x.ae0 : x.area[dir];
  return a(m,k+side*(dir == 2),j+side*(dir == 1),i+side*(dir == 0))/x.vol(m,k,j,i);
}

//! \brief divergence of face values fl, fh along dir (DivW); CellVolume: cell volume

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real DivF(const SA &x, const int dir, const int m, const int k, const int j,
          const int i, const Real fl, const Real fh) {
  if (!x.geo) return InvDx(x, dir, m)*(fh - fl);
  return DivW(x, dir, m, k, j, i, 1)*fh - DivW(x, dir, m, k, j, i, 0)*fl;
}

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real CellVolume(const SA &x, const int m, const int k, const int j, const int i) {
  return x.geo ? x.vol(m,k,j,i) : 1.0/(InvDx(x, 0, m)*InvDx(x, 1, m)*InvDx(x, 2, m));
}

//----------------------------------------------------------------------------------------
//! \fn Real FaceDnn
//! \brief n.D.n of cell (k,j,i), n the normal of face (kf,jf,iff): D_dir,dir off the
//! cubed sphere

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real FaceDnn(const SA &x, const int dir, const int m, const int kf,
             const int jf, const int iff, const int k, const int j, const int i) {
  if (!x.cub) return x.cs(m,CLN_D11+dir,k,j,i);
  Real d = 0.0;
  for (int a = 0; a < 3; ++a) {
    for (int b = 0; b < 3; ++b) {
      d += CsG<CLG_N>(x, m,3*dir+a,kf,jf,iff)*CsG<CLG_N>(x, m,3*dir+b,kf,jf,iff)*
           x.cs(m,CLN_D11+((a == b) ? a : 2 + a + b),k,j,i);
    }
  }
  return d;
}

//----------------------------------------------------------------------------------------
//! \struct FaceMet
//! \brief metric of a face momentum row: a (P_R - P_L)/v + s (P_R + P_L)
//! + hr (h_L P_L + h_R P_R), h of SphFaceFactor:
//!   Cartesian:       a = 1/dx, v = 1, s = hr = 0;
//!   spherical polar: a = SphFaceFactor q = 0, v = 1, s its q = 4, hr half its q = 1;
//!   cubed sphere:    a = the face's area, v = V_f (owners' half cells), s = hr = 0.  A
//!   radial face takes the hydro's r^2 Omega (as V_f), not its vector area r^2 |S|
//!   (|S|/Omega - 1 = O(dtheta^2) varies over the panel)

struct FaceMet {Real a, v, s, hr;};

template <typename SA>
KOKKOS_INLINE_FUNCTION
FaceMet FaceMetric(const SA &x, const int dir, const int m, const int k,
                   const int j, const int i) {
  const int kl = k - (dir == 2), jl = j - (dir == 1);
  if (x.cub) {
    return {(dir == 0) ? x.ae0(m,k,j,i) : x.area[dir](m,k,j,i),
            0.5*(x.g(m,CLG_F+3,k,j,i) + x.g(m,CLG_F+3,kl,jl,i - (dir == 0))), 0.0, 0.0};
  }
  if (!x.sph) return {x.geo ? 1.0/x.dxf[dir](m,k,j,i) : InvDx(x, dir, m), 1.0, 0.0, 0.0};
  return {SphFaceFactor(x, 0, dir, m, k, j, i), 1.0, SphFaceFactor(x, 4, dir, m, k, j, i),
          0.5*SphFaceFactor(x, 1, dir, m, k, j, i)};
}

//----------------------------------------------------------------------------------------
//! \fn int CsSlot
//! \brief cubed sphere: face (kf,jf,iff) of cell (k,j,i) (far: the other face of its
//! family) in the owner's axes: returns 2 q + hi (family q, hi = owner's upper face),
//! s = +-1 the owner's normal along ours (a seam ghost's axes may be swapped/flipped)

KOKKOS_INLINE_FUNCTION
int CsSlotQ(const DvceArray5D<Real> &g, const int dir, const int m, const int kf,
            const int jf, const int iff, const int k, const int j, const int i,
            Real &s) {
  Real t2 = 0.0, t3 = 0.0;
  for (int c = 0; c < 3; ++c) {
    t2 += g(m,CLG_F+c,k,j,i)*g(m,CLG_N+3*dir+c,kf,jf,iff);
    t3 += g(m,CLG_F+4+c,k,j,i)*g(m,CLG_N+3*dir+c,kf,jf,iff);
  }
  const int q = (fabs(t2) > fabs(t3)) ? 1 : 2;
  s = (((q == 1) ? t2 : t3) > 0.0) ? 1.0 : -1.0;
  return q;
}

template <typename SA>
KOKKOS_INLINE_FUNCTION
int CsSlot(const SA &x, const int dir, const int m, const int kf,
           const int jf, const int iff, const int k, const int j, const int i,
           const bool far, Real &s) {
  s = 1.0;
  const bool up = (dir == 0) ? (iff > i) : ((dir == 1) ? (jf > j) : (kf > k));
  if (dir == 0) return (up != far) ? 1 : 0;
  // (CsSlotQ of the face's cell on this side, CLG_Q)
  const int b = static_cast<int>(x.g(m,CLG_Q,kf,jf,iff)) >> (4*(dir - 1) + 2*up);
  const int q = 1 + (b & 1);
  s = (b & 2) ? 1.0 : -1.0;
  return 2*q + (((up == (s > 0.0)) != far) ? 1 : 0);
}

//----------------------------------------------------------------------------------------
//! \fn Real AreaRatio
//! \brief A_d/A_f, the area at the donor's centre over the face's: (r_d/r_f)^2 on radial
//! faces, r_d the volume centroid x1v (both spheres), sin/sin_f on spherical-polar theta
//! faces, the cubed sphere's lateral faces its own family's mean area (CLG_A).
//! The face flux FaceBracket fits h+- to is already the face's on every face
//! (the rays book it there),
//! so the interior faces take no further area term; an open r end's half ranges are the
//! end cell's own and take it there (FaceWeights)

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real AreaRatio(const SA &x, const int dir, const int m, const int k,
               const int j, const int i, const int kd, const int jd, const int id) {
  if (x.cub && dir > 0) {
    Real sd;
    return CsG<CLG_A>(x, m,CsSlot(x, dir, m, k, j, i, kd, jd, id, false, sd)/2,
                         kd,jd,id)/x.area[dir](m,k,j,i);
  }
  return (dir == 0) ? x.x1v(m,id)*x.x1v(m,id)/(x.x1f(m,i)*x.x1f(m,i))
                    : x.tg(m,2,jd)/x.tg(m,3,j);
}

//----------------------------------------------------------------------------------------
//! \fn Real FaceNormalPart
//! \brief normal component n.v of work vector v..v+2 of cell (k,j,i) at face (kf,jf,iff)

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real FaceNormalPart(const SA &x, const int v, const int dir, const int m,
                    const int kf, const int jf, const int iff, const int k, const int j,
                    const int i) {
  if (!x.cub) return x.w(m,v+dir,k,j,i);
  Real d = 0.0;
  for (int b = 0; b < 3; ++b) d += CsG<CLG_N>(x, m,3*dir+b,kf,jf,iff)*x.w(m,v+b,k,j,i);
  return d;
}

//----------------------------------------------------------------------------------------
//! \fn Real CsFaceS
//! \brief cubed sphere: the closed vector area S (|S| sa) of face s of cell
//! (k,j,i) along dir: lateral A n; x1 r_f^2 K, K = -(the column's lateral A n)/(r_+^2 -
//! r_-^2), so sum_f S_f = 0 per cell: the rays' r-face area over r_f^2 (vgd_cfa, from
//! the mesh's inner face: layout invariant along x1); returns DivW's area A

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real CsFaceS(const SA &x, const int dir, const int m, const int k, const int j,
             const int i, const int s, Real sv[3], Real &sa) {
  const int kf = k + s*(dir == 2), jf = j + s*(dir == 1), iff = i + s*(dir == 0);
  const Real af = (dir == 0) ? x.ae0(m,kf,jf,iff) : x.area[dir](m,kf,jf,iff);
  sa = 0.0;
  for (int b = 0; b < 3; ++b) {
    sv[b] = dir ? af*CsG<CLG_N>(x, m,3*dir+b,kf,jf,iff)
                : SQR(x.x1f(m,iff))*x.cfa(m,b,k-x.ks,j-x.js);
    sa += sv[b]*sv[b];
  }
  sa = std::sqrt(sa);
  return af;
}

//----------------------------------------------------------------------------------------
//! \fn Real SeamShare
//! \brief the share (CLG_L, CsSeamShift) of the cells next along the seam, (tk, tj), in
//! the stress of face (k,j,i): every product at a seam face's centre (0 elsewhere)

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real SeamShare(const SA &x, const int dir, const int m, const int k, const int j,
               const int i, int &tk, int &tj) {
  const Real lam = (x.cub && dir > 0) ? CsG<CLG_L>(x, m,dir-1,k,j,i) : 0.0;
  tk = (dir == 1)*((lam > 0.0) ? 1 : -1);
  tj = (dir == 2)*((lam > 0.0) ? 1 : -1);
  return fabs(lam);
}

//----------------------------------------------------------------------------------------
//! \fn bool IsBoundaryFace
//! \brief true for a face on a physical (non-periodic) boundary

template <typename SA>
KOKKOS_INLINE_FUNCTION
bool IsBoundaryFace(const SA &x, const int dir, const int m, const int k,
                    const int j, const int i) {
  if (SA::inr) return false;   // (such a kernel asks for its own faces only)
  const int pos = (dir == 0) ? i : ((dir == 1) ? j : k);
  const int lo = (dir == 0) ? x.is : ((dir == 1) ? x.js : x.ks);
  const int hi = (dir == 0) ? x.ie + 1 : ((dir == 1) ? x.je + 1 : x.ke + 1);
  return (pos == lo && FaceBc(x, m, 2*dir) != VET_IBC_PERIODIC) ||
         (pos == hi && FaceBc(x, m, 2*dir+1) != VET_IBC_PERIODIC);
}

//----------------------------------------------------------------------------------------
//! \struct FaceGrid
//! \brief the range of a kernel over the faces of one direction

struct FaceGrid {int nmb1, ks, ke, js, je, is, ie;};

}  // namespace radvet
#endif  // RAD_VET_SOLVE_RAD_VET_FACE_GEOM_HPP_
