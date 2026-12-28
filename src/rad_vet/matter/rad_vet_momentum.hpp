#ifndef RAD_VET_MATTER_RAD_VET_MOMENTUM_HPP_
#define RAD_VET_MATTER_RAD_VET_MOMENTUM_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_momentum.hpp
//! \brief device functions of the momentum and L_z exchange and of the gas state.

#include <cmath>
#include <cstdio>
#include <functional>
#include <string>
#include "rad_vet/solve/rad_vet_rows.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void CsVector
//! \brief cubed sphere: the cell vector u from its six face projections p (c = w p,
//! face 2 q + s) by weighted least squares, (sum w n n^T) u = sum c n; exact for uniform
//! u; lateral normals less their r_hat part (radial u exact)

template <typename SA>
KOKKOS_INLINE_FUNCTION
void CsVector(const SA &x, const int m, const int k, const int j,
              const int i, const Real c[6], const Real w[6], Real u[3]) {
  Real a[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0} };
  Real b[3] = {0.0, 0.0, 0.0};
  for (int q = 0; q < 3; ++q) {
    for (int s = 0; s < 2; ++s) {
      const int kf = k + s*(q == 2), jf = j + s*(q == 1), iff = i + s*(q == 0);
      Real n[3], nr = 0.0;
      for (int r = 0; r < 3; ++r) {
        n[r] = CsG<CLG_N>(x, m,3*q+r,kf,jf,iff);
        nr += n[r]*x.g(m,CLG_R+r,k,j,i);
      }
      for (int r = 0; r < 3; ++r)
        n[r] -= (q > 0) ? nr*x.g(m,CLG_R+r,k,j,i) : 0.0;
      for (int r = 0; r < 3; ++r) {
        b[r] += c[2*q+s]*n[r];
        for (int t = 0; t < 3; ++t) a[r][t] += w[2*q+s]*n[r]*n[t];
      }
    }
  }
  // (Cramer, written out: no runtime-indexed local)
  Real ca[3][3];
  ca[0][0] = a[1][1]*a[2][2] - a[1][2]*a[2][1];
  ca[0][1] = a[1][2]*a[2][0] - a[1][0]*a[2][2];
  ca[0][2] = a[1][0]*a[2][1] - a[1][1]*a[2][0];
  ca[1][0] = a[2][1]*a[0][2] - a[2][2]*a[0][1];
  ca[1][1] = a[2][2]*a[0][0] - a[2][0]*a[0][2];
  ca[1][2] = a[2][0]*a[0][1] - a[2][1]*a[0][0];
  ca[2][0] = a[0][1]*a[1][2] - a[0][2]*a[1][1];
  ca[2][1] = a[0][2]*a[1][0] - a[0][0]*a[1][2];
  ca[2][2] = a[0][0]*a[1][1] - a[0][1]*a[1][0];
  const Real det = a[0][0]*ca[0][0] + a[0][1]*ca[0][1] + a[0][2]*ca[0][2];
  for (int t = 0; t < 3; ++t) u[t] = (ca[0][t]*b[0] + ca[1][t]*b[1] + ca[2][t]*b[2])/det;
}

//! \fn void CellVector
//! \brief cell vector u from its six face values c: the mean of each family's two
//! faces; on the cubed sphere CsVector with unit weights

template <typename SA>
KOKKOS_INLINE_FUNCTION
void CellVector(const SA &x, const int m, const int k, const int j,
                const int i, const Real c[6], Real u[3]) {
  if (x.cub) {
    const Real w[6] = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
    CsVector(x, m, k, j, i, c, w, u);
    return;
  }
  for (int q = 0; q < 3; ++q) u[q] = 0.5*(c[2*q] + c[2*q+1]);
}

//----------------------------------------------------------------------------------------
//! \fn Real FaceShare
//! \brief cell (k,j,i)'s share of its face's (side 0 low, 1 high) momentum term (normal
//! to dir): half, or (x.hi) by chi, chi_c/(chi_L + chi_R); on curvilinear meshes each
//! half cell its absorption of V_f F

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real FaceShare(const SA &x, const int dir, const int m, const int k, const int j,
               const int i, const int side) {
  const int o = 2*side - 1, ko = k + o*(dir == 2), jo = j + o*(dir == 1);
  const int io = i + o*(dir == 0);
  const Real xc = x.op(m,VET_OP_T,k,j,i), xs = xc + x.op(m,VET_OP_T,ko,jo,io);
  Real wt = (x.hi && xs > 0.0) ? xc/xs : 0.5;
  if (x.hi && x.geo) {
    const Real vc = x.cub ? x.g(m,CLG_F+3,k,j,i) : x.vol(m,k,j,i);
    const Real vo = x.cub ? x.g(m,CLG_F+3,ko,jo,io) : x.vol(m,ko,jo,io);
    const Real xv = xc*vc + x.op(m,VET_OP_T,ko,jo,io)*vo;
    wt = (xv > 0.0) ? 0.5*xc*(vc + vo)/xv : 0.5;
  }
  return wt;
}

//----------------------------------------------------------------------------------------
//! \fn Real FaceMomentumChange
//! \brief momentum the radiation gives cell (k,j,i) along dir over the stage, in
//! conservative form: per face -[(F - G)/c^2 + h div(D E)], shared half and half
//! (FaceShare).  cf, wf: each face's term and weight; tq: its whole term

template <bool kFs = false, typename SA>
KOKKOS_INLINE_FUNCTION
Real FaceMomentumChange(const SA &x, const int e, const int dir, const int m,
                        const int k, const int j, const int i, Real *mag = nullptr,
                        Real *cf = nullptr, Real *wf = nullptr, Real *tq = nullptr) {
  // (kFs: x.fs and x.fa known set: stored face fluxes and terms read)
  const bool fs = kFs || x.fs, fa = kFs || x.fa;
  const int dk = (dir == 2), dj = (dir == 1), di = (dir == 0);
  Real dm = 0.0;
  for (int side = 0; side < 2; ++side) {
    const int kf = k + side*dk, jf = j + side*dj, iff = i + side*di;
    const Real f = fs ? x.fc[dir](m,CLF_N,kf,jf,iff) :
                   FaceFluxCall(x, e, dir, m, kf, jf, iff, true);
    const Real g = x.fc[dir](m,CLF_G,kf,jf,iff);
    const Real xc = x.op(m,VET_OP_T,k,j,i);
    Real wt = FaceShare(x, dir, m, k, j, i, side);
    if (x.hi && IsBoundaryFace(x, dir, m, kf, jf, iff)) {
      // (boundary flux: the inner half cell's absorption of it, chi dx/2)
      const Real db = 0.5*x.h*xc*f/x.c;
      dm += db;
      if (cf) {
        cf[side] = db;
        wf[side] = 0.5;
      }
      if (tq) tq[side] = 2.0*db;
      continue;
    }
    const Real tu = fa ? x.fc[dir](m,CLF_PT,kf,jf,iff) : ((f - g)/(x.c*x.c) +
                    x.h*FaceStressCall(x, e, dir, m, kf, jf, iff, true) -
                    (fs ? x.h*x.fc[dir](m,CLF_N+1,kf,jf,iff) : 0.0));
    if (tq) tq[side] = tu;
    const Real t = wt*tu;
    dm -= t;
    if (cf) {
      cf[side] = -t;
      wf[side] = wt;
    }
    // (mag: the size of its terms, for the round-off level of dm)
    auto de = [&](const int kk, const int jj, const int ii) {
      return fabs(x.cs(m,CLN_D11+dir,kk,jj,ii)*x.w(m,e,kk,jj,ii));
    };
    const Real id = x.geo ? 1.0/x.dxf[dir](m,kf,jf,iff) : InvDx(x, dir, m);
    if (mag) *mag += 0.5*((fabs(f) + fabs(g))/(x.c*x.c) + x.h*id*
                          (de(kf,jf,iff) + de(kf-dk,jf-dj,iff-di)));
  }
  return dm;
}

//----------------------------------------------------------------------------------------
//! \fn Real DiagD
//! \brief component D_ab of the Eddington tensor of cell (k,j,i)

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real DiagD(const SA &x, const int a, const int b, const int m, const int k,
           const int j, const int i) {
  return x.cs(m,CLN_D11+((a == b) ? a : 2 + a + b),k,j,i);
}

//----------------------------------------------------------------------------------------
//! \fn Real NumFaceDirs
//! \brief component b of the unit normal of face (kf,jf,iff) (e_dir off the cubed sphere)

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real NumFaceDirs(const SA &x, const int b, const int dir, const int m,
                 const int kf, const int jf, const int iff) {
  return x.cub ? CsG<CLG_N>(x, m,3*dir+b,kf,jf,iff) : ((b == dir) ? 1.0 : 0.0);
}

//----------------------------------------------------------------------------------------
//! \fn Real CsFrame
//! \brief cubed sphere: frame of y, rows r_hat, theta_hat = phi_hat x r_hat, phi_hat =
//! z x r_hat/|.| (y_cart = Q^T y).  Returns the L_z arm R = x1v |z x r_hat| (> 0: odd
//! panel resolutions are refused)

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real CsFrame(const SA &x, const int m, const int k, const int j, const int i,
             Real q[3][3]) {
  for (int c = 0; c < 3; ++c) q[0][c] = CsG<CLG_R>(x, m,c,k,j,i);
  const Real rho = std::sqrt(q[0][0]*q[0][0] + q[0][1]*q[0][1]);
  q[2][0] = -q[0][1]/rho;
  q[2][1] = q[0][0]/rho;
  q[2][2] = 0.0;
  q[1][0] = q[2][1]*q[0][2];
  q[1][1] = -q[2][0]*q[0][2];
  q[1][2] = q[2][0]*q[0][1] - q[2][1]*q[0][0];
  return x.x1v(m,i)*rho;
}

//! \fn Real LzArm
//! \brief the arm R of L_z = R p_phi of a cell vector p in the frame of y: spherical
//! polar x1v sin(theta), the cubed sphere CsFrame's; Cartesian |(x, y)| with the
//! cell centres where SolveArgs holds x2v, else 0
template <typename SA>
KOKKOS_INLINE_FUNCTION
Real LzArm(const SA &x, const int m, const int k, const int j, const int i) {
  Real q[3][3];
  if (!x.sph && !x.cub) {
    return (x.x2v.extent_int(0) > 0) ? sqrt(SQR(x.x1v(m,i)) + SQR(x.x2v(m,j))) : 0.0;
  }
  return x.cub ? CsFrame(x, m, k, j, i, q) : x.x1v(m,i)*x.tg(m,2,j);
}

//----------------------------------------------------------------------------------------
//! \fn void CsFamily
//! \brief cubed sphere: face family normals of the half-range closure: r_hat and the
//! mean normals of the x2 and x3 face pairs

template <typename SA>
KOKKOS_INLINE_FUNCTION
void CsFamily(const SA &x, const int m, const int k, const int j, const int i,
              Real nd[3][3]) {
  for (int d = 0; d < 3; ++d) {
    const int dk = (d == 2), dj = (d == 1);
    Real s = 0.0;
    for (int c = 0; c < 3; ++c) {
      nd[d][c] = (d == 0) ? CsG<CLG_R>(x, m,c,k,j,i) :
                 CsG<CLG_N>(x, m,3*d+c,k,j,i) + CsG<CLG_N>(x, m,3*d+c,k+dk,j+dj,i);
      s += nd[d][c]*nd[d][c];
    }
    for (int c = 0; c < 3; ++c) nd[d][c] /= std::sqrt(s);
  }
}

//----------------------------------------------------------------------------------------
//! The drag of gas on light that moves through it, exact in v/c: with X = F - a E (a:
//! AdvectCoeff, X = 0 for light at rest in the gas) and chi = kappa times the lab density,
//! chi (X + g g.X), g = sqrt(2) gamma beta.  (Sideways to beta the Lorentz transform gives
//! chi X, along it chi gamma^2 (1 + beta^2) X.)  At a face, solved for X_n: the normal
//! gradient's part is in the depth (DragDepth, KirchFaces), that of the gradient along the
//! face one of the lagged cross fluxes (SideDrag, FaceCross).  Exact in the cells' rows
//! (KdRow, SideDragSolve) and the gas's momentum (CellMomentumChange)

//! \fn Real DragDepth
//! \brief a face's depth in moving gas over that at rest: (1 + g^2)/(1 + g_t^2), g_t along
//! the face (b2, bn: beta^2, beta.n)

KOKKOS_INLINE_FUNCTION
Real DragDepth(const Real b2, const Real bn) {
  const Real s = 2.0/fmax(1.0 - b2, 0.25);
  return (1.0 + s*b2)/(1.0 + s*(b2 - bn*bn));
}

//----------------------------------------------------------------------------------------
//! \fn void DragAxes
//! \brief g of cell (k,j,i)'s beta along the axes of its F row (q: CsFrame's, cs)

template <typename SA>
KOKKOS_INLINE_FUNCTION
void DragAxes(const SA &x, const Real q[3][3], const int m, const int k, const int j,
              const int i, Real g[3]) {
  Real b[3], b2 = 0.0;
  for (int c = 0; c < 3; ++c) {
    b[c] = x.w(m,CLW_BT+c,k,j,i);
    b2 += b[c]*b[c];
  }
  const Real s = sqrt(2.0/fmax(1.0 - b2, 0.25));
  for (int c = 0; c < 3; ++c) {
    g[c] = s*(x.cub ? b[0]*q[c][0] + b[1]*q[c][1] + b[2]*q[c][2] : b[c]);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void SideDragSolve
//! \brief the change of a cell's F by the sideways drag, all three components at once:
//! (q + ct_b (1 + g_b^2)) d_b + ct_b g_b (g.(X + d) - g_b (X_b + d_b)) = 0, X = F - a E of
//! the rows without it, r their chi over ct0's (KdRow, with 1 + g_b^2)

KOKKOS_INLINE_FUNCTION
void SideDragSolve(const Real q, const Real ct0, const Real r[3], const Real g[3],
                   const Real xf[3], Real d[3]) {
  Real h[3], a = 0.0, s = 0.0, t = 0.0;
  for (int b = 0; b < 3; ++b) {
    const Real ct = ct0*r[b]/(1.0 + g[b]*g[b]);
    h[b] = ct*g[b]/(q + ct);
    a += h[b]*g[b];
    s += g[b]*xf[b];
    t += h[b]*g[b]*g[b]*xf[b];
  }
  s = (s + t)/(1.0 + a);   // (g.(X + d))
  for (int b = 0; b < 3; ++b) d[b] = -h[b]*(s - g[b]*xf[b]);
}

//----------------------------------------------------------------------------------------
//! \fn bool KdRow
//! \brief the depth of cell (k,j,i)'s F row along its axes over its own chi
//! times its width: the mean of its two faces' factors, so that the row's chi F is the
//! faces' tau_f F.  Cubed sphere: axes of CsFrame, one lateral number (the four lateral
//! faces' mean: their families are not the frame's axes).  false: 1, no switch

template <typename SA>
KOKKOS_INLINE_FUNCTION
bool KdRow(const SA &x, const int m, const int k, const int j, const int i, Real r[3]) {
  r[0] = r[1] = r[2] = 1.0;
  if (x.kd.extent_int(0) == 0) {return false;}
  for (int d = 0; d < x.nf; ++d) {
    r[d] = 0.5*(x.kd(m,d,k,j,i) + x.kd(m,d,k + (d == 2),j + (d == 1),i + (d == 0)));
  }
  if (x.cub) {r[1] = r[2] = 0.5*(r[1] + r[2]);}
  if (!x.feedback) {return true;}
  // (the faces' DragDepth out, 1 + g_d^2 of the row's own axis in; an axis without cells
  // has no faces: the drag alone)
  Real q[3][3] = {}, g[3], g2 = 0.0;
  if (x.cub) CsFrame(x, m, k, j, i, q);
  DragAxes(x, q, m, k, j, i, g);
  for (int d = 0; d < 3; ++d) g2 += g[d]*g[d];
  auto dep = [&](const Real gn) {return (1.0 + g2)/(1.0 + g2 - gn*gn);};
  Real lat = 0.0;   // (cs: the mean of the two lateral families)
  for (int d = 1; d < 3 && x.cub; ++d) {
    for (int s = 0; s < 2; ++s) {   // (both faces: neither end of the cell preferred)
      Real gn = 0.0;
      for (int b = 1; b < 3; ++b) {
        for (int c = 0; c < 3; ++c) {
          gn += g[b]*q[b][c]*CsG<CLG_N>(x, m,3*d+c,k + s*(d == 2),j + s*(d == 1),i);
        }
      }
      lat += 0.25*dep(gn);
    }
  }
  for (int d = 0; d < 3; ++d) {
    const Real a = 1.0 + g[d]*g[d];
    r[d] = (d < x.nf) ? r[d]*a/((x.cub && d > 0) ? lat : dep(g[d])) : a;
  }
  return true;
}

//----------------------------------------------------------------------------------------
//! \fn void CsDragDir
//! \brief cubed sphere: the direction CellMomentumChange gives the gas's drag v of cell
//! (k,j,i) (linear in v), as CsVector: the part along the x1 faces' normal K (the cell's
//! solid-angle centroid) goes along r_hat, c/(K.r_hat), in the meridional plane; the phi
//! part and L_z stay exact

template <typename SA>
KOKKOS_INLINE_FUNCTION
void CsDragDir(const SA &x, const int m, const int k, const int j, const int i,
               Real v[3]) {
  Real q[3][3], kc[2] = {0.0, 0.0}, f[3] = {0.0, 0.0, 0.0};
  CsFrame(x, m, k, j, i, q);
  for (int c = 0; c < 3; ++c) {
    for (int b = 0; b < 2; ++b) kc[b] += CsG<CLG_N>(x, m,c,k,j,i)*q[b][c];
    for (int b = 0; b < 3; ++b) f[b] += v[c]*q[b][c];
  }
  const Real kn = std::sqrt(kc[0]*kc[0] + kc[1]*kc[1]);
  const Real a = (f[0]*kc[0] + f[1]*kc[1])/kn;
  f[0] += a*(kn/kc[0] - kc[0]/kn);
  f[1] -= a*kc[1]/kn;
  for (int d = 0; d < 3; ++d) v[d] = f[0]*q[0][d] + f[1]*q[1][d] + f[2]*q[2][d];
}

//----------------------------------------------------------------------------------------
//! \fn void RayFlux
//! \brief rays' flux factor h = H/J from s_b = h+_b + h-_b: s; cubed sphere: solves
//! n_b . h = s_b (CsFamily normals)

template <typename SA>
KOKKOS_INLINE_FUNCTION
void RayFlux(const SA &x, const int m, const int k, const int j, const int i,
             const Real s[3], Real h[3]) {
  for (int b = 0; b < 3; ++b) h[b] = s[b];
  if (!x.cub) return;
  Real nd[3][3], c[3][3];   // c_b = n_{b+1} x n_{b+2}
  CsFamily(x, m, k, j, i, nd);
  for (int b = 0; b < 3; ++b) {
    const Real *p = nd[(b+1)%3], *q = nd[(b+2)%3];
    for (int e = 0; e < 3; ++e) c[b][e] = p[(e+1)%3]*q[(e+2)%3] - p[(e+2)%3]*q[(e+1)%3];
  }
  const Real det = nd[0][0]*c[0][0] + nd[0][1]*c[0][1] + nd[0][2]*c[0][2];
  for (int e = 0; e < 3; ++e) h[e] = (s[0]*c[0][e] + s[1]*c[1][e] + s[2]*c[2][e])/det;
}

//----------------------------------------------------------------------------------------
//! \fn void GasVector, GasMomentum
//! \brief gas momentum in the frame of y.  Cubed sphere: the hydro stores m_r = p.r_hat
//! and covariant m_a = p.e_a on non-orthogonal panel tangents: p_t = g^ab m_b e_a

template <typename SA>
KOKKOS_INLINE_FUNCTION
void GasVector(const SA &x, const int m, const int k, const int j,
               const int i, const Real u[3], Real p[3]) {
  for (int n = 0; n < 3; ++n) p[n] = u[n];
  if (!x.cub) return;
  Real q[3][3], pt[3], c = 0.0;
  CsFrame(x, m, k, j, i, q);
  for (int b = 0; b < 3; ++b) c += CsG<CLG_E>(x, m,b,k,j,i)*CsG<CLG_E>(x, m,3+b,k,j,i);
  const Real u1 = (p[1] - c*p[2])/(1.0 - c*c), u2 = (p[2] - c*p[1])/(1.0 - c*c);
  for (int b = 0; b < 3; ++b) {
    pt[b] = u1*CsG<CLG_E>(x, m,b,k,j,i) + u2*CsG<CLG_E>(x, m,3+b,k,j,i);
  }
  for (int a = 1; a < 3; ++a) p[a] = q[a][0]*pt[0] + q[a][1]*pt[1] + q[a][2]*pt[2];
}

//! (GasMomentum: GasVector of the hydro's momentum)
template <typename SA>
KOKKOS_INLINE_FUNCTION
void GasMomentum(const SA &x, const DvceArray5D<Real> &uh, const int m,
                 const int k, const int j, const int i, Real p[3]) {
  const Real u[3] = {uh(m,IM1,k,j,i), uh(m,IM2,k,j,i), uh(m,IM3,k,j,i)};
  GasVector(x, m, k, j, i, u, p);
}

//----------------------------------------------------------------------------------------
//! \fn void ComovingE
//! \brief the exchange of moving gas, G^0 - v.G = (kP a T^4 - kE E_0)/gamma, with
//! E_0 = gamma^2 (E - 2 beta.F/c + beta.P.beta), exact in beta: gm = 1/gamma, and
//! E_0/gamma = E - dop E - f2 (beta.F/c - (beta.a/c) E), the last 0 for light at rest in
//! the gas.  In: b2 = beta^2, ba = beta.a/c (AdvectCoeff: (beta^2 + beta.D.beta)/
//! (1 + beta^2)).  ex: E_0/E at F = 0 over gamma^2, the bound of 2 beta.F/(c E)

KOKKOS_INLINE_FUNCTION
void ComovingE(const Real b2, const Real ba, Real &gm, Real &dop, Real &f2, Real &ex) {
  gm = sqrt(fmax(1.0 - b2, 0.25));   // (|beta| >= 1/2 fails the solve, VetRayBeta)
  const Real g = 1.0/gm, xb = ba*(1.0 + b2) - b2;   // (xb = beta.D.beta)
  const Real h = b2*g*g/(g + 1.0) + g*b2;           // (gamma (1 + beta^2) - 1)
  dop = (h + xb)/(1.0 + h);
  f2 = 2.0*g;
  ex = 1.0 + xb;
}

//----------------------------------------------------------------------------------------
//! \fn void AtRest
//! \brief v + D v in a to v (1 - v.a/c^2) + D v (AdvectCoeff)

KOKKOS_INLINE_FUNCTION
void AtRest(const Real c, const Real v[3], Real a[3]) {
  const Real s = (v[0]*a[0] + v[1]*a[1] + v[2]*a[2])/
                 (c*c + v[0]*v[0] + v[1]*v[1] + v[2]*v[2]);
  for (int b = 0; b < 3; ++b) a[b] -= s*v[b];
}

//----------------------------------------------------------------------------------------
//! \fn void AdvectCoeff
//! \brief a = v (1 - v.a/c^2) + D v of cell (k,j,i), v in the frame of y: F = a E is the
//! flux of light at rest in the gas (the Lorentz transform's F_0 = 0, exact in v/c and
//! for any direction of v; v.a/c^2 = v.(v + D v)/(c^2 + v^2)).  Without v.a/c^2 trapped
//! light ran ahead of the gas by (v/c)^2 v

template <typename SA>
KOKKOS_INLINE_FUNCTION
void AdvectCoeff(const SA &x, const int m, const int k, const int j, const int i,
                 const Real v[3], Real a[3]) {
  if (!x.cub) {
    for (int b = 0; b < 3; ++b) {
      a[b] = v[b];
      for (int c = 0; c < 3; ++c) a[b] += DiagD(x, b, c, m, k, j, i)*v[c];
    }
    AtRest(x.c, v, a);
    return;
  }
  Real q[3][3], vc[3], ac[3];
  CsFrame(x, m, k, j, i, q);
  for (int b = 0; b < 3; ++b) vc[b] = v[0]*q[0][b] + v[1]*q[1][b] + v[2]*q[2][b];
  for (int b = 0; b < 3; ++b) {
    ac[b] = vc[b];
    for (int c = 0; c < 3; ++c) ac[b] += DiagD(x, b, c, m, k, j, i)*vc[c];
  }
  AtRest(x.c, vc, ac);
  for (int b = 0; b < 3; ++b) a[b] = q[b][0]*ac[0] + q[b][1]*ac[1] + q[b][2]*ac[2];
}

//----------------------------------------------------------------------------------------
//! \fn void GasChange
//! \brief hydro momentum change dh for a change dm in the frame of y (inverse of
//! GasMomentum; cubed sphere: dh_r = dm_r, covariant dh_a = dm_t.e_a)

template <typename SA>
KOKKOS_INLINE_FUNCTION
void GasChange(const SA &x, const int m, const int k, const int j,
               const int i, const Real dm[3], Real dh[3]) {
  for (int n = 0; n < 3; ++n) dh[n] = dm[n];
  if (!x.cub) return;
  Real q[3][3], dt[3];
  CsFrame(x, m, k, j, i, q);
  for (int b = 0; b < 3; ++b) dt[b] = dm[1]*q[1][b] + dm[2]*q[2][b];
  for (int a = 1; a < 3; ++a) {
    dh[a] = dt[0]*CsG<CLG_E>(x, m,3*(a-1),k,j,i) +
            dt[1]*CsG<CLG_E>(x, m,3*(a-1)+1,k,j,i) +
            dt[2]*CsG<CLG_E>(x, m,3*(a-1)+2,k,j,i);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void HcTauW
//! \brief weights of a cell value interpolated to the face linearly in optical depth,
//! wl = tau_R/(tau_L + tau_R) (half-cell depths), times the area ratio (AreaRatio):
//! (r/r_f)^2 on radial faces, sin/sin_f on sp's theta faces; tg: tau_L, tau_R and the two
//! ratios; hw: the half widths, each cell's own distance centre - face.  Cubed sphere,
//! lateral: one half width for both cells, the mean of their V/(2 A) along the normal, A
//! of their own families; at a panel seam (no common family) each cell's own distance to
//! the face's centre along the face's normal

template <typename SA>
KOKKOS_INLINE_FUNCTION
void HcTauW(const SA &x, const int dir, const int m, const int k, const int j,
            const int i, Real &wl, Real &wr, Real tg[4], Real *hw) {
  const int il = i - (dir == 0), jl = j - (dir == 1), kl = k - (dir == 2);
  const bool rad = (dir == 0 && x.geo), sq = rad && !x.str1;   // (sq: (r/r_f)^2)
  const bool th = x.sph && dir == 1;   // (the centroids' true distances)
  Real dl = 1.0, dr = 1.0;
  if (rad || th) {
    dl = rad ? x.x1f(m,i) - x.x1v(m,il) : x.x2f(m,j) - x.x2v(m,jl);
    dr = rad ? x.x1v(m,i) - x.x1f(m,i) : x.x2v(m,j) - x.x2f(m,j);
  }
  const Real tl = fmax(x.op(m,VET_OP_T,kl,jl,il), 0.0)*dl;
  const Real tr = fmax(x.op(m,VET_OP_T,k,j,i), 0.0)*dr;
  wl = (tl + tr > 0.0) ? tr/(tl + tr) : 0.5;
  wr = 1.0 - wl;
  Real gl = sq ? SQR(x.x1v(m,il)/x.x1f(m,i)) : 1.0;
  Real gr = sq ? SQR(x.x1v(m,i)/x.x1f(m,i)) : 1.0;
  const bool cl = x.cub && dir > 0;
  if (cl || (x.sph && dir == 1)) {
    gl = AreaRatio(x, dir, m, k, j, i, kl, jl, il);
    gr = AreaRatio(x, dir, m, k, j, i, k, j, i);
  }
  wl *= gl;
  wr *= gr;
  // (other faces: chi -> the half-cell depth)
  Real hd = (rad || th) ? 1.0 : 0.5/InvDx(x, dir, m);
  if (x.sph && !rad) hd *= x.x1v(m,i)*((dir == 2) ? x.tg(m,2,j) : 1.0);
  if (cl) {   // (AreaRatio x the face's area: the cell's own A)
    hd = 0.25*(x.g(m,CLG_F+3,kl,jl,il)/gl + x.g(m,CLG_F+3,k,j,i)/gr)/x.area[dir](m,k,j,i);
  }
  tg[0] = tl*hd, tg[1] = tr*hd, tg[2] = gl, tg[3] = gr;
  dl *= hd, dr *= hd;
  for (int s = 0; cl && CsG<CLG_L>(x, m,dir-1,k,j,i) != 0.0 && s < 2; ++s) {
    const int kc = s ? k : kl, jc = s ? j : jl;
    Real d = 0.0;
    for (int c = 0; c < 3; ++c) {
      d += CsG<CLG_N>(x, m,3*dir+c,k,j,i)*(CsG<CLG_X>(x, m,c,kc,jc,i) -
           CsG<CLG_M>(x, m,3*(dir-1)+c,k,j,i)/x.area[dir](m,k,j,i));
    }
    (s ? dr : dl) = fabs(d);
    tg[s] = fmax(x.op(m,VET_OP_T,kc,jc,i), 0.0)*fabs(d);
  }
  if (x.kd.extent_int(0) > 0) {   // (VetKirch, one number a face)
    tg[0] *= x.kd(m,dir,k,j,i);
    tg[1] *= x.kd(m,dir,k,j,i);
  }
  if (hw) hw[0] = dl, hw[1] = dr;
}

//----------------------------------------------------------------------------------------
//! \fn Real PressShare
//! \brief the weight w of the other cell's P at a face, P_f - P = w (P' - P), for the
//! lower (lo) or upper cell.  T = 3 int mu^2 e^-(t + t')/mu dmu: the part of the pressure
//! that crosses both halves, t and t' the two half depths (HcTauW), of light that is
//! nearly even in direction (assumed: a slanted beam crosses less, one along the normal
//! more).  Light that crosses is the mean of the two centres (1/2: no depth to weigh by),
//! the rest is linear in depth, t/(t + t').  The two sides' w add to 1: one value a face,
//! between the two P for any light

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real PressShare(const SA &x, const int dir, const int m, const int k, const int j,
                const int i, const bool lo) {
  const Real mu[4] = {0.06943184420297371, 0.33000947820757187, 0.6699905217924281,
                      0.9305681557970263};
  const Real wm[4] = {0.17392742256872692, 0.32607257743127307, 0.32607257743127307,
                      0.17392742256872692};
  Real wl, wr, tg[4];
  HcTauW(x, dir, m, k, j, i, wl, wr, tg);
  const Real tt = tg[0] + tg[1];
  if (!(tt > 0.0)) return 0.5;
  // (opaque halves: T < e^-42, below the round-off of 1 and of the share: the same bits)
  const Real wt = (lo ? tg[0] : tg[1])/tt;
  if (tt > 40.0 && wt > 2.0e-3) return wt;
  Real t = 0.0;
  for (int n = 0; n < 4; ++n) t += 3.0*wm[n]*mu[n]*mu[n]*exp(-tt/mu[n]);
  return 0.5*t + (1.0 - t)*(lo ? tg[0] : tg[1])/tt;
}

//----------------------------------------------------------------------------------------
//! \fn void OverlapFor
//! \brief f over the inner cells (inset by ng) while a ghost exchange is in flight, then
//! fin(), then the shell; ov = false: fin() then all (same values).  fd >= 0: over faces
//! normal to fd.  post: shell first, post(), inner, fin() (the sending side)

// (fin a std::function: nvcc takes no host lambda type in an extended lambda's parent)
template <typename F>
void OverlapFor(const std::string &nm, MeshBlockPack *pp, const bool ov, const F &f,
                const std::function<void()> &fin, const int fd = -1,
                const std::function<void()> &post = nullptr) {
  auto &id = pp->pmesh->mb_indcs;
  const int g = id.ng, nmb1 = pp->nmb_thispack - 1, is = id.is, js = id.js, ks = id.ks;
  const bool md = pp->pmesh->multi_d, td = pp->pmesh->three_d;
  const int nx[3] = {id.nx1, id.nx2, id.nx3};
  int n[3], lo[3], hi[3];
  for (int d = 0; d < 3; ++d) {
    const bool ac = (d == 0) || (d == 1 && md) || (d == 2 && td);
    n[d] = nx[d] + (d == fd);
    lo[d] = (fd < 0) ? (ac ? g : 0) : (d == fd);
    hi[d] = (fd < 0) ? (ac ? nx[d] - 1 - g : nx[d] - 1) : nx[d] - 1 - (d == fd);
  }
  const HaloShell sh(n[2], n[1], n[0], 0, lo[0], hi[0], lo[1], hi[1], lo[2], hi[2],
                     true, true);
  if (!ov || sh.Empty()) {
    if (!post) fin();
    par_for(nm, DevExeSpace(), 0, nmb1, ks, id.ke + (fd == 2), js, id.je + (fd == 1), is,
            id.ie + (fd == 0), f);
    if (post) post(), fin();
    return;
  }
  auto inner = [&]() {
    par_for(nm, DevExeSpace(), 0, nmb1, ks + sh.k0, ks + sh.k1, js + sh.j0, js + sh.j1,
            is + sh.i0, is + sh.i1, f);
  };
  if (!post) inner(), fin();
  par_for(nm + "_sh", DevExeSpace(), 0, nmb1, 0, sh.ncell-1,
  KOKKOS_LAMBDA(const int m, const int q) {
    int k, j, i;
    HaloShellCell(sh, q, k, j, i);
    f(m, ks + k, js + j, is + i);
  });
  if (post) post(), inner(), fin();
}

//! \fn ZalesakCapWarn
//! \brief warn when the Zalesak rounds hit their cap unconverged (E not bounded)
inline void ZalesakCapWarn(const char *who, const int cycle, const int t2s) {
  if (global_variable::my_rank == 0) {
    std::printf("CLEAN WARNING cycle %d t2s %d: %s Zalesak rounds at the cap 4096, R not "
                "converged (E above the floor not guaranteed)\n", cycle, t2s, who);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void FaceFrameGasMomentum
//! \brief the gas momentum of cell (k,j,i) in the mesh's face-flux components
//! (Cartesian on the cubed sphere)

template <typename SA>
KOKKOS_INLINE_FUNCTION
static void FaceFrameGasMomentum(const SA &x, const DvceArray5D<Real> &uh,
                                 const int m, const int k, const int j, const int i,
                                 Real p[3]) {
  GasMomentum(x, uh, m, k, j, i, p);
  if (!x.cub) return;
  Real q[3][3];
  const Real y[3] = {p[0], p[1], p[2]};
  CsFrame(x, m, k, j, i, q);
  for (int b = 0; b < 3; ++b) p[b] = y[0]*q[0][b] + y[1]*q[1][b] + y[2]*q[2][b];
}

//! \fn void ToHydroFrame
//! \brief v from FaceFrameGasMomentum's components to the hydro's (changed on
//! the cubed sphere only)

template <typename SA>
KOKKOS_INLINE_FUNCTION
static void ToHydroFrame(const SA &x, const int m, const int k, const int j,
                         const int i, Real v[3], const bool inv = false) {
  if (!x.cub) return;
  Real q[3][3];
  const Real y[3] = {v[0], v[1], v[2]};
  CsFrame(x, m, k, j, i, q);
  for (int d = 0; d < 3; ++d) {   // (inv: back to Cartesian, Q^T)
    v[d] = inv ? q[0][d]*y[0] + q[1][d]*y[1] + q[2][d]*y[2]
               : q[d][0]*y[0] + q[d][1]*y[1] + q[d][2]*y[2];
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RefForce
//! \brief the reference force density withheld from the gas of cell (k,j,i),
//! in FaceFrameGasMomentum's components.  clean: the stored force; wb_arad: d arad_ref
//! along x1 (radial on the cubed sphere: no torque); the vector kind (wb_level's phi
//! bins): d times the stored acceleration; else 0.  The gas then takes the residual of
//! the radiation force.

template <typename SA>
KOKKOS_INLINE_FUNCTION
static void RefForce(const SA &x, const int fref,
                     const DvceArray5D<Real> &fr, const DvceArray4D<Real> &aref,
                     const Real d, const int m, const int k, const int j,
                     const int i, Real rf[3]) {
  Real q[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0} };
  if (fref == VET_FREF_WB_ARAD && x.cub) CsFrame(x, m, k, j, i, q);
  for (int b = 0; b < 3; ++b) {
    rf[b] = (fref == VET_FREF_CLEAN) ? fr(m,b,k,j,i) :
            ((fref == VET_FREF_WB_ARAD) ? d*aref(m,k,j,i)*q[0][b] :
            ((fref == VET_FREF_VEC) ? d*fr(m,b,k,j,i) : 0.0));
  }
}

//----------------------------------------------------------------------------------------
//! \fn Real HrBeta
//! \brief the beta term of the cell F row of component d, beta_d (kP a T^4 - kE E_0)/
//! gamma, E of work vector e: the momentum of a moving cell's emission less its
//! absorption, the E row's exchange (CLW_RE holds its beta terms, ComovingE): 0 in
//! equilibrium.  With E for E_0 it was 4/3 beta^3 kE E there, which
//! a = v (1 - v.a/c^2) + D v no longer cancels

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real HrBeta(const SA &x, const int e, const int d, const int m, const int k,
            const int j, const int i) {
  return x.w(m,CLW_BT+d,k,j,i)*(x.w(m,CLW_RE,k,j,i)/(x.h*x.c) -
                                x.op(m,VET_OP_E,k,j,i)*x.w(m,e,k,j,i));
}

//----------------------------------------------------------------------------------------
//! \fn void CellDrag
//! \brief the momentum dm cell (k,j,i)'s gas takes over the stage from light of flux X
//! against it, h chi_T X/c with the F row's chi along each axis (KdRow) and the sideways
//! drag, as SideDragSolve's (cs: X, dm Cartesian)

template <typename SA>
KOKKOS_INLINE_FUNCTION
void CellDrag(const SA &x, const int m, const int k, const int j, const int i,
              const Real xf[3], Real dm[3]) {
  Real kr[3], fa[3];
  for (int d = 0; d < 3; ++d) dm[d] = fa[d] = x.h*x.op(m,VET_OP_T,k,j,i)*xf[d]/x.c;
  if (!KdRow(x, m, k, j, i, kr)) return;
  Real g[3] = {0.0, 0.0, 0.0};
  if (!x.cub) {
    if (x.feedback) {
      DragAxes(x, static_cast<const Real (*)[3]>(nullptr), m, k, j, i, g);
    }
    const Real s = g[0]*fa[0] + g[1]*fa[1] + g[2]*fa[2];
    for (int b = 0; b < 3; ++b) {
      dm[b] = fa[b]*kr[b] + kr[b]/(1.0 + g[b]*g[b])*g[b]*(s - g[b]*fa[b]);
    }
    return;
  }
  Real qf[3][3], fb[3];
  CsFrame(x, m, k, j, i, qf);
  if (x.feedback) DragAxes(x, qf, m, k, j, i, g);
  for (int b = 0; b < 3; ++b) {
    fb[b] = fa[0]*qf[b][0] + fa[1]*qf[b][1] + fa[2]*qf[b][2];
  }
  const Real s = g[0]*fb[0] + g[1]*fb[1] + g[2]*fb[2];
  for (int b = 0; b < 3; ++b) {
    const Real a = (kr[b] - 1.0)*fb[b] + kr[b]/(1.0 + g[b]*g[b])*g[b]*(s - g[b]*fb[b]);
    for (int d = 0; d < 3; ++d) dm[d] += a*qf[b][d];
  }
}

//----------------------------------------------------------------------------------------
//! \fn void CellMomentumChange
//! \brief the radiation's momentum change of cell (k,j,i) over the stage in
//! FaceFrameGasMomentum's components (mag: the terms' size): the cell F rows'
//! absorption

template <typename SA>
KOKKOS_INLINE_FUNCTION
static void CellMomentumChange(const SA &x, const int e, const int m, const int k,
                               const int j, const int i, Real dm[3], Real mag[3]) {
  // the gas takes the cell F rows' absorption, h chi_T (F - a E)/c less h HrBeta (cs:
  // cln_fcell Cartesian; the callers take it to the hydro's)
  Real xf[3];
  for (int d = 0; d < 3; ++d) {
    const Real ae = x.feedback ? x.w(m,CLW_A1+d,k,j,i)*x.w(m,e,k,j,i) : 0.0;
    xf[d] = x.fcell(m,d,k,j,i) - ae;
  }
  CellDrag(x, m, k, j, i, xf, dm);
  // (fld: the gas frame's push alone; no F row takes the other half of this term, whose
  // error in a pass is the cell's depth times that of E)
  for (int d = 0; d < 3 && x.feedback && x.loc != CLN_FLD; ++d) {
    dm[d] -= x.h*HrBeta(x, e, d, m, k, j, i);
  }
  if (x.cub) CsDragDir(x, m, k, j, i, dm);
  // (mag: the size of the row's terms incl. its faces' h D E/dx, so the passes' |dv|
  // test has the terms' scale, not the net force's)
  for (int d = 0; d < 3; ++d) {
    mag[d] = fabs(dm[d]);
    const int dk = (d == 2), dj = (d == 1), di = (d == 0);
    for (int s = 0; s < 2 && d < x.nf; ++s) {
      const int kf = k + s*dk, jf = j + s*dj, iff = i + s*di;
      const Real id = x.geo ? 1.0/x.dxf[d](m,kf,jf,iff) : InvDx(x, d, m);
      mag[d] += 0.5*x.h*id*(fabs(x.cs(m,CLN_D11+d,kf,jf,iff)*x.w(m,e,kf,jf,iff)) +
                fabs(x.cs(m,CLN_D11+d,kf-dk,jf-dj,iff-di)*x.w(m,e,kf-dk,jf-dj,iff-di)));
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn Real CellThinMake, CellThinW
//! \brief the thin share w of a cell's F rows and its rate sx: every face f by its share
//! d_f/D of the cell's divergence (DivW, D = sum d_f), w = sum d_f/D w_f, sx = D/(2 nf c)
//! (1/(c dx) on a cube).  Of the faces' w and the opacity alone:
//! made once per FaceCoefficients (CLW_TW), then read by CellThinW

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real CellThinMake(const SA &x, const int m, const int k, const int j, const int i,
                  Real &sx) {
  Real d[3][2], dt = 0.0, w = 0.0;
  for (int dir = 0; dir < x.nf; ++dir) {
    for (int s = 0; s < 2; ++s) dt += (d[dir][s] = DivW(x, dir, m, k, j, i, s));
  }
  for (int dir = 0; dir < x.nf; ++dir) {
    for (int s = 0; s < 2; ++s) {
      const int kf = k + s*(dir == 2), jf = j + s*(dir == 1), iff = i + s*(dir == 0);
      const Real wf = x.fc[dir](m,CLF_W,kf,jf,iff);
      w += d[dir][s]/dt*wf;
    }
  }
  sx = dt/(2.0*x.nf*x.c);
  return w;
}

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real CellThinW(const SA &x, const int m, const int k, const int j, const int i,
               Real &sx) {
  sx = x.w(m,CLW_TW+1,k,j,i);
  return x.w(m,CLW_TW,k,j,i);
}

//----------------------------------------------------------------------------------------
//! \fn Real DragSlope
//! \brief G of cell (k,j,i): HrCellFlux's F of E = work vector e moves with a = A v by
//! B ct E A dv (ct = chi_T/c, B = 1/(q + ct + w sw) with its thin share w; w = 1:
//! F = c E g, B = 0), so CellMomentumChange's dm moves by -G P A dv, G = h ct E
//! (1 - B ct) (P: cs CsDragDir, else 1)

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real DragSlope(const SA &x, const int e, const int m, const int k, const int j,
               const int i) {
  if (!x.feedback || x.loc == CLN_FLD) return 0.0;   // (fld: F - a E does not see v)
  const Real q = 1.0/(x.c*x.c*x.h), ct = x.op(m,VET_OP_T,k,j,i)/x.c;
  Real sx;
  const Real w = CellThinW(x, m, k, j, i, sx);
  return x.h*ct*x.w(m,e,k,j,i)*((w < 1.0) ? ((1.0 - w)*q + w*sx)/
                                            ((1.0 - w)*(q + ct) + w*sx) : 1.0);
}

//----------------------------------------------------------------------------------------
//! \fn Real CellStressShare
//! \brief the share g of a face stress's divergence that cell (k,j,i)'s F row hands the
//! gas: chi_T/c B, B = 1/(q + chi_T/c + w sw), sw = sx/(1 - w), w its thin share
//! (CellThinW), q = 1/(c^2 h) (HrCellFlux's rows; w = 1: F = c E g, 0).
//! Its value without the step, chi_T/(chi_T + c w sw), which
//! FaceWeights takes with the face's (1 - w)(1 - theta), the rate of the branch's memory

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real CellStressShare(const SA &x, const int m, const int k, const int j,
                     const int i) {
  Real sx;
  const Real w = CellThinW(x, m, k, j, i, sx);
  if (w >= 1.0) return 0.0;
  const Real ct = x.op(m,VET_OP_T,k,j,i)/x.c;
  const Real ws = w*sx/(1.0 - w);
  return (ct > 0.0) ? ct/(ct + ws) : 0.0;
}

//----------------------------------------------------------------------------------------
//! \fn void FaceCross
//! \brief at the inner face (k,j,i), L its low cell: the P v part
//! of the advective flux, cl E_L + cr E_R, from HrPi's face stress sigma_L E_L + sigma_R
//! E_R, depth and thin shares (FaceStressTable; cs: the seam's
//! share of the cells next along it, SeamShare, and the lateral faces' depth drop,
//! HrDrop): cl = sigma_L.u_R, cr = sigma_R.u_L, u = c beta of a cell in the form its
//! row takes the face's stress (sph: HrLever; cs: plus CsTorque's lever on its phi part),
//! so that cell L's work less its transport is g_L sigma_L.u_L - cl, its own side's
//! stress only, g the share a row hands the gas (CellStressShare; 1 where w = 0).  What
//! HrPi takes from other cells' E (the seam's next cells, CsLat's lateral sums) goes with
//! the side's E at the iterate's ratio (CLW_EK).  own: g_L sigma_L.u_L, g_R sigma_R.u_R.
//! Not covered: a layered mesh's x1 sub-faces, the rings' L_z return

template <typename SA>
KOKKOS_INLINE_FUNCTION
void FaceCross(const SA &x, const int dir, const int m, const int k, const int j,
               const int i, Real &cl, Real &cr, Real *own) {
  const int dk = (dir == 2), dj = (dir == 1), di = (dir == 0);
  const int kl = k - dk, jl = j - dj, il = i - di;
  Real sv[3] = {0.0, 0.0, 0.0}, sa = 0.0;
  const Real af = x.cub ? CsFaceS(x, dir, m, kl, jl, il, 1, sv, sa) : 1.0;
  Real u[2][3];   // (0: R, 1: L, whose high face this is)
  // (advect_cross_face: the solve's beta, CLW_BT, whose layer ghosts are sloped as
  // FaceAdvect's E part reads them)
  const int ib = x.slp ? CLW_BT : CLW_BC;
  for (int s = 0; s < 2; ++s) {
    const int kc = k - s*dk, jc = j - s*dj, ic = i - s*di;
    for (int c = 0; c < 3; ++c) {
      u[s][c] = x.c*x.w(m,ib+c,kc,jc,ic)*HrLever(x, dir, c, m, jc, ic, s);
    }
    if (!x.cub) continue;
    // (CsTorque: (M_f/A - X_c) x Pi_f into F_phi over the arm R; the cell's own v_phi/R
    // and X_c v_phi/R, CLW_VP: a layer ghost is the coarse cell)
    const Real mx = dir ? CsG<CLG_M>(x, m,3*(dir-1),k,j,i)/af : x.x1f(m,i)*sv[0]/sa;
    const Real my = dir ? CsG<CLG_M>(x, m,3*(dir-1)+1,k,j,i)/af : x.x1f(m,i)*sv[1]/sa;
    const Real vp = x.w(m,CLW_VP,kc,jc,ic);
    u[s][0] -= my*vp - x.w(m,CLW_VP+2,kc,jc,ic);
    u[s][1] += mx*vp - x.w(m,CLW_VP+1,kc,jc,ic);
  }
  if (x.slp) {
    // (advect_cross_face, advect_face = hydro: both sides' P carried by the face's one
    // velocity, FaceAdvect's mean (FaceMeanL) plus the slip along the face normal)
    const Real gm = (dir == 1) ? FaceMeanL(x.x2f, x.x2w, m, j) :
                                 FaceMeanL(x.x1f, x.x1w && dir == 0, m, i);
    const Real s = x.slip(m,dir,k,j,i);
    Real nv[3] = {0.0, 0.0, 0.0};
    if (x.cub) {
      const Real sn = sqrt(sv[0]*sv[0] + sv[1]*sv[1] + sv[2]*sv[2]);
      for (int c = 0; c < 3; ++c) nv[c] = (sn > 0.0) ? sv[c]/sn : 0.0;
    } else {
      nv[dir] = 1.0;
    }
    for (int c = 0; c < 3; ++c) {
      u[0][c] = u[1][c] = gm*u[1][c] + (1.0 - gm)*u[0][c] + s*nv[c];
    }
  }
  // (each side's stress dotted with v, FaceStressTable)
  const Real wf = x.fc[dir](m,CLF_W,k,j,i), w1 = 1.0 - wf;
  auto dot = [&](const int q, const Real *v) {
    return x.fc[dir](m,q,k,j,i)*v[0] + x.fc[dir](m,q+1,k,j,i)*v[1] +
           x.fc[dir](m,q+2,k,j,i)*v[2];
  };
  cl = dot(CLF_SG, u[0]);
  cr = dot(CLF_SG + 3, u[1]);
  Real ol = own ? dot(CLF_SG, u[1]) : 0.0;
  Real orr = own ? dot(CLF_SG + 3, u[0]) : 0.0;
  int tk, tj;
  const Real lam = SeamShare(x, dir, m, k, j, i, tk, tj);
  if (lam > 0.0) {   // (the cells next along the seam, per E of the side)
    // (L (1 - w) wl D + w k+, R (1 - w)(1 - wl) D + w k-; (sk, sj): that cell)
    const Real wl = FaceStressW(x, dir, m, k, j, i);
    auto sig = [&](const bool lo, const int sk, const int sj, const Real *v) {
      const int kc = lo ? kl : k, jc = lo ? jl : j, ic = lo ? il : i;
      const Real ws = w1*(lo ? wl : 1.0 - wl);
      Real d = 0.0;
      for (int c = 0; c < 3; ++c) {
        d += (ws*FaceStressSide(x, dir, c, m, kc + sk, jc + sj, ic, sv, af) +
              wf*FaceHalfK(x, dir, c, m, k, j, i, kc, jc, ic, sk, sj, lo, sv, sa, af))*
             v[c];
      }
      return d;
    };
    auto rt = [&](const int kc, const int jc, const int ic) {
      const Real e0 = x.w(m,CLW_EK,kc,jc,ic);
      return (e0 > 0.0) ? x.w(m,CLW_EK,kc+tk,jc+tj,ic)/e0 : 0.0;
    };
    const Real ql = lam*rt(kl, jl, il), qr = lam*rt(k, j, i);
    cl += ql*sig(true, tk, tj, u[0]);
    cr += qr*sig(false, tk, tj, u[1]);
    if (own) {
      ol += ql*sig(true, tk, tj, u[1]);
      orr += qr*sig(false, tk, tj, u[0]);
    }
  }
  // (cs lateral: HrDrop's (1/2 - wl) d of the depth weights wl, d = n.div(D E) v/a: each
  // side's normal stress and lateral sum, along S)
  if (x.cub && dir > 0 && !IsBoundaryFace(x, dir, m, k, j, i)) {
    Real a, b, tg[4];
    HcTauW(x, dir, m, k, j, i, a, b, tg);
    const Real wd = 0.5 - ((tg[0] + tg[1] > 0.0) ? tg[1]/(tg[0] + tg[1]) : 0.5);
    const FaceMet fm = FaceMetric(x, dir, m, k, j, i);
    Real dl = -FaceDnn(x, dir, m, k, j, i, kl, jl, il);
    Real dr = FaceDnn(x, dir, m, k, j, i, k, j, i);
    const Real el = x.w(m,CLW_EK,kl,jl,il), er = x.w(m,CLW_EK,k,j,i);
    if (el > 0.0) dl += CsLat(x, dir, m, k, j, i, kl, jl, il)/(fm.a*el);
    if (er > 0.0) dr += CsLat(x, dir, m, k, j, i, k, j, i)/(fm.a*er);
    auto sn = [&](const Real *v) {
      return w1*(sv[0]*v[0] + sv[1]*v[1] + sv[2]*v[2])/af;
    };
    cl += wd*dl*sn(u[0]);
    cr += wd*dr*sn(u[1]);
    ol += own ? wd*dl*sn(u[1]) : 0.0;
    orr += own ? wd*dr*sn(u[0]) : 0.0;
  }
  // (each cell's row takes the stress at its share g into the gas, CellStressShare: its
  // own work alone.  The face carries P v whole: a mixed cell's row takes the rest of F
  // from its faces' energy flux, which must hold it; at g P v the light that moving gas
  // carries was short by (1 - w) (1 - g) P v, 11 % of the flux at w = .5 in cells .6
  // deep, no less in finer ones)
  if (own) {
    own[0] = x.w(m,CLW_GS,kl,jl,il)*ol;
    own[1] = x.w(m,CLW_GS,k,j,i)*orr;
  }
}

}  // namespace radvet

#endif  // RAD_VET_MATTER_RAD_VET_MOMENTUM_HPP_
