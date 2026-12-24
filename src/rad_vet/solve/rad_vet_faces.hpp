#ifndef RAD_VET_SOLVE_RAD_VET_FACES_HPP_
#define RAD_VET_SOLVE_RAD_VET_FACES_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_faces.hpp
//! \brief device functions on faces: metric, seams, weights, flux, stress, sources.
//!
//! Data layout and device functions of the clean implicit radiation solve.
//! Each stage solves for E per cell, with face fluxes in terms of E:
//!   F_f = (1-w) [theta (G_f - h c^2 grad(D E)) + (1-theta) A_f]
//!         + w c (h+_f E_L + h-_f E_R)
//! theta = 1/(1 + h c chi_f); A = a E, a_d = v_d + D_db v_b; h+-_f the rays' half-range
//! fluxes over the donor's J; w a smooth function of C1 = <|I - S|>/J.  Cell equation:
//!   E (1 + h c kE) + h div F = E_old + h c kP a T^4.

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
//! \fn Real SmoothStep
//! \brief 3x^2 - 2x^3 on [0,1], 0 below and 1 above

KOKKOS_INLINE_FUNCTION
Real SmoothStep(Real x) {
  x = fmin(fmax(x, 0.0), 1.0);
  return x*x*(3.0 - 2.0*x);
}

//----------------------------------------------------------------------------------------
//! \fn Real ExchangeTemperature
//! \brief gas T after an implicit local exchange: the root of e(d,T) + A T^4 = rhs
//! (A = h c kP a/(1 + h c kE)); unique, below T(d, rhs); safeguarded Newton.
//! rtol > 0: stop at |g| <= rtol (e + A T^4 + rhs), the noise level of
//! a tabulated e(T); the bound T(d, rhs) is then computed only when a step leaves it

KOKKOS_INLINE_FUNCTION
Real ExchangeTemperature(const EOS_Data &eos, const Real d, const Real a,
                         const Real rhs, const Real tguess, const Real rtol = 0.0) {
  if (!(rhs > 0.0)) return 0.0;
  Real lo = 0.0, hi = (rtol > 0.0 && tguess > 0.0) ? -1.0 : eos.Temperature(d, rhs);
  Real t = (tguess > 0.0 && (hi < 0.0 || tguess < hi)) ? tguess : 0.5*hi;
  for (int n = 0; n < 100; ++n) {
    Real e, p, chi_rho, chi_t, cv;
    eos.ThermoAt(d, t, e, p, chi_rho, chi_t, cv);
    const Real t3 = t*t*t;
    const Real g = e + a*t3*t - rhs;
    if (rtol > 0.0 && fabs(g) <= rtol*(fabs(e) + a*t3*t + rhs)) {
      return t - g/(d*cv + 4.0*a*t3);
    }
    if (g > 0.0) {
      hi = t;
    } else {
      lo = t;
    }
    Real tn = t - g/(d*cv + 4.0*a*t3);
    if (!(tn > lo && (hi < 0.0 || tn < hi))) {
      if (hi < 0.0) hi = eos.Temperature(d, rhs);
      tn = 0.5*(lo + hi);
    }
    if (fabs(tn - t) <= 1.0e-15*t) return tn;
    t = tn;
  }
  return t;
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
//! \fn bool CsSeamFace
//! \brief cubed sphere: true for a panel seam face normal to dir, not next to a vertex

template <typename SA>
KOKKOS_INLINE_FUNCTION
bool CsSeamFace(const SA &x, const int dir, const int m, const int k,
                const int j, const int i) {
  if (!x.cub || dir == 0) return false;
  const BoundaryFlag pf = BoundaryFlag::panel;
  const int b = 3 - dir, p = (dir == 1) ? j : k, o = (dir == 1) ? k : j;
  const int pl = (dir == 1) ? x.js : x.ks, ph = ((dir == 1) ? x.je : x.ke) + 1;
  const int ol = (dir == 1) ? x.ks : x.js, oh = (dir == 1) ? x.ke : x.je;
  return ((p == pl && x.mbc(m,2*dir) == pf) || (p == ph && x.mbc(m,2*dir+1) == pf)) &&
         !((o == ol && x.mbc(m,2*b) == pf) || (o == oh && x.mbc(m,2*b+1) == pf));
}

//----------------------------------------------------------------------------------------
//! \fn Real CsNormA
//! \brief cubed sphere: area A_n in the face momentum's A_n (P_R - P_L)/V_f: the face
//! area, but on a seam face (mirror-image cells, whose volume variation adds in V_f)
//! A_n = V_f/d, d = 2 |X| |r_hat.n_f| the chord of the mirror pair's centres
//! A radial face takes the hydro's r^2 Omega (as V_f), not its vector
//! area r^2 |S| (|S|/Omega - 1 = O(dtheta^2) varies over the panel)

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real CsNormA(const SA &x, const int dir, const int m, const int k,
             const int j, const int i) {
  if (x.cub && dir == 0) return x.ae0(m,k,j,i);
  if (!CsSeamFace(x, dir, m, k, j, i)) return x.area[dir](m,k,j,i);
  const int kl = k - (dir == 2), jl = j - (dir == 1);
  const bool lo = ((dir == 1) ? j : k) == ((dir == 1) ? x.js : x.ks);
  const int ko = lo ? k : kl, jo = lo ? j : jl;
  Real xr = 0.0, rn = 0.0;
  for (int c = 0; c < 3; ++c) {
    xr += SQR(CsG<CLG_X>(x, m,c,ko,jo,i));
    rn += CsG<CLG_R>(x, m,c,ko,jo,i)*CsG<CLG_N>(x, m,3*dir+c,k,j,i);
  }
  return 0.5*(x.g(m,CLG_F+3,k,j,i) + x.g(m,CLG_F+3,kl,jl,i))/(2.0*std::sqrt(xr)*fabs(rn));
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
//!   cubed sphere:    a = A_n (CsNormA), v = V_f (owners' half cells), s = hr = 0

struct FaceMet {Real a, v, s, hr;};

template <typename SA>
KOKKOS_INLINE_FUNCTION
FaceMet FaceMetric(const SA &x, const int dir, const int m, const int k,
                   const int j, const int i) {
  const int kl = k - (dir == 2), jl = j - (dir == 1);
  if (x.cub) {
    return {CsNormA(x, dir, m, k, j, i),
            0.5*(x.g(m,CLG_F+3,k,j,i) + x.g(m,CLG_F+3,kl,jl,i - (dir == 0))), 0.0, 0.0};
  }
  if (!x.sph) return {x.geo ? 1.0/x.dxf[dir](m,k,j,i) : InvDx(x, dir, m), 1.0, 0.0, 0.0};
  return {SphFaceFactor(x, 0, dir, m, k, j, i), 1.0, SphFaceFactor(x, 4, dir, m, k, j, i),
          0.5*SphFaceFactor(x, 1, dir, m, k, j, i)};
}

//----------------------------------------------------------------------------------------
//! \fn Real FaceTheta
//! \brief theta of a face's telegraph branch, lowered where its flux would exceed c E
//! (FluxCeiling, which stores it with a minus sign there); gas: the opacity's own
//! 1/(1 + h c chi_f), for the gas's drag, force and the light it carries, which the
//! bound does not touch

template <typename SA>
KOKKOS_INLINE_FUNCTION
void HcTauW(const SA &x, const int dir, const int m, const int k, const int j,
            const int i, Real &wl, Real &wr, Real tg[4], Real *hw = nullptr);

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real FaceTheta(const SA &x, const int dir, const int m, const int k, const int j,
               const int i, const bool gas = false) {
  const Real th = x.fc[dir](m,CLF_TH,k,j,i);
  if (th >= 0.0 || !gas) return fabs(th);
  Real wl, wr, tg[4], hw[2];
  HcTauW(x, dir, m, k, j, i, wl, wr, tg, hw);
  return 1.0/(1.0 + x.h*x.c*(tg[0] + tg[1])/(hw[0] + hw[1]));
}

//----------------------------------------------------------------------------------------
//! \fn Real MemoryUpwind
//! \brief the flux memory (1 - w) theta (G + d) taken implicitly upwind
//! as q E_donor, q = memory/E_donor, |q| <= theta c: it acts where E falls within the
//! step (F^n <= c E^n, FluxCeiling).  Returns q (> 0: from L, < 0: from R), else 0

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real FaceW(const SA &x, const int dir, const int m, const int k, const int j,
           const int i) {   // (the face's blend weight w; x.hi, x.wz: 0)
  return (x.hi || x.wz) ? 0.0 : x.fc[dir](m,CLF_W,k,j,i);
}

//----------------------------------------------------------------------------------------
//! \fn Real CarryShare
//! \brief the share of a face that carries E with the gas (its mass flux's velocity,
//! AdvectLight's face value): 1 - theta of the diffusion share; of the rays' share w the
//! part of the light emitted in the two half cells (ray_trk_sf: slot CLF_GC), as moving gas
//! emits it, 4/3 beta S where both are opaque, 0 where they are clear

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real CarryShare(const SA &x, const int dir, const int m, const int k, const int j,
                const int i, const Real w) {
  const Real s = (1.0 - w) - (1.0 - w)*FaceTheta(x, dir, m, k, j, i, true);
  return (x.sfs >= 0 && w > 0.0) ? s + w*x.fc[dir](m,CLF_GC,k,j,i) : s;
}

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real MemoryUpwind(const SA &x, const int dir, const int m, const int k,
                  const int j, const int i, const bool br = false) {
  const int kl = k - (dir == 2), jl = j - (dir == 1), il = i - (dir == 0);
  if (!x.hi) {
    // (the telegraph branch's memory theta F_v^n, always implicit upwind,
    // kappa E_up with kappa = theta |F_v^n|/E^k_up <= theta c (|f^n| <= 1), E^k the
    // Newton iterate (the sdirk2 stages' predictor): kappa E_up = theta F_v^n to O(h^2),
    // second order (E^n: first); br: without its 1 - w, HrBranch)
    const Real fv = x.fc[dir](m,CLF_N+3,k,j,i);
    const Real eo = (fv > 0.0) ? x.w(m,CLW_EK,kl,jl,il) : x.w(m,CLW_EK,k,j,i);
    const Real q = (br ? 1.0 : 1.0 - FaceW(x, dir, m, k, j, i))*
                   FaceTheta(x, dir, m, k, j, i)*
                   ((eo > 0.0) ? fmin(fabs(fv)/eo, x.c) : x.c);
    return (fv == 0.0) ? 0.0 : ((fv > 0.0) ? q : -q);
  }
  return 0.0;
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
//! \fn Real CellHalf
//! \brief the rays' half range h+ (pl) or h- of cell (kc,jc,ic) along the normal of face
//! (k,j,i); cubed sphere: of its own family about the face, with the sign of its normal

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real CellHalf(const SA &x, const int dir, const int m, const int k, const int j,
              const int i, const int kc, const int jc, const int ic, const bool pl) {
  Real s = 1.0;
  const int q = x.cub ? CsSlot(x, dir, m, k, j, i, kc, jc, ic, false, s)/2 : dir;
  const Real h = x.cs(m,((pl == (s > 0.0)) ? CLN_HP : CLN_HM) + q,kc,jc,ic);
  return (s > 0.0) ? h : -h;
}

//----------------------------------------------------------------------------------------
//! \fn Real CellHalfK
//! \brief n.k+.n (pl) or n.k-.n, k- = D - k+, of cell (kc,jc,ic) about the normal n of
//! face (k,j,i); x1: the outflow's own k- (CLN_KMX); cubed sphere: as HrPi, half of n.D.n
//! and of its family's odd part

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real CellHalfK(const SA &x, const int dir, const int m, const int k, const int j,
               const int i, const int kc, const int jc, const int ic, const bool pl) {
  if (!x.cub) {
    const Real kp = x.cs(m,KpSlot(false)+4*dir,kc,jc,ic);
    return pl ? kp : ((dir == 0) ? x.cs(m,CLN_KMX,kc,jc,ic) :
                                   x.cs(m,CLN_D11+dir,kc,jc,ic) - kp);
  }
  Real s, o = 0.0;   // (s n: the family's normal; k+ - k- about it, times s twice)
  const int q = CsSlot(x, dir, m, k, j, i, kc, jc, ic, false, s)/2;
  for (int c = 0; c < 3; ++c) {
    o += CsG<CLG_N>(x, m,3*dir+c,k,j,i)*(x.cs(m,CLN_KP+3*q+c,kc,jc,ic) -
                                         x.cs(m,CLN_KMC+3*q+c,kc,jc,ic));
  }
  return 0.5*(FaceDnn(x, dir, m, k, j, i, kc, jc, ic) + (pl ? o : -o));
}

//----------------------------------------------------------------------------------------
//! \fn Real ThinG
//! \brief the rays' thin measure of cell (kk,jj,ii) seen from face (k,j,i) normal to dir:
//! g = max(hc, eps C1/1.5), hc = |H'|/J of the comoving ray flux (FaceCoefficients), eps
//! = 1 - (1 - kappa_P/chi)(1 - exp(-tau_d)), tau_d = chi V/A_f; the blend weight is w =
//! S((g - c0)/(c1 - c0))

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real ThinG(const SA &x, const int dir, const int m, const int k, const int j,
           const int i, const int kk, const int jj, const int ii, const Real hc) {
  const Real ct = x.op(m,VET_OP_T,kk,jj,ii);
  Real ep = (ct > 0.0) ? fmin(x.op(m,VET_OP_P,kk,jj,ii)/ct, 1.0) : 1.0;
  if (ep < 1.0) {   // (tau_d = chi V/A_f, the faces' mean)
    Real td = 2.0*ct/(DivW(x, dir, m, kk, jj, ii, 0) + DivW(x, dir, m, kk, jj, ii, 1));
    if (x.cub && dir > 0) {   // (the cell's own family: one w at a seam)
      Real s;
      const int q = CsSlot(x, dir, m, k, j, i, kk, jj, ii, false, s)/2;
      td = ct*x.g(m,CLG_F+3,kk,jj,ii)/CsG<CLG_A>(x, m,q,kk,jj,ii);
    }
    ep += (1.0 - ep)*exp(-td);   // (= 1 - (1 - ep)(1 - e^-td), without the cancellation)
  }
  return fmax(hc, ep*x.cs(m,CLN_C1,kk,jj,ii)/1.5);
}

//----------------------------------------------------------------------------------------
//! \fn Real CsLat
//! \brief cubed sphere: n.(Y_p + Y_p') of cell (k,j,i), n the face's normal, p, p' the
//! other two face families (owner's axes).  Cubed sphere, a lateral face: n less its
//! part along the cell's radial (centroid) direction, unit: the radial sum of a
//! spherically symmetric P gives the face no force (the equiangular cells are not mirror
//! images about it); O(dtheta^2) for a smooth P

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real CsLat(const SA &x, const int dir, const int m, const int kf,
           const int jf, const int iff, const int k, const int j, const int i) {
  if (!x.cub) return x.yl(m,2*dir,k,j,i) + x.yl(m,2*dir+1,k,j,i);   // (LatSlots)
  Real s, d = 0.0, n[3];
  const int q = CsSlot(x, dir, m, kf, jf, iff, k, j, i, false, s)/2;
  const int p = (q == 0) ? 1 : 0, pp = (q == 2) ? 1 : 2;
  for (int c = 0; c < 3; ++c) n[c] = CsG<CLG_N>(x, m,3*dir+c,kf,jf,iff);
  if (dir > 0) {
    Real a[3], aa = 0.0, an = 0.0, nn = 0.0;
    for (int c = 0; c < 3; ++c) {
      a[c] = CsG<CLG_X>(x, m,c,k,j,i);
      aa += a[c]*a[c];
      an += a[c]*n[c];
    }
    for (int c = 0; c < 3; ++c) {
      n[c] -= an/aa*a[c];
      nn += n[c]*n[c];
    }
    for (int c = 0; c < 3; ++c) n[c] /= sqrt(nn);
  }
  for (int c = 0; c < 3; ++c) {
    d += n[c]*(x.w(m,CLW_L+3*p+c,k,j,i) + x.w(m,CLW_L+3*pp+c,k,j,i));
  }
  return d;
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
//! \fn Real FaceMeanL
//! \brief cell L's share in the mean of two cells at a face, linear in distance (R: 1 -
//! it): d_R/(d_L + d_R), xf the faces, p the upper cell, where the mesh's d varies along
//! the face's direction (un: dr, dtheta), else 1/2

KOKKOS_INLINE_FUNCTION
Real FaceMeanL(const DvceArray2D<Real> &xf, const bool un, const int m, const int p) {
  return un ? (xf(m,p+1) - xf(m,p))/(xf(m,p+1) - xf(m,p-1)) : 0.5;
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
//! \fn Real HrLever
//! \brief spherical polar: the lever of face s in row c (rad_vet_flux.hpp: HrCurv)

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real HrLever(const SA &x, const int dir, const int c, const int m, const int j,
             const int i, const int s) {
  if (!x.sph || c == 0 || dir == 2 || (dir == 1 && c == 1)) return 1.0;
  return (dir == 0) ? x.x1f(m,i+s)/x.x1v(m,i) : x.tg(m,3,j+s)/x.tg(m,2,j);
}

//----------------------------------------------------------------------------------------
//! \fn Real FaceStressW, FaceStressSide
//! \brief HrPi's (1 - w) part, the face stress wl D_L E_L + (1 - wl) D_R E_R:
//! FaceStressW its weight wl of D E (linear in optical depth, HcTauW; cs lateral 1/2);
//! FaceStressSide component c of cell (k,j,i)'s D at face along dir: cs (D S)_c/A with
//! the face's closed vector area S and DivW's area af (CsFaceS), else D_{dir,c}.  The
//! cross advective flux (FaceCross) takes the same pieces

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real FaceStressW(const SA &x, const int dir, const int m, const int kf,
                 const int jf, const int iff) {
  Real wl = 0.5, wr, tg[4];
  if (dir == 0 || !x.cub) {
    HcTauW(x, dir, m, kf, jf, iff, wl, wr, tg);
    wl = (tg[0] + tg[1] > 0.0) ? tg[1]/(tg[0] + tg[1]) : 0.5;
  }
  return wl;
}

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real FaceStressSide(const SA &x, const int dir, const int c, const int m,
                    const int k, const int j, const int i, const Real sv[3],
                    const Real af) {
  if (!x.cub) return x.cs(m,CLN_D11+((dir == c) ? c : 2 + dir + c),k,j,i);
  Real t = 0.0;
  for (int b = 0; b < 3; ++b) {
    t += x.cs(m,CLN_D11+((b == c) ? c : 2 + b + c),k,j,i)*sv[b];
  }
  return t/af;
}

//! \fn Real FaceHalfK
//! \brief HrPi's half-range stress k+ (pl) or k- of cell (kc,jc,ic) at face (kf,jf,iff),
//! component c: cs 1/2 (D S)_c/A plus or less the odd part (k+ - k-)/2 about the cell's
//! family normal (CsSlot) times |S|/A, the values of the cell next along a seam (tk, tj);
//! else k+ the cell's (KpSlot), k- D - k+ (x1: the outflow's own, CLN_KMX)

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real FaceHalfK(const SA &x, const int dir, const int c, const int m, const int kf,
               const int jf, const int iff, const int kc, const int jc, const int ic,
               const int tk, const int tj, const bool pl, const Real sv[3],
               const Real sa, const Real af) {
  if (x.cub) {
    auto hk = [&](const bool p) {
      Real sg = 1.0;
      const int q = dir ? CsSlot(x, dir, m, kf, jf, iff, kc, jc, ic, false, sg)/2 : 0;
      return sg*x.cs(m,((p == (sg > 0.0)) ? CLN_KP : CLN_KMC) + 3*q + c,kc+tk,jc+tj,ic);
    };
    const Real odd = 0.5*(hk(true) - hk(false))*sa/af;
    const Real d = FaceStressSide(x, dir, c, m, kc + tk, jc + tj, ic, sv, af);
    return pl ? 0.5*d + odd : 0.5*d - odd;
  }
  const Real kp = x.cs(m,KpSlot(false)+3*dir+c,kc,jc,ic);
  const Real k = pl ? kp : ((dir == 0) ? x.cs(m,CLN_KMX+c,kc,jc,ic)
                                       : FaceStressSide(x, dir, c, m, kc, jc, ic, sv, af) - kp);
  return k;
}

// (rad_vet_momentum.hpp)
template <typename SA>
KOKKOS_INLINE_FUNCTION
void FaceCross(const SA &x, const int dir, const int m, const int k, const int j,
               const int i, Real &cl, Real &cr, Real *own = nullptr);

//----------------------------------------------------------------------------------------
//! \struct FacePre
//! \brief an inner face's terms that do not depend on the blend weight w or on the
//! args' variant (x.hi, x.xq, x.fs, x.fsl), computed once per face by FacePreFill and
//! shared by RhsFaces' FaceWeights / FaceSource / AdvectCorr / CrossCorr evaluations of
//! the source args (xr) and the face-momentum args (xh): the same expressions on the
//! same values, so bitwise.  on = false: not filled (every user computes its own).
//! ac, cc, ae: AdvectCorr, CrossCorr, AdvectLight, filled on first use (na, nc)

struct FacePre {
  bool on = false, na = true, nc = true, nl = true;
  Real ul, ur, gl;           // FaceAdvect
  Real bts;                  // FaceNormalPart CLW_BT, L + R
  Real sre, srk;             // FaceSource: CLW_RE L + R; GX kE E_k, L + R
  Real xl, xr;               // FaceCross
  Real hd;                   // DiffusionWeights: HrDiffusion
  Real ac, cc, ae;
};

//----------------------------------------------------------------------------------------
//! \fn void FaceAdvect
//! \brief the two cells' advective coefficients n.a at an inner face; advect_face =
//! hydro: plus (1 + n.D.n) x the face's slip, and one value for both cells, their mean,
//! so that E moves with the gas's mass: a jump of the cells' v in a gradient of E carries
//! no heat (gl: cell L's share in that mean, FaceMeanL)

template <typename SA>
KOKKOS_INLINE_FUNCTION
void FaceAdvect(const SA &x, const int dir, const int m, const int k, const int j,
                const int i, Real &ul, Real &ur, Real &gl) {
  gl = (dir == 1) ? FaceMeanL(x.x2f, x.x2w, m, j) :
                    FaceMeanL(x.x1f, x.x1w && dir == 0, m, i);
  const int kl = k - (dir == 2), jl = j - (dir == 1), il = i - (dir == 0);
  // the E part only (the cells' n.v, advect_face = hydro: plus the slip, one value); the
  // pressure part is FaceCross's, added by FaceWeights
  ul = x.c*FaceNormalPart(x, CLW_BT, dir, m, k, j, i, kl, jl, il);
  ur = x.c*FaceNormalPart(x, CLW_BT, dir, m, k, j, i, k, j, i);
  if (x.slp) {
    const Real s = x.slip(m,dir,k,j,i);
    ul = ur = gl*(ul + s) + (1.0 - gl)*(ur + s);
  }
}

//----------------------------------------------------------------------------------------
//! \fn Real AreaRatio
//! \brief A_d/A_f, the area at the donor's centre over the face's: (r_d/r_f)^2 on radial
//! faces, r_d the volume centroid x1v (both spheres), sin/sin_f on spherical-polar theta
//! faces, the cubed sphere's lateral faces its own family's mean area (CLG_A).
//! The face flux FaceBracket fits h+- to is already the face's on every face
//! (RayFaceDepth puts the ratio into the rays' flux, x1 faces of both spheres included),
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
//! \fn Real FaceChi
//! \brief chi of a face: mean of its two cells; an x1 face off physical boundaries takes
//! the distance-weighted harmonic mean

KOKKOS_INLINE_FUNCTION
Real FaceChi(const DvceArray5D<Real> &op, const DvceArray2D<Real> &x1f,
             const DvceArray2D<BoundaryFlag> &bc, const int dir,
             const int m, const int k, const int j, const int i, const int is,
             const int ie) {
  const Real cl = op(m,VET_OP_T,k-(dir == 2),j-(dir == 1),i-(dir == 0));
  const Real cr = op(m,VET_OP_T,k,j,i);
  auto phys = [&](const int s) {
    return bc(m,s) != BoundaryFlag::block && bc(m,s) != BoundaryFlag::periodic;
  };
  if (dir != 0 || (i == is && phys(0)) || (i == ie + 1 && phys(1)) ||
      !(cl > 0.0 && cr > 0.0)) {
    return 0.5*(cl + cr);
  }
  if (x1f.extent_int(1) <= i + 1) {   // (Cartesian: uniform)
    return 2.0*cl*cr/(cl + cr);
  }
  const Real hl = x1f(m,i) - x1f(m,i-1), hr = x1f(m,i+1) - x1f(m,i);
  return (hl + hr)/(hl/cl + hr/cr);
}

//----------------------------------------------------------------------------------------
//! \fn Real HrDiffusion
//! \brief the diffusion coefficient of the qd LO's (1 - w) share: the telegraph's
//! h c^2 theta = 1/(1/(c^2 h) + chi_f/c), theta = 1/(1 + h c chi_f) (its memory:
//! MemoryUpwind)

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real HrDiffusion(const SA &x, const int dir, const int m, const int k, const int j,
                 const int i) {
  return x.h*x.c*x.c*FaceTheta(x, dir, m, k, j, i);
}

// (rad_vet_momentum.hpp; HcTauW declared above FaceAdvect)
template <typename SA>
KOKKOS_INLINE_FUNCTION
Real HrBeta(const SA &x, const int e, const int d, const int m, const int k,
            const int j, const int i);

//----------------------------------------------------------------------------------------
//! \fn void GroupWidth
//! \brief merge_lat_one: E is one value per merged lateral group (f cells wide), so its
//! jump at the face between two groups is the drop over the group's width, not over one
//! cell: the jump's part (D_l + D_r)/2 (E_r - E_l) of D_r E_r - D_l E_l takes 1/f (the
//! mean over the f faces one group wide, whose inner ones see no jump), the part of D's
//! own change stays.  As new weights dl, dr of E_l, E_r, >= 0 (M-matrix).  The energy
//! flux only: the gas's force, a mean over the group's cells, is right as it is

template <typename SA>
KOKKOS_INLINE_FUNCTION
void GroupWidth(const SA &x, const int dir, const int m, const int i, Real &dl,
                Real &dr) {
  if (!x.mg || dir == 0 || x.mf(m,i) <= 1) return;
  const Real s = dl + dr;
  if (!(s > 0.0)) return;
  const Real q = fmin(0.5*(1.0 - 1.0/x.mf(m,i)), fmax(fmin(dl, dr), 0.0)/s);
  dl -= q*s;
  dr -= q*s;
}

//----------------------------------------------------------------------------------------
//! \fn void DiffusionWeights
//! \brief al, ar of the (1 - w) share's diffusion at an inner face: the face-normal
//! momentum's stress a n.D.n E/v, curved: and its curvature terms (CLF_DW,
//! FaceStressTable)

template <typename SA>
KOKKOS_INLINE_FUNCTION
void DiffusionWeights(const SA &x, const int dir, const int m, const int k,
                      const int j, const int i, const Real w, Real &al, Real &ar,
                      const FacePre *pp = nullptr) {
  const Real gs = (1.0 - w)*((pp && pp->on) ? pp->hd : HrDiffusion(x, dir, m, k, j, i));
  al = gs*x.fc[dir](m,CLF_DW,k,j,i);
  ar = -gs*x.fc[dir](m,CLF_DW+1,k,j,i);
}

//----------------------------------------------------------------------------------------
//! \fn Real OwnerAV
//! \brief A/V of face (kf,jf,iff), s = 1 the upper one of cell (k,j,i); cubed sphere: V
//! the owner's, so the two panels of a seam face agree

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real OwnerAV(const SA &x, const int dir, const int m, const int kf, const int jf,
             const int iff, const int k, const int j, const int i, const int s) {
  if (!x.cub) return DivW(x, dir, m, k, j, i, s);
  return ((dir == 0) ? x.ae0 : x.area[dir])(m,kf,jf,iff)/x.g(m,CLG_F+3,k,j,i);
}

//----------------------------------------------------------------------------------------
//! \fn Real SurfaceShare
//! \brief face_surface: the share b of a face between a thick cell T and a thin one, with
//! f(a, b) = (1 - e^-a)^2 e^-b of their half-cell depths tg (HcTauW): b = f(T, thin) -
//! f(thin, T), 0 between equal cells; lt: 1 if T is the lower cell

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real SurfaceShare(const SA &x, const int dir, const int m, const int k,
                  const int j, const int i, int &lt, Real tg[4]) {
  Real wl, wr;
  HcTauW(x, dir, m, k, j, i, wl, wr, tg);
  lt = (tg[0] > tg[1]) ? 1 : 0;
  return (exp(-tg[lt]) - exp(-tg[1-lt]))*(1.0 - exp(-(tg[0] + tg[1])));
}

//----------------------------------------------------------------------------------------
//! \fn Real SurfaceCap
//! \brief face_surface: the most of the row's B that T's E* may take through one face

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real SurfaceCap(const SA &x, const Real b, const Real tau, const Real dnn) {
  return fmin(b*(1.0 + tau/dnn), 1.0)/(3.0*x.nf);
}

//----------------------------------------------------------------------------------------
//! \fn FaceSurf SurfaceFace
//! \brief face_surface: an opaque cell beside a thin one shines from its surface, not
//! from its centre.  Each half cell solved for a constant F with the gas's a E and the
//! beta term g = c HrBeta/chi_T, r = b tau/(c D_nn), P = r a, B(y) = y/(e^y - 1):
//!   r_L (F - g_L) = B(-P_L) E_L - B(P_L) E_sL,
//!   r_R (F - g_R) = B(-P_R) E_sR - B(P_R) E_R,
//!   F = c (g+ E_sL + g- E_sR) = fl E_L + fr E_R + fg,
//! so the signs hold at any P and a uniform E keeps F = a E.  al, ar: w fl, w fr and the
//! diffusion of 1 - w.  T's E is (1 - l) E + l E*, E* = CLW_ES its E of this pass without
//! transport: the bend of E inside T by its net flux, with l al E* <= v B V/(h A), v =
//! SurfaceCap.  Es: T's surface E for E_L, E_R = el, er

struct FaceSurf {
  Real b, l, al, ar, fg, p, q, rl, rr, bl, br, cl, cr, gl, gr, d;   // (p, q: c |g+-|;
  int lt;                                // bl, cl = B(P_L), B(-P_L); d: the denominator)
  Real pn = 0.0;   // (cs: HrPi's rest of the normal pressure, HrSurfN)
  KOKKOS_INLINE_FUNCTION Real Es(const Real el, const Real er) const {
    return lt ? (cl*el*(cr + q*rr) + rl*(q*br*er + gl*(cr + q*rr) - q*rr*gr))/d
              : (br*er*(bl + p*rl) + rr*(p*cl*el - gr*(bl + p*rl) + p*rl*gl))/d;
  }
};

template <typename SA>
KOKKOS_INLINE_FUNCTION
FaceSurf SurfaceFace(const SA &x, const int dir, const int m, const int k,
                     const int j, const int i) {
  auto bern = [](const Real y) {
    return (fabs(y) < 1.0e-8) ? 1.0 - 0.5*y : fmax(y/expm1(y), 1.0e-30);
  };
  const int kl = k - (dir == 2), jl = j - (dir == 1), il = i - (dir == 0);
  FaceSurf f;
  Real tg[4], ul = 0.0, ur = 0.0, gl;
  f.b = SurfaceShare(x, dir, m, k, j, i, f.lt, tg);
  const Real dl = x.c*fmax(FaceDnn(x, dir, m, k, j, i, kl, jl, il), 1.0e-10);
  const Real dr = x.c*fmax(FaceDnn(x, dir, m, k, j, i, k, j, i), 1.0e-10);
  const Real w = FaceW(x, dir, m, k, j, i);
  DiffusionWeights(x, dir, m, k, j, i, w, f.al, f.ar);
  f.fg = 0.0;
  if (w > 0.0) {   // (the rest is the streaming share's)
    if (x.feedback) FaceAdvect(x, dir, m, k, j, i, ul, ur, gl);
    auto beta = [&](const int kk, const int jj, const int ii) {
      const Real ct = x.op(m,VET_OP_T,kk,jj,ii);
      if (!(x.feedback && ct > 0.0)) return 0.0;
      if (!x.cub) return x.c*HrBeta(x, CLW_EK, dir, m, kk, jj, ii)/ct;
      Real b = 0.0;   // (cs: the normal part)
      for (int c = 0; c < 3; ++c) {
        b += CsG<CLG_N>(x, m,3*dir+c,k,j,i)*HrBeta(x, CLW_EK, c, m, kk, jj, ii);
      }
      return x.c*b/ct;
    };
    f.gl = beta(kl, jl, il);
    f.gr = beta(k, j, i);
    f.rl = f.b*tg[0]/dl;
    f.rr = f.b*tg[1]/dr;
    f.bl = bern(f.rl*ul);
    f.cl = bern(-f.rl*ul);
    f.br = bern(f.rr*ur);
    f.cr = bern(-f.rr*ur);
    Real pl = x.c*x.fc[dir](m,CLF_HP,k,j,i), pr = x.c*x.fc[dir](m,CLF_HM,k,j,i);
    f.p = pl;
    f.q = -pr;
    f.d = f.bl*f.cr + f.p*f.rl*f.cr + f.q*f.rr*f.bl;
    f.al += w*pl*f.cl*f.cr/f.d;
    f.ar += w*pr*f.bl*f.br/f.d;
    f.fg = w*(f.p*f.rl*f.cr*f.gl + f.q*f.rr*f.bl*f.gr)/f.d;
  }
  const int kt = f.lt ? kl : k, jt = f.lt ? jl : j, it = f.lt ? il : i;
  const Real at = f.lt ? f.al : -f.ar;
  const Real s = x.w(m,CLW_ED,kt,jt,it)/
                 (x.h*OwnerAV(x, dir, m, k, j, i, kt, jt, it, f.lt));
  const Real tt = tg[1-f.lt], dt = f.lt ? dl : dr;
  const Real cap = s*SurfaceCap(x, f.b, tt, dt/x.c);
  f.l = f.b*fmin(tt/dt*s/(3.0*x.nf), 1.0);
  if (f.l*at > cap) f.l = cap/at;
  return f;
}

//----------------------------------------------------------------------------------------
//! \fn void FaceWeights
//! \brief coefficients al, ar of E_L, E_R in the face flux (all but the cross terms and
//! G); physical boundaries take their boundary form; up: the upwind share phi and
//! (face_surface) the fluxes of E* and of the beta term

template <typename SA>
KOKKOS_INLINE_FUNCTION
bool IsBoundaryFace(const SA &x, const int dir, const int m, const int k,
                    const int j, const int i);

//----------------------------------------------------------------------------------------
//! \fn void FacePreFill
//! \brief FacePre of face (k,j,i) normal to dir (x: any of RhsFaces' args, they share
//! every array); a boundary face is left unfilled

template <typename SA>
KOKKOS_INLINE_FUNCTION
void FacePreFill(const SA &x, const int dir, const int m, const int k,
                 const int j, const int i, FacePre &p) {
  p.on = false;
  p.na = p.nc = p.nl = true;
  if (x.fwc || IsBoundaryFace(x, dir, m, k, j, i)) return;
  const int kl = k - (dir == 2), jl = j - (dir == 1), il = i - (dir == 0);
  p.hd = HrDiffusion(x, dir, m, k, j, i);
  if (x.feedback) {
    FaceAdvect(x, dir, m, k, j, i, p.ul, p.ur, p.gl);
    p.bts = FaceNormalPart(x, CLW_BT, dir, m, k, j, i, kl, jl, il) +
            FaceNormalPart(x, CLW_BT, dir, m, k, j, i, k, j, i);
    p.sre = x.w(m,CLW_RE,kl,jl,il) + x.w(m,CLW_RE,k,j,i);
    auto rk = [&](const int kk, const int jj, const int ii) {
      return x.w(m,CLW_GX,kk,jj,ii)*x.op(m,VET_OP_E,kk,jj,ii)*x.w(m,CLW_EK,kk,jj,ii);
    };
    p.srk = rk(kl, jl, il) + rk(k, j, i);
    p.xl = 0.0;
    p.xr = 0.0;
    FaceCross(x, dir, m, k, j, i, p.xl, p.xr);
  }
  p.on = true;
}

//----------------------------------------------------------------------------------------
//! \fn Real EndOut
//! \brief the light out through an open physical face over c, per E of the end cell (kc,jc,
//! ic) (signed: < 0 through a low face), from the closure of x: the end cell's half range

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real EndOut(const SA &x, const int dir, const int m, const int k, const int j, const int i,
            const int s) {
  const int kc = k - s*(dir == 2), jc = j - s*(dir == 1), ic = i - s*(dir == 0);
  // (an open r end's net outflow h+ + h- in area form: the end cell's half ranges)
  // (ray_book: the face's own, uncapped: an outflow)
  Real a = x.c*x.cs(m,(x.bok ? FiSlot(false) + 2*dir + s : (s ? CLN_HP : CLN_HM) + dir),
                    kc,jc,ic);
  // (ray_trk: the lines' own through that face)
  if (dir == 0 && (x.sph || x.cub) && !x.bok && !x.trk) {
    const Real h = x.cs(m,CLN_HP,kc,jc,ic) + x.cs(m,CLN_HM,kc,jc,ic);
    a += x.c*(s ? fmax(h, 0.0) : fmin(h, 0.0))*
         (AreaRatio(x, 0, m, k, j, i, kc, jc, ic) - 1.0);
  }
  return a;
}

//----------------------------------------------------------------------------------------
//! \fn Real EndGiven
//! \brief under a bath: the part of an open x1 face's flux that does not follow the end
//! cell's E, at its low (s = 0) or high end: the bath's light that went straight through,
//! as much of it as has arrived (BathRows); 0 without a bath

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real EndGiven(const SA &x, const int m, const int k, const int j, const int i, const int s) {
  return (x.bsl < 0) ? 0.0 : x.cs(m,x.bsl+1,k,j,i-s)*x.cs(m,CLN_J,k,j,i-s)*
                             fmin(fmax(x.cs(m,x.bsl+2,k,j,i-s), 0.0), 1.0);
}

//----------------------------------------------------------------------------------------
//! \fn void EndSlope
//! \brief ray_trk: the outflow c H of an open x1 face as the row of its end cell e and the
//! next one n, hp E_e - g E_n.  The lines' light out holds e's own S and S's slope between
//! e and n (TrkRise).  All of it as a ratio to E_e, taken on in time, answers a change of
//! E_e a step late with the wrong sign: from 2.4 depths on it swings, more each step
//! (trkgeo/growth.py).  So h E_e + g (q E_e - E_n), g the lines' answer to the slope, by the
//! depths of the cells, q the rays' J_n/J_e of the same builds as h: at that ratio the
//! lines' own outflow whatever g is, for E and time to second order.  f the face, s its side

template <typename SA>
KOKKOS_INLINE_FUNCTION
void EndSlope(const SA &x, const int m, const int k, const int j, const int f, const int s,
              const Real h, Real &hp, Real &g) {
  const int e = s ? f - 1 : f, n = s ? f - 2 : f + 1;
  hp = h;
  g = 0.0;
  const Real je = x.cs(m,CLN_J,k,j,e), jn = x.cs(m,CLN_J,k,j,n);
  if (!(je > 0.0 && jn > 0.0)) {return;}
  Real wl, wr, tg[4];
  HcTauW(x, 0, m, k, j, s ? e : n, wl, wr, tg);   // (the half depths beside their face)
  const Real te = tg[s ? 1 : 0], tn = tg[s ? 0 : 1];
  if (!(te > 0.0 && tn > 0.0)) {return;}
  // the light out of a unit slope along each of four directions of the half range (Gauss)
  constexpr Real mu[4] = {0.06943184420297371, 0.33000947820757187, 0.6699905217924281,
                          0.9305681557970263};
  constexpr Real w[4] = {0.17392742256872692, 0.3260725774312731, 0.3260725774312731,
                         0.17392742256872692};
  Real a = 0.0;
  for (int b = 0; b < 4; ++b) {
    const Real d = 2.0*te/mu[b];
    a += 0.5*w[b]*mu[b]*((d > 1.0e-2) ? 1.0 + exp(-d) + 2.0*expm1(-d)/d : d*d/6.0);
  }
  g = a*te/(te + tn)*tn/fmax(te, tn);
  hp = h + g*jn/je;
}

//----------------------------------------------------------------------------------------
//! \fn int EndFace
//! \brief the second cell of an open x1 face's flux al E_l + ar E_r (ray_trk): the cell
//! beyond the face does not exist, its weight is that of the end cell's inner neighbour
//! (EndSlope); 0: the face's two cells are its neighbours, 1, -1 the low, high end

template <typename SA>
KOKKOS_FORCEINLINE_FUNCTION
int EndFace(const SA &x, const int dir, const int m, const int k, const int j, const int i) {
  if (SA::inr || !x.trk || dir != 0 || (i != x.is && i != x.ie + 1)) {return 0;}
  return !IsBoundaryFace(x, 0, m, k, j, i) ? 0 : ((i == x.is) ? 1 : -1);
}

template <typename SA>
KOKKOS_INLINE_FUNCTION
void FaceWeights(const SA &x, const int dir, const int m, const int k,
                 const int j, const int i, Real &al, Real &ar, Real *up = nullptr,
                 const FacePre *pp = nullptr) {
  const bool pre = pp && pp->on;
  if (x.fwc) {
    al = x.fc[dir](m,CLF_QL,k,j,i);
    ar = x.fc[dir](m,CLF_QL+1,k,j,i);
    return;
  }
  const int kl = k - (dir == 2), jl = j - (dir == 1), il = i - (dir == 0);
  const int pos = (dir == 0) ? i : ((dir == 1) ? j : k);
  const int lo = (dir == 0) ? x.is : ((dir == 1) ? x.js : x.ks);
  const int hi = (dir == 0) ? x.ie + 1 : ((dir == 1) ? x.je + 1 : x.ke + 1);
  al = 0.0;
  ar = 0.0;
  // (under a bath: per what the cells alone send, the rest is EndGiven's)
  const bool bth = (dir == 0 && x.bsl >= 0);
  if (!SA::inr && pos == lo && FaceBc(x, m, 2*dir) != VET_IBC_PERIODIC) {
    if (!IsOpenFace(x, m, 2*dir)) return;   // (a wall; an imposed flux is all source)
    const bool beam = x.use_beam && dir == 0 && x.beam(m,k-x.ks,j-x.js) > 0.0;
    // (ray_trk: FaceBracket's, so that the net flux at E = J is the lines' own)
    const bool tf = x.trk && dir == 0;
    ar = tf ? x.c*x.fc[0](m,CLF_HM,k,j,i) : EndOut(x, dir, m, k, j, i, 0);
    if (bth && !tf && x.cs(m,x.bsl,k,j,i) != 0.0) {ar = x.cs(m,x.bsl,k,j,i);}
    // (an open end carries a E, the end cell's on outflow)
    if (tf) {al = x.c*x.fc[0](m,CLF_HP,k,j,i);}   // (EndFace)
    if (x.feedback && !x.hi && IsOpenFace(x, m, 2*dir) && !beam) {
      ar += fmin(FaceNormalPart(x, CLW_A1, dir, m, k, j, i, k, j, i), 0.0);
    }
    return;
  }
  if (!SA::inr && pos == hi && FaceBc(x, m, 2*dir+1) != VET_IBC_PERIODIC) {
    if (!IsOpenFace(x, m, 2*dir+1)) return;
    const bool tf = x.trk && dir == 0;
    al = tf ? x.c*x.fc[0](m,CLF_HP,k,j,i) : EndOut(x, dir, m, k, j, i, 1);
    if (bth && !tf && x.cs(m,x.bsl,kl,jl,il) != 0.0) {al = x.cs(m,x.bsl,kl,jl,il);}
    if (tf) {ar = x.c*x.fc[0](m,CLF_HM,k,j,i);}   // (EndFace)
    if (x.feedback && !x.hi && IsOpenFace(x, m, 2*dir+1)) {
      al += fmax(FaceNormalPart(x, CLW_A1, dir, m, k, j, i, kl, jl, il), 0.0);
    }
    return;
  }
  const Real w = FaceW(x, dir, m, k, j, i);
  const Real th = FaceTheta(x, dir, m, k, j, i);
  if (x.fsf && !x.hi && !x.wz) {
    const FaceSurf f = SurfaceFace(x, dir, m, k, j, i);
    al = f.al;
    ar = f.ar;
    Real &at = f.lt ? al : ar;
    if (up) {
      up[1] = f.l*at*(f.lt ? x.w(m,CLW_ES,kl,jl,il) : x.w(m,CLW_ES,k,j,i));
      up[2] = f.fg;
    }
    at *= 1.0 - f.l;
  } else {
    DiffusionWeights(x, dir, m, k, j, i, w, al, ar, pp);
    al += w*x.c*x.fc[dir](m,CLF_HP,k,j,i);
    ar += w*x.c*x.fc[dir](m,CLF_HM,k,j,i);
  }
  const Real q = MemoryUpwind(x, dir, m, k, j, i);
  if (q > 0.0) al += q;
  if (q < 0.0) ar += q;
  if (x.feedback) {
    // (what the gas holds and carries, 1 - theta, by the gas's own theta)
    const Real s = (x.sfs >= 0) ? CarryShare(x, dir, m, k, j, i, w) :
                   (1.0 - w)*(1.0 - FaceTheta(x, dir, m, k, j, i, true));
    Real ul, ur, gl;
    if (pre) {
      ul = pp->ul;
      ur = pp->ur;
      gl = pp->gl;
    } else {
      FaceAdvect(x, dir, m, k, j, i, ul, ur, gl);
    }
    const Real gr = 1.0 - gl;
    const Real sl = gl*s*ul, sr = gr*s*ur;
    // the beta term th c beta_f (hc kP a T^4 - hc kE E)_f of eq. 57 (Ma et al. 2025)
    const Real bts = pre ? pp->bts :
                     (FaceNormalPart(x, CLW_BT, dir, m, k, j, i, kl, jl, il) +
                      FaceNormalPart(x, CLW_BT, dir, m, k, j, i, k, j, i));
    const Real b = -0.25*(1.0 - w)*th*x.c*bts*x.h*x.c;
    // of (1 - r) kE E: emission follows E through the gas T (r = s/(d cv + s)); the full
    // hc kE beta would break the M-matrix of an opaque moving cell
    const Real rl = 1.0 - x.w(m,CLW_GX,kl,jl,il);
    const Real rr = 1.0 - x.w(m,CLW_GX,k,j,i);
    const Real bl = b*x.op(m,VET_OP_E,kl,jl,il)*rl, br = b*x.op(m,VET_OP_E,k,j,i)*rr;
    al += sl;
    ar += sr;
    // (the stress's P v, FaceCross, in s as a E: the flux relaxes to it at the rate of
    // the branch's memory theta F_v^n, which holds the rest)
    const Real sc = s;
    Real xl = 0.0, xr = 0.0;
    if (pre) {
      xl = pp->xl;
      xr = pp->xr;
    } else {
      FaceCross(x, dir, m, k, j, i, xl, xr);
    }
    xl *= sc;
    xr *= sc;
    al += xl;
    ar += xr;
    al += bl;
    ar += br;
    // (where al < 0 or ar > 0, the least donor-cell share phi that
    // restores the M-matrix, continuous; AdvectCorr adds phi x the rest, lagged)
    if (!(al >= 0.0 && ar <= 0.0)) {
      auto need = [](const Real c, const Real d) {   // least p >= 0 with c + p d >= 0
        return (c >= 0.0) ? 0.0 : ((d > 0.0) ? -c/d : 1.0);
      };
      // (the donor takes the other cell's share too: al = s ul, ar = 0 at phi = 1)
      const Real o = (gl*ul + gr*ur > 0.0) ? gr : -gl;
      // (cross: the donor takes the other cell's FaceCross part too, AdvectCorr)
      const Real xo = (o > 0.0) ? xr : -xl;
      const Real phi = fmin(fmax(need(al, o*s*ul + xo), need(-ar, o*s*ur + xo)), 1.0);
      if (up) *up = phi;
      al += phi*(o*s*ul + xo);
      ar -= phi*(o*s*ur + xo);
    }
  }
  // (the cross flux q E_donor, FaceDonor; keeps al >= 0 >= ar)
  if (x.xq >= 0 && !x.hi) {   // (the energy flux; F^H keeps the central form)
    al += x.fc[dir](m,x.xq,k,j,i);
    ar += x.fc[dir](m,x.xq+1,k,j,i);
  }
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
//! \fn Real RayFace
//! \brief the rays' flux through face (k,j,i) normal to dir: the upper cell's (across a
//! MeshBlock edge the neighbour's, one value per face); a panel seam's high face: its
//! last cell's (CLN_FH, as the ghost's x2 or x3 may be another axis)

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real RayFace(const SA &x, const int dir, const int m, const int k,
             const int j, const int i) {
  if (x.fvw != nullptr) {Kokkos::atomic_add(x.fvw, 1.0);}   // (dbg_fvc_wire)
  if (x.cub && dir > 0 && ((dir == 1) ? j > x.je : k > x.ke) &&
      x.mbc(m,2*dir+1) == BoundaryFlag::panel) {
    return x.cs(m,CLN_FH+4*(dir-1),k-(dir == 2),j-(dir == 1),i);
  }
  return x.cs(m,(dir == 0) ? CLN_FX : ((dir == 1) ? CLN_F2 : CLN_F3),k,j,i);
}

//----------------------------------------------------------------------------------------
//! \fn Real FaceRayPi
//! \brief the rays' momentum flux through face (k,j,i) normal to dir (component c, along
//! +dir), the sum beside RayFace's, in HrPi's frame and per its area.  The rays cross the
//! face's chord vector a, HrPi takes the unit normal (sph) or the closed S/A (cs, sv/af):
//! the difference times the normal pressure K, so uniform light gives HrPi's value

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real FaceRayPi(const SA &x, const int dir, const int c, const int m, const int k,
               const int j, const int i, const Real sv[3], const Real af) {
  int f0 = (dir == 0) ? CLN_FX : ((dir == 1) ? CLN_F2 : CLN_F3), kc = k, jc = j;
  if (x.fvw != nullptr) {Kokkos::atomic_add(x.fvw + 1, 1.0);}   // (dbg_fvc_wire)
  if (x.cub && dir > 0 && ((dir == 1) ? j > x.je : k > x.ke) &&
      x.mbc(m,2*dir+1) == BoundaryFlag::panel) {   // (as RayFace)
    f0 = CLN_FH + 4*(dir-1);
    kc -= (dir == 2);
    jc -= (dir == 1);
  }
  const Real q = x.cs(m,f0+1+c,kc,jc,i);
  // ray_fvc on sp: the walk books the exact face's own momentum flux per unit area, along
  // its unit normal, components in the face's (e_r, e_theta, e_phi): no chord-vector turn
  // (the face sums of both: per the area DivW uses, so area x value = the walk's booking)
  const bool fwk = x.ffv && !FvcBelow(x, m, i);   // (the walk's face: line-3y)
  if (fwk && x.sph) return q;
  // ray_fvc on the cubed sphere: Cartesian components of the momentum through the exact
  // face vector a_F, per DivW's area (ae0 radial, area[dir] lateral): no closed-S turn
  if (fwk && x.cub) return q;
  if (x.sph) {
    const Real t = x.ftl(m,dir,dir,j);
    return q + ((c == dir) - x.ftl(m,dir,c,j))*x.cs(m,f0+1+dir,kc,jc,i)/t;
  }
  if (!x.cub || dir > 0) return q;
  const Real r = x.area[0](m,k,j,i)/af;
  Real pn = 0.0;
  for (int b = 0; b < 3; ++b) {
    pn += x.cs(m,f0+1+b,k,j,i)*CsG<CLG_N>(x, m,b,k,j,i);
  }
  return r*q + (sv[c]/af - r*CsG<CLG_N>(x, m,c,k,j,i))*pn;
}

//----------------------------------------------------------------------------------------
//! \fn Real FaceRayK
//! \brief what the thin share k+ E_L + k- E_R of the momentum flux through face (k,j,i)
//! lacks to the rays' own (FaceRayPi), per E of each of its two cells: with it E = J
//! gives the rays' momentum flux, as FaceBracket's h+- give their energy flux.  The k+-
//! alone are the cells' centres': in a cell that is not thin their flux misses the force
//! by tens of per cent.  One value per face; 0 at a boundary, in a ray hole, and with
//! face_force = cells

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real FaceRayK(const SA &x, const int dir, const int c, const int m, const int k,
              const int j, const int i, const Real sv[3], const Real sa, const Real af,
              Real *den = nullptr) {
  const int kl = k - (dir == 2), jl = j - (dir == 1), il = i - (dir == 0);
  const Real rl = x.cs(m,CLN_JR,kl,jl,il), rr = x.cs(m,CLN_JR,k,j,i);
  if (!(rl > 0.0 && rr > 0.0)) return 0.0;
  auto kj = [&](const int tk, const int tj) {
    return FaceHalfK(x, dir, c, m, k, j, i, kl, jl, il, tk, tj, true, sv, sa, af)*
           x.cs(m,CLN_JR,kl+tk,jl+tj,il) +
           FaceHalfK(x, dir, c, m, k, j, i, k, j, i, tk, tj, false, sv, sa, af)*
           x.cs(m,CLN_JR,k+tk,j+tj,i);
  };
  int tk, tj;
  const Real lam = SeamShare(x, dir, m, k, j, i, tk, tj);
  Real p = (1.0 - lam)*kj(0, 0);
  if (lam > 0.0) p += lam*kj(tk, tj);
  // (per the light the face itself carries, at least: its normal momentum flux bounds the
  // face's J from below, P_nn <= J, so lit faces keep rl + rr (P_nn <= (rl + rr)/2 there).
  // Light that crosses a face but misses both centres (a beam's edge, a shadow's corner:
  // P_nn 1e-3, the centres' J 1e-14) made this ratio, and the thin stress w K (E_L + E_R)
  // of a dark cell, grow without bound as the centres darkened (div Pi 1e10 x E))
  // (den: the face's denominator, one per face; HrPi3's three components share it)
  Real d;
  if (den != nullptr && *den >= 0.0) {
    d = *den;
  } else {
    d = fmax(rl + rr, fabs(FaceRayPi(x, dir, dir, m, k, j, i, sv, af)));
    if (den != nullptr) *den = d;
  }
  return (FaceRayPi(x, dir, c, m, k, j, i, sv, af) - p)/d;
}

//----------------------------------------------------------------------------------------
//! \fn void FaceStressTable
//! \brief the stress of inner face (k,j,i) per E of its low (L) and high (R) cell, fixed
//! between two FaceCoefficients (closure, opacity, w), so HrPi and FaceCross read it
//! (CLF_SG): sigma_L = (1 - w) wl D_L + w k+_L + w FaceRayK, sigma_R = (1 - w)(1 - wl) D_R
//! + w k-_R + w FaceRayK (FaceStressW, FaceStressSide, FaceHalfK; cs: components
//! Cartesian, a seam face's share 1 - lam of its own two cells, SeamShare: the cells next
//! along the seam and the lateral depth drop, HrDrop, are added where it is read).
//! CLF_DW: DiffusionWeights' a n.D.n/v and curvature terms of E_L, -E_R

template <typename SA>
KOKKOS_INLINE_FUNCTION
void FaceStressTable(const SA &x, const int dir, const int m, const int k, const int j,
                     const int i) {
  const int kl = k - (dir == 2), jl = j - (dir == 1), il = i - (dir == 0);
  Real sv[3] = {0.0, 0.0, 0.0}, sa = 0.0;
  const Real af = x.cub ? CsFaceS(x, dir, m, kl, jl, il, 1, sv, sa) : 1.0;
  const Real w = x.fc[dir](m,CLF_W,k,j,i), wl = FaceStressW(x, dir, m, k, j, i);
  int tk, tj;
  const Real l0 = 1.0 - SeamShare(x, dir, m, k, j, i, tk, tj);
  Real dn = -1.0;   // (FaceRayK's denominator, once)
  for (int c = 0; c < 3; ++c) {
    Real sl = (1.0 - w)*wl*FaceStressSide(x, dir, c, m, kl, jl, il, sv, af);
    Real sr = (1.0 - w)*(1.0 - wl)*FaceStressSide(x, dir, c, m, k, j, i, sv, af);
    Real rk = 0.0;
    if (w > 0.0) {
      sl += w*FaceHalfK(x, dir, c, m, k, j, i, kl, jl, il, 0, 0, true, sv, sa, af);
      sr += w*FaceHalfK(x, dir, c, m, k, j, i, k, j, i, 0, 0, false, sv, sa, af);
      if (x.ffr) rk = w*FaceRayK(x, dir, c, m, k, j, i, sv, sa, af, &dn);
    }
    x.fc[dir](m,CLF_SG+c,k,j,i) = l0*sl + rk;
    x.fc[dir](m,CLF_SG+3+c,k,j,i) = l0*sr + rk;
  }
  const FaceMet fm = FaceMetric(x, dir, m, k, j, i);
  Real dl = FaceDnn(x, dir, m, k, j, i, kl, jl, il);
  Real dr = FaceDnn(x, dir, m, k, j, i, k, j, i);
  GroupWidth(x, dir, m, i, dl, dr);
  if (x.sph) {
    dl = fm.a*dl - fm.hr*SphFaceFactor(x, 2, dir, m, k, j, i);
    dr = fm.a*dr + fm.hr*SphFaceFactor(x, 3, dir, m, k, j, i);
  } else {
    dl *= fm.a/fm.v;
    dr *= fm.a/fm.v;
  }
  x.fc[dir](m,CLF_DW,k,j,i) = dl;
  x.fc[dir](m,CLF_DW+1,k,j,i) = dr;
}

//----------------------------------------------------------------------------------------
//! \fn int TransSide
//! \brief 1 if cell (k,j,i)'s transverse stress terms reach across its side s along b
//! (interior, MeshBlock, periodic, reflecting); 0 at open, imposed-flux, pole and seam
//! faces, where the cell itself replaces the ghost (one sided)

template <typename SA>
KOKKOS_INLINE_FUNCTION
int TransSide(const SA &x, const int b, const int m, const int k, const int j,
              const int i, const int s) {
  const int pos = (b == 0) ? i : ((b == 1) ? j : k);
  const int end = s ? ((b == 0) ? x.ie : ((b == 1) ? x.je : x.ke))
                    : ((b == 0) ? x.is : ((b == 1) ? x.js : x.ks));
  const int t = FaceBc(x, m, 2*b + s);
  const BoundaryFlag f = x.mbc(m,2*b+s);
  return (pos != end || (f != BoundaryFlag::polar && f != BoundaryFlag::panel &&
                         (t == VET_IBC_PERIODIC || t == VET_IBC_REFLECT))) ? 1 : 0;
}

//----------------------------------------------------------------------------------------
//! \fn void CsSeamCoef
//! \brief cubed sphere: the seam ghost's P - P0 as c0 P0 + c1 P1 + c2 P2 (cells 0, si,
//! 2 si in panel, P = D_n E): second-order extrapolant, d = (4 P1 - 3 P0 - P2)/2 clamped
//! to [0, 2 (P1 - P0)] where E^n is rough (CLN_SEAM_SMOOTH); the clamp case from E^n
//! keeps the operator linear over the step

template <typename SA>
KOKKOS_INLINE_FUNCTION
void CsSeamCoef(const SA &x, const int n, const int q, const int m,
                const int k, const int j, const int i, const int si, Real c[3]) {
  const int dk = (q == 2)*si, dj = (q == 1)*si, di = (q == 0)*si;
  auto p = [&](const int o) {
    return x.cs(m,n,k+o*dk,j+o*dj,i+o*di)*x.w(m,CLW_EO,k+o*dk,j+o*dj,i+o*di);
  };
  const Real s1 = p(1) - p(0), d = 0.5*(4.0*p(1) - 3.0*p(0) - p(2));
  const Real lo = fmin(0.0, 2.0*s1), hi = fmax(0.0, 2.0*s1);
  // (only where E^n is not smooth: a second difference past CLN_SEAM_SMOOTH of the
  // least E^n of the three; a smooth extremum keeps the second-order extrapolant)
  auto eo = [&](const int o) {return fabs(x.w(m,CLW_EO,k+o*dk,j+o*dj,i+o*di));};
  const bool rough = fabs(p(2) - 2.0*p(1) + p(0)) >
                     CLN_SEAM_SMOOTH*fmin(eo(0), fmin(eo(1), eo(2)));
  const bool cl = rough && (d < lo || d > hi), z = (s1 > 0.0) ? (d < lo) : (d > hi);
  c[0] = !cl ? 2.0 : (z ? -1.0 : 3.0);   // (d: P1 - 2 d; d = 0: P1; d = 2 s1: P1 - 4 s1)
  c[1] = !cl ? -3.0 : (z ? 1.0 : -3.0);
  c[2] = !cl ? 1.0 : 0.0;
}

//----------------------------------------------------------------------------------------
//! \fn Real FaceStress
//! \brief d_b(D_{dir,b} E) at a face (E = work vector e): the normal part from the two
//! cells (if normal), plus off physical boundaries the transverse part over four cells.
//! rb (spherical polar x3 faces): adds the torque form's terms at the physical x1 faces

template <typename SA>
CLEAN_HIP_INLINE KOKKOS_INLINE_FUNCTION
Real FaceStress(const SA &x, const int e, const int dir, const int m,
                const int k, const int j, const int i, const bool normal,
                Real *rb = nullptr) {
  const int kl = k - (dir == 2), jl = j - (dir == 1), il = i - (dir == 0);
  Real div = 0.0;
  const FaceMet fm = FaceMetric(x, dir, m, k, j, i);
  if (normal) {   // (the normal stress of the two (half) cells, FaceMet)
    div = fm.a*(FaceDnn(x, dir, m, k, j, i, k, j, i)*x.w(m,e,k,j,i) -
                FaceDnn(x, dir, m, k, j, i, kl, jl, il)*x.w(m,e,kl,jl,il));
    if (x.sph) {
      div += fm.hr*(SphFaceFactor(x, 2, dir, m, k, j, i)*x.w(m,e,kl,jl,il) +
                    SphFaceFactor(x, 3, dir, m, k, j, i)*x.w(m,e,k,j,i));
    }
  }
  if (x.cub) {   // (cubed sphere: lateral sums over V_f; none on a seam face, whose
    // mirror chord is normal to it, so the two-point term is all of n.div(D E))
    if (!IsBoundaryFace(x, dir, m, k, j, i) && !CsSeamFace(x, dir, m, k, j, i)) {
      div += CsLat(x, dir, m, k, j, i, kl, jl, il) +
             CsLat(x, dir, m, k, j, i, k, j, i);
    } else if (CsSeamFace(x, dir, m, k, j, i)) {
      // (seam: the chord crosses the seam off the face's centre along it, CsSeamShift;
      // the two-point term moved there with the face next along the seam, lam (T' - T),
      // in the cross part: al, ar keep their M-matrix.  First order without it)
      int tk = 0, tj = 0;
      const Real lam = SeamShare(x, dir, m, k, j, i, tk, tj);
      if (lam > 0.0) {
        auto two = [&](const int kk, const int jj, const FaceMet &f) {
          Real dl = FaceDnn(x, dir, m, kk, jj, i, kk-(dir == 2), jj-(dir == 1), i);
          Real dr = FaceDnn(x, dir, m, kk, jj, i, kk, jj, i);
          if (!normal) GroupWidth(x, dir, m, i, dl, dr);   // (the energy flux)
          return f.a*(dr*x.w(m,e,kk,jj,i) -
                      dl*x.w(m,e,kk-(dir == 2),jj-(dir == 1),i))/f.v;
        };
        const FaceMet fn = FaceMetric(x, dir, m, k+tk, j+tj, i);
        return div/fm.v + lam*(two(k+tk, j+tj, fn) - two(k, j, fm));
      }
    }
    return div/fm.v;
  }
  if (!x.multi_d || IsBoundaryFace(x, dir, m, k, j, i)) return div;
  // (lateral sums Y over V_f; sph phi faces keep the torque form)
  if (x.ys && !(x.sph && dir == 2)) {
    // (the lateral sums' A over V_f on every curvilinear mesh, a stretched x1 too, as
    // CsLateralStress weights them; uniform Cartesian 1/dx, V = 1)
    const Real vf = (x.sph || x.str1) ? 0.5*(x.vol(m,k,j,i) + x.vol(m,kl,jl,il)) : 1.0;
    return div + (CsLat(x, dir, m, k, j, i, kl, jl, il) +
                  CsLat(x, dir, m, k, j, i, k, j, i))/vf;
  }
  for (int b = 0; b < 3; ++b) {
    if (b == dir || (b == 1 && !x.multi_d) || (b == 2 && !x.three_d)) continue;
    const int ab = (dir + b == 1) ? 3 : ((dir + b == 2) ? 4 : 5);   // D12, D13, D23
    const int dk = (b == 2), dj = (b == 1), di = (b == 0);
    auto de = [&](const int kk, const int jj, const int ii) {
      return x.cs(m,ab,kk,jj,ii)*x.w(m,e,kk,jj,ii);
    };
    // (central; one sided where TransSide says the ghosts do not carry the field)
    const int up = TransSide(x, b, m, k, j, i, 1);
    const int dn = TransSide(x, b, m, k, j, i, 0);
    // (torque form: dual r faces i, i+1 and theta faces j, j+1)
    if (x.sph && dir == 2) {
      const Real vr = x.vol(m,k,j,i)*x.x1v(m,i)*x.tg(m,2,j);
      // (no ray cut, icd: D = I/3 at an inner x1 flux or wall face, as below a cut)
      auto pe = [&](const int jj, const int ii) {   // (D E)_{b,ph} at a dual face
        if (x.icd && b == 0 && ii == x.is && !dn && !IsOpenFace(x, m, 0)) return 0.0;
        const int jh = (jj > j && !up) ? j : jj, ih = (ii > i && !up) ? i : ii;
        const int jo = jj - (b == 1), io = ii - (b == 0);
        const int jw = (jo < j && !dn) ? j : jo, iw = (io < i && !dn) ? i : io;
        return 0.25*(de(k,jh,ih) + de(k-1,jh,ih) + de(k,jw,iw) + de(k-1,jw,iw));
      };
      if (b == 0) {
        div += (x.area[0](m,k,j,i+1)*x.x1f(m,i+1)*pe(j,i+1) -
                x.area[0](m,k,j,i)*x.x1f(m,i)*pe(j,i))*x.tg(m,2,j)/vr;
        auto ph = [&](const int s) {   // (a physical x1 face of the MeshBlock)
          return (s ? i == x.ie : i == x.is) && x.mbc(m,s) != BoundaryFlag::block &&
                 x.mbc(m,s) != BoundaryFlag::periodic;
        };
        if (rb) *rb += ((ph(1) ? x.area[0](m,k,j,i+1)*x.x1f(m,i+1)*pe(j,i+1) : 0.0) -
                        (ph(0) ? x.area[0](m,k,j,i)*x.x1f(m,i)*pe(j,i) : 0.0))*
                       x.tg(m,2,j)/vr;
      } else {
        div += (x.area[1](m,k,j+1,i)*x.tg(m,3,j+1)*pe(j+1,i) -
                x.area[1](m,k,j,i)*x.tg(m,3,j)*pe(j,i))*x.x1v(m,i)/vr;
      }
      continue;
    }
    if (up + dn == 0) continue;
    const Real rb = !x.sph ? 1.0 : ((dir == 0) ? x.x1f(m,i) : x.x1v(m,i));
    const Real w = (up + dn == 2) ? 1.0 : 2.0;   // (the span: two cells or one)
    const Real ib = (!x.sph && !(x.str1 && b == 0)) ? w*InvDx(x, b, m) :
                    ((b == 0) ? 2.0/(x.x1v(m,i+up) - x.x1v(m,i-dn)) :
                    ((b == 1) ? 2.0/(rb*(x.x2v(m,j+up) - x.x2v(m,j-dn))) :
                    w*InvDx(x, 2, m)/(rb*((dir == 1) ? x.tg(m,3,j) : x.tg(m,2,j)))));
    div += 0.25*ib*(de(k+up*dk,j+up*dj,i+up*di) + de(kl+up*dk,jl+up*dj,il+up*di)
                    - de(k-dn*dk,j-dn*dj,i-dn*di) - de(kl-dn*dk,jl-dn*dj,il-dn*di));
  }
  return div;
}

//----------------------------------------------------------------------------------------
//! \fn Real GroupStress
//! \brief what GroupWidth takes off the normal part of FaceStress (the energy flux's G)

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real GroupStress(const SA &x, const int e, const int dir, const int m, const int k,
                 const int j, const int i) {
  if (!x.mg || dir == 0 || x.mf(m,i) <= 1) return 0.0;
  const int kl = k - (dir == 2), jl = j - (dir == 1);
  const FaceMet fm = FaceMetric(x, dir, m, k, j, i);
  const Real d0 = FaceDnn(x, dir, m, k, j, i, kl, jl, i);
  Real dl = d0, dr = FaceDnn(x, dir, m, k, j, i, k, j, i);
  GroupWidth(x, dir, m, i, dl, dr);
  return fm.a*(d0 - dl)*(x.w(m,e,k,j,i) - x.w(m,e,kl,jl,i))/(x.cub ? fm.v : 1.0);
}

//----------------------------------------------------------------------------------------
//! \fn Real FaceCross
//! \brief flux of the off-diagonal Eddington terms, -(1-w) theta h c^2 d_b(D_{dir,b} E)
//! for b != dir.  E is work vector e.

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real FaceCross(const SA &x, const int e, const int dir, const int m,
               const int k, const int j, const int i) {
  if (!x.multi_d || (x.xq >= 0 && !x.hi) || IsBoundaryFace(x, dir, m, k, j, i)) {
    return 0.0;
  }
  const Real g = x.fwc ? x.fc[dir](m,CLF_QL+2,k,j,i) :
                 -(1.0 - FaceW(x, dir, m, k, j, i))*HrDiffusion(x, dir, m, k, j, i);
  return g*FaceStress(x, e, dir, m, k, j, i, false);
}

//----------------------------------------------------------------------------------------
//! \fn Real HrBranch
//! \brief the (1 - w) telegraph branch's own flux of work vector e at an inner face
//! (FaceWeights' and FaceCross' diffusion and MemoryUpwind's memory, without the
//! 1 - w): the next step's memory F_v^n

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real HrBranch(const SA &x, const int e, const int dir, const int m, const int k,
              const int j, const int i) {
  const int kl = k - (dir == 2), jl = j - (dir == 1), il = i - (dir == 0);
  const Real g = HrDiffusion(x, dir, m, k, j, i);
  const Real el = x.w(m,e,kl,jl,il), er = x.w(m,e,k,j,i);
  Real f = g*(x.fc[dir](m,CLF_DW,k,j,i)*el - x.fc[dir](m,CLF_DW+1,k,j,i)*er);
  if (x.multi_d && x.xq < 0) f -= g*FaceStress(x, e, dir, m, k, j, i, false);
  const Real q = MemoryUpwind(x, dir, m, k, j, i, true);
  return f + q*((q > 0.0) ? el : er);
}

//----------------------------------------------------------------------------------------
//! \fn Real AdvectCorr
//! \brief upwind advection: the lagged rest of the upwind share phi of a face,
//!   A_f = a_up E_up + [(a E)_f - a_up E_up]^k,  (a E)_f the FaceMeanL mean,
//! donor cell in the matrix (M-matrix at any beta tau), rest at E^k (CLW_EK).
//! The rest in the flow's direction is capped at the donor's own upwind flux
//! |a_up| E_up (face value at most 2 E_up): the central mean of a cell beside one
//! hundreds of times brighter would carry the neighbour's E out of the donor and
//! empty it (bsg inner-wall cells); a rest against the flow (face value
//! between E_up and E_down, >= 0) and |rest| <= |a_up| E_up are unchanged
//! advect_light = gas: no cap, AdvectLight's face value lies in 0 .. 2 E_up by itself

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real AdvectCorr(const SA &x, const int dir, const int m, const int k,
                const int j, const int i, const FacePre *pp = nullptr) {
  const int dk = (dir == 2), dj = (dir == 1), di = (dir == 0);
  auto e = [&](const int o) {return x.w(m,CLW_EK,k+o*dk,j+o*dj,i+o*di);};
  Real ul, ur, gl;
  if (pp && pp->on) {
    ul = pp->ul;
    ur = pp->ur;
    gl = pp->gl;
  } else {
    FaceAdvect(x, dir, m, k, j, i, ul, ur, gl);
  }
  const Real gr = 1.0 - gl;
  if (gl*ul + gr*ur > 0.0) {
    const Real r = gr*(ur*e(0) - ul*e(-1));
    if (x.alg) return r;
    return fmin(r, fabs(ul)*fmax(e(-1), 0.0));
  }
  const Real r = gl*(ul*e(-1) - ur*e(0));
  if (x.alg) return r;
  return fmax(r, -fabs(ur)*fmax(e(0), 0.0));
}

//----------------------------------------------------------------------------------------
//! \fn Real CarriedE
//! \brief advect_light = gas: the E that the gas velocity uf carries through a face: the
//! limited linear reconstruction (PLM: van Leer's, on spherical grids and an uneven x1 of
//! the volume centroids) of the upwind cell, as the gas's mass and energy; 0 <= E_f <= 2
//! E_up.  e(o): E of the cell o from the face's upper one, cln_edep deep.  As in the gas:
//! a merged lateral group is one cell, and a face that took the first-order flux
//! (cln_sfo) carries the donor cell.  The first cell at an end of the x1 mesh has no cell
//! beyond it: the slope to its one neighbour, at most that of a profile that falls to 0
//! at the cell's far face (PLM's own bound; without it the face carries more light than
//! the cell holds, and the solves of flux_pulse at 10 cells a step fail).  em: the two
//! cells' mean, for a face inside a group and a group too wide for the ghosts

template <typename SA, typename F>
KOKKOS_INLINE_FUNCTION
Real CarriedE(const SA &x, const int dir, const int m, const int k, const int j,
              const int i, const Real uf, const Real em, const F &e) {
  const bool lo = (uf > 0.0);        // (the upwind cell: the lower one)
  const int u = lo ? -1 : 0, s = lo ? 1 : -1;   // (its place, the way to the face)
  const Real eu = e(u);
  if (x.sfo.size() > 0 && ((x.sfo(m,k,j,i) >> dir) & 1)) return eu;
  const int f = (x.mg && dir > 0) ? x.mf(m,i) : 1;
  if (f > 1) {
    const int p = (dir == 1) ? j - x.js : k - x.ks;
    if (p%f != 0 || f >= x.edep) return em;
  }
  const Real ed = e(u + s);          // (the cell downwind of it)
  const bool end = (dir == 0) &&
                   (lo ? (i - 1 == x.is && FaceBc(x, m, 0) != VET_IBC_PERIODIC) :
                         (i == x.ie && FaceBc(x, m, 1) != VET_IBC_PERIODIC));
  Real ef, d;
  if ((x.geo && dir == 0) || (x.sph && dir == 1 && f == 1)) {
    auto &xv = (dir == 0) ? x.x1v : x.x2v;
    auto &xf = (dir == 0) ? x.x1f : x.x2f;
    const int p = (dir == 0) ? i : j, c = p + u;
    const Real h = fabs(xf(m,p) - xv(m,c)), dd = fabs(xv(m,c+s) - xv(m,c));
    if (end) {
      const Real hb = fabs(xv(m,c) - xf(m,c + (lo ? 0 : 1)));
      return fmin(eu + (ed - eu)*h/dd, eu*(1.0 + h/hb));
    }
    WbRecon::PLM_nonuniform(e(u - s), eu, ed, fabs(xv(m,c) - xv(m,c-s)), dd,
                            fabs(xv(m,c) - xf(m,c + (lo ? 0 : 1))), h, ef, d);
  } else {
    if (end) return fmin(0.5*(eu + ed), 2.0*eu);
    PLM(e(u - s*f), eu, ed, ef, d);
  }
  return ef;
}

//----------------------------------------------------------------------------------------
//! \fn Real AdvectLight
//! \brief advect_light = gas: a_f CarriedE less the mean (a E)_f that FaceWeights has in
//! the matrix, gl a_L E_L + gr a_R E_R, at E^k, with the velocity (advect_face = hydro:
//! the mass flux's) that carries the gas.  Where a shock is thinner than a cell the
//! light's energy then moves as the gas's does; the mean of the two cells there puts the
//! light of the cell ahead into the flux, and the shock lags.  P v (FaceCross) and the
//! force keep their one face pressure (HrPi)

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real AdvectLight(const SA &x, const int dir, const int m, const int k, const int j,
                 const int i, const FacePre *pp = nullptr) {
  const int dk = (dir == 2), dj = (dir == 1), di = (dir == 0);
  auto e = [&](const int o) {return x.w(m,CLW_EK,k+o*dk,j+o*dj,i+o*di);};
  Real ul, ur, gl;
  if (pp && pp->on) {
    ul = pp->ul;
    ur = pp->ur;
    gl = pp->gl;
  } else {
    FaceAdvect(x, dir, m, k, j, i, ul, ur, gl);
  }
  const Real al = gl*ul, ar = (1.0 - gl)*ur, uf = al + ar;
  const Real el = e(-1), er = e(0);
  return uf*CarriedE(x, dir, m, k, j, i, uf, gl*el + (1.0 - gl)*er, e) - (al*el + ar*er);
}

//----------------------------------------------------------------------------------------
//! \fn Real CrossCorr
//! \brief the lagged rest of an upwind face's FaceCross part,
//! x_o (E_o - E_donor) at E^k, o the other cell (FaceWeights, donor as AdvectCorr).
//! As AdvectCorr's, the rest in the flow's direction is capped at the donor's own
//! FaceCross coefficient (before FaceWeights' phi xo shift) times E_donor: donor L
//! max(xl, 0) E_L, donor R max(-xr, 0) E_R; a rest against the flow and one below the
//! cap are unchanged

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real CrossCorr(const SA &x, const int dir, const int m, const int k, const int j,
               const int i, const FacePre *pp = nullptr) {
  const int kl = k - (dir == 2), jl = j - (dir == 1), il = i - (dir == 0);
  Real ul, ur, gl, xl, xr;
  if (pp && pp->on) {
    ul = pp->ul;
    ur = pp->ur;
    gl = pp->gl;
    xl = pp->xl;
    xr = pp->xr;
  } else {
    FaceAdvect(x, dir, m, k, j, i, ul, ur, gl);
    FaceCross(x, dir, m, k, j, i, xl, xr);
  }
  const Real er = x.w(m,CLW_EK,k,j,i), el = x.w(m,CLW_EK,kl,jl,il);
  const Real d = er - el;
  if (gl*ul + (1.0 - gl)*ur > 0.0) {
    const Real r = xr*d;
    return fmin(r, fmax(xl, 0.0)*fmax(el, 0.0));
  }
  const Real r = -xl*d;
  return fmax(r, -fmax(-xr, 0.0)*fmax(er, 0.0));
}

//----------------------------------------------------------------------------------------
//! \fn Real FaceInSource
//! \brief face_in's part of the streaming share at an inner face where RayFaceIn's light
//! N (slot x J of the thin cell) ADDS to what the thin cell sends: w c (N_L - N_R), N
//! times the thick cell's E/J, so it follows the cells' own light after a dark start (1
//! when steady).  Where N takes light away, FaceBracket lowers the thin cell's half range
//! (to 0 at most: a thin cell beside a cold one sends no less than nothing)

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real FaceInSource(const SA &x, const int dir, const int m, const int k, const int j,
                  const int i) {
  if (!(FvcBelow(x, m, i) ? x.fina : x.fin)) return 0.0;
  const int kl = k - (dir == 2), jl = j - (dir == 1), il = i - (dir == 0);
  int sl = 2*dir + 1, sr = 2*dir;
  if (x.cub) {
    Real sg = 1.0;
    sl = CsSlot(x, dir, m, k, j, i, kl, jl, il, false, sg);
    sr = CsSlot(x, dir, m, k, j, i, k, j, i, false, sg);
  }
  const int f0 = FiSlot(x.cub);
  Real nl = fmax(x.cs(m,f0+sl,kl,jl,il), 0.0)*fmax(x.cs(m,CLN_J,kl,jl,il), 0.0);
  Real nr = fmax(x.cs(m,f0+sr,k,j,i), 0.0)*fmax(x.cs(m,CLN_J,k,j,i), 0.0);
  auto r = [&](const int kk, const int jj, const int ii) {
    const Real jr = x.cs(m,CLN_JR,kk,jj,ii);
    return (jr > 0.0) ? fmin(fmax(x.w(m,CLW_EK,kk,jj,ii), 0.0)/jr, 1.0) : 0.0;
  };
  if (nl > 0.0) nl *= r(k, j, i);
  if (nr > 0.0) nr *= r(kl, jl, il);
  return (nl == nr) ? 0.0 : FaceW(x, dir, m, k, j, i)*x.c*(nl - nr);
}

//----------------------------------------------------------------------------------------
//! \fn Real FaceSource
//! \brief the E-independent face flux: (1-w) theta G (+ lagged terms) inside; the
//! incoming (beam, bath) or imposed flux on physical boundaries

template <typename SA>
CLEAN_HIP_INLINE KOKKOS_INLINE_FUNCTION
Real FaceSource(const SA &x, const int dir, const int m, const int k,
                const int j, const int i, const Real *phw = nullptr,
                FacePre *pp = nullptr) {
  const int pos = (dir == 0) ? i : ((dir == 1) ? j : k);
  const int lo = (dir == 0) ? x.is : ((dir == 1) ? x.js : x.ks);
  const int hi = (dir == 0) ? x.ie + 1 : ((dir == 1) ? x.je + 1 : x.ke + 1);
  if (!SA::inr && pos == lo && FaceBc(x, m, 2*dir) != VET_IBC_PERIODIC) {
    if (FaceBc(x, m, 2*dir) == VET_IBC_REFLECT) return 0.0;
    if (FaceBc(x, m, 2*dir) == VET_IBC_FLUX) return dir ? x.ifx2[0](m,k,i) : x.iflux[0];
    if (x.use_beam && dir == 0 && x.beam(m,k-x.ks,j-x.js) > 0.0) {
      return x.beam(m,k-x.ks,j-x.js) + EndGiven(x, m, k, j, i, 0);
    }
    const bool up = x.feedback && !x.hi;
    const Real ab = up ? fmax(FaceNormalPart(x, CLW_A1, dir, m, k, j, i, k, j, i),
                              0.0) : 0.0;
    const Real f = x.hin(m,k,j,0)*x.c*x.ebath[2*dir] + ab*x.ebath[2*dir];
    return (dir == 0 && x.bsl >= 0) ? f + EndGiven(x, m, k, j, i, 0) : f;
  }
  if (!SA::inr && pos == hi && FaceBc(x, m, 2*dir+1) != VET_IBC_PERIODIC) {
    if (FaceBc(x, m, 2*dir+1) == VET_IBC_REFLECT) return 0.0;
    if (FaceBc(x, m, 2*dir+1) == VET_IBC_FLUX) return dir ? x.ifx2[1](m,k,i) :
        x.iflux[1];
    const int kl = k - (dir == 2), jl = j - (dir == 1), il = i - (dir == 0);
    const bool up = x.feedback && !x.hi;
    const Real ab = up ? fmin(FaceNormalPart(x, CLW_A1, dir, m, k, j, i, kl, jl, il), 0.0)
                       : 0.0;
    const Real f = -x.hin(m,k,j,4)*x.c*x.ebath[2*dir+1] + ab*x.ebath[2*dir+1];
    return (dir == 0 && x.bsl >= 0) ? f + EndGiven(x, m, k, j, i, 1) : f;
  }
  Real up[1], sf = 0.0, sg = 0.0;   // (face_surface: E*'s flux, not split; beta term's)
  if (x.fsf && !x.hi && !x.wz) {
    Real al, ar, u[3] = {0.0, 0.0, 0.0};
    if (!phw) FaceWeights(x, dir, m, k, j, i, al, ar, u, pp);
    const Real *p = phw ? phw : u;
    up[0] = p[0];
    sf = x.fsl ? p[1] : 0.0;
    sg = p[2];
    phw = up;
  }
  // (explicit share of the lagged fluxes, XSplit)
  const Real fin = FaceInSource(x, dir, m, k, j, i);   // (not split either)
  if (x.xq >= 0 && !x.hi) return x.fc[dir](m,x.xq+2,k,j,i) + sf + fin;
  const Real w = FaceW(x, dir, m, k, j, i);
  const int kl = k - (dir == 2), jl = j - (dir == 1), il = i - (dir == 0);
  const Real th = (1.0 - w)*FaceTheta(x, dir, m, k, j, i);
  const Real cs = CarryShare(x, dir, m, k, j, i, w);   // (the gas's)
  Real s = sf + sg + fin;   // (the steady diffusion flux, no memory of F)
  const bool pre = pp && pp->on;
  if (x.feedback && pre) {   // (FacePre's sums: the same expressions as below)
    s += 0.25*th*x.c*pp->bts*pp->sre;
    s -= 0.25*th*x.c*pp->bts*x.h*x.c*pp->srk;
  } else if (x.feedback) {   // (the emission part of the beta term, FaceWeights)
    s += 0.25*th*x.c*(FaceNormalPart(x, CLW_BT, dir, m, k, j, i, kl, jl, il) +
                      FaceNormalPart(x, CLW_BT, dir, m, k, j, i, k, j, i))*
         (x.w(m,CLW_RE,kl,jl,il) + x.w(m,CLW_RE,k,j,i));
    // (less the emission's linear response at E_k, FaceWeights)
    {
      auto rk = [&](const int kk, const int jj, const int ii) {
        return x.w(m,CLW_GX,kk,jj,ii)*x.op(m,VET_OP_E,kk,jj,ii)*x.w(m,CLW_EK,kk,jj,ii);
      };
      s -= 0.25*th*x.c*(FaceNormalPart(x, CLW_BT, dir, m, k, j, i, kl, jl, il) +
                        FaceNormalPart(x, CLW_BT, dir, m, k, j, i, k, j, i))*x.h*x.c*
           (rk(kl, jl, il) + rk(k, j, i));
    }
  }
  // (the advective share 1 - theta_d of an upwind face, FaceWeights)
  if (x.feedback) {
    Real al, ar, u[3] = {0.0, 0.0, 0.0};   // (phw: the caller's of these args, FaceFlux)
    if (!phw) FaceWeights(x, dir, m, k, j, i, al, ar, u, pp);
    const Real phi = phw ? *phw : u[0];
    if (x.alg) {
      if (pre) {
        if (pp->nl) {
          pp->ae = AdvectLight(x, dir, m, k, j, i, pp);
          pp->nl = false;
        }
        s += cs*pp->ae;
      } else {
        s += cs*AdvectLight(x, dir, m, k, j, i);
      }
    }
    if (phi > 0.0) {
      const Real sc = cs;   // (as FaceWeights')
      if (pre) {   // (the rests are w- and variant-free: once per face)
        if (pp->na) {
          pp->ac = AdvectCorr(x, dir, m, k, j, i, pp);
          pp->na = false;
        }
        s += phi*cs*pp->ac;
        if (pp->nc) {
          pp->cc = CrossCorr(x, dir, m, k, j, i, pp);
          pp->nc = false;
        }
        s += phi*sc*pp->cc;
      } else {
        s += phi*cs*AdvectCorr(x, dir, m, k, j, i);
        s += phi*sc*CrossCorr(x, dir, m, k, j, i);
      }
    }
  }
  return s;
}

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real FaceInRest(const SA &x, const int dir, const int m, const int k, const int j,
                const int i) {
  const int kl = k - (dir == 2), jl = j - (dir == 1), il = i - (dir == 0);
  const int f0 = FiSlot(false);
  const Real up = fmax(x.cs(m,f0+2*dir+1,kl,jl,il) - 1.0, 0.0);
  const Real dn = fmin(x.cs(m,f0+2*dir,k,j,i) + 1.0, 0.0);
  if (up == 0.0 && dn == 0.0) {return 0.0;}
  return FaceW(x, dir, m, k, j, i)*x.c*(up*fmax(x.cs(m,CLN_JR,kl,jl,il), 0.0) +
                                        dn*fmax(x.cs(m,CLN_JR,k,j,i), 0.0));
}

//----------------------------------------------------------------------------------------
//! \fn void XSplit
//! \brief split the lagged cross flux C(E_k) (slot CLF_XC) and face
//! source S (from xr) into a donor part q E_donor (q <= c; slots xq, xq + 1) and an
//! explicit part (xq + 2).  The explicit share s keeps the outflow h (A/V) |s L| <=
//! CLN_MEMUP E_old,donor, so the RHS stays >= 0 and the operator an M-matrix.  phw: as
//! FaceSource's

template <typename SA, typename SB>
KOKKOS_INLINE_FUNCTION
void XSplit(const SA &x, const SB &xr, const int dir, const int m,
            const int k, const int j, const int i, const Real *phw,
            FacePre *pp = nullptr) {
  const auto &f = x.fc[dir];
  Real sr = FaceSource(xr, dir, m, k, j, i, phw, pp);
  Real ql = 0.0, qr = 0.0, ex = 0.0;
  if (IsBoundaryFace(x, dir, m, k, j, i)) {
    ex = sr;
  } else {
    sr -= FaceInSource(xr, dir, m, k, j, i);   // (FaceSource adds it, unsplit)
    const int kl = k - (dir == 2), jl = j - (dir == 1), il = i - (dir == 0);
    // (explicit share s of a lagged flux l: outflow at most CLN_MEMUP E_old,donor)
    auto share = [&](const Real l) {
      if (l == 0.0) return 1.0;
      const bool up = (l > 0.0);
      const Real eo = fmax(up ? x.w(m,CLW_EO,kl,jl,il) : x.w(m,CLW_EO,k,j,i), 0.0);
      const Real out = x.h*fabs(l)*(up ? OwnerAV(x, dir, m, k, j, i, kl, jl, il, 1) :
                                         OwnerAV(x, dir, m, k, j, i, k, j, i, 0));
      if (x.fsf) {   // (E* takes up to the share v <= 2/3 of the row's B = E* d, CLW_Y)
        const int ku = up ? kl : k, ju = up ? jl : j, iu = up ? il : i;
        const Real v = x.w(m,CLW_Y,ku,ju,iu);
        const Real bo = x.w(m,CLW_ES,ku,ju,iu)*x.w(m,CLW_ED,ku,ju,iu);
        const Real em = CLN_MEMUP*(1.0 - v)*(eo + 1.5*v*(fmin(eo, bo) - eo));
        return (out > em) ? em/out : 1.0;
      }
      return (out > CLN_MEMUP*eo) ? CLN_MEMUP*eo/out : 1.0;
    };
    // (donor part li: q = |li|/E_donor <= c at E_k, exact at the fixed point.  Not at
    // E_old: where a stage's old vector has E <= 0 a source of any size became c E, its
    // side the source's sign, and the passes flipped between two states (mlt_time))
    auto put = [&](const Real li) {
      if (li == 0.0) return;
      const bool up = (li > 0.0);
      const Real ed = up ? x.w(m,CLW_EK,kl,jl,il) : x.w(m,CLW_EK,k,j,i);
      const Real q = (fabs(li) < x.c*ed) ? fabs(li)/ed : x.c;
      if (up) ql += q;
      if (!up) qr -= q;
    };
    const Real cf = f(m,CLF_XC,k,j,i) +
                    (x.bkr ? FaceInRest(x, dir, m, k, j, i) : 0.0);
    const Real s = share(cf + sr);
    ex += s*(cf + sr);
    put((1.0 - s)*cf);
    put((1.0 - s)*sr);
  }
  f(m,x.xq,k,j,i) = ql;
  f(m,x.xq+1,k,j,i) = qr;
  f(m,x.xq+2,k,j,i) = ex;
}

//----------------------------------------------------------------------------------------
//! \fn void DirCase
//! \brief f(D) with dir as a compile-time constant (fewer index ops, bitwise)

template <typename F>
KOKKOS_FORCEINLINE_FUNCTION
void DirCase(const int dir, const F &f) {
  if (dir == 0) {
    f(std::integral_constant<int, 0>());
  } else if (dir == 1) {
    f(std::integral_constant<int, 1>());
  } else {
    f(std::integral_constant<int, 2>());
  }
}

//----------------------------------------------------------------------------------------
//! \fn Real FaceFluxBody
//! \brief FaceFlux's body, inlined: RhsFaces calls it with its face's FacePre (pp)

template <int D = -1, typename SA>
KOKKOS_FORCEINLINE_FUNCTION
Real FaceFluxBody(const SA &x, const int e, const int dn, const int m,
                  const int k, const int j, const int i, const bool with_source,
                  FacePre *pp = nullptr) {
  const int dir = (D < 0) ? dn : D;
  const int kl = k - (dir == 2), jl = j - (dir == 1), il = i - (dir == 0);
  Real al, ar, phi[3] = {0.0, 0.0, 0.0};   // (the sources of FaceWeights, once)
  FaceWeights(x, dir, m, k, j, i, al, ar, phi, pp);
  Real f = FaceCross(x, e, dir, m, k, j, i);
  const int z = EndFace(x, dir, m, k, j, i);
  if (al != 0.0) f += al*x.w(m,e,kl,jl,(z > 0) ? i + 1 : il);
  if (ar != 0.0) f += ar*x.w(m,e,k,j,(z < 0) ? i - 2 : i);
  if (with_source) f += FaceSource(x, dir, m, k, j, i, phi, pp);
  return f;
}

//----------------------------------------------------------------------------------------
//! \fn Real FaceFlux
//! \brief flux through face (k,j,i) normal to dir for E in work vector e; with_source
//! adds the E-independent part; D >= 0: dir = D at compile time (DirCase)

template <int D = -1, typename SA>
CLEAN_DEVICE_NOINLINE CLEAN_HIP_INLINE KOKKOS_INLINE_FUNCTION
Real FaceFlux(const SA &x, const int e, const int dn, const int m,
              const int k, const int j, const int i, const bool with_source) {
  return FaceFluxBody<D>(x, e, dn, m, k, j, i, with_source);
}

//----------------------------------------------------------------------------------------
//! \fn Real FaceFluxCall, FaceStressCall
//! \brief the face flux and stress as HIP calls, for paths a pass does not take

template <typename SA>
CLEAN_HIP_NOINLINE KOKKOS_INLINE_FUNCTION
Real FaceFluxCall(const SA &x, const int e, const int dir, const int m,
                  const int k, const int j, const int i, const bool with_source) {
  return FaceFlux(x, e, dir, m, k, j, i, with_source);
}

template <typename SA>
CLEAN_HIP_NOINLINE KOKKOS_INLINE_FUNCTION
Real FaceStressCall(const SA &x, const int e, const int dir, const int m,
                    const int k, const int j, const int i, const bool hi) {
  return FaceStress(x, e, dir, m, k, j, i, hi);
}

}  // namespace radvet

#endif  // RAD_VET_SOLVE_RAD_VET_FACES_HPP_
