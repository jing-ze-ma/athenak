#ifndef RAD_VET_CLOSURE_RAD_VET_CLOSURE_LOCAL_HPP_
#define RAD_VET_CLOSURE_RAD_VET_CLOSURE_LOCAL_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_closure_local.hpp
//! \brief closures of a cell's own E and F or grad E, without rays (closure = m1 | fld):
//! the flux limiter of Levermore & Pomraning (1981) and the closure of Levermore (1984),
//! as functions of numbers alone, in the frame each is stated in

#include <math.h>

#include "athena.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn Real LimiterL, LimiterH
//! \brief the limiter's light at R = |grad E_0|/(chi E_0) (Levermore & Pomraning 1981):
//! its flux factor |F_0|/(c E_0) = R lambda = L = coth R - 1/R, and the half range
//! H+ = int_0^1 mu I dmu/(2 J) of its intensity I ~ 1/(coth R - mu) along the flux,
//!   H+ = (C ln(C/(C - 1)) - 1)/(2 R),  C = coth R,  H+(-R) = H+(R) - L(R)

KOKKOS_INLINE_FUNCTION
Real LimiterL(const Real r) {
  if (r < 1.0e-2) return r/3.0*(1.0 - r*r/15.0*(1.0 - r*r*2.0/21.0));
  return ((r < 300.0) ? 1.0/tanh(r) : 1.0) - 1.0/r;
}

KOKKOS_INLINE_FUNCTION
Real LimiterH(const Real r) {
  const Real a = fabs(r);
  Real h;
  if (a < 1.0e-3) {
    h = 0.25 + a/6.0 + a*a/24.0 - a*a*a/90.0;
  } else {   // (ln(C/(C - 1)) = R + ln cosh R)
    const Real lc = (a < 1.0) ? log1p(2.0*SQR(sinh(0.5*a))) :
                                a + log1p(exp(-2.0*a)) - log(2.0);
    h = ((a + lc)*((a < 300.0) ? 1.0/tanh(a) : 1.0) - 1.0)/(2.0*a);
  }
  return (r < 0.0) ? h - LimiterL(a) : h;
}

//----------------------------------------------------------------------------------------
//! \fn Real LimiterCarry
//! \brief the same light: J+ + K+ = int_0^1 (1 + mu^2) I dmu/(2 J), what gas at v along +mu
//! adds to that half of the flux, over v E_0 (to first order in v/c; 2/3 at R = 0, 2 of a
//! beam).  J+ = ln(C/(C - 1))/(2 R), K+ = C H+ - 1/(4 R); small R: the series in 1/C

KOKKOS_INLINE_FUNCTION
Real LimiterCarry(const Real r) {
  const Real a = fabs(r);
  Real s = 0.0;
  if (a < 0.1) {
    const Real t = tanh(a);
    Real p = 0.5*((a > 1.0e-12) ? t/a : 1.0);
    for (int n = 0; n < 12; ++n, p *= t) s += p*(1.0/(n + 1.0) + 1.0/(n + 3.0));
  } else {
    const Real lc = (a < 1.0) ? log1p(2.0*SQR(sinh(0.5*a))) :
                                a + log1p(exp(-2.0*a)) - log(2.0);
    s = 0.5*(a + lc)/a + ((a < 300.0) ? 1.0/tanh(a) : 1.0)*LimiterH(a) - 0.25/a;
  }
  if (r >= 0.0) return s;
  return 1.0 + ((a > 1.0e-2) ? LimiterL(a)/tanh(a) : (1.0 + 4.0*a*a/15.0)/3.0) - s;
}

//----------------------------------------------------------------------------------------
//! \fn void PressureTensor
//! \brief D of the pressure chi along the unit vector n, (1 - chi)/2 across it, in the
//! order D11 D22 D33 D12 D13 D23

KOKKOS_INLINE_FUNCTION
void PressureTensor(const Real chi, const Real n[3], Real d[6]) {
  const Real a = 0.5*(1.0 - chi), b = 0.5*(3.0*chi - 1.0);
  for (int c = 0; c < 3; ++c) d[c] = a + b*n[c]*n[c];
  d[3] = b*n[0]*n[1];
  d[4] = b*n[0]*n[2];
  d[5] = b*n[1]*n[2];
}

//----------------------------------------------------------------------------------------
//! \fn Real BoostMoments
//! \brief the moments of light of flux factor f and tensor d (per E, F/c) seen from a
//! frame in which its own moves at v/c = b: T = L T_0 L^T with the boost L.  fo, dt:
//! F/(c E) and P/E there; returns E there over E

KOKKOS_INLINE_FUNCTION
Real BoostMoments(const Real b[3], const Real f[3], const Real d[6], Real fo[3],
                  Real dt[6]) {
  const Real b2 = fmin(b[0]*b[0] + b[1]*b[1] + b[2]*b[2], 0.99);
  const Real g2 = 1.0/(1.0 - b2), g = sqrt(g2), a = g2/(g + 1.0);
  auto at = [](const int i, const int j) {return (i == j) ? i : 2 + i + j;};
  Real l[3][3], u[3], w[3][3];
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) l[i][j] = ((i == j) ? 1.0 : 0.0) + a*b[i]*b[j];
  }
  Real bf = 0.0, bdb = 0.0, db[3];
  for (int i = 0; i < 3; ++i) {
    u[i] = l[i][0]*f[0] + l[i][1]*f[1] + l[i][2]*f[2];
    db[i] = d[at(i,0)]*b[0] + d[at(i,1)]*b[1] + d[at(i,2)]*b[2];
    for (int j = 0; j < 3; ++j) {   // (w = L D)
      w[i][j] = l[i][0]*d[at(0,j)] + l[i][1]*d[at(1,j)] + l[i][2]*d[at(2,j)];
    }
    bf += b[i]*f[i];
  }
  for (int i = 0; i < 3; ++i) bdb += b[i]*db[i];
  const Real e = g2*(1.0 + 2.0*bf + bdb);
  for (int i = 0; i < 3; ++i) {
    const Real ld = l[i][0]*db[0] + l[i][1]*db[1] + l[i][2]*db[2];
    fo[i] = (g2*b[i]*(1.0 + bf) + g*(u[i] + ld))/e;
    for (int j = i; j < 3; ++j) {
      dt[at(i,j)] = (g2*b[i]*b[j] + g*(b[i]*u[j] + b[j]*u[i]) + w[i][0]*l[j][0] +
                     w[i][1]*l[j][1] + w[i][2]*l[j][2])/e;
    }
  }
  return e;
}

//----------------------------------------------------------------------------------------
//! \fn void M1Frame
//! \brief the frame in which light of flux factor f is isotropic (Levermore 1984): its
//! v/c = u along f, of size b = 3 f/(2 + sqrt(4 - 3 f^2)); f at most 1 - 1e-12

KOKKOS_INLINE_FUNCTION
void M1Frame(const Real f[3], Real u[3], Real &b) {
  const Real fn = sqrt(f[0]*f[0] + f[1]*f[1] + f[2]*f[2]);
  const Real fc = fmin(fn, 1.0 - 1.0e-12);
  const Real q = 3.0/(2.0 + sqrt(4.0 - 3.0*fc*fc));
  b = q*fc;
  for (int c = 0; c < 3; ++c) u[c] = (fn > fc) ? f[c]*(b/fn) : q*f[c];
}

//----------------------------------------------------------------------------------------
//! \fn void M1Half
//! \brief the half range about the unit vector n of light that is isotropic in the frame
//! moving at u (M1Frame): h+ = int_{n.k > 0} n.k I dk/(c E), kp = int n.k k I dk/(c E).
//! The half space is a cap about m in that frame, whose moments are polynomials of its
//! edge.  About -n the same function gives -h-, and k- (its sign turned)

KOKKOS_INLINE_FUNCTION
void M1Half(const Real u[3], const Real n[3], Real &h, Real kp[3]) {
  const Real b2 = u[0]*u[0] + u[1]*u[1] + u[2]*u[2], bn = u[0]*n[0] + u[1]*n[1] +
                  u[2]*n[2];
  const Real g2 = 1.0/(1.0 - b2), g = sqrt(g2), a = g2/(g + 1.0);
  // n.k of the outer frame over the energy ratio, linear in the inner direction:
  // g u.n + n'.k', |n'| = s
  Real m[3];
  const Real n0 = -g*bn, s = sqrt(1.0 + g2*bn*bn);
  for (int c = 0; c < 3; ++c) m[c] = (n[c] + a*bn*u[c])/s;
  const Real c0 = n0/s, z = 1.0 - c0;   // (the cap: m.k' > c0)
  const Real e = 0.5*z, q = 0.25*z*(1.0 + c0), p = z*(1.0 + c0 + c0*c0)/6.0;
  // energy and momentum through the surface, seen from the inner frame, per E_0
  const Real w0 = -n0*e + s*q;
  Real w[3], bw = 0.0;
  for (int c = 0; c < 3; ++c) {   // (w' = int over the cap (g u.n + n'.k') k')
    w[c] = m[c]*(s*p - n0*q);
    bw += u[c]*w[c];
  }
  const Real eo = g2*(1.0 + b2/3.0);
  h = g*(w0 + bw)/eo;
  for (int c = 0; c < 3; ++c) kp[c] = (w[c] + u[c]*(a*bw + g*w0))/eo;
}

}  // namespace radvet
#endif  // RAD_VET_CLOSURE_RAD_VET_CLOSURE_LOCAL_HPP_
