#ifndef RAD_VET_CLOSURE_RAYS_SC_FVC_PIECE_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_FVC_PIECE_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_fvc_piece.hpp
//! \brief the one exact-crossing walk (ray_fvc, l3_1220/o2/DESIGN_walk.md): a ray's
//! update over its piece of one cell and the boundary faces' inflow values.
//!
//! A piece: direction d through cell c, tube area A (the cell's projected inflow area
//! for d), length L = V/A, the cell's lab chi and S constant over it (each cell its own
//! Gamma: chi Gamma, S Gamma^-4, as ScLab / ScGam; scattering in S from the old E, as
//! ScSource), and the time-dependent memory: implicit in time with q = 1/(c dt) and
//! the stored X^n of the piece,
//!   dI/ds = chi (S - I) - q (I - X^n)  =  k (S* - I),
//!   k = chi + q,  S* = (chi S + q X^n)/k,  T = k L,
//!   I_out = I_in + (S* - I_in)(1 - e^-T),
//!   Ibar  = S* + (I_in - S*)(1 - e^-T)/T        (the piece's mean, the cell's J share).
//! Both from one om = 1 - e^-T = -expm1(-T) (no cancellation at small T; om/T -> 1 as
//! T -> 0, -> 1/T as T -> oo), so the piece's balance
//!   A (I_out - I_in) = chi V (S - Ibar) + q V (X^n - Ibar)          (V = A L)
//! holds to round-off for every T (relative to its gross terms chi V S, chi V Ibar,
//! q V X^n: a stored Ibar holds them to its own last bit): both sides are
//! A L k (S* - I_in) om/T.  Summed over
//! the directions with their weights, the faces' booked energy (A I_out of the upwind
//! cell, I_in its sum over the inflow faces) equals the cell's source with J = sum w Ibar.
//! T = 0 (chi = q = 0, or L = 0): I_out = Ibar = I_in.

#include <cmath>

#ifndef FVC_PIECE_STANDALONE
#include "athena.hpp"
#else
#ifndef KOKKOS_INLINE_FUNCTION
#define KOKKOS_INLINE_FUNCTION inline
#endif
#endif

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn FvcPiece
//! \brief one piece: from the entry light i_in, the cell's lab chi, S, the memory rate q
//! (0: steady) and memory xn, the length l; out: the exit light iout and the piece's
//! mean ibar.  Returns T = (chi + q) l
template <typename R>
KOKKOS_INLINE_FUNCTION
R FvcPiece(const R i_in, const R chi, const R s, const R q, const R xn, const R l,
           R &iout, R &ibar) {
  const R k = chi + q;
  const R t = k*l;
  if (!(t > 0.0)) {   // (no extinction, no memory, or no length: the light passes)
    iout = i_in;
    ibar = i_in;
    return t;
  }
  const R ss = (chi*s + q*xn)/k;
  const R om = -expm1(-t);
  const R d = ss - i_in;
  // (I_out from the nearer end: I_in + d om below T = 1, S* - d e^-T above, the same
  // number to round-off; each keeps I_out >= 0 and between I_in and S* to its last bit)
  iout = (t < 1.0) ? i_in + d*om : ss - d*exp(-t);
  // (Ibar likewise: from I_in below T = 1, I_in + d (1 - om/T), 1 - om/T = T/2 - T^2/6
  // + T^3/24 - T^4/120 below 1e-3 (no cancellation of the small share); from S* above)
  if (t < 1.0) {
    const R w = (t < 1.0e-3) ? t*(0.5 - t*(1.0/6.0 - t*(1.0/24.0 - t/120.0)))
                             : 1.0 - om/t;
    ibar = i_in + d*w;
  } else {
    ibar = ss - d*(om/t);
  }
  return t;
}

//----------------------------------------------------------------------------------------
//! \fn FvcPieceLin
//! \brief one piece with S linear in optical depth along the ray, anchored at the exit:
//! S(exit) = s_out, dS/dtau_chi = sl, so S(entry) = s_out - sl chi l and the piece's mean
//! sbar = s_out - sl chi l/2 (the E rows' emission of this piece).  With the memory,
//! Sigma(t) = (chi S + q X^n)/k is linear in t = k s, slope beta = sl chi^2/k^2,
//! Sigma_out = (chi s_out + q xn)/k, Sigma_0 = Sigma_out - beta T; dI/dt = Sigma - I gives
//!   I = Sigma(t) - beta + u e^-t,   u = I_in - Sigma_0 + beta,
//!   I_out = Sigma_out - beta + u e^-T  =  I_in + beta T - u om,
//!   Ibar  = Sigma_bar - beta + u om/T  =  I_in + beta T/2 - u (1 - om/T),
//! each from its nearer end as FvcPiece (T < 1: from I_in).  Balance, to round-off of the
//! gross terms: I_out - I_in = l (chi (sbar - Ibar) + q (X^n - Ibar)).  sl = 0: FvcPiece's
//! numbers.  Returns T; sbar always (T = 0: I_out = Ibar = I_in)
template <typename R>
KOKKOS_INLINE_FUNCTION
R FvcPieceLin(const R i_in, const R chi, const R s_out, const R sl, const R q,
              const R xn, const R l, R &iout, R &ibar, R &sbar, const R xsl = 0.0) {
  const R k = chi + q;
  const R t = k*l;
  sbar = s_out - 0.5*sl*chi*l;
  if (!(t > 0.0)) {
    iout = i_in;
    ibar = i_in;
    return t;
  }
  // (xsl: the memory linear along the piece too, dX^n/dtau_chi = xsl about its mean xn:
  // X^n(exit) = xn + xsl chi l/2; Sigma's slope in t then (chi^2 sl + q chi xsl)/k^2)
  // (one division and one exponential per piece: 1/k = l/T from 1/T, below T = 1e-3
  // 1/k itself (T -> 0: l/T and (1/k)^2 overflow, 1e-300 x inf = NaN; 1/T is not
  // needed there, the series takes 1 - om/T); below T = 1 om = -expm1(-T), above e^-T
  // and om = 1 - e^-T, whose rounding is 1e-16 of om >= 0.63.  chi/k <= 1 first)
  const bool tsm = t < 1.0e-3;
  const R rd = 1.0/(tsm ? k : t);
  const R it = rd, ik = tsm ? rd : l*rd;
  const R ck = chi*ik;
  const R beta = (chi*sl + q*xsl)*ck*ik;
  const R so = (chi*s_out + q*(xn + 0.5*xsl*chi*l))*ik;
  const R u = i_in - (so - beta*t) + beta;
  if (t < 1.0) {
    const R om = -expm1(-t);
    const R w = tsm ? t*(0.5 - t*(1.0/6.0 - t*(1.0/24.0 - t/120.0)))
                    : 1.0 - om*it;
    iout = i_in + beta*t - u*om;
    ibar = i_in + 0.5*beta*t - u*w;
  } else {
    const R e = exp(-t);
    iout = so - beta + u*e;
    ibar = (so - 0.5*beta*t) - beta + u*((1.0 - e)*it);
  }
  return t;
}

//----------------------------------------------------------------------------------------
//! \fn FvcPieceLinMem
//! \brief FvcPieceLin split by the memory, which enters linearly: (ioa, iba) the piece
//! with no memory (xn = xsl = 0); (ioc, ibc) the part per unit constant memory (i_in =
//! s_out = sl = 0, xn = 1); (ios, ibs) the part per unit memory slope (xsl = 1, about its
//! mean). One exponential: iout = ioa + xn ioc + xsl ios, ibar likewise, = FvcPieceLin's
//! numbers to round-off. sbar as FvcPieceLin's. Returns T
template <typename R>
KOKKOS_INLINE_FUNCTION
R FvcPieceLinMem(const R i_in, const R chi, const R s_out, const R sl, const R q,
                 const R l, R &ioa, R &iba, R &ioc, R &ibc, R &ios, R &ibs, R &sbar) {
  const R k = chi + q;
  const R t = k*l;
  sbar = s_out - 0.5*sl*chi*l;
  ioc = 0.0; ibc = 0.0; ios = 0.0; ibs = 0.0;
  if (!(t > 0.0)) {
    ioa = i_in;
    iba = i_in;
    return t;
  }
  // (one division: 1/k below T = 1e-3, where 1/T is not used (the series), else 1/T;
  // chi/k <= 1 formed first: no l^2/T^2 overflow at T -> 0)
  const bool tsm = t < 1.0e-3;
  const R rd = 1.0/(tsm ? k : t);
  const R it = rd, ik = tsm ? rd : l*rd, ck = chi*ik;
  // (I_in, Sigma_out, beta) of the three parts; each from its nearer end as FvcPieceLin
  const R ba = chi*sl*ck*ik, sa = s_out*ck;
  const R bs = q*ck*ik, ss = 0.5*q*l*ck, sc = q*ik;
  if (t < 1.0) {
    const R om = -expm1(-t);
    const R w = tsm ? t*(0.5 - t*(1.0/6.0 - t*(1.0/24.0 - t/120.0)))
                    : 1.0 - om*it;
    const R ua = i_in - (sa - ba*t) + ba, us = -(ss - bs*t) + bs;
    ioa = i_in + ba*t - ua*om;
    iba = i_in + 0.5*ba*t - ua*w;
    ioc = sc*om;
    ibc = sc*w;
    ios = bs*t - us*om;
    ibs = 0.5*bs*t - us*w;
  } else {
    const R e = exp(-t), oe = (1.0 - e)*it;
    const R ua = i_in - (sa - ba*t) + ba, us = -(ss - bs*t) + bs;
    ioa = sa - ba + ua*e;
    iba = (sa - 0.5*ba*t) - ba + ua*oe;
    ioc = sc*(1.0 - e);
    ibc = sc*(1.0 - oe);
    ios = ss - bs + us*e;
    ibs = (ss - 0.5*bs*t) - bs + us*oe;
  }
  return t;
}

//----------------------------------------------------------------------------------------
//! \fn FvcPieceResidual
//! \brief the piece's balance A (I_out - I_in) - [chi V (S - Ibar) + q V (X^n - Ibar)]
//! per unit tube area (V/A = l), for checks and the ray_fvc diagnostics (linear S: s the
//! piece's mean sbar)
template <typename R>
KOKKOS_INLINE_FUNCTION
R FvcPieceResidual(const R i_in, const R iout, const R ibar, const R chi, const R s,
                   const R q, const R xn, const R l) {
  return (iout - i_in) - l*(chi*(s - ibar) + q*(xn - ibar));
}

//----------------------------------------------------------------------------------------
// boundary faces: the intensity ON the face for direction d entering the mesh (the face's
// booked value Phi = |n.A| I_face), from the data today's sweep uses there

//! \brief inner x1 face, emit (VetBcEmit: Marshak / outflow / flux face): the face's
//! isotropic intensity VetBathLo() (outflow 0, flux 4 F/c, Marshak the bath
//! implicit_ebath_x1min), plus a boundary beam entering in d (rad_vet_beam's bmv)
template <typename R>
KOKKOS_INLINE_FUNCTION
R FvcInnerEmit(const R ibath, const R beam = 0.0) {
  return ibath + beam;
}

//! \brief inner x1 face, diffusion (no emit rule): the diffusion intensity of the first
//! cell's column at the face, S_f + mu (-dS/dtau_r), with the first cell's S as the pass
//! takes it (sc_fvc_pass.inc, line-3u): linear in optical depth from its outer face's S
//! (one S per face, (tb sa + ta sb)/(ta + tb)) through its centre's sa, so S_f = 2 sa -
//! S_out and dS/dtau = (S_out - S_f)/ta.  sa, sb: the first two shells' comoving S;
//! ta, tb: their comoving x1 optical depths chi dr; gs, ig: the first cell's Gamma^-4
//! and 1/Gamma for d (the lab S = S gs, lab dtau = dtau_com Gamma: the lane's own); |mu
//! dS/dtau| capped at S_f (a thin inner gas at the void floor), >= 0.  mu: the face
//! cosine of d (> 0, outward)
template <typename R>
KOKKOS_INLINE_FUNCTION
R FvcInnerDiffusion(const R sa, const R sb, const R ta, const R tb, const R gs,
                    const R ig, const R mu) {
  const R dn = ta + tb;
  const R so = (dn > 0.0) ? (tb*sa + ta*sb)/dn : 0.5*(sa + sb);
  const R sf = (2.0*sa - so)*gs;
  const R g0 = (ta > 0.0) ? -2.0*(so - sa)/ta*gs*ig : 0.0;
  const R cap = fabs(sf);
  const R v = sf + fmin(fmax(g0*mu, -cap), cap);
  return (v > 0.0) ? v : 0.0;
}

//! \brief top x1 face: the bath (Marshak top with implicit_ebath_x1max, tbh) or nothing
//! (vacuum).  (ScTopInflow's extrapolated S 1.5 S_0 - 0.5 S_below was the top cell's
//! sub-cell S; a piece holds the cell's own S, so the face carries the inflow alone)
template <typename R>
KOKKOS_INLINE_FUNCTION
R FvcTopInflow(const bool tbh, const R itop) {
  return tbh ? itop : R(0.0);
}

//! \brief a mirror face (reflecting x1 top or inner face, theta mirror wall): the wall
//! cell's exit light in the specular image direction dm of d (the set's nearest image,
//! today's vgd_rmap / ScInnerMirror / the wall map), times the face's flux ratio sc
//! (ScTopMirror's isc: the inflow returns the outflow's normal flux; 1 for an exact
//! image direction)
template <typename R>
KOKKOS_INLINE_FUNCTION
R FvcMirror(const R iout_image, const R sc = 1.0) {
  return sc*iout_image;
}

//! \brief a vacuum face (theta wall = vacuum, the slab's open x2 / x3 faces): nothing
//! enters
template <typename R>
KOKKOS_INLINE_FUNCTION
R FvcVacuum() {
  return R(0.0);
}

}  // namespace radvet

#endif  // RAD_VET_CLOSURE_RAYS_SC_FVC_PIECE_HPP_
