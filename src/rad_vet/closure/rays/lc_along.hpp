#ifndef RAD_VET_CLOSURE_RAYS_LC_ALONG_HPP_
#define RAD_VET_CLOSURE_RAYS_LC_ALONG_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file lc_along.hpp
//! \brief one crossing of a cell: what a line's light becomes on its way through (device)

#include <cstdlib>

#include "athena.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/closure/rays/ray_segment.hpp"
#include "rad_vet/closure/rays/lc_data.hpp"

namespace radvet {

// 1/x of a number far from the ends of its range: Newton's steps from the hardware's
// first guess, to the last digit or two and without a division's branch
KOKKOS_INLINE_FUNCTION
LcReal LcInv(const LcReal x) {
#if defined(__CUDA_ARCH__) && !defined(VET_LC_FLOAT)
  double r;
  asm("rcp.approx.ftz.f64 %0, %1;" : "=d"(r) : "d"(x));
  const double e = Kokkos::fma(-x, r, 1.0);
  const double y = Kokkos::fma(Kokkos::fma(e, e, e), r, r);
  return Kokkos::fma(Kokkos::fma(-x, y, 1.0), y, y);
#else
  return 1/x;
#endif
}

// the same index, which the compiler cannot know: what is read by it is read there and
// not held in registers since an earlier read of the same place
template <class T>
KOKKOS_INLINE_FUNCTION
T LcAnew(const T i) {
#if defined(__CUDA_ARCH__)
  static_assert(sizeof(T) == 4);
  T r;
  asm volatile("mov.b32 %0, %1;" : "=r"(r) : "r"(i));
  return r;
#else
  return i;
#endif
}

KOKKOS_INLINE_FUNCTION
float LcInv(const float x) {
#if defined(__CUDA_ARCH__)
  float r;
  asm("rcp.approx.ftz.f32 %0, %1;" : "=f"(r) : "f"(x));
  // (Newton: the guess alone errs to one side, and its error adds up over the steps)
  return Kokkos::fma(Kokkos::fma(-x, r, 1.0f), r, r);
#else
  return 1.0f/x;
#endif
}

// (the floats' smallest full number: below it LcInv finds 0, and gives no number)
constexpr float LC_FMIN = 1.17549435e-38f;

KOKKOS_INLINE_FUNCTION
float LcSqrt(const float x) {
#if defined(__CUDA_ARCH__)
  float r;
  asm("sqrt.approx.ftz.f32 %0, %1;" : "=f"(r) : "f"(x));
  return r;
#else
  return Kokkos::sqrt(x);
#endif
}

// Between two cell centres light sees the depth phi (t_a + t_b), phi by
// VetKirch, one number a face (six a cell: r-, r+, theta-, ..; LcNodes).  Half a
// crossing, from S's parts ri at xi to rm at xm (LcNodeBy), runs towards up to three
// faces. Its depth is phi t, t = chi ds, phi by how far it runs towards each face and
// nothing else:
//   phi = sum |u_a|/sum(|u_a|/phi_a),  u_a = xi_a - xm_a in half cells
// (over a middle plane each side's part by its own face), between the smallest and the
// largest phi_a; along one axis phi = phi_a, the depth between the two centres.  No S in
// it. Opaque gas carries the flux -dS_a/(3 phi_a t_a) along every axis a if S changes
// along the way by sum(dS_a/phi_a) a depth t: by d = phi sum(dS_a/phi_a) in the half,
// whatever its phi. (By the axes' shares of S's change, sum|dS_a|/sum|dS_a/phi_a|, phi
// was 0/0 where S is level: there a rounding of S chose the axis and with it the depth.
// By the place in the cell, |xi_a| + |xm_a|, neighbours with other slants got other
// depths: an uneven photosphere's E was rough, its light 11 % more than by the shares)

// how far the way from x to y runs below (h 0) and above (h 1) the middle plane
KOKKOS_INLINE_FUNCTION
float LcSide(const float x, const float y, const int h) {
  return h ? Kokkos::fabs(Kokkos::fmax(x, 0.0f) - Kokkos::fmax(y, 0.0f)) :
             Kokkos::fabs(Kokkos::fmin(x, 0.0f) - Kokkos::fmin(y, 0.0f));
}

// g[a][0]: 1/phi_a, as the table holds them; x0, x1, xm: where the crossing begins, ends,
// its middle; Q0, Q1, Qm: sum r_a/phi_a there (LcNodeBy).  f, D: phi and S's change of
// either half; B: phi's lower sum; NS > 1: E[q] what B is above the past state q's
template <int NS>
KOKKOS_INLINE_FUNCTION
void LcHalves(const float (&g)[6][3], const float (&x0)[3], const float (&x1)[3],
              const float (&xm)[3], const float Q0, const float Q1, const float Qm,
              float (&f)[2], float (&D)[2], float (&B)[2], float (&E)[3][2]) {
  using Kokkos::fma;
  // (phi less 1 by what the lengths' sum is above b: 1 to the bit where every phi_a is)
  // (each axis' part, then the sums, x1's last: x2 and x3 alike to the bit)
  float l0 = 0.0f, l1 = 0.0f, b0 = 0.0f, b1 = 0.0f;
  for (int q = 1; q < NS; ++q) {E[q][0] = E[q][1] = 0.0f;}
  for (int d = 2; d >= 0; --d) {
    const float u = g[2*d][0], v = g[2*d+1][0], p = 1.0f - u, q = 1.0f - v;
    const float a0 = LcSide(x0[d], xm[d], 0), a1 = LcSide(x0[d], xm[d], 1);
    const float c0 = LcSide(x1[d], xm[d], 0), c1 = LcSide(x1[d], xm[d], 1);
    l0 += fma(a0, p, a1*q);
    l1 += fma(c0, p, c1*q);
    b0 += fma(a0, u, a1*v);
    b1 += fma(c0, u, c1*v);
    for (int s = 1; s < NS; ++s) {
      E[s][0] += fma(a0, g[2*d][s], a1*g[2*d+1][s]);
      E[s][1] += fma(c0, g[2*d][s], c1*g[2*d+1][s]);
    }
  }
  f[0] = (b0 > 0.0f) ? 1.0f + l0*LcInv(b0) : 1.0f;
  f[1] = (b1 > 0.0f) ? 1.0f + l1*LcInv(b1) : 1.0f;
  D[0] = f[0]*(Q0 - Qm);
  D[1] = f[1]*(Q1 - Qm);
  B[0] = b0; B[1] = b1;
}

// what max(y, 0) is above max(y - dy, 0): dy itself where both are positive, so that a
// small change keeps its digits
KOKKOS_INLINE_FUNCTION
float LcPosWas(const float y, const float dy) {
  const float v = y - dy;
  return (y >= 0 && v >= 0) ? dy : Kokkos::fmax(y, 0.0f) - Kokkos::fmax(v, 0.0f);
}

// a half of a crossing in the cell as it was at V: what S is above V's where it begins (or
// ends: e) and where it meets the other (m), and 1 - phi_V/phi (t), made of the changes
// alone, in floats (as differences of two such sets in doubles they kept the walk at 2
// warps' registers).  S0, Sm: S at the end and where it leaves the half at the middle (S
// less the half's change D); d0: what S at the end is above V's; s: what sum r_a/phi_a at
// the end less that at the middle is above V's; F, B, b: LcHalves' phi, lower sum and its
// change
KOKKOS_INLINE_FUNCTION
void LcPastHalf(const float S0, const float Sm, const float D, const float F,
                const float B, const float b, const float d0, const float s,
                float &e, float &m, float &t) {
  using Kokkos::fma;
  const float bv = B - b;   // (V's sum)
  t = (bv > 0.0f) ? -b*LcInv(bv) : 0.0f;
  e = LcPosWas(S0, d0);
  // (phi s less phi_V s_V)
  m = LcPosWas(Sm, e - fma(t, fma(-F, s, D), F*s));
}

// of a depth d: t = e^-d, p = (1 - t)/d and h = (1 - p)/d.  d < .1: the series of h alone
// (no exponential, no division), 1 - t = d p
// c: the series' coefficients, captured by the kernel: written into the code, every
// double costs two instructions in every crossing
struct LcSer {
  LcReal c[7] = {1.0/362880, 1.0/40320, 1.0/5040, 1.0/720, 1.0/120, 1.0/24, 1.0/6};
};

KOKKOS_INLINE_FUNCTION
void LcGH(const LcSer &k, const LcReal d, LcReal &t, LcReal &p, LcReal &h) {
  using Kokkos::fma;
  if (d < LcReal(0.1)) {
    h = fma(-d, k.c[0], k.c[1]);
    h = fma(-d, h, k.c[2]);
    h = fma(-d, h, k.c[3]);
    h = fma(-d, h, k.c[4]);
    h = fma(-d, h, k.c[5]);
    h = fma(-d, h, k.c[6]);
    h = fma(-d, h, LcReal(0.5));
    p = fma(-d, h, LcReal(1.0));
    t = fma(-d, p, LcReal(1.0));
  } else {
    const LcReal di = LcInv(d);
    t = Kokkos::exp(-d);
    p = fma(-t, di, di);
    h = fma(-p, di, di);
  }
}

// the share of a direction's light that the gas emits itself within a depth d, the mean
// over it: 1 - (1 - e^-d)/d.  In floats: it weighs what S changes in the cell alone
KOKKOS_INLINE_FUNCTION
float LcLocal(const float d) {
  using Kokkos::fma;
  if (d < 1.0f) {   // (d times the series of h, LcGH)
    float h = 1.0f/3628800;
    h = fma(-d, h, 1.0f/362880);
    h = fma(-d, h, 1.0f/40320);
    h = fma(-d, h, 1.0f/5040);
    h = fma(-d, h, 1.0f/720);
    h = fma(-d, h, 1.0f/120);
    h = fma(-d, h, 1.0f/24);
    h = fma(-d, h, 1.0f/6);
    return d*fma(-d, h, 0.5f);
  }
  const float i = LcInv(d);
  return 1.0f - i*(1.0f - Kokkos::exp(-d));
}

// a crossing of depth d, source y S (S linear, Sa to Sb), entered with I - Sa = D: the
// exit's I - Sb and the mean I - (Sa + Sb)/2
KOKKOS_INLINE_FUNCTION   // (p, h: LcGH's of its depth)
    void
    LcCross(const LcSer &k, const LcReal d, const LcReal y, const LcReal Sa,
            const LcReal Sb, const LcReal D, LcReal &out, LcReal &mean, LcReal &p,
            LcReal &h) {
  LcReal t;
  LcGH(k, d, t, p, h);
  const LcReal za = (y - 1)*Sa, zb = (y - 1)*Sb, dT = y*(Sb - Sa), u = D - za;
  out = Kokkos::fma(u, t, Kokkos::fma(-dT, p, zb));
  mean = Kokkos::fma(u, p, Kokkos::fma(-dT, h, LcReal(0.5)*(za + zb)));
}

// what t, p and h of a depth d are above those of the depth dv = d + e (floats; no two
// nearly equal numbers are subtracted, so that a small change keeps its digits):
//   dt = t (1 - exp(-e)),  dv dp = e p - dt,  dv dh = e h - dp;
// both thin: the series of h and of its change in one pass, dp = e h - dv dh, dt = e p -
// dv dp
KOKKOS_INLINE_FUNCTION
void LcGHWas(const float d, const float e, const float t, const float p, const float h,
             const float dv, float &tv, float &pv, float &hv, float &dt, float &dp,
             float &dh) {
  using Kokkos::fma;
  if (Kokkos::fmax(d, dv) < 1.0f) {
    float a = 1.0f/3628800, b = 0.0f;
    auto up = [&](const float c) {b = fma(e, a, -dv*b); a = fma(-d, a, c);};
    up(1.0f/362880);
    up(1.0f/40320);
    up(1.0f/5040);
    up(1.0f/720);
    up(1.0f/120);
    up(1.0f/24);
    up(1.0f/6);
    up(0.5f);
    dh = b;
    dp = fma(e, h, -dv*dh);
    dt = fma(e, p, -dv*dp);
  } else if (dv < 0.5f) {   // (d >= 1: the three are far apart)
    float a = 1.0f/40320;
    a = fma(-dv, a, 1.0f/5040);
    a = fma(-dv, a, 1.0f/720);
    a = fma(-dv, a, 1.0f/120);
    a = fma(-dv, a, 1.0f/24);
    a = fma(-dv, a, 1.0f/6);
    hv = fma(-dv, a, 0.5f);
    pv = fma(-dv, hv, 1.0f);
    tv = fma(-dv, pv, 1.0f);
    dt = t - tv;
    dp = p - pv;
    dh = h - hv;
    return;
  } else {
    const float i = LcInv(dv);
    if (Kokkos::fabs(e) < 0.5f) {   // (1 - e^-e by its series)
      float a = 1.0f/40320;
      a = fma(-e, a, 1.0f/5040);
      a = fma(-e, a, 1.0f/720);
      a = fma(-e, a, 1.0f/120);
      a = fma(-e, a, 1.0f/24);
      a = fma(-e, a, 1.0f/6);
      a = fma(-e, a, 0.5f);
      dt = t*(e*fma(-e, a, 1.0f));
    } else {
      dt = t - Kokkos::exp(-dv);
    }
    dp = fma(e, p, -dt)*i;
    dh = fma(e, h, -dp)*i;
  }
  tv = t - dt;
  pv = p - dp;
  hv = h - dh;
}

// The same crossing in a cell as it was: depth d (1 - c), source y (1 - x) S_V, S_V at
// its two ends below S by di, dt.  u: what enters now above y Sa, dT = y (Sb - Sa); t, p,
// h of d. W: L - L_V of what enters, on to the exit's; the mean's is returned.  All by
// the changes themselves (A, B: of y S at the ends):
//   W' = B + u dt + (W - A) t_V - dT dp - (B - A) p_V, the mean's (A + B)/2 + u dp + (W -
//   A) p_V
//   - dT dh - (B - A) h_V
//! c, x, di, dt, W and what is returned: of the two past states (TWO; else .b is not to
//! be read)
template <bool TWO>
KOKKOS_INLINE_FUNCTION LcTwo LcCrossWas(const float d, const float t, const float p,
                                        const float h, const float y, const float Sa,
                                        const float Sb, const float u, const float dT,
                                        const LcTwo c, const LcTwo x, const LcTwo di,
                                        const LcTwo dt, LcTwo &W) {
  using Kokkos::fma;
  const LcTwo e = c*(-d), dv = {d*(1.0f - c.a), d*(1.0f - (TWO ? c.b : c.a))};
  LcTwo tv, pv, hv, et, ep, eh;
  const float top = Kokkos::fmax(d, Kokkos::fmax(dv.a, dv.b));
  if (top < 1.0f) {
    // (LcGHWas's series, the part of d alone once for both; all thin, < .1, as most
    // crossings: its first terms are below the floats' digits)
    float a = 1.0f/5040;
    LcTwo b = {0.0f, 0.0f};
    auto up = [&](const float k) {
      b.a = fma(e.a, a, -dv.a*b.a);
      if constexpr (TWO) {b.b = fma(e.b, a, -dv.b*b.b);}
      a = fma(-d, a, k);
    };
    if (top >= 0.1f) {
      a = 1.0f/3628800;
      up(1.0f/362880);
      up(1.0f/40320);
      up(1.0f/5040);
    }
    up(1.0f/720);
    up(1.0f/120);
    up(1.0f/24);
    up(1.0f/6);
    up(0.5f);
    eh = b;
    ep = {fma(e.a, h, -dv.a*eh.a), fma(e.b, h, -dv.b*eh.b)};
    et = {fma(e.a, p, -dv.a*ep.a), fma(e.b, p, -dv.b*ep.b)};
    tv = {t - et.a, t - et.b};
    pv = {p - ep.a, p - ep.b};
    hv = {h - eh.a, h - eh.b};
  } else {
    LcGHWas(d, e.a, t, p, h, dv.a, tv.a, pv.a, hv.a, et.a, ep.a, eh.a);
    LcGHWas(d, e.b, t, p, h, dv.b, tv.b, pv.b, hv.b, et.b, ep.b, eh.b);
  }
  auto one = [&](const float x_, const float di_, const float dt_, const float tv_,
                 const float pv_, const float hv_, const float et_, const float ep_,
                 const float eh_, float &W_) {
    const float A = y*fma(x_, Sa - di_, di_), B = y*fma(x_, Sb - dt_, dt_), w = W_ - A,
                g = B - A;
    W_ = fma(u, et_, fma(w, tv_, B)) - fma(dT, ep_, g*pv_);
    return fma(u, ep_, fma(w, pv_, 0.5f*(A + B))) - fma(dT, eh_, g*hv_);
  };
  return {one(x.a, di.a, dt.a, tv.a, pv.a, hv.a, et.a, ep.a, eh.a, W.a),
          one(x.b, di.b, dt.b, tv.b, pv.b, hv.b, et.b, ep.b, eh.b, W.b)};
}

// The time term q (Io - <I>) of a crossing, ql its depth.  M0, o0: the static mean and
// exit light for what enters now, c0 = ql (M0 - Io); dm, dx: what the term adds to the
// two.  The relation of a crossing's mean and exit must hold no dt (else the cells'
// equations change with the step and the order in time is one, whatever the step's).
// Light that the term adds evenly along the crossing changes the exit P times as much as
// the mean, P = p/h: 2 in a vacuum, 1 where thick,
//   exit = o0 + P (mean - M0):
// so light that is the same everywhere stays so.  Emptying (Io > M0): this line.  (Not by
// the static light's own profile, P o0/M0: old light still leaves where the lines have
// gone dark, and there that is the quotient of two round-off numbers.)  Filling (Io < M0)
// the line can fall below 0; with x = mean/M0
//   exit = o0 ((2 - P) x + (P - 1) x^2), >= 0, 0 in an empty crossing,
// has the line's slope at x = 1 if o0 = M0; the crossing takes the larger exit of the
// two. (The line alone is wrong where c dt is much less than a crossing: 8 x the error
// there.) The crossing's balance, (d + ql) mean + exit = d M0 + o0 + ql Io, gives the
// rest: with a = (d + ql) h the line's dm = h w, dx = p w, w = -c0/(a + p); the other's,
// B = a M0 + p o0, w = c0/B times 2/(1 + sqrt(1 - s)), s = 4 (p - h) o0 h c0/B^2 <= 1, dm
// = -M0 h w and dx = -o0 w (p - (p - h) h w).  Floats: the lag, to which all of it goes,
// is one
KOKKOS_INLINE_FUNCTION
void LcCrossTime(const float d, const float ql, const float p, const float h,
                 const float M0, const float o0, const float c0, float &dm, float &dx) {
  using Kokkos::fma;
  const float a = (d + ql)*h, w = -c0*LcInv(a + p);
  dm = h*w;
  dx = p*w;
  if (!(c0 > 0)) {return;}
  const float o = Kokkos::fmax(o0, 0.0f), B = fma(a, M0, p*o);   // (M0 > Io >= 0)
  if (!(B >= LC_FMIN)) {return;}
  const float b = LcInv(B), q = p - h;
  float v = c0*b;
  const float s = 4*(q*o*b)*(h*v);
  v *= 2*LcInv(1.0f + LcSqrt(Kokkos::fmax(1.0f - s, 0.0f)));
  if (v*h > 1.0f) {v = LcInv(h);}
  if (-M0*(h*v) < dm) {
    dm = -M0*(h*v);
    dx = -o*(v*fma(-q, h*v, p));
  }
}

// the same relation for a crossing's light itself, Io its old light: no two numbers are
// subtracted, so what comes out has the digits of what arrived, and is >= 0 in the dark.
// With x = mean/M0 the balance, (d + ql) mean + exit = R, is for a filling crossing
//   o0 (P - 1) x^2 + ((d + ql) M0 + o0 (2 - P)) x = R
KOKKOS_INLINE_FUNCTION
void LcCrossLight(const LcReal d, const LcReal ql, const LcReal p, const LcReal h,
                  const LcReal M0, const LcReal o0, const LcReal Io, LcReal &mean,
                  LcReal &out) {
  const LcReal P = p/h, dq = d + ql, a = dq*h + p;
  mean = (M0*(d*h + p) + ql*Io*h)/a;   // (the line)
  if (!(M0 > Io)) {
    out = o0 + p*(ql*(Io - M0))/a;
    return;
  }
  const LcReal R = d*M0 + o0 + ql*Io;
  const LcReal b = dq*M0 + o0*(2 - P), y = 2*R/(b + sqrt(b*b + 4*o0*(P - 1)*R));
  if (M0*y < mean) {
    mean = M0*y;
    out = o0*y*((2 - P) + (P - 1)*y);
  } else {
    out = Kokkos::fmax(o0 + P*(mean - M0), LcReal(0.0));
  }
}

// the old light io of a crossing and its rate ql from its light at the two past states,
// in = I^n and old = x, of a formula that extrapolates: V = v0 old + v1 in is below 0
// where the light falls more than about 4 x in a step.  With r = q_be/q_2 and M the
// crossing's steady light, th = min(1, (V + M)/(r in + M)) >= 0: q = q_2 (r + (1 - r)
// th), q io = q_2 ((1 - th) r in + th V), >= 0: th = 1 (second order) while the light
// keeps half of itself, or where M is far above what is held: a crossing that was dark
// takes the light that arrives by the second order rate, not by the ratio of two
// roundings.  Backward Euler's where M = 0 and V <= 0.  True: th < 1
KOKKOS_INLINE_FUNCTION
bool LcOldMix(const float old, const float in, const float v0, const float v1,
              const float rb, const float M, float &io, float &ql) {
  const float i0 = rb*in, V = Kokkos::fma(v0, old, v1*in);
  io = V;
  if (V >= i0) {return false;}
  // (no light at t^n and none now, or less than LcInv can take, the floats' smallest full
  // number: io = 0)
  const float th = (i0 + M >= LC_FMIN) ? Kokkos::fmax(V + M, 0.0f)*LcInv(i0 + M) : 0.0f;
  const float x = rb + (1.0f - rb)*th;
  io = Kokkos::fmax(Kokkos::fma(1.0f - th, i0, th*V), 0.0f)*LcInv(x);
  ql *= x;
  return true;
}

}  // namespace radvet
#endif  // RAD_VET_CLOSURE_RAYS_LC_ALONG_HPP_
