#ifndef RAD_VET_CLOSURE_RAYS_SC_TRK_WALK_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_TRK_WALK_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_trk_walk.hpp
//! \brief rad_vet/ray_trk: the walk along the lines and the cells' and faces' tallies, one
//! code for every mesh (G: TrkKind, how a line's lanes step; compiled in sc_trk_sp.cpp, ..)

#include <cstdlib>
#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_trk.hpp"

namespace radvet {

// 1/x of a number far from the ends of its range: Newton's steps from the hardware's first
// guess, to the last digit or two and without a division's branch
KOKKOS_INLINE_FUNCTION
TrkReal TrkInv(const TrkReal x) {
#if defined(__CUDA_ARCH__) && !defined(VET_TRK_FLOAT)
  double r;
  asm("rcp.approx.ftz.f64 %0, %1;" : "=d"(r) : "d"(x));
  const double e = Kokkos::fma(-x, r, 1.0);
  const double y = Kokkos::fma(Kokkos::fma(e, e, e), r, r);
  return Kokkos::fma(Kokkos::fma(-x, y, 1.0), y, y);
#else
  return 1/x;
#endif
}

// the same index, which the compiler cannot know: what is read by it is read there and not held
// in registers since an earlier read of the same place
template <class T>
KOKKOS_INLINE_FUNCTION
T TrkAnew(const T i) {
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
float TrkInv(const float x) {
#if defined(__CUDA_ARCH__)
  float r;
  asm("rcp.approx.ftz.f32 %0, %1;" : "=f"(r) : "f"(x));
  // (Newton: the guess alone errs to one side, and its error adds up over the steps)
  return Kokkos::fma(Kokkos::fma(-x, r, 1.0f), r, r);
#else
  return 1.0f/x;
#endif
}

// (the floats' smallest full number: below it TrkInv finds 0, and gives no number)
constexpr float TRK_FMIN = 1.17549435e-38f;

KOKKOS_INLINE_FUNCTION
float TrkSqrt(const float x) {
#if defined(__CUDA_ARCH__)
  float r;
  asm("sqrt.approx.ftz.f32 %0, %1;" : "=f"(r) : "f"(x));
  return r;
#else
  return Kokkos::sqrt(x);
#endif
}

// Between two cell centres light sees the depth phi (t_a + t_b), phi by
// VetKirch, one number a face (six a cell: r-, r+, theta-, ..; TrkNodes).  Half a crossing,
// from S's parts ri at xi to rm at xm (TrkNodeBy), runs towards up to three faces.
// Its depth is phi t, t = chi ds, phi by how far it runs towards each face and nothing else:
//   phi = sum |u_a|/sum(|u_a|/phi_a),  u_a = xi_a - xm_a in half cells
// (over a middle plane each side's part by its own face), between the smallest and the largest
// phi_a; along one axis phi = phi_a, the depth between the two centres.  No S in it.
// Opaque gas carries the flux -dS_a/(3 phi_a t_a) along every axis a if S changes along the
// way by sum(dS_a/phi_a) a depth t: by d = phi sum(dS_a/phi_a) in the half, whatever its phi.
// (By the axes' shares of S's change, sum|dS_a|/sum|dS_a/phi_a|, phi was 0/0 where S is level:
// there a rounding of S chose the axis and with it the depth.  By the place in the cell,
// |xi_a| + |xm_a|, neighbours with other slants got other depths: an uneven photosphere's E was
// rough, its light 11 % more than by the shares)  g: 1/phi_a, as the table holds them; B: the
// lower sum of either half, for TrkPastHalves

// how far the way from x to y runs below (h 0) and above (h 1) the middle plane
KOKKOS_INLINE_FUNCTION
float TrkSide(const float x, const float y, const int h) {
  return h ? Kokkos::fabs(Kokkos::fmax(x, 0.0f) - Kokkos::fmax(y, 0.0f)) :
             Kokkos::fabs(Kokkos::fmin(x, 0.0f) - Kokkos::fmin(y, 0.0f));
}

KOKKOS_INLINE_FUNCTION
void TrkHalves(const float *g, const float *r0, const float *r1, const float *rm,
               const float *x0, const float *x1, const float *xm,
               float *f, float *D, float *B) {
  // (phi less 1 by what the lengths' sum is above b: 1 to the bit where every phi_a is)
  float l0 = 0.0f, l1 = 0.0f, b0 = 0.0f, b1 = 0.0f, s0 = 0.0f, s1 = 0.0f;
  for (int d = 0; d < 3; ++d) {
    const float u = g[2*d], v = g[2*d+1], qm = (xm[d] >= 0) ? v : u;
    s0 += r0[d]*((x0[d] >= 0) ? v : u) - rm[d]*qm;   // (0 where S is level)
    s1 += r1[d]*((x1[d] >= 0) ? v : u) - rm[d]*qm;
    const float p = 1.0f - u, q = 1.0f - v;
    const float a0 = TrkSide(x0[d], xm[d], 0), a1 = TrkSide(x0[d], xm[d], 1);
    const float c0 = TrkSide(x1[d], xm[d], 0), c1 = TrkSide(x1[d], xm[d], 1);
    l0 += Kokkos::fma(a0, p, a1*q);
    l1 += Kokkos::fma(c0, p, c1*q);
    b0 += Kokkos::fma(a0, u, a1*v);
    b1 += Kokkos::fma(c0, u, c1*v);
  }
  f[0] = (b0 > 0.0f) ? 1.0f + l0*TrkInv(b0) : 1.0f;
  f[1] = (b1 > 0.0f) ? 1.0f + l1*TrkInv(b1) : 1.0f;
  D[0] = f[0]*s0;
  D[1] = f[1]*s1;
  B[0] = b0; B[1] = b1;
}

// what max(y, 0) is above max(y - dy, 0): dy itself where both are positive, so that a small
// change keeps its digits
KOKKOS_INLINE_FUNCTION
float TrkPosWas(const float y, const float dy) {
  const float v = y - dy;
  return (y >= 0 && v >= 0) ? dy : Kokkos::fmax(y, 0.0f) - Kokkos::fmax(v, 0.0f);
}

// a crossing's two halves in the cell as it was at V: what S is above V's where they begin, meet
// and end, and 1 - phi_V/phi, made of the changes alone, in floats (as differences of two such
// sets in doubles they kept the walk at 2 warps' registers).  g, gv: 1/phi now and at V (n
// apart); w: the shared values' changes since V (n apart); xs: S's own; x, a: the two ends and
// S's parts there; xm, am: the middle's; S[0..3]: S at the ends and where it leaves the halves
// at the middle (S less the half's change D); f, B: TrkHalves'
KOKKOS_INLINE_FUNCTION
void TrkPastHalves(const float *g, const float *gv, const float *w, const int n, const float xs,
                   const float x[2][3], const float *xm, const float a[2][3], const float *am,
                   const float *S, const float *D, const float *f, const float *B,
                   float *dS, float *dM, float *c) {
  using Kokkos::fma;
  float dm[3], de[6], sm = 0.0f;
  TrkNodeBy(w, n, xm[0], xm[1], xm[2], dm);
  for (int d = 0; d < 3; ++d) {
    de[2*d] = g[2*d] - gv[2*d*n];
    de[2*d+1] = g[2*d+1] - gv[(2*d+1)*n];
    const bool q = (xm[d] >= 0);   // (no index found at run time: it would need the stack)
    sm += fma(dm[d], q ? g[2*d+1] : g[2*d], (am[d] - dm[d])*(q ? de[2*d+1] : de[2*d]));
  }
#if defined(__CUDA_ARCH__)
#pragma unroll 1
#endif
  for (int h = 0; h < 2; ++h) {
    const float z[3] = {h ? x[1][0] : x[0][0], h ? x[1][1] : x[0][1], h ? x[1][2] : x[0][2]};
    const float r[3] = {h ? a[1][0] : a[0][0], h ? a[1][1] : a[0][1], h ? a[1][2] : a[0][2]};
    float dr[3], s = -sm, b = 0.0f;   // (the sums' changes since V)
    TrkNodeBy(w, n, z[0], z[1], z[2], dr);
    for (int d = 0; d < 3; ++d) {
      const bool q = (z[d] >= 0);
      s += fma(dr[d], q ? g[2*d+1] : g[2*d], (r[d] - dr[d])*(q ? de[2*d+1] : de[2*d]));
      b += fma(TrkSide(z[d], xm[d], 0), de[2*d], TrkSide(z[d], xm[d], 1)*de[2*d+1]);
    }
    const float F = h ? f[1] : f[0], bv = (h ? B[1] : B[0]) - b;   // (V's sum)
    const float t = (bv > 0.0f) ? -b*TrkInv(bv) : 0.0f;
    const float e = TrkPosWas(h ? S[1] : S[0], xs + dr[0] + dr[1] + dr[2]);
    // (phi s less phi_V s_V)
    const float y = fma(t, fma(-F, s, h ? D[1] : D[0]), F*s);
    const float m = TrkPosWas(h ? S[3] : S[2], e - y);
    if (h) {dS[1] = e; dM[1] = m; c[1] = t;} else {dS[0] = e; dM[0] = m; c[0] = t;}
  }
}

// of a depth d: t = e^-d, p = (1 - t)/d and h = (1 - p)/d.  d < .1: the series of h alone
// (no exponential, no division), 1 - t = d p
// c: the series' coefficients, captured by the kernel: written into the code, every double
// costs two instructions in every crossing
struct TrkSer {
  TrkReal c[7] = {1.0/362880, 1.0/40320, 1.0/5040, 1.0/720, 1.0/120, 1.0/24, 1.0/6};
};
KOKKOS_INLINE_FUNCTION
void TrkGH(const TrkSer &k, const TrkReal d, TrkReal &t, TrkReal &p, TrkReal &h) {
  using Kokkos::fma;
  if (d < TrkReal(0.1)) {
    h = fma(-d, k.c[0], k.c[1]);
    h = fma(-d, h, k.c[2]);
    h = fma(-d, h, k.c[3]);
    h = fma(-d, h, k.c[4]);
    h = fma(-d, h, k.c[5]);
    h = fma(-d, h, k.c[6]);
    h = fma(-d, h, TrkReal(0.5));
    p = fma(-d, h, TrkReal(1.0));
    t = fma(-d, p, TrkReal(1.0));
  } else {
    const TrkReal di = TrkInv(d);
    t = Kokkos::exp(-d);
    p = fma(-t, di, di);
    h = fma(-p, di, di);
  }
}

// the share of a direction's light that the gas emits itself within a depth d, the mean over it
KOKKOS_INLINE_FUNCTION
TrkReal TrkLocal(const TrkSer &k, const TrkReal d) {   // 1 - (1 - e^-d)/d
  TrkReal t, p, h;   // (by the half's numbers: no two nearly equal ones subtracted)
  TrkGH(k, TrkReal(0.5)*d, t, p, h);
  return TrkReal(0.5)*d*(h + TrkReal(0.5)*p*p);
}

// a crossing of depth d, source y S (S linear, Sa to Sb), entered with I - Sa = D: the
// exit's I - Sb and the mean I - (Sa + Sb)/2
KOKKOS_INLINE_FUNCTION   // (p, h: TrkGH's of its depth)
void TrkCross(const TrkSer &k, const TrkReal d, const TrkReal y, const TrkReal Sa, const TrkReal Sb,
              const TrkReal D, TrkReal &out, TrkReal &mean, TrkReal &p, TrkReal &h) {
  TrkReal t;
  TrkGH(k, d, t, p, h);
  const TrkReal za = (y - 1)*Sa, zb = (y - 1)*Sb, dT = y*(Sb - Sa), u = D - za;
  out = Kokkos::fma(u, t, Kokkos::fma(-dT, p, zb));
  mean = Kokkos::fma(u, p, Kokkos::fma(-dT, h, TrkReal(0.5)*(za + zb)));
}

// what t, p and h of a depth d are above those of the depth dv = d + e (floats; no two nearly
// equal numbers are subtracted, so that a small change keeps its digits):
//   dt = t (1 - exp(-e)),  dv dp = e p - dt,  dv dh = e h - dp;
// both thin: the series of h and of its change in one pass, dp = e h - dv dh, dt = e p - dv dp
KOKKOS_INLINE_FUNCTION
void TrkGHWas(const float d, const float e, const float t, const float p, const float h,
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
    const float i = TrkInv(dv);
    dt = (Kokkos::fabs(e) < 0.5f) ? -t*Kokkos::expm1(-e) : t - Kokkos::exp(-dv);
    dp = fma(e, p, -dt)*i;
    dh = fma(e, h, -dp)*i;
  }
  tv = t - dt;
  pv = p - dp;
  hv = h - dh;
}

// The same crossing in a cell as it was: depth d (1 - c), source y (1 - x) S_V, S_V at its two
// ends below S by di, dt.  u: what enters now above y Sa, dT = y (Sb - Sa); t, p, h of d.
// W: L - L_V of what enters, on to the exit's; the mean's is returned.  All by the changes
// themselves (A, B: of y S at the ends):
//   W' = B + u dt + (W - A) t_V - dT dp - (B - A) p_V, the mean's (A + B)/2 + u dp + (W - A) p_V
//   - dT dh - (B - A) h_V
//! c, x, di, dt, W and what is returned: of the two past states (TWO; else .b is not to be read)
template <bool TWO>
KOKKOS_INLINE_FUNCTION
TrkTwo TrkCrossWas(const float d, const float t, const float p, const float h, const float y,
                   const float Sa, const float Sb, const float u, const float dT,
                   const TrkTwo c, const TrkTwo x, const TrkTwo di, const TrkTwo dt,
                   TrkTwo &W) {
  using Kokkos::fma;
  const TrkTwo e = c*(-d), dv = {d*(1.0f - c.a), d*(1.0f - (TWO ? c.b : c.a))};
  TrkTwo tv, pv, hv, et, ep, eh;
  if (Kokkos::fmax(d, Kokkos::fmax(dv.a, dv.b)) < 0.1f) {
    // (all thin, as nearly every crossing: TrkGHWas's series as far as the floats' digits go
    // here, the part of d alone once for both)
    float a = 1.0f/5040;
    TrkTwo b = e*a;
    a = fma(-d, a, 1.0f/720);
    auto up = [&](const float k) {
      b = {fma(e.a, a, -dv.a*b.a), fma(e.b, a, -dv.b*b.b)};
      a = fma(-d, a, k);
    };
    up(1.0f/120);
    up(1.0f/24);
    up(1.0f/6);
    eh = {fma(e.a, a, -dv.a*b.a), fma(e.b, a, -dv.b*b.b)};
    ep = {fma(e.a, h, -dv.a*eh.a), fma(e.b, h, -dv.b*eh.b)};
    et = {fma(e.a, p, -dv.a*ep.a), fma(e.b, p, -dv.b*ep.b)};
    tv = {t - et.a, t - et.b};
    pv = {p - ep.a, p - ep.b};
    hv = {h - eh.a, h - eh.b};
  } else {
    TrkGHWas(d, e.a, t, p, h, dv.a, tv.a, pv.a, hv.a, et.a, ep.a, eh.a);
    TrkGHWas(d, e.b, t, p, h, dv.b, tv.b, pv.b, hv.b, et.b, ep.b, eh.b);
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

// The time term q (Io - <I>) of a crossing, ql its depth.  M0, o0: the static mean and exit
// light for what enters now, c0 = ql (M0 - Io); dm, dx: what the term adds to the two.  The
// relation of a crossing's mean and exit must hold no dt (else the cells' equations change
// with the step and the order in time is one, whatever the step's).  Light that the term adds
// evenly along the crossing changes the exit P times as much as the mean, P = p/h: 2 in a
// vacuum, 1 where thick,
//   exit = o0 + P (mean - M0):
// so light that is the same everywhere stays so.  Emptying (Io > M0): this line.  (Not by the
// static light's own profile, P o0/M0: old light still leaves where the lines have gone dark,
// and there that is the quotient of two round-off numbers.)  Filling (Io < M0) the line can
// fall below 0; with x = mean/M0
//   exit = o0 ((2 - P) x + (P - 1) x^2), >= 0, 0 in an empty crossing,
// has the line's slope at x = 1 if o0 = M0; the crossing takes the larger exit of the two.
// (The line alone is wrong where c dt is much less than a crossing: 8 x the error there.)
// The crossing's balance, (d + ql) mean + exit = d M0 + o0 + ql Io, gives the rest: with
// a = (d + ql) h the line's dm = h w, dx = p w, w = -c0/(a + p); the other's, B = a M0 + p o0,
// w = c0/B times 2/(1 + sqrt(1 - s)), s = 4 (p - h) o0 h c0/B^2 <= 1, dm = -M0 h w and
// dx = -o0 w (p - (p - h) h w).  Floats: the lag, to which all of it goes, is one
KOKKOS_INLINE_FUNCTION
void TrkCrossTime(const float d, const float ql, const float p, const float h, const float M0,
                  const float o0, const float c0, float &dm, float &dx) {
  using Kokkos::fma;
  const float a = (d + ql)*h, w = -c0*TrkInv(a + p);
  dm = h*w;
  dx = p*w;
  if (!(c0 > 0)) {return;}
  const float o = Kokkos::fmax(o0, 0.0f), B = fma(a, M0, p*o);   // (M0 > Io >= 0)
  if (!(B >= TRK_FMIN)) {return;}
  const float b = TrkInv(B), q = p - h;
  float v = c0*b;
  const float s = 4*(q*o*b)*(h*v);
  v *= 2*TrkInv(1.0f + TrkSqrt(Kokkos::fmax(1.0f - s, 0.0f)));
  if (v*h > 1.0f) {v = TrkInv(h);}
  if (-M0*(h*v) < dm) {
    dm = -M0*(h*v);
    dx = -o*(v*fma(-q, h*v, p));
  }
}

// the same relation for a crossing's light itself, Io its old light: no two numbers are
// subtracted, so what comes out has the digits of what arrived, and is >= 0 in the dark.  With
// x = mean/M0 the balance, (d + ql) mean + exit = R, is for a filling crossing
//   o0 (P - 1) x^2 + ((d + ql) M0 + o0 (2 - P)) x = R
KOKKOS_INLINE_FUNCTION
void TrkCrossLight(const TrkReal d, const TrkReal ql, const TrkReal p, const TrkReal h,
                   const TrkReal M0, const TrkReal o0, const TrkReal Io, TrkReal &mean,
                   TrkReal &out) {
  const TrkReal P = p/h, dq = d + ql, a = dq*h + p;
  mean = (M0*(d*h + p) + ql*Io*h)/a;   // (the line)
  if (!(M0 > Io)) {
    out = o0 + p*(ql*(Io - M0))/a;
    return;
  }
  const TrkReal R = d*M0 + o0 + ql*Io;
  const TrkReal b = dq*M0 + o0*(2 - P), y = 2*R/(b + sqrt(b*b + 4*o0*(P - 1)*R));
  if (M0*y < mean) {
    mean = M0*y;
    out = o0*y*((2 - P) + (P - 1)*y);
  } else {
    out = Kokkos::fmax(o0 + P*(mean - M0), TrkReal(0.0));
  }
}

// the old light io of a crossing and its rate ql from its light at the two past states, in =
// I^n and old = x, of a formula that extrapolates: V = v0 old + v1 in is below 0 where the
// light falls more than about 4 x in a step.  With r = q_be/q_2, th = min(1, V/(r in)) >= 0:
// q = q_2 (r + (1 - r) th), q io = q_2 ((1 - th) r in + th V) >= 0: backward Euler's where V
// <= 0, th = 1 (second order) while the light keeps half of itself.  True: th < 1
KOKKOS_INLINE_FUNCTION
bool TrkOldMix(const float old, const float in, const float v0, const float v1, const float rb,
               float &io, float &ql) {
  const float i0 = rb*in, V = Kokkos::fma(v0, old, v1*in);
  io = V;
  if (V >= i0) {return false;}
  // (no light at t^n, or less than TrkInv can take, the floats' smallest full number: io = 0)
  const float th = (i0 >= TRK_FMIN) ? Kokkos::fmax(V, 0.0f)*TrkInv(i0) : 0.0f;
  const float x = rb + (1.0f - rb)*th;
  io = i0*(1.0f - th + th*th)*TrkInv(x);
  ql *= x;
  return true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkWalk
//! \brief batch ib's pieces of lines: the light of every crossing into the store, by place
//! and the cell's lane.  Where a piece ends its way's D, Sx and W stay in TrkData::st, sr, so
//! the light does not see the batches

//! Time dependence (TD), without any light of the past on the lines: I = L + e, L the static
//! light of the cells as they are now, e its lag.  A way carries L, W_V = L - L_V, L_V the
//! static light of the cells as they were (each of the step's two past states), and e:
//!   dL/ds = chi (S - L),   dL_V/ds = chi_V (S_V - L_V),
//!   de/ds = -(chi + q) e - q (L - L_V - e_V), in every crossing by its balance (TrkCrossTime),
//! q the inverse length of the step's own time formula, of whose two pasts L_V + e_V is made.
//! S_V has its own slopes and velocity (TrkRate).  (The change of L from the present rates of S
//! and chi alone is wrong at second order in the change: where gas of another opacity moves
//! into a cell it asks for past light far below 0.)  Settled: W = e = 0, the static light
//! to the last bit.  The means of W and e_V over a crossing act as constants in it.
//! The lag is held over stretches of the line at most one c dt long (TrkPts) as the straight
//! line nearest to the crossings' means, all by their lengths: the stretch's own mean and slope.
//! That is an orthogonal projection: it does not add to the sum of len e^2, so that a step
//! which does not let that grow with every crossing held does not with the stretches either.
//! (Curves through values at points, and slopes taken from the neighbours' means, have no such
//! bound: with several crossings in a stretch their error grew up to tenfold in 16 steps.)
//! A stretch of one or two crossings: their own means.  Below the ray cut the lag is 0
//! Where the time formula's past would be negative it goes over to backward Euler, crossing by
//! crossing (TrkOldMix; counted, D.nneg[2]).  The light L_V + e_V of a past state is not
//! negative: where the held e_V makes it so it is 0 (D.nneg[3]).  W and e are held in floats

//! Dark crossings, which light has not reached (or only the front's first part of it): I is the
//! difference of two equal numbers, L and -e, and what is left is their rounding, 6e-8 L: beside
//! a bright body far more than the light that is there.  So of the two, I and e, the smaller one
//! is held and carried on, I < L/2, of a stretch by its means.  Where the light that
//! enters a crossing or the one it had is held itself (li) the crossing is made of these two
//! (TrkCrossLight): sums of what arrived.  Settled light is never one of them: e = 0.
//! DIM: the kernels that do so.  They run while there is such light anywhere, on a line or held
//! (RadiationVet::trk_dim: one answer for all ranks, kept in the restart file), or the start is
//! the cells' E.  Without such light both kernels give the same bits (so what one of them holds
//! or hands on is rounded in both, TrkMark), and one form for all is 2 to 4 % of a star's step
//! slower

//! WALL: S between the values that the cells share (TrkNodes), linear in depth over each half of
//! a crossing, each half of its own depth (TrkHalf).  Without it (RaysNoBath's closures, light
//! of uniform cells) S is linear over the whole crossing by the cell's own slopes.
//! WALL with TD (TW): old light, and S_V likewise: L and L_V are walked half by half, the lag's
//! balance is the whole crossing's, whose means and exits they are

//! TWO: the time formula has two pasts, I^n and x (or E stands in the second's place, D.loc);
//! else one, whose numbers alone are read: the second one's weight is 0

//! PA 2: two pasts, x the state before I^n, whose light is held (TrkPts::k): what it is above
//! I^n's, a mean over each of a stretch's parts, each crossing by the share of a light before
//! that it keeps.  Written by the walk before, crossing by crossing from the light it has of
//! both (dI); I^n's cells alone are walked

template <int GW, bool DOP, bool TD, int PA, bool DIM>
void RadiationVet::TrkWalk(TrkData &D, const int ib, const bool first) {
  constexpr int G = GW % TRK_WALL;
  constexpr bool WALL = (GW >= TRK_WALL);
  const int n3 = D.n3;
  const int64_t nws = D.nws;
  const TrkStep<G> st_ = TrkLaneStep<G>(D);
  const TrkRange R = D.rg[ib];
  const unsigned eb = R.e0;
  const int p0 = R.p0;
  auto pc = D.pc;
  auto stt = D.st;
  auto sg = D.sg;
  auto s0 = D.s0;
  auto core = D.core;
  auto co = D.co;
  const TrkStore q = {D.q, n3};
  auto wn = D.nw;   // (the shared values)
  auto wd = D.dp;   // (the depth factors, TrkHalf)
  auto qs = D.qs;
  const int64_t cw = D.nw0/n3;   // (TW: the first slot of the batch's shared values)
  auto b0 = D.b0;
  auto sr = D.sr, se = D.se, sl_ = D.sl;
  auto rt = D.rt;
  const TrkReal qr = D.qr, w1 = D.wv, w0 = 1 - w1, rb = D.rbe;   // (the time formula of W)
  const bool two = (D.wv != 0.0);
  auto la0 = D.la0, la1 = D.la1, lac = D.lac;
  const bool held = (la0.size() + la1.size() > 0), keep = (lac.size() > 0);
  auto pq = D.pt.q;
  const TrkReal xu = D.xu;
  const int64_t nh = D.nh, ah = D.ah;
  // (a past light made with a higher ray cut has no lag below that)
  const int kp = D.pt.k;
  const int64_t nw = std::max(D.pt.Row()*nh, int64_t{1});   // (static lines: no lag, nh = 0)
  const int n0 = la0.size()/nw, n1 = la1.size()/nw;
  const int cc = D.hs[std::min(D.ic, D.n1)].c0;   // (the first cell above the ray cut)
  const bool loc = DIM && D.loc;
  const bool rest = D.rest;   // (de/dt = 0: q = 0)
  const bool now = !rest && (vgd_tdq < 0.0);   // (the moments of I^n itself: e is the held one)
  const bool m0 = D.mir[0], m1 = D.mir[1], mf = first;
  auto eo = D.eo, ei = D.ei, bm = D.bm;
  const bool beam = (bm.span() > 0 && !cln_nbon);
  const int la = D.lr[D.me];   // (the ends are of all lines)
  const TrkReal tq = now ? TrkReal(1.0e30) : rest ? TrkReal(0.0) : TrkReal(vgd_tdq);
  // (a crossing's q l = qf l + qn; now: beyond the floats' digits; no second past: v1 = 0)
  const float qf = now ? 0.0f : static_cast<float>(tq), qn = now ? 1.0e12f : 0.0f;
  const float qp = now ? 0.0f : static_cast<float>(qr), rf = static_cast<float>(rb);
  const float v0 = static_cast<float>(w0), v1 = static_cast<float>(w1);
  const TrkReal top = ((ibc_x1max == VET_IBC_MARSHAK) ? iebath_x1max : 0.0);
  const bool emi = VetBcEmit();
  const TrkReal bot = VetBathLo();
  const TrkSer ks;
  const int nq = 3*n3;
  auto cnt = D.cnt;   // (no reduction: its cost is a thread's, not a count's)
  // (a thin batch, TrkEmpty: TrkPack and TrkLoad have left the rates' slopes to the shared values;
  // what S has changed is the same all over the cell)
  const float gs = R.thin ? 0.0f : 1.0f;
  const int ct = (D.wall && D.it < D.n1) ? D.hs[D.it].c0 : 0;   // (their slots [ct, cz))
  const int cz = (ct > 0) ? D.hs[std::min(D.iz, D.n1)].c0 : 0;
  Kokkos::parallel_for("trk_walk", Kokkos::RangePolicy<DevExeSpace>(0, (R.p1 - p0)*n3),
  KOKKOS_LAMBDA(const int t) {
    constexpr bool TWO = (PA == 1), ONE = (PA == 2), MIX = (PA > 0);
    (void) sl_;
    (void) ei; (void) sr; (void) se; (void) now; (void) rest; (void) la0; (void) la1; (void) lac;
    (void) rt; (void) qr; (void) w0; (void) w1; (void) two;
    (void) rb; (void) held; (void) keep; (void) pq; (void) xu; (void) nh;
    (void) ah; (void) n0; (void) n1; (void) loc; (void) cc; (void) kp;
    (void) qf; (void) qn; (void) qp; (void) rf; (void) v0; (void) v1;
    (void) wn; (void) wd; (void) qs; (void) ks; (void) cw; (void) nws;
    (void) tq;   // (captured outside the constexpr branches)
    (void) bm; (void) beam; (void) gs;
    // (a cell's shared values with those of its pasts and the depth factors behind: TRK_NTD; in a
    // closure without a lag, !TD, they may lie so too: old light is on, but its first state)
    const TrkPiece P = pc(p0 + t/n3);
    const int a = t % n3, dir = P.f & 1, kind = P.f >> 1;
    const int st = dir ? -1 : 1;
    // a crossing: optical depth d, T = xa Sx; Sx at its two ends from the cell's S and slopes;
    // e, k: its place and the cell's lane; its length; of the two past states 1 - d_V/d, 1 -
    // xa_V/xa, what Sx is above theirs at the two ends, and e_V this way
    struct Cr {
      TrkReal d, xa, chi, sin, sout, sm, vx;   // (sm: S at its middle, vx: its mean S less
                                               // the cell's; WALL)
      TrkReal f1, f2, yi;   // (WALL: its halves' depths over d/2; 1/xa)
      TrkReal t1, t2;       // (WALL: S where the halves meet, of each; sm their mean)
      float l;
      int j;   // (TrkLen)
      TrkTwo cv, xv, di, dt, dh, dg;   // (dh, dg: at the middle, the first and second half's, TW)
      TrkTwo c1, c2;   // (TW: cv of its two halves)
      unsigned e;
      int k;
    };
    auto get = [&](const int s) {
      const TrkSeg g = sg(s);
      const int k = st_.To(a, g.dk);
      const unsigned c = static_cast<unsigned>(g.c)*n3 + k;
      const TrkOne x = co(c);
      TrkRate rw_;   // (!WALL: asked for with the cell, so that one wait serves both)
      if constexpr (TD && GW < TRK_WALL) {rw_ = rt(c);}
      (void) rw_;
      // (this way's ends, picked once and not from every sum)
      const float p[3] = {dir ? g.xi[3] : g.xi[0], dir ? g.xi[4] : g.xi[1],
                          dir ? g.xi[5] : g.xi[2]};
      const float q[3] = {dir ? g.xi[0] : g.xi[3], dir ? g.xi[1] : g.xi[4],
                          dir ? g.xi[2] : g.xi[5]};
      Cr o;
      o.e = (dir ? g.e1 : g.e0) - eb;
      o.k = k;
      o.f1 = o.f2 = 1.0;
      o.l = 0.0f;
      o.j = 0;
      o.cv = o.xv = o.di = o.dt = o.dh = o.dg = o.c1 = o.c2 = {0.0f, 0.0f};
      // (no index found at run time: it would put the segment on the stack)
      auto at = [&](const float a0, const float a1, const float a2) {
        // (slopes and places are floats: their sum too, one change to double)
        return x.s + Kokkos::fma(a2, x.g[2], Kokkos::fma(a1, x.g[1], a0*x.g[0]));
      };
      o.sm = o.vx = 0.0;
      if constexpr (GW >= TRK_WALL) {
        const float *w = &wn((static_cast<int64_t>(g.c) - cw)*((TD ? TRK_NTD : nws)*n3) + k);
        TrkReal sl = 0.0;   // (the slope's part stays in the light: TrkBook)
        for (int e = 0; e < 3; ++e) {sl += TrkNodeSlope(w, n3, e)*(p[e] + q[e]);}
        // (with old light in the window, behind the shared values)
        const float *v = (TD || nws == TRK_NTD) ? w + TRK_NT*n3 :
                                              &wd(static_cast<int64_t>(g.c)*(6*n3) + k);
        const float f[6] = {v[0], v[n3], v[2*n3], v[3*n3], v[4*n3], v[5*n3]};
        const float r[3] = {0.5f*(p[0] + q[0]), 0.5f*(p[1] + q[1]), 0.5f*(p[2] + q[2])};
        // (the shared values are floats, what S changes from the cell's own: their sums too,
        // one change to doubles each)
        float af[2][3], mf[3], ff[2], D[2];
        TrkNodeBy(w, n3, p[0], p[1], p[2], af[0]);
        TrkNodeBy(w, n3, q[0], q[1], q[2], af[1]);
        TrkNodeBy(w, n3, r[0], r[1], r[2], mf);
        float fb[2];
        TrkHalves(f, af[0], af[1], mf, p, q, r, ff, D, fb);
        o.f1 = ff[0];
        o.f2 = ff[1];
        // At its ends S is the shared one, whatever the halves do: the cell across has the
        // same there, or opaque gas would send the step.  What a half's own change of S is
        // short of the way's (two axes with depth factors of their own) lies in the middle,
        // where the halves meet: S jumps there, inside the cell
        o.sin = Kokkos::fmax(x.s + (af[0][0] + af[0][1] + af[0][2]), TrkReal(0.0));
        o.sout = Kokkos::fmax(x.s + (af[1][0] + af[1][1] + af[1][2]), TrkReal(0.0));
        o.t1 = Kokkos::fmax(o.sin - D[0], TrkReal(0.0));
        o.t2 = Kokkos::fmax(o.sout - D[1], TrkReal(0.0));
        o.vx = 0.25*(o.sin + o.sout) + 0.25*(o.t1 + o.t2) - x.s - sl;
        if constexpr (TD) {
          // the same halves of the cell as it was at the pasts, one past after the other (in a
          // loop that stays one: written out, the compiler reads all their values first)
          auto fl = [](const TrkReal v_) {return static_cast<float>(v_);};
          const TrkRate y = rt(c);
          const float xs = fl(x.s);
          const float xf[2][3] = {{p[0], p[1], p[2]}, {q[0], q[1], q[2]}};
          const float S[4] = {fl(o.sin), fl(o.sout), fl(o.sin - D[0]), fl(o.sout - D[1])};
          const float *u = w + TRK_NW*n3, *fv = v + 6*n3;
          float ys = y.a.s;
#if defined(__CUDA_ARCH__)
#pragma unroll 1
#endif
          for (int l = 0; l < (TWO ? 2 : 1); ++l) {
            float dS[2], dM[2], e[2];
            TrkPastHalves(f, fv, u, n3, xs*ys, xf, r, af, mf, S, D, ff, fb, dS, dM, e);
            if (TWO) {
              o.di.a = o.di.b; o.dh.a = o.dh.b; o.dg.a = o.dg.b; o.dt.a = o.dt.b;
              o.c1.a = o.c1.b; o.c2.a = o.c2.b;
              o.di.b = dS[0]; o.dh.b = dM[0]; o.dg.b = dM[1]; o.dt.b = dS[1];
              o.c1.b = e[0]; o.c2.b = e[1];
              ys = y.b.s;
              u += TRK_NW*n3;
              fv += 6*n3;
            } else {
              o.di.a = dS[0]; o.dh.a = dM[0]; o.dg.a = dM[1]; o.dt.a = dS[1];
              o.c1.a = e[0]; o.c2.a = e[1];
            }
          }
        }
      } else {
        o.sin = at(p[0], p[1], p[2]);
        o.sout = at(q[0], q[1], q[2]);
      }
      // (WALL: read only now, held through the pasts' halves these numbers would cost 20
      // registers)
      auto anew = [](const auto i) {if constexpr (GW >= TRK_WALL) {return TrkAnew(i);} else {return i;}};
      const unsigned ca = anew(c);
      const TrkSeg ga = (GW >= TRK_WALL) ? sg(anew(s)) : g;
      const TrkOne xa = (GW >= TRK_WALL) ? co(ca) : x;
      const float n[3] = {dir ? -ga.n[0] : ga.n[0], dir ? -ga.n[1] : ga.n[1],
                          dir ? -ga.n[2] : ga.n[2]};
      (void) n;
      o.chi = xa.chi;
      TrkReal cl = xa.chi, ig = 1.0;
      (void) ig;
      o.xa = o.yi = 1.0;
      if constexpr (DOP) {
        // (as the sums have it: a sum in single precision depends on the order of the axes)
        const TrkReal b0 = xa.b[0], b1 = xa.b[1], b2 = xa.b[2];
        const TrkReal gm = 1 - Kokkos::fma(static_cast<TrkReal>(n[2]), b2,
                               Kokkos::fma(static_cast<TrkReal>(n[1]), b1, n[0]*b0));
        const TrkReal g2 = gm*gm, i2 = TrkInv(g2);
        cl *= gm;
        o.xa = i2*i2;
        o.yi = g2*g2;
        ig = i2*gm;
      }
      o.d = cl*ga.len;
      if constexpr (GW >= TRK_WALL) {o.sm = TrkReal(0.5)*(o.t1 + o.t2);}
      if constexpr (TD) {
        const TrkRate r = (GW >= TRK_WALL) ? rt(ca) : rw_;
        const float xs = static_cast<float>(x.s);
        auto dv = [&](const float a0, const float a1, const float a2) {
          const float b0 = gs*a0, b1 = gs*a1, b2 = gs*a2;
          return TrkTwo{Kokkos::fma(b2, r.a.g[2], Kokkos::fma(b1, r.a.g[1],
                                    Kokkos::fma(b0, r.a.g[0], xs*r.a.s))),
                        Kokkos::fma(b2, r.b.g[2], Kokkos::fma(b1, r.b.g[1],
                                    Kokkos::fma(b0, r.b.g[0], xs*r.b.s)))};
        };
        o.l = static_cast<float>(ga.len);
        o.j = TrkLen(o.l, xu);
        o.cv = {r.a.c, r.b.c};
        if constexpr (DOP) {   // (1 - b.n of the past over the present one's: 1 + y)
          auto du = [&](const float *b) {
            return Kokkos::fma(n[2], b[2], Kokkos::fma(n[1], b[1], n[0]*b[0]))*
                   static_cast<float>(ig);
          };
          const float ya = du(r.a.b), yb = du(r.b.b);
          auto xv = [&](const float y) {   // (1 - 1/(1 + y)^4)
            const float w = TrkInv(1.0f + y);
            return y*w*(1.0f + w)*(1.0f + w*w);
          };
          o.cv = {r.a.c - ya*(1.0f - r.a.c), r.b.c - yb*(1.0f - r.b.c)};
          o.xv = {xv(ya), xv(yb)};
        }
        if constexpr (TD && GW >= TRK_WALL) {
          auto both = [](const float a_, const float b_) {return a_ + (1.0f - a_)*b_;};
          o.c1 = {both(o.cv.a, o.c1.a), both(o.cv.b, o.c1.b)};
          o.c2 = {both(o.cv.a, o.c2.a), both(o.cv.b, o.c2.b)};
        } else {
          o.di = dv(p[0], p[1], p[2]);
          o.dt = dv(q[0], q[1], q[2]);
        }
      }
      return o;
    };
    // Sx between two crossings, one value for both and both ways: the reference the stored
    // exits are taken from
    auto cross = [&](const Cr &x, const Cr &y) {
      return Kokkos::fma(x.chi, x.sout, y.chi*y.sin)*TrkInv(x.chi + y.chi);
    };
    unsigned c1_ = 0, c2_ = 0, c3_ = 0;   // (D.cnt: two counts of 16 bits each)
    auto put = [&](const Cr &c, const TrkReal i, const TrkReal d, const TrkReal sx) {
      TrkReal *v = &q.v(static_cast<int64_t>(c.e)*(3*n3) + c.k);   // (TrkStore)
      v[0] = i;
      v[n3 + c.k] = d;
      v[n3 + c.k + 1] = sx;
    };
    int s = P.s;
    Cr c = get(s);
    float W0 = 0.0f, W1 = 0.0f, El = 0.0f;
    // the held lag: the present stretch h1 with its mean Vm and slope Vg (0: none held); X
    // twice the middle of the present crossing, he the stretch's last; Le, Lz the lag and
    // the lag by z (TrkPts) summed since its first
    int h1 = P.h, X = 2*P.x, he = 0;   // (enter: X from four times the stretch's middle)
    TrkTwo Vm = {0.0f, 0.0f}, Vg = Vm;
    float Le = 0.0f, Lz = 0.0f;
    // (the light itself: what goes on to the next crossing, < 0: its lag does; is the past of
    // this stretch held so, of which state; the sums over it of the light, and by z)
    float Il = -1.0f, Ie = 0.0f, Iz = 0.0f;
    bool la_ = false, lb_ = false;
    (void) Il; (void) Ie; (void) Iz; (void) la_; (void) lb_; (void) c3_;
    auto dim = [](const TrkReal i, const TrkReal L) {   // (which of the two goes on)
      return (i < TrkReal(0.5)*L) ? static_cast<float>(i) : -1.0f;
    };
    auto row = [&](const TrkSpan &y) {return y.p*nw + 2*dir*nh + ah + a;};
    // (kp: the present part jp of the stretch, what x's light is above I^n's there, Dh; the sum
    // of w dI since its first crossing, and of w = len q l/(q l + d): what a crossing of the
    // depth d lets out of the light it had)
    int jp = -1;
    float Vu = 0.0f, Dh = 0.0f, Lu = 0.0f, Ll = 0.0f;
    auto rowp = [&](const TrkSpan &y, const int j) {
      return y.p*nw + (4 + dir*kp + j)*nh + ah + a;
    };
    auto enter = [&]() {   // (a new stretch)
      const TrkSpan y = pq(h1);
      he = dir ? y.s : y.t;
      X -= y.e;
      const int64_t r = row(y);
      Vm = Vg = {0.0f, 0.0f};
      if (held) {
        if (y.p < n0) {Vm.a = la0(r); Vg.a = la0(r + nh);}
        if (TWO && y.p < n1) {Vm.b = la1(r); Vg.b = la1(r + nh);}
      }
      if constexpr (TD) {
        la_ = DIM && TrkIsLight(Vg.a);
        lb_ = DIM && TWO && TrkIsLight(Vg.b);
        Ie = Iz = 0.0f;
      }
      Le = Lz = Lu = Ll = 0.0f;
      Vu = y.u;
      jp = -1;
    };
    auto part = [&]() {   // (the present crossing's)
      if (kp == 0) {return;}
      const int j = TrkPart(X, Vu, kp);
      if (j == jp) {return;}
      jp = j;
      if (ONE) {
        const TrkSpan y = pq(h1);
        Dh = (held && y.p < n0) ? la0(rowp(y, j)) : 0.0f;
      }
    };
    auto keepp = [&]() {
      lac(rowp(pq(h1), jp)) = (Ll >= TRK_FMIN) ? Lu*TrkInv(Ll) : 0.0f;   // (0: a part of no length)
      Lu = Ll = 0.0f;
    };
    auto off = [&]() {return static_cast<float>(X);};
    auto lag = [&]() {
      TrkTwo v = Vm + Vg*off();
      if (ONE) {v.b = v.a + Dh;}
      return v;
    };
    if constexpr (TD) {
      enter();
      part();
    }
    TrkReal Sa, Dp;
    if (kind == 0) {
      const size_t sl = static_cast<size_t>(2*P.l + dir)*n3 + a;
      const TrkCell z = stt(sl);
      Dp = z.chi;
      Sa = z.s;
      if constexpr (TD) {W0 = sr(2*sl); W1 = TWO ? sr(2*sl+1) : 0.0f;
        El = se(5*sl); Le = se(5*sl+1); Lz = se(5*sl+2);
        Lu = se(5*sl+3); Ll = se(5*sl+4);
        if (DIM) {
          Ie = sl_(2*sl); Iz = sl_(2*sl+1);
          if (TrkIsLight(El)) {Il = El; El = Il - static_cast<float>(Dp + Sa);}
        }
      }
    } else {
      const int l = P.l;
      const bool fresh = (kind == 2), cut = !fresh && dir == 0 && core(l);   // (cut: it
                                                    // starts at the mesh's inner face)
      Cr b;
      Sa = c.sin;
      Dp = 0.0;
      if (fresh) {
        b = get(s - st);
        Sa = cross(b, c);
      } else {
        // (at a mirror: the light that came out; before the first pass the source)
        Dp = (cut ? m0 : m1) ? (mf ? TrkReal(0.0) : ei(2*(la + l) + dir,a) - Sa) :
                               (cut ? bot : top) - Sa;
        if constexpr (TD) {
          if ((cut ? m0 : m1) && !mf) {
            W0 = static_cast<float>(ei(2*(la + l) + dir,n3 + a));
            W1 = TWO ? static_cast<float>(ei(2*(la + l) + dir,2*n3 + a)) : 0.0f;
            El = static_cast<float>(ei(2*(la + l) + dir,3*n3 + a));
          }
        }
      }
      // fresh, or from the mesh's inner face: the line starts with the diffusion
      // intensity S - n.grad S/chi of its first cell (its S and old light)
      if (fresh || (cut && !emi && !m0)) {
        // (the cell's own linear S, as the crossing below: the faces' S holds the jump
        // to the cell before, which over a clipped corner's depth is no slope)
        const TrkReal dT = WALL ? 2.0*(c.t1 - c.sin) : c.sout - c.sin;
        if constexpr (GW >= TRK_WALL) {
          Dp = c.xa*(c.sin - (c.t1 - c.sin)/(0.5*c.d*c.f1)) - Sa;
        } else {
          Dp = c.xa*(c.sin - dT/c.d) - Sa;
        }
        if constexpr (TD) {   // (the pasts' the same, and the lag at rest with them)
          const TrkTwo hv = lag();
          // (TW: by the first half's own depth)
          const TrkReal dd = (GW >= TRK_WALL) ? c.d*c.f1 : c.d;
          const TrkReal dw = (GW >= TRK_WALL) ? 0.5*c.d*(c.f1 + c.f2) : c.d;
          const TrkTwo cs_ = (GW >= TRK_WALL) ? c.c1 : c.cv;
          // (d_: the change of S - S_V over the crossing, TW: by its first half; Tm, dm_: the
          // means of S and S - S_V less those where it starts)
          auto start = [&](const TrkReal c_, const TrkReal x_, const TrkReal di,
                           const TrkReal d_) {
            const TrkReal y = di - (d_ - c_*dT)/(dd*(1 - c_));
            return static_cast<float>(c.xa*(y + x_*(c.sin - dT/dd - y)));
          };
          auto dR = [&](const float di, const float dh, const float dt) {
            return (TD && GW >= TRK_WALL) ? TrkReal(2)*(dh - di) : static_cast<TrkReal>(dt) - static_cast<TrkReal>(di);
          };
          W0 = start(cs_.a, c.xv.a, c.di.a, dR(c.di.a, c.dh.a, c.dt.a));
          W1 = (TWO && two) ? start(cs_.b, c.xv.b, c.di.b, dR(c.di.b, c.dh.b, c.dt.b)) : 0.0f;
          // (the time term is the crossing's: by the means of this light and the pasts')
          auto mean = [&](const TrkReal x_, const TrkReal di, const TrkReal dh, const TrkReal dt) {
            if constexpr (TD && GW >= TRK_WALL) {
              const TrkReal a_ = 0.25*(di + dt) + 0.5*dh - di;
              const TrkReal b_ = 0.25*(c.sin + c.sout) + 0.5*c.sm - c.sin;
              return c.xa*(a_ + x_*(b_ - a_));
            }
            return TrkReal(0.5)*c.xa*((dt - di) + x_*(dT - (dt - di)));
          };
          const TrkReal Ma = W0 + mean(c.xv.a, c.di.a, 0.5f*(c.dh.a + c.dg.a), c.dt.a);
          const TrkReal Mb = (TWO && two) ? W1 + mean(c.xv.b, c.di.b, 0.5f*(c.dh.b + c.dg.b), c.dt.b) :
                                   TrkReal(0.0);
          const TrkReal ql = now ? TrkReal(0.0) : tq*c.l;
          const TrkReal ev = MIX ? w0*hv.a + w1*hv.b : TrkReal(hv.a);
          El = loc ? TrkOfLoc(c.cv.b)*static_cast<float>(Sa) - static_cast<float>(Dp) :
               now ? hv.a : static_cast<float>(Kokkos::fmax(
                 (ql*ev - qr*c.l*(TWO ? w0*Ma + w1*Mb : Ma))/(ql + dw), -(Sa + Dp)));
          if (DIM && (la_ || lb_)) {   // (the same balance of the light itself)
            const TrkReal L = Sa + Dp;
            const TrkReal ia = Kokkos::fmax(la_ ? TrkReal(hv.a) : L - Ma + hv.a, TrkReal(0.0));
            const TrkReal ib = !TWO ? (ONE ? Kokkos::fmax(ia + Dh, TrkReal(0.0)) : ia) :
                Kokkos::fmax(lb_ ? TrkReal(hv.b) : L - Mb + hv.b, TrkReal(0.0));
            const TrkReal io = Kokkos::fmax(w0*ia + w1*ib, TrkReal(0.0));
            const TrkReal i = now ? ia : (dw*L + ql*io)/(ql + dw);
            El = static_cast<float>(i - L);
            Il = dim(i, L);
          }
        }
        if (fresh) {   // (through the cut face: the cell below's exit)
          const bool k = DIM && Il >= 0.0f;
          put(b, k ? TrkReal(Il) : Sa + Dp + El, k ? Il - Sa : Dp + El, Sa);
        }
      }
      if constexpr (GW % TRK_WALL == TRK_CART) {
        if (cut && beam) {
          Dp += bm(l,a);
          if (DIM && Il >= 0.0f) {Il += static_cast<float>(bm(l,a));}
        }
      }
      if (cut) {
        b0(static_cast<size_t>(core(l) - 1)*n3 + a) =
            TrkCell{(DIM && Il >= 0.0f) ? Il - Sa : Dp + El, Sa};
      }
    }
    for (int m = P.n; ; ) {
      const int s1 = s + st;
      // (only a piece's last crossing can be the line's: its end and number are read there)
      const int l = (m == 1) ? pc(p0 + t/n3).l : 0;
      const bool nxt = (m > 1) || (s1 != (dir ? s0(l) - 1 : s0(l+1)));
      // the source: the cell's own linear S at every depth (Sa, Sb are only the
      // reference)
      const TrkReal Ta = c.sin, Tb = c.sout;
      TrkReal dn, dm, p, h;   // (L: the exit's less Sb, the mean less <Sx>)
      TrkReal sx = 0.0;   // (WALL: what S's shape has in the mean light)
      float dI = 0.0f, wI = c.l;   // (I^n's light less the new one, its weight: Lu, Ll)
      float Em = 0.0f, eo_ = 0.0f, de = 0.0f;   // (the lag, the one held by the formula's two
                                               // pasts, what the step adds to it)
      bool li = false;   // (made of the light itself, il its mean)
      TrkReal il = 0.0;
      (void) li; (void) il;
      const TrkReal D0 = Dp + (Sa - Ta);
      TrkReal d1 = 0.0, p2 = 0.0, h2 = 0.0;   // (TW: the light at the middle less S there; p,
      (void) d1; (void) p2; (void) h2;        // h of the second half's depth,
      TrkReal pa = 0.0, ha = 0.0;             // pa, ha of the first's)
      (void) pa; (void) ha;
      if constexpr (GW >= TRK_WALL) {   // (each half its own depth)
        const TrkReal Tm = c.sm, dh = 0.5*c.d, z = c.xa - 1;   // (Tm: the two halves' mean)
        const TrkReal za = z*Ta, zm = z*Tm, zb = z*Tb;
        const TrkReal g1 = c.xa*(c.t1 - Ta), g2 = c.xa*(Tb - c.t2);
        TrkReal t;
        // (two of TrkCross; r1, r2: their means less the frame's part (xa - 1) S)
        TrkGH(ks, dh*c.f1, t, p, h);
        TrkReal u = D0 - za;
        const TrkReal r1 = Kokkos::fma(u, p, -g1*h);
        u = Kokkos::fma(u, t, -g1*p) + c.xa*(c.t1 - c.t2);   // (entry of the second half,
                                                             // less its frame's part)
        if constexpr (TD) {d1 = u + z*c.t2; pa = p; ha = h;}
        TrkGH(ks, dh*c.f2, t, p, h);
        const TrkReal r2 = Kokkos::fma(u, p, -g2*h);
        dn = Kokkos::fma(u, t, Kokkos::fma(-g2, p, zb));
        if constexpr (TD) {   // (the lag: one step over both)
          p2 = p; h2 = h;
          TrkGH(ks, dh*(c.f1 + c.f2), t, p, h);
        }
        dm = 0.5*(r1 + r2) + 0.25*(za + zb) + 0.5*zm + (0.5*Tm - 0.25*(Ta + Tb));
        // What the crossing takes from the light is sum d_h <I - S>_h, d_h = phi_h t/2; the
        // cell's row counts chi (J' - S_c).  So this mean S leaves of each half's I - S (over
        // the source's frame shift, as TrkBook's) the share phi_h
        const TrkReal wd_ = 0.5*c.yi*((1 - c.f1)*r1 + (1 - c.f2)*r2);
        sx = c.xa*c.vx*TrkLocal(ks, c.d);   // (S's shape, by the share kept: out of the light)
        qs(static_cast<int64_t>(c.e)*n3 + c.k) = wd_;
      } else {
        TrkCross(ks, c.d, c.xa, Ta, Tb, D0, dn, dm, p, h);
      }
      const TrkReal mn = Kokkos::fma(TrkReal(0.5), Ta + Tb, dm);
      if constexpr (TD) {
        using Kokkos::fma;
        // the same crossing of the cells as they were: W on to its exit, its mean
        // (few numbers from double to float: each costs as much as several floats' sums)
        const float df = static_cast<float>((GW >= TRK_WALL) ? 0.5*c.d*(c.f1 + c.f2) : c.d),
                    yf = static_cast<float>(c.xa);
        const float pf = static_cast<float>(p), hf = static_cast<float>(h);
        const float af = static_cast<float>(Ta), bf = static_cast<float>(Tb);
        const float tf = fma(-df, pf, 1.0f), gf = yf*(bf - af);
        const float uf = fma(1.0f - yf, af, static_cast<float>(D0));
        TrkTwo W = {W0, W1};
        TrkTwo Wm_;
        if constexpr (TD && GW >= TRK_WALL) {
          const float da = static_cast<float>(0.5*c.d*c.f1), db = static_cast<float>(0.5*c.d*c.f2);
          const float qa = static_cast<float>(pa), ra = static_cast<float>(ha);
          const float qb = static_cast<float>(p2), rb_ = static_cast<float>(h2);
          const float ma = static_cast<float>(c.t1), mb = static_cast<float>(c.t2),
                      um = fma(1.0f - yf, mb, static_cast<float>(d1));
          const TrkTwo a_ = TrkCrossWas<TWO>(da, fma(-da, qa, 1.0f), qa, ra, yf, af, ma, uf,
                                        yf*(ma - af), c.c1, c.xv, c.di, c.dh, W);
          const TrkTwo b_ = TrkCrossWas<TWO>(db, fma(-db, qb, 1.0f), qb, rb_, yf, mb, bf, um,
                                        yf*(bf - mb), c.c2, c.xv, c.dg, c.dt, W);
          Wm_ = {0.5f*(a_.a + b_.a), 0.5f*(a_.b + b_.b)};
        } else {
          Wm_ = TrkCrossWas<TWO>(df, tf, pf, hf, yf, af, bf, uf, gf, c.cv, c.xv, c.di, c.dt, W);
        }
        W0 = W.a;
        W1 = (TWO && two) ? W.b : 0.0f;
        const float Wa = Wm_.a, Wb = (TWO && two) ? Wm_.b : 0.0f;
        // (by the first and the step to the second: w0 + w1 = 1 to the last bit, or what does
        // not change would grow by the floats' digits every step)
        const float Wm = TWO ? fma(v1, Wb - Wa, Wa) : Wa;
        // (the light itself: its sum in doubles, in a thin cell it is far below S)
        const float M = static_cast<float>(mn), X = static_cast<float>(Tb + dn);
        if (loc) {   // (E - L: cv.b is E/S - 1 there, TrkLoad)
          const float r = TrkOfLoc(c.cv.b);
          Em = r*static_cast<float>(0.5*(Ta + Tb)) - static_cast<float>(dm);
          de = Em;
          El = r*static_cast<float>(Tb) - static_cast<float>(dn);
          const TrkReal rl = TrkLocLight(c.cv.b), i = rl*(0.5*(Ta + Tb));
          Il = dim(rl*Tb, Tb + dn);
          if (i < 0.5*mn) {
            li = true;
            il = i;
            if constexpr (GW >= TRK_WALL) {
              qs(static_cast<int64_t>(c.e)*n3 + c.k) = 0.5*c.yi*(
                  (1 - c.f1)*(i - 0.5*c.xa*(Ta + c.t1)) + (1 - c.f2)*(i - 0.5*c.xa*(c.t2 + Tb)));
            }
          }
        } else if (DIM && !rest && (Il >= 0.0f || la_ || lb_)) {
          li = true;
          // (what enters, through the cell: once more the crossing of the steady light)
          const TrkReal I0 = (Il >= 0.0f) ? TrkReal(Il) : Kokkos::fmax(Dp + Sa + El, TrkReal(0.0));
          TrkReal M0, o0, ws = 0.0;
          if constexpr (GW >= TRK_WALL) {
            const TrkReal dh = 0.5*c.d, g1 = c.xa*(c.t1 - Ta), g2 = c.xa*(Tb - c.t2);
            const TrkReal u1 = I0 - c.xa*Ta, r1 = fma(u1, pa, -g1*ha);
            const TrkReal u2 = fma(u1, 1 - dh*c.f1*pa, -g1*pa) + c.xa*(c.t1 - c.t2);
            const TrkReal r2 = fma(u2, p2, -g2*h2);
            M0 = 0.5*(r1 + r2) + c.xa*(0.25*(Ta + Tb) + 0.5*c.sm);
            o0 = fma(u2, 1 - dh*c.f2*p2, fma(-g2, p2, c.xa*Tb));
            ws = 0.5*c.yi*((1 - c.f1)*r1 + (1 - c.f2)*r2);
          } else {
            const TrkReal g = c.xa*(Tb - Ta), u = I0 - c.xa*Ta;
            M0 = fma(u, p, fma(-g, h, 0.5*c.xa*(Ta + Tb)));
            o0 = fma(u, 1 - c.d*p, fma(-g, p, c.xa*Tb));
          }
          M0 = Kokkos::fmax(M0, TrkReal(0.0));
          o0 = Kokkos::fmax(o0, TrkReal(0.0));
          const TrkTwo hv = lag();
          const float in = Kokkos::fmax(la_ ? hv.a : M - Wa + hv.a, 0.0f);
          const float old = ONE ? Kokkos::fmax(in + Dh, 0.0f) : !TWO ? in :
                            Kokkos::fmax(lb_ ? hv.b : M - Wb + hv.b, 0.0f);
          float ql = fma(qf, c.l, qn), io = in;
          if (ONE) {wI = (df + ql >= TRK_FMIN) ? c.l*(ql*TrkInv(df + ql)) : 0.0f;}
          if (MIX && two) {c2_ += TrkOldMix(old, in, v1, v0, rf, io, ql) ? 1u : 0u;}
          TrkReal out;
          TrkCrossLight((GW >= TRK_WALL) ? 0.5*c.d*(c.f1 + c.f2) : c.d, ql, p, h, M0, o0, io,
                        il, out);
          if (now) {il = in;}
          eo_ = TWO ? fma(v1, hv.b - hv.a, hv.a) : hv.a;
          Em = static_cast<float>(il - mn);
          de = (la_ || lb_) ? Em : Em - eo_;
          dI = in - static_cast<float>(il);
          const TrkReal L = Tb + dn;
          El = static_cast<float>(out - L);
          Il = dim(out, L);
          if constexpr (GW >= TRK_WALL) {
            qs(static_cast<int64_t>(c.e)*n3 + c.k) =
                ws + 0.5*c.yi*((1 - c.f1) + (1 - c.f2))*(il - M0);
          }
        } else {
          float ql = fma(qf, c.l, qn), iq = 0.0f;
          if (ONE) {
            iq = (df + ql >= TRK_FMIN) ? TrkInv(df + ql) : 0.0f;
            wI = c.l*(ql*iq);
          }
          // (what enters of the lag: ep and et close its balance, d ep + et = El, by themselves)
          const float ep = El*pf, et = fma(-df, ep, El), M0 = ep + M, o0 = et + X;
          const TrkTwo hv = lag();
          eo_ = TWO ? fma(v1, hv.b - hv.a, hv.a) : ONE ? fma(v1, Dh, hv.a) : hv.a;
          float c0 = fma(qp*c.l, Wm, ql*(ep - eo_));
          bool same = !rest;   // (the formula's own past, nowhere cut at 0)
          const float in = M - Wa + hv.a, old = ONE ? in + Dh : M - Wb + hv.b;
          // (in nearly every crossing neither past is dark nor much brighter: one question)
          if (MIX && two && !(in >= 0 && old >= 0 && fma(v1, old, v0*in) >= rf*in)) {
            const bool neg = (in < 0 || old < 0);
            float io;
            const bool mix = TrkOldMix(Kokkos::fmax(old, 0.0f), Kokkos::fmax(in, 0.0f), v1, v0,
                                       rf, io, ql);
            c0 = ql*(M0 - io);
            same = false;
            c2_ += (mix ? 1u : 0u) + (neg ? 0x10000u : 0u);
          }
          // light >= 0 (two: round-off alone)
          const float qm = ql*M0, ct = qm + (rest ? fma(df, M0, o0) : 0.0f);
          if (!(MIX && two)) {c2_ += (c0 > ct) ? 0x10000u : 0u;}
          // (a crossing of no length, where a line goes through an edge of the cells: what
          // enters leaves, and its mean is that)
          same = same && (c0 <= ct) && (df + ql >= TRK_FMIN);
          c0 = Kokkos::fmin(c0, ct);
          float gm, gx;
          TrkCrossTime(df, ql, pf, hf, M0, o0, c0, gm, gx);
          Em = ep + gm;
          // (the same balance as the past's light and what the crossing gains in the step, in
          // light less out light: ep + gm is the difference of two numbers 1/dt times as large
          // as that, and a crossing's own rounded p, h and d make its error every step's alike)
          if (same) {
            de = fma(df, ep - eo_, -fma(qp*c.l, Wm, gx))*(ONE ? iq : TrkInv(df + ql));
            Em = eo_ + de;
          }
          if (!same || Em < -M) {
            Em = Kokkos::fmax(Em, -M);
            de = Em - eo_;
          }
          El = et + gx;
          if (ONE) {de = fma(v1, Dh, de);}   // (from I^n's lag)
          dI = -(TWO ? fma(v1, hv.b - hv.a, de) : de) - Wa;
        }
      }
      if constexpr (TD && GW >= TRK_WALL) {   // (the lag's part of the depth's: as L's, above)
        if (!li) {
          qs(static_cast<int64_t>(c.e)*n3 + c.k) += 0.5*c.yi*((1 - c.f1) + (1 - c.f2))*Em;
        }
      }
      const TrkReal im = (TD && li) ? il : mn + Em;
      c1_ += (im < 0);
      if constexpr (TD) {c3_ += (im < -Em);}   // (I < L/2)
      TrkReal *v = &q.v(static_cast<int64_t>(c.e)*nq + c.k);   // (TrkStore)
      if constexpr (GW >= TRK_WALL) {v[0] = im - sx;} else {v[0] = im;}
      v += n3 + c.k;
      if constexpr (TD) {
        // (its change: from Em it would have lost Em's last digits.  By the whole-number length
        // that z is made of, TrkPts: by the length itself a lag that is the same everywhere got
        // a slope, 1e-8 of it)
        const float le = static_cast<float>(c.j)*de;
        Le += le;
        Lz = Kokkos::fma(le, off(), Lz);
        if (DIM) {
          const float ie = static_cast<float>(c.j)*static_cast<float>(im);
          Ie += ie;
          Iz = Kokkos::fma(ie, off(), Iz);
        }
        // (or where the way ends in it, at the ray cut. Once: lac may be la0, whose stretch is
        // read by every piece that begins in it)
        if (keep && (s == he || (m == 1 && sg(s1).c < cc && sg(he).c < cc))) {
          const TrkSpan y = pq(h1);
          const int64_t r = row(y);
          // (the pasts' own line and what its change adds: a stretch's rounded 1/length would
          // multiply the lag itself by the same number not quite 1 in every step.  The two
          // changes first: the lag, thousands of times them at a short step, is rounded once)
          // (where the light itself was held Le and Lz are the lag anew)
          const bool n = la_ || lb_;
          const float e0 = n ? Le*y.v : TWO ?
              Vm.b + Kokkos::fma(v1 - 1.0f, Vm.b - Vm.a, Le*y.v) : Vm.a + Le*y.v;
          const float e1 = n ? Lz*y.w : TWO ?
              Vg.b + Kokkos::fma(v1 - 1.0f, Vg.b - Vg.a, Lz*y.w) : Vg.a + Lz*y.w;
          // (I < -e = L - I.  At rest: asked for the steady light, TrkWalkRest)
          const bool k = DIM && (rest || Ie*y.v < -e0);
          lac(r) = k ? Ie*y.v : e0;
          lac(r + nh) = TrkMark(k ? Iz*y.w : e1, k);
        }
        if (kp > 0 && keep) {
          Lu = Kokkos::fma(wI, dI, Lu);
          Ll += wI;
          if (s == he || (m == 1 && sg(s1).c < cc && sg(he).c < cc)) {keepp();}
        }
        if (s == he && nxt) {
          X += pq(h1).e;
          h1 += st;
          enter();
        }
        X += 2*st*c.j;   // (to its end, by the next one's half to that one's middle)
      }
      // (the next crossing only now: nothing above needs it, and both at once would take a
      // quarter more registers)
      Cr n;
      if (nxt) {n = get(s1);}
      if constexpr (TD) {   // (the next one lies in the stretch's next part)
        if (nxt && Ll > 0.0f && TrkPart(X + 2*st*n.j, Vu, kp) != jp) {keepp();}
      }
      TrkReal Sb = nxt ? cross(c, n) : c.sout;
      if (m == 1 && nxt && ct > 0) {
        // (between a batch with the shared values and one without: the faces' sums need one
        // reference for both ways, and the two have none in common.  None: the gas is thin)
        const int e0 = sg(s).c, e1 = sg(s1).c;
        if ((e0 >= ct && e0 < cz) != (e1 >= ct && e1 < cz)) {Sb = 0.0;}
      }
      Dp = dn + (Tb - Sb);
      c1_ += (Sb < 0) ? 0x10000u : 0u;
      v[0] = (DIM && Il >= 0.0f) ? Il - Sb : Dp + El;
      v[1] = Sb;
      if (--m == 0) {
        const size_t sl = static_cast<size_t>(2*l + dir)*n3 + a;
        if (nxt) {
          stt(sl) = TrkCell{Dp, Sb};
          // (the lag, or the light itself: told as a stretch's are)
          if constexpr (TD) {sr(2*sl) = W0; sr(2*sl+1) = W1;
            se(5*sl) = (DIM && Il >= 0.0f) ? TrkMark(Il, true) : TrkMark(El, false);
            se(5*sl+1) = Le; se(5*sl+2) = Lz;
            se(5*sl+3) = Lu; se(5*sl+4) = Ll;
            if (DIM) {sl_(2*sl) = Ie; sl_(2*sl+1) = Iz;}}
        } else if (m0 || m1) {
          eo(2*(la + l) + 1 - dir,a) = Sb + Dp;
          if constexpr (TD) {
            eo(2*(la + l) + 1 - dir,n3 + a) = W0;
            eo(2*(la + l) + 1 - dir,2*n3 + a) = W1;
            eo(2*(la + l) + 1 - dir,3*n3 + a) = El;
            eo(2*(la + l) + 1 - dir,4*n3 + a) = (DIM && Il >= 0.0f) ? TrkReal(Il) : Sb + Dp + El;
          }
        }
        break;
      }
      Sa = Sb;
      if constexpr (TD) {X += 2*st*n.j; part();}
      c = n;
      s = s1;
    }
    // (whole numbers: any order of the sums gives the same bits)
    for (int i = 0; i < 4; ++i) {
      const unsigned x = (((i < 2) ? c1_ : c2_) >> (16*(i % 2))) & 0xffff;
      if (x > 0) {Kokkos::atomic_add(&cnt(t % TrkData::NCNT,i), static_cast<Real>(x));}
    }
    if (TD && c3_ > 0) {Kokkos::atomic_add(&cnt(t % TrkData::NCNT,4), static_cast<Real>(c3_));}
  });
}

// the walk's kernels: with the frame shifts, with the rates, of two pasts; what a
// kernel does not do costs it no registers
template <int G>
void RadiationVet::TrkWalkAs(TrkData &D, const bool dop, const bool td, const int ib,
                             const bool first) {
  if (D.rg[ib].p1 == D.rg[ib].p0) {return;}
  using W = void (RadiationVet::*)(TrkData &, const int, const bool);
  using R = RadiationVet;
  static const W w[14] = {
    &R::TrkWalk<G, false, false, 0, false>, &R::TrkWalk<G, false, true, 0, false>,
    &R::TrkWalk<G, false, true, 1, false>, &R::TrkWalk<G, false, true, 2, false>,
    &R::TrkWalk<G, false, true, 0, true>, &R::TrkWalk<G, false, true, 1, true>,
    &R::TrkWalk<G, false, true, 2, true>, &R::TrkWalk<G, true, false, 0, false>,
    &R::TrkWalk<G, true, true, 0, false>, &R::TrkWalk<G, true, true, 1, false>,
    &R::TrkWalk<G, true, true, 2, false>, &R::TrkWalk<G, true, true, 0, true>,
    &R::TrkWalk<G, true, true, 1, true>, &R::TrkWalk<G, true, true, 2, true>};
  constexpr int GW = G + TRK_WALL;
  static const W s[14] = {
    &R::TrkWalk<GW, false, false, 0, false>, &R::TrkWalk<GW, false, true, 0, false>,
    &R::TrkWalk<GW, false, true, 1, false>, &R::TrkWalk<GW, false, true, 2, false>,
    &R::TrkWalk<GW, false, true, 0, true>, &R::TrkWalk<GW, false, true, 1, true>,
    &R::TrkWalk<GW, false, true, 2, true>, &R::TrkWalk<GW, true, false, 0, false>,
    &R::TrkWalk<GW, true, true, 0, false>, &R::TrkWalk<GW, true, true, 1, false>,
    &R::TrkWalk<GW, true, true, 2, false>, &R::TrkWalk<GW, true, true, 0, true>,
    &R::TrkWalk<GW, true, true, 1, true>, &R::TrkWalk<GW, true, true, 2, true>};
  const int k = 7*dop + (!td ? 0 : 1 + 3*D.dim +
                         (D.loc ? 1 : D.wv == 0.0 ? 0 : D.one ? 2 : 1));
  (this->*(D.Wall(ib) ? s : w)[k])(D, ib, first);
}

// a place's crossing (all lanes have the same)
template <int G> struct TrkRows {
  DvceArray1D<TrkRec> rc;
  DvceArray1D<unsigned> sx;
  DvceArray1D<TrkSeg> sg;
  DvceArray1D<TrkReal> lw, rw;
  KOKKOS_INLINE_FUNCTION TrkReal W(const unsigned e) const {
    if constexpr (TrkStep<G>::rec) {return rw(e);} else {return lw(sg(sx(e)/2).l);}
  }
  KOKKOS_INLINE_FUNCTION float X0(const unsigned e) const {   // (operator()'s x[0])
    if constexpr (TrkStep<G>::rec) {
      return rc(e).x[0];
    } else {
      const unsigned s = sx(e)/2;
      return sg(s).xi[0] + sg(s).xi[3];
    }
  }
  KOKKOS_INLINE_FUNCTION float N0(const unsigned e) const {   // (n[0])
    if constexpr (TrkStep<G>::rec) {
      return rc(e).n[0];
    } else {
      const unsigned y = sx(e);
      return ((y & 1u) ? -1.0f : 1.0f)*sg(y/2).n[0];
    }
  }
  KOKKOS_INLINE_FUNCTION TrkRec operator()(const unsigned e) const {
    if constexpr (TrkStep<G>::rec) {
      // (two loads of 16 bytes: a thread keeps count of few loads at a time)
      struct alignas(16) Half {double a, b;};
      struct Pair {float a, b;};
      const Half *h = reinterpret_cast<const Half *>(&rc(e));
      const Half u = h[0], v = h[1];
      const Pair p = Kokkos::bit_cast<Pair>(u.b), q = Kokkos::bit_cast<Pair>(v.a),
                 r = Kokkos::bit_cast<Pair>(v.b);
      return {u.a, {p.a, p.b, q.a}, {q.b, r.a, r.b}};
    } else {
      const unsigned y = sx(e);
      const TrkSeg g = sg(y/2);
      const float z = (y & 1u) ? -1.0f : 1.0f;
      return {lw(g.l)*g.len, {z*g.n[0], z*g.n[1], z*g.n[2]},
              {g.xi[0] + g.xi[3], g.xi[1] + g.xi[4], g.xi[2] + g.xi[5]}};
    }
  }
};

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkAim
//! \brief component b of its own direction as the light of every crossing of batch ib (not
//! their exits'): TrkData::aim's

template <int G>
void RadiationVet::TrkAim(TrkData &D, const int ib, const int b) {
  const TrkRange R = D.rg[ib];
  const int n3 = D.n3;
  auto off = D.off;
  const TrkStore q = {D.q, n3};
  const TrkRows<G> rec = {D.rc, D.sx, D.sg, D.lw, D.rw};
  const size_t ob = 6*static_cast<size_t>(D.nc)*(2*R.f + R.go);
  const unsigned eb = R.e0;
  Kokkos::parallel_for("trk_aim", Kokkos::RangePolicy<DevExeSpace>(D.hs[R.i0].c0,
                                                                   D.hs[R.i1].c0),
  KOKKOS_LAMBDA(const int c) {
    const size_t oc = ob + 6*static_cast<size_t>(c);
    for (unsigned e = off(oc); e < off(oc + 6); ++e) {
      const TrkReal n = rec(e).n[b];
      for (int k = 0; k < n3; ++k) {q.I(e - eb, k) = n;}
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkBook
//! \brief batch ib's cells: their crossings in the order of the places (no atomics); top: the
//! light entering through the outer face (its exits hold the net light); into us[lv].  A cell
//! is written by its inward batch and added to by its outward one, a face the same way: so
//! the sums do not see where batches end.  sides: the faces too

template <int GW>
void RadiationVet::TrkBook(TrkData &D, const int ib, const Real top, const int lv,
                           const bool sides) {
  constexpr int G = GW % TRK_WALL;
  if constexpr (GW < TRK_WALL) {
    if (D.Wall(ib)) {
      TrkBook<GW + TRK_WALL>(D, ib, top, lv, sides);
      return;
    }
  }
  using St = TrkStep<G>;
  const TrkRange R = D.rg[ib];
  const int n1 = D.n1, n3 = D.n3, nc = D.nc;
  const TrkCells ce = D.ce;
  auto sg = D.sg;
  auto lw = D.lw;
  auto iv = D.iv;
  auto ro = D.ro;
  const Real w0 = D.w;
  auto off = D.off;
  const TrkStore q = {D.q, n3};
  auto u = D.us[lv];
  const TrkMap mp = D.mp;
  auto co = D.co;
  const bool add = (R.go == 1);
  const size_t ob = 6*static_cast<size_t>(nc)*(2*R.f + R.go);
  const unsigned eb = R.e0;
  const TrkReal tp = top;
  const int ic = D.ic;
  const int64_t t0 = static_cast<int64_t>(D.hs[R.i0].c0)*n3;
  const int64_t t1 = static_cast<int64_t>(D.hs[R.i1].c0)*n3;
  const int64_t tm = std::max(t0, static_cast<int64_t>(D.hs[std::min(ic, n1)].c0)*n3);
  const St st = TrkLaneStep<G>(D);
  const bool one = (D.kd == 0);   // (its tallies lie by slot, slot after slot)
  const TrkRows<G> rec = {D.rc, D.sx, D.sg, D.lw, D.rw};
  // two slim kernels, the moments and the faces: one of both needs 154 registers a thread
  // and leaves 3 warps of 16 to wait for the memory (ncu)
  auto ne = D.ne;
  auto qs = D.qs;   // (WALL)
  auto tn = D.tn;
  // (TrkAtPlace, in every walk: uniform light's moments, D.iso, are made without the walls)
  const bool nl = (GW % TRK_WALL != TRK_CART);
  // (WALL: every crossing's light with its own S flat, by the share it keeps of its own
  // light (the walk has done it, what is left in qs is the depth's part, which J' alone
  // takes), and one centred light for J', K, H and C1.  Of a direction's light the gas emits the
  // share a = 1 - (1 - e^-t)/t within the cell's own chord through its centre, t = chi_l V/
  // max(A_f |n.n_f|): that much has S's slope, i loses a sl.  Linear in the light and in S; both
  // ways of a line lose the same, so H stays S's own difference.  (By the crossing's own depth
  // instead a short one through a corner keeps its neighbour's light at its place: E/J 2e-5 off
  // in a linear S; by min(i, S)/max(i, S) star light as bright as S is moved: vacuum J .0032
  // for .0012.  K/J read raw held S's slope times the few lines' places and directions, C1 the
  // slope itself as a distance from thermal light.  The same share of the depth's part of J'
  // (X): the depth between two centres is that of light that diffuses, light that
  // crosses a thin cell from elsewhere is there whole, whatever its neighbours' kappa)
  // (a thin batch, TrkEmpty: as WALL where the share a and the depth's part are 0)
  const bool cm = (GW >= TRK_WALL), flat = R.thin;
  const TrkSer ks;
  auto ar = D.ar;
  auto wn = D.nw;   // (nws values a cell from slot cw on)
  const int64_t cw = D.nw0/n3, nws = D.nws;
  auto ct = D.cs;
  Kokkos::parallel_for("trk_book", Kokkos::RangePolicy<DevExeSpace>(tm, std::max(t1, tm)),
  KOKKOS_LAMBDA(const int t) {
    (void) ne; (void) qs; (void) ks;
    const int c = t/n3, k = t % n3;   // (the slot, the lane)
    const TrkSlt pl = ce.sl(c);
    if constexpr (GW % TRK_WALL == TRK_CART) {if (ce.Off(ce.Pos(t))) {return;}}
    const size_t oc = ob + 6*static_cast<size_t>(c);
    unsigned e = off(oc);
    const unsigned e1 = off(oc + 6);
    if (add && e == e1) {return;}
    const auto fma = [](const Real x, const Real y, const Real z) {return Kokkos::fma(x, y, z);};
    const TrkOne x = co(t);
    TrkReal cn = 0.0, sn = 1.0;   // (cs: the eta normal in the cell's frame)
    if constexpr (GW % TRK_WALL == TRK_CS) {cn = ne(0,pl.o); sn = ne(1,pl.o);}
    const Real wv = w0*iv(c);
    const Real tn0 = tn(0,pl.o), tn1 = tn(1,pl.o), tn2 = tn(2,pl.o), tn3 = tn(3,pl.o);
    Real J = 0.0, C1 = 0.0, X = 0.0, K1 = 0.0, K2 = 0.0, K5 = 0.0;
    Real hp0 = 0.0, hp1 = 0.0, hp2 = 0.0, hm0 = 0.0, hm1 = 0.0, hm2 = 0.0;
    Real m0 = 0.0, m1 = 0.0, m2 = 0.0, p0 = 0.0, p1 = 0.0, p2 = 0.0, p3 = 0.0, p4 = 0.0,
         p5 = 0.0, p6 = 0.0, p7 = 0.0, p8 = 0.0;
    // (the light of a crossing, and one number of its record, are asked for four crossings
    // before their turn, the others' then being at hand: a thread that asks as it goes waits
    // for the memory a third of its time.  Two crossings a turn, and nothing here that ends a
    // turn early: one wait then serves both)
    constexpr int la = 4;
    TrkReal ia[la+1] = {};
    float xa[la+1] = {};
    Real s0 = 0.0, s1 = 0.0, s2 = 0.0, af[3] = {0.0, 0.0, 0.0};
    Real cv = 0.0;   // (cm: chi times the cell's volume)
    if (cm) {   // (a quarter of S's rises)
      cv = x.chi/iv(c);
      const TrkArea A = ar(pl.r);
      af[0] = 0.5*(A.r0 + A.r1); af[1] = 0.5*(A.t0 + A.t1); af[2] = 0.5*(A.p0 + A.p1);
      const float *w = &wn((static_cast<int64_t>(t/n3) - cw)*nws*n3 + t % n3);
      s0 = TrkNodeSlope(w, n3, 0); s1 = TrkNodeSlope(w, n3, 1); s2 = TrkNodeSlope(w, n3, 2);
    }
    TrkReal va[la+1] = {};   // (WALL: qs, the depth's part)
    (void) va; (void) flat;
    auto ask = [&](const int m, const unsigned r) {
      ia[m] = q.I(r - eb, k); xa[m] = rec.X0(r);
      if constexpr (GW >= TRK_WALL) {va[m] = qs(static_cast<int64_t>(r - eb)*n3 + k);}
    };
    for (int m = 0; m < la && e < e1; ++m) {
      ask(m, (e + m < e1) ? e + m : e1 - 1);
    }
    #pragma unroll (2)
    for (; e < e1; ++e) {
      ask(la, (e + la < e1) ? e + la : e1 - 1);
      Real i0 = ia[0], sh = 1.0;
      TrkRec g = rec(e);
      g.x[0] = xa[0];
      Real vx;
      if constexpr (GW >= TRK_WALL) {
        vx = va[0];
        for (int m = 0; m < la; ++m) {va[m] = va[m+1];}
      } else {
        vx = flat ? 0.0 :
             0.5*fma(g.x[2], x.g[2], fma(g.x[1], x.g[1], g.x[0]*static_cast<Real>(x.g[0])));
      }
      for (int m = 0; m < la; ++m) {ia[m] = ia[m+1]; xa[m] = xa[m+1];}
      const Real L = g.wl*wv, n0 = g.n[0], n1_ = g.n[1], n2 = g.n[2];
      // (g0: the way's frame shift; y0 = 1/g0^4: S of the cell's frame seen from here)
      const Real g0 = 1.0 - fma(n2, x.b[2], fma(n1_, x.b[1], n0*x.b[0]));
      const Real r0 = TrkInv(g0*g0), y0 = r0*r0;
      if (cm) {
        const Real sl = fma(g.x[2], s2, fma(g.x[1], s1, g.x[0]*s0));
        Real nc = n2;
        if constexpr (GW % TRK_WALL == TRK_CS) {nc = fma(cn, n1_, sn*n2);}
        sh = TrkLocal(ks, cv*g0*TrkInv(Kokkos::fmax(af[0]*Kokkos::fabs(n0),
                          Kokkos::fmax(af[1]*Kokkos::fabs(n1_), af[2]*Kokkos::fabs(nc)))));
        i0 -= sl*y0*sh;
      }
      const Real a0 = L*i0;
      Real v[3] = {n0, n1_, n2};   // (as r is where the light is)
      if (nl) {TrkAtPlace(tn0, tn1, tn2, tn3, g.x, v);}
      const Real t0 = v[0]*v[0], t1 = v[1]*v[1], t2 = v[2]*v[2], t3 = v[0]*v[1],
                 t4 = v[0]*v[2], t5 = v[1]*v[2];
      J += a0;
      K1 = fma(a0, t1, K1); K2 = fma(a0, t2, K2); K5 = fma(a0, t5, K5);
      {   // (r: the light up, or down: all lanes of a cell go the same way)
        if (v[0] > 0) {
          hp0 = fma(a0, v[0], hp0);
          p0 = fma(a0, t0, p0); p1 = fma(a0, t3, p1); p2 = fma(a0, t4, p2);
        } else {
          hm0 = fma(a0, v[0], hm0);
          m0 = fma(a0, t0, m0); m1 = fma(a0, t3, m1); m2 = fma(a0, t4, m2);
        }
      }
      {
        if (v[1] > 0) {
          hp1 = fma(a0, v[1], hp1);
          p3 = fma(a0, t3, p3); p4 = fma(a0, t1, p4); p5 = fma(a0, t5, p5);
        } else {
          hm1 = fma(a0, v[1], hm1);
        }
      }
      {
        // (cs: about its own normal and the direction level across that)
        Real m2_ = v[2], x4 = t4, x5 = t5, x2 = t2;
        if constexpr (GW % TRK_WALL == TRK_CS) {
          m2_ = fma(cn, v[1], sn*v[2]);
          x4 = v[0]*m2_; x5 = m2_*fma(sn, v[1], -cn*v[2]); x2 = m2_*m2_;
        }
        if (m2_ > 0) {
          hp2 = fma(a0, m2_, hp2);
          p6 = fma(a0, x4, p6); p7 = fma(a0, x5, p7); p8 = fma(a0, x2, p8);
        } else {
          hm2 = fma(a0, m2_, hm2);
        }
      }
      // (the mean S along the crossing less x.s; the cell's own is x.o above that)
      const Real vs = (cm ? 0.0 : vx) + x.s;
      // (C1: the light against the source of its own crossing: what a cell's S changes
      // across it is no distance from thermal light, an opaque cell on a steep S is thick)
      C1 = fma(L, Kokkos::fabs(fma(-vs, y0, i0)), C1);
      X = fma(L*x.chi*sh*(vx - x.o), g0*y0, X);   // (chi_l (S_l - S_c,l))
    }
    Real m[TRK_F] = {J, K1, K2, K5, hp0, hp1, hp2, hm0, hm1, hm2, m0, m1, m2, p0, p1,
                           p2, p3, p4, p5, p6, p7, p8, C1, X};
    const TrkPos gp = ce.Mesh(one ? static_cast<int64_t>(c)*ce.n : t);
    const int gm = mp.Gid(gp.i, gp.j, gp.k);
    const int64_t ua = one ? c : mp.At(TRK_N, gm, gp.i, gp.j, gp.k);
    const int64_t un = one ? nc : mp.Num(gm);
    for (int r = 0; r < TRK_F; ++r) {
      Real &y = u(ua + r*un);
      y = (add ? y : 0.0) + m[r];
    }
  });
  if (!sides) {return;}
  // the faces: a low one takes its two cells' exits, a high one that no cell above keeps
  // its own cell's (across a pole both)
  auto side = KOKKOS_LAMBDA(const int c, const int f, const int k, const bool out, Real *F) {
    Real D = 0.0, w = 0.0, h0 = 0.0, h1 = 0.0, h2 = 0.0;
    const unsigned e1 = off(ob + 6*static_cast<size_t>(c) + f + 1);
    unsigned e = off(ob + 6*static_cast<size_t>(c) + f);
    // (asked for before their turn, as the cell's light above)
    constexpr int la = 4;
    TrkExit va[la+1] = {};
    float na[la+1] = {};
    TrkReal wa[la+1] = {};
    auto ask = [&](const int m, const unsigned r) {
      va[m] = q.X(r - eb, k); na[m] = rec.N0(r); wa[m] = rec.W(r);
    };
    for (int m = 0; m < la && e < e1; ++m) {ask(m, (e + m < e1) ? e + m : e1 - 1);}
    #pragma unroll (2)
    for (; e < e1; ++e) {
      ask(la, (e + la < e1) ? e + la : e1 - 1);
      const TrkExit v = va[0];
      TrkRec g = rec(e);
      g.n[0] = na[0];
      const TrkReal lw_ = wa[0];
      for (int m = 0; m < la; ++m) {va[m] = va[m+1]; na[m] = na[m+1]; wa[m] = wa[m+1];}
      D = Kokkos::fma(lw_, out ? v.d + (v.s - tp) : v.d, D);
      const Real wi = lw_*(v.d + v.s);
      w += wi;
      h0 = Kokkos::fma(wi, static_cast<Real>(g.n[0]), h0);
      h1 = Kokkos::fma(wi, static_cast<Real>(g.n[1]), h1);
      h2 = Kokkos::fma(wi, static_cast<Real>(g.n[2]), h2);
    }
    F[0] = D; F[1] = w; F[2] = h0; F[3] = h1; F[4] = h2;
    if (f > 1) {   // (into the face's frame)
      const int o = ce.sl(c).o;
      for (int r = 0; r < 3; ++r) {
        const int y = 9*(f - 2) + 3*r;
        F[2+r] = ro(y,o)*h0 + ro(y+1,o)*h1 + ro(y+2,o)*h2;
      }
    }
  };
  Kokkos::parallel_for("trk_bookf", Kokkos::RangePolicy<DevExeSpace>(t0, t1),
  KOKKOS_LAMBDA(const int t) {
    const int c = t/n3, k = t % n3;
    const TrkSlt pl = ce.sl(c);
    const TrkShell h = ce.sh(pl.i);
    const int64_t tc = one ? static_cast<int64_t>(c)*ce.n : t;
    if constexpr (GW % TRK_WALL == TRK_CART) {if (ce.Off(ce.Pos(tc))) {return;}}
    if (add && pl.i < n1 - 1 && ce.sh(pl.i+1).n2 == h.n2) {
      // the light up: in the low r face of the cell above, the same slot of its shell
      const int up = ce.sh(pl.i+1).c0 - h.c0;
      const TrkPos gp = ce.Mesh(tc + static_cast<int64_t>(up)*ce.n);
      const int gm = mp.Gid(gp.i, gp.j, gp.k);
      const int64_t un = one ? nc : mp.Num(gm);
      const int64_t ua = (one ? c + up : mp.At(TRK_N, gm, gp.i, gp.j, gp.k)) + TRK_F*un;
      Real L[5];
      side(c, 1, k, false, L);
      for (int r = 0; r < 5; ++r) {u(ua + r*un) += L[r];}
    }
    if (pl.i < ic) {return;}
    const TrkPos gp = ce.Mesh(tc);
    const int gm = mp.Gid(gp.i, gp.j, gp.k);
    const int64_t ua = one ? c : mp.At(TRK_N, gm, gp.i, gp.j, gp.k);
    const int64_t un = one ? nc : mp.Num(gm);
    for (int d = add ? 1 : 0; d < 3; ++d) {
      Real F[5], L[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
      side(c, 2*d, k, false, F);
      if (d == 2 || (d == 1 && (pl.j > 0 || ce.w[0] != 1))) {
        const TrkPos p = ce.Pos(tc);
        const int64_t z = ce.Cell(ce.Next(p, 2*d));
        const bool ov = (G == TRK_CS && ce.Over(p, 2*d));
        side(z/ce.n, ov ? ((2*d) ^ 6) : 2*d + 1, one ? 0 : z % ce.n, false, L);
        if (ov) {TrkOver(2*d, L + 2);}
      }
      for (int r = 0; r < 5; ++r) {
        Real &y = u(ua + (TRK_F+5*d+r)*un);
        y = (add ? y : 0.0) + ((r == 1) ? L[r] + F[r] : L[r] - F[r]);
      }
    }
  });
  const int z0 = D.hz[R.i0], z1 = D.hz[R.i1];
  if (z1 > z0) {
    auto hc = D.hc;
    auto bu = D.bus[lv];
    const int y0 = D.nct + D.nld;
    Kokkos::parallel_for("trk_bookh", Kokkos::RangePolicy<DevExeSpace>(z0*n3, z1*n3),
    KOKKOS_LAMBDA(const int t) {
      const int z = t/n3, k = t % n3, c = hc(z) % nc;
      const bool th = (hc(z) >= nc);
      const int f = th ? ((hc(z) >= 2*nc) ? 5 : 3) : 1;
      const TrkSlt pl = ce.sl(c);
      if (pl.i < ic - (th ? 0 : 1)) {return;}
      Real F[5], L[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
      side(c, f, k, !th && pl.i == n1 - 1, F);
      if (th && ce.w[1] == 2) {
        const int64_t x = ce.Cell(ce.Next(ce.Pos(static_cast<int64_t>(c)*ce.n + (one ? 0 : k)), 3));
        side(x/ce.n, 2, one ? 0 : x % ce.n, false, L);
      }
      if (th && G == TRK_CART) {   // (an open end: less what enters)
        const int64_t x = ce.Cell(ce.Next(ce.Pos(static_cast<int64_t>(c)*ce.n + k), f));
        side(x/ce.n, f ^ 1, x % ce.n, false, L);
      }
      if (th && G == TRK_CS) {   // (a panel's edge: both cells')
        const int64_t x = ce.Cell(ce.Next(ce.Pos(static_cast<int64_t>(c)*ce.n + (one ? 0 : k)), f));
        side(x/ce.n, f ^ 6, one ? 0 : x % ce.n, false, L);
        TrkOver(f, L + 2);
      }
      for (int r = 0; r < 5; ++r) {
        bu(r,(y0 + z)*n3 + k) += (r == 1) ? F[r] + L[r] : F[r] - L[r];
      }
    });
  }
  const int nct = D.nct;
  if (D.nld > 0) {   // the light that lands in the cells beside a coarser layer
    auto lof = D.lof;
    auto le = D.le;
    auto ldi = D.ldi;
    auto bu = D.bus[lv];
    const size_t ol = static_cast<size_t>(D.nld)*R.f;
    const int go = R.go, i0 = R.i0, i1 = R.i1;
    Kokkos::parallel_for("trk_land", Kokkos::RangePolicy<DevExeSpace>(0, D.nld*n3),
    KOKKOS_LAMBDA(const int t) {
      const int z = t/n3, k = t % n3, i = ldi(z)/2, f = ldi(z) % 2;
      const int is = i + (f ? 1 : -1);   // (whence it comes: up through r-, down through r+)
      if (go != 1 - f || is < i0 || is >= i1 || i < ic - 1) {return;}
      Real F[5] = {0.0};
      for (unsigned e = lof(ol+z); e < lof(ol+z+1); ++e) {
        const unsigned y = le(e,1);
        const TrkSeg g = sg(y/2);   // (where it enters)
        const TrkSeg o = sg((y & 1u) ? y/2 + 1 : y/2 - 1);
        const TrkExit v = q.X(le(e,0) - eb, st.To(st.From(k, g.dk), o.dk));
        const TrkReal wq = lw(g.l), sn = (y & 1u) ? -1.0 : 1.0;
        F[0] += wq*v.d;
        const Real w = wq*(static_cast<Real>(v.d) + v.s);
        F[1] += w;
        for (int r = 0; r < 3; ++r) {F[2+r] += w*(sn*g.n[r]);}
      }
      for (int r = 0; r < 5; ++r) {bu(r,nct*n3 + t) += F[r];}
    });
  }
  if (!R.last || ic > 0) {return;}
  const int bj = R.f*nct;
  auto bo = D.boff;
  auto bdk = D.bdk;
  auto bwq = D.bwq;
  auto bf = D.bf;
  auto b0 = D.b0;
  auto bu = D.bus[lv];
  Kokkos::parallel_for("trk_bookcut", Kokkos::RangePolicy<DevExeSpace>(0, nct*n3),
  KOKKOS_LAMBDA(const int t) {
    const int j = t/n3, k = t % n3;
    Real F[5] = {0.0};
    for (unsigned e = bo(bj+j); e < bo(bj+j+1); ++e) {
      const int a = st.From(k, bdk(e));
      const TrkCell v = b0(static_cast<size_t>(e)*n3 + a);
      F[0] += bwq(e)*v.chi;
      const Real w = bwq(e)*(static_cast<Real>(v.chi) + v.s);
      F[1] += w;
      for (int r = 0; r < 3; ++r) {F[2+r] += w*bf(e,r);}
    }
    for (int r = 0; r < 5; ++r) {bu(r,t) = F[r];}
  });
}

}  // namespace radvet
#endif  // RAD_VET_CLOSURE_RAYS_SC_TRK_WALK_HPP_
