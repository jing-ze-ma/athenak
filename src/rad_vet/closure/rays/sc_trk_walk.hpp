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

// D.ld.  Between two cell centres light sees the depth phi (t_a + t_b), phi by
// VetKirch, one number a face (six a cell: r-, r+, theta-, ..; TrkNodes).  Half a crossing,
// from S's parts ri at xi to rm at xm (TrkNodeBy), runs towards up to three faces.  Opaque gas
// carries the flux -dS_a/(3 phi_a t_a) along every axis a if S changes along the way by
// sum(dS_a/phi_a) a depth t = chi ds.  So the half has the depth phi t and S changes by
// phi sum(dS_a/phi_a), with
//   phi = sum |dS_a|/sum |dS_a/phi_a|,
// between the smallest and the largest phi_a; one axis: phi = phi_a, dS = dS_a, the shared
// value itself.  g: 1/phi_a, as the table holds them (a crossing asks for up to nine of these
// quotients); l: what the ways' lengths count for beside S's changes (S level: no 0/0), alike
// for both halves
KOKKOS_INLINE_FUNCTION
void TrkHalves(const float *g, const TrkReal *r0, const TrkReal *r1, const TrkReal *rm,
               const float *x0, const float *x1, const float *xm, const TrkReal *l,
               TrkReal &f0, TrkReal &f1, TrkReal &d0, TrkReal &d1) {
  // (both at once: the middle's side of the faces and its share are the same for the two, and
  // one division serves both)
  TrkReal a0 = 0.0, a1 = 0.0, b0 = 0.0, b1 = 0.0, s0 = 0.0, s1 = 0.0;
  float o0 = 1.0e30f, o1 = 1.0e30f, h0 = 0.0f, h1 = 0.0f;
  for (int d = 0; d < 3; ++d) {
    const float u = g[2*d], v = g[2*d+1];
    const float q = (xm[d] >= 0) ? v : u, p0 = (x0[d] >= 0) ? v : u, p1 = (x1[d] >= 0) ? v : u;
    const TrkReal zm = rm[d]*static_cast<TrkReal>(q), e0 = p0, e1 = p1;
    const TrkReal y0 = r0[d]*e0 - zm, y1 = r1[d]*e1 - zm;   // (0 where nothing changes)
    a0 += Kokkos::fabs(r0[d] - rm[d]) + l[d];
    a1 += Kokkos::fabs(r1[d] - rm[d]) + l[d];
    b0 += Kokkos::fma(l[d], e0, Kokkos::fabs(y0));
    b1 += Kokkos::fma(l[d], e1, Kokkos::fabs(y1));
    s0 += y0;
    s1 += y1;
    o0 = Kokkos::fmin(o0, Kokkos::fmin(p0, q));
    o1 = Kokkos::fmin(o1, Kokkos::fmin(p1, q));
    h0 = Kokkos::fmax(h0, Kokkos::fmax(p0, q));
    h1 = Kokkos::fmax(h1, Kokkos::fmax(p1, q));
  }
  const TrkReal c0 = Kokkos::fmin(Kokkos::fmax(b0, a0*static_cast<TrkReal>(o0)),
                                  a0*static_cast<TrkReal>(h0));
  const TrkReal c1 = Kokkos::fmin(Kokkos::fmax(b1, a1*static_cast<TrkReal>(o1)),
                                  a1*static_cast<TrkReal>(h1));
  const TrkReal w = c0*c1;
  const TrkReal i = (w > 0.0) ? TrkInv(w) : TrkReal(0.0);
  f0 = (w > 0.0) ? a0*c1*i : ((c0 > 0.0) ? a0*TrkInv(c0) : TrkReal(1.0));
  f1 = (w > 0.0) ? a1*c0*i : ((c1 > 0.0) ? a1*TrkInv(c1) : TrkReal(1.0));
  d0 = f0*s0;
  d1 = f1*s1;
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
KOKKOS_INLINE_FUNCTION   // (t, p, h: TrkGH's of its depth)
void TrkCrossBy(const TrkReal t, const TrkReal p, const TrkReal h, const TrkReal y,
                const TrkReal Sa, const TrkReal Sb, const TrkReal D, TrkReal &out,
                TrkReal &mean) {
  const TrkReal za = (y - 1)*Sa, zb = (y - 1)*Sb, dT = y*(Sb - Sa), u = D - za;
  out = Kokkos::fma(u, t, Kokkos::fma(-dT, p, zb));
  mean = Kokkos::fma(u, p, Kokkos::fma(-dT, h, TrkReal(0.5)*(za + zb)));
}

KOKKOS_INLINE_FUNCTION
void TrkCross(const TrkSer &k, const TrkReal d, const TrkReal y, const TrkReal Sa, const TrkReal Sb,
              const TrkReal D, TrkReal &out, TrkReal &mean, TrkReal &p, TrkReal &h) {
  TrkReal t;
  TrkGH(k, d, t, p, h);
  TrkCrossBy(t, p, h, y, Sa, Sb, D, out, mean);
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
// light for what enters now, c0 = ql (M0 - Io), qi = ql Io; dm, dx: what the term adds to the
// two.  The relation of a crossing's mean and exit must hold no dt (else the cells' equations
// change with the step and the order in time is one, whatever the step's): a change that
// enters slowly reaches the exit after the whole crossing, the mean after half of it, so the
// exit's change is P times the mean's, P = p/h: 2 in a vacuum, 1 where thick.  With x =
// mean/M0 (rho = o0/M0):
//   filling (Io < M0): exit = o0 ((2 - P) x + (P - 1) x^2), >= 0, 0 in an empty crossing;
//   emptying: exit = o0 + P rho (mean - M0);  one value and slope at x = 1.
// (The line for both is wrong where c dt is much less than a crossing: 8 x the error there.)
// The crossing's balance, (d + ql) mean + exit = d M0 + o0 + ql Io, gives x.  c0 = 0: x = 1.
// As coded, with B = (d + ql) h M0 + p o0 and w = c0/B: emptying 1 - x = h w and the exit's change
// -o0 p w; filling w times 2/(1 + sqrt(1 - s)), s = 4 (p - h) o0 h c0/B^2 <= 1, and the exit's
// -o0 w (p - (p - h) h w).  Floats: the lag, to which all of it goes, is one
KOKKOS_INLINE_FUNCTION
void TrkCrossTime(const float d, const float ql, const float p, const float h, const float M0,
                  const float o0, const float c0, const float qi, float &dm, float &dx) {
  using Kokkos::fma;
  const float a = (d + ql)*h, B = fma(a, M0, p*o0);
  const bool lit = ql*M0 > 1.0e-10f*qi + ql*1.0e-35f && o0 > 0 && B >= TRK_FMIN;
  const float M = lit ? M0 : 1.0f, o = lit ? o0 : 1.0f, b = TrkInv(lit ? B : a + p);
  float w = c0*b, k = p;
  if (lit && c0 > 0) {
    const float q = p - h, s = 4*(q*o*b)*(h*w);
    w *= 2*TrkInv(1.0f + TrkSqrt(Kokkos::fmax(1.0f - s, 0.0f)));
    if (w*h > 1.0f) {w = TrkInv(h);}
    k = fma(-q, h*w, p);
  }
  dm = -M*(h*w);
  dx = -o*(k*w);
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

//! WALL with TD (TW): old light, S between the shared values (TrkNodesOf), linear over each half
//! of a crossing, and S_V likewise: L and L_V are walked half by half, the lag's balance is the
//! whole crossing's, whose means and exits they are

//! TWO: the time formula has two pasts, I^n and x (or E stands in the second's place, D.loc);
//! else one, whose numbers alone are read: the second one's weight is 0

template <int GW, bool DOP, bool TD, bool RUNG, bool TWO>
void RadiationVet::TrkWalk(TrkData &D, const int ib, const bool first) {
  constexpr int G = GW % TRK_WALL;
  constexpr bool WALL = (GW >= TRK_WALL);   // (ray_trk_wall)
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
  auto wn = D.nw;   // (ray_trk_wall)
  auto wd = D.dp;   // (ray_trk_sf: the depths)
  auto qs = D.qs;
  const int64_t cw = D.nw0/n3;   // (TW: the first slot of the batch's shared values)
  auto b0 = D.b0;
  auto sr = D.sr, se = D.se;
  auto rt = D.rt;
  const TrkReal qr = D.qr, w1 = D.wv, w0 = 1 - w1, rb = D.rbe;   // (the time formula of W)
  const bool two = (D.wv != 0.0);
  auto la0 = D.la0, la1 = D.la1, lac = D.lac;
  const bool held = (la0.size() + la1.size() > 0), keep = (lac.size() > 0);
  auto pq = D.pt.q;
  const TrkReal xu = D.xu;
  const int64_t nh = D.nh, ah = D.ah;
  // (a past light made with a higher ray cut has no lag below that)
  const int64_t nw = std::max(4*nh, int64_t{1});   // (static lines: no lag, nh = 0)
  const int n0 = la0.size()/nw, n1 = la1.size()/nw;
  const int cc = D.hs[std::min(D.ic, D.n1)].c0;   // (the first cell above the ray cut)
  const bool loc = D.loc;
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
  // the rungs at the batch's layer: the row of the first port where the light that starts there
  // lies, and where what ends there goes, by port (the ends up: by row)
  const TrkRungs &N = D.rn;
  auto pn = N.e;
  auto pp = N.c;
  const TrkPort px(N.x.data(), n3, TD);
  int64_t xi = 0, xo = 0;
  if (RUNG) {
    const int lo = R.y - 1, hi = R.y;
    const int64_t own = (lo >= 0) ? N.p[lo] + N.o[lo*(D.nr + 1) + D.me] : 0;
    xi = R.go ? N.Up(1) - own : ((hi < N.n) ? N.Dn(hi, 1) - N.p[hi] : 0);
    xo = R.go ? ((hi < N.n) ? -static_cast<int64_t>(N.m[hi]) : 0) :
                ((lo >= 0) ? N.Dn(lo, 1) - N.p[lo] : 0);
  }
  const int go = R.go;
  Kokkos::parallel_for("trk_walk", Kokkos::RangePolicy<DevExeSpace>(0, (R.p1 - p0)*n3),
  KOKKOS_LAMBDA(const int t) {
    (void) ei; (void) sr; (void) se; (void) now; (void) rest; (void) la0; (void) la1; (void) lac;
    (void) rt; (void) qr; (void) w0; (void) w1; (void) two;
    (void) rb; (void) held; (void) keep; (void) pq; (void) xu; (void) nh;
    (void) ah; (void) n0; (void) n1; (void) loc; (void) cc;
    (void) qf; (void) qn; (void) qp; (void) rf; (void) v0; (void) v1;
    (void) pn; (void) pp; (void) px; (void) go;
    (void) wn; (void) wd; (void) qs; (void) ks; (void) cw; (void) nws;
    (void) tq;   // (captured outside the constexpr branches)
    (void) bm; (void) beam;
    // (a cell's shared values: with those of its pasts, ray_trk_sf with the depth factors behind;
    // in a closure without a lag, !TD, they may lie so too: old light is on, but its first state)
    constexpr int NS = (GW >= 2*TRK_WALL) ? TRK_NTD : TRK_NT;
    const TrkPiece P = pc(p0 + t/n3);
    const int a = t % n3, dir = P.f & 1, kind = P.f >> 1;
    const int st = dir ? -1 : 1;
    // a crossing: optical depth d, T = xa Sx; Sx at its two ends from the cell's S and slopes;
    // e, k: its place and the cell's lane; its length; of the two past states 1 - d_V/d, 1 -
    // xa_V/xa, what Sx is above theirs at the two ends, and e_V this way
    struct Cr {
      TrkReal d, xa, chi, sin, sout, sm, vx;   // (sm: S at its middle, vx: its mean S less
                                               // the cell's; ray_trk_wall alone)
      TrkReal f1, f2, yi;   // (depths, D.ld: its halves' over d/2; 1/xa)
      TrkReal t1, t2;   // (D.ld: S where they meet, of each; sm their mean)
      float l;
      int j;   // (TrkLen)
      TrkTwo cv, xv, di, dt, dh;   // (dh: at the middle, TW)
      TrkTwo dg;       // (D.ld: at the middle, the second half's; dh the first's)
      TrkTwo c1, c2;   // (D.ld: cv of its two halves)
      unsigned e;
      int k;
    };
    auto get = [&](const int s) {
      const TrkSeg g = sg(s);
      const int k = st_.To(a, g.dk);
      const unsigned c = static_cast<unsigned>(g.c)*n3 + k;
      const TrkOne x = co(c);
      // (this way's direction and ends, picked once and not from every sum)
      const float n[3] = {dir ? -g.n[0] : g.n[0], dir ? -g.n[1] : g.n[1],
                          dir ? -g.n[2] : g.n[2]};
      const float p[3] = {dir ? g.xi[3] : g.xi[0], dir ? g.xi[4] : g.xi[1],
                          dir ? g.xi[5] : g.xi[2]};
      const float q[3] = {dir ? g.xi[0] : g.xi[3], dir ? g.xi[1] : g.xi[4],
                          dir ? g.xi[2] : g.xi[5]};
      Cr o;
      o.e = (dir ? g.e1 : g.e0) - eb;
      o.k = k;
      o.chi = x.chi;
      TrkReal cl = x.chi, ig = 1.0;
      (void) ig;
      o.xa = o.yi = 1.0;
      o.f1 = o.f2 = 1.0;
      if constexpr (DOP) {
        // (as the sums have it: a sum in single precision depends on the order of the axes)
        const TrkReal b0 = x.b[0], b1 = x.b[1], b2 = x.b[2];
        const TrkReal gm = 1 - Kokkos::fma(static_cast<TrkReal>(n[2]), b2,
                               Kokkos::fma(static_cast<TrkReal>(n[1]), b1, n[0]*b0));
        const TrkReal g2 = gm*gm, i2 = TrkInv(g2);
        cl *= gm;
        o.xa = i2*i2;
        o.yi = g2*g2;
        ig = i2*gm;
      }
      o.l = 0.0f;
      o.j = 0;
      o.cv = o.xv = o.di = o.dt = o.dh = o.dg = o.c1 = o.c2 = {0.0f, 0.0f};
      o.d = cl*g.len;
      // (no index found at run time: it would put the segment on the stack)
      auto at = [&](const float a0, const float a1, const float a2) {
        // (slopes and places are floats: their sum too, one change to double)
        return x.s + Kokkos::fma(a2, x.g[2], Kokkos::fma(a1, x.g[1], a0*x.g[0]));
      };
      o.sm = o.vx = 0.0;
      if constexpr (GW >= TRK_WALL) {
        const float *w = &wn((static_cast<int64_t>(g.c) - cw)*((TD ? NS : nws)*n3) + k);
        TrkReal sl = 0.0;   // (the slope's part stays in the light: TrkBook)
        for (int e = 0; e < 3; ++e) {sl += TrkNodeSlope(w, n3, e)*(p[e] + q[e]);}
        if constexpr (GW >= 2*TRK_WALL) {
          // (with old light in the window, behind the shared values)
          const float *v = (TD || nws == NS) ? w + TRK_NT*n3 :
                                                &wd(static_cast<int64_t>(g.c)*(6*n3) + k);
          const float f[6] = {v[0], v[n3], v[2*n3], v[3*n3], v[4*n3], v[5*n3]};
          const float r[3] = {0.5f*(p[0] + q[0]), 0.5f*(p[1] + q[1]), 0.5f*(p[2] + q[2])};
          TrkReal a[3], b[3], m[3], s1, s2;
          TrkNodeBy(w, n3, p[0], p[1], p[2], a);
          TrkNodeBy(w, n3, q[0], q[1], q[2], b);
          TrkNodeBy(w, n3, r[0], r[1], r[2], m);
          const TrkReal e = TrkReal(1.0e-9)*Kokkos::fabs(x.s);
          const TrkReal l[3] = {e*Kokkos::fabs(p[0] - r[0]), e*Kokkos::fabs(p[1] - r[1]),
                                e*Kokkos::fabs(p[2] - r[2])};
          TrkHalves(f, a, b, m, p, q, r, l, o.f1, o.f2, s1, s2);
          // At its ends S is the shared one, whatever the halves do: the cell across has the
          // same there, or opaque gas would send the step.  What a half's own change of S is
          // short of the way's (two axes with depth factors of their own) lies in the middle,
          // where the halves meet: S jumps there, inside the cell
          o.sin = Kokkos::fmax(x.s + (a[0] + a[1] + a[2]), TrkReal(0.0));
          o.sout = Kokkos::fmax(x.s + (b[0] + b[1] + b[2]), TrkReal(0.0));
          o.t1 = Kokkos::fmax(o.sin - s1, TrkReal(0.0));
          o.t2 = Kokkos::fmax(o.sout - s2, TrkReal(0.0));
          o.sm = TrkReal(0.5)*(o.t1 + o.t2);
          o.vx = 0.25*(o.sin + o.sout) + 0.5*o.sm - x.s - sl;
          if constexpr (TD) {
            // the same halves of the cell as it was at V: S - S_V where they begin, meet and end,
            // and 1 - phi_V/phi
            const TrkRate y = rt(c);
            auto was = [&](const int l, const float zs, float &di, float &dh, float &dg, float &dt,
                           float &c1, float &c2) {
              const float *u = w + (l + 1)*TRK_NW*n3, *fv = v + 6*(l + 1)*n3;
              const float fo[6] = {fv[0], fv[n3], fv[2*n3], fv[3*n3], fv[4*n3], fv[5*n3]};
              TrkReal da[3], db[3], dm[3], g1, g2, u1, u2;
              TrkNodeBy(u, n3, p[0], p[1], p[2], da);
              TrkNodeBy(u, n3, q[0], q[1], q[2], db);
              TrkNodeBy(u, n3, r[0], r[1], r[2], dm);
              const TrkReal d0 = x.s*zs, sv = x.s - d0;   // (S_V)
              for (int z = 0; z < 3; ++z) {
                da[z] = a[z] - da[z]; db[z] = b[z] - db[z]; dm[z] = m[z] - dm[z];
              }
              const TrkReal ev = TrkReal(1.0e-9)*Kokkos::fabs(x.s - d0);
              const TrkReal lv[3] = {ev*Kokkos::fabs(p[0] - r[0]), ev*Kokkos::fabs(p[1] - r[1]),
                                     ev*Kokkos::fabs(p[2] - r[2])};
              TrkHalves(fo, da, db, dm, p, q, r, lv, g1, g2, u1, u2);
              const TrkReal vi = Kokkos::fmax(sv + (da[0] + da[1] + da[2]), TrkReal(0.0));
              const TrkReal vt = Kokkos::fmax(sv + (db[0] + db[1] + db[2]), TrkReal(0.0));
              di = static_cast<float>(o.sin - vi);
              dh = static_cast<float>(o.t1 - Kokkos::fmax(vi - u1, TrkReal(0.0)));
              dg = static_cast<float>(o.t2 - Kokkos::fmax(vt - u2, TrkReal(0.0)));
              dt = static_cast<float>(o.sout - vt);
              c1 = static_cast<float>(1 - g1/o.f1);
              c2 = static_cast<float>(1 - g2/o.f2);
            };
            was(0, y.a.s, o.di.a, o.dh.a, o.dg.a, o.dt.a, o.c1.a, o.c2.a);
            if (TWO) {was(1, y.b.s, o.di.b, o.dh.b, o.dg.b, o.dt.b, o.c1.b, o.c2.b);}
          }
        } else {
        const TrkReal a = TrkNodeAt(w, n3, p[0], p[1], p[2]);
        const TrkReal b = TrkNodeAt(w, n3, q[0], q[1], q[2]);
        const TrkReal m = TrkNodeAt(w, n3, 0.5f*(p[0] + q[0]), 0.5f*(p[1] + q[1]),
                                    0.5f*(p[2] + q[2]));
        o.sin = x.s + a;
        o.sm = x.s + m;
        o.sout = x.s + b;
        o.vx = 0.25*(a + b) + 0.5*m - sl;
        }
      } else {
        o.sin = at(p[0], p[1], p[2]);
        o.sout = at(q[0], q[1], q[2]);
      }
      if constexpr (TD) {
        const TrkRate r = rt(c);
        const float xs = static_cast<float>(x.s);
        auto dv = [&](const float a0, const float a1, const float a2) {
          return TrkTwo{Kokkos::fma(a2, r.a.g[2], Kokkos::fma(a1, r.a.g[1],
                                    Kokkos::fma(a0, r.a.g[0], xs*r.a.s))),
                        Kokkos::fma(a2, r.b.g[2], Kokkos::fma(a1, r.b.g[1],
                                    Kokkos::fma(a0, r.b.g[0], xs*r.b.s)))};
        };
        o.l = static_cast<float>(g.len);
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
        if constexpr (TD && GW >= 2*TRK_WALL) {
          auto both = [](const float a_, const float b_) {return a_ + (1.0f - a_)*b_;};
          o.c1 = {both(o.cv.a, o.c1.a), both(o.cv.b, o.c1.b)};
          o.c2 = {both(o.cv.a, o.c2.a), both(o.cv.b, o.c2.b)};
        } else if constexpr (TD && GW >= TRK_WALL) {   // (the pasts' behind the present ones)
          const float *w = &wn((static_cast<int64_t>(g.c) - cw)*(TRK_NT*n3) + TRK_NW*n3 + k);
          auto dn = [&](const float a0, const float a1, const float a2) {
            return TrkTwo{Kokkos::fma(xs, r.a.s, static_cast<float>(TrkNodeAt(w, n3, a0, a1, a2))),
                          Kokkos::fma(xs, r.b.s,
                                      static_cast<float>(TrkNodeAt(w + TRK_NW*n3, n3, a0, a1, a2)))};
          };
          o.di = dn(p[0], p[1], p[2]);
          o.dt = dn(q[0], q[1], q[2]);
          o.dh = dn(0.5f*(p[0] + q[0]), 0.5f*(p[1] + q[1]), 0.5f*(p[2] + q[2]));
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
    unsigned c1_ = 0, c2_ = 0;   // (D.cnt: two counts of 16 bits each)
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
    auto row = [&](const TrkSpan &y) {return (4*static_cast<int64_t>(y.p) + 2*dir)*nh + ah + a;};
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
      Le = Lz = 0.0f;
    };
    auto off = [&]() {return static_cast<float>(X);};
    auto lag = [&]() {return Vm + Vg*off();};
    if constexpr (TD) {
      enter();
    }
    TrkReal Sa, Dp;
    if (kind == 0) {
      const size_t sl = static_cast<size_t>(2*P.l + dir)*n3 + a;
      const TrkCell z = stt(sl);
      Dp = z.chi;
      Sa = z.s;
      if constexpr (TD) {W0 = sr(2*sl); W1 = TWO ? sr(2*sl+1) : 0.0f;
        El = se(3*sl); Le = se(3*sl+1); Lz = se(3*sl+2);}
    } else if (RUNG && kind == 3) {   // (the port's own S: one for all that meet there)
      const TrkEnd z = pn(2*P.l + dir);
      const int k = st_.To(a, z.dk);
      Sa = co(static_cast<int64_t>(pp(z.g))*n3 + k).s;
      Dp = px.D(xi + z.g, k);
      if constexpr (TD) {W0 = px.F(xi + z.g, 0, k); W1 = TWO ? px.F(xi + z.g, 1, k) : 0.0f; El = px.F(xi + z.g, 2, k);}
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
        const TrkReal dT = (GW >= 2*TRK_WALL) ? 2.0*(c.t1 - c.sin) :
                           WALL ? 2.0*(c.sm - c.sin) : c.sout - c.sin;
        if constexpr (GW >= 2*TRK_WALL) {
          Dp = c.xa*(c.sin - (c.t1 - c.sin)/(0.5*c.d*c.f1)) - Sa;
        } else {
          Dp = c.xa*(c.sin - dT/c.d) - Sa;
        }
        if constexpr (TD) {   // (the pasts' the same, and the lag at rest with them)
          const TrkTwo hv = lag();
          // (D.ld: by the first half's own depth)
          const TrkReal dd = (GW >= 2*TRK_WALL) ? c.d*c.f1 : c.d;
          const TrkReal dw = (GW >= 2*TRK_WALL) ? 0.5*c.d*(c.f1 + c.f2) : c.d;
          const TrkTwo cs_ = (GW >= 2*TRK_WALL) ? c.c1 : c.cv;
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
          auto mid = [&](const float u_, const float v_) {
            return (GW >= 2*TRK_WALL) ? 0.5f*(u_ + v_) : u_;
          };
          const TrkReal Ma = W0 + mean(c.xv.a, c.di.a, mid(c.dh.a, c.dg.a), c.dt.a);
          const TrkReal Mb = (TWO && two) ? W1 + mean(c.xv.b, c.di.b, mid(c.dh.b, c.dg.b), c.dt.b) :
                                   TrkReal(0.0);
          const TrkReal ql = now ? TrkReal(0.0) : tq*c.l, ev = TWO ? w0*hv.a + w1*hv.b : TrkReal(hv.a);
          El = loc ? c.cv.b*static_cast<float>(Sa) - static_cast<float>(Dp) : now ? hv.a : static_cast<float>(
            Kokkos::fmax((ql*ev - qr*c.l*(TWO ? w0*Ma + w1*Mb : Ma))/(ql + dw), -(Sa + Dp)));
        }
        if (fresh) {put(b, Sa + Dp + El, Dp + El, Sa);}   // (through the cut face: the cell below's exit)
      }
      if constexpr (GW % TRK_WALL == TRK_CART) {if (cut && beam) {Dp += bm(l,a);}}
      if (cut) {b0(static_cast<size_t>(core(l) - 1)*n3 + a) = TrkCell{Dp + El, Sa};}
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
      TrkReal sx = 0.0;   // (depths, D.ld: what S's shape has in the mean light)
      float Em = 0.0f, eo_ = 0.0f, de = 0.0f;   // (the lag, the one held by the formula's two
                                               // pasts, what the step adds to it)
      const TrkReal D0 = Dp + (Sa - Ta);
      TrkReal d1 = 0.0, p2 = 0.0, h2 = 0.0;   // (the light at the middle less S there; TW: p,
      (void) d1; (void) p2; (void) h2;        // h of half the depth; D.ld: of the second half's,
      TrkReal pa = 0.0, ha = 0.0;             // pa, ha of the first's)
      (void) pa; (void) ha;
      if constexpr (GW >= 2*TRK_WALL) {   // (each half its own depth)
        const TrkReal Tm = c.sm, dh = 0.5*c.d, z = c.xa - 1;   // (Tm: the two halves' mean)
        const TrkReal za = z*Ta, zm = z*Tm, zb = z*Tb;
        const TrkReal g1 = c.xa*(c.t1 - Ta), g2 = c.xa*(Tb - c.t2);
        TrkReal t;
        // (TrkCrossBy's two crossings; r1, r2: their means less the frame's part (xa - 1) S)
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
      } else if constexpr (GW >= TRK_WALL) {   // (S linear in depth over each half: t, p, h are a half's)
        const TrkReal Tm = c.sm, dh = 0.5*c.d;
        TrkReal m1, m2, t;
        TrkGH(ks, dh, t, p, h);
        TrkCrossBy(t, p, h, c.xa, Ta, Tm, D0, d1, m1);
        TrkCrossBy(t, p, h, c.xa, Tm, Tb, d1, dn, m2);
        dm = 0.5*(m1 + m2) + (0.5*Tm - 0.25*(Ta + Tb));
        // (J' (TrkClosure) is the light of the same crossing with its own S flat: what S has
        // over S_c counts by the share a crossing keeps of its own light, 1 in the thick,
        // nothing in the thin.  Whole, J' rose by 1.5 x what an alternating E lacks at the
        // faces of a thin cell: it grew)
        // (1 - (1 - e^-d)/d, by the half's numbers: no two nearly equal ones subtracted)
        const TrkReal kp = dh*(h + 0.5*p*p);
        qs(static_cast<int64_t>(c.e)*n3 + c.k) = c.vx*kp;
        if constexpr (TD) {   // (the whole depth's p and h from the half's, for the lag)
          p2 = p;
          h2 = h;
          p = p2*(1 - 0.25*c.d*p2);
          h = 0.5*h2 + 0.25*p2*p2;
        }
      } else {
        TrkCross(ks, c.d, c.xa, Ta, Tb, D0, dn, dm, p, h);
      }
      const TrkReal mn = Kokkos::fma(TrkReal(0.5), Ta + Tb, dm);
      if constexpr (TD) {
        using Kokkos::fma;
        // the same crossing of the cells as they were: W on to its exit, its mean
        // (few numbers from double to float: each costs as much as several floats' sums)
        const float df = static_cast<float>((GW >= 2*TRK_WALL) ? 0.5*c.d*(c.f1 + c.f2) : c.d),
                    yf = static_cast<float>(c.xa);
        const float pf = static_cast<float>(p), hf = static_cast<float>(h);
        const float af = static_cast<float>(Ta), bf = static_cast<float>(Tb);
        const float tf = fma(-df, pf, 1.0f), gf = yf*(bf - af);
        const float uf = fma(1.0f - yf, af, static_cast<float>(D0));
        TrkTwo W = {W0, W1};
        TrkTwo Wm_;
        if constexpr (TD && GW >= 2*TRK_WALL) {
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
        } else if constexpr (TD && GW >= TRK_WALL) {
          const float d2 = 0.5f*df, ph = static_cast<float>(p2), hh = static_cast<float>(h2);
          const float mf_ = static_cast<float>(c.sm), t2 = fma(-d2, ph, 1.0f);
          const TrkTwo a_ = TrkCrossWas<TWO>(d2, t2, ph, hh, yf, af, mf_, uf, yf*(mf_ - af), c.cv, c.xv,
                                        c.di, c.dh, W);
          const float um = fma(1.0f - yf, mf_, static_cast<float>(d1));
          const TrkTwo b_ = TrkCrossWas<TWO>(d2, t2, ph, hh, yf, mf_, bf, um, yf*(bf - mf_), c.cv, c.xv,
                                        c.dh, c.dt, W);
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
          Em = c.cv.b*static_cast<float>(0.5*(Ta + Tb)) - static_cast<float>(dm);
          de = Em;
          El = c.cv.b*static_cast<float>(Tb) - static_cast<float>(dn);
        } else {
          float ql = fma(qf, c.l, qn);
          // (what enters of the lag: ep and et close its balance, d ep + et = El, by themselves)
          const float ep = El*pf, et = fma(-df, ep, El), M0 = ep + M, o0 = et + X;
          const TrkTwo hv = lag();
          eo_ = TWO ? fma(v1, hv.b - hv.a, hv.a) : hv.a;
          float c0 = fma(qp*c.l, Wm, ql*(ep - eo_));
          bool same = !rest;   // (the formula's own past, nowhere cut at 0)
          const float in = M - Wa + hv.a, old = M - Wb + hv.b;
          // (in nearly every crossing neither past is dark nor much brighter: one question)
          if (TWO && two && !(in >= 0 && old >= 0 && fma(v1, old, v0*in) >= rf*in)) {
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
          if (!(TWO && two)) {c2_ += (c0 > ct) ? 0x10000u : 0u;}
          same = same && (c0 <= ct);
          c0 = Kokkos::fmin(c0, ct);
          const float qi = qm - c0;
          float gm, gx;
          const float Br = rest ? fma(df, M0*hf, o0*pf) : 0.0f;
          // (emptying, TrkCrossTime's, which asks q for what is lit)
          if (rest && c0 <= 0 && Br >= TRK_FMIN) {
            const float w = -c0*TrkInv(Br);
            gm = M0*hf*w;
            gx = o0*pf*w;
          } else {
            TrkCrossTime(df, ql, pf, hf, M0, o0, c0, qi, gm, gx);
          }
          Em = ep + gm;
          // (the same balance as the past's light and what the crossing gains in the step, in
          // light less out light: ep + gm is the difference of two numbers 1/dt times as large
          // as that, and a crossing's own rounded p, h and d make its error every step's alike)
          if (same) {
            de = fma(df, ep - eo_, -fma(qp*c.l, Wm, gx))*TrkInv(df + ql);
            Em = eo_ + de;
          }
          if (!same || Em < -M) {
            Em = Kokkos::fmax(Em, -M);
            de = Em - eo_;
          }
          El = et + gx;
        }
      }
      if constexpr (TD && GW >= 2*TRK_WALL) {   // (the lag's part of the depth's: as L's, above)
        qs(static_cast<int64_t>(c.e)*n3 + c.k) += 0.5*c.yi*((1 - c.f1) + (1 - c.f2))*Em;
      }
      const TrkReal im = mn + Em;
      c1_ += (im < 0);
      TrkReal *v = &q.v(static_cast<int64_t>(c.e)*nq + c.k);   // (TrkStore)
      if constexpr (GW >= 2*TRK_WALL) {v[0] = im - sx;} else {v[0] = im;}
      v += n3 + c.k;
      if constexpr (TD) {
        const float le = c.l*de;   // (its change: from Em it would have lost Em's last digits)
        Le += le;
        Lz = Kokkos::fma(le, off(), Lz);
        // (or where the way ends in it, at the ray cut. Once: lac may be la0, whose stretch is
        // read by every piece that begins in it)
        if (keep && (s == he || (m == 1 && sg(s1).c < cc && sg(he).c < cc))) {
          const TrkSpan y = pq(h1);
          const int64_t r = row(y);
          // (the pasts' own line and what its change adds: a stretch's rounded 1/length would
          // multiply the lag itself by the same number not quite 1 in every step.  The two
          // changes first: the lag, thousands of times them at a short step, is rounded once)
          lac(r) = TWO ? Vm.b + Kokkos::fma(v1 - 1.0f, Vm.b - Vm.a, Le*y.v) : Vm.a + Le*y.v;
          lac(r + nh) = TWO ? Vg.b + Kokkos::fma(v1 - 1.0f, Vg.b - Vg.a, Lz*y.w) :
                              Vg.a + Lz*y.w;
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
      TrkReal Sb = nxt ? cross(c, n) : c.sout;
      TrkEnd z = {-1, 0, 0};
      if constexpr (RUNG) {   // (at a port: its own S)
        if (!nxt) {
          z = pn(2*l + 1 - dir);
          if (z.g >= 0) {Sb = co(static_cast<int64_t>(pp(z.g))*n3 + st_.To(a, z.dk)).s;}
        }
      }
      Dp = dn + (Tb - Sb);
      c1_ += (Sb < 0) ? 0x10000u : 0u;
      v[0] = Dp + El;
      v[1] = Sb;
      if (--m == 0) {
        const size_t sl = static_cast<size_t>(2*l + dir)*n3 + a;
        if (nxt) {
          stt(sl) = TrkCell{Dp, Sb};
          if constexpr (TD) {sr(2*sl) = W0; sr(2*sl+1) = W1;
            se(3*sl) = El; se(3*sl+1) = Le; se(3*sl+2) = Lz;}
        } else if (RUNG && z.g >= 0) {
          const int64_t r = xo + (go ? z.w : z.g);
          px.D(r, a) = Dp;
          if constexpr (TD) {px.F(r, 0, a) = W0; px.F(r, 1, a) = W1; px.F(r, 2, a) = El;}
        } else if (m0 || m1) {
          eo(2*(la + l) + 1 - dir,a) = Sb + Dp;
          if constexpr (TD) {
            eo(2*(la + l) + 1 - dir,n3 + a) = W0;
            eo(2*(la + l) + 1 - dir,2*n3 + a) = W1;
            eo(2*(la + l) + 1 - dir,3*n3 + a) = El;
          }
        }
        break;
      }
      Sa = Sb;
      if constexpr (TD) {X += 2*st*n.j;}
      c = n;
      s = s1;
    }
    // (whole numbers: any order of the sums gives the same bits)
    for (int i = 0; i < 4; ++i) {
      const unsigned x = (((i < 2) ? c1_ : c2_) >> (16*(i % 2))) & 0xffff;
      if (x > 0) {Kokkos::atomic_add(&cnt(t % TrkData::NCNT,i), static_cast<Real>(x));}
    }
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
  static const W w[12] = {
    &R::TrkWalk<G, false, false, false, false>, &R::TrkWalk<G, false, true, false, false>,
    &R::TrkWalk<G, false, true, false, true>, &R::TrkWalk<G, true, false, false, false>,
    &R::TrkWalk<G, true, true, false, false>, &R::TrkWalk<G, true, true, false, true>,
    &R::TrkWalk<G, false, false, true, false>, &R::TrkWalk<G, false, true, true, false>,
    &R::TrkWalk<G, false, true, true, true>, &R::TrkWalk<G, true, false, true, false>,
    &R::TrkWalk<G, true, true, true, false>, &R::TrkWalk<G, true, true, true, true>};
  constexpr int GW = G + TRK_WALL;
  static const W s[12] = {
    &R::TrkWalk<GW, false, false, false, false>, &R::TrkWalk<GW, false, true, false, false>,
    &R::TrkWalk<GW, false, true, false, true>, &R::TrkWalk<GW, true, false, false, false>,
    &R::TrkWalk<GW, true, true, false, false>, &R::TrkWalk<GW, true, true, false, true>,
    &R::TrkWalk<GW, false, false, true, false>, &R::TrkWalk<GW, false, true, true, false>,
    &R::TrkWalk<GW, false, true, true, true>, &R::TrkWalk<GW, true, false, true, false>,
    &R::TrkWalk<GW, true, true, true, false>, &R::TrkWalk<GW, true, true, true, true>};
  constexpr int GL = G + 2*TRK_WALL;
  static const W l[12] = {
    &R::TrkWalk<GL, false, false, false, false>, &R::TrkWalk<GL, false, true, false, false>,
    &R::TrkWalk<GL, false, true, false, true>, &R::TrkWalk<GL, true, false, false, false>,
    &R::TrkWalk<GL, true, true, false, false>, &R::TrkWalk<GL, true, true, false, true>,
    &R::TrkWalk<GL, false, false, true, false>, &R::TrkWalk<GL, false, true, true, false>,
    &R::TrkWalk<GL, false, true, true, true>, &R::TrkWalk<GL, true, false, true, false>,
    &R::TrkWalk<GL, true, true, true, false>, &R::TrkWalk<GL, true, true, true, true>};
  const int k = 6*(D.rn.n > 0) + 3*dop + (td ? 1 + (D.wv != 0.0 || D.loc) : 0);
  (this->*(D.ld ? l : D.wall ? s : w)[k])(D, ib, first);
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
//! \fn void RadiationVet::TrkBook
//! \brief batch ib's cells: their crossings in the order of the places (no atomics); top: the
//! light entering through the outer face (its exits hold the net light); into us[lv].  A cell
//! is written by its inward batch and added to by its outward one, a face the same way: so
//! the sums do not see where batches end.  sides: the faces too

template <int GW>
void RadiationVet::TrkBook(TrkData &D, const int ib, const Real top, const int lv,
                           const bool sides) {
  constexpr int G = GW % TRK_WALL;
  constexpr bool WALL = (GW >= TRK_WALL);
  if constexpr (GW < TRK_WALL) {
    if (D.wall) {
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
  auto qs = D.qs;   // (ray_trk_wall)
  auto tn = D.tn;
  // (TrkAtPlace, in every walk: uniform light's moments, D.iso, are made without the walls)
  const bool nl = (GW % TRK_WALL != TRK_CART);
  // (TW: every crossing's light with its own S flat, by the share it keeps of its own
  // light (depths, D.ld: the walk has done it, what is left in qs is the depth's part, which J' alone
  // takes), and one centred light for J', K, H and C1.  Of a direction's light the gas emits the
  // share a = 1 - (1 - e^-t)/t within the cell's own chord through its centre, t = chi_l V/
  // max(A_f |n.n_f|): that much has S's slope, i loses a sl.  Linear in the light and in S; both
  // ways of a line lose the same, so H stays S's own difference.  (By the crossing's own depth
  // instead a short one through a corner keeps its neighbour's light at its place: E/J 2e-5 off
  // in a linear S; by min(i, S)/max(i, S) star light as bright as S is moved: vacuum J .0032
  // for .0012.  K/J read raw held S's slope times the few lines' places and directions, C1 the
  // slope itself as a distance from thermal light.  The same share of the depth's part of J'
  // (D.ld, X): the depth between two centres is that of light that diffuses, light that
  // crosses a thin cell from elsewhere is there whole, whatever its neighbours' kappa)
  const bool cm = (GW >= TRK_WALL);
  const TrkSer ks;
  auto ar = D.ar;
  const bool own = cm && !D.ld;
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
    TrkReal va[la+1] = {};   // (WALL: the crossing's mean S less the cell's)
    (void) va;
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
        vx = 0.5*fma(g.x[2], x.g[2], fma(g.x[1], x.g[1], g.x[0]*static_cast<Real>(x.g[0])));
      }
      for (int m = 0; m < la; ++m) {ia[m] = ia[m+1]; xa[m] = xa[m+1];}
      const Real L = g.wl*wv, n0 = g.n[0], n1_ = g.n[1], n2 = g.n[2];
      // (g0: the way's frame shift; y0 = 1/g0^4: S of the cell's frame seen from here)
      const Real g0 = 1.0 - fma(n2, x.b[2], fma(n1_, x.b[1], n0*x.b[0]));
      const Real r0 = TrkInv(g0*g0), y0 = r0*r0;
      if (own) {
        i0 -= vx*y0;
        vx = 0.0;
      }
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
    for (unsigned e = off(ob + 6*static_cast<size_t>(c) + f); e < e1; ++e) {
      const TrkExit v = q.X(e - eb, k);
      const TrkRec g = rec(e);
      const TrkReal lw_ = rec.W(e);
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
