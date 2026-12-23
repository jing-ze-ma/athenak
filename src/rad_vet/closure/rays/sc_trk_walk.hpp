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

// sqrt(x) in the same way, x > 0
KOKKOS_INLINE_FUNCTION
TrkReal TrkSqrt(const TrkReal x) {
#if defined(__CUDA_ARCH__) && !defined(VET_TRK_FLOAT)
  double r;
  asm("rsqrt.approx.ftz.f64 %0, %1;" : "=d"(r) : "d"(x));
  const double g = x*r, h = 0.5*r, e = Kokkos::fma(-g, h, 0.5);
  const double y = Kokkos::fma(g, e, g), k = Kokkos::fma(h, e, h);
  return Kokkos::fma(Kokkos::fma(-y, y, x), k, y);
#else
  return Kokkos::sqrt(x);
#endif
}

// of a depth d: t = e^-d, p = (1 - t)/d and h = (1 - p)/d.  d < .1: the series of h alone
// (no exponential, no division), 1 - t = d p
KOKKOS_INLINE_FUNCTION
void TrkGH(const TrkReal d, TrkReal &t, TrkReal &p, TrkReal &h) {
  using Kokkos::fma;
  if (d < TrkReal(0.1)) {
    h = fma(-d, TrkReal(1.0/362880), TrkReal(1.0/40320));
    h = fma(-d, h, TrkReal(1.0/5040));
    h = fma(-d, h, TrkReal(1.0/720));
    h = fma(-d, h, TrkReal(1.0/120));
    h = fma(-d, h, TrkReal(1.0/24));
    h = fma(-d, h, TrkReal(1.0/6));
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

// a crossing of depth d, source y S (S linear, Sa to Sb), entered with I - Sa = D: the
// exit's I - Sb and the mean I - (Sa + Sb)/2
KOKKOS_INLINE_FUNCTION
void TrkCross(const TrkReal d, const TrkReal y, const TrkReal Sa, const TrkReal Sb,
              const TrkReal D, TrkReal &out, TrkReal &mean, TrkReal &p, TrkReal &h) {
  TrkReal t;
  TrkGH(d, t, p, h);
  const TrkReal za = (y - 1)*Sa, zb = (y - 1)*Sb, dT = y*(Sb - Sa), u = D - za;
  out = Kokkos::fma(u, t, Kokkos::fma(-dT, p, zb));
  mean = Kokkos::fma(u, p, Kokkos::fma(-dT, h, TrkReal(0.5)*(za + zb)));
}

KOKKOS_INLINE_FUNCTION
void TrkCross(const TrkReal d, const TrkReal y, const TrkReal Sa, const TrkReal Sb,
              const TrkReal D, TrkReal &out, TrkReal &mean) {
  TrkReal p, h;
  TrkCross(d, y, Sa, Sb, D, out, mean, p, h);
}

// the old light's share R of the light M between two held crossings.  Beyond 2 (the light
// falls by more than half in the step: first order in time anyway, TrkOldMix) no more than H,
// the larger old light of the two, asks: else M would grow by its own old light
KOKKOS_INLINE_FUNCTION
TrkReal TrkShare(const TrkReal R, const TrkReal H, const TrkReal M) {
  if (R <= 2) {return R;}
  return (R*M <= H) ? R : ((H > 2*M) ? H*TrkInv(M) : TrkReal(2.0));
}

// the same with the time term, ql = its depth, Io + R M the old mean, M the static one
// (ray_trk_old = 1; TrkWalk)
KOKKOS_INLINE_FUNCTION
void TrkCrossOld(const TrkReal d, const TrkReal ql, const TrkReal y, const TrkReal Sa,
                 const TrkReal Sb, const TrkReal D, const TrkReal Io_, const TrkReal R,
                 const TrkReal H, TrkReal &out, TrkReal &mean) {
  TrkReal o0, m0, o1, m1, p, h;
  TrkCross(d, y, Sa, Sb, D, o0, m0);
  const TrkReal d1 = d + ql, w = ql/d1;
  TrkCross(d1, y*d/d1, Sa, Sb, D, o1, m1, p, h);
  const TrkReal M = TrkReal(0.5)*(Sa + Sb) + m0;
  const TrkReal Io = Io_ + TrkShare(R, H, M)*Kokkos::fmax(M, TrkReal(0.0));
  const TrkReal in = 1/(Kokkos::fabs(Io) + Kokkos::fabs(M) + TrkReal(1e-35));
  const TrkReal u = Io*in, v = M*in, df = (Io - M)*in, k = 1/(u*u + v*v + TrkReal(1e-30));
  const TrkReal a1 = df*(u + v)*k, bt = Io*df*df*k;
  out = o0 + a1*(o0 - o1) + bt*w*d1*p;
  mean = m0 + a1*(m0 - m1) + bt*w*d1*h;
}

// the same with the time term q (Io - <I>), ql = its depth, Io the old mean (ray_trk_old = 3).
// M, o: the static mean and exit light for what enters now.  A change that enters slowly
// reaches the exit after the whole crossing, the mean after half of it: the exit's change is
// P times the mean's, P = p/h (p = (1 - e^-d)/d, h = (1 - p)/d): 2 in a vacuum, 1 where
// thick.  With x = mean/M (rho = o/M):
//   filling (Io < M): exit = o ((2 - P) x + (P - 1) x^2), >= 0, 0 in an empty crossing;
//   emptying: exit = o + P rho (mean - M);  one value and slope at x = 1.
// The crossing's balance, (d + ql) mean + exit = d M + o + ql Io, gives x.  Settled: x = 1,
// the static light for any dt; the closure holds no dt (the order in time is the steps').
// Io < 0 (sdirk2's second stage where light fell): the filling's line without its square.
// Sharper fronts than form 1 and the box of a constant exit ratio (kernel: trk_ver frontx,
// stab).  Io >= 0 as TrkWalk hands it over.
// As coded: the balance times M h, so no quotient is made before the last one.  With
// b = (d + ql) M h + o p, a = o (p - h), c = ql (M - Io) h the change z = 1 - x is
// 2 c/(b + r), r = sqrt(b^2 - 4 a c) filling and r = b emptying (its line); from z = 1/2 on
// x itself, 2 C/(B + r) with B = b - 2 a, C = (d M + o + ql Io) h and the same r.
// Between held crossings (TrkWalk) the old light is a share R of the new mean itself, not a
// number: the time term is ql (1 - R) <I>, so a depth ql (1 - R) without old light where
// light rises, and where it falls the same source from M, explicit (an implicit one has a
// pole).  R M in place of R <I> would take dI/dt wrong by its share ql/2 whatever dt is.
// Both ways: ql <I> - ql Io = qb <I> + (qc - qb) M - qi, held: qb = qc = ql, qi = ql Io; else
// qc = ql (1 - R), qb = max(qc, 0), qi = 0
KOKKOS_INLINE_FUNCTION
void TrkCrossFill(const TrkReal d, const TrkReal ql, const TrkReal y, const TrkReal Sa,
                 const TrkReal Sb, const TrkReal D, const TrkReal Io, const TrkReal R,
                 const TrkReal H, const bool held, TrkReal &out, TrkReal &mean) {
  TrkReal p, h;
  TrkCross(d, y, Sa, Sb, D, out, mean, p, h);
  const TrkReal Sm = TrkReal(0.5)*(Sa + Sb), M0 = Sm + mean, o0 = Sb + out;
  const bool lit = M0 > TrkReal(1.0e-10)*Kokkos::fabs(Io) + TrkReal(1.0e-35) && o0 > 0;
  const TrkReal qc = held ? ql : ql*(1 - TrkShare(R, H, M0));
  const TrkReal qb = Kokkos::fmax(qc, TrkReal(0.0)), qi = ql*Io;
  const TrkReal c0 = Kokkos::fma(qc, M0, -qi);
  const bool fill = lit && c0 > 0;
  const TrkReal M = lit ? M0 : TrkReal(1.0), o = lit ? o0 : TrkReal(1.0);
  const TrkReal op = o*p, e = (d + qb)*(M*h), b = e + op, c = h*c0;
  const TrkReal a = fill ? Kokkos::fma(-o, h, op) : TrkReal(0.0), c4 = 4*c;
  // (never below round-off of b^2)
  const TrkReal b2 = b*b;
  const TrkReal r = fill ? TrkSqrt(Kokkos::fmax(Kokkos::fma(-a, c4, b2),
                                                TrkReal(1.0e-32)*b2)) : b;
  const TrkReal q = b + r;
  if (!fill || c4 < q) {
    const TrkReal i = TrkInv(q*h), z = 2*c*h*i;
    mean = Kokkos::fma(-M, z, mean);
    out = Kokkos::fma(-z*(q*i), Kokkos::fma(-a, z, op), out);
    return;
  }
  const TrkReal B = Kokkos::fma(TrkReal(-2.0), a, b), C = (d*M + o + qi)*h;
  const TrkReal k = (C > 0) ? B + r : 2*B, i = TrkInv(k*h), x = 2*C*h*i;
  mean = Kokkos::fma(M, x, -Sm);
  out = x*(op - 2*a + ((C > 0) ? a*x : TrkReal(0.0)))*(k*i) - Sb;
}

// the old light of a crossing and its rate (file head of TrkWalk: th) from the two held
// lights, I^n = in and x = old: V = v0 x + v1 I^n.  With i0 = r I^n and W = max(V, 0) both
// quotients are one: q Io/q_2 = (i0^2 - W i0 + W^2)/i0, q/q_2 = (r i0 + (1 - r) W)/i0
KOKKOS_INLINE_FUNCTION
void TrkOldMix(const TrkReal old, const TrkReal in, const TrkReal v0, const TrkReal v1,
               const TrkReal rb, const bool mix, TrkReal &io, TrkReal &ql, int &fl) {
  io = old;
  if (!mix) {return;}
  const TrkReal i0 = rb*in, V = Kokkos::fma(v0, old, v1*in);
  io = V;
  if (V < 0) {fl = 2;}
  if (V < i0) {
    const TrkReal W = Kokkos::fmax(V, TrkReal(0.0)), X = rb*i0 + (1 - rb)*W, z = i0*X;
    const bool ok = (z > 0);   // (no light at t^n: Io = 0)
    const TrkReal i = TrkInv(ok ? z : TrkReal(1.0));
    io = ok ? (i0*(i0 - W) + W*W)*i0*i : TrkReal(0.0);
    ql *= ok ? X*X*i : rb;
    fl |= 1;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkWalk
//! \brief batch ib's pieces of lines: the light of every crossing into the store, by place
//! and the cell's lane, and its mean into trk_cur (the time term's next old light) where that
//! is held (TrkPts).  Where a piece ends its way's D and Sx stay in TrkData::st, so the light
//! does not see the batches

//! Between two held crossings I^n is r M: M the static light of the crossing for what enters
//! it, r = I^n/I^{n+1} at the held one behind, going on to the next one with the change of
//! I^{n-1}/I^n between the two, which is known ahead, times om, the change of the light in
//! this step over that in the last (or, SDIRK2's second stage, in the part to stage 1).  A
//! crossing's r M is off by the light's change while it runs from the held one, squared: one
//! order in time beyond the step's.  Settled light has r = 1 everywhere: exact, whatever is
//! held.  R, F: Io and q of the light I^n = M (TrkOldMix), linear between the two as r is;
//! H the larger Io of the two (TrkShare)
//! Old light: q, Io of the step's second-order formula, V of I^n and I^{n-1} (or of the
//! stages), mixed with backward Euler's, I^n, crossing by crossing: V < 0 where the light
//! falls more than 4 x in a step.  With r = q_be/q_2, th = min(1, V/(r I^n)) >= 0:
//! q = q_2 (r + (1 - r) th), q Io = q_2 ((1 - th) r I^n + th V) >= 0; th = 1 (second order)
//! while the light keeps half of itself.  A line's time term shapes the closure alone (the
//! row has its own), so its energy balance does not see th.  D.nneg[2] counts th < 1.
//! The time term of a crossing: TrkCrossFill, or (ray_trk_old = 1, first order in time)
//! TrkCrossOld: Io(s) = al Is(s) + bt with the stored mean Io, Is the static light of the crossing for what enters it now, M its
//! mean.  al = 2 r^2/(1 + r^2), r = Io/M: al, bt >= 0 for Io >= 0, and Io = M gives I =
//! Is: the settled light does not depend on dt.  (Io put back flat decays as
//! exp(-(chi + q) s), a settled state of its own for every dt.)  I = Is + (al - 1)(Is - Ia)
//! + bt W, Ia the light of depth d + ql without old light, W the answer to a unit Io

template <int G, bool DOP, bool TD, bool KEEP>
void RadiationVet::TrkWalk(TrkData &D, const int ib, const bool first) {
  const int n3 = D.n3;
  const TrkStep<G> st_ = TrkLaneStep<G>(D);
  const int nh = D.nh, ah = D.ah;   // (its place in a row of held light: the last)
  const TrkRange R = D.rg[ib];
  const unsigned eb = R.e0;
  const int p0 = R.p0;
  auto pc = D.pc;
  auto stt = D.st;
  auto sg = D.sg;
  auto s0 = D.s0;
  auto core = D.core;
  auto cs = D.cs;
  auto gd = D.gd;
  auto be = D.be;
  const TrkStore q = {D.q, n3};
  auto b0 = D.b0;
  const int form = trk_old;
  const int w0 = D.w0, w1 = D.w1;   // (TrkStatic)
  const TrkKept in0 = TrkKeep(trk_s2 ? vgd_tdp : vgd_tds);   // (I^n beside x, TrkTdVec)
  auto pts = D.pt.s, ptx = D.pt.x;
  auto sr = D.sr;
  const TrkReal xu = D.xu;
  const int cc = D.hs[std::min(D.ic, D.n1)].c0;   // (held crossings below the ray cut: none)
  const bool mix = trk_s2;
  const TrkReal v0 = trk_b[0], v1 = trk_b[1];
  // (BDF2, b = -v0, w the steps' ratio, b = w w/(1 + 2 w): w; else -1/g)
  const TrkReal om = !mix ? 0.0 : ((v0 < 0) ? -v0 + std::sqrt(v0*v0 - v0) : -(1 + v0));
  const bool m0 = D.mir[0], m1 = D.mir[1], mf = first;
  auto eo = D.eo, ei = D.ei;
  const int la = D.lr[D.me];   // (the ends are of all lines)
  const TrkReal rb = trk_s2 ? 1.0/(c_light*pmy_pack->pmesh->dt*vgd_tdq) : 1.0;
  const TrkKept old = TrkKeep(vgd_tds), cur = TrkKeep(trk_cur);
  // (q < 0: the moments of I^n itself, the limit q -> infinity)
  const TrkReal tq = (vgd_tdq < 0.0) ? 1.0e30 : vgd_tdq;
  const bool now = (vgd_tdq < 0.0);   // (r = 1: between held crossings its static light)
  const TrkReal top = ((ibc_x1max == VET_IBC_MARSHAK) ? iebath_x1max : 0.0);
  const bool emi = VetBcEmit();
  const TrkReal bot = VetBathLo();
  Real n0 = 0.0, nx = 0.0, nb = 0.0, nn = 0.0;
  Kokkos::parallel_reduce("trk_walk", Kokkos::RangePolicy<DevExeSpace>(0, (R.p1 - p0)*n3),
  KOKKOS_LAMBDA(const int t, Real &ng, Real &ns, Real &nt, Real &nv) {
    (void) v0; (void) v1; (void) in0; (void) rb; (void) mix; (void) form; (void) cur; (void) ei;
    (void) w0; (void) w1; (void) pts; (void) ptx; (void) sr; (void) xu; (void) cc; (void) om; (void) now;
    (void) nh; (void) ah;
    (void) be; (void) old; (void) tq;   // (captured outside the constexpr branches)
    const TrkPiece P = pc(p0 + t/n3);
    const int l = P.l, a = t % n3, dir = P.f & 1, kind = P.f >> 1;
    const int st = dir ? -1 : 1, e1 = dir ? s0(l) - 1 : s0(l+1);
    // a crossing: optical depth d, its time term's ql and old light, T = xa Sx; Sx at its
    // two ends from the cell's S and slopes
    struct Cr {TrkReal d, ql, xa, io, r, chi, sin, sout; int fl; unsigned e; int k, x;};
    // (its old light io + r M; fl: 1 first order, 2 Io < 0; e, k: its place and the cell's
    // lane; x: its length in TrkPts' units)
    auto get = [&](const int s) {
      const TrkSeg g = sg(s);
      const int k = st_.To(a, g.dk);
      const unsigned c = static_cast<unsigned>(g.c)*n3 + k;
      const TrkCell x = cs(c);
      const TrkSlope gs = gd(c);
      Cr o;
      o.e = (dir ? g.e1 : g.e0) - eb;
      o.k = k;
      o.chi = x.chi;
      TrkReal cl = x.chi;
      o.xa = 1.0;
      if constexpr (DOP) {
        const TrkVec b = be(c);
        const TrkReal u = Kokkos::fma(static_cast<TrkReal>(g.n[2]), b.c, Kokkos::fma(
          static_cast<TrkReal>(g.n[1]), b.b, static_cast<TrkReal>(g.n[0])*b.a));
        const TrkReal gm = Kokkos::fma(dir ? u : -u, b.d, b.d);
        const TrkReal i2 = TrkInv(gm*gm);
        cl *= gm;
        o.xa = i2*i2;
      }
      o.ql = o.io = o.r = 0.0;
      o.fl = o.x = 0;
      if constexpr (TD) {
        o.ql = tq*g.len;
        o.x = TrkLen(g.len, xu);
      }
      o.d = cl*g.len;
      // (no index found at run time: it would put the segment on the stack)
      const TrkReal s0_ = Kokkos::fma(static_cast<TrkReal>(g.xi[2]), gs.c, Kokkos::fma(
        static_cast<TrkReal>(g.xi[1]), gs.b, Kokkos::fma(static_cast<TrkReal>(g.xi[0]), gs.a,
                                                        x.s)));
      const TrkReal s1_ = Kokkos::fma(static_cast<TrkReal>(g.xi[5]), gs.c, Kokkos::fma(
        static_cast<TrkReal>(g.xi[4]), gs.b, Kokkos::fma(static_cast<TrkReal>(g.xi[3]), gs.a,
                                                        x.s)));
      o.sin = dir ? s1_ : s0_;
      o.sout = dir ? s0_ : s1_;
      return o;
    };
    // Sx between two crossings, one value for both and both ways: the reference the stored
    // exits are taken from
    auto cross = [&](const Cr &x, const Cr &y) {
      return Kokkos::fma(x.chi, x.sout, y.chi*y.sin)*TrkInv(x.chi + y.chi);
    };
    int m1_ = 0, m2_ = 0, m3_ = 0, m4_ = 0;   // (a reducer's own number sits in shared memory)
    auto put = [&](const Cr &c, const TrkReal i, const TrkReal d, const TrkReal sx) {
      TrkReal *v = &q.v(static_cast<int64_t>(c.e)*(3*n3) + c.k);   // (TrkStore)
      v[0] = i;
      v[n3 + c.k] = d;
      v[n3 + c.k + 1] = sx;
    };
    int s = P.s;
    Cr c = get(s);
    // the held crossing ahead: hk, its segment hs (-1: none before the way or the lines'
    // walked part ends); R, F at the one behind and their slopes, w (units) from it to s
    int hk = P.h, hs = -1, w = 0;
    TrkReal R0 = 0.0, dR = 0.0, F0 = 1.0, dF = 0.0, H = 0.0;
    const size_t sl = static_cast<size_t>(2*l + dir)*n3 + a;
    auto row = [&](const int k) {return static_cast<int64_t>(2*k + dir)*nh + ah + a;};
    auto look = [&]() {hs = pts(hk); if (sg(hs).c < cc) {hs = -1;}};
    if constexpr (TD || KEEP) {look();}
    // of held light: y = I^{n-1}/I^n (or the stage's), R and F of I^n = 1
    auto unit = [&](const int64_t h, TrkReal &y, TrkReal &g, TrkReal &f) {
      const TrkReal in = static_cast<Real>(in0.p[h]);
      y = 1.0; g = 1.0; f = 1.0;
      if (mix) {
        const TrkReal od = static_cast<Real>(old.p[h]);
        if (in > 0) {y = od*TrkInv(in);}
        int fl = 0;
        TrkOldMix(y, TrkReal(1.0), v0, v1, rb, mix, g, f, fl);
        g = Kokkos::fmax(g, TrkReal(0.0));
      }
      return in*g;
    };
    // from the held crossing k on, r there: to the one ahead
    auto from = [&](const int k, const TrkReal r) {
      TrkReal y, g, f;
      H = unit(row(k), y, g, f);
      R0 = r*g; F0 = f;
      dR = dF = 0.0;
      if (hs >= 0) {
        TrkReal z, u, v;
        H = Kokkos::fmax(H, unit(row(hk), z, u, v));
        const TrkReal i = TrkInv(static_cast<TrkReal>(Kokkos::abs(ptx(hk) - ptx(k))));
        dR = (Kokkos::fmax(Kokkos::fma(om, z - y, r), TrkReal(0.0))*u - R0)*i;
        dF = (v - F0)*i;
      }
    };
    // the old light of crossing x at s (w): held, or between two
    auto past = [&](Cr &x) {
      if (s == hs) {
        const int64_t h = row(hk);
        TrkReal in = 0.0;
        if (mix) {in = static_cast<TrkReal>(static_cast<Real>(in0.p[h]));}
        x.r = 0.0;
        TrkOldMix(static_cast<TrkReal>(static_cast<Real>(old.p[h])), in, v0, v1, rb, mix,
                  x.io, x.ql, x.fl);
      } else {
        const TrkReal u = w;
        x.r = Kokkos::fma(dR, u, R0);
        x.ql *= Kokkos::fma(dF, u, F0);
      }
    };
    if constexpr (TD) {
      // (the held one behind, where the way has one so far)
      const int k = hk - st;
      if (kind == 0 && sg(pts(k)).c >= cc) {
        w = Kokkos::abs(P.x - ptx(k));
        from(k, sr(sl));
      } else if (hs >= 0 && hs != s) {
        TrkReal y, g;
        H = unit(row(hk), y, g, F0);
        R0 = Kokkos::fmax(Kokkos::fma(om, y - 1, TrkReal(1.0)), TrkReal(0.0))*g;
      } else {
        R0 = 1.0;
      }
      past(c);
    }
    TrkReal Sa, Dp;
    if (kind == 0) {
      const TrkCell z = stt(sl);
      Dp = z.chi;
      Sa = z.s;
    } else {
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
      }
      // fresh, or from the mesh's inner face: the line starts with the diffusion
      // intensity S - n.grad S/chi of its first cell (its S and old light)
      if (fresh || (cut && !emi && !m0)) {
        // (the cell's own linear S, as the crossing below: the faces' S holds the jump
        // to the cell before, which over a clipped corner's depth is no slope)
        Dp = c.xa*(c.sin - (c.sout - c.sin)/c.d) - Sa;
        if constexpr (TD) {   // (and its lag behind a changing source)
          const TrkReal M = Sa + Dp + TrkReal(0.5)*c.xa*(c.sout - c.sin);
          Dp += c.ql/(c.d + c.ql)*(c.io + c.r*M - M);
        }
        if (fresh) {put(b, Sa + Dp, Dp, Sa);}   // (through the cut face: the cell below's exit)
      }
      if (cut) {b0(static_cast<size_t>(l)*n3 + a) = TrkCell{Dp, Sa};}
    }
    for (int m = P.n; ; ) {
      const int s1 = s + st;
      const bool nxt = (s1 != e1);
      Cr n;
      if (nxt) {n = get(s1);}
      const TrkReal Sb = nxt ? cross(c, n) : c.sout;
      if constexpr (TD) {
        m3_ += c.fl & 1;
        m4_ += (c.fl >> 1) & 1;
      }
      // the source: the cell's own linear S at every depth (Sa, Sb are only the
      // reference)
      const TrkReal Ta = c.sin, Tb = c.sout;
      TrkReal dn, dm;   // (the exit's I - Sb, <I> - <Sx>)
      if constexpr (TD) {
        if (form == 1) {
          TrkCrossOld(c.d, c.ql, c.xa, Ta, Tb, Dp + (Sa - Ta), c.io, c.r, H, dn, dm);
        } else {
          TrkCrossFill(c.d, c.ql, c.xa, Ta, Tb, Dp + (Sa - Ta), c.io, c.r, H, s == hs, dn,
                       dm);
        }
      } else {
        TrkCross(c.d, c.xa, Ta, Tb, Dp + (Sa - Ta), dn, dm);
      }
      const TrkReal im = Kokkos::fma(TrkReal(0.5), Ta + Tb, dm);
      Dp = dn + (Tb - Sb);
      if (im < 0) {++m1_;}
      if (Sb < 0) {++m2_;}
      if constexpr (TD || KEEP) {
        if (s == hs) {
          const int k = hk;
          if constexpr (KEEP) {
            bool keep = true;
            if constexpr (!TD) {const int gc = sg(s).c; keep = (gc >= w0 && gc < w1);}
            if (keep) {cur.p[row(k)] = static_cast<Real>(im);}
          }
          hs = -1;
          if (nxt) {hk += st; look();}
          if constexpr (TD) {
            const TrkReal in = static_cast<Real>(in0.p[row(k)]);
            const TrkReal r = (im > 0 && !now) ? in*TrkInv(im) : TrkReal(1.0);
            sr(sl) = r;
            w = 0;
            from(k, r);
          }
        }
      }
      put(c, im, Dp, Sb);
      if (--m == 0) {
        if (nxt) {
          stt(sl) = TrkCell{Dp, Sb};
        } else if (m0 || m1) {
          eo(2*(la + l) + 1 - dir,a) = Sb + Dp;
        }
        break;
      }
      Sa = Sb;
      if constexpr (TD) {w += c.x + n.x;}
      c = n;
      s = s1;
      if constexpr (TD) {past(c);}
    }
    ng += m1_;
    ns += m2_;
    nt += m3_;
    nv += m4_;
  }, Kokkos::Sum<Real>(n0), Kokkos::Sum<Real>(nx), Kokkos::Sum<Real>(nb),
     Kokkos::Sum<Real>(nn));
  D.nneg[0] += n0;
  D.nneg[2] += nb;
  D.nneg[3] += nn;
  D.nneg[1] += nx;
}

// the walk's kernels: with the frame shifts, the old light, the new light written; what a
// kernel does not do costs it no registers
template <int G>
void RadiationVet::TrkWalkAs(TrkData &D, const bool dop, const bool td, const int ib,
                             const bool first) {
  if (D.rg[ib].p1 == D.rg[ib].p0) {return;}
  using W = void (RadiationVet::*)(TrkData &, const int, const bool);
  using R = RadiationVet;
  static const W w[8] = {&R::TrkWalk<G, false, false, false>, &R::TrkWalk<G, false, false, true>,
                         &R::TrkWalk<G, false, true, false>, &R::TrkWalk<G, false, true, true>,
                         &R::TrkWalk<G, true, false, false>, &R::TrkWalk<G, true, false, true>,
                         &R::TrkWalk<G, true, true, false>, &R::TrkWalk<G, true, true, true>};
  (this->*w[4*dop + 2*td + D.wr])(D, ib, first);
}

// a place's crossing (all lanes have the same)
template <int G> struct TrkRows {
  DvceArray1D<TrkRec> rc;
  DvceArray1D<unsigned> sx;
  DvceArray1D<TrkSeg> sg;
  DvceArray1D<TrkReal> lw;
  KOKKOS_INLINE_FUNCTION TrkRec operator()(const unsigned e) const {
    if constexpr (TrkStep<G>::rec) {
      return rc(e);
    } else {
      const unsigned y = sx(e);
      const TrkSeg g = sg(y/2);
      const float z = (y & 1u) ? -1.0f : 1.0f;
      return {lw(g.l), g.len, {z*g.n[0], z*g.n[1], z*g.n[2]},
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

template <int G>
void RadiationVet::TrkBook(TrkData &D, const int ib, const Real top, const int lv,
                           const bool sides) {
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
  auto cs = D.cs;
  auto be = D.be;
  auto gd = D.gd;
  const bool dop = D.iso.is_allocated() && ScDop(), add = (R.go == 1);
  const size_t ob = 6*static_cast<size_t>(nc)*(2*R.f + R.go);
  const unsigned eb = R.e0;
  const TrkReal tp = top;
  const int ic = D.ic;
  const int64_t t0 = static_cast<int64_t>(D.hs[R.i0].c0)*n3;
  const int64_t t1 = static_cast<int64_t>(D.hs[R.i1].c0)*n3;
  const int64_t tm = std::max(t0, static_cast<int64_t>(D.hs[std::min(ic, n1)].c0)*n3);
  const St st = TrkLaneStep<G>(D);
  const bool one = (D.kd == 0);   // (its tallies lie by slot, slot after slot)
  const TrkRows<G> rec = {D.rc, D.sx, D.sg, D.lw};
  // two slim kernels, the moments and the faces: one of both needs 154 registers a thread
  // and leaves 3 warps of 16 to wait for the memory (ncu)
  auto ne = D.ne;
  Kokkos::parallel_for("trk_book", Kokkos::RangePolicy<DevExeSpace>(tm, std::max(t1, tm)),
  KOKKOS_LAMBDA(const int t) {
    (void) ne;
    const int c = t/n3, k = t % n3;   // (the slot, the lane)
    const TrkSlt pl = ce.sl(c);
    const size_t oc = ob + 6*static_cast<size_t>(c);
    unsigned e = off(oc);
    const unsigned e1 = off(oc + 6);
    if (add && e == e1) {return;}
    const auto fma = [](const Real x, const Real y, const Real z) {return Kokkos::fma(x, y, z);};
    const TrkCell x = cs(t);
    TrkVec b = {0.0, 0.0, 0.0, 1.0};
    if (dop) {b = be(t);}
    const TrkSlope gs = gd(t);
    TrkReal cn = 0.0, sn = 1.0;   // (cs: the eta normal in the cell's frame)
    if constexpr (G == TRK_CS) {cn = ne(0,pl.o); sn = ne(1,pl.o);}
    const Real wv = w0*iv(c);
    Real J = 0.0, C1 = 0.0, X = 0.0, K1 = 0.0, K2 = 0.0, K5 = 0.0;
    Real hp0 = 0.0, hp1 = 0.0, hp2 = 0.0, hm0 = 0.0, hm1 = 0.0, hm2 = 0.0;
    Real m0 = 0.0, m1 = 0.0, m2 = 0.0, p0 = 0.0, p1 = 0.0, p2 = 0.0, p3 = 0.0, p4 = 0.0,
         p5 = 0.0, p6 = 0.0, p7 = 0.0, p8 = 0.0;
    for (; e < e1; ++e) {
      const Real i0 = q.I(e - eb, k);
      const TrkRec g = rec(e);
      const Real L = g.lw*g.len*wv, n0 = g.n[0], n1_ = g.n[1], n2 = g.n[2];
      const Real a0 = L*i0;
      const Real t0 = n0*n0, t1 = n1_*n1_, t2 = n2*n2, t3 = n0*n1_, t4 = n0*n2, t5 = n1_*n2;
      J += a0;
      K1 = fma(a0, t1, K1); K2 = fma(a0, t2, K2); K5 = fma(a0, t5, K5);
      {   // (r: the light up, and down)
        const Real v = (n0 > 0) ? a0 : 0.0, d = (n0 > 0) ? 0.0 : a0;
        hp0 = fma(v, n0, hp0); hm0 = fma(d, n0, hm0);
        p0 = fma(v, t0, p0); p1 = fma(v, t3, p1); p2 = fma(v, t4, p2);
        m0 = fma(d, t0, m0); m1 = fma(d, t3, m1); m2 = fma(d, t4, m2);
      }
      {
        const Real v = (n1_ > 0) ? a0 : 0.0, d = (n1_ > 0) ? 0.0 : a0;
        hp1 = fma(v, n1_, hp1); hm1 = fma(d, n1_, hm1);
        p3 = fma(v, t3, p3); p4 = fma(v, t1, p4); p5 = fma(v, t5, p5);
      }
      {
        // (cs: about its own normal and the direction level across that)
        Real m2_ = n2, x4 = t4, x5 = t5, x2 = t2;
        if constexpr (G == TRK_CS) {
          m2_ = fma(cn, n1_, sn*n2);
          x4 = n0*m2_; x5 = m2_*fma(sn, n1_, -cn*n2); x2 = m2_*m2_;
        }
        const Real v = (m2_ > 0) ? a0 : 0.0, d = (m2_ > 0) ? 0.0 : a0;
        hp2 = fma(v, m2_, hp2); hm2 = fma(d, m2_, hm2);
        p6 = fma(v, x4, p6); p7 = fma(v, x5, p7); p8 = fma(v, x2, p8);
      }
      // (the mean S along the crossing less the cell's)
      const Real vx = 0.5*fma(g.x[2], gs.c, fma(g.x[1], gs.b, g.x[0]*gs.a));
      const Real vs = vx + x.s, ub = fma(n2, b.c, fma(n1_, b.b, n0*b.a));
      const Real g0 = fma(-ub, b.d, b.d), r0 = TrkInv(g0*g0), y0 = r0*r0;
      // (C1: the light against the source of its own crossing: what a cell's S changes
      // across it is no distance from thermal light, an opaque cell on a steep S is thick)
      C1 = fma(L, Kokkos::fabs(fma(-vs, y0, i0)), C1);
      X = fma(L*x.chi*vx, g0*y0, X);   // (chi_l (S_l - S_c,l))
    }
    const Real m[TRK_F] = {J, K1, K2, K5, hp0, hp1, hp2, hm0, hm1, hm2, m0, m1, m2, p0, p1,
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
      D = Kokkos::fma(g.lw, out ? v.d + (v.s - tp) : v.d, D);
      const Real wi = g.lw*(v.d + v.s);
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
  const bool last = (ib + 1 == D.nb || D.rg[ib+1].f != R.f);
  if (!last || ic > 0) {return;}
  const int bj = R.f*nct;
  auto bo = D.boff, bent = D.bent;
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
      const TrkCell v = b0(static_cast<size_t>(bent(e))*n3 + a);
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
