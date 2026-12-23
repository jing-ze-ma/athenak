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

// the same with the time term, ql = its depth, Io the stored mean (ray_trk_old = 1;
// TrkWalk)
KOKKOS_INLINE_FUNCTION
void TrkCrossOld(const TrkReal d, const TrkReal ql, const TrkReal y, const TrkReal Sa,
                 const TrkReal Sb, const TrkReal D, const TrkReal Io, TrkReal &out,
                 TrkReal &mean) {
  TrkReal o0, m0, o1, m1, p, h;
  TrkCross(d, y, Sa, Sb, D, o0, m0);
  const TrkReal d1 = d + ql, w = ql/d1;
  TrkCross(d1, y*d/d1, Sa, Sb, D, o1, m1, p, h);
  const TrkReal M = TrkReal(0.5)*(Sa + Sb) + m0;
  const TrkReal in = 1/(Kokkos::fabs(Io) + Kokkos::fabs(M) + TrkReal(1e-35));
  const TrkReal u = Io*in, v = M*in, df = (Io - M)*in, k = 1/(u*u + v*v + TrkReal(1e-30));
  const TrkReal a1 = df*(u + v)*k, bt = Io*df*df*k;
  out = o0 + a1*(o0 - o1) + bt*w*d1*p;
  mean = m0 + a1*(m0 - m1) + bt*w*d1*h;
}

// the same with the time term q (Io - <I>), ql = its depth, Io the stored mean (ray_trk_old = 3).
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
// x itself, 2 C/(B + r) with B = b - 2 a, C = (d M + o + ql Io) h and the same r
KOKKOS_INLINE_FUNCTION
void TrkCrossFill(const TrkReal d, const TrkReal ql, const TrkReal y, const TrkReal Sa,
                 const TrkReal Sb, const TrkReal D, const TrkReal Io, TrkReal &out,
                 TrkReal &mean) {
  TrkReal p, h;
  TrkCross(d, y, Sa, Sb, D, out, mean, p, h);
  const TrkReal Sm = TrkReal(0.5)*(Sa + Sb), M0 = Sm + mean, o0 = Sb + out;
  const bool lit = M0 > TrkReal(1.0e-10)*Kokkos::fabs(Io) + TrkReal(1.0e-35) && o0 > 0;
  const bool fill = lit && Io < M0;
  const TrkReal M = lit ? M0 : TrkReal(1.0), o = lit ? o0 : TrkReal(1.0);
  const TrkReal op = o*p, e = (d + ql)*(M*h), b = e + op, c = ql*h*(M0 - Io);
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
  const TrkReal B = Kokkos::fma(TrkReal(-2.0), a, b), C = (d*M + o + ql*Io)*h;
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
//! \brief the lines of batch ib, both ways: the light of every crossing into the store and
//! its mean into trk_cur (the time term's next old light)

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
  const size_t sb = D.bs[ib];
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
  const bool mix = trk_s2;
  const TrkReal v0 = trk_b[0], v1 = trk_b[1];
  const bool m0 = D.mir[0], m1 = D.mir[1], mf = first;
  auto eo = D.eo, ei = D.ei;
  const int la = D.lr[D.me];   // (the ends are of all lines)
  const TrkReal rb = trk_s2 ? 1.0/(c_light*pmy_pack->pmesh->dt*vgd_tdq) : 1.0;
  const TrkKept old = TrkKeep(vgd_tds), cur = TrkKeep(trk_cur);
  // (q < 0: the moments of I^n itself, the limit q -> infinity)
  const TrkReal tq = (vgd_tdq < 0.0) ? 1.0e30 : vgd_tdq;
  const TrkReal top = ((ibc_x1max == VET_IBC_MARSHAK) ? iebath_x1max : 0.0);
  const bool emi = VetBcEmit();
  auto lo = D.lo, hi = D.hi;
  const TrkReal bot = VetBathLo();
  Real n0 = 0.0, nx = 0.0, nb = 0.0, nn = 0.0;
  const int ie = D.whole ? D.nb : ib + 1;
  Kokkos::parallel_reduce("trk_walk", Kokkos::RangePolicy<DevExeSpace>(D.bl[ib]*n3,
                          D.bl[ie]*n3),
  KOKKOS_LAMBDA(const int t, Real &ng, Real &ns, Real &nt, Real &nv) {
    (void) v0; (void) v1; (void) in0; (void) rb; (void) mix; (void) form; (void) cur; (void) ei;
    (void) w0; (void) w1;
    (void) be; (void) old; (void) tq;   // (captured outside the constexpr branches)
    const int l = t/n3, a = t % n3;
    const int sa = s0(l), se = s0(l+1);
    // a crossing: optical depth d, its time term's ql and old light, T = xa Sx; Sx at its
    // two ends from the cell's S and slopes
    struct Cr {TrkReal d, ql, xa, io, chi, sin, sout; int fl;};   // (fl: 1 first order, 2 Io < 0)
    // (h: its held light's place, TrkKept)
    auto get = [&](const int s, const int dir, const int64_t h) {
      (void) h;
      const TrkSeg g = sg(s);
      const int k = st_.To(a, g.dk);
      const unsigned c = static_cast<unsigned>(g.c)*n3 + k;
      const TrkCell x = cs(c);
      const TrkSlope gs = gd(c);
      Cr o;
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
      o.ql = o.io = 0.0;
      o.fl = 0;
      if constexpr (TD) {
        o.ql = tq*g.len;
        TrkReal in = 0.0;
        if (mix) {in = static_cast<TrkReal>(static_cast<Real>(in0.p[h]));}
        TrkOldMix(static_cast<TrkReal>(static_cast<Real>(old.p[h])), in,
                  v0, v1, rb, mix, o.io, o.ql, o.fl);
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
    const int blo = lo(l), bhi = hi(l);   // (below the ray cut)
    for (int dir = 0; dir < 2; ++dir) {   // (a thread each way: 25 registers more, slower)
      const int st = dir ? -1 : 1;
      const int e0 = dir ? se - 1 : sa, e1 = dir ? sa - 1 : se;
      const int dn_ = dir ? bhi - 1 : blo, up = dir ? blo - 1 : bhi;   // (the cut part)
      const bool gap = (blo < bhi), cut = (dir == 0) && core(l);   // (cut: it starts at the
                                                                  // mesh's inner face)
      // the way's one or two runs: down to the ray cut, and up from it (fresh)
      const bool in_ = gap && e0 >= blo && e0 < bhi;
      for (int run = in_ ? 1 : 0; run < (gap ? 2 : 1); ++run) {
        const bool fresh = (run == 1);
        int s = fresh ? up : e0;
        const int f1 = (gap && !fresh) ? dn_ : e1;   // (one past the run)
        if (s == e1) {break;}
        // (running places: no 64-bit product a crossing)
        int64_t h = static_cast<int64_t>(2*s + dir)*nh + ah + a;
        const int64_t dh = 2*st*nh;
        Cr c = get(s, dir, h);
        TrkReal Sa = c.sin, Dp = 0.0;
        if (fresh) {
          Sa = cross(get(s - st, dir, h - dh), c);
        } else {
          // (at a mirror: the light that came out; before the first pass the source)
          Dp = (cut ? m0 : m1) ? (mf ? TrkReal(0.0) : ei(2*(la + l) + dir,a) - Sa) :
                                 (cut ? bot : top) - Sa;
        }
        int64_t w = static_cast<int64_t>(2*(s - static_cast<int64_t>(sb)) + dir)*(3*n3) + a;
        const int64_t dw = static_cast<int64_t>(2*st)*(3*n3);   // (TrkStore: I at w, X n + a on)
        // fresh, or from the mesh's inner face: the line starts with the diffusion
        // intensity S - n.grad S/chi of its first cell (its S and old light)
        if (fresh || (cut && !emi && !m0)) {
          // (the cell's own linear S, as the crossing below: the faces' S holds the jump
          // to the cell before, which over a clipped corner's depth is no slope)
          Dp = c.xa*(c.sin - (c.sout - c.sin)/c.d) - Sa;
          if constexpr (TD) {   // (and its lag behind a changing source)
            Dp += c.ql/(c.d + c.ql)*(c.io - (Sa + Dp + TrkReal(0.5)*c.xa*(c.sout - c.sin)));
          }
          if (fresh) {   // (the light through the cut face: the exit of the cell below)
            q.Put(2*(s - st - static_cast<int64_t>(sb)) + dir, a, TrkLight{Sa + Dp, Dp, Sa});
          }
        }
        if (cut && !fresh) {b0(t) = TrkCell{Dp, Sa};}
        while (true) {
          const int s1 = s + st;
          const bool nxt = (s1 != e1);
          Cr n;
          if (nxt) {n = get(s1, dir, h + dh);}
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
              TrkCrossOld(c.d, c.ql, c.xa, Ta, Tb, Dp + (Sa - Ta), c.io, dn, dm);
            } else {
              TrkCrossFill(c.d, c.ql, c.xa, Ta, Tb, Dp + (Sa - Ta), c.io, dn, dm);
            }
          } else {
            TrkCross(c.d, c.xa, Ta, Tb, Dp + (Sa - Ta), dn, dm);
          }
          const TrkReal im = Kokkos::fma(TrkReal(0.5), Ta + Tb, dm);
          Dp = dn + (Tb - Sb);
          if (im < 0) {++m1_;}
          if (Sb < 0) {++m2_;}
          if constexpr (KEEP) {
            bool put = true;
            if constexpr (!TD) {const int gc = sg(s).c; put = (gc >= w0 && gc < w1);}
            if (put) {cur.p[h] = static_cast<Real>(im);}
          }
          TrkReal *v = &q.v(w);
          v[0] = im;
          v[n3 + a] = Dp;
          v[n3 + a + 1] = Sb;
          if (s1 == f1) {
            if (!nxt && (m0 || m1)) {eo(2*(la + l) + 1 - dir,a) = Sb + Dp;}
            break;
          }
          Sa = Sb;
          c = n;
          s = s1;
          w += dw;
          if constexpr (TD || KEEP) {h += dh;}
        }
      }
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
  using W = void (RadiationVet::*)(TrkData &, const int, const bool);
  using R = RadiationVet;
  static const W w[8] = {&R::TrkWalk<G, false, false, false>, &R::TrkWalk<G, false, false, true>,
                         &R::TrkWalk<G, false, true, false>, &R::TrkWalk<G, false, true, true>,
                         &R::TrkWalk<G, true, false, false>, &R::TrkWalk<G, true, false, true>,
                         &R::TrkWalk<G, true, true, false>, &R::TrkWalk<G, true, true, true>};
  (this->*w[4*dop + 2*td + D.wr])(D, ib, first);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkBook
//! \brief every cell's own crossings of batch ib in a fixed order (no atomics); top: the
//! light entering through the outer face (its exits hold the net light); into us[lv]

template <int G>
void RadiationVet::TrkBook(TrkData &D, const int ib, const Real top, const int lv) {
  const int n1 = D.n1, n3 = D.n3, nc = D.nc;
  const TrkCells ce = D.ce;
  auto en = D.en;
  auto sg = D.sg;
  auto lw = D.lw;
  auto iv = D.iv;
  auto ro = D.ro;
  const size_t sb = D.bs[ib];
  const Real w0 = D.w;
  auto off = D.off;
  const TrkStore q = {D.whole ? DvceArray1D<TrkReal>(D.q.data() + 6*sb*n3,
                                                     6*(D.bs[ib+1] - sb)*n3) : D.q, n3};
  auto u = D.us[lv];
  const TrkMap mp = D.mp;
  auto cs = D.cs;
  auto be = D.be;
  auto gd = D.gd;
  const bool dop = D.iso.is_allocated() && ScDop(), add = !D.b0lf[ib];
  const size_t ob = 6*static_cast<size_t>(nc)*ib;
  const TrkReal tp = top;
  const int ic = D.ic;
  const TrkStep<G> st = TrkLaneStep<G>(D);
  const bool one = (D.kd == 0);   // (its tallies lie by slot, slot after slot)
  // two slim kernels, the moments and the faces: one of both needs 154 registers a thread
  // and leaves 3 warps of 16 to wait for the memory (ncu).  The moments: both ways of a
  // crossing at once, which share its geometry
  auto cg = D.ce_s;
  auto nu = D.nu;
  Kokkos::parallel_for("trk_book", Kokkos::RangePolicy<DevExeSpace>(0, nc*n3),
  KOKKOS_LAMBDA(const int t) {
    (void) nu;
    const int c = t/n3, k = t % n3;   // (the slot, the lane)
    const TrkSlt pl = ce.sl(c);
    const size_t oc = ob + 6*c;
    unsigned e = off(oc)/2;
    const unsigned e1 = off(oc + 6)/2;
    if (pl.i < ic || (add && e == e1)) {return;}
    const auto fma = [](const Real x, const Real y, const Real z) {return Kokkos::fma(x, y, z);};
    const TrkCell x = cs(t);
    TrkVec b = {0.0, 0.0, 0.0, 1.0};
    if (dop) {b = be(t);}
    const TrkSlope gs = gd(t);
    TrkReal cn = 0.0, sn = 1.0;   // (cs: the eta normal in the cell's frame)
    if constexpr (G == TRK_CS) {cn = nu(0,pl.o); sn = nu(1,pl.o);}
    const Real wv = w0*iv(c);
    Real J = 0.0, C1 = 0.0, X = 0.0, K1 = 0.0, K2 = 0.0, K5 = 0.0;
    Real hp0 = 0.0, hp1 = 0.0, hp2 = 0.0, hm0 = 0.0, hm1 = 0.0, hm2 = 0.0;
    Real m0 = 0.0, m1 = 0.0, m2 = 0.0, p0 = 0.0, p1 = 0.0, p2 = 0.0, p3 = 0.0, p4 = 0.0,
         p5 = 0.0, p6 = 0.0, p7 = 0.0, p8 = 0.0;
    for (; e < e1; ++e) {
      const unsigned s = cg(e);
      const TrkSeg g = sg(sb + s);
      const int a = st.From(k, g.dk);
      const Real i0 = q.I(2*s, a), i1 = q.I(2*s + 1, a);
      const Real L = lw(g.l)*g.len*wv, n0 = g.n[0], n1_ = g.n[1], n2 = g.n[2];
      const Real a0 = L*i0, a1 = L*i1, as = a0 + a1;
      const Real t0 = n0*n0, t1 = n1_*n1_, t2 = n2*n2, t3 = n0*n1_, t4 = n0*n2, t5 = n1_*n2;
      J += as;
      K1 = fma(as, t1, K1); K2 = fma(as, t2, K2); K5 = fma(as, t5, K5);
      {   // (the way that has the axis' component > 0, and the other)
        const bool up = (n0 > 0);
        const Real u = up ? a0 : a1, d = up ? a1 : a0, n = Kokkos::fabs(n0);
        hp0 = fma(u, n, hp0); hm0 = fma(-d, n, hm0);
        p0 = fma(u, t0, p0); p1 = fma(u, t3, p1); p2 = fma(u, t4, p2);
        m0 = fma(d, t0, m0); m1 = fma(d, t3, m1); m2 = fma(d, t4, m2);
      }
      {
        const bool up = (n1_ > 0);
        const Real u = up ? a0 : a1, d = up ? a1 : a0, n = Kokkos::fabs(n1_);
        hp1 = fma(u, n, hp1); hm1 = fma(-d, n, hm1);
        p3 = fma(u, t3, p3); p4 = fma(u, t1, p4); p5 = fma(u, t5, p5);
      }
      {
        // (cs: about its own normal and the direction level across that)
        Real m2_ = n2, x4 = t4, x5 = t5, x2 = t2;
        if constexpr (G == TRK_CS) {
          m2_ = fma(cn, n1_, sn*n2);
          x4 = n0*m2_; x5 = m2_*fma(sn, n1_, -cn*n2); x2 = m2_*m2_;
        }
        const bool up = (m2_ > 0);
        const Real u = up ? a0 : a1, d = up ? a1 : a0, n = Kokkos::fabs(m2_);
        hp2 = fma(u, n, hp2); hm2 = fma(-d, n, hm2);
        p6 = fma(u, x4, p6); p7 = fma(u, x5, p7); p8 = fma(u, x2, p8);
      }
      // (the mean S along the crossing less the cell's)
      const Real vx = 0.5*fma(g.xi[2] + g.xi[5], gs.c, fma(g.xi[1] + g.xi[4], gs.b,
                                                          (g.xi[0] + g.xi[3])*gs.a));
      const Real vs = vx + x.s, ub = fma(n2, b.c, fma(n1_, b.b, n0*b.a));
      const Real g0 = fma(-ub, b.d, b.d), g1 = fma(ub, b.d, b.d);
      const Real r0 = TrkInv(g0*g0), r1 = TrkInv(g1*g1), y0 = r0*r0, y1 = r1*r1;
      // (C1: the light against the source of its own crossing: what a cell's S changes
      // across it is no distance from thermal light, an opaque cell on a steep S is thick)
      C1 = fma(L, Kokkos::fabs(fma(-vs, y0, i0)) + Kokkos::fabs(fma(-vs, y1, i1)), C1);
      X = fma(L*x.chi*vx, fma(g0, y0, g1*y1), X);   // (chi_l (S_l - S_c,l))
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
  // the faces: a low one takes its two cells' exits, a high one that no cell above keeps
  // its own cell's (across a pole both)
  auto side = KOKKOS_LAMBDA(const int c, const int f, const int k, const bool out, Real *F) {
    Real D = 0.0, w = 0.0, h0 = 0.0, h1 = 0.0, h2 = 0.0;
    const unsigned e1 = off(ob + 6*static_cast<size_t>(c) + f + 1);
    for (unsigned e = off(ob + 6*static_cast<size_t>(c) + f); e < e1; ++e) {
      const unsigned id = en(e);
      const TrkSeg &g = sg(sb + id/2);
      const Real wq = lw(g.l);
      const int a = st.From(k, g.dk);
      const TrkExit v = q.X(id, a);
      D = Kokkos::fma(wq, out ? v.d + (v.s - tp) : v.d, D);
      const Real wi = wq*(v.d + v.s), ws = (id & 1u) ? -wi : wi;
      w += wi;
      h0 = Kokkos::fma(ws, static_cast<Real>(g.n[0]), h0);
      h1 = Kokkos::fma(ws, static_cast<Real>(g.n[1]), h1);
      h2 = Kokkos::fma(ws, static_cast<Real>(g.n[2]), h2);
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
  Kokkos::parallel_for("trk_bookf", Kokkos::RangePolicy<DevExeSpace>(0, nc*n3),
  KOKKOS_LAMBDA(const int t) {
    const int c = t/n3, k = t % n3;
    const TrkSlt pl = ce.sl(c);
    if (pl.i < ic) {return;}
    const TrkShell h = ce.sh(pl.i);
    const int64_t tc = one ? static_cast<int64_t>(c)*ce.n : t;
    const TrkPos gp = ce.Mesh(tc);
    const int gm = mp.Gid(gp.i, gp.j, gp.k);
    const int64_t ua = one ? c : mp.At(TRK_N, gm, gp.i, gp.j, gp.k);
    const int64_t un = one ? nc : mp.Num(gm);
    for (int d = 0; d < 3; ++d) {
      Real F[5], L[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
      side(c, 2*d, k, false, F);
      const bool lo = (d == 0) ? (pl.i > 0 && ce.sh(pl.i-1).n2 == h.n2) :
                                 (d == 2 || pl.j > 0 || ce.w[0] != 1);
      if (lo) {
        // (in the shell below: the same slot of its own)
        const TrkPos p = ce.Pos(tc);
        const int64_t z = (d == 0) ? tc + static_cast<int64_t>(ce.sh(pl.i-1).c0 - h.c0)*ce.n :
                                     ce.Cell(ce.Next(p, 2*d));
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
  {
    auto hc = D.hc;
    auto bu = D.bus[lv];
    const int nh = D.nbu - D.nct - D.nld, y0 = D.nct + D.nld;
    Kokkos::parallel_for("trk_bookh", Kokkos::RangePolicy<DevExeSpace>(0, nh*n3),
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
        Real &y = bu(r,(y0 + z)*n3 + k);
        y = (add ? y : 0.0) + ((r == 1) ? F[r] + L[r] : F[r] - L[r]);
      }
    });
  }
  const int nct = D.nct;
  if (D.nld > 0) {   // the light that lands in the cells beside a coarser layer
    auto lof = D.lof, le = D.le;
    auto ldi = D.ldi;
    auto bu = D.bus[lv];
    const size_t ol = static_cast<size_t>(D.nld)*ib;
    Kokkos::parallel_for("trk_land", Kokkos::RangePolicy<DevExeSpace>(0, D.nld*n3),
    KOKKOS_LAMBDA(const int t) {
      const int z = t/n3, k = t % n3;
      Real F[5] = {0.0};
      for (unsigned e = lof(ol+z); e < lof(ol+z+1) && ldi(z) >= ic - 1; ++e) {
        const unsigned id = le(e);
        const TrkSeg g = sg((id & 1u) ? sb + id/2 - 1 : sb + id/2 + 1);   // (where it enters)
        const int a = st.From(k, g.dk);
        const TrkExit v = q.X(id, a);
        const TrkReal wq = lw(g.l), sn = (id & 1u) ? -1.0 : 1.0;
        F[0] += wq*v.d;
        const Real w = wq*(static_cast<Real>(v.d) + v.s);
        F[1] += w;
        for (int r = 0; r < 3; ++r) {F[2+r] += w*(sn*g.n[r]);}
      }
      for (int r = 0; r < 5; ++r) {
        Real &y = bu(r,nct*n3 + t);
        y = (add ? y : 0.0) + F[r];
      }
    });
  }
  if (D.b1lf[ib] < 0 || ic > 0) {return;}
  const int bj = D.b1lf[ib]*nct;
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
