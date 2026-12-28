#ifndef RAD_VET_CLOSURE_RAYS_LC_WALK_HPP_
#define RAD_VET_CLOSURE_RAYS_LC_WALK_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file lc_walk.hpp
//! \brief the walk along the lines, one code for every mesh (G: LcKind, how a line's
//! lanes step; compiled in lc_sp.cpp, lc_cs.cpp, lc_cart.cpp)

#include <cstdlib>
#include <algorithm>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/lc_along.hpp"
#include "rad_vet/closure/rays/lc_data.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcWalk
//! \brief batch ib's pieces of lines: the light of every crossing into the store, by
//! place and the cell's lane.  Where a piece ends its way's D, Sx and W stay in
//! LcData::st, sr, so the light does not see the batches

//! Time dependence (TD), without any light of the past on the lines: I = L + e, L the
//! static light of the cells as they are now, e its lag.  A way carries L, W_V = L - L_V,
//! L_V the static light of the cells as they were (each of the step's two past states),
//! and e:
//!   dL/ds = chi (S - L),   dL_V/ds = chi_V (S_V - L_V),
//!   de/ds = -(chi + q) e - q (L - L_V - e_V), in every crossing by its balance
//!   (LcCrossTime),
//! q the inverse length of the step's own time formula, of whose two pasts L_V + e_V is
//! made. S_V has its own slopes and velocity (LcRate).  (The change of L from the
//! present rates of S and chi alone is wrong at second order in the change: where gas of
//! another opacity moves into a cell it asks for past light far below 0.)  Settled: W = e
//! = 0, the static light to the last bit.  The means of W and e_V over a crossing act as
//! constants in it. The lag is held over stretches of the line at most one c dt long
//! (LcPts) as the straight line nearest to the crossings' means, all by their lengths:
//! the stretch's own mean and slope. That is an orthogonal projection: it does not add to
//! the sum of len e^2, so that a step which does not let that grow with every crossing
//! held does not with the stretches either. (Curves through values at points, and slopes
//! taken from the neighbours' means, have no such bound: with several crossings in a
//! stretch their error grew up to tenfold in 16 steps.) A stretch of one or two
//! crossings: their own means.  Below the ray cut the lag is 0.  Where the time formula's
//! past would be negative it goes over to backward Euler, crossing by crossing
//! (LcOldMix; counted, D.nneg[2]).  The light L_V + e_V of a past state is not negative:
//! where the held e_V makes it so it is 0 (D.nneg[3]).  W and e are held in floats

//! Dark crossings, which light has not reached (or only the front's first part of it): I
//! is the difference of two equal numbers, L and -e, and what is left is their rounding,
//! 6e-8 L: beside a bright body far more than the light that is there.  So of the two, I
//! and e, the smaller one is held and carried on, I < L/2, of a stretch by its means.
//! Where the light that enters a crossing or the one it had is held itself (li) the
//! crossing is made of these two (LcCrossLight): sums of what arrived.  Settled light is
//! never one of them: e = 0. DIM: the kernels that do so.  They run while there is such
//! light anywhere, on a line or held (RadiationVet::lc_dim: one answer for all ranks,
//! kept in the restart file), or the start is the cells' E.  Without such light both
//! kernels give the same bits (so the slope held is rounded in both, LcMark), and one
//! form for all is 2 to 4 % of a star's step slower

//! WALL: S between the values that the cells share (LcNodes), linear in depth over each
//! half of a crossing, each half of its own depth (LcHalf).  Without it (RaysNoBath's
//! closures, light of uniform cells) S is linear over the whole crossing by the cell's
//! own slopes. WALL with TD (TW): old light, and S_V likewise: L and L_V are walked half
//! by half, the lag's balance is the whole crossing's, whose means and exits they are

//! TWO: the time formula has two pasts, I^n and x (or E stands in the second's place,
//! D.loc); else one, whose numbers alone are read: the second one's weight is 0

//! PA 2: two pasts, x the state before I^n, whose light is held (LcPts::k): what it is
//! above I^n's, a mean over each of a stretch's parts, each crossing by the share of a
//! light before that it keeps.  Written by the walk before, crossing by crossing from the
//! light it has of both (dI); I^n's cells alone are walked

template <int GW, bool DOP, bool TD, int PA, bool DIM>
void RadiationVet::LcWalk(LcData &D, const int ib, const bool first) {
  constexpr int G = GW % LC_WALL;
  constexpr bool WALL = (GW >= LC_WALL);
  const int n3 = D.n3;
  const int64_t nws = D.nws;
  const LcStep<G> st_ = LcLaneStep<G>(D);
  const LcRange R = D.rg[ib];
  const unsigned eb = R.e0;
  const int p0 = R.p0;
  auto pc = D.pc;
  auto stt = D.st;
  auto sg = D.sg;
  auto s0 = D.s0;
  auto core = D.core;
  auto co = D.co;
  const LcStore q = {D.q, n3};
  auto wn = D.nw;   // (the shared values)
  auto wd = D.dp;   // (the depth factors, LcHalf)
  auto qs = D.qs;
  const int64_t cw = D.nw0/n3;   // (TW: the first slot of the batch's shared values)
  auto b0 = D.b0;
  auto sr = D.sr, se = D.se, sl_ = D.sl;
  auto rt = D.rt;
  // (the time formula of W)
  const LcReal qr = D.qr, w1 = D.wv, w0 = 1 - w1, rb = D.rbe;
  const bool two = (D.wv != 0.0);
  auto la0 = D.la0, la1 = D.la1, lac = D.lac;
  const bool held = (la0.size() + la1.size() > 0), keep = (lac.size() > 0);
  auto pq = D.pt.q;
  const LcReal xu = D.xu;
  const int64_t nh = D.nh, ah = D.ah;
  // (a past light made with a higher ray cut has no lag below that)
  const int kp = D.pt.k;
  // (static lines: no lag, nh = 0)
  const int64_t nw = std::max(D.pt.Row()*nh, int64_t{1});
  const int n0 = la0.size()/nw, n1 = la1.size()/nw;
  const int cc = D.hs[std::min(D.ic, D.n1)].c0;   // (the first cell above the ray cut)
  const bool loc = DIM && D.loc;
  const bool rest = D.rest;   // (de/dt = 0: q = 0)
  // (the moments of I^n itself: e is the held one)
  const bool now = !rest && (vgd_tdq < 0.0);
  const bool m0 = D.mir[0] || D.fb, m1 = D.mir[1], mf = first;
  auto eo = D.eo, ei = D.ei, bm = D.bm;
  const bool beam = (bm.span() > 0 && !cln_nbon);
  const int la = D.lr[D.me];   // (the ends are of all lines)
  const LcReal tq = now ? LcReal(1.0e30) : rest ? LcReal(0.0) : LcReal(vgd_tdq);
  // (a crossing's q l = qf l + qn; now: beyond the floats' digits; no second past: v1 =
  // 0)
  const float qf = now ? 0.0f : static_cast<float>(tq), qn = now ? 1.0e12f : 0.0f;
  const float qp = now ? 0.0f : static_cast<float>(qr), rf = static_cast<float>(rb);
  const float v0 = static_cast<float>(w0), v1 = static_cast<float>(w1);
  const LcReal top = ((ibc_x1max == VET_IBC_MARSHAK) ? iebath_x1max : 0.0);
  const bool emi = VetBcEmit();
  const LcReal bot = VetBathLo();
  const LcSer ks;
  const int nq = 3*n3;
  auto cnt = D.cnt;   // (no reduction: its cost is a thread's, not a count's)
  // (a thin batch, LcEmpty: LcPack and LcLoad have left the rates' slopes to the
  // shared values; what S has changed is the same all over the cell)
  const float gs = R.thin ? 0.0f : 1.0f;
  const int ct = (D.wall && D.it < D.n1) ? D.hs[D.it].c0 : 0;   // (their slots [ct, cz))
  const int cz = (ct > 0) ? D.hs[std::min(D.iz, D.n1)].c0 : 0;
  // (Kokkos hands these bounds to the compiler, which then keeps the registers low enough
  // for 3 blocks of 128 threads on a GPU core; left alone, this form takes 181 a thread
  // and 2 fit.  H200, evolved t9: a batch 19.2 -> 15.3 ms, the same bits; 4 blocks 16.7)
#if defined(KOKKOS_ENABLE_CUDA)
  constexpr unsigned nblk = (WALL && DIM) ? 3 : 0;   // (0: Kokkos' choice)
#else
  constexpr unsigned nblk = 0;
#endif
  using Launch = Kokkos::LaunchBounds<(nblk > 0) ? 128 : 0, nblk>;
  Kokkos::parallel_for("lc_walk", Kokkos::RangePolicy<DevExeSpace, Launch>(
                                      0, (R.p1 - p0)*n3),
  KOKKOS_LAMBDA(const int t) {
    constexpr bool TWO = (PA == 1), ONE = (PA == 2), MIX = (PA > 0);
    (void) sl_;
    (void)ei;
    (void)sr;
    (void)se;
    (void)now;
    (void)rest;
    (void)la0;
    (void)la1;
    (void)lac;
    (void) rt; (void) qr; (void) w0; (void) w1; (void) two;
    (void) rb; (void) held; (void) keep; (void) pq; (void) xu; (void) nh;
    (void) ah; (void) n0; (void) n1; (void) loc; (void) cc; (void) kp;
    (void) qf; (void) qn; (void) qp; (void) rf; (void) v0; (void) v1;
    (void) wn; (void) wd; (void) qs; (void) ks; (void) cw; (void) nws;
    (void) tq;   // (captured outside the constexpr branches)
    (void) bm; (void) beam; (void) gs;
    // (a cell's shared values with those of its pasts and the depth factors behind:
    // LC_NTD; in a closure without a lag, !TD, they may lie so too: old light is on, but
    // its first state)
    const LcPiece P = pc(p0 + t/n3);
    const int a = t % n3, dir = P.f & 1, kind = P.f >> 1;
    const int st = dir ? -1 : 1;
    // a crossing: optical depth d, T = xa Sx; Sx at its two ends from the cell's S and
    // slopes; e, k: its place and the cell's lane; its length; of the two past states 1 -
    // d_V/d, 1 - xa_V/xa, what Sx is above theirs at the two ends, and e_V this way
    struct Cr {
      // (sm: S at its middle, vx: its mean S less
      // the cell's; WALL)
      LcReal d, xa, chi, sin, sout, sm, vx;
      LcReal f1, f2, yi;   // (WALL: its halves' depths over d/2; 1/xa)
      LcReal t1, t2;       // (WALL: S where the halves meet, of each; sm their mean)
      float l;
      int j;   // (LcLen)
      // (dh, dg: at the middle, the first and second half's, TW)
      LcTwo cv, xv, di, dt, dh, dg;
      LcTwo c1, c2;   // (TW: cv of its two halves)
      unsigned e;
      int k;
    };
    auto get = [&](const int s) {
      const LcSeg g = sg(s);
      const int k = st_.To(a, g.dk);
      const unsigned c = static_cast<unsigned>(g.c)*n3 + k;
      const LcOne x = co(c);
      LcRate rw_;   // (!WALL: asked for with the cell, so that one wait serves both)
      if constexpr (TD && GW < LC_WALL) {rw_ = rt(c);}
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
        return x.s + Kokkos::fma(a0, x.g[0], a1*x.g[1] + a2*x.g[2]);
      };
      o.sm = o.vx = 0.0;
      if constexpr (GW >= LC_WALL) {
        // (S's terms and the depth factors, a lane's four side by side where there is old
        // light: LC_NTD)
        const bool four = (TD || nws == LC_NTD);
        const int64_t cl_ = static_cast<int64_t>(g.c) - cw;
        const int nn = four ? 4*n3 : n3;
        const float *w = four ? &wn(cl_*(LC_NTD*n3) + 4*k) : &wn(cl_*(LC_NW*n3) + k);
        const float *v = four ? w + LC_NW*nn : &wd(static_cast<int64_t>(g.c)*(6*n3) + k);
        constexpr int NS = !TD ? 1 : (TWO ? 3 : 2);
        float f[6][3], sf = 0.0f;   // (sf: the slope's part stays in the light, LcBook)
        for (int e = 5; e >= 0; --e) {
          if constexpr (TD) {
            const LcFour y = *reinterpret_cast<const LcFour *>(v + e*nn);
            f[e][0] = y.x[0]; f[e][1] = y.x[1]; f[e][2] = y.x[2];
            if (e < 3) {sf += (p[e] + q[e])*y.x[3];}
          } else {
            f[e][0] = v[e*nn]; f[e][1] = f[e][2] = 0.0f;
          }
        }
        if constexpr (!TD) {
          for (int e = 2; e >= 0; --e) {
            sf += static_cast<float>(LcNodeSlope(w, nn, e, four))*(p[e] + q[e]);
          }
        }
        const float r[3] = {0.5f*(p[0] + q[0]), 0.5f*(p[1] + q[1]), 0.5f*(p[2] + q[2])};
        // (the shared values are floats, what S changes from the cell's own: their sums
        // too, one change to doubles each)
        float R0[3], R1[3], Rm[3], Q0[3], Q1[3], Qm[3];
        LcNodeBy<NS>(w, nn, r, f, Rm, Qm);
        LcNodeBy<NS>(w, nn, p, f, R0, Q0);
        LcNodeBy<NS>(w, nn, q, f, R1, Q1);
        float ff[2], D[2], fb[2], E[3][2];
        LcHalves<NS>(f, p, q, r, Q0[0], Q1[0], Qm[0], ff, D, fb, E);
        o.f1 = ff[0];
        o.f2 = ff[1];
        // At its ends S is the shared one, whatever the halves do: the cell across has
        // the same there, or opaque gas would send the step.  What a half's own change of
        // S is short of the way's (two axes with depth factors of their own) lies in the
        // middle, where the halves meet: S jumps there, inside the cell
        o.sin = Kokkos::fmax(x.s + R0[0], LcReal(0.0));
        o.sout = Kokkos::fmax(x.s + R1[0], LcReal(0.0));
        o.t1 = Kokkos::fmax(o.sin - D[0], LcReal(0.0));
        o.t2 = Kokkos::fmax(o.sout - D[1], LcReal(0.0));
        o.vx = 0.25*(o.sin + o.sout) + 0.25*(o.t1 + o.t2) - x.s - sf;
        if constexpr (TD) {
          // the same halves of the cell as it was at the pasts
          auto fl = [](const LcReal v_) {return static_cast<float>(v_);};
          const LcRate y = rt(c);
          const float xs = fl(x.s), S0 = fl(o.sin), S1 = fl(o.sout),
                      M0 = fl(o.sin - D[0]), M1 = fl(o.sout - D[1]);
          auto was = [&](const int l, const float ys, float &di, float &dh, float &dg,
                         float &dt, float &c1, float &c2) {
            LcPastHalf(S0, M0, D[0], ff[0], fb[0], E[l][0], xs*ys + R0[l],
                       Q0[l] - Qm[l], di, dh, c1);
            LcPastHalf(S1, M1, D[1], ff[1], fb[1], E[l][1], xs*ys + R1[l],
                       Q1[l] - Qm[l], dt, dg, c2);
          };
          was(1, y.a.s, o.di.a, o.dh.a, o.dg.a, o.dt.a, o.c1.a, o.c2.a);
          if constexpr (TWO) {
            was(2, y.b.s, o.di.b, o.dh.b, o.dg.b, o.dt.b, o.c1.b, o.c2.b);
          }
        }
      } else {
        o.sin = at(p[0], p[1], p[2]);
        o.sout = at(q[0], q[1], q[2]);
      }
      // (WALL: read only now, held through the pasts' halves these numbers would cost 20
      // registers)
      auto anew = [](const auto i) {
        if constexpr (GW >= LC_WALL) {
          return LcAnew(i);
        } else {
          return i;
        }
      };
      const unsigned ca = anew(c);
      const LcSeg ga = (GW >= LC_WALL) ? sg(anew(s)) : g;
      const LcOne xa = (GW >= LC_WALL) ? co(ca) : x;
      const float n[3] = {dir ? -ga.n[0] : ga.n[0], dir ? -ga.n[1] : ga.n[1],
                          dir ? -ga.n[2] : ga.n[2]};
      (void) n;
      o.chi = xa.chi;
      LcReal cl = xa.chi, ig = 1.0;
      (void) ig;
      o.xa = o.yi = 1.0;
      if constexpr (DOP) {
        // (as the sums have it: a sum in single precision depends on the order of the
        // axes)
        const LcReal b0 = xa.b[0], b1 = xa.b[1], b2 = xa.b[2];
        const LcReal gm = 1 - Kokkos::fma(static_cast<LcReal>(n[2]), b2,
                               Kokkos::fma(static_cast<LcReal>(n[1]), b1, n[0]*b0));
        const LcReal g2 = gm*gm, i2 = LcInv(g2);
        cl *= gm;
        o.xa = i2*i2;
        o.yi = g2*g2;
        ig = i2*gm;
      }
      o.d = cl*ga.len;
      if constexpr (GW >= LC_WALL) {o.sm = LcReal(0.5)*(o.t1 + o.t2);}
      if constexpr (TD) {
        const LcRate r = (GW >= LC_WALL) ? rt(ca) : rw_;
        const float xs = static_cast<float>(x.s);
        auto dv = [&](const float a0, const float a1, const float a2) {
          const float b0 = gs*a0, b1 = gs*a1, b2 = gs*a2;
          return LcTwo{Kokkos::fma(b0, r.a.g[0], xs*r.a.s) +
                           (b1*r.a.g[1] + b2*r.a.g[2]),
                       Kokkos::fma(b0, r.b.g[0], xs*r.b.s) +
                           (b1*r.b.g[1] + b2*r.b.g[2])};
        };
        o.l = static_cast<float>(ga.len);
        o.j = LcLen(o.l, xu);
        o.cv = {r.a.c, r.b.c};
        if constexpr (DOP) {   // (1 - b.n of the past over the present one's: 1 + y)
          auto du = [&](const float *b) {
            return Kokkos::fma(n[0], b[0], n[1]*b[1] + n[2]*b[2])*
                   static_cast<float>(ig);
          };
          const float ya = du(r.a.b), yb = du(r.b.b);
          auto xv = [&](const float y) {   // (1 - 1/(1 + y)^4)
            const float w = LcInv(1.0f + y);
            return y*w*(1.0f + w)*(1.0f + w*w);
          };
          o.cv = {r.a.c - ya*(1.0f - r.a.c), r.b.c - yb*(1.0f - r.b.c)};
          o.xv = {xv(ya), xv(yb)};
        }
        if constexpr (TD && GW >= LC_WALL) {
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
    // Sx between two crossings, one value for both and both ways: the reference the
    // stored exits are taken from
    auto cross = [&](const Cr &x, const Cr &y) {
      return Kokkos::fma(x.chi, x.sout, y.chi*y.sin)*LcInv(x.chi + y.chi);
    };
    unsigned c1_ = 0, c2_ = 0, c3_ = 0;   // (D.cnt: two counts of 16 bits each)
    auto put = [&](const Cr &c, const LcReal i, const LcReal d, const LcReal sx) {
      LcReal *v = &q.v(static_cast<int64_t>(c.e)*(3*n3) + c.k);   // (LcStore)
      v[0] = i;
      v[n3 + c.k] = d;
      v[n3 + c.k + 1] = sx;
    };
    int s = P.s;
    Cr c = get(s);
    float W0 = 0.0f, W1 = 0.0f, El = 0.0f;
    // the held lag: the present stretch h1 with its mean Vm and slope Vg (0: none held);
    // X twice the middle of the present crossing, he the stretch's last; Le, Lz the lag
    // and the lag by z (LcPts) summed since its first
    int h1 = P.h, X = 2*P.x, he = 0;   // (enter: X from four times the stretch's middle)
    LcTwo Vm = {0.0f, 0.0f}, Vg = Vm;
    float Le = 0.0f, Lz = 0.0f;
    // (the light itself: what goes on to the next crossing, < 0: its lag does; is the
    // past of this stretch held so, of which state; the sums over it of the light, and by
    // z)
    float Il = -1.0f, Ie = 0.0f, Iz = 0.0f;
    bool la_ = false, lb_ = false;
    (void) Il; (void) Ie; (void) Iz; (void) la_; (void) lb_; (void) c3_;
    auto dim = [](const LcReal i, const LcReal L) {   // (which of the two goes on)
      return (i < LcReal(0.5)*L) ? static_cast<float>(i) : -1.0f;
    };
    auto row = [&](const LcSpan &y) {return y.p*nw + 2*dir*nh + ah + a;};
    // (kp: the present part jp of the stretch, what x's light is above I^n's there, Dh;
    // the sum of w dI since its first crossing, and of w = len q l/(q l + d): what a
    // crossing of the depth d lets out of the light it had)
    int jp = -1;
    float Vu = 0.0f, Dh = 0.0f, Lu = 0.0f, Ll = 0.0f;
    auto rowp = [&](const LcSpan &y, const int j) {
      return y.p*nw + (4 + dir*kp + j)*nh + ah + a;
    };
    auto enter = [&]() {   // (a new stretch)
      const LcSpan y = pq(h1);
      he = dir ? y.s : y.t;
      X -= y.e;
      const int64_t r = row(y);
      Vm = Vg = {0.0f, 0.0f};
      if (held) {
        if (y.p < n0) {Vm.a = la0(r); Vg.a = la0(r + nh);}
        if (TWO && y.p < n1) {Vm.b = la1(r); Vg.b = la1(r + nh);}
      }
      if constexpr (TD) {
        la_ = DIM && LcIsLight(Vg.a);
        lb_ = DIM && TWO && LcIsLight(Vg.b);
        Ie = Iz = 0.0f;
      }
      Le = Lz = Lu = Ll = 0.0f;
      Vu = y.u;
      jp = -1;
    };
    auto part = [&]() {   // (the present crossing's)
      if (kp == 0) {return;}
      const int j = LcPart(X, Vu, kp);
      if (j == jp) {return;}
      jp = j;
      if (ONE) {
        const LcSpan y = pq(h1);
        Dh = (held && y.p < n0) ? la0(rowp(y, j)) : 0.0f;
      }
    };
    auto keepp = [&]() {
      // (0: a part of no length)
      lac(rowp(pq(h1), jp)) = (Ll >= LC_FMIN) ? Lu*LcInv(Ll) : 0.0f;
      Lu = Ll = 0.0f;
    };
    auto off = [&]() {return static_cast<float>(X);};
    auto lag = [&]() {
      LcTwo v = Vm + Vg*off();
      if (ONE) {v.b = v.a + Dh;}
      return v;
    };
    if constexpr (TD) {
      enter();
      part();
    }
    LcReal Sa, Dp;
    if (kind == 0) {
      const size_t sl = static_cast<size_t>(2*P.l + dir)*n3 + a;
      const LcCell z = stt(sl);
      Dp = z.chi;
      Sa = z.s;
      if constexpr (TD) {W0 = sr(2*sl); W1 = TWO ? sr(2*sl+1) : 0.0f;
        El = se(5*sl); Le = se(5*sl+1); Lz = se(5*sl+2);
        Lu = se(5*sl+3); Ll = se(5*sl+4);
        if (DIM) {
          Ie = sl_(3*sl); Iz = sl_(3*sl+1); Il = sl_(3*sl+2);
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
        Dp = (cut ? m0 : m1) ? (mf ? LcReal(0.0) : ei(2*(la + l) + dir,a) - Sa) :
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
        const LcReal dT = WALL ? 2.0*(c.t1 - c.sin) : c.sout - c.sin;
        if constexpr (GW >= LC_WALL) {
          Dp = c.xa*(c.sin - (c.t1 - c.sin)/(0.5*c.d*c.f1)) - Sa;
        } else {
          Dp = c.xa*(c.sin - dT/c.d) - Sa;
        }
        if constexpr (TD) {   // (the pasts' the same, and the lag at rest with them)
          const LcTwo hv = lag();
          // (TW: by the first half's own depth)
          const LcReal dd = (GW >= LC_WALL) ? c.d*c.f1 : c.d;
          const LcReal dw = (GW >= LC_WALL) ? 0.5*c.d*(c.f1 + c.f2) : c.d;
          const LcTwo cs_ = (GW >= LC_WALL) ? c.c1 : c.cv;
          // (d_: the change of S - S_V over the crossing, TW: by its first half; Tm, dm_:
          // the means of S and S - S_V less those where it starts)
          auto start = [&](const LcReal c_, const LcReal x_, const LcReal di,
                           const LcReal d_) {
            const LcReal y = di - (d_ - c_*dT)/(dd*(1 - c_));
            return static_cast<float>(c.xa*(y + x_*(c.sin - dT/dd - y)));
          };
          auto dR = [&](const float di, const float dh, const float dt) {
            return (TD && GW >= LC_WALL)
                       ? LcReal(2)*(dh - di)
                       : static_cast<LcReal>(dt) - static_cast<LcReal>(di);
          };
          W0 = start(cs_.a, c.xv.a, c.di.a, dR(c.di.a, c.dh.a, c.dt.a));
          W1 = (TWO && two) ? start(cs_.b, c.xv.b, c.di.b, dR(c.di.b, c.dh.b, c.dt.b))
                            : 0.0f;
          // (the time term is the crossing's: by the means of this light and the pasts')
          auto mean = [&](const LcReal x_, const LcReal di, const LcReal dh,
                          const LcReal dt) {
            if constexpr (TD && GW >= LC_WALL) {
              const LcReal a_ = 0.25*(di + dt) + 0.5*dh - di;
              const LcReal b_ = 0.25*(c.sin + c.sout) + 0.5*c.sm - c.sin;
              return c.xa*(a_ + x_*(b_ - a_));
            }
            return LcReal(0.5)*c.xa*((dt - di) + x_*(dT - (dt - di)));
          };
          const LcReal Ma = W0 + mean(c.xv.a, c.di.a, 0.5f*(c.dh.a + c.dg.a), c.dt.a);
          const LcReal Mb =
              (TWO && two) ? W1 + mean(c.xv.b, c.di.b, 0.5f*(c.dh.b + c.dg.b), c.dt.b)
                           : LcReal(0.0);
          const LcReal ql = now ? LcReal(0.0) : tq*c.l;
          const LcReal ev = MIX ? w0*hv.a + w1*hv.b : LcReal(hv.a);
          El = loc ? LcOfLoc(c.cv.b)*static_cast<float>(Sa) - static_cast<float>(Dp) :
               now ? hv.a : static_cast<float>(Kokkos::fmax(
                 (ql*ev - qr*c.l*(TWO ? w0*Ma + w1*Mb : Ma))/(ql + dw), -(Sa + Dp)));
          if (DIM && (la_ || lb_)) {   // (the same balance of the light itself)
            const LcReal L = Sa + Dp;
            const LcReal ia =
                Kokkos::fmax(la_ ? LcReal(hv.a) : L - Ma + hv.a, LcReal(0.0));
            const LcReal ib = !TWO ? (ONE ? Kokkos::fmax(ia + Dh, LcReal(0.0)) : ia) :
                Kokkos::fmax(lb_ ? LcReal(hv.b) : L - Mb + hv.b, LcReal(0.0));
            const LcReal io = Kokkos::fmax(w0*ia + w1*ib, LcReal(0.0));
            const LcReal i = now ? ia : (dw*L + ql*io)/(ql + dw);
            El = static_cast<float>(i - L);
            Il = dim(i, L);
          }
        }
        if (fresh) {   // (through the cut face: the cell below's exit)
          const bool k = DIM && Il >= 0.0f;
          put(b, k ? LcReal(Il) : Sa + Dp + El, k ? Il - Sa : Dp + El, Sa);
        }
      }
      if constexpr (GW % LC_WALL == LC_CART) {
        if (cut && beam) {
          Dp += bm(l,a);
          if (DIM && Il >= 0.0f) {Il += static_cast<float>(bm(l,a));}
        }
      }
      if (cut) {
        b0(static_cast<size_t>(core(l) - 1)*n3 + a) =
            LcCell{(DIM && Il >= 0.0f) ? Il - Sa : Dp + El, Sa};
      }
    }
    for (int m = P.n; ; ) {
      const int s1 = s + st;
      // (only a piece's last crossing can be the line's: its end and number are read
      // there)
      const int l = (m == 1) ? pc(p0 + t/n3).l : 0;
      const bool nxt = (m > 1) || (s1 != (dir ? s0(l) - 1 : s0(l+1)));
      // the source: the cell's own linear S at every depth (Sa, Sb are only the
      // reference)
      const LcReal Ta = c.sin, Tb = c.sout;
      LcReal dn, dm, p, h;   // (L: the exit's less Sb, the mean less <Sx>)
      LcReal sx = 0.0;   // (WALL: what S's shape has in the mean light)
      float dI = 0.0f, wI = c.l;   // (I^n's light less the new one, its weight: Lu, Ll)
      // (the lag, the one held by the formula's two
      // pasts, what the step adds to it)
      float Em = 0.0f, eo_ = 0.0f, de = 0.0f;
      bool li = false;   // (made of the light itself, il its mean)
      LcReal il = 0.0;
      (void) li; (void) il;
      const LcReal D0 = Dp + (Sa - Ta);
      // (TW: the light at the middle less S there; p,
      LcReal d1 = 0.0, p2 = 0.0, h2 = 0.0;
      (void) d1; (void) p2; (void) h2;        // h of the second half's depth,
      LcReal pa = 0.0, ha = 0.0;             // pa, ha of the first's)
      (void) pa; (void) ha;
      if constexpr (GW >= LC_WALL) {   // (each half its own depth)
        // (Tm: the two halves' mean)
        const LcReal Tm = c.sm, dh = 0.5*c.d, z = c.xa - 1;
        const LcReal za = z*Ta, zm = z*Tm, zb = z*Tb;
        const LcReal g1 = c.xa*(c.t1 - Ta), g2 = c.xa*(Tb - c.t2);
        LcReal t;
        // (two of LcCross; r1, r2: their means less the frame's part (xa - 1) S)
        LcGH(ks, dh*c.f1, t, p, h);
        LcReal u = D0 - za;
        const LcReal r1 = Kokkos::fma(u, p, -g1*h);
        u = Kokkos::fma(u, t, -g1*p) + c.xa*(c.t1 - c.t2);   // (entry of the second half,
                                                             // less its frame's part)
        const LcReal ta = t;
        (void) ta;
        if constexpr (TD) {d1 = u + z*c.t2; pa = p; ha = h;}
        LcGH(ks, dh*c.f2, t, p, h);
        const LcReal r2 = Kokkos::fma(u, p, -g2*h);
        dn = Kokkos::fma(u, t, Kokkos::fma(-g2, p, zb));
        if constexpr (TD) {   // (the lag: one step over both)
          // (both depths' numbers from the halves' own, all terms > 0: no third exponential)
          p2 = p; h2 = h;
          const LcReal wa = c.f1*LcInv(c.f1 + c.f2), wb = 1 - wa;
          h = Kokkos::fma(wa*wa, ha, wb*Kokkos::fma(wb, h2, wa*pa*p2));
          p = Kokkos::fma(wa, pa, wb*(ta*p2));
        }
        dm = 0.5*(r1 + r2) + 0.25*(za + zb) + 0.5*zm + (0.5*Tm - 0.25*(Ta + Tb));
        // What the crossing takes from the light is sum d_h <I - S>_h, d_h = phi_h t/2;
        // the cell's row counts chi (J' - S_c).  So this mean S leaves of each half's I -
        // S (over the source's frame shift, as LcBook's) the share phi_h
        const LcReal wd_ = 0.5*c.yi*((1 - c.f1)*r1 + (1 - c.f2)*r2);
        // (S's shape, by the share kept: out of the light)
        sx = c.xa*c.vx*LcLocal(static_cast<float>(c.d));
        qs(static_cast<int64_t>(c.e)*n3 + c.k) = wd_;
      } else {
        LcCross(ks, c.d, c.xa, Ta, Tb, D0, dn, dm, p, h);
      }
      const LcReal mn = Kokkos::fma(LcReal(0.5), Ta + Tb, dm);
      if constexpr (TD) {
        using Kokkos::fma;
        // the same crossing of the cells as they were: W on to its exit, its mean
        // (few numbers from double to float: each costs as much as several floats' sums)
        const float df = static_cast<float>((GW >= LC_WALL) ? 0.5*c.d*(c.f1 + c.f2)
                                                             : c.d),
                    yf = static_cast<float>(c.xa);
        const float pf = static_cast<float>(p), hf = static_cast<float>(h);
        const float af = static_cast<float>(Ta), bf = static_cast<float>(Tb);
        const float tf = fma(-df, pf, 1.0f), gf = yf*(bf - af);
        const float uf = fma(1.0f - yf, af, static_cast<float>(D0));
        LcTwo W = {W0, W1};
        LcTwo Wm_;
        if constexpr (TD && GW >= LC_WALL) {
          const float da = static_cast<float>(0.5*c.d*c.f1),
                      db = static_cast<float>(0.5*c.d*c.f2);
          const float qa = static_cast<float>(pa), ra = static_cast<float>(ha);
          const float qb = static_cast<float>(p2), rb_ = static_cast<float>(h2);
          const float ma = static_cast<float>(c.t1), mb = static_cast<float>(c.t2),
                      um = fma(1.0f - yf, mb, static_cast<float>(d1));
          const LcTwo a_ = LcCrossWas<TWO>(da, fma(-da, qa, 1.0f), qa, ra, yf, af, ma,
                                           uf, yf*(ma - af), c.c1, c.xv, c.di, c.dh,
                                           W);
          const LcTwo b_ = LcCrossWas<TWO>(db, fma(-db, qb, 1.0f), qb, rb_, yf, mb, bf,
                                           um, yf*(bf - mb), c.c2, c.xv, c.dg, c.dt,
                                           W);
          Wm_ = {0.5f*(a_.a + b_.a), 0.5f*(a_.b + b_.b)};
        } else {
          Wm_ = LcCrossWas<TWO>(df, tf, pf, hf, yf, af, bf, uf, gf, c.cv, c.xv, c.di,
                                c.dt, W);
        }
        W0 = W.a;
        W1 = (TWO && two) ? W.b : 0.0f;
        const float Wa = Wm_.a, Wb = (TWO && two) ? Wm_.b : 0.0f;
        // (by the first and the step to the second: w0 + w1 = 1 to the last bit, or what
        // does not change would grow by the floats' digits every step)
        const float Wm = TWO ? fma(v1, Wb - Wa, Wa) : Wa;
        // (the light itself: its sum in doubles, in a thin cell it is far below S)
        const float M = static_cast<float>(mn), X = static_cast<float>(Tb + dn);
        if (loc) {   // (E - L: cv.b is E/S - 1 there, LcLoad)
          const float r = LcOfLoc(c.cv.b);
          Em = r*static_cast<float>(0.5*(Ta + Tb)) - static_cast<float>(dm);
          de = Em;
          El = r*static_cast<float>(Tb) - static_cast<float>(dn);
          const LcReal rl = LcLocLight(c.cv.b), i = rl*(0.5*(Ta + Tb));
          Il = dim(rl*Tb, Tb + dn);
          if (i < 0.5*mn) {
            li = true;
            il = i;
            if constexpr (GW >= LC_WALL) {
              qs(static_cast<int64_t>(c.e)*n3 + c.k) =
                  0.5*c.yi*
                  ((1 - c.f1)*(i - 0.5*c.xa*(Ta + c.t1)) +
                   (1 - c.f2)*(i - 0.5*c.xa*(c.t2 + Tb)));
            }
          }
        } else if (DIM && !rest && (Il >= 0.0f || la_ || lb_)) {
          li = true;
          // (what enters, through the cell: once more the crossing of the steady light)
          const LcReal I0 = (Il >= 0.0f) ? LcReal(Il)
                                          : Kokkos::fmax(Dp + Sa + El, LcReal(0.0));
          LcReal M0, o0, ws = 0.0;
          if constexpr (GW >= LC_WALL) {
            const LcReal dh = 0.5*c.d, g1 = c.xa*(c.t1 - Ta), g2 = c.xa*(Tb - c.t2);
            const LcReal u1 = I0 - c.xa*Ta, r1 = fma(u1, pa, -g1*ha);
            const LcReal u2 = fma(u1, 1 - dh*c.f1*pa, -g1*pa) + c.xa*(c.t1 - c.t2);
            const LcReal r2 = fma(u2, p2, -g2*h2);
            M0 = 0.5*(r1 + r2) + c.xa*(0.25*(Ta + Tb) + 0.5*c.sm);
            o0 = fma(u2, 1 - dh*c.f2*p2, fma(-g2, p2, c.xa*Tb));
            ws = 0.5*c.yi*((1 - c.f1)*r1 + (1 - c.f2)*r2);
          } else {
            const LcReal g = c.xa*(Tb - Ta), u = I0 - c.xa*Ta;
            M0 = fma(u, p, fma(-g, h, 0.5*c.xa*(Ta + Tb)));
            o0 = fma(u, 1 - c.d*p, fma(-g, p, c.xa*Tb));
          }
          M0 = Kokkos::fmax(M0, LcReal(0.0));
          o0 = Kokkos::fmax(o0, LcReal(0.0));
          const LcTwo hv = lag();
          const float in = Kokkos::fmax(la_ ? hv.a : M - Wa + hv.a, 0.0f);
          const float old = ONE ? Kokkos::fmax(in + Dh, 0.0f) : !TWO ? in :
                            Kokkos::fmax(lb_ ? hv.b : M - Wb + hv.b, 0.0f);
          float ql = fma(qf, c.l, qn), io = in;
          if (ONE) {wI = (df + ql >= LC_FMIN) ? c.l*(ql*LcInv(df + ql)) : 0.0f;}
          if (MIX && two) {
            c2_ += LcOldMix(old, in, v1, v0, rf, static_cast<float>(M0), io, ql) ? 1u : 0u;
          }
          LcReal out;
          LcCrossLight((GW >= LC_WALL) ? 0.5*c.d*(c.f1 + c.f2) : c.d, ql, p, h, M0,
                       o0, io, il, out);
          if (now) {il = in;}
          eo_ = TWO ? fma(v1, hv.b - hv.a, hv.a) : hv.a;
          Em = static_cast<float>(il - mn);
          de = (la_ || lb_) ? Em : Em - eo_;
          dI = in - static_cast<float>(il);
          const LcReal L = Tb + dn;
          El = static_cast<float>(out - L);
          Il = dim(out, L);
          if constexpr (GW >= LC_WALL) {
            qs(static_cast<int64_t>(c.e)*n3 + c.k) =
                ws + 0.5*c.yi*((1 - c.f1) + (1 - c.f2))*(il - M0);
          }
        } else {
          float ql = fma(qf, c.l, qn), iq = 0.0f;
          if (ONE) {
            iq = (df + ql >= LC_FMIN) ? LcInv(df + ql) : 0.0f;
            wI = c.l*(ql*iq);
          }
          // (what enters of the lag: ep and et close its balance, d ep + et = El, by
          // themselves)
          const float ep = El*pf, et = fma(-df, ep, El), M0 = ep + M, o0 = et + X;
          const LcTwo hv = lag();
          eo_ = TWO ? fma(v1, hv.b - hv.a, hv.a) : ONE ? fma(v1, Dh, hv.a) : hv.a;
          float c0 = fma(qp*c.l, Wm, ql*(ep - eo_));
          bool same = !rest;   // (the formula's own past, nowhere cut at 0)
          const float in = M - Wa + hv.a, old = ONE ? in + Dh : M - Wb + hv.b;
          // (in nearly every crossing neither past is dark nor much brighter: one
          // question)
          if (MIX && two && !(in >= 0 && old >= 0 && fma(v1, old, v0*in) >= rf*in)) {
            const bool neg = (in < 0 || old < 0);
            float io;
            const bool mix = LcOldMix(Kokkos::fmax(old, 0.0f), Kokkos::fmax(in, 0.0f),
                                      v1, v0, rf, M0, io, ql);
            c0 = ql*(M0 - io);
            same = false;
            c2_ += (mix ? 1u : 0u) + (neg ? 0x10000u : 0u);
          }
          // light >= 0 (two: round-off alone)
          const float qm = ql*M0, ct = qm + (rest ? fma(df, M0, o0) : 0.0f);
          if (!(MIX && two)) {c2_ += (c0 > ct) ? 0x10000u : 0u;}
          // (a crossing of no length, where a line goes through an edge of the cells:
          // what enters leaves, and its mean is that)
          same = same && (c0 <= ct) && (df + ql >= LC_FMIN);
          c0 = Kokkos::fmin(c0, ct);
          float gm, gx;
          LcCrossTime(df, ql, pf, hf, M0, o0, c0, gm, gx);
          Em = ep + gm;
          // (the same balance as the past's light and what the crossing gains in the
          // step, in light less out light: ep + gm is the difference of two numbers 1/dt
          // times as large as that, and a crossing's own rounded p, h and d make its
          // error every step's alike)
          if (same) {
            de = fma(df, ep - eo_, -fma(qp*c.l, Wm, gx))*(ONE ? iq : LcInv(df + ql));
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
      // (the lag's part of the depth's: as L's, above)
      if constexpr (TD && GW >= LC_WALL) {
        if (!li) {
          qs(static_cast<int64_t>(c.e)*n3 + c.k) += 0.5*c.yi*((1 - c.f1) + (1 - c.f2))*Em;
        }
      }
      const LcReal im = (TD && li) ? il : mn + Em;
      c1_ += (im < 0);
      if constexpr (TD) {c3_ += (im < -Em);}   // (I < L/2)
      LcReal *v = &q.v(static_cast<int64_t>(c.e)*nq + c.k);   // (LcStore)
      if constexpr (GW >= LC_WALL) {v[0] = im - sx;} else {v[0] = im;}
      v += n3 + c.k;
      if constexpr (TD) {
        // (its change: from Em it would have lost Em's last digits.  By the whole-number
        // length that z is made of, LcPts: by the length itself a lag that is the same
        // everywhere got a slope, 1e-8 of it)
        const float le = static_cast<float>(c.j)*de;
        Le += le;
        Lz = Kokkos::fma(le, off(), Lz);
        if (DIM) {
          const float ie = static_cast<float>(c.j)*static_cast<float>(im);
          Ie += ie;
          Iz = Kokkos::fma(ie, off(), Iz);
        }
        // (or where the way ends in it, at the ray cut. Once: lac may be la0, whose
        // stretch is read by every piece that begins in it)
        if (keep && (s == he || (m == 1 && sg(s1).c < cc && sg(he).c < cc))) {
          const LcSpan y = pq(h1);
          const int64_t r = row(y);
          // (the pasts' own line and what its change adds: a stretch's rounded 1/length
          // would multiply the lag itself by the same number not quite 1 in every step.
          // The two changes first: the lag, thousands of times them at a short step, is
          // rounded once) (where the light itself was held Le and Lz are the lag anew)
          const bool n = la_ || lb_;
          const float e0 = n ? Le*y.v : TWO ?
              Vm.b + Kokkos::fma(v1 - 1.0f, Vm.b - Vm.a, Le*y.v) : Vm.a + Le*y.v;
          const float e1 = n ? Lz*y.w : TWO ?
              Vg.b + Kokkos::fma(v1 - 1.0f, Vg.b - Vg.a, Lz*y.w) : Vg.a + Lz*y.w;
          // (I < -e = L - I.  At rest: asked for the steady light, LcWalkRest)
          const bool k = DIM && (rest || Ie*y.v < -e0);
          lac(r) = k ? Ie*y.v : e0;
          lac(r + nh) = LcMark(k ? Iz*y.w : e1, k);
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
      // (the next crossing only now: nothing above needs it, and both at once would take
      // a quarter more registers)
      Cr n;
      if (nxt) {n = get(s1);}
      if constexpr (TD) {   // (the next one lies in the stretch's next part)
        if (nxt && Ll > 0.0f && LcPart(X + 2*st*n.j, Vu, kp) != jp) {keepp();}
      }
      LcReal Sb = nxt ? cross(c, n) : c.sout;
      if (m == 1 && nxt && ct > 0) {
        // (between a batch with the shared values and one without: the faces' sums need
        // one reference for both ways, and the two have none in common.  None: the gas is
        // thin)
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
          stt(sl) = LcCell{Dp, Sb};
          // (all to the last bit, the lag beside the light itself: where a piece ends is
          // the batches' choice)
          if constexpr (TD) {sr(2*sl) = W0; sr(2*sl+1) = W1;
            se(5*sl) = El; se(5*sl+1) = Le; se(5*sl+2) = Lz;
            se(5*sl+3) = Lu; se(5*sl+4) = Ll;
            if (DIM) {sl_(3*sl) = Ie; sl_(3*sl+1) = Iz; sl_(3*sl+2) = Il;}}
        } else if (m0 || m1) {
          eo(2*(la + l) + 1 - dir,a) = Sb + Dp;
          if constexpr (TD) {
            eo(2*(la + l) + 1 - dir,n3 + a) = W0;
            eo(2*(la + l) + 1 - dir,2*n3 + a) = W1;
            eo(2*(la + l) + 1 - dir,3*n3 + a) = El;
            eo(2*(la + l) + 1 - dir,4*n3 + a) = (DIM && Il >= 0.0f) ? LcReal(Il)
                                                                         : Sb + Dp + El;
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
      if (x > 0) {Kokkos::atomic_add(&cnt(t % LcData::NCNT,i), static_cast<Real>(x));}
    }
    if (TD && c3_ > 0) {
      Kokkos::atomic_add(&cnt(t % LcData::NCNT,4), static_cast<Real>(c3_));
    }
  });
}

// the walk's kernels: with the frame shifts, with the rates, of two pasts; what a
// kernel does not do costs it no registers
template <int G>
void RadiationVet::LcWalkAs(LcData &D, const bool dop, const bool td, const int ib,
                            const bool first) {
  if (D.rg[ib].p1 == D.rg[ib].p0) {return;}
  using W = void (RadiationVet::*)(LcData &, const int, const bool);
  using R = RadiationVet;
  static const W w[14] = {
    &R::LcWalk<G, false, false, 0, false>, &R::LcWalk<G, false, true, 0, false>,
    &R::LcWalk<G, false, true, 1, false>, &R::LcWalk<G, false, true, 2, false>,
    &R::LcWalk<G, false, true, 0, true>, &R::LcWalk<G, false, true, 1, true>,
    &R::LcWalk<G, false, true, 2, true>, &R::LcWalk<G, true, false, 0, false>,
    &R::LcWalk<G, true, true, 0, false>, &R::LcWalk<G, true, true, 1, false>,
    &R::LcWalk<G, true, true, 2, false>, &R::LcWalk<G, true, true, 0, true>,
    &R::LcWalk<G, true, true, 1, true>, &R::LcWalk<G, true, true, 2, true>};
  constexpr int GW = G + LC_WALL;
  static const W s[14] = {
    &R::LcWalk<GW, false, false, 0, false>, &R::LcWalk<GW, false, true, 0, false>,
    &R::LcWalk<GW, false, true, 1, false>, &R::LcWalk<GW, false, true, 2, false>,
    &R::LcWalk<GW, false, true, 0, true>, &R::LcWalk<GW, false, true, 1, true>,
    &R::LcWalk<GW, false, true, 2, true>, &R::LcWalk<GW, true, false, 0, false>,
    &R::LcWalk<GW, true, true, 0, false>, &R::LcWalk<GW, true, true, 1, false>,
    &R::LcWalk<GW, true, true, 2, false>, &R::LcWalk<GW, true, true, 0, true>,
    &R::LcWalk<GW, true, true, 1, true>, &R::LcWalk<GW, true, true, 2, true>};
  const int k = 7*dop + (!td ? 0 : 1 + 3*D.dim +
                         (D.loc ? 1 : D.wv == 0.0 ? 0 : D.one ? 2 : 1));
  (this->*(D.Wall(ib) ? s : w)[k])(D, ib, first);
}

}  // namespace radvet
#endif  // RAD_VET_CLOSURE_RAYS_LC_WALK_HPP_
