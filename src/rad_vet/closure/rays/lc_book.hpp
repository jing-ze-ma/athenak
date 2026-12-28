#ifndef RAD_VET_CLOSURE_RAYS_LC_BOOK_HPP_
#define RAD_VET_CLOSURE_RAYS_LC_BOOK_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file lc_book.hpp
//! \brief the light of a batch summed into cells and faces, one code for every mesh
//! (compiled in lc_sp.cpp, lc_cs.cpp, lc_cart.cpp)

#include <algorithm>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/lc_along.hpp"
#include "rad_vet/closure/rays/lc_data.hpp"

namespace radvet {

// a place's crossing (all lanes have the same)
template <int G> struct LcRows {
  DvceArray1D<LcRec> rc;
  DvceArray1D<unsigned> sx;
  DvceArray1D<LcSeg> sg;
  DvceArray1D<LcReal> lw, rw;
  KOKKOS_INLINE_FUNCTION LcReal W(const unsigned e) const {
    if constexpr (LcStep<G>::rec) {return rw(e);} else {return lw(sg(sx(e)/2).l);}
  }
  KOKKOS_INLINE_FUNCTION float X0(const unsigned e) const {   // (operator()'s x[0])
    if constexpr (LcStep<G>::rec) {
      return rc(e).x[0];
    } else {
      const unsigned s = sx(e)/2;
      return sg(s).xi[0] + sg(s).xi[3];
    }
  }
  KOKKOS_INLINE_FUNCTION float N0(const unsigned e) const {   // (n[0])
    if constexpr (LcStep<G>::rec) {
      return rc(e).n[0];
    } else {
      const unsigned y = sx(e);
      return ((y & 1u) ? -1.0f : 1.0f)*sg(y/2).n[0];
    }
  }
  KOKKOS_INLINE_FUNCTION LcRec operator()(const unsigned e) const {
    if constexpr (LcStep<G>::rec) {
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
      const LcSeg g = sg(y/2);
      const float z = (y & 1u) ? -1.0f : 1.0f;
      return {lw(g.l)*g.len, {z*g.n[0], z*g.n[1], z*g.n[2]},
              {g.xi[0] + g.xi[3], g.xi[1] + g.xi[4], g.xi[2] + g.xi[5]}};
    }
  }
};

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcAim
//! \brief component b of its own direction as the light of every crossing of batch ib
//! (not their exits'): LcData::aim's

template <int G>
void RadiationVet::LcAim(LcData &D, const int ib, const int b) {
  const LcRange R = D.rg[ib];
  const int n3 = D.n3;
  auto off = D.off;
  const LcStore q = {D.q, n3};
  const LcRows<G> rec = {D.rc, D.sx, D.sg, D.lw, D.rw};
  const size_t ob = 6*static_cast<size_t>(D.nc)*(2*R.f + R.go);
  const unsigned eb = R.e0;
  Kokkos::parallel_for("lc_aim", Kokkos::RangePolicy<DevExeSpace>(D.hs[R.i0].c0,
                                                                  D.hs[R.i1].c0),
  KOKKOS_LAMBDA(const int c) {
    const size_t oc = ob + 6*static_cast<size_t>(c);
    for (unsigned e = off(oc); e < off(oc + 6); ++e) {
      const LcReal n = rec(e).n[b];
      for (int k = 0; k < n3; ++k) {q.I(e - eb, k) = n;}
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcBook
//! \brief batch ib's cells: their crossings in the order of the places (no atomics); top:
//! the light entering through the outer face (its exits hold the net light); into us[lv].
//! A cell is written by its inward batch and added to by its outward one, a face the same
//! way: so the sums do not see where batches end.  sides: the faces too

template <int GW>
void RadiationVet::LcBook(LcData &D, const int ib, const Real top, const int lv,
                          const bool sides) {
  constexpr int G = GW % LC_WALL;
  if constexpr (GW < LC_WALL) {
    if (D.Wall(ib)) {
      LcBook<GW + LC_WALL>(D, ib, top, lv, sides);
      return;
    }
  }
  using St = LcStep<G>;
  const LcRange R = D.rg[ib];
  const int n1 = D.n1, n3 = D.n3, nc = D.nc;
  const LcCells ce = D.ce;
  auto sg = D.sg;
  auto lw = D.lw;
  auto iv = D.iv;
  auto ro = D.ro;
  const Real w0 = D.w;
  auto off = D.off;
  const LcStore q = {D.q, n3};
  auto u = D.us[lv];
  const LcMap mp = D.mp;
  auto co = D.co;
  const bool add = (R.go == 1);
  const size_t ob = 6*static_cast<size_t>(nc)*(2*R.f + R.go);
  const unsigned eb = R.e0;
  const LcReal tp = top;
  const int ic = D.ic;
  const int64_t t0 = static_cast<int64_t>(D.hs[R.i0].c0)*n3;
  const int64_t t1 = static_cast<int64_t>(D.hs[R.i1].c0)*n3;
  const int64_t tm = std::max(t0, static_cast<int64_t>(D.hs[std::min(ic, n1)].c0)*n3);
  const St st = LcLaneStep<G>(D);
  const bool one = (D.kd == 0);   // (its tallies lie by slot, slot after slot)
  const LcRows<G> rec = {D.rc, D.sx, D.sg, D.lw, D.rw};
  auto fm = D.fm;
  // two slim kernels, the moments and the faces: one of both needs 154 registers a thread
  // and leaves 3 warps of 16 to wait for the memory (ncu)
  auto ne = D.ne;
  auto qs = D.qs;   // (WALL)
  auto tn = D.tn;
  // (LcAtPlace, in every walk: uniform light's moments, D.iso, are made without the
  // walls)
  const bool nl = (GW % LC_WALL != LC_CART);
  // (WALL: every crossing's light with its own S flat, by the share it keeps of its own
  // light (the walk has done it, what is left in qs is the depth's part, which J' alone
  // takes), and one centred light for J', K, H and C1.  Of a direction's light the gas
  // emits the share a = 1 - (1 - e^-t)/t within the cell's own chord through its centre,
  // t = chi_l V/ max(A_f |n.n_f|): that much has S's slope, i loses a sl.  Linear in the
  // light and in S; both ways of a line lose the same, so H stays S's own difference. (By
  // the crossing's own depth instead a short one through a corner keeps its neighbour's
  // light at its place: E/J 2e-5 off in a linear S; by min(i, S)/max(i, S) star light as
  // bright as S is moved: vacuum J .0032 for .0012.  K/J read raw held S's slope times
  // the few lines' places and directions, C1 the slope itself as a distance from thermal
  // light.  The same share of the depth's part of J' (X): the depth between two centres
  // is that of light that diffuses, light that crosses a thin cell from elsewhere is
  // there whole, whatever its neighbours' kappa) (a thin batch, LcEmpty: as WALL where
  // the share a and the depth's part are 0)
  const bool cm = (GW >= LC_WALL), flat = R.thin;
  auto ar = D.ar;
  auto wn = D.nw;   // (nws values a cell from slot cw on)
  const int64_t cw = D.nw0/n3, nws = D.nws;
  auto ct = D.cs;
  Kokkos::parallel_for("lc_book", Kokkos::RangePolicy<DevExeSpace>(tm, std::max(t1, tm)),
  KOKKOS_LAMBDA(const int t) {
    (void) ne; (void) qs; (void) one;
    const int c = t/n3, k = t % n3;   // (the slot, the lane)
    const LcSlt pl = ce.sl(c);
    if constexpr (GW % LC_WALL == LC_CART) {
      if (ce.Off(ce.Pos(one ? static_cast<int64_t>(c)*ce.n : t))) {return;}
    }
    const size_t oc = ob + 6*static_cast<size_t>(c);
    unsigned e = off(oc);
    const unsigned e1 = off(oc + 6);
    if (add && e == e1) {return;}
    const auto fma = [](const Real x, const Real y, const Real z) {
      return Kokkos::fma(x, y, z);
    };
    const LcOne x = co(t);
    LcReal cn = 0.0, sn = 1.0;   // (cs: the eta normal in the cell's frame)
    if constexpr (GW % LC_WALL == LC_CS) {cn = ne(0,pl.o); sn = ne(1,pl.o);}
    const Real wv = w0*iv(c);
    const Real tn0 = tn(0,pl.o), tn1 = tn(1,pl.o), tn2 = tn(2,pl.o), tn3 = tn(3,pl.o);
    Real J = 0.0, C1 = 0.0, X = 0.0, K1 = 0.0, K2 = 0.0, K5 = 0.0;
    Real hp0 = 0.0, hp1 = 0.0, hp2 = 0.0, hm0 = 0.0, hm1 = 0.0, hm2 = 0.0;
    Real m0 = 0.0, m1 = 0.0, m2 = 0.0, p0 = 0.0, p1 = 0.0, p2 = 0.0, p3 = 0.0, p4 = 0.0,
         p5 = 0.0, p6 = 0.0, p7 = 0.0, p8 = 0.0;
    // (the light of a crossing, and one number of its record, are asked for four
    // crossings before their turn, the others' then being at hand: a thread that asks as
    // it goes waits for the memory a third of its time.  Two crossings a turn, and
    // nothing here that ends a turn early: one wait then serves both)
    constexpr int la = 4;
    LcReal ia[la+1] = {};
    float xa[la+1] = {};
    Real s0 = 0.0, s1 = 0.0, s2 = 0.0;
    float af[3] = {0.0f, 0.0f, 0.0f};   // (cm: 1/the depth across, along each axis)
    if (cm) {   // (a quarter of S's rises)
      const Real cv = x.chi/iv(c);   // (chi times the cell's volume)
      const LcArea A = ar(pl.r);
      auto by = [&](const Real a0, const Real a1) {
        return static_cast<float>(Kokkos::fmin(0.5*(a0 + a1)/cv, 1.0e30));
      };
      af[0] = by(A.r0, A.r1); af[1] = by(A.t0, A.t1); af[2] = by(A.p0, A.p1);
      const bool four = (nws == LC_NTD);
      const int z = four ? 4 : 1;   // (a lane's numbers of a place)
      const float *w = &wn((static_cast<int64_t>(t/n3) - cw)*nws*n3 + z*(t % n3));
      s0 = LcNodeSlope(w, z*n3, 0, four);
      s1 = LcNodeSlope(w, z*n3, 1, four);
      s2 = LcNodeSlope(w, z*n3, 2, four);
    }
    LcReal va[la+1] = {};   // (WALL: qs, the depth's part)
    (void) va; (void) flat;
    auto ask = [&](const int m, const unsigned r) {
      ia[m] = q.I(r - eb, k); xa[m] = rec.X0(r);
      if constexpr (GW >= LC_WALL) {va[m] = qs(static_cast<int64_t>(r - eb)*n3 + k);}
    };
    for (int m = 0; m < la && e < e1; ++m) {
      ask(m, (e + m < e1) ? e + m : e1 - 1);
    }
    #pragma unroll (2)
    for (; e < e1; ++e) {
      ask(la, (e + la < e1) ? e + la : e1 - 1);
      Real i0 = ia[0], sh = 1.0;
      LcRec g = rec(e);
      g.x[0] = xa[0];
      Real vx;
      if constexpr (GW >= LC_WALL) {
        vx = va[0];
        for (int m = 0; m < la; ++m) {va[m] = va[m+1];}
      } else {
        vx = flat ? 0.0
                  : 0.5*fma(g.x[2], x.g[2],
                            fma(g.x[1], x.g[1], g.x[0]*static_cast<Real>(x.g[0])));
      }
      for (int m = 0; m < la; ++m) {ia[m] = ia[m+1]; xa[m] = xa[m+1];}
      const Real L = g.wl*wv, n0 = g.n[0], n1_ = g.n[1], n2 = g.n[2];
      // (g0: the way's frame shift; y0 = 1/g0^4: S of the cell's frame seen from here)
      const Real g0 = 1.0 - fma(n2, x.b[2], fma(n1_, x.b[1], n0*x.b[0]));
      const Real r0 = LcInv(g0*g0), y0 = r0*r0;
      if (cm) {
        const Real sl = fma(g.x[2], s2, fma(g.x[1], s1, g.x[0]*s0));
        Real nc = n2;
        if constexpr (GW % LC_WALL == LC_CS) {nc = fma(cn, n1_, sn*n2);}
        const float d_ = Kokkos::fmax(
            af[0]*Kokkos::fabs(static_cast<float>(n0)),
            Kokkos::fmax(af[1]*Kokkos::fabs(static_cast<float>(n1_)),
                         af[2]*Kokkos::fabs(static_cast<float>(nc))));
        sh = LcLocal(static_cast<float>(g0)*LcInv(d_));
        i0 -= sl*y0*sh;
      }
      const Real a0 = L*i0;
      Real v[3] = {n0, n1_, n2};   // (as r is where the light is)
      if (nl) {LcAtPlace(tn0, tn1, tn2, tn3, g.x, v);}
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
        if constexpr (GW % LC_WALL == LC_CS) {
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
      // across it is no distance from thermal light, an opaque cell on a steep S is
      // thick)
      C1 = fma(L, Kokkos::fabs(fma(-vs, y0, i0)), C1);
      X = fma(L*x.chi*sh*(vx - x.o), g0*y0, X);   // (chi_l (S_l - S_c,l))
    }
    Real m[LC_F] = {J, K1, K2, K5, hp0, hp1, hp2, hm0, hm1, hm2, m0, m1, m2, p0, p1,
                           p2, p3, p4, p5, p6, p7, p8, C1, X};
    const LcPos gp = ce.Mesh(one ? static_cast<int64_t>(c)*ce.n : t);
    const int gm = mp.Gid(gp.i, gp.j, gp.k);
    const int64_t ua = one ? c : mp.At(LC_N, gm, gp.i, gp.j, gp.k);
    const int64_t un = one ? nc : mp.Num(gm);
    for (int r = 0; r < LC_F; ++r) {
      Real &y = u(ua + r*un);
      y = (add ? y : 0.0) + m[r];
    }
  });
  if (!sides) {return;}
  // the faces: a low one takes its two cells' exits, a high one that no cell above keeps
  // its own cell's (across a pole both)
  auto side =
      KOKKOS_LAMBDA(const int c, const int f, const int k, const bool out, Real *F) {
    Real D = 0.0, w = 0.0, h0 = 0.0, h1 = 0.0, h2 = 0.0;
    const unsigned e1 = off(ob + 6*static_cast<size_t>(c) + f + 1);
    unsigned e = off(ob + 6*static_cast<size_t>(c) + f);
    // (asked for before their turn, as the cell's light above)
    constexpr int la = 4;
    LcExit va[la+1] = {};
    float na[la+1] = {};
    LcReal wa[la+1] = {};
    auto ask = [&](const int m, const unsigned r) {
      va[m] = q.X(r - eb, k); wa[m] = rec.W(r);
      na[m] = (nl && f < 2) ? fm(r) : rec.N0(r);
    };
    for (int m = 0; m < la && e < e1; ++m) {ask(m, (e + m < e1) ? e + m : e1 - 1);}
    #pragma unroll (2)
    for (; e < e1; ++e) {
      ask(la, (e + la < e1) ? e + la : e1 - 1);
      const LcExit v = va[0];
      LcRec g = rec(e);
      g.n[0] = na[0];
      const LcReal lw_ = wa[0];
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
  Kokkos::parallel_for("lc_bookf", Kokkos::RangePolicy<DevExeSpace>(t0, t1),
  KOKKOS_LAMBDA(const int t) {
    const int c = t/n3, k = t % n3;
    const LcSlt pl = ce.sl(c);
    const LcShell h = ce.sh(pl.i);
    const int64_t tc = one ? static_cast<int64_t>(c)*ce.n : t;
    if constexpr (GW % LC_WALL == LC_CART) {if (ce.Off(ce.Pos(tc))) {return;}}
    if (add && pl.i < n1 - 1 && ce.sh(pl.i+1).n2 == h.n2) {
      // the light up: in the low r face of the cell above, the same slot of its shell
      const int up = ce.sh(pl.i+1).c0 - h.c0;
      const LcPos gp = ce.Mesh(tc + static_cast<int64_t>(up)*ce.n);
      const int gm = mp.Gid(gp.i, gp.j, gp.k);
      const int64_t un = one ? nc : mp.Num(gm);
      const int64_t ua = (one ? c + up : mp.At(LC_N, gm, gp.i, gp.j, gp.k)) + LC_F*un;
      Real L[5];
      side(c, 1, k, false, L);
      for (int r = 0; r < 5; ++r) {u(ua + r*un) += L[r];}
    }
    if (pl.i < ic) {return;}
    const LcPos gp = ce.Mesh(tc);
    const int gm = mp.Gid(gp.i, gp.j, gp.k);
    const int64_t ua = one ? c : mp.At(LC_N, gm, gp.i, gp.j, gp.k);
    const int64_t un = one ? nc : mp.Num(gm);
    for (int d = add ? 1 : 0; d < 3; ++d) {
      Real F[5], L[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
      side(c, 2*d, k, false, F);
      if (d == 2 || (d == 1 && (pl.j > 0 || ce.w[0] != 1))) {
        const LcPos p = ce.Pos(tc);
        const int64_t z = ce.Cell(ce.Next(p, 2*d));
        const bool ov = (G == LC_CS && ce.Over(p, 2*d));
        side(z/ce.n, ov ? ((2*d) ^ 6) : 2*d + 1, one ? 0 : z % ce.n, false, L);
        if (ov) {LcOver(2*d, L + 2);}
      }
      for (int r = 0; r < 5; ++r) {
        Real &y = u(ua + (LC_F+5*d+r)*un);
        y = (add ? y : 0.0) + ((r == 1) ? L[r] + F[r] : L[r] - F[r]);
      }
    }
  });
  const int z0 = D.hz[R.i0], z1 = D.hz[R.i1];
  if (z1 > z0) {
    auto hc = D.hc;
    auto bu = D.bus[lv];
    const int y0 = D.nct + D.nld;
    Kokkos::parallel_for("lc_bookh", Kokkos::RangePolicy<DevExeSpace>(z0*n3, z1*n3),
    KOKKOS_LAMBDA(const int t) {
      const int z = t/n3, k = t % n3, c = hc(z) % nc;
      const bool th = (hc(z) >= nc);
      const int f = th ? ((hc(z) >= 2*nc) ? 5 : 3) : 1;
      const LcSlt pl = ce.sl(c);
      if (pl.i < ic - (th ? 0 : 1)) {return;}
      Real F[5], L[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
      side(c, f, k, !th && pl.i == n1 - 1, F);
      if (th && ce.w[1] == 2) {
        const int64_t x =
            ce.Cell(ce.Next(ce.Pos(static_cast<int64_t>(c)*ce.n + (one ? 0 : k)), 3));
        side(x/ce.n, 2, one ? 0 : x % ce.n, false, L);
      }
      if (th && G == LC_CART) {   // (an open end: less what enters)
        const int64_t x = ce.Cell(ce.Next(ce.Pos(static_cast<int64_t>(c)*ce.n + k), f));
        side(x/ce.n, f ^ 1, one ? 0 : x % ce.n, false, L);
      }
      if (th && G == LC_CS) {   // (a panel's edge: both cells')
        const int64_t x =
            ce.Cell(ce.Next(ce.Pos(static_cast<int64_t>(c)*ce.n + (one ? 0 : k)), f));
        side(x/ce.n, f ^ 6, one ? 0 : x % ce.n, false, L);
        LcOver(f, L + 2);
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
    Kokkos::parallel_for("lc_land", Kokkos::RangePolicy<DevExeSpace>(0, D.nld*n3),
    KOKKOS_LAMBDA(const int t) {
      const int z = t/n3, k = t % n3, i = ldi(z)/2, f = ldi(z) % 2;
      // (whence it comes: up through r-, down through r+)
      const int is = i + (f ? 1 : -1);
      if (go != 1 - f || is < i0 || is >= i1 || i < ic - 1) {return;}
      Real F[5] = {0.0};
      for (unsigned e = lof(ol+z); e < lof(ol+z+1); ++e) {
        const unsigned y = le(e,1);
        const LcSeg g = sg(y/2);   // (where it enters)
        const LcSeg o = sg((y & 1u) ? y/2 + 1 : y/2 - 1);
        const LcExit v = q.X(le(e,0) - eb, st.To(st.From(k, g.dk), o.dk));
        const LcReal wq = lw(g.l), sn = (y & 1u) ? -1.0 : 1.0;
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
  Kokkos::parallel_for("lc_bookcut", Kokkos::RangePolicy<DevExeSpace>(0, nct*n3),
  KOKKOS_LAMBDA(const int t) {
    const int j = t/n3, k = t % n3;
    Real F[5] = {0.0};
    for (unsigned e = bo(bj+j); e < bo(bj+j+1); ++e) {
      const int a = st.From(k, bdk(e));
      const LcCell v = b0(static_cast<size_t>(e)*n3 + a);
      F[0] += bwq(e)*v.chi;
      const Real w = bwq(e)*(static_cast<Real>(v.chi) + v.s);
      F[1] += w;
      for (int r = 0; r < 3; ++r) {F[2+r] += w*bf(e,r);}
    }
    for (int r = 0; r < 5; ++r) {bu(r,t) = F[r];}
  });
}

}  // namespace radvet
#endif  // RAD_VET_CLOSURE_RAYS_LC_BOOK_HPP_
