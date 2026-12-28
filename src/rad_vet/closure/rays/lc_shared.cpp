//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file lc_shared.cpp
//! \brief the values of the source that the cells around a face, an edge or a corner
//! share, and the shells whose light does not feel them (LcEmpty)
//!
//! A cell's S up to the places it shares with others:
//!   S_n = S + s (E_n - E) >= 0, s = dS/dE of gas in balance with its light (1; T held:
//!   the scattered part), E_n the one value of E at a face, an edge, a corner of all
//!   cells that touch there, by 1/delta (at a face: the line in tau between the two
//!   centres).  (The faces' rises added up at an edge would give each cell its own value
//!   there: a cell above its neighbours falls below them at its corners and takes light
//!   from them, and cell-to-cell differences in thick gas grow.)
//!
//!  called from: rays/lc_source.cpp, rays/lc_shell.cpp, rays/lc_pass.cpp (LcWindow)

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <limits>
#include <string>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_kirch.hpp"
#include "rad_vet/matter/rad_vet_opacity.hpp"
#include "rad_vet/closure/rays/lc_data.hpp"
#include "rad_vet/closure/rays/lc_ranks.hpp"

namespace radvet {

namespace {

// what the values shared at a cell's 27 places are above its own (LcNodes), of the cells
// at(t). At the lines' two ends and at an open side no cell lies beyond: the value goes
// on as it came to the cell's middle (level there, the light of an opaque end cell held
// no flux: first order). One S at a shared place, the cells' own values S + s (E_n - E)
// there by their depths; each cell goes to it by 1 - e^-t of its own depth t: an opaque
// cell's surface is its own beside a thin one, which keeps its own S.  (Were each cell to
// hold its S - E at all its faces, a step of S would lie between opaque cells there, 3/4
// step/(dB/dtau) of the flux)
struct LcHolds {   // (chi, E, S, dS/dE; Rise's)
  Real chi, s, o, g, u[3];
};

struct LcGas {Real x, d, s;};   // (ln chi, ln rho, 4 ln T)

struct LcSharer {
  int n1;
  bool one, per, m0, m1;   // (per: with both m)
  LcCells ce;
  DvceArray1D<LcReal> hr, iv;
  VetKapLaw kap;
  explicit LcSharer(const LcData &D) :
    n1(D.n1), one(D.kd == 0), per(D.per), m0(D.mir[0]), m1(D.mir[1]),
    ce(D.ce), hr(D.hr), iv(D.iv), kap(D.kap) {}
  KOKKOS_INLINE_FUNCTION LcPos Pos(const int64_t t) const {
    return ce.Pos(one ? t*ce.n : t);
  }
  // the cell of shell ii in the column of x, a place of shell x.i
  template <class A>
  KOKKOS_INLINE_FUNCTION
  LcHolds Column(const A &at, const LcPos &x, const int ii) const {
    auto cell = [&](const LcPos &y) {return at(one ? ce.Cell(y)/ce.n : ce.Cell(y));};
    LcPos a = x;
    a.i = ii;
    const int n0 = ce.sh(x.i).n2, n2 = ce.sh(ii).n2;
    if (n2 == n0) {return cell(a);}
    if (n2 < n0) {
      const int q = n0/n2;
      a.j = x.j/q;
      a.k = ce.flat ? x.k : x.k/q;
      return cell(a);
    }
    const int q = n2/n0, q3 = ce.flat ? 1 : q;
    LcHolds o = {0.0, 0.0, 0.0, 0.0, {0.0, 0.0, 0.0}};
    Real v = 0.0;
    for (int b = 0; b < q*q3; ++b) {
      a.j = x.j*q + b/q3;
      a.k = x.k*q3 + b % q3;
      const LcHolds e = cell(a);
      const Real y = 1.0/iv(ce.Cell(a)/ce.n);
      v += y;
      o.chi += y*e.chi;
      o.s += y*e.s;
      o.o += y*e.o;
      o.g += y*e.g;
      for (int d = 0; d < 3; ++d) {o.u[d] += y*e.u[d];}
    }
    o.chi /= v;
    o.s /= v;
    o.o /= v;
    o.g /= v;
    for (int d = 0; d < 3; ++d) {o.u[d] /= v;}
    return o;
  }
  // By how much the gas of cell p is brighter at its high face along r, theta, phi than
  // at its centre (darker at the low one): towards either face E changes by its share, by
  // the two cells' depths, of the step to the next centre; the smaller of the two
  // changes, 0 where they differ in sign.  Along E linear in depth both are the cell's
  // own rise; beside a wall, and in a lone cold cell, 0
  template <class A>
  KOKKOS_INLINE_FUNCTION
  void Rise(const int64_t t, const LcPos &p, const A &at, float (&u)[3]) const {
    const LcHolds c0 = at(t);
    const Real h0 = 1.0/LcNodeW(c0.chi, 0.5*hr(p.i));
    auto to = [&](const LcHolds &y, const int ii) {
      return (y.s - c0.s)*h0/(h0 + 1.0/LcNodeW(y.chi, 0.5*hr(ii)));
    };
    for (int d = 0; d < 3; ++d) {
      Real v[2] = {0.0, 0.0};
      bool on[2] = {true, true};
      for (int e = 0; e < 2; ++e) {
        if (d == 0) {
          int ii = p.i + 2*e - 1;
          if (per) {ii = (ii + n1) % n1;}
          if (ii < 0 || ii >= n1) {
            on[e] = e ? m1 : m0;   // (a mirror: the cell itself)
          } else {
            v[e] = to(Column(at, p, ii), ii);
          }
        } else if (!one) {
          const LcPos x = ce.Next(p, 2*d + e);
          on[e] = !ce.Off(x);
          if (on[e]) {v[e] = to(at(ce.Cell(x)), p.i);}
        }
      }
      // (open: as across)
      const Real lo = on[0] ? -v[0] : v[1], hi = on[1] ? v[1] : -v[0];
      u[d] = static_cast<float>(
          (lo*hi > 0.0) ? ((Kokkos::fabs(lo) < Kokkos::fabs(hi)) ? lo : hi) : 0.0);
    }
  }
  // f(b, c, x, on, gb, gc) for the 9 columns b, c = 0, 1, 2 (theta, phi) around cell p: x
  // p's neighbour there, on: there is one; gb, gc its own faces towards the place
  template <class F>
  KOKKOS_INLINE_FUNCTION
  void Around(const LcPos &p, const F &f_) const {
    for (int b = 0; b < 3; ++b) {
      for (int c = 0; c < 3; ++c) {
        LcPos x = p;
        bool on = true;
        int gb = 3, gc = 5;   // (the cell's own face towards the place, or its high one)
        if (!one) {
          const int fb = (b == 2) ? 3 : 2, fc = (c == 2) ? 5 : 4;
          if (b != 1) {
            x = ce.Next(p, fb);
            gb = ce.Back(p, fb);
            if (ce.Over(p, fb)) {gc ^= 6;}
          }
          if (c != 1) {
            // (behind a quarter's edge theta and phi have changed places)
            const bool ov = (b != 1) && ce.Over(p, fb);
            const int f = ov ? fc - 2 : fc;
            gc = ce.Back(x, f);
            if (ce.Over(x, f)) {gb ^= 6;}
            x = ce.Next(x, f);
            if (b != 1 && ce.g == LC_CS) {
              const int64_t z = ce.Cell(x);
              on = (z != ce.Cell(ce.Next(p, fb)) && z != ce.Cell(ce.Next(p, fc)));
            }
          }
          on = on && !ce.Off(x);
        } else {
          on = (b == 1 && c == 1);
        }
        f_(b, c, x, on, gb, gc);
      }
    }
  }
  // the values at a line end and at an open side: as they came to the cell's middle
  KOKKOS_INLINE_FUNCTION
  void Ends(const LcPos &p, Real (&s)[LC_NW]) const {
    for (int e = 0; e < 9 && n1 > 1; ++e) {
      if (p.i == 0 && !m0) {s[e] = 2.0*s[9+e] - s[18+e];}
      if (p.i == n1 - 1 && !m1) {s[18+e] = 2.0*s[9+e] - s[e];}
    }
    for (int f = 2; f < 6 && (ce.op[0] || ce.op[1]); ++f) {
      if (one || !ce.Off(ce.Next(p, f))) {continue;}
      const int d = (f < 4) ? 3 : 1, g = (f & 1) ? -d : d;   // (inwards)
      for (int e = 0; e < LC_NW; ++e) {
        if ((e/d) % 3 == ((f & 1) ? 2 : 0)) {s[e] = 2.0*s[e+g] - s[e+2*g];}
      }
    }
  }
  // Get's values without what light that crosses a clear cell takes off and without an
  // opaque cell's own way to them; returned: what these two can change of any of them at
  // most.  (The first is a mean of (E_n - E)+ e^-delta less the deepest cell's, both
  // within the range of E around the cell; the second is 1 - e^-t of what S and s E
  // differ)
  template <class A>
  KOKKOS_INLINE_FUNCTION Real Near(const int64_t t, const LcPos &p, const A &at,
                                   Real (&s)[LC_NW], Real &r) const {
    const LcHolds c0 = at(t);
    Real w[LC_NW], lo = 0.0, hi = 0.0, D = 0.0, o = 0.0, g = Kokkos::fabs(c0.g);
    Around(p, [&](const int b, const int c, const LcPos &x, const bool on, const int,
                  const int) {
      for (int a = 0; a < 3; ++a) {
        const int e = 9*a + 3*b + c, ii = p.i + a - 1;
        w[e] = s[e] = 0.0;
        if (!on || ii < 0 || ii >= n1) {continue;}
        const LcHolds y = Column(at, x, ii);
        const Real v = y.s - c0.s;
        w[e] = LcNodeW(y.chi, 0.5*hr(ii));
        s[e] = w[e]*v;
        lo = Kokkos::fmin(lo, v);
        hi = Kokkos::fmax(hi, v);
        D = Kokkos::fmax(D, 1.0/w[e]);
        o = Kokkos::fmax(o, Kokkos::fabs(y.o - c0.o));
        g = Kokkos::fmax(g, Kokkos::fabs(y.g));
      }
    });
    for (int d = 1; d <= 9; d *= 3) {
      for (int e = 0; e < LC_NW; ++e) {
        const int m = (e/d) % 3;
        if (m != 1) {
          const int n = e + (1 - m)*d;
          w[e] += w[n];
          s[e] += s[n];
        }
      }
    }
    for (int e = 0; e < LC_NW; ++e) {s[e] *= c0.g/w[e];}
    Ends(p, s);
    r = g*(hi - lo);
    // (an end's value: up to three of the others)
    return 3.0*(Kokkos::fmin(D, 1.0)*r + Kokkos::fmin(c0.chi*hr(p.i), 1.0)*(o + 2.0*r));
  }
  template <class A>
  KOKKOS_INLINE_FUNCTION
  void Get(const int64_t t, const LcPos &p, const A &at, Real (&s)[LC_NW]) const {
    const LcHolds c0 = at(t);
    Real wm[LC_NW], sm[LC_NW], gm[LC_NW];   // of delta, delta (S - s E), delta s
    // (a cell's own E, 1/delta, delta,
    Real en[LC_NW], w1[LC_NW], de[LC_NW], ex[LC_NW];
    // e^-delta; the largest of these)
    Real clear = 0.0;
    // (its rise towards the place, along an axis it lies in the middle of
    // to the high side)
    float up[LC_NW][3];
    Real w[LC_NW];   // sums of 1/delta, S/delta
    Around(p, [&](const int b, const int c, const LcPos &x, const bool on, const int gb,
                  const int gc) {
      for (int a = 0; a < 3; ++a) {
        const int e = 9*a + 3*b + c, i_ = p.i + a - 1;
        const int ii = !per ? i_ : ((i_ < 0) ? n1 - 1 : ((i_ == n1) ? 0 : i_));
        w[e] = s[e] = wm[e] = sm[e] = gm[e] = 0.0;
        en[e] = w1[e] = 0.0;
        if (!on || ii < 0 || ii >= n1) {continue;}
        const LcHolds y = Column(at, x, ii);
        w[e] = LcNodeW(y.chi, 0.5*hr(ii));
        s[e] = w[e]*(y.s - c0.s);
        wm[e] = 1.0/w[e];
        gm[e] = wm[e]*y.g;
        sm[e] = wm[e]*(y.o - c0.o) - gm[e]*(y.s - c0.s);
        en[e] = y.s - c0.s;
        w1[e] = w[e];
        de[e] = wm[e];
        ex[e] = Kokkos::exp(-de[e]);
        clear = Kokkos::fmax(clear, ex[e]);
        up[e][0] = (a == 2) ? -y.u[0] : y.u[0];
        up[e][1] = (gb & 1) ? y.u[gb/2] : -y.u[gb/2];
        up[e][2] = (gc & 1) ? y.u[gc/2] : -y.u[gc/2];
      }
    });
    for (int d = 1; d <= 9; d *= 3) {   // (a side takes in the middle: phi, theta, r)
      for (int e = 0; e < LC_NW; ++e) {
        const int m = (e/d) % 3;
        if (m != 1) {
          const int o = e + (1 - m)*d;
          w[e] += w[o];
          s[e] += s[o];
          wm[e] += wm[o];
          sm[e] += sm[o];
          gm[e] += gm[o];
        }
      }
    }
    // Light that only crosses a clear cell does not fall on an opaque one beside it: what
    // a cell is brighter at the place (E_n there, by its own Rise) than the gas (the E_n
    // by the depths themselves) counts there less the share that crosses it and not the
    // deepest cell at the place, e^-delta - e^-D.  Nothing where E is linear in depth,
    // whatever the depths, and between cells alike in depth.  E_n stays between the least
    // and the greatest E of the cells at the place: at an edge or a corner the rises
    // along two or three axes add up, at a front to more than any cell there holds.  (E
    // at the centres in place of E_n: up to .5 % of the flux where the hotter one of two
    // cells ~4 deep is the thinner.)  One value for all cells there.  (clear 0: no light
    // crosses any of them)
    for (int e = 0; clear > 0.0 && e < LC_NW; ++e) {
      const int a[3] = {e/9, (e/3) % 3, e % 3};
      Real D = 0.0, m = 0.0, r = 0.0, o = 0.0, g = 0.0, lo = 1.0e300, hi = -1.0e300;
      for (int l = 0; l < 3; ++l) {   // (the range of the E_n; the gas's E; the sum)
        // (its cells: along each axis the side's, the middle's)
        for (int z = 0; z < 8; ++z) {
          if (((z & 4) && a[0] == 1) || ((z & 2) && a[1] == 1) ||
              ((z & 1) && a[2] == 1)) {
            continue;
          }
          const int n = 9*((z & 4) ? 1 : a[0]) + 3*((z & 2) ? 1 : a[1]) +
                        ((z & 1) ? 1 : a[2]);
          if (!(w1[n] > 0.0)) {continue;}
          if (l == 0) {
            lo = Kokkos::fmin(lo, en[n]);
            hi = Kokkos::fmax(hi, en[n]);
            continue;
          }
          Real v = en[n];
          for (int d = 0; d < 3; ++d) {
            if (a[d] != 1) {v += ((z & (4 >> d)) && a[d] == 0) ? -up[n][d] : up[n][d];}
          }
          v = Kokkos::fmin(Kokkos::fmax(v, lo), hi);
          if (l == 1) {
            if (de[n] > D) {
              D = de[n];
              g = ex[n];
            }
            m += de[n];
            r += de[n]*v;
          } else {
            o += Kokkos::fmax(v - r, 0.0)*w1[n]*(ex[n] - g);
          }
        }
        if (l == 1) {r /= m;}
      }
      s[e] -= o;
    }
    for (int e = 0; e < LC_NW; ++e) {s[e] /= w[e];}
    Ends(p, s);
    const Real q = -Kokkos::expm1(-c0.chi*hr(p.i));
    for (int e = 0; e < LC_NW; ++e) {   // (of what is shared to the cell's S)
      const Real y = c0.g*s[e];
      s[e] = y + q*((sm[e] + gm[e]*s[e])/wm[e] - y);
    }
  }
  // one over the depths from cell t at p to the six neighbours' centres, those over
  // t_a + t_b (VetKirch; no cell there: 1), of the gas own(cell)
  template <class A>
  KOKKOS_INLINE_FUNCTION
  void Depths(const int64_t t, const LcPos &p, const A &own, float (&ph)[6]) const {
    auto gas = [&](const LcPos &x) {return own(one ? ce.Cell(x)/ce.n : ce.Cell(x));};
    auto side = [&](const LcPos &x) {   // (as column: finer cells by their mean)
      LcPos a = x;
      const int n0 = ce.sh(p.i).n2, n2 = ce.sh(x.i).n2;
      if (n2 <= n0) {
        a.j = x.j/(n0/n2);
        a.k = x.k/(n0/n2);
        return gas(a);
      }
      const int q = n2/n0;
      LcGas o = {0.0, 0.0, 0.0};
      for (int b = 0; b < q*q; ++b) {
        a.j = x.j*q + b/q;
        a.k = x.k*q + b % q;
        const LcGas e = gas(a);
        o.x += e.x/(q*q);
        o.d += e.d/(q*q);
        o.s += e.s/(q*q);
      }
      return o;
    };
    const LcGas g0 = own(t);
    const Real o0 = kap(g0.d, g0.s);
    for (int f = 0; f < 6; ++f) {
      ph[f] = 1.0f;
      LcPos x = p;
      Real h0 = 1.0, h1 = 1.0;   // (in one shell the widths are alike)
      if (f < 2) {
        x.i = p.i + 2*f - 1;
        if (per) {x.i = (x.i + n1) % n1;}
        if (x.i < 0 || x.i >= n1) {continue;}
        h0 = hr(p.i);
        h1 = hr(x.i);
      } else {
        if (one) {continue;}
        x = ce.Next(p, f);
        if (ce.Off(x)) {continue;}
      }
      const LcGas g = (f < 2) ? side(x) : gas(x);
      ph[f] = static_cast<float>(
          1.0/VetKirch(kap, {g0.d, g0.s, g0.x - g0.d, o0},
                       {g.d, g.s, g.x - g.d, (g.d == g0.d) ? o0 : kap(g.d, g.s)},
                       h0*exp(g0.x), h1*exp(g.x)));
    }
  }
};

// what a cell shares (LcHolds) in state q: 0 now, 1, 2 the past ones
struct LcHeld {
  DvceArray1D<LcCell> cs;
  DvceArray1D<Real> eg;
  DvceArray1D<LcRate> rt;
  KOKKOS_INLINE_FUNCTION LcHolds operator()(const int64_t c, const int q) const {
    LcHolds y = {cs(c).chi, eg(2*c), cs(c).s, eg(2*c+1), {0.0, 0.0, 0.0}};
    if (q > 0) {
      const LcRate r = rt(c);
      const LcWas &z = (q == 1) ? r.a : r.b;
      y.chi *= 1 - static_cast<LcReal>(z.g[2]);
      y.s *= 1 - static_cast<LcReal>(z.g[0]);
      y.o *= 1 - static_cast<LcReal>(z.s);
      y.g -= z.g[1];
    }
    return y;
  }
};

//----------------------------------------------------------------------------------------
//! \fn DvceArray1D<float> LcRises
//! \brief n floats for LcSharer::Rise while the shared values are made: in the store of
//! the batch's light, which holds none then, before the shared values if they lie in it
//! (LcWindow)

DvceArray1D<float> LcRises(LcData &D, const int64_t n) {
  float *q = reinterpret_cast<float *>(D.q.data()), *w = D.nw.data();
  int64_t m = D.q.size()*(sizeof(LcReal)/sizeof(float));
  if (std::less_equal<float *>()(q, w) && std::less<float *>()(w, q + m)) {m = w - q;}
  if (n <= m) {return DvceArray1D<float>(q, n);}
  if (static_cast<int64_t>(D.ri.size()) < n) {
    D.ri = DvceArray1D<float>();
    D.ri = DvceArray1D<float>("lc_ri", n);
  }
  return D.ri;
}

}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void LcEmpty
//! \brief [D.it, D.iz): the shells whose light does not feel the values the cells share.
//! There the walk and the tallies are those of the cell's own linear S (Wall) and no
//! values are made. By a crossing of length l that changes the light, over E, by less
//! than chi l times
//!   the most that S' differs from the cell's own linear S at any of the 27 places,
//!   |phi - 1| (E + S), phi the depth's factors,
//!   and of either past state the most that S - S_V differs from the cell's own, and
//!   phi_V;
//! and what the tallies take off J for S's shape by chi l times the range of S around the
//! cell. The largest of all this in any cell of a shell, now, from the values themselves
//! (Near, Depths), times the longest way that a line can have in the shells, in and out:
//! over all of them less than ray_cut_err, the error the ray cut leaves at the thick end,
//! for every line.  Of the rows of shells for which this holds, the longest.  Left out:
//! chi l squared, and the digits of the sums themselves.  One cell is enough to show that
//! a shell is not in such a row: some cells of each first, then all those of the shells
//! that are left

void LcEmpty(LcData &D, const bool dop, const Real err, const int verbose) {
  if (D.kd == 0 || D.per || D.mir[1]) {return;}
  const int n1 = D.n1, n3 = D.n3;
  const LcSharer sh(D);
  const LcCells ce = D.ce;
  auto cs = D.cs;
  auto gd = D.gd;
  auto eg = D.eg;
  auto rt = D.rt;
  auto be = D.be;
  auto gs = D.gs;
  const int64_t ne = D.nge;
  const bool td = (rt.size() > 0);
  const int ns = (!td || D.qr == 0.0) ? 1 : ((D.wv != 0.0 && !D.one) ? 3 : 2);
  // (not the first shell walked: a line that starts there has S's slope over the cell's
  // depth)
  const int lo = std::max(D.ic, 0) + 1;
  // (r: of what changes the light along a line; b: of what the cell's own tally takes
  // off. Every rank has all cells: each looks at its part of the slots so, every st-th
  // cell)
  if (D.tso.extent_int(0) != D.nc) {
    D.top = Kokkos::View<Real *[2], DevMemSpace>("lc_thin", D.nc);
    D.tso = DvceArray1D<int>("lc_slots", D.nc);
  } else {
    Kokkos::deep_copy(DevExeSpace(), D.top, 0.0);
  }
  auto top = D.top;
  auto so = D.tso;
  auto hso = Kokkos::create_mirror_view(so);
  auto look = [&](const int64_t nso, const int st) {
  Kokkos::deep_copy(DevExeSpace(), so, hso);
  const int64_t c0 = nso*n3/st*D.me/D.nr, c1 = nso*n3/st*(D.me + 1)/D.nr;
  Kokkos::parallel_for("lc_thin", Kokkos::RangePolicy<DevExeSpace,
                       Kokkos::IndexType<int64_t>>(c0, c1),
  KOKKOS_LAMBDA(const int64_t w_) {
    const int64_t t = static_cast<int64_t>(so(w_*st/n3))*n3 + w_*st % n3;
    const LcPos p = sh.Pos(t);
    if (ce.Off(p)) {return;}
    auto hold = [&](const int64_t c, const int q) {
      LcHolds y = {cs(c).chi, eg(ne*c), cs(c).s, eg(ne*c+1), {0.0, 0.0, 0.0}};
      if (q > 0) {
        const LcRate z_ = rt(c);
        const LcWas &z = (q == 1) ? z_.a : z_.b;
        y.chi *= 1 - static_cast<LcReal>(z.g[2]);
        y.s *= 1 - static_cast<LcReal>(z.g[0]);
        y.o *= 1 - static_cast<LcReal>(z.s);
        y.g -= z.g[1];
      }
      return y;
    };
    const LcCell x = cs(t);
    const LcSlope g = gd(t);
    const Real E = eg(ne*t);
    Real v[LC_NW], y[LC_NW], d = 0.0, r = 0.0, o = 0.0, f = 0.0, X = x.chi;
    for (int q = 0; q < ns; ++q) {
      Real z;
      auto at = [&](const int64_t c) {return hold(c, q);};
      o += sh.Near(t, p, at, y, z);
      r = Kokkos::fmax(r, z);
      Real u = 0.0;
      for (int e = 0; e < LC_NW; ++e) {
        const Real l = (e/9 - 1)*g.a + ((e/3) % 3 - 1)*g.b + (e % 3 - 1)*g.c;
        u = Kokkos::fmax(u, Kokkos::fabs(y[e] - ((q == 0) ? l : v[e])));
        if (q == 0) {v[e] = y[e];}
      }
      d += u;
      float ph[6];
      sh.Depths(
          t, p,
          [&](const int64_t c) {
            if (!td) {
              return LcGas{log(static_cast<Real>(cs(c).chi)), eg(ne*c+2),
                           eg(ne*c+3)};
            }
            const Real a = gs(6*c + 2*q), b = gs(6*c + 2*q + 1);
            return LcGas{log(at(c).chi), log(a), 4.0*log(b)};
          },
          ph);
      u = 0.0;
      for (int e = 0; e < 6; ++e) {
        u = Kokkos::fmax(u, Kokkos::fabs(1.0/static_cast<Real>(ph[e]) - 1.0));
      }
      f += (td && q == 0) ? 3.0*u : u;   // (with the lag, the light before less that now)
      X = Kokkos::fmax(X, at(t).chi);
    }
    // (chi gamma (1 - n.b) and S/(gamma (1 - n.b))^4 of a moving cell)
    const LcVec vb = be(t);
    const Real b2 = dop ? sqrt(static_cast<Real>(vb.a)*vb.a +
                               static_cast<Real>(vb.b)*vb.b +
                               static_cast<Real>(vb.c)*vb.c)
                        : 0.0;
    const Real w = (1.0 + b2)/((1.0 - b2)*(1.0 - b2)*(1.0 - b2)*(1.0 - b2));
    const Real a = w*w*X/E, s = Kokkos::fabs(static_cast<Real>(x.s));
    const Real l0 = a*(d + o + f*(E + s)), l1 = a*(r + o + f*(E + s));
    const int c = static_cast<int>(t/n3);
    // (no light, or no number: never thin)
    const bool ok = (E > 0.0 && l0 < 1.0e300 && l1 < 1.0e300);
    const Real m0 = ok ? l0 : 1.0e300, m1 = ok ? l1 : 1.0e300;
    if (m0 > top(c,0)) {Kokkos::atomic_max(&top(c,0), m0);}
    if (m1 > top(c,1)) {Kokkos::atomic_max(&top(c,1), m1);}
  });
  };
  // The longest way in shell k of a line whose nearest place to the centre lies in shell
  // j <= k: a line that touches shell j's high face (k > j), its low one (k = j).  A box:
  // the flattest line's
  const bool box = (ce.g == LC_CART);
  const Real mu = box ? D.mu : 1.0;
  auto way = [&](const int j, const int k) {
    if (box) {return (D.rf[k+1] - D.rf[k])/mu;}
    const Real q = D.rf[(k == j) ? j : j + 1], q2 = q*q;
    return 2.0*(std::sqrt(std::max(D.rf[k+1]*D.rf[k+1] - q2, 0.0)) -
                std::sqrt(std::max(D.rf[k]*D.rf[k] - q2, 0.0)));
  };
  // (ray_cut_err = 0: no cut there either)
  const Real eps = std::max(err, 0.5*std::numeric_limits<float>::epsilon());
  std::vector<Real> s(n1, 0.0), x(2*n1, 0.0);
  Real *y = x.data() + n1;
  auto b = Kokkos::create_mirror_view(top);
  for (const int st : {61, 1}) {
    int64_t n = 0;
    // (fits below: false for it whatever the others show)
    for (int i = lo; i < n1; ++i) {
      const Real l = way(i, i);
      if (!(y[i]*l < eps) || x[i]*l > 1.000001*eps) {continue;}
      for (int c = D.hs[i].c0; c < D.hs[i+1].c0; ++c) {hso(n++) = c;}
    }
    if (n == 0) {break;}
    look(n, st);
    Kokkos::deep_copy(b, top);
    for (int i = lo; i < n1; ++i) {
      for (int c = D.hs[i].c0; c < D.hs[i+1].c0; ++c) {
        x[i] = std::max(x[i], b(c,0));
        y[i] = std::max(y[i], b(c,1));
      }
    }
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, x.data(), 2*n1, MPI_ATHENA_REAL, MPI_MAX, MPI_COMM_WORLD);
#endif
  }
  // the most shells in a row [it, iz): for every end z how far down, a, the lines' sums s
  // of [a, z) stay below it
  auto fits = [&](const int i) {
    if (!(y[i]*way(i, i) < eps)) {return false;}
    for (int j = i; j >= 0; --j) {
      if (!(s[j] + x[i]*way(j, i) < eps)) {return false;}
    }
    return true;
  };
  int it = n1, iz = n1;
  for (int z = n1, a = n1; z > lo; --z) {
    a = std::min(a, z);
    for (; a > lo && fits(a - 1); --a) {
      for (int j = 0; j < a; ++j) {s[j] += x[a-1]*way(j, a - 1);}
    }
    if (z - a > iz - it) {it = a; iz = z;}
    if (a < z) {
      for (int j = 0; j < z; ++j) {s[j] -= x[z-1]*way(j, z - 1);}
    }
  }
  D.it = it;
  D.iz = iz;
  if ((D.rgt != it || D.rgz != iz) && D.me == 0 && verbose > 0) {
    std::printf(
        "<rad_vet> ray_lc: in shells %d .. %d of %d the light does not feel the shared "
        "values\n",
        D.i0 + it, D.i0 + iz - 1, D.i0 + n1);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void LcNodes
//! \brief static light: the values of S that the cells share (LcNodeW), of every cell of
//! the star (each rank holds them all: no exchange).  Between shells of finer and coarser
//! columns a cell sees the finer ones' mean, so there the two sides' values differ; at a
//! pole an edge is shared with the cell across it, not by all around it; at a corner of
//! the cube three cells touch.  The shell-mean star (kd = 0): along r alone.  Beyond a
//! mirror at an x1 end lies the cell itself, beyond a periodic one the other end's shell,
//! beyond an open end or side nothing. E (D.eg) is shared, a cell's S follows it by its
//! dS/dE (lc_source.cpp)

void LcNodes(LcData &D, const bool dop) {
  const int64_t nt = static_cast<int64_t>(D.nc)*D.n3;
  // (of the cells whose values are read alone: in what the arena has left, or on their
  // own)
  const int64_t nu = static_cast<int64_t>(D.hs[D.Nodes()].c0)*D.n3;
  auto hold = [&](DvceArray1D<float> &a, DvceArray1D<float> &own, const char *nm,
                  const int64_t n, const int64_t at) {
    if (at + n <= static_cast<int64_t>(D.rm.size())) {
      a = DvceArray1D<float>(D.rm.data() + at, n);
      return;
    }
    const int64_t m = own.size();
    if (m < n || m > n + n/4) {
      a = own = DvceArray1D<float>();
      own = DvceArray1D<float>(Kokkos::view_alloc(std::string(nm),
                                                  Kokkos::WithoutInitializing), n);
    }
    a = DvceArray1D<float>(own.data(), n);
  };
  hold(D.dp, D.dpw, "lc_dp", 6*nu, 0);
  hold(D.nw, D.nww, "lc_nw", LC_NW*nu, 6*nu);
  D.nw0 = 0;
  D.nws = LC_NW;
  const LcSharer sh(D);
  auto cs = D.cs;
  auto be = D.be;
  auto nw = D.nw;
  auto eg = D.eg;
  auto hr = D.hr;
  const int n1 = D.n1, n3 = D.n3;
  const LcCells ce = D.ce;
  const int64_t ne = D.nge;
  const int64_t nr =
      D.per ? nt : static_cast<int64_t>(D.hs[std::min(D.Nodes() + 1, n1)].c0)*n3;
  auto dp = D.dp;
  const DvceArray1D<float> us = LcRises(D, 3*nt);
  Kokkos::parallel_for("lc_rise", Kokkos::RangePolicy<DevExeSpace,
                       Kokkos::IndexType<int64_t>>(0, nr),
  KOKKOS_LAMBDA(const int64_t t) {
    const LcPos p = sh.Pos(t);
    float u[3] = {0.0f, 0.0f, 0.0f};
    if (!sh.ce.Off(p)) {
      sh.Rise(t, p, [&](const int64_t c) {
        const LcCell o = cs(c);
        return LcHolds{o.chi, eg(ne*c), o.s, eg(ne*c+1), {0.0, 0.0, 0.0}};
      }, u);
    }
    for (int d = 0; d < 3; ++d) {us(3*t+d) = u[d];}
  });
  Kokkos::parallel_for("lc_nodes", Kokkos::RangePolicy<DevExeSpace,
                       Kokkos::IndexType<int64_t>>(0, nu),
  KOKKOS_LAMBDA(const int64_t t) {
    const LcPos p = sh.Pos(t);
    // (outside a box's open sides: lines cross these places too; the
    // memory is the build's, what another left in it)
    if (sh.ce.Off(p)) {
      for (int e = 0; e < LC_NW; ++e) {nw(LcNodeNum(t, e, n3)) = 0.0f;}
      for (int f = 0; f < 6; ++f) {dp((t/n3*6 + f)*n3 + t % n3) = 1.0f;}
      return;
    }
    auto at = [&](const int64_t c) {
      const LcCell o = cs(c);
      return LcHolds{o.chi, eg(ne*c), o.s, eg(ne*c+1), {us(3*c), us(3*c+1), us(3*c+2)}};
    };
    float ph[6];
    sh.Depths(t, p, [&](const int64_t c) {
      const LcCell y = cs(c);
      return LcGas{log(static_cast<Real>(y.chi)), eg(ne*c+2), eg(ne*c+3)};
    }, ph);
    for (int f = 0; f < 6; ++f) {dp((t/n3*6 + f)*n3 + t % n3) = ph[f];}
    Real s[LC_NW];
    sh.Get(t, p, at, s);
    Real f = 1.0;
    if (dop) {
      const LcVec b = be(t);
      const Real g = 1.0/(static_cast<Real>(b.d)*b.d);
      f = g*g;
    }
    const Real lo = -(1.0 - 1.0e-6)*cs(t).s;
    for (int e = 0; e < LC_NW; ++e) {s[e] = f*Kokkos::fmax(s[e], lo);}
    for (int e = 0; e < LC_NW; ++e) {
      nw(LcNodeNum(t, e, n3)) = static_cast<float>(LcNodeTerm(s, e));
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn void LcNodesOf
//! \brief old light: the shared values (LcNodes) of the cells of the shells [i0,
//! i1), from D.nw0 on, and what they are above those of the two past states, each of its
//! own E, dS/dE and chi (LcRate) by the same rule: 0 to the last bit in a cell that has
//! not changed and whose neighbours have not.  all: each rank those of its part of the
//! slots, then every rank has them all (a card makes them slower than the others' reach
//! it)

void LcNodesOf(LcData &D, const bool dop, const int i0, const int i1, const bool all) {
  constexpr int nv = LC_NTD;
  D.nws = nv;
  const LcSharer sh(D);
  auto gs = D.gs;
  auto cs = D.cs;
  auto co = D.co;
  auto rt = D.rt;
  auto nw = D.nw;
  auto eg = D.eg;
  const int ns = (D.qr == 0.0) ? 1 : ((D.wv != 0.0 && !D.one) ? 3 : 2);
  const int64_t n = D.n3, w0 = D.nw0;
  const LcHeld hold = {cs, eg, rt};
  // (Rise: of these shells and the ones beside them)
  const int j0 = D.per ? 0 : std::max(i0 - 1, 0),
            j1 = D.per ? D.n1 : std::min(i1 + 1, D.n1);
  const int64_t r0 = D.hs[j0].c0*n, r1 = D.hs[j1].c0*n;
  const DvceArray1D<float> us = LcRises(D, 3*ns*(r1 - r0));
  Kokkos::parallel_for("lc_rise_td", Kokkos::RangePolicy<DevExeSpace,
                       Kokkos::IndexType<int64_t>>(r0, r1),
  KOKKOS_LAMBDA(const int64_t t) {
    const LcPos p = sh.Pos(t);
    for (int q = 0; q < ns; ++q) {
      float u[3] = {0.0f, 0.0f, 0.0f};
      if (!sh.ce.Off(p)) {sh.Rise(t, p, [&](const int64_t c) {return hold(c, q);}, u);}
      for (int d = 0; d < 3; ++d) {us(3*((t - r0)*ns + q) + d) = u[d];}
    }
  });
  std::vector<int64_t> o_;   // (the ranks' slots)
  const int64_t s0 = D.hs[i0].c0, s1 = D.hs[i1].c0;
  for (int r = 0; r <= D.nr; ++r) {o_.push_back(s0 + (s1 - s0)*r/D.nr);}
  Kokkos::parallel_for("lc_nodes_td", Kokkos::RangePolicy<DevExeSpace,
                       Kokkos::IndexType<int64_t>>((all ? o_[D.me] : s0)*n,
                                                   (all ? o_[D.me+1] : s1)*n),
  KOKKOS_LAMBDA(const int64_t t) {
    const LcPos p = sh.Pos(t);
    // (a slot's lanes side by side, each with the place's four numbers: LC_NTD)
    const int64_t o = ((t - w0)/n*nv)*n + 4*(t % n);
    for (int e = 0; e < nv/4; ++e) {
      for (int q = 0; q < 4; ++q) {
        nw(o + 4*e*n + q) = (e < LC_NW || q > 0) ? 0.0f : 1.0f;
      }
    }
    if (sh.ce.Off(p)) {return;}
    const LcOne x = co(t);   // (its S is S/gamma^4)
    Real v[LC_NW];
    float p0[6];
    for (int q = 0; q < ns; ++q) {
      auto at = [&](const int64_t c) {
        LcHolds y = hold(c, q);
        for (int d = 0; d < 3; ++d) {y.u[d] = us(3*((c - r0)*ns + q) + d);}
        return y;
      };
      // (of rho and T as held, floats: a cell that has not changed gives the same bits)
      float ph[6];
      sh.Depths(t, p, [&](const int64_t c) {
        const Real d = gs(6*c + 2*q), tg = gs(6*c + 2*q + 1);
        return LcGas{log(at(c).chi), log(d), 4.0*log(tg)};
      }, ph);
      // (a past not asked for: as now)
      for (int f = 0; f < 6; ++f) {
        if (q == 0) {p0[f] = ph[f];}
        nw(o + 4*(LC_NW + f)*n + q) = (q == 0) ? ph[f] : p0[f] - ph[f];
      }
      Real s[LC_NW];
      sh.Get(t, p, at, s);
      LcWas z;
      if (q > 0) {z = (q == 1) ? rt(t).a : rt(t).b;}
      Real f = 1.0;
      if (dop) {
        for (int a = 0; a < 3; ++a) {
          const Real u = static_cast<Real>(x.b[a]) - z.b[a];
          f -= u*u;
        }
        f *= f;
      }
      const Real lo = -(1.0 - 1.0e-6)*x.s*(1.0 - z.s);
      for (int e = 0; e < LC_NW; ++e) {
        const Real y = Kokkos::fmax(f*s[e], lo);
        if (q == 0) {v[e] = y;} else {s[e] = v[e] - y;}
      }
      for (int e = 0; e < LC_NW; ++e) {
        nw(o + 4*e*n + q) = static_cast<float>(LcNodeTerm((q == 0) ? v : s, e));
      }
      if (q == 0) {
        for (int a = 0, d = 9; a < 3; ++a, d /= 3) {
          nw(o + 4*(LC_NW + a)*n + 3) = static_cast<float>(0.25*(v[13+d] - v[13-d]));
        }
      }
    }
  });
  if (!all) {return;}
  for (int64_t &r : o_) {r = (r*n - w0)*nv;}
  LcAll(nw, o_, D);
}

//----------------------------------------------------------------------------------------
//! \fn void LcWindow
//! \brief LcNodesOf for batch ib: its shells and one more each side (a crossing asks the
//! next one for S at their face), in the end of the store of the batch's light (LcRanges
//! leaves room; what goes between the ranks lies elsewhere).  The next batch keeps those
//! of its own shells. Every pair of leaves and both ways ask for the same shells again:
//! where all of them fit (LcRanges: D.nt) they are made once a pass, those below the
//! thin shells and those above them one after the other, by all ranks together if each
//! makes them so (a pass has no other exchange before its end)

void LcWindow(LcData &D, const bool dop, const int ib) {
  const LcRange &g = D.rg[ib];
  const bool all = (D.nt.size() > 0);
  const int b1 = D.Below(), a0 = D.Above(), n1 = D.n1;
  const bool made = all && D.wi[0] == D.nti && D.wi[1] == b1;
  if (ib == 0) {
    bool any = false;
    for (const LcRange &r : D.rg) {any = any || !r.thin;}
    int j = (all && any && !made);
#if MPI_PARALLEL_ENABLED
    if (D.nr > 1 && D.kd != 0) {
      MPI_Allreduce(MPI_IN_PLACE, &j, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    }
#endif
    D.join = (j == 1 && D.nr > 1 && D.kd != 0);
  }
  if (g.thin) {   // (its light may lie where the last window was)
    if (!all) {D.wi[0] = D.wi[1] = -1;}
    return;
  }
  const int64_t n3 = D.n3;
  if (all) {
    const int64_t c = D.hs[D.nti].c0, cu = D.hs[a0].c0 - (D.hs[b1].c0 - c);
    D.nw = D.nt;
    D.nws = LC_NTD;
    if (!made) {
      D.nw0 = c*n3;
      LcNodesOf(D, dop, D.nti, b1, D.join);
      if (a0 < n1) {
        D.nw0 = cu*n3;
        LcNodesOf(D, dop, a0, n1, D.join);
      }
      D.wi[0] = D.nti;
      D.wi[1] = b1;
    }
    D.nw0 = ((g.i0 >= a0) ? cu : c)*n3;
    return;
  }
  const int i0 = g.w0, i1 = g.w1;
  if (D.wi[0] == i0 && D.wi[1] == i1) {return;}
  const int64_t n = static_cast<int64_t>(D.hs[i1].c0 - D.hs[i0].c0)*n3*LC_NTD;
  D.nw = LcAtEnd(D.q.data(), D.nq, n);
  D.nw0 = static_cast<int64_t>(D.hs[i0].c0)*n3;
  LcNodesOf(D, dop, i0, i1, false);
  D.wi[0] = i0;
  D.wi[1] = i1;
}

// the crossings in cells where the shared values are approximate (LcNodes)
void LcNodesCount(const LcData &D) {
  auto sg = D.sg;
  auto sl = D.ce.sl;
  auto sh = D.ce.sh;
  const int n1 = D.n1, g = D.ce.g, w0 = D.ce.w[0], w1 = D.ce.w[1];
  int64_t n[3] = {0, 0, 0};
  Kokkos::parallel_reduce("lc_nodes_n", Kokkos::RangePolicy<DevExeSpace,
                          Kokkos::IndexType<int64_t>>(0, sg.size()),
  KOKKOS_LAMBDA(const int64_t s, int64_t &a, int64_t &b, int64_t &c) {
    const LcSlt p = sl(sg(s).c);
    const int m = sh(p.i).n2;
    a += (p.i > 0 && sh(p.i-1).n2 != m) || (p.i < n1 - 1 && sh(p.i+1).n2 != m);
    b += (g != LC_CS) && ((p.j == 0 && w0 == 2) || (p.j == m - 1 && w1 == 2));
    c += (g == LC_CS) && (p.j == m/2 - 1 && p.k == m/2 - 1);
  }, n[0], n[1], n[2]);
  const Real x = 100.0/std::max<Real>(sg.size(), 1.0);
  std::printf("<rad_vet> lines: %lld crossings a lane; %% of them in cells beside "
              "another layer %.4f, at a pole %.4f, at the cube's corners %.4f\n",
              static_cast<long long>(sg.size()), n[0]*x, n[1]*x, n[2]*x);
}

}  // namespace radvet
