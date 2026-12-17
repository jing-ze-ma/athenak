#ifndef RAD_VET_CLOSURE_RAYS_SC_STRIP_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_STRIP_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_strip.hpp
//! \brief <rad_vet>/ray_strip: a strip of light of one direction through one shell, from
//! the x1 face it enters by to the one it leaves by, cell by cell; each piece is booked
//! into the cell it crosses (mean I along it) and the side face it leaves by, so that in
//! every cell in - out = absorbed - emitted.  One routine for every grid.
//!
//! The time term, 1/c dI/dt = -q (x - g) at every reader (x its light, g its old one, q
//! from dt: both on the x1 FACES, vgd_i and I^n), goes linearly along the ray from the
//! near face's value to the far one's: steady light stays steady, the space operator does
//! not depend on dt, second order in both.  x is linear in the far rate kf: walk once
//! without booking, x = x0 + r kf, kf = q (g - x), then book.  Where a strip of a reader
//! would go below 0, all its strips take the share th of the light whose rate is
//! q (g - I) everywhere on the path (never below 0), th the least that lifts them to 0 (both lights
//! solve the same equation, so their mix does): 0 where all is >= 0, so always in steady
//! light (ScStripTimed).

#include "athena.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"

namespace radvet {

//! a cell as a direction sees it: chi, the source's mean s, its changes across the cell
//! along x1 (x) and along the indices j, k, and its bends there (on a curved grid c times
//! the paths' scale, the cell's volume over their sum of area x length):
//! S = s + sum_a [d_a q_a + b_a (1/12 - q_a^2)], q_a in [-1/2, 1/2]
struct ScStripCell {
  Real c, s, x, j, k, bx = 0.0, bj = 0.0, bk = 0.0;
};

//! a neighbour of a cell across one face: its source, the distance of the two centres,
//! its optical width; in: it exists
struct ScStripNb {
  Real s, d, t;
  bool in;
};

//! the limited change over a cell of value b, a and c those beside it (either sign); g:
//! its width over its neighbours' centres' distance
KOKKOS_INLINE_FUNCTION
Real ScStripMc(const Real a, const Real b, const Real c, const Real g = 0.5) {
  const Real l = b - a, r = c - b;
  if (!(l*r > 0.0)) {return 0.0;}
  const Real s = fmin(2.0*fmin(fabs(l), fabs(r)), g*fabs(l + r));
  return (l > 0.0) ? s : -s;
}

//----------------------------------------------------------------------------------------
//! \fn ScStripLine
//! \brief the source's change across a cell of mean s, width w and optical width t, from
//! its two neighbours along one index; one: from a single neighbour too (a mesh end along
//! x1), at most 2 s.  The one place where the source's line is made, for the x1 and the
//! side faces of every grid: MC-limited

KOKKOS_INLINE_FUNCTION
Real ScStripLine(const Real s, const Real w, const ScStripNb &l,
                 const ScStripNb &r, const bool one) {
  const Real a = l.in ? (s - l.s)*(w/l.d) : 0.0, b = r.in ? (r.s - s)*(w/r.d) : 0.0;
  if (l.in && r.in) {
    if (!(a*b > 0.0)) {return 0.0;}
    const Real g = fmin(2.0*fmin(fabs(a), fabs(b)), 0.5*fabs(a + b));
    return (a > 0.0) ? g : -g;
  }
  return one ? fmin(fmax(a + b, -2.0*s), 2.0*s) : 0.0;
}

//----------------------------------------------------------------------------------------
//! \fn ScStripBend
//! \brief ray_strip_par: two opaque cells share the source's value at their face, the one
//! linear in optical depth between their centres; each cell moves its line's edge there
//! by the share 1 - exp(-min(tau, tau')) (clear gas: the line as it is) and keeps its
//! mean by a parabola.  In d the line's change, out the parabola's; returns the bend.
//! (With lines alone the source jumps at thick faces and the rays miss the diffusion
//! limit: CONSIST's 1-D model)

KOKKOS_INLINE_FUNCTION
Real ScStripBend(const Real s, const Real t, const ScStripNb &l, const ScStripNb &r,
                 Real &d) {
  auto edge = [&](const ScStripNb &n, const Real v) {
    const Real sh = n.in ? -expm1(-fmin(t, n.t)) : 0.0;
    return (sh > 0.0) ? v + sh*((n.t*s + t*n.s)/(t + n.t) - v) : v;
  };
  const Real a = edge(l, s - 0.5*d), b = edge(r, s + 0.5*d);
  d = b - a;
  return 6.0*(s - 0.5*(a + b));
}

//! the lowest value of d q + b (1/12 - q^2) in the cell
KOKKOS_INLINE_FUNCTION
Real ScStripLow(const Real d, const Real b) {
  const Real e = -0.5*fabs(d) - b/6.0;   // (the lower edge)
  return (b < 0.0 && fabs(d) < -b) ? b/12.0 + 0.25*d*d/b : e;
}

//----------------------------------------------------------------------------------------
//! \struct ScStripSeg
//! \brief light through depth h: the weights, all >= 0, of what comes in and of a source
//! that is linear, or x (1 - x), along it, in what leaves (Out) and in the mean (Mean):
//! I_in - I_out = h (mean I - mean S) - added light, to round-off

struct ScStripSeg {
  // e^-h, (1 - e)/h, (1 - w0)/h, (1/2 - w1)/h; w2 of x (1 - x)
  Real h, e, w0, w1, b, w2;
  KOKKOS_INLINE_FUNCTION
  explicit ScStripSeg(const Real hh) : h(hh) {
    if (h < 0.3) {
      b = 1.0/6.0 - h*(1.0/24.0 - h*(1.0/120.0 - h*(1.0/720.0 - h*(1.0/5040.0 -
          h*(1.0/40320.0 - h/362880.0)))));
      w1 = 0.5 - h*b;
      w0 = 1.0 - h*w1;
      e = 1.0 - h*w0;
      w2 = 1.0/6.0 - h*(1.0/12.0 - h*(1.0/40.0 - h*(1.0/180.0 - h*(1.0/1008.0 -
           h*(1.0/6720.0 - h/51840.0)))));
    } else {
      e = exp(-h);
      w0 = (1.0 - e)/h;
      w1 = (1.0 - w0)/h;
      b = (0.5 - w1)/h;
      w2 = ((1.0 + e) - 2.0*w0)/(h*h);
    }
  }
  // S from p to q with the bend c; light added along the length, from a to z per length x
  // length
  KOKKOS_INLINE_FUNCTION
  Real Out(const Real iv, const Real p, const Real q, const Real c, const Real a,
           const Real z) const {
    return iv*e + (h*p + a)*fmax(w0 - w1, 0.0) + (h*q + z)*w1 + h*c*w2;
  }
  KOKKOS_INLINE_FUNCTION
  Real Mean(const Real iv, const Real p, const Real q, const Real c, const Real a,
            const Real z) const {
    return iv*w0 + (h*p + a)*fmax(0.5 - b*(1.0 + h), 0.0) + (h*q + z)*b +
           c*(1.0/6.0 - w2);
  }
};

//! a strip's path through a shell, t from 0 to 1 over its length len: fj, fk the side
//! cells it crosses (index steps, as a straight line in the indices); its place along x1
//! x(t) = xa + xb t + xc t^2 in [-1/2, 1/2] (a ray that turns in the shell comes back)
struct ScStripPath {
  Real len, fj, fk, xa, xb, xc;
};

//! a strip on its way: light i (per unit area of the strip), the share w of the reader's
//! cell that it fills, in cell (k, j) after qk, qj of its mk, mj side faces, the share t
//! of its path g behind it; it came in at (y, z) in [0, 1]^2 of cell (k0, j0)'s x1 face
//! kn: the time term's rate (light per length) at its near end: on the path's share t it
//! is kn + (kf - kn)(ga + gb t), kf the far end's; r: what that share alone adds
struct ScStripRay {
  Real i, w, y, z, t, i0, kn = 0.0, r = 0.0, ga = 0.0, gb = 1.0;
  Real v = 0.0;                 // the light with the rate q (g - I)
  Real lo = 0.0, rx = 0.0;      // the probe's lowest light and highest r on the path
  int k, j, k0, j0, qk, qj, mk, mj, g;
  bool on;
  //! from cell (k, j) to the far face's cell nk, nj cells on, on path number gv
  KOKKOS_INLINE_FUNCTION
  void Set(const Real iv, const Real wv, const Real yv, const Real zv, const int kv,
           const int jv, const int nk, const int nj, const int gv = 0) {
    i = i0 = iv, w = wv, y = yv, z = zv, t = 0.0;
    r = kn = lo = rx = 0.0;
    v = iv;
    k = k0 = kv, j = j0 = jv, qk = qj = 0, g = gv;
    mk = (nk > 0) ? nk : -nk, mj = (nj > 0) ? nj : -nj;
    sk = (nk > 0) ? 1 : -1, sj = (nj > 0) ? 1 : -1;
    on = true;
  }
  //! the time term: rate v at the near end; the far one known (on) or not: v all along;
  //! one: one rate all along, the far one
  KOKKOS_INLINE_FUNCTION
  void Rate(const Real v, const bool known, const bool one) {
    kn = v;
    ga = one ? 1.0 : 0.0;
    gb = (known && !one) ? 1.0 : 0.0;
  }
  // back to its start
  KOKKOS_INLINE_FUNCTION
  void Again() {
    i = v = i0, t = 0.0;
    k = k0, j = j0, qk = qj = 0;
    on = true;
  }
  int sk, sj;   // the sense of its steps
};

//! the time term of a reader: its far rate kf, q, its old light g, the share th
struct ScStripTime {
  Real kf = 0.0, q = 0.0, g = 0.0, th = 0.0;
};

//! a walk's kind: nothing booked, a[].r, .lo, .rx are made | nothing booked, returns the
//! least share th | booked
enum ScStripMode {SW_PROBE, SW_SHARE, SW_BOOK};

//----------------------------------------------------------------------------------------
//! \fn ScStripWalk
//! \brief the n strips a that end in one cell of the far x1 face, through the shell; on
//! return a[].i is the light at the far face.  path: their paths (a[].g).  tt: the time
//! term (ScStripTime; ScStripRay::Rate).  cell(k, j): ScStripCell; mean(k, j, I, l):
//! the strips' light in cell (k, j), the sum of w x length x mean I, and of w x length;
//! side(a, g, k, j, I): that which leaves it by its side face a (0 along j, 1 along k) in
//! the sense g, the sum of w x I; gone(a, g, k, j): no cell from here on is wanted (left
//! the block for good)
//!
//! Every step brings a strip one cell nearer to its end, the same cell for all of them,
//! and the cell with the most steps left goes first: no strip still behind can come to it
//! later, so each cell has one turn, whatever the strips' senses.

template <typename FC, typename FM, typename FS, typename FG>
KOKKOS_INLINE_FUNCTION
Real ScStripWalk(ScStripRay *a, const int n, const ScStripPath *path,
                 const ScStripTime &tt, const ScStripMode mode, const FC &cell,
                 const FM &mean, const FS &side, const FG &gone) {
  const bool book = (mode == SW_BOOK), two = (mode == SW_SHARE) || (book && tt.th > 0.0);
  Real share = 0.0;
  while (true) {
    int b = -1, most = -1;
    for (int p = 0; p < n; ++p) {
      const int o = (a[p].mj - a[p].qj) + (a[p].mk - a[p].qk);
      if (a[p].on && o > most) {
        b = p;
        most = o;
      }
    }
    if (b < 0) {return share;}
    const int k = a[b].k, j = a[b].j;
    const ScStripCell q = cell(k, j);
    Real in = 0.0, ln = 0.0, out[4] = {0.0, 0.0, 0.0, 0.0};
    bool by[4] = {false, false, false, false};
    for (int p = 0; p < n; ++p) {
      ScStripRay &r = a[p];
      if (!r.on || r.k != k || r.j != j) {continue;}
      const ScStripPath &g = path[r.g];
      // (the end cell is the table's: a path that would miss it by a little is bent)
      const Real aj = fmax(r.sj*g.fj, 1.0e-30), ak = fmax(r.sk*g.fk, 1.0e-30);
      const Real y0 = (r.sj > 0) ? (1.0 - r.y) : r.y;
      const Real z0 = (r.sk > 0) ? (1.0 - r.z) : r.z;
      const Real tj = (r.qj < r.mj) ? fmin((r.qj + y0)/aj, 1.0) : 2.0;
      const Real tk = (r.qk < r.mk) ? fmin((r.qk + z0)/ak, 1.0) : 2.0;
      const Real t = r.t, te = fmax(fmin(fmin(tj, tk), 1.0), t), dt = te - t;
      if (dt > 0.0) {
        const Real yc = r.y - 0.5 - (j - r.j0), zc = r.z - 0.5 - (k - r.k0);
        auto sv = [&](const Real tt) {
          const Real x = g.xa + tt*(g.xb + tt*g.xc);
          const Real u = fmin(fmax(yc + g.fj*tt, -0.5), 0.5);
          const Real v = fmin(fmax(zc + g.fk*tt, -0.5), 0.5);
          return q.s + x*q.x + u*q.j + v*q.k + q.bx*(1.0/12.0 - x*x) +
                 q.bj*(1.0/12.0 - u*u) + q.bk*(1.0/12.0 - v*v);
        };
        const Real xm = g.xb + (t + te)*g.xc;   // (dx/dt at the middle)
        const Real c = dt*dt*(q.bx*xm*xm + q.bj*g.fj*g.fj + q.bk*g.fk*g.fk - q.x*g.xc);
        const Real l = g.len*dt;
        const Real s0 = ScPos(sv(t)), s1 = ScPos(sv(te));   // (NaN stays)
        const ScStripSeg f(q.c*l);
        const Real g0 = r.ga + r.gb*t, g1 = r.ga + r.gb*te, dk = tt.kf - r.kn;
        const Real k0 = l*(r.kn + dk*g0), k1 = l*(r.kn + dk*g1);
        const Real mi = f.Mean(r.i, s0, s1, c, k0, k1);
        const Real io = f.Out(r.i, s0, s1, c, k0, k1);
        Real mv = 0.0;
        if (two) {   // (its rate: opacity q more, q g more light)
          const ScStripSeg f2((q.c + tt.q)*l);
          const Real a0 = l*tt.q*tt.g, o = (tt.q > 0.0) ? q.c/(q.c + tt.q) : 1.0;
          const Real p0 = o*s0, p1 = o*s1, c2 = o*c;
          mv = f2.Mean(r.v, p0, p1, c2, a0, a0);
          r.v = f2.Out(r.v, p0, p1, c2, a0, a0);
        }
        if (book) {
          in += r.w*l*(two ? mi + tt.th*(mv - mi) : mi);
          ln += r.w*l;
        } else if (mode == SW_PROBE) {
          r.r = f.Out(r.r, 0.0, 0.0, 0.0, l*g0, l*g1);
          r.rx = fmax(r.rx, r.r);
          r.lo = fmin(r.lo, fmin(mi, io));
        } else {
          if (io < 0.0) {share = fmax(share, io/fmin(io - r.v, io));}
          if (mi < 0.0) {share = fmax(share, mi/fmin(mi - mv, mi));}
        }
        r.i = io;
        r.t = te;
      }
      if (r.qj == r.mj && r.qk == r.mk) {
        r.on = false;
        if (book && two) {r.i += tt.th*(r.v - r.i);}
        continue;
      }
      const int e = (tj <= tk) ? 0 : 1, s = e ? r.sk : r.sj, f = 2*e + (s > 0);
      out[f] += r.w*(two ? r.i + tt.th*(r.v - r.i) : r.i);
      by[f] = true;
      if (e == 0) {
        r.j += s;
        ++r.qj;
      } else {
        r.k += s;
        ++r.qk;
      }
      r.on = !(book && gone(e, s, r.k, r.j));
    }
    if (!book) {continue;}
    if (ln > 0.0) {mean(k, j, in, ln);}
    for (int f = 0; f < 4; ++f) {
      if (by[f]) {side(f/2, (f % 2) ? 1 : -1, k, j, out[f]);}
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn ScStripTimed
//! \brief the strips of one reader with the time term: walk(mode, tt, u) steps all of
//! them from their starts and gives u their sums of w i, w r, the lowest of their lo and the
//! highest rx; returns walk's share.  t.g < 0: no old light.  On return t is the term
//! that the strips were booked with, t.kf the far rate; returns the light

template <typename F>
KOKKOS_INLINE_FUNCTION
Real ScStripTimed(ScStripTime &t, const F &walk) {
  Real u[4] = {0.0, 0.0, 0.0, 0.0};
  const bool known = (t.g >= 0.0);
  if (t.q > 0.0) {
    walk(SW_PROBE, t, u);
    if (known) {
      t.kf = (t.g - u[0])/(u[1] + 1.0/t.q);
    } else {   // (the other light: the steady one)
      t.q = t.g = 0.0;
    }
    // (the light is the probe's + kf r)
    if (u[2] + fmin(t.kf, 0.0)*u[3] < 0.0) {t.th = fmin(walk(SW_SHARE, t, u), 1.0);}
  }
  walk(SW_BOOK, t, u);
  if (known && t.th > 0.0) {t.kf = t.q*(t.g - u[0]);}
  return u[0];
}

}  // namespace radvet
#endif  // RAD_VET_CLOSURE_RAYS_SC_STRIP_HPP_
