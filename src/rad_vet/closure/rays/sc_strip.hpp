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

#include "athena.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"

namespace radvet {

//! a cell as a direction sees it: chi, the source's mean s, its changes across the cell
//! along x1 (x) and along the indices j, k, and its bends there (on a curved grid c times
//! the paths' scale, the cell's volume over their sum of area x length):
//! S = s + sum_a [d_a q_a + b_a (1/12 - q_a^2)], q_a in [-1/2, 1/2]
struct ScStripCell {
  Real c, s, x, j, k, bx = 0.0, bj = 0.0, bk = 0.0;
  Real q = 0.0, g = 0.0, gx = 0.0, gj = 0.0, gk = 0.0;   // 1/(c dt), the old light's line
  Real r = 0.0;   // or the time term itself, light per length, one for all strips
};

//! a neighbour of a cell across one face: its source, the distance of the two centres,
//! its optical width; in: it exists
struct ScStripNb {
  Real s, d, t;
  bool in;
};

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
//! \fn ScStripSeg
//! \brief I through length l of extinction chi (h = chi l), S(x) = a + (b - a) x + c x (1
//! - x) along it, and the time term q (g - mean I), q = 1/(c dt), g the old light there:
//! spread evenly over the length, so that what leaves belongs to the NEW mean and the
//! scheme in time keeps its order (from the old light's own line the operator changes
//! with dt: first order, or worse, at a fixed grid).  mean: the mean of I: I_in - I_out =
//! h (mean - mean S) + q l (mean - g) to round-off.  Light that would leave below 0
//! (steps under half a cell) leaves as 0, the mean from the same balance.  Or kl, light added
//! evenly along the length, the same rate for all strips of a cell (steady light: 0): at
//! most as much taken as there is; kl returns what was, re the mean's response to kl = 1

KOKKOS_INLINE_FUNCTION
Real ScStripSeg(const Real h, const Real ql, const Real g, const Real iv, const Real a,
                const Real b, const Real c, Real &mean, Real &kl, Real &re) {
  // e^-h, (1 - e)/h, (1 - w0)/h, 1/2 - w1; int x (1 - x) e^(-h (1 - x)) dx
  Real e, w0, w1, b1, w2;
  if (h < 0.3) {
    b1 = h*(1.0/6.0 - h*(1.0/24.0 - h*(1.0/120.0 - h*(1.0/720.0 - h*(1.0/5040.0 -
         h*(1.0/40320.0 - h/362880.0))))));
    w1 = 0.5 - b1;
    w0 = 1.0 - h*w1;
    e = 1.0 - h*w0;
    w2 = 1.0/6.0 - h*(1.0/12.0 - h*(1.0/40.0 - h*(1.0/180.0 - h*(1.0/1008.0 -
         h*(1.0/6720.0 - h/51840.0)))));
  } else {
    e = exp(-h);
    w0 = (1.0 - e)/h;
    w1 = (1.0 - w0)/h;
    b1 = 0.5 - w1;
    w2 = ((1.0 + e) - 2.0*w0)/(h*h);
  }
  mean = iv*w0 + a*fmax(0.5 - w0 + w1, 0.0) + b*b1 + c*(1.0/6.0 - w2);
  const Real o = iv*e + h*(a*fmax(w0 - w1, 0.0) + b*w1 + c*w2);
  re = w1;
  if (!(ql > 0.0)) {
    kl = fmax(kl, -o/w0);
    mean += kl*w1;
    return ScPos(o + kl*w0);
  }
  const Real k = ql*(g - mean)/(1.0 + ql*w1);   // (the time term over the length)
  if (o + k*w0 < 0.0) {
    mean = g + o/(w0*ql);
    return 0.0;
  }
  mean += k*w1;
  return o + k*w0;
}

//! a strip's path through a shell, t from 0 to 1 over its length len: fj, fk the side
//! cells it crosses (index steps, as a straight line in the indices); its place along x1
//! x(t) = xa + xb t + xc t^2 in [-1/2, 1/2] (a ray that turns in the shell comes back)
struct ScStripPath {
  Real len, fj, fk, xa, xb, xc;
};

//! a strip on its way: light i (per unit area of the strip), the share w of the reader's
//! cell that it fills, in cell (k, j) after qk, qj of its mk, mj side faces, the share t
//! of its path g behind it; it came in at (y, z) in [0, 1]^2 of cell (k0, j0)'s x1 face
struct ScStripRay {
  Real i, w, y, z, t;
  int k, j, k0, j0, qk, qj, mk, mj, g;
  bool on;
  //! from cell (k, j) to the far face's cell nk, nj cells on, on path number gv
  KOKKOS_INLINE_FUNCTION
  void Set(const Real iv, const Real wv, const Real yv, const Real zv, const int kv,
           const int jv, const int nk, const int nj, const int gv = 0) {
    i = iv, w = wv, y = yv, z = zv, t = 0.0;
    k = k0 = kv, j = j0 = jv, qk = qj = 0, g = gv;
    mk = (nk > 0) ? nk : -nk, mj = (nj > 0) ? nj : -nj;
    sk = (nk > 0) ? 1 : -1, sj = (nj > 0) ? 1 : -1;
    on = true;
  }
  int sk, sj;   // the sense of its steps
};

//----------------------------------------------------------------------------------------
//! \fn ScStripWalk
//! \brief the n strips a that end in one cell of the far x1 face, through the shell in
//! step: each cell that they cross is read and booked once, their lights stay apart; on
//! return a[].i is the light at the far face.  path: their paths (a[].g).  cell(k, j):
//! ScStripCell; mean(k, j, I, l, t, r): the strips' light in cell (k, j), the sum of w x
//! length x mean I, of w x length, of w x the light added by the cell's rate, of w x
//! length^2 x the mean's response to it; side(a, g, k, j, I): that which leaves it by its
//! side face
//! a (0 along j, 1 along k) in the sense g, the sum of w x I; gone(a, g, k, j): no cell
//! from here on is wanted (left the block for good)
//!
//! Every step brings a strip one cell nearer to its end, the same cell for all of them,
//! and the cell with the most steps left goes first: no strip still behind can come to it
//! later, so each cell has one turn, whatever the strips' senses.

template <typename FC, typename FM, typename FS, typename FG>
KOKKOS_INLINE_FUNCTION
void ScStripWalk(ScStripRay *a, const int n, const ScStripPath *path, const FC &cell,
                 const FM &mean, const FS &side, const FG &gone) {
  while (true) {
    int b = -1, most = -1;
    for (int p = 0; p < n; ++p) {
      const int o = (a[p].mj - a[p].qj) + (a[p].mk - a[p].qk);
      if (a[p].on && o > most) {
        b = p;
        most = o;
      }
    }
    if (b < 0) {return;}
    const int k = a[b].k, j = a[b].j;
    const ScStripCell q = cell(k, j);
    Real in = 0.0, ln = 0.0, ad = 0.0, rs = 0.0, out[4] = {0.0, 0.0, 0.0, 0.0};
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
        Real av;
        Real go = 0.0;   // (the old light at the piece's middle)
        if (q.q > 0.0) {
          const Real tm = 0.5*(t + te), xx = g.xa + tm*(g.xb + tm*g.xc);
          go = ScPos(q.g + xx*q.gx + fmin(fmax(yc + g.fj*tm, -0.5), 0.5)*q.gj +
                     fmin(fmax(zc + g.fk*tm, -0.5), 0.5)*q.gk);
        }
        Real kl = q.r*l, re;
        r.i = ScStripSeg(q.c*l, q.q*l, go, r.i, ScPos(sv(t)), ScPos(sv(te)), c, av, kl,
                         re);
        ad += r.w*kl;
        rs += r.w*l*l*re;
        in += r.w*l*av;   // (NaN stays)
        ln += r.w*l;
        r.t = te;
      }
      if (r.qj == r.mj && r.qk == r.mk) {
        r.on = false;
        continue;
      }
      const int e = (tj <= tk) ? 0 : 1, s = e ? r.sk : r.sj, f = 2*e + (s > 0);
      out[f] += r.w*r.i;
      by[f] = true;
      if (e == 0) {
        r.j += s;
        ++r.qj;
      } else {
        r.k += s;
        ++r.qk;
      }
      r.on = !gone(e, s, r.k, r.j);
    }
    if (ln > 0.0) {mean(k, j, in, ln, ad, rs);}
    for (int f = 0; f < 4; ++f) {
      if (by[f]) {side(f/2, (f % 2) ? 1 : -1, k, j, out[f]);}
    }
  }
}

}  // namespace radvet
#endif  // RAD_VET_CLOSURE_RAYS_SC_STRIP_HPP_
