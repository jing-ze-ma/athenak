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
//! along the path's own sense of x1 (x) and along the indices j, k, and its bends there:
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
//! \brief I through depth h, S(x) = a + (b - a) x + c x (1 - x) along it; mean: the mean
//! of I, from the same weights: I_in - I_out = h (mean - mean S) to round-off; the
//! weights of I, a, b, c are >= 0

KOKKOS_INLINE_FUNCTION
Real ScStripSeg(const Real h, const Real iv, const Real a, const Real b, const Real c,
                Real &mean) {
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
  return iv*e + h*(a*fmax(w0 - w1, 0.0) + b*w1 + c*w2);
}

//----------------------------------------------------------------------------------------
//! \fn ScStrip
//! \brief light iv enters cell (k, j) at (y, z) in [0, 1]^2 of its x1 face and leaves by
//! the other x1 face in cell (k + nk, j + nj): returned.  fj, fk: the side cells crossed
//! (index steps) over the whole path of length len.  cell(k, j): ScStripCell; mean(k, j,
//! t, I): the share t of the path with mean I in cell (k, j); side(a, k, j, I): light
//! that leaves cell (k, j) by its side face a (0 along j, 1 along k; the sense is fj's);
//! gone(k, j): no cell from here on is wanted (the strip has left the block for good)

template <typename FC, typename FM, typename FS, typename FG>
KOKKOS_INLINE_FUNCTION
Real ScStrip(Real iv, int k, int j, const Real y, const Real z, const int nk,
             const int nj, const Real fk, const Real fj, const Real len, const FC &cell,
             const FM &mean, const FS &side, const FG &gone) {
  const int gj = (fj > 0.0) ? 1 : -1, gk = (fk > 0.0) ? 1 : -1;
  const int mj = (nj > 0) ? nj : -nj, mk = (nk > 0) ? nk : -nk;
  const Real aj = fmax(fabs(fj), 1.0e-30), ak = fmax(fabs(fk), 1.0e-30);
  const Real y0 = (gj > 0) ? (1.0 - y) : y, z0 = (gk > 0) ? (1.0 - z) : z;
  const int j0 = j, k0 = k;
  Real t = 0.0;
  for (int qj = 0, qk = 0; ; ) {
    const Real tj = (qj < mj) ? (qj + y0)/aj : 2.0, tk = (qk < mk) ? (qk + z0)/ak : 2.0;
    const Real te = fmax(fmin(fmin(tj, tk), 1.0), t), dt = te - t;
    if (dt > 0.0) {
      const ScStripCell q = cell(k, j);
      const Real yc = y - 0.5 - (j - j0), zc = z - 0.5 - (k - k0);
      auto sv = [&](const Real tt) {
        const Real x = tt - 0.5, u = yc + fj*tt, v = zc + fk*tt;
        return q.s + x*q.x + u*q.j + v*q.k + q.bx*(1.0/12.0 - x*x) +
               q.bj*(1.0/12.0 - u*u) + q.bk*(1.0/12.0 - v*v);
      };
      const Real a = sv(t), b = sv(te);
      const Real c = dt*dt*(q.bx + q.bj*fj*fj + q.bk*fk*fk);
      Real av;
      iv = ScStripSeg(q.c*len*dt, iv, ScPos(a), ScPos(b), c, av);   // (NaN stays)
      mean(k, j, dt, av);
      t = te;
    }
    if (qj == mj && qk == mk) {break;}
    if (tj <= tk) {
      side(0, k, j, iv);
      j += gj;
      ++qj;
    } else {
      side(1, k, j, iv);
      k += gk;
      ++qk;
    }
    if (gone(k, j)) {break;}
  }
  return iv;
}

}  // namespace radvet
#endif  // RAD_VET_CLOSURE_RAYS_SC_STRIP_HPP_
