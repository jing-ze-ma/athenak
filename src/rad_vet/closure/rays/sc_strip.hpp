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

//! a cell as a direction sees it: chi, the source, its changes across the cell along the
//! path's own sense of x1 (x) and along the indices j, k
struct ScStripCell {
  Real c, s, x, j, k;
};

//! a neighbour of a cell across one face: its source, the distance of the two centres, its
//! optical width; in: it exists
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
Real ScStripLine(const Real s, const Real w, const Real, const ScStripNb &l,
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
//! \fn ScStripSeg
//! \brief I through depth h with S linear from a to b; mean: the mean of I along it, from
//! the same weights: I_in - I_out = h (mean - (a + b)/2) to round-off, all weights >= 0

KOKKOS_INLINE_FUNCTION
Real ScStripSeg(const Real h, const Real iv, const Real a, const Real b, Real &mean) {
  Real e, w0, w1, b1;   // e^-h, (1 - e)/h, (1 - w0)/h, 1/2 - w1
  if (h < 0.3) {
    b1 = h*(1.0/6.0 - h*(1.0/24.0 - h*(1.0/120.0 - h*(1.0/720.0 - h*(1.0/5040.0 -
         h*(1.0/40320.0 - h/362880.0))))));
    w1 = 0.5 - b1;
    w0 = 1.0 - h*w1;
    e = 1.0 - h*w0;
  } else {
    e = exp(-h);
    w0 = (1.0 - e)/h;
    w1 = (1.0 - w0)/h;
    b1 = 0.5 - w1;
  }
  mean = iv*w0 + a*fmax(0.5 - w0 + w1, 0.0) + b*b1;
  return iv*e + h*(a*fmax(w0 - w1, 0.0) + b*w1);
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
      const Real a = q.s + q.x*(t - 0.5) + q.j*(yc + fj*t) + q.k*(zc + fk*t);
      const Real b = q.s + q.x*(te - 0.5) + q.j*(yc + fj*te) + q.k*(zc + fk*te);
      Real av;
      iv = ScStripSeg(q.c*len*dt, iv, ScPos(a), ScPos(b), av);   // (NaN stays)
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
