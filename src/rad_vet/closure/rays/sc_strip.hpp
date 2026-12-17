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

//! a strip on its way: light i (per unit area of the strip), the share w of the reader's
//! cell that it fills, in cell (k, j) after qk, qj of its mk, mj side faces, the share t
//! of its path behind it; it came in at (y, z) in [0, 1]^2 of cell (k0, j0)'s x1 face
struct ScStripRay {
  Real i, w, y, z, t;
  int k, j, k0, j0, qk, qj, mk, mj;
  bool on;
  //! from cell (k, j) to the far face's cell nk, nj cells on
  KOKKOS_INLINE_FUNCTION
  void Set(const Real iv, const Real wv, const Real yv, const Real zv, const int kv,
           const int jv, const int nk, const int nj) {
    i = iv, w = wv, y = yv, z = zv, t = 0.0;
    k = k0 = kv, j = j0 = jv, qk = qj = 0;
    mk = (nk > 0) ? nk : -nk, mj = (nj > 0) ? nj : -nj;
    on = true;
  }
};

//----------------------------------------------------------------------------------------
//! \fn ScStripWalk
//! \brief the n strips a that end in one cell of the far x1 face, through the shell in
//! step: each cell that they cross is read and booked once, their lights stay apart; on
//! return a[].i is the light at the far face.  fj, fk: the side cells crossed (index
//! steps) over the whole path of length len.  cell(k, j): ScStripCell; mean(k, j, I): the
//! strips' light in cell (k, j), the sum of w x share of the path x mean I; side(a, k, j,
//! I): that which leaves it by its side face a (0 along j, 1 along k; the sense is fj's),
//! the sum of w x I; gone(k, j): no cell from here on is wanted (left the block for good)
//!
//! A step raises gj j + gk k of a strip by one, and the cell with the least of it goes
//! first: no strip still behind can come to it later, so each cell has one turn.

template <typename FC, typename FM, typename FS, typename FG>
KOKKOS_INLINE_FUNCTION
void ScStripWalk(ScStripRay *a, const int n, const Real fk, const Real fj, const Real len,
                 const FC &cell, const FM &mean, const FS &side, const FG &gone) {
  const int gj = (fj > 0.0) ? 1 : -1, gk = (fk > 0.0) ? 1 : -1;
  const Real aj = fmax(fabs(fj), 1.0e-30), ak = fmax(fabs(fk), 1.0e-30);
  while (true) {
    int b = -1, lo = 0;
    for (int p = 0; p < n; ++p) {
      const int o = gj*a[p].j + gk*a[p].k;
      if (a[p].on && (b < 0 || o < lo)) {
        b = p;
        lo = o;
      }
    }
    if (b < 0) {return;}
    const int k = a[b].k, j = a[b].j;
    const ScStripCell q = cell(k, j);
    Real in = 0.0, out[2] = {0.0, 0.0};
    bool any = false, by[2] = {false, false};
    for (int p = 0; p < n; ++p) {
      ScStripRay &r = a[p];
      if (!r.on || r.k != k || r.j != j) {continue;}
      const Real y0 = (gj > 0) ? (1.0 - r.y) : r.y, z0 = (gk > 0) ? (1.0 - r.z) : r.z;
      const Real tj = (r.qj < r.mj) ? (r.qj + y0)/aj : 2.0;
      const Real tk = (r.qk < r.mk) ? (r.qk + z0)/ak : 2.0;
      const Real t = r.t, te = fmax(fmin(fmin(tj, tk), 1.0), t), dt = te - t;
      if (dt > 0.0) {
        const Real yc = r.y - 0.5 - (j - r.j0), zc = r.z - 0.5 - (k - r.k0);
        const Real s0 = q.s + q.x*(t - 0.5) + q.j*(yc + fj*t) + q.k*(zc + fk*t);
        const Real s1 = q.s + q.x*(te - 0.5) + q.j*(yc + fj*te) + q.k*(zc + fk*te);
        Real av;
        r.i = ScStripSeg(q.c*len*dt, r.i, ScPos(s0), ScPos(s1), av);   // (NaN stays)
        in += r.w*dt*av;
        any = true;
        r.t = te;
      }
      if (r.qj == r.mj && r.qk == r.mk) {
        r.on = false;
        continue;
      }
      const int e = (tj <= tk) ? 0 : 1;
      out[e] += r.w*r.i;
      by[e] = true;
      if (e == 0) {
        r.j += gj;
        ++r.qj;
      } else {
        r.k += gk;
        ++r.qk;
      }
      r.on = !gone(r.k, r.j);
    }
    if (any) {mean(k, j, in);}
    for (int e = 0; e < 2; ++e) {
      if (by[e]) {side(e, k, j, out[e]);}
    }
  }
}

}  // namespace radvet
#endif  // RAD_VET_CLOSURE_RAYS_SC_STRIP_HPP_
