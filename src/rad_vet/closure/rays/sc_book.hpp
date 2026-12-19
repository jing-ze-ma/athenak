#ifndef RAD_VET_CLOSURE_RAYS_SC_BOOK_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_BOOK_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_book.hpp
//! \brief <rad_vet>/ray_book: the way of one direction's light from the cells of one
//! shell (the donors) to those of the next (the readers), and its walk through a cell.
//!
//! The foot is the sweep's: a reader takes the parts of the (at most four) donors that
//! lie over it when shifted by s2, s3 cells.  The way is symmetric about the face between
//! the shells: the donor's light goes h = round(s/2) whole cells through its own shell (the
//! stem, along the straight line), the rest of the shift, at most one cell, is the remap
//! on the face, and the reader's light goes h cells through the reader's shell.  In every
//! cell of a stem it is dimmed and refilled (chi, S constant in a cell) and what it leaves
//! there is booked there, so in - out = absorbed - emitted in every cell.  On the face it
//! crosses the sides of the cells between, half in either shell.

#include "athena.hpp"

namespace radvet {

//! light a (per reader area) of width w through a cell of depth chi x len: out; mean:
//! what stands in the cell on the way.  a - out + chi len (w S - mean) = 0 to round-off
//! (ex = e^-x, phi = (1 - e^-x)/x)
KOKKOS_INLINE_FUNCTION
void ScBookCell(const Real w, const Real chi, const Real s, const Real len, Real &a,
                Real &mean, Real &phi, Real &ex) {
  const Real x = chi*len;
  Real om;   // 1 - e^-x = x phi
  if (x < 1.0e-3) {
    phi = 1.0 - x*(0.5 - x*(1.0/6.0 - x/24.0));
    om = x*phi;
    ex = 1.0 - om;
  } else {
    ex = exp(-x);
    om = 1.0 - ex;
    phi = om/x;
  }
  mean = a*phi + w*s*(1.0 - phi);
  a = a*ex + w*s*om;
}

//! one part of a donor: the share w of its cell, centred at (y, z) cells along the shift
//! from the cell's centre; e2, e3: the moves left between the two stems (-1 .. 1)
struct ScBookPart {
  Real w, y, z;
  int e2, e3;
};

struct ScBookWay {
  int h2, h3, ns, np;   // a stem's whole moves, their number; parts
  Real lam;             // way per cell of a stem (half chord = 1; its first cell: half)
  uint64_t mv;          // the stem's moves in order from its cell's centre (1: x3)
  ScBookPart p[4];

  KOKKOS_INLINE_FUNCTION
  ScBookWay(const Real s2, const Real s3, const int tie) {
    h2 = static_cast<int>(0.5*s2 + 0.5), h3 = static_cast<int>(0.5*s3 + 0.5);
    ns = h2 + h3, np = 0;
    lam = 1.0/(ns + 0.5);
    mv = 0;
    for (int c = 0, a = 0, b = 0; c < ns; ++c) {   // (the straight line's crossings)
      const Real d = (a + 0.5)*s3 - (b + 0.5)*s2;   // (x2's one later: > 0)
      const bool eq = fabs(d) < 1.0e-9*(s2 + s3)*(ns + 1);
      const bool x3 = (a == h2) || (b < h3 && (eq ? (tie == 1) : (d > 0.0)));
      if (x3) {mv |= (static_cast<uint64_t>(1) << c), ++b;} else {++a;}
    }
    // the rest of the shift, -1 .. 1: its whole part and fraction
    const Real r2 = s2 - 2*h2, r3 = s3 - 2*h3;
    const int k2 = static_cast<int>(floor(r2)), k3 = static_cast<int>(floor(r3));
    const Real f2 = r2 - k2, f3 = r3 - k3;
    for (int q = 0; q < 4; ++q) {
      const int q2 = q % 2, q3 = q/2;
      const Real w = (q2 ? f2 : 1.0 - f2)*(q3 ? f3 : 1.0 - f3);
      if (!(w > 1.0e-14)) {continue;}
      p[np++] = {w, q2 ? 0.5*(1.0 - f2) : -0.5*f2, q3 ? 0.5*(1.0 - f3) : -0.5*f3,
                 k2 + q2, k3 + q3};
    }
  }
  //! moves along x2 | x3 of a part between donor and reader
  KOKKOS_INLINE_FUNCTION int A2(const int q) const {return 2*h2 + p[q].e2;}
  KOKKOS_INLINE_FUNCTION int A3(const int q) const {return 2*h3 + p[q].e3;}
};

}  // namespace radvet

#endif  // RAD_VET_CLOSURE_RAYS_SC_BOOK_HPP_
