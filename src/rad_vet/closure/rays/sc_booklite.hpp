#ifndef RAD_VET_CLOSURE_RAYS_SC_BOOKLITE_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_BOOKLITE_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_booklite.hpp
//! \brief ray_book_lite: one reader's line walk forward from its foot (ScLineWalk), the
//! same line ScSegFinish's walk (ray_jiang_lean_walk >= 2) sums back from the centre:
//! the foot's offset (fj, fk cells) shrinking linearly to 0 at the centre, each piece in
//! the one cell round(f (1 - s/ds)) of the upwind shell iu before the x1 face (s < sf)
//! and of the own shell i after it.  Its events in order: lateral crossings (x2, x3) and
//! the x1 face, with the light the line carries there.  The face sums book these events,
//! so every cell's net outflow over its faces is its chi (S - I) along the lines, per
//! direction (vacuum cells exactly 0).
//!
//!  called from: rays/sc_cart_setup.cpp (ScSlabFaceSum)

#include <cmath>
#include "athena.hpp"

namespace radvet {

// an event of the line walk: kind 1 x1 face, 2 an x2 face, 3 an x3 face; the cell offsets
// (from the reader) before and after it, the shell (true: own shell i) and the light
struct ScLineEv {
  int kind = 0;
  int k0 = 0, j0 = 0, k1 = 0, j1 = 0;
  bool own = false;
  Real I = 0.0;
};

//----------------------------------------------------------------------------------------
//! \fn ScLineWalk
//! \brief walk the line forward to its event number et (0-based) and return it in ev;
//! false if the line has fewer events (or more than emax pieces).  lit: carry the light
//! from iv0 with the cells' chi, S (fc(c, dk, dj, own): ln chi, ln S of the cell at
//! offset dk, dj in shell iu (own false) or i), else only the geometry
template <class FCe>
KOKKOS_INLINE_FUNCTION
bool ScLineWalk(const Real fj, const Real fk, const Real ds, const Real sf, const bool lit,
                const Real iv0, const FCe &fc, const int et, const int emax,
                ScLineEv &ev) {
  // (the cell's offset at s: round(f (1 - s/ds)), as ScSegFinish's pieces; its boundary
  // toward 0 at |x| = |c| - 1/2)
  auto nxt = [&](const Real f, const int c) -> Real {
    if (c == 0 || !(fabs(f) > 1.0e-12)) {return 2.0*ds + 1.0;}
    const Real h = (f > 0.0) ? (c - 0.5) : (c + 0.5);
    return ds*(1.0 - h/f);
  };
  int cj = static_cast<int>(round(fj)), ck = static_cast<int>(round(fk));
  bool own = !(sf > 0.0);
  Real s = 0.0, I = iv0;
  int ne = 0;
  for (int stp = 0; stp < emax; ++stp) {
    const Real sj = nxt(fj, cj), sk = nxt(fk, ck), sx = own ? 2.0*ds + 1.0 : sf;
    const Real se = fmin(fmin(fmin(sj, sk), sx), ds);
    if (lit && se > s) {
      const Real x = exp(-exp(fc(0, ck, cj, own))*(se - s));
      I = I*x + (1.0 - x)*exp(fc(1, ck, cj, own));
    }
    s = fmax(s, se);
    if (se >= ds) {   // (the centre: no more events; et < 0 asks for the light there)
      ev.I = I;
      return et < 0;
    }
    ScLineEv e;
    e.k0 = ck;
    e.j0 = cj;
    e.own = own;
    if (se == sx) {
      e.kind = 1;
      own = true;
    } else if (se == sj) {
      e.kind = 2;
      cj += (fj > 0.0) ? -1 : 1;
    } else {
      e.kind = 3;
      ck += (fk > 0.0) ? -1 : 1;
    }
    e.k1 = ck;
    e.j1 = cj;
    e.I = I;
    if (ne == et) {
      ev = e;
      return true;
    }
    ++ne;
  }
  return false;
}

}  // namespace radvet

#endif  // RAD_VET_CLOSURE_RAYS_SC_BOOKLITE_HPP_
