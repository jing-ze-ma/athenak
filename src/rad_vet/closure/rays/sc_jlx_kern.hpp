#ifndef RAD_VET_CLOSURE_RAYS_SC_JLX_KERN_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_JLX_KERN_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_jlx_kern.hpp
//! \brief ray_jiang_lean's kernel pieces that every geometry's sweep calls (USER 12-19:
//! one code, the geometry as a parameter): spherical polar's general kernel
//! (sc_sph_sweep_body.inc, ScSweepSp / ScSweepPol) and the cubed sphere's lean
//! instances (sc_cs_shell.inc).  The geometry keeps only its frame: a part's local
//! components (ScJlxPart) become Cartesian in the caller's own frame.
//!  - ScJlxCone: ray_jiang_lean_limb's first-shell split of reader d: on the column's
//!    first swept shell (lcb: the cut level's or level 0's) an outward ring that the
//!    core's limb cuts is read as two parts, each on its own line (ScJaConeSplit);
//!  - ScJlxPart: a part's local mu on the node's azimuth;
//!  - ScJlxBlend: the parts' weighted sum and blended chord; the caller then takes the
//!    time-dependent step once on the blend (f610af1da).

#include <math.h>

#include <Kokkos_Core.hpp>

#include "athena.hpp"
#include "rad_vet/closure/rays/sc_jlx.hpp"
#include "rad_vet/closure/rays/sc_ja_mu.hpp"
#include "rad_vet/closure/rays/sc_jlx_map.hpp"

namespace radvet {

// the split of reader d at shell l (rc: x1f / x1v of the shell); off where it does not
// apply.  FIX: the ring edges by fixed-index selects (ScJlxPick17; a kernel whose functor
// must stay in parameter space) instead of a run-time index into jx.eg
template <bool FIX = false>
KOKKOS_FORCEINLINE_FUNCTION
ScJaCone ScJlxCone(const ScJlx &jx, const int d, const bool inw, const int l,
                   const int lcb, const Real rc) {
  ScJaCone c{false, 1.0, 0.0, 0.0};
  if (jx.lb && !inw && l == lcb) {   // (ray_jiang_lean_limb)
    const int rr = jx.rg(d);
    if (rr <= 7) {
      if constexpr (FIX) {
        c = ScJaConeSplit(ScJlxPick17(jx.eg, rr + 1), ScJlxPick17(jx.eg, rr), rc);
      } else {
        c = ScJaConeSplit(jx.eg[rr + 1], jx.eg[rr], rc);
      }
    }
  }
  return c;
}

// part t2's local components (0: the lit part, 1: the turned part; mtd, mpd: the node's)
KOKKOS_FORCEINLINE_FUNCTION
void ScJlxPart(const ScJaCone &c, const int t2, const Real mtd, const Real mpd,
               Real &mu, Real &mt, Real &mp) {
  mu = (t2 == 0) ? c.ml : c.mt;
  ScJaAtMu(mu, mtd, mpd, mt, mp);
}

// the parts' sum: v the weighted values (one part: its value), dsb the blended chord
struct ScJlxBlend {
  Real v = 0.0, dsb = 0.0;
  KOKKOS_FORCEINLINE_FUNCTION
  void Add(const ScJaCone &c, const int t2, const Real vt, const Real ds) {
    const Real wt = c.on ? ((t2 == 0) ? c.fl : (1.0 - c.fl)) : 1.0;
    v += c.on ? wt*vt : vt;
    dsb += wt*ds;
  }
};

}  // namespace radvet

#endif  // RAD_VET_CLOSURE_RAYS_SC_JLX_KERN_HPP_
