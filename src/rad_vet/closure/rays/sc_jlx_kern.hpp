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
//!    core's limb cuts is read as two parts, each on its own line (ScJlxConeSplit);
//!  - ScJlxPart: a part's local mu on the node's azimuth;
//!  - ScJlxBlend: the parts' weighted sum and blended chord; the caller then takes the
//!    time-dependent step once on the blend (f610af1da);
//!  - ScJlxNearBil / ScJlxNearMax / ScJlxMixG: the nearest-corner gain's rule (the gain at the
//!    foot's nearest corner), the same in vet_foot_shell, the general kernel and the
//!    cubed sphere.

#include <math.h>

#include <Kokkos_Core.hpp>

#include "athena.hpp"
#include "rad_vet/closure/rays/sc_jlx.hpp"
#include "rad_vet/closure/rays/sc_jlx_mu.hpp"
#include "rad_vet/closure/rays/sc_jlx_map.hpp"

namespace radvet {

// the split of reader d at shell l (rc: x1f / x1v of the shell); off where it does not
// apply.  FIX: the ring edges by fixed-index selects (ScJlxPick17; a kernel whose functor
// must stay in parameter space) instead of a run-time index into jx.eg
template <bool FIX = false>
KOKKOS_FORCEINLINE_FUNCTION
ScJlxConeParts ScJlxCone(const ScJlx &jx, const int d, const bool inw, const int l,
                   const int lcb, const Real rc) {
  ScJlxConeParts c{false, 1.0, 0.0, 0.0};
  if (jx.lb && !inw && l == lcb) {   // (ray_jiang_lean_limb)
    const int rr = jx.rg(d);
    if (rr <= 7) {
      if constexpr (FIX) {
        c = ScJlxConeSplit(ScJlxPick17(jx.eg, rr + 1), ScJlxPick17(jx.eg, rr), rc);
      } else {
        c = ScJlxConeSplit(jx.eg[rr + 1], jx.eg[rr], rc);
      }
    }
  }
  return c;
}

// part t2's local components (0: the lit part, 1: the turned part; mtd, mpd: the node's)
KOKKOS_FORCEINLINE_FUNCTION
void ScJlxPart(const ScJlxConeParts &c, const int t2, const Real mtd, const Real mpd,
               Real &mu, Real &mt, Real &mp) {
  mu = (t2 == 0) ? c.ml : c.mt;
  ScJlxAtMu(mu, mtd, mpd, mt, mp);
}

// the parts' sum: v the weighted values (one part: its value), dsb the blended chord
struct ScJlxBlend {
  Real v = 0.0, dsb = 0.0;
  KOKKOS_FORCEINLINE_FUNCTION
  void Add(const ScJlxConeParts &c, const int t2, const Real vt, const Real ds) {
    const Real wt = c.on ? ((t2 == 0) ? c.fl : (1.0 - c.fl)) : 1.0;
    v += c.on ? wt*vt : vt;
    dsb += wt*ds;
  }
};

// the nearest-corner gain: the gain read once, at the foot's nearest corner; the light of index d
// still at every corner: a corner's mixed light (1 - Cc) I_dr + G_nearest.  The nearest
// corner of a bilinear stencil is vet_foot_shell's (the fractions' halves); of a general
// stencil (the cubed sphere's seam strips and vertex triangles) the largest weight
KOKKOS_FORCEINLINE_FUNCTION
void ScJlxNearBil(const int k0, const int k1, const int j0, const int j1, const Real uk,
                  const Real uj, int &kn, int &jn) {
  kn = (uk < 0.5) ? k0 : k1;
  jn = (uj < 0.5) ? j0 : j1;
}
template <class W>
KOKKOS_FORCEINLINE_FUNCTION
int ScJlxNearMax(const int n, const W &w) {
  int en = 0;
  for (int e = 1; e < n; ++e) {if (w(e) > w(en)) {en = e;}}
  return en;
}
KOKKOS_FORCEINLINE_FUNCTION
Real ScJlxMixG(const Real Cc, const Real idr, const Real g) {return (1.0 - Cc)*idr + g;}

}  // namespace radvet

#endif  // RAD_VET_CLOSURE_RAYS_SC_JLX_KERN_HPP_
