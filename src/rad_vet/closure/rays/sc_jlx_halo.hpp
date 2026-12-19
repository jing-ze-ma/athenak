#ifndef RAD_VET_CLOSURE_RAYS_SC_JLX_HALO_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_JLX_HALO_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_jlx_halo.hpp
//! \brief ray_jiang_lean's halo marks (vet_gd_halo_exact): a reader d at a foot cell
//! reads its index d (a turned ray: the mirror) and, through Jiang's angular term
//! (ScJlx::At), the Gain stencil's indices of d (ring r + 1's oi, the psi-upwind up of
//! either sign of cot theta; a turned ray: their mirrors, no mu term).  ScJlxReads lists
//! them (a superset: both signs of up); ScJlxDirAt gives ScCand the reader cell's
//! Cartesian n per index.

#include "athena.hpp"
#include "rad_vet/closure/rays/sc_jlx.hpp"

namespace radvet {

// every index the corners of reader d may read (trn: a turned ray), each to f(q)
template <class F>
KOKKOS_INLINE_FUNCTION
void ScJlxReads(const ScJlx &jx, const int d, const bool trn, const F &f) {
  auto put = [&](const int q) {f(trn ? jx.mi(q) : q);};
  put(d);
  if (jx.lb && !trn) {f(jx.mi(d));}   // (ray_jiang_lean_limb: a turning share's mirror)
  for (int e = 0; !trn && e < 4; ++e) {
    const int q = jx.rec.oi(d,e);
    if (q < 0) {break;}
    put(q);
  }
  for (int s = 0; s < 2; ++s) {
    const int u = jx.rec.up(s,d);
    if (u >= 0) {put(u);}
  }
}

// a direction table for ScCand: index q's Cartesian components at band cell (m, k, j)
struct ScJlxDirAt {
  ScJlx jx;
  int m, k, j;
  KOKKOS_INLINE_FUNCTION
  Real operator()(const int q, const int c) const {
    Real n[3];
    jx.N(m, k, j, q, n[0], n[1], n[2]);
    return n[c];
  }
  KOKKOS_INLINE_FUNCTION
  size_t extent(const int r) const {return jx.dir.extent(r);}
};

}  // namespace radvet

#endif  // RAD_VET_CLOSURE_RAYS_SC_JLX_HALO_HPP_
