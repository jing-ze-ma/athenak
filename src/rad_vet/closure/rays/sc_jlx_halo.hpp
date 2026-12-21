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
//! Cartesian n per index.  The mu map's further image rings r+2, r+3 (ScJlx::G's oq
//! reads, where the reader's row (block m, shell i, typ 1) has hk > 0) are listed too:
//! unlisted, the exchange did not carry them and the band held a stale value that
//! depended on the rank layout (geo_ranks_cs).

#include "athena.hpp"
#include "rad_vet/closure/rays/sc_jlx.hpp"
#include "rad_vet/closure/rays/sc_jlx_mu.hpp"

namespace radvet {

// every index the corners of reader d may read (trn: a turned ray), each to f(q)
template <class F>
KOKKOS_INLINE_FUNCTION
void ScJlxReads(const ScJlx &jx, const int d, const bool trn, const F &f,
                const bool mir = false, const int m = 0, const int i = -1) {
  auto put = [&](const int q) {f(trn ? jx.mi(q) : q);};
  put(d);
  if (mir && !trn) {f(jx.mi(d));}   // (ray_jiang_lean_turn: a turning ring's mirror)
  for (int e = 0; !trn && e < 4; ++e) {
    const int q = jx.rec.oi(d,e);
    if (q < 0) {break;}
    put(q);
  }
  // (ScJlx::G's image rings beyond r+1: its own condition, row by row)
  if (!trn && i >= 0 && jx.mr) {
    const int rw = ((jx.nl > 1) ? (jx.xf(m) >> 3)*jx.ni : 0) + i;
    const int r0 = jx.rg(d);
    if (jx.cm(rw,r0) > 0.0 && jx.hk(rw,r0,1) + jx.hk(rw,r0,2) > 0.0) {
      for (int k = 1; k < ScJlx::kK; ++k) {
        if (!(jx.hk(rw,r0,k) > 0.0)) {continue;}
        for (int x = 0; x < ScJlx::kX; ++x) {
          const int q = jx.oq(d,k,x);
          if (q < 0) {break;}
          put(q);
        }
      }
    }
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

// ray_jiang_lean_turn: whether reader d at shell i of block m takes its ring's turned
// share from the mirror (the table's ft)
KOKKOS_INLINE_FUNCTION
bool ScJlxMirRead(const ScJlx &jx, const int m, const int i, const int d) {
  if (!jx.tu) {return false;}
  const int rr = jx.rg(d);
  if (rr > 7 || i < 1) {return false;}
  const int row = ((jx.nl > 1) ? (jx.xf(m) >> 3)*jx.ni : 0) + i;
  return jx.lt(row,rr,0) > 0.0;
}

// ScCand's direction table with reader d's direction replaced by n (the others as
// ScJlxDirAt): the marks of the limb ring's turned part, read on its own line
struct ScJlxDirMu {
  ScJlx jx;
  int m, k, j, d;
  Real n0, n1, n2;
  KOKKOS_INLINE_FUNCTION
  Real operator()(const int q, const int c) const {
    if (q == d) {return (c == 0) ? n0 : ((c == 1) ? n1 : n2);}
    Real n[3];
    jx.N(m, k, j, q, n[0], n[1], n[2]);
    return n[c];
  }
  KOKKOS_INLINE_FUNCTION
  size_t extent(const int r) const {return jx.dir.extent(r);}
};

// ray_jiang_lean_limb, the first outward shell: whether reader d's ring straddles the
// core's limb (rf: x1f / x1v of the shell) and its turned part's Cartesian direction (the
// part's mu on the node's azimuth, as the kernel reads it)
KOKKOS_INLINE_FUNCTION
bool ScJlxLimbTurn(const ScJlx &jx, const int m, const int k, const int j, const int d,
                   const Real rf, ScJlxDirMu &t) {
  if (!jx.lb) {return false;}
  const int rr = jx.rg(d);
  if (rr > 7) {return false;}
  const ScJlxConeParts cs = ScJlxConeSplit(jx.eg[rr + 1], jx.eg[rr], rf);
  if (!cs.on) {return false;}
  Real mt2, mp2;
  ScJlxAtMu(cs.mt, jx.dir(d,1), jx.dir(d,2), mt2, mp2);
  const int w = jx.wb;
  t.jx = jx;
  t.m = m;
  t.k = k;
  t.j = j;
  t.d = d;
  ScLocCart(cs.mt, mt2, mp2, jx.tg(m,k-w,j-w,0), jx.tg(m,k-w,j-w,1), jx.tg(m,k-w,j-w,2),
            jx.tg(m,k-w,j-w,3), t.n0, t.n1, t.n2);
  return true;
}

// ScCand's wrap for the limb part's table too (its marks box the same wrapped foot)
KOKKOS_INLINE_FUNCTION
bool ScCandWrap(const ScJlxDirMu &t, const Real x0, const Real y0, const Real z0,
                const Real nx, const Real ny, const Real nz, const Real ds, Real &fx,
                Real &fy, Real &fz, Real &sh) {
  return t.jx.Wrap(x0, y0, z0, nx, ny, nz, ds, fx, fy, fz, sh);
}

// ScCand's wrap for lean's directions: ScJlx::Wrap (the sweep's own foot)
KOKKOS_INLINE_FUNCTION
bool ScCandWrap(const ScJlxDirAt &t, const Real x0, const Real y0, const Real z0,
                const Real nx, const Real ny, const Real nz, const Real ds, Real &fx,
                Real &fy, Real &fz, Real &sh) {
  return t.jx.Wrap(x0, y0, z0, nx, ny, nz, ds, fx, fy, fz, sh);
}

}  // namespace radvet

#endif  // RAD_VET_CLOSURE_RAYS_SC_JLX_HALO_HPP_
