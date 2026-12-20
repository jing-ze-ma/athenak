#ifndef RAD_VET_CLOSURE_RAYS_SC_EDGE_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_EDGE_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_edge.hpp
//! \brief the sweep's material-edge flags per (block, shell), one rule for every geometry
//! (spherical polar's vet_foot_shell, ScOvGeo; the cubed sphere's lean sweep): a shell
//! holds an edge where a 2 x 2 quad of its band has max/min chi > kVetCornerRatio (a
//! moving gas: ScLab's ln Gamma widens the spread by at most 2 atanh|beta|).  The chord
//! walk (ray_jiang_lean_walk) runs only in shells next to an edge.
//!  - ScBandFillDepth: how deep ScBuild fills the band of ln chi, ln S; several x1 levels:
//!    the swept levels' deepest read only (abb2's c0f6f98aa: deeper cells are stale, and
//!    flagged every block-shell of bsg's layers); the cubed sphere's ScCsSource fills its
//!    whole band (it passes vgd_w);
//!  - ScEdgeScan: the flags of the band to depth ws, skipping quads with a position that
//!    holds no cell (ok(m, k, j) false: the cubed sphere beyond two panel edges); src
//!    (ray_jiang_lean_edge_s): also a quad whose S spreads by more than the ratio (ScLab's
//!    Gamma^-4: widened by at most 8 atanh|beta|), a hot spot of low chi contrast;
//!  - ScEdgeLevels: the walk's flag per (level, shell) from every rank's blocks (one
//!    MPI_Allreduce): the rank's own blocks alone made the walk depend on the layout.

#include <math.h>

#include <algorithm>
#include <vector>

#include "athena.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"

namespace radvet {

// the band depth ScBuild fills (w: the band; nb1 levels; wlv, lcl: each level's deepest
// read and its cut; thw: theta mirror / vacuum walls, whose band is the full one)
inline int ScBandFillDepth(const int w, const int nb1, const std::vector<int> &wlv,
                           const std::vector<int> &lcl, const int nx1, const bool thw) {
  int ws = w;
  if (nb1 > 1 && static_cast<int>(wlv.size()) == nb1 && !thw) {
    ws = 0;
    for (int lv = 0; lv < nb1; ++lv) {
      if (lcl[lv] < nx1) {ws = std::max(ws, wlv[lv]);}
    }
    ws = std::max(1, std::min(ws, w));
  }
  return ws;
}

// the edge flags ed(m, q) of shells q0 .. q1 of blocks 0 .. nmb - 1, band depth ws around
// the interior (wb .. wb + nx - 1); cs_ (m, v, k, j, q): ln chi (v 0), beta (v 2..4)
template <class CS, class OK>
void ScEdgeScan(const DevExeSpace &ex, const CS &cs_, const bool dop, const int nmb,
                const int wb, const int ws, const int nx2, const int nx3, const int q0,
                const int q1, const DvceArray2D<int> &ed, const OK &ok,
                const bool src = false) {
  par_for("vet_foot_edge", ex, 0, nmb - 1, wb - ws, wb + nx3 + ws - 2, wb - ws,
          wb + nx2 + ws - 2, q0, q1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int q) {
    if (!ok(m, k, j)) {return;}
    const Real a = cs_(m,0,k,j,q), b = cs_(m,0,k,j+1,q), c = cs_(m,0,k+1,j,q);
    const Real d = cs_(m,0,k+1,j+1,q);
    // (a moving gas: ScLab's ln Gamma widens the spread by at most 2 atanh|beta|)
    Real bm = 0.0;
    for (int e = 0; dop && e < 4; ++e) {
      const int kk = k + e/2, jj = j + e%2;
      bm = fmax(bm, sqrt(SQR(cs_(m,2,kk,jj,q)) + SQR(cs_(m,3,kk,jj,q)) +
                         SQR(cs_(m,4,kk,jj,q))));
    }
    // (atanh(0) = 0 exactly: skipped without the beta slots; a flag already set is not
    // written again, so the threads of one shell do not fight over its cache line)
    bool f = !(fmax(fmax(a, b), fmax(c, d)) - fmin(fmin(a, b), fmin(c, d)) <
               (1.0 - 1.0e-9)*log(kVetCornerRatio) - (dop ? 2.0*atanh(bm) : 0.0));
    if (src && !f) {
      const Real sa = cs_(m,1,k,j,q), sb = cs_(m,1,k,j+1,q), sc = cs_(m,1,k+1,j,q);
      const Real sd = cs_(m,1,k+1,j+1,q);
      f = !(fmax(fmax(sa, sb), fmax(sc, sd)) - fmin(fmin(sa, sb), fmin(sc, sd)) <
            (1.0 - 1.0e-9)*log(kVetCornerRatio) - (dop ? 8.0*atanh(bm) : 0.0));
    }
    if (f && ed(m,q) == 0) {ed(m,q) = 1;}
  });
}

// the walk's flag of (level lv, shell q) at [lv*ns + q]: some block of level lv on any rank
// has edh(m, q) (edh: host flags of this rank's nmb blocks, ns shells each)
template <class H>
std::vector<int> ScEdgeLevels(const H &edh, const int nmb, const std::vector<int> &x1lv,
                              const int nb1, const int ns) {
  std::vector<int> g(static_cast<size_t>(nb1)*ns, 0);
  for (int m = 0; m < nmb; ++m) {
    for (int q = 0; q < ns; ++q) {
      if (edh(m,q) != 0) {g[static_cast<size_t>(x1lv[m])*ns + q] = 1;}
    }
  }
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, g.data(), static_cast<int>(g.size()), MPI_INT, MPI_MAX,
                MPI_COMM_WORLD);
#endif
  return g;
}

// every band position holds a cell (spherical polar)
struct ScEdgeAll {
  KOKKOS_INLINE_FUNCTION bool operator()(const int, const int, const int) const {
    return true;
  }
};

// the cubed sphere: a quad's four positions hold cells (vgd_csr: 0 where none)
template <class CR>
struct ScEdgeCs {
  CR cr;
  KOKKOS_INLINE_FUNCTION bool operator()(const int m, const int k, const int j) const {
    for (int e = 0; e < 4; ++e) {
      const int kk = k + e/2, jj = j + e%2;
      if (!(cr(m,kk,jj,0)*cr(m,kk,jj,0) + cr(m,kk,jj,1)*cr(m,kk,jj,1) +
            cr(m,kk,jj,2)*cr(m,kk,jj,2) > 0.0)) {return false;}
    }
    return true;
  }
};

}  // namespace radvet

#endif  // RAD_VET_CLOSURE_RAYS_SC_EDGE_HPP_
