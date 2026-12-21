//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_fvc_cart.cpp
//! \brief rad_vet/ray_fvc on the Cartesian slab: the one exact-crossing walk
//! (l3_1220/o2/DESIGN_walk.md v2 A + C).  Per (cell, direction) the cell's (entry face g,
//! exit face f) sub-tubes (FvcBoxPairs, sc_fvc_geo.hpp); the entry light of a pair is
//! its entry face's value plus a minmod face slope at the pair's entry centroid
//! (conservative: the pairs' entry centroids tile the face; MC-limited: the entry stays
//! between the face's neighbours, so >= 0); the piece FvcPieceLin
//! (sc_fvc_piece.hpp: S linear in optical depth, anchored at the exit centroid, with the
//! time-dependent memory); an exit face's value is the pairs' area mean, the face's
//! booked value, which the downstream cell reads; the cell's mean (the pairs' volume
//! mean) goes to vgd_i (the closure's gather and the TD memory).
//!
//! Order: a fixed lattice of tiles (t1, t2, t3) dividing the MeshBlock; one team per
//! (block, tile) walks the octants one after another, and in an octant the tile's
//! upwind levels (i' + j' + k' in the octant's mirrored frame) with a barrier per level;
//! one thread per cell of a level loops over the octant's directions.  The frontier face
//! values sit in a ring of three positions per (direction, axis, column) (fvc_rg), so a
//! cell reads its in-plane neighbours' face values without a race: the lower one at its
//! own position, the upper one a position behind, moved by its own column's step (exact
//! for a linear field); across a tile edge, the own face value moved by the cell means'
//! step (vgd_i of the resting neighbour tile).  The tiles run in two colours (parity of
//! the global tile index): tile-face inflow is the upwind tile's exit plane (fvc_fr, one
//! buffer) of the previous pass (colour 0) or the present one (colour 1), so every
//! tile-aligned layout gives the same bits; no atomics.
//! Booking: each cell books its LOW faces (inflow: the entry value it read,
//! outflow: its exit value) into cln_s CLN_FX / F2 / F3 (+0 energy, +1..3 momentum),
//! sum_d w_d n_a I_face {1, n}, in direction order.
//!
//! Stage 1 (12-20): on-rank MeshBlocks; a remote neighbour or a mirror face is fatal.

#include <algorithm>
#include <cmath>
#include <limits>
#include <cstdio>
#include <string>
#include <type_traits>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "utils/repro_sum.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/closure/rays/sc_band.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"
#include "rad_vet/closure/rays/sc_fvc_geo.hpp"
#include "rad_vet/closure/rays/sc_fvc_piece.hpp"
#include "rad_vet/closure/rays/sc_fvc_common.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "rad_vet/closure/rays/sc_loc_frame.hpp"

namespace radvet {

namespace {
[[noreturn]] void ScFatal(const std::string &msg) {
  ScFatalAt(__FILE__, "<rad_vet>/ray_fvc: ", msg);
}

// the tile edge along one axis: the largest power of two <= 16 dividing the layout tile
// (<mesh>/layout_tile, layout_tile_x1: it divides every layout's MeshBlock, so every
// layout gets the same tiles), else the MeshBlock's extent (1 for an inactive axis)
int FvcTile(const int nb, const int rep) {
  const int u = (rep > 0 && nb % rep == 0) ? rep : nb;
  for (int t = 16; t > 1; t /= 2) {
    if (u % t == 0) {return t;}
  }
  return 1;
}

// the Cartesian geometry hooks of the shared pass (sc_fvc_pass.inc): the per-x1 pair
// table, the octant's signs for the faces, n = the direction itself
struct FvcGeoCart {
  static constexpr bool kAll = false;
  static constexpr bool kSeam = false;   // (cs panel seams only: stubs)
  KOKKOS_INLINE_FUNCTION bool Seam(const int, const int) const {return false;}
  KOKKOS_INLINE_FUNCTION
  bool Nbc(const int, const int, const int, int &, int &, int &) const {return false;}
  KOKKOS_INLINE_FUNCTION int SeamFn(const int, const int) const {return 0;}
  template <class R, class X>
  KOKKOS_INLINE_FUNCTION
  Real SeamIn(const int, const int, const int, const int, const int, const R &,
              const X &) const {return 0.0;}
  DvceArray2D<Real> x1f;
  ScLG lg;
  DualArray1D<RegionSize> mbsize;
  struct Cell {Real dw[3];};
  KOKKOS_INLINE_FUNCTION
  void CellInit(const int m, const int i, const int, const int, const int, Cell &c) const {
    c.dw[0] = x1f(m,i+1) - x1f(m,i);
    c.dw[1] = lg.Dx2(mbsize, m);
    c.dw[2] = lg.Dx3(mbsize, m);
  }
  KOKKOS_INLINE_FUNCTION void CellK(const int, const int, Cell &) const {}   // (none)
  KOKKOS_INLINE_FUNCTION Real Hw(const Cell &c, const int a) const {return c.dw[a];}
  KOKKOS_INLINE_FUNCTION
  void Cart(const Cell &, const Real nv[3], Real n[3]) const {
    n[0] = nv[0]; n[1] = nv[1]; n[2] = nv[2];
  }
  KOKKOS_INLINE_FUNCTION
  void CartAt(const int, const int, const int, const Real l0, const Real l1, const Real l2,
              Real n[3]) const {
    n[0] = l0; n[1] = l1; n[2] = l2;
  }
  KOKKOS_INLINE_FUNCTION
  void Cls(const Cell &, const Real nva[3], const int gin[3], signed char cls[6]) const {
    for (int a = 0; a < 3; ++a) {
      const bool on = nva[a] != 0.0;
      cls[gin[a]] = on ? 1 : 0;
      cls[gin[a] ^ 1] = on ? -1 : 0;
    }
  }
  KOKKOS_INLINE_FUNCTION
  Real Mu(const Cell &, const int F, const Real nv[3]) const {return nv[F/2];}
  // the momentum slots' normal component: the same (the face's unit normal)
  KOKKOS_INLINE_FUNCTION
  Real MuP(const Cell &, const int F, const Real nv[3], const Real *) const {
    return nv[F/2];
  }
  KOKKOS_INLINE_FUNCTION
  void Mom(const Cell &, const int, const Real nv[3], Real mc[3]) const {
    mc[0] = nv[0]; mc[1] = nv[1]; mc[2] = nv[2];
  }
  // the pairs (FvcBoxPairsFast): a Cartesian cell's depend on its widths only, along a
  // tile's x1 column (kPcK 1: the pass caches them per tile column and octant); emit(q,
  // g, f, a, l, xi[3] in cells, xe[3] physical = xi dw + l n)
  static constexpr int kPcK = 1;
  template <class Em>
  KOKKOS_INLINE_FUNCTION
  void PairsEach(const Cell &cc, const Real *nva, Em &&emit) const {
    // (streamed from FvcBoxPairsEach: FvcBoxPairsFast's pairs without its array)
    int q = 0;
    FvcBoxPairsEach(cc.dw, nva, [&](const int g, const int f, const Real a, const Real l,
                                    const Real *xb, const Real *) {
      Real xi[3], xe[3];
      for (int r = 0; r < 3; ++r) {xi[r] = xb[r]/cc.dw[r];}   // (in cells)
      for (int r = 0; r < 3; ++r) {xe[r] = xi[r]*cc.dw[r] + l*nva[r];}
      emit(q++, g, f, a, l, xi, xe);
    });
  }
  KOKKOS_INLINE_FUNCTION bool Remap(const int) const {return false;}
  template <class R, class X>
  KOKKOS_INLINE_FUNCTION
  Real Comp(const Cell &, const int, const int, const R &, const X &) const {return 0.0;}
  // the lagged against-order entry's row (cs seams: the whole seam row on X^n)
  template <class X>
  KOKKOS_INLINE_FUNCTION
  Real CompLag(const Cell &c, const int F, const int d, const X &xl) const {
    return Comp(c, F, d, xl, xl);
  }
};
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvcSetup
//! \brief tiles, level lists, block neighbours, the pair table and the buffers

void RadiationVet::ScFvcSetup() {
  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n = vgd_n;
  const int nx[3] = {indcs.nx1, indcs.nx2, indcs.nx3};
  // the geometry: 0 the Cartesian slab, 1 spherical polar with ray_local's 126 local
  // directions (sc_fvc_sp.cpp)
  if (vgd_slab == 1) {
    fvc_geo = 0;
  } else if (!vgd_csg) {   // (the set is checked against ray_local's: ScFvcSpSetup)
    fvc_geo = 1;
  } else {                 // (cubed sphere: ScFvcCsSetup, sc_fvc_cs.cpp)
    fvc_geo = 2;
  }
  if (vgd_w < 1) {ScFatal("rad_vet/ray_fvc: needs the lateral band (vgd_w >= 1)");}
  const int rep[3] = {repro::tile_n1, repro::tile_n, repro::tile_n};
  int tf = 1;
  fvc_ntile = 1;
  // the tiles run in two colours (the parity of the global tile index), so a tile reads
  // its face neighbours' planes and edge cells while they rest: a periodic line of tiles
  // must be one tile or an even number (halve the tile until it is)
  const BoundaryFace bpf[3] = {BoundaryFace::inner_x1, BoundaryFace::inner_x2,
                               BoundaryFace::inner_x3};
  const int nmx[3] = {pm->mesh_indcs.nx1, pm->mesh_indcs.nx2, pm->mesh_indcs.nx3};
  for (int a = 0; a < 3; ++a) {
    int t = (nx[a] > 1) ? FvcTile(nx[a], rep[a]) : 1;
    if (pm->mesh_bcs[bpf[a]] == BoundaryFlag::periodic) {
      while (t > 1 && t % 2 == 0 && nmx[a]/t > 1 && (nmx[a]/t) % 2 == 1) {t /= 2;}
      if (nmx[a]/t > 1 && (nmx[a]/t) % 2 == 1 && nmx[a] == nx[a]) {t = nx[a];}
      if (nmx[a]/t > 1 && (nmx[a]/t) % 2 == 1) {
        ScFatal("rad_vet/ray_fvc: a periodic line of an odd number of tiles (axis " +
                std::to_string(a + 1) + ")");
      }
    }
    fvc_t[a] = t;
    fvc_nt[a] = nx[a]/fvc_t[a];
    fvc_ntile *= fvc_nt[a];
  }
  for (int a = 0; a < 3; ++a) {
    tf = std::max(tf, fvc_t[(a + 1) % 3]*fvc_t[(a + 2) % 3]);
  }
  fvc_tf = tf;
  // levels of the tile in the mirrored frame
  {
    const int t1 = fvc_t[0], t2 = fvc_t[1], t3 = fvc_t[2];
    const int nl = t1 + t2 + t3 - 2;
    RV_REALLOC(fvc_lv, t1*t2*t3, 3);
    RV_REALLOC(fvc_lo, nl + 1);
    auto lv_h = Kokkos::create_mirror_view(fvc_lv);
    auto lo_h = Kokkos::create_mirror_view(fvc_lo);
    int c = 0;
    for (int l = 0; l < nl; ++l) {
      lo_h(l) = c;
      for (int k = 0; k < t3; ++k) {
        for (int j = 0; j < t2; ++j) {
          const int i = l - j - k;
          if (i < 0 || i >= t1) {continue;}
          lv_h(c,0) = i; lv_h(c,1) = j; lv_h(c,2) = k;
          ++c;
        }
      }
    }
    lo_h(nl) = c;
    fvc_nlev = nl;
    Kokkos::deep_copy(fvc_lv, lv_h);
    Kokkos::deep_copy(fvc_lo, lo_h);
  }
  // face neighbours: local index, -1 physical, -2 remote (fatal in stage 1)
  {
    RV_REALLOC(fvc_nb, nmb, 7);   // (+ column 6: the block's tile colour offset)
    auto nb_h = Kokkos::create_mirror_view(fvc_nb);
    int nbx[3] = {1, 1, 1};
    for (int g = 0; g < pm->nmb_total; ++g) {
      nbx[0] = std::max(nbx[0], pm->lloc_eachmb[g].lx1 + 1);
      nbx[1] = std::max(nbx[1], pm->lloc_eachmb[g].lx2 + 1);
      nbx[2] = std::max(nbx[2], pm->lloc_eachmb[g].lx3 + 1);
    }
    std::vector<int> gof(nbx[0]*nbx[1]*nbx[2], -1);
    for (int g = 0; g < pm->nmb_total; ++g) {
      LogicalLocation &l = pm->lloc_eachmb[g];
      gof[(l.lx3*nbx[1] + l.lx2)*nbx[0] + l.lx1] = g;
    }
    const int me = global_variable::my_rank, g0 = pm->gids_eachrank[me];
    const BoundaryFace bf[6] = {BoundaryFace::inner_x1, BoundaryFace::outer_x1,
                                BoundaryFace::inner_x2, BoundaryFace::outer_x2,
                                BoundaryFace::inner_x3, BoundaryFace::outer_x3};
    fvc_nbg.assign(nmb*6, -1);
    fvc_nbf.assign(nmb*6, -1);
    // (a layered mesh: each x1 row its own lateral block counts; an x1 face between rows
    // of two lateral factors is a 2:1 interface, fvc_nb -3, its reads ScFvcLaySetup's)
    fvc_lay = pm->layered && fvc_geo != 2;
    auto rowb = [&](const int a, const int lx1) -> int {
      if (!pm->layered || a == 0) {return nbx[a];}
      return (a == 1) ? pm->nmb_rootx2/pm->LayF(lx1) : pm->nmb_rootx3/pm->LayF(lx1);
    };
    for (int m = 0; m < nmb && fvc_geo != 2; ++m) {   // (cs: ScFvcCsSetup)
      LogicalLocation &l = pm->lloc_eachmb[g0 + m];
      const int lx[3] = {static_cast<int>(l.lx1), static_cast<int>(l.lx2),
                         static_cast<int>(l.lx3)};
      nb_h(m,6) = (lx[0]*fvc_nt[0] + lx[1]*fvc_nt[1] + lx[2]*fvc_nt[2]) & 1;
      for (int f = 0; f < 6; ++f) {
        const int a = f/2, s = (f & 1) ? 1 : -1;
        int q[3] = {lx[0], lx[1], lx[2]};
        q[a] += s;
        nb_h(m,f) = -1;
        if (nx[a] == 1) {continue;}
        const bool per = (pm->mesh_bcs[bf[f]] == BoundaryFlag::periodic);
        const int nba = rowb(a, lx[0]);
        if (q[a] < 0 || q[a] >= nba) {
          if (!per) {
            if (pm->mesh_bcs[bf[f]] == BoundaryFlag::reflect ||
                (a == 0 && ((f == 0 && ibc_x1min == VET_IBC_REFLECT) ||
                            (f == 1 && ibc_x1max == VET_IBC_REFLECT)))) {
              ScFatal("rad_vet/ray_fvc: a mirror face is not in stage 1");
            }
            continue;
          }
          q[a] = (q[a] + nba) % nba;
          fvc_per = true;
        }
        if (a == 0 && pm->layered && pm->LayF(q[0]) != pm->LayF(lx[0])) {
          nb_h(m,f) = -3;   // (a 2:1 interface: no record, the staging's)
          continue;
        }
        const int g = gof[(q[2]*nbx[1] + q[1])*nbx[0] + q[0]];
        if (g < 0) {ScFatal("rad_vet/ray_fvc: incomplete MeshBlock grid");}
        // (a remote neighbour: a halo record, FvcHaloSetup)
        fvc_nbg[m*6 + f] = g;
        fvc_nbf[m*6 + f] = f ^ 1;
        nb_h(m,f) = (pm->rank_eachmb[g] != me) ? -2 : g - g0;
      }
    }
    Kokkos::deep_copy(fvc_nb, nb_h);
    // the global tile grid (the wave sweep's levels): each block's first global tile and
    // the global tile counts
    RV_REALLOC(fvc_gt, nmb, 3);
    auto gt_h = Kokkos::create_mirror_view(fvc_gt);
    for (int a = 0; a < 3; ++a) {fvc_ng[a] = nbx[a]*fvc_nt[a];}
    // (every block's, for the halo's lists of a remote neighbour: FvcHaloLists; cs
    // overwrites the colours in ScFvcCsSetup)
    fvc_gtg.assign(pm->nmb_total*3, 0);
    fvc_tclg.assign(static_cast<size_t>(pm->nmb_total)*fvc_ntile, 0);
    for (int g = 0; g < pm->nmb_total; ++g) {
      LogicalLocation &l = pm->lloc_eachmb[g];
      const int lx[3] = {static_cast<int>(l.lx1), static_cast<int>(l.lx2),
                         static_cast<int>(l.lx3)};
      const int c6 = (lx[0]*fvc_nt[0] + lx[1]*fvc_nt[1] + lx[2]*fvc_nt[2]) & 1;
      for (int a = 0; a < 3; ++a) {fvc_gtg[g*3 + a] = lx[a]*fvc_nt[a];}
      for (int T = 0; T < fvc_ntile; ++T) {
        const int Tc[3] = {T % fvc_nt[0], (T/fvc_nt[0]) % fvc_nt[1],
                           T/(fvc_nt[0]*fvc_nt[1])};
        fvc_tclg[static_cast<size_t>(g)*fvc_ntile + T] = (c6 + Tc[0] + Tc[1] + Tc[2]) & 1;
      }
    }
    for (int m = 0; m < nmb; ++m) {
      LogicalLocation &l = pm->lloc_eachmb[g0 + m];
      gt_h(m,0) = static_cast<int>(l.lx1)*fvc_nt[0];
      gt_h(m,1) = static_cast<int>(l.lx2)*fvc_nt[1];
      gt_h(m,2) = static_cast<int>(l.lx3)*fvc_nt[2];
    }
    Kokkos::deep_copy(fvc_gt, gt_h);
    // the tile colours: two, the parity of the global tile index
    RV_REALLOC(fvc_tcl, nmb*fvc_ntile);
    auto tcl_h = Kokkos::create_mirror_view(fvc_tcl);
    for (int m = 0; m < nmb; ++m) {
      for (int T = 0; T < fvc_ntile; ++T) {
        const int Tc[3] = {T % fvc_nt[0], (T/fvc_nt[0]) % fvc_nt[1],
                           T/(fvc_nt[0]*fvc_nt[1])};
        tcl_h(m*fvc_ntile + T) = (nb_h(m,6) + Tc[0] + Tc[1] + Tc[2]) & 1;
      }
    }
    Kokkos::deep_copy(fvc_tcl, tcl_h);
    fvc_ncol = 2;
  }
  // buffers
  // (one buffer: per tile the three axes' exit planes at their own sizes, RayReal; only
  // the tile rows the walk reads: ScFvcFrLayout)
  fvc_frr.clear();
  fvc_frdm = 0.0;
  ScFvcFrLayout(ScFvcFrRows());
  RV_REALLOC(fvc_dsb, nmb, indcs.nx3, indcs.nx2, indcs.nx1);
  RV_REALLOC(fvc_xn, nmb, indcs.nx3, indcs.nx2, indcs.nx1);
  if (fvc_geo == 1) {
    ScFvcSpSetup();   // (the remap tables, sc_fvc_sp.cpp)
  } else if (fvc_geo == 2) {
    ScFvcCsSetup();   // (panels, seams, colours, tables: sc_fvc_cs.cpp)
  }
  RV_REALLOC(fvc_od, n);
  RV_REALLOC(fvc_odi, n);
  RV_REALLOC(fvc_oo, 9);
  FvcWaveLevels();   // (the wave sweep's launch per tile and octant)
  FvcHaloSetup();   // (remote neighbours: records, buffers; sc_fvc_halo.cpp)
  fvc_on = true;
  fvc_par = 0;
  fvc_cold = true;
  fvc_alpha = -1.0e300;
  // a restart: the file's planes, fvc_psol and fvc_cyc0 (the straight run's state), not a
  // cold seed (io/rad_vet_restart.cpp)
  if (FvcRstApply()) {fvc_cold = false;}
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FvcWaveLevels
//! \brief the wave sweep's launch of every (block, tile, octant): a tile runs after every
//! upwind tile of the octant.  Uniform mesh: sum_a of the mirrored global tile index
//! (the levels as before, bitwise).  Layered (2:1 lateral interfaces): the lateral index
//! in the finest row's tiles, a coarse tile at its downwind-most finest tile (its fine
//! x1 neighbours upwind are then at most level - 1 x1 step), and the x1 index weighted
//! A = 1 + (lateral axes) (Fmax - 1), so a coarse tile's fine downwind x1 neighbours
//! (lateral index from its first finest tile) still come later.  One host table for the
//! pass (fvc_wlt) and the halo lists (fvc_wltg, every block's)

void RadiationVet::FvcWaveLevels() {
  Mesh *pm = pmy_pack->pmesh;
  const int nmb = pmy_pack->nmb_thispack, ntile = fvc_ntile;
  const int g0 = pm->gids_eachrank[global_variable::my_rank];
  const bool lay = pm->layered && fvc_geo != 2;
  int fmin = 1 << 30, fmax = 1;
  for (int g = 0; g < pm->nmb_total && lay; ++g) {
    const int f = pm->LayF(pm->lloc_eachmb[g].lx1);
    fmin = std::min(fmin, f);
    fmax = std::max(fmax, f);
  }
  if (!lay) {fmin = 1; fmax = 1;}
  const int frx = fmax/fmin;
  const int nlat = (pm->mb_indcs.nx2 > 1 ? 1 : 0) + (pm->mb_indcs.nx3 > 1 ? 1 : 0);
  const int A = lay ? 1 + nlat*(frx - 1) : 1;
  fvc_wltg.assign(static_cast<size_t>(pm->nmb_total)*ntile*8, 0);
  int lmx = 0;
  for (int g = 0; g < pm->nmb_total; ++g) {
    const int fr = lay ? pm->LayF(pm->lloc_eachmb[g].lx1)/fmin : 1;
    for (int T = 0; T < ntile; ++T) {
      const int Tc[3] = {T % fvc_nt[0], (T/fvc_nt[0]) % fvc_nt[1],
                         T/(fvc_nt[0]*fvc_nt[1])};
      for (int o = 0; o < 8; ++o) {
        int L = 0;
        for (int a = 0; a < 3; ++a) {
          const int sg = (o >> a) & 1 ? -1 : 1;
          const int G = fvc_gtg[g*3 + a] + Tc[a];
          if (a == 0 || fr == 1) {
            L += ((a == 0) ? A : 1)*((sg > 0) ? G : fvc_ng[a] - 1 - G);
          } else {   // (finest tiles: this tile covers fr of them)
            const int Gf = G*fr;
            L += (sg > 0) ? Gf + fr - 1 : fvc_ng[a] - 1 - Gf;
          }
        }
        fvc_wltg[(static_cast<size_t>(g)*ntile + T)*8 + o] = L;
        lmx = std::max(lmx, L);
      }
    }
  }
  fvc_nwl = lmx + 1;
  RV_REALLOC(fvc_wlt, std::max(1, nmb*ntile*8));
  auto w_h = Kokkos::create_mirror_view(fvc_wlt);
  for (int m = 0; m < nmb; ++m) {
    for (int q = 0; q < ntile*8; ++q) {
      w_h(m*ntile*8 + q) = fvc_wltg[static_cast<size_t>(g0 + m)*ntile*8 + q];
    }
  }
  Kokkos::deep_copy(fvc_wlt, w_h);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvcTables
//! \brief per direction set: the octant lists and the pair table (per block and x1 cell:
//! a stretched x1 grid keeps its own widths)

void RadiationVet::ScFvcTables() {
  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n = vgd_n, is = indcs.is;
  const bool act2 = indcs.nx2 > 1, act3 = indcs.nx3 > 1;
  auto dir_h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_dir);
  auto od_h = Kokkos::create_mirror_view(fvc_od);
  auto oo_h = Kokkos::create_mirror_view(fvc_oo);
  auto odi_h = Kokkos::create_mirror_view(fvc_odi);
  int c = 0, mx = 0;
  for (int o = 0; o < 8; ++o) {
    oo_h(o) = c;
    for (int d = 0; d < n; ++d) {
      const Real nr[3] = {dir_h(d,0), act2 ? dir_h(d,1) : 0.0, act3 ? dir_h(d,2) : 0.0};
      Real nc[3];
      FvcCleanDir(nr, nc);   // (the shared rule, sc_fvc_geo.hpp)
      const int s1 = (nc[0] < 0.0) ? 1 : 0;
      const int s2 = (nc[1] < 0.0) ? 2 : 0;
      const int s3 = (nc[2] < 0.0) ? 4 : 0;
      if ((s1 | s2 | s3) == o) {odi_h(d) = c - oo_h(o); od_h(c++) = d;}
    }
    mx = std::max(mx, c - oo_h(o));
  }
  oo_h(8) = c;
  Kokkos::deep_copy(fvc_od, od_h);
  Kokkos::deep_copy(fvc_oo, oo_h);
  Kokkos::deep_copy(fvc_odi, odi_h);
  fvc_maxo = mx;   // (the ring: per-team scratch in the pass)
  if (fvc_lay) {ScFvcLaySetup();}   // (2:1 layer interfaces, per set: sc_fvc_layer.cpp)
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvcCutSet
//! \brief the ray cut (line-3y): no walk below the cut's tile row. As the sweeps', the
//! cut is vray_icut (RayCut: 10 optical depths below the lowest shell with a share of
//! the rays; below it the closure is the diffusion limit, cln_gd_thk). Block m's first
//! walked shell fvc_wcb(m) = the cut's block-local shell rounded down to the tile (the
//! mesh's tile counts are the same in every layout, so is the walked set); no new key,
//! the pad is the tile. No cut (vray_icut 0): every tile, as before

void RadiationVet::ScFvcCutSet() {
  const int nmb = pmy_pack->nmb_thispack, n1 = pmy_pack->pmesh->mb_indcs.nx1;
  const int t1 = fvc_t[0];
  std::vector<int> cb(nmb, 0);
  bool any = false;
  for (int m = 0; m < nmb; ++m) {
    const int lv = (static_cast<int>(vgd_x1lv.size()) > m) ? vgd_x1lv[m] : 0;
    const int c = vray_icut - lv*n1;   // (block-local; <= 0: all walked)
    cb[m] = (c <= 0) ? 0 : std::min((c/t1)*t1, n1 + t1);
    any = any || cb[m] > 0;
  }
  if (!fvc_wcb.is_allocated() || fvc_wcb.extent_int(0) != nmb) {
    fvc_wcb = DvceArray1D<int>("vet_fvc_cb", nmb);
    fvc_wcbh.assign(nmb, -1);
  }
  if (cb != fvc_wcbh) {
    auto h = Kokkos::create_mirror_view(fvc_wcb);
    for (int m = 0; m < nmb; ++m) {h(m) = cb[m];}
    Kokkos::deep_copy(fvc_wcb, h);
    fvc_wcbh = cb;
  }
  // (every rank alike, from the mesh's cut: the faces below take RayFaceSums, whose ghost
  // exchanges all ranks join, also those whose blocks are all walked)
  const int bg = (vray_icut > 0) ? (vray_icut/t1)*t1 : 0;
  fvc_cut = bg > 0;
  (void) any;
  // (the walk's base on a face between two MeshBlocks along x1)
  fvc_cutx1 = fvc_cut && vgd_nb1 > 1 && bg % n1 == 0 && bg < vgd_nb1*n1;
  // (the stored tile rows follow the cut)
  if (fvc_fr.is_allocated()) {
    const std::vector<int> r0 = ScFvcFrRows();
    if (r0 != fvc_frr) {ScFvcFrLayout(r0);}
  }
}

//----------------------------------------------------------------------------------------
//! \fn std::vector<int> RadiationVet::ScFvcFrRows
//! \brief per MeshBlock the first tile row fvc_fr stores, from the cut as ScFvcCutSet
//! makes it (fvc_wcb): all rows without a cut in the block; else the row below the walked
//! ones (ScFvcCutFill's) and up; none where that row is not walked either (c > nx1)

std::vector<int> RadiationVet::ScFvcFrRows() const {
  const int nmb = pmy_pack->nmb_thispack, n1 = pmy_pack->pmesh->mb_indcs.nx1;
  const int t1 = fvc_t[0], nt1 = fvc_nt[0];
  std::vector<int> r0(nmb, 0);
  for (int m = 0; m < nmb; ++m) {
    const int lv = (static_cast<int>(vgd_x1lv.size()) > m) ? vgd_x1lv[m] : 0;
    const int c0 = vray_icut - lv*n1;
    const int c = (c0 <= 0) ? 0 : std::min((c0/t1)*t1, n1 + t1);   // (fvc_wcb's)
    r0[m] = (c <= 0) ? 0 : ((c > n1) ? nt1 : std::min(c/t1 - 1, nt1));
  }
  return r0;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvcFrLayout
//! \brief fvc_fr holds the tile rows r0(m) and up of each block, plus one dead slot
//! (FvcFrMap). A new layout keeps the tiles both store, bitwise; a tile it adds (the cut
//! moved down) takes the seed (ScFvcSeed: its exit faces the S of their cells, as a cold
//! start's; the row below the walk then gets ScFvcCutFill's x1 planes); a tile it drops
//! adds its largest |plane| to fvc_frdm, which the convergence test's plane maximum takes
//! as when every row was stored (the dropped rows are never written again there). The
//! restart file keeps the full layout (io/rad_vet_restart.cpp)

void RadiationVet::ScFvcFrLayout(const std::vector<int> &r0) {
  const int nmb = pmy_pack->nmb_thispack, n = vgd_n;
  const int nt1 = fvc_nt[0], ntile = fvc_ntile, nrow = ntile/std::max(nt1, 1);
  const int64_t tz = static_cast<int64_t>(n)*
      (fvc_t[1]*fvc_t[2] + fvc_t[0]*fvc_t[2] + fvc_t[0]*fvc_t[1]);   // (one tile's)
  FvcFrMap nm;
  nm.nt1 = nt1;
  nm.b = DvceArray1D<int64_t>("vet_fvc_frb", std::max(nmb, 1));
  nm.r0 = DvceArray1D<int>("vet_fvc_fr0", std::max(nmb, 1));
  auto bh = Kokkos::create_mirror_view(nm.b);
  auto rh = Kokkos::create_mirror_view(nm.r0);
  int64_t ns = 0;
  for (int m = 0; m < nmb; ++m) {
    bh(m) = ns;
    rh(m) = r0[m];
    ns += static_cast<int64_t>(nrow)*(nt1 - r0[m]);
  }
  nm.dead = ns;
  Kokkos::deep_copy(nm.b, bh);
  Kokkos::deep_copy(nm.r0, rh);
  Kokkos::View<RayReal*, DevMemSpace> nf("vet_fvc_fr", (ns + 1)*tz);
  const bool old = fvc_fr.is_allocated() && !fvc_frr.empty();
  DvceArray1D<int> sel("vet_fvc_frsel", ns + 1);
  if (old) {
    auto of = fvc_fr;
    const FvcFrMap om = fvc_frm;
    Real dm = 0.0;
    // (the dropped tiles' largest |plane|; NaN (the wiring check's) is skipped, as fmax)
    Kokkos::parallel_reduce("vet_fvc_frdrop",
        Kokkos::MDRangePolicy<DevExeSpace, Kokkos::Rank<3>>({0, 0, 0}, {nmb, ntile,
                                                                 static_cast<int>(tz)}),
    KOKKOS_LAMBDA(const int m, const int T, const int q, Real &x) {
      const int64_t so = om(m, T), sn = nm(m, T);
      if (so == om.dead) {return;}
      if (sn == nm.dead) {
        x = fmax(x, fabs(static_cast<Real>(of(so*tz + q))));
      } else {
        nf(sn*tz + q) = of(so*tz + q);
      }
    }, Kokkos::Max<Real>(dm));
    fvc_frdm = std::max(fvc_frdm, dm);
    // (the tiles only the new layout stores: the seed)
    Kokkos::parallel_for("vet_fvc_frnew", Kokkos::MDRangePolicy<DevExeSpace,
                         Kokkos::Rank<2>>({0, 0}, {nmb, ntile}),
    KOKKOS_LAMBDA(const int m, const int T) {
      const int64_t sn = nm(m, T);
      if (sn != nm.dead && om(m, T) == om.dead) {sel(sn) = 1;}
    });
  }
  // (the dead slot: 0; NaN under the wiring check, which reads it as a read of a row the
  // walk does not store)
  if (fvc_wire) {
    Kokkos::deep_copy(Kokkos::subview(nf, std::make_pair(ns*tz, (ns + 1)*tz)),
                      std::numeric_limits<RayReal>::quiet_NaN());
  }
  fvc_fr = nf;
  fvc_frm = nm;
  fvc_frr = r0;
  if (old) {ScFvcSeed(sel);}
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvcCutFill
//! \brief the exit planes along x1 of the tile row just below the walked ones (fvc_wcb):
//! the light entering the first walked shell is the diffusion limit ThickI of the cell
//! below (the closure's cln_gd_thk numbers: the same frame, E and F of iw), as the
//! sweeps' first swept shell takes the light below the cut

void RadiationVet::ScFvcCutFill() {
  if (!fvc_cut) {return;}
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n = vgd_n, n1 = indcs.nx1;
  const int is = indcs.is, js = indcs.js, ks = indcs.ks, nj = indcs.nx2, nk = indcs.nx3;
  const int t1 = fvc_t[0], t2 = fvc_t[1], t3 = fvc_t[2];
  const int nt1 = fvc_nt[0], nt2 = fvc_nt[1], ntile = fvc_ntile;
  const int ptot = t2*t3 + t1*t3 + t1*t2;
  const int og = vgd_w - indcs.ng, ok = vgd_w - ks;
  auto cb_ = fvc_wcb;
  auto fr_ = fvc_fr;
  const FvcFrMap frm_ = fvc_frm;
  auto iw_ = iw;
  auto dir_ = vgd_dir;
  auto x3v = pmy_pack->pcoord->x3v;
  const bool loc = (vgd_locf == 1), lcs = (vgd_locf == 2);
  auto cr_ = vgd_csr;
  auto lp_ = vgd_lcp;
  const Real ic = 1.0/c_light;
  SolveArgs x = MakeArgs();
  const SolveArgs *px = DevArgs(x, 3);
  const int tsz =
      std::is_same_v<DevExeSpace, Kokkos::DefaultHostExecutionSpace> ? 1 : 32;
  Kokkos::parallel_for("vet_fvc_cutfill",
                       Kokkos::TeamPolicy<>(DevExeSpace(), nmb*nk*nj, tsz),
  KOKKOS_LAMBDA(TeamMember_t tm) {
    const int t = tm.league_rank(), jj = t % nj, kk = (t/nj) % nk, m = t/(nj*nk);
    const int c = cb_(m);
    if (c <= 0 || c > n1) {return;}   // (all walked, or the row below is not walked)
    const int r = c/t1 - 1;            // (the tile row below the walk)
    const int i = is + c - 1, j = js + jj, k = ks + kk;
    const SolveArgs &x = *px;
    Real e[3][3];
    ThickFrame(x, x3v, m, k, j, i, e);
    for (int b = 0; b < 3 && loc; ++b) {
      for (int q = 0; q < 3; ++q) {e[b][q] = (b == q) ? 1.0 : 0.0;}
    }
    const Real f[3] = {iw_(m,VET_IW_F1,k,j,i), iw_(m,VET_IW_F2,k,j,i),
                       iw_(m,VET_IW_F3,k,j,i)}, en = iw_(m,VET_IW_EN,k,j,i);
    Real ec[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
    if (lcs) {ScLocCsCell(cr_, lp_, m, k+ok, j+og, ec);}
    const int T = r + nt1*(jj/t2 + nt2*(kk/t3));
    const int col = (jj % t2) + t2*(kk % t3);
    const int64_t b0 = (frm_(m, T)*ptot + col)*n;
    Kokkos::parallel_for(Kokkos::TeamThreadRange(tm, n), [&](const int d) {
      Real nv[3] = {dir_(d,0), dir_(d,1), dir_(d,2)};
      if (lcs) {ScLocToCart(dir_(d,0), dir_(d,1), dir_(d,2), ec, nv);}
      fr_(b0 + d) = static_cast<RayReal>(ThickI(e, f, en, ic, nv));
    });
  });
  // (dbg_fvc_wire: the rows below the filled one are not stored; their reads land on the
  // dead slot, NaN under the wiring check: ScFvcFrLayout)
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvcPass
//! \brief one ray_fvc pass (on a cold start: as many as the tiles need to cross the
//! block, so the lagged tile faces start converged)

void RadiationVet::ScFvcPass() {
  if (!fvc_on) {ScFvcSetup();}
  if (fvc_alpha != vgd_alpha) {
    ScFvcTables();
    fvc_alpha = vgd_alpha;
    if (fvc_hon) {FvcHaloLists();}   // (the octants' directions: the per-launch lists)
  }
  int np = fvc_np;
  const int cyc = pmy_pack->pmesh->ncycle;
  fvc_wave = false;
  if (ScTd().q < 0.0) {   // (I^n's own moments: one pass, planes untouched, cold kept)
    np = 1;
  } else if (fvc_cold) {
    ScFvcSeed();
    fvc_psol = false;
    fvc_cold = false;
    fvc_cyc0 = cyc;
    if (fvc_wv > 0) {   // (the wave sweep: the tiles in global upwind order, one pass)
      fvc_wave = true;
    } else {
      // (the MESH's tile counts, not the block's: the same number of cold passes in every
      // layout; line-3h a50118667)
      np = fvc_np*(fvc_ng[0] + fvc_ng[1] + fvc_ng[2]);
    }
  } else if (fvc_wv > 1 || (fvc_wv == 1 && cyc == fvc_cyc0)) {
    fvc_wave = true;   // (every build of the cold start's step; ray_fvc_wave 2: all)
  }
  if (fvc_wave) {np = 1;}
  ScFvcCutSet();   // (the ray cut: the walked tile rows; line-3y)
  ScFvcCutFill();
  // converging builds: their planes are solved, passes until the largest plane change is
  // at a stored ray's rounding, max(kRayRound, 64 eps), of the largest plane: (w) a wave
  // sweep of the cold start's step on a mesh with periodic wraps (the one lagged read
  // left), at most the global tile chain sum_a NG_a sweeps; (f) without the wave sweep,
  // the first step's builds (its closure redos and a static start's build, line-3l
  // 1ab875a29): each redo starts from I^0 again, so planes one pass behind would feed
  // every redo a lagged light and the redos never settle (obs star_smoke sp: 20 redos),
  // at most np + the cold start's DAG length (the mesh's tile counts). A warning if the
  // cap is reached. Builds without memory (q = 0: the static start, clean_init's steady
  // passes) converge too, at least two passes: their lagged entries read the neighbours'
  // cell means of this build (vgd_i, valid only after a pass of the build: the mem_arena
  // puts the solve's scratch over it between builds), not S, which in the thin top is far
  // below the light and made the steady passes a slow lambda iteration (line-3l
  // 8a885990d). A time step's ordinary build keeps one pass (the planes lag by dt; its
  // lagged entries take X^n)
  const bool q0 = ScTd().q == 0.0;
  const bool cvgw = fvc_wave && fvc_per && cyc == fvc_cyc0;
  // (the redos are a fresh start's first step's, ncycle 0 as ClosureRedo's test:
  // cln_redo_n stays 0 in a restarted run, whose builds are ordinary steps' - one pass,
  // as the straight run's at that cycle)
  const bool redo1 = cln_redo_n >= 0 && cyc == 0;
  const bool cvgf = !fvc_wave && (redo1 || q0) && ScTd().q >= 0.0;
  const bool cvg = cvgw || cvgf;
  const int ncap = cvgw ? fvc_ng[0] + fvc_ng[1] + fvc_ng[2]
                        : np + fvc_np*(fvc_ng[0] + fvc_ng[1] + fvc_ng[2]);
  const Real ptol = std::max(kRayRound, 64.0*std::numeric_limits<Real>::epsilon());
  if (cvg && !fvc_chg.is_allocated()) {RV_REALLOC(fvc_chg, 1);}
  int p = 0;
  Real crel = 0.0;
  fvc_pib = 0;
  for (;;) {
    // (q = 0 over solved planes: the first pass only makes this build's vgd_i)
    fvc_nwp = q0 && cvgf && p == 0 && fvc_psol;
    fvc_trk = cvg && p >= np - 1 && !fvc_nwp;   // (np's passes as before; then until solved)
    if (fvc_trk) {Kokkos::deep_copy(fvc_chg, 0.0);}
    if (fvc_geo == 0) {
      ScFvcOne();
    } else if (fvc_geo == 1) {
      ScFvcOneSp();
    } else {
      ScFvcOneCs();
    }
    ++p;
    fvc_pib = p;
    if (fvc_nwp) {fvc_nwp = false; continue;}
    if (!fvc_trk) {
      if (p >= np) {break;}
      continue;
    }
    auto ch = Kokkos::create_mirror_view_and_copy(HostMemSpace(), fvc_chg);
    auto fr_ = fvc_fr;
    Real fm = 0.0;
    Kokkos::parallel_reduce("vet_fvc_frmax", Kokkos::RangePolicy<DevExeSpace,
        Kokkos::IndexType<int64_t>>(0, static_cast<int64_t>(fr_.extent(0))),
    KOKKOS_LAMBDA(const int64_t q, Real &x) {
      x = fmax(x, fabs(static_cast<Real>(fr_(q))));
    }, Kokkos::Max<Real>(fm));
    fm = std::max(fm, fvc_frdm);   // (the rows not stored: as when every row was)
    // (every rank the same decision: the passes exchange)
    const Real c0 = GlobalReduce(ch(0), true), c1 = GlobalReduce(fm, true);
    crel = (c1 > 0.0) ? c0/c1 : 0.0;
    if (fvc_dbg & 256) {
      std::printf("FVCCVG sweep %d max plane %.6e change %.6e\n", p - 1, c1, c0);
    }
    // (w: the first sweep's change is from the seed, not a test; q = 0: the lagged
    // entries read this build's vgd_i from the second pass on)
    if ((!(crel > ptol) && !((cvgw || q0) && p < 2)) || p >= ncap) {break;}
  }
  fvc_trk = false;
  // a 2:1 layer interface: the coarse face's booked sums (CLN_FX + 0..3) = the area mean
  // of its fine sub-faces' (ScX1Layer's sums rule; LayerBV::FixFlux, sum A_f F_f / A_c),
  // so the interface books the fine side's energy and momentum exactly; the finer side
  // keeps its own
  if (fvc_lay) {
    // (ray_fvc_dbg 1024, diagnostic: the walk's own coarse-face energy booking against
    // its fine sub-faces' area mean before the fix: FVCLAY max |change| / max |FX| on
    // the coarse interface faces; the frame turn between a coarse cell and its children,
    // O(dtheta^2) on sp, 0 on the slab)
    const bool lyd = (fvc_dbg & 1024) != 0;
    auto &ixl = pmy_pack->pmesh->mb_indcs;
    const int nmbl = pmy_pack->nmb_thispack, isl = ixl.is, iel = ixl.ie;
    const int ksl = ixl.ks, jsl = ixl.js, n2l = ixl.nx2, n3l = ixl.nx3;
    auto rol = pmy_pack->pmesh->play->Roles();
    auto csl = cln_s;
    DvceArray4D<Real> pre;
    if (lyd) {
      pre = DvceArray4D<Real>("vet_fvc_laydbg", nmbl, 2, n3l, n2l);
      par_for("vet_fvc_laydbg0", DevExeSpace(), 0, nmbl - 1, 0, 1, 0, n3l - 1, 0, n2l - 1,
      KOKKOS_LAMBDA(const int m, const int sd, const int k, const int j) {
        pre(m,sd,k,j) = csl(m,CLN_FX,ksl + k,jsl + j,sd ? iel + 1 : isl);
      });
    }
    pmy_pack->pmesh->play->FixFlux(cln_s, CLN_FX, 4);
    if (lyd) {
      Real dmx = 0.0, fmx = 0.0;
      Kokkos::parallel_reduce("vet_fvc_laydbg1", Kokkos::RangePolicy<>(DevExeSpace(), 0,
          nmbl*2*n3l*n2l),
      KOKKOS_LAMBDA(const int q, Real &a, Real &b) {
        const int j = q % n2l, k = (q/n2l) % n3l, sd = (q/(n2l*n3l)) % 2;
        const int m = q/(2*n2l*n3l);
        if (rol(2*m + sd,0) != 2) {return;}
        const Real v = csl(m,CLN_FX,ksl + k,jsl + j,sd ? iel + 1 : isl);
        a = fmax(a, fabs(v - pre(m,sd,k,j)));
        b = fmax(b, fabs(v));
      }, Kokkos::Max<Real>(dmx), Kokkos::Max<Real>(fmx));
      dmx = GlobalReduce(dmx, true);
      fmx = GlobalReduce(fmx, true);
      if (global_variable::my_rank == 0) {
        std::printf("FVCLAY cycle %d coarse-face booking vs fine mean: max change %.6e "
                    "max |FX| %.6e rel %.6e\n", cyc, dmx, fmx, (fmx > 0.0) ? dmx/fmx : 0.0);
      }
    }
  }
  fvc_pib = 0;   // (between builds vgd_i is the solve's scratch)
  if (cvg && !(crel > ptol)) {fvc_psol = true;}
  if (cvg && (cln_verbose > 0 || crel > ptol) && global_variable::my_rank == 0) {
    std::printf("%s<rad_vet> ray_fvc converging build: %d passes, planes' last change "
                "%.3e (cap %d)\n", (crel > ptol) ? "CLEAN WARNING " : "", p, crel, ncap);
  }
  if (fvc_dbg & 16) {   // (diagnostic: sums of the pass's products on rank 0)
    auto &indcs = pmy_pack->pmesh->mb_indcs;
    const int ks = indcs.ks, js = indcs.js, is = indcs.is, wb = vgd_w, n = vgd_n;
    auto vi_ = vgd_i;
    auto cl_ = cln_s;
    auto sb_ = fvc_dsb;
    auto cs_ = vgd_cs;
    Real sv = 0.0, sf = 0.0, sd = 0.0, sa = 0.0, ss = 0.0;
    Kokkos::parallel_reduce("vet_fvc_dbg", Kokkos::RangePolicy<>(DevExeSpace(), 0,
        pmy_pack->nmb_thispack*indcs.nx3*indcs.nx2*indcs.nx1),
    KOKKOS_LAMBDA(const int q, Real &a, Real &b, Real &c, Real &e, Real &f) {
      const int i = q % indcs.nx1, j = (q/indcs.nx1) % indcs.nx2;
      const int k = (q/(indcs.nx1*indcs.nx2)) % indcs.nx3;
      const int m = q/(indcs.nx1*indcs.nx2*indcs.nx3);
      for (int d = 0; d < n; ++d) {a += vi_(m,d,k + wb,j + wb,i + is);}
      b += cl_(m,CLN_FX,k + ks,j + js,i + is);
      // (fvc_dsb = sum_d w_d chi_d (sbar_d - S_c,d), and its scale chi S of the cell)
      c += sb_(m,k,j,i);
      e += fabs(sb_(m,k,j,i));
      f += exp(cs_(m,0,k + wb,j + wb,i + is) + cs_(m,1,k + wb,j + wb,i + is));
    }, sv, sf, sd, sa, ss);
    std::printf("FVCDBG passes %d q %.3e sum vgd_i %.6e sum FX %.6e sum dsb %.6e |dsb| "
                "%.6e chi S %.6e (cells %d, n %d)\n", np, ScTd().q, sv, sf, sd, sa, ss,
                pmy_pack->nmb_thispack*indcs.nx3*indcs.nx2*indcs.nx1, n);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvcSeed
//! \brief the lagged planes before the first pass: each face the S of its upwind cell.
//! sel (per fvc_fr slot, ScFvcFrLayout): only the slots marked; empty: every stored tile,
//! and the rows not stored give their largest |seed| to fvc_frdm (frmax's, as when they
//! were stored and seeded)

void RadiationVet::ScFvcSeed(const DvceArray1D<int> &sel, bool dmax) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n = vgd_n, wb = vgd_w, is = indcs.is;
  const int t1 = fvc_t[0], t2 = fvc_t[1], t3 = fvc_t[2];
  const int nt1 = fvc_nt[0], nt2 = fvc_nt[1], ntile = fvc_ntile, tf = fvc_tf;
  const int ptot = t2*t3 + t1*t3 + t1*t2;
  const int po[3] = {0, t2*t3, t2*t3 + t1*t3};
  auto fr_ = fvc_fr;
  const FvcFrMap frm_ = fvc_frm;
  const bool all = !sel.is_allocated();
  dmax = dmax || all;
  auto cs_ = vgd_cs;
  auto dir_ = vgd_dir;
  const bool act2 = indcs.nx2 > 1, act3 = indcs.nx3 > 1;
  Real dm = 0.0;
  Kokkos::parallel_reduce("vet_fvc_seed", Kokkos::MDRangePolicy<DevExeSpace,
                          Kokkos::Rank<4>>({0, 0, 0, 0}, {nmb, ntile, n, 3*tf}),
  KOKKOS_LAMBDA(const int m, const int T, const int d, const int ac, Real &xm) {
    const int64_t sl = frm_(m, T);
    if (sl != frm_.dead && !all && sel(sl) == 0) {return;}
    const int a = ac/tf, col = ac % tf;
    const int T1 = T % nt1, T2 = (T/nt1) % nt2, T3 = T/(nt1*nt2);
    const int tb = (a == 0) ? t2 : t1;
    const int cb = col % tb, cc = col/tb;
    int it, jt, kt;
    const Real nr[3] = {dir_(d,0), act2 ? dir_(d,1) : 0.0, act3 ? dir_(d,2) : 0.0};
    Real nc[3];
    FvcCleanDir(nr, nc);
    if (a == 0) {jt = cb; kt = cc; it = (nc[0] < 0.0) ? 0 : t1 - 1;
    } else if (a == 1) {it = cb; kt = cc; jt = (nc[1] < 0.0) ? 0 : t2 - 1;
    } else {it = cb; jt = cc; kt = (nc[2] < 0.0) ? 0 : t3 - 1;}
    if (it >= t1 || jt >= t2 || kt >= t3) {return;}
    const int i = is + T1*t1 + it, j = wb + T2*t2 + jt, k = wb + T3*t3 + kt;
    const RayReal v(exp(cs_(m,1,k,j,i)));
    if (sl == frm_.dead) {
      if (dmax) {xm = fmax(xm, fabs(static_cast<Real>(v)));}
    } else {
      fr_((sl*ptot + po[a] + col)*n + d) = v;
    }
  }, Kokkos::Max<Real>(dm));
  if (all) {fvc_frdm = dm;}
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvcOne
//! \brief one pass over every (block, tile)

void RadiationVet::ScFvcOne() {
  using G = FvcGeoCart;
  const G geo = {vgd_sx1f, vgd_lg, pmy_pack->pmb->mb_size};
#include "rad_vet/closure/rays/sc_fvc_pass.inc"
}

}  // namespace radvet
