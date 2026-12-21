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
#include <cstdio>
#include <string>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "utils/repro_sum.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/closure/rays/sc_band.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"
#include "rad_vet/closure/rays/sc_fvc_geo.hpp"
#include "rad_vet/closure/rays/sc_fvc_piece.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"

namespace radvet {
namespace fvcd {
// a cell's sums over an octant's directions (the vector lanes' reduction)
struct FvcAcc {
  Real v[26];
  KOKKOS_INLINE_FUNCTION FvcAcc() {for (int q = 0; q < 26; ++q) {v[q] = 0.0;}}
  KOKKOS_INLINE_FUNCTION FvcAcc &operator+=(const FvcAcc &o) {
    for (int q = 0; q < 26; ++q) {v[q] += o.v[q];}
    return *this;
  }
};

}  // namespace fvcd
}  // namespace radvet

namespace Kokkos {
template <> struct reduction_identity<radvet::fvcd::FvcAcc> {
  KOKKOS_FORCEINLINE_FUNCTION static radvet::fvcd::FvcAcc sum() {
    return radvet::fvcd::FvcAcc();
  }
};
}  // namespace Kokkos

namespace radvet {

namespace {
[[noreturn]] void ScFatal(const std::string &msg) {
  ScFatalAt(__FILE__, "<rad_vet>/ray_fvc: ", msg);
}
constexpr int FVC_NP = 9;    // pairs per (cell, direction) slot count (FvcBoxPairs)
constexpr int FVC_PS = 11;   // Reals per pair: g, f, a, V, l, xi[3], xe[3]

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

// a piece's mean S (FvcPieceLin's sbar)
KOKKOS_INLINE_FUNCTION
Real sbr0(const Real sout, const Real sl, const Real chi, const Real l) {
  return sout - 0.5*sl*chi*l;
}

KOKKOS_INLINE_FUNCTION
Real FvcMinmod(const Real a, const Real b) {   // (and MC from it)
  return (a*b <= 0.0) ? 0.0 : ((fabs(a) < fabs(b)) ? a : b);
}
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvcSetup
//! \brief tiles, level lists, block neighbours, the pair table and the buffers

void RadiationVet::ScFvcSetup() {
  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n = vgd_n;
  const int nx[3] = {indcs.nx1, indcs.nx2, indcs.nx3};
  if (vgd_slab != 1) {ScFatal("rad_vet/ray_fvc: Cartesian slab only (stage 1)");}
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
    for (int m = 0; m < nmb; ++m) {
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
        if (q[a] < 0 || q[a] >= nbx[a]) {
          if (!per) {
            if (pm->mesh_bcs[bf[f]] == BoundaryFlag::reflect ||
                (a == 0 && ((f == 0 && ibc_x1min == VET_IBC_REFLECT) ||
                            (f == 1 && ibc_x1max == VET_IBC_REFLECT)))) {
              ScFatal("rad_vet/ray_fvc: a mirror face is not in stage 1");
            }
            continue;
          }
          q[a] = (q[a] + nbx[a]) % nbx[a];
        }
        const int g = gof[(q[2]*nbx[1] + q[1])*nbx[0] + q[0]];
        if (g < 0) {ScFatal("rad_vet/ray_fvc: incomplete MeshBlock grid");}
        if (pm->rank_eachmb[g] != me) {
          ScFatal("rad_vet/ray_fvc: a remote MeshBlock neighbour is not in stage 1");
        }
        nb_h(m,f) = g - g0;
      }
    }
    Kokkos::deep_copy(fvc_nb, nb_h);
  }
  // buffers
  const int64_t npl = static_cast<int64_t>(nmb)*fvc_ntile*n*3*tf;
  RV_REALLOC(fvc_fr, npl);   // (one buffer: the two colours)
  RV_REALLOC(fvc_dsb, nmb, indcs.nx3, indcs.nx2, indcs.nx1);
  RV_REALLOC(fvc_xn, nmb, indcs.nx3, indcs.nx2, indcs.nx1);
  RV_REALLOC(fvc_pr, nmb, indcs.nx1, FVC_NP*FVC_PS, n);
  RV_REALLOC(fvc_pn, nmb, indcs.nx1, n);
  RV_REALLOC(fvc_od, n);
  RV_REALLOC(fvc_oo, 9);
  fvc_on = true;
  fvc_par = 0;
  fvc_cold = true;
  fvc_alpha = -1.0e300;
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
      if ((s1 | s2 | s3) == o) {od_h(c++) = d;}
    }
    mx = std::max(mx, c - oo_h(o));
  }
  oo_h(8) = c;
  Kokkos::deep_copy(fvc_od, od_h);
  Kokkos::deep_copy(fvc_oo, oo_h);
  if (mx != fvc_maxo || !fvc_rg.is_allocated()) {
    fvc_maxo = mx;
    RV_REALLOC(fvc_rg, static_cast<int64_t>(nmb)*fvc_ntile*mx*3*fvc_tf*3);
  }
  auto dir_ = vgd_dir;
  auto pr_ = fvc_pr;
  auto pn_ = fvc_pn;
  auto x1f_ = vgd_sx1f;
  auto &mbsize = pmy_pack->pmb->mb_size;
  const ScLG lg_ = vgd_lg;
  par_for("vet_fvc_pairs", DevExeSpace(), 0, nmb - 1, 0, indcs.nx1 - 1, 0, n - 1,
  KOKKOS_LAMBDA(const int m, const int i, const int d) {
    const Real dw[3] = {x1f_(m,is + i + 1) - x1f_(m,is + i), lg_.Dx2(mbsize, m),
                        lg_.Dx3(mbsize, m)};
    const Real nv[3] = {dir_(d,0), act2 ? dir_(d,1) : 0.0, act3 ? dir_(d,2) : 0.0};
    FvcPair p[FVC_NP];
    const int np = FvcBoxPairsFast(dw, nv, p);
    pn_(m,i,d) = np;
    for (int q = 0; q < np; ++q) {
      const int b = q*FVC_PS;
      pr_(m,i,b,d) = p[q].g;
      pr_(m,i,b+1,d) = p[q].f;
      pr_(m,i,b+2,d) = p[q].a;
      pr_(m,i,b+3,d) = p[q].V;
      pr_(m,i,b+4,d) = p[q].l;
      for (int r = 0; r < 3; ++r) {
        pr_(m,i,b+5+r,d) = p[q].xi[r]/dw[r];   // (in cells)
        pr_(m,i,b+8+r,d) = p[q].xe[r];
      }
    }
  });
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
  }
  int np = fvc_np;
  if (fvc_cold) {
    np = fvc_np*(fvc_nt[0] + fvc_nt[1] + fvc_nt[2]);
    ScFvcSeed();
    fvc_cold = false;
  }
  for (int p = 0; p < np; ++p) {ScFvcOne();}
  if (fvc_dbg & 16) {   // (diagnostic: sums of the pass's products on rank 0)
    auto &indcs = pmy_pack->pmesh->mb_indcs;
    const int ks = indcs.ks, js = indcs.js, is = indcs.is, wb = vgd_w, n = vgd_n;
    auto vi_ = vgd_i;
    auto cl_ = cln_s;
    Real sv = 0.0, sf = 0.0, mx = 0.0;
    Kokkos::parallel_reduce("vet_fvc_dbg", Kokkos::RangePolicy<>(DevExeSpace(), 0,
        pmy_pack->nmb_thispack*indcs.nx3*indcs.nx2*indcs.nx1),
    KOKKOS_LAMBDA(const int q, Real &a, Real &b) {
      const int i = q % indcs.nx1, j = (q/indcs.nx1) % indcs.nx2;
      const int k = (q/(indcs.nx1*indcs.nx2)) % indcs.nx3;
      const int m = q/(indcs.nx1*indcs.nx2*indcs.nx3);
      for (int d = 0; d < n; ++d) {a += vi_(m,d,k + wb,j + wb,i + is);}
      b += cl_(m,CLN_FX,k + ks,j + js,i + is);
    }, sv, sf);
    std::printf("FVCDBG passes %d q %.3e sum vgd_i %.6e sum FX %.6e (cells %d, n %d)\n", np,
                ScTd().q, sv, sf, pmy_pack->nmb_thispack*indcs.nx3*indcs.nx2*indcs.nx1, n);
    (void) mx;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvcSeed
//! \brief the lagged planes before the first pass: each face the S of its upwind cell

void RadiationVet::ScFvcSeed() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n = vgd_n, wb = vgd_w, is = indcs.is;
  const int t1 = fvc_t[0], t2 = fvc_t[1], t3 = fvc_t[2];
  const int nt1 = fvc_nt[0], nt2 = fvc_nt[1], ntile = fvc_ntile, tf = fvc_tf;
  const int64_t npl = static_cast<int64_t>(nmb)*ntile*n*3*tf;
  auto fr_ = fvc_fr;
  auto cs_ = vgd_cs;
  auto dir_ = vgd_dir;
  const int par = fvc_par;
  const bool act2 = indcs.nx2 > 1, act3 = indcs.nx3 > 1;
  par_for("vet_fvc_seed", DevExeSpace(), 0, nmb - 1, 0, ntile - 1, 0, n - 1, 0, 3*tf - 1,
  KOKKOS_LAMBDA(const int m, const int T, const int d, const int ac) {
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
    fr_(par*npl + (((static_cast<int64_t>(m)*ntile + T)*3 + a)*tf + col)*n + d) =
        exp(cs_(m,1,k,j,i));
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvcOne
//! \brief one pass over every (block, tile)

void RadiationVet::ScFvcOne() {
  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n = vgd_n, wb = vgd_w;
  const int is = indcs.is, js = indcs.js, ks = indcs.ks;
  const int nx1 = indcs.nx1, nx2 = indcs.nx2, nx3 = indcs.nx3;
  const bool act2 = nx2 > 1, act3 = nx3 > 1;
  const int t1 = fvc_t[0], t2 = fvc_t[1], t3 = fvc_t[2];
  const int nt1 = fvc_nt[0], nt2 = fvc_nt[1], nt3 = fvc_nt[2];
  const int ntile = fvc_ntile, tf = fvc_tf, maxo = fvc_maxo, nlev = fvc_nlev;
  const int64_t npl = static_cast<int64_t>(nmb)*ntile*n*3*tf;
  const int pin = 0, pout = 0;   // (one plane buffer: the tiles run in two colours)
  auto fr_ = fvc_fr;
  auto rg_ = fvc_rg;
  auto pr_ = fvc_pr;
  auto pn_ = fvc_pn;
  auto od_ = fvc_od;
  auto oo_ = fvc_oo;
  auto lv_ = fvc_lv;
  auto lo_ = fvc_lo;
  auto nb_ = fvc_nb;
  auto sb_ = fvc_dsb;
  auto xn_ = fvc_xn;
  auto cs_ = vgd_cs;
  auto vi_ = vgd_i;
  auto dir_ = vgd_dir;
  auto cl_ = cln_s;
  auto bv_ = vray_bf;
  const bool dop_ = cln_feedback && vray_bf.extent_int(0) > 0;
  const int bko = ks - wb, bjo = js - wb;
  auto x1f_ = vgd_sx1f;
  auto x1v_ = vgd_sx1v;
  auto &mbsize = pmy_pack->pmb->mb_size;
  const ScLG lg_ = vgd_lg;
  ScTdK tdk_ = ScTd();
  if (fvc_dbg & 32) {tdk_.q = 0.0;}   // (diagnostic: no memory)
  const bool xns0 = (fvc_dbg & 64) != 0;   // (diagnostic: memory X^n = S)
  const bool dbgp = (fvc_dbg & 128) != 0;   // (diagnostic: print runaway pieces)
  // inner x1 face: emission (VetBcEmit) or the diffusion intensity; outer: the bath
  const bool emi = VetBcEmit();
  const Real iemit = VetBathLo();
  const bool tbh = (ibc_x1max == VET_IBC_MARSHAK) && (iebath_x1max != 0.0);
  const Real itop = tbh ? iebath_x1max : 0.0;
  auto bmi_ = ibm_i;
  const int bmn_ = ibm_nr;
  const Kokkos::Array<int, 4> bmr_ = {ibm_ray[0], ibm_ray[1], ibm_ray[2], ibm_ray[3]};
  const bool nosl = (fvc_dbg & 1) != 0, cons = (fvc_dbg & 2) != 0;
  const bool lmc = (fvc_dbg & 4) == 0, ustale = (fvc_dbg & 8) != 0;
  const Kokkos::Array<int, 3> tt = {t1, t2, t3};

  // the face sums and the sbar sum: zeroed, then added per octant in order
  // (and the high ghosts: a block's high faces, booked by its last cells)
  par_for("vet_fvc_zero", DevExeSpace(), 0, nmb - 1, ks, ks + nx3 - 1 + (act3 ? 1 : 0),
          js, js + nx2 - 1 + (act2 ? 1 : 0), is, is + nx1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    for (int q = 0; q < 4; ++q) {
      cl_(m,CLN_FX+q,k,j,i) = 0.0;
      cl_(m,CLN_F2+q,k,j,i) = 0.0;
      cl_(m,CLN_F3+q,k,j,i) = 0.0;
    }
    if (k < ks + nx3 && j < js + nx2 && i < is + nx1) {
      sb_(m,k-ks,j-js,i-is) = 0.0;
      xn_(m,k-ks,j-js,i-is) = 0.0;
    }
  });

  const int nlg = nmb*ntile;
#if defined(KOKKOS_ENABLE_CUDA) || defined(KOKKOS_ENABLE_HIP)
  const int vl = (maxo <= 8) ? 8 : ((maxo <= 16) ? 16 : 32);
#else
  const int vl = 1;
#endif
  auto pol = Kokkos::TeamPolicy<>(DevExeSpace(), nlg, Kokkos::AUTO, vl);
  // two colours (the parity of the global tile index): a tile's face neighbours rest
  // while it runs, so it reads their exit planes and edge cells without a race (colour
  // 0 reads the other colour's previous pass, colour 1 colour 0's present one)
  for (int clr = 0; clr < 2; ++clr) {
  Kokkos::parallel_for("vet_fvc_pass", pol,
  KOKKOS_LAMBDA(const Kokkos::TeamPolicy<>::member_type &tm) {
    const int lg = tm.league_rank();
    const int m = lg/ntile, T = lg % ntile;
    const int Tc[3] = {T % nt1, (T/nt1) % nt2, T/(nt1*nt2)};
    if (((nb_(m,6) + Tc[0] + Tc[1] + Tc[2]) & 1) != clr) {return;}
    const int ntc[3] = {nt1, nt2, nt3};
    auto ridx = [&](const int dl, const int a, const int col, const int pos) -> int64_t {
      return (((static_cast<int64_t>(lg)*3 + a)*tf + col)*3 + (pos % 3))*maxo + dl;
    };
    auto fidx = [&](const int par, const int mm, const int TT, const int d, const int a,
                    const int col) -> int64_t {
      return par*npl + (((static_cast<int64_t>(mm)*ntile + TT)*3 + a)*tf + col)*n + d;
    };
    // column of axis a from tile-local (unmirrored) coordinates
    auto colof = [&](const int a, const int it, const int jt, const int kt) -> int {
      return (a == 0) ? (jt + tt[1]*kt) : ((a == 1) ? (it + tt[0]*kt) : (it + tt[0]*jt));
    };
    for (int o = 0; o < 8; ++o) {
      const int d0 = oo_(o), nd = oo_(o+1) - d0;
      if (nd == 0) {continue;}
      const int sg[3] = {(o & 1) ? -1 : 1, (o & 2) ? -1 : 1, (o & 4) ? -1 : 1};
      const bool act[3] = {true, act2, act3};
      // (1) the ring's position 0: the tile's inflow planes
      Kokkos::parallel_for(Kokkos::TeamThreadRange(tm, 3*tf), [&](const int q) {
       Kokkos::parallel_for(Kokkos::ThreadVectorRange(tm, nd), [&](const int dl) {
        const int a = q/tf, col = q % tf;
        const int d = od_(d0 + dl);
        const Real nr[3] = {dir_(d,0), act2 ? dir_(d,1) : 0.0, act3 ? dir_(d,2) : 0.0};
        Real nc[3];
        FvcCleanDir(nr, nc);
        if (!act[a] || nc[a] == 0.0) {return;}
        const int tb = (a == 0) ? tt[1] : tt[0];
        const int tc = (a == 2) ? tt[1] : tt[2];
        const int cb = col % tb, cc = col/tb;
        if (cc >= tc) {return;}
        Real v = 0.0;
        int Tu[3] = {Tc[0], Tc[1], Tc[2]};
        Tu[a] -= sg[a];
        int mu = m;
        bool phys = false;
        if (Tu[a] < 0 || Tu[a] >= ntc[a]) {
          const int f = 2*a + ((sg[a] > 0) ? 0 : 1);
          mu = nb_(m,f);
          if (mu < 0) {
            phys = true;
          } else {
            Tu[a] = (sg[a] > 0) ? ntc[a] - 1 : 0;
          }
        }
        if (!phys) {
          v = fr_(fidx(pin, mu, Tu[0] + nt1*(Tu[1] + nt2*Tu[2]), d, a, col));
        } else if (a == 0) {
          // the cell (k, j) of the boundary face
          const int jt = cb, kt = cc;
          const int j = wb + Tc[1]*tt[1] + jt, k = wb + Tc[2]*tt[2] + kt;
          if (sg[0] > 0) {
            if (emi) {
              Real b = 0.0;
              for (int qb = 0; qb < bmn_; ++qb) {
                const int kb = (bmi_.extent_int(2) > 1) ? k - wb : 0;
                if (d == bmr_[qb]) {b += bmi_(m,qb,kb,j - wb);}
              }
              v = FvcInnerEmit(iemit, b);
            } else {
              const Real nx = dir_(d,0), ny = dir_(d,1), nz = dir_(d,2);
              const Real ga = ScGam(bv_, dop_, m, k + bko, j + bjo, is, nx, ny, nz);
              const Real gb = ScGam(bv_, dop_, m, k + bko, j + bjo, is + 1, nx, ny, nz);
              const Real sa = exp(cs_(m,1,k,j,is))/SQR(SQR(ga));
              const Real sbb = exp(cs_(m,1,k,j,is+1))/SQR(SQR(gb));
              const Real cha = exp(cs_(m,0,k,j,is))*ga;
              v = FvcInnerDiffusion(sa, sbb, cha, x1v_(m,is), x1v_(m,is+1),
                                    x1f_(m,is), nx);
            }
          } else {
            v = FvcTopInflow(tbh, itop);
          }
        } else {
          v = FvcVacuum<Real>();
        }
        rg_(ridx(dl, a, col, 0)) = v;
       });
      });
      tm.team_barrier();
      // (2) the levels
      for (int L = 0; L < nlev; ++L) {
        const int c0 = lo_(L), nc = lo_(L+1) - c0;
        Kokkos::parallel_for(Kokkos::TeamThreadRange(tm, nc), [&](const int cq) {
          const int pm3[3] = {lv_(c0 + cq,0), lv_(c0 + cq,1), lv_(c0 + cq,2)};  // mirrored
          int ut[3];   // tile-local unmirrored
          for (int a = 0; a < 3; ++a) {
            ut[a] = (sg[a] > 0) ? pm3[a] : tt[a] - 1 - pm3[a];
          }
          const int ib = Tc[0]*tt[0] + ut[0];          // block-local x1
          const int i = is + ib;
          const int jb = wb + Tc[1]*tt[1] + ut[1];     // band
          const int kb = wb + Tc[2]*tt[2] + ut[2];
          const int jm = jb + bjo, km = kb + bko;      // mesh
          // the S gradient's neighbours: inside the block, or across a block face with a
          // neighbour (the band); a physical face: missing
          const bool hx[3][2] = {
            {ib > 0 || nb_(m,0) >= 0, ib < nx1 - 1 || nb_(m,1) >= 0},
            {act2 && (jb > wb || nb_(m,2) >= 0), act2 && (jb < wb + nx2 - 1 || nb_(m,3) >= 0)},
            {act3 && (kb > wb || nb_(m,4) >= 0), act3 && (kb < wb + nx3 - 1 || nb_(m,5) >= 0)}};
          const bool x1in[2] = {ib > 0, ib < nx1 - 1};   // (x1: inside the block only)
          const Real lsc = cs_(m,1,kb,jb,i);
          const Real lcc = cs_(m,0,kb,jb,i);
          Real dsl[3] = {0.0, 0.0, 0.0};   // comoving S per cell, minmod
          {
            const Real s0c = exp(lsc);
            Real sm[3], sp[3];
            bool hm[3], hp[3];
            hm[0] = x1in[0] && hx[0][0]; hp[0] = x1in[1] && hx[0][1];
            hm[1] = hx[1][0]; hp[1] = hx[1][1];
            hm[2] = hx[2][0]; hp[2] = hx[2][1];
            sm[0] = hm[0] ? exp(cs_(m,1,kb,jb,i-1)) : s0c;
            sp[0] = hp[0] ? exp(cs_(m,1,kb,jb,i+1)) : s0c;
            // (lateral neighbours across a block face: the owner's interior, as the band
            // may be unfilled for on-rank owners (vgd_raw))
            auto lsn = [&](const int dk, const int dj) -> Real {
              int mm = m, kk = kb + dk, jj = jb + dj;
              if (jj < wb) {mm = nb_(m,2); jj += nx2;}
              if (jj >= wb + nx2) {mm = nb_(m,3); jj -= nx2;}
              if (kk < wb) {mm = nb_(m,4); kk += nx3;}
              if (kk >= wb + nx3) {mm = nb_(m,5); kk -= nx3;}
              return exp(cs_(mm,1,kk,jj,i));
            };
            sm[1] = hm[1] ? lsn(0, -1) : s0c;
            sp[1] = hp[1] ? lsn(0, 1) : s0c;
            sm[2] = hm[2] ? lsn(-1, 0) : s0c;
            sp[2] = hp[2] ? lsn(1, 0) : s0c;
            Real tot = 0.0;
            for (int a = 0; a < 3; ++a) {
              dsl[a] = (hm[a] && hp[a] && !cons) ? FvcMinmod(sp[a] - s0c, s0c - sm[a]) : 0.0;
              tot += fabs(dsl[a]);
            }
            // (positivity: S >= 0 over the whole cell, |x| <= half a cell per axis)
            if (0.5*tot > s0c && tot > 0.0) {
              const Real f = s0c/(0.5*tot);
              for (int a = 0; a < 3; ++a) {dsl[a] *= f;}
            }
          }
          const Real dw[3] = {x1f_(m,i+1) - x1f_(m,i), lg_.Dx2(mbsize, m),
                              lg_.Dx3(mbsize, m)};
          const Real vol = dw[0]*dw[1]*dw[2];
          const bool hie[3] = {ib == nx1 - 1, act2 && jb == wb + nx2 - 1,
                               act3 && kb == wb + nx3 - 1};
          int coln[3];
          for (int a = 0; a < 3; ++a) {coln[a] = colof(a, ut[0], ut[1], ut[2]);}
          // (the octant's directions on the vector lanes; the cell's sums reduced over
          // them in a fixed tree: fe 0..11, fh 12..23, sbar 24, X^n 25)
          fvcd::FvcAcc acc;
          Kokkos::parallel_reduce(Kokkos::ThreadVectorRange(tm, nd),
                                  [&](const int dl, fvcd::FvcAcc &ac) {
            const int d = od_(d0 + dl);
            const Real nv[3] = {dir_(d,0), dir_(d,1), dir_(d,2)};
            const Real wd = dir_(d,3);
            const Real gc = ScGam(bv_, dop_, m, km, jm, i, nv[0], nv[1], nv[2]);
            const Real gs = 1.0/SQR(SQR(gc));
            const Real chi = exp(lcc)*gc;
            const Real s0 = exp(lsc)*gs;
            Real gS[3];
            for (int a = 0; a < 3; ++a) {gS[a] = dsl[a]*gs/dw[a];}
            const Real nr[3] = {nv[0], act2 ? nv[1] : 0.0, act3 ? nv[2] : 0.0};
            Real nva[3];
            FvcCleanDir(nr, nva);   // (the shared rule: as the pairs and the octant)
            const Real sl = (chi > 0.0) ? (gS[0]*nva[0] + gS[1]*nva[1] + gS[2]*nva[2])/chi
                                        : 0.0;
            // the memory (ScTdK: q, the stored X^n, else S)
            Real q = tdk_.q, xn = s0;
            if (q != 0.0) {
              const int ms = tdk_.s(m);
              const Real g = (ms >= 0) ? tdk_.a(ms, i - tdk_.b, jb - wb, kb - wb, d) : -1.0;
              if (g >= 0.0 && !xns0) {xn = g;}
            }
            // the entry faces: value and minmod in-plane slopes (per cell, mirrored)
            Real i0[3] = {0.0, 0.0, 0.0}, slp[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0},
                                                      {0.0, 0.0, 0.0}};
            for (int a = 0; a < 3; ++a) {
              if (!act[a] || nva[a] == 0.0) {continue;}
              const int p = pm3[a];
              i0[a] = rg_(ridx(dl, a, coln[a], p));
              for (int b = 0; b < 3; ++b) {
                if (b == a || !act[b]) {continue;}
                // in-plane neighbours along b, mirrored lower (upwind) and upper; across
                // a tile edge (the neighbour tile rests: two colours) the own face value
                // moved by the cell means' step (exact for a linear field); none at a
                // physical face
                const int pb = pm3[b];
                if (nosl) {continue;}
                const bool elo = (pb == 0), ehi = (pb == tt[b] - 1);
                const int sdl = (sg[b] > 0) ? 0 : 1;   // (the lower neighbour's side)
                if ((elo && !hx[b][sdl]) || (ehi && !hx[b][1 - sdl])) {continue;}
                auto vstep = [&](const int sb) -> Real {   // I(cell + sb e_b) - I(cell)
                  int mm = m, ii = i, jj = jb, kk = kb;
                  if (b == 0) {ii += sb;} else if (b == 1) {jj += sb;} else {kk += sb;}
                  if (ii < is) {mm = nb_(m,0); ii += nx1;}
                  if (ii >= is + nx1) {mm = nb_(m,1); ii -= nx1;}
                  if (jj < wb) {mm = nb_(m,2); jj += nx2;}
                  if (jj >= wb + nx2) {mm = nb_(m,3); jj -= nx2;}
                  if (kk < wb) {mm = nb_(m,4); kk += nx3;}
                  if (kk >= wb + nx3) {mm = nb_(m,5); kk -= nx3;}
                  return vi_(mm,d,kk,jj,ii) - vi_(m,d,kb,jb,i);
                };
                int ul[3] = {ut[0], ut[1], ut[2]}, uu[3] = {ut[0], ut[1], ut[2]};
                ul[b] -= sg[b];
                uu[b] += sg[b];
                const Real vl = elo ? i0[a] + vstep(-sg[b])
                    : rg_(ridx(dl, a, colof(a, ul[0], ul[1], ul[2]), p));
                const int cu = ehi ? 0 : colof(a, uu[0], uu[1], uu[2]);
                const Real vu = ehi ? i0[a] + vstep(sg[b])
                    : ((p == 0) ? rg_(ridx(dl, a, cu, 0))
                    : rg_(ridx(dl, a, cu, p - 1)) +
                      (ustale ? 0.0 : (i0[a] - rg_(ridx(dl, a, coln[a], p - 1)))));
                const Real dp = vu - i0[a], dm = i0[a] - vl;
                slp[a][b] = lmc ? FvcMinmod(FvcMinmod(2.0*dp, 2.0*dm), 0.5*(dp + dm))
                                : FvcMinmod(dp, dm);
              }
            }
            // the pairs
            Real ofs[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, oa[6] = {0.0, 0.0, 0.0, 0.0,
                                                                  0.0, 0.0};
            Real ibs = 0.0, sbv = 0.0, vt = 0.0, xbv = 0.0;
            const int npp = pn_(m,ib,d);
            // the memory's in-cell profile follows S's (pairs anchored as S) about the
            // pairs' own volume mean of sbar, so its cell mean is X^n exactly (the E rows'
            // memory sum_d w_d X^n_d is the rays' own; = the centre value for linear S)
            Real sbm = s0;
            if (q > 0.0) {
              Real sv = 0.0, vv = 0.0;
              for (int pq = 0; pq < npp; ++pq) {
                const int bq = pq*FVC_PS;
                const Real so = s0 + gS[0]*pr_(m,ib,bq+8,d) + gS[1]*pr_(m,ib,bq+9,d) +
                                gS[2]*pr_(m,ib,bq+10,d);
                sv += pr_(m,ib,bq+3,d)*sbr0(so, sl, chi, pr_(m,ib,bq+4,d));
                vv += pr_(m,ib,bq+3,d);
              }
              if (vv > 0.0) {sbm = sv/vv;}
            }
            for (int pq = 0; pq < npp; ++pq) {
              const int bq = pq*FVC_PS;
              const int g = static_cast<int>(pr_(m,ib,bq,d));
              const int f = static_cast<int>(pr_(m,ib,bq+1,d));
              const Real ap = pr_(m,ib,bq+2,d), vp = pr_(m,ib,bq+3,d);
              const Real lp = pr_(m,ib,bq+4,d);
              const int ag = g/2;
              Real iin = i0[ag];
              for (int b = 0; b < 3; ++b) {
                if (b != ag) {iin += slp[ag][b]*sg[b]*pr_(m,ib,bq+5+b,d);}
              }
              const Real sout = s0 + gS[0]*pr_(m,ib,bq+8,d) + gS[1]*pr_(m,ib,bq+9,d) +
                                gS[2]*pr_(m,ib,bq+10,d);
              Real io, ibr, sbr;
              if (q < 0.0) {
                io = xn; ibr = xn; sbr = sout;
              } else {
                // (the memory as S: the cell's X^n plus S's linear field about the pairs'
                // mean sbm, so the pair's own memory mean is xn + (its sbar - sbm) and the
                // volume mean is xn; exact for a linear field, piece by piece)
                const Real xp = xn + (sbr0(sout, sl, chi, lp) - sbm);
                xbv += vp*xp;
                FvcPieceLin(iin, chi, sout, sl, q, xp, lp, io, ibr, sbr, sl);
                if (dbgp && !(fabs(io) < 1.0e3)) {
                  printf("FVCPIECE i %d j %d k %d d %d g %d f %d iin %.6e chi %.6e sout %.6e "
                         "sl %.6e q %.3e xn %.6e l %.6e io %.6e ibar %.6e s0 %.6e\n", i, jb, kb,
                         d, g, f, iin, chi, sout, sl, q, xn, lp, io, ibr, s0);
                }
              }
              ofs[f] += ap*io;
              oa[f] += ap;
              ibs += vp*ibr;
              sbv += vp*sbr;
              vt += vp;
            }
            const Real ibar = (vt > 0.0) ? ibs/vt : i0[0];
            vi_(m,d,kb,jb,i) = ibar;
            ac.v[24] += wd*chi*((vt > 0.0) ? sbv/vt - s0 : 0.0);
            ac.v[25] += wd*((vt > 0.0) ? xbv/vt - xn : 0.0);
            (void) vol;
            // exits to the ring; the low faces' booking
            for (int a = 0; a < 3; ++a) {
              if (!act[a] || nva[a] == 0.0) {continue;}
              const int fo = 2*a + ((sg[a] > 0) ? 1 : 0);
              const Real ie = (oa[fo] > 0.0) ? ofs[fo]/oa[fo] : i0[a];
              rg_(ridx(dl, a, coln[a], pm3[a] + 1)) = ie;
              const Real ilow = (sg[a] > 0) ? i0[a] : ie;
              const Real w = wd*nv[a]*ilow;
              ac.v[4*a] += w;
              ac.v[4*a+1] += w*nv[0];
              ac.v[4*a+2] += w*nv[1];
              ac.v[4*a+3] += w*nv[2];
              if (hie[a]) {
                const Real wh = wd*nv[a]*((sg[a] > 0) ? ie : i0[a]);
                ac.v[12+4*a] += wh;
                ac.v[13+4*a] += wh*nv[0];
                ac.v[14+4*a] += wh*nv[1];
                ac.v[15+4*a] += wh*nv[2];
              }
            }
          }, acc);
          Kokkos::single(Kokkos::PerThread(tm), [&]() {
            for (int c = 0; c < 4; ++c) {
              cl_(m,CLN_FX+c,km,jm,i) += acc.v[c];
              cl_(m,CLN_F2+c,km,jm,i) += acc.v[4+c];
              cl_(m,CLN_F3+c,km,jm,i) += acc.v[8+c];
              if (hie[0]) {cl_(m,CLN_FX+c,km,jm,i+1) += acc.v[12+c];}
              if (hie[1]) {cl_(m,CLN_F2+c,km,jm+1,i) += acc.v[16+c];}
              if (hie[2]) {cl_(m,CLN_F3+c,km+1,jm,i) += acc.v[20+c];}
            }
            sb_(m,km-ks,jm-js,i-is) += acc.v[24];
            xn_(m,km-ks,jm-js,i-is) += acc.v[25];
          });
        });
        tm.team_barrier();
      }
      // (3) the tile's exit planes (position t_a) for the next pass
      Kokkos::parallel_for(Kokkos::TeamThreadRange(tm, 3*tf), [&](const int qq) {
       Kokkos::parallel_for(Kokkos::ThreadVectorRange(tm, nd), [&](const int dl) {
        const int a = qq/tf, col = qq % tf;
        const int d = od_(d0 + dl);
        const Real nr[3] = {dir_(d,0), act2 ? dir_(d,1) : 0.0, act3 ? dir_(d,2) : 0.0};
        Real nc[3];
        FvcCleanDir(nr, nc);
        if (!act[a] || nc[a] == 0.0) {return;}
        const int tb = (a == 0) ? tt[1] : tt[0];
        const int tc = (a == 2) ? tt[1] : tt[2];
        if (col/tb >= tc) {return;}
        fr_(fidx(pout, m, T, d, a, col)) = rg_(ridx(dl, a, col, tt[a]));
       });
      });
      tm.team_barrier();
    }
  });
  }
  fvc_par = 0;
  (void) pin;
}

}  // namespace radvet
