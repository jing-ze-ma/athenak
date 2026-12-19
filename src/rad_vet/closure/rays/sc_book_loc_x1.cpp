//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_book_loc_x1.cpp
//! \brief ray_book_local, several MeshBlocks along x1: the x1 fold.  A reader block of
//! level lv books part of its rays into its x1 ghost shell (the shell above its ie in the
//! inward pass, below its is in the outward); those books belong to the x1 neighbour's
//! boundary shell (its is, resp. ie).  ScBkX1Fold sends each such plane of level lv's
//! blocks to that neighbour, on this rank a copy, else one message per block, and adds
//! it there into the books B.add.b of that shell, every slot as a plain int64 add (the
//! band's lateral halo rows too, which the owner's own fold then moves on).  Pure x1
//! splits (the same lateral grid on both sides, vgd_x1nb); 2:1 layers: ScBkX1FoldLay.
//! ScBkX1Vf: the owners' volume factors of the shells next to each x1 ghost shell, in
//! place (B.vf's slots n1, n1 + 1; vgd_bkvdf's x1 ghost shells).

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/sc_halo.hpp"
#include "rad_vet/closure/rays/sc_book_sph.hpp"

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkX1Fold
//! \brief the ghost-plane books G (nmb nc rows, nc = c3 c2 band cells, BKS_N slots) of
//! level lv's blocks into their x1 neighbours' boundary shells (inw: the block above,
//! its is; else the block below, its ie): B.add.b(o + m' nc + c, v) += G(m nc + c, v),
//! o = (i' % 2) nmb nc.  unit: the unit passes (the same path)

void RadiationVet::ScBkX1Fold(const bool inw, const int lv, const DvceArray2D<int64_t> &G,
                              const bool unit) {
  (void)unit;
  if (vgd_nb1 < 2 || vgd_bks == nullptr) {return;}
  // (2:1 layers: the ghost plane folded laterally first, its interface part crossed;
  // the x1 links of one lateral grid below, as without layers.  pm->layered, not the
  // rank's vgd_x1lay: the lateral fold and the exchange take every rank)
  if (pmy_pack->pmesh->layered) {ScBkX1FoldLay(inw, lv, G, unit);}
  ScBkSph &B = *vgd_bks;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack;
  const int nc = (indcs.nx3 + 2*vgd_w)*(indcs.nx2 + 2*vgd_w), nv = BKS_N;
  // (G: a block of rows of its own or of B.add.b's, rows [2 np, 3 np) when the books
  // hold the ghost plane; the receivers' rows [0, 2 np) are not G's)
  if (G.extent_int(0) != nmb*nc || G.extent_int(1) != nv ||
      B.add.b.extent_int(0) < 2*nmb*nc) {
    ScFatal("ScBkX1Fold: the ghost plane or the books are not (nmb x band cells) rows");
  }
  // the receiver's shell and its row offset in the books' two-shell ring
  const int u = inw ? 1 : 0;   // (inward: sent up, received from the block below)
  const int io = inw ? indcs.is : indcs.ie;
  const int64_t o = static_cast<int64_t>(io % 2)*nmb*nc;
  auto b_ = B.add.b;
  auto g_ = G;
  auto xf_ = vgd_x1f;
  // on this rank: receiver m takes the plane of its neighbour s = vgd_x1sl(u, m) when s is
  // of level lv (vgd_x1sl(1, m): the block below m, ScX1Pass's up)
  auto sl_ = vgd_x1sl;
  par_for("vet_bk_x1fold", vgd_cur, 0, nmb - 1, 0, nc - 1, 0, nv - 1,
  KOKKOS_LAMBDA(const int m, const int c, const int v) {
    const int s = sl_(u,m);
    if (s < 0 || (xf_(s) >> 3) != lv) {return;}
    b_(o + static_cast<int64_t>(m)*nc + c, v) += g_(static_cast<int64_t>(s)*nc + c, v);
  });
#if MPI_PARALLEL_ENABLED
  Mesh *pm = pmy_pack->pmesh;
  const int g0 = pmy_pack->gids, me = global_variable::my_rank;
  const int64_t rl = static_cast<int64_t>(nc)*nv;   // (one block's plane, LayoutRight)
  const int tb = 1 << 14;                           // (tags apart from ScX1Pass's gids)
  if (pm->nmb_total >= tb) {ScFatal("ScBkX1Fold: too many MeshBlocks for its tags");}
  std::vector<int> rm;   // (the receivers of a remote plane)
  for (int m = 0; m < nmb; ++m) {
    const int gs = vgd_x1nb[2*m + 1 - u];
    if (gs >= 0 && pm->rank_eachmb[gs] != me && pm->lloc_eachmb[gs].lx1 == lv) {
      rm.push_back(m);
    }
  }
  bool snd = false;
  for (int m = 0; m < nmb && !snd; ++m) {
    const int gr = vgd_x1nb[2*m + u];
    snd = (vgd_x1lv[m] == lv && gr >= 0 && pm->rank_eachmb[gr] != me);
  }
  if (rm.empty() && !snd) {return;}
  if (vgd_bkx1r.extent_int(0) < std::max(static_cast<int>(rm.size()), 1)*nc) {
    vgd_bkx1r = DvceArray2D<int64_t>("vet_bk_x1r", std::max(static_cast<int>(rm.size()),
                                     1)*nc, nv);
  }
  auto r_ = vgd_bkx1r;
  vgd_cur.fence();   // (the planes, before a message reads them)
  std::vector<MPI_Request> req;
  for (int m = 0; m < nmb; ++m) {
    const int gr = vgd_x1nb[2*m + u];
    if (vgd_x1lv[m] == lv && gr >= 0 && pm->rank_eachmb[gr] != me) {
      req.emplace_back();
      MPI_Isend(g_.data() + m*rl, static_cast<int>(rl), MPI_INT64_T, pm->rank_eachmb[gr],
                tb + gr, vgd_comm, &req.back());
    }
  }
  for (size_t q = 0; q < rm.size(); ++q) {
    const int gs = vgd_x1nb[2*rm[q] + 1 - u];
    req.emplace_back();
    MPI_Irecv(r_.data() + q*rl, static_cast<int>(rl), MPI_INT64_T, pm->rank_eachmb[gs],
              tb + g0 + rm[q], vgd_comm, &req.back());
  }
  MPI_Waitall(static_cast<int>(req.size()), req.data(), MPI_STATUSES_IGNORE);
  if (rm.empty()) {return;}
  DvceArray1D<int> rmd("vet_bk_x1rm", rm.size());
  auto rh = Kokkos::create_mirror_view(rmd);
  for (size_t q = 0; q < rm.size(); ++q) {rh(q) = rm[q];}
  Kokkos::deep_copy(rmd, rh);
  par_for("vet_bk_x1fold_r", vgd_cur, 0, static_cast<int>(rm.size()) - 1, 0, nc - 1, 0,
          nv - 1,
  KOKKOS_LAMBDA(const int q, const int c, const int v) {
    b_(o + static_cast<int64_t>(rmd(q))*nc + c, v) += r_(static_cast<int64_t>(q)*nc + c, v);
  });
#endif
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkX1Vf
//! \brief in place, the x1 neighbours' volume factors at each block's x1 ghost shells:
//! B.vf(n1, m, c) = B.vf(0, m_up, c) (the block above, its shell is), B.vf(n1 + 1, m, c) =
//! B.vf(n1 - 1, m_dn, c) (the block below, its ie); vgd_bkvdf(m, ie + 1, jb, d) =
//! vgd_bkvdf(m_up, is, jb, d), vgd_bkvdf(m, is - 1, jb, d) = vgd_bkvdf(m_dn, ie, jb, d)
//! (when allocated).  Only where the neighbour exists on the same lateral grid
//! (vgd_x1nb): the mesh's ends and 2:1 interfaces are left untouched.  On this rank a
//! copy, else one message per block and side

void RadiationVet::ScBkX1Vf() {
  if (vgd_nb1 < 2 || vgd_bks == nullptr) {return;}
  ScBkSph &B = *vgd_bks;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n1 = indcs.nx1, is = indcs.is, ie = indcs.ie;
  const int c2 = indcs.nx2 + 2*vgd_w, nc = (indcs.nx3 + 2*vgd_w)*c2;
  const bool vd = vgd_bkvdf.is_allocated();
  const int n = vd ? vgd_bkvdf.extent_int(3) : 0, L = nc + c2*n;
  if (B.vf.extent_int(0) != n1 + 2 || B.vf.extent_int(1) != nmb ||
      B.vf.extent_int(2) != nc ||
      (vd && (vgd_bkvdf.extent_int(0) != nmb || vgd_bkvdf.extent_int(2) != c2))) {
    ScFatal("ScBkX1Vf: B.vf not (n1 + 2, block, band cell) or vgd_bkvdf not (block, "
            "shell, band row, d)");
  }
  // (row 2 m + s: block m's own slice that goes to its neighbour on side s of the
  // receiver: s 0, its is to the block below; s 1, its ie to the block above)
  if (vgd_bkx1vs.extent_int(0) != 2*nmb || vgd_bkx1vs.extent_int(1) != L) {
    vgd_bkx1vs = DvceArray2D<Real>("vet_bk_x1vs", 2*nmb, L);
    vgd_bkx1vr = DvceArray2D<Real>("vet_bk_x1vr", 2*nmb, L);
  }
  auto sb_ = vgd_bkx1vs;
  auto rb_ = vgd_bkx1vr;
  auto vf_ = B.vf;
  auto vdf_ = vgd_bkvdf;
  par_for("vet_bk_x1vf_pack", vgd_cur, 0, nmb - 1, 0, 1, 0, L - 1,
  KOKKOS_LAMBDA(const int m, const int s, const int t) {
    if (t < nc) {
      sb_(2*m + s, t) = vf_((s == 0) ? 0 : (n1 - 1), m, t);
    } else {
      const int jb = (t - nc)/n, d = (t - nc) % n;
      sb_(2*m + s, t) = vdf_(m, (s == 0) ? is : ie, jb, d);
    }
  });
  // on this rank: side 0 from the block above, 1 from the one below
  auto sl_ = vgd_x1sl;
  // (rem: from the received rows 2 m + s, else from the on-rank neighbour's own row;
  // run for this rank first, for the messages after them)
  for (int pr = 0; pr < 2; ++pr) {
    const bool rem = (pr == 1);
    if (rem) {
#if MPI_PARALLEL_ENABLED
      if (!ScBkX1VfMsg(L)) {break;}
#else
      break;
#endif
    }
    auto src = rem ? rb_ : sb_;
    par_for("vet_bk_x1vf_take", vgd_cur, 0, nmb - 1, 0, 1, 0, L - 1,
    KOKKOS_LAMBDA(const int m, const int s, const int t) {
      const int a = sl_(s,m);   // (vgd_x1sl(0, m): the block above m, (1, m) below)
      if (!rem && a < 0) {return;}
      const int row = rem ? (2*m + s) : (2*a + s);
      if (rem && src(row, L - 1) != src(row, L - 1)) {return;}   // (NaN: none sent)
      if (t < nc) {
        vf_(n1 + s, m, t) = src(row, t);
      } else {
        const int jb = (t - nc)/n, d = (t - nc) % n;
        vdf_(m, (s == 0) ? (ie + 1) : (is - 1), jb, d) = src(row, t);
      }
    });
  }
  if (pmy_pack->pmesh->layered) {ScBkX1VfLay();}
}

#if MPI_PARALLEL_ENABLED
//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::ScBkX1VfMsg
//! \brief ScBkX1Vf's messages: each block's two slices (vgd_bkx1vs rows 2 m + s, length
//! L) to its remote x1 neighbours, the remote sides into vgd_bkx1vr (NaN where none
//! came); true when some side was received

bool RadiationVet::ScBkX1VfMsg(const int L) {
  Mesh *pm = pmy_pack->pmesh;
  const int nmb = pmy_pack->nmb_thispack;
  const int g0 = pmy_pack->gids, me = global_variable::my_rank, tb = 1 << 14;
  if (pm->nmb_total*2 + tb > 32767) {ScFatal("ScBkX1Vf: too many MeshBlocks for its tags");}
  auto sb_ = vgd_bkx1vs;
  auto rb_ = vgd_bkx1vr;
  Kokkos::deep_copy(vgd_cur, rb_, std::numeric_limits<Real>::quiet_NaN());
  vgd_cur.fence();
  std::vector<MPI_Request> req;
  bool any = false;
  for (int m = 0; m < nmb; ++m) {
    for (int s = 0; s < 2; ++s) {
      // (my side-s slice to the neighbour that reads it: s 0 the block below, 1 above)
      const int gt = vgd_x1nb[2*m + s];
      if (gt >= 0 && pm->rank_eachmb[gt] != me) {
        req.emplace_back();
        MPI_Isend(sb_.data() + static_cast<size_t>(2*m + s)*L, L, MPI_ATHENA_REAL,
                  pm->rank_eachmb[gt], tb + 2*gt + s, vgd_comm, &req.back());
      }
      // (side s received: s 0 from the block above, 1 from the one below)
      const int gf = vgd_x1nb[2*m + 1 - s];
      if (gf >= 0 && pm->rank_eachmb[gf] != me) {
        any = true;
        req.emplace_back();
        MPI_Irecv(rb_.data() + static_cast<size_t>(2*m + s)*L, L, MPI_ATHENA_REAL,
                  pm->rank_eachmb[gf], tb + 2*(g0 + m) + s, vgd_comm, &req.back());
      }
    }
  }
  MPI_Waitall(static_cast<int>(req.size()), req.data(), MPI_STATUSES_IGNORE);
  return any;
}
#endif

//----------------------------------------------------------------------------------------
// 2:1 lateral layers: the books as two exact Reals (the low 32 bits unsigned, the high 32
// signed: any int64, bit for bit, through LayerBV's Real exchange), and a coarse book's
// share of child (a2, a3) (its 2 x 2 children by their parity in j, k) or whether a
// child's book is the coarse cell's: J and the other volume slots, and the x1 faces, by
// quarters; an x2 face only on the children that lie on it (low a2 = 0, high a2 = 1), by
// halves along k; x3 the same; a face between two children is none of the coarse cell's.
// unit: every slot a volume slot (the unit passes' slots are directions)

namespace {

KOKKOS_INLINE_FUNCTION Real BkLo(const int64_t x) {
  return static_cast<Real>(static_cast<uint32_t>(static_cast<uint64_t>(x) & 0xffffffffu));
}
KOKKOS_INLINE_FUNCTION Real BkHi(const int64_t x) {
  return static_cast<Real>(static_cast<int32_t>(x >> 32));
}
KOKKOS_INLINE_FUNCTION int64_t BkJoin(const Real lo, const Real hi) {
  return static_cast<int64_t>((static_cast<uint64_t>(static_cast<int64_t>(hi)) << 32) |
                              static_cast<uint64_t>(lo));
}
// (the face family of slot v: 0 none, 1 x2, 2 x3; hi: its high face)
KOKKOS_INLINE_FUNCTION int BkFam(const int v, const bool unit, bool &hi) {
  hi = false;
  if (unit) {return 0;}
  if (v == BKS_X2 || v == BKS_X2 + 1) {hi = (v == BKS_X2 + 1); return 1;}
  if (v == BKS_X3 || v == BKS_X3 + 1) {hi = (v == BKS_X3 + 1); return 2;}
  return 0;
}
// (child (a2, a3) of a coarse cell on slot v's face, or any child for a volume slot)
KOKKOS_INLINE_FUNCTION bool BkOn(const int v, const bool unit, const int a2, const int a3) {
  bool hi;
  const int f = BkFam(v, unit, hi);
  return (f == 0) || (f == 1 && a2 == (hi ? 1 : 0)) || (f == 2 && a3 == (hi ? 1 : 0));
}
// (floor division: x = q n + r, 0 <= r < n; the first r of the n shares take one more)
KOKKOS_INLINE_FUNCTION int64_t BkShare(const int64_t x, const int n, const int c) {
  int64_t q = x/n, r = x - q*n;
  if (r < 0) {q -= 1; r += n;}
  return q + ((c < r) ? 1 : 0);
}
KOKKOS_INLINE_FUNCTION int64_t BkSplit(const int64_t x, const int v, const bool unit,
                                       const int a2, const int a3) {
  bool hi;
  const int f = BkFam(v, unit, hi);
  if (f == 0) {return BkShare(x, 4, 2*a3 + a2);}
  if (!BkOn(v, unit, a2, a3)) {return 0;}
  return BkShare(x, 2, (f == 1) ? a3 : a2);
}

}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkX1FoldLay
//! \brief ScBkX1Fold across the 2:1 interfaces of a layered mesh (between level lv and
//! the level it sends to, lv + 1 inward, lv - 1 outward, of another lateral factor).
//! The ghost plane is first folded laterally within its own level (ScBkFold of slot 2:
//! its band's halo rows into their owners' rows, then zeroed, so that the x1 links of
//! one lateral grid add the same sums), then its interior rows cross through LayerBV's
//! kCC exchange (the plan of the layer's ghost cells, the sender's boundary shell at
//! depth 0): a coarser receiver adds the sum of each cell's 4 children (a face slot the
//! children on that face), a finer one its exact integer share (BkSplit).  The books
//! must be in one area unit on every level (ray_book_local: add.sc x f^2).  Every book
//! is moved, none made: the sums over the mesh are kept exactly, on any layout

void RadiationVet::ScBkX1FoldLay(const bool inw, const int lv, const DvceArray2D<int64_t> &G,
                                 const bool unit) {
  Mesh *pm = pmy_pack->pmesh;
  ScBkSph &B = *vgd_bks;
  auto &indcs = pm->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, wb = vgd_w, nx2 = indcs.nx2, nx3 = indcs.nx3;
  const int c2 = nx2 + 2*wb, c3 = nx3 + 2*wb, nc = c3*c2, nv = BKS_N;
  const int64_t np = static_cast<int64_t>(nmb)*nc;
  if (!pm->three_d || pm->play == nullptr || sizeof(Real) < 8) {
    ScFatal("ScBkX1FoldLay: 3-D layered meshes of double Reals");
  }
  if (B.add.b.extent_int(0) < 3*np || G.extent_int(0) != np ||
      G.data() != B.add.b.data() + 2*np*nv) {
    ScFatal("ScBkX1FoldLay: the ghost plane is not the books' rows [2 np, 3 np)");
  }
  if (B.fp || B.cp) {ScFatal("ScBkX1FoldLay: a fold or close still in flight");}
  // (1) the ghost plane's halo rows into their owners' rows on its own lateral grid
  ScBkFold(2, 0, nv, wb);
  const ScBkIx ix = ScBkIxOf(B, c2, c3);
  auto g_ = G;
  Kokkos::parallel_for("vet_bk_x1lz", ScLight(vgd_cur, 0, np),
  KOKKOS_LAMBDA(const int c) {
    int k, j;
    ix.KJ(c % nc, k, j);
    if (k >= wb && k < wb + nx3 && j >= wb && j < wb + nx2) {return;}
    for (int v = 0; v < nv; ++v) {g_(c,v) = 0;}
  });
  // (2) the interface, if lv and its receiver differ in lateral factor (every rank)
  const int lr = inw ? (lv + 1) : (lv - 1);
  if (lr < 0 || lr >= vgd_nb1 || pm->LayF(lv) == pm->LayF(lr)) {return;}
  LayerBV *ly = pm->play;
  const int ng = indcs.ng, ks = indcs.ks, js = indcs.js, is = indcs.is, ie = indcs.ie;
  const int side = inw ? 0 : 1;       // (the receiver's side: inward the one below)
  const int isrc = inw ? ie : is;     // (kCC's depth 0 of the sender)
  const int io = inw ? is : ie;       // (the receiver's boundary shell)
  const int64_t o = static_cast<int64_t>(io % 2)*np;
  constexpr int kq = 8, ns = kq/2;    // (4 slots, 8 Reals, per exchange)
  if (vgd_x1lay_t.extent_int(0) != nmb || vgd_x1lay_t.extent_int(1) < kq ||
      vgd_x1lay_t.extent_int(2) != indcs.nx3 + 2*ng) {
    vgd_x1lay_t = DvceArray5D<Real>("vet_vgd_x1lay", nmb, kq, indcs.nx3 + 2*ng,
                                    nx2 + 2*ng, indcs.nx1 + 2*ng);
  }
  auto t_ = vgd_x1lay_t;
  auto ro = ly->Roles();
  auto xf_ = vgd_x1f;
  auto b_ = B.add.b;
  const int nkj = nx3*nx2;
  const int n2g = nx2 + 2*ng, n1g = indcs.nx1 + 2*ng;
  for (int v0 = 0; v0 < nv; v0 += ns) {
    const int nq = std::min(ns, nv - v0);
    par_for("vet_bk_x1lay_pack", vgd_cur, 0, nmb - 1, 0, nq - 1, 0, nkj - 1,
    KOKKOS_LAMBDA(const int m, const int q, const int t) {
      if ((xf_(m) >> 3) != lv) {return;}
      const int kk = t/nx2, jj = t % nx2;
      const int64_t x = g_(static_cast<int64_t>(m)*nc + ix(wb + kk, wb + jj), v0 + q);
      t_(m,2*q,ks+kk,js+jj,isrc) = BkLo(x);
      t_(m,2*q+1,ks+kk,js+jj,isrc) = BkHi(x);
    });
    vgd_cur.fence();
    ly->Exchange(LayerBV::kCC, t_.data(), static_cast<int>(t_.stride(0)),
                 static_cast<int>(t_.stride(1)), 2*nq, n2g, n1g, true);
    Kokkos::fence();
    auto st = ly->Staged(LayerBV::kCC);
    par_for("vet_bk_x1lay_take", vgd_cur, 0, nmb - 1, 0, nq - 1, 0, nkj - 1,
    KOKKOS_LAMBDA(const int m, const int q, const int t) {
      const int rl = ro(2*m + side,0);
      if (rl == 0 || (xf_(m) >> 3) != lr) {return;}
      const int kk = t/nx2, jj = t % nx2, v = v0 + q, r = 2*m + side;
      const int g2 = ro(r,LayerBV::kInfG2) + jj, g3 = ro(r,LayerBV::kInfG3) + kk;
      const int b2 = ro(r,LayerBV::kInfB2), b3 = ro(r,LayerBV::kInfB3);
      int64_t y = 0;
      if (rl == 1) {   // (this side finer: its share of the coarse cell)
        const int C2 = g2/2 - b2, C3 = g3/2 - b3;
        y = BkSplit(BkJoin(st(r,2*q,C3,C2,0), st(r,2*q+1,C3,C2,0)), v, unit, g2 % 2,
                    g3 % 2);
      } else {         // (coarser: the children's sum, in a fixed order)
        for (int a3 = 0; a3 < 2; ++a3) {
          for (int a2 = 0; a2 < 2; ++a2) {
            if (!BkOn(v, unit, a2, a3)) {continue;}
            const int F2 = 2*g2 + a2 - b2, F3 = 2*g3 + a3 - b3;
            y += BkJoin(st(r,2*q,F3,F2,0), st(r,2*q+1,F3,F2,0));
          }
        }
      }
      b_(o + static_cast<int64_t>(m)*nc + ix(wb + kk, wb + jj), v) += y;
    });
    // (ScX1Layer's records are zero outside its own writes)
    par_for("vet_bk_x1lay_zero", vgd_cur, 0, nmb - 1, 0, 2*nq - 1, 0, nkj - 1,
    KOKKOS_LAMBDA(const int m, const int q, const int t) {
      t_(m,q,ks + t/nx2,js + t % nx2,isrc) = 0.0;
    });
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkX1VfLay
//! \brief ScBkX1Vf across the 2:1 interfaces: the factors of each block's x1 ghost shell
//! beyond an interface (B.vf slot n1 above, n1 + 1 below; vgd_bkvdf's i = ie + 1, is - 1)
//! from the other layer's boundary shell through kCC, as ScX1Layer's light: a finer
//! receiver takes its coarse cell's (row's), a coarser one the mean of its 2 x 2 children
//! (2 rows; vgd_bkvdf is phi-free); then the band's halo of those ghost shells from the
//! lateral neighbours (ScHaloCs, the directions of vgd_bkvdf laid along phi)

void RadiationVet::ScBkX1VfLay() {
  Mesh *pm = pmy_pack->pmesh;
  ScBkSph &B = *vgd_bks;
  auto &indcs = pm->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, wb = vgd_w, nx2 = indcs.nx2, nx3 = indcs.nx3;
  const int n1 = indcs.nx1, is = indcs.is, ie = indcs.ie, ks = indcs.ks, js = indcs.js;
  const int ng = indcs.ng, c2 = nx2 + 2*wb, c3 = nx3 + 2*wb, nkj = nx3*nx2;
  if (!pm->three_d || pm->play == nullptr) {ScFatal("ScBkX1VfLay: 3-D layered meshes");}
  LayerBV *ly = pm->play;
  const bool vd = vgd_bkvdf.is_allocated();
  const int nd = vd ? vgd_bkvdf.extent_int(3) : 0, nt = 1 + nd;
  constexpr int kq = 8;
  if (vgd_x1lay_t.extent_int(0) != nmb || vgd_x1lay_t.extent_int(1) < kq ||
      vgd_x1lay_t.extent_int(2) != nx3 + 2*ng) {
    vgd_x1lay_t = DvceArray5D<Real>("vet_vgd_x1lay", nmb, kq, nx3 + 2*ng, nx2 + 2*ng,
                                    n1 + 2*ng);
  }
  auto t_ = vgd_x1lay_t;
  auto ro = ly->Roles();
  auto vf_ = B.vf;
  auto vdf_ = vgd_bkvdf;
  const ScBkIx ix = ScBkIxOf(B, c2, c3);
  const int n2g = nx2 + 2*ng, n1g = n1 + 2*ng;
  for (int u0 = 0; u0 < nt; u0 += kq) {
    const int nq = std::min(kq, nt - u0);
    // (component u: 0 vf, 1 + d vgd_bkvdf's direction d; is for the receivers above,
    // ie for those below: kCC's depth 0 on either side)
    par_for("vet_bk_x1vlay_pack", vgd_cur, 0, nmb - 1, 0, nq - 1, 0, 2*nkj - 1,
    KOKKOS_LAMBDA(const int m, const int q, const int tt) {
      const int e = tt/nkj, t = tt % nkj, kk = t/nx2, jj = t % nx2, u = u0 + q;
      const int i = (e == 0) ? is : ie;
      t_(m,q,ks+kk,js+jj,i) = (u == 0) ? vf_((e == 0) ? 0 : (n1 - 1),m,ix(wb + kk, wb + jj))
                                       : vdf_(m,i,wb + jj,u - 1);
    });
    vgd_cur.fence();
    ly->Exchange(LayerBV::kCC, t_.data(), static_cast<int>(t_.stride(0)),
                 static_cast<int>(t_.stride(1)), nq, n2g, n1g, true);
    Kokkos::fence();
    auto st = ly->Staged(LayerBV::kCC);
    par_for("vet_bk_x1vlay_take", vgd_cur, 0, nmb - 1, 0, nq - 1, 0, 2*nkj - 1,
    KOKKOS_LAMBDA(const int m, const int q, const int tt) {
      const int s = tt/nkj, t = tt % nkj, kk = t/nx2, jj = t % nx2, u = u0 + q;
      const int r = 2*m + s, rl = ro(r,0);
      if (rl == 0 || (u > 0 && kk != 0)) {return;}
      const int g2 = ro(r,LayerBV::kInfG2) + jj, g3 = ro(r,LayerBV::kInfG3) + kk;
      const int b2 = ro(r,LayerBV::kInfB2), b3 = ro(r,LayerBV::kInfB3);
      Real y;
      if (rl == 1) {
        y = st(r,q,g3/2 - b3,g2/2 - b2,0);
      } else if (u == 0) {
        const int F2 = 2*g2 - b2, F3 = 2*g3 - b3;
        y = 0.25*((st(r,q,F3,F2,0) + st(r,q,F3,F2+1,0)) +
                  (st(r,q,F3+1,F2,0) + st(r,q,F3+1,F2+1,0)));
      } else {
        const int F2 = 2*g2 - b2, F3 = 2*g3 - b3;
        y = 0.5*(st(r,q,F3,F2,0) + st(r,q,F3,F2+1,0));
      }
      // (s 0: the interface below, the ghost shell is - 1, B.vf's n1 + 1; s 1 above)
      if (u == 0) {
        vf_((s == 0) ? (n1 + 1) : n1,m,ix(wb + kk, wb + jj)) = y;
      } else {
        vdf_(m,(s == 0) ? (is - 1) : (ie + 1),wb + jj,u - 1) = y;
      }
    });
    par_for("vet_bk_x1vlay_zero", vgd_cur, 0, nmb - 1, 0, nq - 1, 0, 2*nkj - 1,
    KOKKOS_LAMBDA(const int m, const int q, const int tt) {
      const int t = tt % nkj;
      t_(m,q,ks + t/nx2,js + t % nx2,(tt < nkj) ? is : ie) = 0.0;
    });
  }
  // the band's halo of the ghost shells across an interface: 2 components a call (vf;
  // vgd_bkvdf's directions along phi, nx3 a component, phi-free rows)
  DvceArray5D<Real> h("vet_bk_x1vlay_h", nmb, 2, c3, c2, n1 + 2*ng);
  const int nper = 2*nx3, ncall = 1 + (nd + nper - 1)/nper;
  for (int s = 0; s < 2; ++s) {
    const int i = (s == 0) ? (is - 1) : (ie + 1), sl = (s == 0) ? (n1 + 1) : n1;
    for (int a = 0; a < ncall; ++a) {
      const int d0 = (a - 1)*nper;
      par_for("vet_bk_x1vlay_hp", vgd_cur, 0, nmb - 1, 0, 1, 0, nkj - 1,
      KOKKOS_LAMBDA(const int m, const int q, const int t) {
        if (ro(2*m + s,0) == 0) {return;}
        const int kk = t/nx2, jj = t % nx2;
        if (a == 0) {
          if (q == 0) {h(m,0,wb + kk,wb + jj,i) = vf_(sl,m,ix(wb + kk, wb + jj));}
        } else {
          const int d = d0 + q*nx3 + kk;
          if (d < nd) {h(m,q,wb + kk,wb + jj,i) = vdf_(m,i,wb + jj,d);}
        }
      });
      const int hl0 = vgd_hlv;
      vgd_hlv = -1;   // (every level's band: a level-gated halo unpacks its blocks only)
      ScHaloCs(h, i, i);
      vgd_hlv = hl0;
      par_for("vet_bk_x1vlay_hu", vgd_cur, 0, nmb - 1, 0, 1, 0, c3*c2 - 1,
      KOKKOS_LAMBDA(const int m, const int q, const int t) {
        if (ro(2*m + s,0) == 0) {return;}
        const int kb = t/c2, jb = t % c2;
        const bool kin = (kb >= wb && kb < wb + nx3), jin = (jb >= wb && jb < wb + nx2);
        if (kin && jin) {return;}
        if (a == 0) {
          if (q == 0) {vf_(sl,m,ix(kb, jb)) = h(m,0,kb,jb,i);}
        } else if (kin) {   // (a halo row of theta: its direction from the phi position)
          const int d = d0 + q*nx3 + (kb - wb);
          if (d < nd) {vdf_(m,i,jb,d) = h(m,q,kb,jb,i);}
        }
      });
    }
  }
}

}  // namespace radvet
