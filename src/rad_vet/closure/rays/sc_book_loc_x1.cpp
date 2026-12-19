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
//! splits only (the same lateral grid on both sides, vgd_x1nb); 2:1 layers: not yet.
//! ScBkX1Vf: the owners' volume factors of the shells next to each x1 ghost shell, in
//! place (B.vf's slots n1, n1 + 1; vgd_bkvdf's x1 ghost shells).

#include <algorithm>
#include <cstdint>
#include <limits>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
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
  if (vgd_x1lay) {ScFatal("ray_book_local: the x1 fold across 2:1 layers is not built");}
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

}  // namespace radvet
