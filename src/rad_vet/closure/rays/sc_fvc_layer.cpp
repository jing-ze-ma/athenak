//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_fvc_layer.cpp
//! \brief ray_fvc across the 2:1 lateral interfaces of a layered mesh (<mesh>/layer_f):
//! the x1 faces between rows of two lateral factors.  A reader's inflow through such a
//! face is ScX1Layer's rule applied to the walk's exit planes: a coarser cell takes the
//! area mean of its 2 x 2 children's exits (per direction: the coarse face carries the
//! fine faces' energy), a finer cell its coarse cell's exit (the same intensity on every
//! sub-face: the sub-faces carry the coarse face's energy).  Each side books what it read
//! and what it exited (sc_fvc_pass.inc), so the coarse face's booked flux is the sum of
//! its fine sub-faces' (frame turn between a coarse cell and its children ignored, as
//! ray_local: O(dtheta^2) in the booked normal).
//! Links: one per (finer block, its coarser x1 neighbour), each a transfer either way of
//! (nx2/2)(nx3/2) interface cells (the finer block's face, its coarse cells; the coarser
//! block's quarter) times the directions entering the receiver's side (fvc_lydl), packed
//! by the pass (the finer sender already averaged), moved here (a copy on one rank, else
//! one message), unpacked into the receiver's staging fvc_lys.  The pass refreshes before
//! every launch, so a reader sees what a direct read would after the launches before its
//! own: the same bits on every layout and rank count; no race (a snapshot).

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <map>
#include <string>
#include <tuple>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/rad_vet_realloc.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_fvc_geo.hpp"

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

namespace radvet {

namespace {
[[noreturn]] void LayFvcFatal(const std::string &msg) {
  ScFatalAt(__FILE__, "<rad_vet>/ray_fvc layers: ", msg);
}
constexpr int kLayTag = 26000;   // (tags kLayTag + 2 link + way; apart from the halo's)
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvcLaySetup
//! \brief (per direction set, ScFvcTables) the directions per x1 sense, the links, the
//! staging slots, the local send / receive entries and the messages

void RadiationVet::ScFvcLaySetup() {
  Mesh *pm = pmy_pack->pmesh;
  auto &ix = pm->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n = vgd_n;
  const int nx2 = ix.nx2, nx3 = ix.nx3;
  const bool d3 = nx3 > 1;
  const int me = global_variable::my_rank, g0 = pm->gids_eachrank[me];
  if (nx2 % 2 != 0 || (d3 && nx3 % 2 != 0)) {
    LayFvcFatal("a 2:1 interface needs even meshblock nx2 (nx3)");
  }
  if (pm->lay_f1.size() > 0 &&
      *std::max_element(pm->lay_f1.begin(), pm->lay_f1.end()) > 1) {
    LayFvcFatal("no layer_f1 (x1 refinement)");
  }
  // (1) the directions entering an x1 side: side 0 (inner face) those moving +x1 (the
  // octant's x1 bit 0, FvcCleanDir as the pass), side 1 those moving -x1
  {
    auto dir_h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_dir);
    RV_REALLOC(fvc_lyd, n);
    RV_REALLOC(fvc_lydl, 2*n);
    auto yd = Kokkos::create_mirror_view(fvc_lyd);
    auto yl = Kokkos::create_mirror_view(fvc_lydl);
    fvc_lynh[0] = fvc_lynh[1] = 0;
    for (int q = 0; q < 2*n; ++q) {yl(q) = 0;}
    for (int d = 0; d < n; ++d) {
      const Real nr[3] = {dir_h(d,0), (nx2 > 1) ? dir_h(d,1) : 0.0, d3 ? dir_h(d,2) : 0.0};
      Real nc[3];
      FvcCleanDir(nr, nc);
      const int s = (nc[0] < 0.0) ? 1 : 0;
      yd(d) = fvc_lynh[s];
      yl(s*n + fvc_lynh[s]) = d;
      ++fvc_lynh[s];
    }
    Kokkos::deep_copy(fvc_lyd, yd);
    Kokkos::deep_copy(fvc_lydl, yl);
  }
  const int hx2 = nx2/2, hx3 = d3 ? nx3/2 : 1;
  fvc_lyq = hx2*hx3;
  // (2) the links, global order (finer gid, its side): every rank the same list
  std::map<std::tuple<int, int, int>, int> gof;
  for (int g = 0; g < pm->nmb_total; ++g) {
    const LogicalLocation &l = pm->lloc_eachmb[g];
    gof[std::make_tuple(static_cast<int>(l.lx1), static_cast<int>(l.lx2),
                        static_cast<int>(l.lx3))] = g;
  }
  struct Tr {int gs, ss, gr, rs, cs, qj, qk, tag;};
  std::vector<Tr> tr;
  int nl = 0;
  const int nrow = pm->nmb_rootx1;
  for (int g = 0; g < pm->nmb_total; ++g) {
    const LogicalLocation &l = pm->lloc_eachmb[g];
    const int lx1 = static_cast<int>(l.lx1);
    for (int sf = 0; sf < 2; ++sf) {
      const int ln = lx1 + (sf ? 1 : -1);
      if (ln < 0 || ln >= nrow) {continue;}
      const int F = pm->LayF(lx1), Fn = pm->LayF(ln);
      if (Fn == F) {continue;}
      if (Fn != 2*F && F != 2*Fn) {LayFvcFatal("an interface of a ratio other than 2");}
      if (Fn != 2*F) {continue;}   // (the coarser side: its finer neighbours' links)
      const int S2 = static_cast<int>(l.lx2)*nx2*F, S3 = static_cast<int>(l.lx3)*nx3*F;
      const int c2 = S2/(nx2*Fn), q2 = (S2 % (nx2*Fn))/(nx2*F);
      const int c3 = d3 ? S3/(nx3*Fn) : 0, q3 = d3 ? (S3 % (nx3*Fn))/(nx3*F) : 0;
      auto it = gof.find(std::make_tuple(ln, c2, c3));
      if (it == gof.end()) {LayFvcFatal("no coarser MeshBlock at an interface");}
      const int gc = it->second;
      if (2*nl + 1 >= 32767 - kLayTag) {LayFvcFatal("too many interface links");}
      tr.push_back({g, sf, gc, sf ^ 1, 0, q2, q3, kLayTag + 2*nl});
      tr.push_back({gc, sf ^ 1, g, sf, 1, q2, q3, kLayTag + 2*nl + 1});
      ++nl;
    }
  }
  // (3) the staging slots of my blocks' interface sides (in the interface's coarse cells)
  RV_REALLOC(fvc_lyo, 4*nmb);
  auto lo_h = Kokkos::create_mirror_view(fvc_lyo);
  int64_t ns = 0;
  for (int m = 0; m < nmb; ++m) {
    const int lx1 = static_cast<int>(pm->lloc_eachmb[g0 + m].lx1);
    for (int s = 0; s < 2; ++s) {
      lo_h(2*(2*m + s)) = -1;
      lo_h(2*(2*m + s) + 1) = nx2;
      const int ln = lx1 + (s ? 1 : -1);
      if (ln < 0 || ln >= nrow || pm->LayF(ln) == pm->LayF(lx1)) {continue;}
      const bool fin = pm->LayF(ln) > pm->LayF(lx1);
      const int W = fin ? hx2 : nx2, R = fin ? hx3 : nx3;
      if (ns + static_cast<int64_t>(W)*R*fvc_lynh[s] > 2147483647LL) {
        LayFvcFatal("staging too large for int offsets");
      }
      lo_h(2*(2*m + s)) = static_cast<int>(ns);
      lo_h(2*(2*m + s) + 1) = W;
      ns += static_cast<int64_t>(W)*R*fvc_lynh[s];
    }
  }
  Kokkos::deep_copy(fvc_lyo, lo_h);
  RV_REALLOC(fvc_lys, std::max<int64_t>(ns, 1));
  // (4) local sends (packed by the pass into fvc_lysb), local receives (from fvc_lysb
  // when the sender is mine, else from fvc_lyrb), messages
  fvc_lyth.clear();
  fvc_lyuh.clear();
  fvc_lyrk.clear();
  fvc_lytg.clear();
  std::vector<int64_t> sofs(tr.size(), -1);
  int64_t sb = 0, rb = 0;
  for (size_t t = 0; t < tr.size(); ++t) {
    const Tr &x = tr[t];
    if (pm->rank_eachmb[x.gs] != me) {continue;}
    const int64_t cnt = static_cast<int64_t>(fvc_lyq)*fvc_lynh[x.rs];
    sofs[t] = sb;
    fvc_lyth.insert(fvc_lyth.end(), {x.gs - g0, x.ss, x.cs, x.qj, x.qk, x.rs,
                                     static_cast<int>(sb), static_cast<int>(cnt)});
    const int rr = pm->rank_eachmb[x.gr];
    fvc_lyrk.push_back((rr == me) ? -1 : rr);
    fvc_lytg.push_back(x.tag);
    sb += cnt;
  }
  fvc_lynt = static_cast<int>(fvc_lyth.size()/8);
  std::vector<int> urk, utg;
  for (size_t t = 0; t < tr.size(); ++t) {
    const Tr &x = tr[t];
    if (pm->rank_eachmb[x.gr] != me) {continue;}
    const int64_t cnt = static_cast<int64_t>(fvc_lyq)*fvc_lynh[x.rs];
    const bool loc = pm->rank_eachmb[x.gs] == me;
    const int64_t off = loc ? sofs[t] : rb;
    fvc_lyuh.insert(fvc_lyuh.end(), {x.gr - g0, x.rs, x.cs, x.qj, x.qk, loc ? 0 : 1,
                                     static_cast<int>(off), static_cast<int>(cnt)});
    urk.push_back(loc ? -1 : pm->rank_eachmb[x.gs]);
    utg.push_back(x.tag);
    if (!loc) {rb += cnt;}
  }
  fvc_lynu = static_cast<int>(fvc_lyuh.size()/8);
  if (sb > 2147483647LL || rb > 2147483647LL) {LayFvcFatal("buffers too large");}
  fvc_lyrk.insert(fvc_lyrk.end(), urk.begin(), urk.end());   // (sends, then receives)
  fvc_lytg.insert(fvc_lytg.end(), utg.begin(), utg.end());
  auto up2 = [&](DvceArray2D<int> &v, const std::vector<int> &h, const int ne) {
    RV_REALLOC(v, std::max(ne, 1), 8);
    auto vh = Kokkos::create_mirror_view(v);
    for (int e = 0; e < ne; ++e) {
      for (int c = 0; c < 8; ++c) {vh(e,c) = h[e*8 + c];}
    }
    Kokkos::deep_copy(v, vh);
  };
  up2(fvc_lyt, fvc_lyth, fvc_lynt);
  up2(fvc_lyu, fvc_lyuh, fvc_lynu);
  RV_REALLOC(fvc_lysb, std::max<int64_t>(sb, 1));
  RV_REALLOC(fvc_lyrb, std::max<int64_t>(rb, 1));
  // (5) the children's x2 weights (the r face's area along theta: sp d cos theta; the
  // slab: equal), x3 equal
  RV_REALLOC(fvc_lyw, nmb, nx2);
  auto w_h = Kokkos::create_mirror_view(fvc_lyw);
  auto &mbs = pmy_pack->pmb->mb_size;
  for (int m = 0; m < nmb; ++m) {
    const double x0 = mbs.h_view(m).x2min, dx = (mbs.h_view(m).x2max - x0)/nx2;
    for (int j = 0; j < nx2; ++j) {
      w_h(m,j) = (fvc_geo == 1) ? std::cos(x0 + j*dx) - std::cos(x0 + (j + 1)*dx) : 1.0;
    }
  }
  Kokkos::deep_copy(fvc_lyw, w_h);
  if (me == 0) {
    std::printf("rad_vet/ray_fvc layers: %d interface links, directions %d / %d per x1 "
                "sense, staging %lld Reals on rank 0\n", nl, fvc_lynh[0], fvc_lynh[1],
                static_cast<long long>(ns));
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvcLayXfer
//! \brief the links' values (packed by the pass into fvc_lysb) to their receivers'
//! staging: remote ones by message, then every local receive unpacked

void RadiationVet::ScFvcLayXfer() {
  auto &ix = pmy_pack->pmesh->mb_indcs;
  const int nx2 = ix.nx2, nx3 = ix.nx3;
  const bool d3 = nx3 > 1;
#if MPI_PARALLEL_ENABLED
  {
    std::vector<MPI_Request> req;
    bool any = false;
    for (size_t q = 0; q < fvc_lyrk.size(); ++q) {any = any || fvc_lyrk[q] >= 0;}
    if (any) {
      Kokkos::fence();   // (the packed values, before a message reads them)
      for (int u = 0; u < fvc_lynu; ++u) {
        const int rk = fvc_lyrk[fvc_lynt + u];
        if (rk < 0) {continue;}
        req.emplace_back();
        MPI_Irecv(fvc_lyrb.data() + fvc_lyuh[u*8 + 6], fvc_lyuh[u*8 + 7], MPI_ATHENA_REAL,
                  rk, fvc_lytg[fvc_lynt + u], vgd_comm, &req.back());
      }
      for (int e = 0; e < fvc_lynt; ++e) {
        const int rk = fvc_lyrk[e];
        if (rk < 0) {continue;}
        req.emplace_back();
        MPI_Isend(fvc_lysb.data() + fvc_lyth[e*8 + 6], fvc_lyth[e*8 + 7], MPI_ATHENA_REAL,
                  rk, fvc_lytg[e], vgd_comm, &req.back());
      }
      MPI_Waitall(static_cast<int>(req.size()), req.data(), MPI_STATUSES_IGNORE);
    }
  }
#endif
  if (fvc_lynu == 0) {return;}
  auto lyu_ = fvc_lyu;
  auto lyo_ = fvc_lyo;
  auto lys_ = fvc_lys;
  auto lsb_ = fvc_lysb;
  auto lrb_ = fvc_lyrb;
  const Kokkos::Array<int, 2> nh_ = {fvc_lynh[0], fvc_lynh[1]};
  const int hx2 = nx2/2, nq = fvc_lyq, nhm = std::max(fvc_lynh[0], fvc_lynh[1]);
  par_for("vet_fvc_lay_unpack", DevExeSpace(), 0, fvc_lynu - 1, 0, nq - 1, 0, nhm - 1,
  KOKKOS_LAMBDA(const int u, const int q, const int h) {
    const int m = lyu_(u,0), rs = lyu_(u,1), fin = lyu_(u,2);
    const int nh = nh_[rs];
    if (h >= nh) {return;}
    const int jj = q % hx2, kk = q/hx2;
    const int64_t src = lyu_(u,6) + static_cast<int64_t>(q)*nh + h;
    const Real v = (lyu_(u,5) == 0) ? lsb_(src) : lrb_(src);
    const int bo = lyo_(2*(2*m + rs)), W = lyo_(2*(2*m + rs) + 1);
    // (a finer receiver: its own quarter, (jj, kk); a coarser one: the sender's quarter)
    const int js = fin ? jj : lyu_(u,3)*hx2 + jj;
    const int ks = fin ? kk : (d3 ? lyu_(u,4)*(nx3/2) + kk : 0);
    lys_(bo + (static_cast<int64_t>(ks)*W + js)*nh + h) = v;
  });
}

}  // namespace radvet
