//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_mgedges.cpp
//! \brief the coarse multigrid levels joined across the MeshBlocks' x2, x3 edges: each
//! level's ghost lines and where they come from, read once off the mesh's own ghost
//! exchange, so seams of the cubed sphere, periodic ends and layered meshes need no case
//! of their own (MgEdgesInit), and their fill (MgEdges).
//!
//!  called from: rad_vet_precond.cpp (CoarseSetup, VCycle)
//!  calls into: rad_vet_bvals.cpp (GhostFill)

#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::MgEdgesInit
//! \brief per coarse level the x1 lines of ghosts along the four sides (0, 1: x2 low,
//! high; 2, 3: x3) of every MeshBlock, their source lines, and the source's side that
//! looks back (its coupling to this line).  A wall's ghost is the edge line itself

void RadiationVet::MgEdgesInit() {
  mge_made = true;
  Mesh *pm = pmy_pack->pmesh;
  auto &id = pm->mb_indcs;
  const int is = id.is, js = id.js, ks = id.ks, nmb = pmy_pack->nmb_thispack;
  const int n1 = id.nx1 + 2*id.ng, n2 = (id.nx2 > 1) ? id.nx2 + 2*id.ng : 1;
  const int n3 = (id.nx3 > 1) ? id.nx3 + 2*id.ng : 1, n32 = n3*n2;
  const int nb[3] = {id.nx1, id.nx2, id.nx3}, st[3] = {is, js, ks};
  const bool poi = cln_poisonon;
  cln_poisonon = false;   // (the ids need every ghost as it was sent)
  // slot 0: the cell's id (gid, k, j); 1 + s: the id of its neighbour past side s
  DvceArray5D<Real> x("mge_id", nmb, 5, n3, n2, n1);
  auto gid = pmy_pack->pmb->mb_gid;
  const int je = id.je, ke = id.ke;
  const bool td = pm->three_d;
  par_for("mge_id0", DevExeSpace(), 0, nmb-1, 0, 4, 0, n3-1, 0, n2-1, 0, n1-1,
  KOKKOS_LAMBDA(const int m, const int n, const int k, const int j, const int i) {
    const bool own = n == 0 && j >= js && j <= je && (!td || (k >= ks && k <= ke));
    x(m,n,k,j,i) = own ? static_cast<Real>(gid.d_view(m))*n32 + k*n2 + j : -1.0;
  });
  GhostFill(x, 0, 1, false);
  par_for("mge_id1", DevExeSpace(), 0, nmb-1, ks, ke, js, je, 0, n1-1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    if (j == js) x(m,1,k,j,i) = x(m,0,k,j-1,i);
    if (j == je) x(m,2,k,j,i) = x(m,0,k,j+1,i);
    if (td && k == ks) x(m,3,k,j,i) = x(m,0,k-1,j,i);
    if (td && k == ke) x(m,4,k,j,i) = x(m,0,k+1,j,i);
  });
  GhostFill(x, 1, 4, false);
  cln_poisonon = poi;
  DvceArray4D<Real> y("mge_id2", nmb, 5, n3, n2);
  par_for("mge_id2", DevExeSpace(), 0, nmb-1, 0, 4, 0, n3-1, 0, n2-1,
  KOKKOS_LAMBDA(const int m, const int n, const int k, const int j) {
    y(m,n,k,j) = x(m,n,k,j,is);
  });
  auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), y);
  mge_wall = DvceArray2D<int>("mge_wall", nmb, 4);
  auto hw = Kokkos::create_mirror_view(mge_wall);
  const int nrk = global_variable::nranks, me = global_variable::my_rank;
  auto own = [&](const int g) {return pm->rank_eachmb[g];};
#if MPI_PARALLEL_ENABLED
  if (nrk > 1) MPI_Comm_dup(MPI_COMM_WORLD, &mge_comm);
#endif
  mge.resize(cln_mgn.size());
  for (size_t l = 0; l < cln_mgn.size(); ++l) {
    const auto &nc = cln_mgn[l];
    const int r[3] = {1, nb[1]/nc[1], nb[2]/nc[2]};
    const int o[3] = {0, (nb[1] > 1) ? 1 : 0, (nb[2] > 1) ? 1 : 0};
    const int c2 = nc[1] + 2*o[1], c3 = nc[2] + 2*o[2], c32 = c3*c2;
    auto &e = mge[l];
    e.c2 = c2;
    e.c32 = c32;
    e.nx = nc[0];
    // a line: (m c3 + k) c2 + j; a slot: the side of the coupling
    std::vector<int> hl[4];
    std::vector<std::vector<int>> rg(nrk), rq(nrk);   // off-rank: ghosts; sources
    for (int m = 0; m < nmb; ++m) {
      for (int s = 0; s < 4; ++s) {
        const int d = 1 + s/2, t = 3 - d, hi = s%2;
        if (nb[d] == 1) continue;
        for (int q = 0; q < nc[t]; ++q) {
          int a[3] = {0, 0, 0}, ed[3] = {0, 0, 0};
          a[d] = hi ? nc[d] + 1 : 0;
          ed[d] = hi ? nc[d] : 1;
          a[t] = ed[t] = o[t] + q;
          const int g = (m*c3 + a[2])*c2 + a[1];
          int sm = -1, sl = -1, sb = -1;   // the source's MeshBlock, line and side
          for (int p = q*r[t]; p < (q + 1)*r[t]; ++p) {   // (every cell of the edge)
            int f[3] = {0, 0, 0};
            f[d] = st[d] + (hi ? nb[d] : -1);
            f[t] = st[t] + p;
            const Real v = h(m,0,f[2],f[1]);
            int gm = -1, gl = -1, gb = -1;
            if (v < 0.0) {   // (a wall)
              gm = pmy_pack->gids + m;
              gl = ed[2]*c2 + ed[1];
              gb = s;
            } else {
              const int64_t w = static_cast<int64_t>(v);
              gm = static_cast<int>(w/n32);
              const int kk = static_cast<int>(w%n32)/n2, jj = static_cast<int>(w%n32)%n2;
              gl = (o[2] + (kk - st[2])/r[2])*c2 + o[1] + (jj - st[1])/r[1];
              f[d] += hi ? -1 : 1;
              const Real mine = static_cast<Real>(pmy_pack->gids + m)*n32 + f[2]*n2 +
                                f[1];
              f[d] -= hi ? -1 : 1;
              const int b0 = s ^ 1;   // (within a panel: the opposite side)
              for (int b = 0; b < 4 && gb < 0; ++b) {
                if (h(m,1+(b0 ^ b),f[2],f[1]) == mine) gb = b0 ^ b;
              }
            }
            if (p == q*r[t]) {
              sm = gm;
              sl = gl;
              sb = gb;
              hw(m,s) = (v < 0.0) ? 1 : 0;
            }
            if (gb < 0 || gm != sm || gl != sl || gb != sb) {
              RadVetFatal("the multigrid's coarse levels: a neighbour's cells at a "
                          "MeshBlock edge are not this block's");
            }
          }
          const int ow = own(sm);
          if (ow == me) {
            hl[0].push_back(g);
            hl[1].push_back(s ^ 1);
            hl[2].push_back((sm - pmy_pack->gids)*c32 + sl);
            hl[3].push_back(sb);
          } else {
            rg[ow].push_back(g);
            rg[ow].push_back(s ^ 1);
            rq[ow].push_back((sm - pm->gids_eachrank[ow])*c32 + sl);
            rq[ow].push_back(sb);
          }
        }
      }
    }
    auto dev = [](const std::vector<int> &v) {
      DvceArray1D<int> a("mge_l", v.size());
      auto b = Kokkos::create_mirror_view(a);
      for (size_t n = 0; n < v.size(); ++n) b(n) = v[n];
      Kokkos::deep_copy(a, b);
      return a;
    };
    e.nl = static_cast<int>(hl[0].size());
    e.dl = dev(hl[0]);
    e.ds = dev(hl[1]);
    e.sl = dev(hl[2]);
    e.ss = dev(hl[3]);
#if MPI_PARALLEL_ENABLED
    if (nrk > 1) {   // (the sender packs in the receiver's order)
      std::vector<int> nr(nrk), ns(nrk), all, req;
      for (int k = 0; k < nrk; ++k) nr[k] = static_cast<int>(rq[k].size());
      MPI_Alltoall(nr.data(), 1, MPI_INT, ns.data(), 1, MPI_INT, mge_comm);
      std::vector<int> dr(nrk, 0), dn(nrk, 0);
      for (int k = 1; k < nrk; ++k) {
        dr[k] = dr[k-1] + nr[k-1];
        dn[k] = dn[k-1] + ns[k-1];
      }
      std::vector<int> gh;
      for (int k = 0; k < nrk; ++k) {
        all.insert(all.end(), rq[k].begin(), rq[k].end());
        gh.insert(gh.end(), rg[k].begin(), rg[k].end());
      }
      req.resize(dn[nrk-1] + ns[nrk-1]);
      MPI_Alltoallv(all.data(), nr.data(), dr.data(), MPI_INT, req.data(), ns.data(),
                    dn.data(), MPI_INT, mge_comm);
      for (int k = 0; k < nrk; ++k) {
        if (nr[k] > 0) e.rcv.push_back({k, dr[k]/2, nr[k]/2});
        if (ns[k] > 0) e.snd.push_back({k, dn[k]/2, ns[k]/2});
      }
      auto half = [&](const std::vector<int> &v, const int b) {
        std::vector<int> a(v.size()/2);
        for (size_t n = 0; n < a.size(); ++n) a[n] = v[2*n + b];
        return dev(a);
      };
      e.nr = static_cast<int>(gh.size()/2);
      e.ns = static_cast<int>(req.size()/2);
      e.rl = half(gh, 0);
      e.rs = half(gh, 1);
      e.pl = half(req, 0);
      e.ps = half(req, 1);
      e.rb = DvceArray1D<Real>("mge_rb", static_cast<size_t>(e.nr)*e.nx);
      e.sb = DvceArray1D<Real>("mge_sb", static_cast<size_t>(e.ns)*e.nx);
    }
#endif
  }
  Kokkos::deep_copy(mge_wall, hw);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::MgEdges
//! \brief fills the ghost lines of coarse level l: slot a; a < 0: into the slot of the
//! ghost's coupling to this MeshBlock (CLS_TM + side) the source's own

void RadiationVet::MgEdges(const int l, const int a) {
  auto &e = mge[l-1];
  auto u = cln_mg[l-1];
  const int c32 = e.c32, c2 = e.c2, nx = e.nx;
  auto ptr = KOKKOS_LAMBDA(const int q, const int s) {
    const int m = q/c32, k = (q - m*c32)/c2, j = q - m*c32 - k*c2;
    return &u(m,(a < 0) ? CLS_TM + s : a,k,j,0);
  };
#if MPI_PARALLEL_ENABLED
  std::vector<MPI_Request> rq(e.rcv.size() + e.snd.size(), MPI_REQUEST_NULL);
  size_t nq = 0;
  auto rb = e.rb, sb = e.sb;
  if (e.ns > 0) {
    auto pl = e.pl, ps = e.ps;
    par_for("mge_pack", DevExeSpace(), 0, e.ns-1, 0, nx-1,
    KOKKOS_LAMBDA(const int p, const int i) {
      sb(p*nx + i) = ptr(pl(p), ps(p))[i];
    });
  }
  // (also before the receives: the last call's unpacking may still read rb)
  if (e.ns > 0 || e.nr > 0) DevExeSpace().fence();
  for (const auto &t : e.rcv) {
    MPI_Irecv(rb.data() + static_cast<size_t>(t[1])*nx, t[2]*nx, MPI_ATHENA_REAL, t[0],
              4247, mge_comm, &rq[nq++]);
  }
  for (const auto &t : e.snd) {
    MPI_Isend(sb.data() + static_cast<size_t>(t[1])*nx, t[2]*nx, MPI_ATHENA_REAL, t[0],
              4247, mge_comm, &rq[nq++]);
  }
#endif
  if (e.nl > 0) {
    auto dl = e.dl, ds = e.ds, sl = e.sl, ss = e.ss;
    par_for("mge_copy", DevExeSpace(), 0, e.nl-1, 0, nx-1,
    KOKKOS_LAMBDA(const int p, const int i) {
      ptr(dl(p), ds(p))[i] = ptr(sl(p), ss(p))[i];
    });
  }
#if MPI_PARALLEL_ENABLED
  if (nq == 0) return;
  MPI_Waitall(static_cast<int>(nq), rq.data(), MPI_STATUSES_IGNORE);
  if (e.nr > 0) {
    auto rl = e.rl, rs = e.rs;
    par_for("mge_unpack", DevExeSpace(), 0, e.nr-1, 0, nx-1,
    KOKKOS_LAMBDA(const int p, const int i) {
      ptr(rl(p), rs(p))[i] = rb(p*nx + i);
    });
  }
#endif
}

}  // namespace radvet
