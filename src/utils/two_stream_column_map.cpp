//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file two_stream_column_map.cpp
//! \brief ColumnMap: the plan (one element per received cell, built on every rank in the
//! same global order, so both ends of a message agree) and Gather

#include <algorithm>
#include <map>
#include <string>
#include <tuple>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "mesh/meshblock_pack.hpp"
#include "utils/two_stream_column_map.hpp"

namespace two_stream_rt {

ColumnMap::ColumnMap(Mesh *pm) : pmesh(pm) {
  nx2 = pm->mb_indcs.nx2;
  nx3 = pm->three_d ? pm->mb_indcs.nx3 : 1;
  const bool td = pm->three_d;
  nrow = pm->layered ? pm->lay_nrow : pm->nmb_rootx1;
  auto fac = [&](int r) {return pm->LayF(r);};
  int fmin = fac(0), fmax = fac(0);
  for (int r = 1; r < nrow; ++r) {fmin = std::min(fmin, fac(r)); fmax = std::max(fmax, fac(r));}
  rmax = fmax/fmin;
  std::map<std::tuple<int, int, int, int>, int> gid;   // (panel, row, lx2, lx3)
  for (int b = 0; b < pm->nmb_total; ++b) {
    const LogicalLocation &l = pm->lloc_eachmb[b];
    gid[std::make_tuple(l.panel, l.lx1, l.lx2, l.lx3)] = b;
  }
  const int me = global_variable::my_rank, g0 = pm->gids_eachrank[me];
  const int nmb = pm->pmb_pack->nmb_thispack;
  hrow.assign(nmb, 0);
  std::vector<int> hrr(nmb*nrow, 1);
  std::map<int, std::vector<int>> hsm, hso, hrm, hrq, hro;
  for (int d = 0; d < pm->nmb_total; ++d) {
    const LogicalLocation &ld = pm->lloc_eachmb[d];
    const int rd = pm->rank_eachmb[d], fd = fac(ld.lx1);
    if (rd == me) hrow[d - g0] = ld.lx1;
    for (int q = 0; q < nrow; ++q) {
      if (q == ld.lx1) continue;
      const int fq = fac(q);
      const int r2 = (fq < fd) ? fd/fq : 1, r3 = td ? r2 : 1;
      if (rd == me) hrr[(d - g0)*nrow + q] = r2;
      for (int k = 0; k < nx3; ++k) {
        for (int j = 0; j < nx2; ++j) {
          for (int b = 0; b < r3; ++b) {
            for (int a = 0; a < r2; ++a) {
              // the row-q cell along this line (lateral indices in row-q cells)
              const int g2 = (fq < fd) ? (ld.lx2*nx2 + j)*r2 + a : (ld.lx2*nx2 + j)*fd/fq;
              const int g3 = !td ? 0 : ((fq < fd) ? (ld.lx3*nx3 + k)*r3 + b
                                                  : (ld.lx3*nx3 + k)*fd/fq);
              const int s = gid.at(std::make_tuple(ld.panel, q, g2/nx2, g3/nx3));
              const int rs = pm->rank_eachmb[s];
              if (rs == me) {
                hsm[rd].push_back(s - g0);
                hso[rd].push_back((g3 % nx3)*nx2 + g2 % nx2);
              }
              if (rd == me) {
                hrm[rs].push_back(d - g0);
                hrq[rs].push_back(q);
                hro[rs].push_back((k*r3 + b)*rmax*nx2 + j*r2 + a);
              }
            }
          }
        }
      }
    }
  }
  for (auto &e : hsm) peer.push_back(e.first);
  for (auto &e : hrm) {if (hsm.count(e.first) == 0) peer.push_back(e.first);}
  std::sort(peer.begin(), peer.end());
  std::vector<int> vsm, vso, vrm, vrq, vro;
  for (int p : peer) {
    scnt.push_back(static_cast<int>(hsm[p].size()));
    rcnt.push_back(static_cast<int>(hrm[p].size()));
    vsm.insert(vsm.end(), hsm[p].begin(), hsm[p].end());
    vso.insert(vso.end(), hso[p].begin(), hso[p].end());
    vrm.insert(vrm.end(), hrm[p].begin(), hrm[p].end());
    vrq.insert(vrq.end(), hrq[p].begin(), hrq[p].end());
    vro.insert(vro.end(), hro[p].begin(), hro[p].end());
  }
  auto up = [](DvceArray1D<int> &dv, const std::vector<int> &hv, const char *nm) {
    dv = DvceArray1D<int>(std::string(nm), std::max<int>(static_cast<int>(hv.size()), 1));
    auto h = Kokkos::create_mirror_view(dv);
    for (std::size_t n = 0; n < hv.size(); ++n) h(n) = hv[n];
    Kokkos::deep_copy(dv, h);
  };
  up(sm, vsm, "tscm_sm"); up(so, vso, "tscm_so");
  up(rm, vrm, "tscm_rm"); up(rq, vrq, "tscm_rq"); up(ro, vro, "tscm_ro");
  up(rr, hrr, "tscm_rr"); up(row, hrow, "tscm_row");
}

//----------------------------------------------------------------------------------------
//! \fn void ColumnMap::Gather
//! \brief every row's records along the lines of each MeshBlock (blocking)

void ColumnMap::Gather(const DvceArray4D<Real> &rec, DvceArray5D<Real> &col,
                       const bool add) {
  const int nmb = rec.extent_int(0), nv = rec.extent_int(1);
  int ns = 0, nr = 0;
  for (std::size_t p = 0; p < peer.size(); ++p) {ns += scnt[p]; nr += rcnt[p];}
  if (col.extent_int(0) != nmb || col.extent_int(1) != nrow || col.extent_int(2) != nv) {
    col = DvceArray5D<Real>("tscm_col", nmb, nrow, nv, nx3, nx2);
  }
  if (stg.extent_int(0) != nmb || stg.extent_int(2) < nv) {   // (grows only)
    stg = DvceArray5D<Real>("tscm_stg", nmb, nrow, nv, rmax*nx3, rmax*nx2);
  }
  if (sbuf.extent_int(0) < ns*nv) sbuf = DvceArray1D<Real>("tscm_sb", ns*nv);
  if (rbuf.extent_int(0) < nr*nv) rbuf = DvceArray1D<Real>("tscm_rb", nr*nv);
  auto sb = sbuf, rb = rbuf;
  auto smv = sm, sov = so, rmv = rm, rqv = rq, rov = ro;
  const int n2 = nx2, w2 = rmax*nx2;
  if (ns > 0) {
    par_for("tscm_pack", DevExeSpace(), 0, ns - 1, 0, nv - 1,
    KOKKOS_LAMBDA(const int e, const int v) {
      const int o = sov(e);
      sb(e*nv + v) = rec(smv(e), v, o/n2, o % n2);
    });
  }
  Kokkos::fence();
  const int me = global_variable::my_rank;
  int os = 0, orc = 0;
#if MPI_PARALLEL_ENABLED
  std::vector<MPI_Request> req;
#endif
  for (std::size_t p = 0; p < peer.size(); ++p) {
    const int nsp = scnt[p]*nv, nrp = rcnt[p]*nv;
    if (peer[p] == me) {
      if (nsp > 0) {
        Kokkos::deep_copy(Kokkos::subview(rb, std::make_pair(orc, orc + nrp)),
                          Kokkos::subview(sb, std::make_pair(os, os + nsp)));
      }
    } else {
#if MPI_PARALLEL_ENABLED
      if (nrp > 0) {
        req.emplace_back();
        MPI_Irecv(rb.data() + orc, nrp, MPI_ATHENA_REAL, peer[p], 9200, MPI_COMM_WORLD,
                  &req.back());
      }
      if (nsp > 0) {
        req.emplace_back();
        MPI_Isend(sb.data() + os, nsp, MPI_ATHENA_REAL, peer[p], 9200, MPI_COMM_WORLD,
                  &req.back());
      }
#endif
    }
    os += nsp;
    orc += nrp;
  }
#if MPI_PARALLEL_ENABLED
  if (!req.empty()) {
    MPI_Waitall(static_cast<int>(req.size()), req.data(), MPI_STATUSES_IGNORE);
  }
#endif
  auto st = stg;
  if (nr > 0) {
    par_for("tscm_unpack", DevExeSpace(), 0, nr - 1, 0, nv - 1,
    KOKKOS_LAMBDA(const int e, const int v) {
      const int o = rov(e);
      st(rmv(e), rqv(e), v, o/w2, o % w2) = rb(e*nv + v);
    });
  }
  // the own row as is; a finer row's cells in a fixed order
  auto rw = row, rrv = rr;
  const int nq = nrow;
  const bool td = pmesh->three_d;
  par_for("tscm_col", DevExeSpace(), 0, nmb - 1, 0, nrow - 1, 0, nv - 1, 0, nx3 - 1,
  0, nx2 - 1, KOKKOS_LAMBDA(const int m, const int q, const int v, const int k,
                            const int j) {
    if (q == rw(m)) {
      col(m, q, v, k, j) = rec(m, v, k, j);
      return;
    }
    const int r2 = rrv(m*nq + q), r3 = td ? r2 : 1;
    Real s = 0.0;
    for (int b = 0; b < r3; ++b) {
      for (int a = 0; a < r2; ++a) s += st(m, q, v, k*r3 + b, j*r2 + a);
    }
    col(m, q, v, k, j) = add ? s : s/static_cast<Real>(r2*r3);
  });
}

}  // namespace two_stream_rt
