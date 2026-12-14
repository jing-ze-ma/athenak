//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file two_stream_column_map.cpp
//! \brief ColumnMap: the plan (one element per received cell, built on every rank in the
//! same global order, so both ends of a message agree) and Gather

#include <algorithm>
#include <iostream>
#include <map>
#include <string>
#include <tuple>
#include <utility>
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
  for (int r = 1; r < nrow; ++r) {
    fmin = std::min(fmin, fac(r));
    fmax = std::max(fmax, fac(r));
  }
  rmax = fmax/fmin;
  root = 0;
  for (int r = 1; r < nrow; ++r) {
    if (fac(r) >= fac(root)) root = r;
  }
  ncol = 0;
  for (int b = 0; b < pm->nmb_total; ++b) {
    if (pm->lloc_eachmb[b].lx1 == root) ncol += static_cast<int64_t>(nx2)*nx3;
  }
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
      if (rd == me) hrr[(d - g0)*nrow + q] = (fq > fd) ? 0 : r2;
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
  std::vector<int> hf(nrow);
  for (int r = 0; r < nrow; ++r) hf[r] = fac(r);
  up(rfac, hf, "tscm_fac");
  Weights();
}

//----------------------------------------------------------------------------------------
//! \fn void ColumnMap::Weights
//! \brief the cells' solid angles A/r^2 at the top face, the weights of Red::mean and
//! Red::ext, own and staged (a member of its own, not in the constructor: nvcc takes no
//! extended lambda in a constructor)

void ColumnMap::Weights() {
  Mesh *pm = pmesh;
  const int nmb = pm->pmb_pack->nmb_thispack;
  wown = DvceArray3D<Real>("tscm_wown", nmb, nx3, nx2);
  DvceArray4D<Real> wrec("tscm_wrec", nmb, 1, nx3, nx2);
  auto a1 = pm->pmb_pack->pcoord->area.x1f;
  auto x1f = pm->pmb_pack->pcoord->xx1f;
  auto wo = wown;
  const int ks = pm->mb_indcs.ks, js = pm->mb_indcs.js, ie1 = pm->mb_indcs.ie + 1;
  par_for("tscm_w", DevExeSpace(), 0, nmb - 1, 0, nx3 - 1, 0, nx2 - 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j) {
    wo(m, k, j) = a1(m, k + ks, j + js, ie1)/(x1f(m, ie1)*x1f(m, ie1));
    wrec(m, 0, k, j) = wo(m, k, j);
  });
  Exchange(wrec);
  wst = DvceArray4D<Real>("tscm_wst", nmb, nrow, rmax*nx3, rmax*nx2);
  auto ws = wst;
  auto st = stg;
  par_for("tscm_wst", DevExeSpace(), 0, nmb - 1, 0, nrow - 1, 0, rmax*nx3 - 1,
  0, rmax*nx2 - 1, KOKKOS_LAMBDA(const int m, const int q, const int k, const int j) {
    ws(m, q, k, j) = st(m, q, 0, k, j);
  });
}

//----------------------------------------------------------------------------------------
//! \fn void ColumnMap::TreeMax
//! \brief the largest value of the whole tree: of its root cell (the coarsest row's,
//! which covers every other row's cells of the tree) after the first round, then of
//! every row from the root

void ColumnMap::TreeMax(DvceArray4D<Real> &rec) {
  const int nv = rec.extent_int(1), nq = nrow;
  for (int p = 0; p < ((rmax > 1) ? 2 : 1); ++p) {
    Gather(rec, tcol, Red::max);
    auto tc = tcol;
    par_for("tscm_tmax", DevExeSpace(), 0, rec.extent_int(0) - 1, 0, nv - 1, 0, nx3 - 1,
    0, nx2 - 1, KOKKOS_LAMBDA(const int m, const int v, const int k, const int j) {
      Real x = tc(m, 0, v, k, j);
      for (int q = 1; q < nq; ++q) x = (tc(m, q, v, k, j) > x) ? tc(m, q, v, k, j) : x;
      rec(m, v, k, j) = x;
    });
  }
}

//----------------------------------------------------------------------------------------
//! \fn void ColumnMap::Exchange
//! \brief the other rows' records along the lines of each MeshBlock into stg (blocking)

void ColumnMap::Exchange(const DvceArray4D<Real> &rec) {
  const int nmb = rec.extent_int(0), nv = rec.extent_int(1);
  int ns = 0, nr = 0;
  for (std::size_t p = 0; p < peer.size(); ++p) {ns += scnt[p]; nr += rcnt[p];}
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
}

//----------------------------------------------------------------------------------------
//! \fn void ColumnMap::Gather
//! \brief every row's records along the lines of each MeshBlock (blocking)

void ColumnMap::Gather(const DvceArray4D<Real> &rec, DvceArray5D<Real> &col,
                       const Red red) {
  const int nmb = rec.extent_int(0), nv = rec.extent_int(1);
  if (col.extent_int(0) != nmb || col.extent_int(1) != nrow || col.extent_int(2) != nv) {
    col = DvceArray5D<Real>("tscm_col", nmb, nrow, nv, nx3, nx2);
  }
  Exchange(rec);
  // the own row as is, an equal or coarser row's cell (an extensive value: the own
  // cells' share), a finer row's cells in a fixed order
  auto rw = row, rrv = rr;
  auto st = stg;
  auto ws = wst;
  auto wo = wown;
  const int nq = nrow;
  const bool td = pmesh->three_d;
  par_for("tscm_col", DevExeSpace(), 0, nmb - 1, 0, nrow - 1, 0, nv - 1, 0, nx3 - 1,
  0, nx2 - 1, KOKKOS_LAMBDA(const int m, const int q, const int v, const int k,
                            const int j) {
    if (q == rw(m)) {
      col(m, q, v, k, j) = rec(m, v, k, j);
      return;
    }
    const int c = rrv(m*nq + q);
    if (c <= 1) {
      const Real x = st(m, q, v, k, j);
      col(m, q, v, k, j) = (c == 0 && red == Red::ext) ? x*wo(m, k, j)/ws(m, q, k, j) : x;
      return;
    }
    const int r3 = td ? c : 1;
    Real s = st(m, q, v, k*r3, j*c), sw = 0.0;
    if (red == Red::mean) {
      sw = ws(m, q, k*r3, j*c);
      s *= sw;
    }
    for (int n = 1; n < c*r3; ++n) {
      const int kq = k*r3 + n/c, jq = j*c + n % c;
      const Real x = st(m, q, v, kq, jq);
      if (red == Red::max) {
        s = (x > s) ? x : s;
      } else if (red == Red::mean) {
        s += ws(m, q, kq, jq)*x;
        sw += ws(m, q, kq, jq);
      } else {
        s += x;
      }
    }
    col(m, q, v, k, j) = (red == Red::mean) ? s/sw : s;
  });
}

//----------------------------------------------------------------------------------------
//! \fn void ColumnMap::Carry
//! \brief Pipe's hand-over between rounds: every row's cout gathered, each MeshBlock
//! takes the previous row's (row - dir) as its cin

void ColumnMap::Carry(const int dir, const DvceArray4D<Real> &cout,
                      DvceArray4D<Real> &cin, const Red red) {
  Gather(cout, pcol, red);
  if (cin.extent_int(1) != cout.extent_int(1)) {
    cin = DvceArray4D<Real>("tscm_cin", cout.extent_int(0), cout.extent_int(1),
                            cout.extent_int(2), cout.extent_int(3));
  }
  auto ci = cin; auto pc = pcol; auto rw = row;
  const int nq = nrow;
  par_for("tscm_carry", DevExeSpace(), 0, ci.extent_int(0) - 1, 0, ci.extent_int(1) - 1,
  0, ci.extent_int(2) - 1, 0, ci.extent_int(3) - 1,
  KOKKOS_LAMBDA(const int m, const int v, const int k, const int j) {
    const int q = rw(m) - dir;
    if (q >= 0 && q < nq) ci(m, v, k, j) = pc(m, q, v, k, j);
  });
}

}  // namespace two_stream_rt
