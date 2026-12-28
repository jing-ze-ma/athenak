//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_halo.cpp
//! \brief the solve's own ghost exchange between MeshBlocks: lists of the cells to copy,
//! made once, only the slots asked for in one message a rank
//!
//!  called from: rad_vet_bvals.cpp
//!  calls into: rad_vet_bvals.cpp (GhostExchange)

#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <Kokkos_BitManipulation.hpp>

#include "athena.hpp"
#include "globals.hpp"
#include "tasklist/task_list.hpp"
#include "mesh/mesh.hpp"
#include "bvals/bvals.hpp"
#include "rad_vet/rad_vet.hpp"
#include "mesh/mesh_layers.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/grid/rad_vet_reduce.hpp"
#include "rad_vet/rad_vet_phase.hpp"

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HaloInit
//! \brief clean_halo_direct: build the ghost exchange's cell lists by sending cell ids
//! through cln_hpb: on-rank pairs make the copy kernel, off-rank ghosts are grouped by
//! rank (pack lists in the receiver's order, no headers).  Self-check: a test field must
//! come out bitwise equal through both paths, else the run stops

void RadiationVet::HaloInit(const int n3, const int n2, const int n1) {
  // (dbg_poison off while the lists are made: their ids and self-check read every ghost)
  struct PoisonOff {
    bool &f; const bool v;
    explicit PoisonOff(bool &b) : f(b), v(b) {f = false;}
    ~PoisonOff() {f = v;}
  } poff(cln_poisonon);
  SolveHaloList &q = cln_hdl;
  auto *pm = pmy_pack->pmesh;
  const int me = global_variable::my_rank;
  auto &indcs = pm->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke;
  const bool md = pm->multi_d, td = pm->three_d;
  const int nmb = pmy_pack->nmb_thispack, nrk = global_variable::nranks;
  int mx = 0;
  for (int r = 0; r < nrk; ++r) mx = std::max(mx, pm->nmb_eachrank[r]);
  const int n21 = n2*n1, n321 = n3*n21;
  const int64_t nid = static_cast<int64_t>(mx)*n321;
  q.n1 = n1; q.n2 = n2; q.n3 = n3;
  const int ng = indcs.ng;
  q.ng = ng;
  DvceArray5D<Real> x("cln_hdl_x", nmb, 1, n3, n2, n1),
                    y("cln_hdl_y", nmb, 1, n3, n2, n1);
  const std::vector<GSeg<Real>> sx = {{x, 0, 1, false} }, sy = {{y, 0, 1, false} };
  // (pass 0: the ids; pass 1: other values, the check)
  for (int pass = 0; pass < 2; ++pass) {
    par_for("cln_hd_id", DevExeSpace(), 0, nmb-1, 0, n3-1, 0, n2-1, 0, n1-1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const Real v = static_cast<Real>((me*nid + m*n321) + (k*n2 + j)*n1 + i);
      x(m,0,k,j,i) = (pass == 0) ? v : 2.0 + Kokkos::sin(1.0e-3*v);
      y(m,0,k,j,i) = x(m,0,k,j,i);
    });
    q.state = -1;
    GhostExchange(sx, 0);
    if (pass == 1) {
      q.state = 1;
      GhostExchange(sy, 0);
      break;
    }
    auto hx = Kokkos::create_mirror_view_and_copy(HostMemSpace(), x);
    std::vector<int> ld, ls, lfm;
    std::vector<std::vector<int>> rg(nrk), rs(nrk), rf(nrk);   // off-rank ghosts, their
                                                                // sources and families
    // (family of a ghost copying id w: the axis along which its neighbour one layer in
    // differs by one cell; 3 at edges and corners)
    auto fam = [&](const int m, const int k, const int j, const int i, const int64_t w) {
      const int ox = (i < is || i > ie), oy = md && (j < js || j > je);
      const int oz = td && (k < ks || k > ke);
      if (ox + oy + oz != 1 || ng < 2) return 3;
      const int a = oy ? 1 : (oz ? 2 : 0), c = (a == 0) ? i : ((a == 1) ? j : k);
      const int lo = (a == 0) ? is : ((a == 1) ? js : ks);
      const int d = (c < lo) ? lo - c : c - ((a == 0) ? ie : ((a == 1) ? je : ke));
      const int t = ((c < lo) == (d > 1)) ? 1 : -1;
      const int64_t v = static_cast<int64_t>(hx(m,0,k+t*(a == 2),j+t*(a == 1),
                                                i+t*(a == 0)));
      const int64_t dw = (v > w) ? v - w : w - v;
      return (dw == 1) ? 0 : ((dw == n1) ? 1 : ((dw == n21) ? 2 : 3));
    };
    for (int m = 0; m < nmb; ++m) {
      for (int k = 0; k < n3; ++k) {
        for (int j = 0; j < n2; ++j) {
          for (int i = 0; i < n1; ++i) {
            const int g = (k*n2 + j)*n1 + i;
            const Real v = hx(m,0,k,j,i);
            const int64_t w = static_cast<int64_t>(v);
            if (v == static_cast<Real>(me*nid + m*n321 + g) || v < 0.0 ||
                static_cast<Real>(w) != v) continue;   // (not filled, or not a copy)
            const int r = static_cast<int>(w/nid);
            const int ms = static_cast<int>((w - r*nid)/n321);
            const int f = static_cast<int>(w - r*nid - ms*n321);
            const int kk = f/n21, jj = (f - kk*n21)/n1, ii = f - kk*n21 - jj*n1;
            if (r >= nrk || ms >= pm->nmb_eachrank[r] || ii < is || ii > ie ||
                (md && (jj < js || jj > je)) || (td && (kk < ks || kk > ke))) continue;
            if (r == me) {
              ld.push_back(m*n321 + g);
              ls.push_back(ms*n321 + f);
              lfm.push_back(fam(m, k, j, i, w));
            } else {
              rg[r].push_back(m*n321 + g);
              rs[r].push_back(ms*n321 + f);
              rf[r].push_back(fam(m, k, j, i, w));
            }
          }
        }
      }
    }
    // (each list in order of depth, the ghost layer of the receiving cell)
    auto dep = [&](const int f) {
      const int r = f%n321, k = r/n21, j = (r - k*n21)/n1, i = r - k*n21 - j*n1;
      const int d = std::max({is - i, i - ie, js - j, j - je, ks - k, k - ke});
      return std::min(std::max(d, 1), ng);
    };
    std::vector<int> nrd(static_cast<size_t>(nrk)*ng, 0), lrd, ldd;
    auto srt = [&](std::vector<int> &g, std::vector<int> &c, std::vector<int> &fv, int *n,
                   std::vector<int> &dv) {
      std::vector<int> o(g.size()), g2, c2, f2;
      for (size_t a = 0; a < o.size(); ++a) o[a] = static_cast<int>(a);
      std::stable_sort(o.begin(), o.end(),
                       [&](int a, int b) {return dep(g[a]) < dep(g[b]);});
      for (int a : o) {
        g2.push_back(g[a]);
        c2.push_back(c[a]);
        f2.push_back(fv[a]);
        dv.push_back(dep(g[a]));
        for (int d = dv.back(); d <= ng; ++d) ++n[d-1];
      }
      g.swap(g2);
      c.swap(c2);
      fv.swap(f2);
    };
    q.nld.assign(ng, 0);
    srt(ld, ls, lfm, q.nld.data(), ldd);
    for (int r = 0; r < nrk; ++r) srt(rg[r], rs[r], rf[r], nrd.data() + r*ng, lrd);
    std::vector<int> sc, rc;
#if MPI_PARALLEL_ENABLED
    MPI_Comm_dup(MPI_COMM_WORLD, &q.comm);
    std::vector<int> nr(nrk), ns(nrk);
    for (int r = 0; r < nrk; ++r) nr[r] = static_cast<int>(rs[r].size());
    MPI_Alltoall(nr.data(), 1, MPI_INT, ns.data(), 1, MPI_INT, q.comm);
    std::vector<std::vector<int>> ss(nrk), sf(nrk);
    std::vector<MPI_Request> rq;
    for (int r = 0; r < nrk; ++r) {
      if (nr[r] == 0 && ns[r] == 0) continue;
      q.rank.push_back(r);
      ss[r].resize(ns[r]);
      sf[r].resize(ns[r]);
      rq.resize(rq.size() + 4);
      MPI_Irecv(ss[r].data(), ns[r], MPI_INT, r, 4244, q.comm, &rq[rq.size() - 4]);
      MPI_Isend(rs[r].data(), nr[r], MPI_INT, r, 4244, q.comm, &rq[rq.size() - 3]);
      MPI_Irecv(sf[r].data(), ns[r], MPI_INT, r, 4243, q.comm, &rq[rq.size() - 2]);
      MPI_Isend(rf[r].data(), nr[r], MPI_INT, r, 4243, q.comm, &rq[rq.size() - 1]);
    }
    MPI_Waitall(static_cast<int>(rq.size()), rq.data(), MPI_STATUSES_IGNORE);
    std::vector<int> nsd(nrd.size());
    MPI_Alltoall(nrd.data(), ng, MPI_INT, nsd.data(), ng, MPI_INT, q.comm);
    for (int r : q.rank) {
      q.rlend.insert(q.rlend.end(), nrd.begin() + r*ng, nrd.begin() + (r + 1)*ng);
      q.slend.insert(q.slend.end(), nsd.begin() + r*ng, nsd.begin() + (r + 1)*ng);
      q.soff.push_back(static_cast<int>(sc.size()));
      q.slen.push_back(ns[r]);
      sc.insert(sc.end(), ss[r].begin(), ss[r].end());
      q.hsf.insert(q.hsf.end(), sf[r].begin(), sf[r].end());
      q.roff.push_back(static_cast<int>(rc.size()));
      q.rlen.push_back(nr[r]);
      rc.insert(rc.end(), rg[r].begin(), rg[r].end());
      q.hrf.insert(q.hrf.end(), rf[r].begin(), rf[r].end());
    }
#endif
    auto mk = [](const char *nm, const std::vector<int> &v) {
      DvceArray1D<int> a(std::string(nm), std::max(v.size(), static_cast<size_t>(1)));
      Kokkos::deep_copy(Kokkos::subview(a, std::make_pair(static_cast<size_t>(0),
                                                          v.size())),
                        HostArray1D<int>(const_cast<int *>(v.data()), v.size()));
      return a;
    };
    q.nl = static_cast<int>(ld.size());
    q.ns = static_cast<int>(sc.size());
    q.nr = static_cast<int>(rc.size());
    q.ld = mk("cln_hdl_ld", ld);
    q.ls = mk("cln_hdl_ls", ls);
    q.sc = mk("cln_hdl_sc", sc);
    q.rc = mk("cln_hdl_rc", rc);
    q.rd = mk("cln_hdl_rd", lrd);   // (rg in rank order: rc's order)
    q.ldp = mk("cln_hdl_ldp", ldd);
    q.lf = mk("cln_hdl_lf", lfm);
    q.sf = mk("cln_hdl_sf", q.hsf);
    std::vector<int> sdv(sc.size(), ng);   // (each message's entries in order of depth)
    for (size_t s = 0; s < q.soff.size(); ++s) {
      for (int e = 0, d = 1; e < q.slen[s]; ++e) {
        while (d < ng && e >= q.slend[s*ng + d - 1]) ++d;
        sdv[q.soff[s] + e] = d;
      }
    }
    q.sdp = mk("cln_hdl_sdp", sdv);
    // the shallower exchanges' entries, so pack / unpack visit only those
    q.sdx.assign(ng, DvceArray1D<int>());
    q.rdx = q.sdx;
    q.nsx.assign(ng, 0);
    q.nrx.assign(ng, 0);
    for (int d = 1; d < ng; ++d) {
      std::vector<int> xs, xr;
      for (size_t p = 0; p < sdv.size(); ++p) {
        if (sdv[p] <= d) xs.push_back(p);
      }
      for (size_t p = 0; p < lrd.size(); ++p) {
        if (lrd[p] <= d) xr.push_back(p);
      }
      q.nsx[d-1] = static_cast<int>(xs.size());
      q.nrx[d-1] = static_cast<int>(xr.size());
      q.sdx[d-1] = mk("cln_hdl_sdx", xs);
      q.rdx[d-1] = mk("cln_hdl_rdx", xr);
    }
    q.rf = mk("cln_hdl_rf", q.hrf);
    q.sbuf = decltype(q.sbuf)("cln_hdl_sbuf", std::max(q.ns, 1)*cln_hmax);
    q.rbuf = decltype(q.rbuf)("cln_hdl_rbuf", 2*std::max(q.nr, 1)*cln_hmax);
  }
  int bad = 0;
  Kokkos::parallel_reduce("cln_hd_chk", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          static_cast<int>(x.size())),
  KOKKOS_LAMBDA(const int p, int &b) {
    b += (x.data()[p] != y.data()[p]) ? 1 : 0;
  }, bad);
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, &bad, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
#endif
  if (bad != 0) {
    if (me == 0) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "HaloInit: the self-check of clean_halo_direct "
                << "failed: its cell lists give " << bad << " cells other than the "
                << "MeshBoundaryValuesCC exchange (array " << n3 << " x " << n2 << " x "
                << n1 << ", " << global_variable::nranks << " ranks)" << std::endl;
    }
    std::exit(EXIT_FAILURE);
  }
  q.state = 1;
  // (the lists replace cln_hpb's buffers from here on)
  Kokkos::fence();
  for (int b = 0; b < 56; ++b) {
    cln_hpb->sendbuf[b].vars = cln_hpb->recvbuf[b].vars = DvceArray2D<Real>();
    cln_hpb->sendbuf[b].flux = cln_hpb->recvbuf[b].flux = DvceArray2D<Real>();
  }
  if (me == 0) {
    std::cout << "<rad_vet> clean_halo_direct: ON, rank 0 copies " << q.nl
              << " ghosts, sends " << q.ns << " cells, receives " << q.nr << " in "
              << q.rank.size() << " messages; on-rank ghosts by depth";
    for (int d = 0; d < ng; ++d) std::cout << " " << q.nld[d];
    std::cout << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn RadiationVet::HaloKey, HaloMask
//! \brief clean_halo_direct: the masks of an exchange (GSeg::fm per family, then
//! nc) and their packed buffer layout

template <typename T>
std::array<uint32_t, 5> RadiationVet::HaloKey(const std::vector<GSeg<T>> &sg) {
  std::array<uint32_t, 5> k = {0, 0, 0, 0, 0};
  for (auto &s : sg) {
    const uint32_t a = (s.nc < 32) ? (1u << s.nc) - 1 : ~0u;
    for (int f = 0; f < 4; ++f) k[f] |= (s.fm[f] & a) << k[4];
    if (((s.fm[0] | s.fm[1] | s.fm[2] | s.fm[3]) & a) != a) {   // (no silent skip)
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "HaloKey: a ghost fill whose masks leave a "
                << "component out of every face family" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    k[4] += s.nc;
  }
  return k;
}

RadiationVet::SolveHaloList::Mask &RadiationVet::HaloMask(
    const std::array<uint32_t, 5> &key) {
  SolveHaloList &q = cln_hdl;
  auto &h = q.mask[key];
  if (h.so.extent(0) > 0) return h;
  const int nc = static_cast<int>(key[4]), nseg = static_cast<int>(q.rank.size());
  auto lay = [&](const std::vector<int> &fv, const std::vector<int> &off,
                 const std::vector<int> &len, const std::vector<int> &lend,
                 std::vector<int> &lm, const char *nm) {
    std::vector<int> o(std::max(fv.size(), static_cast<size_t>(1)), 0), c;
    lm.assign(static_cast<size_t>(nseg)*q.ng, 0);
    for (int s = 0; s < nseg; ++s) {
      c.assign(len[s] + 1, 0);
      for (int e = 0; e < len[s]; ++e) {
        o[off[s] + e] = off[s]*nc + c[e];
        c[e+1] = c[e] + static_cast<int>(std::bitset<32>(key[fv[off[s] + e]]).count());
      }
      for (int d = 0; d < q.ng; ++d) lm[s*q.ng + d] = c[lend[s*q.ng + d]];
    }
    DvceArray1D<int> a(std::string(nm), o.size());
    Kokkos::deep_copy(a, HostArray1D<int>(o.data(), o.size()));
    return a;
  };
  h.so = lay(q.hsf, q.soff, q.slen, q.slend, h.slm, "cln_hdl_so");
  h.ro = lay(q.hrf, q.roff, q.rlen, q.rlend, h.rlm, "cln_hdl_ro");
  return h;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HaloPost
//! \brief clean_halo_direct, first half: post receives (alternate buffer halves), pack,
//! fence, on-rank copy, one send per neighbour rank.  Entry p, component n at p nc + n

template <typename T>
void RadiationVet::HaloPost(const std::vector<GSeg<T>> &sg) {
  SolveHaloList &q = cln_hdl;
  int nc = 0;
  for (auto &s : sg) nc += s.nc;
  const int n321 = q.n3*q.n2*q.n1;
  q.par = 1 - q.par;
  // (fm: a ghost takes component b if bit b of its family's mask is set, msk)
  const std::array<uint32_t, 5> ky = HaloKey(sg);
  const uint32_t k0 = ky[0], k1 = ky[1], k2 = ky[2], k3 = ky[3];
#if MPI_PARALLEL_ENABLED
  const uint32_t all = (nc < 32) ? (1u << nc) - 1 : ~0u;
  const bool msk = (k0 & k1 & k2 & k3) != all;
  SolveHaloList::Mask *mh = msk ? &HaloMask(ky) : nullptr;
  const int nseg = static_cast<int>(q.rank.size());
  q.rq.assign(nseg, MPI_REQUEST_NULL);
  q.sq.assign(nseg, MPI_REQUEST_NULL);
  Real *rb = q.rbuf.data() + static_cast<size_t>(q.par)*std::max(q.nr, 1)*cln_hmax;
  for (int s = 0; s < nseg; ++s) {
    // (the entries of depth <= dcur)
    const int nrs = msk ? mh->rlm[s*q.ng + q.dcur - 1] : q.rlend[s*q.ng + q.dcur - 1]*nc;
    if (nrs > 0) {
      MPI_Irecv(rb + static_cast<size_t>(q.roff[s])*nc, nrs, MPI_ATHENA_REAL,
                q.rank[s], 4245, q.comm, &q.rq[s]);
    }
  }
  auto sb = q.sbuf;
  auto so = msk ? mh->so : q.sc, sf = q.sf;
  // (entries deeper than the exchange are not sent: only those of depth <= dcur packed)
  const bool ix = (q.dcur < q.ng);
  const int nsp = ix ? q.nsx[q.dcur - 1] : q.ns;
  auto sx = ix ? q.sdx[q.dcur - 1] : q.sc;
  // (layered mesh: the first segment's exchange across the x1 interfaces, GhostExchange's
  // FillCC, is packed here too: one fence for both, and its messages travel with these)
  bool le = false;
  if constexpr (std::is_same<T, Real>::value) {
    le = pmy_pack->pmesh->layered &&
         pmy_pack->pmesh->play->PackCC(sg[0].a, sg[0].c0, sg[0].nc);
  }
  int o = 0;
  for (auto &s : sg) {
    auto a = s.a;
    auto e = q.sc;
    const int c0 = s.c0;
    if (nsp > 0) {
      par_for("cln_hd_pack", DevExeSpace(), 0, nsp-1, 0, s.nc-1,
      KOKKOS_LAMBDA(const int t, const int n) {
        const int p = ix ? sx(t) : t;
        const int f = e(p), m = f/n321;
        int b = p*nc + o + n;
        if (msk) {
          const int fp = sf(p);
          const uint32_t w = (fp == 0) ? k0 : ((fp == 1) ? k1 : ((fp == 2) ? k2 : k3));
          if (!((w >> (o + n)) & 1u)) return;
          b = so(p) + Kokkos::popcount(w & ((1u << (o + n)) - 1u));
        }
        sb(b) = (&a(m,c0+n,0,0,0))[f - m*n321];
      });
    }
    o += s.nc;
  }
  if (q.ns > 0 || q.nr > 0 || le) DevExeSpace().fence();
  if (le) pmy_pack->pmesh->play->SendCC();
#endif
  // (on-rank copy runs while the sends are posted; ghosts deeper than dcur kept)
  const int dc = q.dcur;
  int oc = 0;
  for (auto &s : sg) {
    auto a = s.a;
    auto d = q.ld, c = q.ls, lf = q.lf;
    const int c0 = s.c0, o = oc;
    oc += s.nc;
    if (q.nl == 0) break;
    // (cells fastest: neighbours in the list are neighbours in memory; one division
    // a cell)
    par_for("cln_hd_copy", DevExeSpace(), 0, s.nc-1, 0, q.nld[dc-1]-1,
    KOKKOS_LAMBDA(const int n, const int p) {
      const int fp = lf(p);
      const uint32_t w = (fp == 0) ? k0 : ((fp == 1) ? k1 : ((fp == 2) ? k2 : k3));
      if (!((w >> (o + n)) & 1u)) return;
      const int f = d(p), m = f/n321, g = c(p), mg = g/n321;
      (&a(m,c0+n,0,0,0))[f - m*n321] = (&a(mg,c0+n,0,0,0))[g - mg*n321];
    });
  }
#if MPI_PARALLEL_ENABLED
  for (int s = 0; s < nseg; ++s) {
    const int nss = msk ? mh->slm[s*q.ng + q.dcur - 1] : q.slend[s*q.ng + q.dcur - 1]*nc;
    if (nss > 0) {
      MPI_Isend(sb.data() + static_cast<size_t>(q.soff[s])*nc, nss,
                MPI_ATHENA_REAL, q.rank[s], 4245, q.comm, &q.sq[s]);
    }
  }
#endif
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HaloFinish
//! \brief clean_halo_direct, second half: wait, unpack, wait for the sends

template <typename T>
void RadiationVet::HaloFinish(const std::vector<GSeg<T>> &sg) {
#if MPI_PARALLEL_ENABLED
  SolveHaloList &q = cln_hdl;
  int nc = 0;
  for (auto &s : sg) nc += s.nc;
  const int n321 = q.n3*q.n2*q.n1;
  const int nseg = static_cast<int>(q.rank.size());
  MPI_Waitall(nseg, q.rq.data(), MPI_STATUSES_IGNORE);
  const std::array<uint32_t, 5> ky = HaloKey(sg);
  const uint32_t all = (nc < 32) ? (1u << nc) - 1 : ~0u;
  const bool msk = (ky[0] & ky[1] & ky[2] & ky[3]) != all;
  const uint32_t k0 = ky[0], k1 = ky[1], k2 = ky[2], k3 = ky[3];
  auto ro = msk ? HaloMask(ky).ro : q.rc, rf = q.rf;
  auto rb = q.rbuf;
  const size_t b = static_cast<size_t>(q.par)*std::max(q.nr, 1)*cln_hmax;
  // (only the entries of depth <= dcur were sent)
  const bool ix = (q.dcur < q.ng);
  const int nru = ix ? q.nrx[q.dcur - 1] : q.nr;
  auto rx = ix ? q.rdx[q.dcur - 1] : q.rc;
  int o = 0;
  for (auto &s : sg) {
    auto a = s.a;
    auto e = q.rc;
    const int c0 = s.c0;
    if (nru > 0) {
      par_for("cln_hd_unpack", DevExeSpace(), 0, nru-1, 0, s.nc-1,
      KOKKOS_LAMBDA(const int t, const int n) {
        const int p = ix ? rx(t) : t;
        const int f = e(p), m = f/n321;
        int u = p*nc + o + n;
        const int fp = rf(p);
        const uint32_t w = (fp == 0) ? k0 : ((fp == 1) ? k1 : ((fp == 2) ? k2 : k3));
        if (!((w >> (o + n)) & 1u)) return;   // (not sent)
        if (msk) u = ro(p) + Kokkos::popcount(w & ((1u << (o + n)) - 1u));
        (&a(m,c0+n,0,0,0))[f - m*n321] = static_cast<T>(rb(b + u));
      });
    }
    o += s.nc;
  }
  MPI_Waitall(nseg, q.sq.data(), MPI_STATUSES_IGNORE);
#else
  (void)sg;
#endif
}

template void RadiationVet::HaloPost(const std::vector<GSeg<Real>> &);
template void RadiationVet::HaloFinish(const std::vector<GSeg<Real>> &);

}  // namespace radvet
