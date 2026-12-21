//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_fvc_halo.cpp
//! \brief ray_fvc across ranks: a remote MeshBlock neighbour's face cells, exact.
//! One record r per (block m, face f) whose neighbour lives on another rank; fvc_nb(m,f)
//! = nmb + r, so the shared pass makes ONE validity decision per read (mm < nmb: the
//! owner's interior; else the record).  A record holds the neighbour's face cells in ITS
//! layout (its face fs, its cell indices), per cell c (N cells):
//!   S (log, cs_ index 1), X^n_d (-1: none stored), the memo fallback exp(S)/Gamma_d^4,
//!   the rays vgd_i_d, the exit plane value of axis fs/2 (its tile's), cs seam books (5).
//! What a reader on one rank sees is reproduced bitwise:
//!  - pass start (FvcHaloStart): everything, as the owner holds it now (the previous
//!    pass's planes and rays: what a later launch's tile still holds on one rank);
//!  - after each launch (FvcHaloLaunch: one per wave level x colour): the planes and rays
//!    of the (tile, octant)s that launch ran (the present pass's, what a later launch
//!    reads on one rank).  Both sides build the same per-launch lists from global tables
//!    (tile levels fvc_gtg, colours fvc_tclg, the octants' directions);
//!  - cs, after the pass (FvcHaloSeam): the seam faces' books for ScFvcCsSeam;
//!  - after the pass (FvcHaloRho, kRho geometries): the face's lagged inflow scaling rho
//!    (the owner's fvc_rf of face fs, made by the pass-start kernel), read in the same
//!    pass as one rank reads fvc_rf.
//! Point-to-point only between ranks that share a face; nothing when every neighbour is
//! local (fvc_hon false).

#include <algorithm>
#include <cstdint>
#include <string>
#include <tuple>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/rad_vet_realloc.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

namespace radvet {

namespace {
[[noreturn]] void HaloFatal(const std::string &msg) {
  ScFatalAt(__FILE__, "<rad_vet>/ray_fvc halo: ", msg);
}
constexpr int kHaloTag = 24000;   // (tags kHaloTag + order; apart from the band's)
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn int RadiationVet::FvcHaloCell
//! \brief the face cell index of interior cell (ii, jj, kk) (0-based) on face f's layout

int RadiationVet::FvcHaloCell(const int f, const int ii, const int jj, const int kk) const {
  auto &ix = pmy_pack->pmesh->mb_indcs;
  const int a = f/2;
  return (a == 0) ? jj + ix.nx2*kk : ((a == 1) ? ii + ix.nx1*kk : ii + ix.nx1*jj);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FvcHaloSetup
//! \brief the records (after the geometry's setup filled fvc_nbg / fvc_nbf), their tags'
//! order and buffers; fvc_nb(m,f) = nmb + r

void RadiationVet::FvcHaloSetup() {
  Mesh *pm = pmy_pack->pmesh;
  auto &ix = pm->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n = vgd_n;
  const int me = global_variable::my_rank, g0 = pm->gids_eachrank[me];
  const int nfa[3] = {ix.nx2*ix.nx3, ix.nx1*ix.nx3, ix.nx1*ix.nx2};
  fvc_hrh.clear();
  fvc_hrk.clear();
  int64_t bs = 0, br = 0;
  std::vector<int> gn;
  for (int m = 0; m < nmb; ++m) {
    for (int f = 0; f < 6; ++f) {
      const int g = (fvc_nbg.size() == static_cast<size_t>(nmb*6)) ? fvc_nbg[m*6 + f] : -1;
      if (g < 0 || pm->rank_eachmb[g] == me) {continue;}
      const int fs = fvc_nbf[m*6 + f];
      const int nr = nfa[fs/2], ns = nfa[f/2];
      const int64_t rec = static_cast<int64_t>(kFvcHh + 6 + 4*n);   // (+ rho, FvcHaloRho)
      if (bs + ns*rec > 2147483647LL || br + nr*rec > 2147483647LL) {
        HaloFatal("records too large for int offsets");
      }
      fvc_hrh.insert(fvc_hrh.end(), {m, f, fs, nr, static_cast<int>(br), ns,
                                     static_cast<int>(bs)});
      fvc_hrk.push_back(pm->rank_eachmb[g]);
      gn.push_back(g);
      br += nr*rec;
      bs += ns*rec;
    }
  }
  fvc_nhr = static_cast<int>(fvc_hrk.size());
  fvc_hon = fvc_nhr > 0;
#if !MPI_PARALLEL_ENABLED
  if (fvc_hon) {HaloFatal("a remote neighbour without MPI");}
#endif
  if (!fvc_hon) {return;}
  // tags: the records between two ranks in the order (receiver gid, receiver face): mine
  // to send sorted by (neighbour gid, its face fs), mine to receive by (my gid, my face)
  fvc_hps.assign(fvc_nhr, 0);
  fvc_hpr.assign(fvc_nhr, 0);
  {
    std::vector<std::tuple<int, int, int, int>> ks, kr;   // (rank, key1, key2, r)
    for (int r = 0; r < fvc_nhr; ++r) {
      const int m = fvc_hrh[r*7], f = fvc_hrh[r*7 + 1], fs = fvc_hrh[r*7 + 2];
      ks.emplace_back(fvc_hrk[r], gn[r], fs, r);
      kr.emplace_back(fvc_hrk[r], g0 + m, f, r);
    }
    std::sort(ks.begin(), ks.end());
    std::sort(kr.begin(), kr.end());
    for (int q = 0, o = 0; q < fvc_nhr; ++q) {
      if (q > 0 && std::get<0>(ks[q]) != std::get<0>(ks[q-1])) {o = 0;}
      fvc_hps[std::get<3>(ks[q])] = o++;
    }
    for (int q = 0, o = 0; q < fvc_nhr; ++q) {
      if (q > 0 && std::get<0>(kr[q]) != std::get<0>(kr[q-1])) {o = 0;}
      fvc_hpr[std::get<3>(kr[q])] = o++;
    }
    for (int r = 0; r < fvc_nhr; ++r) {
      if (fvc_hps[r] >= 8000 || fvc_hpr[r] >= 8000) {HaloFatal("too many records per rank");}
    }
  }
  RV_REALLOC(fvc_hr, fvc_nhr, 7);
  auto hr_h = Kokkos::create_mirror_view(fvc_hr);
  for (int r = 0; r < fvc_nhr; ++r) {
    for (int c = 0; c < 7; ++c) {hr_h(r,c) = fvc_hrh[r*7 + c];}
  }
  Kokkos::deep_copy(fvc_hr, hr_h);
  RV_REALLOC(fvc_hsb, std::max<int64_t>(bs, 1));
  RV_REALLOC(fvc_hrb, std::max<int64_t>(br, 1));
  {   // (the received rho parts: 1, until the first FvcHaloRho)
    auto hr_ = fvc_hr;
    auto hrb_ = fvc_hrb;
    int nrm = 1;
    for (int r = 0; r < fvc_nhr; ++r) {nrm = std::max(nrm, fvc_hrh[r*7 + 3]);}
    const int64_t rec0 = kFvcHh + 5 + 4*static_cast<int64_t>(n);
    par_for("vet_fvc_halo_rho1", DevExeSpace(), 0, fvc_nhr - 1, 0, nrm - 1,
    KOKKOS_LAMBDA(const int r, const int c) {
      const int64_t N = hr_(r,3), B = hr_(r,4);
      if (c < N) {hrb_(B + N*rec0 + c) = 1.0;}
    });
  }
  auto nb_h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), fvc_nb);
  for (int r = 0; r < fvc_nhr; ++r) {nb_h(fvc_hrh[r*7], fvc_hrh[r*7 + 1]) = nmb + r;}
  Kokkos::deep_copy(fvc_nb, nb_h);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FvcHaloLists
//! \brief per launch (mode 0: the lagged colours, one level; 1: the wave, levels x
//! colours) the (record, kind, face cell, direction) keys of what that launch made on
//! the record's face: kind 0 the exit plane (octants leaving through the face), 1 the
//! face cells' rays; mine to send in my layout, the neighbour's to receive in its layout
//! (its tile levels and colours from the global tables): the same lists on both sides

void RadiationVet::FvcHaloLists() {
  Mesh *pm = pmy_pack->pmesh;
  auto &ix = pm->mb_indcs;
  const int n = vgd_n, g0 = pm->gids_eachrank[global_variable::my_rank];
  const int nxa[3] = {ix.nx1, ix.nx2, ix.nx3};
  const int tt[3] = {fvc_t[0], fvc_t[1], fvc_t[2]};
  const int nt[3] = {fvc_nt[0], fvc_nt[1], fvc_nt[2]};
  auto od_h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), fvc_od);
  auto oo_h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), fvc_oo);
  int nfm = 1;
  for (int r = 0; r < fvc_nhr; ++r) {
    nfm = std::max(nfm, std::max(fvc_hrh[r*7 + 3], fvc_hrh[r*7 + 5]));
  }
  const bool kall = (fvc_geo != 0);   // (sp / cs: G::kAll)
  int64_t mxl = 1;
  for (int mode = 0; mode < 2; ++mode) {
    const int wcol = (mode == 0 || kall) ? fvc_ncol : 1;
    const int nwl = (mode == 1) ? (fvc_ng[0] + fvc_ng[1] + fvc_ng[2] - 2) : 1;
    const int nl = nwl*wcol;
    fvc_hnl[mode] = nl;
    // keys of block gid's face fe as record r, into per-(launch, r) lists
    auto build = [&](const int gid, const int fe, const int r,
                     std::vector<std::vector<int64_t>> &out) {
      const int a = fe/2;
      const int b = (a == 0) ? 1 : 0, c = (a == 2) ? 1 : 2;   // (the face's axes)
      int Tc[3];
      Tc[a] = (fe & 1) ? nt[a] - 1 : 0;
      for (int Tcc = 0; Tcc < nt[c]; ++Tcc) {
        for (int Tcb = 0; Tcb < nt[b]; ++Tcb) {
          Tc[b] = Tcb; Tc[c] = Tcc;
          const int T = Tc[0] + nt[0]*(Tc[1] + nt[1]*Tc[2]);
          for (int o = 0; o < 8; ++o) {
            const int d0 = oo_h(o), nd = oo_h(o+1) - d0;
            if (nd == 0) {continue;}
            const int sg[3] = {(o & 1) ? -1 : 1, (o & 2) ? -1 : 1, (o & 4) ? -1 : 1};
            int L = 0;
            for (int q = 0; q < 3; ++q) {
              const int Gq = fvc_gtg[gid*3 + q] + Tc[q];
              L += (sg[q] > 0) ? Gq : fvc_ng[q] - 1 - Gq;
            }
            const int lam = ((mode == 1) ? L : 0)*wcol +
                ((wcol > 1) ? fvc_tclg[static_cast<size_t>(gid)*fvc_ntile + T] : 0);
            auto &v = out[static_cast<size_t>(lam)*fvc_nhr + r];
            const bool lv = (fe & 1) ? (sg[a] > 0) : (sg[a] < 0);   // (leaves via fe)
            // (kind 1, the face cells' rays: read by a q = 0 build's lagged entries from
            // its second pass on, line-3l 8a885990d)
            for (int kind = (lv ? 0 : 1); kind < 2; ++kind) {
              for (int cc = 0; cc < tt[c]; ++cc) {
                for (int cb = 0; cb < tt[b]; ++cb) {
                  int x[3];
                  x[a] = 0;
                  x[b] = Tc[b]*tt[b] + cb;
                  x[c] = Tc[c]*tt[c] + cc;
                  const int cell = (a == 0) ? x[1] + nxa[1]*x[2]
                                 : ((a == 1) ? x[0] + nxa[0]*x[2] : x[0] + nxa[0]*x[1]);
                  for (int dl = 0; dl < nd; ++dl) {
                    v.push_back(((static_cast<int64_t>(r)*2 + kind)*nfm + cell)*n +
                                od_h(d0 + dl));
                  }
                }
              }
            }
          }
        }
      }
    };
    for (int side = 0; side < 2; ++side) {   // (0 send: mine; 1 receive: the neighbour's)
      std::vector<std::vector<int64_t>> out(static_cast<size_t>(nl)*fvc_nhr);
      for (int r = 0; r < fvc_nhr; ++r) {
        const int m = fvc_hrh[r*7], f = fvc_hrh[r*7 + 1], fs = fvc_hrh[r*7 + 2];
        if (side == 0) {
          build(g0 + m, f, r, out);
        } else {
          build(fvc_nbg[m*6 + f], fs, r, out);
        }
      }
      std::vector<int64_t> &off = (side == 0) ? fvc_hos[mode] : fvc_hor[mode];
      off.assign(static_cast<size_t>(nl)*fvc_nhr + 1, 0);
      int64_t tot = 0;
      for (size_t q = 0; q < out.size(); ++q) {off[q] = tot; tot += out[q].size();}
      off.back() = tot;
      auto &kv = (side == 0) ? fvc_hks[mode] : fvc_hkr[mode];
      kv = Kokkos::View<int64_t*, DevMemSpace>("vet_fvc_hk", std::max<int64_t>(tot, 1));
      auto kh = Kokkos::create_mirror_view(kv);
      for (size_t q = 0; q < out.size(); ++q) {
        for (size_t e = 0; e < out[q].size(); ++e) {kh(off[q] + e) = out[q][e];}
      }
      Kokkos::deep_copy(kv, kh);
      for (int l = 0; l < nl; ++l) {
        mxl = std::max(mxl, off[static_cast<size_t>(l + 1)*fvc_nhr] -
                            off[static_cast<size_t>(l)*fvc_nhr]);
      }
    }
  }
  fvc_hnfm = nfm;
  RV_REALLOC(fvc_hlb, mxl);
  RV_REALLOC(fvc_hlr, mxl);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FvcHaloMsg
//! \brief per record r: send sb[so[2r], + so[2r+1]) to its rank, receive rb[ro[2r], +
//! ro[2r+1]) from it (empty: none); tags by the records' order between the two ranks

void RadiationVet::FvcHaloMsg(const DvceArray1D<Real> &sb, const DvceArray1D<Real> &rb,
                              const std::vector<int64_t> &so,
                              const std::vector<int64_t> &ro) {
#if MPI_PARALLEL_ENABLED
  Kokkos::fence();   // (the packed values, before a message reads them)
  std::vector<MPI_Request> req;
  req.reserve(2*fvc_nhr);
  for (int r = 0; r < fvc_nhr; ++r) {
    if (ro[2*r + 1] > 0) {
      req.emplace_back();
      MPI_Irecv(rb.data() + ro[2*r], static_cast<int>(ro[2*r + 1]), MPI_ATHENA_REAL,
                fvc_hrk[r], kHaloTag + fvc_hpr[r], vgd_comm, &req.back());
    }
  }
  for (int r = 0; r < fvc_nhr; ++r) {
    if (so[2*r + 1] > 0) {
      req.emplace_back();
      MPI_Isend(sb.data() + so[2*r], static_cast<int>(so[2*r + 1]), MPI_ATHENA_REAL,
                fvc_hrk[r], kHaloTag + fvc_hps[r], vgd_comm, &req.back());
    }
  }
  MPI_Waitall(static_cast<int>(req.size()), req.data(), MPI_STATUSES_IGNORE);
#else
  (void) sb; (void) rb; (void) so; (void) ro;
#endif
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FvcHaloStart
//! \brief the pass start: each record's S, X^n, memo fallback, rays and planes (packed
//! by the pass into fvc_hsb, its first N (kFvcHh + 4 n) values)

void RadiationVet::FvcHaloStart() {
  const int n = vgd_n;
  std::vector<int64_t> so(2*fvc_nhr), ro(2*fvc_nhr);
  for (int r = 0; r < fvc_nhr; ++r) {
    so[2*r] = fvc_hrh[r*7 + 6]; so[2*r + 1] = static_cast<int64_t>(fvc_hrh[r*7 + 5])*(kFvcHh + 4*n);
    ro[2*r] = fvc_hrh[r*7 + 4]; ro[2*r + 1] = static_cast<int64_t>(fvc_hrh[r*7 + 3])*(kFvcHh + 4*n);
  }
  FvcHaloMsg(fvc_hsb, fvc_hrb, so, ro);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FvcHaloSeam
//! \brief cs after the pass: the seam books (5 per face cell, packed by ScFvcCsSeam after
//! the first N (kFvcHh + 4 n) values of each record)

void RadiationVet::FvcHaloSeam() {
  const int n = vgd_n;
  std::vector<int64_t> so(2*fvc_nhr), ro(2*fvc_nhr);
  for (int r = 0; r < fvc_nhr; ++r) {
    const int ns = fvc_hrh[r*7 + 5], nr = fvc_hrh[r*7 + 3];
    so[2*r] = fvc_hrh[r*7 + 6] + static_cast<int64_t>(ns)*(kFvcHh + 4*n);
    so[2*r + 1] = 5*static_cast<int64_t>(ns);
    ro[2*r] = fvc_hrh[r*7 + 4] + static_cast<int64_t>(nr)*(kFvcHh + 4*n);
    ro[2*r + 1] = 5*static_cast<int64_t>(nr);
  }
  FvcHaloMsg(fvc_hsb, fvc_hrb, so, ro);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FvcHaloRho
//! \brief after the pass (sc_fvc_pass.inc, kRho): each record's face cells' rho of that
//! face (fvc_rf, 1 on x1 faces), at N (kFvcHh + 5 + 4 n) of the record

void RadiationVet::FvcHaloRho() {
  auto &ix = pmy_pack->pmesh->mb_indcs;
  const int n = vgd_n, nx1 = ix.nx1, nx2 = ix.nx2, nx3 = ix.nx3;
  const int nhr = fvc_nhr;
  int nsm = 1;
  for (int r = 0; r < nhr; ++r) {nsm = std::max(nsm, fvc_hrh[r*7 + 5]);}
  auto hr_ = fvc_hr;
  auto hsb_ = fvc_hsb;
  auto rf_ = fvc_rf;
  par_for("vet_fvc_halo_rho", DevExeSpace(), 0, nhr - 1, 0, nsm - 1,
  KOKKOS_LAMBDA(const int r, const int c) {
    const int64_t Ns = hr_(r,5), B = hr_(r,6);
    if (c >= Ns) {return;}
    const int m = hr_(r,0), f = hr_(r,1), a = f/2;
    int x[3];
    if (a == 0) {x[1] = c % nx2; x[2] = c/nx2; x[0] = (f & 1) ? nx1 - 1 : 0;
    } else if (a == 1) {x[0] = c % nx1; x[2] = c/nx1; x[1] = (f & 1) ? nx2 - 1 : 0;
    } else {x[0] = c % nx1; x[1] = c/nx1; x[2] = (f & 1) ? nx3 - 1 : 0;}
    hsb_(B + Ns*(kFvcHh + 5 + 4*n) + c) = (a == 0) ? 1.0 : rf_(m,f - 2,x[2],x[1],x[0]);
  });
  std::vector<int64_t> so(2*nhr), ro(2*nhr);
  for (int r = 0; r < nhr; ++r) {
    const int ns = fvc_hrh[r*7 + 5], nr = fvc_hrh[r*7 + 3];
    so[2*r] = fvc_hrh[r*7 + 6] + static_cast<int64_t>(ns)*(kFvcHh + 5 + 4*n);
    so[2*r + 1] = ns;
    ro[2*r] = fvc_hrh[r*7 + 4] + static_cast<int64_t>(nr)*(kFvcHh + 5 + 4*n);
    ro[2*r + 1] = nr;
  }
  FvcHaloMsg(fvc_hsb, fvc_hrb, so, ro);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FvcHaloLaunch
//! \brief after launch lam (mode 0 lagged colours, 1 wave) of a pass: the planes and rays
//! that launch made on each record's face, to the neighbour (its received record's
//! planes / rays parts)

void RadiationVet::FvcHaloLaunch(const int mode, const int lam) {
  auto &ix = pmy_pack->pmesh->mb_indcs;
  const int nhr = fvc_nhr;
  const auto &os = fvc_hos[mode];
  const auto &orr = fvc_hor[mode];
  const int64_t s0 = os[static_cast<size_t>(lam)*nhr], s1 = os[static_cast<size_t>(lam + 1)*nhr];
  const int64_t r0 = orr[static_cast<size_t>(lam)*nhr];
  const int64_t r1 = orr[static_cast<size_t>(lam + 1)*nhr];
  if (s1 == s0 && r1 == r0) {return;}
  const int n = vgd_n, nfm = fvc_hnfm, wb = vgd_w, is = ix.is;
  const int nx1 = ix.nx1, nx2 = ix.nx2, nx3 = ix.nx3;
  const int t1 = fvc_t[0], t2 = fvc_t[1], t3 = fvc_t[2];
  const int nt1 = fvc_nt[0], nt2 = fvc_nt[1], ntile = fvc_ntile;
  const int ptot = t2*t3 + t1*t3 + t1*t2;
  const int po1 = t2*t3, po2 = t2*t3 + t1*t3;
  auto ks_ = fvc_hks[mode];
  auto kr_ = fvc_hkr[mode];
  auto hr_ = fvc_hr;
  auto fr_ = fvc_fr;
  const FvcFrMap frm_ = fvc_frm;
  auto vi_ = vgd_i;
  auto lb_ = fvc_hlb;
  auto lr_ = fvc_hlr;
  auto rb_ = fvc_hrb;
  if (s1 > s0) {
    Kokkos::parallel_for("vet_fvc_halo_pack", Kokkos::RangePolicy<>(DevExeSpace(), s0, s1),
    KOKKOS_LAMBDA(const int64_t e) {
      const int64_t key = ks_(e);
      const int d = static_cast<int>(key % n);
      const int cell = static_cast<int>((key/n) % nfm);
      const int kind = static_cast<int>((key/(static_cast<int64_t>(n)*nfm)) % 2);
      const int r = static_cast<int>(key/(static_cast<int64_t>(n)*nfm*2));
      const int m = hr_(r,0), f = hr_(r,1), a = f/2;
      int x[3];
      if (a == 0) {x[1] = cell % nx2; x[2] = cell/nx2; x[0] = (f & 1) ? nx1 - 1 : 0;
      } else if (a == 1) {x[0] = cell % nx1; x[2] = cell/nx1; x[1] = (f & 1) ? nx2 - 1 : 0;
      } else {x[0] = cell % nx1; x[1] = cell/nx1; x[2] = (f & 1) ? nx3 - 1 : 0;}
      Real v;
      if (kind == 1) {
        v = vi_(m,d,x[2] + wb,x[1] + wb,x[0] + is);
      } else {
        const int T = x[0]/t1 + nt1*(x[1]/t2 + nt2*(x[2]/t3));
        const int it = x[0] % t1, jt = x[1] % t2, kt = x[2] % t3;
        const int col = (a == 0) ? (jt + t2*kt) : ((a == 1) ? (it + t1*kt) : (it + t1*jt));
        const int po = (a == 0) ? 0 : ((a == 1) ? po1 : po2);
        v = static_cast<Real>(fr_((frm_(m, T)*ptot + po + col)*n +
                                  d));
      }
      lb_(e - s0) = v;
    });
  }
  std::vector<int64_t> so(2*nhr), ro(2*nhr);
  for (int r = 0; r < nhr; ++r) {
    so[2*r] = os[static_cast<size_t>(lam)*nhr + r] - s0;
    so[2*r + 1] = os[static_cast<size_t>(lam)*nhr + r + 1] - os[static_cast<size_t>(lam)*nhr + r];
    ro[2*r] = orr[static_cast<size_t>(lam)*nhr + r] - r0;
    ro[2*r + 1] = orr[static_cast<size_t>(lam)*nhr + r + 1] -
                  orr[static_cast<size_t>(lam)*nhr + r];
  }
  FvcHaloMsg(lb_, lr_, so, ro);
  if (r1 > r0) {
    Kokkos::parallel_for("vet_fvc_halo_unpack", Kokkos::RangePolicy<>(DevExeSpace(), r0, r1),
    KOKKOS_LAMBDA(const int64_t e) {
      const int64_t key = kr_(e);
      const int d = static_cast<int>(key % n);
      const int cell = static_cast<int>((key/n) % nfm);
      const int kind = static_cast<int>((key/(static_cast<int64_t>(n)*nfm)) % 2);
      const int r = static_cast<int>(key/(static_cast<int64_t>(n)*nfm*2));
      const int64_t N = hr_(r,3), B = hr_(r,4);
      // (kind 0: the planes part, kFvcHh N + 3 N n; 1: the rays part, kFvcHh N + 2 N n)
      rb_(B + kFvcHh*N + ((kind == 0) ? 3 : 2)*N*n + static_cast<int64_t>(cell)*n + d) =
          lr_(e - r0);
    });
  }
}

}  // namespace radvet
