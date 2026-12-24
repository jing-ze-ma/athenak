//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_restart.cpp
//! \brief restart records of the module and the dt_retry hooks.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <memory>
#include <type_traits>
#include <utility>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "hydro/hydro.hpp"
#include "mesh/mesh.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "utils/deep_copy_across.hpp"

namespace radvet {

extern Real g_vgd_tab_alpha;   // rays/sc_tables.cpp
extern int64_t g_vgd_csgen[16];       // rays/sc_cs_setup.cpp; VET_VGD_CSCL_MAX
extern int64_t g_vgd_csgen_save[16];

//----------------------------------------------------------------------------------------
//! \fn RadiationVet::FaxRstPack / FaxRstUnpack
//! \brief time2_face_fct: t2pf1 to / from cell-sized restart slabs (with ghosts), one
//! per direction; files with two slabs per direction: the first one is read

void RadiationVet::FaxRstPack(DvceArray5D<Real> out, int nmb) {
  const int n3 = out.extent_int(2), n2 = out.extent_int(3), n1 = out.extent_int(4);
  const int nd = FaxRstNslab();
  auto pf = t2pf1;
  par_for("pf_rst_pack", DevExeSpace(), 0, nmb-1, 0, n3-1, 0, n2-1, 0, n1-1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    for (int d = 0; d < nd; ++d) out(m,d,k,j,i) = pf(m,d,k,j,i);
  });
}

bool RadiationVet::FaxRstUnpack(DvceArray5D<Real> in, int nmb, int nsl) {
  const int n3 = in.extent_int(2), n2 = in.extent_int(3), n1 = in.extent_int(4);
  // file without them: the first stage takes the stage-start face F
  const int nd = trans_on ? (trans_x3 ? 3 : 2) : 1;
  if (t2pf1.extent_int(0) >= nmb && (nsl == nd || nsl == 2*nd)) {
    auto pf = t2pf1;
    const int st = (nsl == nd) ? 1 : 2;
    par_for("pf_rst_unpack", DevExeSpace(), 0, nmb-1, 0, n3-1, 0, n2-1, 0, n1-1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      for (int d = 0; d < nd; ++d) pf(m,d,k,j,i) = in(m,st*d,k,j,i);
    });
    t2pf1_ok = true;
    return true;
  }
  if (global_variable::my_rank == 0) {
    std::cout << "NOTE <rad_vet> restart: no time2_face_fct face fluxes in the file; the "
              << "first stage takes the stage-start face F" << std::endl;
  }
  return false;
}

using deep_copy_across::DeepCopyAcross;

//----------------------------------------------------------------------------------------
//! \fn int RadiationVet::RstNq
//! \brief closure components per record of the clean extrap history
//! (RstSlot order): kRstClos (cubed sphere: and the 9 of k-), then face_in's slots where
//! the file being read (Time2RstAccept) or written (Time2RstNch) holds them, cln_fin_ch,
//! then BathRows', cln_bth_ch

int RadiationVet::RstNq() const {
  // (from the layout, not cln_s: a restart's reader counts channels before InitArrays)
  // (after face_in's: the faces' law's, CLN_NSF)
  // (and before them the baths', CLN_NBT)
  return kRstClos + (pmy_pack->pmesh->use_cubed_sphere ? 9 : 0) + cln_fin_ch + cln_bth_ch +
         cln_sf_ch;
}

// cln_s's slot of component n of a record (-1: not held)
int RadiationVet::RstCs(const int n) const {
  const bool cub = pmy_pack->pmesh->use_cubed_sphere;
  const int s = n - (RstNq() - cln_sf_ch), b = s + cln_bth_ch, q = b + cln_fin_ch;
  // (a file's books' source in a run that holds none: not held)
  const int nh = (cln_fin || cln_book) ? CLN_NFI + (cln_book ? CLN_NBK : 0) : 0;
  if (s >= 0) {return trk_fl ? FiSlot(cub) + nh + (cln_bth ? CLN_NBT : 0) + s : -1;}
  if (b >= 0) {return cln_bth ? FiSlot(cub) + nh + b : -1;}
  return (q >= nh) ? -1 : ((q >= 0) ? FiSlot(cub) + q : FileSlot(RstSlot(n), KpSlot(cub)));
}

int RadiationVet::RstNfv() const {
  // the cubed sphere's sc rays: the face half ranges cln_fh, then (and elsewhere only)
  // the time-dependent rays' channels (HrTdNch; the file's t2_ntd before a build)
  const int td = vgd_tds.is_allocated() ? HrTdNch() :
                 (RstCssc() ? t2_ntd : t2_nfv);
  return RstCssc() ? 12 + td : td;
}

//----------------------------------------------------------------------------------------
//! \fn RadiationVet::Time2Rst*
//! \brief the restart channels (version kVetRstVersion): K1 (VET_T2_NK), vet_prev
//! (VET_T2_NVET, vet_sc), then the solve's state

int RadiationVet::Time2RstNchWant() {
  return VET_T2_NK + (vet_sc ? VET_T2_NVET : 0)
         + ((force_ref == VET_FREF_CLEAN) ? 4 : 0)   // the reference (clean: 3), set
         + (FrefLvlRst() ? 10 : 0)   // the reference (wb_level: 9), set
         + FrefBgNch()           // clean + rotating set: the reference's background
         + 2*RstNq() + 2   // extrap history
         + 6                     // the face memory d and its K1
         + cln_bkh_ch            // ray_book: the x1 ends' bath sums vgd_hin
         + RstNfv();                                    // the rays' intensities
}

bool RadiationVet::Time2RstAccept(const int nfile, const int ver) {
  if (ver != kVetRstVersion) {
    RadVetFatal("restart: the file's clean block is of version " + std::to_string(ver) +
                ", this code reads " + std::to_string(kVetRstVersion) + " only (restart "
                "files of older codes are not supported: start fresh)");
  }
  // (the file's layout)
  cln_fin_ch = cln_fin_rst ? CLN_NFI + (cln_bk_rst ? CLN_NBK : 0) : 0;
  cln_sf_ch = cln_sf_rst ? CLN_NSF : 0;
  cln_bth_ch = cln_bth_rst ? CLN_NBT : 0;
  cln_bkh_ch = (cln_bk_rst && cln_bkh_rst) ? 1 : 0;
  if (cln_book && cln_bk_rst && !cln_bkh_rst && global_variable::my_rank == 0) {
    std::cout << "<rad_vet> NOTE: ray_book restart from a file without the books' x1 bath "
              << "sums (an older code): the set's sums until the first sweep's books "
              << "(the first step not bitwise the straight run)" << std::endl;
  }
  if (cln_fin && !cln_fin_rst && global_variable::my_rank == 0) {
    std::cout << "<rad_vet> NOTE: face_in = true from a file without it: its terms start "
              << "at 0 and are the rays' from the first build on" << std::endl;
  }
  int nb = Time2RstNchWant() - RstNfv();
  // wb_level from a file of another force_reference (no reference channels): its first
  // step keeps the pgen's a_ref0, as a fresh start's
  if (fref_lvl && !(RstCssc() || cln_scmem) && nfile == nb - 10) {
    fref_lvl_nofile = true;
    nb -= 10;
    if (global_variable::my_rank == 0) {
      std::cout << "<rad_vet> NOTE: force_reference = wb_level from a file without its "
                << "reference: the first step keeps the pgen's a_ref0" << std::endl;
    }
  }
  t2_nfv = nfile - nb;
  t2_ntd = 0;
  if (RstCssc()) {   // the rays' I^n: after the face half ranges
    t2_ntd = std::max(t2_nfv - 12, 0);
    t2_nfv -= t2_ntd;
  }
  return (nfile == nb + t2_nfv + t2_ntd) && (t2_nfv >= 0);
}

int RadiationVet::Time2RstNch() {
  fref_lvl_nofile = false;   // (the writer: this run's layout)
  cln_fin_ch = (cln_fin || cln_book) ? CLN_NFI + (cln_book ? CLN_NBK : 0) : 0;
  cln_sf_ch = trk_fl ? CLN_NSF : 0;
  cln_bkh_ch = cln_book ? 1 : 0;
  cln_bth_ch = cln_bth ? CLN_NBT : 0;
  // the clean state (and K1 with cln_k1ok) is written in backward-Euler steps too;
  // restart.cpp stores t2_ok
  return Time2RstNchWant();
}

// the channels Time2RstPack copies from float storage (none: the extrap history is
// HistReal, the rays are RayReal, Time2RstBytes)
bool RadiationVet::Time2RstFlt(const int ch) {
  return Time2RstBytes(ch) == 4 && sizeof(Real) > 4;
}

// a channel's bytes per value in the file: those of the arrays it comes from (the rays:
// not a file's channels held as Real before a build)
int RadiationVet::Time2RstBytes(const int ch) {
  const int nx = Time2RstNchWant() - RstNfv() - cln_bkh_ch - 6 - 2 - 2*RstNq();
  if (cln_extrap && ch >= nx && ch < nx + 2*RstNq()) {
    return static_cast<int>(sizeof(HistReal));
  }
  const int q = ch - (Time2RstNchWant() - HrTdNch());
  const bool ray = vgd_tds.is_allocated() && q >= 0 && q < 2*HrTdNd();
  return static_cast<int>(ray ? sizeof(RayReal) : sizeof(Real));
}

// wb_level's tables (fref_te, fref_ts) in every MeshBlock's channel of cln_fref_set, from
// its first cell on: 1 (set), - their length, the dt of the reference held (- dt: no rate
// yet, fref_rate), te, ts; a block too small for them holds the 1 alone (the first step
// keeps the file's reference)
std::vector<Real> RadiationVet::FrefTabPack(const size_t nmax) const {
  std::vector<Real> t(1, 1.0);
  const size_t n = fref_te.size();
  if (n == 0 || 3 + 2*n > nmax) return t;
  t.push_back(-static_cast<Real>(n));
  t.push_back(fref_rate ? fref_tda : -fref_tda);
  t.insert(t.end(), fref_te.begin(), fref_te.end());
  t.insert(t.end(), fref_ts.begin(), fref_ts.end());
  return t;
}

void RadiationVet::FrefTabSet(const HostArray4D<Real> &w) {
  fref_te.clear();
  const int n2 = w.extent_int(2), n1 = w.extent_int(3);
  auto at = [&](const int n) {return w(0,n/(n2*n1),(n/n1)%n2,n%n1);};
  if (!(at(1) < 0.0)) return;
  const int n = static_cast<int>(std::lround(-at(1)));
  fref_tda = fabs(at(2));
  fref_rate = at(2) > 0.0;
  fref_te.resize(n);
  fref_ts.resize(n);
  for (int q = 0; q < n; ++q) {
    fref_te[q] = at(3 + q);
    fref_ts[q] = at(3 + n + q);
  }
}

// m0 > 0 packs MeshBlocks m0 .. m0+nmb-1 into a(0 .. nmb-1) (per-MB staging)
void RadiationVet::Time2RstPack(DvceArray5D<Real> &a, int nmb, int m0, int w0) {
  auto mb = std::make_pair(0, nmb);
  auto ms = std::make_pair(m0, m0 + nmb);
  auto AL = Kokkos::ALL;
  // a holds the record's channels w0 .. w1-1 (the writer streams the record in windows);
  // put copies the record channels c0 .. c0+n-1 = src's s0 .. s0+n-1 that fall inside,
  // one sets channel cc to v
  const int w1 = w0 + a.extent_int(1);
  auto put = [&](const int c0, const int n, const auto &src, const int s0) {
    const int lo = std::max(c0, w0), hi = std::min(c0 + n, w1);
    if (lo < hi) {
      Kokkos::deep_copy(DevExeSpace(),
                        Kokkos::subview(a, mb, std::make_pair(lo - w0, hi - w0), AL, AL,
                                        AL),
                        Kokkos::subview(src, ms,
                                        std::make_pair(s0 + lo - c0, s0 + hi - c0),
                                        AL, AL, AL));
    }
  };
  auto one = [&](const int cc, const Real v) {
    if (cc >= w0 && cc < w1) {
      Kokkos::deep_copy(DevExeSpace(), Kokkos::subview(a, mb, cc - w0, AL, AL, AL), v);
    }
  };
  const int na3 = static_cast<int>(a.extent(2)), na2 = static_cast<int>(a.extent(3));
  const int na1 = static_cast<int>(a.extent(4)), nw = a.extent_int(1);
  int c = 0;
  put(c, VET_T2_NK, t2k1, 0);
  c += VET_T2_NK;
  if (vet_sc) {   // (vet_prev's channels: zeros, the record's layout kept; no reader)
    for (int k = 0; k < VET_T2_NVET; ++k) one(c + k, 0.0);
    c += VET_T2_NVET;
  }
  // force_reference = clean (wb_level): the reference force (and potentials) and
  // whether it is set
  if (force_ref == VET_FREF_CLEAN || FrefLvlRst()) {
    const int nr = (force_ref == VET_FREF_CLEAN) ? 3 : 9;
    const bool have = (cln_fref.extent_int(0) >= m0 + nmb);
    const int nh = have ? cln_fref.extent_int(1) : 0;
    if (have) put(c, nh, cln_fref, 0);
    for (int q = nh; q < nr && have; ++q) one(c + q, 0.0);   // (slots not held)
    one(c + nr, (have && cln_fref_set) ? 1.0 : 0.0);
    if (have && cln_fref_set && FrefLvlRst() && c + nr >= w0 && c + nr < w1) {
      const std::vector<Real> tb = FrefTabPack(static_cast<size_t>(na3)*na2*na1);
      const int nt = static_cast<int>(tb.size()), cq = c + nr - w0;
      DvceArray1D<Real> td("vet_fref_tab", nt);
      auto th = Kokkos::create_mirror_view(td);
      for (int n = 0; n < nt; ++n) th(n) = tb[n];
      Kokkos::deep_copy(td, th);
      auto a_ = a;
      par_for("vet_fref_rst", DevExeSpace(), 0, nmb - 1, 0, nt - 1,
      KOKKOS_LAMBDA(const int m, const int n) {
        a_(m,cq,n/(na2*na1),(n/na1)%na2,n%na1) = td(n);
      });
    }
    c += nr + 1;
  }
  // clean + rotating set: the background of the reference (FrefSetsStep), then its dt,
  // the reference's set key and whether it is held at i = 0, 1, 2
  if (FrefBgNch() > 0) {
    const int nb = FrefBgNch() - 1;
    const bool have = cln_frs != nullptr && cln_frs->have &&
                      cln_frs->bg.extent_int(0) >= m0 + nmb;
    if (have) {
      put(c, nb, cln_frs->bg, 0);
    } else {
      for (int q = 0; q < nb; ++q) one(c + q, 0.0);
    }
    const int cq = c + nb - w0;
    if (cq >= 0 && cq < nw) {
      const Real v0 = have ? cln_frs->dt : 0.0, v1 = have ? cln_frs->key : 0.0;
      const Real v2 = have ? 1.0 : 0.0;
      auto a_ = a;
      par_for("vet_frs_rst", DevExeSpace(), 0, nmb - 1, 0, na3 - 1, 0, na2 - 1, 0,
              na1 - 1,
      KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
        a_(m,cq,k,j,i) = (i == 0) ? v0 : ((i == 1) ? v1 : ((i == 2) ? v2 : 0.0));
      });
    }
    c += nb + 1;
  }
  // closure_form = extrap1: the ray moments at t^n and at the end of the step, then
  // t^n, that end time and the flags at i = 0..4, then iw's E^n, the E
  // of the last build that ClosureFill weights the extrapolate's fill by
  const int nq = RstNq();
  if (cln_extrap) {
    const bool have = (cln_mn.extent_int(0) >= m0 + nmb);
    auto a_ = a;
    auto &id = pmy_pack->pmesh->mb_indcs;
    const int is = id.is, ie = id.ie, js = id.js, je = id.je, ks = id.ks, ke = id.ke;
    for (int n = 0; n < 2*nq && have; ++n) {   // (ghosts and slots this mesh lacks: 0)
      auto mx = (n < nq) ? cln_mn : cln_mc;
      const int s = RstCs(n%nq), cc = c + n - w0;
      if (cc < 0 || cc >= nw) continue;
      if (cln_llim && n == nq + kRstLine && cln_lc.extent_int(0) >= m0 + nmb) {
        auto lc = cln_lc;   // (closure_line_limit: the last set's shares)
        par_for("vet_t2_clnrsl", DevExeSpace(), 0, nmb - 1, 0, na3 - 1, 0, na2 - 1, 0,
                na1 - 1,
        KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
          const bool in = (i >= is && i <= ie && j >= js && j <= je && k >= ks &&
                           k <= ke);
          a_(m,cc,k,j,i) = in ? static_cast<Real>(lc(m+m0,k-ks,j-js,i-is)) : 0.0;
        });
        continue;
      }
      if (s < 0 || s >= mx.extent_int(1)) {
        one(c + n, 0.0);
        continue;
      }
      par_for("vet_t2_clnrsm", DevExeSpace(), 0, nmb - 1, 0, na3 - 1, 0, na2 - 1, 0,
              na1 - 1,
      KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
        const bool in = (i >= is && i <= ie && j >= js && j <= je && k >= ks && k <= ke);
        a_(m,cc,k,j,i) = in ? mx(m+m0,s,k-ks,j-js,i-is) : 0.0;
      });
    }
    const int cq = c + 2*nq - w0;
    const Real v0 = cln_tn, v1 = cln_tm, v2 = (have && cln_have_n) ? 1.0 : 0.0;
    const Real v3 = (have && cln_have_c) ? 1.0 : 0.0, v4 = cln_cand_be ? 1.0 : 0.0;
    const Real v5 = cln_llim ? 1.0 : 0.0;   // (this file holds the line's shares)
    if (cq >= 0 && cq < nw) {
      par_for("vet_t2_clnrst", DevExeSpace(), 0, nmb - 1, 0, na3 - 1, 0, na2 - 1, 0,
              na1 - 1,
      KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
        a_(m,cq,k,j,i) = (i == 0) ? v0 : ((i == 1) ? v1 : ((i == 2) ? v2 :
                         ((i == 3) ? v3 : ((i == 4) ? v4 : ((i == 5) ? v5 : 0.0)))));
      });
    }
    put(c + 2*nq + 1, 1, iw, VET_IW_EN);
    c += 2*nq + 2;
  }
  // the telegraph flux memory F_v of the three face families (CLF_N + 3), then its slope
  // K1 (CLF_KD); before the first solve, those read from the file
  {
    for (int d = 0; d < 3; ++d) {
      auto fc = (d == 0) ? cln_fc1 : ((d == 1) ? cln_fc2 : cln_fc3);
      if (!cln_init && cln_rstd.extent_int(0) >= m0 + nmb) {
        put(c, 6, cln_rstd, 0);
        break;
      }
      if (fc.extent_int(0) < m0 + nmb) continue;
      put(c + d, 1, fc.s, CLF_N + 3);
      put(c + 3 + d, 1, fc.s, CLF_KD);
    }
    c += 6;
  }
  // ray_book: vgd_hin's 8 slots at i = 0 .. 7 of each (k, j), 1 at i = 8 where held (the
  // rays' set made, or a file's copy not yet applied)
  if (cln_bkh_ch > 0) {
    const int cc = c - w0;
    if (cc >= 0 && cc < nw) {
      const DvceArray4D<Real> h = vgd_hin.is_allocated() ? vgd_hin : cln_bkhin_rst;
      const bool have = h.is_allocated() && h.extent_int(0) >= m0 + nmb &&
                        h.extent_int(1) == na3 && h.extent_int(2) == na2 && na1 >= 9;
      auto a_ = a;
      par_for("vet_bkh_rst", DevExeSpace(), 0, nmb - 1, 0, na3 - 1, 0, na2 - 1, 0,
              na1 - 1,
      KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
        a_(m,cc,k,j,i) = !have ? 0.0 : ((i < 8) ? h(m+m0,k,j,i) : ((i == 8) ? 1.0 : 0.0));
      });
    }
    c += cln_bkh_ch;
  }
  // last, the intensities the next build reads: the cubed sphere's cln_fh (zeros before
  // it is built), the rays' (RstFv), the time-dependent rays' I^n (HrTdRstTo; cubed
  // sphere: after cln_fh), each the part inside the window (restart.cpp streams windows)
  const int nr = RstNfv();
  const int ntd = vgd_tds.is_allocated() ? HrTdNch() : 0;
  const int nfh = (RstCssc() && nr > 0) ? 12 : 0;
  if (nfh > 0 && cln_fh.extent_int(0) >= m0 + nmb) {
    put(c, nfh, cln_fh, 0);
  } else if (nfh > 0 && std::max(c, w0) < std::min(c + nfh, w1)) {
    Kokkos::deep_copy(DevExeSpace(),
                      Kokkos::subview(a, mb, std::make_pair(std::max(c, w0) - w0,
                                      std::min(c + nfh, w1) - w0), AL, AL, AL), 0.0);
  }
  const int t0 = c + nr - ntd, lo = std::max(t0, w0), hi = std::min(c + nr, w1);
  for (int m = 0; m < nmb && lo < hi; ++m) {
    HrTdRstTo(Kokkos::subview(a, m, std::make_pair(lo - w0, hi - w0), AL, AL, AL), m0 + m,
              lo - t0);
  }
  if (nr > nfh + ntd && RstFvHost()) {   // (before the first build: the file's, host)
    const int c0 = c + nfh, lo1 = std::max(c0, w0), hi1 = std::min(c + nr - ntd, w1);
    if (lo1 < hi1 && vgd_tdrh.extent_int(0) >= m0 + nmb) {
      deep_copy_across::DeepCopyAcross(
          Kokkos::subview(a, mb, std::make_pair(lo1 - w0, hi1 - w0), AL, AL, AL),
          Kokkos::subview(vgd_tdrh, ms, std::make_pair(lo1 - c0, hi1 - c0), AL, AL, AL));
    }
  } else if (nr > nfh + ntd && RstFv().extent_int(0) >= m0 + nmb) {
    put(c + nfh, nr - nfh - ntd, RstFv(), 0);
  }
}

Real *RadiationVet::Time2RstLight(const int nmb, const int nl, const int n3, const int n2,
                                  const int n1) {
  if (vgd_tdrh.extent_int(0) != nmb || vgd_tdrh.extent_int(1) != nl) {
    // (each cell is written once, by the thread that read it)
    vgd_tdrh = HostArray5D<Real>(Kokkos::view_alloc("vet_hr_tdrh",
                                                    Kokkos::WithoutInitializing),
                                 nmb, nl, n3, n2, n1);
  }
  return vgd_tdrh.data();
}

void RadiationVet::Time2RstSet(int ch, const HostArray4D<Real> &w, int nmb) {
  auto mb = std::make_pair(0, nmb);
  auto AL = Kokkos::ALL;
  // the last t2_nfv channels: the sc rays' intensities (their number is not
  // known before the first sweep, Time2RstAccept)
  const int nfv0 = Time2RstNchWant() - RstNfv();
  if (RstCssc() && ch >= nfv0 + t2_nfv) {   // the rays' I^n
    Time2RstLight(nmb, t2_ntd, w.extent_int(1), w.extent_int(2), w.extent_int(3));
    Kokkos::deep_copy(Kokkos::subview(vgd_tdrh, mb, ch - nfv0 - t2_nfv, AL, AL, AL), w);
    return;
  }
  if (RstCssc() && ch >= nfv0) {   // (cln_fh)
    if (cln_fh.extent_int(0) != nmb) {
      RV_REALLOC(cln_fh, nmb, 12, w.extent_int(1), w.extent_int(2), w.extent_int(3));
    }
    DeepCopyAcross(Kokkos::subview(cln_fh, mb, ch - nfv0, AL, AL, AL), w);
    return;
  }
  if (ch >= nfv0) {   // (on the host until the first build, HrTdInit)
    Time2RstLight(nmb, t2_nfv, w.extent_int(1), w.extent_int(2), w.extent_int(3));
    Kokkos::deep_copy(Kokkos::subview(vgd_tdrh, mb, ch - nfv0, AL, AL, AL), w);
    return;
  }
  if (ch < VET_T2_NK) {
    DeepCopyAcross(Kokkos::subview(t2k1, mb, ch, AL, AL, AL), w);
    return;
  }
  ch -= VET_T2_NK;
  if (vet_sc) {
    if (ch < VET_T2_NVET) return;   // (vet_prev's channels: read past, no reader)
    ch -= VET_T2_NVET;
  }
  if (force_ref == VET_FREF_CLEAN || FrefLvlRst()) {
    const int nr = (force_ref == VET_FREF_CLEAN) ? 3 : 9;
    if (ch < nr) {
      if (cln_fref.extent_int(0) != nmb) {
        RV_REALLOC(cln_fref, nmb, FrefSlots(), w.extent_int(1), w.extent_int(2),
                        w.extent_int(3));
      }
      if (ch >= cln_fref.extent_int(1)) return;
      DeepCopyAcross(Kokkos::subview(cln_fref, mb, ch, AL, AL, AL), w);
      return;
    }
    if (ch == nr) {
      cln_fref_set = (w(0,0,0,0) > 0.5);
      if (FrefLvlRst()) FrefTabSet(w);
      return;
    }
    ch -= nr + 1;
  }
  if (FrefBgNch() > 0) {
    const int nb = FrefBgNch() - 1;
    if (ch <= nb && cln_frs == nullptr) cln_frs = std::make_unique<FrefSets>();
    if (ch < nb) {
      auto &bg = cln_frs->bg;
      if (bg.extent_int(0) != nmb || bg.extent_int(1) != nb) {
        bg = DvceArray5D<Real>("vet_fref_bg", nmb, nb, w.extent_int(1), w.extent_int(2),
                               w.extent_int(3));
      }
      DeepCopyAcross(Kokkos::subview(bg, mb, ch, AL, AL, AL), w);
      return;
    }
    if (ch == nb) {
      cln_frs->dt = w(0,0,0,0);
      cln_frs->key = w(0,0,0,1);
      cln_frs->have = (w(0,0,0,2) > 0.5);
      return;
    }
    ch -= nb + 1;
  }
  const int nq = RstNq();
  if (cln_extrap) {
    if (ch < 2*nq) {
      auto &mx = (ch < nq) ? cln_mn : cln_mc;
      const int ns = NumClosureSlots(pmy_pack->pmesh->use_cubed_sphere, true) +
                     ((cln_fin || cln_book) ? CLN_NFI + (cln_book ? CLN_NBK : 0) : 0) +
                     (cln_bth ? CLN_NBT : 0) + (trk_fl ? CLN_NSF : 0);
      const int s = RstCs(ch%nq);
      auto &id = pmy_pack->pmesh->mb_indcs;
      const int is = id.is, js = id.js, ks = id.ks;
      if (mx.extent_int(0) != nmb) {
        RV_REALLOC(mx, nmb, ns, id.nx3, id.nx2, id.nx1);
      }
      const bool ls = cln_llim && ch == nq + kRstLine;
      if (!ls && (s < 0 || s >= ns)) return;
      DvceArray4D<Real> t("vet_t2_clnrd", nmb, w.extent_int(1), w.extent_int(2),
                          w.extent_int(3));
      DeepCopyAcross(t, w);
      if (ls) {   // (a file without them: 1, the whole line in the first step)
        if (cln_lc.extent_int(0) != nmb) {
          cln_lc = DvceArray4D<float>("cln_lc", nmb, id.nx3, id.nx2, id.nx1);
        }
        auto lc = cln_lc;
        par_for("vet_t2_clnlrd", DevExeSpace(), 0, nmb - 1, 0, id.nx3 - 1, 0, id.nx2 - 1,
                0, id.nx1 - 1,
        KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
          lc(m,k,j,i) = static_cast<float>(t(m,k+ks,j+js,i+is));
        });
        return;
      }
      auto mx_ = mx;
      par_for("vet_t2_clnset", DevExeSpace(), 0, nmb - 1, 0, id.nx3 - 1, 0, id.nx2 - 1, 0,
              id.nx1 - 1,
      KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
        mx_(m,s,k,j,i) = t(m,k+ks,j+js,i+is);
      });
      return;
    }
    if (ch == 2*nq) {
      cln_tn = w(0,0,0,0);
      cln_tm = w(0,0,0,1);
      cln_have_n = (w(0,0,0,2) > 0.5);
      cln_have_c = (w(0,0,0,3) > 0.5);
      cln_cand_be = (w(0,0,0,4) > 0.5);
      if (cln_llim && !(w(0,0,0,5) > 0.5)) {
        // (that channel of a file without them may hold an older code's other slot)
        if (cln_lc.size() > 0) Kokkos::deep_copy(DevExeSpace(), cln_lc, 1.0f);
        if (global_variable::my_rank == 0) {
          std::cout << "<rad_vet> NOTE closure_line_limit: the restart file holds no "
                    << "shares of the closure line: the first step takes the whole line, "
                    << "not bitwise a straight run" << std::endl;
        }
      }
      return;
    }
    if (ch == 2*nq + 1) {
      DeepCopyAcross(Kokkos::subview(iw, mb, VET_IW_EN, AL, AL, AL), w);
      return;
    }
    ch -= 2*nq + 2;
  }
  if (ch < 6) {   // (InitArrays copies it to the face arrays)
    if (cln_rstd.extent_int(0) != nmb) {
      RV_REALLOC(cln_rstd, nmb, 6, w.extent_int(1), w.extent_int(2),
                      w.extent_int(3));
    }
    DeepCopyAcross(Kokkos::subview(cln_rstd, mb, ch, AL, AL, AL), w);
    return;
  }
  ch -= 6;
  // ray_book: the file's vgd_hin, held until the rays' set is made (ScHalfSum)
  if (ch == 0 && cln_bkh_ch > 0 && w.extent_int(3) >= 9 && w(0,0,0,8) > 0.5) {
    const int n3 = w.extent_int(1), n2 = w.extent_int(2);
    auto hh = Kokkos::create_mirror_view(Kokkos::HostSpace(),
                                         DvceArray4D<Real>("vet_bkh_h", nmb, n3, n2, 8));
    for (int m = 0; m < nmb; ++m) {
      for (int k = 0; k < n3; ++k) {
        for (int j = 0; j < n2; ++j) {
          for (int s = 0; s < 8; ++s) {hh(m,k,j,s) = w(m,k,j,s);}
        }
      }
    }
    cln_bkhin_rst = DvceArray4D<Real>("vet_bkh_rst", nmb, n3, n2, 8);
    Kokkos::deep_copy(cln_bkhin_rst, hh);
  }
}

//----------------------------------------------------------------------------------------
//! \fn RadiationVet::X1eRst*
//! \brief vet_x1_periodic (adaptive): the exit plane the next build starts from, to /
//! from cell-sized restart slabs (kVetX1eRstMagic): ray r of row (k, j) at slab r / n1,
//! cell i = r % n1

void RadiationVet::X1eRstPack(DvceArray5D<Real> &dst, const int nmb) const {
  auto e_ = vet_x1ent;
  auto d_ = dst;
  const int nray = e_.extent_int(1), n1 = dst.extent_int(4);
  Kokkos::deep_copy(dst, 0.0);
  par_for("vet_x1e_pack", DevExeSpace(), 0, nmb - 1, 0, nray - 1,
          0, dst.extent_int(2) - 1, 0, dst.extent_int(3) - 1,
  KOKKOS_LAMBDA(const int m, const int r, const int k, const int j) {
    d_(m,r/n1,k,j,r%n1) = e_(m,r,k,j);
  });
}

bool RadiationVet::X1eRstUnpack(const DvceArray5D<Real> &src, const int nmb,
                                const int nsl) {
  auto e_ = vet_x1ent;
  auto s_ = src;
  const int nray = e_.extent_int(1), n1 = src.extent_int(4);
  if (!vet_x1per || vet_x1ptol <= 0.0 || e_.extent_int(0) < nmb ||
      nsl != (nray + n1 - 1)/n1) {return false;}
  par_for("vet_x1e_unpack", DevExeSpace(), 0, nmb - 1, 0, nray - 1, 0,
          src.extent_int(2) - 1, 0, src.extent_int(3) - 1,
  KOKKOS_LAMBDA(const int m, const int r, const int k, const int j) {
    e_(m,r,k,j) = s_(m,r/n1,k,j,r%n1);
  });
  vet_x1_warm = true;
  return true;
}

//----------------------------------------------------------------------------------------
//! \fn RadiationVet::FvcRst*
//! \brief ray_fvc: the tile exit planes fvc_fr in the restart file (kVetFvcRstMagic).
//! Without them a restart re-seeds the planes cold (ScFvcSeed: S of the upwind cell) and
//! sweeps its first step as a cold start, where the straight run's planes lag one pass
//! (ray_fvc_wave 1): the restart differs from its first step on. Each MeshBlock's planes
//! (fvc_ntile * ptot * n RayReal, contiguous in fvc_fr) are copied as bytes, 8 to a Real
//! of the block's slabs (Real q holds bytes 8 q .. 8 q + 7, little-endian; the last Real
//! padded with 0): exact whatever RayReal is, the packed file's codec lossless on bits.
//! Written once the planes hold a pass (fvc_cold false); read back after ScFvcSetup
//! (FvcRstApply), with fvc_psol and fvc_cyc0.
//! Ahead of the planes (header bit 64): the latest pass's fvc_dsb, one Real per interior
//! cell (k, j, i), which the next step's OldVector reads before that step's walk (the E
//! rows' emission factor fvc_er): not rebuildable without the previous step's walk, so
//! without it a restart's first stage had r = 0 (geo_bits_cs restart 1.1e-13). Put back
//! when the file is read (FvcRstStash), before the first stage; 8 B per cell.
//! Behind each block's planes (header bit 128, kRho geometries): its fvc_rn, N of the
//! lagged lateral inflow scaling (32 B per cell)

// (fvc_dsb's Reals ahead of the planes: the interior cells per MeshBlock, 0 if none)
int64_t RadiationVet::FvcRstNdsb() const {
  const int nmb = pmy_pack->nmb_thispack;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int64_t nci = static_cast<int64_t>(id.nx1)*id.nx2*id.nx3;
  return (fvc_dsb.is_allocated() && fvc_dsb.extent_int(0) == nmb &&
          static_cast<int64_t>(fvc_dsb.size()) == nmb*nci) ? nci : 0;
}

// (bytes per MeshBlock behind fvc_dsb: the planes' (returned), then (nbr) the lagged
// inflow scaling's N, fvc_rn, where the geometry has it (kRho: sp, cs; header bit 128):
// the last pass's exit energy, which the next pass's rho reads and no saved field
// rebuilds)
int64_t RadiationVet::FvcRstBytes(int64_t *nbr) const {
  const int nmb = pmy_pack->nmb_thispack;
  // (the full layout, every tile of the block: fvc_fr stores only the walk's rows,
  // FvcFrMap; a tile it does not store is written as 0xff bytes, which a restart reads
  // as "not stored then": the seed, as ScFvcFrLayout gives a tile it adds)
  const int64_t nbp = (nmb > 0 && fvc_fr.is_allocated())
      ? static_cast<int64_t>(fvc_ntile)*vgd_n*(fvc_t[1]*fvc_t[2] + fvc_t[0]*fvc_t[2] +
                                               fvc_t[0]*fvc_t[1])*sizeof(RayReal) : 0;
  const int64_t r = (nmb > 0 && fvc_rn.is_allocated())
                    ? static_cast<int64_t>(fvc_rn.span()/nmb)*sizeof(Real) : 0;
  if (nbr != nullptr) *nbr = r;
  return nbp;
}

int RadiationVet::FvcRstNslab(const int ncell) const {
  if (!fvc_on || fvc_cold || !fvc_fr.is_allocated() || ncell <= 0) return 0;
  const int nmb = pmy_pack->nmb_thispack;
  if (nmb <= 0) return 0;
  int64_t nbr = 0;
  const int64_t nb = FvcRstBytes(&nbr) + nbr;
  const int64_t nr = FvcRstNdsb() + (nb + 7)/8;
  return static_cast<int>((nr + ncell - 1)/ncell);
}

void RadiationVet::FvcRstHdr(std::int32_t *h) const {
  h[2] = (fvc_psol ? 1 : 0) + 2*static_cast<std::int32_t>(sizeof(RayReal)) +
         ((FvcRstNdsb() > 0) ? 64 : 0) + (fvc_rn.is_allocated() ? 128 : 0);
  h[3] = static_cast<std::int32_t>(fvc_cyc0);
}

void RadiationVet::FvcRstPack(DvceArray5D<Real> &dst, const int nmb) const {
  static_assert(sizeof(Real) == 8, "FvcRst: 8 bytes per Real");
  int64_t nbr = 0;
  const int64_t nbp = FvcRstBytes(&nbr), nb = nbp + nbr;
  const int n3 = dst.extent_int(2), n2 = dst.extent_int(3), n1 = dst.extent_int(4);
  const int64_t nq = static_cast<int64_t>(dst.extent_int(1))*n3*n2*n1;
  const unsigned char *src = reinterpret_cast<const unsigned char *>(fvc_fr.data());
  const unsigned char *srn = (nbr > 0) ? reinterpret_cast<const unsigned char *>(
                                         fvc_rn.data()) : nullptr;
  const FvcFrMap frm_ = fvc_frm;
  const int64_t tbz = nbp/std::max(fvc_ntile, 1);   // (one tile's bytes)
  auto d_ = dst;
  // (fvc_dsb first: Reals 0 .. nd - 1, cell (k, j, i) of the interior; then the planes)
  const int64_t nd = FvcRstNdsb();
  auto dsb_ = fvc_dsb;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int c1 = id.nx1, c2 = id.nx2;
  Kokkos::parallel_for("vet_fvc_rst_pack",
      Kokkos::MDRangePolicy<DevExeSpace, Kokkos::Rank<2>, Kokkos::IndexType<int64_t>>(
          {0, 0}, {static_cast<int64_t>(nmb), nq}),
  KOKKOS_LAMBDA(const int64_t m, const int64_t q) {
    const int64_t i = q % n1, j = (q/n1) % n2, k = (q/(n1*n2)) % n3, s = q/(n1*n2*n3);
    if (q < nd) {d_(m,s,k,j,i) = dsb_(m,q/(c1*c2),(q/c1) % c2,q % c1); return;}
    std::uint64_t u = 0;
    for (int b = 0; b < 8; ++b) {
      const int64_t x = 8*(q - nd) + b;
      if (x < nbp) {
        const int64_t sl = frm_(static_cast<int>(m), static_cast<int>(x/tbz));
        const std::uint64_t c = (sl == frm_.dead) ? 0xffu : src[sl*tbz + x % tbz];
        u |= c << (8*b);
      } else if (x < nb) {
        u |= static_cast<std::uint64_t>(srn[m*nbr + x - nbp]) << (8*b);
      }
    }
    d_(m,s,k,j,i) = Kokkos::bit_cast<Real>(u);
  });
}

void RadiationVet::FvcRstStash(const DvceArray5D<Real> &src, const std::int32_t *h) {
  fvc_rst = src;
  fvc_rst_psol = (h[2] & 1) != 0;
  fvc_rst_rn = (h[2] & 128) != 0;
  fvc_rst_cyc0 = static_cast<int>(h[3]);
  // the latest pass's fvc_dsb (bit 64), ahead of the planes: back at once, as the first
  // stage's OldVector reads it before the step's walk (ScFvcSetup, at that walk, may
  // realloc it: the walk zeroes and books it anyway)
  fvc_rst_nd = 0;
  const int nmb = pmy_pack->nmb_thispack;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int64_t nci = static_cast<int64_t>(id.nx1)*id.nx2*id.nx3;
  const int64_t nc = static_cast<int64_t>(src.extent_int(2))*src.extent_int(3)*
                     src.extent_int(4);
  if ((h[2] & 64) && src.extent_int(0) == nmb && nmb > 0 &&
      nci <= static_cast<int64_t>(src.extent_int(1))*nc) {
    fvc_rst_nd = nci;
    RV_REALLOC(fvc_dsb, nmb, id.nx3, id.nx2, id.nx1);
    auto d_ = fvc_dsb;
    auto s_ = src;
    const int n1 = src.extent_int(4), n2 = src.extent_int(3), n3 = src.extent_int(2);
    const int c1 = id.nx1, c2 = id.nx2, c3 = id.nx3;
    Kokkos::parallel_for("vet_fvc_rst_dsb",
        Kokkos::MDRangePolicy<DevExeSpace, Kokkos::Rank<2>, Kokkos::IndexType<int64_t>>(
            {0, 0}, {static_cast<int64_t>(nmb), nci}),
    KOKKOS_LAMBDA(const int64_t m, const int64_t q) {
      const int64_t i = q % n1, j = (q/n1) % n2, k = (q/(n1*n2)) % n3, s = q/(n1*n2*n3);
      const int ci = q % c1, cj = (q/c1) % c2, ck = q/(c1*c2);
      (void) c3;
      d_(m,ck,cj,ci) = s_(m,s,k,j,i);
    });
  }
  if (((h[2] >> 1) & 31) != static_cast<std::int32_t>(sizeof(RayReal))) {
    fvc_rst = DvceArray5D<Real>();   // (another ray precision: planes of other bytes)
  }
}

// after ScFvcSetup: the file's planes into fvc_fr (true), or none / not this layout (the
// tiles, directions or MeshBlocks differ: a cold start, false)
bool RadiationVet::FvcRstApply() {
  if (!fvc_rst.is_allocated()) return false;
  const int nmb = pmy_pack->nmb_thispack;
  auto s_ = fvc_rst;
  fvc_rst = DvceArray5D<Real>();
  const int n3 = s_.extent_int(2), n2 = s_.extent_int(3), n1 = s_.extent_int(4);
  const int64_t nc = static_cast<int64_t>(n3)*n2*n1;
  int64_t nbr = 0;
  const int64_t nbp = FvcRstBytes(&nbr), nb = nbp + nbr;
  const int64_t nd = fvc_rst_nd;   // (fvc_dsb's Reals ahead of the planes)
  const bool fit = s_.extent_int(0) == nmb && nmb > 0 && nc > 0 &&
                   fvc_rst_rn == fvc_rn.is_allocated() &&
                   s_.extent_int(1) == (nd + (nb + 7)/8 + nc - 1)/nc;
  if (!fit) {
    if (global_variable::my_rank == 0) {
      std::cout << "<rad_vet> NOTE: ray_fvc planes of the restart file do not fit this "
                << "run's tiles / directions: cold start" << std::endl;
    }
    return false;
  }
  unsigned char *dst = reinterpret_cast<unsigned char *>(fvc_fr.data());
  unsigned char *drn = (nbr > 0) ? reinterpret_cast<unsigned char *>(fvc_rn.data())
                                 : nullptr;
  const FvcFrMap frm_ = fvc_frm;
  const int64_t tbz = nbp/std::max(fvc_ntile, 1);
  Kokkos::parallel_for("vet_fvc_rst_unpack",
      Kokkos::MDRangePolicy<DevExeSpace, Kokkos::Rank<2>, Kokkos::IndexType<int64_t>>(
          {0, 0}, {static_cast<int64_t>(nmb), nb}),
  KOKKOS_LAMBDA(const int64_t m, const int64_t x) {
    const int64_t q = nd + x/8;
    const int64_t i = q % n1, j = (q/n1) % n2, k = (q/(n1*n2)) % n3, s = q/(n1*n2*n3);
    const std::uint64_t u = Kokkos::bit_cast<std::uint64_t>(s_(m,s,k,j,i));
    const unsigned char c = static_cast<unsigned char>(u >> (8*(x % 8)));
    if (x < nbp) {
      const int64_t sl = frm_(static_cast<int>(m), static_cast<int>(x/tbz));
      if (sl != frm_.dead) {dst[sl*tbz + x % tbz] = c;}
    } else {
      drn[m*nbr + x - nbp] = c;
    }
  });
  // (a tile the writer did not store (its first value 0xff bytes): the seed)
  {
    const int ntl = fvc_ntile;
    DvceArray1D<int> sel("vet_fvc_frsel", frm_.dead + 1);
    Kokkos::parallel_for("vet_fvc_rst_sel", Kokkos::MDRangePolicy<DevExeSpace,
                         Kokkos::Rank<2>>({0, 0}, {nmb, ntl}),
    KOKKOS_LAMBDA(const int m, const int T) {
      const int64_t sl = frm_(m, T);
      if (sl == frm_.dead) {return;}
      bool ff = true;
      for (int b = 0; b < static_cast<int>(sizeof(RayReal)); ++b) {
        ff = ff && dst[sl*tbz + b] == 0xff;
      }
      if (ff) {sel(sl) = 1;}
    });
    ScFvcSeed(sel);
  }
  fvc_psol = fvc_rst_psol;
  fvc_cyc0 = fvc_rst_cyc0;
  return true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::DtRetryQuiesce
//! \brief before the dt-retry checkpoint is taken (restoring = false): save the state a
//! retry rewrites; before it is put back (true): join the table prefetch.
//! No number moves.

void RadiationVet::DtRetryQuiesce(bool restoring) {
  if (!restoring) {
    // compact-list build generations at the checkpoint
    for (int c = 0; c < vgd_csncl; ++c) {g_vgd_csgen_save[c] = g_vgd_csgen[c];}
    FluxMemoryRetry(true);
    // extrap1: iw's E^n (ClosureFill's weight; an attempt's stage-1 build rewrites it),
    // that channel only; DtRetryAfterRestore puts it back
    if (cln_extrap) {
      if (cln_ien.extent_int(0) != iw.extent_int(0)) {
        RV_REALLOC(cln_ien, iw.extent_int(0), iw.extent_int(2), iw.extent_int(3),
                        iw.extent_int(4));
      }
      Kokkos::deep_copy(cln_ien, Kokkos::subview(iw, Kokkos::ALL, VET_IW_EN, Kokkos::ALL,
                                                 Kokkos::ALL, Kokkos::ALL));
    }
    return;
  }
  if (vgd_on) {vgd_tex.fence();}
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::DtRetryAfterRestore
//! \brief after the checkpoint is put back: reset the table prefetch state (not
//! checkpointed) to "nothing prefetched"; the next rotation computes its tables
//! synchronously (ScTabCompute: same numbers).

void RadiationVet::DtRetryAfterRestore() {
  FluxMemoryRetry(false);
  HrTdRedo();
  if (cln_ien.is_allocated()) {   // (extrap1: iw's E^n, DtRetryQuiesce)
    auto AL = Kokkos::ALL;
    Kokkos::deep_copy(Kokkos::subview(iw, AL, VET_IW_EN, AL, AL, AL), cln_ien);
  }
  if (vgd_on) {
    vgd_tex.fence();
    vgd_tabh.alpha = -9.0;
    // the halo caches (vgd_hle, vgd_hxe, vgd_htag) have checkpointed keys but arrays
    // remade in place: drop every record, the next sweep remakes them (same numbers)
    for (auto &x : vgd_hle) {x.gen = -1; x.alpha = -9.0; x.nofit = false;}
    for (auto &x : vgd_hxe) {x.gen = -1; x.alpha = -9.0; x.nofit = false;}
    vgd_shl_alpha = -3.0;   // the shell lists (vgd_shl) too
    for (int s = 0; s < 2; ++s) {vgd_htag[s][0] = -1;}
    // cubed-sphere compact lists (vgd_cscl): drop an entry the failed attempt rebuilt
    // (LRU eviction), else the restored key names the evicted set's arrays
    for (int c = 0; c < vgd_csncl; ++c) {
      if (g_vgd_csgen[c] != g_vgd_csgen_save[c]) {
        vgd_cscl[c].alpha = -9.0;
        vgd_cscl[c].use = 0;
      }
    }
    // the two read masks may hold other sets than the restored handles say: every
    // cached set remakes its mask at its next use (ScCsCompact)
    for (auto &e : vgd_cscl) {e.msk = decltype(e.msk)();}
    // a failed attempt may have left the tables on the next rotation set: remake those
    // of the restored angle (ScTabCompute: same numbers)
    if (vgd_alpha >= 0.0 && g_vgd_tab_alpha != vgd_alpha) {
      if (global_variable::my_rank == 0) {
        std::cout << "<rad_vet> dt_retry: vet_gd tables back from angle "
                  << g_vgd_tab_alpha << " to the restored " << vgd_alpha << std::endl;
      }
      ScTables(vgd_alpha);
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::DbgSums
//! \brief dbg_rst_sums (diagnostic): hashes of the cross-step state, the same in a
//! straight run and its restart at the same point when the state is: per array the sum
//! over elements of a mix of the value's bits and its global position (MeshBlock gid,
//! not the rank's slot), all ranks; the time-dependent rays by absolute shell, their -1
//! (unswept) entries skipped, so another TD base or slot layout hashes the same

namespace {
KOKKOS_INLINE_FUNCTION std::uint64_t DbgMix(std::uint64_t x) {
  x += 0x9E3779B97F4A7C15ULL;
  x = (x ^ (x >> 30))*0xBF58476D1CE4E5B9ULL;
  x = (x ^ (x >> 27))*0x94D049BB133111EBULL;
  return x ^ (x >> 31);
}
KOKKOS_INLINE_FUNCTION std::uint64_t DbgBits(const double v) {
  std::uint64_t u;
  memcpy(&u, &v, sizeof(u));
  return u;
}
KOKKOS_INLINE_FUNCTION std::uint64_t DbgBits(const float v) {
  std::uint32_t u;
  memcpy(&u, &v, sizeof(u));
  return u;
}
}  // namespace

// caltech 09i229 build fix: nvcc forbids an extended lambda inside a generic lambda,
// so the two reductions of DbgSums live in named function templates (same arithmetic
// as 44e8b9ab1).
namespace dbgrst {
template <typename V>
std::uint64_t CellHash(const V &a, const int g0, int64_t &nt) {
  auto a_ = a;
  const int64_t e1 = a.extent(1), e2 = a.extent(2), e3 = a.extent(3), e4 = a.extent(4);
  nt = static_cast<int64_t>(a.extent(0))*e1*e2*e3*e4;
  std::uint64_t h = 0;
  Kokkos::parallel_reduce("vet_dbgsum", Kokkos::RangePolicy<>(DevExeSpace(), 0, nt),
  KOKKOS_LAMBDA(const int64_t t, std::uint64_t &s) {
    const int i = t % e4, j = (t/e4) % e3, k = (t/(e4*e3)) % e2;
    const int n = (t/(e4*e3*e2)) % e1, m = t/(e4*e3*e2*e1);
    const std::uint64_t p = ((((static_cast<std::uint64_t>(m + g0)*e1 + n)*e2 + k)*e3 +
                              j)*e4 + i);
    s += DbgMix(DbgBits(a_(m,n,k,j,i)) ^ DbgMix(p));
  }, Kokkos::Sum<std::uint64_t>(h));
  return h;
}
template <typename V, typename TM>
std::uint64_t RayHash(const V &a, const TM &tm_in, const int nmb, const int b0,
                      const int g0, double &c) {
  auto a_ = a;
  auto tm = tm_in;
  const int64_t e1 = a.extent(1), e2 = a.extent(2), e3 = a.extent(3), e4 = a.extent(4);
  const int64_t nt = static_cast<int64_t>(nmb)*e1*e2*e3*e4;
  std::uint64_t h = 0;
  c = 0.0;
  Kokkos::parallel_reduce("vet_dbgsumr", Kokkos::RangePolicy<>(DevExeSpace(), 0, nt),
  KOKKOS_LAMBDA(const int64_t t, std::uint64_t &s, double &cc) {
    const int d = t % e4, k = (t/e4) % e3, j = (t/(e4*e3)) % e2;
    const int i = (t/(e4*e3*e2)) % e1, m = t/(e4*e3*e2*e1);
    const int sl = tm(m);
    if (sl < 0) return;
    const auto v = a_(sl,i,j,k,d);
    if (v == -1.0) return;
    const std::uint64_t p = ((((static_cast<std::uint64_t>(m + g0)*4096 + i + b0)*e2 +
                              j)*e3 + k)*e4 + d);
    s += DbgMix(DbgBits(v) ^ DbgMix(p));
    cc += 1.0;
  }, Kokkos::Sum<std::uint64_t>(h), Kokkos::Sum<double>(c));
  return h;
}
}  // namespace dbgrst

void RadiationVet::DbgSums(const char *where) {
  Mesh *pm = pmy_pack->pmesh;
  if (cln_dbgsum < 0 || pm->ncycle < cln_dbgsum || pm->ncycle > cln_dbgsum + 3) return;
  Kokkos::fence();
  const int g0 = pmy_pack->gids;
  auto tell = [&](const char *name, std::uint64_t h, double n) {
#if MPI_PARALLEL_ENABLED
    unsigned long long hh = h;   // NOLINT(runtime/int)
    MPI_Allreduce(MPI_IN_PLACE, &hh, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
    h = hh;
    MPI_Allreduce(MPI_IN_PLACE, &n, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
#endif
    if (global_variable::my_rank == 0) {
      std::printf("FRDBG cycle %d %s %s %016llx n %.0f\n", pm->ncycle, where, name,
                  static_cast<unsigned long long>(h), n);   // NOLINT(runtime/int)
    }
  };
  // a cell-sized (m, n, k, j, i) array, every element
  auto cell = [&](const char *name, const auto &a) {
    if (!a.is_allocated() || a.span() == 0) {tell(name, 0, -1.0); return;}
    int64_t nt = 0;
    const std::uint64_t h = dbgrst::CellHash(a, g0, nt);
    tell(name, h, static_cast<double>(nt));
  };
  // the time-dependent rays (slot, shell - base, j, k, d): by gid and absolute shell
  auto rays = [&](const char *name, const auto &a) {
    if (vgd_trk) {cell(name, a); return;}   // (the tracks': one block of lines a rank)
    if (!a.is_allocated() || a.span() == 0 || !vgd_tdm.is_allocated()) {
      tell(name, 0, -1.0);
      return;
    }
    double c = 0.0;
    const std::uint64_t h = dbgrst::RayHash(a, vgd_tdm, pmy_pack->nmb_thispack, vgd_tdb0,
                                            g0, c);
    tell(name, h, c);
  };
  // per channel, whole and active cells only: iw, cln_s and the face memories
  auto chans = [&](const char *name, const auto &a) {
    if (!a.is_allocated() || a.span() == 0) return;
    auto &id = pm->mb_indcs;
    auto AL = Kokkos::ALL;
    char nm[64];
    for (int n = 0; n < a.extent_int(1); ++n) {
      std::snprintf(nm, sizeof(nm), "%s[%d]", name, n);
      cell(nm, Kokkos::subview(a, AL, std::make_pair(n, n + 1), AL, AL, AL));
      std::snprintf(nm, sizeof(nm), "%s[%d]a", name, n);
      cell(nm, Kokkos::subview(a, AL, std::make_pair(n, n + 1),
                               std::make_pair(id.ks, id.ke + 1),
                               std::make_pair(id.js, id.je + 1),
                               std::make_pair(id.is, id.ie + 1)));
    }
  };
  chans("iw", iw);
  chans("cln_s", cln_s);
  chans("fc1", cln_fc1.s);
  chans("fc2", cln_fc2.s);
  chans("fc3", cln_fc3.s);
  cell("rad_u0", u0);
  cell("iw", iw);
  cell("t2k1", t2k1);
  cell("t2pf1", t2pf1);
  cell("cln_s", cln_s);
  cell("cln_mn", cln_mn);
  cell("cln_mc", cln_mc);
  cell("cln_mo", cln_mo);
  cell("cln_rstd", cln_rstd);
  cell("fc1", cln_fc1.s);
  cell("fc2", cln_fc2.s);
  cell("fc3", cln_fc3.s);
  cell("vet_prev", vet_prev);
  cell("opac", opac);
  if (pmy_pack->phydro != nullptr) {
    cell("hyd_u0", pmy_pack->phydro->u0);
    cell("hyd_w0", pmy_pack->phydro->w0);
  }
  rays("I_n", vgd_tds);
  rays("I_nm1", vgd_tdo);
  {   // (ray_fvc's cross-build state: the rays' interior cells and the tile exit planes)
    auto &id = pm->mb_indcs;
    if (!vgd_trk && vgd_i.d.is_allocated() && vgd_i.d.span() > 0) {
      auto vi = vgd_i;
      const int nn = vgd_n, w = vgd_w, is = id.is;
      const int e1 = id.nx1, e2 = id.nx2, e3 = id.nx3;
      const int64_t nt = static_cast<int64_t>(pmy_pack->nmb_thispack)*nn*e3*e2*e1;
      std::uint64_t h = 0;
      Kokkos::parallel_reduce("vet_dbgsumi", Kokkos::RangePolicy<>(DevExeSpace(), 0, nt),
      KOKKOS_LAMBDA(const int64_t t, std::uint64_t &sh) {
        const int i = t % e1, j = (t/e1) % e2, k = (t/(e1*e2)) % e3;
        const int d = (t/(e1*e2*e3)) % nn, m = t/(static_cast<int64_t>(e1)*e2*e3*nn);
        const std::uint64_t p = ((((static_cast<std::uint64_t>(m + g0)*nn + d)*e3 + k)*e2 +
                                  j)*e1 + i);
        sh += DbgMix(DbgBits(vi(m,d,k + w,j + w,i + is)) ^ DbgMix(p));
      }, Kokkos::Sum<std::uint64_t>(h));
      tell("vgd_i", h, static_cast<double>(nt));
    }
    if (fvc_fr.is_allocated() && fvc_fr.span() > 0) {
      auto fr = fvc_fr;
      const int64_t nt = fvc_fr.extent(0);
      std::uint64_t h = 0;
      Kokkos::parallel_reduce("vet_dbgsumf", Kokkos::RangePolicy<>(DevExeSpace(), 0, nt),
      KOKKOS_LAMBDA(const int64_t t, std::uint64_t &sh) {
        sh += DbgMix(DbgBits(fr(t)) ^ DbgMix(static_cast<std::uint64_t>(t)));
      }, Kokkos::Sum<std::uint64_t>(h));
      tell("fvc_fr", h, static_cast<double>(nt));
    }
    if (fvc_rn.is_allocated() && fvc_rn.span() > 0) {
      const Real *rn = fvc_rn.data();
      const int64_t nt = fvc_rn.span();
      std::uint64_t h = 0;
      Kokkos::parallel_reduce("vet_dbgsumr", Kokkos::RangePolicy<>(DevExeSpace(), 0, nt),
      KOKKOS_LAMBDA(const int64_t t, std::uint64_t &sh) {
        sh += DbgMix(DbgBits(rn[t]) ^ DbgMix(static_cast<std::uint64_t>(t)));
      }, Kokkos::Sum<std::uint64_t>(h));
      tell("fvc_rn", h, static_cast<double>(nt));
    }
  }
  if (global_variable::my_rank == 0) {
    std::printf("FRDBG cycle %d %s scalars t %.17g dt %.17g tn %.17g tm %.17g hn %d "
                "hc %d "
                "cbe %d tdot %.17g tdoa %.17g tda %.17g tdook %d icut %d rcut %d "
                "tdb0 %d t2ok %d k1ok %d p2dt %.17g dtprev %.17g\n", pm->ncycle,
                where, pm->time, pm->dt, cln_tn, cln_tm, cln_have_n ? 1 : 0,
                cln_have_c ? 1 : 0, cln_cand_be ? 1 : 0, vgd_tdot, vgd_tdoa, vgd_tda,
                vgd_tdook ? 1 : 0, vray_icut, cln_rcut, vgd_tdb0,
                t2_ok ? 1 : 0, cln_k1ok ? 1 : 0, pred2_dt, t2_dtprev);
    std::fflush(stdout);
  }
}

}  // namespace radvet
