//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_restart.cpp
//! \brief restart records of the module and the dt_retry hooks.
//!
//!  called from: outputs/restart.cpp, pgen/pgen.cpp, driver/dt_retry.cpp,
//!  rad_vet_closure.cpp (DbgSums) and others
//!  calls into: rad_vet_fct.cpp (FluxMemoryRetry), rad_vet_closure_td.cpp (HrTdRedo),
//!  rad_vet_reference.cpp (FrefSlots)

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
#include "mesh/mesh_layers.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "utils/deep_copy_across.hpp"

namespace radvet {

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
//! (RstSlot order): kRstClos (cubed sphere: and the 9 of k-), then what the file being
//! read (Time2RstAccept) or written (Time2RstNch) holds of: face_in's slots (older files
//! only, no array takes them), cln_fin_ch, BathRows', cln_bth_ch, the faces' law's,
//! cln_sf_ch

int RadiationVet::RstNq() const {
  // (from the layout, not cln_s: a restart's reader counts channels before InitArrays)
  return kRstClos + (pmy_pack->pmesh->use_cubed_sphere ? 9 : 0) + cln_fin_ch +
         cln_bth_ch + cln_sf_ch;
}

// cln_s's slot of component n of a record (-1: not held)
int RadiationVet::RstCs(const int n) const {
  const bool cub = pmy_pack->pmesh->use_cubed_sphere;
  const int s = n - (RstNq() - cln_sf_ch), b = s + cln_bth_ch, q = b + cln_fin_ch;
  if (s >= 0) {return FiSlot(cub) + (cln_bth ? CLN_NBT : 0) + s;}
  if (b >= 0) {return cln_bth ? FiSlot(cub) + b : -1;}
  return (q >= 0) ? -1 : FileSlot(RstSlot(n), KpSlot(cub));
}

int RadiationVet::RstNfv() const {
  // the cubed sphere: 12 channels of zeros (the file's layout), then (and elsewhere only)
  // the time-dependent rays' channels (HrTdNch; the file's t2_ntd before a build)
  const int td = vgd_tds.is_allocated() ? HrTdNch() :
                 (RstCssc() ? t2_ntd : t2_nfv);
  return RstCssc() ? 12 + td : td;
}

//----------------------------------------------------------------------------------------
//! \fn RadiationVet::Time2Rst*
//! \brief the restart channels (version kVetRstVersion): K1 (VET_T2_NK), vet_prev
//! (VET_T2_NVET, vet_cart), then the solve's state

int RadiationVet::Time2RstNchWant() {
  return VET_T2_NK + ((vet_cart || (cln_loc && !sph_geom)) ? VET_T2_NVET : 0)
         + ((force_ref == VET_FREF_CLEAN) ? 4 : 0)   // the reference (clean: 3), set
         + (FrefLvlRst() ? 10 : 0)   // the reference (wb_level: 9), set
         + 2*RstNq() + 2   // extrap history
         + 6                     // the face memory d and its K1
         + cln_sd_ch             // the slip's change over the last step
         + RstNfv();                                    // the rays' intensities
}

bool RadiationVet::Time2RstAccept(const int nfile, const int ver, const int fl) {
  if (ver != kVetRstVersion) {
    RadVetFatal("restart: the file's clean block is of version " + std::to_string(ver) +
                ", this code reads " + std::to_string(kVetRstVersion) + " only (restart "
                "files of older codes are not supported: start fresh)");
  }
  // (the file's layout by its head's bits fl, restart.cpp: 64: its closure records hold
  // the CLN_NSF slots, as this code's do; files of the time when a key asked for them,
  // ray_lc_sf, tell it by that.  128: no slots of face_in; without it they are there
  // where the file's run had face_in = true.  512: its face fluxes are not made yet,
  // 1024: it says whether they are; both read with the faces, pgen.cpp)
  constexpr int kRstFin = 6;
  cln_sf_ch = ((fl & 64) || cln_sf_rst) ? CLN_NSF : 0;
  cln_fin_ch = (cln_fin_rst && !(fl & 128)) ? kRstFin : 0;
  cln_bth_ch = cln_bth_rst ? CLN_NBT : 0;
  cln_sd_ch = (fl & 256) ? 3 : 0;
  int nb = Time2RstNchWant() - RstNfv();
  // wb_level from a file of another force_reference (no reference channels): its first
  // step keeps the pgen's a_ref0, as a fresh start's
  if (fref_lvl && !RstCssc() && nfile == nb - 10) {
    fref_lvl_nofile = true;
    nb -= 10;
    if (global_variable::my_rank == 0) {
      std::cout << "<rad_vet> NOTE: force_reference = wb_level from a file without its "
                << "reference: the first step keeps the pgen's a_ref0" << std::endl;
    }
  }
  t2_nfv = nfile - nb;
  t2_ntd = 0;
  if (RstCssc()) {   // the rays' I^n: after the 12 zeros
    t2_ntd = std::max(t2_nfv - 12, 0);
    t2_nfv -= t2_ntd;
  }
  return (nfile == nb + t2_nfv + t2_ntd) && (t2_nfv >= 0);
}

int RadiationVet::Time2RstNch() {
  fref_lvl_nofile = false;   // (the writer: this run's layout)
  cln_fin_ch = 0;
  cln_sf_ch = CLN_NSF;
  cln_bth_ch = cln_bth ? CLN_NBT : 0;
  cln_sd_ch = (cln_slipd.size() > 0) ? 3 : 0;
  // the clean state (and K1 with cln_k1ok) is written in backward-Euler steps too;
  // restart.cpp stores t2_ok
  return Time2RstNchWant();
}

// a channel's bytes per value in the file: those of the arrays it comes from (the rays:
// not a file's channels held as Real before a build)
int RadiationVet::Time2RstBytes(const int ch) {
  const int nd = Time2RstNchWant() - RstNfv() - cln_sd_ch;
  if (ch >= nd && ch < nd + cln_sd_ch) {return static_cast<int>(sizeof(HalfReal));}
  const int nx = nd - 6 - 2 - 2*RstNq();
  if (ch >= nx && ch < nx + 2*RstNq()) {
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
  // (vet_prev's channels: zeros, the record's layout kept; no reader)
  if (vet_cart || (cln_loc && !sph_geom)) {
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
  // closure_form = extrap1: the ray moments at t^n and at the end of the step, then
  // t^n, that end time and the flags at i = 0..4, then iw's E^n, the E
  // of the last build that ClosureFill weights the extrapolate's fill by
  const int nq = RstNq();
  const bool have = (cln_mn.extent_int(0) >= m0 + nmb);
  auto a_ = a;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, ie = id.ie, js = id.js, je = id.je, ks = id.ks, ke = id.ke;
  for (int n = 0; n < 2*nq && have; ++n) {   // (ghosts and slots this mesh lacks: 0)
    auto mx = (n < nq) ? cln_mn : cln_mc;
    const int s = RstCs(n%nq), cc = c + n - w0;
    if (cc < 0 || cc >= nw) continue;
    if (cln_loc) {   // (closure = m1 | fld: no moments of rays, only scratch there)
      one(c + n, (n == nq + kRstLine) ? 1.0 : 0.0);
      continue;
    }
    if (n == nq + kRstLine && cln_lc.extent_int(0) >= m0 + nmb) {
      auto lc = cln_lc;   // (the last set's shares, ClosureTrend)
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
    // (layers: the finer cells' top faces, cln_edf, in the ghosts whose slots they are)
    const int e0 = s - CLN_FX;
    const int es = (e0 >= 0 && e0 < 4 && EdgeFaces()) ? EdgeSet(mx, false) : -1;
    if (es >= 0) {
      auto ef = cln_edf;
      auto ed = cln_edi;
      par_for("vet_t2_clnrse", DevExeSpace(), 0, nmb - 1, 0, id.nx3 - 1, 0, id.nx2 - 1,
      KOKKOS_LAMBDA(const int m, const int k, const int j) {
        const int e = ed(m+m0);
        if (e >= 0) a_(m,cc,k+ks,j+js,ie+1) = ef(es,e,e0,k,j);
      });
    }
  }
  const int cq = c + 2*nq - w0;
  const Real v0 = cln_tn, v1 = cln_tm, v2 = (have && cln_have_n) ? 1.0 : 0.0;
  const Real v3 = (have && cln_have_c) ? 1.0 : 0.0, v4 = cln_cand_be ? 1.0 : 0.0;
  const Real v6 = cln_slipdt;   // (5: 1, this file holds the line's shares)
  if (cq >= 0 && cq < nw) {
    par_for("vet_t2_clnrst", DevExeSpace(), 0, nmb - 1, 0, na3 - 1, 0, na2 - 1, 0,
            na1 - 1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      a_(m,cq,k,j,i) = (i == 0) ? v0 : ((i == 1) ? v1 : ((i == 2) ? v2 :
                       ((i == 3) ? v3 : ((i == 4) ? v4 : ((i == 5) ? 1.0 :
                       ((i == 6) ? v6 : 0.0))))));
    });
  }
  put(c + 2*nq + 1, 1, iw, VET_IW_EN);
  c += 2*nq + 2;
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
  if (cln_sd_ch > 0) {   // (the slip's change: its own cells' low faces and the last ones)
    auto &id = pmy_pack->pmesh->mb_indcs;
    const int is = id.is, ie = id.ie, js = id.js, je = id.je, ks = id.ks, ke = id.ke;
    const int j3 = (na2 > 1), k3 = (na3 > 1);
    auto a_ = a;
    auto sl = cln_slipd;
    for (int d = 0; d < 3; ++d) {
      const int cc = c + d - w0;
      if (cc < 0 || cc >= nw) continue;
      const int di = (d == 0), dj = (d == 1 && j3), dk = (d == 2 && k3);
      par_for("vet_t2_slipd", DevExeSpace(), 0, nmb - 1, 0, na3 - 1, 0, na2 - 1, 0,
              na1 - 1,
      KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
        const bool in = (i >= is && i <= ie + di && j >= js && j <= je + dj && k >= ks &&
                         k <= ke + dk);
        a_(m,cc,k,j,i) = in ? static_cast<Real>(sl(m+m0,d,k,j,i)) : 0.0;
      });
    }
    c += 3;
  }
  // last, the intensities the next build reads: the cubed sphere's 12 channels of
  // zeros, the rays' (RstFv), the time-dependent rays' I^n (HrTdRstTo), each the part
  // inside the window (restart.cpp streams windows)
  const int nr = RstNfv();
  const int ntd = vgd_tds.is_allocated() ? HrTdNch() : 0;
  const int nfh = (RstCssc() && nr > 0) ? 12 : 0;
  if (nfh > 0 && std::max(c, w0) < std::min(c + nfh, w1)) {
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
  if (RstCssc() && ch >= nfv0) {return;}   // (the 12 zeros)
  if (ch >= nfv0) {   // (on the host until the first build, LcTdInit)
    Time2RstLight(nmb, t2_nfv, w.extent_int(1), w.extent_int(2), w.extent_int(3));
    Kokkos::deep_copy(Kokkos::subview(vgd_tdrh, mb, ch - nfv0, AL, AL, AL), w);
    return;
  }
  if (ch < VET_T2_NK) {
    DeepCopyAcross(Kokkos::subview(t2k1, mb, ch, AL, AL, AL), w);
    return;
  }
  ch -= VET_T2_NK;
  if (vet_cart || (cln_loc && !sph_geom)) {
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
  const int nq = RstNq();
  if (ch < 2*nq) {
    auto &mx = (ch < nq) ? cln_mn : cln_mc;
    const int ns = NumClosureSlots(pmy_pack->pmesh->use_cubed_sphere, true) +
                   (cln_bth ? CLN_NBT : 0) + CLN_NSF;
    const int s = RstCs(ch%nq);
    auto &id = pmy_pack->pmesh->mb_indcs;
    const int is = id.is, js = id.js, ks = id.ks;
    if (mx.extent_int(0) != nmb) {
      RV_REALLOC(mx, nmb, ns, id.nx3, id.nx2, id.nx1);
    }
    const bool ls = ch == nq + kRstLine;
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
    // (layers: the finer cells' top faces, cln_edf, from the ghosts whose slots they are; a file
    // without them holds 0 there, no light at all: this set then has none)
    const int e0 = s - CLN_FX;
    const int es = (e0 >= 0 && e0 < 4 && EdgeFaces()) ? EdgeSet(mx, e0 == 0) : -1;
    if (es >= 0) {
      auto ef = cln_edf;
      auto ed = cln_edi;
      const int ie = id.ie, n3 = id.nx3, n2 = id.nx2;
      Real lit = 0.0;
      Kokkos::parallel_reduce("vet_t2_clnrde", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                              nmb*n3*n2),
      KOKKOS_LAMBDA(const int q, Real &x) {
        const int m = q/(n3*n2), k = (q/n2) % n3, j = q % n2, e = ed(m);
        if (e < 0) return;
        ef(es,e,e0,k,j) = t(m,k+ks,j+js,ie+1);
        x = fmax(x, fabs(t(m,k+ks,j+js,ie+1)));
      }, Kokkos::Max<Real>(lit));
      if (e0 == 1 && !(lit > 0.0)) {
        cln_edk[es] = nullptr;
        std::printf("<rad_vet> NOTE rank %d: the restart file holds no sums of the rays through "
                    "the finer cells' faces under a coarser layer: the first step takes the "
                    "coarser cells' there\n", global_variable::my_rank);
      }
    }
    return;
  }
  if (ch == 2*nq) {
    cln_tn = w(0,0,0,0);
    cln_tm = w(0,0,0,1);
    cln_have_n = (w(0,0,0,2) > 0.5);
    cln_have_c = (w(0,0,0,3) > 0.5);
    cln_cand_be = (w(0,0,0,4) > 0.5);
    cln_slipdt = (cln_sd_ch > 0) ? w(0,0,0,6) : 0.0;
    if (!(w(0,0,0,5) > 0.5)) {
      // (that channel of a file without them may hold an older code's other slot)
      if (cln_lc.size() > 0) Kokkos::deep_copy(DevExeSpace(), cln_lc, 1.0f);
      if (global_variable::my_rank == 0) {
        std::cout << "<rad_vet> NOTE the restart file holds no "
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
  if (ch < 6) {   // (InitArrays copies it to the face arrays)
    if (cln_rstd.extent_int(0) != nmb) {
      RV_REALLOC(cln_rstd, nmb, 6, w.extent_int(1), w.extent_int(2),
                      w.extent_int(3));
    }
    DeepCopyAcross(Kokkos::subview(cln_rstd, mb, ch, AL, AL, AL), w);
    return;
  }
  ch -= 6;
  if (ch < cln_sd_ch && cln_slipd.extent_int(0) >= nmb) {
    HostArray4D<HalfReal> f("slipd", nmb, w.extent_int(1), w.extent_int(2),
                            w.extent_int(3));
    for (size_t n = 0; n < f.size(); ++n) {f.data()[n] = w.data()[n];}
    DeepCopyAcross(Kokkos::subview(cln_slipd, mb, ch, AL, AL, AL), f);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::DtRetryQuiesce
//! \brief before the dt-retry checkpoint is taken: save the state a retry rewrites that
//! the checkpoint does not hold. No number moves.

void RadiationVet::DtRetryQuiesce() {
  FluxMemoryRetry(true);
  // iw's E^n (ClosureFill's weight; an attempt's stage-1 build rewrites it),
  // that channel only; DtRetryAfterRestore puts it back
  if (cln_ien.extent_int(0) != iw.extent_int(0)) {
    RV_REALLOC(cln_ien, iw.extent_int(0), iw.extent_int(2), iw.extent_int(3),
                    iw.extent_int(4));
  }
  Kokkos::deep_copy(cln_ien, Kokkos::subview(iw, Kokkos::ALL, VET_IW_EN, Kokkos::ALL,
                                             Kokkos::ALL, Kokkos::ALL));
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::DtRetryAfterRestore
//! \brief after the checkpoint is put back: what DtRetryQuiesce saved

void RadiationVet::DtRetryAfterRestore() {
  FluxMemoryRetry(false);
  HrTdRedo();
  if (cln_ien.is_allocated()) {   // (iw's E^n, DtRetryQuiesce)
    auto AL = Kokkos::ALL;
    Kokkos::deep_copy(Kokkos::subview(iw, AL, VET_IW_EN, AL, AL, AL), cln_ien);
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

// the two reductions of DbgSums (named function templates: nvcc forbids an extended
// lambda inside a generic lambda)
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
  cell("I_n", vgd_tds);   // (one block of lines a rank)
  cell("I_nm1", vgd_tdo);
  if (global_variable::my_rank == 0) {
    std::printf("FRDBG cycle %d %s scalars t %.17g dt %.17g tn %.17g tm %.17g hn %d "
                "hc %d "
                "cbe %d tdot %.17g tdook %d icut %d rcut %d "
                "t2ok %d k1ok %d p2dt %.17g dtprev %.17g\n", pm->ncycle,
                where, pm->time, pm->dt, cln_tn, cln_tm, cln_have_n ? 1 : 0,
                cln_have_c ? 1 : 0, cln_cand_be ? 1 : 0, vgd_tdot,
                vgd_tdook ? 1 : 0, vray_icut, cln_rcut,
                t2_ok ? 1 : 0, cln_k1ok ? 1 : 0, pred2_dt, t2_dtprev);
    std::fflush(stdout);
  }
}

}  // namespace radvet
