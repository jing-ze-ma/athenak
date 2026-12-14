//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_closure_ring.cpp
//! \brief ring: the closure of rotating direction sets, the ring of offsets of the older
//! sets and the mixture.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <memory>
#include <utility>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"

namespace radvet {


//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RingUnion
//! \brief ring, cubed-sphere sc rays: the direction union (cln_fvd) of sets b, b+1
//! (slots blk mod 2) with cross-fade weights 1 - s, s

void RadiationVet::RingUnion() {
  const int n = vgd_n;
  const int64_t b = cln_rbld;
  if (cln_fvd.extent_int(0) != 2*n) cln_fvd = DvceArray2D<Real>("cln_fvd", 2*n, 4);
  auto d_h = Kokkos::create_mirror_view(cln_fvd);
  for (int64_t blk = b; blk <= b + 1; ++blk) {
    const int q = static_cast<int>(blk & 1);
    const std::vector<double> d = ScRotate(RotAngleBlk(blk));
    const Real w = (blk > b) ? cln_rs : 1.0 - cln_rs;
    for (int e = 0; e < n; ++e) {
      for (int c = 0; c < 3; ++c) d_h(q*n+e,c) = d[4*e+c];
      d_h(q*n+e,3) = w*d[4*e+3];
    }
  }
  Kokkos::deep_copy(cln_fvd, d_h);
  cln_fvn = 2*n;
}

//----------------------------------------------------------------------------------------
//! \struct RingL
//! \brief ring: slot o's normalised moments of the swept sets

struct RingL {
  DvceArray5D<Real> rl, cs;
  Kokkos::Array<int, RING_NQ> fm;
  int nf, ol, ks, js, is, kb;
  DvceArray4D<Real> hb;   // slot ol's x1 bath sums (CLN_HB)
  // slot o's normalised moment n at interior cell (k,j,i); slot ol is read from cln_s
  KOKKOS_INLINE_FUNCTION
  Real operator()(const int m, const int o, const int n, const int k, const int j,
                  const int i) const {
    if (o == ol && n >= CLN_HB) return hb(m,k+ks,j+js,n-CLN_HB);
    if (o == ol) {
      const Real jr = cs(m,CLN_J,k+ks,j+js,i+is), ij = (jr > 1.0e-300) ? 1.0/jr : 0.0;
      return (CellMoment(n, kb) ? 1.0 : ij)*cs(m,n,k+ks,j+js,i+is);
    }
    return rl(m,((ol < 0) ? o*nf : 0)+fm[n],k,j,i);
  }
};

//----------------------------------------------------------------------------------------
//! \fn bool RingEma
//! \brief ring with vet_rotate_avg_ema: the raw moments q of (1 - s) A + s T in the
//! normalised fields and J. A = the current set with the EMA offsets (e = rr's first
//! nfr, its J entry r = J_avg/J_b); T = the next set with the EMA the coming boundary
//! makes of Delta: aw = max(1/N, a_ch, 1/(n + 1)), r' = (1 - aw) r/R + aw,
//! e' = (1 - aw)(r/R)/r' (e - D), R = J_{b+1}/J_b; a_ch = pd's entry nfr, n = rr's entry
//! nfr + 2 (0: no history). Face sums mix linearly in raw moments, so a face and its
//! mirror face mix alike

KOKKOS_INLINE_FUNCTION
bool RingEma(const RingL &rl, const DvceArray5D<Real> &rr,
             const DvceArray5D<Real> &pd, const Kokkos::Array<int, RING_NQ> &fr,
             const int nfr, const int qn, const Real s, const Real a0, const Real jm,
             const int m, const int k, const int j, const int i, Real *q) {
  const Real jb = rl(m,0,CLN_J,k,j,i), jn = rl(m,qn,CLN_J,k,j,i);
  if (!(jb > 0.0)) return false;
  const Real nset = rr(m,nfr+2,k,j,i), r = rr(m,fr[int{CLN_J}],k,j,i);
  // (jn >= jm = 1e-3 E, RingDelta's gate: a denormal jn on a shadow's dark side gave
  // rq = Inf and fac = Inf/Inf = NaN)
  const bool hist = nset > 0.5 && r > 0.0, sh = hist && jn > 0.0 && jn >= jm;
  Real jt = jn, fac = 0.0;
  if (sh) {
    const Real aw = (a0 < 0.0) ? fmax(0.0, fmin(pd(m,nfr,k,j,i), 1.0)) :
                     fmax(fmax(a0, fmin(pd(m,nfr,k,j,i), 1.0)), 1.0/(nset + 1.0));
    const Real rq = r*jb/jn, r1 = (1.0 - aw)*rq + aw;
    fac = (1.0 - aw)*rq/r1;
    jt = jn*r1;
  }
  q[CLN_J] = (1.0 - s)*jb*(hist ? r : 1.0) + s*jt;
  for (int n = 0; n < RING_NQ; ++n) {
    if (n == CLN_J) continue;
    if (rl.fm[n] < 0) {q[n] = 0.0; continue;}
    const Real gb = rl(m,0,n,k,j,i), gn = rl(m,qn,n,k,j,i);
    if (fr[n] < 0) {   // not on the ring: the swept sets'
      q[n] = (1.0 - s)*(gb*jb) + s*(gn*jn);
      continue;
    }
    const Real e = rr(m,fr[n],k,j,i);
    const Real ga = gb + (hist ? e : 0.0), gt = sh ? gn + fac*(e - (gn - gb)) : gn;
    q[n] = CellMoment(n, rl.kb) ? ((1.0 - s)*ga + s*gt)*q[CLN_J]
                              : (1.0 - s)*ga*jb*(hist ? r : 1.0) + s*gt*jt;
  }
  return true;
}

//----------------------------------------------------------------------------------------
//! \fn int RadiationVet::RingFields
//! \brief ring: the fields the ring carries, fm[n] = slot or -1; returns their number.
//! Left out: fields cln_s lacks, the stress parts of the face sums and (cubed sphere)
//! CLN_G (mixed as 0). file: the restart layout, in the file's slot order (k+ at CLN_KP,
//! FileSlot); the x1 bath sums (RingHb: CLN_HB) last

int RadiationVet::RingFields(int *fm, const bool file) const {
  const bool cub = pmy_pack->pmesh->use_cubed_sphere;
  const int ns = NumClosureSlots(cub, true);   // the slots of cln_s
  const int kb = KpSlot(cub), nl = (ns > kb) ? ns - kb + CLN_KP : ns;   // the file's
  int nf = 0;
  for (int n = 0; n < RING_NQ; ++n) fm[n] = -1;
  for (int n = 0; n < CLN_NQ; ++n) {
    // (off the cubed sphere CLN_FH .. + 2 are k-^1, carried)
    const bool kx = !cub && n < CLN_KMX + 3;
    const bool fs = (n >= CLN_F2 && n < CLN_G && (n - CLN_F2)%4 != 0) ||   // stress
                    (n >= CLN_FH && n < CLN_F1 && (n - CLN_FH)%4 != 0 && !kx);  // parts
    const bool un = fs || (cub && (n == CLN_G || n == CLN_G + 1));
    const int t = FileSlot(n, kb);
    if (n < nl && !un && (file || t >= 0)) {
      const int f = nf++;
      if (t >= 0) fm[t] = f;
    }
  }
  for (int c = 0; c < 4 && RingHb(); ++c) fm[CLN_HB+c] = nf++;
  return nf;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RingShift
//! \brief ring: block b's first build shifts the ring by the pending Delta:
//! d_1 = -Delta, d_j -= Delta, r_j' = r_{j-1}/R, r_1' = 1/R

void RadiationVet::RingShift(const int64_t b) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  Kokkos::Array<int, RING_NQ> fm;
  const int nf = RingFields(fm.data());
  const Real tk = static_cast<Real>(b)*vgd_rot_dt;
  if (std::abs(cln_rpt - tk) > 1.0e-9*vgd_rot_dt) cln_roff_sum += 1.0;
  vra_gen += 1;
  auto rr = cln_rr;
  auto pd = cln_rpd;
  {
    // EMA update with the boundary's Delta and weight a_ch; no history or no Delta:
    // the current set alone
    const Real a0 = vra_ema_wb ? -1.0 : 1.0/vra_ema_n;   // < 0: a_ch alone
    par_for("cln_ring_eshift", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0,
            id.nx3 - 1, 0, id.nx2 - 1, 0, id.nx1 - 1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const int fj = fm[int{CLN_J}];
      const Real R = pd(m,fj,k,j,i), nset = rr(m,nf+2,k,j,i), r = rr(m,fj,k,j,i);
      rr(m,nf,k,j,i) = pd(m,nf+1,k,j,i);
      rr(m,nf+1,k,j,i) = pd(m,nf+2,k,j,i);
      if (!(R > 0.0) || !(nset > 0.5) || !(r > 0.0)) {
        for (int f = 0; f < nf; ++f) rr(m,f,k,j,i) = (f == fj) ? 1.0 : 0.0;
        rr(m,nf+2,k,j,i) = (R > 0.0) ? 1.0 : 0.0;
        return;
      }
      const Real aw = (a0 < 0.0) ? fmax(0.0, fmin(pd(m,nf,k,j,i), 1.0)) :
                      fmax(fmax(a0, fmin(pd(m,nf,k,j,i), 1.0)), 1.0/(nset + 1.0));
      const Real r1 = (1.0 - aw)*r/R + aw, fac = (1.0 - aw)*(r/R)/r1;
      for (int f = 0; f < nf; ++f) {
        rr(m,f,k,j,i) = (f == fj) ? r1 : fac*(rr(m,f,k,j,i) - pd(m,f,k,j,i));
      }
      rr(m,nf+2,k,j,i) = (aw >= 1.0) ? 1.0 : fmin(nset + 1.0, 1.0e9);
    });
  }
  cln_rok = true;
  cln_rb = b;
}

int64_t RadiationVet::RingBlk(const Real dt) const {
  const Real tau = (pmy_pack->pmesh->time + dt)/vgd_rot_dt;
  const int64_t b = static_cast<int64_t>(std::floor(tau));
  return (tau - static_cast<Real>(b) < 1.0e-9) ? b - 1 : b;   // as RingSets
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RingPreShift
//! \brief before the dt_retry checkpoint: with ring = live, cross-fade and
//! vet_gd_rotate_align every retry's build lies in one block, so a step starting on a
//! block boundary shifts the ring here and the checkpoint skips offsets and Delta
//! (cln_rfix). RingBlk: the block of a build at time + dt

void RadiationVet::RingPreShift() {
  const Real dt = pmy_pack->pmesh->dt;
  cln_rfix = cln_ring == 1 && vgd_rot_dt > 0.0 && dt < vgd_rot_dt &&
             RingBlk(dt) == RingBlk(1.0e-6*dt);   // any retry's dt
  if (cln_rfix && cln_rok && cln_rpb == cln_rb && RingBlk(dt) == cln_rb + 1) {
    RingShift(cln_rb + 1);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RingMoments
//! \brief ring: closure of the rotating sets, an EMA over the rotated sets with the
//! cross-fade, sweeping only the current set b and the next b+1 (RingEma): the EMA is
//! carried as offsets of the current set's normalised fields g = M/J and its J ratio.
//! The build closing block b (s = 1) gives Delta = M_{b+1} - M_b; block b+1's first
//! build shifts the ring (RingShift). Offsets are piecewise constant, so the closure
//! stays continuous in t. A fresh start fills the ring from the current and previous
//! set. Unrealisable mixtures fall back to (1 - s) M_b + s M_{b+1} (counted); linear in
//! the moments, so face sums stay single-valued and conservative

void RadiationVet::RingMoments() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke;
  const int nmb = pmy_pack->nmb_thispack, nk = RingK(), nr = nk - 1, ns = cln_rns;
  const int64_t b = cln_rbld;
  const Real s = cln_rs;
  const int c3 = ke - ks + 1, c2 = je - js + 1, c1 = ie - is + 1;
  // swept moments on interior cells: current set in cln_rl slot 0, next in slot 1; a
  // fill's older sets straight into cln_rr. fr: fields of offsets and Delta
  Kokkos::Array<int, RING_NQ> fm, fr;
  const int nf = RingFields(fm.data()), nfr = RingFields(fr.data());
  // sweep order: cubed-sphere sc rays the older sets by block, then b, b+1 by slot
  // blk mod 2, as FaceHalf folds them; elsewhere slot order (keeps the restart
  // bitwise). The last swept set stays in cln_s, ol its slot (-1: rl holds both)
  std::vector<int> ord(ns);
  for (int q = 0; q < ns; ++q) ord[q] = q;
  auto okey = [&](int u) {
    const int64_t bu = cln_fvblk[u];
    return (bu >= b) ? std::make_pair(int64_t{1}, bu & 1)
                     : std::make_pair(int64_t{0}, bu);
  };
  if (cln_cssc) {
    std::sort(ord.begin(), ord.end(), [&](int u, int v) {return okey(u) < okey(v);});
  }
  const int64_t pl = cln_fvblk[ord[ns - 1]] - (b - nk + 1);
  const int ol = (cln_ring != 1) ? -1 : ((pl == nr) ? 0 : ((pl == nk) ? 1 : -1));
  // over the extrap history's free set, cln_mc while it holds none, where it fits:
  // rewritten before every read, dead across a build
  const int nrl = ((ol < 0) ? 2 : 1)*nf;
  const std::size_t nrs = static_cast<std::size_t>(nmb)*nrl*c3*c2*c1;
  if (!cln_have_c && cln_mc.span() >= nrs) {
    cln_rl = DvceArray5D<Real>(cln_mc.data(), nmb, nrl, c3, c2, c1);
  } else if (cln_rl.extent_int(0) != nmb || cln_rl.extent_int(1) != nrl) {
    Kokkos::realloc(cln_rl, nmb, nrl, c3, c2, c1);
  }
  if (cln_rr.extent_int(0) != nmb) {   // else a restart has read them
    vra_gen += 1;   // cln_rr's writers: the dt_retry checkpoint skips a clean copy
    Kokkos::realloc(cln_rr, nmb, RingNr(nfr), c3, c2, c1);
    Kokkos::realloc(cln_rpd, nmb, RingNd(nfr), c3, c2, c1);
    cln_rok = false;
  }
  // the EMA: rr = offsets, aux J and D11 (last boundary), set count n; pd also a_ch and
  // the next set's J and D11
  const Real a0 = vra_ema_wb ? -1.0 : 1.0/vra_ema_n, eps = kEmaEps;
  std::vector<int> slot(nk + 2, -1);   // slot of block b - nk + 1 + p
  for (int q = 0; q < ns; ++q) {
    const int64_t p = cln_fvblk[q] - (b - nk + 1);
    if (p >= 0 && p <= nk) slot[p] = q;
  }
  bool full = true;
  for (int p = 0; p < nr; ++p) full = full && slot[p] >= 0;
  const bool shift = cln_rok && b == cln_rb + 1 && cln_rpb == cln_rb;
  const bool fill = (!cln_rok || b != cln_rb) && !shift && full;
  // the pending Delta is read again only after this build has rewritten it
  cln_rpfree = cln_ring == 1 && slot[nk] >= 0 && !shift;
  // moments of each swept set (ray_min tested on the mixture); cubed-sphere sc rays: the
  // union's directions first
  if (cln_cssc) RingUnion();
  auto dfull = cln_fvd;
  bool fh0 = true;
  const Real ray_min = cln_raymin;
  cln_raymin = 0.0;
  // J ratios only where both sets' J >= 1e-3 E, so a source hole's J ~ 1e-200 gives no
  // huge ratio (a guard of the ratio, not the closure's switch: fixed, also with
  // closure_ray_min = 0)
  const Real jmin = 1.0e-3;
  auto iwr = iw;
  auto cs = cln_s;
  const int kb = KpSlot(pmy_pack->pmesh->use_cubed_sphere);
  const bool hbo = RingHb();
  if (hbo) Kokkos::realloc(cln_rhb, nmb, u0.extent_int(2), u0.extent_int(3), 4);
  const RingL rl{cln_rl, cln_s, fm, nf, ol, ks, js, is, kb, cln_rhb};
  auto hb = cln_rhb;
  auto rr = cln_rr;
  // ring_fuse: sweep the live sets b, b+1 in one fused ScSweep (vgd_xff_now; own tables
  // and intensities each); the loop below then takes each set's moments
  const bool fuse = vgd_on && cln_rfuse && !cln_scmem && ns == 2 && !fill && ScXffOk();
  // the cut below the sets' shared slabs (ScRagThick): the same cut on every rank
  const bool low = vgd_rag_cut > vray_icut;
  if (vgd_on && cln_rfuse && !fuse && ns == 2 && !fill) {
    vgd_xff_nfb += 1.0;
    if (low && !vgd_rag_said && global_variable::my_rank == 0) {
      std::cout << "<rad_vet> ring_fuse: the ray cut (shell " << vray_icut << ") is "
                << "below the shells whose slabs the two sets share (" << vgd_rag_cut
                << "): two sweeps per build while it does; a restart shares fewer shells"
                << std::endl;
    }
    vgd_rag_said = vgd_rag_said || low;
  }
  if (vgd_on && cln_rfuse && !fuse && !low && ns == 2 && !fill && !cln_rfuse_said &&
      global_variable::my_rank == 0) {
    std::cout << "<rad_vet> ring_fuse: not taken (needs the sc rays, no "
              << "reflecting top and a fused-sweep configuration, ScXffOk): two "
              << "sweeps per build" << std::endl;
    cln_rfuse_said = true;
  }
  // I^n's shells once the cut is known, as ScSweepPost
  auto tdbase = [this]() {
    vgd_tds.is_allocated() ? HrTdBase() : HrTdInit();
  };
  if (fuse) {
    const int qa = (cln_fvblk[0] < cln_fvblk[1]) ? 0 : 1, qb = 1 - qa;
    ScCutSet();
    tdbase();
    ScXfTables(cln_fvkey[qb]);
    vgd_xff_prep = true;
    ScSweep();
    ScXfTables(cln_fvkey[qa]);
    ScSweep();
    vgd_xff_prep = false;
    vgd_xff_now = true;
    ScSweep();
    vgd_xff_now = false;
    vgd_xff_n += 1.0;   // fused build count
  }
  for (int qo = 0; qo < ns; ++qo) {
    const int q = ord[qo];
    const int64_t p = cln_fvblk[q] - (b - nk + 1);
    const bool older = (p >= 0 && p < nr);
    const bool keep = (older && fill) || p == nr || p == nk;
    if (older && fill) vra_gen += 1;
    {
      cln_fvd = cln_fvdm[q];
      // set q swept alone (its tables, its own weights)
      cln_rqm = static_cast<int>(cln_fvblk[q] & 1);
      ScXfTables(cln_fvkey[q]);
      ScCutSet();
      if (!fuse) tdbase();
      if (!fuse) ScSweepX1();
      if (p == nr) HrTdKeep();   // the current set's I^n
      if (cln_scmem) ScTopCopy();
      ClosureFromSc();
      // Cartesian slab: the face sums are made in the sweep
      if (vgd_slab != 1 || cln_cssc) RayFaceSums();
      if (hbo) ScHalfSumOf(cln_fvdm[q], hb, true);   // the set's own x1 bath sums
      if (cln_cssc && (p == nr || p == nk)) {
        FaceHalf(dfull, cln_rqm*vgd_n, fh0, 0);
        fh0 = false;
      }
    }
    const int sl = (p == nk) ? 1 : 0;   // the slot of a live set
    if (!keep || (!older && sl == ol)) continue;
    const int o = static_cast<int>(older ? (nr - 1 - p)*nfr : ((ol < 0) ? sl*nf : 0));
    auto ra = older ? rr : cln_rl;
    const auto fa = older ? fr : fm;
    par_for("cln_ring_raw", DevExeSpace(), 0, nmb - 1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const Real jr = cs(m,CLN_J,k,j,i), ij = (jr > 1.0e-300) ? 1.0/jr : 0.0;
      for (int n = 0; n < RING_NQ; ++n) {
        if (fa[n] < 0) continue;
        ra(m,o+fa[n],k-ks,j-js,i-is) = (n >= CLN_HB) ? hb(m,k,j,n-CLN_HB) :
                                       (CellMoment(n, kb) ? 1.0 : ij)*cs(m,n,k,j,i);
      }
    });
  }
  if (vgd_on || vgd_slab == 1) ScPost();
  cln_rpfree = false;
  cln_fvd = dfull;
  cln_raymin = ray_min;
  // jump: the next set only at the build that closes the block; its weight is s = 0
  const int qb = 0, qn = (slot[nk] >= 0) ? 1 : 0;
  auto pd = cln_rpd;
  if (!cln_rok || b != cln_rb) {
    const bool f0 = !cln_insteady;   // f0: fill outside the steady start
    if (shift) {
      RingShift(b);
    } else if (full) {
      // EMA init: J-weighted equal mix of the current and previous set, aux := current.
      // f0: the current set alone, count 1; a restart with converged EMA history
      // (cln_rhist): count N, no warm-up
      const Real n0 = cln_rhist ? vra_ema_n : 1.0;
      cln_rhist = false;
      par_for("cln_ring_einit", DevExeSpace(), 0, nmb - 1, ks, ke, js, je, is, ie,
      KOKKOS_LAMBDA(const int m, const int k0, const int j0, const int i0) {
        const int k = k0 - ks, j = j0 - js, i = i0 - is;
        const Real jb = rl(m,qb,CLN_J,k,j,i), jp = rr(m,fr[int{CLN_J}],k,j,i);
        const Real jm = jmin*iwr(m,VET_IW_EN,k0,j0,i0);
        const bool v = !f0 && jb > 0.0 && jb >= jm && jp > 0.0 && jp >= jm;
        const Real ws = v ? jp/jb : 1.0;
        for (int n = 0; n < RING_NQ; ++n) {
          const int f = fr[n];
          if (f < 0) continue;
          rr(m,f,k,j,i) = (n == CLN_J) ? (v ? 0.5*(1.0 + ws) : 1.0) :
                          (v ? ws*(rr(m,f,k,j,i) - rl(m,qb,n,k,j,i))/(1.0 + ws) : 0.0);
        }
        rr(m,nfr,k,j,i) = jb;
        rr(m,nfr+1,k,j,i) = rl(m,qb,CLN_D11,k,j,i);
        rr(m,nfr+2,k,j,i) = v ? fmax(2.0, n0) : ((f0 && jb > 0.0 && jb >= jm) ? n0 : 0.0);
      });
    } else {
      // a boundary missed: this build takes the swept sets, the next one the union
      cln_roff_sum += 1.0;
      cln_rok = false;
      cln_rjump = true;   // the mixture jumps: the next set is no line base
    }
    if (shift || full) {
      cln_rok = true;
      cln_rb = b;
    }
  }
  // the pending Delta of this build
  if (slot[nk] >= 0) {
    par_for("cln_ring_delta", DevExeSpace(), 0, nmb - 1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k0, const int j0, const int i0) {
      const int k = k0 - ks, j = j0 - js, i = i0 - is;
      const Real jb = rl(m,qb,CLN_J,k,j,i), jn = rl(m,qn,CLN_J,k,j,i);
      const Real jm = jmin*iwr(m,VET_IW_EN,k0,j0,i0);
      for (int n = 0; n < RING_NQ; ++n) {
        if (fr[n] < 0) continue;
        pd(m,fr[n],k,j,i) = (n != CLN_J) ? rl(m,qn,n,k,j,i) - rl(m,qb,n,k,j,i) :
                                ((jb > 0.0 && jb >= jm && jn >= jm) ? jn/jb : -1.0);
      }
      // EMA change weight a_ch from c = max |ln J_b/J_aux|, |D11_b - D11_aux|; the next
      // set's J and D11 for the aux
      Real ach = -1.0;
      if (eps > 0.0) {
        const Real jo = rr(m,nfr,k,j,i);
        Real c = (jb > 0.0 && jo > 0.0) ? fabs(log(jb/jo)) : 1.0e30;
        c = fmax(c, fabs(rl(m,qb,CLN_D11,k,j,i) - rr(m,nfr+1,k,j,i)));
        ach = fmin(1.0, c/eps);
      }
      pd(m,nfr,k,j,i) = ach;
      pd(m,nfr+1,k,j,i) = jn;
      pd(m,nfr+2,k,j,i) = rl(m,qn,CLN_D11,k,j,i);
    });
    cln_rpb = b;
    cln_rpt = (static_cast<Real>(b) + s)*vgd_rot_dt;
  }
  // the mixture
  const bool ring = cln_rok;
  auto iw_ = iw;
  auto valid = cln_v;
  SolveArgs x = MakeArgs();
  const bool hk = cs.extent_int(1) > CLN_KMC;   // cs: k+- checked too
  auto hin = vgd_hin;
  int nguard = 0;
  const int ni = ie - is + 1, nj = je - js + 1, nkk = ke - ks + 1;
  Kokkos::parallel_reduce("cln_ring_mix",
                          Kokkos::RangePolicy<DevExeSpace>(0, nmb*nkk*nj*ni),
  KOKKOS_LAMBDA(const int t, int &ng) {
    const int i = is + t%ni;
    const int j = js + (t/ni)%nj;
    const int k = ks + (t/(ni*nj))%nkk;
    const int m = t/(ni*nj*nkk);
    // the swept sets' raw moments M = g J of slot o; fields the ring does not carry: 0
    const int kr = k - ks, jr = j - js, ir = i - is;
    auto raw = [&](const int o, const int n) {
      const Real jo = rl(m,o,CLN_J,kr,jr,ir);
      return (n == CLN_J) ? jo : ((fm[n] < 0) ? 0.0 : rl(m,o,n,kr,jr,ir)*jo);
    };
    Real q[RING_NQ];
    const Real jme = 1.0e-3*iw_(m,VET_IW_EN,k,j,i);   // (RingDelta's jmin E)
    const bool mix = ring && RingEma(rl, rr, pd, fr, nfr, qn, s, a0, jme, m, kr, jr, ir,
                                     q);
    if (!mix) {
      for (int n = 0; n < RING_NQ; ++n) q[n] = (1.0 - s)*raw(0, n) + s*raw(qn, n);
    }
    if (mix && !(q[CLN_J] > 0.0 && Realizable(x, q, m, k, j, i, hk))) {
      if ((1.0 - s)*raw(0, CLN_J) + s*raw(qn, CLN_J) > 0.0) ++ng;
      for (int n = 0; n < RING_NQ; ++n) {
        if (!x.cub || CellMoment(n)) q[n] = (1.0 - s)*raw(0, n) + s*raw(qn, n);
      }
    }
    // an x1 end's bath sums: the mixture's own (no rays: the current set's)
    for (int t = 0; t < 2 && hbo; ++t) {
      if (i != (t ? ie : is)) continue;
      for (int c = 0; c < 4; ++c) {
        hin(m,k,j,4*t+c) = (q[CLN_J] > 1.0e-300) ? q[CLN_HB+c]/q[CLN_J] :
                                                rl(m,0,CLN_HB+c,kr,jr,ir);
      }
    }
    StoreMoments(cs, valid, q, m, k, j, i, kb, CLN_NQ, iw_(m,VET_IW_EN,k,j,i), ray_min);
  }, Kokkos::Sum<int>(nguard));
  cln_rguard_sum += GlobalReduce(nguard, false);
  cln_rl = DvceArray5D<Real>();   // build scratch: freed, every build writes it first
  cln_rhb = DvceArray4D<Real>();
  if (cln_cssc) cln_fvi = DvceArray5D<Real>();   // and so cln_fvi
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RingSets
//! \brief the swept directions (cln_fvd, cln_fvn) for the closure at time tc: the union
//! of the rotating sets, the set weights folded into the quadrature weights (moments are
//! weighted means: single-valued, conservative, realisable): the current set b and the
//! next b+1, weights 1 - s and s, s the fraction of block b passed (the ring's fill: b-1
//! and b, then b+1). Slot blk mod the set count; a function of t

void RadiationVet::RingSets(const Real tc, const int cyc) {
  const int n = vgd_n;
  const Mesh *pm = pmy_pack->pmesh;
  const int nk = vra_on ? RingK() : 1;
  const bool xf = vgd_xf;
  int64_t b = RotBlock(cyc);
  Real s = 0.0;
  if (vgd_rot_dt > 0.0) {
    // without the cross-fade the block of the step's midpoint, as RotBlock
    const Real dt = (pm->dt < vgd_rot_dt) ? pm->dt : 0.0;
    const Real tau = (tc - (xf ? 0.0 : 0.5*dt))/vgd_rot_dt;
    b = static_cast<int64_t>(std::floor(tau));
    if (xf) s = tau - static_cast<Real>(b);
    // ring = live: a build on a block boundary closes the block (s = 1)
    if (cln_ring == 1 && s < 1.0e-9) {
      b -= 1;
      s = 1.0;
    }
  }
  // ring with its history: the current set and the next one, (1 - s) and s
  const bool two = cln_ring && cln_rok;
  const int nx = xf ? 1 : 0;
  const int ns = (two ? 1 : nk) + nx;
  // the sets' tables by their own count: RingUnion resets cln_fvn to two sets
  if (cln_fvn != ns*n || static_cast<int>(cln_fvkey.size()) != ns) {
    cln_fvn = ns*n;
    cln_fvd = DvceArray2D<Real>("cln_fvd", ns*n, 4);
    cln_fvkey.assign(ns, std::numeric_limits<Real>::quiet_NaN());
    cln_fvblk.assign(ns, 0);
    if (cln_ring) {
      // never shrunk or moved: the dt_retry checkpoint holds its elements' addresses,
      // made at the first save; a set count above ns is unused, cln_fvblk has ns
      cln_fvdm.reserve(RingK() + 1);
      if (static_cast<int>(cln_fvdm.size()) < ns) cln_fvdm.resize(ns);
      for (int q = 0; q < ns; ++q) cln_fvdm[q] = DvceArray2D<Real>("cln_fvdm", ns*n, 4);
    }
  }
  auto d_h = Kokkos::create_mirror_view(cln_fvd);
  for (int64_t blk = (two ? b : b - nk + 1); blk <= b + nx; ++blk) {
    const int q = static_cast<int>(((blk % ns) + ns) % ns);
    // Cartesian slab: the turn of the ray set about x1
    const Real key = (vgd_slab == 1) ? ScSlabKey(blk) : RotAngleBlk(blk);
    Real w = ((xf && blk == b - nk + 1) ? 1.0 - s : ((blk > b) ? s : 1.0))/nk;
    if (two) w = (blk > b) ? s : 1.0 - s;
    const std::vector<double> d = ScRotate(key);
    for (int e = 0; e < n; ++e) {
      for (int c = 0; c < 3; ++c) d_h(q*n+e,c) = d[4*e+c];
      d_h(q*n+e,3) = w*d[4*e+3];
    }
    cln_fvkey[q] = key;
    cln_fvblk[q] = blk;
  }
  Kokkos::deep_copy(cln_fvd, d_h);
  if (cln_ring) {
    // the directions of each slot alone, with the set's own weights
    for (int q = 0; q < ns; ++q) {
      auto m_h = Kokkos::create_mirror_view(cln_fvdm[q]);
      const std::vector<double> d = ScRotate(cln_fvkey[q]);
      for (int e = 0; e < ns*n; ++e) {
        for (int c = 0; c < 3; ++c) m_h(e,c) = d_h(e,c);
        m_h(e,3) = (e/n == q) ? d[4*(e%n)+3] : 0.0;
      }
      Kokkos::deep_copy(cln_fvdm[q], m_h);
    }
    cln_rns = ns;
    cln_rs = s;
    cln_rbld = b;
  }
}

}  // namespace radvet
