//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_sph_sweep_shell.inc
//! \brief the shell sweep of RadiationVet::ScSweep, one instance per translation unit
//! (sc_sph_sweep.cpp, sc_sph_sweep_slab.cpp, sc_sph_sweep_fs.cpp):
//! VET_VGD_SWEEP_SLAB 0 (ScSweepSp: spherical polar) and 1 (ScSweepSlab: the Cartesian
//! slab, ScSlabSelect), so either kernel holds only its own geometry and captures;
//! VET_VGD_SWEEP_FS 1 (ScSweepSpFs): spherical polar with the closure_consistency face
//! sums made in the sweep (ScSpFaceSum).  Needs VET_VGD_SWEEP_NAME, VET_VGD_SWEEP_SLAB
//! and VET_VGD_SWEEP_FS.

void RadiationVet::VET_VGD_SWEEP_NAME() {
  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  const int is = indcs.is, ie = indcs.ie;
  // band index space of vgd_i / vgd_cs / the tables: active cells at [wb, wb + nx)
  const int wb = vgd_w;
  const int js = wb, je = wb + indcs.nx2 - 1;
  const int ks = wb, ke = wb + indcs.nx3 - 1;
  const int n1 = indcs.nx1;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  const int n = vgd_n;
  const int lcut = vgd_scut;
  auto cs_ = vgd_cs;
  auto vi_ = vgd_i;
  // (hrflux_rays_td: q = 1/(c dt) (0: steady), I^n tds_; BDF2: I^{n-1} tdp_, weights tdw_,
  // blends counted in tdl_)
  const Real tdq_ = vgd_tdq;
  auto tds_ = vgd_tds;
  auto tdp_ = vgd_tdp;
  const int tdb_ = indcs.is + vgd_tdb0;
  const Real tdw_[3] = {vgd_tdw[0], vgd_tdw[1], vgd_tdw[2]};
  auto tdl_ = vgd_tdl;
  const CscK csc_ = csc_k;   // <rad_vet>/csc (rays/sc_csc.hpp): off in closure sweeps
  const bool cu_ = ScMarkRule() != 0;   // (the read marks: both sweeps' reads)
  auto dir_ = vgd_dir;
  auto cnt_ = vray_cnt;
  auto mr_ = vgd_mrt;
  auto x1f_ = vgd_x1f;
  auto lcv_ = vgd_lcv;   // (each block's first swept shell, ScCutSet)
  auto fi_ = vgd_x1fi;   // (the finer sides of 1:2 x1 interfaces)
  // outside the block: on-rank neighbours are read from their interior (re-indexed at
  // a wall), remote ones from the band filled per shell by ScHalo (vgd_raw: owner or
  // band, re-indexed at the read)
  auto hl_ = vgd_hloc;
  const bool raw_ = vgd_raw;
  auto own_ = vgd_own;
  auto wl_ = vgd_wall;
  auto mp_ = vgd_map;
  const int nx2b = indcs.nx2, nx3b = indcs.nx3;
  const bool wint = vgd_wint;
  auto m3_ = vgd_m3;
  auto w3_ = vgd_w3;
  // the wall kernel (bodym) for mirror, vacuum and extrap theta walls
  const bool thm = vgd_thmir || (vgd_thvac > 0) ||
                   (VET_VGD_SWEEP_SLAB && (vet_x2open || vet_x3open));
  const bool bfc = vet_bc_face;   // vet_bc_diff = face
  // (the mesh's inner face, no ray cut: vray_icut, several levels' lcut is a level's)
  const bool imir = (ibc_x1min == VET_IBC_REFLECT) && vray_icut == 0 &&
                    (!VET_VGD_SWEEP_SLAB || vet_bc_mirror);
  constexpr bool spl = true;   // (the segment rule: split, emission and jump terms)
  constexpr int spe = 3;
  constexpr int vim = 3;   // (corner at a material edge, log elsewhere)
  // inner emission at the physical inner face (icut = 0): black sphere of flux F_in
  // (vet_bc_inner, VetBcEmit: emit, or auto at a Marshak face)
  const bool emi = VetBcEmit() && (vray_icut == 0) && ibc_x1min != VET_IBC_REFLECT;
  const Real iemit = VetBathLo();
  // top bath (vet_bc_bath, Marshak outer x1, implicit_ebath_x1max != 0): carried by the
  // top shell's inward rays, attenuated from the top face (as vet_sc)
  const bool tbh = vgd_tbath && (ibc_x1max == VET_IBC_MARSHAK) && (iebath_x1max != 0.0);
  const Real itop = tbh ? iebath_x1max : 0.0;
  const Real mt0 = pm->mesh_size.x2min, mtl = pm->mesh_size.x2max - mt0;
  auto cx1v = VET_VGD_SWEEP_SLAB ? vgd_sx1v : pmy_pack->pcoord->x1v;
  auto cx1f = VET_VGD_SWEEP_SLAB ? vgd_sx1f : pmy_pack->pcoord->xx1f;
  auto &mbsize = pmy_pack->pmb->mb_size;
  const ScLG lg_ = vgd_lg;
  const int jlo = 0, jhi = je + wb - 1;
  const int klo = 0, khi = ke + wb - 1;
  const Real twopi = 2.0*M_PI;
  // stretched theta / full sphere (sph2.inc): pol_ 2 = vet_gd_band_global (cell-window
  // clamp), 1 = block band
  const bool sth_ = vgd_sth;
  const int pol_ = vgd_pol ? (vgd_gband ? 2 : 1) : 0;
  const bool gphb_ = vgd_gband; auto phcb_ = vgd_phc; const int gpwb_ = vgd_w;
  auto thn_ = vgd_thn;
  auto hp_ = vgd_hpol;
  auto wsd_ = vgd_wsd;
  const int c2w_ = indcs.nx2 + 2*wb;
  const int xr_ = vgd_xr;   // reads beyond the 2x2 stencil (rad_vet.hpp)
  // Cartesian slab (ScSlabSelect, VET_VGD_SWEEP_SLAB): x1 plays r, constant foot offsets
  // per direction
  const int slbc_ = VET_VGD_SWEEP_SLAB ? ((indcs.nx3 > 1) ? 2 : 1) : 0;   // (ScCand)
#if VET_VGD_SWEEP_SLAB
  // x1 periodic: the pass's entry (ScSweepX1)
  const int x1p_ = vgd_x1p;
  const bool x1si_ = vet_x1src, x1m_ = (vgd_nb1 > 1);
  auto x1hw_ = vgd_x1hw;
  // boundary beams (ImplBeamInit) of the inner face
  auto bmi_ = ibm_i;
  const int bmn_ = ibm_nr;
  const Kokkos::Array<int, 4> bmr_ = {ibm_ray[0], ibm_ray[1], ibm_ray[2], ibm_ray[3]};
  // closure_consistency: the face sums in the sweep (ScSlabFaceSum), per shell from the
  // rays' x1 scalars in vgd_rgs (two shells: the next shell's interior may run while a
  // shell is summed); zeroed per pass, so only a set's last x1 pass counts
  const bool sfs_ = cln_consist || hr_gdc;   // (hrflux gd consistency: the tilt's sums)
  const bool x1pr_ = vet_x1per;
  const int nmbt_ = nmb1 + 1;
  if (sfs_ && !vgd_xff_prep) {ScSlabFaceZero();}
  auto rgs_ = vgd_rgs;
#endif
#if VET_VGD_SWEEP_FS
  // closure_consistency: the face sums in the sweep (ScSpFaceSum), per shell from the
  // rays' scalars in vgd_rgs (two shells, as the slab's)
  const int nmbt_ = nmb1 + 1;
  if (!vgd_xff_prep) {ScSpFaceZero(vgd_cur);}
  auto rgs_ = vgd_rgs;
#define VET_VGD_FSP(q) (&gq[q])
#define VET_VGD_XRG(a) , a   // (the fused sets: each its own scalars)
#else
#define VET_VGD_FSP(q) nullptr
#define VET_VGD_XRG(a)
#endif
  // the fused sweep counts as two sweeps, a list-only preparation as none
  if (!vgd_xff_prep) {vgd_hsweep += vgd_xff_now ? 2 : 1;}
  // vet_gd_shell_list: per pass the (m, k, j, d) whose n . r_hat (face midpoints) lies
  // on the pass's branch, widened by 1e-12 (the kernel's test still decides); remade
  // when the set changes
  if (vgd_shl_alpha != vgd_alpha) {
    csc_bin.clear();   // (CscBin's lists of these lists)
    const int nkj = (ke - ks + 1)*(je - js + 1), nj = je - js + 1;
    const int ntot = (nmb1 + 1)*nkj*n;
    for (int p = 0; p < 2; ++p) {
      const bool inw = (p == 0);
      if (static_cast<int>(vgd_shl[p].extent(0)) < ntot) {
        Kokkos::realloc(vgd_shl[p], ntot);
      }
      auto L_ = vgd_shl[p];
      auto mo_ = vgd_x1mo;
      int cnt = 0;
      const bool gph_ = vgd_gband; auto phc_ = vgd_phc; const int gpw_ = vgd_w;
      Kokkos::parallel_scan("vet_vgd_shl", Kokkos::RangePolicy<>(vgd_cur, 0, ntot),
      KOKKOS_LAMBDA(const int c, int &acc, const bool fin) {
        int t = c;
        const int d = t % n;
        t /= n;
        const int m = mo_(t/nkj);
        t -= (t/nkj)*nkj;
        const int k = ks + t/nj;
        const int j = js + (t % nj);
        const Real nx = dir_(d,0), ny = dir_(d,1), nz = dir_(d,2);
        const Real th = sth_ ? thn_(m,j)
                             : lg_.Th(mbsize, m, j, js);
        const Real ph = (gph_ ? phc_(m, gpw_ + k - ks) : lg_.Ph(mbsize, m, k, ks));
        const Real st = sin(th), ct = cos(th), sp = sin(ph), cp = cos(ph);
        const Real mr = VET_VGD_SWEEP_SLAB ? nx : (nx*st*cp + ny*st*sp + nz*ct);
        const bool keep = inw ? (mr < 1.0e-12) : (mr >= -1.0e-12);
        if (keep) {
          if (fin) {L_(acc) = (m*nkj + t)*n + d;}
          acc += 1;
        }
      }, cnt);
      vgd_shn[p] = cnt;
      // several MeshBlocks along x1: the code range of each level
      vgd_shlv[p].assign(vgd_nb1 + 1, cnt);
      vgd_shlv[p][0] = 0;
      if (vgd_nb1 > 1) {
        auto lh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), L_);
        for (int q = cnt - 1; q >= 0; --q) {vgd_shlv[p][vgd_x1lv[lh(q)/(n*nkj)]] = q;}
        for (int lv = vgd_nb1 - 1; lv > 0; --lv) {
          vgd_shlv[p][lv] = std::min(vgd_shlv[p][lv], vgd_shlv[p][lv + 1]);
        }
      }
    }
    vgd_shl_alpha = vgd_alpha;
  }
  // per-cell sin / cos of the face-midpoint (theta, phi) for the shell kernel (made
  // once; bitwise the kernel's own evaluation)
  if (static_cast<int>(vgd_trig.extent(0)) != nmb1 + 1) {
    Kokkos::realloc(vgd_trig, nmb1 + 1, ke - ks + 1, je - js + 1, 4);
    auto tw_ = vgd_trig;
    const bool gph_ = vgd_gband; auto phc_ = vgd_phc; const int gpw_ = vgd_w;
    par_for("vet_vgd_trig", vgd_cur, 0, nmb1, ks, ke, js, je,
    KOKKOS_LAMBDA(const int m, const int k, const int j) {
      const Real th = sth_ ? thn_(m,j)
                           : lg_.Th(mbsize, m, j, js);
      const Real ph = (gph_ ? phc_(m, gpw_ + k - ks) : lg_.Ph(mbsize, m, k, ks));
      // Cartesian slab: r_hat = x1_hat (theta = pi/2, phi = 0 exactly)
      tw_(m,k-ks,j-js,0) = VET_VGD_SWEEP_SLAB ? 1.0 : sin(th);
      tw_(m,k-ks,j-js,1) = VET_VGD_SWEEP_SLAB ? 0.0 : cos(th);
      tw_(m,k-ks,j-js,2) = VET_VGD_SWEEP_SLAB ? 0.0 : sin(ph);
      tw_(m,k-ks,j-js,3) = VET_VGD_SWEEP_SLAB ? 1.0 : cos(ph);
    });
  }
  auto tg_ = vgd_trig;
  // the exact lists of every (pass, shell) whose record does not match (new set, cut or
  // depth), in a few batched collectives (ScHxBatch)
  if (vgd_ipc_on && vgd_ipc_state == 0 && vgd_hx_on && vgd_hmpi && (vgd_hcomp > 0)) {
    const size_t cs = std::max<size_t>(vgd_crb.extent(0), 1);
    ScIpcInit(vgd_prk, cs, 2*cs);   // vet_gd_halo_ipc (collective, once)
  }
  if (vgd_hx_on && vgd_hmpi && (vgd_hcomp > 0)) {
    const int n1c = indcs.nx1 + 2*indcs.ng;
    if (static_cast<int>(vgd_hxe.size()) != 2*n1c) {vgd_hxe.resize(2*n1c);}
    std::vector<std::array<int, 4>> jobs;
    const int nshb = n1 - lcut;
    for (int pass = 0; pass < 2; ++pass) {
      const bool inw = (pass == 0);
      for (int q = 0; q < nshb; ++q) {
        const int l = inw ? (n1 - 1 - q) : (lcut + q);
        const int i = is + l;
        const int wsx = inw ? vgd_wsi[i] : vgd_wso[i];
        if (wsx < 1 || wsx > vgd_w) {continue;}
        if (!ScHxKey(pass*n1c + i, wsx)) {jobs.push_back({pass, i, l, wsx});}
      }
    }
    ScHxBatch(jobs);
  }
  // a list-only preparation of this set (shell lists, exact halo lists)
  if (vgd_xff_prep) {return;}
  const bool xffs = vgd_xff_now;
  if (ibc_x1max == VET_IBC_REFLECT) {ScTopMirror();}
  // vet_gd_band_ring: shells are lent a wide slab while their band is needed (the
  // other set's array as the second one, ScRingFlush)
  ScRingSweepBegin(xffs);
  const bool rga = vgd_ring_act;
  for (int pass = 0; pass < 2; ++pass) {
    const bool inw = (pass == 0);
    if (imir && !inw) {ScInnerMirror();}
#if VET_VGD_SWEEP_FS
    ScSpFacePass(vgd_cur);
#endif
    auto isc_ = vgd_isc;
#define VET_VGD_BODY_NAME body
#define VET_VGD_BODY_MIR 0
#include "rad_vet/closure/rays/sc_sph_sweep_body.inc"
#undef VET_VGD_BODY_NAME
#undef VET_VGD_BODY_MIR
#define VET_VGD_BODY_NAME bodym
#define VET_VGD_BODY_MIR 1
#include "rad_vet/closure/rays/sc_sph_sweep_body.inc"
#undef VET_VGD_BODY_NAME
#undef VET_VGD_BODY_MIR
#if defined(KOKKOS_ENABLE_CUDA)
    // CUDA gx-false kernels (rays/sc_sph_sweep_body.inc): bodyg / bodymg compile in
    // vpa = gx = false (nvcc has no generic device lambda for std::false_type)
#define VET_VGD_BODY_GX0
#define VET_VGD_BODY_NAME bodyg
#define VET_VGD_BODY_MIR 0
#include "rad_vet/closure/rays/sc_sph_sweep_body.inc"
#undef VET_VGD_BODY_NAME
#undef VET_VGD_BODY_MIR
#define VET_VGD_BODY_NAME bodymg
#define VET_VGD_BODY_MIR 1
#include "rad_vet/closure/rays/sc_sph_sweep_body.inc"
#undef VET_VGD_BODY_NAME
#undef VET_VGD_BODY_MIR
#undef VET_VGD_BODY_GX0
#endif
    // shell bodies of the fused two-set kernel (run_xff), one per set, with its tables
    // and intensities bound to the body's names. Both come from one lambda expression
    // (one closure type), so the kernel holds one copy of the body and stack frame
#if defined(KOKKOS_ENABLE_CUDA)
#define VET_VGD_BODY_GX0
#endif
    using ScDirV = decltype(vgd_dir);
    using ScWallV = decltype(vgd_wall);
    using ScMapV = decltype(vgd_map);
    using ScMrV = decltype(vgd_mrt);
    using ScM3V = decltype(vgd_m3);
    using ScW3V = decltype(vgd_w3);
    using ScIV = decltype(vgd_i);
    auto mkx0 = [&](const ScDirV dir_, const ScWallV wl_, const ScMapV mp_,
                    const ScMrV mr_, const ScM3V m3_, const ScW3V w3_,
                    const ScIV vi_ VET_VGD_XRG(const DvceArray4D<Real> rgs_)) {
#define VET_VGD_BODY_NAME bodyx
#define VET_VGD_BODY_MIR 0
#include "rad_vet/closure/rays/sc_sph_sweep_body.inc"
#undef VET_VGD_BODY_NAME
#undef VET_VGD_BODY_MIR
      return bodyx;
    };
    auto mkx1 = [&](const ScDirV dir_, const ScWallV wl_, const ScMapV mp_,
                    const ScMrV mr_, const ScM3V m3_, const ScW3V w3_,
                    const ScIV vi_ VET_VGD_XRG(const DvceArray4D<Real> rgs_)) {
#define VET_VGD_BODY_NAME bodyx
#define VET_VGD_BODY_MIR 1
#include "rad_vet/closure/rays/sc_sph_sweep_body.inc"
#undef VET_VGD_BODY_NAME
#undef VET_VGD_BODY_MIR
      return bodyx;
    };
#if defined(KOKKOS_ENABLE_CUDA)
#undef VET_VGD_BODY_GX0
#endif
    // vet_gd_body_global: this pass's closure copied once to device memory; launches
    // carry only its address (bitwise)
    using ScBodyT = decltype(body);
    using ScBodymT = decltype(bodym);
    const ScBodyT *bdp = nullptr;
    const ScBodymT *bmp = nullptr;
    if (thm) {
      bmp = ScClosureToDevice(bodym, vgd_bbuf1);
    } else {
      bdp = ScClosureToDevice(body, vgd_bbuf0);
    }
#if defined(KOKKOS_ENABLE_CUDA)
    using ScBodygT = decltype(bodyg);
    using ScBodymgT = decltype(bodymg);
    const ScBodygT *bgp = nullptr;
    const ScBodymgT *bgq = nullptr;
    if (bmp != nullptr) {bgq = ScClosureToDevice(bodymg, vgd_bbuf3);}
    if (bdp != nullptr) {bgp = ScClosureToDevice(bodyg, vgd_bbuf2);}
#endif
    // both sets' gx-false closures in device memory (ScXffOk)
    using ScXb0T = decltype(mkx0(vgd_dir, vgd_wall, vgd_map, vgd_mrt, vgd_m3, vgd_w3,
                                 vgd_i VET_VGD_XRG(vgd_rgs)));
    using ScXb1T = decltype(mkx1(vgd_dir, vgd_wall, vgd_map, vgd_mrt, vgd_m3, vgd_w3,
                                 vgd_i VET_VGD_XRG(vgd_rgs)));
    const ScXb0T *xa0 = nullptr, *xq0 = nullptr;
    const ScXb1T *xa1 = nullptr, *xq1 = nullptr;
    if (xffs) {
#if defined(KOKKOS_ENABLE_CUDA)
      // the current set's closure: the buffer of its gx-false body
      auto &bba = vgd_bbuf2;
#else
      auto &bba = vgd_bbuf0;
#endif
      if (thm) {
        xa1 = ScClosureToDevice(mkx1(vgd_dir, vgd_wall, vgd_map, vgd_mrt, vgd_m3, vgd_w3,
                                     vgd_i VET_VGD_XRG(vgd_rgs)), bba);
        xq1 = ScClosureToDevice(mkx1(vgd_tabd.dir, vgd_tabd.wall, vgd_tabd.map,
                                     vgd_tabd.mrt, vgd_tabd.m3, vgd_tabd.w3, vgd_i_xb
                                     VET_VGD_XRG(vgd_rgs_xb)), vgd_bbufx);
      } else {
        xa0 = ScClosureToDevice(mkx0(vgd_dir, vgd_wall, vgd_map, vgd_mrt, vgd_m3, vgd_w3,
                                     vgd_i VET_VGD_XRG(vgd_rgs)), bba);
        xq0 = ScClosureToDevice(mkx0(vgd_tabd.dir, vgd_tabd.wall, vgd_tabd.map,
                                     vgd_tabd.mrt, vgd_tabd.m3, vgd_tabd.w3, vgd_i_xb
                                     VET_VGD_XRG(vgd_rgs_xb)), vgd_bbufx);
      }
    }
    const int nkj = (ke - ks + 1)*(je - js + 1), nj = je - js + 1;
    // fused shell kernel of (i, l): this pass's codes of the current set, then the
    // other set's, one launch; each thread runs its code's set (bitwise two launches)
    auto run_xff = [&](const int i, const int l) {
      const int nA = vgd_shn[pass], nB = vgd_shn_xb[pass];
      if (nA + nB <= 0) {return;}
      auto LA_ = vgd_shl[pass];
      auto LB_ = vgd_shl_xb[pass];
      const std::false_type f_;
      // current set's codes padded to a multiple of 1024: every block (power of two
      // <= 1024) runs one set only
      const int nP = ((nA + 1023)/1024)*1024;
      if (thm) {
        const auto *qa = xa1;
        const auto *qb = xq1;
        Kokkos::parallel_for("vet_vgd_shell_xff", ScShellPol(vgd_cur, 0, nP + nB),
        KOKKOS_LAMBDA(const int c) {
          const bool sb = (c >= nP);
          if (!sb && c >= nA) {return;}
          int t = sb ? LB_(c - nP) : LA_(c);
          const int d = t % n;
          t /= n;
          const int m = t/nkj;
          t -= m*nkj;
          const int k = ks + t/nj;
          const int j = js + (t % nj);
          (*(sb ? qb : qa))(m, k, j, d, i, l, f_, f_);   // one body: one call site
        });
      } else {
        const auto *qa = xa0;
        const auto *qb = xq0;
        Kokkos::parallel_for("vet_vgd_shell_xff", ScShellPol(vgd_cur, 0, nP + nB),
        KOKKOS_LAMBDA(const int c) {
          const bool sb = (c >= nP);
          if (!sb && c >= nA) {return;}
          int t = sb ? LB_(c - nP) : LA_(c);
          const int d = t % n;
          t /= n;
          const int m = t/nkj;
          t -= m*nkj;
          const int k = ks + t/nj;
          const int j = js + (t % nj);
          (*(sb ? qb : qa))(m, k, j, d, i, l, f_, f_);   // one body: one call site
        });
      }
    };
    // the shell kernel over codes cl(c), c in [c0, c1) (vet_gd_shell_list)
    auto run_list = [&](const DvceArray1D<int> &cl, const int c0, const int c1,
                        const int i, const int l, const char *name) {
      if (c1 <= c0) {return;}
      auto L_ = cl;
      // vet_gd_body_global: same codes, closure through a pointer; one kernel per
      // variant
      const std::false_type f_;
#if defined(KOKKOS_ENABLE_CUDA)
      // on CUDA the gx-false closures bodyg / bodymg
      const ScBodygT *bp_ = bgp;
      const ScBodymgT *bq_ = bgq;
#else
      const ScBodyT *bp_ = bdp;
      const ScBodymT *bq_ = bmp;
#endif
#if defined(KOKKOS_ENABLE_CUDA)
      // csc: an inner shell's S > 1 items (CscTrig's sv) on their own launch, kCscLanes
      // lanes each (CscLanes: the same terms in the same order), the plain one skips them
      // (CscBin: per list range and shell, built once)
      const int nbn = VET_VGD_SWEEP_SLAB ? -1
                                         : CscBin(cl, c0, c1, l, n1, ks, js, nkj, nj);
      auto sv_ = csc_k.sv;
      const bool bin_ = (nbn >= 0);
      const int lb = l;
      // launch-bounds variants of the CUDA gx-false kernel (VET_VGD_CUDA_LB; 0 = the
      // ScShellPol launch): register allocation and block size only (same bits)
#define VET_VGD_GF_CU(...)                                                    \
      if (bq_ != nullptr) {                                               \
        Kokkos::parallel_for(name, __VA_ARGS__, KOKKOS_LAMBDA(const int c) { \
          int t = L_(c);                                                  \
          const int d = t % n;                                            \
          t /= n;                                                         \
          const int m = t/nkj;                                            \
          t -= m*nkj;                                                     \
          const int k = ks + t/nj;                                        \
          const int j = js + (t % nj);                                    \
          if (bin_ && sv_(m,k-ks,j-js,lb,d) > 1) {return;}                \
          (*bq_)(m, k, j, d, i, l, f_, f_);                               \
        });                                                               \
      } else {                                                            \
        Kokkos::parallel_for(name, __VA_ARGS__, KOKKOS_LAMBDA(const int c) { \
          int t = L_(c);                                                  \
          const int d = t % n;                                            \
          t /= n;                                                         \
          const int m = t/nkj;                                            \
          t -= m*nkj;                                                     \
          const int k = ks + t/nj;                                        \
          const int j = js + (t % nj);                                    \
          if (bin_ && sv_(m,k-ks,j-js,lb,d) > 1) {return;}                \
          (*bp_)(m, k, j, d, i, l, f_, f_);                               \
        });                                                               \
      }
      switch (VET_VGD_CUDA_LB) {
        case 1: VET_VGD_GF_CU(ScLbPol<128, 4>(vgd_cur, c0, c1)); break;
        case 2: VET_VGD_GF_CU(ScLbPol<128, 5>(vgd_cur, c0, c1)); break;
        case 3: VET_VGD_GF_CU(ScLbPol<128, 6>(vgd_cur, c0, c1)); break;
        case 4: VET_VGD_GF_CU(ScLbPol<256, 2>(vgd_cur, c0, c1)); break;
        case 5: VET_VGD_GF_CU(ScLbPol<256, 3>(vgd_cur, c0, c1)); break;
        default: VET_VGD_GF_CU(ScShellPol(vgd_cur, c0, c1)); break;
      }
#undef VET_VGD_GF_CU
      if (nbn > 0) {
        const auto &bl = csc_bin[{reinterpret_cast<int64_t>(cl.data()), c0, c1}];
        auto B_ = bl.first;
        const int b0 = bl.second[l];
        Kokkos::parallel_for("vet_vgd_shell_bin", Kokkos::RangePolicy<>(vgd_cur, 0,
                             nbn*kCscLanes), KOKKOS_LAMBDA(const int c) {
          int t = B_(b0 + c/kCscLanes);
          const int d = t % n;
          t /= n;
          const int m = t/nkj;
          t -= m*nkj;
          const int k = ks + t/nj;
          const int j = js + (t % nj);
          if (bq_ != nullptr) {
            (*bq_)(m, k, j, d, i, l, false, true);
          } else {
            (*bp_)(m, k, j, d, i, l, false, true);
          }
        });
      }
#else
      if (bq_ != nullptr) {
        Kokkos::parallel_for(name, ScShellPol(vgd_cur, c0, c1),
        KOKKOS_LAMBDA(const int c) {
          int t = L_(c);
          const int d = t % n;
          t /= n;
          const int m = t/nkj;
          t -= m*nkj;
          const int k = ks + t/nj;
          const int j = js + (t % nj);
          (*bq_)(m, k, j, d, i, l, f_, f_);
        });
      } else {
        Kokkos::parallel_for(name, ScShellPol(vgd_cur, c0, c1),
        KOKKOS_LAMBDA(const int c) {
          int t = L_(c);
          const int d = t % n;
          t /= n;
          const int m = t/nkj;
          t -= m*nkj;
          const int k = ks + t/nj;
          const int j = js + (t % nj);
          (*bp_)(m, k, j, d, i, l, f_, f_);
        });
      }
#endif
    };
    // interior / edge split of a shell (vgd_mid): edge = false runs the codes cl(c),
    // c in [c0, c1), deferring those whose stencil reaches the band to the list vgd_edl;
    // edge = true runs that list (the codes are independent: same bits as one launch)
    auto run_split = [&](const DvceArray1D<int> &cl, const int c0, const int c1,
                         const int i, const int l, const bool edge,
                         const DevExeSpace &ex) {
      if (c1 <= c0) {return;}
      if (vgd_edl.extent_int(0) < c1 - c0) {Kokkos::realloc(vgd_edl, c1 - c0);}
      if (!vgd_edn.is_allocated()) {
        vgd_edn = Kokkos::View<int, DevMemSpace>("vet_vgd_edn");
      }
      auto L_ = cl;
      auto E_ = vgd_edl;
      auto En_ = vgd_edn;
      const std::false_type f_;
#if defined(KOKKOS_ENABLE_CUDA)
      const ScBodygT *bp_ = bgp;
      const ScBodymgT *bq_ = bgq;
#else
      const ScBodyT *bp_ = bdp;
      const ScBodymT *bq_ = bmp;
#endif
      auto item = KOKKOS_LAMBDA(const int t0, int &m, int &k, int &j, int &d) {
        int t = t0;
        d = t % n;
        t /= n;
        m = t/nkj;
        t -= m*nkj;
        k = ks + t/nj;
        j = js + (t % nj);
      };
      if (edge) {
        Kokkos::parallel_for("vet_vgd_shell_edge", ScShellPol(ex, 0, c1 - c0),
        KOKKOS_LAMBDA(const int c) {
          if (c >= En_()) {return;}
          int m, k, j, d;
          item(E_(c), m, k, j, d);
          if (bq_ != nullptr) {
            (*bq_)(m, k, j, d, i, l, f_, f_);
          } else {
            (*bp_)(m, k, j, d, i, l, f_, f_);
          }
        });
        return;
      }
      Kokkos::deep_copy(ex, vgd_edn, 0);
      Kokkos::parallel_for("vet_vgd_shell_int", ScShellPol(ex, c0, c1),
      KOKKOS_LAMBDA(const int c) {
        int m, k, j, d;
        item(L_(c), m, k, j, d);
        const bool df = (bq_ != nullptr) ? (*bq_)(m, k, j, d, i, l, true, f_)
                                         : (*bp_)(m, k, j, d, i, l, true, f_);
        if (df) {E_(Kokkos::atomic_fetch_add(&En_(), 1)) = L_(c);}
      });
    };
    // vet_gd_halo_exact: read marks of shell i's band in this pass (when its record
    // does not match; same decision on every rank): the ghosts read by inward shell i-1
    // and outward shell i's turned rays (inward exchange) or outward shell i+1 (outward)
    const int c2b = nx2b + 2*wb, c3b = nx3b + 2*wb;
    auto hx_mark = [&](const int i, const int l, const int wsx, const bool rw) -> bool {
      const int n1c = indcs.nx1 + 2*indcs.ng;
      if (static_cast<int>(vgd_hxe.size()) != 2*n1c) {vgd_hxe.resize(2*n1c);}
      if (!rw && ScHxKey(pass*n1c + i, wsx)) {return false;}
      const size_t nall = static_cast<size_t>(nmb1 + 1)*n*c3b*c2b;
      // stamped marks (no clearing): a ghost is marked when it holds the build's stamp
      if (vgd_hx_mk.extent(0) < nall) {
        Kokkos::realloc(vgd_hx_mk, nall);
        vgd_hx_stamp = 0;
      }
      if (!vgd_hx_oc.is_allocated()) {
        vgd_hx_oc = Kokkos::View<int, DevMemSpace>("vet_vgd_hx_oc");
      }
      vgd_hx_stamp += 1;
      const int stamp = vgd_hx_stamp;
      Kokkos::deep_copy(vgd_cur, vgd_hx_oc, 0);
      auto oc_ = vgd_hx_oc;
      auto mk_ = vgd_hx_mk;
      auto mark = [&](const int pr, const int ir, const int lr) {
        const bool inwr = (pr == 0);
        auto L_ = vgd_shl[pr];
        const bool lg = rw && vgd_lvgate;   // (the swept level's codes only)
        Kokkos::parallel_for("vet_vgd_hx_mark", Kokkos::RangePolicy<>(vgd_cur,
            lg ? vgd_shlv[pr][vgd_hlv] : 0, lg ? vgd_shlv[pr][vgd_hlv + 1] : vgd_shn[pr]),
        KOKKOS_LAMBDA(const int c) {
          int t = L_(c);
          const int d = t % n;
          t /= n;
          const int m = t/nkj;
          t -= m*nkj;
          const int k = ks + t/nj;
          const int j = js + (t % nj);
          // (the block's own cut: several MeshBlocks along x1, a level above the cut reads
          // its x1 ghost shell)
          auto mkf = [&](const int iu, const int ka, const int kb, const int ja,
                         const int jb, const int dr) {
            if (iu != i) {return;}
            for (int kk = ka; kk <= kb; ++kk) {
              for (int jj = ja; jj <= jb; ++jj) {
                const int ek = (kk < wb) ? -1 : ((kk >= wb + nx3b) ? 1 : 0);
                const int ej = (jj < wb) ? -1 : ((jj >= wb + nx2b) ? 1 : 0);
                if (ek == 0 && ej == 0) {continue;}
                if (rw) {   // raw band: a remote-owned position, in the directions read
                  if (own_(m,kk,jj,0) >= 0) {continue;}
                  const int wf = wl_(m,kk,jj);
                  for (int t = 0; t < ((wf != 0 && wint) ? 3 : 1); ++t) {
                    const int dq = (wf == 0) ? dr : (wint ? m3_(m,kk,jj,dr,t)
                                                         : mp_(m,kk,jj,dr));
                    mk_(((m*n + dq)*c3b + kk)*c2b + jj) = stamp;
                  }
                  continue;
                }
                if (wl_(m,kk,jj) >= 8) {continue;}   // slab vacuum: I = 0, no read
                if (ej != 0 && wl_(m,kk,jj) >= 2) {
                 // the main sweep reads the mirror row (flag 2) or the edge row
                 // (extrap, 4) through the phi-edge slot; vacuum (3) reads nothing.
                 // Flags 3, 4: the twin's periodic reads below too
                 const int wf = wl_(m,kk,jj);
                 const int o2 = 3*(ek + 1) + 1;
                 if (wf != 3 && ek != 0 && hl_(8*m + ((o2 < 4) ? o2 : (o2 - 1))) < 0) {
                    const bool hi = (ej > 0);
                    const int g = hi ? (jj - wb - nx2b) : (wb - 1 - jj);
                    const int jm = (wf == 4) ? (hi ? (wb + nx2b - 1) : wb)
                                             : ScMirRow(g, hi, wb, nx2b);
                    for (int t = 0; t < ((wint && wf == 2) ? 3 : 1); ++t) {
                      if (t > 0 && w3_(m,kk,jj,dr,t) == 0.0) {continue;}
                      const int dq = (wf == 4) ? dr : (wint ? m3_(m,kk,jj,dr,t)
                                                           : mp_(m,kk,jj,dr));
                      mk_(((m*n + dq)*c3b + kk)*c2b + jm) = stamp;
                    }
                    if (kk < wb - wsx || kk >= wb + nx3b + wsx) {
                      Kokkos::atomic_add(&oc_(), 1);
                    }
                 }
                 if (wf == 2) {continue;}
                }
                const int oo = 3*(ek + 1) + (ej + 1);
                if (hl_(8*m + ((oo < 4) ? oo : (oo - 1))) >= 0) {continue;}
                mk_(((m*n + dr)*c3b + kk)*c2b + jj) = stamp;
                if (jj < wb - wsx || jj >= wb + nx2b + wsx || kk < wb - wsx ||
                    kk >= wb + nx3b + wsx) {
                 Kokkos::atomic_add(&oc_(), 1);
                }
              }
            }
          };
          // (csc: the reads of its gather, CscCand, in every sweep once its tables
          // exist, ScMarkRule: the lists either sweep makes serve both)
          if (cu_) {
            CscCand(csc_, lg_, cx1v, cx1f, dir_, m, k, j, d, ir, lr, n1, js, ks, lcut, mkf);
          }
          if (!csc_.on) {
            ScCand(m, k, j, d, ir, lr, inwr, n1, lcv_(m), js, ks, jlo, jhi, klo, khi,
                   dir_, mbsize, lg_, cx1v, cx1f, sth_, pol_, thn_, c2w_, imir, xr_, slbc_,
                   mkf);
          }
        });
      };
      if (inw) {
        // (l = n1: a level's x1 ghost, ScX1Hand: its reads by the level's top shell,
        // which ScCand takes as no read at the mesh's top shell l = n1 - 1)
        if (l - 1 >= lcut) {mark(0, i - 1, std::min(l - 1, n1 - 2));}
        if (l < n1) {mark(1, i, l);}
      } else if (l + 1 <= n1 - 1) {
        mark(1, i + 1, l + 1);
      }
      return true;
    };
    const bool hxm = vgd_hx_on && vgd_hmpi && (vgd_hcomp > 0);
    // vet_gd_band_exact: the raw band's lists from the same read marks (no mirror walls)
    const bool gbx = vgd_gbx && vgd_raw && vgd_hmpi && (vgd_hcomp > 0) &&
                     !vgd_thmir && vgd_thvac == 0 && !VET_VGD_SWEEP_SLAB;
    // several MeshBlocks along x1: levels in the pass's order, each from the boundary
    // shell handed on (wall maps couple all directions: no wavefront)
    const int nst = vgd_nb1;
    vgd_lvgate = gbx && nst > 1 && !xffs;
    // remote partners over MPI: the interior / edge split (vgd_mid), so the next shell's
    // interior runs while this shell's messages travel
    // IPC (CUDA): the interior runs on the second stream vgd_es2, concurrent with the
    // exchange kernel on the sweep stream (events order the two)
#if defined(KOKKOS_ENABLE_CUDA)
    const bool pipc = vgd_hmpi && vgd_ipc_state == 1 && !xffs;
#else
    const bool pipc = false;
#endif
    const bool ppl = vgd_hmpi && (vgd_ipc_state != 1 || pipc) && !xffs;
    if (pipc) {ScEs2Make();}
    ScCsEv ego, eint;   // interior may start (sweep stream) / interior done (vgd_es2)
    // (several levels: each from its own cut, the levels below the cut not swept)
    std::vector<std::array<int, 3>> qs;   // (level, shell, the level's cut)
    for (int s = 0; s < nst; ++s) {
      const int lv = inw ? (nst - 1 - s) : s, lc = (nst > 1) ? vgd_lcl[lv] : lcut;
      for (int q = 0; q < n1 - lc; ++q) {
        qs.push_back({lv, inw ? (n1 - 1 - q) : (lc + q), lc});
      }
    }
    int lend = inw ? lcut : (n1 - 1);   // (the pass's last shell)
    // vet_gd_band_ring: a level's (pass's) last shell saved (inward) and back to its
    // compact slab
    // (level gate: the save / restore records per shell and level)
    const int rgc = static_cast<int>(vgd_rg_state.size());
    auto rgr = [&](const int il, const int lvl) {return vgd_lvgate ? il + lvl*rgc : il;};
    auto rg_last = [&](const int il, const int lvl) {
      if (vgd_rg_state[il] >= 0) {
        ScRingOp o;
        if (inw) {
          o.kind = 1;
          o.i = il;
          o.r = rgr(il, lvl);
          vgd_rg_pend.push_back(o);
        }
        o.r = -1;
        o.kind = 2;
        o.i = il;
        vgd_rg_pend.push_back(o);
      }
      ScRingFlush();
    };
    for (int qq = 0; qq < static_cast<int>(qs.size()); ++qq) {
      const int lv = qs[qq][0], l = qs[qq][1], lc = qs[qq][2], nsh = n1 - lc;
      const int q = inw ? (n1 - 1 - l) : (l - lc);
      lend = l;
      vgd_hlv = lv;
      vgd_hnext[3] = lv;
      if (nst > 1 && q == 0 && qq > 0) {
        // the x1 ghost shell lent a slot until the level's first shell has read it
        const int ig = inw ? (is + n1) : (is - 1);
        if (rga) {
          vgd_rg_pend.push_back({3, ig, -1, -1, true, false});
          vgd_rg_lv[ig] = -1;   // (ScX1Hand writes every block's interior)
          rg_last(is + qs[qq - 1][1], qs[qq - 1][0]);
        }
        // level gate: the ghost shell's band from the new level's read marks only
        if (vgd_lvgate) {vgd_gbmk = [&, ig]() {hx_mark(ig, ig - is, vgd_w, true);};}
        vgd_hinw = inw;
        ScX1Hand(!inw);
        vgd_gbmk = nullptr;
      }
      const int i = is + l;
      CscFeet(l - 1, l + 1);   // (csc: this shell's and its neighbours' sub-ray feet)
      // the shell exchanged after this one (its mask is prepared while this shell's
      // messages travel)
      if (q + 1 < nsh) {
        const int in = is + (inw ? (n1 - 2 - q) : (lc + q + 1));
        vgd_hnext[0] = in;
        vgd_hnext[1] = inw ? 1 : 0;
        vgd_hnext[2] = inw ? vgd_wsi[in] : vgd_wso[in];
      } else if (inw) {
        const int in = is + lc;
        vgd_hnext[0] = in;
        vgd_hnext[1] = 0;
        vgd_hnext[2] = vgd_wso[in];
      } else {
        vgd_hnext[0] = -1;
      }
      if (rga) {
        // this shell's wide slab (queued during the previous exchange, else now):
        // inward from scratch, outward with its interior and inward band
        ScRingFlush();
        if (vgd_rg_state[i] < 0) {
          ScRingOp o;
          o.kind = 3;
          o.i = i;
          o.r = rgr(i, lv);
          o.copyin = !inw || nst > 1;   // (several levels: the others' interiors)
          o.restore = !inw;
          vgd_rg_pend.push_back(o);
          vgd_rg_lv[i] = (nst > 1) ? lv : -1;
        }
        ScRingFlush();
      }
      if (xffs) {
        // both cross-fade sets, one launch
        run_xff(i, l);
      } else if (ppl && q > 0) {
        // the interior ran behind the previous exchange: the deferred edge items
        if (pipc) {eint.StreamWait(vgd_cur);}
        run_split(vgd_shl[pass], vgd_shlv[pass][lv], vgd_shlv[pass][lv + 1], i, l, true,
                  vgd_cur);
      } else {
        // shell list: only this pass's (and level's) (m, k, j, d)
        run_list(vgd_shl[pass], vgd_shlv[pass][lv], vgd_shlv[pass][lv + 1], i, l,
                 "vet_vgd_shell");
      }
      // slab: the shell's face sums, after its interior and edge items (ScSlabFaceSum)
#if VET_VGD_SWEEP_SLAB
      if (sfs_) {ScSlabFaceSum(i, l, lv, inw);}
#endif
#if VET_VGD_SWEEP_FS
      ScSpFaceSum(i, l, lv, inw, vgd_cur, false);
      if (xffs) {ScSpFaceSum(i, l, lv, inw, vgd_cur, true);}   // (the other set's)
#endif
      if (rga) {
        // the previous shell has been read (stream order): save its inward band
        // (inward pass), its interior back to the compact slab, lend the next shell a
        // slab; in this shell's exchange hook (ScHlBegin) or before the next kernel
        const int ip = inw ? (i + 1) : (i - 1);
        if (q > 0 || vgd_rg_state[ip] >= 0) {   // (q 0: the x1 ghost shell)
          ScRingOp o;
          if (inw && q > 0) {
            o.kind = 1;
            o.i = ip;
            o.r = rgr(ip, lv);
            vgd_rg_pend.push_back(o);
          }
          o.kind = 2;
          o.i = ip;
          o.r = -1;
          vgd_rg_pend.push_back(o);
        }
        if (q + 1 < nsh) {
          ScRingOp o;
          o.kind = 3;
          o.i = inw ? (i - 1) : (i + 1);
          o.r = rgr(o.i, lv);
          o.copyin = !inw || nst > 1;   // (several levels: the others' interiors)
          o.restore = !inw;
          vgd_rg_pend.push_back(o);
          vgd_rg_lv[o.i] = (nst > 1) ? lv : -1;
        }
      }
      const int wsx = inw ? vgd_wsi[i] : vgd_wso[i];
      if (ppl && q + 1 < nsh) {
        // the next shell's interior, behind this shell's pack (after the ring ops that
        // lend it its slab)
        const int ln = inw ? (l - 1) : (l + 1);
        vgd_mid = [&, ln, lv]() {
          run_split(vgd_shl[pass], vgd_shlv[pass][lv], vgd_shlv[pass][lv + 1], is + ln,
                    ln, false, vgd_cur);
        };
        if (pipc) {
          // the ring ops (they lend the next shell its slab) first, then the interior
          // on vgd_es2 while this shell's exchange runs on the sweep stream
          ScRingFlush();
          ego.Record(vgd_cur);
          ego.StreamWait(vgd_es2);
          run_split(vgd_shl[pass], vgd_shlv[pass][lv], vgd_shlv[pass][lv + 1], is + ln,
                    ln, false, vgd_es2);
          eint.Record(vgd_es2);
          vgd_mid = nullptr;
        }
      }
      // the shell is complete on every block: its lateral band (exact, not lagged)
      Kokkos::Timer th;
      vgd_hinw = inw;
      if (hxm && hx_mark(i, l, wsx, false)) {
        // vet_gd_halo_exact = 2: lists from the marks alone, before the exchange
        ScHxBuild2(pass*(indcs.nx1 + 2*indcs.ng) + i, i, wsx);
      }
      if (xffs) {
        // one message per partner with both sets' exact lists (vgd_raw: ScGbHaloX);
        // else two exchanges, the other set's first (each writes only its own band)
        vgd_rg_lastx = false;
        const bool hx2 = vgd_raw ? ScGbHaloX(i, wsx)
                              : ScHlXff(i, wsx);
        if (!hx2 && rga && !vgd_raw) {
          ScFatal("vet_gd_rotate_xfade_fuse: the band ring needs the merged exchange");
        }
        if (rga && inw) {   // record of the saved inward band, as below; both sets
          const int ri = rgr(i, lv);
          vgd_rg_sk[ri] = vgd_raw ? 3 : (vgd_rg_lastx ? 1 : 2);
          vgd_rg_se[ri] = vgd_raw ? ScRawKey(i, true, wsx) : (vgd_rg_lastx ? i : -1);
        }
        if (!hx2) {
          ScXffSwap();
          ScHalo(vgd_i, n, i, i, wsx, true);
          ScXffSwap();
          ScHalo(vgd_i, n, i, i, wsx, true);
        }
      } else {
        vgd_rg_lastx = false;
#if defined(KOKKOS_ENABLE_CUDA)
        // IPC: the ring ops of this hook touch only the shells before and after this
        // one (an acquire never takes the slot just released), so they run before the
        // exchange, which is then the one fused kernel vet_vgd_ipc_x (same bits)
        if (rga && vgd_ipc_state == 1) {ScRingFlush();}
#endif
        if (gbx) {vgd_gbmk = [&, i, l, wsx]() {hx_mark(i, l, wsx, true);};}
        ScHalo(vgd_i, n, i, i, wsx, true);
        vgd_gbmk = nullptr;
        if (rga && inw) {
          // record of the values to save from this shell's inward band: the exchange's
          // exact list (vgd_raw: what it wrote), else the whole band
          const int ex = i;
          const bool xl = vgd_rg_lastx && (vgd_rg_lastx_e == ex);
          vgd_rg_sk[rgr(i, lv)] = vgd_raw ? 3 : (xl ? 1 : 2);
          vgd_rg_se[rgr(i, lv)] = vgd_raw ? ScRawKey(i, true, wsx) : (xl ? ex : -1);
        }
      }
      if (rga) {ScRingFlush();}
      ScMidRun();   // (not run by the exchange: after it)
      // the next kernel is stream-ordered behind the unpack: no fence needed
      vgd_thalo += th.seconds();
    }
    if (rga) {rg_last(is + lend, qs.empty() ? 0 : qs.back()[0]);}
#if VET_VGD_SWEEP_SLAB
    // several MeshBlocks along x1: the sums the pass put in the x1 ghosts
    if (sfs_ && vgd_nb1 > 1) {ScSlabFaceX1(inw);}
#endif
  }
#if VET_VGD_SWEEP_FS
  // several MeshBlocks along r: the faces between levels (ScSpFaceX1)
  if (vgd_nb1 > 1) {
    ScSpFaceX1(false);
    if (xffs) {ScSpFaceX1(true);}
  }
#endif
  ScRingSweepEnd();
  vgd_lvgate = false;
}
#undef VET_VGD_FSP
#undef VET_VGD_XRG
