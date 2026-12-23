//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_cs_sweep.cpp
//! \brief <rad_vet>/vet_gd on the cubed sphere: the sp sweep of sc_sph_sweep.cpp
//! (shells, passes, segment and boundary rules) with the cs lateral stencil and band.
//! Band: the own panel's index space extended by vgd_w cells; beyond a seam the
//! neighbour's cells are stored unfolded (mirror image across the seam). No cell beyond
//! two edges or at depth >= N. Filled per shell by exact copies keyed on the global cell.
//! Read: the upwind point is located on its panel at fractional native indices:
//! bilinear inside the centre lattice; linear across a seam strip, each edge column
//! along the seam in its own chart; barycentric on the 3 cells at a cube vertex.
//! Weights >= 0, sum 1. Hand-over: D_rr - f_K into LAT0, the Cartesian tangential
//! vector D.rhat - D_rr rhat into LAT1..LAT3 (no tangential anisotropy on cs).
//!
//!  called from: rays/sc_sph_sweep.cpp
//!  calls into: rad_vet_params_closure.cpp, rays/sc_bandring.cpp, rays/sc_cart_setup.cpp,
//!    rays/sc_cs_halo.cpp, rays/sc_setup.cpp

#include <math.h>

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"
#include "rad_vet/closure/rays/sc_cs.hpp"
#include "rad_vet/closure/rays/sc_overlap.hpp"
#include "rad_vet/closure/rays/sc_jlx.hpp"
#include "rad_vet/closure/rays/sc_jlx_map.hpp"
#include "rad_vet/closure/rays/sc_jlx_mu.hpp"
#include "rad_vet/closure/rays/sc_jlx_kern.hpp"
#include "rad_vet/closure/rays/sc_edge.hpp"
#include "rad_vet/closure/rays/sc_loc_frame.hpp"

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScCsSweep
//! \brief one sweep (inward then outward) of every direction on the cubed sphere:
//! the ScSweep body with the cs upwind stencil

void RadiationVet::ScCsSweep() {
  // ray_jiang_lean (rays/sc_jlx.hpp, sc_jlx_map.hpp): the 126 directions at fixed local
  // indices in each cell's panel frame (e_r, e_a, e_b); the foot is the point stencil
  // read at the same index d (no overlap table: it projects along one global n), each
  // corner mixed with Jiang's angular term (the panel's coefficient, ScJlxCoefCs) and,
  // across a seam, read in the reader panel's frame (ScJlxTurnCs, ScJlxRings::Shift);
  // the dense band (all directions); its own instantiation of the shell kernel
  const bool jlx = vgd_jlx;
  if (!jlx) {ScCsOvTable();}   // the overlap foot
  // (the wedge's theta for _wrap, refused on the cubed sphere)
  const ScJlx jx_ = ScJlxMake(this, pmy_pack->pmesh->mesh_size.x2min,
                              pmy_pack->pmesh->mesh_size.x2max);
  auto lp_ = vgd_lcp;
  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  const int is = indcs.is, ie = indcs.ie;
  const int wb = vgd_w;
  const int js = wb, je = wb + indcs.nx2 - 1;
  const int ks = wb, ke = wb + indcs.nx3 - 1;
  const int c2b = indcs.nx2 + 2*wb, c3b = indcs.nx3 + 2*wb;
  const int n1 = indcs.nx1;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  // ray_book_lite (ray_jiang_lean): the rays' x1 crossings booked per shell, as sp's
  // (BookX1Zero / BookX1Shell, rad_vet_closure_faces.cpp)
  const bool blx_ = vgd_blite && jlx;
  const int nmbt_ = nmb1 + 1;
  if (blx_) {BookX1Zero();}
  auto bxr_ = vgd_bxr;
  const int n = vgd_n;
  const int lcut = vgd_scut;
  auto cs_ = vgd_cs;
  const bool dop_ = ScDop();
  // the shells' data by cell (ScPlanes, sp's)
  ScPlanesNew();
  auto pp_ = vgd_pl->p;
  auto po_ = vgd_pl->o;
  constexpr int npl_ = 2*ScShPlanes::kPl;
  const int nx2_ = indcs.nx2, nx3_ = indcs.nx3;
  const int npp_ = (nmb1 + 1)*c3b*c2b, npo_ = (nmb1 + 1)*nx3_*nx2_;
  auto vi_ = vgd_i;
  // (ray_jiang_lean_walk: ScSegFinish's chord walk for the lean readers, as sp's general
  // kernel; else today's cln_walk)
  const int wk_ = (vgd_jlx && ((vgd_jlx_mu >> 5) & 7) != 0) ? ((vgd_jlx_mu >> 5) & 7)
                                                            : (cln_walk ? 1 : 0);
  const bool wks_ = vgd_jlx && (vgd_jlx_mu & 512);   // (ray_jiang_lean_walk_sel)
  // (today's kernel: the walk flag a bool, so ScSegFinish's wk >= 2 code is not in it)
  const bool wkb_ = cln_walk;
  const int wk0_ = cln_walk ? 1 : 0;
  // (ray_jiang_lean_walk: the walk only in shells next to a material edge, sp's rule and
  // code (rays/sc_edge.hpp, as ScOvGeo / vet_foot_shell): the flags per (block, shell)
  // once per sweep, of the whole band (ScCsSource fills all of it) and the x1 ghost
  // shells; a shell walks when a block of its level has an edge there or upwind)
  DvceArray2D<int>::HostMirror edh;
  if (jlx && wk_ >= 2) {
    const int x1g = (vgd_nb1 > 1) ? 1 : 0;
    DvceArray2D<int> ed("vet_foot_edge", nmb1 + 1, n1 + 2*indcs.ng);
    ScEdgeScan(DevExeSpace(), vgd_cs, ScDop(), nmb1 + 1, wb, wb, indcs.nx2, indcs.nx3,
               is - x1g, ie + x1g, ed, ScEdgeCs<DvceArray4D<Real>>{vgd_csr},
               (vgd_jlx_mu & 1024) != 0);
    edh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), ed);
  }
  // (per (level, shell) over every rank's blocks, ScEdgeLevels: the same on every layout)
  const int nse = n1 + 2*indcs.ng;
  const std::vector<int> edg = (jlx && wk_ >= 2) ?
      ScEdgeLevels(edh, nmb1 + 1, vgd_x1lv, vgd_nb1, nse) : std::vector<int>();
  auto edge_at = [&](const int lv, const int i, const int iu) {
    return edg[static_cast<size_t>(lv)*nse + iu] != 0 ||
           edg[static_cast<size_t>(lv)*nse + i] != 0;
  };
  const ScTdK tdk_ = ScTd();   // (the TD rays: the point step, q = 0 steady)
  auto dir_ = vgd_dir;
  auto cnt_ = vray_cnt;
  auto mr_ = vgd_mr;
  auto cr_ = vgd_csr;
  auto bl_ = vgd_csblk;
  auto cm_ = vgd_cscm;
  auto nb_ = vgd_csnb;
  auto ow_ = vgd_csown;
  const int nc = vgd_csn;
  constexpr bool spl = true;   // (the segment rule: split, emission and jump terms)
  const int spe = cln_rslope ? 4 : 3;
  constexpr int vim = 3;   // (corner at a material edge, log elsewhere)
  const bool emi = VetBcEmit() && (vray_icut == 0) &&
                   (ibc_x1min != VET_IBC_REFLECT);
  const bool imir = (ibc_x1min == VET_IBC_REFLECT) && (vray_icut == 0);
  // several MeshBlocks along x1 (levels swept in turn, ScX1Hand): each block's first
  // swept shell (ScCutSet) and its top-face flag
  const int nst = vgd_nb1;
  auto lcv_ = vgd_lcv;
  auto xf_ = vgd_x1f;
  auto fi_ = vgd_x1fi;   // (the finer sides of 1:2 x1 interfaces)
  const Real iemit = VetBathLo();
  const bool tbh = (ibc_x1max == VET_IBC_MARSHAK) && (iebath_x1max != 0.0);
  const Real itop = tbh ? iebath_x1max : 0.0;
  auto cx1v = pmy_pack->pcoord->x1v;
  auto cx1f = pmy_pack->pcoord->xx1f;
  vgd_hsweep += 1;
  // compact lists of this set (built on first sweep); a remote read missing from the
  // read mask is fatal below
  const bool ccl = vgd_cscomp;
  if (ccl) {
    ScCsCompact();
    Kokkos::deep_copy(vgd_csmiss, 0);
  }
  auto msk_ = vgd_cscl[vgd_cscur].msk;
  auto rx_ = vgd_csrix;
  auto miss_ = vgd_csmiss;
  const int64_t per_ = vgd_csper;   // mask stride per entry
  // vet_gd_band_ring (needs compact lists): the sp ring; the saved inward band values of
  // shell i are the receive list of its inward compact exchange (record vgd_hxe[i];
  // all addresses in the unused entry vgd_hxe[n1c]). Pure copies (bitwise).
  const bool rga = vgd_ring && ccl;
  if (vgd_ring && !ccl) {ScCsFatal("vet_gd_band_ring without the compact lists");}
  auto ringrec = [&](std::vector<ScHlEntry> &hxe, const ScCsCl &E, const Real alr) {
    const int n1c = indcs.nx1 + 2*indcs.ng;
    if (static_cast<int>(hxe.size()) != 2*n1c) {hxe.resize(2*n1c);}
    const int np = static_cast<int>(vgd_csprk.size());
    const int64_t a0 = E.ro[0];
    const int64_t a1 = E.ro[static_cast<size_t>(n1 - 1)*(np + 1) + np];
    const int64_t na = a1 - a0;
    if (static_cast<int64_t>(pmy_pack->nmb_thispack)*n*c3b*c2b >= INT32_MAX ||
        na >= INT32_MAX) {
      ScCsFatal("vet_gd_band_ring: band addresses >= 2^31 (32-bit records)");
    }
    ScHlEntry &B = hxe[n1c];
    B.gen = -1;
    B.exact = false;
    if (B.dl.extent_int(0) < na + 1) {
      B.dl = DvceArray1D<int>();
      RV_REALLOC(B.dl, na + na/8 + 1024);
    }
    auto bd_ = B.dl;
    auto R_ = vgd_csrl;
    auto ri_ = E.ri;
    if (na > 0) {
      par_for("vet_vgdcs_ringrec", DevExeSpace(), 0, static_cast<int>(na) - 1,
      KOKKOS_LAMBDA(const int o) {
        const int x = ri_(a0 + o);
        const int e = x/n, d = x - e*n;
        bd_(o) = ((R_(e,0)*n + d)*c3b + R_(e,1))*c2b + R_(e,2);
      });
    }
    for (int l = 0; l < n1; ++l) {
      ScHlEntry &X = hxe[is + l];
      const int64_t r0 = E.ro[static_cast<size_t>(l)*(np + 1)];
      const int64_t r1 = E.ro[static_cast<size_t>(l)*(np + 1) + np];
      X.dl = DvceArray1D<int>(bd_.data() + (r0 - a0), r1 - r0);
      X.dw = DvceArray1D<int>();
      X.nr = static_cast<int>(r1 - r0);
      X.nw = 0;
      X.exact = true;
      X.gen = 1;
      X.alpha = alr;
      X.scut = vgd_scut;
    }
  };
  if (rga) {
    ringrec(vgd_hxe, vgd_cscl[vgd_cscur], vgd_alpha);
  }
  if (rga) {vgd_cur = DevExeSpace();}   // ring copy kernel on this sweep's stream
  // per pass and x1 level: codes ((m k) j) d of the (cell, direction) pairs of that
  // pass's branch (inward: n.r_hat < 0), in flat order, made each sweep from vgd_mr;
  // the shell kernel runs over this list only (from nlo[p][lv], nlist[p][lv] items)
  const int nkl = ke - ks + 1, njl = je - js + 1;
  const int nlt = (nmb1 + 1)*nkl*njl*n;
  std::vector<int> nlist[2], nlo[2];
  if (vgd_cslst.extent_int(0) < 2*nlt) {
    vgd_cslst = DvceArray1D<int>();
    RV_REALLOC(vgd_cslst, 2*nlt);
  }
  auto L_ = vgd_cslst;
  for (int p = 0; p < 2; ++p) {
    const bool inp = (p == 0);
    int off = p*nlt;
    for (int lv = 0; lv < nst; ++lv) {
      int cnt = 0;
      Kokkos::parallel_scan("vet_vgdcs_list", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                                                                    nlt),
      KOKKOS_LAMBDA(const int c, int &u, const bool fin) {
        int t = c;
        const int d = t % n;
        t /= n;
        const int j = js + t % njl;
        t /= njl;
        const int k = ks + t % nkl;
        const int m = t/nkl;
        if (inp == ScInward(mr_(m,k,j,d)) && (xf_(m) >> 3) == lv) {
          if (fin) {L_(off + u) = c;}
          u += 1;
        }
      }, cnt);
      nlo[p].push_back(off);
      nlist[p].push_back(cnt);
      off += cnt;
    }
  }
  auto lst_ = vgd_cslst;
  // cs early send (see the shell loop)
  // (ray_jiang_lean: no early send; its cells would need the lean kernel)
  bool early = ccl && !jlx;
#if !MPI_PARALLEL_ENABLED
  early = false;
#endif
#if defined(KOKKOS_ENABLE_HIP) && MPI_PARALLEL_ENABLED
  // HIP: > 2 ranks per GPU hang in the early send's event wait unless
  // GPU_MAX_HW_QUEUES <= 2 (same bits)
  const char *hq = std::getenv("GPU_MAX_HW_QUEUES");
  static bool s_hqchk = false;
  if (early && !s_hqchk && (hq == nullptr || std::atoi(hq) > 2)) {
    s_hqchk = true;
    char bus[32] = {0};
    (void) hipDeviceGetPCIBusId(bus, sizeof(bus), Kokkos::device_id());
    MPI_Comm nc;
    MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &nc);
    int nn = 1, sh = 0;
    MPI_Comm_size(nc, &nn);
    std::vector<char> all(32*static_cast<size_t>(nn));
    MPI_Allgather(bus, 32, MPI_CHAR, all.data(), 32, MPI_CHAR, nc);
    MPI_Comm_free(&nc);
    for (int q = 0; q < nn; ++q) {sh += (std::strncmp(bus, &all[32*q], 32) == 0);}
    MPI_Allreduce(MPI_IN_PLACE, &sh, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if (sh > 2) {
      ScCsFatal(std::to_string(sh) + " ranks share one GPU: the early send hangs "
                "there (HIP hardware queues); set GPU_MAX_HW_QUEUES=2 (same bits) or "
                "use at most 2 ranks per GPU");
    }
  }
#endif
  // early-send cells are computed once: vet_vgdcs_estamp stamps the (m, k, j, d) that
  // vet_vgdcs_eshell computes (stamp vgd_esid); the shell kernel skips them (bitwise)
  const int nkb = ke - ks + 1, njb = je - js + 1;
  if (early && (vgd_est[0].extent_int(0) < nmb1 + 1 || vgd_est[0].extent_int(1) < nkb ||
                vgd_est[0].extent_int(2) < njb || vgd_est[0].extent_int(3) < n)) {
    vgd_est[0] = DvceArray4D<int>("vgd_est", nmb1 + 1, nkb, njb, n);   // zeroed
    vgd_esid = 0;
  }
  auto est_ = vgd_est[0];
  int esid = 0;   // 0: no early cells (never a stamp)
  ScCsEv eev, efork;
  // shell kernel LaunchBounds<128, kLb> (register cap): HIP 2 (min waves per EU; more
  // spills), CUDA 8
#if defined(KOKKOS_ENABLE_HIP)
  constexpr unsigned kLb = 2;
#else
  constexpr unsigned kLb = 8;
#endif
  // reflecting x1 ends: the sp wedge's mirrors (ScTopMirror, ScInnerMirror)
  if (ibc_x1max == VET_IBC_REFLECT) {ScTopMirror();}
  ScRingSweepBegin();
  for (int pass = 0; pass < 2; ++pass) {
    const bool inw = (pass == 0);
    if (imir && !inw) {ScInnerMirror();}
    if (blx_ && !inw) {BookX1Mid();}   // (ray_book_lite: the inward pass's faces)
    auto isc_ = vgd_isc;
    const ScOvK ovk_ = jlx ? ScOvK{} : vgd_ov->Get(pass);
    const bool fsw_ = !jlx && vgd_ov->sw;   // (surface moments: FootSurf on the mixed rows)
    // (several levels: each from its own cut, the levels below the cut not swept)
    std::vector<std::array<int, 3>> qs;   // (level, shell, the level's cut)
    for (int s = 0; s < nst; ++s) {
      const int lv = inw ? (nst - 1 - s) : s, lc = (nst > 1) ? vgd_lcl[lv] : lcut;
      for (int q = 0; q < n1 - lc; ++q) {
        qs.push_back({lv, inw ? (n1 - 1 - q) : (lc + q), lc});
      }
    }
    // ray_jiang_lean_limb / _turn: the shell kernel's body once per pass (the shell i, l
    // its arguments), its closure in device memory (vgd_bbuf0: sp's sweep, its other
    // user, never runs on the cubed sphere; ScClosureToDevice fences, once per pass)
#define VET_VGDCS_SHELL_NAME shelljl_
#define VET_VGDCS_JLX 2
#include "rad_vet/closure/rays/sc_cs_shell.inc"
#undef VET_VGDCS_JLX
#undef VET_VGDCS_SHELL_NAME
    const decltype(shelljl_) *pjl_ = (jlx && jx_.lk) ? ScClosureToDevice(shelljl_, vgd_bbuf0)
                                                    : nullptr;
    // (the plain lean kernel alike: with lean_g's own-ring means its body is over nvcc's
    // inline budget too; the same buffer, one of the two lean kernels runs)
#define VET_VGDCS_SHELL_NAME shellj_
#define VET_VGDCS_JLX 1
#include "rad_vet/closure/rays/sc_cs_shell.inc"
#undef VET_VGDCS_JLX
#undef VET_VGDCS_SHELL_NAME
    const decltype(shellj_) *pj1_ = (jlx && !jx_.lk) ? ScClosureToDevice(shellj_, vgd_bbuf0)
                                                     : nullptr;
    for (int qq = 0; qq < static_cast<int>(qs.size()); ++qq) {
      const int lv = qs[qq][0], l = qs[qq][1], nsh = n1 - qs[qq][2];
      const int q = inw ? (n1 - 1 - l) : (l - qs[qq][2]);
      vgd_hlv = lv;
      if (nst > 1 && q == 0 && qq > 0) {
        if (jlx) {
          ScX1Hand(!inw);   // (no layer_f under the key: the same cells)
        } else {
          ScCsOvHand(inw, inw ? (ie + 1) : (is - 1));
        }
      }
      const int i = is + l;
      if (rga) {
        // this shell's wide slab: inward from scratch, outward with its interior and
        // its inward-exchange band values
        ScRingFlush();
        if (vgd_rg_state[i] < 0) {ScRingAcquire(i, -1, !inw, !inw);}
        ScRingFlush();
      }
      if (!jlx && ((inw ? (l < n1 - 1) : (l > lcut)) || (q == 0 && qq > 0))) {
        ScCsOvFoot(inw, i, inw ? (i + 1) : (i - 1));
      }
      // flat (m, k, j, d) range, d fastest; with the fused twin one thread computes the
      // geometry once and the values of both fields
      const int nkk = ke - ks + 1, njj = je - js + 1;
      // (the walk of this shell: sp's edge rule; else today's cln_walk)
      const int wke_ = (jlx && wk_ >= 2) ?
                       (edge_at(lv, i, inw ? std::min(i + 1, ie + 1) : std::max(i - 1, is - 1))
                        ? wk_ : wk0_) : wk_;
      ScPlanes(DevExeSpace(), lv, i, inw ? (i + 1) : (i - 1));
      const int nper = nlist[pass][lv];
      const int lo = nlo[pass][lv];
      // shell body for one (cell, direction): run over the pass's list and (early send)
      // first over the compact send list with cnt = false (counters counted once)
#define VET_VGDCS_SHELL_NAME shell_
#define VET_VGDCS_JLX 0
#include "rad_vet/closure/rays/sc_cs_shell.inc"
#undef VET_VGDCS_JLX
#undef VET_VGDCS_SHELL_NAME
      // early send: compute and pack this shell's send values first, record an event;
      // the full shell kernel overlaps the host exchange (finished at the halo point)
      if (early) {
        const ScCsCl &E = vgd_cscl[vgd_cscur];
        const int np = static_cast<int>(vgd_csprk.size());
        const size_t sl = static_cast<size_t>(pass)*n1 + l;
        const int64_t *so = &E.so[sl*(np + 1)];
        const int64_t es0 = so[0], ens = so[np] - so[0];
        if (ens > 0) {
          auto si_ = E.si;
          auto S_ = vgd_cssl;
          vgd_esid = (vgd_esid >= std::numeric_limits<int>::max() - 1) ? 1
                                                                       : (vgd_esid + 1);
          if (vgd_esid == 1) {Kokkos::deep_copy(est_, 0);}   // first use or wrapped
          esid = vgd_esid;
          const int sid_ = esid;
          Kokkos::parallel_for("vet_vgdcs_estamp", ScLight(DevExeSpace(), 0,
                                                           static_cast<int>(ens)),
          KOKKOS_LAMBDA(const int o) {
            const int x = si_(es0 + o);
            const int e = x/n, d = x - e*n;
            est_(S_(e,0), S_(e,1) - ks, S_(e,2) - js, d) = sid_;
          });
          // send cells + pack on the second stream, concurrent with the shell kernel;
          // the sweep stream waits for them after it (efork / eev)
          ScEs2Make();
          efork.Record();
          efork.StreamWait(vgd_es2);
          Kokkos::parallel_for("vet_vgdcs_eshell",
                               ScLight(vgd_es2, 0, static_cast<int>(ens)),
          KOKKOS_LAMBDA(const int o) {
            const int x = si_(es0 + o);
            const int e = x/n, d = x - e*n;
            // (a cell sent to several partners is listed once per partner: computed
            // once, its stamp negated)
            if (Kokkos::atomic_compare_exchange(&est_(S_(e,0), S_(e,1) - ks, S_(e,2) - js,
                                                      d), sid_, -sid_) != sid_) {return;}
            shell_(S_(e,0), S_(e,1), S_(e,2), d, true);
          });
          auto a_ = vgd_i;
          Real *sbp = vgd_cssb.data();
          Kokkos::parallel_for("vet_vgdcs_cpack",
                               ScLight(vgd_es2, 0, static_cast<int>(ens)),
          KOKKOS_LAMBDA(const int o) {
            const int x = si_(es0 + o);
            const int e = x/n, d = x - e*n;
            sbp[o] = a_(S_(e,0),d,S_(e,1),S_(e,2),i);
          });
        }
        eev.Record((esid != 0) ? vgd_es2 : DevExeSpace());
      }
      const int esid_ = esid;
      esid = 0;
      auto mainf_ = KOKKOS_LAMBDA(const int c) {
        int t = lst_(lo + c);
        const int d = t % n;
        t /= n;
        const int j = js + t % njj;
        t /= njj;
        const int k = ks + t % nkk;
        const int m = t/nkk;
        if (esid_ != 0 && (est_(m, k - ks, j - js, d) == esid_ ||
                           est_(m, k - ks, j - js, d) == -esid_)) {return;}
        shell_(m, k, j, d, true);
      };
      if (jlx) {
        // (the limb / turn tables' readers in their own kernel, as sp's ScOvSolve<5 | 6>)
        // (a macro, not a generic lambda: no device lambda may be defined inside one)
#define VET_VGDCS_LJ_LAUNCH(NM, SH)                                                     \
        {                                                                               \
          auto mj = KOKKOS_LAMBDA(const int c) {                                        \
            int t = lst_(lo + c);                                                       \
            const int d = t % n;                                                        \
            t /= n;                                                                     \
            const int j = js + t % njj;                                                 \
            t /= njj;                                                                   \
            const int k = ks + t % nkk;                                                 \
            const int m = t/nkk;                                                        \
            SH;                                                                         \
          };                                                                            \
          Kokkos::parallel_for(NM, Kokkos::Experimental::require(                       \
              Kokkos::RangePolicy<Kokkos::LaunchBounds<128, kLb>>(DevExeSpace(), 0,     \
                                                                  nper),                \
              Kokkos::Experimental::WorkItemProperty::HintLightWeight), mj);            \
        }
        if (jx_.lk) {
          const auto *pj_ = pjl_;
          VET_VGDCS_LJ_LAUNCH("vet_vgdcs_shell_ljl", (*pj_)(m, k, j, d, true, i, l, wke_))
        } else {
          const auto *pj_ = pj1_;
          VET_VGDCS_LJ_LAUNCH("vet_vgdcs_shell_lj", (*pj_)(m, k, j, d, true, i, l, wke_))
        }
#undef VET_VGDCS_LJ_LAUNCH
      } else {
      Kokkos::parallel_for("vet_vgdcs_shell", Kokkos::Experimental::require(
          Kokkos::RangePolicy<Kokkos::LaunchBounds<128, kLb>>(DevExeSpace(), 0, nper),
          Kokkos::Experimental::WorkItemProperty::HintLightWeight), mainf_);
      }
      if (blx_) {BookX1Shell(i, l, lv, inw, false);}
      if (esid_ != 0) {eev.StreamWait(DevExeSpace());}   // the send cells
      if (rga) {
        // previous shell read: save its inward band values (inward pass), interior back
        // to the compact slab; the next shell gets a slab after this exchange
        if (q > 0) {ScRingRelease(inw ? (i + 1) : (i - 1), inw);}
        if (q + 1 < nsh) {ScRingAcquire(inw ? (i - 1) : (i + 1), -1, !inw, !inw);}
      }
      Kokkos::Timer th;
      if (early) {
#if MPI_PARALLEL_ENABLED
        // early send: pack done (event); messages and unpack of ScCsHaloC
        // (the unpack stream-ordered after the shell kernel)
        eev.Wait();
        ScCsHaloC(pass, i, true);
#endif
      } else if (ccl) {
        ScCsHaloC(pass, i);          // read values only
      } else {
        ScCsHalo(vgd_i, n, i, i, false);  // remote band only (on-rank: read direct)
      }
      if (rga && inw) {
        // values to save from this inward band: its compact receive list (vgd_hxe[i])
        vgd_rg_sk[i] = 1;
        vgd_rg_se[i] = i;
      }
      if (rga) {ScRingFlush();}
      vgd_thalo += th.seconds();
    }
    if (rga) {
      // last shell of the pass: saved (inward), back to its compact slab
      const int il = is + (inw ? lcut : (n1 - 1));
      if (vgd_rg_state[il] >= 0) {ScRingRelease(il, inw);}
      ScRingFlush();
    }
  }
  ScRingSweepEnd();
  Kokkos::fence();
  if (ccl) {
    auto mh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_csmiss);
    if (mh(0) != 0) {
      ScCsFatal("compact lists: " + std::to_string(mh(0)) + " remote band reads not "
                "in the read mask (rank " + std::to_string(global_variable::my_rank) +
                "); run with vet_gd_halo_compact = 0 (the dense band) and report");
    }
  }
}

}  // namespace radvet
