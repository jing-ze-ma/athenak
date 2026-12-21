//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_fvc_pass.inc
//! \brief the body of one ray_fvc pass, ONE code path for every geometry: included by
//! RadiationVet::ScFvcOne (sc_fvc_cart.cpp, geo = FvcGeoCart) and ScFvcOneSp
//! (sc_fvc_sp.cpp, geo = FvcGeoSp), with `geo` (type G) declared before.  The geometry
//! enters only through G's hooks (FvcGeoCart in sc_fvc_cart.cpp, FvcGeoSp in sc_fvc_sp.cpp):
//!  - G::Cell, CellInit: the cell's per-cell data (cart: widths; sp: the k-invariant row
//!    cell in its local frame, FvcSpCellLocalRow, and its trig);
//!  - Hw: physical widths (S gradient), Cart / CartAt: the Doppler direction (E^T l);
//!  - Cls: entry (+1) / exit (-1) / none (0) per face (cart: the octant's signs; sp: the
//!    exact face projections, so a grazing direction can enter by both theta faces);
//!  - Mu: a face's booking normal component (flux per unit coordinate area along +axis);
//!    Mom: the direction's components in the face's frame (the momentum slots +1..3);
//!    MuP: the momentum slots' normal component (per unit area, given Mom's mc): the
//!    rows' convention (cart Mu; sp the face's unit normal, as HrPi);
//!  - PairsEach: the (entry, exit) sub-tubes (cart FvcBoxPairsFast, sp / cs FvcCellPairs);
//!    kPcK: the tile axes they depend on (1 cart: x1; 2 sp: x1, theta; 3 cs: all): below
//!    3 the pass caches them per tile column and octant (one fill, read by the column's
//!    cells), at 3 the lane makes its cell's own;
//!  - Remap / Comp: the face-frame composite rows (sp lateral faces, sc_fvc_remap.hpp);
//!    CompLag: the row of a lagged against-order entry (all on X^n);
//! An entry through a face against the octant's order (sp, decision A of owner #3) takes
//! the neighbour's memory X^n through the same composite row (lagged); an exit against
//! the order is booked, not passed on.
//!  - kSeam (cs only; cart / sp: false and stubs): Seam(m, F) a block face on a panel
//!    seam; Nbc maps a band position across it to the neighbour's; SeamFn its face there;
//!    SeamIn the seam's composite row over the neighbour's exit plane (fre) and X^n (xne).
//! (no include guard: a function body)

  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n = vgd_n, wb = vgd_w;
  const int is = indcs.is, js = indcs.js, ks = indcs.ks;
  const int nx1 = indcs.nx1, nx2 = indcs.nx2, nx3 = indcs.nx3;
  const bool act2 = nx2 > 1, act3 = nx3 > 1;
  const int t1 = fvc_t[0], t2 = fvc_t[1], t3 = fvc_t[2];
  const int nt1 = fvc_nt[0], nt2 = fvc_nt[1], nt3 = fvc_nt[2];
  const int ntile = fvc_ntile, tf = fvc_tf, maxo = fvc_maxo, nlev = fvc_nlev;
  // the exit planes: per tile the three axes' planes at their own sizes (t2 t3, t1 t3,
  // t1 t2 columns), stored as the rays are (RayReal)
  const Kokkos::Array<int, 3> po_ = {0, t2*t3, t2*t3 + t1*t3};
  const int ptot = t2*t3 + t1*t3 + t1*t2;
  const int pin = 0, pout = 0;   // (one plane buffer: the tiles run in two colours)
  auto fr_ = fvc_fr;
  const FvcFrMap frm_ = fvc_frm;   // (m, T) -> fr_'s slot: the stored rows only
  auto od_ = fvc_od;
  auto odi_ = fvc_odi;
  auto oo_ = fvc_oo;
  auto lv_ = fvc_lv;
  auto lo_ = fvc_lo;
  auto nb_ = fvc_nb;
  auto lys_ = fvc_lys;
  auto lyo_ = fvc_lyo;
  auto lyd_ = fvc_lyd;
  const Kokkos::Array<int, 2> lynh_ = {fvc_lynh[0], fvc_lynh[1]};
  auto tcl_ = fvc_tcl;
  const int ncol = fvc_ncol;
  auto sb_ = fvc_dsb;
  auto xn_ = fvc_xn;
  auto cs_ = vgd_cs;
  auto vi_ = vgd_i;
  auto dir_ = vgd_dir;
  auto cl_ = cln_s;
  auto bv_ = vray_bf;
  const bool dop_ = cln_feedback && vray_bf.extent_int(0) > 0;
  const int bko = ks - wb, bjo = js - wb;
  // (x1 faces: the slab's own, sp the Coordinates')
  auto x1f_ = (fvc_geo == 0) ? vgd_sx1f : pmy_pack->pcoord->xx1f;
  ScTdK tdk_ = ScTd();
  if (fvc_dbg & 32) {tdk_.q = 0.0;}   // (diagnostic: no memory)
  const bool xns0 = (fvc_dbg & 64) != 0;   // (diagnostic: memory X^n = S)
  // a build of I^n's own moments (q < 0: every piece returns X^n): exact in one pass from
  // the upwind cells' X^n, and it leaves the planes (the walk's lagged solve) untouched
  const bool memo = tdk_.q < 0.0;
  // the walk's cell means vgd_i are valid only after a pass of this build (fvc_pib > 0):
  // between builds the mem_arena puts the solve's scratch over the intensities. Without
  // memory (q = 0) the lagged entries read them from a build's second pass on (line-3l
  // 8a885990d); a remote neighbour's from its record's rays (kind 1, sent per launch, so
  // the same launches' values as an owner's read)
  const bool vil = fvc_pib > 0 && tdk_.q == 0.0 && !xns0;
  // (a q = 0 build's first pass over solved planes only makes vgd_i: its lagged entries
  // are S, so its exits would undo the solved planes; ScFvcPass, fvc_nwp)
  const bool nwp = fvc_nwp;
  // the lagged lateral inflow's energy scaling (geometries with kRho: sp): a lagged
  // read (the cross-octant part of a composite row, an against-order entry's CompLag
  // row) takes the upwind cell's X^n, a cell mean, while that cell spent its exit value
  // through the face (in vacuum X^n is ~3 % below it: the lateral faces did not
  // conserve, r^2 F lost ~0.3 %/cell, line-3k #2).  The upwind cell sums per lateral face
  // F its exit energy N_F = sum_e m_e I_exit,e (MeW's m_e: the reader's lagged column
  // measure; a direction that does not leave by F counts its lagged value, neutral) into
  // fvc_rn; at the next pass's start it divides by D_F = sum_e m_e X_e of the values that
  // pass's readers take (X^n, a q = 0 build's vgd_i, else S): rho_F = N_F/D_F (fvc_rf),
  // and the readers take their lagged values times rho_F.  The booked lagged energy is
  // then the upwind's exit energy of the last pass in every pass (whatever X changed in
  // between: N is an energy, not a ratio), the angular shape stays X's.  Not in a build
  // of I^n's own moments (memo) nor in a q = 0 build's vgd_i-only first pass (nwp):
  // unscaled, N kept
  constexpr bool krho = fvcd::FvcHasRho<G>::value;
  const bool urho = krho && !memo && !nwp;
  // (rho lives only through this pass: in the mem_arena's build scratch above the
  // intensities, dead during the walk (RayFaceSums, ClosureFill use it after a build),
  // within its size only, below the sources' tail; else its own View, once)
  // (pcb0: the build scratch's Reals taken by rho; the pair cache, live in the same
  // pass, goes above them)
  int64_t pcb0 = 0;
  if (urho) {
    const int64_t nrf = int64_t(nmb)*4*nx3*nx2*nx1;
    const bool ina = marena_on && MemArenaIn(vgd_i.d.data()) && nrf <= MemArenaBuildNeed();
    Real *const p = ina ? MemArenaBuild(nrf) : nullptr;
    if (p != nullptr) {
      fvc_rf = DvceArray5D<Real>(p, nmb, 4, nx3, nx2, nx1);
      pcb0 = nrf + ((64 - (nrf % 64)) % 64);
    } else {
      if (fvc_rfo.extent_int(0) != nmb) {
        fvc_rfo = DvceArray5D<Real>(Kokkos::view_alloc("vet_fvc_rf",
                                    Kokkos::WithoutInitializing), nmb, 4, nx3, nx2, nx1);
      }
      fvc_rf = fvc_rfo;
    }
  }
  auto rf_ = fvc_rf;
  auto rn_ = fvc_rn;
  // the stored X^n of cell (block mm, shell i, band-free j, k) for direction d, -1 where
  // none: I^n lives only on the shells from the ray cut's base up (HrTdBase); below it,
  // and on blocks without a slot, the point takes S (as ScTdK::Step's unswept points)
  const int tdn1 = tdk_.a.extent_int(1);
  auto tdg = KOKKOS_LAMBDA(const int mm, const int i, const int j, const int k,
                           const int d) -> Real {
    const int ms = tdk_.s(mm), it = i - tdk_.b;
    return (ms >= 0 && it >= 0 && it < tdn1) ? Real(tdk_.a(ms, it, j, k, d)) : -1.0;
  };
  // (tdg with block mm's slot ms = tdk_.s(mm) already looked up: a face's reader, once)
  auto tdgs = KOKKOS_LAMBDA(const int ms, const int i, const int j, const int k,
                            const int d) -> Real {
    const int it = i - tdk_.b;
    return (ms >= 0 && it >= 0 && it < tdn1) ? Real(tdk_.a(ms, it, j, k, d)) : -1.0;
  };
  const bool dbgp = (fvc_dbg & 128) != 0;   // (diagnostic: print runaway pieces)
  const bool dbgx = (fvc_dbg & 512) != 0;   // (diagnostic: memory profile at inflow X^n)
  // inner x1 face: emission (VetBcEmit) or the diffusion intensity; outer: the bath
  const bool emi = VetBcEmit();
  const Real iemit = VetBathLo();
  const bool tbh = (ibc_x1max == VET_IBC_MARSHAK) && (iebath_x1max != 0.0);
  const Real itop = tbh ? iebath_x1max : 0.0;
  auto bmi_ = ibm_i;
  const int bmn_ = ibm_nr;
  const Kokkos::Array<int, 4> bmr_ = {ibm_ray[0], ibm_ray[1], ibm_ray[2], ibm_ray[3]};
  const bool nosl = (fvc_dbg & 1) != 0, cons = (fvc_dbg & 2) != 0;
  const bool noedge = (fvc_dbg & 256) != 0;   // (diagnostic: no slope at a tile edge)
  const bool nox1sl = (fvc_dbg & 512) != 0;   // (diagnostic: no slope along x1)
  const bool lmc = (fvc_dbg & 4) == 0;
  const Kokkos::Array<int, 3> tt = {t1, t2, t3};

  // the face sums and the sbar sum: zeroed, then added per octant in order
  // (and the high ghosts: a block's high faces, booked by its last cells)
  par_for("vet_fvc_zero", DevExeSpace(), 0, nmb - 1, ks, ks + nx3 - 1 + (act3 ? 1 : 0),
          js, js + nx2 - 1 + (act2 ? 1 : 0), is, is + nx1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    for (int q = 0; q < 4; ++q) {
      cl_(m,CLN_FX+q,k,j,i) = 0.0;
      cl_(m,CLN_F2+q,k,j,i) = 0.0;
      cl_(m,CLN_F3+q,k,j,i) = 0.0;
    }
    if (k < ks + nx3 && j < js + nx2 && i < is + nx1) {
      if (G::kSeam) {   // (cs: a panel seam's high faces, booked in the last cells)
        for (int q = 0; q < 8; ++q) {cl_(m,CLN_FH+q,k,j,i) = 0.0;}
      }
      sb_(m,k-ks,j-js,i-is) = 0.0;
      xn_(m,k-ks,j-js,i-is) = 0.0;
    }
  });

  // a remote neighbour's face cells (sc_fvc_halo.cpp): block index mm >= nmb is record
  // mm - nmb, its cells in the neighbour's layout (face hr_(r,2)): ONE validity decision
  // per read, mm < nmb the owner's interior, else the record
  auto hr_ = fvc_hr;
  auto hrb_ = fvc_hrb;
  // (record r's cell c of the neighbour's interior cell (ii, jj, kk), 0-based)
  auto hcl = [=] KOKKOS_FUNCTION (const int r, const int ii, const int jj, const int kk)
      -> int64_t {
    const int as = hr_(r,2)/2;
    return (as == 0) ? jj + nx2*kk : ((as == 1) ? ii + nx1*kk : ii + nx1*jj);
  };
  // (its parts: 0 log S, 5 chi L (the S face weight: chi times the width along the
  // record's axis, x1; lateral chi), the per-cell head (kFvcHh); 1 X^n, 2 the memo
  // fallback, 3 the rays, 4 the planes, per direction)
  auto hat = [=] KOKKOS_FUNCTION (const int r, const int part, const int64_t c,
                                  const int d) -> Real {
    const int64_t N = hr_(r,3), B = hr_(r,4);
    return (part == 0) ? hrb_(B + c) : ((part == 5) ? hrb_(B + N + c)
         : hrb_(B + kFvcHh*N + (part - 1)*N*n + c*n + d));
  };
  if (fvc_hon) {
    // the pass start: my records' face cells as I hold them now (the previous pass's
    // planes and rays: what a later launch still reads on one rank), S, X^n, the memo
    // fallback (my frame, my Doppler), to the neighbours
    auto hsb_ = fvc_hsb;
    const int nhr = fvc_nhr;
    int nsm = 1;
    for (int r = 0; r < nhr; ++r) {nsm = std::max(nsm, fvc_hrh[r*7 + 5]);}
    par_for("vet_fvc_halo_start", DevExeSpace(), 0, nhr - 1, 0, nsm - 1,
    KOKKOS_LAMBDA(const int r, const int c) {
      const int64_t Ns = hr_(r,5), B = hr_(r,6);
      if (c >= Ns) {return;}
      const int m = hr_(r,0), f = hr_(r,1), a = f/2;
      int x[3];
      if (a == 0) {x[1] = c % nx2; x[2] = c/nx2; x[0] = (f & 1) ? nx1 - 1 : 0;
      } else if (a == 1) {x[0] = c % nx1; x[2] = c/nx1; x[1] = (f & 1) ? nx2 - 1 : 0;
      } else {x[0] = c % nx1; x[1] = c/nx1; x[2] = (f & 1) ? nx3 - 1 : 0;}
      const int i = is + x[0], jb = wb + x[1], kb = wb + x[2];
      const Real ls = cs_(m,1,kb,jb,i);
      hsb_(B + c) = ls;
      hsb_(B + Ns + c) = exp(cs_(m,0,kb,jb,i))*((a == 0) ? x1f_(m,i+1) - x1f_(m,i) : 1.0);
      const bool tdq = tdk_.q != 0.0;   // (X^n: tdg's, in a time-dependent build)
      const int T = x[0]/t1 + nt1*(x[1]/t2 + nt2*(x[2]/t3));
      const int it = x[0] % t1, jt = x[1] % t2, kt = x[2] % t3;
      const int col = (a == 0) ? (jt + t2*kt) : ((a == 1) ? (it + t1*kt) : (it + t1*jt));
      for (int d = 0; d < n; ++d) {
        const int64_t q = B + kFvcHh*Ns + static_cast<int64_t>(c)*n + d;
        hsb_(q) = tdq ? tdg(m, i, x[1], x[2], d) : -1.0;
        Real ncr[3];
        geo.CartAt(m, kb, jb, dir_(d,0), dir_(d,1), dir_(d,2), ncr);
        const Real gu = ScGam(bv_, dop_, m, kb + bko, jb + bjo, i, ncr[0], ncr[1], ncr[2]);
        hsb_(q + Ns*n) = exp(ls)/SQR(SQR(gu));
        hsb_(q + 2*Ns*n) = vi_(m,d,kb,jb,i);
        hsb_(q + 3*Ns*n) = static_cast<Real>(fr_((frm_(m, T)*ptot +
                                                  po_[a] + col)*n + d));
      }
    });
    FvcHaloStart();
  }

  // rho_F = N_F (the last pass's exit energy; < 0: none yet) / D_F (this pass's lagged
  // values), then N_F zeroed for this pass's sums; to the remote neighbours' records
  if (urho) {
    const bool tdx = tdk_.q != 0.0 && !xns0;
    par_for("vet_fvc_rho", DevExeSpace(), 0, nmb - 1, 0, nx3 - 1, 0, nx2 - 1, 0, nx1 - 1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int ii) {
      const int i = is + ii, jb = wb + j, kb = wb + k;
      typename G::Cell gc;
      geo.CellInit(m, i, ii, jb, kb, gc);
      Real dd[4] = {0.0, 0.0, 0.0, 0.0};
      const Real sc = exp(cs_(m,1,kb,jb,i));
      for (int e = 0; e < n; ++e) {
        Real me[4], mt = 0.0;
        for (int f = 0; f < 4; ++f) {
          me[f] = fvcd::FvcMeW(geo, gc, f + 2, e);
          mt += me[f];
        }
        if (mt == 0.0) {continue;}
        Real x = -1.0;
        if (tdx) {
          x = tdg(m, i, j, k, e);
        } else if (vil) {
          x = vi_(m,e,kb,jb,i);
        }
        if (x < 0.0) {   // (S over the direction's Gamma^4, as the lane's s0)
          Real g4 = 1.0;
          if (dop_) {
            Real ncr[3];
            geo.CartAt(m, kb, jb, dir_(e,0), dir_(e,1), dir_(e,2), ncr);
            g4 = 1.0/SQR(SQR(ScGam(bv_, dop_, m, kb + bko, jb + bjo, i, ncr[0], ncr[1],
                                   ncr[2])));
          }
          x = sc*g4;
        }
        for (int f = 0; f < 4; ++f) {dd[f] += me[f]*x;}
      }
      for (int f = 0; f < 4; ++f) {
        const Real nn = rn_(m,f,k,j,ii);
        rf_(m,f,k,j,ii) = (nn >= 0.0 && dd[f] > 0.0) ? nn/dd[f] : 1.0;
        rn_(m,f,k,j,ii) = 0.0;
      }
    });
    if (fvc_hon) {FvcHaloRho();}
  }

  const int nlg = nmb*ntile;
#if defined(KOKKOS_ENABLE_CUDA) || defined(KOKKOS_ENABLE_HIP)
  // (an octant of 17..32 directions on 16 lanes, two per lane: the 126-direction sets
  // hold 12..20 per octant, so 32 lanes left half the warp idle. Bitwise the same sums:
  // Kokkos's vector reduce is the halving shuffle tree (offsets vl/2 .. 1) of the lanes'
  // values, each lane's value the identity (+0) plus its directions in order; a 32-lane
  // tree's first level is lane l + lane l + 16, which a 16-lane lane makes in its own
  // serial sum (0 + c_l) + c_(l+16), the rest of the tree being the 16-lane one)
  // (line-3y-b #6) and on 8 lanes, the same 16-lane sums: the 126-direction sets hold
  // 18/14/14/17 directions per octant and hemisphere (the pole and psi = 90/270 cleaned
  // to the + side), so 16 lanes took two rounds for 18 and 17 (ncu m35: 18.5 of 32
  // threads active per warp); on 8 lanes lane l takes l, l+8, l+16, l+24, the 16-lane
  // lane l's directions (l, l+16) in one sum and lane l+8's (l+8, l+24) in a second,
  // added at the end as the 16-lane tree's first level (offset 8) does; the rest of the
  // tree is the 8-lane one. Each direction adds once to each slot, from +0 (lane() into
  // a fresh sum), so the sums are those bits (no contraction: fmad=false)
  const int vl = (maxo <= 32) ? 8 : 32;
#else
  const int vl = 1;
#endif
  // the ring (3 positions per direction, axis, column): per-team level-1 scratch, so only
  // the resident teams hold one (was a global array per tile, nmb*ntile rings)
  using RgView = Kokkos::View<Real*, DevExeSpace::scratch_memory_space,
                              Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
  const int nrg = 3*tf*3*maxo;
  const size_t rgb = RgView::shmem_size(nrg);
  // (the tile's staged face S: S_c, chi_c, dsl[3] per cell; level 1 beside the ring)
  const int nfs = 5*t1*t2*t3;
  const size_t fsb = RgView::shmem_size(nfs);
  // the pair cache, one path for every geometry whose pairs repeat along tile axes
  // (G::kPcK: 1 cart, x1 only; 2 sp, x1 and theta; 3 cs, per cell: none, on the fly):
  // per team slot the pairs of the tile's columns (t1, or t1 t2) for the octant's
  // directions, filled per tile and octant (step 0) and read by every cell of the column:
  // per (column, lane) the count, then 9 pairs of 8 Reals (g + 8 f, a, l, xi's two
  // in-plane components (on g: (g/2 + 1) % 3, (g/2 + 2) % 3), xe[3] physical), lane
  // fastest; the same values, bits and order as the geometry's PairsEach in the lane.
  // The teams are persistent (nsl slots, each walking tiles lg, lg + nsl, ...: the tiles
  // of a launch are independent, so the order changes no bits): teams of at most
  // kFvcTeam threads, at least kFvcMinB resident per SM (launch bounds: the register
  // cap 65536 / (kFvcTeam kFvcMinB)), nsl = kFvcMinB per SM (2048 threads), so the cache
  // is nsl slots, not one per tile; in the arena's build scratch where it fits, else its
  // own allocation (fvc_pcown)
  constexpr bool kPc = G::kPcK < 3;
  constexpr int kPcF = 8, kPcQ = 9;
  const int pcc = (G::kPcK == 1) ? t1 : ((G::kPcK == 2) ? t1*t2 : 0);
  const int64_t pcs = static_cast<int64_t>(maxo)*(1 + kPcQ*kPcF);   // (per column)
  // (and after the pairs the columns' cells, G::Cell made at the column's first k: a
  // cell takes its column's and only its k part, G::CellK, not the whole CellInit)
  constexpr int64_t kPcC = (sizeof(typename G::Cell) + sizeof(Real) - 1)/sizeof(Real);
  const int64_t pcw = pcc*(pcs + kPcC);
  // (255 registers: 2 teams of 128 threads per SM; caps of 168 / 128 registers (3 / 4
  // teams) spilled to a 2.1-2.3 KB stack and were not faster, line-3y-b timing 12-21)
  constexpr int kFvcMinB = 2;
  constexpr int kFvcTeam = 128;
  using FvcPol = Kokkos::TeamPolicy<Kokkos::LaunchBounds<kFvcTeam, kFvcMinB>>;
#if defined(KOKKOS_ENABLE_CUDA) || defined(KOKKOS_ENABLE_HIP)
  const int nsl = std::min(nlg, std::max(1, kFvcMinB*DevExeSpace().concurrency()/2048));
#else
  const int nsl = std::min(nlg, std::max(1, DevExeSpace().concurrency()));
#endif
  DvceArray1D<Real> pc_;
  if (kPc) {
    const int64_t npc = nsl*pcw;
    Real *const pa = MemArenaBuild(static_cast<std::size_t>(pcb0 + npc));
    if (pa != nullptr && pcb0 + npc <= MemArenaBuildNeed()) {
      pc_ = DvceArray1D<Real>(pa + pcb0, npc);
    } else {
      if (fvc_pcown.extent_int(0) < npc) {RV_REALLOC(fvc_pcown, npc);}
      pc_ = fvc_pcown;
    }
  }
  // each team thread's cell data (G::Cell: sp ~45 Reals) in level-0 scratch, made by one
  // vector lane and read by all (in registers it was held per lane, the same values on
  // every lane of the thread); teams of kFvcTeam threads (vl lanes each)
  using CellView = Kokkos::View<typename G::Cell*, DevExeSpace::scratch_memory_space,
                                Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
#if defined(KOKKOS_ENABLE_CUDA) || defined(KOKKOS_ENABLE_HIP)
  const int tsz = std::max(1, kFvcTeam/vl);
#else
  const int tsz = 1;
#endif
  // the tile colours (fvc_tcl; cart / sp: two, the parity of the global tile index; cs:
  // more, its corner tiles touch in threes): a tile's face neighbours rest while it
  // runs, so it reads their exit planes and edge cells without a race (a colour reads
  // the lower colours' present pass, the higher ones' previous)
  // the wave sweep (fvc_wave): launch wl runs each tile's octants o whose global mirrored
  // tile level sum_a (sg_a > 0 ? G_a : NG_a - 1 - G_a) is wl, so every upwind tile plane
  // and edge cell of the octant is this pass's (exact in one pass but for periodic wraps,
  // which read the last pass). Cart reads only the octant's own directions of its
  // neighbours (no lagged cross-octant rows), whose levels differ by 1: one launch per
  // level; sp / cs (cross-octant and seam rows) keep the colours inside each level.
  const bool wave = fvc_wave;
  const bool trk = fvc_trk;   // (track the planes' largest change in fvc_chg)
  auto chg_ = fvc_chg;
  auto wlt_ = fvc_wlt;
  const int nwl = wave ? fvc_nwl : 1;
  const int wcol = (!wave || G::kAll || G::kSeam) ? ncol : 1;
  // the ray cut (line-3y, ScFvcCutSet): the tile rows below fvc_wcb(m) are not walked
  const bool cut_ = fvc_cut;
  auto cb_ = fvc_wcb;
  // the live tiles of each launch (a tile of its colour, above the cut, with an octant on
  // the wave level): the persistent teams take them one by one from a counter, so a
  // launch's few live tiles (a wave level's diagonal) spread over all its teams (strided
  // over every tile, a slot got several live tiles while others idled: cart 3.7x). The
  // tiles of a launch are independent: the order changes no bits
  {
    // (the key: the cut's rows, the sweep, and the wave levels' table (FvcWaveLevels:
    // a layered mesh's levels differ from the uniform sum), whose layout changes with
    // the layer state; the table itself is set per setup, so its key is its size, the
    // layer flag and the level count, all a re-setup changes)
    const int g0w = pmy_pack->pmesh->gids_eachrank[global_variable::my_rank];
    std::vector<int> key(fvc_wcbh);
    key.insert(key.end(), {cut_ ? 1 : 0, wave ? 1 : 0, wcol, nwl, nlg, fvc_lay ? 1 : 0,
                           fvc_nwl, static_cast<int>(fvc_wltg.size()), g0w});
    if (key != fvc_lvk || !fvc_lvt.is_allocated()) {
      auto oo_h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), fvc_oo);
      auto tcl_h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), fvc_tcl);
      std::vector<int> lst;
      fvc_lvo.assign(nwl*wcol + 1, 0);
      for (int wl = 0; wl < nwl; ++wl) {
        for (int clr = 0; clr < wcol; ++clr) {
          fvc_lvo[wl*wcol + clr] = static_cast<int>(lst.size());
          for (int lg = 0; lg < nlg; ++lg) {
            const int m = lg/ntile, T = lg % ntile;
            const int Tc[3] = {T % nt1, (T/nt1) % nt2, T/(nt1*nt2)};
            if (wcol > 1 && tcl_h(lg) != clr) {continue;}
            if (cut_ && Tc[0]*t1 < fvc_wcbh[m]) {continue;}
            bool lv = !wave;
            for (int o = 0; o < 8 && !lv; ++o) {   // (FvcWaveLevels' table)
              if (oo_h(o+1) == oo_h(o)) {continue;}
              lv = (fvc_wltg[(static_cast<size_t>(g0w + m)*ntile + T)*8 + o] == wl);
            }
            if (lv) {lst.push_back(lg);}
          }
        }
      }
      fvc_lvo[nwl*wcol] = static_cast<int>(lst.size());
      RV_REALLOC(fvc_lvt, std::max<std::size_t>(lst.size(), 1));
      auto lt_h = Kokkos::create_mirror_view(fvc_lvt);
      for (std::size_t q = 0; q < lst.size(); ++q) {lt_h(q) = lst[q];}
      Kokkos::deep_copy(fvc_lvt, lt_h);
      RV_REALLOC(fvc_lvc, nwl*wcol);
      fvc_lvk = key;
    }
  }
  auto lt_ = fvc_lvt;
  auto lc_ = fvc_lvc;
  Kokkos::deep_copy(lc_, 0);
  bool bhd = false;    // (hostpump::Behind done)
  for (int wl = 0; wl < nwl; ++wl) {
  for (int clr = 0; clr < wcol; ++clr) {
  const int li = wl*wcol + clr, lo0 = fvc_lvo[li], nlv = fvc_lvo[li + 1] - lo0;
  // the 2:1 layer interfaces' staging (sc_fvc_layer.cpp): each local send of a link packs
  // the sender's exit planes at its interface face (memo: its boundary cells' X^n, else
  // S over Gamma^4, as the memo inflow), a finer sender the area mean of each coarse
  // cell's 2 x 2 children (-0, no light of d, only if all four are), a coarser one its
  // quarter's cells; ScFvcLayXfer moves them into the receivers' fvc_lys.  At the pass
  // start and before every later launch: a reader sees the other layer's planes as of the
  // launches before its own (its upwind tiles' of this pass, the rest the last pass's).
  // Every rank packs and moves at every launch slot, whether it has live tiles there or
  // not: the transfer's messages pair rank to rank (a rank-local skip left a peer waiting:
  // the np4 layered runs hung).  The first pack goes before hostpump::Behind, so the
  // queued host copies go behind the pass kernels, not between the pack and transfer
  if (fvc_lay) {
  if (fvc_lynt > 0) {
    auto lyt_ = fvc_lyt;
    auto lydl_ = fvc_lydl;
    auto lyw_ = fvc_lyw;
    auto lsb_ = fvc_lysb;
    const int hx2 = nx2/2, nq = fvc_lyq, nhm = std::max(fvc_lynh[0], fvc_lynh[1]);
    par_for("vet_fvc_lay_pack", DevExeSpace(), 0, fvc_lynt - 1, 0, nq - 1, 0, nhm - 1,
    KOKKOS_LAMBDA(const int e, const int q, const int h) {
      const int mm = lyt_(e,0), sd = lyt_(e,1), csn = lyt_(e,2), rs = lyt_(e,5);
      const int nh = lynh_[rs];
      if (h >= nh) {return;}
      const int d = lydl_(rs*n + h);
      const int jj = q % hx2, kk = q/hx2;
      const int i = is + ((sd == 1) ? nx1 - 1 : 0);
      const int Tc0 = (sd == 1) ? nt1 - 1 : 0;
      auto val = [&](const int j, const int k) -> Real {
        if (memo) {
          const Real g = tdg(mm, i, j, k, d);
          if (g >= 0.0) {return g;}
          Real ncr[3];
          geo.CartAt(mm, wb + k, wb + j, dir_(d,0), dir_(d,1), dir_(d,2), ncr);
          const Real gu = ScGam(bv_, dop_, mm, wb + k + bko, wb + j + bjo, i, ncr[0],
                                ncr[1], ncr[2]);
          return exp(cs_(mm,1,wb + k,wb + j,i))/SQR(SQR(gu));
        }
        const int T = Tc0 + nt1*(j/t2 + nt2*(k/t3));
        const int col = j % t2 + t2*(k % t3);
        return static_cast<Real>(fr_((frm_(mm, T)*ptot + col)*n + d));
      };
      Real v;
      if (csn) {   // (a coarser sender: its quarter's cell)
        v = val(lyt_(e,3)*hx2 + jj, act3 ? lyt_(e,4)*(nx3/2) + kk : 0);
      } else {     // (a finer sender: the area mean of the 2 x 2 children)
        const int na3 = act3 ? 2 : 1;
        const Real w0 = lyw_(mm,2*jj), w1 = lyw_(mm,2*jj + 1);
        const Real iw = 1.0/((w0 + w1)*na3);
        Real sum = 0.0;
        bool any = false;
        for (int a3 = 0; a3 < na3; ++a3) {
          for (int a2 = 0; a2 < 2; ++a2) {
            const Real x = val(2*jj + a2, act3 ? 2*kk + a3 : 0);
            any = any || !Kokkos::signbit(x);
            sum += ((a2 == 0) ? w0 : w1)*iw*x;
          }
        }
        v = any ? sum : Real(-0.0);
      }
      lsb_(lyt_(e,6) + static_cast<int64_t>(q)*nh + h) = v;
    });
  }
  ScFvcLayXfer();
  }
  if (!bhd) {hostpump::Behind(); bhd = true;}   // (queued host copies go behind the pass: rays_td_old = host)
  if (nlv > 0) {
  auto pol = FvcPol(DevExeSpace(), std::min(nsl, nlv), tsz, vl)
                 .set_scratch_size(1, Kokkos::PerTeam(rgb + fsb))
                 .set_scratch_size(0, Kokkos::PerTeam(CellView::shmem_size(tsz)));
  Kokkos::parallel_for("vet_fvc_pass", pol,
  KOKKOS_LAMBDA(const FvcPol::member_type &tm) {
    const int64_t pcb = static_cast<int64_t>(tm.league_rank())*pcw;   // (its cache slot)
    // (the team's ring, once: a scratch View allocates from the team's pool at each
    // construction, so it is made outside the tile loop)
    RgView rg_(tm.team_scratch(1), nrg);
    RgView fs_(tm.team_scratch(1), nfs);
    CellView gcv_(tm.team_scratch(0), tsz);
    auto tile = [&](const int lg) {
    const int m = lg/ntile, T = lg % ntile;
    const int Tc[3] = {T % nt1, (T/nt1) % nt2, T/(nt1*nt2)};
    if (wcol > 1 && tcl_(lg) != clr) {return;}
    if (cut_ && Tc[0]*t1 < cb_(m)) {return;}
    const int ntc[3] = {nt1, nt2, nt3};
    // (32-bit: the ring is one team's, 9 tf maxo entries)
    auto ridx = [&](const int dl, const int a, const int col, const int pos) -> int {
      return ((a*tf + col)*3 + (pos % 3))*maxo + dl;
    };
    auto fidx = [&](const int par, const int mm, const int TT, const int d, const int a,
                    const int col) -> int64_t {
      return (frm_(mm, TT)*ptot + po_[a] + col)*n + d + 0*par;
    };
    // column of axis a from tile-local (unmirrored) coordinates
    auto colof = [&](const int a, const int it, const int jt, const int kt) -> int {
      return (a == 0) ? (jt + tt[1]*kt) : ((a == 1) ? (it + tt[0]*kt) : (it + tt[0]*jt));
    };
    // (the cell's face S (line-3u): S_c, chi_c and the slopes dsl per axis depend on the
    // cell, not on the octant: made once per tile and launch for the tile's cells, in
    // team scratch fs_ (5 Reals per cell, tile-local unmirrored order), read by every
    // octant's levels; the same expressions, so the same bits (was per cell and octant,
    // with 6 neighbour reads and up to 14 exp each time)
    bool fsn = !wave;
    if (wave) {
      for (int o = 0; o < 8; ++o) {
        if (oo_(o+1) == oo_(o)) {continue;}
        if (wlt_(lg*8 + o) == wl) {fsn = true;}   // (FvcWaveLevels)
      }
    }
    if (fsn) {
      tm.team_barrier();   // (the previous tile's levels are done with fs_)
      Kokkos::parallel_for(Kokkos::TeamThreadRange(tm, tt[0]*tt[1]*tt[2]), [&](const int q) {
          const int ut[3] = {q % tt[0], (q/tt[0]) % tt[1], q/(tt[0]*tt[1])};
          const int ib = Tc[0]*tt[0] + ut[0];          // block-local x1
          const int i = is + ib;
          const int jb = wb + Tc[1]*tt[1] + ut[1];     // band
          const int kb = wb + Tc[2]*tt[2] + ut[2];
          // the S gradient's neighbours: inside the block, or across a block face with a
          // neighbour (the band); a physical face: missing
          const bool hx[3][2] = {
            {ib > 0 || nb_(m,0) >= 0 || nb_(m,0) == -3,
             ib < nx1 - 1 || nb_(m,1) >= 0 || nb_(m,1) == -3},
            {act2 && (jb > wb || nb_(m,2) >= 0), act2 && (jb < wb + nx2 - 1 || nb_(m,3) >= 0)},
            {act3 && (kb > wb || nb_(m,4) >= 0), act3 && (kb < wb + nx3 - 1 || nb_(m,5) >= 0)}};
          const Real lsc = cs_(m,1,kb,jb,i);
          const Real lcc = cs_(m,0,kb,jb,i);
          // (the cell's comoving S and chi: once per cell, not per direction lane)
          const Real s0cc = exp(lsc), chcc = exp(lcc);
          // (lateral neighbours across a block face: the owner's interior, as the band
          // may be unfilled for on-rank owners (vgd_raw)); out: block, band j, k
          auto nbc = [&](const int dk, const int dj, int &mm, int &jj, int &kk) {
            mm = m; kk = kb + dk; jj = jb + dj;
            if (G::kSeam && geo.Nbc(m, kk, jj, mm, kk, jj)) {return;}   // (a cs seam)
            if (jj < wb) {mm = nb_(m,2); jj += nx2;}
            if (jj >= wb + nx2) {mm = nb_(m,3); jj -= nx2;}
            if (kk < wb) {mm = nb_(m,4); kk += nx3;}
            if (kk >= wb + nx3) {mm = nb_(m,5); kk -= nx3;}
          };
          // the cell's S: linear in optical depth between ONE S per face (line-3u, audit
          // l3s item 1), S_f = (t_nb S_c + t_c S_nb)/(t_c + t_nb), t = chi L the cells'
          // optical depths across the face (L: x1 the width, lateral 1: there the two
          // widths are equal (cart, sp) or nearly (cs), so both sides form the same
          // number), shared by both cells: no face jump of S, which became a spurious
          // flux growing with tau_cell (1-D: 1.39 at tau_cell 4, 13x at 80); exact for S
          // linear in tau whatever the chi contrast or the grid stretch. Per axis the
          // cell's S has the slope of its two face values, dsl = S_hi - S_lo, about its
          // mean S_c: the gas's cell value is its cell mean, so the profile keeps it
          // (was smc = S_c + sum_a ((S_lo + S_hi)/2 - S_c), which for a curved S is
          // S_c + S''L^2/4, not the cell mean: on m35 sp the E rows took it through
          // fvc_dsb and settled at a T^4 (1 + 4.8e-6), the radiation force 5e-6 high;
          // the profile now meets its neighbour's at a face within dm_i+1 - dm_i, third
          // order in a smooth star, 0 for S linear in tau), unless MC limits the axis (a
          // jump of S: there the limited slope).
          // A physical face (no neighbour): S linear in tau through S_c, the other face's
          // value extrapolated (mean S_c), as FvcInnerDiffusion's face. Comoving S and
          // chi, per cell (each lane its Gamma^-4, as before). The neighbours: the
          // owner's interior, or a remote neighbour's record (S, chi L): one decision
          // per read, the same numbers on every layout and rank count
          Real dsl[3] = {0.0, 0.0, 0.0};   // comoving S_hi - S_lo per axis
          {
            const Real s0c = s0cc;
            // (x1: across a block face the owner's interior, the decision hx's: the slab's
            // x1 ghosts of S are not filled; was block-local, so layouts differed)
            auto x1n = [&](const int s, Real &sv, Real &tv) {
              int mm = m, ii = i + s;
              // (a 2:1 layer interface: the own x1 ghost of the source (LayerBV: a finer
              // side the coarse cell's ln chi, ln S, a coarser one its children's mean,
              // VetRaySourceEnd) with the other layer's x1 width there)
              const bool lyx = (ii < is && nb_(m,0) == -3) ||
                               (ii >= is + nx1 && nb_(m,1) == -3);
              if (!lyx && ii < is) {mm = nb_(m,0); ii += nx1;}
              if (!lyx && ii >= is + nx1) {mm = nb_(m,1); ii -= nx1;}
              if (mm >= nmb) {
                const int64_t hc = hcl(mm - nmb, ii - is, jb - wb, kb - wb);
                sv = exp(hat(mm - nmb, 0, hc, 0));
                tv = hat(mm - nmb, 5, hc, 0);
              } else {
                sv = exp(cs_(mm,1,kb,jb,ii));
                tv = exp(cs_(mm,0,kb,jb,ii))*(x1f_(mm,ii+1) - x1f_(mm,ii));
              }
            };
            auto lsn = [&](const int dk, const int dj, Real &sv, Real &tv) {
              int mm, jj, kk;
              nbc(dk, dj, mm, jj, kk);
              if (mm >= nmb) {
                const int64_t hc = hcl(mm - nmb, i - is, jj - wb, kk - wb);
                sv = exp(hat(mm - nmb, 0, hc, 0));
                tv = hat(mm - nmb, 5, hc, 0);
              } else {
                sv = exp(cs_(mm,1,kk,jj,i));
                tv = exp(cs_(mm,0,kk,jj,i));
              }
            };
            const Real tc[3] = {chcc*(x1f_(m,i+1) - x1f_(m,i)), chcc, chcc};
            // (the face value from the cell and a neighbour; no optical depth on either
            // side (chi = 0): the plain mean, S does not matter there)
            auto fsv = [&](const int a, const Real sv, const Real tv) -> Real {
              const Real dn = tc[a] + tv;
              return (dn > 0.0) ? (tv*s0c + tc[a]*sv)/dn : 0.5*(s0c + sv);
            };
            Real tot = 0.0;
            for (int a = 0; a < 3; ++a) {
              const bool hm = hx[a][0], hp = hx[a][1];
              if (cons || !(hm || hp)) {continue;}
              Real sv, tv, slo = s0c, shi = s0c;
              if (hm) {
                if (a == 0) {x1n(-1, sv, tv);
                } else {lsn((a == 2) ? -1 : 0, (a == 1) ? -1 : 0, sv, tv);}
                slo = fsv(a, sv, tv);
              }
              if (hp) {
                if (a == 0) {x1n(1, sv, tv);
                } else {lsn((a == 2) ? 1 : 0, (a == 1) ? 1 : 0, sv, tv);}
                shi = fsv(a, sv, tv);
              }
              if (hm && hp) {
                // (MC on the half-cell differences: the cell's own profile may not
                // overshoot its face values; where it would (a T jump: a hot cell beside
                // a cold or empty one, whose S the tau weights would pull into the hot
                // cell) the limited slope about S_c, the cell's own mean)
                const Real cen = shi - slo, up = 4.0*(shi - s0c), dn = 4.0*(s0c - slo);
                const bool mo = (cen > 0.0 && up > 0.0 && dn > 0.0) ||
                                (cen < 0.0 && up < 0.0 && dn < 0.0);
                const bool unl = mo && fabs(cen) <= fabs(up) && fabs(cen) <= fabs(dn);
                dsl[a] = !mo ? 0.0 : (unl ? cen : ((fabs(up) < fabs(dn)) ? up : dn));
              } else {
                dsl[a] = hm ? 2.0*(s0c - slo) : 2.0*(shi - s0c);
              }
              tot += fabs(dsl[a]);
            }
            // (positivity: S >= 0 over the whole cell, |x| <= half a cell per axis: the
            // cell's deviations from S_c scaled by one factor where its lowest corner
            // would be negative (the face values are >= 0; an S maximum's means can
            // pull the corner down))
            if (s0c - 0.5*tot < 0.0) {
              const Real f = s0c/(0.5*tot);
              for (int a = 0; a < 3; ++a) {dsl[a] *= f;}
            }
          }
          Kokkos::single(Kokkos::PerThread(tm), [&]() {
            fs_(5*q) = s0cc; fs_(5*q + 1) = chcc;
            for (int a = 0; a < 3; ++a) {fs_(5*q + 2 + a) = dsl[a];}
          });
      });
      tm.team_barrier();
    }
    for (int o = 0; o < 8; ++o) {
      const int d0 = oo_(o), nd = oo_(o+1) - d0;
      if (nd == 0) {continue;}
      const int sg[3] = {(o & 1) ? -1 : 1, (o & 2) ? -1 : 1, (o & 4) ? -1 : 1};
      if (wave && wlt_(lg*8 + o) != wl) {continue;}   // (FvcWaveLevels)
      const bool act[3] = {true, act2, act3};
      // the in-order entry / exit face of each axis
      const int gin[3] = {(sg[0] > 0) ? 0 : 1, (sg[1] > 0) ? 2 : 3, (sg[2] > 0) ? 4 : 5};
      const int gou[3] = {gin[0] ^ 1, gin[1] ^ 1, gin[2] ^ 1};
      // (0) the pair cache: the tile's columns (x1, theta) for the octant's directions,
      // read by the levels after the barrier below
      if (kPc) {
        Kokkos::parallel_for(Kokkos::TeamThreadRange(tm, pcc), [&](const int cq) {
          const int ib = Tc[0]*tt[0] + cq % tt[0];
          const int jb = wb + Tc[1]*tt[1] + cq/tt[0], kb = wb + Tc[2]*tt[2];   // (cq/t1 0: cart)
          typename G::Cell gc_;
          geo.CellInit(m, is + ib, ib, jb, kb, gc_);
          Kokkos::single(Kokkos::PerThread(tm), [&]() {
            reinterpret_cast<typename G::Cell *>(&pc_(pcb + pcc*pcs))[cq] = gc_;
          });
          Kokkos::parallel_for(Kokkos::ThreadVectorRange(tm, nd), [&](const int dl) {
            const int d = od_(d0 + dl);
            const Real nr[3] = {dir_(d,0), act2 ? dir_(d,1) : 0.0, act3 ? dir_(d,2) : 0.0};
            Real nva[3];
            FvcCleanDir(nr, nva);   // (as the lane's)
            const int64_t b0 = pcb + cq*pcs;
            int npr = 0;
            geo.PairsEach(gc_, nva, [&](const int q, const int g, const int f, const Real a,
                                        const Real l, const Real *xi, const Real *xe) {
              const int64_t b = b0 + (1 + q*kPcF)*maxo + dl;
              pc_(b) = g + 8*f;
              pc_(b + maxo) = a;
              pc_(b + 2*maxo) = l;
              pc_(b + 3*maxo) = xi[(g/2 + 1) % 3];
              pc_(b + 4*maxo) = xi[(g/2 + 2) % 3];
              for (int u = 0; u < 3; ++u) {pc_(b + (5 + u)*maxo) = xe[u];}
              npr = q + 1;
            });
            pc_(b0 + dl) = npr;
          });
        });
      }
      // (1) the ring's position 0: the tile's inflow planes
      Kokkos::parallel_for(Kokkos::TeamThreadRange(tm, 3*tf), [&](const int q) {
       Kokkos::parallel_for(Kokkos::ThreadVectorRange(tm, nd), [&](const int dl) {
        const int a = q/tf, col = q % tf;
        const int d = od_(d0 + dl);
        const Real nr[3] = {dir_(d,0), act2 ? dir_(d,1) : 0.0, act3 ? dir_(d,2) : 0.0};
        Real nc[3];
        FvcCleanDir(nr, nc);
        if (!act[a] || (!G::kAll && nc[a] == 0.0)) {return;}
        const int tb = (a == 0) ? tt[1] : tt[0];
        const int tc = (a == 2) ? tt[1] : tt[2];
        const int cb = col % tb, cc = col/tb;
        if (cc >= tc) {return;}
        Real v = 0.0;
        int Tu[3] = {Tc[0], Tc[1], Tc[2]};
        Tu[a] -= sg[a];
        int mu = m;
        bool phys = false;
        const bool xbl = (Tu[a] < 0 || Tu[a] >= ntc[a]);   // (across the block face)
        const int fb = 2*a + ((sg[a] > 0) ? 0 : 1);
        bool lyi = false;   // (a 2:1 layer interface: the staging's, fvc_lys)
        if (xbl) {
          const int f = fb;
          mu = nb_(m,f);
          if (mu == -3) {
            lyi = true;
          } else if (mu < 0) {
            phys = true;
          } else {
            Tu[a] = (sg[a] > 0) ? ntc[a] - 1 : 0;
          }
        }
        // a cs panel seam: the neighbour's exit plane (its face fn, its axis, its
        // directions) through the seam's composite row, into this cell's frame
        const bool sea = G::kSeam && xbl && !phys && !lyi && geo.Seam(m, fb);
        if (sea) {
          const int ut1[3] = {(a == 0) ? ((sg[0] > 0) ? 0 : tt[0] - 1) : cb,
                              (a == 1) ? ((sg[1] > 0) ? 0 : tt[1] - 1) : ((a == 0) ? cb : cc),
                              (a == 2) ? ((sg[2] > 0) ? 0 : tt[2] - 1) : cc};
          const int ib1 = Tc[0]*tt[0] + ut1[0];
          const int jb1 = wb + Tc[1]*tt[1] + ut1[1], kb1 = wb + Tc[2]*tt[2] + ut1[2];
          int mm = m, jj = jb1 - ((a == 1) ? sg[1] : 0), kk = kb1 - ((a == 2) ? sg[2] : 0);
          geo.Nbc(m, kk, jj, mm, kk, jj);
          const int an = geo.SeamFn(m, fb)/2;
          const int jt = (jj - wb) % tt[1], kt = (kk - wb) % tt[2], it = ib1 % tt[0];
          const int Tn = ib1/tt[0] + nt1*((jj - wb)/tt[1] + nt2*((kk - wb)/tt[2]));
          const int cn = colof(an, it, jt, kt);
          const int i1 = is + ib1;
          Real ncr[3];
          geo.CartAt(m, kb1, jb1, dir_(d,0), dir_(d,1), dir_(d,2), ncr);
          const Real g1 = ScGam(bv_, dop_, m, kb1 + bko, jb1 + bjo, i1, ncr[0], ncr[1],
                                ncr[2]);
          const Real gs1 = 1.0/SQR(SQR(g1));
          const bool rem = mm >= nmb;   // (a remote neighbour: its record)
          const int64_t hc = rem ? hcl(mm - nmb, ib1, jj - wb, kk - wb) : 0;
          auto fre = [&](const int e) -> Real {
            return rem ? hat(mm - nmb, 4, hc, e) : fr_(fidx(pin, mm, Tn, e, an, cn));
          };
          // (the lagged part times the neighbour's rho of its seam face fn, as xnb's)
          const int fns = geo.SeamFn(m, fb);
          const Real rs = !urho ? 1.0
              : (rem ? Real(hrb_(hr_(mm - nmb,4) + int64_t(hr_(mm - nmb,3))*(kFvcHh + 5 + 4*n) + hc))
                     : rf_(mm,fns - 2,kk - wb,jj - wb,i1 - is));
          auto xne = [&](const int e) -> Real {   // (its X^n, else its S: lagged)
            Real g = -1.0;
            if (tdk_.q != 0.0 && !xns0) {
              g = rem ? hat(mm - nmb, 1, hc, e) : tdg(mm, i1, jj - wb, kk - wb, e);
            }
            return rs*((g >= 0.0) ? g
                       : exp(rem ? hat(mm - nmb, 0, hc, 0) : cs_(mm,1,kk,jj,i1))*gs1);
          };
          // (I^n's own moments: the neighbour's X^n through the seam row, planes untouched)
          v = memo ? geo.SeamIn(m, fb, jb1, kb1, d, xne, xne)
                   : geo.SeamIn(m, fb, jb1, kb1, d, fre, xne);
        } else if (lyi) {
          // (the other layer's exit (memo: its X^n) through the interface, ScX1Layer's
          // rule: a coarser reader the area mean of its 2 x 2 children, a finer one its
          // coarse cell's; one read, the same on every layout and rank count)
          const int sd = fb & 1, bo = lyo_(2*(2*m + sd)), W = lyo_(2*(2*m + sd) + 1);
          const int jc = Tc[1]*tt[1] + cb, kc = Tc[2]*tt[2] + cc;
          const bool fin = W < nx2;
          const int js2 = fin ? jc/2 : jc, ks2 = (fin && act3) ? kc/2 : kc;
          v = lys_(bo + (static_cast<int64_t>(ks2)*W + js2)*lynh_[sd] + lyd_(d));
        } else if (!phys && memo) {
          // (I^n's own moments: the upwind cell's exit value is its X^n_d, as inside the
          // tile; the planes keep the walk's solve)
          const int it = (a == 0) ? ((sg[0] > 0) ? 0 : tt[0] - 1) : cb;
          const int jt = (a == 0) ? cb : ((a == 1) ? ((sg[1] > 0) ? 0 : tt[1] - 1) : cc);
          const int kt = (a == 2) ? ((sg[2] > 0) ? 0 : tt[2] - 1) : cc;
          int iu[3] = {Tc[0]*tt[0] + it, Tc[1]*tt[1] + jt, Tc[2]*tt[2] + kt};
          const int nxa[3] = {nx1, nx2, nx3};
          iu[a] -= sg[a];
          if (iu[a] < 0) {iu[a] += nxa[a];}
          if (iu[a] >= nxa[a]) {iu[a] -= nxa[a];}
          const bool rem = mu >= nmb;   // (a remote neighbour: its record)
          const int64_t hc = rem ? hcl(mu - nmb, iu[0], iu[1], iu[2]) : 0;
          const Real g = rem ? hat(mu - nmb, 1, hc, d) : tdg(mu, is + iu[0], iu[1], iu[2], d);
          if (g >= 0.0) {
            v = g;
          } else if (rem) {   // (its S over its Gamma^4, made by the owner)
            v = hat(mu - nmb, 2, hc, d);
          } else {   // (no stored I^n: S, as the cell's own memory)
            Real ncr[3];
            geo.CartAt(mu, wb + iu[2], wb + iu[1], nr[0], dir_(d,1), dir_(d,2), ncr);
            const Real gu = ScGam(bv_, dop_, mu, wb + iu[2] + bko, wb + iu[1] + bjo,
                                  is + iu[0], ncr[0], ncr[1], ncr[2]);
            v = exp(cs_(mu,1,wb + iu[2],wb + iu[1],is + iu[0]))/SQR(SQR(gu));
          }
        } else if (!phys && mu >= nmb) {   // (a remote upwind tile: its record's plane)
          const int x0 = (a == 0) ? 0 : Tc[0]*tt[0] + cb;
          const int x1 = (a == 0) ? Tc[1]*tt[1] + cb : ((a == 1) ? 0 : Tc[1]*tt[1] + cc);
          const int x2 = (a == 2) ? 0 : Tc[2]*tt[2] + cc;
          v = hat(mu - nmb, 4, hcl(mu - nmb, x0, x1, x2), d);
        } else if (!phys) {
          v = fr_(fidx(pin, mu, Tu[0] + nt1*(Tu[1] + nt2*Tu[2]), d, a, col));
        } else if (a == 0) {
          // the cell (k, j) of the boundary face
          const int jt = cb, kt = cc;
          const int j = wb + Tc[1]*tt[1] + jt, k = wb + Tc[2]*tt[2] + kt;
          if (sg[0] > 0) {
            if (emi) {
              Real b = 0.0;
              for (int qb = 0; qb < bmn_; ++qb) {
                const int kb = (bmi_.extent_int(2) > 1) ? k - wb : 0;
                if (d == bmr_[qb]) {b += bmi_(m,qb,kb,j - wb);}
              }
              v = FvcInnerEmit(iemit, b);
            } else {
              Real ncr[3];
              geo.CartAt(m, k, j, nr[0], dir_(d,1), dir_(d,2), ncr);
              const Real ga = ScGam(bv_, dop_, m, k + bko, j + bjo, is, ncr[0], ncr[1],
                                    ncr[2]);
              // (the first cell's own face S and slope, as its pieces take them: the
              // comoving S and chi dr of the first two shells, its Gamma)
              const Real iga = 1.0/ga;
              v = FvcInnerDiffusion(exp(cs_(m,1,k,j,is)), exp(cs_(m,1,k,j,is+1)),
                                    exp(cs_(m,0,k,j,is))*(x1f_(m,is+1) - x1f_(m,is)),
                                    exp(cs_(m,0,k,j,is+1))*(x1f_(m,is+2) - x1f_(m,is+1)),
                                    SQR(SQR(iga)), iga, dir_(d,0));
            }
          } else {
            v = FvcTopInflow(tbh, itop);
          }
        } else {
          v = FvcVacuum<Real>();
        }
        rg_(ridx(dl, a, col, 0)) = v;
       });
      });
      tm.team_barrier();
      // (2) the levels
      for (int L = 0; L < nlev; ++L) {
        const int c0 = lo_(L), nc = lo_(L+1) - c0;
        Kokkos::parallel_for(Kokkos::TeamThreadRange(tm, nc), [&](const int cq) {
          const int pm3[3] = {lv_(c0 + cq,0), lv_(c0 + cq,1), lv_(c0 + cq,2)};  // mirrored
          int ut[3];   // tile-local unmirrored
          for (int a = 0; a < 3; ++a) {
            ut[a] = (sg[a] > 0) ? pm3[a] : tt[a] - 1 - pm3[a];
          }
          const int ib = Tc[0]*tt[0] + ut[0];          // block-local x1
          const int i = is + ib;
          const int jb = wb + Tc[1]*tt[1] + ut[1];     // band
          const int kb = wb + Tc[2]*tt[2] + ut[2];
          const int jm = jb + bjo, km = kb + bko;      // mesh
          // the S gradient's neighbours: inside the block, or across a block face with a
          // neighbour (the band); a physical face: missing
          const bool hx[3][2] = {
            {ib > 0 || nb_(m,0) >= 0 || nb_(m,0) == -3,
             ib < nx1 - 1 || nb_(m,1) >= 0 || nb_(m,1) == -3},
            {act2 && (jb > wb || nb_(m,2) >= 0), act2 && (jb < wb + nx2 - 1 || nb_(m,3) >= 0)},
            {act3 && (kb > wb || nb_(m,4) >= 0), act3 && (kb < wb + nx3 - 1 || nb_(m,5) >= 0)}};
          // (S_c, chi_c and the slopes: the tile's staged values, fs_ above)
          const int fq = 5*(ut[0] + tt[0]*(ut[1] + tt[1]*ut[2]));
          const Real s0cc = fs_(fq), chcc = fs_(fq + 1);
          const Real dsl[3] = {fs_(fq + 2), fs_(fq + 3), fs_(fq + 4)};
          // (lateral neighbours across a block face: the owner's interior, as the band
          // may be unfilled for on-rank owners (vgd_raw)); out: block, band j, k
          auto nbc = [&](const int dk, const int dj, int &mm, int &jj, int &kk) {
            mm = m; kk = kb + dk; jj = jb + dj;
            if (G::kSeam && geo.Nbc(m, kk, jj, mm, kk, jj)) {return;}   // (a cs seam)
            if (jj < wb) {mm = nb_(m,2); jj += nx2;}
            if (jj >= wb + nx2) {mm = nb_(m,3); jj -= nx2;}
            if (kk < wb) {mm = nb_(m,4); kk += nx3;}
            if (kk >= wb + nx3) {mm = nb_(m,5); kk -= nx3;}
          };
          typename G::Cell &gc_ = gcv_(tm.team_rank());
          Kokkos::single(Kokkos::PerThread(tm), [&]() {
            if (kPc) {   // (the column's cell, at its own k)
              const int cq = ut[0] + ((G::kPcK == 2) ? tt[0]*ut[1] : 0);
              gc_ = reinterpret_cast<const typename G::Cell *>(&pc_(pcb + pcc*pcs))[cq];
              geo.CellK(m, kb, gc_);
            } else {
              geo.CellInit(m, i, ib, jb, kb, gc_);
            }
          });
          // (per cell, not per lane: S's slope per unit length, 1/chi, the gas's beta
          // and 1/sqrt(1 - beta^2) (ScGam's), so a lane divides once, by its Gamma)
          Real dsh[3];
          for (int a = 0; a < 3; ++a) {dsh[a] = dsl[a]/geo.Hw(gc_, a);}
          const Real ichc = (chcc > 0.0) ? 1.0/chcc : 0.0;
          Real bvc[3] = {0.0, 0.0, 0.0}, isb = 1.0;
          if (dop_) {
            for (int c = 0; c < 3; ++c) {bvc[c] = bv_(m,c,km,jm,i);}
            isb = 1.0/sqrt(1.0 - (bvc[0]*bvc[0] + bvc[1]*bvc[1] + bvc[2]*bvc[2]));
          }
          const bool hie[3] = {ib == nx1 - 1, act2 && jb == wb + nx2 - 1,
                               act3 && kb == wb + nx3 - 1};
          int coln[3];
          for (int a = 0; a < 3; ++a) {coln[a] = colof(a, ut[0], ut[1], ut[2]);}
          // the memory X^n of the lateral neighbour across face F (2..5) for direction e
          // (an against-order entry and the cross-octant remap part: lagged), else S;
          // a physical face: none (vacuum walls; the poles have no area)
          // (the lateral neighbours' rho_F of their face toward this cell: per cell)
          Real rho[4] = {1.0, 1.0, 1.0, 1.0};
          // (nvcc: an extended lambda may not first-capture inside if constexpr, where
          // book and lane use these)
          const auto &rnw = rn_;
          const bool urw = urho, vlw = vil;
          (void) rnw; (void) urw; (void) vlw;
          // (the lateral neighbour across face F: its cell, record cell and X^n slot,
          // made once per face for rho and every lane's xnb reads)
          const bool xmo = tdk_.q != 0.0 && !xns0;
          int fmm[4] = {0, 0, 0, 0}, fjj[4] = {0, 0, 0, 0}, fkk[4] = {0, 0, 0, 0};
          int fms[4] = {-1, -1, -1, -1};
          int64_t fhc[4] = {0, 0, 0, 0};
          for (int F = 2; F < 6; ++F) {
            const int a = F/2, s = (F & 1) ? 1 : -1;
            if (!hx[a][F & 1]) {continue;}
            int mm, jj, kk;
            nbc((a == 2) ? s : 0, (a == 1) ? s : 0, mm, jj, kk);
            fmm[F - 2] = mm; fjj[F - 2] = jj; fkk[F - 2] = kk;
            if (mm >= nmb) {
              fhc[F - 2] = hcl(mm - nmb, i - is, jj - wb, kk - wb);
            } else if (xmo) {
              fms[F - 2] = tdk_.s(mm);
            }
          }
          if (urho) {
            for (int F = 2; F < 6; ++F) {
              const int a = F/2;
              if (!hx[a][F & 1]) {continue;}
              const int mm = fmm[F - 2], jj = fjj[F - 2], kk = fkk[F - 2];
              const int r = mm - nmb;
              // (its face toward this cell: F ^ 1, across a cs panel seam the seam's fn)
              int fnb = F ^ 1;
              if constexpr (G::kSeam) {
                const bool edg = (F == 2) ? jb == wb : ((F == 3) ? jb == wb + nx2 - 1
                               : ((F == 4) ? kb == wb : kb == wb + nx3 - 1));
                if (edg && geo.Seam(m, F)) {fnb = geo.SeamFn(m, F);}
              }
              rho[F - 2] = (mm >= nmb)
                  ? hrb_(hr_(r,4) + int64_t(hr_(r,3))*(kFvcHh + 5 + 4*n) + fhc[F - 2])
                                       : rf_(mm,fnb - 2,kk - wb,jj - wb,i - is);
            }
          }
          auto xnb = [&](const int F, const int e, const Real snb) -> Real {
            (void) snb;
            const int a = F/2;
            if ((a == 1 && !hx[1][F & 1]) || (a == 2 && !hx[2][F & 1]) || a == 0) {
              return 0.0;
            }
            const int f = F - 2;
            const Real rf = rho[f];
            const int mm = fmm[f], jj = fjj[f], kk = fkk[f];
            const bool rem = mm >= nmb;   // (a remote neighbour: its record)
            const int64_t hc = fhc[f];
            Real g = -1.0;
            if (xmo) {
              g = rem ? hat(mm - nmb, 1, hc, e) : tdgs(fms[f], i, jj - wb, kk - wb, e);
            } else if (vil) {
              // (no memory, q = 0: the static and steady builds: the neighbour's latest
              // cell mean of the walk, as X^n is in a time step, not its S: in the thin
              // top S << I, and S(T(E)) made the steady passes a slow lambda iteration)
              g = rem ? hat(mm - nmb, 3, hc, e) : Real(vi_(mm,e,kk,jj,i));
            }
            return rf*((g >= 0.0) ? g
                       : exp(rem ? hat(mm - nmb, 0, hc, 0) : cs_(mm,1,kk,jj,i))*snb);
          };
          // (the octant's directions on the vector lanes; the cell's sums reduced over
          // them in a fixed tree)
          // (the sums: low faces 0..11, sbar 12, X^n 13, a block's high faces 14..25; a
          // cell without a high block face reduces only the first 14 over the lanes)
          auto lane = [&](const int dl, auto &ac) {
            const int d = od_(d0 + dl);
            const Real nv[3] = {dir_(d,0), dir_(d,1), dir_(d,2)};
            const Real wd = dir_(d,3);
            Real gc = 1.0, ig = 1.0;   // (ScGam, its beta per cell; 1/Gamma)
            if (dop_) {
              Real ncr[3];
              geo.Cart(gc_, nv, ncr);
              gc = (1.0 - (ncr[0]*bvc[0] + ncr[1]*bvc[1] + ncr[2]*bvc[2]))*isb;
              ig = 1.0/gc;
            }
            const Real gs = SQR(SQR(ig));
            const Real chi = chcc*gc;
            const Real s0 = s0cc*gs;
            const Real sm = s0;   // (the S profile's cell mean, S_c: its anchor)
            Real gS[3];
            for (int a = 0; a < 3; ++a) {gS[a] = dsh[a]*gs;}
            const Real nr[3] = {nv[0], act2 ? nv[1] : 0.0, act3 ? nv[2] : 0.0};
            Real nva[3];
            FvcCleanDir(nr, nva);   // (the shared rule: as the pairs and the octant)
            const Real sl = (gS[0]*nva[0] + gS[1]*nva[1] + gS[2]*nva[2])*(ichc*ig);
            // the memory (ScTdK: q, the stored X^n, else S)
            Real q = tdk_.q, xn = s0;
            if (q != 0.0) {
              const Real g = tdg(m, i, jb - wb, kb - wb, d);
              if (g >= 0.0 && !xns0) {xn = g;}
            }
            signed char cls[6];
            geo.Cls(gc_, nva, gin, cls);
            // the in-order entry faces: value and in-plane slopes (per cell, mirrored);
            // against-order entries (sp): the neighbour's X^n through the composite row
            Real i0[3] = {0.0, 0.0, 0.0}, slp[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0},
                                                      {0.0, 0.0, 0.0}};
            Real ilg[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
            for (int a = 0; a < 3; ++a) {
              if (!act[a]) {continue;}
              if (G::kAll && cls[gou[a]] == 1) {   // (lagged: never on cart)
                auto xl = [&](const int e) -> Real {return xnb(gou[a], e, gs);};
                ilg[gou[a]] = geo.Remap(a) ? geo.CompLag(gc_, gou[a], d, xl) : xl(d);
              }
              if (cls[gin[a]] != 1) {continue;}
              const int p = pm3[a];
              const Real raw = rg_(ridx(dl, a, coln[a], p));
              if (geo.Remap(a)) {
                auto rl = [&](const int e) -> Real {return rg_(ridx(odi_(e), a, coln[a], p));};
                auto xl = [&](const int e) -> Real {return xnb(gin[a], e, gs);};
                i0[a] = geo.Comp(gc_, gin[a], d, rl, xl);
              } else {
                i0[a] = raw;
              }
              for (int b = 0; b < 3; ++b) {
                if (b == a || !act[b]) {continue;}
                // in-plane neighbours along b, mirrored lower (upwind) and upper: the raw
                // (same index) values; the slope is scaled by i0/raw below (sp); across
                // a tile edge (the neighbour tile rests: two colours) the own face value
                // moved by the cell means' step (exact for a linear field); none at a
                // physical face
                const int pb = pm3[b];
                if (nosl) {continue;}
                const bool elo = (pb == 0), ehi = (pb == tt[b] - 1);
                if ((noedge && (elo || ehi)) || (nox1sl && b == 0)) {continue;}
                const int sdl = (sg[b] > 0) ? 0 : 1;   // (the lower neighbour's side)
                if ((elo && !hx[b][sdl]) || (ehi && !hx[b][1 - sdl])) {continue;}
                // (a 2:1 layer interface along x1: no step of the other layer's memory
                // (its cells are not this grid's): no slope along x1, both sides one
                // decision, as a physical face)
                if (b == 0 && ((elo && ib == ((sdl == 0) ? 0 : nx1 - 1) &&
                                nb_(m,sdl) == -3) ||
                               (ehi && ib == ((sdl == 1) ? 0 : nx1 - 1) &&
                                nb_(m,1 - sdl) == -3))) {continue;}
                if (G::kSeam && b > 0) {   // (cs: none across a panel seam, as above)
                  const int pb0 = (b == 1) ? jb : kb, nxb = (b == 1) ? nx2 : nx3;
                  const bool slo = elo && (sdl == 0 ? pb0 == wb : pb0 == wb + nxb - 1) &&
                                   geo.Seam(m, 2*b + sdl);
                  const bool shi = ehi && (sdl == 1 ? pb0 == wb : pb0 == wb + nxb - 1) &&
                                   geo.Seam(m, 2*b + 1 - sdl);
                  if (slo || shi) {continue;}
                }
                // (a tile edge: the neighbour tile's cells of this pass are not there
                // where it runs later, and between builds vgd_i holds the solve's scratch
                // (the mem_arena, line-3l): the own face value moved by the step of the
                // cell memories X^n (else S Gamma^-4, as xnb's lagged entries): data of a
                // definite time level, the same at every tile edge, so every layout (the
                // tiles are the layout's), rank count and a restart agree)
                auto xstep = [&](const int sb) -> Real {   // X^n(cell + sb e_b) - X^n(cell)
                  int mm = m, ii = i, jj = jb, kk = kb;
                  if (b == 0) {ii += sb;} else if (b == 1) {jj += sb;} else {kk += sb;}
                  if (ii < is) {mm = nb_(m,0); ii += nx1;}
                  if (ii >= is + nx1) {mm = nb_(m,1); ii -= nx1;}
                  if (jj < wb) {mm = nb_(m,2); jj += nx2;}
                  if (jj >= wb + nx2) {mm = nb_(m,3); jj -= nx2;}
                  if (kk < wb) {mm = nb_(m,4); kk += nx3;}
                  if (kk >= wb + nx3) {mm = nb_(m,5); kk -= nx3;}
                  const bool rem = mm >= nmb;   // (a remote neighbour: its record)
                  const int64_t hc = rem ? hcl(mm - nmb, ii - is, jj - wb, kk - wb) : 0;
                  Real g = -1.0;
                  if (q != 0.0 && !xns0) {
                    g = rem ? hat(mm - nmb, 1, hc, d) : tdg(mm, ii, jj - wb, kk - wb, d);
                  }
                  const Real xv = (g >= 0.0) ? g
                      : exp(rem ? hat(mm - nmb, 0, hc, 0) : cs_(mm,1,kk,jj,ii))*gs;
                  return xv - xn;
                };
                int ul[3] = {ut[0], ut[1], ut[2]}, uu[3] = {ut[0], ut[1], ut[2]};
                ul[b] -= sg[b];
                uu[b] += sg[b];
                const Real vl = elo ? raw + xstep(-sg[b])
                    : rg_(ridx(dl, a, colof(a, ul[0], ul[1], ul[2]), p));
                // the upper (downwind along b) neighbour's own entry value at p is made in
                // this same level (not there yet): its nearest value of this pass, the
                // entry one cell upwind along a (p - 1; p 0: the inflow plane, exact).
                // Was that plus the own column's change raw - own(p - 1), which assumes the
                // light changes along a alike in both columns: wrong exactly at a beam's or
                // a shadow's edge (one column lit, the other dark), where it made slopes of
                // the wrong size and filled the shade (geo_graze_cart shade 1.133 -> 1.100,
                // L1 .080 -> .067 code-set, line-3z); cost 0 (one read less)
                const int cu = ehi ? 0 : colof(a, uu[0], uu[1], uu[2]);
                const Real vu = ehi ? raw + xstep(sg[b])
                    : rg_(ridx(dl, a, cu, (p == 0) ? 0 : p - 1));
                // (curved cells: a neighbour's or the lagged plane's slot that its writer
                // did not exit in order (-0) is no light of d: no slope along b, both
                // sides one decision; reading it as 0 put slopes of order raw into an
                // exact uniform field, cs uniform_E 2e-5)
                if (G::kAll) {
                  bool val = !Kokkos::signbit(raw) && (elo || !Kokkos::signbit(vl));
                  if (!ehi) {   // (the upper neighbour's slot: the one vu reads)
                    val = val && !Kokkos::signbit(vu);
                  }
                  if (!val) {continue;}
                }
                const Real dp0 = vu - raw, dm0 = raw - vl;
                const Real dp = dp0, dm = dm0;
                slp[a][b] = lmc ? fvcd::FvcMinmod(fvcd::FvcMinmod(2.0*dp, 2.0*dm), 0.5*(dp + dm))
                                : fvcd::FvcMinmod(dp, dm);
              }
              if (geo.Remap(a)) {
                const Real f = (raw > 0.0) ? i0[a]/raw : 0.0;
                for (int b = 0; b < 3; ++b) {slp[a][b] *= f;}
              }
              // (positivity: the face's linear profile >= 0 at its corners, |x_b| <= 1/2;
              // the lagged upper neighbour and the tile-edge step are estimates, so MC
              // alone does not bound it. The entry centroids tile the face: its mean,
              // the booked value, is unchanged)
              {
                const Real tot = 0.5*(fabs(slp[a][0]) + fabs(slp[a][1]) + fabs(slp[a][2]));
                if (tot > i0[a]) {
                  const Real f = (i0[a] > 0.0) ? i0[a]/tot : 0.0;
                  for (int b = 0; b < 3; ++b) {slp[a][b] *= f;}
                }
              }
            }
            // the pairs
            Real ofs[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, oa[6] = {0.0, 0.0, 0.0, 0.0,
                                                                  0.0, 0.0};
            Real ofm[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
            Real ibs = 0.0, ibm = 0.0, phs = 0.0, sbv = 0.0, vt = 0.0;
            // the memory's in-cell profile is the light's own: pair p's memory is
            // r phi_p (+ sl along the piece about its mean), phi_p = the pair's
            // self-consistent steady mean (Ibar with memory phi_p is phi_p), r = X^n V /
            // sum V_p phi_p, so the memory's cell mean is X^n exactly (the E rows' memory
            // sum_d w_d X^n_d is the rays' own), it is >= 0, and in steady light (X^n = the
            // cell mean) the memory term vanishes piece by piece: the steady state is the
            // steady transport whatever dt (a uniform X^n relaxed each pair toward the
            // cell mean, optical depth q l ~ 2 at c dt ~ dx: the 3-D shade's smearing)
            // the S profile's anchor (curved cells): its mean S_c at
            // the point this direction's
            // pieces sample on average, sum_p V_p (xe_p - l_p n/2)/V (each piece's S
            // mean is S at its midpoint), so the pieces' cell mean of S is S_c for any
            // linear S: S_c is the cell's mean (the gas's T_c), and the rays' J of a thick
            // cell is S_c, the E rows' E = a T^4, as the other closures have it.  The
            // curved cells' pairs (FvcCellPairs: an affine box balanced to the exact face
            // projections) put that point off the logical centre, radially +2.2e5 cm on
            // an m35 cell (dr 1.2e9 cm, r 9e11 cm; 1.3e5 .. 4e5 with the aspect ratio, cs
            // likewise and laterally up to 2e7 at np 16 corners), where S_c sat: sbar - S_c
            // = gS.delta < 0 in every cell of a star (S falls outward), fvc_dsb's E rows
            // emitted kP a T^4 (1 + r), r ~ -1e-6, below a T^4, the star cooled by 3e-7
            // in T at its first step and lost its pressure balance (m35 sp from IC: a
            // steady inward 1.7e-6 of the radiation force).  The box pairs of a
            // Cartesian cell sample the centre itself (|delta| < 1e-16 of the width per
            // direction): no anchor (bitwise)
            // (the pairs: the tile column's cached ones, kPcK 3 the cell's own on the fly;
            // curved cells walk them twice, the anchor's sum first)
            auto forpairs = [&](auto &&em) {
              if (kPc) {
                const int cq = ut[0] + ((G::kPcK == 2) ? tt[0]*ut[1] : 0);
                const int64_t b0 = pcb + cq*pcs + dl;
                const int npr = static_cast<int>(pc_(b0));
                for (int q = 0; q < npr; ++q) {
                  const int64_t b = b0 + (1 + q*kPcF)*maxo;
                  const int gf = static_cast<int>(pc_(b));
                  const int g = gf & 7, ag = g/2;
                  const Real ap = pc_(b + maxo), lp = pc_(b + 2*maxo);
                  Real xi[3];   // (on face g: its normal coordinate +-1/2, as built)
                  xi[ag] = (g & 1) ? 0.5 : -0.5;
                  xi[(ag + 1) % 3] = pc_(b + 3*maxo);
                  xi[(ag + 2) % 3] = pc_(b + 4*maxo);
                  const Real xe[3] = {pc_(b + 5*maxo), pc_(b + 6*maxo), pc_(b + 7*maxo)};
                  em(g, gf >> 3, ap, ap*lp, lp, xi, xe);
                }
              } else {
                geo.PairsEach(gc_, nva, [&](const int, const int g, const int f, const Real ap,
                                            const Real lp, const Real *xi, const Real *xe) {
                  em(g, f, ap, ap*lp, lp, xi, xe);
                });
              }
            };
            Real s0a = sm;
            if (G::kAll) {
              Real dv[3] = {0.0, 0.0, 0.0}, dvt = 0.0;
              forpairs([&](const int, const int, const Real, const Real vp, const Real lp,
                           const Real *, const Real *xe) {
                for (int a = 0; a < 3; ++a) {dv[a] += vp*(xe[a] - 0.5*lp*nva[a]);}
                dvt += vp;
              });
              if (dvt > 0.0) {s0a = sm - (gS[0]*dv[0] + gS[1]*dv[1] + gS[2]*dv[2])/dvt;}
            }
            auto pe2 = [&](const int g, const int f, const Real ap,
                                               const Real vp, const Real lp,
                                               const Real *xi, const Real *xe) {
              const int ag = g/2;
              Real iin;
              if (g == gin[ag]) {
                iin = i0[ag];
                for (int b = 0; b < 3; ++b) {
                  if (b != ag) {iin += slp[ag][b]*sg[b]*xi[b];}
                }
              } else {
                iin = ilg[g];
              }
              const Real sout = s0a + gS[0]*xe[0] + gS[1]*xe[1] + gS[2]*xe[2];
              Real ioa, iba, ioc, ibc, ios, ibs1, sbr;
              if (q < 0.0) {
                ioa = xn; iba = xn; ioc = 0.0; ibc = 0.0; ios = 0.0; ibs1 = 0.0;
                // (the pair's mean S, as FvcPieceLinMem's sbar: every build books the
                // same quantity into fvc_dsb; the exit point's S made dsb ~ chi dx
                // beta.grad S after a memo build, frozen into OldVector's fvc_er)
                sbr = sout - 0.5*sl*chi*lp;
              } else {
                FvcPieceLinMem(iin, chi, sout, sl, q, lp, ioa, iba, ioc, ibc, ios, ibs1,
                               sbr);
              }
              // (the memory's slope along the piece: S's relative slope, sg = sl/sbar,
              // so the memory r phi_p (1 + sg (tau - tau_mid)) has S's shape scaled to its
              // mean: >= 0 wherever S is (S >= 0 at both ends of every piece), so every
              // source of the piece is >= 0 and with I_in >= 0 so are I_out and Ibar
              // (line-3u; was S's absolute slope sl about r phi_p: negative where the
              // light is far below S, 3-60 % of the d128 lanes had Ibar < 0, the closure's
              // sets unrealisable); thick light (I = S, r = 1) the same as before)
              // (the relative slope about S, or about the light where the light exceeds S
              // by more than S's own change per optical depth |sl| (the most a diffusion
              // field's I - S reaches, |mu dS/dtau|): thin cells beside a source, where S
              // ~ 1e-10 of the light, would else get a light-sized memory slope from a tiny,
              // e.g. gas-heated, S gradient (geo_clump_cs star 7e-4: the gas-coupled arm's
              // thin T moves 4 % and S's shape with it); the thick limit keeps sl/sbar; still
              // >= 0 since |sl|/sref <= |sl|/sbar)
              const Real ph0 = iba/(1.0 - ibc);   // (phi_p without slope; 1 - ibc > 0)
              const Real sref = fmax(sbr, ph0 - fabs(sl));
              Real sgm = (sref > 0.0) ? sl/sref : 0.0;
              Real dnm = 1.0 - ibc - sgm*ibs1;
              if (!(dnm > 0.0)) {sgm = 0.0; dnm = 1.0 - ibc;}
              // (phi_p: Ibar_p = iba + phi_p (ibc + sg ibs1) = phi_p; 1 - ibc >= e^-T > 0)
              Real php = iba/dnm;
              if (dbgx && q >= 0.0) {   // (diagnostic: phi_p with the inflow X^n)
                Real t0, t1, t2, t3, t4, t5, t6;
                FvcPieceLinMem(xn, chi, sout, sl, q, lp, t0, t1, t2, t3, t4, t5, t6);
                const Real dx = 1.0 - t3 - sgm*t5;
                php = (dx > 0.0) ? t1/dx : t1/(1.0 - t3);
              }
              ofs[f] += ap*ioa;
              ofm[f] += ap*php*(ioc + sgm*ios);
              oa[f] += ap;
              ibs += vp*iba;
              ibm += vp*php*(ibc + sgm*ibs1);
              phs += vp*php;
              sbv += vp*sbr;
              vt += vp;
              if (dbgp && !(fabs(ioa) < 1.0e3)) {
                printf("FVCPIECE i %d j %d k %d d %d g %d f %d iin %.6e chi %.6e sout %.6e "
                       "sl %.6e q %.3e xn %.6e l %.6e io %.6e ibar %.6e s0 %.6e\n", i, jb, kb,
                       d, g, f, iin, chi, sout, sl, q, xn, lp, ioa, iba, s0);
              }
            };
            forpairs(pe2);
            // r: X^n over the pairs' steady mean (none: no memory, then booked by fvc_xn)
            const Real rm = (q > 0.0 && phs > 0.0) ? xn*vt/phs : 0.0;
            for (int F = 0; F < 6; ++F) {ofs[F] += rm*ofm[F];}
            ibs += rm*ibm;
            const Real xbv = (q > 0.0) ? rm*phs : xn*vt;
            const Real ivt = (vt > 0.0) ? 1.0/vt : 0.0;
            const Real ibar = (vt > 0.0) ? ibs*ivt : i0[0];
            const Real vio = vil ? Real(vi_(m,d,kb,jb,i)) : 0.0;   // (what readers took)
            vi_(m,d,kb,jb,i) = ibar;
            ac.v[12] += wd*chi*((vt > 0.0) ? sbv*ivt - s0 : 0.0);
            ac.v[13] += wd*((vt > 0.0) ? xbv*ivt - xn : 0.0);
            // a face's value: an entry the value read, an exit the pairs' area mean (once
            // per face: an exit face is both passed on and booked)
            Real fvv[6];
            for (int F = 0; F < 6; ++F) {
              const int a = F/2;
              if (cls[F] == 1) {
                fvv[F] = (F == gin[a]) ? i0[a] : ilg[F];
              } else {
                fvv[F] = (cls[F] == -1 && oa[F] > 0.0) ? ofs[F]/oa[F] : i0[a];
              }
            }
            auto fval = [&](const int F) -> Real {return fvv[F];};
            // (N_F: per lateral face the exit value where the direction leaves by it,
            // else its lagged value as this pass's readers take it (as D_F), times m_e)
            if constexpr (std::remove_reference_t<decltype(ac)>::kN > 26) {
              if (urw) {
                const Real xr = vlw ? vio : xn;
                for (int F = 2; F < 6; ++F) {
                  if (!act[F/2]) {continue;}
                  const Real me = fvcd::FvcMeW(geo, gc_, F, d);
                  if (me == 0.0) {continue;}
                  ac.v[24 + F] += me*((cls[F] == -1) ? fvv[F] : xr);
                }
              }
            }
            // exits to the ring; the low faces' booking (and a block's high faces)
            for (int a = 0; a < 3; ++a) {
              if (!act[a]) {continue;}
              if (G::kAll || cls[gin[a]] != 0 || cls[gou[a]] != 0) {
                // (sp / cs: a face this cell does not exit in order holds no light of
                // direction d for the downstream cell: -0, which every reader adds as 0
                // and the face slopes read as "no value" (Kokkos::signbit))
                rg_(ridx(dl, a, coln[a], pm3[a] + 1)) =
                    (cls[gou[a]] == -1 || !G::kAll) ? fval(gou[a]) : Real(-0.0);
              }
              if (cls[2*a] != 0) {
                Real mc[3];
                geo.Mom(gc_, 2*a, nv, mc);
                const Real w = wd*geo.Mu(gc_, 2*a, nv)*fval(2*a);
                const Real wp = wd*geo.MuP(gc_, 2*a, nv, mc)*fval(2*a);
                ac.v[4*a] += w;
                ac.v[4*a+1] += wp*mc[0];
                ac.v[4*a+2] += wp*mc[1];
                ac.v[4*a+3] += wp*mc[2];
              }
              if constexpr (std::remove_reference_t<decltype(ac)>::kN > 14) {
                if (hie[a] && cls[2*a+1] != 0) {
                  Real mc[3];
                  geo.Mom(gc_, 2*a+1, nv, mc);
                  const Real wh = wd*geo.Mu(gc_, 2*a+1, nv)*fval(2*a+1);
                  const Real whp = wd*geo.MuP(gc_, 2*a+1, nv, mc)*fval(2*a+1);
                  ac.v[14+4*a] += wh;
                  ac.v[15+4*a] += whp*mc[0];
                  ac.v[16+4*a] += whp*mc[1];
                  ac.v[17+4*a] += whp*mc[2];
                }
              }
            }
          };
          auto book = [&](const auto &acc) {
            Kokkos::single(Kokkos::PerThread(tm), [&]() {
              for (int c = 0; c < 4; ++c) {
                cl_(m,CLN_FX+c,km,jm,i) += acc.v[c];
                cl_(m,CLN_F2+c,km,jm,i) += acc.v[4+c];
                cl_(m,CLN_F3+c,km,jm,i) += acc.v[8+c];
                if constexpr (std::remove_reference_t<decltype(acc)>::kN > 14) {
                  if (hie[0]) {cl_(m,CLN_FX+c,km,jm,i+1) += acc.v[14+c];}
                  // (a cs panel seam's high face: the last cell's CLN_FH, RayFace)
                  if (hie[1]) {
                    if (G::kSeam && geo.Seam(m, 3)) {cl_(m,CLN_FH+c,km,jm,i) += acc.v[18+c];
                    } else {cl_(m,CLN_F2+c,km,jm+1,i) += acc.v[18+c];}
                  }
                  if (hie[2]) {
                    if (G::kSeam && geo.Seam(m, 5)) {cl_(m,CLN_FH+4+c,km,jm,i) += acc.v[22+c];
                    } else {cl_(m,CLN_F3+c,km+1,jm,i) += acc.v[22+c];}
                  }
                }
              }
              sb_(m,km-ks,jm-js,i-is) += acc.v[12];
              xn_(m,km-ks,jm-js,i-is) += acc.v[13];
              if constexpr (std::remove_reference_t<decltype(acc)>::kN > 26) {
                if (urw) {
                  for (int q = 0; q < 4; ++q) {rnw(m,q,kb-wb,jb-wb,i-is) += acc.v[26+q];}
                }
              }
            });
          };
          // (one reduction type for every cell: a 14-slot variant for cells without a
          // high block face made the warp diverge (cells of a warp differ), o3g +14 %)
          using AccT = fvcd::FvcAccT<krho ? 30 : 26>;   // (30: rho's N_F)
          AccT acc, alo, ahi;   // (alo: the 16-lane lane l's sum, ahi: lane l+8's)
          Kokkos::parallel_for(Kokkos::ThreadVectorRange(tm, nd), [&](const int dl) {
            AccT t;
            lane(dl, t);
            if (vl == 8 && ((dl/8) & 1)) {ahi += t;} else {alo += t;}
          });
          alo += ahi;
          Kokkos::parallel_reduce(Kokkos::ThreadVectorRange(tm, vl),
                                  [&](const int, AccT &v) {v += alo;}, acc);
          book(acc);
        });
        tm.team_barrier();
      }
      // (3) the tile's exit planes (position t_a) for the next pass; trk: the largest
      // change of a plane value (ScFvcPass's convergence of the periodic wraps)
      auto exw = [&](const int qq, const int dl) -> Real {
        const int a = qq/tf, col = qq % tf;
        const int d = od_(d0 + dl);
        const Real nr[3] = {dir_(d,0), act2 ? dir_(d,1) : 0.0, act3 ? dir_(d,2) : 0.0};
        Real nc[3];
        FvcCleanDir(nr, nc);
        if (memo || nwp || !act[a] || (!G::kAll && nc[a] == 0.0)) {return 0.0;}
        const int tb = (a == 0) ? tt[1] : tt[0];
        const int tc = (a == 2) ? tt[1] : tt[2];
        if (col/tb >= tc) {return 0.0;}
        const int64_t q = fidx(pout, m, T, d, a, col);
        const Real vn = rg_(ridx(dl, a, col, tt[a]));
        const Real dv = trk ? fabs(vn - static_cast<Real>(fr_(q))) : 0.0;
        fr_(q) = vn;
        return dv;
      };
      if (trk) {
        Real tmx = 0.0;
        Kokkos::parallel_reduce(Kokkos::TeamThreadRange(tm, 3*tf),
        [&](const int qq, Real &lmx) {
          Real vmx = 0.0;
          Kokkos::parallel_reduce(Kokkos::ThreadVectorRange(tm, nd),
          [&](const int dl, Real &v) {v = fmax(v, exw(qq, dl));}, Kokkos::Max<Real>(vmx));
          lmx = fmax(lmx, vmx);
        }, Kokkos::Max<Real>(tmx));
        Kokkos::single(Kokkos::PerTeam(tm), [&]() {Kokkos::atomic_max(&chg_(0), tmx);});
      } else {
        Kokkos::parallel_for(Kokkos::TeamThreadRange(tm, 3*tf), [&](const int qq) {
          Kokkos::parallel_for(Kokkos::ThreadVectorRange(tm, nd), [&](const int dl) {
            (void) exw(qq, dl);
          });
        });
      }
      tm.team_barrier();
    }
    };
    for (;;) {   // (the launch's next live tile)
      int r = 0;
      Kokkos::single(Kokkos::PerTeam(tm), [&](int &v) {
        v = Kokkos::atomic_fetch_add(&lc_(li), 1);
      }, r);
      if (r >= nlv) {break;}
      tile(lt_(lo0 + r));
    }
  });
  }
  // (what this launch made on a remote neighbour's face: to it, before the next launch)
  if (fvc_hon) {FvcHaloLaunch(wave ? 1 : 0, wl*wcol + clr);}
  }
  }
  fvc_par = 0;
  (void) pin;
