//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file wellbalance_impl.inc
//! \brief the deviation-based well-balanced scheme, ONE implementation for Hydro and
//! MHD. The two classes carry the same well-balanced members (w0wb, w0facewb, phicc_wb,
//! wbq0, ...), so the bodies differ only by the class name and the number of fluid
//! variables. Included ONCE per fluid, inside its namespace, by
//! hydro/hydro_wellbalance.cpp (WB_CLASS Hydro, WB_NVAR nhydro) and
//! mhd/mhd_wellbalance.cpp (WB_CLASS MHD, WB_NVAR nmhd); no include guard on purpose.
//! <fluid> in the comments below is Hydro or MHD.
#if !defined(WB_CLASS) || !defined(WB_NVAR)
#error "wellbalance_impl.inc: define WB_CLASS and WB_NVAR before including it"
#endif
//----------------------------------------------------------------------------------------
//! \brief the background pressure of ONE cell or face.
//!
//! A problem generator may switch the static background OFF over part of the domain by
//! setting it to zero there (red_giant does this above wb_rmax): a zero
//! background makes the deviation the full state, the face background adds nothing and
//! the flux removal removes nothing, which is exactly the plain scheme. The EOS must
//! not be asked about that state -- a tabulated EOS takes log10 of the density and the
//! internal energy and returns a NaN -- so it is short-circuited to zero here.

KOKKOS_INLINE_FUNCTION
Real WbPres(const EOS_Data &eos, const Real d, const Real e) {
  return (d > 0.0 && e > 0.0) ? eos.Pressure(d, e) : 0.0;
}

//----------------------------------------------------------------------------------------
//! \fn void <fluid>::SetWbBackgroundPressure
//! \brief evaluates the gas pressure of the static well-balanced background, once.
//!
//! The background (w0wb, w0facewb) is handed over by the problem generator and does not
//! evolve, so its pressure never changes either. Evaluating it here, at initialization,
//! keeps the EOS out of the deviation reconstruction, the flux correction and the
//! coordinate source terms, each of which would otherwise ask for the background pressure
//! in every cell of every stage -- of order twenty calls per cell per stage, every one of
//! them a root find once the EOS stops being a gamma law.
//!
//! Filled over the FULL arrays including ghost zones: the deviation reconstruction reads
//! the background at i-1 and i+1 across the whole tile, not just the active zone.

void WB_CLASS::SetWbBackgroundPressure() {
  if (!use_wellbalance_static) {
    return;
  }
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  int &ng = indcs.ng;
  int n1m1 = indcs.nx1 + 2*ng - 1;
  int n2m1 = (indcs.nx2 > 1)? (indcs.nx2 + 2*ng - 1) : 0;
  int n3m1 = (indcs.nx3 > 1)? (indcs.nx3 + 2*ng - 1) : 0;
  auto eos = peos->eos_data;

  auto &wc = w0wb;
  auto &pc = pwb;
  par_for("wbsetpres", DevExeSpace(), 0, nmb1, 0, n3m1, 0, n2m1, 0, n1m1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    pc(m,k,j,i) = WbPres(eos, wc(m,IDN,k,j,i), wc(m,IEN,k,j,i));
  });

  auto &wf1 = w0facewb.x1f;
  auto &pf1 = pfacewb.x1f;
  par_for("wbsetpresf1", DevExeSpace(), 0, nmb1, 0, n3m1, 0, n2m1, 0, n1m1+1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    pf1(m,k,j,i) = WbPres(eos, wf1(m,IDN,k,j,i), wf1(m,IEN,k,j,i));
  });

  auto &wf2 = w0facewb.x2f;
  auto &pf2 = pfacewb.x2f;
  par_for("wbsetpresf2", DevExeSpace(), 0, nmb1, 0, n3m1, 0, n2m1+1, 0, n1m1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    pf2(m,k,j,i) = WbPres(eos, wf2(m,IDN,k,j,i), wf2(m,IEN,k,j,i));
  });

  auto &wf3 = w0facewb.x3f;
  auto &pf3 = pfacewb.x3f;
  par_for("wbsetpresf3", DevExeSpace(), 0, nmb1, 0, n3m1+1, 0, n2m1, 0, n1m1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    pf3(m,k,j,i) = WbPres(eos, wf3(m,IDN,k,j,i), wf3(m,IEN,k,j,i));
  });

  return;
}

//----------------------------------------------------------------------------------------
//! \fn void <fluid>::RemoveWbFlux
//! \brief Removes the background state flux from the total flux.

void WB_CLASS::RemoveWbFlux(const DvceFaceFld4D<Real> &pfacewb,
                            DvceFaceFld5D<Real> &flx) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  auto size = pmy_pack->pmb->mb_size;

  // The background pressure is NOT (gamma-1)*e_bg -- the background primitives carry
  // their own density -- but it is also not asked of the EOS here: the background is
  // static, so SetWbBackgroundPressure evaluated it once at startup.

  // ON THE CUBED SPHERE the ANGULAR momentum fluxes are covariant components on a
  // NON-ORTHOGONAL tangent basis, and GnomonicEquiangleFluxX2/X3 have already
  // converted them: a face state at rest with pressure p leaves the Riemann solver as
  // (IM2, IM3) = (p, 0) and comes out of that conversion as (p*sin, 0), sin being that
  // FACE's own angle between the two tangent directions. Subtracting a bare p there
  // would leave a spurious ANGULAR force of order (1-sin)*p*A/V -- comparable with
  // gravity, not a small error. The radial face is unaffected (its transform leaves
  // IM1 alone and maps (0,0) to (0,0)), and on every other grid the basis is
  // orthonormal and the factor is 1.
  const bool cs_ = pmy_pack->pmesh->use_cubed_sphere;
  auto sin_xi = pmy_pack->pcoord->sin_face_xi;
  auto sin_eta = pmy_pack->pcoord->sin_face_eta;

  // fluxes in x1-direction

  auto &flx1 = flx.x1f;
  auto &pfacewb1 = pfacewb.x1f;

  par_for("wbremflux1", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie+1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    flx1(m,IM1,k,j,i) -= pfacewb1(m,k,j,i);
  });
  if (pmy_pack->pmesh->one_d) {
    return;
  }

  // fluxes in x2-direction

  auto &flx2 = flx.x2f;
  auto &pfacewb2 = pfacewb.x2f;

  par_for("wbremflux2",DevExeSpace(), 0, nmb1, ks, ke, js, je+1, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    flx2(m,IM2,k,j,i) -= cs_ ? pfacewb2(m,k,j,i)*sin_xi(m,k,j) : pfacewb2(m,k,j,i);
  });
  if (pmy_pack->pmesh->two_d) {
    return;
  }

  // fluxes in x3-direction

  auto &flx3 = flx.x3f;
  auto &pfacewb3 = pfacewb.x3f;

  par_for("wbremflux3",DevExeSpace(), 0, nmb1, ks, ke+1, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    flx3(m,IM3,k,j,i) -= cs_ ? pfacewb3(m,k,j,i)*sin_eta(m,k,j) : pfacewb3(m,k,j,i);
  });

  return;
}

//----------------------------------------------------------------------------------------
//! \fn void <fluid>::AddWbVar
//! \brief Adds the background variables onto perturbed variables.

void WB_CLASS::AddWbVar(const DvceArray5D<Real> &varwb, DvceArray5D<Real> &var) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  int &ng = indcs.ng;
  int n1m1 = indcs.nx1 + 2*ng - 1;
  int n2m1 = (indcs.nx2 > 1)? (indcs.nx2 + 2*ng - 1) : 0;
  int n3m1 = (indcs.nx3 > 1)? (indcs.nx3 + 2*ng - 1) : 0;
  int nvar = WB_NVAR;

  par_for("wbaddvar", DevExeSpace(), 0, nmb1, 0, nvar-1, 0, n3m1, 0, n2m1, 0, n1m1,
  KOKKOS_LAMBDA(int m, int n, int k, int j, int i) {
    var(m,n,k,j,i) += varwb(m,n,k,j,i);
  });

   return;
}

//----------------------------------------------------------------------------------------
//! \fn void <fluid>::RemoveWbVar
//! \brief Removes the background variables from the full variables.

void WB_CLASS::RemoveWbVar(const DvceArray5D<Real> &varwb, DvceArray5D<Real> &var) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  int &ng = indcs.ng;
  int n1m1 = indcs.nx1 + 2*ng - 1;
  int n2m1 = (indcs.nx2 > 1)? (indcs.nx2 + 2*ng - 1) : 0;
  int n3m1 = (indcs.nx3 > 1)? (indcs.nx3 + 2*ng - 1) : 0;
  int nvar = WB_NVAR;

  par_for("wbaddvar", DevExeSpace(), 0, nmb1, 0, nvar-1, 0, n3m1, 0, n2m1, 0, n1m1,
  KOKKOS_LAMBDA(int m, int n, int k, int j, int i) {
    var(m,n,k,j,i) -= varwb(m,n,k,j,i);
  });

   return;
}

//----------------------------------------------------------------------------------------
//! \fn void <fluid>::BuildWBCache
//! \brief walks the local hydrostatic background once per cell and stage and stores the
//! five stencil states of its density, energy and pressure channels in wbq0.
//!
//! The x1 reconstruction (density, energy and pressure channels) and the problem
//! generator's gravity source read this cache, so each stencil is walked once (under a
//! tabulated EOS a walk is a dozen table evaluations). Built for i in [is-1, ie+1] (the
//! x1 sweep reconstructs those cells) over the rows the sweep covers (passed in); the
//! stencil reaches one cell further, which is inside the ghost zone. ConsToPrim's cached
//! temperature seeds every inversion, so the isothermal, polytropic and isodensity
//! backgrounds do no root find at all.

void WB_CLASS::BuildWBCache(const int jl, const int ju, const int kl, const int ku) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int is = indcs.is, ie = indcs.ie;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  auto eos = peos->eos_data;
  const WBOption wbo = wb_option;
  const bool gen = eos.IsGeneral();
  auto &w0_ = w0;
  auto &phicc = phicc_wb;
  auto &phi = phi_wb_x1f;
  auto &wt = wtemp;
  auto &c = wbq0;
  const bool wbgi = wb_guard_ideal;
  const bool wbci = wb_clamp_ideal;
  auto rr = hydro::WbRadRef(pmy_pack);   // (wb_arad_md: the reference radiation force)
  auto gc = wbg_cnt;
  // WBG_DIAG=N (diagnostic env): the first N cells per build whose walk WBSteep
  // flattens, with the walk against the neighbouring cells (CLEAN WBGDIAG)
  static const char *wgd = std::getenv("WBG_DIAG");
  const int wgn = (wgd != nullptr) ? std::atoi(wgd) : 0;
  DvceArray1D<Real> wgc;
  if (wgn > 0) wgc = DvceArray1D<Real>("wbg_diag", 1);
  auto wd = wder;
  auto &x1g = pmy_pack->pcoord->x1v;
  const int cyg = pmy_pack->pmesh->ncycle;
  const Real pr4 = wb_prad4, prm = wb_prad_rmax, pdw = wb_prad_dw;   // (P_tot walk)
  auto prb = wb_prb;   // (walkfrz: the frozen shell-mean P_rad)
  const bool hpb = (prb.extent_int(0) > 0);
  auto &x1v = pmy_pack->pcoord->x1v;
  Real wfx = 0.0;
  const int lw = hydro::WbLocMode(pmy_pack, wfx);   // (force_reference_local)
  auto p0c = phicc0;
  const int jas = indcs.js, jes = indcs.je, kas = indcs.ks, kes = indcs.ke;
  radvet::par_for_lb("wbcache", DevExeSpace(), 0, nmb1, kl, ku, jl, ju, is-1, ie+1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    Real fm = phicc(m,k,j,i-1), fmh = phi(m,k,j,i), fph = phi(m,k,j,i+1);
    Real fp = phicc(m,k,j,i+1);
    hydro::WbRadPhi(rr, 1, m, k, j, i, fm, fmh, fph, fp);
    Real pb[5];
    if (hpb) {
      const Real s = WBPtotWeight(x1v(m,i), prm, pdw);
      pb[0] = s*prb(i-1); pb[2] = s*prb(i); pb[4] = s*prb(i+1);
      pb[1] = 0.5*(pb[0] + pb[2]); pb[3] = 0.5*(pb[2] + pb[4]);
    }
    if (gen) {
      // ONE walk gives all three channels
      WBState s_im1, s_imh, s_i, s_iph, s_ip1;
      WBBackgroundStencil(eos, wbo,
              w0_(m,IDN,k,j,i-1), w0_(m,IDN,k,j,i), w0_(m,IDN,k,j,i+1),
              w0_(m,IEN,k,j,i-1), w0_(m,IEN,k,j,i), w0_(m,IEN,k,j,i+1),
              fm, fmh, phicc(m,k,j,i), fph, fp, s_im1, s_imh, s_i, s_iph, s_ip1,
              WBT(wt,m,k,j,i-1), WBT(wt,m,k,j,i), WBT(wt,m,k,j,i+1), nullptr,
              pr4*WBPtotWeight(x1v(m,i), prm, pdw), hpb ? pb : nullptr);
      c(m,0,k,j,i) = s_im1.d; c(m,1,k,j,i) = s_imh.d; c(m,2,k,j,i) = s_i.d;
      c(m,3,k,j,i) = s_iph.d; c(m,4,k,j,i) = s_ip1.d;
      c(m,5,k,j,i) = s_im1.e; c(m,6,k,j,i) = s_imh.e; c(m,7,k,j,i) = s_i.e;
      c(m,8,k,j,i) = s_iph.e; c(m,9,k,j,i) = s_ip1.e;
      c(m,10,k,j,i) = s_im1.p; c(m,11,k,j,i) = s_imh.p; c(m,12,k,j,i) = s_i.p;
      c(m,13,k,j,i) = s_iph.p; c(m,14,k,j,i) = s_ip1.p;
    } else {
      // ideal gas: the closed forms, density and energy; pressure is (gamma-1) e
      for (int var=0; var<2; ++var) {
        Real a, b, cc, d, e;
        getWBq0(eos, wbo, var,
                w0_(m,IDN,k,j,i-1), w0_(m,IDN,k,j,i), w0_(m,IDN,k,j,i+1),
                w0_(m,IEN,k,j,i-1), w0_(m,IEN,k,j,i), w0_(m,IEN,k,j,i+1),
                fm, fmh, phicc(m,k,j,i), fph, fp, a, b, cc, d, e, -1.0, -1.0, -1.0,
                wbci);
        c(m,5*var,k,j,i) = a; c(m,5*var+1,k,j,i) = b; c(m,5*var+2,k,j,i) = cc;
        c(m,5*var+3,k,j,i) = d; c(m,5*var+4,k,j,i) = e;
      }
      const Real gm1 = eos.gamma - 1.0;
      for (int q=0; q<5; ++q) c(m,10+q,k,j,i) = gm1*c(m,5+q,k,j,i);
      // hydro/wb_guard_ideal (default true on fresh runs, see hydro.cpp): the
      // general-EOS walk's WBGuard for the closed forms too. The polytropic step
      // d0 (T1/T0)^(-(1+b)/b) overflows when T1 heads for zero (steep T jump, e.g.
      // floor gas falling onto a photosphere), the deviation w0 - bg is then -inf and
      // the reconstructed interface energy NaN. A non-finite, non-positive or absurd
      // (> 6 decades) walked state flattens the background to the anchor: plain PLM in
      // that cell.
      if (wbgi) {
        WBState s[5];
        for (int q=0; q<5; ++q) {
          s[q].d = c(m,q,k,j,i); s[q].e = c(m,5+q,k,j,i); s[q].p = c(m,10+q,k,j,i);
        }
        WBGuard(s[0], s[1], s[2], s[3], s[4]);
        for (int q=0; q<5; ++q) {
          c(m,q,k,j,i) = s[q].d; c(m,5+q,k,j,i) = s[q].e; c(m,10+q,k,j,i) = s[q].p;
        }
      }
    }
    // wb_guard (WBSteep): the cells whose walk it flattened, the x1 ghost rows the sweep
    // reconstructs included (CLEAN FALLBACK)
    Real q[15];
    for (int n = 0; n < 15; ++n) q[n] = c(m,n,k,j,i);
    if (wgn > 0 && !WBFlat(q[10], q[11], q[12], q[13], q[14]) &&
        !(q[1] > 0.1*q[2] && q[1] < 10.0*q[2] && q[3] > 0.1*q[2] && q[3] < 10.0*q[2] &&
          q[11] > 0.1*q[12] && q[11] < 10.0*q[12] && q[13] > 0.1*q[12] &&
          q[13] < 10.0*q[12]) && Kokkos::atomic_fetch_add(&wgc(0), 1.0) < wgn) {
      const Real pm = gen ? wd(m,IDPR,k,j,i-1) : (eos.gamma - 1.0)*w0_(m,IEN,k,j,i-1);
      const Real pp = gen ? wd(m,IDPR,k,j,i+1) : (eos.gamma - 1.0)*w0_(m,IEN,k,j,i+1);
      printf("CLEAN WBGDIAG cycle %d m %d kji %d %d %d r %.6e d %.4e T %.4e p %.4e "
             "dmh/d %.3e dph/d %.3e pmh/p %.3e pph/p %.3e pwalk/p i-1 %.3e i+1 %.3e "
             "d i-1/d %.3e i+1/d %.3e\n", cyg, m, k, j, i, x1g(m,i), q[2],
             WBT(wt,m,k,j,i), q[12], q[1]/q[2], q[3]/q[2], q[11]/q[12], q[13]/q[12],
             q[10]/pm, q[14]/pp,
             w0_(m,IDN,k,j,i-1)/q[2], w0_(m,IDN,k,j,i+1)/q[2]);
    }
    const Real pmn = gen ? wd(m,IDPR,k,j,i-1) : (eos.gamma - 1.0)*w0_(m,IEN,k,j,i-1);
    const Real ppn = gen ? wd(m,IDPR,k,j,i+1) : (eos.gamma - 1.0)*w0_(m,IEN,k,j,i+1);
    if (lw > 0 && i >= is && i <= ie && j >= jas && j <= jes && k >= kas && k <= kes) {
      // force_reference_local: the target weight (cln_fref 2) from the raw walk, its
      // miss at the neighbours in units of rho g dr, and the share of the shell's
      // g - a_shell that a_cell - a_shell takes
      const Real dp = p0c(m,k,j,i+1) - p0c(m,k,j,i-1), hd = 0.5*q[2]*dp;
      const Real e = fmax(fabs(q[10] - pmn), fabs(q[14] - ppn))/hd;
      const Real g = dp/(x1v(m,i+1) - x1v(m,i-1));
      const Real ag = (rr(m,7,k,j,i) - rr(m,8,k,j,i))/fmax(g - rr(m,8,k,j,i), 1e-3*g);
      rr(m,2,k,j,i) = (wfx > 0.0) ? 0.5 + 0.5*sin(2.0*M_PI*x1v(m,i)/wfx) : ((hd > 0.0) ?
                      hydro::WbSmooth(e, 0.1, 0.5)*hydro::WbSmooth(ag, 0.5, 0.8) : 0.0);
    }
    if (WBSteep(q, pmn, ppn)) Kokkos::atomic_add(&gc(0), 1.0);
    const Real wl = (lw == 1) ? rr(m,6,k,j,i) : ((lw >= 3) ? rr(m,5,k,j,i) : 1.0);
    for (int n = 0; n < 15 && wl < 1.0; ++n) {   // (plain, hse: toward the anchor)
      q[n] = q[n - n%5 + 2] + wl*(q[n] - q[n - n%5 + 2]);
    }
    for (int n = 0; n < 15; ++n) c(m,n,k,j,i) = q[n];
  });
  return;
}

//----------------------------------------------------------------------------------------
//! \fn void <fluid>::EnableWBEffectivePotential
//! \brief give the x1 well-balanced scheme its OWN potential, separate from phicc0 and
//! phi0.x1f.
//!
//! WHY. When a radiative acceleration a_rad(z) supports part of the weight of the
//! column -- an operator-split radiation force, which the gas pressure gradient does not
//! see inside the hydro stage -- the stratification the code integrates is hydrostatic
//! under g_eff = g - a_rad, not under g. The well-balanced pair (the background the
//! reconstruction subtracts and re-adds, and the gravity source, which IS that
//! background's own pressure drop) then has to be built with the potential of g_eff, or
//! it is not balanced at all and the split source kicks the column every step.
//!
//! WHAT THIS DOES NOT TOUCH. The conserved energy under <hydro>/etotgrav carries
//! rho*Phi with the TRUE potential, and so do the gravitational flux and every
//! diagnostic: a_rad is not a potential force, its work is done by the module that
//! applies it. Only BuildWBCache, the x1 WB reconstruction and the problem generator's
//! WB gravity source read these arrays.
//!
//! The caller must fill them afterwards, on EVERY start INCLUDING a restart: like
//! phicc0, they are problem-generator state and restart.cpp does not carry them.

void WB_CLASS::EnableWBEffectivePotential() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack;
  const int ncells1 = indcs.nx1 + 2*(indcs.ng);
  const int ncells2 = (indcs.nx2 > 1) ? (indcs.nx2 + 2*(indcs.ng)) : 1;
  const int ncells3 = (indcs.nx3 > 1) ? (indcs.nx3 + 2*(indcs.ng)) : 1;
  // NOT Kokkos::realloc: these Views currently ALIAS phicc0 and phi0.x1f (the ctor makes
  // them shallow copies) and have exactly their extents, and realloc keeps the existing
  // allocation when the extents are unchanged -- which would leave the effective
  // potential writing straight into the TRUE one. That is not a subtle failure: the
  // conserved energy carries rho*phicc0 under etotgrav, so ConToPrim would hand back an
  // internal energy wrong by rho*(Phi - Phi_eff), a factor of several at the top of the
  // column. Assign brand-new Views instead.
  phicc_wb = DvceArray4D<Real>("phi_cc_wb", nmb, ncells3, ncells2, ncells1);
  phi_wb_x1f = DvceArray4D<Real>("phi_fc_wb", nmb, ncells3, ncells2, ncells1+1);
  use_phi_wb = true;
  return;
}

//----------------------------------------------------------------------------------------
//! \fn void <fluid>::SetWBEffectivePotential(...)
//! \brief copy a host-built effective potential into the device arrays.
//!
//! For a radiation module (not a file) that supplies a_rad: build Phi_eff on the host
//! with whatever discretisation that module implies and hand it over here. A problem
//! generator that can build it on the device may equally write phicc_wb / phi_wb_x1f
//! directly.

void WB_CLASS::SetWBEffectivePotential(const HostArray4D<Real> &phicc_in,
                                       const HostArray4D<Real> &phix1f_in) {
  if (!use_phi_wb) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "SetWBEffectivePotential called before "
              << "EnableWBEffectivePotential" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  Kokkos::deep_copy(phicc_wb, phicc_in);
  Kokkos::deep_copy(phi_wb_x1f, phix1f_in);
  return;
}
