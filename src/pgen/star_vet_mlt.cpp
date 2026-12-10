//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file star_vet_mlt.cpp
//! \brief star_vet (piece): the frozen, ramped or adaptive MLT flux and its deposit.

#include "pgen/star_vet.hpp"

namespace star {

//----------------------------------------------------------------------------------------
//! \fn void StarMltFlux()
//! \brief the frozen MLT flux on the x1 faces (problem/mlt_flux_frozen) and its deposit

void StarMltFlux(ParameterInput *pin, Mesh *pm, StarColumn &col) {
  MeshBlockPack *pmbp = pm->pmb_pack;
  auto *pvet = pmbp->pradvet;
  const bool hcs = pm->use_cubed_sphere;
  auto &indcs = pm->mb_indcs;
  const int n1m1 = indcs.nx1 + 2*indcs.ng - 1;
  const int n2m1 = (indcs.nx2 > 1) ? (indcs.nx2 + 2*indcs.ng - 1) : 0;
  const int n3m1 = (indcs.nx3 > 1) ? (indcs.nx3 + 2*indcs.ng - 1) : 0;
  const int nmb1 = pmbp->nmb_thispack - 1;
  const int nx1b = indcs.nx1;
  auto x1r = star_x1r_;
  const int nf = star_nf_;
  const int cn1 = col.cn1, cie = col.cie;
  auto &hF = col.hF, &hM = col.hM, &gx1f = col.gx1f;
  const int nfc = cn1 + 1;
  Kokkos::realloc(star_fm_, nfc);
  auto hfm = Kokkos::create_mirror_view(star_fm_);
  Real fmax = 0.0, rmx = 0.0;
  for (int i=0; i<nfc; ++i) {
    const Real r = gx1f[i];
    int n; Real w;
    StarProfIdx(r, star_rlo_, star_dr_, nf, n, w);
    const Real fm = (1.0 - w)*hM[n] + w*hM[n+1];
    const Real fr = exp((1.0 - w)*log(hF[n]) + w*log(hF[n+1]));
    hfm(i) = (fm > 0.0) ? fr*fm/(1.0 - fm) : 0.0;
    if (fm > fmax) {
      fmax = fm;
      rmx = r;
    }
  }
  Kokkos::deep_copy(star_fm_, hfm);
  {
    const auto &ms = pm->mesh_size;
    const Real omg = hcs ? (4.0*M_PI)
                         : (cos(ms.x2min) - cos(ms.x2max))*(ms.x3max - ms.x3min);
    star_lmx_ = 0.0;
    star_r2o_.assign(nfc, 0.0);
    for (int i=0; i<nfc; ++i) {
      star_r2o_[i] = SQR(gx1f[i])*omg;
      star_lmx_ = std::max(star_lmx_, hfm(i)*star_r2o_[i]);
    }
  }
  // the adaptive closure's radial taper, from the IC's F_MLT/F on the faces
  star_tap_.assign(nfc, 0.0);
  {
    const Real tp = pin->GetOrAddReal("problem","mlt_closure_taper",0.01);
    for (int i=0; i<nfc; ++i) {
      const Real r = gx1f[i];
      int n; Real w;
      StarProfIdx(r, star_rlo_, star_dr_, nf, n, w);
      const Real fm = (1.0 - w)*hM[n] + w*hM[n+1];
      Real s = (tp > 0.0) ? fm/tp : ((fm > 0.0) ? 1.0 : 0.0);
      s = (s < 0.0) ? 0.0 : ((s > 1.0) ? 1.0 : s);
      star_tap_[i] = (hfm(i) > 0.0) ? s : 0.0;
    }
  }
  // the RADIATION takes the deposit (<rad_vet>/esrc, added to the implicit solve's old
  // vector with the stage weights): beta = Pg/P ~ 0.01, so the gas holds ~1 % of the
  // heat capacity, and an explicit gas-side deposit was -0.5 e_gas per step at cfl 0.3
  // (force 0.94 rho g).  The implicit exchange gives the gas its share.
  Kokkos::realloc(pvet->esrc, nmb1+1, n3m1+1, n2m1+1, n1m1+1);
  Kokkos::deep_copy(pvet->esrc, 0.0);
  auto es = pvet->esrc;
  auto fmd = star_fm_;
  auto &area1 = pmbp->pcoord->area.x1f;
  auto &volume = pmbp->pcoord->volume;
  const int is = indcs.is, ie = indcs.ie, js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke;
  par_for("star_esrc", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const int g = i + nx1b*x1r(m);
    es(m,k,j,i) = -(area1(m,k,j,i+1)*fmd(g+1) - area1(m,k,j,i)*fmd(g))/volume(m,k,j,i);
  });
  pvet->esrc_on = true;
  if (global_variable::my_rank == 0) {
    std::cout << "star_vet: mlt_flux_frozen: max F_MLT/F on the faces = " << fmax
              << " at r = " << rmx << "; F_MLT at the bottom/top faces = "
              << hfm(indcs.is) << " / " << hfm(cie + 1) << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void StarAdaptiveSetup()
//! \brief problem/mlt_closure = adaptive | pressure: the closure's column and its state,
//! fresh or from the restart file's block

void StarAdaptiveSetup(ParameterInput *pin, Mesh *pm, const bool restart,
                       const bool star_rmp, const std::vector<char> &pgen_rststate,
                       StarColumn &col) {
  MeshBlockPack *pmbp = pm->pmb_pack;
  auto *pvet = pmbp->pradvet;
  const Real ar = pvet->arad;
  const int nx1r = x1rows::Rows(pm);
  const Real rtop = pm->mesh_size.x1max;
  auto &eos = col.eos;
  const Real star_tk = col.star_tk;
  const int nf = star_nf_;
  const int cn1 = col.cn1;
  bool &tcol_read = col.tcol_read;
  auto &hr = col.hr, &hd = col.hd, &hF = col.hF, &hE = col.hE, &hM = col.hM,
       &hTcol = col.hTcol, &gx1f = col.gx1f;
  if (!star_mlt_) {
    StarFatal("problem/mlt_closure = adaptive needs problem/mlt_flux_frozen = true "
              "(the IC's F_MLT is its start profile and its FeCZ mask)",
              __FILE__, __LINE__);
  }
  if (pvet->f0x1.extent_int(0) <= 0) {
    StarFatal("problem/mlt_closure = adaptive needs the implicit VET face flux f0x1",
              __FILE__, __LINE__);
  }
  star_ad_tau_ = pin->GetOrAddReal("problem","mlt_relax_time",1500.0);
  star_ad_dout_ = pin->GetOrAddReal("problem","mlt_closure_dout",0.0);
  if (!(star_ad_tau_ > 0.0)) {
    StarFatal("problem/mlt_relax_time must be > 0", __FILE__, __LINE__);
  }
  if (nx1r > 1 && !pm->layout_invariant) {
    StarFatal("problem/mlt_closure = adaptive with several MeshBlocks along x1 needs "
              "<mesh>/layout_invariant = true (the shell sums by global x1 index)",
              __FILE__, __LINE__);
  }
  const int nfc = cn1 + 1;
  Kokkos::realloc(star_fsub_, nfc);
  Kokkos::deep_copy(star_fsub_, star_fm_);
  if (star_mtc_) Kokkos::realloc(star_tgp_, nfc);
  Kokkos::realloc(star_shs_, nfc, 8);
  if (star_adp_) {
    // the IC's F_MLT/F against ln P_tot (P_gas(rho, T) + E/3 of the start-up column,
    // the fine grid between x1min and x1max), and F_tot = F_r/(1 - fm) on the faces
    if (!tcol_read) {
      StarFatal("problem/mlt_closure = pressure needs the 7-column file",
                __FILE__, __LINE__);
    }
    std::vector<std::pair<Real, Real>> pf;
    for (int n=0; n<nf; ++n) {
      if (hr[n] < star_rin_ || hr[n] > rtop) continue;
      Real ee, pp, cr, ct, cv;
      eos.ThermoAt(hd[n], hTcol[n]/star_tk, ee, pp, cr, ct, cv);
      const Real er = (hE[n] > 0.0) ? hE[n] : ar*SQR(SQR(hTcol[n]/star_tk));
      pf.emplace_back(log(pp + er/3.0), hM[n]);
    }
    std::sort(pf.begin(), pf.end());
    star_plnp_.clear();
    star_pfm_.clear();
    for (const auto &q : pf) {
      if (!star_plnp_.empty() && !(q.first > star_plnp_.back())) continue;
      star_plnp_.push_back(q.first);
      star_pfm_.push_back(q.second);
    }
      star_ftot_.assign(nfc, 0.0);
    for (int i=0; i<nfc; ++i) {
      const Real r = gx1f[i];
      int n; Real w;
      StarProfIdx(r, star_rlo_, star_dr_, nf, n, w);
      const Real fm = (1.0 - w)*hM[n] + w*hM[n+1];
      const Real fr = exp((1.0 - w)*log(hF[n]) + w*log(hF[n+1]));
      star_ftot_[i] = (fm < 1.0) ? fr/(1.0 - fm) : fr;
    }
    Kokkos::realloc(star_shp_, nfc, 3);
    if (star_plnp_.size() < 2) {
      StarFatal("problem/mlt_closure = pressure: no IC pressure table",
                __FILE__, __LINE__);
    }
  }
  star_ad_tl_ = pm->time;
  star_ad_cyc_ = -1;
  // a star_ic_remap_file start takes F_sub from the file's adaptive state
  // (the parent's), and its update clock restarts at this start's time
  if (restart || star_rmp) {
    const auto &blk = pgen_rststate;
    if (blk.size() < 2*sizeof(std::int32_t) + sizeof(Real)) {
      if (global_variable::my_rank == 0) {
        std::cout << "### star_vet: this restart file carries no adaptive MLT "
                     "state; "
                  << "F_sub re-seeded with the IC's F_MLT" << std::endl;
      }
    } else {
      std::int32_t hdr[2];
      std::memcpy(&(hdr[0]), blk.data(), sizeof(hdr));
      const int ntg = (hdr[1] == 1) ? nfc : 0;   // tgt^{n-1} (mlt_src_time)
      if (hdr[0] != nfc || (hdr[1] != 0 && hdr[1] != 1) ||
          blk.size() != sizeof(hdr) + (nfc + 1 + ntg)*sizeof(Real)) {
        StarFatal("the restart file's adaptive MLT profile does not match this radial "
                  "grid", __FILE__, __LINE__);
      }
      std::vector<Real> tmp(nfc + 1 + ntg);
      std::memcpy(tmp.data(), blk.data() + sizeof(hdr), tmp.size()*sizeof(Real));
      star_ad_tl_ = star_rmp ? pm->time : tmp[0];
      auto hf = Kokkos::create_mirror_view(star_fsub_);
      for (int i=0; i<nfc; ++i) hf(i) = tmp[i+1];
      Kokkos::deep_copy(star_fsub_, hf);
      if (star_mtc_ && ntg > 0 && !star_rmp) {
        auto hp = Kokkos::create_mirror_view(star_tgp_);
        for (int i=0; i<nfc; ++i) hp(i) = tmp[nfc+1+i];
        Kokkos::deep_copy(star_tgp_, hp);
        star_tgp_ok_ = 1;
      }
    }
    if (star_mtc_ && star_tgp_ok_ == 0 && global_variable::my_rank == 0) {
      std::cout << "star_vet: NOTE mlt_src_time = stage: no tgt^{n-1} in the "
                   "restart "
                << "file, the first update takes tgt^n for both ends" << std::endl;
    }
  }
  {
    auto hf = Kokkos::create_mirror_view_and_copy(HostMemSpace(), star_fsub_);
    star_lsub_ = 0.0;
    for (int i=0; i<nfc; ++i) star_lsub_ = std::max(star_lsub_, hf(i)*star_r2o_[i]);
  }
  if (star_ad_dout_ > 0.0) {
    snprintf(star_ad_file_, sizeof(star_ad_file_), "%s.fsub.txt",
             pin->GetString("job","basename").c_str());
    star_ad_tout_ = star_ad_dout_*floor(pm->time/star_ad_dout_ + 1.0);
    if (!restart) star_ad_tout_ = 0.0;
  }
  // esrc from F_sub (bitwise the start-up esrc when F_sub = F_MLT and w = 1)
  StarApplyMltW(pm, StarMltW(pm->time), 0.0);
  if (global_variable::my_rank == 0) {
    std::cout << "star_vet: mlt_closure = " << (star_adp_ ? "pressure" : "adaptive")
              << ", relax time " << star_ad_tau_
              << " s, every cycle, taper "
              << pin->GetReal("problem","mlt_closure_taper") << ", update clock "
              << star_ad_tl_ << ", max L_sub = " << star_lsub_ << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void StarApplyMltW()
//! \brief rebuild <rad_vet>/esrc = w (frozen MLT deposit) + the star_esrc_const test
//! source, with exactly the operations of the start-up kernels (w = 1: bitwise the same
//! esrc).  h: the time past F_sub's (mlt_src_time = stage: c dt).

void StarApplyMltW(Mesh *pm, const Real w, const Real h) {
  MeshBlockPack *pmbp = pm->pmb_pack;
  auto &indcs = pm->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke;
  const int nmb1 = pmbp->nmb_thispack - 1;
  auto es = pmbp->pradvet->esrc;
  auto fmd = star_ad_ ? star_fsub_ : star_fm_;
  auto ftg = (star_ad_ && star_mtc_) ? star_tgp_ : fmd;
  const Real a = 1.0 - exp(-h/star_ad_tau_);
  auto &area1 = pmbp->pcoord->area.x1f;
  auto &volume = pmbp->pcoord->volume;
  auto &x1v = pmbp->pcoord->x1v;
  const Real esc = star_esc_, rmx = star_esrmx_;
  auto x1r = star_x1r_;
  const int nx1b = indcs.nx1;
  par_for("star_esrc_w", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const int g = i + nx1b*x1r(m);
    const Real fl = fmd(g) + a*(ftg(g) - fmd(g));
    const Real fr = fmd(g+1) + a*(ftg(g+1) - fmd(g+1));
    Real e = w*(-(area1(m,k,j,i+1)*fr - area1(m,k,j,i)*fl)/volume(m,k,j,i));
    if (esc != 0.0 && x1v(m,i) < rmx) e += esc;
    es(m,k,j,i) = e;
  });
  star_mw_ = w;
}

//----------------------------------------------------------------------------------------
//! \fn void StarAdaptiveUpdate()
//! \brief the adaptive shell-mean deficit closure (star_ad_): shell sums (deterministic:
//! one thread per radial index, serial over the columns; MPI sum), the target, the
//! relaxation F_sub += (1 - exp(-(t - t_last)/tau)) (target - F_sub), clip >= 0.
void StarAdaptiveUpdate(Mesh *pm) {
  MeshBlockPack *pmbp = pm->pmb_pack;
  auto &indcs = pm->mb_indcs;
  // (the global column: ie and the shells; block cell / x1 face i is g = i + nx1 lx1,
  // each face summed by one row, the top face by the outermost)
  const int ieb = indcs.ie, ie = x1rows::Ie(pm);
  const int is = indcs.is, js = indcs.js, je = indcs.je;
  auto x1r = star_x1r_;
  const int nx1b = indcs.nx1;
  const int ks = indcs.ks, ke = indcs.ke;
  const int nmb = pmbp->nmb_thispack;
  radvet::FluidRef fl = radvet::FluidRef::Get(pmbp);
  auto w0 = fl.w0;
  auto eos = fl.peos->eos_data;
  auto *pvet = pmbp->pradvet;
  auto ur = pvet->u0;
  auto f0 = pvet->f0x1;
  auto &area1 = pmbp->pcoord->area.x1f;
  auto &volume = pmbp->pcoord->volume;
  auto sh = star_shs_;
  // under mesh/layout_invariant the serial sums below are overwritten by the
  // order-independent repro::ShellSums: skipped
  const bool dead = pm->layout_invariant;
  if (!dead) {
  par_for("star_ad_shell", DevExeSpace(), is, ieb+1, KOKKOS_LAMBDA(const int i) {
    Real s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0, s4 = 0.0, s5 = 0.0, s6 = 0.0, s7 = 0.0;
    for (int m=0; m<nmb; ++m) {
      for (int k=ks; k<=ke; ++k) {
        for (int j=js; j<=je; ++j) {
          s0 += f0(m,k,j,i)*area1(m,k,j,i);
          s1 += area1(m,k,j,i);
          if (i <= ieb) {
            const Real vol = volume(m,k,j,i);
            const Real d = w0(m,IDN,k,j,i), e = w0(m,IEN,k,j,i);
            const Real h = e + eos.Pressure(d, e);
            const Real v = w0(m,IVX,k,j,i), er = ur(m,radvet::VET_E,k,j,i);
            s2 += vol;
            s3 += vol*v;
            s4 += vol*h;
            s5 += vol*er;
            s6 += vol*v*h;
            s7 += vol*v*er;
          }
        }
      }
    }
    sh(i,0) = s0; sh(i,1) = s1; sh(i,2) = s2; sh(i,3) = s3;
    sh(i,4) = s4; sh(i,5) = s5; sh(i,6) = s6; sh(i,7) = s7;
  });
  }
  auto hsh = Kokkos::create_mirror_view(HostMemSpace(), sh);
  if (!dead) {Kokkos::deep_copy(hsh, sh);}
  const int nfc = hsh.extent_int(0);
  if (pm->layout_invariant) {
    // the same per-cell terms, summed order-independently over all ranks
    std::vector<Real> rs;
    repro::ShellSums("star_ad_shell_r", 8, nfc, nmb, ks, ke, js, je, is, ie + 1,
                     KOKKOS_LAMBDA(const int q, const int m, const int k, const int j,
                                   const int g) {
      const int i = g - nx1b*x1r(m);
      if (i < is || i > ieb + 1 || (i > ieb && g <= ie)) {return 0.0;}
      if (q == 0) {return f0(m,k,j,i)*area1(m,k,j,i);}
      if (q == 1) {return area1(m,k,j,i);}
      if (i > ieb) {return 0.0;}
      const Real vol = volume(m,k,j,i);
      if (q == 2) {return vol;}
      const Real d = w0(m,IDN,k,j,i), e = w0(m,IEN,k,j,i);
      const Real h = e + eos.Pressure(d, e);
      const Real v = w0(m,IVX,k,j,i), er = ur(m,radvet::VET_E,k,j,i);
      if (q == 3) {return vol*v;}
      if (q == 4) {return vol*h;}
      if (q == 5) {return vol*er;}
      if (q == 6) {return vol*v*h;}
      return vol*v*er;
    }, rs);
    for (int i=is; i<=ie+1; ++i) {
      for (int q=0; q<8; ++q) {hsh(i,q) = rs[static_cast<size_t>(q)*nfc + i];}
    }
  } else {
    stardrive::DetSum(&hsh(is,0), 8*(ie + 2 - is));   // rank-ordered (restart-exact)
  }
  // luminosities of the wedge (the units of the history's L_in = F_in A(r_in))
  std::vector<Real> lc(nfc, 0.0), lrad(nfc, 0.0), lcf(nfc, 0.0), tgt(nfc, 0.0);
  for (int i=is; i<=ie; ++i) {
    const Real sv = hsh(i,2);
    const Real vm = hsh(i,3)/sv;
    const Real fc = (hsh(i,6)/sv - vm*hsh(i,4)/sv)
                    + (4.0/3.0)*(hsh(i,7)/sv - vm*hsh(i,5)/sv);
    lc[i] = fc*0.5*(hsh(i,1) + hsh(i+1,1));
  }
  const Real lin = star_fin_*hsh(is,1);
  for (int i=is; i<=ie+1; ++i) {
    lrad[i] = hsh(i,0);
    lcf[i] = (i > is && i <= ie) ? 0.5*(lc[i-1] + lc[i]) : 0.0;
    const Real def = lin - lrad[i] - lcf[i];
    tgt[i] = star_tap_[i]*((def > 0.0) ? def : 0.0)/hsh(i,1);
  }
  if (star_adp_) {
    // mlt_closure = pressure: target fm_IC(ln P_face) F_tot,IC(face); P_face =
    // the log-mean of the adjacent shell-mean P_gas + E/3 (the edge cell's at is, ie+1)
    auto sp = star_shp_;
    auto ww = w0;
    auto eo = eos;
    auto uu = ur;
    auto vv = volume;
    if (!dead) {
    par_for("star_adp_shell", DevExeSpace(), is, ieb, KOKKOS_LAMBDA(const int i) {
      Real s0 = 0.0, s1 = 0.0, s2 = 0.0;
      for (int m=0; m<nmb; ++m) {
        for (int k=ks; k<=ke; ++k) {
          for (int j=js; j<=je; ++j) {
            const Real vol = vv(m,k,j,i);
            s0 += vol;
            s1 += vol*eo.Pressure(ww(m,IDN,k,j,i), ww(m,IEN,k,j,i));
            s2 += vol*uu(m,radvet::VET_E,k,j,i);
          }
        }
      }
      sp(i,0) = s0; sp(i,1) = s1; sp(i,2) = s2;
    });
    }
    auto hsp = Kokkos::create_mirror_view(HostMemSpace(), sp);
    if (!dead) {Kokkos::deep_copy(hsp, sp);}
    if (pm->layout_invariant) {   // order-independent
      const int nsp = hsp.extent_int(0);
      std::vector<Real> rs;
      repro::ShellSums("star_adp_shell_r", 3, nsp, nmb, ks, ke, js, je, is, ie,
                       KOKKOS_LAMBDA(const int q, const int m, const int k, const int j,
                                     const int g) {
        const int i = g - nx1b*x1r(m);
        if (i < is || i > ieb) {return 0.0;}
        const Real vol = vv(m,k,j,i);
        if (q == 0) {return vol;}
        if (q == 1) {return vol*eo.Pressure(ww(m,IDN,k,j,i), ww(m,IEN,k,j,i));}
        return vol*uu(m,radvet::VET_E,k,j,i);
      }, rs);
      for (int i=is; i<=ie; ++i) {
        for (int q=0; q<3; ++q) {hsp(i,q) = rs[static_cast<size_t>(q)*nsp + i];}
      }
    } else {
      stardrive::DetSum(&hsp(is,0), 3*(ie + 1 - is));   // rank-ordered
    }
    std::vector<Real> lp(nfc, 0.0);
    for (int i=is; i<=ie; ++i) lp[i] = log((hsp(i,1) + hsp(i,2)/3.0)/hsp(i,0));
    const int np = static_cast<int>(star_plnp_.size());
    for (int i=is; i<=ie+1; ++i) {
      const Real x = (i == is) ? lp[is] : ((i == ie + 1) ? lp[ie]
                                           : 0.5*(lp[i-1] + lp[i]));
      Real fm;
      if (x <= star_plnp_[0]) {
        fm = star_pfm_[0];
      } else if (x >= star_plnp_[np-1]) {
        fm = star_pfm_[np-1];
      } else {
        const int k = static_cast<int>(std::upper_bound(star_plnp_.begin(),
                                                        star_plnp_.end(), x)
                                       - star_plnp_.begin()) - 1;
        const Real a = (x - star_plnp_[k])/(star_plnp_[k+1] - star_plnp_[k]);
        fm = (1.0 - a)*star_pfm_[k] + a*star_pfm_[k+1];
      }
      tgt[i] = fm*star_ftot_[i];
    }
  }
  const Real t = pm->time;
  const Real a = 1.0 - exp(-(t - star_ad_tl_)/star_ad_tau_);
  star_ad_tl_ = t;
  auto hf = Kokkos::create_mirror_view_and_copy(HostMemSpace(), star_fsub_);
  // mlt_src_time = stage: the trapezoid of tgt^{n-1}, tgt^n; hp keeps tgt^n
  auto hp = Kokkos::create_mirror_view_and_copy(HostMemSpace(), star_tgp_);
  if (star_mtc_) {
    for (int i=0; i<nfc; ++i) {
      const Real tn = tgt[i];
      if (star_tgp_ok_) tgt[i] = 0.5*(hp(i) + tn);
      hp(i) = tn;
    }
    Kokkos::deep_copy(star_tgp_, hp);
    star_tgp_ok_ = 1;
  }
  star_lsub_ = 0.0;
  for (int i=0; i<nfc; ++i) {
    Real f = hf(i) + a*(tgt[i] - hf(i));
    hf(i) = (f > 0.0) ? f : 0.0;
    star_lsub_ = std::max(star_lsub_, hf(i)*star_r2o_[i]);
  }
  Kokkos::deep_copy(star_fsub_, hf);
  // profiles (problem/mlt_closure_dout > 0): rank 0 appends, per output, three lines
  // "t <kind> values over the faces is..ie+1" in units of L_in: fsub (w A F_sub),
  // lrad, lconv; and one "t fmlt" line (A F_MLT) at the first output
  if (star_ad_dout_ > 0.0 && t >= star_ad_tout_ && global_variable::my_rank == 0) {
    auto hm = Kokkos::create_mirror_view_and_copy(HostMemSpace(), star_fm_);
    FILE *fp = fopen(star_ad_file_, "a");
    if (fp != nullptr) {
      const char *kind[4] = {"fsub", "lrad", "lconv", "fmlt"};
      for (int q=0; q<4; ++q) {
        if (q == 3 && star_ad_tout_ > 0.0) break;
        fprintf(fp, "%.10e %s", t, kind[q]);
        for (int i=is; i<=ie+1; ++i) {
          Real v = 0.0;
          if (q == 0) v = StarMltW(t)*hf(i)*hsh(i,1);
          if (q == 1) v = lrad[i];
          if (q == 2) v = lcf[i];
          if (q == 3) v = hm(i)*hsh(i,1);
          fprintf(fp, " %.6e", v/lin);
        }
        fprintf(fp, "\n");
      }
      // the shell-mean radiation energy density per CELL is..ie
      // (code units, not normalised; a trailing 0 keeps the face count)
      fprintf(fp, "%.10e emean", t);
      for (int i=is; i<=ie; ++i) {fprintf(fp, " %.6e", hsh(i,5)/hsh(i,2));}
      fprintf(fp, " 0\n");
      fclose(fp);
    }
    star_ad_tout_ = star_ad_dout_*floor(t/star_ad_dout_ + 1.0);
  } else if (star_ad_dout_ > 0.0 && t >= star_ad_tout_) {
    star_ad_tout_ = star_ad_dout_*floor(t/star_ad_dout_ + 1.0);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void StarRampKeys()
//! \brief problem/mlt_ramp_start, mlt_ramp_time.
//! Both keys default to auto.  A number is used as given, mlt_ramp_start = -1 = no ramp.
//! auto on a FRESH start (mlt_flux_frozen only, else no ramp): start = 0, time = the
//! convective saturation time t_sat = mlt_ramp_nefold/(mlt_ramp_sigma_frac sigma_max)
//! (defaults 10.5 = ln(v_MLT/v_seed) and 0.61 = sigma_eff/sigma_max of a red
//! supergiant), sigma_max from the IC column (StarN2Compute); the mass-weighted median
//! 1/sigma (StarN2Median) is printed.  Computed once and kept in the restart file
//! (kStarRmpTag).  A restart or star_ic_remap_file start with auto and no stored
//! numbers: no ramp.

void StarRampKeys(ParameterInput *pin, Mesh *pm, const bool restart, const bool star_rmp,
                  std::vector<char> &pgen_rststate, StarColumn &col) {
  MeshBlockPack *pmbp = pm->pmb_pack;
  auto *pvet = pmbp->pradvet;
  const Real ar = pvet->arad;
  auto &eos = col.eos;
  const std::string ms = pin->GetOrAddString("problem","mlt_ramp_start","auto");
  const std::string mt = pin->GetOrAddString("problem","mlt_ramp_time","auto");
  const bool sa = (ms == "auto"), ta = (mt == "auto");
  star_mrs_ = sa ? -1.0 : static_cast<Real>(atof(ms.c_str()));
  star_mrt_ = ta ? 0.0 : static_cast<Real>(atof(mt.c_str()));
  Real st[2] = {-1.0, 0.0};
  bool have = false;
  if (restart || star_rmp) {   // strip the trailer (the last one) whatever the keys say
    have = StarStripTrailer(pgen_rststate, kStarRmpTag, 2, st);
  }
  const bool on = !(!sa && star_mrs_ < 0.0);   // an explicit negative start: no ramp
  if ((sa || ta) && on) {
    std::string how;
    if (restart || star_rmp) {
      if (have) {
        if (sa) star_mrs_ = st[0];
        if (ta) star_mrt_ = st[1];
        star_mr_store_ = true;
        how = "restart file (computed at the fresh start)";
      } else {
        star_mrs_ = -1.0;
        how = "no stored numbers in the restart file: NO ramp";
      }
    } else if (!star_mlt_) {
      star_mrs_ = -1.0;
      how = "mlt_flux_frozen = false: NO ramp";
    } else {
      StarN2Compute(pmbp, eos, ar);
      if (star_n2_.smax > 0.0) {
        const Real nef = pin->GetOrAddReal("problem","mlt_ramp_nefold",10.5);
        const Real sfr = pin->GetOrAddReal("problem","mlt_ramp_sigma_frac",0.61);
        if (!(nef > 0.0) || !(sfr > 0.0)) {
          StarFatal("problem/mlt_ramp_nefold and mlt_ramp_sigma_frac must be > 0",
                    __FILE__, __LINE__);
        }
        StarN2Median(pmbp, eos, ar);
        if (sa) star_mrs_ = 0.0;
        if (ta) star_mrt_ = nef/(sfr*star_n2_.smax);
        if (global_variable::my_rank == 0) {
          std::cout << "star_vet: mlt_ramp auto rule v2: t_sat = n_efold " << nef
                    << " / (sigma_frac " << sfr << " sigma_max) = "
                    << nef/(sfr*star_n2_.smax) << " s" << std::endl;
        }
        star_mr_store_ = true;
        how = "IC column N^2";
      } else {
        star_mrs_ = -1.0;
        how = "no unstable cell below r_int: NO ramp";
      }
    }
    if (global_variable::my_rank == 0) {
      std::cout << "star_vet: mlt_ramp auto (start " << ms << ", time " << mt
                << ") from " << how << ": start = " << star_mrs_ << " s ("
                << star_mrs_/86400.0 << " d), time = " << star_mrt_ << " s ("
                << star_mrt_/86400.0 << " d)";
      if (star_n2_.done && star_n2_.smax > 0.0) {
        std::cout << "; sigma_max " << star_n2_.smax << " /s (1/sigma "
                  << 1.0/star_n2_.smax/86400.0 << " d) at r/r_int "
                  << star_n2_.r[star_n2_.ipk]/star_rint_ << ", unstable cells r/r_int "
                  << star_n2_.r[star_n2_.iu0]/star_rint_ << " - "
                  << star_n2_.r[star_n2_.iu1]/star_rint_ << " (" << star_n2_.nu
                  << " cells), mass-weighted median 1/sigma " << star_n2_.med/86400.0
                  << " d";
      }
      std::cout << std::endl;
    }
  }
}

}  // namespace star
