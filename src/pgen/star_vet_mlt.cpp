//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file star_vet_mlt.cpp
//! \brief star_vet (piece): the frozen, ramped or adaptive MLT flux and its deposit.

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "pgen/star_vet.hpp"
#include "pgen/pgen_eos_utils.hpp"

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
  star_fmf_.assign(nfc, 0.0);
  int nfm1 = 0;   // faces with 1 - fm under the floor (fm stored to 7 digits)
  for (int i=0; i<nfc; ++i) {
    const Real r = gx1f[i];
    int n; Real w;
    StarProfIdx(r, star_rlo_, star_dr_, nf, n, w);
    const Real fm = (1.0 - w)*hM[n] + w*hM[n+1];
    const Real fr = StarFluxInterp(hF[n], hF[n+1], w);   // F may be 0
    Real om = 1.0 - fm;
    if (fm > 0.0 && !(om >= 1.0e-6)) {   // F_MLT = F_rad fm/(1-fm): Inf/negative at 1
      ++nfm1;
      om = 1.0e-6;
    }
    // (fm < 0: motions beyond the zone's edge carry heat inward)
    hfm(i) = (fm != 0.0) ? fr*fm/om : 0.0;
    star_fmf_[i] = (fm > 0.0) ? fm : 0.0;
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
      Real s = (tp > 0.0) ? fm/tp : ((fm > 0.0) ? 1.0 : ((fm < 0.0) ? -1.0 : 0.0));
      s = (s < -1.0) ? -1.0 : ((s > 1.0) ? 1.0 : s);
      star_tap_[i] = (hfm(i) != 0.0) ? s : 0.0;   // (its sign: the column's flux)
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
    if (nfm1 > 0) {
      std::cout << "### star_vet: mlt_flux_frozen: 1 - F_MLT/F floored at 1e-6 on "
                << nfm1 << " faces (the IC's fm column reaches 1)" << std::endl;
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void StarAdaptiveSetup()
//! \brief problem/mlt_closure = adaptive: the closure's column and its state, fresh or
//! from the restart file's block

void StarAdaptiveSetup(ParameterInput *pin, Mesh *pm, const bool restart,
                       const std::vector<char> &pgen_rststate, StarColumn &col) {
  MeshBlockPack *pmbp = pm->pmb_pack;
  auto *pvet = pmbp->pradvet;
  const int nx1r = x1rows::Rows(pm);
  const int cn1 = col.cn1;
  if (!star_mlt_) {
    StarFatal("problem/mlt_closure = adaptive needs problem/mlt_flux_frozen = true "
              "(the IC's F_MLT is its start profile and its FeCZ mask)",
              __FILE__, __LINE__);
  }
  if (pvet->t2pf1.extent_int(0) <= 0) {
    StarFatal("problem/mlt_closure = adaptive needs the step's face fluxes "
              "(<rad_vet>/time_scheme = sdirk2 or be)", __FILE__, __LINE__);
  }
  // mlt_relax_time: auto (default, StarRampKeys: star_rlx_auto_) or a number [s]
  const std::string rts = pin->GetOrAddString("problem","mlt_relax_time","auto");
  star_ad_tau_ = (rts == "auto") ? star_rlx_auto_ : static_cast<Real>(atof(rts.c_str()));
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
  Kokkos::realloc(star_shs_, nfc, 6);
  Kokkos::realloc(star_lcp_, nfc);
  star_ad_tl_ = pm->time;
  star_ad_cyc_ = -1;
  if (restart) {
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
      // behind F_sub: 1 an older file's target (not read), 2 L_conv,res and L_rad
      const int nx = (hdr[1] > 0) ? hdr[1]*nfc : 0;
      if (hdr[0] != nfc || hdr[1] < 0 || hdr[1] > 2 ||
          blk.size() != sizeof(hdr) + (nfc + 1 + nx)*sizeof(Real)) {
        StarFatal("the restart file's adaptive MLT profile does not match this radial "
                  "grid", __FILE__, __LINE__);
      }
      std::vector<Real> tmp(nfc + 1 + nx);
      std::memcpy(tmp.data(), blk.data() + sizeof(hdr), tmp.size()*sizeof(Real));
      star_ad_tl_ = tmp[0];
      auto hf = Kokkos::create_mirror_view(star_fsub_);
      for (int i=0; i<nfc; ++i) hf(i) = tmp[i+1];
      Kokkos::deep_copy(star_fsub_, hf);
      if (hdr[1] == 2) {
        auto hc = Kokkos::create_mirror_view(star_lcp_);
        for (int i=0; i<nfc; ++i) hc(i) = tmp[nfc+1+i];
        Kokkos::deep_copy(star_lcp_, hc);
        star_lrd_.assign(tmp.begin() + 2*nfc + 1, tmp.end());
      } else if (global_variable::my_rank == 0) {
        std::cout << "star_vet: NOTE mlt_closure = adaptive: no L_rad of the last step "
                     "in the restart file, F_sub waits one step" << std::endl;
      }
    }
  }
  {
    auto hf = Kokkos::create_mirror_view_and_copy(HostMemSpace(), star_fsub_);
    star_lsub_ = 0.0;
    for (int i=0; i<nfc; ++i) star_lsub_ = std::max(star_lsub_, hf(i)*star_r2o_[i]);
  }
  // esrc from F_sub (bitwise the start-up esrc when F_sub = F_MLT and w = 1)
  StarApplyMltW(pm, StarMltW(pm->time), 0.0);
  if (global_variable::my_rank == 0) {
    std::cout << "star_vet: mlt_closure = adaptive, relax time " << star_ad_tau_
              << " s, every cycle, taper "
              << pin->GetReal("problem","mlt_closure_taper") << ", update clock "
              << star_ad_tl_ << ", max L_sub = " << star_lsub_ << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void StarApplyMltW()
//! \brief rebuild <rad_vet>/esrc = w (frozen MLT deposit), with exactly the operations of
//! the start-up kernels (w = 1: bitwise the same esrc).  h: the time past F_sub's
//! (mlt_src_time = stage: c dt).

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
  auto x1r = star_x1r_;
  const int nx1b = indcs.nx1;
  par_for("star_esrc_w", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const int g = i + nx1b*x1r(m);
    const Real fl = fmd(g) + a*(ftg(g) - fmd(g));
    const Real fr = fmd(g+1) + a*(ftg(g+1) - fmd(g+1));
    es(m,k,j,i) = w*(-(area1(m,k,j,i+1)*fr - area1(m,k,j,i)*fl)/volume(m,k,j,i));
  });
  star_mw_ = w;
}

//----------------------------------------------------------------------------------------
//! \fn void StarAdaptiveUpdate()
//! \brief the adaptive shell-mean deficit closure (star_ad_) over the step just done: the
//! target from its comoving luminosity (RadiationVet::StepLum, what its solves moved,
//! less the light the gas carried: f0x1 alone is the lab-frame flux of the last solve,
//! whose face velocity is not one of t^{n+1}, FaceSlip) and from L_conv,res of the shell
//! sums (deterministic: one thread per radial index, serial over the columns; MPI sum),
//! the mean of the step's two ends; then the relaxation F_sub += (1 - exp(-(t -
//! t_last)/tau)) (target - F_sub), clip >= 0.  No step behind it (a fresh start, a
//! restart file without its L_rad): F_sub and its clock wait for one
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
  auto &area1 = pmbp->pcoord->area.x1f;
  auto &volume = pmbp->pcoord->volume;
  auto sh = star_shs_;
  // under mesh/layout_invariant the serial sums below are overwritten by the
  // order-independent repro::ShellSums: skipped
  const bool dead = pm->layout_invariant;
  if (!dead) {
  par_for("star_ad_shell", DevExeSpace(), is, ieb+1, KOKKOS_LAMBDA(const int i) {
    Real s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0, s4 = 0.0, s5 = 0.0;
    for (int m=0; m<nmb; ++m) {
      for (int k=ks; k<=ke; ++k) {
        for (int j=js; j<=je; ++j) {
          s0 += area1(m,k,j,i);
          if (i <= ieb) {
            const Real vol = volume(m,k,j,i);
            const Real d = w0(m,IDN,k,j,i), e = w0(m,IEN,k,j,i);
            const Real v = w0(m,IVX,k,j,i), er = ur(m,radvet::VET_E,k,j,i);
            const Real h = e + eos.Pressure(d, e) + (4.0/3.0)*er +
                           0.5*d*(v*v + SQR(w0(m,IVY,k,j,i)) + SQR(w0(m,IVZ,k,j,i)));
            s1 += vol;
            s2 += vol*d;
            s3 += vol*d*v;
            s4 += vol*h;
            s5 += vol*v*h;
          }
        }
      }
    }
    sh(i,0) = s0; sh(i,1) = s1; sh(i,2) = s2; sh(i,3) = s3;
    sh(i,4) = s4; sh(i,5) = s5;
  });
  }
  auto hsh = Kokkos::create_mirror_view(HostMemSpace(), sh);
  if (!dead) {Kokkos::deep_copy(hsh, sh);}
  const int nfc = hsh.extent_int(0);
  if (pm->layout_invariant) {
    // the same per-cell terms, summed order-independently over all ranks
    std::vector<Real> rs;
    repro::ShellSums("star_ad_shell_r", 6, nfc, nmb, ks, ke, js, je, is, ie + 1,
                     KOKKOS_LAMBDA(const int q, const int m, const int k, const int j,
                                   const int g) {
      const int i = g - nx1b*x1r(m);
      if (i < is || i > ieb + 1 || (i > ieb && g <= ie)) {return 0.0;}
      if (q == 0) {return area1(m,k,j,i);}
      if (i > ieb) {return 0.0;}
      const Real vol = volume(m,k,j,i);
      if (q == 1) {return vol;}
      const Real d = w0(m,IDN,k,j,i), e = w0(m,IEN,k,j,i);
      const Real v = w0(m,IVX,k,j,i);
      if (q == 2) {return vol*d;}
      if (q == 3) {return vol*d*v;}
      const Real h = e + eos.Pressure(d, e) + (4.0/3.0)*ur(m,radvet::VET_E,k,j,i) +
                     0.5*d*(v*v + SQR(w0(m,IVY,k,j,i)) + SQR(w0(m,IVZ,k,j,i)));
      return (q == 4) ? vol*h : vol*v*h;
    }, rs);
    for (int i=is; i<=ie+1; ++i) {
      for (int q=0; q<6; ++q) {hsh(i,q) = rs[static_cast<size_t>(q)*nfc + i];}
    }
  } else {
    stardrive::DetSum(&hsh(is,0), 6*(ie + 2 - is));   // rank-ordered (restart-exact)
  }
  // luminosities of the wedge (the units of the history's L_in = F_in A(r_in))
  std::vector<Real> lc(nfc, 0.0), tgt(nfc, 0.0);
  for (int i=is; i<=ie; ++i) {
    // (rising gas is lighter than sinking gas: the shell's volume mean of v is > 0 with
    // no mass moved, so the mean motion is that of the mass)
    const Real fc = (hsh(i,5) - hsh(i,3)/hsh(i,2)*hsh(i,4))/hsh(i,1);
    lc[i] = fc*0.5*(hsh(i,0) + hsh(i+1,0));
  }
  if (pvet->StepLumOk()) {
    star_lrd_.assign(nfc, 0.0);
    for (int i=is; i<=ie+1; ++i) star_lrd_[i] = pvet->StepLum(i, true);
  }
  const bool step = !star_lrd_.empty();   // (a step behind the state)
  auto hf = Kokkos::create_mirror_view_and_copy(HostMemSpace(), star_fsub_);
  auto hc = Kokkos::create_mirror_view_and_copy(HostMemSpace(), star_lcp_);
  const Real lin = star_fin_*hsh(is,0);
  for (int i=is; i<=ie+1; ++i) {
    const Real lcf = (i > is && i <= ie) ? 0.5*(lc[i-1] + lc[i]) : 0.0;
    if (step) {
      const Real def = lin - star_lrd_[i] - 0.5*(hc(i) + lcf);
      // (a deficit of the other sign than the column's flux is not the closure's)
      tgt[i] = ((star_tap_[i] < 0.0) ? -star_tap_[i]*((def < 0.0) ? def : 0.0) :
                star_tap_[i]*((def > 0.0) ? def : 0.0))/hsh(i,0);
    } else {
      tgt[i] = hf(i);
    }
    hc(i) = lcf;
  }
  Kokkos::deep_copy(star_lcp_, hc);
  const Real t = pm->time;
  const Real a = 1.0 - exp(-(t - star_ad_tl_)/star_ad_tau_);
  if (step) star_ad_tl_ = t;
  if (star_mtc_) {   // (the stages' target, StarApplyMltW)
    auto hp = Kokkos::create_mirror_view(star_tgp_);
    for (int i=0; i<nfc; ++i) hp(i) = tgt[i];
    Kokkos::deep_copy(star_tgp_, hp);
  }
  star_lsub_ = 0.0;
  for (int i=0; i<nfc; ++i) {
    Real f = hf(i) + a*(tgt[i] - hf(i));
    hf(i) = (star_tap_[i] < 0.0) ? ((f < 0.0) ? f : 0.0) : ((f > 0.0) ? f : 0.0);
    star_lsub_ = std::max(star_lsub_, hf(i)*star_r2o_[i]);
  }
  Kokkos::deep_copy(star_fsub_, hf);
}

//----------------------------------------------------------------------------------------
//! \fn const StarMltScales &StarMltAutoScales()
//! \brief the convective scales of the IC column at its max F_MLT/F row,
//! for mlt_relax_time = auto and mlt_ramp_nefold = auto, computed once (fresh start):
//!   F_c = the frozen F_MLT of the row's two faces (mean); max F_MLT/F < 1e-3: none
//!   (the callers fall back to 1500 s and 10.5),
//!   nabla_ad = P chi_T/(chi_rho rho T c_p) of gas + radiation,
//!   rho T c_p = rho T c_v + P chi_T^2/chi_rho, l = alpha H_p, H_p = P/(rho g),
//!   v_MLT = (alpha nabla_ad F_c/(4 rho))^(1/3) (MLT: F_c = 4 rho c_p T v^3/(g delta l)),
//!   turnover t_c = l/v_MLT;
//!   alpha = problem/mlt_alpha, else "alpha_MLT x" or "alpha x" in the header of
//!   star_ic_file, else FATAL (needed only by these auto keys);
//!   v_seed: the seed (star_seed, an eint factor 1 + seed at fixed rho; with
//!   star_seed_rad E too) is a temperature excess dT/T = seed f_g after the
//!   gas-radiation exchange (f_g = rho T c_v,g/(rho T c_v), 1 with star_seed_rad), i.e.
//!   the buoyant density
//!   deficit d rho/rho = (chi_T/chi_rho) dT/T at fixed P; v_seed = g (d rho/rho)/sigma;
//!   n_efold = ln(v_MLT/v_seed).
struct StarMltScales {
  bool done = false, ok = false, nok = false;
  int i = 0;
  Real alpha = 0.0, tc = 0.0, vm = 0.0, vs = 0.0, nef = 0.0;
};
static StarMltScales star_msc_;

static Real StarMltAlpha(ParameterInput *pin, std::string &src) {
  if (pin->DoesParameterExist("problem","mlt_alpha")) {
    src = "problem/mlt_alpha";
    return pin->GetReal("problem","mlt_alpha");
  }
  std::ifstream f(pin->GetString("problem","star_ic_file"));
  std::string l;
  while (std::getline(f, l)) {
    if (l.empty() || l[0] != '#') break;
    for (const char *key : {"alpha_MLT ", " alpha "}) {
      const std::size_t p = l.find(key);
      if (p == std::string::npos) continue;
      const char *b = l.c_str() + p + std::string(key).size();
      char *e = nullptr;
      const Real a = static_cast<Real>(strtod(b, &e));
      if (e != b && a > 0.0) {
        src = "star_ic_file header";
        return a;
      }
    }
  }
  StarFatal("problem/mlt_relax_time = auto / mlt_ramp_nefold = auto need the IC "
            "column's MLT alpha: set problem/mlt_alpha (none in the star_ic_file header)",
            __FILE__, __LINE__);
  return 0.0;
}

static const StarMltScales &StarMltAutoScales(ParameterInput *pin, Mesh *pm,
                                              StarColumn &col) {
  StarMltScales &sc = star_msc_;
  if (sc.done) return sc;
  sc.done = true;
  MeshBlockPack *pmbp = pm->pmb_pack;
  const Real ar = pmbp->pradvet->arad;
  auto &eos = col.eos;
  StarN2Compute(pmbp, eos, ar);
  const StarN2Col &c2 = star_n2_;
  if (!(c2.smax > 0.0) || star_fm_.extent_int(0) <= 0) return sc;
  auto hfm = Kokkos::create_mirror_view_and_copy(HostMemSpace(), star_fm_);
  const int nfc = hfm.extent_int(0);
  auto fcell = [&](const int i) {
    return (i >= 0 && i + 1 < nfc) ? 0.5*(hfm(i) + hfm(i+1)) : 0.0;
  };
  // the row of max F_MLT/F (the frozen profile's fmlt, cell = mean of its 2 faces);
  // below kStarMltNegl the parametrised flux is negligible: no scales (1500 s / 10.5)
  const int nff = static_cast<int>(star_fmf_.size());
  auto fmcell = [&](const int n) {
    return (n >= 0 && n + 1 < nff) ? 0.5*(star_fmf_[n] + star_fmf_[n+1]) : 0.0;
  };
  // active cells inside r_int (StarN2Compute's range)
  const int nr = std::min(static_cast<int>(c2.r.size()) - 1, c2.iex);
  int i = -1;
  Real fmx = 0.0;
  for (int n = c2.is; n <= nr; ++n) {
    if (fmcell(n) > fmx && fcell(n) > 0.0) {
      fmx = fmcell(n);
      i = n;
    }
  }
  constexpr Real kStarMltNegl = 1.0e-3;
  if (i < 0 || !(fmx >= kStarMltNegl)) {
    if (global_variable::my_rank == 0) {
      std::cout << "star_vet: mlt auto scales: max F_MLT/F of the IC column " << fmx
                << " < " << kStarMltNegl << " (negligible): no MLT scales" << std::endl;
    }
    return sc;
  }
  std::string asrc;
  const Real al = StarMltAlpha(pin, asrc);
  const Real d = c2.dd[i], t = c2.tt[i], g = c2.gg[i];
  Real eg, pg, crg, ctg, cvg;
  eos.ThermoAt(d, t, eg, pg, crg, ctg, cvg);
  Real p, chr, cht, rtcv;
  const Real nad = pgen_eos::GradAdRad(d, t, pg, crg, ctg, cvg, ar*SQR(SQR(t))/3.0, p,
                                       chr, cht, rtcv);
  const Real hp = p/(d*g), fc = fcell(i);
  sc.i = i;
  sc.alpha = al;
  sc.vm = std::cbrt(al*nad*fc/(4.0*d));
  sc.tc = al*hp/sc.vm;
  sc.ok = std::isfinite(sc.tc) && sc.tc > 0.0;
  const StarSeed &sdk = StarSeedKeys(pin, pm, col);
  const Real sd = fabs(sdk.amp);
  const bool srad = sdk.rad;
  const Real fg = srad ? 1.0 : d*t*cvg/rtcv;
  const Real sgi = (c2.sg[i] > 0.0) ? c2.sg[i] : c2.smax;
  sc.vs = g*(cht/chr)*sd*fg/sgi;
  sc.nef = (sc.vs > 0.0 && sc.vm > sc.vs) ? log(sc.vm/sc.vs) : 0.0;
  sc.nok = sc.ok && sc.nef > 0.0;
  if (global_variable::my_rank == 0) {
    std::cout << "star_vet: mlt auto scales at r " << c2.r[i]
              << " (the max F_MLT/F row: " << fmx << (c2.sg[i] > 0.0 ? "" :
                  "; stable in the IC: sigma_max used") << "): alpha " << al
              << " (" << asrc << "), H_p " << hp << ", nabla_ad " << nad << ", F_MLT "
              << fc << ", v_MLT " << sc.vm << ", turnover l/v_MLT " << sc.tc
              << " s; seed " << sd << (srad ? " (T)" : " (eint, f_g ") << fg
              << (srad ? "" : ")") << ", sigma " << sgi << " /s, v_seed " << sc.vs
              << ", ln(v_MLT/v_seed) " << sc.nef << std::endl;
  }
  return sc;
}

//----------------------------------------------------------------------------------------
//! \fn void StarRampKeys()
//! \brief problem/mlt_ramp_start, mlt_ramp_time.
//! Both keys default to auto.  A number is used as given, mlt_ramp_start = -1 = no ramp.
//! auto on a FRESH start (mlt_flux_frozen only, else no ramp): start = 0, time = the
//! convective saturation time t_sat.  problem/mlt_ramp_shape:
//!   growth (default): t_sat = when convection that grows from the seed carries the
//!   column's F_MLT, by the column's linear equations (StarOnset); the gas's flux then
//!   grows as exp(g t), and the frozen flux is what it leaves:
//!   w = 1 - exp(g (t - t_sat)).  Nothing grows (no seed, no unstable wave): FATAL, the
//!   flux would never be handed over;
//!   cosine: w = 0.5 (1 + cos(pi t/t_sat)), t_sat = mlt_ramp_nefold/(mlt_ramp_sigma_frac
//!   sigma_max) (defaults ln(v_MLT/v_seed) or 10.5, and 0.61 = sigma_eff/sigma_max of a
//!   red supergiant), sigma_max from the IC column (StarN2Compute).
//! The mass-weighted median 1/sigma (StarN2Median) is printed.  Computed once and kept in
//! the restart file (kStarRmpTag, kStarRgrTag); a named start or time takes the cosine.
//! A restart with auto and no stored numbers: no ramp.

void StarRampKeys(ParameterInput *pin, Mesh *pm, const bool restart,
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
  if (restart) {   // strip the trailer (the last one) whatever the keys say
    have = StarStripTrailer(pgen_rststate, kStarRmpTag, 2, st);
  }
  Real rls = 0.0;
  const bool hrl = restart && StarStripTrailer(pgen_rststate, kStarRlxTag, 1, &rls);
  if (restart) StarStripTrailer(pgen_rststate, kStarRgrTag, 1, &star_mrg_);
  if (!(sa && ta)) star_mrg_ = 0.0;
  const bool on = !(!sa && star_mrs_ < 0.0);   // an explicit negative start: no ramp
  if ((sa || ta) && on) {
    std::string how;
    if (restart) {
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
      const std::string shp = pin->GetOrAddString("problem","mlt_ramp_shape","growth");
      if (shp != "growth" && shp != "cosine") {
        StarFatal("problem/mlt_ramp_shape must be growth or cosine", __FILE__, __LINE__);
      }
      if (star_n2_.smax > 0.0 && shp == "growth" && sa && ta) {
        star_mrs_ = 0.0;
        if (!StarOnset(pin, pm, col, star_mrt_, star_mrg_)) {
          StarFatal("mlt_ramp_time = auto: no convection grows from the seed in this "
                    "column (star_seed, star_seed_band); name mlt_ramp_time or "
                    "mlt_ramp_start = -1 (the flux stays)", __FILE__, __LINE__);
        }
        StarN2Median(pmbp, eos, ar);
        star_mr_store_ = true;
        how = "the growth of the seed in the IC column";
      } else if (star_n2_.smax > 0.0) {
        // mlt_ramp_nefold: auto (default) = ln(v_MLT/v_seed) at the max F_MLT/F row
        // (StarMltAutoScales; 10.5 where it cannot be formed), or a number
        const std::string nes = pin->GetOrAddString("problem","mlt_ramp_nefold","auto");
        Real nef = 10.5;
        if (nes == "auto") {
          const StarMltScales &sc = StarMltAutoScales(pin, pm, col);
          if (sc.nok) nef = sc.nef;
          if (global_variable::my_rank == 0) {
            std::cout << "star_vet: mlt_ramp_nefold = auto: " << nef
                      << (sc.nok ? " = ln(v_MLT/v_seed) at the max F_MLT/F row"
                                 : " (v_MLT/v_seed not formed: the old default)")
                      << std::endl;
          }
        } else {
          nef = static_cast<Real>(atof(nes.c_str()));
        }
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
  // problem/mlt_relax_time = auto (the default) with mlt_closure = adaptive:
  // mlt_relax_turnovers (default 1) x the MLT turnover at the max F_MLT/F row; a restart
  // takes the stored number (none stored: 1500 s, the old default)
  star_rlx_store_ = false;
  const bool adp = pin->DoesParameterExist("problem","mlt_closure") &&
                   pin->GetString("problem","mlt_closure") == "adaptive";
  const bool rla = !pin->DoesParameterExist("problem","mlt_relax_time") ||
                   pin->GetString("problem","mlt_relax_time") == "auto";
  if (adp && rla && star_mlt_) {
    std::string how;
    if (restart) {
      star_rlx_auto_ = hrl ? rls : 1500.0;
      star_rlx_store_ = hrl;
      how = hrl ? "restart file (computed at the fresh start)"
                : "no stored number in the restart file: 1500 s (the old default)";
    } else {
      const Real kt = pin->GetOrAddReal("problem","mlt_relax_turnovers",1.0);
      if (!(kt > 0.0)) {
        StarFatal("problem/mlt_relax_turnovers must be > 0", __FILE__, __LINE__);
      }
      const StarMltScales &sc = StarMltAutoScales(pin, pm, col);
      if (sc.ok) {
        star_rlx_auto_ = kt*sc.tc;
        star_rlx_store_ = true;
        how = std::to_string(kt) + " x the MLT turnover at the max F_MLT/F row";
      } else {
        star_rlx_auto_ = 1500.0;
        how = "no turnover (max F_MLT/F < 1e-3, no unstable cell or no F_MLT): "
              "1500 s (the old default)";
      }
    }
    if (global_variable::my_rank == 0) {
      std::cout << "star_vet: mlt_relax_time = auto: " << star_rlx_auto_ << " s from "
                << how << std::endl;
    }
  }
}

}  // namespace star
