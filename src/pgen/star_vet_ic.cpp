//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file star_vet_ic.cpp
//! \brief star_vet (piece): the initial state of the cells (StarInitialState): the
//! column, a profile's table (StarProfileState), or gas from a file (StarGasFile), with
//! the seeds.
//!
//!  called from: star_vet.cpp
//!  calls into: star_vet_seed.cpp, star_vet_column.cpp

#include <algorithm>
#include <cstdio>
#include <functional>
#include <iostream>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "pgen/star_vet.hpp"
#include "hydro/hydro_wball.hpp"   // (WbRadRef: the wb_level rr potentials)

namespace star {

void StarGasFile(const std::string &fn, Mesh *pm);

//----------------------------------------------------------------------------------------
//! \fn void StarProfileState()
//! \brief problem/star_ic_profile = true.  The initial state of the BSG reference
//! Athena++ pgen bsg_star.cpp (ProblemGenerator), in cgs (star_ic_profile_file = its
//! profile: r T rho M kappa F_r per line, cgs, ascending r; that
//! code reads the same table in code units, a pure rescaling):
//!  * r <= rmax (the file's last r): rho, T, F_r LINEAR in r between the bracketing rows
//!    (its lleft/lright search and formula, verbatim);
//!  * r > rmax: T = T(rmax), rho = max(rho_rmax exp(-g (r - rmax)/(P/rho)), dfloor),
//!    F_r = 0, with g = G M_rmax/rmax^2 (r/rmax)^2 EXACTLY as that code (the factor
//!    grows outward; the paper's "local gravity" would be (rmax/r)^2: reproduced, not
//!    fixed), P/rho = this EOS's code temperature T/T_unit (gas pressure only);
//!  * gas energy from the UNPERTURBED rho and T (its IEN = rho T/(gamma - 1)), E = a
//! T^4, F1 = F_r (its two-zone intensities have exactly these moments), F2 = F3 = 0, v =
//! 0; * the perturbation rho *= 1 + amp (U - 0.5) where the unperturbed rho > rho_thr,
//!    U uniform per cell from StarCellUniform(global cell index) (there: srand(gid),
//!    rand()): isobaric (P, E unchanged).  The potential energy of etotgrav uses the
//! perturbed rho. * the comoving x1 face fluxes f0x1 = the profile's F_r at the faces.
//! Fresh starts only (UserProblem returns before on a restart).  The ghost cells are
//! filled the same way and then overwritten by the (unchanged) boundary conditions.

void StarProfileState(ParameterInput *pin, Mesh *pm, const StarProfile &prof,
                      const bool srad, const bool sdef, StarColumn &col) {
  MeshBlockPack *pmbp = pm->pmb_pack;
  auto *pvet = pmbp->pradvet;
  const Real ar = pvet->arad;
  const Real efl = pvet->e_floor;
  const bool hcs = pm->use_cubed_sphere;
  radvet::FluidRef fl = radvet::FluidRef::Get(pmbp);
  auto *ph = &fl;
  auto &indcs = pm->mb_indcs;
  const int ng = indcs.ng;
  const int n1m1 = indcs.nx1 + 2*indcs.ng - 1;
  const int n2m1 = (indcs.nx2 > 1) ? (indcs.nx2 + 2*indcs.ng - 1) : 0;
  const int n3m1 = (indcs.nx3 > 1) ? (indcs.nx3 + 2*indcs.ng - 1) : 0;
  const int nmb1 = pmbp->nmb_thispack - 1;
  const int nx1b = indcs.nx1;
  auto x1r = star_x1r_;
  auto &x1v = pmbp->pcoord->x1v;
  const Real gm = star_gm_, rin = star_rin_;
  const Real rlo = star_rlo_, dr = star_dr_;
  auto &eos = col.eos;
  const Real star_tk = col.star_tk;
  const int nf = star_nf_;
  auto uh = ph->u0;
  auto ur = pvet->u0;
  auto ff0 = pvet->f0x1;
  const bool gmc = star_gmc_, bal = star_bal_;
  auto pgc = star_phig_;
  auto cbd = star_bd_, cbe = star_be_;
  auto sfc = star_sfac_;
  const bool spr = sdef && !star_eq_;
  if (hcs) {
    StarFatal("problem/star_ic_profile needs the spherical-polar wedge",
              __FILE__, __LINE__);
  }
  if (pmbp->punit != nullptr && (std::fabs(pmbp->punit->length_cgs() - 1.0) > 1.0e-12
      || std::fabs(pmbp->punit->density_cgs() - 1.0) > 1.0e-12)) {
    StarFatal("problem/star_ic_profile needs <units> length_cgs = mass_cgs = 1 (cgs r, "
              "rho)", __FILE__, __LINE__);
  }
  const Real lamp = pin->GetOrAddReal("problem","star_ic_profile_amp",0.05);
  // the reference threshold rho > 0.01 in ITS code units: rho_thr [cgs] = 0.01
  // rho_unit (of its input file, not supplied).  No default: the run states its
  // assumption.
  const Real lthr = pin->GetReal("problem","star_ic_profile_rho_thr");
  const int lrng = pin->GetOrAddInteger("problem","star_ic_profile_rng",0);
  const int np = static_cast<int>(prof.pr.size());
  const int nm = nmb1 + 1, nc1 = n1m1 + 1;
  DualArray2D<Real> lD("star_lin_d", nm, nc1), lE("star_lin_eg", nm, nc1);
  DualArray2D<Real> lR("star_lin_er", nm, nc1), lF("star_lin_f", nm, nc1);
  DualArray2D<Real> lFf("star_lin_ff", nm, nc1 + 1);
  DualArray2D<std::int64_t> lof("star_lin_off", nm, 3);
  auto hx1v = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pmbp->pcoord->x1v);
  auto hx1f = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pmbp->pcoord->xx1f);
  const Real tk = star_tk;
  for (int m=0; m<nm; ++m) {
    const LogicalLocation &ll = pm->lloc_eachmb[pmbp->gids + m];
    lof.h_view(m,0) = static_cast<std::int64_t>(ll.lx1)*indcs.nx1;
    lof.h_view(m,1) = static_cast<std::int64_t>(ll.lx2)*indcs.nx2;
    lof.h_view(m,2) = static_cast<std::int64_t>(ll.lx3)*indcs.nx3;
    for (int i=0; i<nc1; ++i) {
      const Real x1 = hx1v(m,i);
      Real rho, tem, flx;
      prof.At(x1, eos, star_tk, rho, tem, flx);
      Real ee, pp, cr, ct, cv;
      eos.ThermoAt(rho, tem/tk, ee, pp, cr, ct, cv);
      const Real tc = tem/tk;
      lD.h_view(m,i) = rho;
      lE.h_view(m,i) = ee;
      lR.h_view(m,i) = ar*tc*tc*tc*tc;
      lF.h_view(m,i) = flx;
    }
    for (int i=0; i<=nc1; ++i) {
      const Real x1 = hx1f(m,i);
      Real rho, tem, flx;
      prof.At(x1, eos, star_tk, rho, tem, flx);
      lFf.h_view(m,i) = flx;
    }
  }
  for (auto *a : {&lD, &lE, &lR, &lF, &lFf}) {a->modify_host(); a->sync_device();}
  lof.modify_host(); lof.sync_device();
  auto ld = lD.d_view, le = lE.d_view, lr = lR.d_view, lf = lF.d_view;
  auto lff = lFf.d_view;
  auto lo = lof.d_view;
  const int lis = indcs.is, ljs = indcs.js, lks = indcs.ks;
  const std::int64_t gn1 = pm->mesh_indcs.nx1 + 2*ng;
  const std::int64_t gn2 = pm->mesh_indcs.nx2 + 2*ng;
  const std::uint64_t useed = static_cast<std::uint64_t>(lrng);
  const bool m3 = (indcs.nx3 > 1), m2 = (indcs.nx2 > 1);
  // problem/star_ic_profile_seed_group = true: one deviate per hydro merge_lat group,
  // so a merged shell has the seed of real coarse cells (same amplitude and rms), not
  // the average of fine deviates.
  DualArray2D<int> lfg("star_lin_fg", nm, nc1);
  {
    std::vector<Real> mrc;
    std::vector<int> mfs;
    const char *ksg = "star_ic_profile_seed_group";
    if (pin->DoesParameterExist("problem",ksg) && pin->GetBoolean("problem",ksg)) {
      if (!pin->DoesParameterExist("hydro","merge_lat_rc")) {
        StarFatal("problem/star_ic_profile_seed_group needs hydro/merge_lat_rc",
                  __FILE__, __LINE__);
      }
      std::istringstream sr(pin->GetString("hydro","merge_lat_rc"));
      std::istringstream sf(pin->GetString("hydro","merge_lat_f"));
      std::string tk1;
      while (std::getline(sr, tk1, ',')) mrc.push_back(std::stod(tk1));
      while (std::getline(sf, tk1, ',')) mfs.push_back(std::stoi(tk1));
      if (mrc.size() != mfs.size()) {
        StarFatal("merge_lat_rc and merge_lat_f sizes differ", __FILE__, __LINE__);
      }
    }
    for (int m=0; m<nm; ++m) {
      for (int i=0; i<nc1; ++i) {
        int fg = 1;
        for (std::size_t n=0; n<mrc.size(); ++n) {
          if (hx1v(m,i) < mrc[n]) {fg = mfs[n]; break;}
        }
        lfg.h_view(m,i) = fg;
      }
    }
    lfg.modify_host(); lfg.sync_device();
  }
  auto lfgd = lfg.d_view;
  par_for("star_ic_profile", DevExeSpace(), 0, nmb1, 0, n3m1, 0, n2m1, 0, n1m1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real r = x1v(m,i);
    const int g = i + nx1b*x1r(m);
    const Real fs = spr ? sfc(m,k,j,i) : 1.0;   // (star_seed)
    const Real d0 = bal ? cbd(g) : ld(m,i), eg = fs*(bal ? cbe(g) : le(m,i));
    Real d = d0;
    if (d0 > lthr) {
      const std::int64_t gi = lo(m,0) + (i - lis) + ng;
      const int fg = lfgd(m,i);
      const std::int64_t gj = m2 ? (lo(m,1) + ((j - ljs)/fg)*fg + ng) : 0;
      const std::int64_t gk = m3 ? (lo(m,2) + ((k - lks)/fg)*fg + ng) : 0;
      const std::uint64_t idx = static_cast<std::uint64_t>((gk*gn2 + gj)*gn1 + gi);
      d = d0*(1.0 + lamp*(StarCellUniform(idx, useed) - 0.5));
    }
    uh(m,IDN,k,j,i) = d;
    uh(m,IM1,k,j,i) = 0.0;
    uh(m,IM2,k,j,i) = 0.0;
    uh(m,IM3,k,j,i) = 0.0;
    if (gmc) {
      uh(m,IEN,k,j,i) = eg + d*StarLinInterp(pgc, rlo, dr, nf, r);
    } else {
      uh(m,IEN,k,j,i) = eg + d*gm*(1.0/rin - 1.0/r);
    }
    ur(m,radvet::VET_E,k,j,i) = fmax(srad ? lr(m,i)*SQR(SQR(fs)) : lr(m,i), efl);
    ur(m,radvet::VET_F1,k,j,i) = lf(m,i);
    ur(m,radvet::VET_F2,k,j,i) = 0.0;
    ur(m,radvet::VET_F3,k,j,i) = 0.0;
  });
  if (ff0.extent_int(0) >= nmb1 + 1) {
    const int e3 = ff0.extent_int(1) - 1, e2 = ff0.extent_int(2) - 1;
    const int e1 = std::min(ff0.extent_int(3) - 1, nc1);
    par_for("star_icf_profile", DevExeSpace(), 0, nmb1, 0, e3, 0, e2, 0, e1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      ff0(m,k,j,i) = lff(m,i);
    });
  }
  if (global_variable::my_rank == 0) {
    int nthr = 0;
    for (int n=0; n<np; ++n) {
      if (prof.pd[n] > lthr) nthr = n;
    }
    std::cout << "star_vet: star_ic_profile: " << prof.lfn << " (" << np << " rows, r "
              << prof.pr[0] << " .. rmax " << prof.lrmax << "), T(rmax) " << prof.ltmax
              << " K, rho(rmax) "
              << prof.ldmax << ", g(rmax) " << prof.lgmax
              << (prof.gxi ? " (gext invsq: hydrostatic in GM/r^2 above, GM = star_gm)"
                      : " (x (r/rmax)^2 above, as bsg_star.cpp)")
              << "; perturbation amp " << lamp << " where rho > " << lthr
              << " (last profile row above: r " << prof.pr[nthr] << "), rng " << lrng
              << "; star_seed " << (sdef ? "on" : "off") << std::endl;
  }
  if (spr) star_sfac_ = DvceArray4D<Real>();
}

//----------------------------------------------------------------------------------------
//! \fn void StarInitialState()
//! \brief the initial gas and radiation of every cell, ghosts included, with the seed

void StarInitialState(ParameterInput *pin, Mesh *pm, const bool hlin,
                      const StarProfile &prof, const DvceArray1D<Real> &cE,
                      const DvceArray1D<Real> &cF, StarColumn &col) {
  MeshBlockPack *pmbp = pm->pmb_pack;
  auto *pvet = pmbp->pradvet;
  const Real ar = pvet->arad;
  const Real efl = pvet->e_floor;
  const bool hcs = pm->use_cubed_sphere;
  const bool smhd = (pmbp->pmhd != nullptr);
  radvet::FluidRef fl = radvet::FluidRef::Get(pmbp);
  auto *ph = &fl;
  auto &indcs = pm->mb_indcs;
  const int n1m1 = indcs.nx1 + 2*indcs.ng - 1;
  const int n2m1 = (indcs.nx2 > 1) ? (indcs.nx2 + 2*indcs.ng - 1) : 0;
  const int n3m1 = (indcs.nx3 > 1) ? (indcs.nx3 + 2*indcs.ng - 1) : 0;
  const int nmb1 = pmbp->nmb_thispack - 1;
  const int nx1b = indcs.nx1;
  auto x1r = star_x1r_;
  auto &x1v = pmbp->pcoord->x1v;
  auto &x1f = pmbp->pcoord->xx1f;
  const Real gm = star_gm_, rin = star_rin_;
  const Real rlo = star_rlo_, dr = star_dr_;
  auto &eos = col.eos;
  const Real star_tk = col.star_tk;
  const int nf = star_nf_;
  // the seed; with a profile, its band is that of the profile's own cells
  std::function<void()> own;
  if (hlin && !star_bal_) {
    own = [&]() {
      std::vector<Real> gf, gv;
      x1rows::Grid(pmbp, &gf, &gv);
      std::vector<Real> bd(gv.size()), be(gv.size());
      for (std::size_t i = 0; i < gv.size(); ++i) {
        Real tem, flx, p, cr, ct, cv;
        prof.At(gv[i], eos, star_tk, bd[i], tem, flx);
        eos.ThermoAt(bd[i], tem/star_tk, be[i], p, cr, ct, cv);
      }
      StarSetColumn(bd, be);
      star_n2_ = StarN2Col();
    };
  }
  const StarSeed &sdk = StarSeedKeys(pin, pm, col, own);
  const bool sn2 = sdk.n2;
  const Real seed = sdk.amp;
  const int nlay = static_cast<int>(sdk.lay.size());
  // (star_seed_band = old: one layer, as named)
  const Real srlo = nlay > 0 ? sdk.lay[0].rlo : 0.0;
  const Real srhi = nlay > 0 ? sdk.lay[0].rhi : 0.0;
  if (hlin && pin->GetReal("problem","star_seed") != 0.0 &&
      pin->GetOrAddReal("problem","star_ic_profile_amp",0.05) != 0.0) {
    StarFatal("problem/star_ic_profile = true has its own perturbation: set star_seed or "
              "star_ic_profile_amp = 0", __FILE__, __LINE__);
  }
  // multi-mode seed (star_seed_nk > 0; band old: needed for a seed != 0): nk random
  // lateral modes sin(2 pi (k2 (theta - theta_a)/L_theta + k3 (phi - phi_a)/L_phi) + ph),
  // integer k2, k3 drawn uniformly in [star_seed_kmin, star_seed_kmax] (periodic in the
  // wedge), amplitudes normalised to sum a_n^2 = 1 (field rms 1/sqrt 2), under the radial
  // envelope sin(pi (r - rlo)/(rhi - rlo)); box_convection's vpert_var = eint recipe.
  // star_seed_rad = true scales E by (1 + d)^4 with eint by (1 + d): a TEMPERATURE seed
  // at fixed rho, gas and radiation in equilibrium (a gas-only eint seed in a radiation-
  // dominated layer is removed by the stiff exchange in the first step).
  const int snk = sdk.nk;
  const bool srad = sdk.rad;
  // star_seed_rho (TEST, read only when named, false; band old): a DENSITY structure at
  // fixed gas T and E: rho and eint times exp(star_seed x envelope x modes), so the
  // opacity varies sideways by order unity (dense / thin edges at the photosphere)
  const bool srho = pin->DoesParameterExist("problem","star_seed_rho") &&
                    pin->GetBoolean("problem","star_seed_rho");
  const int skmin = pin->GetOrAddInteger("problem","star_seed_kmin",1);
  const int skmax = pin->GetOrAddInteger("problem","star_seed_kmax",2);
  const int srng = pin->GetOrAddInteger("problem","star_seed_rng",1234);
  // star_seed_signs = positive (default: k2, k3 >= 0, so every
  // wavefront tilts the same diagonal way) | random (an independent random sign for k2
  // and for k3 of each mode); k2, k3 independently uniform in [kmin, kmax].  The sign
  // draws come after the per-mode draws, on the same RNG stream.
  const std::string ssign = pin->GetOrAddString("problem","star_seed_signs","positive");
  if (ssign != "positive" && ssign != "random") {
    StarFatal("star_seed_signs must be positive or random", __FILE__, __LINE__);
  }
  const bool srsign = (ssign == "random");
  if (snk > 0 && (skmin < 0 || skmax < skmin || !(srhi > srlo))) {
    StarFatal("need 0 <= star_seed_kmin <= star_seed_kmax and star_seed_rhi > "
              "star_seed_rlo", __FILE__, __LINE__);
  }
  if (!sn2 && seed != 0.0 && snk <= 0) {
    StarFatal("star_seed_band = old with star_seed != 0 needs star_seed_nk > 0 (the "
              "single-mode seed was removed)", __FILE__, __LINE__);
  }
  DualArray2D<Real> smd("star_seed_modes", std::max(snk, 1), 4);   // k2, k3, amp, phase
  {
    std::mt19937 rng(srng);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    const Real nkr = static_cast<Real>(skmax - skmin + 1);
    Real norm = 0.0;
    for (int n=0; n<snk; ++n) {
      smd.h_view(n,0) = skmin + std::floor(nkr*u01(rng));
      smd.h_view(n,1) = skmin + std::floor(nkr*u01(rng));
      smd.h_view(n,2) = u01(rng) + 0.25;
      smd.h_view(n,3) = 2.0*M_PI*u01(rng);
      norm += SQR(smd.h_view(n,2));
    }
    norm = (norm > 0.0) ? 1.0/std::sqrt(norm) : 1.0;
    for (int n=0; n<snk; ++n) smd.h_view(n,2) *= norm;
    if (srsign) {
      for (int n=0; n<snk; ++n) {
        if (u01(rng) < 0.5) smd.h_view(n,0) = -smd.h_view(n,0);
        if (u01(rng) < 0.5) smd.h_view(n,1) = -smd.h_view(n,1);
      }
    }
    if (snk > 0 && global_variable::my_rank == 0) {
      std::cout << "star_vet: seed " << snk << " modes, amplitude " << seed
                << (srad ? " (temperature: eint and E)" : " (eint)") << ", k in ["
                << skmin << "," << skmax << "], signs " << ssign << ", kdist box, r "
                << srlo << " .. " << srhi << std::endl;
      for (int n=0; n<snk; ++n) {
        std::cout << "  seed mode " << n << ": k2 " << smd.h_view(n,0) << " k3 "
                  << smd.h_view(n,1) << " a " << smd.h_view(n,2) << std::endl;
      }
    }
  }
  smd.modify_host();
  smd.sync_device();
  auto smd_d = smd.d_view;
  // star_seed_band = n2: the lateral field is a random combination of
  // REAL spherical harmonics Y_lm(theta, phi) in the GLOBAL polar angles of the cell
  // centre (cubed sphere and spherical polar alike), l in [star_seed_lmin,
  // star_seed_lmax], every m = -l..l, each coefficient Gaussian (own mt19937 stream
  // seeded by star_seed_rng), normalised so the lateral field has rms 1/sqrt 2 over the
  // full sphere (the multi-mode convention), under the same radial envelope.  Smooth at
  // the poles (no taper) and with no preferred azimuthal period: the 90-degree wedge
  // periods of the modes above are exactly 4-fold symmetric in phi, which is the cubed
  // sphere's own panel symmetry.  Every unstable layer has its own field, radii and l
  // range (StarSeedLayers; a star_seed_lmin / _lmax of the deck: that range in all)
  const bool sylm = sn2 && seed != 0.0;
  int slmax = 0;
  for (const auto &b : sdk.lay) slmax = std::max(slmax, b.lmax);
  const int nylm = sylm ? (slmax + 1)*(slmax + 1) : 1;
  // index l*l + l + m: c_lm, times sqrt 2 where m != 0
  DualArray2D<Real> sylc("star_seed_ylm", std::max(nlay, 1), nylm);
  DualArray2D<Real> slay("star_seed_lay", std::max(nlay, 1), 2);   // rlo, rhi
  DualArray1D<int> slm("star_seed_lmin", std::max(nlay, 1));
  if (sylm) {
    std::mt19937 rngy(static_cast<unsigned>(srng) + 0x9e37u);
    std::normal_distribution<double> g01(0.0, 1.0);
    for (int q=0; q<nlay; ++q) {
      const StarSeedBand &b = sdk.lay[q];
      slay.h_view(q,0) = b.rlo;
      slay.h_view(q,1) = b.rhi;
      slm.h_view(q) = b.lmin;
      for (int y=0; y<nylm; ++y) sylc.h_view(q,y) = 0.0;
      double ss = 0.0;
      for (int l = b.lmin; l <= b.lmax; ++l) {
        for (int mm = -l; mm <= l; ++mm) {
          const double a = g01(rngy);
          sylc.h_view(q,l*l + l + mm) = a;
          ss += a*a;
        }
      }
      // orthonormal real Y (int Y^2 dOmega = 1): <field^2> = sum c^2/(4 pi) = 1/2
      const double cn = std::sqrt(2.0*M_PI/ss);
      for (int l = b.lmin; l <= b.lmax; ++l) {
        for (int mm = -l; mm <= l; ++mm) {
          sylc.h_view(q,l*l + l + mm) *= (mm != 0) ? cn*std::sqrt(2.0) : cn;
        }
      }
      if (global_variable::my_rank == 0) {
        std::cout << "star_vet: seed = real spherical harmonics l " << b.lmin << ".."
                  << b.lmax << " (" << SQR(b.lmax + 1) - SQR(b.lmin)
                  << " terms, all m), amplitude " << seed
                  << (srad ? " (temperature: eint and E)" : " (eint)") << ", r " << b.rlo
                  << " .. " << b.rhi << ", rng " << srng << std::endl;
      }
    }
  }
  sylc.modify_host();
  sylc.sync_device();
  slay.modify_host();
  slay.sync_device();
  slm.modify_host();
  slm.sync_device();
  auto sylc_d = sylc.d_view;
  auto slay_d = slay.d_view;
  auto slm_d = slm.d_view;
  // on the cubed sphere the modes are laid down in the GLOBAL polar angles of
  // the cell centre, with the 90 x 90 degree wedge's periods (theta_a = pi/4, L_theta =
  // L_phi = pi/2: the same k2, k3 give the same wavelengths as on the production wedge;
  // phi-periodic over 2 pi since 4 k3 is an integer), tapered by sin(theta) so the seed
  // is continuous at the poles (two panel centres)
  const Real x2a = hcs ? (0.25*M_PI) : pm->mesh_size.x2min;
  const Real x3a = hcs ? 0.0 : pm->mesh_size.x3min;
  const Real lth = hcs ? (0.5*M_PI) : (pm->mesh_size.x2max - x2a);
  const Real lph = hcs ? (0.5*M_PI) : (pm->mesh_size.x3max - x3a);
  auto mbpan = pmbp->pmb->mb_panel;
  auto &msz = pmbp->pmb->mb_size;
  const int hjs = indcs.js, hks = indcs.ks, hnx2 = indcs.nx2, hnx3 = indcs.nx3;
  auto uh = ph->u0;
  auto ur = pvet->u0;
  auto x2v = pmbp->pcoord->x2v;
  auto x3v = pmbp->pcoord->x3v;
  auto crho = star_rho_, ceint = star_eint_;
  const bool gmc = star_gmc_;
  auto pgc = star_phig_;
  const bool bal = star_bal_;
  auto cbd = star_bd_, cbe = star_be_;
  // (star_ic_equil, star_ic_profile): the seed factor is stored and applied after the
  // equilibrium, or to the profile's gas
  const bool sdef = (star_eq_ || hlin) && (seed != 0.0);
  if (srho && (sn2 || srad || sdef || snk <= 0)) {
    StarFatal("star_seed_rho needs star_seed_band = old, star_seed_nk > 0, no "
              "star_seed_rad, star_ic_equil or star_ic_profile", __FILE__, __LINE__);
  }
  star_eq_seed_ = sdef;
  star_eq_srad_ = srad;
  if (sdef) {
    Kokkos::realloc(star_sfac_, nmb1 + 1, n3m1 + 1, n2m1 + 1, n1m1 + 1);
    Kokkos::deep_copy(star_sfac_, 1.0);
  }
  auto sfc = star_sfac_;
  par_for("star_ic", DevExeSpace(), 0, nmb1, 0, n3m1, 0, n2m1, 0, n1m1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real r = x1v(m,i);
    const int g = i + nx1b*x1r(m);
    Real d = bal ? cbd(g) : StarLogInterp(crho, rlo, dr, nf, r);
    Real e = bal ? cbe(g) : StarLogInterp(ceint, rlo, dr, nf, r);
    Real er = StarLogInterp(cE, rlo, dr, nf, r);
    bool in = (seed != 0.0 && !sylm && r >= srlo && r <= srhi);
    for (int q=0; sylm && q<nlay; ++q) in |= (r >= slay_d(q,0) && r <= slay_d(q,1));
    if (in) {
      Real fac;
      Real th2 = x2v(m,j), ph3 = x3v(m,k), tap = 1.0;
      if (hcs) {
        const Real xi = 0.25*M_PI*CellCenterX(j - hjs, hnx2, msz.d_view(m).x2min,
                                               msz.d_view(m).x2max);
        const Real eta = 0.25*M_PI*CellCenterX(k - hks, hnx3, msz.d_view(m).x3min,
                                                msz.d_view(m).x3max);
        Real q[3];
        cubed_sphere::PanelToCart(mbpan.d_view(m), xi, eta, q);
        th2 = acos(fmin(fmax(q[2], -1.0), 1.0));
        ph3 = atan2(q[1], q[0]);
        tap = sin(th2);
      }
      if (sylm) {
        // sum over m of P_l^m(cos theta) [c_lm cos(m phi) + c_l,-m sin(m phi)], the
        // associated Legendre functions, orthonormal on the sphere, by the stable upward
        // recurrence in l (no Condon-Shortley phase: the coefficients are random)
        const Real x = cos(th2), sth = sin(th2);
        // (sum over the layers too: their envelopes times their own c_lm)
        Real amp = 0.0, pmm = sqrt(0.25/M_PI);
        for (int mm = 0; mm <= slmax; ++mm) {
          if (mm > 0) {pmm *= sqrt(1.0 + 0.5/mm)*sth;}
          const Real cm = cos(mm*ph3), sm = sin(mm*ph3);
          Real pl2 = 0.0, pl1 = pmm;   // P_{l-2}, P_{l-1}; start at l = mm
          for (int l = mm; l <= slmax; ++l) {
            Real pl;
            if (l == mm) {
              pl = pmm;
            } else if (l == mm + 1) {
              pl = x*sqrt(2.0*mm + 3.0)*pmm;
            } else {
              const Real a = SQR(l - 1.0);
              pl = sqrt((4.0*l*l - 1.0)/(l*l - 1.0*mm*mm))*
                   (x*pl1 - sqrt((a - 1.0*mm*mm)/(4.0*a - 1.0))*pl2);
            }
            if (l > mm) {pl2 = pl1; pl1 = pl;}
            for (int q=0; q<nlay; ++q) {
              const Real r0 = slay_d(q,0), r1 = slay_d(q,1);
              if (l < slm_d(q) || r < r0 || r > r1) continue;
              const Real cp = sylc_d(q,l*l + l + mm), env = sin(M_PI*(r - r0)/(r1 - r0));
              amp += env*((mm == 0) ? cp*pl : pl*(cp*cm + sylc_d(q,l*l + l - mm)*sm));
            }
          }
        }
        fac = 1.0 + seed*amp;
      } else {
        Real amp = 0.0;
        for (int n=0; n<snk; ++n) {
          amp += smd_d(n,2)*sin(2.0*M_PI*(smd_d(n,0)*(th2 - x2a)/lth
                                          + smd_d(n,1)*(ph3 - x3a)/lph)
                                + smd_d(n,3));
        }
        if (hcs) {amp *= tap;}
        fac = 1.0 + seed*sin(M_PI*(r - srlo)/(srhi - srlo))*amp;
      }
      if (sdef) {
        sfc(m,k,j,i) = fac;
      } else if (srho) {   // (gamma-law gas: eint ~ rho at fixed T)
        d *= exp(fac - 1.0);
        e *= exp(fac - 1.0);
      } else {
        e *= fac;
        if (srad) er *= SQR(SQR(fac));
      }
    }
    uh(m,IDN,k,j,i) = d;
    uh(m,IM1,k,j,i) = 0.0;
    uh(m,IM2,k,j,i) = 0.0;
    uh(m,IM3,k,j,i) = 0.0;
    if (gmc) {
      uh(m,IEN,k,j,i) = e + d*StarLinInterp(pgc, rlo, dr, nf, r);
    } else {
      uh(m,IEN,k,j,i) = e + d*gm*(1.0/rin - 1.0/r);
    }
    ur(m,radvet::VET_E,k,j,i) = fmax(er, efl);
    ur(m,radvet::VET_F1,k,j,i) = StarLinInterp(cF, rlo, dr, nf, r);
    ur(m,radvet::VET_F2,k,j,i) = 0.0;
    ur(m,radvet::VET_F3,k,j,i) = 0.0;
  });
  // the comoving x1 face fluxes of the implicit transport (allocated only there)
  auto ff0 = pvet->f0x1;
  if (ff0.extent_int(0) >= nmb1 + 1) {
    const int e3 = ff0.extent_int(1) - 1, e2 = ff0.extent_int(2) - 1;
    const int e1 = ff0.extent_int(3) - 1;
    par_for("star_icf", DevExeSpace(), 0, nmb1, 0, e3, 0, e2, 0, e1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      ff0(m,k,j,i) = StarLinInterp(cF, rlo, dr, nf, x1f(m,i));
    });
  }
  if (hlin) StarProfileState(pin, pm, prof, srad, sdef, col);
  if (smhd) StarSeedField(pin, pm);
  if (pin->DoesParameterExist("problem","star_gas_file")) {
    StarGasFile(pin->GetString("problem","star_gas_file"), pm);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void StarGasFile
//! \brief (TEST) problem/star_gas_file: rho, eint and E of every cell from a file, v = 0
//! (the light of a given state: with steady_init = steady, nlim = 0 and no star_ic_equil
//! only E and F change).  File: 4 int32 (panels, nx3, nx2, nx1 of the mesh), then float64
//! rho, eint, E, each [panel][k][j][i]

void StarGasFile(const std::string &fn, Mesh *pm) {
  MeshBlockPack *pmbp = pm->pmb_pack;
  auto &indcs = pm->mb_indcs;
  const int is = indcs.is, js = indcs.js, ks = indcs.ks;
  const int nx1 = indcs.nx1, nx2 = indcs.nx2, nx3 = indcs.nx3;
  const int g1 = pm->mesh_indcs.nx1, g2 = pm->mesh_indcs.nx2, g3 = pm->mesh_indcs.nx3;
  const int np = pm->use_cubed_sphere ? 6 : 1;
  FILE *f = std::fopen(fn.c_str(), "rb");
  int32_t h[4] = {0, 0, 0, 0};
  if (f == nullptr || std::fread(h, 4, 4, f) != 4 || h[0] != np || h[1] != g3 ||
      h[2] != g2 || h[3] != g1) {
    StarFatal("problem/star_gas_file: not there or not of this mesh", __FILE__, __LINE__);
  }
  auto fl = radvet::FluidRef::Get(pmbp);
  auto hu = Kokkos::create_mirror_view_and_copy(HostMemSpace(), fl.u0);
  auto hr = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pmbp->pradvet->u0);
  const size_t nv = static_cast<size_t>(np)*g3*g2*g1;
  std::vector<double> b(nx1);
  for (int m = 0; m < pmbp->nmb_thispack; ++m) {
    const auto &l = pm->lloc_eachmb[pmbp->gids + m];
    const int p = pm->use_cubed_sphere ? static_cast<int>(l.panel) : 0;
    for (int v = 0; v < 3; ++v) {
      for (int k = 0; k < nx3; ++k) {
        for (int j = 0; j < nx2; ++j) {
          const size_t q = v*nv + (((static_cast<size_t>(p)*g3 + l.lx3*nx3 + k)*g2 +
                                   l.lx2*nx2 + j)*g1 + l.lx1*nx1);
          if (std::fseek(f, 16 + 8*q, SEEK_SET) != 0 ||
              std::fread(b.data(), 8, nx1, f) != static_cast<size_t>(nx1)) {
            StarFatal("problem/star_gas_file: too short", __FILE__, __LINE__);
          }
          for (int i = 0; i < nx1; ++i) {
            if (v == 0) {
              hu(m,IDN,k+ks,j+js,i+is) = b[i];
              for (int c : {IM1, IM2, IM3}) hu(m,c,k+ks,j+js,i+is) = 0.0;
            } else if (v == 1) {
              hu(m,IEN,k+ks,j+js,i+is) = b[i];   // (+ rho Phi below)
            } else {
              hr(m,radvet::VET_E,k+ks,j+js,i+is) = b[i];
            }
          }
        }
      }
    }
  }
  std::fclose(f);
  Kokkos::deep_copy(fl.u0, hu);
  Kokkos::deep_copy(pmbp->pradvet->u0, hr);
  auto uh = fl.u0;
  auto x1v = pmbp->pcoord->x1v;
  auto pg = star_phig_;
  const bool gmc = star_gmc_;
  const Real rlo = star_rlo_, dr = star_dr_, gm = star_gm_, rin = star_rin_;
  const int nf = star_nf_;
  par_for("star_gasf", DevExeSpace(), 0, pmbp->nmb_thispack - 1, ks, ks + nx3 - 1, js,
  js + nx2 - 1, is, is + nx1 - 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real r = x1v(m,i);
    uh(m,IEN,k,j,i) += uh(m,IDN,k,j,i)*(gmc ? StarLinInterp(pg, rlo, dr, nf, r) :
                                        gm*(1.0/rin - 1.0/r));
  });
  if (global_variable::my_rank == 0) {
    std::cout << "star_vet: star_gas_file: rho, eint, E of " << fn << ", v = 0"
              << std::endl;
  }
}

}  // namespace star
