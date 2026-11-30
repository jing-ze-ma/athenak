//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet.cpp
//! \brief RadiationVet constructor: reads the <rad_vet> keys, checks them and allocates
//! the module's arrays.
//!
//!  called from: rad_vet_rhs.cpp, rad_vet_steady.cpp, rad_vet_update.cpp,
//!    driver/driver.cpp, pgen/box_convection.cpp, pgen/ry_per_accretor.cpp,
//!    pgen/star_vet.cpp, pgen/tests/rad_vet_rhse.cpp, pgen/tests/rad_vet_tests2.cpp
//!  calls into: rad_vet_geometry.cpp, rad_vet_ledger.cpp, rad_vet_params.cpp,
//!    rad_vet_params_closure.cpp, rad_vet_params_implicit.cpp, rad_vet_params_matter.cpp,
//!    rays/sc_cart_setup.cpp

#include <float.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"
#include "mesh/mesh.hpp"
#include "bvals/bvals.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "utils/repro_sum.hpp"
#include "utils/wb_background.hpp"
#include "hydro/hydro.hpp"
#include "rad_vet/rad_vet.hpp"
#include "utils/recipe.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn RadiationVet::RadiationVet
//! \brief reads <rad_vet>, checks the configuration and allocates the arrays.
//! A scheme key a restart file lacks takes the fresh default, with a NOTE (recipe::Fix).

RadiationVet::RadiationVet(MeshBlockPack *ppack, ParameterInput *pin) :
    u0("vet_u0",1,1,1,1,1),
    u1("vet_u1",1,1,1,1,1),
    coarse_u0("vet_coarse_u0",1,1,1,1,1),
    uflx("vet_uflx",1,1,1,1,1),
    pmy_pack(ppack) {
  // (1) parameters
  c_light = pin->GetReal("rad_vet","c_light");
  if (!(c_light > 0.0)) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
      << std::endl << "<rad_vet>/c_light must be positive" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  chat = c_light;   // (no reduced speed of light: chat_over_c was removed)
  // transport: implicit only
  {std::string tr = pin->GetOrAddString("rad_vet","transport","explicit");
  if (tr.compare("implicit") != 0) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
      << std::endl << "<rad_vet>/transport = '" << tr << "': only transport = implicit "
      << "(the clean scheme)" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  }
  // (2) keys and checks, in this order (it is the order of the parameter dump)
  ReadSchemeKeys(pin);    // rad_vet_params.cpp
  CheckGeometry(pin);     // rad_vet_geometry.cpp
  ReadMatterKeys(pin);    // rad_vet_params_matter.cpp
  ReadClosureKeys(pin);   // rad_vet_params_closure.cpp

  // the VET face states read two cells beyond the face
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  if (indcs.ng < 2) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
      << std::endl << "<rad_vet> requires at least 2 ghost zones, but <mesh>/nghost="
      << indcs.ng << std::endl;
    std::exit(EXIT_FAILURE);
  }

  dtnew = (FLT_MAX);
  dt_sub = 0.0;
  nsub = 1;

  // allocate arrays
  int nmb = std::max((ppack->nmb_thispack), (ppack->pmesh->nmb_maxperrank));
  int ncells1 = indcs.nx1 + 2*(indcs.ng);
  int ncells2 = (indcs.nx2 > 1)? (indcs.nx2 + 2*(indcs.ng)) : 1;
  int ncells3 = (indcs.nx3 > 1)? (indcs.nx3 + 2*(indcs.ng)) : 1;
  Kokkos::realloc(u0, nmb, VET_NVAR, ncells3, ncells2, ncells1);
  Kokkos::realloc(u1, nmb, VET_NVAR, ncells3, ncells2, ncells1);
  // face fluxes of the explicit stage tasks (never in the implicit task list): dummies
  Kokkos::realloc(uflx.x1f, nmb, VET_NVAR, 1, 1, 1);
  Kokkos::realloc(uflx.x2f, nmb, VET_NVAR, 1, 1, 1);
  Kokkos::realloc(uflx.x3f, nmb, VET_NVAR, 1, 1, 1);
  // rho*kappa in the ghost cells too; vet_scatter: a 4th component, rho kappa_e
  Kokkos::realloc(opac, nmb, vscat ? (VET_NOPAC + 1) : VET_NOPAC, ncells3, ncells2,
                  ncells1);
  Kokkos::deep_copy(opac, 0.0);
  // force_reference: a valid View to capture; the pgen replaces it (SetForceReference)
  if (force_ref != VET_FREF_NONE) {
    Kokkos::realloc(arad_ref, nmb, ncells3, ncells2, ncells1);
    Kokkos::deep_copy(arad_ref, 0.0);
  }
  // MHD: |B|^2/2 of the field, every cell incl. ghosts
  if (fl_mhd) {
    Kokkos::realloc(emag0, nmb, ncells3, ncells2, ncells1);
  } else {
    Kokkos::realloc(emag0, 1, 1, 1, 1);
  }
  Kokkos::realloc(cnt, VET_NCNT);
  for (int n=0; n<VET_NCNT; ++n) {cnt.h_view(n) = 0.0;}
  cnt.modify_host();
  cnt.sync_device();

  if (ppack->pmesh->multilevel) {
    int nccells1 = indcs.cnx1 + 2*(indcs.ng);
    int nccells2 = (indcs.cnx2 > 1)? (indcs.cnx2 + 2*(indcs.ng)) : 1;
    int nccells3 = (indcs.cnx3 > 1)? (indcs.cnx3 + 2*(indcs.ng)) : 1;
    Kokkos::realloc(coarse_u0, nmb, VET_NVAR, nccells3, nccells2, nccells1);
  }

  // the implicit solver's parameters, checks and arrays
  ImplicitInit(pin);
  // clean sc rays with a reflecting top: the mirror reads the last build
  cln_scmem = vgd_on && sph_geom && ibc_x1max == VET_IBC_REFLECT;
  // the ray cut (RayCut): sc rays on 3-D sp, no reflecting top; rad_vet/ray_cut (default
  // true), several MeshBlocks along x1 included
  const Mesh *pm = ppack->pmesh;
  const bool ok = vgd_on && sph_geom && pm->three_d && !pm->multilevel && !cln_scmem &&
                  pin->GetOrAddBoolean("rad_vet", "ray_cut", true);
  cln_rcut_on = ok;
  if (!ok && global_variable::my_rank == 0) {
    std::cout << "<rad_vet> clean_ray_cut: off (rad_vet/ray_cut = false, or not sc rays "
              << "on 3-D spherical polar without a reflecting top)" << std::endl;
  }
  if (cln_rcut_on) {
    cln_rcut_wait = pin->GetOrAddInteger("rad_vet","ray_cut_wait",10);
    recipe::Fix(pin, "rad_vet", "ray_cut_r", "0.003", "0.01");
    recipe::OldStored(pin, "rad_vet", "ray_cut_r", "0.01", "0.003");
    cln_rcut_r = pin->GetOrAddReal("rad_vet","ray_cut_r",0.003);
    // the cut and its count in a restart file (RayCut)
    cln_rcut = pin->GetOrAddInteger("rad_vet","ray_cut_now",-1);
    cln_rcut_n = pin->GetOrAddInteger("rad_vet","ray_cut_count",0);
    pin_rcut_ = pin;
  }
  if (sph_geom) {SphericalCheck(pin);}
  if (cs_geom) {
    CubedInit();
  }

  // (5) boundary buffers
  pbval_u = new MeshBoundaryValuesCC(ppack, pin, false);
  // <mesh>/cs_seam_blockend = extend also on E, F (bvals_cc.cpp's along-seam resample)
  pbval_u->cs_blockend_ext_ = CsSeamBlockendExtend(ppack, pin);
  pbval_u->InitializeBuffers(VET_NVAR);
  // (F2, F3) is the tangential pair; E and F1 (radial) are scalars.  Cubed sphere: F is
  // in the frame of y (r_hat, theta_hat, phi_hat), the same at both sides of a seam
  pbval_u->SetVectorPairs(VET_NVAR, ppack->pmesh->use_cubed_sphere ?
                          std::vector<std::pair<int,int>>{} :
                          std::vector<std::pair<int,int>>{{VET_F2, VET_F3}});

  if (global_variable::my_rank == 0) {
    std::cout << "<rad_vet>: c=" << c_light
              << " closure=" << ((vet_sc || vgd_on) ? "sc" : "analytic")
              << std::endl;
    std::cout << "         kappa_p=" << kappa_p << " kappa_e=" << kappa_e
              << " kappa_f=" << kappa_f << " kappa_s=" << kappa_s
              << " coupling=" << (coupling ? "true" : "false")
              << " gas_feedback=" << (gas_feedback ? "true" : "false")
              << " arad=" << arad << std::endl;
    std::cout << "         opacity=" << (opacity_type == VET_OPAC_TABLE ? "table" : "")
              << " force_reference="
              << (force_ref == VET_FREF_WB_ARAD ? "wb_arad" :
                  (force_ref == VET_FREF_CLEAN ? "clean" :
                  (force_ref == VET_FREF_WB_MD ? "wb_arad_md" : "none")))
              << " temp_unit_kelvin=" << otab.tunit
              << " rho_unit_cgs=" << otab.dunit << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::SetOpacityTables
//! \brief hand the module the two opacity tables (opacity = table)

void RadiationVet::SetOpacityTables(const DvceArray2D<Real> &kr,
                                    const DvceArray2D<Real> &kp,
                                    const DvceArray1D<Real> &lT,
                                    const DvceArray1D<Real> &lD,
                                    const int nT, const int nD) {
  otab.kr = kr;
  otab.kp = kp;
  otab.lT = lT;
  otab.lD = lD;
  otab.nT = nT;
  otab.nD = nD;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::SetForceReference
//! \brief the reference acceleration of force_reference = wb_arad; resolves
//! force_reference_work = auto

void RadiationVet::SetForceReference(const DvceArray4D<Real> &a) {
  arad_ref = a;
  // force_reference_work = auto: split only if the pgen gives the reference work
  if (fref_wsplit_auto) {
    fref_wsplit = fref_wsplit_ok;
    fref_wsplit_auto = false;
    if (global_variable::my_rank == 0) {
      std::cout << "<rad_vet> force_reference_work = auto -> "
                << (fref_wsplit ? "split" : "full") << std::endl;
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FrefDynAccept
//! \brief force_reference_tau, after an accepted step (between steps, so every stage and
//! solve of a step holds one reference: its work split and the ledger's books stay
//! exact): arad_ref += w r, r = cln_fref 1 (the step's last write-back's residual, then
//! cleared), w = min(1, dt/tau); the x1 walks' half-cell potentials of the change
//! (cln_fref 3 face to centre, 4 centre to face, WbRadPhi) follow, ghosts exchanged

void RadiationVet::FrefDynAccept(const Real dt, const bool diag) {
  if (fref_ptot_auto && !cln_rcut_on && !(fref_ptot_rmax > 0.0)) {   // (no sc ray cut)
    RayCutFromState();
  }
  if (fref_ptot_auto && fref_rs_hook && RayCutVersion() != fref_rs_ver) {
    fref_rs_ver = RayCutVersion();   // (the cut moved: r_s and Phi_wb follow)
    fref_rs_hook();
  }
  if (!(fref_tau >= 0.0) || cln_fref.extent_int(0) == 0) return;
  const Real w = (fref_tau > 0.0) ? fmin(1.0, dt/fref_tau) : 1.0;
  const bool ptot = (fref_ptot_rmax > 0.0);
  const bool pot = !ptot || (fref_ptot_frz && !fref_ptot_wfz);
  const int dc = ptot ? 2 : 1;   // (the diagnostic's |a_rad - a_ref|: cln_fref 2, or 1)
  auto fr = cln_fref;
  auto a = arad_ref;
  auto x1v = pmy_pack->pcoord->x1v, x1f = pmy_pack->pcoord->xx1f;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, js = id.js, ks = id.ks, n1 = id.ie - is + 1;
  const int nji = (id.je - js + 1)*n1, nkji = (id.ke - ks + 1)*nji;
  const int nt = pmy_pack->nmb_thispack*nkji;
  // (force_reference_cell_dump N > 0, at the CLEAN FREFDYN cycles: CLEAN FREFCELL per x1
  // cell of the first N, the shell means (volume, repro::ShellSums) of |r|, r and v_r)
  if (diag && fref_cdump > 0) {
    auto vol = pmy_pack->pcoord->volume;
    auto ud = FluidRef::Get(pmy_pack).u0;
    const int c1 = fr.extent_int(4);
    std::vector<Real> rs;
    repro::ShellSums("vet_frefcd", 4, c1, pmy_pack->nmb_thispack, ks, id.ke, js, id.je,
                     is, id.ie, KOKKOS_LAMBDA(const int q, const int m, const int k,
                                              const int j, const int i) {
      const Real v = vol(m,k,j,i), r = fr(m,dc,k,j,i);
      return v*((q == 0) ? fabs(r) : ((q == 1) ? r : ((q == 2) ?
             ud(m,IM1,k,j,i)/ud(m,IDN,k,j,i) : 1.0)));
    }, rs);
    auto hx = Kokkos::create_mirror_view_and_copy(HostMemSpace(), x1v);
    for (int i = is; i < std::min(is + fref_cdump, id.ie + 1) &&
                    global_variable::my_rank == 0; ++i) {
      const Real vs = rs[3*c1 + i];
      std::printf("CLEAN FREFCELL cycle %d i %d r %.6e |r| %.4e r %.4e v_r %.4e\n",
                  pmy_pack->pmesh->ncycle, i - is, hx(0,i), rs[i]/vs, rs[c1 + i]/vs,
                  rs[2*c1 + i]/vs);
    }
  }
  // (diag, every <time>/ndiag cycles: CLEAN FREFDYN, max |r| / max |arad_ref| in 8 bands
  // of the x1 index, before the update)
  for (int b = 0; b < 8 && diag; ++b) {
    const int i0 = is + b*n1/8, i1 = is + (b + 1)*n1/8;
    Real mx[2] = {0.0, 0.0};
    Kokkos::parallel_reduce("vet_frefdg", Kokkos::RangePolicy<DevExeSpace>(0, nt),
    KOKKOS_LAMBDA(const int idx, Real &mr, Real &ma) {
      const int m = idx/nkji, k = ks + (idx%nkji)/nji, j = js + (idx%nji)/n1;
      const int i = is + idx%n1;
      if (i < i0 || i >= i1) return;
      mr = fmax(mr, fabs(fr(m,dc,k,j,i)));
      ma = fmax(ma, fabs(a(m,k,j,i)));
    }, Kokkos::Max<Real>(mx[0]), Kokkos::Max<Real>(mx[1]));
    mx[0] = GlobalReduce(mx[0], true);
    mx[1] = GlobalReduce(mx[1], true);
    if (fref_cdump > 0 && mx[0] > 0.0) {   // (CLEAN FREFWORST: the band's max |r| cell)
      using ML = Kokkos::MaxLoc<Real, int>;
      ML::value_type ml;
      Kokkos::parallel_reduce("vet_frefwl", Kokkos::RangePolicy<DevExeSpace>(0, nt),
      KOKKOS_LAMBDA(const int idx, ML::value_type &v) {
        const int m = idx/nkji, k = ks + (idx%nkji)/nji, j = js + (idx%nji)/n1;
        const int i = is + idx%n1;
        const Real q = (i < i0 || i >= i1) ? -1.0 : fabs(fr(m,dc,k,j,i));
        if (q > v.val) {v.val = q; v.loc = idx;}
      }, ML(ml));
      if (ml.val == mx[0]) {
        const int l = ml.loc, m = l/nkji, k = ks + (l%nkji)/nji, j = js + (l%nji)/n1;
        const int i = is + l%n1;
        auto ud = FluidRef::Get(pmy_pack).u0;
        auto wt = FluidRef::Get(pmy_pack).wtemp;
        auto x2v = pmy_pack->pcoord->x2v, x3v = pmy_pack->pcoord->x3v;
        auto u = u0;
        DvceArray1D<Real> q("vet_frefwq", 9);
        par_for("vet_frefwq", DevExeSpace(), 0, 0, KOKKOS_LAMBDA(const int) {
          q(0) = x1v(m,i); q(1) = x2v(m,j); q(2) = x3v(m,k); q(3) = a(m,k,j,i);
          q(4) = fr(m,dc,k,j,i) + a(m,k,j,i); q(5) = u(m,VET_E,k,j,i);
          q(6) = WBT(wt, m, k, j, i); q(7) = ud(m,IDN,k,j,i);
          q(8) = ud(m,IM1,k,j,i)/ud(m,IDN,k,j,i);
        });
        auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), q);
        std::printf("CLEAN FREFWORST cycle %d band %d gid %d (k,j,i) %d %d %d r %.6e th "
                    "%.5f ph %.5f a_ref %.4e a_rad %.4e E %.4e T %.4e rho %.4e v_r %.4e\n",
                    pmy_pack->pmesh->ncycle, b, pmy_pack->pmb->mb_gid.h_view(m), k, j,
                    i - is, h(0), h(1), h(2), h(3), h(4), h(5), h(6), h(7), h(8));
      }
    }
    if (global_variable::my_rank != 0) continue;
    if (b == 0) std::printf("CLEAN FREFDYN cycle %d w %.3e |r|/|a_ref|:",
                            pmy_pack->pmesh->ncycle, w);
    std::printf(" %.3e/%.3e%s", mx[0], mx[1], (b == 7) ? "\n" : "");
  }
  if (fref_ptot_wfz && !cln_fref_set) {   // (walkfrz: arad_ref and P_rad bar, for rst)
    auto pb = pmy_pack->phydro->wb_prb;
    par_for("vet_frefwz", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, ks, id.ke, js,
            id.je, is, id.ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      fr(m,0,k,j,i) = a(m,k,j,i);
      fr(m,5,k,j,i) = pb(i);
    });
    cln_fref_set = true;
  }
  // force_reference_ptot_freeze: once, the residual's shell mean (density-weighted,
  // repro::ShellSums), then the reference stays as it is
  if (ptot && fref_ptot_frz && cln_fref_set) return;
  DvceArray1D<Real> rb;
  const int loc = fref_loc;   // (force_reference_local: rb the shell's a_rad - a_shell)
  const bool st = cln_fref_set;
  const Real dwm = dt/fmax(fref_loc_tau, 1.0e-300);
  if (loc > 0 && diag) LocWbDiag(dwm);
  if ((ptot && fref_ptot_frz) || fref_tau_sh || loc > 0) {
    auto vol = pmy_pack->pcoord->volume;
    auto ud = FluidRef::Get(pmy_pack).u0;
    const int c1 = fr.extent_int(4);
    std::vector<Real> rs;
    repro::ShellSums("vet_frefsh", 2, c1, pmy_pack->nmb_thispack, ks, id.ke, js, id.je,
                     is, id.ie, KOKKOS_LAMBDA(const int q, const int m, const int k,
                                              const int j, const int i) {
      return vol(m,k,j,i)*ud(m,IDN,k,j,i)*((q == 0) ? fr(m,1,k,j,i) +
             ((loc > 0) ? a(m,k,j,i) - (st ? fr(m,8,k,j,i) : a(m,k,j,i)) : 0.0) : 1.0);
    }, rs);
    rb = DvceArray1D<Real>("vet_frefrb", c1);
    auto hb = Kokkos::create_mirror_view(rb);
    for (int i = 0; i < c1; ++i) hb(i) = (rs[c1 + i] > 0.0) ? rs[i]/rs[c1 + i] : 0.0;
    Kokkos::deep_copy(rb, hb);
  }
  const bool sh = (rb.extent_int(0) > 0);
  par_for("vet_frefdyn", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, ks, id.ke, js,
          id.je, is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    Real d = w*(sh ? rb(i) : fr(m,1,k,j,i));
    if (loc > 0) {   // a_ref = a_shell + w (a_cell - a_shell); |dw| <= dt/tau_w
      const Real ac = st ? fr(m,7,k,j,i) : a(m,k,j,i), as = st ? fr(m,8,k,j,i) : ac;
      const Real wo = st ? fr(m,6,k,j,i) : 1.0;
      fr(m,7,k,j,i) = ac + w*(a(m,k,j,i) + fr(m,1,k,j,i) - ac);
      fr(m,8,k,j,i) = as + d;
      fr(m,6,k,j,i) = st ? wo + fmin(dwm, fmax(-dwm, fr(m,2,k,j,i) - wo)) : 1.0;
      d = fr(m,8,k,j,i) + fr(m,6,k,j,i)*(fr(m,7,k,j,i) - fr(m,8,k,j,i)) - a(m,k,j,i);
    }
    a(m,k,j,i) += d;
    fr(m,0,k,j,i) = a(m,k,j,i);
    fr(m,1,k,j,i) = 0.0;
    if (pot) {
      fr(m,3,k,j,i) += d*(x1v(m,i) - x1f(m,i));
      fr(m,4,k,j,i) += d*(x1f(m,i+1) - x1v(m,i));
    }
  });
  if (pot) GhostFill(cln_fref, 3, (loc > 0) ? 4 : 2, true, 0);   // (3, 4; LOCWB w 6)
  cln_fref_set = true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LocWbDiag
//! \brief force_reference_local, at the CLEAN FREFDYN cycles (before the update):
//! CLEAN LOCWB, the fractions of cells with w = 0, 0 < w < 1, w = 1 and the mean w in 8
//! x1 bands (exact shell sums), and this step's max |dw| (and of its target)

void RadiationVet::LocWbDiag(const Real dwm) {
  auto fr = cln_fref;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int c1 = fr.extent_int(4), nmb = pmy_pack->nmb_thispack;
  const bool st = cln_fref_set;
  std::vector<Real> rs;
  repro::ShellSums("vet_locwb", 4, c1, nmb, id.ks, id.ke, id.js, id.je, id.is, id.ie,
                   KOKKOS_LAMBDA(const int q, const int m, const int k, const int j,
                                 const int i) {
    const Real w = st ? fr(m,6,k,j,i) : 1.0;
    return (q == 0) ? w : ((q == 1) ? 1.0 : ((q == 2) ? (w == 0.0) : (w == 1.0)));
  }, rs);
  Real mx = 0.0;
  Kokkos::parallel_reduce("vet_locwbdw", Kokkos::MDRangePolicy<Kokkos::Rank<4>>(
      DevExeSpace(), {0, id.ks, id.js, id.is}, {nmb, id.ke + 1, id.je + 1, id.ie + 1}),
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &v) {
    if (st) v = fmax(v, fmin(dwm, fabs(fr(m,2,k,j,i) - fr(m,6,k,j,i))));
  }, Kokkos::Max<Real>(mx));
  mx = fmax(GlobalReduce(mx, true), 0.0);
  if (global_variable::my_rank != 0) return;
  Real s[4] = {0.0, 0.0, 0.0, 0.0}, b[8] = {0.0}, n[8] = {0.0};
  const int n1 = id.ie - id.is + 1;
  for (int i = id.is; i <= id.ie; ++i) {
    for (int q = 0; q < 4; ++q) s[q] += rs[q*c1 + i];
    b[8*(i - id.is)/n1] += rs[i];
    n[8*(i - id.is)/n1] += rs[c1 + i];
  }
  std::printf("CLEAN LOCWB cycle %d w=0 %.4f mid %.4f w=1 %.4f max|dw| %.3e bands",
              pmy_pack->pmesh->ncycle, s[2]/s[1], 1.0 - (s[2] + s[3])/s[1], s[3]/s[1], mx);
  for (int q = 0; q < 8; ++q) std::printf(" %.3f", b[q]/n[q]);
  std::printf("\n");
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FrefDynRestore
//! \brief force_reference_tau on a restart: arad_ref of the file (cln_fref 0) over the
//! problem generator's (Driver::Initialize, after it)

void RadiationVet::FrefDynRestore() {
  if ((fref_ptot_rmax > 0.0 || fref_ptot_auto) && fref_a0.extent_int(0) == 0) {
    fref_a0 = DvceArray4D<Real>("vet_fref_a0", arad_ref.layout());
    Kokkos::deep_copy(fref_a0, arad_ref);
  }
  if (fref_ptot_auto && fref_rs_hook) fref_rs_hook();   // (its base; a restart's r_s)
  if (fref_ptot_wfz) {   // the walk's frozen shell-mean P_rad: from the file or now
    auto &id = pmy_pack->pmesh->mb_indcs;
    const int c1 = arad_ref.extent_int(3), nmb = pmy_pack->nmb_thispack;
    std::vector<Real> pb(c1, 0.0), rs;
    if (cln_fref_set) {
      auto sv = Kokkos::subview(cln_fref, 0, 5, id.ks, id.js, Kokkos::ALL);
      auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), sv);
      for (int i = id.is; i <= id.ie; ++i) pb[i] = h(i);
    } else {
      auto vol = pmy_pack->pcoord->volume;
      auto wt = FluidRef::Get(pmy_pack).wtemp;
      const Real a3 = arad/3.0;
      repro::ShellSums("vet_frefpr", 2, c1, nmb, id.ks, id.ke, id.js, id.je, id.is, id.ie,
                       KOKKOS_LAMBDA(const int q, const int m, const int k, const int j,
                                     const int i) {
        return vol(m,k,j,i)*((q == 0) ? a3*SQR(SQR(WBT(wt, m, k, j, i))) : 1.0);
      }, rs);
      for (int i = id.is; i <= id.ie; ++i) pb[i] = rs[i]/rs[c1 + i];
    }
    for (int i = 0; i < c1; ++i) pb[i] = pb[std::min(std::max(i, id.is), id.ie)];
    auto &db = pmy_pack->phydro->wb_prb;
    db = DvceArray1D<Real>("hyd_wb_prb", c1);
    auto hb = Kokkos::create_mirror_view(db);
    for (int i = 0; i < c1; ++i) hb(i) = pb[i];
    Kokkos::deep_copy(db, hb);
    if (!cln_fref_set) {   // the reference: its share s of -d(P_rad bar), the kick's form
      auto a = arad_ref, a0 = fref_a0;
      auto ud = FluidRef::Get(pmy_pack).u0;
      auto ar1 = pmy_pack->pcoord->area.x1f;
      auto vol = pmy_pack->pcoord->volume;
      auto x1v = pmy_pack->pcoord->x1v;
      const Real rs0 = fref_ptot_rmax, dw = fref_ptot_dw;
      par_for("vet_frefwa", DevExeSpace(), 0, nmb - 1, id.ks, id.ke, id.js, id.je, id.is,
              id.ie, KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
        const Real s = WBPtotWeight(x1v(m,i), rs0, dw);
        const Real f = -(ar1(m,k,j,i+1)*0.5*(db(i+1) - db(i)) +
                         ar1(m,k,j,i)*0.5*(db(i) - db(i-1)))/vol(m,k,j,i);
        a(m,k,j,i) = s*f/ud(m,IDN,k,j,i) + (1.0 - s)*a0(m,k,j,i);
      });
    }
  }
  if (fref_loc > 0 && !cln_fref_set && cln_fref.extent_int(0) > 0) {   // (fresh LOCWB:
    auto fr = cln_fref;   // w, a_cell, a_shell from the first stage on)
    auto a = arad_ref;
    auto x1v = pmy_pack->pcoord->x1v;
    auto &id = pmy_pack->pmesh->mb_indcs;
    const Real wfx = fref_loc_wfix;
    par_for("vet_locwb0", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke,
            id.js, id.je, id.is, id.ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      fr(m,0,k,j,i) = fr(m,7,k,j,i) = fr(m,8,k,j,i) = a(m,k,j,i);
      fr(m,6,k,j,i) = (wfx > 0.0) ? 0.5 + 0.5*sin(2.0*M_PI*x1v(m,i)/wfx) : 1.0;
    });
    GhostFill(cln_fref, 3, 4, true, 0);
    cln_fref_set = true;
  }
  if (!(fref_tau >= 0.0) || !cln_fref_set) return;
  auto fr = cln_fref;
  auto a = arad_ref;
  auto &id = pmy_pack->pmesh->mb_indcs;
  par_for("vet_frefrst", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke,
          id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    a(m,k,j,i) = fr(m,0,k,j,i);
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::SetX1maxBathColumns
//! \brief per-column incident bath E_bath(m,k,j) of the outer x1 Marshak face; also
//! allocates ibadv_x1max (lab-frame advective energy flux through that face)

void RadiationVet::SetX1maxBathColumns(const DvceArray3D<Real> &eb) {
  iebath_hi_col = eb;
  iebath_hi_col_on = true;
  Kokkos::realloc(ibadv_x1max, eb.extent_int(0), eb.extent_int(1), eb.extent_int(2));
  Kokkos::deep_copy(ibadv_x1max, 0.0);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::SetX2FaceFlux
//! \brief the imposed x2-face fluxes (m,k,i) of implicit_bc_x2min|max = flux

void RadiationVet::SetX2FaceFlux(const DvceArray3D<Real> &flo,
                                 const DvceArray3D<Real> &fhi) {
  ifx2_lo = flo;
  ifx2_hi = fhi;
  ifx2_on = true;
}

bool RadiationVet::FrefWaccOn() const {
  // also the backward-Euler steps of a sdirk2 run (first step, a
  // redo; not a helper solve)
  return fref_wsplit && (!t2_ok || FrefWaccStage());
}

bool RadiationVet::FrefWaccStage() const {
  return t2_ok;
}

Real RadiationVet::FrefWaccGam0(Real bdt, Real dt_mesh) const {
  if (FrefWaccStage()) return 0.0;   // each stage solve pays its hydro stage's work
  for (int s = 0; s < fref_hnst; ++s) {
    if (std::abs(bdt - fref_hbeta[s]*dt_mesh) <= 1.0e-12*fref_hbeta[s]*dt_mesh) {
      return fref_hgam0[s];
    }
  }
  std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
            << "<rad_vet>/force_reference_work = split with time_scheme = be: no hydro "
            << "stage has beta dt = " << bdt << " (dt = " << dt_mesh << "; integrators "
            << "rk1, rk2, rk3 supported)"
            << std::endl;
  std::exit(EXIT_FAILURE);
  return 0.0;
}

//----------------------------------------------------------------------------------------
//! \fn RadiationVet::FrefWaccOn, FrefWaccGam0, FrefWacc
//! \brief force_reference_work = split: the accumulator of the reference work the gas
//! receives in the hydro stages (fref_wacc)

DvceArray4D<Real> RadiationVet::FrefWacc() {
  const int n0 = arad_ref.extent_int(0), n1 = arad_ref.extent_int(1);
  const int n2 = arad_ref.extent_int(2), n3 = arad_ref.extent_int(3);
  if (fref_wacc.extent_int(0) != n0 || fref_wacc.extent_int(1) != n1 ||
      fref_wacc.extent_int(2) != n2 || fref_wacc.extent_int(3) != n3) {
    Kokkos::realloc(fref_wacc, n0, n1, n2, n3);
    Kokkos::deep_copy(fref_wacc, 0.0);
    if (fref_xsplit || (fref_wsplit && cln_verbose > 0)) {   // (verbose: CLEAN XSPLIT)
      Kokkos::realloc(fref_macc, n0, n1, n2, n3);
      Kokkos::deep_copy(fref_macc, 0.0);
    }
  }
  return fref_wacc;
}

//----------------------------------------------------------------------------------------
//! \fn RadiationVet::~RadiationVet
//! \brief waits for pending table work, frees IPC buffers, prints the reports

RadiationVet::~RadiationVet() {
  if (vgd_tab_state == 1) {vgd_tabf.wait();}   // the table prefetch
  if (vgd_tab_state == 3) {vgd_tex.fence();}
#if defined(KOKKOS_ENABLE_CUDA)
  if (vgd_ipc_state == 1) {     // vet_gd_halo_ipc
    (void)cudaDeviceSynchronize();
    for (void *q : vgd_ipc_open) {if (q != nullptr) {(void)cudaIpcCloseMemHandle(q);}}
    (void)cudaFree(vgd_ipc_rbuf);
    (void)cudaFree(vgd_ipc_sig);
    (void)cudaFree(vgd_ipc_err);
  }
#endif
#if defined(KOKKOS_ENABLE_HIP)
  if (vgd_ipc_state == 1) {     // vet_gd_halo_ipc (HIP)
    (void)hipDeviceSynchronize();
    for (void *q : vgd_ipc_open) {if (q != nullptr) {(void)hipIpcCloseMemHandle(q);}}
    (void)hipFree(vgd_ipc_rbuf);
    (void)hipFree(vgd_ipc_sig);
    (void)hipFree(vgd_ipc_err);
  }
#endif
  VetRayReport();
  ReportCounters();
  ImplicitReport();
  Time2Report();      // time_scheme = sdirk2
  if (vet_sc) {ScCartReport();}
  delete pbval_u;
  if (pbval_vs != nullptr) {delete pbval_vs;}
  if (pbval_hr != nullptr) {delete pbval_hr;}
  if (pbval_gd != nullptr) {delete pbval_gd;}
}

//----------------------------------------------------------------------------------------
//! \fn int RadiationVet::SetSubsteps
//! \brief the stage dt of a mesh step: one solve per step (no sub-cycling)

int RadiationVet::SetSubsteps(Real dt_mesh) {
  nsub = 1;
  dt_sub = dt_mesh;
  return nsub;
}

}  // namespace radvet
