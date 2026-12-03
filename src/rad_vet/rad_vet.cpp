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
#include "coordinates/cubed_sphere.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/solve/rad_vet_faces.hpp"
#include "utils/recipe.hpp"
#include "utils/repro_sum.hpp"
#include "utils/x1_rows.hpp"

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
//! \fn void RadiationVet::FrefLevel
//! \brief force_reference = wb_level, at the end of each accepted step for the next one
//! (every stage and solve of a step holds one reference: the work split and the ledger
//! stay exact): arad_ref = <f_x1>/<rho>, f the radiation force density the step's last
//! solve gave the gas (WriteBack's CellMomentumChange / h: chi F/c, thick and thin), over
//! the cell's level set of Phi (here the global x1 shell, exact repro::ShellSums), where
//! the pgen's WB window is open (else the pgen's a_ref0, cln_fref 2); the x1 walks take
//! a_ref - a_ref0 as half-cell potentials (cln_fref 3 face to centre, 4 centre to
//! face, WbRadPhi).  It needs the step's solve, so it is rst state (cln_fref, as
//! wb_arad_md's); end = false (cycle start) only installs a restart's, once.

void RadiationVet::FrefLevel(const bool end) {
  if (!fref_lvl) return;
  if (!fref_lvl_set) FrefLevelMode();
  if (fref_lvl_phi) {
    FrefLevelPhi(end);
    return;
  }
  auto fr = cln_fref;
  auto a = arad_ref;
  if (!end) {   // (cycle start: a restart's reference, read with cln_fref, once)
    if (!cln_fref_set || fref_lvl_live) return;
    if (!cln_init) InitArrays();
    auto &ix = pmy_pack->pmesh->mb_indcs;
    par_for("vet_frefl_rst", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, ix.ks, ix.ke,
            ix.js, ix.je, ix.is, ix.ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      a(m,k,j,i) = fr(m,0,k,j,i);
    });
    GhostFill(cln_fref, 3, 2, true, 0);
    fref_lvl_live = true;
    return;
  }
  if (!fref_lvl_meas) return;   // (no solve with feedback this step: the reference stays)
  fref_lvl_meas = false;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1, nr = x1rows::Rows(pmy_pack->pmesh);
  const int is = id.is, nx1 = id.nx1, c1 = id.nx1 + 2*id.ng;
  if (!cln_fref_set) {   // (the pgen's a_ref, kept as the WB window's outside value)
    par_for("vet_frefl0", DevExeSpace(), 0, nmb1, id.ks, id.ke, id.js, id.je, is, id.ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      fr(m,2,k,j,i) = a(m,k,j,i);
    });
  }
  FluidRef fl = FluidRef::Get(pmy_pack);
  auto uh = fl.u0;
  auto vol = pmy_pack->pcoord->volume;
  auto x1v = pmy_pack->pcoord->x1v, x1f = pmy_pack->pcoord->xx1f;
  auto row = x1rows::Of(pmy_pack);
  std::vector<Real> rs;   // (q = 2 n + row: n 0 rho a, 1 rho; per cell i)
  repro::ShellSums("vet_frefl", 2*nr, c1, nmb1 + 1, id.ks, id.ke, id.js, id.je, is, id.ie,
                   KOKKOS_LAMBDA(const int q, const int m, const int k, const int j,
                                 const int i) {
    if (row(m) != q % nr) return 0.0;
    const Real d = uh(m,IDN,k,j,i), v = vol(m,k,j,i);
    if (q >= nr) return v*d;
    return v*fr(m,1,k,j,i);   // (rho a: the step's radiation force, WriteBack)
  }, rs);
  DvceArray1D<Real> ab("vet_frefla", nr*nx1);
  auto hb = Kokkos::create_mirror_view(ab);
  for (int r = 0; r < nr; ++r) {
    for (int i = 0; i < nx1; ++i) {
      hb(r*nx1 + i) = rs[r*c1 + is + i]/rs[(nr + r)*c1 + is + i];
    }
  }
  Kokkos::deep_copy(ab, hb);
  const Real phx = fl.ph ? fl.ph->wb_phimax : (fl.pm ? fl.pm->wb_phimax : 1.0e300);
  const Real rmx = fl.ph ? fl.ph->wb_rmax : (fl.pm ? fl.pm->wb_rmax : 0.0);
  const Real x1w = pmy_pack->pmesh->mesh_size.x1min*(1.0 + 1.0e-12);   // (the wall shell)
  const Real x1o = pmy_pack->pmesh->mesh_size.x1max*(1.0 - 1.0e-12);   // (the outer BC shell)
  auto phc = fl.phicc_wb;
  par_for("vet_frefl", DevExeSpace(), 0, nmb1, id.ks, id.ke, id.js, id.je, is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const bool out = (phc(m,k,j,i) > phx) || (rmx > 0.0 && x1v(m,i) > rmx) ||
                     x1f(m,i) <= x1w || x1f(m,i+1) >= x1o;   // (the BC shells keep a_ref0)
    a(m,k,j,i) = out ? fr(m,2,k,j,i) : ab(i - is + nx1*row(m));
    const Real d = a(m,k,j,i) - fr(m,2,k,j,i);
    fr(m,0,k,j,i) = a(m,k,j,i);
    fr(m,3,k,j,i) = d*(x1v(m,i) - x1f(m,i));
    fr(m,4,k,j,i) = d*(x1f(m,i+1) - x1v(m,i));
  });
  GhostFill(cln_fref, 3, 2, true, 0);
  cln_fref_set = true;
  fref_lvl_live = true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FrefLevelMode
//! \brief wb_level_bins, once (fresh start or restart, from phicc0 alone): auto = phi on
//! Cartesian, and on sp/cs with wb_dirs = all where phicc0 is not spherical (a cell
//! differs from its MeshBlock's (ks, js) cell of the same i by > 1e-12 |Phi|), else the
//! x1 shells (a spherical Phi: the shell path itself, bitwise)

void RadiationVet::FrefLevelMode() {
  fref_lvl_set = true;
  Mesh *pm = pmy_pack->pmesh;
  FluidRef fl = FluidRef::Get(pmy_pack);
  const bool wba = fl.ph ? fl.ph->wb_all : (fl.pm ? fl.pm->wb_all : false);
  const bool sph = pm->use_spherical_polar || pm->use_cubed_sphere;
  fref_lvl_phi = (fref_lvl_bins == 2) || (fref_lvl_bins == 0 && !sph);
  if (fref_lvl_bins == 0 && sph && wba) {
    auto pc = fl.phicc0;
    auto &id = pm->mb_indcs;
    const int ks = id.ks, js = id.js;
    Real nd = 0.0;
    Kokkos::parallel_reduce("vet_frefl_sph", Kokkos::MDRangePolicy<Kokkos::Rank<4>>(
        DevExeSpace(), {0, id.ks, id.js, id.is},
        {pmy_pack->nmb_thispack, id.ke + 1, id.je + 1, id.ie + 1}),
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &n) {
      const Real c = pc(m,k,j,i);
      if (fabs(c - pc(m,ks,js,i)) > 1.0e-12*fabs(c)) n += 1.0;
    }, Kokkos::Sum<Real>(nd));
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, &nd, 1, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
    fref_lvl_phi = (nd > 0.0);
  }
  if (fref_lvl_phi && !wba) {
    RadVetFatal("<rad_vet>/wb_level_bins = phi needs <hydro|mhd>/wb_dirs = all (its "
                "reference has a component along every direction)");
  }
  if (!fref_lvl_phi && !sph) {
    RadVetFatal("<rad_vet>/wb_level_bins = shell needs a spherical-polar or cubed-sphere "
                "mesh (its levels are the x1 shells)");
  }
  if (fref_lvl_phi && fref_wsplit && !fref_wvec_ok) {
    RadVetFatal("<rad_vet>/wb_level_bins = phi with force_reference_work = split needs a "
                "pgen whose split work takes the vector cln_fref 0..2 (fref_wvec_ok): use "
                "force_reference_work = full");
  }
  if (fref_lvl_phi) {
    Kokkos::realloc(fref_lvl_f, pmy_pack->nmb_thispack, 3, u0.extent(2), u0.extent(3),
                    u0.extent(4));
    Kokkos::deep_copy(fref_lvl_f, 0.0);
  }
  if (global_variable::my_rank == 0) {
    std::cout << "<rad_vet> wb_level bins: " << (fref_lvl_phi ? "phi (level sets of "
              "Phi_eff, " + std::to_string(fref_lvl_nb) + " bins)" : std::string("x1 "
              "shells")) << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FrefLevelPhi
//! \brief FrefLevel of wb_level_bins = phi (wbphi/DESIGN.md).  Bins uniform in Phi =
//! phicc0 on [min, min(max, wb_phimax)] of the window's cells, b = floor((Phi -
//! lo)/dPhi); exact sums (repro::SlotAdd) per bin of rho V, V f.n and rho V |grad Phi|,
//! f the force density of the last solve (fref_lvl_f), grad Phi from the face values
//! (GradF); Gamma_b = S_a/S_g; psi = -int Gamma dPhi on the edges (fref_lvl_psi, the
//! same on every rank).  The reference in wb_arad_md's layout, on every cell and ghost
//! from Phi alone (the hydro walks read the ghosts in their own block's directions, also
//! across cubed-sphere seams and sp poles; the restart file holds the ghosts):
//! cln_fref 3 + 2 d + s = psi(Phi_f-) - psi(Phi_c), psi(Phi_c) - psi(Phi_f+) (less
//! a_ref0's x1 half integrals: the pgen's a_ref0 stays in phicc_wb), 0..2 the cell's
//! -grad psi + a_ref0 r (the momentum frame: Cartesian on the cubed sphere).  Out of the
//! window (a_ref0, no potentials, not summed, counted): Phi_c > wb_phimax (lobe), sp/cs:
//! wb_rmax, |grad Phi| < 1e-8 max (gflat).  end = false (cycle
//! start): before the first reference the pgen's a_ref0 along x1

void RadiationVet::FrefLevelPhi(const bool end) {
  auto fr = cln_fref;
  auto a0 = arad_ref;   // (the pgen's a_ref0: phi mode never writes arad_ref)
  if (!end) {
    if (fref_lvl_live) return;
    if (!cln_init) InitArrays();
    fref_lvl_live = cln_fref_set;   // (a restart's: read whole, ghosts included)
    if (cln_fref_set) return;
    par_for("vet_freflp0", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0,
            fr.extent_int(2) - 1, 0, fr.extent_int(3) - 1, 0, fr.extent_int(4) - 1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      fr(m,0,k,j,i) = a0(m,k,j,i);
    });
    return;
  }
  if (!fref_lvl_meas) return;
  fref_lvl_meas = false;
  Mesh *pm = pmy_pack->pmesh;
  auto &id = pm->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, nb = fref_lvl_nb;
  FluidRef fl = FluidRef::Get(pmy_pack);
  auto uh = fl.u0;
  auto pc = fl.phicc0;
  auto p1 = fl.phi0->x1f, p2 = fl.phi0->x2f, p3 = fl.phi0->x3f;
  auto lf = fref_lvl_f;
  auto x1v = pmy_pack->pcoord->x1v, x1f = pmy_pack->pcoord->xx1f;
  auto x2v = pmy_pack->pcoord->x2v, x2f = pmy_pack->pcoord->xx2f;
  auto x3v = pmy_pack->pcoord->x3v, x3f = pmy_pack->pcoord->xx3f;
  auto vol = pmy_pack->pcoord->volume;
  auto &size = pmy_pack->pmb->mb_size;
  auto pnl = pmy_pack->pmb->mb_panel.d_view;
  const bool sph = pm->use_spherical_polar, cub = pm->use_cubed_sphere;
  const bool geo = sph || cub || pm->cart_str1, rad = sph || cub;
  const int nd = pm->three_d ? 3 : (pm->multi_d ? 2 : 1);
  const Real phx = fl.ph ? fl.ph->wb_phimax : (fl.pm ? fl.pm->wb_phimax : 1.0e300);
  const Real rmx = fl.ph ? fl.ph->wb_rmax : (fl.pm ? fl.pm->wb_rmax : 0.0);
  // the face values of a cell's Phi along d (s 0 lower, 1 upper); the window (lobe,
  // wb_rmax; not the shell path's x1 BC shells: a cut that is not a level surface of Phi
  // leaves psi's face differences unclosed round its edge, a curl); the unit x1 vector and the vector g with g.(X_f+ - X_f-) = D_d
  // along every d (Cartesian, sp: D_d / the cell's length; cubed sphere: the three
  // face-point differences, Cramer)
  auto pf = KOKKOS_LAMBDA(const int d, const int s, const int m, const int k,
                          const int j, const int i) {
    return (d == 0) ? p1(m,k,j,i+s) : ((d == 1) ? p2(m,k,j+s,i) : p3(m,k+s,j,i));
  };
  auto win = KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    return !(pc(m,k,j,i) > phx) && !(rad && rmx > 0.0 && x1v(m,i) > rmx);
  };
  auto unit = KOKKOS_LAMBDA(const int m, const int k, const int j, Real u[3]) {
    u[0] = 1.0; u[1] = u[2] = 0.0;
    if (cub) cubed_sphere::PanelToCart(pnl(m), 0.25*M_PI*x2v(m,j), 0.25*M_PI*x3v(m,k), u);
  };
  auto grad = KOKKOS_LAMBDA(const int m, const int k, const int j, const int i,
                            const Real D[3], Real g[3]) {
    const auto &z = size.d_view(m);
    if (!cub) {
      const Real l[3] = {geo ? x1f(m,i+1) - x1f(m,i) : z.dx1,
                         sph ? x1v(m,i)*fabs(x2f(m,j+1) - x2f(m,j)) : z.dx2,
                         sph ? x1v(m,i)*fabs(sin(x2v(m,j))*(x3f(m,k+1) - x3f(m,k))) :
                               z.dx3};
      for (int d = 0; d < 3; ++d) g[d] = (d < nd) ? D[d]/l[d] : 0.0;
      return;
    }
    const Real q = 0.25*M_PI, r = x1v(m,i);
    Real a[3][3], e[3], f[3];
    unit(m, k, j, a[0]);
    for (int b = 0; b < 3; ++b) a[0][b] *= x1f(m,i+1) - x1f(m,i);
    for (int d = 1; d < 3; ++d) {
      cubed_sphere::PanelToCart(pnl(m), q*((d == 1) ? x2f(m,j) : x2v(m,j)),
                                q*((d == 1) ? x3v(m,k) : x3f(m,k)), e);
      cubed_sphere::PanelToCart(pnl(m), q*((d == 1) ? x2f(m,j+1) : x2v(m,j)),
                                q*((d == 1) ? x3v(m,k) : x3f(m,k+1)), f);
      for (int b = 0; b < 3; ++b) a[d][b] = r*(f[b] - e[b]);
    }
    Real c[3][3], det = 0.0;   // (c[d] = a[d+1] x a[d+2])
    for (int d = 0; d < 3; ++d) {
      const int p = (d + 1)%3, n = (d + 2)%3;
      for (int b = 0; b < 3; ++b) {
        c[d][b] = a[p][(b + 1)%3]*a[n][(b + 2)%3] - a[p][(b + 2)%3]*a[n][(b + 1)%3];
      }
    }
    for (int b = 0; b < 3; ++b) det += a[0][b]*c[0][b];
    for (int b = 0; b < 3; ++b) g[b] = (D[0]*c[0][b] + D[1]*c[1][b] + D[2]*c[2][b])/det;
  };
  auto gphi = KOKKOS_LAMBDA(const int m, const int k, const int j, const int i,
                            Real g[3]) {
    Real D[3] = {0.0, 0.0, 0.0};
    for (int d = 0; d < nd; ++d) D[d] = pf(d,1,m,k,j,i) - pf(d,0,m,k,j,i);
    grad(m, k, j, i, D, g);
    return sqrt(g[0]*g[0] + g[1]*g[1] + g[2]*g[2]);
  };
  // the range: one Allreduce(MAX) of (-lo, hi, max |grad Phi|) (bit-identical everywhere)
  const int nx1 = id.nx1, nx2 = id.nx2, nkji = id.nx3*nx2*nx1, ncell = nmb*nkji;
  const int is = id.is, js = id.js, ks = id.ks;
  Real r3[3] = {-1.0e300, -1.0e300, 0.0};
  for (int q = 0; q < 3; ++q) {
    Kokkos::parallel_reduce("vet_freflp_rng", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            ncell),
    KOKKOS_LAMBDA(const int n, Real &v) {
      const int m = n/nkji, k = ks + (n%nkji)/(nx2*nx1), j = js + (n%(nx2*nx1))/nx1;
      const int i = is + n%nx1;
      Real g[3];
      if (!win(m,k,j,i)) return;
      v = fmax(v, (q == 0) ? -pc(m,k,j,i) : ((q == 1) ? pc(m,k,j,i) : gphi(m,k,j,i,g)));
    }, Kokkos::Max<Real>(r3[q]));
  }
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, r3, 3, MPI_ATHENA_REAL, MPI_MAX, MPI_COMM_WORLD);
#endif
  const Real lo = -r3[0], dp = (r3[1] > lo) ? (r3[1] - lo)/nb : 1.0, gfl = 1.0e-8*r3[2];
  // the bin sums (q nb + b: rho V, V f.n, rho V |grad Phi|) and the cut counts (3 nb:
  // out of the window, 3 nb + 1: gflat)
  const int nc = 3*nb + 2;
  auto sl = repro::SlotScratch("vet_freflp", nc);
  par_for("vet_freflp_sum", DevExeSpace(), 0, nmb - 1, id.ks, id.ke, id.js, id.je, is,
          id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    if (!win(m,k,j,i)) {repro::SlotAdd(sl, 3*nb, m, k, j, i, 1.0); return;}
    Real g[3];
    const Real gn = gphi(m,k,j,i,g);
    if (!(gn > gfl)) {repro::SlotAdd(sl, 3*nb + 1, m, k, j, i, 1.0); return;}
    const int b = Kokkos::min(Kokkos::max(static_cast<int>(Kokkos::floor((pc(m,k,j,i) -
                                                                         lo)/dp)), 0),
                              nb - 1);
    const Real v = geo ? vol(m,k,j,i) : size.d_view(m).dx1*size.d_view(m).dx2*
                                         size.d_view(m).dx3;
    const Real d = uh(m,IDN,k,j,i);
    const Real fg = lf(m,0,k,j,i)*g[0] + lf(m,1,k,j,i)*g[1] + lf(m,2,k,j,i)*g[2];
    repro::SlotAdd(sl, b, m, k, j, i, d*v);
    repro::SlotAdd(sl, nb + b, m, k, j, i, v*fg/gn);
    repro::SlotAdd(sl, 2*nb + b, m, k, j, i, d*v*gn);
  });
  DvceArray1D<Real> sd("vet_freflp_s", nc);
  repro::SlotSum(sl, sd, nc);
  auto hs = Kokkos::create_mirror_view_and_copy(HostMemSpace(), sd);
#if MPI_PARALLEL_ENABLED   // (rank 0 holds the sums, the others 0: the sum is exact)
  MPI_Allreduce(MPI_IN_PLACE, hs.data(), nc, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
  // the table (LvlPsi): Gamma_b per bin; an empty bin (finer than the cells there) takes
  // Gamma linear in b between its non-empty neighbours (constant beyond the last; none
  // at all: 0); the edges' Gamma the neighbours' mean; psi on the edges, exact
  // integrals of the piecewise-linear Gamma
  auto &t = fref_lvl_psi.t;
  if (t.extent_int(0) != 3*nb + 2) t = DvceArray1D<Real>("vet_freflp_t", 3*nb + 2);
  auto ht = Kokkos::create_mirror_view(t);
  int64_t cnt[4] = {std::llround(hs(3*nb)), std::llround(hs(3*nb + 1)), 0, 0};
  std::vector<int> nz;
  for (int b = 0; b < nb; ++b) {
    if (hs(b) > 0.0 && hs(2*nb + b) > 0.0) nz.push_back(b);
  }
  cnt[2] = nb - static_cast<int64_t>(nz.size());
  auto gam = [&](const int c) {return hs(nb + c)/hs(2*nb + c);};
  for (int b = 0, n = 0; b < nb; ++b) {
    while (n + 1 < static_cast<int>(nz.size()) && nz[n + 1] <= b) ++n;
    Real gm = 0.0;
    if (!nz.empty()) {
      const int b0 = nz[n], b1 = (n + 1 < static_cast<int>(nz.size())) ? nz[n + 1] : b0;
      gm = (b <= b0 || b1 == b0) ? gam(b0) :
           gam(b0) + (gam(b1) - gam(b0))*static_cast<Real>(b - b0)/(b1 - b0);
    }
    cnt[3] += (gm >= 1.0) ? 1 : 0;
    ht(2*nb + 2 + b) = gm;
  }
  for (int e = 0; e <= nb; ++e) {
    ht(nb + 1 + e) = 0.5*(ht(2*nb + 2 + std::max(e - 1, 0)) +
                          ht(2*nb + 2 + std::min(e, nb - 1)));
  }
  ht(0) = 0.0;
  for (int b = 0; b < nb; ++b) {
    ht(b + 1) = ht(b) - 0.25*dp*(ht(nb + 1 + b) + 2.0*ht(2*nb + 2 + b) + ht(nb + 2 + b));
  }
  Kokkos::deep_copy(t, ht);
  fref_lvl_psi.p0 = lo;
  fref_lvl_psi.dp = dp;
  fref_lvl_psi.nb = nb;
  auto psi = fref_lvl_psi;
  par_for("vet_freflp", DevExeSpace(), 0, nmb - 1, 0, fr.extent_int(2) - 1, 0,
          fr.extent_int(3) - 1, 0, fr.extent_int(4) - 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real a = a0(m,k,j,i);
    Real g[3], u[3], D[3] = {0.0, 0.0, 0.0};
    const bool in = win(m,k,j,i) && gphi(m,k,j,i,g) > gfl;
    const Real sc = psi(pc(m,k,j,i));
    const Real h0 = geo ? x1v(m,i) - x1f(m,i) : 0.5*size.d_view(m).dx1;
    const Real h1 = geo ? x1f(m,i+1) - x1v(m,i) : 0.5*size.d_view(m).dx1;
    for (int d = 0; d < 3; ++d) {
      Real p[2] = {0.0, 0.0};
      if (in && d < nd) {
        p[0] = psi(pf(d,0,m,k,j,i)) - sc;
        p[1] = sc - psi(pf(d,1,m,k,j,i));
        D[d] = p[0] + p[1];
      }
      fr(m,3+2*d,k,j,i) = p[0] - ((in && d == 0) ? a*h0 : 0.0);
      fr(m,4+2*d,k,j,i) = p[1] - ((in && d == 0) ? a*h1 : 0.0);
    }
    grad(m, k, j, i, D, g);
    unit(m, k, j, u);
    for (int b = 0; b < 3; ++b) fr(m,b,k,j,i) = a*u[b] + g[b];
  });
  cln_fref_set = true;
  fref_lvl_live = true;
  bool chg = false;
  for (int n = 0; n < 4; ++n) chg = chg || (cnt[n] != fref_lvl_cnt[n]);
  if (chg && global_variable::my_rank == 0) {
    std::printf("<rad_vet> wb_level bins: cycle %d, %d bins on Phi [%.6e, %.6e]; out of "
                "the window (lobe / wb_rmax) %lld cells, gflat %lld cells; empty "
                "%lld bins, Gamma >= 1 %lld bins\n", pm->ncycle, nb, lo, lo + nb*dp,
                static_cast<long long>(cnt[0]), static_cast<long long>(cnt[1]),
                static_cast<long long>(cnt[2]), static_cast<long long>(cnt[3]));
  }
  for (int n = 0; n < 4; ++n) fref_lvl_cnt[n] = cnt[n];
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
