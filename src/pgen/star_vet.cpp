//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file star_vet.cpp
//! \brief Problem generator for stellar envelopes with the VET radiation module
//! (<rad_vet>), on spherical-polar wedges and the cubed sphere, used with
//! `cmake -D PROBLEM=star_vet`.  Inputs: inputs/stars/star_*.athinput,
//! star3d_*.athinput.
//!
//! It sets up any star from a 1-D column (problem/star_ic_file) and opacity tables:
//! gas and radiation in the column's balance, gravity (star_gm*), walls
//! (star_bc_outer), seeds (star_seed*, star_ic_profile*), a top sponge (star_sponge_*),
//! a frozen or adaptive MLT++ scaffold (mlt_*) and an optional live gravity and ledgers
//! (star_drive.hpp).  <hydro>, or <mhd> with a weak seed field (smallest beta 1e5;
//! StarSeedField, both meshes); every rebalance of the gas energy
//! keeps |B|^2/2:
//!   * the gas-only tabulated EOS (<hydro>/eos_radiation = false, enforced by the module)
//!     or an ideal gas (eos = ideal; <units>/mu sets its kelvin scale, which
//!     <rad_vet>/temp_unit_kelvin must equal; no EOS range check then)
//!     and the Rosseland + Planck tables (problem/star_opac_table, star_planck_table);
//!   * the initial column star_ic_file, columns  r rho eint F_r  (cgs, ascending r):
//!     F_r is the DIFFUSIVE part of the luminosity flux, F_r = L/(4 pi r^2) - F_MLT, so
//!     the radiation force kappa_R F_r/c that the gas is in balance with is known
//!     everywhere; E = a T(rho,eint)^4 is set here from the run's own EOS;
//!   * force_reference = wb_arad with the reference acceleration a_ref = kappa_t F_r/c
//!     of that column, delivered through the EFFECTIVE potential of the x1
//!     well-balanced pair Phi_eff = Phi - int a_ref dr (<rad_vet> then applies only the
//!     residual).  The pgen also gives the reference WORK (fref_wsplit_ok), which is what
//!     lets <rad_vet>/force_reference_work = split be accepted;
//!   * x1 boundaries (ix1_bc = ox1_bc = user): inner = closed hydro wall carrying the
//!     scaled initial profile, the luminosity entering through the face flux
//!     (<rad_vet>/implicit_bc_x1min = flux, implicit_flux_x1min = L/(4 pi r_in^2));
//!     outer = hydro outflow with NO inflow (mass may leave through the top, none
//!     enters), Marshak top (implicit_bc_x1max = marshak);
//!   * a startup CHECK that the whole initial column, ghost margin included, lies inside
//!     the EOS table (rho, T) and inside the Rosseland/Planck table grid (fatal);
//!   * history columns (user_hist): face luminosities, L_in, E_rad, the total energy of
//!     gas + radiation, the mass through both x1 faces, the interior kinetic sums, the
//!     mean v_r^2 of the wall cells and the mean Picard passes per implicit solve since
//!     the previous history output;
//!   * an optional multi-mode entropy/temperature seed (star_seed_nk, star_seed_rad,
//!     star_seed_signs, star_seed_kdist).
//!   * problem/star_seed_band = n2 (default) | old: n2 places the fresh-start seed where
//!     the initial column is most unstable (Brunt-Vaisala N^2 < 0, gas + radiation,
//!     general EOS), real Y_lm with l from pi r/H_p clipped to the grid, amplitude
//!     star_seed default 1e-3; old = the seed of the keys as named (star_seed default 0).
//!     See StarN2Band().
//!   * problem/star_gm_column (default off): the gravity of the enclosed
//!     mass of the initial column instead of the point mass: G m(r) = star_gm + G int 4
//!     pi r^2 rho_IC dr from r_in (star_gm = G m(r_in)), a static monopole frozen at t =
//!     0.
//!
//! RESTARTS: the pgen is not skipped on a restart: the column, the tables, the
//! potentials, the reference acceleration and the hooks are rebuilt from the input file;
//! what cannot be (Picard window, star_ic_equil a_ref, automatic mlt_ramp, adaptive MLT
//! scaffold, drive ledger) travels in the file's pgen block.
//!
//! CUDA-safe: no lambdas inside kernels, no host reads of device Views (the fine column
//! is built on the host and copied), no class members inside kernels.

#include <algorithm>
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>

#include "pgen/star_vet.hpp"


// <hydro>/fofc defaults to TRUE for this problem generator (every
// stellar/box input ran it explicitly); see hydro::fofc_pgen_default (hydro.hpp).
// <mhd>/fofc likewise (mhd::fofc_pgen_default, mhd.hpp).
namespace {
[[maybe_unused]] const bool kFofcPgenDefault = (hydro::fofc_pgen_default = true);
[[maybe_unused]] const bool kStarPgen = (recipe::star_pgen = true);
[[maybe_unused]] const bool kMhdFofcPgenDefault = (mhd::fofc_pgen_default = true);
// this pgen fills the potential and carries rho*Phi (both gravity modes need
// <hydro>/etotgrav = true): the new etotgrav default applies
// (hydro::etotgrav_pgen_default)
[[maybe_unused]] const bool kEtgPgenDefault = (hydro::etotgrav_pgen_default = true);
[[maybe_unused]] const bool kMhdEtgPgenDefault = (mhd::etotgrav_pgen_default = true);
}  // namespace

using namespace star;   // NOLINT(build/namespaces)

// the L budget history of pgen/tests/rad_vet_tests2.cpp (am_hist)
void RadVetAmHistory(HistoryData *pdata, Mesh *pm);

//----------------------------------------------------------------------------------------
//! \fn void ProblemGenerator::UserProblem()
//! \brief see the file header.

void ProblemGenerator::UserProblem(ParameterInput *pin, const bool restart) {
  MeshBlockPack *pmbp = pmy_mesh_->pmb_pack;
  auto *pvet = pmbp->pradvet;
  star_pin_ = pin;
  // x1 = r on both meshes: the column, the potentials, the WB pair and the x1 BCs are
  // radial
  const bool hcs = pmy_mesh_->use_cubed_sphere;
  const bool smhd = (pmbp->pmhd != nullptr);
  if (pvet == nullptr || (pmbp->phydro == nullptr && !smhd) ||
      !(pmy_mesh_->use_spherical_polar || hcs)) {
    StarFatal("needs <hydro> or <mhd>, <rad_vet> and mesh/use_spherical_polar or "
              "use_cubed_sphere", __FILE__, __LINE__);
  }
  radvet::FluidRef fl = radvet::FluidRef::Get(pmbp);
  auto *ph = &fl;
  const Real cl = pvet->c_light, ar = pvet->arad;
  auto &indcs = pmy_mesh_->mb_indcs;
  const int ng = indcs.ng;
  const int n1m1 = indcs.nx1 + 2*ng - 1;
  const int n2m1 = (indcs.nx2 > 1) ? (indcs.nx2 + 2*ng - 1) : 0;
  const int n3m1 = (indcs.nx3 > 1) ? (indcs.nx3 + 2*ng - 1) : 0;
  const int nmb1 = pmbp->nmb_thispack - 1;
  StarColumn col;
  col.eos = ph->peos->eos_data;
  auto eos = col.eos;
  // kelvin per unit code temperature: the tabulated general EOS keeps its own scale
  // (EOS_Data::temp_cgs, mu_ref = 1); an ideal gas has T_code = p/d, whose scale is the
  // <units> temperature with <units>/mu folded in (EOS_Data::temp_cgs stays 1 there)
  const Real star_tk = eos.tbl.active ? eos.temp_cgs :
                       ((pmbp->punit != nullptr) ? pmbp->punit->temperature_cgs() : 1.0);
  col.star_tk = star_tk;
  const bool etg = ph->use_etotgrav;
  const bool wbdyn = ph->use_wellbalance_dynamic;
  // the keys of removed options: FATAL when named with another value than the one the
  // code runs (a restart file's stored copy: NOTE), see recipe::Rule
  static const char *const kRemoved[][2] = {
      {"star_gravity", "wb"}, {"star_bc_inner", "wall"},
      {"star_bc_inner_table", "(none)"}, {"star_wall_closed", "true"},
      {"star_wall_zero_flux", "true"}, {"star_wb_grav_window", "true"},
      {"star_bc_linhao", "false"}, {"star_gm_table", "(none)"},
      {"star_drive_t0", "0"}, {"star_drive_closure_lin", "const"},
      {"star_ic_remap_file", "(none)"}, {"star_ic_rad_thin", "false"},
      {"star_ic_equil_tail", "floor"}, {"star_ic_equil_wb", "false"},
      {"star_esrc_const", "0"}, {"star_esrc_rmax", "(none)"},
      {"mlt_closure_dout", "0"}, {"star_sponge_form", "lawson"},
      {"star_seed_k", "4"}, {"star_seed_kdist", "box"}, {"star_seed_ylm", "false"},
      {"strip_bg_on_restart", "false"}, {"strip_bg_time", "(none)"},
      {"strip_bg_tau", "(none)"}, {"strip_bg_rho_fac", "(none)"},
      {"strip_bg_rho_max", "(none)"}, {"eos_reinit_from_t", "false"},
      {"eos_reinit_done", "(none)"}, {"eos_reinit_done_cycle", "(none)"} };
  for (const auto &k : kRemoved) recipe::Rule(pin, "problem", k[0], k[1]);
  if (!(wbdyn && ph->use_wb_x1 && etg)) {
    StarFatal("needs <hydro>/etotgrav = true, wellbalance_dynamic = true and wb_x1 = "
              "true (the gravity source reads the x1 well-balanced cache)",
              __FILE__, __LINE__);
  }
  if (pvet->force_ref != radvet::VET_FREF_WB_ARAD) {
    StarFatal("needs <rad_vet>/force_reference = wb_arad (the well-balanced pair "
              "carries the reference force of the initial column)", __FILE__, __LINE__);
  }
  if (pvet->opacity_type != radvet::VET_OPAC_TABLE) {
    StarFatal("needs <rad_vet>/opacity = table", __FILE__, __LINE__);
  }

  // ---- parameters
  star_gm_ = pin->GetReal("problem","star_gm");
  star_gmc_ = pin->DoesParameterExist("problem","star_gm_column") &&
              pin->GetBoolean("problem","star_gm_column");
  star_rin_ = pmy_mesh_->x1min_phys;   // (mesh/x1_head_*: below x1min)
  const Real rtop = pmy_mesh_->mesh_size.x1max;
  star_fin_ = pin->GetReal("rad_vet","implicit_flux_x1min");
  const std::string fn = pin->GetString("problem","star_ic_file");
  const int nf = pin->GetOrAddInteger("problem","star_nfine",16384);
  const Real tau_int = pin->GetOrAddReal("problem","star_tau_int",1.0);
  // the number of columns of the file's first data line (a fresh start only)
  int nc0 = 0;
  if (!global_variable::restart_run) {
    std::ifstream f0(fn);
    std::string l0;
    while (std::getline(f0, l0)) {
      if (l0.empty() || l0[0] == '#') continue;
      std::istringstream s0(l0);
      Real v0;
      while (s0 >> v0) ++nc0;
      break;
    }
  }
  // star_ic_cols = 5: the file also carries the radiation energy density E (a state that
  // was relaxed by a run); 4: E = a T(rho,eint)^4.  Default on a fresh start: 5 when the
  // file's first data line has >= 5 columns, else 4 (a restart file without it: 4)
  const int ncols = pin->GetOrAddInteger("problem","star_ic_cols",(nc0 >= 5) ? 5 : 4);
  if (ncols != 4 && ncols != 5) StarFatal("problem/star_ic_cols must be 4 or 5",
                                          __FILE__, __LINE__);
  // problem/mlt_flux_frozen (default false; in 3-D only as the start-up scaffold that is
  // ramped off by problem/mlt_ramp_start/_time while convection grows, or relaxed by
  // problem/mlt_closure = adaptive): the MLT flux of the IC, F_MLT = F_r fmlt/(1 - fmlt)
  // with fmlt = F_MLT/F the file's column 7 (make_ic mlt: r rho eint F_r E T fmlt), so
  // that F_r + F_MLT = L/(4 pi r^2) exactly, is deposited as the conservative energy
  // source -(A F_MLT|_{i+1/2} - A F_MLT|_{i-1/2})/V into the RADIATION energy through
  // <rad_vet>/esrc (the implicit solve's old vector, every stage with its weight).
  // Rebuilt from the file on every start (restarts).
  star_mlt_ = pin->GetOrAddBoolean("problem","mlt_flux_frozen",false);
  if (star_mlt_ && ncols != 5) {
    StarFatal("problem/mlt_flux_frozen = true needs star_ic_cols = 5 and the 7-column "
              "IC file (columns 6, 7: T, F_MLT/F)", __FILE__, __LINE__);
  }
  // several MeshBlocks along x1: the column below is the GLOBAL radial grid
  // (x1rows::Column), the column arrays are indexed by i + nx1 lx1; root grid only
  const int nx1r = x1rows::Rows(pmy_mesh_);
  if (nx1r > 1 && pmy_mesh_->multilevel) {
    StarFatal("several MeshBlocks along x1 need a mesh without refinement",
              __FILE__, __LINE__);
  }
  const int cn1 = n1m1 + 1 + (nx1r - 1)*indcs.nx1, cie = cn1 - 1 - ng;   // (the column)
  star_x1r_ = x1rows::Of(pmbp);
  auto x1r = star_x1r_;
  const int nx1b = indcs.nx1;
  col.cn1 = cn1;
  col.cie = cie;
  auto &gx1f = col.gx1f, &gx1v = col.gx1v;
  x1rows::Grid(pmbp, &gx1f, &gx1v);
  // the fine grid spans the OUTERMOST GHOST FACES (the code's own x1f, stretched or
  // not) plus two end-cell widths on each side (on a uniform grid an (ng + 2) dx margin)
  Real rlo_g = star_rin_, rhi_g = rtop, dxlo = 0.0, dxhi = 0.0;
  {
    rlo_g = gx1f[0];
    rhi_g = gx1f[cn1];
    dxlo = gx1f[indcs.is+1] - gx1f[indcs.is];
    dxhi = gx1f[cie+1] - gx1f[cie];
    // problem/star_grid_dump (default false): rank 0 writes the code's own radial grid
    // (global), "i x1f(i) x1v(i) x1f(i+1)-x1f(i)" for every cell incl. ghosts (i = 0 is
    // the first ghost; active cells is..ie), to <basename>.x1grid.txt
    if (pin->DoesParameterExist("problem","star_grid_dump") &&
        pin->GetBoolean("problem","star_grid_dump") &&
        global_variable::my_rank == 0) {
      const std::string gf = pin->GetString("job","basename") + ".x1grid.txt";
      FILE *fp = fopen(gf.c_str(), "w");
      if (fp != nullptr) {
        fprintf(fp, "# is = %d ie = %d; i x1f x1v dx1\n", indcs.is, cie);
        for (int i=0; i<cn1; ++i) {
          fprintf(fp, "%d %.17e %.17e %.17e\n", i, gx1f[i], gx1v[i],
                  gx1f[i+1] - gx1f[i]);
        }
        fprintf(fp, "%d %.17e\n", cn1, gx1f[cn1]);
        fclose(fp);
      }
    }
  }
  star_rlo_ = rlo_g - 2.0*dxlo;
  const Real rhi = rhi_g + 2.0*dxhi;
  star_nf_ = nf;
  star_dr_ = (rhi - star_rlo_)/(nf - 1);
  for (auto *a : {&col.hr, &col.hd, &col.he, &col.hF}) a->resize(nf);
  col.hE.assign(nf, -1.0);
  col.hM.assign(nf, 0.0);
  col.hTcol.assign(nf, -1.0);
  auto &hr = col.hr, &hd = col.hd, &hF = col.hF;
  for (int n=0; n<nf; ++n) hr[n] = star_rlo_ + n*star_dr_;

  // problem/star_ic_eint_from_t: eint of the column from (rho, T) with the code's own
  // EOS, T = the file's column 6 [K], so that the code's T is the column's to round-off;
  // else the file's eint, made with the IC builder's interpolant of the EOS.  Default
  // true on a fresh start whose file has the T column (star_ic_cols = 5, >= 7 columns)
  const bool eft = pin->GetOrAddBoolean("problem","star_ic_eint_from_t",
                                        ncols == 5 && nc0 >= 7);
  if (eft && ncols != 5) {
    StarFatal("problem/star_ic_eint_from_t = true needs star_ic_cols = 5 and the "
              "7-column file (column 6 = T [K])", __FILE__, __LINE__);
  }
  col.eft = eft;
  StarReadColumn(pin, pmy_mesh_, fn, ncols, col);

  // ---- the Rosseland + Planck tables (one shared grid), handed to the module
  Real tab_lt_lo = 0.0, tab_lt_hi = 0.0, tab_ld_lo = 0.0, tab_ld_hi = 0.0;
  {
    const std::string rt = pin->GetString("problem","star_opac_table");
    const std::string pt = pin->GetString("problem","star_planck_table");
    DvceArray2D<Real> krt, kpt;
    DvceArray1D<Real> mlT, mlD, plT, plD;
    int mnT = 0, mnD = 0, pnT = 0, pnD = 0;
    Real a1, a2, a3, a4, b1, b2, b3, b4;
    // problem/star_opac_logd_min (default none): extend both tables to this log10 rho
    const Real ldx = pin->DoesParameterExist("problem","star_opac_logd_min") ?
                     pin->GetReal("problem","star_opac_logd_min") : 1.0e300;
    StarReadOpacityTable(rt, krt, mlT, mlD, mnT, mnD, tab_lt_lo, tab_lt_hi, tab_ld_lo,
                         tab_ld_hi, ldx);
    StarReadOpacityTable(pt, kpt, plT, plD, pnT, pnD, a1, a2, a3, a4, ldx);
    b1 = tab_lt_lo; b2 = tab_lt_hi; b3 = tab_ld_lo; b4 = tab_ld_hi;
    if (mnT != pnT || mnD != pnD || fabs(a1 - b1) + fabs(a2 - b2) + fabs(a3 - b3) +
        fabs(a4 - b4) > 1.0e-9) {
      StarFatal("the Rosseland and Planck tables are not on the same grid",
                __FILE__, __LINE__);
    }
    pvet->SetOpacityTables(krt, kpt, mlT, mlD, mnT, mnD);
    // the lookup's units and arad against the EOS's own code temperature and <units>
    // (the expectations of the <rad_vet> unit audit)
    const Real tcgs = star_tk;
    const auto *pu = pmbp->punit;
    const Real dcgs = (pu != nullptr) ? pu->density_cgs() : 1.0;
    const Real kcgs = (pu != nullptr) ? pu->density_cgs()*pu->length_cgs() : 1.0;
    const Real acgs = units::Units::rad_constant_cgs*SQR(SQR(tcgs))/
                      ((pu != nullptr) ? pu->pressure_cgs() : 1.0);
    if (std::fabs(pvet->otab.tunit/tcgs - 1.0) > 1.0e-5 ||
        std::fabs(pvet->otab.dunit/dcgs - 1.0) > 1.0e-5 ||
        std::fabs(pvet->otab.kunit/kcgs - 1.0) > 1.0e-5 ||
        (pvet->arad > 0.0 && std::fabs(pvet->arad/acgs - 1.0) > 1.0e-5)) {
      std::ostringstream os;
      os << "<rad_vet>/temp_unit_kelvin, rho_unit_cgs, kappa_unit, arad = "
         << pvet->otab.tunit << ", " << pvet->otab.dunit << ", " << pvet->otab.kunit
         << ", " << pvet->arad << " but this run's units give (" << tcgs << ", " << dcgs
         << ", " << kcgs << ", " << acgs << ")";
      StarFatal(os.str(), __FILE__, __LINE__);
    }
  }

  // ---- problem/star_ic_rad = file | sph1d (StarSph1dColumn)
  // default sph1d on a fresh start with opacity = table, star_ic_cols = 4 (a 5-column
  // file carries a relaxed E); else file
  const bool icrdef = !global_variable::restart_run && ncols != 5 &&
      (pvet->opacity_type == radvet::VET_OPAC_TABLE);
  const std::string icr0 = pin->GetOrAddString("problem","star_ic_rad",
                                               icrdef ? "sph1d" : "file");
  if (icr0 != "file") StarSph1dColumn(pin, pmy_mesh_, fn, icr0, col);

  // problem/star_ic_equil (StarIcEquil): its floor density is the column's minimum, or
  // the EOS dfloor where that is higher (the cells the IC set to max(rho, dfloor))
  star_eq_ = pin->DoesParameterExist("problem","star_ic_equil") &&
             pin->GetBoolean("problem","star_ic_equil");
  if (star_eq_) {
    star_eq_dfl_ = 1.0e300;
    for (int n=0; n<nf; ++n) star_eq_dfl_ = std::min(star_eq_dfl_, hd[n]);
    star_eq_dfl_ = std::max(star_eq_dfl_, eos.dfloor);
  }
  // ---- the column on the device: T, E = a T^4 and kappa_t
  Kokkos::realloc(star_rho_, nf);
  Kokkos::realloc(star_eint_, nf);
  DvceArray1D<Real> cE("star_E", nf), cT("star_T", nf), ckt("star_kt", nf);
  DvceArray1D<Real> cF("star_F", nf);
  {
    auto h1 = Kokkos::create_mirror_view(star_rho_);
    auto h2 = Kokkos::create_mirror_view(star_eint_);
    auto h4 = Kokkos::create_mirror_view(cF);
    auto h5 = Kokkos::create_mirror_view(cE);
    for (int n=0; n<nf; ++n) {
      h1(n) = hd[n];
      h2(n) = col.he[n];
      h4(n) = hF[n];
      h5(n) = col.hE[n];
    }
    Kokkos::deep_copy(cE, h5);
    Kokkos::deep_copy(star_rho_, h1);
    Kokkos::deep_copy(star_eint_, h2);
    Kokkos::deep_copy(cF, h4);
  }
  {
    auto crho = star_rho_, ceint = star_eint_;
    radvet::VetOpacTab ot = pvet->otab;
    par_for("star_col", DevExeSpace(), 0, nf-1, KOKKOS_LAMBDA(const int n) {
      const Real d = crho(n);
      const Real t = eos.Temperature(d, ceint(n));
      Real op, oe, of, os;
      radvet::VetTableOpacities(ot, d, t, op, oe, of, os);
      cT(n) = t;
      ckt(n) = of + os;
      if (!(cE(n) > 0.0)) cE(n) = ar*t*t*t*t;
    });
  }
  auto hT = Kokkos::create_mirror_view(cT);
  auto hkt = Kokkos::create_mirror_view(ckt);
  Kokkos::deep_copy(hT, cT);
  Kokkos::deep_copy(hkt, ckt);
  // diagnostic (output only): the code's T(rho, eint) of the column against the file's T
  // (column 6), over the mesh's radial range
  if (col.tcol_read && global_variable::my_rank == 0) {
    const Real x1a = pmy_mesh_->x1min_phys, x1b = pmy_mesh_->mesh_size.x1max;
    Real tdm = 0.0, rdm = 0.0;
    for (int n=0; n<nf; ++n) {
      if (hr[n] < x1a || hr[n] > x1b) continue;
      const Real dv = fabs(hT(n)*star_tk/col.hTcol[n] - 1.0);
      if (dv > tdm) {
        tdm = dv;
        rdm = hr[n];
      }
    }
    std::cout << "star_vet: IC column T(rho,eint)/T_col - 1: max " << tdm << " at r = "
              << rdm << " (star_ic_eint_from_t = " << (eft ? "true" : "false") << ")"
              << std::endl;
  }

  // ---- startup check (fatal): the column, ghost margin included, is inside the EOS
  // table (tabulated EOS only; an ideal gas has no range) and the opacity table grid,
  // in (rho [g/cm^3], T [K])
  {
    const Real tk = pvet->otab.tunit, dk = pvet->otab.dunit;
    const bool etab = eos.tbl.active;
    const char *fb = smhd ? "mhd" : "hydro";
    const Real elo_d = etab ? pin->GetReal(fb,"eos_logd_min") : -1.0e300;
    const Real ehi_d = etab ? pin->GetReal(fb,"eos_logd_max") : 1.0e300;
    const Real elo_t = etab ? pin->GetReal(fb,"eos_logt_min") : -1.0e300;
    const Real ehi_t = etab ? pin->GetReal(fb,"eos_logt_max") : 1.0e300;
    Real ldmin = 1.0e300, ldmax = -1.0e300, ltmin = 1.0e300, ltmax = -1.0e300;
    for (int n=0; n<nf; ++n) {
      const Real ld = log10(hd[n]*dk), lt = log10(hT(n)*tk);
      ldmin = std::min(ldmin, ld); ldmax = std::max(ldmax, ld);
      ltmin = std::min(ltmin, lt); ltmax = std::max(ltmax, lt);
    }
    std::ostringstream os;
    bool bad = false;
    if (ldmin < elo_d || ldmax > ehi_d || ltmin < elo_t || ltmax > ehi_t) {
      os << "the initial column leaves the EOS table: log10 rho " << ldmin << " .. "
         << ldmax << " (table " << elo_d << " .. " << ehi_d << "), log10 T " << ltmin
         << " .. " << ltmax << " (table " << elo_t << " .. " << ehi_t << ")  ";
      bad = true;
    }
    if (ldmin < tab_ld_lo || ldmax > tab_ld_hi || ltmin < tab_lt_lo ||
        ltmax > tab_lt_hi) {
      os << "the initial column leaves the Rosseland/Planck table grid: log10 rho "
         << ldmin << " .. " << ldmax << " (grid " << tab_ld_lo << " .. " << tab_ld_hi
         << "), log10 T " << ltmin << " .. " << ltmax << " (grid " << tab_lt_lo
         << " .. " << tab_lt_hi << ")  ";
      bad = true;
    }
    if (bad) StarFatal(os.str(), __FILE__, __LINE__);
    if (global_variable::my_rank == 0) {
      std::cout << "star_vet: column inside the tables: log10 rho " << ldmin << " .. "
                << ldmax << ", log10 T " << ltmin << " .. " << ltmax << std::endl;
    }
  }
  // the imposed bottom flux must be the column's own F_r at r_in
  {
    const Real x = (star_rin_ - star_rlo_)/star_dr_;
    const int i = std::min(std::max(static_cast<int>(floor(x)), 0), nf - 2);
    const Real w = x - i;
    const Real fcol = (1.0 - w)*hF[i] + w*hF[i+1];
    if (fabs(star_fin_/fcol - 1.0) > 1.0e-3) {
      std::ostringstream os;
      os << "<rad_vet>/implicit_flux_x1min = " << star_fin_ << " but the column has F_r("
         << star_rin_ << ") = " << fcol;
      if (pmy_mesh_->use_x1_head) {
        os << " at the bottom of the head (leave the key out: that value is the default)";
      }
      StarFatal(os.str(), __FILE__, __LINE__);
    }
  }
  // tau from the top face, r_int (tau = star_tau_int), Phi_eff = Phi - int a_ref dr
  std::vector<Real> tau(nf, 0.0), aref(nf), cum(nf, 0.0);
  for (int n=0; n<nf; ++n) aref[n] = hkt(n)*hF[n]/cl;
  // the module form in the thin atmosphere (hatm_f = 1 elsewhere)
  if (col.hatm_on) {
    for (int n=0; n<nf; ++n) aref[n] *= col.hatm_f[n];
  }
  for (int n=nf-2; n>=0; --n) {
    const Real a0 = (hr[n] < rtop) ? hd[n]*hkt(n) : 0.0;
    const Real a1 = (hr[n+1] < rtop) ? hd[n+1]*hkt(n+1) : 0.0;
    tau[n] = tau[n+1] + 0.5*star_dr_*(a0 + a1);
  }
  star_rint_ = star_rin_;
  for (int n=nf-1; n>=0; --n) {
    if (tau[n] >= tau_int) {
      star_rint_ = std::max(hr[n], star_rin_);
      break;
    }
  }
  for (int n=1; n<nf; ++n) cum[n] = cum[n-1] + 0.5*star_dr_*(aref[n-1] + aref[n]);
  Real cin = 0.0;
  {
    const Real x = (star_rin_ - star_rlo_)/star_dr_;
    int i = std::min(std::max(static_cast<int>(floor(x)), 0), nf - 2);
    const Real w = x - i;
    cin = (1.0 - w)*cum[i] + w*cum[i+1];
  }
  // star_gm_column: G m(r) and Phi(r) of the column on the fine grid (trapezoid sums,
  // both zero-referenced at r_in like the point-mass Phi = GM (1/r_in - 1/r))
  auto &hphig = col.hphig;
  if (star_gmc_) {
    if (pmbp->punit == nullptr) StarFatal("problem/star_gm_column needs <units>",
                                          __FILE__, __LINE__);
    const Real lu = pmbp->punit->length_cgs(), tu = pmbp->punit->time_cgs();
    const Real gcode = units::Units::grav_constant_cgs*pmbp->punit->mass_cgs()*tu*tu/
                       (lu*lu*lu);
    std::vector<Real> cm(nf, 0.0), hgm(nf), cp(nf, 0.0);
    for (int n=1; n<nf; ++n) {
      cm[n] = cm[n-1] + 0.5*star_dr_*4.0*M_PI*(hr[n-1]*hr[n-1]*hd[n-1] +
                                               hr[n]*hr[n]*hd[n]);
    }
    const Real x = (star_rin_ - star_rlo_)/star_dr_;
    const int i0 = std::min(std::max(static_cast<int>(floor(x)), 0), nf - 2);
    const Real w0 = x - i0;
    const Real cm0 = (1.0 - w0)*cm[i0] + w0*cm[i0+1];
    for (int n=0; n<nf; ++n) hgm[n] = star_gm_ + gcode*(cm[n] - cm0);
    for (int n=1; n<nf; ++n) {
      cp[n] = cp[n-1] + 0.5*star_dr_*(hgm[n-1]/(hr[n-1]*hr[n-1]) + hgm[n]/(hr[n]*hr[n]));
    }
    const Real cp0 = (1.0 - w0)*cp[i0] + w0*cp[i0+1];
    hphig.resize(nf);
    for (int n=0; n<nf; ++n) hphig[n] = cp[n] - cp0;
    Kokkos::realloc(star_phig_, nf);
    Kokkos::realloc(star_gmr_, nf);
    auto h1 = Kokkos::create_mirror_view(star_phig_);
    auto h2 = Kokkos::create_mirror_view(star_gmr_);
    for (int n=0; n<nf; ++n) {
      h1(n) = hphig[n];
      h2(n) = hgm[n];
    }
    Kokkos::deep_copy(star_phig_, h1);
    Kokkos::deep_copy(star_gmr_, h2);
    if (global_variable::my_rank == 0) {
      std::cout << "star_vet: star_gm_column: G m(r_in) = " << star_gm_
                << ", G m(r_top) = " << hgm[nf-1] << " (G = " << gcode
                << " code), static monopole of the initial column" << std::endl;
    }
  }
  DvceArray1D<Real> cphi("star_phieff", nf);
  {
    auto hp = Kokkos::create_mirror_view(cphi);
    for (int n=0; n<nf; ++n) {
      if (star_gmc_) {
        hp(n) = hphig[n] - (cum[n] - cin);
      } else {
        hp(n) = star_gm_*(1.0/star_rin_ - 1.0/hr[n]) - (cum[n] - cin);
      }
    }
    Kokkos::deep_copy(cphi, hp);
  }

  // ---- potentials: the TRUE one (etotgrav, the WB default) ...
  auto &x1v = pmbp->pcoord->x1v;
  auto &x1f = pmbp->pcoord->xx1f;
  const Real gm = star_gm_, rin = star_rin_;
  if (star_gmc_) {
    auto phicc = ph->phicc0;
    auto ph1 = ph->phi0->x1f, ph2 = ph->phi0->x2f, ph3 = ph->phi0->x3f;
    auto pg = star_phig_;
    const Real rlo0 = star_rlo_, dr0 = star_dr_;
    par_for("star_phi_col", DevExeSpace(), 0, nmb1, 0, n3m1, 0, n2m1, 0, n1m1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const Real pc = StarLinInterp(pg, rlo0, dr0, nf, x1v(m,i));
      phicc(m,k,j,i) = pc;
      ph1(m,k,j,i) = StarLinInterp(pg, rlo0, dr0, nf, x1f(m,i));
      if (i == n1m1) ph1(m,k,j,i+1) = StarLinInterp(pg, rlo0, dr0, nf, x1f(m,i+1));
      ph2(m,k,j,i) = pc;
      ph3(m,k,j,i) = pc;
      if (j == n2m1) ph2(m,k,j+1,i) = pc;
      if (k == n3m1) ph3(m,k+1,j,i) = pc;
    });
  } else {
    auto phicc = ph->phicc0;
    auto ph1 = ph->phi0->x1f, ph2 = ph->phi0->x2f, ph3 = ph->phi0->x3f;
    par_for("star_phi", DevExeSpace(), 0, nmb1, 0, n3m1, 0, n2m1, 0, n1m1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const Real pc = gm*(1.0/rin - 1.0/x1v(m,i));
      phicc(m,k,j,i) = pc;
      ph1(m,k,j,i) = gm*(1.0/rin - 1.0/x1f(m,i));
      if (i == n1m1) ph1(m,k,j,i+1) = gm*(1.0/rin - 1.0/x1f(m,i+1));
      ph2(m,k,j,i) = pc;
      ph3(m,k,j,i) = pc;
      if (j == n2m1) ph2(m,k,j+1,i) = pc;
      if (k == n3m1) ph3(m,k+1,j,i) = pc;
    });
  }
  // ... and the EFFECTIVE one of the x1 well-balanced pair
  const Real rlo = star_rlo_, dr = star_dr_;
  {
    ph->EnableWBEffectivePotential();
    auto pwc = ph->phicc_wb, pwf = ph->phi_wb_x1f;
    par_for("star_phieff", DevExeSpace(), 0, nmb1, 0, n3m1, 0, n2m1, 0, n1m1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      pwc(m,k,j,i) = StarLinInterp(cphi, rlo, dr, nf, x1v(m,i));
      pwf(m,k,j,i) = StarLinInterp(cphi, rlo, dr, nf, x1f(m,i));
      if (i == n1m1) pwf(m,k,j,i+1) = StarLinInterp(cphi, rlo, dr, nf, x1f(m,i+1));
    });
  }
  // the reference acceleration, face form: kt(cell) (F(r_l) + F(r_r))/(2c), from the
  // INITIAL column (identical on a restart)
  {
    DvceArray4D<Real> aref_d("star_aref", nmb1+1, n3m1+1, n2m1+1, n1m1+1);
    par_for("star_aref", DevExeSpace(), 0, nmb1, 0, n3m1, 0, n2m1, 0, n1m1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const Real kt = StarLinInterp(ckt, rlo, dr, nf, x1v(m,i));
      const Real rl = x1f(m,i), rr = x1f(m,i+1);
      aref_d(m,k,j,i) = 0.5*kt*(StarLinInterp(cF, rlo, dr, nf, rl)
                                + StarLinInterp(cF, rlo, dr, nf, rr))/cl;
    });
    // (star_ic_rad_atm_force = module): the thin-atmosphere cells take the
    // module's face-mean form, phi times the continuum value (phi = 1 elsewhere)
    if (col.hatm_on) {
      DvceArray1D<Real> aphi("star_aphi", cn1);
      auto hp = Kokkos::create_mirror_view(aphi);
      for (int i=0; i<cn1; ++i) hp(i) = col.hatm_c[i];
      Kokkos::deep_copy(aphi, hp);
      par_for("star_aref_atm", DevExeSpace(), 0, nmb1, 0, n3m1, 0, n2m1, 0, n1m1,
      KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
        aref_d(m,k,j,i) *= aphi(i + nx1b*x1r(m));
      });
    }
    // StarGravity gives the reference work (split); set before SetForceReference,
    // which resolves force_reference_work = auto
    pvet->fref_wsplit_ok = true;
    pvet->SetForceReference(aref_d);
  }

  // ---- problem/star_ic_balance (StarBalance; default false)
  star_bal_ = pin->GetOrAddBoolean("problem","star_ic_balance",false);
  if (pin->DoesParameterExist("problem","star_top_diag_rmax")) {
    star_tdg_lo_ = pin->GetReal("problem","star_top_diag_rmin");
    star_tdg_hi_ = pin->GetReal("problem","star_top_diag_rmax");
  }
  // problem/star_ic_profile (old name star_ic_linhao): the initial state of the BSG
  // reference setup bsg_star.cpp (StarProfileState) from its own
  // profile, which star_ic_balance re-marches (also on a restart)
  const bool hlin = pin->DoesParameterExist("problem",StarIcKey(pin,"star_ic_profile")) &&
                    pin->GetBoolean("problem",StarIcKey(pin,"star_ic_profile"));
  StarProfile prof;
  if (hlin && (star_bal_ || !restart)) prof.Read(pin);
  if (star_bal_) StarBalance(pin, pmy_mesh_, hlin, prof, col);

  // ---- a RESTART of a run whose fresh start re-balanced the atmosphere
  // (StarIcPost) applies the a_ref it recorded in the input, and the Phi_eff rebuilt
  // from it above the face x1f(ia), exactly as the fresh start did
  if (restart && pin->DoesParameterExist("problem","star_ic_rad_atm_na")) {
    const int ia = pin->GetInteger("problem","star_ic_rad_atm_ia");
    const int na = pin->GetInteger("problem","star_ic_rad_atm_na");
    if (ia < indcs.is + 2 || na < 0 || ia + na - 1 > cie) {
      StarFatal("problem/star_ic_rad_atm_ia, _na do not match this radial grid",
                __FILE__, __LINE__);
    }
    std::vector<Real> pc0, pf0, p0c, p0f, x1v, x1f, ar0, pc, pf;
    StarAtmRadial(pmbp, pc0, pf0, p0c, p0f, x1v, x1f, ar0);
    std::vector<Real> a(cie - ia + 1);
    for (int i=ia; i<=cie; ++i) a[i - ia] = ar0[i];
    char key[40];
    for (int n=0; n<na; ++n) {
      snprintf(key, sizeof(key), "star_ic_rad_atm_a%03d", n);
      a[n] = std::strtod(pin->GetString("problem", key).c_str(), nullptr);
    }
    StarAtmPhiEff(ia, cie, a, pc0, pf0, p0c, p0f, x1v, x1f, pc, pf);
    StarAtmWrite(pmbp, ia, a, pc, pf);
    if (global_variable::my_rank == 0) {
      std::cout << "star_vet: star_ic_rad_atm_a*: a_ref (cells " << ia << " .. "
                << ia + na - 1 << ") and Phi_eff from the fresh start's re-balance"
                << std::endl;
    }
  }

  if (star_mlt_) StarMltFlux(pin, pmy_mesh_, col);

  // problem/mlt_ramp_start (s, default -1 = no ramp) and mlt_ramp_time (s): the weight
  // w(t) on the frozen MLT deposit, w = 1 for t < start, 0.5 (1 + cos(pi (t - start)/
  // time)) during the ramp, 0 after.  A function of t only, re-applied on a restart (both
  // keys may be overridden on the restart's command line).
  star_mw_ = 1.0;
  if (star_mrs_ >= 0.0 && !star_mlt_) {
    StarFatal("problem/mlt_ramp_start >= 0 needs problem/mlt_flux_frozen = true",
              __FILE__, __LINE__);
  }
  // the Picard window trailer of the pgen restart block (stripped here,
  // so the adaptive state below reads the block as before); the rad_vet counters restart
  // at 0, so the window base is minus the open window's sums
  star_mesh_ = pmy_mesh_;
  // The drive's trailer is the last one: strip it first (star_drive.cpp)
  if (restart) {stardrive::RestartStrip(&pgen_rststate);}
  StarRampKeys(pin, pmy_mesh_, restart, pgen_rststate, col);
  // (star_ic_equil): the equilibrium's a_ref of the active cells travels in the
  // pgen restart block as the LAST tagged trailer (a_ref..., Real n, tag); a restart
  // re-applies it with the Phi_eff rebuilt from it above the face x1f(is), exactly as the
  // fresh start's StarIcEquil left them (stripped here, before the Picard trailer)
  if (restart) {
    auto &blk = pgen_rststate;
    Real rn;
    StarStripTrailer(blk, kStarLbcTag, 1, &rn);
    if (StarStripTrailer(blk, kStarDicTag, 1, &rn)) {
      const int na = static_cast<int>(rn);
      const std::size_t nb = static_cast<std::size_t>(na)*sizeof(Real);
      if (na != pmy_mesh_->mesh_indcs.nx1 || blk.size() < nb) {
        StarFatal("the restart file's star_ic_equil trailer does not match this radial "
                  "grid", __FILE__, __LINE__);
      }
      star_eq_a_.assign(na, 0.0);
      std::memcpy(star_eq_a_.data(), blk.data() + blk.size() - nb, na*sizeof(Real));
      blk.resize(blk.size() - nb);
      std::vector<Real> pc0, pf0, p0c, p0f, x1v, x1f, ar0, pc, pf;
      StarAtmRadial(pmbp, pc0, pf0, p0c, p0f, x1v, x1f, ar0);
      StarAtmPhiEff(indcs.is, cie, star_eq_a_, pc0, pf0, p0c, p0f, x1v, x1f, pc, pf);
      StarAtmWrite(pmbp, indcs.is, star_eq_a_, pc, pf);
      if (global_variable::my_rank == 0) {
        std::cout
            << "star_vet: star_ic_equil: a_ref (cells is .. ie) and Phi_eff from the "
                  << "fresh start's equilibrium (restart trailer)" << std::endl;
      }
    } else if (star_eq_) {
      StarFatal("problem/star_ic_equil = true but the restart file carries no "
                "star_ic_equil trailer", __FILE__, __LINE__);
    }
  }
  Real pw[2];
  if (restart && StarStripTrailer(pgen_rststate, kStarPicTag, 2, pw, true)) {
    star_pic_n0_ = -pw[0];
    star_pic_s0_ = -pw[1];
  }
  // problem/mlt_closure: frozen (default: the IC's F_MLT, times w(t)) or adaptive (see
  // star_ad_ above; w(t) caps it as an overall factor)
  {
    const std::string mc = pin->GetOrAddString("problem","mlt_closure","frozen");
    if (mc != "frozen" && mc != "adaptive") {
      StarFatal("problem/mlt_closure must be frozen or adaptive", __FILE__, __LINE__);
    }
    star_ad_ = (mc == "adaptive");
    const std::string tc = pin->GetOrAddString("problem","mlt_src_time","stage");
    if (tc != "start" && tc != "stage") {
      StarFatal("problem/mlt_src_time must be start|stage", __FILE__, __LINE__);
    }
    star_mtc_ = (tc == "stage");
  }
  if (star_ad_) {
    StarAdaptiveSetup(pin, pmy_mesh_, restart, pgen_rststate, col);
  }
  if (star_mlt_) {
    const Real w = StarMltW(pmy_mesh_->time);
    if (w != star_mw_) StarApplyMltW(pmy_mesh_, w, 0.0);
    if (global_variable::my_rank == 0) {
      std::cout << "star_vet: mlt ramp start = " << star_mrs_ << ", time = " << star_mrt_
                << ", w(t = " << pmy_mesh_->time << ") = " << star_mw_
                << ", max L_MLT (unscaled) = " << star_lmx_ << std::endl;
    }
  }

  // top sponge (default off) and hooks
  StarBcKeys(pin, pmy_mesh_, restart, col);
  // the closed inner wall: its face sees the exact mirror of the interior-side state
  // (hydro_fluxes.cpp, wall_closed_ix1): zero mass flux to round-off
  (smhd ? pmbp->pmhd->wall_closed_ix1 : pmbp->phydro->wall_closed_ix1) = true;
  star_sp_rate_ = pin->GetOrAddReal("problem","star_sponge_rate",0.0);
  star_sp_r0_ = pin->GetOrAddReal("problem","star_sponge_r0",star_rint_);
  if (pin->DoesParameterExist("problem","star_sponge_mode")) {
    const std::string sm = pin->GetString("problem","star_sponge_mode");
    if (sm != "all" && sm != "radial") {
      StarFatal("problem/star_sponge_mode must be all|radial", __FILE__, __LINE__);
    }
    star_sp_rad_ = (sm == "radial");
  }
  if (pin->DoesParameterExist("problem","star_sponge_dmax")) {
    star_sp_dmax_ = pin->GetReal("problem","star_sponge_dmax");
  }
  // (the sponge form exp of older restart files was removed: lawson)
  if (star_sp_rate_ > 0.0 && restart &&
      !pin->DoesParameterExist("problem","star_sponge_form")) {
    StarFatal("this restart file's sponge has the removed form exp: name "
              "problem/star_sponge_form = lawson to continue", __FILE__, __LINE__);
  }
  pin->GetOrAddString("problem","star_sponge_form","lawson");   // (recorded)
  StarDampSetup(pin, pmy_mesh_, col);
  if (!restart) StarWallCellCheck(col, indcs.is);
  star_rtop_ = rtop;
  user_srcs_func = StarGravity;
  hydro::fofc_trial_src = StarGravMom;
  user_hydro_flux_func = StarWallFlux;
  Kokkos::realloc(star_min_, pmbp->nmb_thispack, indcs.nx3 + 2*indcs.ng,
                  indcs.nx2 + 2*indcs.ng);
  // fin51-r-fix: the per-cycle state of StarGravity joins the <time>/dt_retry
  // checkpoint (a retried cycle redoes the ramp weight / adaptive closure update exactly
  // as the straight cycle; esrc itself is in the m1 minimal list)
  dtretry::RegisterValue("star_mw", &star_mw_);
  dtretry::RegisterValue("star_ad_cyc", &star_ad_cyc_);
  dtretry::RegisterValue("star_ad_tl", &star_ad_tl_);
  dtretry::RegisterValue("star_lsub", &star_lsub_);
  dtretry::RegisterView("star_fsub", &star_fsub_);
  if (star_mtc_ && star_ad_) {
    dtretry::RegisterView("star_tgp", &star_tgp_);
    dtretry::RegisterValue("star_tgp_ok", &star_tgp_ok_);
  }
  user_bcs_func = StarBC;
  user_hist_func = StarHist;
  // problem/am_hist = true takes the history to
  // the energy / angular-momentum budget RadVetAmHistory (pgen/tests/rad_vet_tests2.cpp:
  // Eg, Er, gas L, radiation L, am_vector spin, frame L) instead
  if (pin->DoesParameterExist("problem", "am_hist") &&
      pin->GetBoolean("problem", "am_hist")) {
    user_hist_func = RadVetAmHistory;
  }
  pgen_rst_write_func = StarAdaptiveRstWrite;   // adaptive state + the Picard window
  pgen_final_func = StarFinal;
  // problem/star_ic_rad_atm_post (default true with star_ic_rad_atm_force =
  // module; a fresh start whose <rad_vet>/ic_rad runs; the x1 WB pair): after the ic_rad
  // passes the thin atmosphere's gas sits at the code's own radiative-equilibrium T
  // (slightly above the pgen's sph1d T), out of hydrostatic balance.  StarIcPost
  // re-marches rho of the atmosphere cells outward from the first cell above R_ph in the
  // DISCRETE balance of the x1 WB pair (the face condition of star_ic_balance, walk of
  // the code's own WBBackgroundStencil along Phi_eff) at the relaxed T (shell mean; each
  // cell keeps its own T), until rho reaches the floor.  a_ref and Phi_eff
  // follow (a_ref is recorded for restarts); the cells below R_ph stay.
  {
    const bool atp = pin->GetOrAddBoolean("problem","star_ic_rad_atm_post",col.hatm_on);
    if (atp && !col.hatm_on) {
      StarFatal("problem/star_ic_rad_atm_post = true needs star_ic_rad_atm_force = "
                "module", __FILE__, __LINE__);
    }
    star_atp_ = atp && !global_variable::restart_run && wbdyn;
    star_ash_ = pin->DoesParameterExist("problem","star_ic_aref_share") &&
      pin->GetBoolean("problem","star_ic_aref_share");
    if (star_atp_) user_icpost_func = StarIcPost;
  }
  // problem/star_ic_equil (StarIcEquil): needs star_ic_balance, ic_rad, the WB pair, a
  // fresh start; replaces star_ic_rad_atm_post
  if (star_eq_ && !restart) {
    if (!star_bal_ || !pvet->cln_steady || star_atp_) {
      StarFatal("problem/star_ic_equil = true needs star_ic_balance = true, "
                "<rad_vet>/ic_rad != none (scheme = clean: steady_init = steady) "
                "and star_ic_rad_atm_post = false", __FILE__, __LINE__);
    }
    // (scheme = clean: each round's relax is SteadyStart, E and the face F at the
    // scheme's own fixed point with the gas T, and its force pass the last steady pass;
    // the x1 shells of the force, its radial component: spherical polar or the cubed
    // sphere)
    if (!(pmy_mesh_->use_spherical_polar || pmy_mesh_->use_cubed_sphere)) {
      StarFatal("problem/star_ic_equil with scheme = clean needs spherical polar or the "
                "cubed sphere", __FILE__, __LINE__);
    }
    star_eq_maxit_ = pin->GetOrAddInteger("problem","star_ic_equil_maxit",10);
    // star_ic_equil_last_march (default false = the last round only checks): the round
    // star_ic_equil_maxit still updates (march at the relaxed T, a_i = f_i/rho_i) and the
    // equilibrium stops there WITHOUT a further ic_rad relax: E, F, T are the relaxed
    // ones of that round, rho/a_ref/Phi_eff the march's (module deposit and WB faces
    // balanced at fixed E; the face luminosities then differ by the rho change)
    star_eq_last_ = pin->GetOrAddBoolean("problem","star_ic_equil_last_march",false);
    // star_ic_equil_accel = true (read only when named; default false): the march holds
    // the measured radiative ACCELERATION f_i/rho_i of each cell, not the force f_i.  In
    // the optically thin layer f scales with rho, and the held f gives a_ref too large by
    // the round's rho_old/rho_new (2x on the t9 top: the gas falls at 0.4 g once the run
    // measures its own force), and the rounds do not converge
    star_eq_acc_ = pin->DoesParameterExist("problem","star_ic_equil_accel") &&
                   pin->GetBoolean("problem","star_ic_equil_accel");
    star_eq_tol_ = pin->GetOrAddReal("problem","star_ic_equil_tol",1.0e-9);
    const Real eqdt = pin->GetOrAddReal("problem","star_ic_equil_dtfac",1.0e6);
    const Real eqrt = pin->GetOrAddReal("problem","star_ic_equil_relax_tol",1.0e-12);
    if (star_eq_maxit_ < 1 || !(star_eq_tol_ > 0.0) || !(eqdt > 0.0) || !(eqrt > 0.0)) {
      StarFatal("problem/star_ic_equil_maxit >= 1, _tol, _dtfac, _relax_tol > 0",
                __FILE__, __LINE__);
    }
    pvet->icr_fmeas = true;
    star_eq_it_ = 0;
    user_icpost_func = StarIcEquil;
    user_icpost_again = false;
  }
  if (global_variable::my_rank == 0) {
    const int i0 = static_cast<int>((star_rin_ - star_rlo_)/star_dr_);
    std::cout << "star_vet: GM = " << star_gm_ << ", F_in = " << star_fin_
              << ", tau(r_in) = " << tau[i0] << ", r_int (tau = " << tau_int
              << ") = " << star_rint_ << ", r_top = " << rtop
              << ", sponge rate = " << star_sp_rate_ << " above r = " << star_sp_r0_
              << std::endl;
  }
  // star_drive.hpp: the live monopole gravity and the boundary ledgers
  {
    stardrive::SetupArgs da;
    if (pmbp->punit != nullptr) {
      const Real lu = pmbp->punit->length_cgs(), tu = pmbp->punit->time_cgs();
      da.gcode = units::Units::grav_constant_cgs*pmbp->punit->mass_cgs()*tu*tu/
                 (lu*lu*lu);
    }
    da.gm = star_gm_;
    da.fconst = star_fin_;
    da.bc_hse = star_bhse_;
    stardrive::Setup(pin, pmy_mesh_, restart, da);
    if (stardrive::On()) {user_cycle_func = stardrive::Cycle;}
  }
  if (restart) {
    stardrive::RestartApply(pmy_mesh_);
    return;
  }

  StarInitialState(pin, pmy_mesh_, hlin, prof, cE, cF, col);
}

namespace star {
//----------------------------------------------------------------------------------------
//! \fn void StarGravity()
//! \brief the point-mass source with the x1 well-balanced pressure form (etotgrav), the
//! reference work of the WB kick (force_reference_work = split), the wall/top mass-flux
//! correction and the optional top sponge.

void StarGravity(Mesh *pm, const Real bdt) {
  MeshBlockPack *pmbp = pm->pmb_pack;
  auto &indcs = pm->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke;
  const int nmb1 = pmbp->nmb_thispack - 1;
  radvet::FluidRef fl = radvet::FluidRef::Get(pmbp);
  auto *ph = &fl;
  auto u0 = ph->u0;
  auto w0 = ph->w0;
  auto eos = ph->peos->eos_data;
  auto wbq0 = ph->wbq0;
  auto &area1 = pmbp->pcoord->area.x1f;
  auto &volume = pmbp->pcoord->volume;
  // the adaptive closure: F_sub once per cycle, at its first stage (before any VET solve
  // of the cycle), esrc every stage (StarMltC)
  const Real tc = StarMltC(pm, bdt)*pm->dt;
  const Real wc = StarMltW(pm->time + tc);
  const bool ad = star_ad_ && (pm->ncycle != star_ad_cyc_);
  // the closure is skipped once the ramp has ended (w(t) = 0 AND w = 0 already applied
  // to esrc): F_sub then enters nothing (esrc = w F_sub deposit, history slot 21 =
  // w L_sub), so F_sub and its clock stay FROZEN at their last values (also in the
  // restart files)
  if (ad) {
    star_ad_cyc_ = pm->ncycle;
    if (!(star_mrs_ >= 0.0 && wc == 0.0 && star_mw_ == 0.0)) StarAdaptiveUpdate(pm);
  }
  if (star_mlt_ && (wc != star_mw_ || (star_ad_ && wc > 0.0 && (ad || star_mtc_)))) {
    StarApplyMltW(pm, wc, tc);
  }
  auto htsum = [&]() {   // (repro::HistSums: layout- and rank-invariant)
    const int nx1 = ie - is + 1, nx2 = je - js + 1, nx3 = ke - ks + 1;
    array_sum::GlobalSum hs;
    repro::HistSums("star_htally", nmb1 + 1, nx3*nx2*nx1, nx1,
    KOKKOS_LAMBDA(const int &n, array_sum::GlobalSum &acc) {
      const int m = n/(nx3*nx2*nx1);
      const int k = (n/(nx2*nx1))%nx3 + ks, j = (n/nx1)%nx2 + js, i = n%nx1 + is;
      array_sum::GlobalSum h;
      for (int q = 0; q < NREDUCTION_VARIABLES; ++q) {h.the_array[q] = 0.0;}
      h.the_array[0] = u0(m,IEN,k,j,i)*volume(m,k,j,i);
      acc += h;
    }, hs);
    Real s = hs.the_array[0];
    stardrive::DetSum(&s, 1);
    return s;
  };
  StarGravMom(pmbp, bdt, u0, is, ie, js, je, ks, ke);
  if (star_tdg_hi_ > 0.0 && pm->ncycle <= 3 && star_tdg_cyc_ != pm->ncycle) {
    // problem/star_top_diag_*: at the first stage of cycles 0-3, per cell of one column,
    // the accelerations / g: hydro = the face momentum fluxes of this stage (uflx), the
    // spherical p (A+ - A-) and the WB pressure form (StarGravMom), net of each other
    // (zero for the WB background); a_ref; v_r of the stage start (dv/dt = measured)
    star_tdg_cyc_ = pm->ncycle;
    auto fx = fl.uflx->x1f;
    auto &ar1 = pmbp->pcoord->area.x1f;
    auto &vl = pmbp->pcoord->volume;
    auto &xv = pmbp->pcoord->x1v;
    auto &xf = pmbp->pcoord->xx1f;
    auto pwc = ph->phicc_wb, pwf = ph->phi_wb_x1f;
    auto pc0 = fl.phicc0;
    auto *pv = pmbp->pradvet;
    const bool har = (pv != nullptr && pv->arad_ref.extent_int(0) > 0);
    auto arf = har ? pv->arad_ref : DvceArray4D<Real>();
    const Real wrmax = fl.mhd ? fl.pm->wb_rmax : fl.ph->wb_rmax;
    const int n1 = indcs.nx1 + 2*indcs.ng;
    DvceArray3D<Real> dq("star_tdq", nmb1 + 1, n1, 10);
    const int k0 = ks, j0 = js;
    par_for("star_tdiag", DevExeSpace(), 0, nmb1, is, ie,
    KOKKOS_LAMBDA(const int m, const int i) {
      const Real d = w0(m,IDN,k0,j0,i);
      Real pl, pr, d1, d2, d3;
      WBReadCache(wbq0, WBVar::wb_pres, m, k0, j0, i, d1, pl, d2, pr, d3);
      const Real p = eos.Pressure(d, w0(m,IEN,k0,j0,i));
      const bool fl_ = WBFlat(d1, pl, d2, pr, d3);
      if ((wrmax > 0.0 && xv(m,i) > wrmax) || fl_) {
        pl = p + d*(pwc(m,k0,j0,i) - pwf(m,k0,j0,i));
        pr = p - d*(pwf(m,k0,j0,i+1) - pwc(m,k0,j0,i));
      }
      const Real ap = ar1(m,k0,j0,i+1), am = ar1(m,k0,j0,i), iv = 1.0/vl(m,k0,j0,i);
      const Real dr = xf(m,i+1) - xf(m,i);
      dq(m,i,0) = xv(m,i);
      dq(m,i,1) = d;
      dq(m,i,2) = w0(m,IVX,k0,j0,i);
      dq(m,i,3) = -(ap*fx(m,IM1,k0,j0,i+1) - am*fx(m,IM1,k0,j0,i))*iv/d;   // flux
      dq(m,i,4) = p*(ap - am)*iv/d;                                       // sph p
      dq(m,i,5) = (ap*(pr - p) + am*(p - pl))*iv/d;                       // WB form
      dq(m,i,6) = har ? arf(m,k0,j0,i) : 0.0;
      dq(m,i,7) = -(pc0(m,k0,j0,i+1) - pc0(m,k0,j0,i - 1))/(xv(m,i+1) - xv(m,i-1));
      dq(m,i,8) = fl_ ? 1.0 : 0.0;
      dq(m,i,9) = (pr - pl)/(-d*dr);
    });
    auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), dq);
    for (int m = 0; m <= nmb1; ++m) {
      for (int i = is; i <= ie; ++i) {
        if (h(m,i,0) < star_tdg_lo_ || h(m,i,0) > star_tdg_hi_) continue;
        const Real g = fabs(h(m,i,7));
        std::printf("TDIAG cycle %d dt %.6e gid %d i %d r %.6e rho %.4e v_r %.6e g %.6e "
                    "a/g: flux %.6e sph %.6e wb %.6e hydro %.6e ref %.6e | wbflat %.0f "
                    "wbpair/(rho g) %.6e\n", pm->ncycle, pm->dt, pmbp->gids + m, i,
                    h(m,i,0), h(m,i,1), h(m,i,2), g, h(m,i,3)/g, h(m,i,4)/g,
                    h(m,i,5)/g, (h(m,i,3) + h(m,i,4) + h(m,i,5))/g, h(m,i,6)/g,
                    h(m,i,8), h(m,i,9)/g);
      }
    }
  }
  // <rad_vet>/force_reference_work = split: the work of the rho a_ref part of the WB kick
  // at the stage-start velocity; the radiation pays it in its solve
  auto *pvet = pmbp->pradvet;
  if (pvet != nullptr && pvet->fref_wsplit) {
    auto aref = pvet->arad_ref;
    if (pvet->FrefWaccOn()) {
      // (time_scheme = be): the same increment also goes to the
      // accumulator the be solve makes E pay (acc = gam0 acc + increment)
      auto wacc = pvet->FrefWacc();
      const Real g0 = pvet->FrefWaccGam0(bdt, pm->dt);
      // force_reference_work_stiff: where the gas-radiation exchange is stiff they are
      // one reservoir, and paying through E (the implicit variable) is first order in
      // time;
      // the gas eint funds sigma w (explicit, Heun), E pays (1 - sigma) w, sigma = 1 -
      // exp(-dt c kP rho (1 + 4 E/eint)); eint funds at most eint/2 (the rest from E,
      // counted: CLEAN STIFFWORK)
      const bool stw = pvet->fref_wstiff, stv = stw && pvet->cln_verbose > 0;
      auto opc = pvet->opac;
      auto ur = pvet->u0;
      const Real cl = pvet->c_light, dtm = pm->dt;
      // (the counts in a reduction: one atomic per cell on one address serialised the
      // kernel, 31 ms per call on an H200; integers, exact in any order)
      const int ni = ie - is + 1, nji = (je - js + 1)*ni, nkji = (ke - ks + 1)*nji;
      Real c3[3] = {0.0, 0.0, 0.0};
      Kokkos::parallel_reduce("star_grav_fws_x", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                              (nmb1 + 1)*nkji),
      KOKKOS_LAMBDA(const int idx, Real &n0, Real &n1, Real &n2) {
        const int m = idx/nkji, k = ks + (idx - m*nkji)/nji;
        const int j = js + (idx - m*nkji - (k - ks)*nji)/ni, i = is + idx%ni;
        const Real w = bdt*w0(m,IDN,k,j,i)*aref(m,k,j,i)*w0(m,IVX,k,j,i);
        Real sg = 0.0;
        if (stw) {
          const Real ei = fmax(w0(m,IEN,k,j,i), 1.0e-300);
          sg = 1.0 - exp(-dtm*cl*opc(m,radvet::VET_OP_P,k,j,i)*
                         (1.0 + 4.0*fmax(ur(m,radvet::VET_E,k,j,i), 0.0)/ei));
          if (w > 0.0 && sg*w > 0.5*ei) {
            sg = 0.5*ei/w;
            n0 += 1.0;
          }
          if (stv && w != 0.0) {
            n1 += 1.0;
            if (sg < 0.99) n2 += 1.0;
          }
        }
        u0(m,IEN,k,j,i) += (1.0 - sg)*w;
        wacc(m,k,j,i) = OldPart(g0, wacc(m,k,j,i)) + (1.0 - sg)*w;
      }, Kokkos::Sum<Real>(c3[0]), Kokkos::Sum<Real>(c3[1]), Kokkos::Sum<Real>(c3[2]));
      if (stw) {
#if MPI_PARALLEL_ENABLED
        MPI_Allreduce(MPI_IN_PLACE, c3, 3, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
        if (global_variable::my_rank == 0 && (c3[0] > 0.0 || stv)) {
          std::printf("CLEAN STIFFWORK cycle %d bdt %.6e capped at eint/2 %.0f | work "
                      "cells %.0f, sigma < 0.99 %.0f\n", pm->ncycle, bdt, c3[0], c3[1],
                      c3[2]);
        }
      }
    } else {
      par_for("star_grav_fws", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
      KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
        u0(m,IEN,k,j,i) += bdt*w0(m,IDN,k,j,i)*aref(m,k,j,i)*w0(m,IVX,k,j,i);
      });
    }
  }
  if (p_ledger::on) {
    // (p_ledger: the pressure form's face term at a physical x1 face, A (p - pl) inner,
    // A (pr - p) outer, the gas's momentum through it: hflx, as the WB perturbation's)
    const Real wrm = fl.mhd ? fl.pm->wb_rmax : fl.ph->wb_rmax;
    const Real wpm = fl.mhd ? fl.pm->wb_phimax : fl.ph->wb_phimax;
    auto &x1vb = pmbp->pcoord->x1v;
    auto pwcb = ph->phicc_wb, pwfb = ph->phi_wb_x1f;
    auto bcs = pmbp->pmb->mb_bcs;
    const int nj = je - js + 1, nkj = (ke - ks + 1)*nj;
    repro::ReproVal<1> v;
    Kokkos::parallel_reduce("star_grav_bf", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            (nmb1 + 1)*2*nkj),
    KOKKOS_LAMBDA(const int idx, repro::ReproVal<1> &acc) {
      const int m = idx/(2*nkj), s = (idx/nkj) % 2, k = ks + (idx % nkj)/nj;
      const int j = js + idx % nj, i = s ? ie : is;
      const BoundaryFlag f = bcs.d_view(m, s ? BoundaryFace::outer_x1
                                             : BoundaryFace::inner_x1);
      if (f == BoundaryFlag::block || f == BoundaryFlag::periodic) return;
      const Real d = w0(m,IDN,k,j,i);
      Real pl, pr, d1, d2, d3;
      WBReadCache(wbq0, WBVar::wb_pres, m, k, j, i, d1, pl, d2, pr, d3);
      const Real e_ = w0(m,IEN,k,j,i);
      const Real p = (e_ > 0.0) ? eos.Pressure(d, e_) : 0.5*(pl + pr);
      if ((wrm > 0.0 && x1vb(m,i) > wrm) || pwcb(m,k,j,i) > wpm) {
        pl = p + d*(pwcb(m,k,j,i) - pwfb(m,k,j,i));
        pr = p - d*(pwfb(m,k,j,i+1) - pwcb(m,k,j,i));
      }
      acc.s[0].Add(bdt*(s ? area1(m,k,j,i+1)*(pr - p) : area1(m,k,j,i)*(p - pl)));
    }, repro::ReproRed<1, Kokkos::HostSpace>(v));
    repro::AllMerge(v.s, 1);
    const Real a[3] = {v.s[0].Value(), 0.0, 0.0};
    p_ledger::SrcFlux(a);
  }
  p_ledger::Mark(pm, "usrc_grav");   // (gravity, the WB pressure form, fref's work)
  // the RK-exact boundary/sponge ledgers of this stage (star_drive.cpp)
  const bool hdrv = stardrive::On();
  Real de = 0.0;
  if (star_sp_rate_ > 0.0) {
    const Real e0 = hdrv ? htsum() : 0.0;
    StarSponge(pm, bdt);
    if (hdrv) de = htsum() - e0;
  }
  if (star_dmp_) {
    const Real e0 = hdrv ? htsum() : 0.0;
    StarDamp(pm, bdt);
    if (hdrv) de += htsum() - e0;
  }
  if (hdrv) {stardrive::StageLedger(pm, bdt, de);}
}

//----------------------------------------------------------------------------------------
//! \fn void StarSponge()
//! \brief the top sponge: the velocity relaxes to zero at the rate star_sponge_rate*w,
//! w = ((r - r0)/(r_top - r0))^2 above r0; the kinetic energy removed leaves the total
//! energy (the heat is not kept, so that the sponge adds no buoyancy).
//! star_sponge_mode = radial: only v_r (the transverse momenta are untouched)

void StarSponge(Mesh *pm, const Real bdt) {
  MeshBlockPack *pmbp = pm->pmb_pack;
  auto *pvet = pmbp->pradvet;
  auto &indcs = pm->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke, nmb1 = pmbp->nmb_thispack - 1;
  radvet::FluidRef fl = radvet::FluidRef::Get(pmbp);
  auto u0 = fl.u0, u1 = fl.u1;
  auto &x1v = pmbp->pcoord->x1v;
  const Real rate = star_sp_rate_, r0 = star_sp_r0_, rt = star_rtop_, spd = star_sp_dmax_;
  // the integrating-factor (Lawson) form: this stage's abscissa c (c_s = gam0_s c_{s-1} +
  // beta_s) from the integrator's weights (found by beta_s dt = bdt): u0 = fa (u0 - g1
  // u^n) + fb g1 u^n, fa = exp(-ca rate w), fb = exp(-cb rate w)
  Real c = 0.0, cp = 0.0;
  int s = -1;
  for (int q = 0; q < pvet->fref_hnst && s < 0; ++q) {
    cp = c;
    c = pvet->fref_hgam0[q]*c + pvet->fref_hbeta[q];
    if (std::abs(bdt - pvet->fref_hbeta[q]*pm->dt) <= 1.0e-12*bdt) s = q;
  }
  if (s < 0) StarFatal("the top sponge: no rk1/rk2/rk3 stage has this beta dt",
                       __FILE__, __LINE__);
  const Real ca = (c - cp)*pm->dt, cb = c*pm->dt, g1 = 1.0 - pvet->fref_hgam0[s];
  // (p_ledger: two passes, the low-density branch, a velocity clamp, its own: flr_sp)
  const int nsp = p_ledger::on ? 2 : 1;
  if (star_sp_rad_) {
    for (int sp = 0; sp < nsp; ++sp) {
    par_for("star_sponge_r", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const Real r = x1v(m,i);
      const bool low = (u1(m,IDN,k,j,i) < spd);
      if ((r <= r0 && !low) || (nsp == 2 && low != (sp == 1))) return;
      const Real w = low ? 1.0 : SQR((r - r0)/(rt - r0));
      const Real f = exp(-ca*rate*w);
      const Real ke1 = 0.5*SQR(u0(m,IM1,k,j,i))/u0(m,IDN,k,j,i);
      u0(m,IM1,k,j,i) = f*u0(m,IM1,k,j,i) + (exp(-cb*rate*w) - f)*g1*u1(m,IM1,k,j,i);
      u0(m,IEN,k,j,i) -= ke1 - 0.5*SQR(u0(m,IM1,k,j,i))/u0(m,IDN,k,j,i);
    });
    p_ledger::Mark(pm, sp ? "sponge_low" : "sponge");
    }
    return;
  }
  const bool hcsg = pm->use_cubed_sphere;   // metric KE (StarKeCs)
  auto hccl = pmbp->pcoord->cos_cell;
  for (int sp = 0; sp < nsp; ++sp) {
  par_for("star_sponge", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real r = x1v(m,i);
    const bool low = (u1(m,IDN,k,j,i) < spd);
    if ((r <= r0 && !low) || (nsp == 2 && low != (sp == 1))) return;
    const Real w = low ? 1.0 : SQR((r - r0)/(rt - r0));
    const Real f = exp(-ca*rate*w);
    const Real d = u0(m,IDN,k,j,i);
    const Real ke0 = hcsg ? StarKeCs(u0(m,IM1,k,j,i), u0(m,IM2,k,j,i), u0(m,IM3,k,j,i), d,
                                     hccl(m,k,j))
                          : 0.5*(SQR(u0(m,IM1,k,j,i)) + SQR(u0(m,IM2,k,j,i))
                          + SQR(u0(m,IM3,k,j,i)))/d;
    const Real fu = (exp(-cb*rate*w) - f)*g1;
    const Real m1 = f*u0(m,IM1,k,j,i) + fu*u1(m,IM1,k,j,i);
    const Real m2 = f*u0(m,IM2,k,j,i) + fu*u1(m,IM2,k,j,i);
    const Real m3 = f*u0(m,IM3,k,j,i) + fu*u1(m,IM3,k,j,i);
    u0(m,IM1,k,j,i) = m1;
    u0(m,IM2,k,j,i) = m2;
    u0(m,IM3,k,j,i) = m3;
    u0(m,IEN,k,j,i) -= ke0 - (hcsg ? StarKeCs(m1, m2, m3, d, hccl(m,k,j))
                                   : 0.5*(SQR(m1) + SQR(m2) + SQR(m3))/d);
  });
  p_ledger::Mark(pm, sp ? "sponge_low" : "sponge");
  }
}

//----------------------------------------------------------------------------------------
//! \fn Real StarColumnN()
//! \brief the column's buoyancy frequency at r (gas + radiation, adiabatic):
//! N^2 = g (dlnP/dr / Gamma_1 - dlnrho/dr), the slopes over r -+ 1 %; <= 0: none

Real StarColumnN(const StarColumn &col, const Real r, const Real arad) {
  const Real h = std::min(0.01*r, r - star_rlo_);
  Real ld[3], lp[3], gam1 = 0.0, gm = star_gm_;
  for (int q=0; q<3; ++q) {
    const Real x = (r + (q - 1)*h - star_rlo_)/star_dr_;
    const int i = std::min(std::max(static_cast<int>(floor(x)), 0), star_nf_ - 2);
    const Real w = x - i;
    const Real d = exp((1.0 - w)*log(col.hd[i]) + w*log(col.hd[i+1]));
    const Real e = exp((1.0 - w)*log(col.he[i]) + w*log(col.he[i+1]));
    const Real t = col.eos.Temperature(d, e);
    Real ee, pg, cr, ct, cv;
    col.eos.ThermoAt(d, t, ee, pg, cr, ct, cv);
    const Real pr = arad*SQR(SQR(t))/3.0, p = pg + pr;
    ld[q] = log(d);
    lp[q] = log(p);
    if (q == 1) {
      const Real pt = pg*ct + 4.0*pr;                 // dP/dlnT at fixed rho
      const Real g3 = pt/(d*t*cv + 12.0*pr);          // Gamma_3 - 1
      gam1 = (pg*cr + pt*g3)/p;
      if (star_gmc_) {
        auto hg = Kokkos::create_mirror_view_and_copy(HostMemSpace(), star_gmr_);
        gm = (1.0 - w)*hg(i) + w*hg(i+1);
      }
    }
  }
  const Real n2 = gm/SQR(r)*((lp[2] - lp[0])/gam1 - (ld[2] - ld[0]))/(2.0*h);
  return (n2 > 0.0) ? std::sqrt(n2) : 0.0;
}

//----------------------------------------------------------------------------------------
//! \fn void StarWallCellCheck()
//! \brief warns where the wall cell is thicker than H_p/3, H_p = p_gas/(rho (g - a_ref))
//! = -dr/dln p_gas of the column there: such a cell is out of hydrostatic balance by
//! truncation, and the flow it drives reaches into the star

void StarWallCellCheck(const StarColumn &col, const int is) {
  const Real dr = col.gx1f[is+1] - col.gx1f[is];
  const Real r = 0.5*(col.gx1f[is] + col.gx1f[is+1]);
  const Real h = std::min(0.01*r, r - star_rlo_);
  auto lnp = [&](const Real x) {
    const Real y = (x - star_rlo_)/star_dr_;
    const int i = std::min(std::max(static_cast<int>(floor(y)), 0), star_nf_ - 2);
    const Real w = y - i;
    return (1.0 - w)*log(col.eos.Pressure(col.hd[i], col.he[i])) +
           w*log(col.eos.Pressure(col.hd[i+1], col.he[i+1]));
  };
  const Real hp = 2.0*h/(lnp(r - h) - lnp(r + h));
  if (global_variable::my_rank == 0 && !(hp > 0.0 && 3.0*dr <= hp)) {
    std::cout << "### WARNING star_vet: the wall cell is " << dr << " thick, " << dr/hp
              << " of the gas pressure scale height there (" << hp << "); above 1/3 it "
              << "is out of balance by truncation and drives a circulation (more cells at "
              << "the wall; with a head: mesh/x1_head_n)" << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void StarDampSetup()
//! \brief the damping layer's keys (problem/star_damp_n > 0 turns it on; nothing is
//! recorded otherwise): star_damp_n = N at the star's r_in = mesh/x1min [1/time] (a fresh
//! start that asks for a layer without it: the column's, StarColumnN), star_damp_gmax =
//! the peak rate in N (3), star_damp_d = the depth in g-wave radial wavelengths
//! lambda_g = 2 pi r_in/(sqrt(l(l+1)) sqrt(3)) of degree star_damp_l (16) at omega =
//! N/2 (1.5); star_damp_head = true: the layer is the geometric head below x1min
//! (mesh/x1_head_*) instead.

void StarDampSetup(ParameterInput *pin, Mesh *pm, const StarColumn &col) {
  auto named = [pin](const char *k) {return pin->DoesParameterExist("problem", k);};
  if (!global_variable::restart_run && !named("star_damp_n") &&
      pm->pmb_pack->pmhd == nullptr &&
      (named("star_damp_head") || named("star_damp_gmax") || named("star_damp_d") ||
       named("star_damp_l"))) {
    const Real bn = StarColumnN(col, pm->x1min_grid, pm->pmb_pack->pradvet->arad);
    if (!(bn > 0.0)) {
      StarFatal("problem/star_damp_n: no default, the column is not stably stratified at "
                "mesh/x1min; name it", __FILE__, __LINE__);
    }
    pin->GetOrAddReal("problem", "star_damp_n", bn);
    std::ostringstream os;
    os.precision(6);
    os << "<problem>/star_damp_n = " << bn << " (from the star: the column's buoyancy "
       << "frequency at mesh/x1min)";
    recipe::Log(os.str());
  }
  star_dmp_ = pin->DoesParameterExist("problem", "star_damp_n") &&
              pin->GetReal("problem", "star_damp_n") > 0.0;
  if (!star_dmp_) return;
  MeshBlockPack *pmbp = pm->pmb_pack;
  if (pmbp->pmhd != nullptr) {
    StarFatal("problem/star_damp_*: hydro only", __FILE__, __LINE__);
  }
  const Real bn = pin->GetReal("problem", "star_damp_n");
  const Real gm = bn*pin->GetOrAddReal("problem", "star_damp_gmax", 3.0);
  const Real dl = pin->GetOrAddReal("problem", "star_damp_d", 1.5);
  const Real ld = pin->GetOrAddReal("problem", "star_damp_l", 16.0);
  // star_damp_head = true: the layer is the mesh's geometric head (mesh/x1_head_*)
  const bool dhd = pin->GetOrAddBoolean("problem", "star_damp_head", false);
  if (dhd && !pm->use_x1_head) {
    StarFatal("problem/star_damp_head = true needs mesh/x1_head_n > 0", __FILE__,
              __LINE__);
  }
  const Real rin = pm->x1min_phys;
  const Real dd = dhd ? pm->x1min_grid - rin
                      : dl*2.0*M_PI*rin/(std::sqrt(ld*(ld + 1.0))*std::sqrt(3.0));
  if (!(gm > 0.0) || !(dd > 0.0)) {
    StarFatal("problem/star_damp_gmax and star_damp_d must be > 0", __FILE__, __LINE__);
  }
  // the radius of every global x1 index (each rank's rows, merged)
  auto &indcs = pm->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, nx1b = indcs.nx1;
  const int c1 = x1rows::Ie(pm) + 2;
  auto hx = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pmbp->pcoord->x1v);
  auto hr = Kokkos::create_mirror_view_and_copy(HostMemSpace(), star_x1r_);
  std::vector<Real> rg(c1, -1.0e300);
  for (int m=0; m<pmbp->nmb_thispack; ++m) {
    for (int i=is; i<=ie; ++i) {
      const int g = i + nx1b*hr(m);
      rg[g] = std::max(rg[g], hx(m,i));
    }
  }
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, rg.data(), c1, MPI_ATHENA_REAL, MPI_MAX, MPI_COMM_WORLD);
#endif
  star_dmp_rth_.assign(c1, 0.0);
  star_dmp_g1_ = -1;
  for (int g=is; g<c1; ++g) {
    const Real r = rg[g];
    if (r > -1.0e299 && r < rin + dd) {
      star_dmp_rth_[g] = gm*SQR(std::sin(0.5*M_PI*(rin + dd - r)/dd));
      star_dmp_g1_ = std::max(star_dmp_g1_, g);
    }
  }
  if (star_dmp_g1_ < is) {
    StarFatal("problem/star_damp_d: the layer holds no cell", __FILE__, __LINE__);
  }
  Kokkos::realloc(star_dmp_rt_, c1);
  auto hrt = Kokkos::create_mirror_view(HostMemSpace(), star_dmp_rt_);
  for (int g=0; g<c1; ++g) hrt(g) = star_dmp_rth_[g];
  Kokkos::deep_copy(star_dmp_rt_, hrt);
  if (global_variable::my_rank == 0) {
    std::cout << "star_damp: layer r_in .. r_in + " << dd << " (" << star_dmp_g1_ - is + 1
              << " cells), gmax " << gm << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void StarDamp()
//! \brief the damping layer (StarDampSetup), in the integrating-factor form of the
//! SSP-RK stages as StarSponge: the momenta and the LATERAL deviations d = q - <q> of
//! rho and E from their shell means decay, d -> f d + fu d^n (d^n of the step's start
//! state).  The shell means are not touched, so every shell keeps its mass and energy
//! (the kinetic energy removed stays in E: heat); <q> and <q^n> are exact shell sums.

void StarDamp(Mesh *pm, const Real bdt) {
  MeshBlockPack *pmbp = pm->pmb_pack;
  auto *pvet = pmbp->pradvet;
  auto &indcs = pm->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke, nmb = pmbp->nmb_thispack, nx1b = indcs.nx1;
  radvet::FluidRef fl = radvet::FluidRef::Get(pmbp);
  auto u0 = fl.u0, u1 = fl.u1;
  auto &volume = pmbp->pcoord->volume;
  auto x1r = star_x1r_;
  auto rt = star_dmp_rt_;
  const int g1 = star_dmp_g1_, c1 = rt.extent_int(0);
  Real c = 0.0, cp = 0.0;
  int s = -1;
  for (int q = 0; q < pvet->fref_hnst && s < 0; ++q) {
    cp = c;
    c = pvet->fref_hgam0[q]*c + pvet->fref_hbeta[q];
    if (std::abs(bdt - pvet->fref_hbeta[q]*pm->dt) <= 1.0e-12*bdt) s = q;
  }
  if (s < 0) StarFatal("the damping layer: no rk1/rk2/rk3 stage has this beta dt",
                       __FILE__, __LINE__);
  const Real ca = (c - cp)*pm->dt, cb = c*pm->dt, gw = 1.0 - pvet->fref_hgam0[s];
  // (the shell volumes, and the means of rho, E of this state and of the step's start)
  std::vector<Real> rs;
  const bool two = (gw != 0.0);
  repro::ShellSums("star_dmp_shell", two ? 5 : 3, c1, nmb, ks, ke, js, je, is, g1,
                   KOKKOS_LAMBDA(const int q, const int m, const int k, const int j,
                                 const int g) {
    const int i = g - nx1b*x1r(m);
    if (i < is || i > ie) {return static_cast<Real>(0.0);}
    const Real v = volume(m,k,j,i);
    if (q == 0) {return v;}
    const int n = (q % 2 == 1) ? IDN : IEN;
    return v*((q < 3) ? u0(m,n,k,j,i) : u1(m,n,k,j,i));
  }, rs);
  DvceArray2D<Real> qm("star_dmp_mean", 4, c1);
  auto hq = Kokkos::create_mirror_view(qm);
  Kokkos::deep_copy(hq, 0.0);
  for (int q=0; q<(two ? 4 : 2); ++q) {
    for (int g=is; g<=g1; ++g) {
      if (rs[g] > 0.0) hq(q,g) = rs[static_cast<size_t>(q + 1)*c1 + g]/rs[g];
    }
  }
  Kokkos::deep_copy(qm, hq);
  par_for("star_damp", DevExeSpace(), 0, nmb - 1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const int g = i + nx1b*x1r(m);
    if (g > g1) return;
    const Real a = rt(g);
    if (!(a > 0.0)) return;
    const Real f = exp(-ca*a), fu = (exp(-cb*a) - f)*gw;
    u0(m,IM1,k,j,i) = f*u0(m,IM1,k,j,i) + fu*u1(m,IM1,k,j,i);
    u0(m,IM2,k,j,i) = f*u0(m,IM2,k,j,i) + fu*u1(m,IM2,k,j,i);
    u0(m,IM3,k,j,i) = f*u0(m,IM3,k,j,i) + fu*u1(m,IM3,k,j,i);
    u0(m,IDN,k,j,i) = qm(0,g) + f*(u0(m,IDN,k,j,i) - qm(0,g)) +
                      fu*(u1(m,IDN,k,j,i) - qm(2,g));
    u0(m,IEN,k,j,i) = qm(1,g) + f*(u0(m,IEN,k,j,i) - qm(1,g)) +
                      fu*(u1(m,IEN,k,j,i) - qm(3,g));
  });
  p_ledger::Mark(pm, "damp");
}

//----------------------------------------------------------------------------------------
//! \fn void StarGravMom()
//! \brief StarGravity's momentum source (the x1 WB pressure form) on
//! u over the cells [il, iu] x [jl, ju] x [kl, ku], from w0 and this stage's WB cache;
//! also Hydro::fofc_trial_src (the FOFC trial state, ghosts included)

void StarGravMom(MeshBlockPack *pmbp, const Real bdt, DvceArray5D<Real> &u,
                 const int il, const int iu, const int jl, const int ju, const int kl,
                 const int ku) {
  const int nmb1 = pmbp->nmb_thispack - 1;
  radvet::FluidRef fl = radvet::FluidRef::Get(pmbp);
  auto *ph = &fl;
  auto w0 = ph->w0;
  auto eos = ph->peos->eos_data;
  auto wbq0 = ph->wbq0;
  auto &area1 = pmbp->pcoord->area.x1f;
  auto &volume = pmbp->pcoord->volume;
  // outside the fluid's WB window (x1v > wb_rmax > 0 or phicc_wb >
  // wb_phimax, the cells whose x1 reconstruction is plain) the cached hydrostatic walk
  // describes no supported atmosphere (H << dr above a star): its face pressures fall by
  // orders of magnitude across the cell and the pressure form over-pulls the gas.  There,
  // and wherever wb_guard flattened the walk (WBFlat), the face pressures are walked at
  // the CELL density, pl = p + d (Phi_c - Phi_l), pr = p - d (Phi_r - Phi_c): the plain
  // -rho dPhi_wb/dr in the same face form and on the same effective potential (the a_ref
  // split and the energy flux are untouched)
  const Real wrmax = fl.mhd ? fl.pm->wb_rmax : fl.ph->wb_rmax;
  const Real wphmax = fl.mhd ? fl.pm->wb_phimax : fl.ph->wb_phimax;
  auto &x1v = pmbp->pcoord->x1v;
  auto pwc = ph->phicc_wb, pwf = ph->phi_wb_x1f;
  par_for("star_grav", DevExeSpace(), 0, nmb1, kl, ku, jl, ju, il, iu,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real d = w0(m,IDN,k,j,i);
    Real pl, pr, d1, d2, d3;
    WBReadCache(wbq0, WBVar::wb_pres, m, k, j, i, d1, pl, d2, pr, d3);
    const Real e_ = w0(m,IEN,k,j,i);
    const Real p = (e_ > 0.0) ? eos.Pressure(d, e_) : 0.5*(pl + pr);
    if ((wrmax > 0.0 && x1v(m,i) > wrmax) || pwc(m,k,j,i) > wphmax ||
        WBFlat(d1, pl, d2, pr, d3)) {
      pl = p + d*(pwc(m,k,j,i) - pwf(m,k,j,i));
      pr = p - d*(pwf(m,k,j,i+1) - pwc(m,k,j,i));
    }
    u(m,IM1,k,j,i) += bdt*(area1(m,k,j,i+1)*(pr - p) + area1(m,k,j,i)*(p - pl))
                       /volume(m,k,j,i);
  });
}

}  // namespace star
