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
//! gas and radiation in the column's balance, gravity (star_gravity, star_gm*), walls
//! (star_bc_inner, star_bc_outer, star_wall_*), seeds (star_seed*, star_ic_profile*),
//! a top sponge (star_sponge_*), a frozen or adaptive MLT++ scaffold (mlt_*) and an
//! optional time-dependent base (star_drive.hpp).  <hydro>, or <mhd> with a weak seed
//! field (problem/star_mhd_beta = its smallest beta; StarSeedField, both meshes); every
//! rebalance of the gas energy keeps |B|^2/2 (zerocontact: <hydro> only):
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

void StarStripBackground(ParameterInput *pin, Mesh *pm);   // (star_strip_bg.cpp)
void StarEosReinitFromT(ParameterInput *pin, Mesh *pm);    // (star_strip_bg.cpp)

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
  const Real cl = pvet->c_light, efl = pvet->e_floor, ar = pvet->arad;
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
  {
    const std::string hg = pin->GetOrAddString("problem","star_gravity","wb");
    if (hg != "wb" && hg != "pointmass") {
      StarFatal("problem/star_gravity must be wb|pointmass", __FILE__, __LINE__);
    }
    star_pm_ = (hg == "pointmass");
  }
  if (star_pm_) {
    // plain (not well-balanced) hydro with the full VET force
    if (wbdyn || !etg) {
      StarFatal("problem/star_gravity = pointmass needs <hydro>/etotgrav = true and "
                "wellbalance_dynamic = false", __FILE__, __LINE__);
    }
    if (pvet->force_ref != radvet::VET_FREF_NONE) {
      StarFatal("problem/star_gravity = pointmass needs <rad_vet>/force_reference = none "
                "(no well-balanced pair to carry a reference force)", __FILE__, __LINE__);
    }
    if (pin->DoesParameterExist("problem","star_gm_column") &&
        pin->GetBoolean("problem","star_gm_column")) {
      StarFatal("problem/star_gravity = pointmass does not support star_gm_column",
                __FILE__, __LINE__);
    }
  } else {
    if (!(wbdyn && ph->use_wb_x1 && etg)) {
      StarFatal("needs <hydro>/etotgrav = true, wellbalance_dynamic = true and wb_x1 = "
                "true (the gravity source reads the x1 well-balanced cache)",
                __FILE__, __LINE__);
    }
    if (pvet->force_ref != radvet::VET_FREF_WB_ARAD) {
      StarFatal("needs <rad_vet>/force_reference = wb_arad (the well-balanced pair "
                "carries the reference force of the initial column)", __FILE__, __LINE__);
    }
  }
  if (pvet->opacity_type != radvet::VET_OPAC_TABLE) {
    StarFatal("needs <rad_vet>/opacity = table", __FILE__, __LINE__);
  }

  // ---- parameters
  star_gm_ = pin->GetReal("problem","star_gm");
  star_gmc_ = pin->DoesParameterExist("problem","star_gm_column") &&
              pin->GetBoolean("problem","star_gm_column");
  star_rin_ = pmy_mesh_->mesh_size.x1min;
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
  col.hV.assign(nf, 0.0);
  col.hTcol.assign(nf, -1.0);
  auto &hr = col.hr, &hd = col.hd, &hF = col.hF;
  for (int n=0; n<nf; ++n) hr[n] = star_rlo_ + n*star_dr_;

  // problem/star_wind_ic: above the radius r_c where the
  // column's density falls below that of a beta-law wind (star_wind_mdot [g/s, full
  // sphere], star_wind_vinf, star_wind_beta, star_wind_v0 [cm/s], star_wind_r0 [cm]: v =
  // max(v0, vinf (1 - r0/r)^beta), rho = Mdot/(4 pi r^2 v)), the IC is that wind: F_r =
  // F_c (r_c/ r)^2, E = (F_r/c) (1 + (c E_c/F_c - 1)(r_c/r)^2) (free streaming far out),
  // T_gas = T_c (E/E_c)^(1/4) (continuous at r_c), v_r = the beta law.  The file then
  // need not cover the mesh top (it is extrapolated in log up to r_c, which must lie
  // inside it).
  const bool wic = pin->GetOrAddBoolean("problem","star_wind_ic",false);
  col.wic = wic;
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
    // the lookup's units against the EOS's own code temperature and <units> density
    const Real tcgs = star_tk;
    const Real dcgs = (pmbp->punit != nullptr) ? pmbp->punit->density_cgs() : 1.0;
    if (std::fabs(pvet->otab.tunit/tcgs - 1.0) > 1.0e-5 ||
        std::fabs(pvet->otab.dunit/dcgs - 1.0) > 1.0e-5) {
      std::ostringstream os;
      os << "<rad_vet>/temp_unit_kelvin = " << pvet->otab.tunit << ", rho_unit_cgs = "
         << pvet->otab.dunit << " but this run's units are (" << tcgs << ", " << dcgs
         << ")";
      StarFatal(os.str(), __FILE__, __LINE__);
    }
  }

  // ---- problem/star_ic_rad = file | sph1d (StarSph1dColumn)
  // default sph1d on a fresh start with opacity = table, star_ic_cols = 4 (a 5-column
  // file carries a relaxed E), no star_wind_ic and no star_ic_rad_thin; else file
  const bool icrdef = !global_variable::restart_run && ncols != 5 &&
      (pvet->opacity_type == radvet::VET_OPAC_TABLE) && !wic &&
      !(pin->DoesParameterExist("problem","star_ic_rad_thin") &&
        pin->GetBoolean("problem","star_ic_rad_thin"));
  const std::string icr0 = pin->GetOrAddString("problem","star_ic_rad",
                                               icrdef ? "sph1d" : "file");
  if (icr0 != "file") StarSph1dColumn(pin, pmy_mesh_, fn, icr0, col);

  // problem/star_ic_equil (StarIcEquil): its floor density is the column's minimum
  star_eq_ = pin->DoesParameterExist("problem","star_ic_equil") &&
             pin->GetBoolean("problem","star_ic_equil");
  if (star_eq_) {
    star_eq_dfl_ = 1.0e300;
    for (int n=0; n<nf; ++n) star_eq_dfl_ = std::min(star_eq_dfl_, hd[n]);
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
  // (column 6), over the mesh's radial range; skipped with star_wind_ic (T replaced
  // there)
  if (col.tcol_read && !wic && global_variable::my_rank == 0) {
    const Real x1a = pmy_mesh_->mesh_size.x1min, x1b = pmy_mesh_->mesh_size.x1max;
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
  // problem/star_ic_rad_thin: the initial radiation above the photosphere (tau_R < 2/3
  // from the mesh top, this column) is the uniformly bright sphere's, E = F_r/(c f), f =
  // (1 + mu_c)/2, mu_c = sqrt(1 - (R_ph/r)^2), instead of the column's a T^4; F_r is the
  // column's own (= L/(4 pi r^2) there; printed).  Below R_ph E is blended into the
  // column's: E = w 2F/c + (1 - w) E_col with w a smoothstep in tau from 1 at 2/3 to 0
  // at tau 2, so E is continuous at R_ph (f = 1/2 there).  Gas T, rho, F, a_ref unchanged
  // (the thin gas is decoupled; changing T would break the column's balance).
  if (pin->GetOrAddBoolean("problem","star_ic_rad_thin",false)) {
    const Real taub = 2.0, t23 = 2.0/3.0;
    Real rph = -1.0;
    for (int n=nf-2; n>=0; --n) {
      if (tau[n] >= t23 && tau[n+1] < t23) {
        rph = hr[n] + star_dr_*(tau[n] - t23)/(tau[n] - tau[n+1]);
        break;
      }
    }
    if (!(rph > 0.0)) StarFatal("problem/star_ic_rad_thin: tau_R = 2/3 not on the column",
                                __FILE__, __LINE__);
    auto hEc = Kokkos::create_mirror_view(cE);
    Kokkos::deep_copy(hEc, cE);
    const Real lph = 4.0*M_PI*rph*rph;
    Real fdev = 0.0, lum = 0.0;
    {
      const Real x = (rph - star_rlo_)/star_dr_;
      const int i = std::min(std::max(static_cast<int>(floor(x)), 0), nf - 2);
      const Real w = x - i;
      lum = lph*((1.0 - w)*hF[i] + w*hF[i+1]);
    }
    int nmod = 0;
    for (int n=0; n<nf; ++n) {
      if (tau[n] >= taub) continue;
      const Real r = hr[n], f = hF[n];
      Real e;
      if (r >= rph) {
        const Real mu = sqrt(fmax(1.0 - SQR(rph/r), 0.0));
        e = f/(cl*0.5*(1.0 + mu));
        if (r <= rtop) fdev = std::max(fdev, std::fabs(4.0*M_PI*r*r*f/lum - 1.0));
      } else {
        const Real x = (taub - tau[n])/(taub - t23);   // 0 at taub, 1 at 2/3
        const Real w = (x >= 1.0) ? 1.0 : x*x*(3.0 - 2.0*x);
        e = w*2.0*f/cl + (1.0 - w)*hEc(n);
      }
      hEc(n) = e;
      ++nmod;
    }
    Kokkos::deep_copy(cE, hEc);
    if (global_variable::my_rank == 0) {
      std::cout << "star_vet: star_ic_rad_thin: R_ph (tau_R = 2/3) = " << rph
                << ", L = " << lum << ", blend to tau " << taub << ", column points "
                << nmod << ", max |4 pi r^2 F/L - 1| above R_ph (mesh) = " << fdev
                << std::endl;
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
  // (star_gravity = pointmass: no WB pair, no reference force; phicc_wb aliases phicc0)
  if (!star_pm_) {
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
  if (!star_pm_) {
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
  // problem/star_ic_profile (old name star_ic_linhao): the initial state of the BSG
  // reference setup bsg_star.cpp (the block at the end of this function) from its own
  // profile, which star_ic_balance re-marches (also on a restart)
  const bool hlin = pin->DoesParameterExist("problem",StarIcKey(pin,"star_ic_profile")) &&
                    pin->GetBoolean("problem",StarIcKey(pin,"star_ic_profile"));
  StarProfile prof;
  if (hlin && (star_bal_ || !restart)) prof.Read(pin);
  if (star_bal_ && star_pm_) {
    StarFatal("problem/star_ic_balance = true needs the well-balanced pair (star_gravity "
              "= wb)", __FILE__, __LINE__);
  }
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

  // TEST of <rad_vet>/esrc (default off): a constant source star_esrc_const (erg/cm^3/s)
  // in the cells with r < star_esrc_rmax, ON TOP of the frozen MLT deposit if that is on
  const Real esc = pin->GetOrAddReal("problem","star_esrc_const",0.0);
  star_esc_ = esc;
  if (esc != 0.0) {
    const Real rmx = pin->GetOrAddReal("problem","star_esrc_rmax",star_rin_);
    star_esrmx_ = rmx;
    if (!pvet->esrc_on) {
      Kokkos::realloc(pvet->esrc, nmb1+1, n3m1+1, n2m1+1, n1m1+1);
      Kokkos::deep_copy(pvet->esrc, 0.0);
      pvet->esrc_on = true;
    }
    auto es = pvet->esrc;
    const int is = indcs.is, ie = indcs.ie, js = indcs.js, je = indcs.je;
    const int ks = indcs.ks, ke = indcs.ke;
    par_for("star_esrc_t", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      if (x1v(m,i) < rmx) es(m,k,j,i) += esc;
    });
  }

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
  // problem/star_ic_remap_file: a FRESH start whose state is a remapped restart of
  // another run (tools: remap_e1w.py).  The file carries the parent's time, its pgen
  // restart block (Picard window + the star_ic_equil a_ref trailer, applied below
  // exactly as a restart applies them) and u0, the VET u0 and f0x1 of this mesh
  // including ghosts.  <time>/start_time must equal the parent's time (bitwise; the
  // generated deck sets it) so that w_mlt(t), the vet_gd rotation clock (physical) and
  // the outputs continue.  No ic_rad, no star_ic_equil, no seed; everything else is a
  // fresh start (sdirk2 starts with time2_start, the implicit F0 faces from
  // implicit_f0_init, empty rotavg history).
  const bool star_rmp = !restart &&
                        pin->DoesParameterExist("problem","star_ic_remap_file");
  std::string star_rmp_fn;
  std::int64_t star_rmp_data = 0;   // byte offset of the arrays
  int star_rmp_n[4] = {0, 0, 0, 0};  // ng, nx1, nx2, nx3
  if (star_rmp) {
    star_rmp_fn = pin->GetString("problem","star_ic_remap_file");
    std::ifstream rf(star_rmp_fn, std::ios::binary);
    if (!rf) StarFatal("cannot open problem/star_ic_remap_file " + star_rmp_fn,
                       __FILE__, __LINE__);
    char mg[8];
    std::int32_t hi[8];
    double hd[7];
    std::uint64_t npg = 0;
    rf.read(mg, 8);
    rf.read(reinterpret_cast<char*>(hi), sizeof(hi));
    rf.read(reinterpret_cast<char*>(hd), sizeof(hd));
    rf.read(reinterpret_cast<char*>(&npg), sizeof(npg));
    if (!rf || std::memcmp(mg, "HSREMAP1", 8) != 0 || hi[0] != 1 || hi[5] != 5 ||
        hi[6] != 4 || npg > (1u << 30)) {
      StarFatal("problem/star_ic_remap_file: not a version-1 HSREMAP1 file",
                __FILE__, __LINE__);
    }
    auto &ms = pmy_mesh_->mesh_size;
    auto &mi = pmy_mesh_->mesh_indcs;
    auto rel = [](Real a, Real b) {return std::abs(a - b) <= 1.0e-12*std::abs(b) +
                                          1.0e-14;};
    if (hi[1] != mi.ng || hi[2] != mi.nx1 || hi[3] != mi.nx2 || hi[4] != mi.nx3 ||
        !rel(hd[1], ms.x1min) || !rel(hd[2], ms.x1max) || !rel(hd[3], ms.x2min) ||
        !rel(hd[4], ms.x2max) || !rel(hd[5], ms.x3min) || !rel(hd[6], ms.x3max)) {
      StarFatal("problem/star_ic_remap_file: its mesh (ng, nx1..3, extents) differs from "
                "<mesh>", __FILE__, __LINE__);
    }
    if (hd[0] != pmy_mesh_->time) {
      char buf[128];
      snprintf(buf, sizeof(buf), "%.17g", hd[0]);
      StarFatal(std::string("problem/star_ic_remap_file: set <time>/start_time = ") +
                buf + " (the parent's time; the remap deck from remap_e1w.py does)",
                __FILE__, __LINE__);
    }
    pgen_rststate.resize(npg);
    if (npg > 0) rf.read(pgen_rststate.data(), npg);
    if (!rf) StarFatal("problem/star_ic_remap_file: truncated pgen block",
                       __FILE__, __LINE__);
    star_rmp_data = 8 + sizeof(hi) + sizeof(hd) + sizeof(npg) + npg;
    for (int n=0; n<4; ++n) star_rmp_n[n] = hi[n+1];
    const std::int64_t c1 = hi[2] + 2*hi[1], c2 = hi[3] + 2*hi[1], c3 = hi[4] + 2*hi[1];
    const std::int64_t want = star_rmp_data + 8*(9*c1*c2*c3 + (c1 + 1)*c2*c3);
    rf.seekg(0, std::ios::end);
    if (static_cast<std::int64_t>(rf.tellg()) != want) {
      StarFatal("problem/star_ic_remap_file: file size does not match its header",
                __FILE__, __LINE__);
    }
    if (global_variable::my_rank == 0) {
      std::cout << "star_vet: star_ic_remap_file " << star_rmp_fn << ": t = " << hd[0]
                << ", pgen block " << npg << " bytes (remapped fresh start)" << std::endl;
    }
  }
  // Both keys default to auto.  A number is used as given, mlt_ramp_start = -1 = no ramp.
  // auto on a FRESH start (mlt_flux_frozen only, else no ramp): start = 0, time = the
  // convective saturation time t_sat = mlt_ramp_nefold/(mlt_ramp_sigma_frac sigma_max)
  // (defaults 10.5 = ln(v_MLT/v_seed) and 0.61 = sigma_eff/sigma_max of a red
  // supergiant), sigma_max from the IC column (StarN2Compute); the mass-weighted median
  // 1/sigma (StarN2Median) is printed.  Computed once and kept in the restart file
  // (kStarRmpTag).  A restart or star_ic_remap_file start with auto and no stored
  // numbers: no ramp.
  // The drive's trailer is the last one: strip it first (star_drive.cpp)
  if (restart || star_rmp) {stardrive::RestartStrip(&pgen_rststate);}
  {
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
  // (star_ic_equil): the equilibrium's a_ref of the active cells travels in the
  // pgen restart block as the LAST tagged trailer (a_ref..., Real n, tag); a restart
  // re-applies it with the Phi_eff rebuilt from it above the face x1f(is), exactly as the
  // fresh start's StarIcEquil left them (stripped here, before the Picard trailer)
  if (restart) {
    Real lw;
    StarStripTrailer(pgen_rststate, kStarLbcTag, 1, &lw);
  }
  // (also from a star_ic_remap_file's copy of the parent's block)
  if (restart || star_rmp) {
    auto &blk = pgen_rststate;
    Real rn;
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
  if (restart || star_rmp) {
    auto &blk = pgen_rststate;
    Real w[2];
    // (a remapped start opens a new window: the trailer is only stripped)
    if (StarStripTrailer(blk, kStarPicTag, 2, w, true) && restart) {
      star_pic_n0_ = -w[0];
      star_pic_s0_ = -w[1];
    }
    // an adaptive-closure remap keeps the adaptive state at the block's
    // front (read below as a restart reads it); anything else left is refused
    const bool rmp_ad = star_rmp && (pin->GetOrAddString("problem","mlt_closure",
                                                         "frozen") != "frozen");
    if (star_rmp && !blk.empty() && !rmp_ad) {
      StarFatal("problem/star_ic_remap_file: the parent's pgen block carries state this "
                "start cannot take (adaptive MLT?)", __FILE__, __LINE__);
    }
  }
  // problem/mlt_closure: frozen (default: the IC's F_MLT, times w(t)) or adaptive (see
  // star_ad_ above; w(t) caps it as an overall factor)
  {
    const std::string mc = pin->GetOrAddString("problem","mlt_closure","frozen");
    if (mc != "frozen" && mc != "adaptive" && mc != "pressure") {
      StarFatal("problem/mlt_closure must be frozen, adaptive or pressure",
                __FILE__, __LINE__);
    }
    star_ad_ = (mc == "adaptive" || mc == "pressure");
    star_adp_ = (mc == "pressure");
    if (star_mlt_) {
      recipe::Fix(pin, "problem", "mlt_src_time", "stage", "start");
      recipe::OldStored(pin, "problem", "mlt_src_time", "start", "stage");
    }
    const std::string tc = pin->GetOrAddString("problem","mlt_src_time","stage");
    if (tc != "start" && tc != "stage") {
      StarFatal("problem/mlt_src_time must be start|stage", __FILE__, __LINE__);
    }
    star_mtc_ = (tc == "stage");
  }
  if (star_ad_) {
    StarAdaptiveSetup(pin, pmy_mesh_, restart, star_rmp, pgen_rststate, col);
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
  star_zflux_ = pin->GetOrAddBoolean("problem","star_wall_zero_flux",true);
  star_wbwin_ = true;
  if (pin->DoesParameterExist("problem","star_wb_grav_window")) {
    star_wbwin_ = pin->GetBoolean("problem","star_wb_grav_window");
  }
  StarBcKeys(pin, pmy_mesh_, restart, col);
  // star_wall_closed: the inner wall face sees the exact mirror of the interior-side
  // state (hydro_fluxes.cpp, wall_closed_ix1): zero mass flux to round-off
  bool &wci = smhd ? pmbp->pmhd->wall_closed_ix1 : pmbp->phydro->wall_closed_ix1;
  wci = pin->GetOrAddBoolean("problem","star_wall_closed", !(star_binf_ || star_bzc_));
  if ((star_binf_ || star_bzc_) && wci) {
    StarFatal("problem/star_bc_inner = inflow|zerocontact needs star_wall_closed = false",
              __FILE__, __LINE__);
  }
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
  {StarOldDefault(pin, "star_sponge_form", "exp");
  const std::string sf = pin->GetOrAddString("problem","star_sponge_form",
                                  global_variable::restart_run ? "exp" : "lawson");
  if (sf != "exp" && sf != "lawson") {
    StarFatal("problem/star_sponge_form must be exp|lawson", __FILE__, __LINE__);
  }
  star_sp_law_ = (sf == "lawson");}
  star_rtop_ = rtop;
  user_srcs_func = StarGravity;
  hydro::fofc_trial_src = StarGravMom;
  if (star_zflux_) {
    user_hydro_flux_func = StarWallFlux;
    Kokkos::realloc(star_min_, pmbp->nmb_thispack, indcs.nx3 + 2*indcs.ng,
                    indcs.nx2 + 2*indcs.ng);
  }
  // fin51-r-fix: the per-cycle state of StarGravity joins the <time>/dt_retry
  // checkpoint (a retried cycle redoes the ramp weight / adaptive closure update exactly
  // as the straight cycle; esrc itself is in the m1 minimal list)
  dtretry::RegisterValue("star_mw", &star_mw_);
  dtretry::RegisterValue("star_ad_cyc", &star_ad_cyc_);
  dtretry::RegisterValue("star_ad_tl", &star_ad_tl_);
  dtretry::RegisterValue("star_ad_tout", &star_ad_tout_);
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
    star_atp_ = atp && !global_variable::restart_run && wbdyn && !star_pm_ && !star_rmp;
    if (star_atp_) user_icpost_func = StarIcPost;
  }
  // problem/star_ic_equil (StarIcEquil): needs star_ic_balance, ic_rad, the WB pair, a
  // fresh start; replaces star_ic_rad_atm_post
  if (star_eq_ && !restart && !star_rmp) {
    if (!star_bal_ || star_pm_ || !pvet->cln_steady || star_atp_)
        {
      StarFatal("problem/star_ic_equil = true needs star_ic_balance = true, star_gravity "
                "= wb, <rad_vet>/ic_rad != none (scheme = clean: steady_init = steady) "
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
    if (wic) StarFatal("problem/star_ic_equil does not combine with star_wind_ic",
                       __FILE__, __LINE__);
    star_eq_maxit_ = pin->GetOrAddInteger("problem","star_ic_equil_maxit",10);
    // star_ic_equil_last_march (default false = the last round only checks): the round
    // star_ic_equil_maxit still updates (march at the relaxed T, a_i = f_i/rho_i) and the
    // equilibrium stops there WITHOUT a further ic_rad relax: E, F, T are the relaxed
    // ones of that round, rho/a_ref/Phi_eff the march's (module deposit and WB faces
    // balanced at fixed E; the face luminosities then differ by the rho change)
    star_eq_last_ = pin->GetOrAddBoolean("problem","star_ic_equil_last_march",false);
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
  // star_drive.hpp: the inflow table, the live monopole gravity and the boundary ledgers
  {
    stardrive::SetupArgs da;
    if (pmbp->punit != nullptr) {
      const Real lu = pmbp->punit->length_cgs(), tu = pmbp->punit->time_cgs();
      da.gcode = units::Units::grav_constant_cgs*pmbp->punit->mass_cgs()*tu*tu/
                 (lu*lu*lu);
    }
    da.tk = star_tk;
    da.gm = star_gm_;
    da.fconst = star_fin_;
    da.binf = star_binf_;
    da.pointmass = star_pm_;
    da.bc_hse = star_bhse_;
    if (pin->DoesParameterExist("problem","star_bc_inner_table")) {
      DvceArray1D<Real> c2("star_drv_c", 2);
      auto crho = star_rho_, ceint = star_eint_;
      const Real rlo = star_rlo_, dr = star_dr_, rin = star_rin_;
      const int nf2 = star_nf_;
      par_for("star_drv_col", DevExeSpace(), 0, 0, KOKKOS_LAMBDA(const int n) {
        c2(0) = StarLogInterp(crho, rlo, dr, nf2, rin);
        c2(1) = StarLogInterp(ceint, rlo, dr, nf2, rin);
      });
      auto hc2 = Kokkos::create_mirror_view_and_copy(HostMemSpace(), c2);
      da.rho_rin = hc2(0);
      da.eint_rin = hc2(1);
      star_drv_d0_ = hc2(0);
      star_drv_e0_ = hc2(1);
    }
    stardrive::Setup(pin, pmy_mesh_, restart, da);
    if (stardrive::On()) {user_cycle_func = stardrive::Cycle;}
  }
  if (restart) {
    stardrive::RestartApply(pmy_mesh_);
    StarEosReinitFromT(pin, pmy_mesh_);
    StarStripBackground(pin, pmy_mesh_);
    return;
  }
  // a fresh start builds e with this run's EOS table already, so
  // eos_reinit_from_t has nothing to do; mark it done so that the restarts of this run
  // never fire it (see StarEosReinitFromT).  The state is unchanged.
  if (pin->DoesParameterExist("problem", "eos_reinit_from_t") &&
      pin->GetBoolean("problem", "eos_reinit_from_t")) {
    pin->SetBoolean("problem", "eos_reinit_from_t", false);
    pin->SetBoolean("problem", "eos_reinit_done", true);
  }
  if (star_rmp) {
    // no <rad_vet>/ic_rad (the state is an evolved one), then the arrays
    StarRemapLoad(pmy_mesh_, star_rmp_fn, star_rmp_data, star_rmp_n);
    if (smhd) StarSeedField(pin, pmy_mesh_);   // (the remapped gas: no field)
    return;
  }

  // ---- the initial state (active + ghost cells)
  // problem/star_seed_band = n2 (default) | old.
  // old = the seed exactly as the keys below name it (star_seed default 0 = no seed).  n2
  // = the radial band, the Y_lm l range and (star_seed default 1e-3) the amplitude come
  // from the convective growth rate of the initial column (StarN2Band);
  // star_seed_rlo/rhi, _ylm/_lmin/_lmax are then ignored, star_seed_rad/_rng are used as
  // named.  Fresh starts only (restarts and remaps returned above).
  const std::string sband = pin->GetOrAddString("problem","star_seed_band","n2");
  if (sband != "n2" && sband != "old") {
    StarFatal("star_seed_band must be n2 or old", __FILE__, __LINE__);
  }
  const bool sn2 = (sband == "n2");
  Real seed = pin->GetOrAddReal("problem","star_seed",sn2 ? 1.0e-3 : 0.0);
  if (hlin && seed != 0.0 &&
      pin->GetOrAddReal("problem",StarIcKey(pin,"star_ic_profile_amp"),0.05) != 0.0) {
    StarFatal("problem/star_ic_profile = true has its own perturbation: set star_seed or "
              "star_ic_profile_amp = 0", __FILE__, __LINE__);
  }
  const Real seedk = pin->GetOrAddReal("problem","star_seed_k",4.0);
  Real srlo = pin->GetOrAddReal("problem","star_seed_rlo",star_rin_);
  Real srhi = pin->GetOrAddReal("problem","star_seed_rhi",star_rint_);
  int n2lmin = 1, n2lmax = 1;
  if (sn2 && seed != 0.0) {
    const Real n2fr = pin->GetOrAddReal("problem","star_seed_n2_frac",0.3);
    const int n2nm = pin->GetOrAddInteger("problem","star_seed_n2_nmin",4);
    const int n2gp = pin->GetOrAddInteger("problem","star_seed_n2_gap",2);
    const Real n2pw = pin->GetOrAddReal("problem","star_seed_n2_ppw",8.0);
    if (!(n2fr > 0.0 && n2fr < 1.0) || n2nm < 1 || n2gp < 0 || !(n2pw >= 2.0)) {
      StarFatal("star_seed_n2_frac in (0,1), _nmin >= 1, _gap >= 0, _ppw >= 2",
                __FILE__, __LINE__);
    }
    if (hlin && !star_bal_) {   // the band of the profile's own cells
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
    }
    if (!StarN2Band(pmbp, eos, ar, star_tk, hcs, n2fr, n2nm, n2gp, n2pw, 64, srlo, srhi,
                    n2lmin, n2lmax)) {
      seed = 0.0;   // no unstable band: no seed (said in the log)
    }
  }
  // multi-mode seed (star_seed_nk > 0, default 0 = the single mode above): nk random
  // lateral modes sin(2 pi (k2 (theta - theta_a)/L_theta + k3 (phi - phi_a)/L_phi) + ph),
  // integer k2, k3 drawn uniformly in [star_seed_kmin, star_seed_kmax] (periodic in the
  // wedge), amplitudes normalised to sum a_n^2 = 1 (field rms 1/sqrt 2), under the radial
  // envelope sin(pi (r - rlo)/(rhi - rlo)); box_convection's vpert_var = eint recipe.
  // star_seed_rad = true scales E by (1 + d)^4 with eint by (1 + d): a TEMPERATURE seed
  // at fixed rho, gas and radiation in equilibrium (a gas-only eint seed in a radiation-
  // dominated layer is removed by the stiff exchange in the first step).
  const int snk = pin->GetOrAddInteger("problem","star_seed_nk",0);
  const bool srad = pin->GetOrAddBoolean("problem","star_seed_rad",false);
  const int skmin = pin->GetOrAddInteger("problem","star_seed_kmin",1);
  const int skmax = pin->GetOrAddInteger("problem","star_seed_kmax",2);
  const int srng = pin->GetOrAddInteger("problem","star_seed_rng",1234);
  // star_seed_signs = positive (default: k2, k3 >= 0, so every
  // wavefront tilts the same diagonal way) | random (an independent random sign for k2
  // and for k3 of each mode).  star_seed_kdist = box (default: k2, k3 independently
  // uniform in [kmin, kmax]) | shell (|k| = sqrt(k2^2 + k3^2) uniform in [kmin, kmax],
  // direction uniform, both rounded to integers, k = 0 rejected; with signs = positive
  // the direction is limited to the first quadrant).  Both extra draws come after
  // the per-mode draws, on the same RNG stream.
  const std::string ssign = pin->GetOrAddString("problem","star_seed_signs","positive");
  const std::string skdist = pin->GetOrAddString("problem","star_seed_kdist","box");
  if (ssign != "positive" && ssign != "random") {
    StarFatal("star_seed_signs must be positive or random", __FILE__, __LINE__);
  }
  if (skdist != "box" && skdist != "shell") {
    StarFatal("star_seed_kdist must be box or shell", __FILE__, __LINE__);
  }
  const bool srsign = (ssign == "random"), sshell = (skdist == "shell");
  if (snk > 0 && (skmin < 0 || skmax < skmin || !(srhi > srlo))) {
    StarFatal("need 0 <= star_seed_kmin <= star_seed_kmax and star_seed_rhi > "
              "star_seed_rlo", __FILE__, __LINE__);
  }
  if (snk > 0 && sshell && skmax < 1) {
    StarFatal("star_seed_kdist = shell needs star_seed_kmax >= 1", __FILE__, __LINE__);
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
    // opt-in wave-vector redraws (separate pass: the default path draws nothing here)
    if (sshell) {
      const Real amax = srsign ? 2.0*M_PI : 0.5*M_PI;
      for (int n=0; n<snk; ++n) {
        Real k2 = 0.0, k3 = 0.0;
        while (k2 == 0.0 && k3 == 0.0) {
          const Real kk = skmin + (skmax - skmin)*u01(rng);
          const Real an = amax*u01(rng);
          k2 = std::round(kk*std::cos(an));
          k3 = std::round(kk*std::sin(an));
        }
        smd.h_view(n,0) = k2;
        smd.h_view(n,1) = k3;
      }
    } else if (srsign) {
      for (int n=0; n<snk; ++n) {
        if (u01(rng) < 0.5) smd.h_view(n,0) = -smd.h_view(n,0);
        if (u01(rng) < 0.5) smd.h_view(n,1) = -smd.h_view(n,1);
      }
    }
    if (snk > 0 && global_variable::my_rank == 0) {
      std::cout << "star_vet: seed " << snk << " modes, amplitude " << seed
                << (srad ? " (temperature: eint and E)" : " (eint)") << ", k in ["
                << skmin << "," << skmax << "], signs " << ssign << ", kdist "
                << skdist << ", r " << srlo << " .. " << srhi << std::endl;
      for (int n=0; n<snk; ++n) {
        std::cout << "  seed mode " << n << ": k2 " << smd.h_view(n,0) << " k3 "
                  << smd.h_view(n,1) << " a " << smd.h_view(n,2) << std::endl;
      }
    }
  }
  smd.modify_host();
  smd.sync_device();
  auto smd_d = smd.d_view;
  // problem/star_seed_ylm = true replaces the lateral modes by a random combination of
  // REAL spherical harmonics Y_lm(theta, phi) in the GLOBAL polar angles of the cell
  // centre (cubed sphere and spherical polar alike), l in [star_seed_lmin,
  // star_seed_lmax], every m = -l..l, each coefficient Gaussian (own mt19937 stream
  // seeded by star_seed_rng), normalised so the lateral field has rms 1/sqrt 2 over the
  // full sphere (the multi-mode convention), under the same radial envelope.  Smooth at
  // the poles (no taper) and with no preferred azimuthal period: the 90-degree wedge
  // periods of the modes above are exactly 4-fold symmetric in phi, which is the cubed
  // sphere's own panel symmetry. (star_seed_band = n2 forces Y_lm with its own l range)
  const bool sylm = sn2 || (pin->DoesParameterExist("problem","star_seed_ylm") &&
                            pin->GetBoolean("problem","star_seed_ylm"));
  // (n2: an explicit star_seed_lmin / star_seed_lmax in the deck overrides the l window)
  const int slmin = sylm ? pin->GetOrAddInteger("problem","star_seed_lmin",
                                                sn2 ? n2lmin : 1) : 0;
  const int slmax = sylm ? pin->GetOrAddInteger("problem","star_seed_lmax",
                                                sn2 ? n2lmax : 8) : 0;
  if (sylm && (slmin < 1 || slmax < slmin || slmax > 64 || !(srhi > srlo))) {
    StarFatal("star_seed_ylm needs 1 <= star_seed_lmin <= star_seed_lmax <= 64 and "
              "star_seed_rhi > star_seed_rlo", __FILE__, __LINE__);
  }
  const int nylm = sylm ? (slmax + 1)*(slmax + 1) : 1;
  DualArray1D<Real> sylc("star_seed_ylm", nylm);   // index l*l + l + m: c_lm N_lm
  for (int q = 0; q < nylm; ++q) {sylc.h_view(q) = 0.0;}
  if (sylm) {
    std::mt19937 rngy(static_cast<unsigned>(srng) + 0x9e37u);
    std::normal_distribution<double> g01(0.0, 1.0);
    double ss = 0.0;
    for (int l = slmin; l <= slmax; ++l) {
      for (int mm = -l; mm <= l; ++mm) {
        const double a = g01(rngy);
        sylc.h_view(l*l + l + mm) = a;
        ss += a*a;
      }
    }
    // orthonormal real Y (int Y^2 dOmega = 1): <field^2> = sum c^2/(4 pi) = 1/2
    const double cn = std::sqrt(2.0*M_PI/ss);
    for (int l = slmin; l <= slmax; ++l) {
      for (int mm = -l; mm <= l; ++mm) {
        const int am = std::abs(mm);
        const double lnf = std::lgamma(l - am + 1.0) - std::lgamma(l + am + 1.0);
        double nlm = std::sqrt((2.0*l + 1.0)/(4.0*M_PI)*std::exp(lnf));
        if (mm != 0) {nlm *= std::sqrt(2.0);}
        sylc.h_view(l*l + l + mm) *= cn*nlm;
      }
    }
    if (global_variable::my_rank == 0) {
      std::cout << "star_vet: seed = real spherical harmonics l " << slmin << ".."
          << slmax
                << " (" << (slmax + 1)*(slmax + 1) - slmin*slmin << " terms, all m), "
                << "amplitude " << seed
                << (srad ? " (temperature: eint and E)" : " (eint)")
                << ", r " << srlo << " .. " << srhi << ", rng " << srng << std::endl;
    }
  }
  sylc.modify_host();
  sylc.sync_device();
  auto sylc_d = sylc.d_view;
  // on the cubed sphere the modes are laid down in the GLOBAL polar angles of
  // the cell centre, with the 90 x 90 degree wedge's periods (theta_a = pi/4, L_theta =
  // L_phi = pi/2: the same k2, k3 give the same wavelengths as on the production wedge;
  // phi-periodic over 2 pi since 4 k3 is an integer), tapered by sin(theta) so the seed
  // is continuous at the poles (two panel centres)
  const Real x2a = hcs ? (0.25*M_PI) : pmy_mesh_->mesh_size.x2min;
  const Real x3a = hcs ? 0.0 : pmy_mesh_->mesh_size.x3min;
  const Real lth = hcs ? (0.5*M_PI) : (pmy_mesh_->mesh_size.x2max - x2a);
  const Real lph = hcs ? (0.5*M_PI) : (pmy_mesh_->mesh_size.x3max - x3a);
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
  DvceArray1D<Real> cwv("star_wv", wic ? nf : 1);
  if (wic) {
    auto hw = Kokkos::create_mirror_view(cwv);
    for (int n=0; n<nf; ++n) hw(n) = col.hV[n];
    Kokkos::deep_copy(cwv, hw);
  }
  // (star_ic_equil, star_ic_profile): the seed factor is stored and applied after the
  // equilibrium, or to the profile's gas (spr)
  const bool sdef = (star_eq_ || hlin) && (seed != 0.0), spr = sdef && !star_eq_;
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
    const Real d = bal ? cbd(g) : StarLogInterp(crho, rlo, dr, nf, r);
    Real e = bal ? cbe(g) : StarLogInterp(ceint, rlo, dr, nf, r);
    // seed (default off): one smooth lateral mode in eint, wave number star_seed_k
    Real er = StarLogInterp(cE, rlo, dr, nf, r);
    if (seed != 0.0 && r >= srlo && r <= srhi) {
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
        // associated Legendre functions by the stable upward recurrence in l (no
        // Condon-Shortley phase: the coefficients are random)
        const Real x = cos(th2), sth = sin(th2);
        Real amp = 0.0, pmm = 1.0;
        for (int mm = 0; mm <= slmax; ++mm) {
          if (mm > 0) {pmm *= (2.0*mm - 1.0)*sth;}
          const Real cm = cos(mm*ph3), sm = sin(mm*ph3);
          Real pl2 = 0.0, pl1 = pmm;   // P_{l-2}, P_{l-1}; start at l = mm
          for (int l = mm; l <= slmax; ++l) {
            Real pl;
            if (l == mm) {
              pl = pmm;
            } else if (l == mm + 1) {
              pl = x*(2.0*mm + 1.0)*pmm;
            } else {
              pl = (x*(2.0*l - 1.0)*pl1 - (l + mm - 1.0)*pl2)/(l - mm);
            }
            if (l > mm) {pl2 = pl1; pl1 = pl;}
            if (l >= slmin) {
              const Real cp = sylc_d(l*l + l + mm);
              amp += (mm == 0) ? cp*pl : pl*(cp*cm + sylc_d(l*l + l - mm)*sm);
            }
          }
        }
        fac = 1.0 + seed*sin(M_PI*(r - srlo)/(srhi - srlo))*amp;
      } else if (snk > 0) {
        Real amp = 0.0;
        for (int n=0; n<snk; ++n) {
          amp += smd_d(n,2)*sin(2.0*M_PI*(smd_d(n,0)*(th2 - x2a)/lth
                                          + smd_d(n,1)*(ph3 - x3a)/lph)
                                + smd_d(n,3));
        }
        if (hcs) {amp *= tap;}
        fac = 1.0 + seed*sin(M_PI*(r - srlo)/(srhi - srlo))*amp;
      } else {
        fac = 1.0 + seed*sin(2.0*M_PI*seedk*(th2 - x2a)/lth + 0.3)
                        *sin(2.0*M_PI*seedk*(ph3 - x3a)/lph + 1.1);
        if (hcs) {fac = 1.0 + (fac - 1.0)*tap;}
      }
      if (sdef) {
        sfc(m,k,j,i) = fac;
      } else {
        e *= fac;
        if (srad) er *= SQR(SQR(fac));
      }
    }
    const Real vr = wic ? StarLinInterp(cwv, rlo, dr, nf, r) : 0.0;
    uh(m,IDN,k,j,i) = d;
    uh(m,IM1,k,j,i) = d*vr;
    uh(m,IM2,k,j,i) = 0.0;
    uh(m,IM3,k,j,i) = 0.0;
    if (gmc) {
      uh(m,IEN,k,j,i) = e + d*StarLinInterp(pgc, rlo, dr, nf, r);
    } else {
      uh(m,IEN,k,j,i) = e + d*gm*(1.0/rin - 1.0/r);
    }
    if (wic) uh(m,IEN,k,j,i) += 0.5*d*vr*vr;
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
  if (!hlin) {
    if (smhd) StarSeedField(pin, pmy_mesh_);
    return;
  }

  // ---- problem/star_ic_profile = true.  The initial state of the BSG reference
  // Athena++ pgen bsg_star.cpp (ProblemGenerator), in cgs (star_ic_profile_file = its
  // MESA_profile_combined profile: r T rho M kappa F_r per line, cgs, ascending r; that
  // code reads the same table in code units, a pure rescaling):
  //  * r <= rmax (the file's last r): rho, T, F_r LINEAR in r between the bracketing rows
  //    (its lleft/lright search and formula, verbatim);
  //  * r > rmax: T = T(rmax), rho = max(rho_rmax exp(-g (r - rmax)/(P/rho)), dfloor),
  //    F_r = 0, with g = G M_rmax/rmax^2 (r/rmax)^2 EXACTLY as that code (the factor
  //    grows outward; the paper's "local gravity" would be (rmax/r)^2: reproduced, not
  //    fixed), P/rho = this EOS's code temperature T/T_unit (gas pressure only);
  //  * gas energy from the UNPERTURBED rho and T (its IEN = rho T/(gamma - 1)), E = a
  // T^4, F1 = F_r (its two-zone intensities have exactly these moments), F2 = F3 = 0, v =
  // 0; * the perturbation rho *= 1 + amp (U - 0.5) where the unperturbed rho > rho_thr,
  //    U uniform per cell from StarCellUniform(global cell index) (there: srand(gid),
  //    rand()): isobaric (P, E unchanged).  The potential energy of etotgrav uses the
  // perturbed rho. * the comoving x1 face fluxes f0x1 = the profile's F_r at the faces.
  // Fresh starts only (a restart returned above).  The ghost cells are filled the same
  // way and then overwritten by the (unchanged) boundary conditions.
  {
    if (hcs || wic) {
      StarFatal("problem/star_ic_profile needs the spherical-polar wedge and no "
                "star_wind_ic", __FILE__, __LINE__);
    }
    if (pmbp->punit != nullptr && (std::fabs(pmbp->punit->length_cgs() - 1.0) > 1.0e-12
        || std::fabs(pmbp->punit->density_cgs() - 1.0) > 1.0e-12)) {
      StarFatal("problem/star_ic_profile needs <units> length_cgs = mass_cgs = 1 (cgs r, "
                "rho)", __FILE__, __LINE__);
    }
    const Real lamp = pin->GetOrAddReal("problem",StarIcKey(pin,"star_ic_profile_amp"),
                                        0.05);
    // the reference threshold rho > 0.01 in ITS code units: rho_thr [cgs] = 0.01
    // rho_unit (of its input file, not supplied).  No default: the run states its
    // assumption.
    const Real lthr = pin->GetReal("problem",StarIcKey(pin,"star_ic_profile_rho_thr"));
    const int lrng = pin->GetOrAddInteger("problem",StarIcKey(pin,"star_ic_profile_rng"),
                                         0);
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
      const LogicalLocation &ll = pmy_mesh_->lloc_eachmb[pmbp->gids + m];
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
    const std::int64_t gn1 = pmy_mesh_->mesh_indcs.nx1 + 2*ng;
    const std::int64_t gn2 = pmy_mesh_->mesh_indcs.nx2 + 2*ng;
    const std::uint64_t useed = static_cast<std::uint64_t>(lrng);
    const bool m3 = (indcs.nx3 > 1), m2 = (indcs.nx2 > 1);
    // problem/star_ic_profile_seed_group = true: one deviate per hydro merge_lat group,
    // so a merged 128^2 shell has the seed of the real coarse cells (same amp and rms)
    // instead of the average of 4 fine deviates.
    DualArray2D<int> lfg("star_lin_fg", nm, nc1);
    {
      std::vector<Real> mrc;
      std::vector<int> mfs;
      const std::string ksg = StarIcKey(pin,"star_ic_profile_seed_group");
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
  if (smhd) StarSeedField(pin, pmy_mesh_);
  return;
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
  // restart files), except when a problem/mlt_closure_dout profile is due (diagnostic
  // cadence kept: the update runs and writes its lines)
  if (ad) {
    star_ad_cyc_ = pm->ncycle;
    const bool off = (star_mrs_ >= 0.0 && wc == 0.0 && star_mw_ == 0.0);
    const bool dout = (star_ad_dout_ > 0.0 && pm->time >= star_ad_tout_);
    if (!off || dout) StarAdaptiveUpdate(pm);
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
      DvceArray1D<Real> scnt("star_stw_cnt", 3);
      par_for("star_grav_fws_x", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
      KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
        const Real w = bdt*w0(m,IDN,k,j,i)*aref(m,k,j,i)*w0(m,IVX,k,j,i);
        Real sg = 0.0;
        if (stw) {
          const Real ei = fmax(w0(m,IEN,k,j,i), 1.0e-300);
          sg = 1.0 - exp(-dtm*cl*opc(m,radvet::VET_OP_P,k,j,i)*
                         (1.0 + 4.0*fmax(ur(m,radvet::VET_E,k,j,i), 0.0)/ei));
          if (w > 0.0 && sg*w > 0.5*ei) {
            sg = 0.5*ei/w;
            Kokkos::atomic_add(&scnt(0), 1.0);
          }
          if (stv && w != 0.0) {
            Kokkos::atomic_add(&scnt(1), 1.0);
            if (sg < 0.99) Kokkos::atomic_add(&scnt(2), 1.0);
          }
        }
        u0(m,IEN,k,j,i) += (1.0 - sg)*w;
        wacc(m,k,j,i) = OldPart(g0, wacc(m,k,j,i)) + (1.0 - sg)*w;
      });
      if (stw) {
        auto hc = Kokkos::create_mirror_view_and_copy(HostMemSpace(), scnt);
        Real c3[3] = {hc(0), hc(1), hc(2)};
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
  if (p_ledger::on && !star_pm_) {
    // (p_ledger: the pressure form's face term at a physical x1 face, A (p - pl) inner,
    // A (pr - p) outer, the gas's momentum through it: hflx, as the WB perturbation's)
    const bool win = star_wbwin_;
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
      if (win && ((wrm > 0.0 && x1vb(m,i) > wrm) || pwcb(m,k,j,i) > wpm)) {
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
  if (hdrv) {stardrive::StageLedger(pm, bdt, star_binf_, star_zflux_, de);}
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
  // star_sponge_form = lawson: this stage's abscissa c (c_s = gam0_s c_{s-1} + beta_s)
  // from the integrator's weights (found by beta_s dt = bdt): u0 = fa (u0 - g1 u^n) +
  // fb g1 u^n, fa = exp(-ca rate w), fb = exp(-cb rate w)
  const bool law = star_sp_law_;
  Real ca = bdt, cb = bdt, g1 = 0.0;
  if (law) {
    Real c = 0.0, cp = 0.0;
    int s = -1;
    for (int q = 0; q < pvet->fref_hnst && s < 0; ++q) {
      cp = c;
      c = pvet->fref_hgam0[q]*c + pvet->fref_hbeta[q];
      if (std::abs(bdt - pvet->fref_hbeta[q]*pm->dt) <= 1.0e-12*bdt) s = q;
    }
    if (s < 0) StarFatal("problem/star_sponge_form = lawson: no rk1/rk2/rk3 stage has "
                         "this beta dt", __FILE__, __LINE__);
    ca = (c - cp)*pm->dt;
    cb = c*pm->dt;
    g1 = 1.0 - pvet->fref_hgam0[s];
  }
  // (p_ledger: two passes, the low-density branch, a velocity clamp, its own: flr_sp)
  const int nsp = p_ledger::on ? 2 : 1;
  if (star_sp_rad_) {
    for (int sp = 0; sp < nsp; ++sp) {
    par_for("star_sponge_r", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const Real r = x1v(m,i);
      const bool low = ((law ? u1(m,IDN,k,j,i) : u0(m,IDN,k,j,i)) < spd);
      if ((r <= r0 && !low) || (nsp == 2 && low != (sp == 1))) return;
      const Real w = low ? 1.0 : SQR((r - r0)/(rt - r0));
      const Real f = exp(-ca*rate*w);
      const Real ke1 = 0.5*SQR(u0(m,IM1,k,j,i))/u0(m,IDN,k,j,i);
      if (law) {
        u0(m,IM1,k,j,i) = f*u0(m,IM1,k,j,i) + (exp(-cb*rate*w) - f)*g1*u1(m,IM1,k,j,i);
        u0(m,IEN,k,j,i) -= ke1 - 0.5*SQR(u0(m,IM1,k,j,i))/u0(m,IDN,k,j,i);
        return;
      }
      u0(m,IM1,k,j,i) *= f;
      u0(m,IEN,k,j,i) -= (1.0 - f*f)*ke1;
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
    const bool low = ((law ? u1(m,IDN,k,j,i) : u0(m,IDN,k,j,i)) < spd);
    if ((r <= r0 && !low) || (nsp == 2 && low != (sp == 1))) return;
    const Real w = low ? 1.0 : SQR((r - r0)/(rt - r0));
    const Real f = exp(-ca*rate*w);
    const Real d = u0(m,IDN,k,j,i);
    const Real ke0 = hcsg ? StarKeCs(u0(m,IM1,k,j,i), u0(m,IM2,k,j,i), u0(m,IM3,k,j,i), d,
                                     hccl(m,k,j))
                          : 0.5*(SQR(u0(m,IM1,k,j,i)) + SQR(u0(m,IM2,k,j,i))
                          + SQR(u0(m,IM3,k,j,i)))/d;
    if (law) {
      const Real fu = (exp(-cb*rate*w) - f)*g1;
      const Real m1 = f*u0(m,IM1,k,j,i) + fu*u1(m,IM1,k,j,i);
      const Real m2 = f*u0(m,IM2,k,j,i) + fu*u1(m,IM2,k,j,i);
      const Real m3 = f*u0(m,IM3,k,j,i) + fu*u1(m,IM3,k,j,i);
      u0(m,IM1,k,j,i) = m1;
      u0(m,IM2,k,j,i) = m2;
      u0(m,IM3,k,j,i) = m3;
      u0(m,IEN,k,j,i) -= ke0 - (hcsg ? StarKeCs(m1, m2, m3, d, hccl(m,k,j))
                                     : 0.5*(SQR(m1) + SQR(m2) + SQR(m3))/d);
      return;
    }
    u0(m,IM1,k,j,i) *= f;
    u0(m,IM2,k,j,i) *= f;
    u0(m,IM3,k,j,i) *= f;
    u0(m,IEN,k,j,i) -= (1.0 - f*f)*ke0;
  });
  p_ledger::Mark(pm, sp ? "sponge_low" : "sponge");
  }
}

//----------------------------------------------------------------------------------------
//! \fn void StarGravMom()
//! \brief StarGravity's momentum source (the point mass, or the x1 WB pressure form) on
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
  if (star_pm_) {
    // star_gravity = pointmass: the Athena++ point-mass source
    // (srcterms PointMass): d(rho v_r) = -dt rho GM coord_src1/x1v, coord_src1 =
    // (r_+^2 - r_-^2)/2 / ((r_+^3 - r_-^3)/3).  The energy needs no source: etotgrav
    // carries rho Phi in the total energy and its flux.
    auto &x1vg = pmbp->pcoord->x1v;
    auto &x1fg = pmbp->pcoord->xx1f;
    const Real gmp = star_gm_;
    par_for("star_grav_pm", DevExeSpace(), 0, nmb1, kl, ku, jl, ju, il, iu,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const Real rm = x1fg(m,i), rp = x1fg(m,i+1);
      const Real src1 = 1.5*(rp*rp - rm*rm)/(rp*rp*rp - rm*rm*rm);
      u(m,IM1,k,j,i) -= bdt*w0(m,IDN,k,j,i)*gmp*src1/x1vg(m,i);
    });
    return;
  }
  // outside the fluid's WB window (star_wb_grav_window: x1v > wb_rmax > 0 or phicc_wb >
  // wb_phimax, the cells whose x1 reconstruction is plain) the cached hydrostatic walk
  // describes no supported atmosphere (H << dr above a star): its face pressures fall by
  // orders of magnitude across the cell and the pressure form over-pulls the gas.  There,
  // and wherever wb_guard flattened the walk (WBFlat), the face pressures are walked at
  // the CELL density, pl = p + d (Phi_c - Phi_l), pr = p - d (Phi_r - Phi_c): the plain
  // -rho dPhi_wb/dr in the same face form and on the same effective potential (the a_ref
  // split and the energy flux are untouched)
  const bool win = star_wbwin_;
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
    if ((win && ((wrmax > 0.0 && x1v(m,i) > wrmax) || pwc(m,k,j,i) > wphmax)) ||
        WBFlat(d1, pl, d2, pr, d3)) {
      pl = p + d*(pwc(m,k,j,i) - pwf(m,k,j,i));
      pr = p - d*(pwf(m,k,j,i+1) - pwc(m,k,j,i));
    }
    u(m,IM1,k,j,i) += bdt*(area1(m,k,j,i+1)*(pr - p) + area1(m,k,j,i)*(p - pl))
                       /volume(m,k,j,i);
  });
}

}  // namespace star
