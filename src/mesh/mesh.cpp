//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file mesh.cpp
// \brief implementation of constructor and functions in Mesh class

#include <algorithm>
#include <cinttypes>
#include <cstdlib>
#include <cmath>
#include <iostream>
#include <limits>
#include <cstdio> // fclose
#include <sstream>
#include <string> // string
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"
#include "mesh.hpp"
#include "mesh_layers.hpp"
#include "utils/repro_sum.hpp"
#include "coordinates/cell_locations.hpp"
#include "refinement_criteria.hpp"
#include "hydro/hydro.hpp"
#include "mhd/mhd.hpp"
#include "z4c/z4c.hpp"
#include "diffusion/viscosity.hpp"
#include "diffusion/resistivity.hpp"
#include "diffusion/conduction.hpp"
#include "radiation/radiation.hpp"
#include "rad_vet/rad_vet.hpp"
#include "particles/particles.hpp"
#include "srcterms/srcterms.hpp"
#include "outputs/io_wrapper.hpp"
#include "utils/recipe.hpp"

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

// <time>/dt_collapse_med = F > 0 (read only when named; default 0 = off):
// the `### dt COLLAPSE` report also fires when dt < (median of the last 100 dt) / F, once
// per episode (re-armed when dt is back above median / 2). The 4x-per-step test misses a
// slide of a few x per step (10.8 -> 0.15 s in ~10 steps, silent).
namespace {
Real dt_collapse_med = 0.0;
std::vector<Real> dt_hist_;
int dt_hist_n_ = 0;
bool dt_med_latch_ = false;
}  // namespace
void SetDtCollapseMed(Real f) {dt_collapse_med = f;}

namespace {
//----------------------------------------------------------------------------------------
//! \fn CSSrcTermOn / CSConstAccelOffRadial
//! Helpers for the cubed-sphere support gate below. Source-term switches are read with
//! GetOrAddBoolean, so they are legitimately PRESENT AND FALSE in an input that spells
//! out what it is not using; testing DoesParameterExist alone would refuse such a run.
//! Test the VALUE, and only for the blocks SrcTerms is actually constructed with.

bool CSSrcTermOn(ParameterInput *pin, const std::string &name) {
  for (const char *blk : {"hydro_srcterms", "mhd_srcterms"}) {
    if (pin->DoesParameterExist(blk, name) && pin->GetBoolean(blk, name)) return true;
  }
  return false;
}

//! Constant acceleration is only supported along x1, which is RADIAL. Directions 2 and
//! 3 are panel-tangential. An input naming a direction it never enables is not an error.

bool CSConstAccelOffRadial(ParameterInput *pin, const std::string &blk) {
  if (!(pin->DoesParameterExist(blk, "const_accel") &&
        pin->GetBoolean(blk, "const_accel"))) return false;
  return (pin->DoesParameterExist(blk, "const_accel_dir") &&
          pin->GetInteger(blk, "const_accel_dir") != 1);
}

//! the q in [lo, hi] with f(q) = t, f increasing: bisection on log q (the ratio of the
//! geometric radial heads)

template <typename F>
Real LogBisect(const F &f, const Real t, Real lo, Real hi) {
  for (int it = 0; it < 200; ++it) {
    const Real q = std::sqrt(lo*hi);
    if (f(q) > t) {
      hi = q;
    } else {
      lo = q;
    }
  }
  return std::sqrt(lo*hi);
}

}  // namespace

// <mesh>/cs_vertex_cc_perturb diagnostic (read by bvals_cc.cpp): the cell-centred
// cube-vertex corner block is multiplied by (1 + cc_perturb); 0 unless named
namespace cs_vertex_diag { Real cc_perturb = 0.0; }

//----------------------------------------------------------------------------------------
//! Mesh constructor:
//! initializes some mesh variables using parameters in input file.
//! The MeshBlockPack, MeshRefinement, and ShearingBox objects are constructed in
//! BuildTreeFromScratch or BuildTreeFromRestart
//! The MeshBlockTree and ProblemGenerator objects are constructed in main.
//! This is so that they can store a pointer to the Mesh which can be reliably referenced
//! only after the Mesh constructor has finished.

Mesh::Mesh(ParameterInput *pin) :
  one_d(false),
  two_d(false),
  three_d(false),
  multi_d(false),
  strictly_periodic(true),
  use_cubed_sphere(false),
  use_spherical_polar(false),
  use_grid_stretch_r(false),
  use_grid_stretch_r_poly(false),
  use_grid_stretch_theta(false),
  use_theta_plateau(false),
  npanels(1),
  nmb_packs_thisrank(1),
  nprtcl_thisrank(0),
  nprtcl_total(0),
  dtold(0.) {
  // Set physical size and number of cells in mesh (root level)
  mesh_size.x1min = pin->GetReal("mesh", "x1min");
  mesh_size.x1max = pin->GetReal("mesh", "x1max");
  mesh_size.x2min = pin->GetReal("mesh", "x2min");
  mesh_size.x2max = pin->GetReal("mesh", "x2max");
  mesh_size.x3min = pin->GetReal("mesh", "x3min");
  mesh_size.x3max = pin->GetReal("mesh", "x3max");

  mesh_indcs.ng  = pin->GetOrAddReal("mesh", "nghost", 2);
  mesh_indcs.nx1 = pin->GetInteger("mesh", "nx1");
  mesh_indcs.nx2 = pin->GetInteger("mesh", "nx2");
  mesh_indcs.nx3 = pin->GetInteger("mesh", "nx3");

  // define some useful flags that indicate 1D/2D/3D calculations
  if (mesh_indcs.nx3 > 1) {
    three_d = true;
    multi_d = true;
  } else if (mesh_indcs.nx2 > 1) {
    two_d = true;
    multi_d = true;
  } else {
    one_d = true;
  }

  use_cubed_sphere = pin->GetOrAddBoolean("mesh", "use_cubed_sphere", false);
  // <mesh>/cs_seam_fc_nolimit: the face-centred along-seam resample (bvals_fc.cpp,
  // seamval) clamps its quadratic to the stencil's node range where the three nodes are
  // monotone. On smooth data the quadratic can legitimately leave that range by O(h^2);
  // the clamp then puts an O(h^2) error into one ghost face, which the resistive curl
  // turns into an O(h) edge-current spike at the cube vertices. true drops the clamp for
  // the field halo only (the cell-centred resample is untouched). Fresh-start default
  // true on cubed-sphere MHD (recipe::NewDefaults, recorded for restarts); a restart
  // whose input lacks the key keeps the clamp and is not given the key.
  if (use_cubed_sphere && pin->DoesBlockExist("mhd") &&
      !pin->DoesParameterExist("mesh", "cs_seam_fc_nolimit")) {
    if (recipe::NewDefaults(pin)) {
      pin->GetOrAddBoolean("mesh", "cs_seam_fc_nolimit", true);
      recipe::Log("<mesh>/cs_seam_fc_nolimit = true (default on a fresh cs MHD start)");
    } else {
      recipe::Log("<mesh>/cs_seam_fc_nolimit = false (" + std::string(
          "restart input has no key") + ": the old default, key not added)");
    }
  }
  // <mesh>/layout_invariant: results independent
  // of the MeshBlock layout and the rank count. true: every global / shell SUM that feeds
  // the state (VET Krylov dot products, coarse-space band sums, vet_gd / ic_rad shell
  // sums, problem-generator IC shell sums) uses the order-independent exact accumulator
  // utils/repro_sum.hpp, and the spherical-polar theta and phi coordinates are computed
  // from the GLOBAL cell index (<mesh>/sp_phi_global follows it unless named). Default
  // true on a fresh start and on a restart whose input lacks the key (recorded);
  // <mesh>/layout_invariant_mode = tile (default) | exact:
  // tile = every sum per N x N lateral tile (<mesh>/layout_tile N) in a fixed order, only
  // the per-tile partials summed exactly (repro::block_mode; +~0 % cost), the mg on the
  // tiles; exact = every cell term deposited exactly (+8 % per cycle on HG). Both are
  // rank-count invariant, tile also for every layout of whole tiles; they differ from
  // each other at round-off. Recorded for restarts. block (older files): tile with the
  // MeshBlock as the tile.
  // A RESTART of an SMR/AMR mesh keeps false (the sp vet_gd global geometry is
  // single-level only and would be fatal).
  if (!pin->DoesParameterExist("mesh", "layout_invariant")) {
    const bool rml = global_variable::restart_run &&
        pin->DoesParameterExist("mesh_refinement", "refinement") &&
        pin->GetString("mesh_refinement", "refinement") != "none";
    if (!rml) {
      pin->GetOrAddBoolean("mesh", "layout_invariant", true);
      recipe::Log("<mesh>/layout_invariant = true (default; fresh, restart)");
    } else {
      recipe::Log("<mesh>/layout_invariant = false (restart of an SMR/AMR mesh: the old "
                  "block-ordered sums, key not added)");
    }
  }
  layout_invariant = pin->DoesParameterExist("mesh", "layout_invariant") &&
                     pin->GetBoolean("mesh", "layout_invariant");
  bool lay_blk = false;   // (block: the MeshBlock is the tile, below)
  if (layout_invariant) {
    std::string lim = pin->GetOrAddString("mesh", "layout_invariant_mode", "tile");
    if (lim == "block") {
      lim = "tile";
      lay_blk = true;
      pin->SetString("mesh", "layout_invariant_mode", lim);
      recipe::Log("<mesh>/layout_invariant_mode = block read as tile (the same sums)");
    }
    if (lim != "exact" && lim != "tile") {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "<mesh>/layout_invariant_mode = '" << lim
                << "' is not a choice (block | exact | tile)" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    repro::block_mode = (lim != "exact");
    repro::hist_exact = true;
  }
  cs_seam_fc_nolimit = use_cubed_sphere &&
                       pin->DoesParameterExist("mesh", "cs_seam_fc_nolimit") &&
                       pin->GetBoolean("mesh", "cs_seam_fc_nolimit");
  // <mesh>/cs_seam_fc_order = 2 | 3: 3 makes the cubed-sphere seam ghost face fields
  // third-order face averages over the receiving chart's ghost faces (bvals_fc.cpp
  // FCSeamPack::srcval3, weights in bvals/cs_seam_fc3.hpp), so every per-panel stencil
  // that reads them (resistive / ambipolar curl at seam edges, Joule heating, bcc beside
  // the seam) is second order there. Same-level cubed sphere only. Fresh-start default
  // 3 on resistive cubed-sphere MHD (<mhd>/ohmic_resistivity named, or <mhd>/ambipolar
  // not none; recorded for restarts) when the key is not named; otherwise 2.
  if (use_cubed_sphere && pin->DoesBlockExist("mhd") &&
      !pin->DoesParameterExist("mesh", "cs_seam_fc_order") &&
      (pin->DoesParameterExist("mhd", "ohmic_resistivity") ||
       (pin->DoesParameterExist("mhd", "ambipolar") &&
        pin->GetString("mhd", "ambipolar") != "none")) &&
      !(pin->DoesParameterExist("mesh_refinement", "refinement") &&
        pin->GetString("mesh_refinement", "refinement") != "none")) {
    if (recipe::NewDefaults(pin)) {
      pin->GetOrAddInteger("mesh", "cs_seam_fc_order", 3);
      recipe::Log("<mesh>/cs_seam_fc_order = 3 "
                  "(default on a fresh resistive cs MHD start)");
    } else {
      recipe::Log("<mesh>/cs_seam_fc_order = 2 (" + std::string(
          "restart input has no key") + ": the old default)");
    }
  }
  if (use_cubed_sphere && pin->DoesParameterExist("mesh", "cs_seam_fc_order")) {
    cs_seam_fc_order = pin->GetInteger("mesh", "cs_seam_fc_order");
    if (cs_seam_fc_order != 2 && cs_seam_fc_order != 3) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "<mesh>/cs_seam_fc_order must be 2 or 3" << std::endl;
      std::exit(EXIT_FAILURE);
    }
  }
  // <mesh>/cs_vertex_fill_cc (default false): the cube-vertex corner fill of
  // cs_vertex_fill for cell-centred data (otherwise one-sided extrapolation in
  // FillPanelCornersCC)
  cs_vertex_fill_cc = use_cubed_sphere &&
                      pin->GetOrAddBoolean("mesh", "cs_vertex_fill_cc", false);
  // <mesh>/cs_vertex_3cell: at the 8 cube vertices only three panels meet, so the ng x ng
  // ghost block beyond a block corner has no physical counterpart; operators that would
  // read it use a 3-cell / one-sided rule instead. Default true on a fresh cubed-sphere
  // start, false on a restart whose input lacks the key.
  if (use_cubed_sphere) {
    if (pin->DoesParameterExist("mesh", "cs_vertex_3cell")) {
      cs_vertex_3cell = pin->GetBoolean("mesh", "cs_vertex_3cell");
    } else if (!global_variable::restart_run) {
      cs_vertex_3cell = pin->GetOrAddBoolean("mesh", "cs_vertex_3cell", true);
      recipe::Log("<mesh>/cs_vertex_3cell = true "
                  "(default on a fresh cubed-sphere start)");
    } else {
      recipe::Log("<mesh>/cs_vertex_3cell = false (" + std::string(
          "restart input has no key") + ": the old corner-block reads, key not added)");
    }
  }
  // <mesh>/cs_vertex_cc_perturb (diagnostic, read only when named): multiplies the
  // cell-centred cube-vertex corner block by (1 + value)
  if (use_cubed_sphere && pin->DoesParameterExist("mesh", "cs_vertex_cc_perturb")) {
    cs_vertex_diag::cc_perturb = pin->GetReal("mesh", "cs_vertex_cc_perturb");
  }
  // cubed-sphere seams: one Riemann problem per seam face from the two panels' own
  // reconstructions (Hydro::CsSeamFaceStates), the two results averaged so the seam is
  // exactly conservative (setups the shared states do not cover fall back to the plain
  // average of the two outward fluxes); the fluid conserved state in the seam halo is
  // resampled along the seam from the two bracketing donor cells with non-negative
  // weights (a convex combination of admissible states).
  // <mesh>/cs_seam_rho_guard = R (default 4, 0 = off): a seam ghost cell whose resampled
  // density differs from its plain-copy source cell by more than a factor R takes the
  // plain copy for every variable.
  cs_seam_rho_guard = use_cubed_sphere ?
      pin->GetOrAddReal("mesh", "cs_seam_rho_guard", 4.0) : 0.0;
  cs_seam_resample_linear = use_cubed_sphere;
  cs_seam_flux = 0;
  if (use_cubed_sphere) {
    cs_seam_flux = 3;
    if (global_variable::my_rank == 0) {
      std::cout << "Mesh: cubed-sphere seam flux = shared, resample = linear"
                << ", rho_guard = " << cs_seam_rho_guard << std::endl;
    }
  }
  npanels = (use_cubed_sphere ? 6 : 1);
  if (use_cubed_sphere) {
    strictly_periodic = false;
    if (one_d) {
      std::cout << "### FATAL ERROR: Cubed sphere requires 2D/3D mesh\n";
      std::exit(EXIT_FAILURE);
    }
    // x1 is RADIAL; the two panel-tangential axes x2 (xi) and x3 (eta) must match, since
    // a seam glues an x2 face of one panel to an x3 face of another.
    if (mesh_indcs.nx2 != mesh_indcs.nx3) {
      std::cout << "### FATAL ERROR: Cubed sphere requires nx2 == nx3 (the two "
                << "panel-tangential axes)\n";
      std::exit(EXIT_FAILURE);
    }
    CsPanelCheck(mesh_indcs.nx2, "mesh/nx2");
  }
  use_spherical_polar = pin->GetOrAddBoolean("mesh", "use_spherical_polar", false);
  use_grid_stretch_r = pin->GetOrAddBoolean("mesh", "use_grid_stretch_r", false);
  if (use_grid_stretch_r) fStretchR = pin->GetReal("mesh", "f_stretch_r");
  // Polynomial radial stretch: an alternative to the exponential f_stretch_r above, able
  // to represent NON-MONOTONIC spacing (fine at depth, finest across a scale-height
  // minimum, coarse aloft). See StretchRPoly in coordinates.hpp for the mapping and how
  // the coefficients are chosen.
  use_grid_stretch_r_poly = pin->GetOrAddBoolean("mesh","use_grid_stretch_r_poly",false);
  for (int n=0; n<NSTRETCH_R_POLY; ++n) fStretchRPoly[n] = 0.0;
  if (use_grid_stretch_r_poly) {
    if (use_grid_stretch_r) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl
                << "mesh/use_grid_stretch_r and mesh/use_grid_stretch_r_poly "
                << "are mutually exclusive" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    // c1..c4 are always recorded (default 0); c5..c8 are read only when the input gives
    // them, so a 4-coefficient input keeps its exact parameter dump (and, with the extra
    // coefficients zero, its bitwise grid).
    for (int n=0; n<NSTRETCH_R_PCOEF; ++n) {
      const std::string key = "f_stretch_r_c" + std::to_string(n+1);
      if (n < 4 || pin->DoesParameterExist("mesh", key)) {
        fStretchRPoly[n] = pin->GetOrAddReal("mesh", key, 0.0);
      }
    }
    // optional local bumps (StretchRPoly): read only when the amplitude is given
    for (int b=0; b<NSTRETCH_R_BUMP; ++b) {
      const std::string kb = "f_stretch_r_b" + std::to_string(b+1);
      if (!pin->DoesParameterExist("mesh", kb + "_amp")) continue;
      Real *cb = fStretchRPoly + NSTRETCH_R_PCOEF + 3*b;
      cb[0] = pin->GetReal("mesh", kb + "_amp");
      cb[1] = pin->GetReal("mesh", kb + "_x");
      cb[2] = pin->GetReal("mesh", kb + "_w");
      if (cb[0] != 0.0 && !(cb[2] > 0.0)) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "mesh/" << kb << "_w must be > 0" << std::endl;
        std::exit(EXIT_FAILURE);
      }
    }
    // optional plateaus (StretchRPoly): f_stretch_r_p_* and f_stretch_r_p2_*, each read
    // only when its amplitude is given
    for (int q=0; q<NSTRETCH_R_NPLAT; ++q) {
      const std::string kp = (q == 0) ? std::string("f_stretch_r_p")
                                      : "f_stretch_r_p" + std::to_string(q+1);
      if (!pin->DoesParameterExist("mesh", kp + "_amp")) continue;
      Real *cp = fStretchRPoly + NSTRETCH_R_PCOEF + 3*NSTRETCH_R_BUMP + 4*q;
      cp[0] = pin->GetReal("mesh", kp + "_amp");
      cp[1] = pin->GetReal("mesh", kp + "_xa");
      cp[2] = pin->GetReal("mesh", kp + "_xb");
      cp[3] = pin->GetReal("mesh", kp + "_w");
      if (cp[0] != 0.0 && (!(cp[3] > 0.0) || !(cp[2] > cp[1]))) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "mesh/" << kp << "_w must be > 0 and " << kp << "_xb > "
                  << kp << "_xa" << std::endl;
        std::exit(EXIT_FAILURE);
      }
    }
    // optional log tail (StretchRPoly): mesh/f_stretch_r_tail_nin (the older grid's nx1;
    // read only when given), _x1max (its x1max), _ij (the junction face of the older
    // grid)
    if (pin->DoesParameterExist("mesh", "f_stretch_r_tail_nin")) {
      const int nin = pin->GetInteger("mesh", "f_stretch_r_tail_nin");
      const Real r1o = pin->GetReal("mesh", "f_stretch_r_tail_x1max");
      const int ij = pin->GetInteger("mesh", "f_stretch_r_tail_ij");
      const int nx1 = pin->GetInteger("mesh", "nx1");
      const Real x1a = pin->GetReal("mesh", "x1min"), x1b = pin->GetReal("mesh", "x1max");
      // ij = nin allowed (the WHOLE older grid kept, the tail above its
      // x1max: the radial extension of a restart)
      if (!(nin > 0 && ij > 0 && ij <= nin && ij < nx1 && r1o > x1a && r1o <= x1b)) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "mesh/f_stretch_r_tail_*: need 0 < ij <= nin, ij < nx1 "
                  << "and x1min < tail_x1max <= x1max" << std::endl;
        std::exit(EXIT_FAILURE);
      }
      Real *ct = fStretchRPoly + NSTRETCH_R_TAIL_OFF;
      ct[0] = static_cast<Real>(nx1)/static_cast<Real>(nin);
      ct[1] = static_cast<Real>(ij)/static_cast<Real>(nx1);
      ct[2] = r1o;
    }
    // mrglat- optional GEOMETRIC HEAD (StretchRPoly): mesh/f_stretch_r_head_nin
    // (the older grid's nx1) and _ij (its junction face, kept with every face above);
    // read only when given. nh = nx1 - (nin - ij) head cells of constant ratio q below
    // r_j, q such that the top head cell = the old cell ij-1 (bisection, host)
    if (pin->DoesParameterExist("mesh", "f_stretch_r_head_nin")) {
      const int nin = pin->GetInteger("mesh", "f_stretch_r_head_nin");
      const int ij = pin->GetInteger("mesh", "f_stretch_r_head_ij");
      const int nx1 = pin->GetInteger("mesh", "nx1");
      const int nh = nx1 - (nin - ij);
      if (!(nin > 0 && ij > 1 && ij < nin && nh >= 2) ||
          pin->DoesParameterExist("mesh", "f_stretch_r_tail_nin")) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl
                  << "mesh/f_stretch_r_head_*: need 1 < ij < nin, nx1 - (nin - "
                  << "ij) >= 2, and no f_stretch_r_tail_*" << std::endl;
        std::exit(EXIT_FAILURE);
      }
      const Real x1a = pin->GetReal("mesh", "x1min"), x1b = pin->GetReal("mesh", "x1max");
      const Real uj = StretchRPolyU(fStretchRPoly, static_cast<Real>(ij)/nin);
      const Real ujm = StretchRPolyU(fStretchRPoly, static_cast<Real>(ij-1)/nin);
      const Real tgt = (uj - ujm)/uj;    // top head cell / head span
      // top fraction (1-q) q^(nh-1)/(1-q^nh) increases with q (-> 1/nh at q = 1)
      auto topf = [nh](Real q) {
        const Real lq = std::log(q);
        return (lq == 0.0) ? 1.0/nh
            : -std::expm1(lq)*std::exp((nh-1)*lq)/(-std::expm1(nh*lq));
      };
      const Real q = LogBisect(topf, tgt, 1.0e-3, 1.0e3);
      Real *chd = fStretchRPoly + NSTRETCH_R_HEAD_OFF;
      chd[0] = static_cast<Real>(nh)/static_cast<Real>(nx1);
      chd[1] = static_cast<Real>(nx1)/static_cast<Real>(nin);
      chd[2] = static_cast<Real>(ij)/static_cast<Real>(nin);
      chd[3] = q;
      chd[4] = static_cast<Real>(nh);
      if (global_variable::my_rank == 0) {
        const Real lq = std::log(q);
        const Real fw = (lq == 0.0) ? 1.0/nh : std::expm1(lq)/std::expm1(nh*lq);
        std::cout << "Mesh: radial geometric head below old face " << ij << " of " << nin
                  << " (r_j = " << x1a + (x1b - x1a)*uj << "): " << nh << " cells, q = "
                  << q << ", wall dr = " << (x1b - x1a)*uj*fw << ", top dr = "
                  << (x1b - x1a)*(uj - ujm) << std::endl;
      }
    }
    // The mapping must be strictly increasing, or the grid folds over and cell widths go
    // negative. A bad coefficient set has to fatal here rather than corrupt the run, so
    // sample du/dxi densely across [0,1] and require it to stay positive.
    const int nchk = 4096;
    Real dumin = std::numeric_limits<Real>::max();
    for (int q=0; q<=nchk; ++q) {
      Real xi = static_cast<Real>(q)/static_cast<Real>(nchk);
      Real du = 1.0;
      for (int n=0; n<NSTRETCH_R_PCOEF; ++n) {
        // d/dxi [ c_k xi^k (1-xi) ] = c_k ( k xi^(k-1) - (k+1) xi^k )
        Real k = static_cast<Real>(n+1);
        du += fStretchRPoly[n]*(k*std::pow(xi,k-1.0) - (k+1.0)*std::pow(xi,k));
      }
      for (int b=0; b<NSTRETCH_R_BUMP; ++b) {
        const Real *cb = fStretchRPoly + NSTRETCH_R_PCOEF + 3*b;
        if (cb[0] == 0.0) continue;
        const Real ch = std::cosh((xi - cb[1])/cb[2]);
        du += cb[0]*(1.0/(ch*ch) - cb[2]*(std::tanh((1.0 - cb[1])/cb[2])
                                          + std::tanh(cb[1]/cb[2])));
      }
      for (int q=0; q<NSTRETCH_R_NPLAT; ++q) {
        const Real *cp = fStretchRPoly + NSTRETCH_R_PCOEF + 3*NSTRETCH_R_BUMP + 4*q;
        if (cp[0] != 0.0) {
          du += cp[0]*(0.5*(std::tanh((xi - cp[1])/cp[3]) - std::tanh((xi - cp[2])/cp[3]))
                       - StretchRPlateauG(cp[1], cp[2], cp[3], 1.0));
        }
      }
      dumin = std::min(dumin, du);
    }
    if (dumin <= 0.0) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "mesh/f_stretch_r_c* give a non-monotonic radial mapping "
                << "(min du/dxi = " << dumin << " <= 0); the grid would fold over"
                << std::endl;
      std::exit(EXIT_FAILURE);
    }
  }
  // mesh/x1_head_n > 0: x1_head_n geometric cells of total depth x1_head_d ATTACHED below
  // the input's x1min, which keeps its meaning (x1min_grid): nx1 = the old grid's cells +
  // x1_head_n, and every face at and above x1min keeps its bits (ApplyRStretch).  With
  // <mesh>/layer_rows the head is the first layer, one MeshBlock row: x1_head_n =
  // <meshblock>/nx1 and x1min is the first layer_x1 interface.  mesh_size.x1min becomes
  // the unstretched inner edge x1min - x1_head_n h; the inner face is x1min_phys.
  x1min_phys = x1min_grid = mesh_size.x1min;
  if (pin->DoesParameterExist("mesh", "x1_head_n") &&
      pin->GetInteger("mesh", "x1_head_n") > 0) {
    use_x1_head = true;
    const int nh = pin->GetInteger("mesh", "x1_head_n");
    const Real dh = pin->GetReal("mesh", "x1_head_d");
    const int nx1m = pin->GetInteger("mesh", "nx1");
    const int nx1b = pin->GetOrAddInteger("meshblock", "nx1", nx1m);
    const Real x1a = mesh_size.x1min, x1b = mesh_size.x1max;
    int nold = nx1m - nh;
    Real h = (nold > 0) ? (x1b - x1a)/nold : 0.0;   // the first old cell, unstretched
    bool ok = (nh >= 1 && nold > 0 && dh > 0.0 &&
               (use_cubed_sphere || use_spherical_polar) &&
               !pin->DoesParameterExist("mesh", "f_stretch_r_head_nin") &&
               !pin->DoesParameterExist("mesh", "f_stretch_r_tail_nin"));
    if (pin->DoesParameterExist("mesh", "layer_f")) {
      ok = ok && pin->DoesParameterExist("mesh", "layer_rows") && nh == nx1b;
      if (ok) {
        std::vector<Real> ex;
        std::vector<int> kr;
        std::string t;
        std::stringstream sx(pin->GetString("mesh", "layer_x1"));
        std::stringstream sr(pin->GetString("mesh", "layer_rows"));
        while (std::getline(sx, t, ':')) ex.push_back(std::stod(t));
        while (std::getline(sr, t, ':')) kr.push_back(std::stoi(t));
        ok = (kr.size() >= 2 && ex.size() + 1 == kr.size() && kr[0] == 1 &&
              ex[0] == x1a);
        if (ok) h = (((ex.size() > 1) ? ex[1] : x1b) - x1a)/(kr[1]*nx1b);
      }
      nold = 0;
    }
    if (!ok) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "mesh/x1_head_*: need 1 <= x1_head_n < nx1, x1_head_d > "
                << "0, a radial grid without f_stretch_r_head/tail, and with x1 layers "
                << "layer_rows = 1:..., layer_x1 = x1min:..., x1_head_n = "
                << "<meshblock>/nx1" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    // dr0: the first old cell
    Real rr = x1a + h;
    ApplyRStretchBase(use_grid_stretch_r, fStretchR, use_grid_stretch_r_poly,
                      fStretchRPoly, x1a, x1b, rr);
    const Real dr0 = rr - x1a;
    // q: dr0 q (q^nh - 1)/(q - 1) = x1_head_d (bisection on log q)
    auto dep = [nh, dr0](Real q) {
      return (q == 1.0) ? dr0*nh : dr0*q*std::expm1(nh*std::log(q))/(q - 1.0);
    };
    const Real lo = 1.0e-2, hi = 1.0e2;
    if (!(dep(lo) < dh && dep(hi) > dh)) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "mesh/x1_head_d: no ratio in [0.01, 100] gives it"
                << std::endl;
      std::exit(EXIT_FAILURE);
    }
    const Real q = LogBisect(dep, dh, lo, hi);
    Real *xh = fStretchRPoly + NSTRETCH_R_XHEAD_OFF;
    xh[0] = static_cast<Real>(nh);
    xh[1] = x1a;
    xh[2] = q;
    xh[3] = dr0;
    xh[4] = h;
    xh[5] = static_cast<Real>(nold);
    x1min_phys = x1a - dep(q);
    mesh_size.x1min = x1a - nh*h;
    if (global_variable::my_rank == 0) {
      std::cout << "Mesh: radial geometric head: " << nh << " cells below x1min = " << x1a
                << ", ratio " << q << ", depth " << dep(q) << ", inner face "
                << x1min_phys << ", top head cell " << q*dr0 << ", bottom "
                << dr0*std::pow(q, nh) << std::endl;
    }
  }
  use_grid_stretch_theta = pin->GetOrAddBoolean("mesh", "use_grid_stretch_theta", false);
  if (use_grid_stretch_theta) fStretchTheta = pin->GetReal("mesh", "f_stretch_theta");
  // Every grid stretch is applied inside CoordSphericalPolar and nowhere else, so on the
  // cubed sphere they would be silently IGNORED by the solver while still being recorded
  // in the input file -- and analysis scripts, which have to re-apply the map to x1v
  // themselves, would then mis-map the grid. Fatal rather than let the two disagree.
  // The RADIAL stretch is now applied by CoordGnomonicEquiangle too, so it is allowed.
  // use_grid_stretch_theta is not and cannot be: theta is not a coordinate of this grid.
  if (use_cubed_sphere && use_grid_stretch_theta) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "mesh/use_grid_stretch_theta is not meaningful for "
              << "mesh/use_cubed_sphere: theta is not a coordinate of that grid. The "
              << "RADIAL stretches are supported." << std::endl;
    std::exit(EXIT_FAILURE);
  }
  // On a Cartesian mesh the radial stretches map x1 (Coordinates::CoordCartesianStretch);
  // the theta stretch has no coordinate to act on.
  cart_str1 = !use_spherical_polar && !use_cubed_sphere &&
              (use_grid_stretch_r || use_grid_stretch_r_poly);
  if (cart_str1) {   // what still assumes a uniform x1 there
    std::string why;
    auto has = [&](const char *b, const char *k) {return pin->DoesParameterExist(b, k);};
    if (has("mhd", "ohmic_resistivity") || (has("mhd", "ambipolar") &&
        pin->GetString("mhd", "ambipolar") != "none")) {
      why += " <mhd> ohmic_resistivity / ambipolar";
    }
    if (pin->DoesBlockExist("radiation")) why += " <radiation>";
    if (pin->DoesBlockExist("gravity")) why += " <gravity> (self-gravity)";
    if (has("mesh_refinement", "refinement") &&
        pin->GetString("mesh_refinement", "refinement") != "none") {
      why += " mesh refinement";
    }
    for (const char *f : {"hydro", "mhd"}) {
      if (has(f, "isotropic_viscosity")) why += " isotropic_viscosity";
      if (has(f, "isotropic_conduction") &&
          pin->GetString(f, "isotropic_conduction") != "none") {
        why += " isotropic_conduction";
      }
    }
    if (!why.empty()) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "a stretched Cartesian x1 (mesh/use_grid_stretch_r or "
                << "_r_poly) is not implemented with:" << why << std::endl;
      std::exit(EXIT_FAILURE);
    }
  }
  if (!use_spherical_polar && !use_cubed_sphere && use_grid_stretch_theta) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "mesh/use_grid_stretch_theta acts only with "
              << "mesh/use_spherical_polar; on this Cartesian mesh it would be ignored."
              << std::endl;
    std::exit(EXIT_FAILURE);
  }
  use_polar_boundary = pin->GetOrAddBoolean("mesh", "use_polar_boundary", false);
  // default ON: without it the resistive E_r at the one physical pole edge differs
  // between the phi cells that share it and the polar-row div B grows to ~1e-3 b0/L
  // (sp_test iprob=11); with it div B stays at round-off and the errors are unchanged.
  use_polar_average_eresist = pin->GetOrAddBoolean("mesh", "use_polar_average_eresist",
                                                    true);
  if (use_spherical_polar && pin->GetReal("mesh", "x3min")<0.0
      && pin->GetReal("mesh", "x3max")<0.0) {
    mesh_size.x3min = 0.0;
    mesh_size.x3max = 2.0*M_PI;
  }
  if (use_polar_boundary) {
    mesh_size.x2min = 0.0;
    mesh_size.x2max = M_PI;
    // (MHD: the polar E_r average runs per x1 row of MeshBlocks, one row with SMR/AMR)
    if (pin->DoesBlockExist("mhd") && pin->DoesParameterExist("mesh_refinement",
        "refinement") && pin->GetString("mesh_refinement", "refinement") != "none" &&
        (pin->GetInteger("mesh", "nx1") != pin->GetInteger("meshblock", "nx1"))) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "polar boundary with MHD and SMR/AMR supports only one "
                << "MeshBlock in r" << std::endl;
      exit(EXIT_FAILURE);
    }
  }

  // mesh/theta_plateau = true -> theta map with a UNIFORM equatorial core
  // of theta_plateau_ncore cells of exactly theta_plateau_dth (default 2 pi/512, i.e.
  // the 0.703125 deg wedge cells) and geometric caps to the mesh edges (the poles with
  // use_polar_boundary); the growth q is solved so that the cap faces land exactly on
  // the edges, and must not exceed theta_plateau_qmax. Ghosts mirror the first cells
  // (StretchThetaPlateau). It is a theta stretch: everything that treats
  // use_grid_stretch_theta (outputs, rad_vet refusals, BuildX2vRecon) sees it as one.
  // Absent key: nothing changes (fStretchThetaPlat[2] = 0 selects the sinh map).
  for (int n=0; n<8; ++n) fStretchThetaPlat[n] = 0.0;
  use_theta_plateau = pin->GetOrAddBoolean("mesh", "theta_plateau", false);
  if (use_theta_plateau) {
    if (!use_spherical_polar || use_grid_stretch_theta) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "mesh/theta_plateau needs mesh/use_spherical_polar and "
                << "excludes mesh/use_grid_stretch_theta (it IS the theta stretch)"
                << std::endl;
      std::exit(EXIT_FAILURE);
    }
    const int nx2 = mesh_indcs.nx2;
    const int ncore = pin->GetOrAddInteger("mesh", "theta_plateau_ncore", 58);
    const Real dth = pin->GetOrAddReal("mesh", "theta_plateau_dth", 2.0*M_PI/512.0);
    const Real qmax = pin->GetOrAddReal("mesh", "theta_plateau_qmax", 1.08);
    const Real half = 0.5*(mesh_size.x2max - mesh_size.x2min);
    const int np = (nx2 - ncore)/2;
    if (ncore < 2 || nx2 % 2 != 0 || ncore % 2 != 0 || np < 1 ||
        0.5*ncore*dth + np*dth >= half) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "mesh/theta_plateau: need even nx2 > even theta_plateau_"
                << "ncore and caps wider than the core cells (nx2=" << nx2 << " ncore="
                << ncore << " dth=" << dth << " half span=" << half << ")" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    // first cap cell = dth*q: solve (half - hc) (q-1)/(q^np - 1) = dth q for q > 1
    const Real hc = 0.5*ncore*dth, span = half - hc;
    auto f = [&](Real q) {return span*(q - 1.0)/(std::pow(q, np) - 1.0) - dth*q;};
    Real qlo = 1.0 + 1.0e-12, qhi = 3.0;
    for (int it=0; it<200; ++it) {
      const Real qm = 0.5*(qlo + qhi);
      if (f(qm) > 0.0) {
        qlo = qm;
      } else {
        qhi = qm;
      }
    }
    const Real q = 0.5*(qlo + qhi);
    if (q > qmax) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "mesh/theta_plateau: growth q = " << q << " > "
                << "theta_plateau_qmax = " << qmax << "; raise nx2" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    fStretchThetaPlat[0] = mesh_size.x2min;
    fStretchThetaPlat[1] = mesh_size.x2max;
    fStretchThetaPlat[2] = 0.5*nx2;
    fStretchThetaPlat[3] = 0.5*ncore;
    fStretchThetaPlat[4] = dth;
    fStretchThetaPlat[5] = q;
    fStretchThetaPlat[6] = np;
    use_grid_stretch_theta = true;
    fStretchTheta = 0.0;
    if (global_variable::my_rank == 0) {
      const Real wlast = span*(q - 1.0)*std::pow(q, np - 1)/(std::pow(q, np) - 1.0);
      std::cout << "theta_plateau: nx2=" << nx2 << " core " << ncore << " x "
                << dth*180.0/M_PI << " deg (|lat| <= " << hc*180.0/M_PI
                << " deg), caps " << np << " cells/side, q = " << q
                << ", edge cell " << wlast*180.0/M_PI << " deg" << std::endl;
    }
  }

  // Set BC flags for ix1/ox1 boundaries and error check
  mesh_bcs[BoundaryFace::inner_x1] = GetBoundaryFlag(pin->GetString("mesh", "ix1_bc"));
  mesh_bcs[BoundaryFace::outer_x1] = GetBoundaryFlag(pin->GetString("mesh", "ox1_bc"));
  if ((mesh_bcs[BoundaryFace::inner_x1] == BoundaryFlag::periodic ||
       mesh_bcs[BoundaryFace::outer_x1] == BoundaryFlag::periodic) &&
       mesh_bcs[BoundaryFace::inner_x1] != mesh_bcs[BoundaryFace::outer_x1]) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
        << "Both inner and outer x1 bcs must be periodic" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  if (mesh_bcs[BoundaryFace::inner_x1] != BoundaryFlag::periodic) {
    strictly_periodic = false;
  }

  // Error checks if one of x1 boundaries set to shear_periodic.
  if (mesh_bcs[BoundaryFace::inner_x1] == BoundaryFlag::shear_periodic &&
      mesh_bcs[BoundaryFace::outer_x1] == BoundaryFlag::shear_periodic) {
    if (one_d) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "Shear Periodic Boundaries require 2D or 3D" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    if (!(pin->DoesBlockExist("shearing_box"))) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "Shear Periodic Boundaries set but no <shearing_box>"
                << " block in input file" <<std::endl;
      std::exit(EXIT_FAILURE);
    }
  } else if ((mesh_bcs[BoundaryFace::inner_x1] == BoundaryFlag::shear_periodic &&
              mesh_bcs[BoundaryFace::outer_x1] != BoundaryFlag::shear_periodic) ||
             (mesh_bcs[BoundaryFace::inner_x1] != BoundaryFlag::shear_periodic &&
              mesh_bcs[BoundaryFace::outer_x1] == BoundaryFlag::shear_periodic)) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "In shearing box, both x1 bcs must be shear_periodic"
              << std::endl;
    std::exit(EXIT_FAILURE);
  }

  // Set BC flags for ix2/ox2 boundaries and error check
  if (multi_d) {
    mesh_bcs[BoundaryFace::inner_x2] = GetBoundaryFlag(pin->GetString("mesh", "ix2_bc"));
    mesh_bcs[BoundaryFace::outer_x2] = GetBoundaryFlag(pin->GetString("mesh", "ox2_bc"));
    if ((mesh_bcs[BoundaryFace::inner_x2] == BoundaryFlag::periodic ||
         mesh_bcs[BoundaryFace::outer_x2] == BoundaryFlag::periodic) &&
         mesh_bcs[BoundaryFace::inner_x2] != mesh_bcs[BoundaryFace::outer_x2]) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
          << std::endl << "Both inner and outer x2 bcs must be periodic" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    if (mesh_bcs[BoundaryFace::inner_x2] != BoundaryFlag::periodic) {
      strictly_periodic = false;
    }
    if (mesh_bcs[BoundaryFace::inner_x2] == BoundaryFlag::shear_periodic ||
        mesh_bcs[BoundaryFace::outer_x2] == BoundaryFlag::shear_periodic) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "Shear Periodic Boundaries cannot be applied in x2"
                << std::endl;
      std::exit(EXIT_FAILURE);
    }
    sp_wrap_x2 = use_spherical_polar &&
                 mesh_bcs[BoundaryFace::inner_x2] == BoundaryFlag::periodic;
    // the pole ghosts are filled only by use_polar_boundary (on spherical polar)
    const bool pi = mesh_bcs[BoundaryFace::inner_x2] == BoundaryFlag::polar,
               po = mesh_bcs[BoundaryFace::outer_x2] == BoundaryFlag::polar;
    if (use_polar_boundary ? !(use_spherical_polar && pi && po) : (pi || po)) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "<mesh>/ix2_bc, ox2_bc = polar need use_polar_boundary = "
                << "true, and the key needs both of them polar on a spherical-polar mesh "
                << "(the pole ghosts are not filled otherwise)" << std::endl;
      std::exit(EXIT_FAILURE);
    }
  } else {
    // ix2/ox2 BC flags set to undef for 1D problems
    mesh_bcs[BoundaryFace::inner_x2] = BoundaryFlag::undef;
    mesh_bcs[BoundaryFace::outer_x2] = BoundaryFlag::undef;
  }

  flux_seam = use_cubed_sphere || sp_wrap_x2;

  // Set BC flags for ix3/ox3 boundaries and error check
  if (three_d) {
    mesh_bcs[BoundaryFace::inner_x3] = GetBoundaryFlag(pin->GetString("mesh", "ix3_bc"));
    mesh_bcs[BoundaryFace::outer_x3] = GetBoundaryFlag(pin->GetString("mesh", "ox3_bc"));
    if ((mesh_bcs[BoundaryFace::inner_x3] == BoundaryFlag::periodic ||
         mesh_bcs[BoundaryFace::outer_x3] == BoundaryFlag::periodic) &&
         mesh_bcs[BoundaryFace::inner_x3] != mesh_bcs[BoundaryFace::outer_x3]) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
          << std::endl << "Both inner and outer x3 bcs must be periodic" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    if (mesh_bcs[BoundaryFace::inner_x3] != BoundaryFlag::periodic) {
      strictly_periodic = false;
    }
    // the cubed sphere: its x2, x3 faces are panel seams (any other flag would overwrite
    // the seam ghosts)
    if (use_cubed_sphere) {
      for (int f = BoundaryFace::inner_x2; f <= BoundaryFace::outer_x3; ++f) {
        if (mesh_bcs[f] != BoundaryFlag::panel) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl
                    << "use_cubed_sphere needs ix2_bc, ox2_bc, ix3_bc, ox3_bc"
                    << " = panel" << std::endl;
          std::exit(EXIT_FAILURE);
        }
      }
    }
    if (mesh_bcs[BoundaryFace::inner_x3] == BoundaryFlag::shear_periodic ||
        mesh_bcs[BoundaryFace::outer_x3] == BoundaryFlag::shear_periodic) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "Shear Periodic Boundaries cannot be applied in x3"
                << std::endl;
      std::exit(EXIT_FAILURE);
    }
    if (use_polar_boundary &&
        (mesh_bcs[BoundaryFace::inner_x3] != BoundaryFlag::periodic ||
         mesh_bcs[BoundaryFace::outer_x3] != BoundaryFlag::periodic)) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "To use the polar boundary condition, both inner and "
                << "outer x3 bcs must be periodic" << std::endl;
      std::exit(EXIT_FAILURE);
    }
  } else {
    // ix3/ox3 BC flags set to undef for 1D or 2D problems
    mesh_bcs[BoundaryFace::inner_x3] = BoundaryFlag::undef;
    mesh_bcs[BoundaryFace::outer_x3] = BoundaryFlag::undef;
  }

  // set boolean flags indicating type of refinement (if any), and whether mesh is
  // periodic, depending on input strings
  adaptive = (pin->GetOrAddString("mesh_refinement","refinement","none") == "adaptive")
    ?  true : false;
  multilevel = (adaptive || pin->GetString("mesh_refinement","refinement") == "static")
    ?  true : false;

  // ---------------------------------------------------------------------------------
  // WHAT THE CUBED SPHERE DOES NOT SUPPORT.
  //
  // Every one of these runs to completion and returns a WRONG ANSWER rather than
  // failing, because each is written for an orthogonal basis and the gnomonic tangent
  // basis is not one: the face-normal directions nhat_xi and nhat_eta are not the edge
  // directions e_xi and e_eta, so a formula that treats b0.x2f as B.e_xi, or divides by
  // mb_size.dx2 (an index spacing on [-1,1], not a length), is wrong by O(1) and not by
  // O(h). Resistivity was in this list until resistivity_gnomonic.cpp; the rest are
  // fatal here until someone does the same work for them.
  if (use_cubed_sphere) {
    std::string missing;
    // STATIC refinement is supported, for HYDRO and for MHD, where the level boundaries
    // do not touch a panel seam; see the note in BuildTreeFromScratch, which checks the
    // seam condition once the tree exists. The face-centred half is curvilinear
    // throughout -- RestrictFC and the flux correction are AREA-weighted, the EMF
    // restriction LENGTH-weighted, the Toth & Roe prolongation works on the face flux
    // A*B -- so the constraint it preserves is sum(area*B), which is the right one here.
    // RESISTIVITY + REFINEMENT is supported as well: with iprob=11 the resistive run
    // converges at the control's rate (Linf(B) 5.6994e-04 -> 2.2986e-04 over nx2
    // 16 -> 32), the level-boundary and seam fluxes telescope to round-off, and the
    // dumps are bitwise identical at 1, 2, 3 and 6 MPI ranks and on 1 and 2 GPUs.
    //
    // KNOWN LIMITATION, not specific to resistivity: a halo region that is BOTH a panel
    // seam and a level boundary is FIRST order in the face-centred halo (over nx2
    // 16 -> 32 the x1x2 / x3x1 edge halo goes 2.3278e-03 -> 1.1447e-03), against
    // second order for a same-panel level boundary or a same-level seam.  Ideal
    // stencils never reach those cells, and the domain norms are unaffected because the
    // region shrinks with h.  See cs_test's GHOST SCAN.
    if (adaptive) {
      missing = "ADAPTIVE mesh refinement (mesh_refinement = adaptive): refinement "
                "flags are walked through a single MeshBlockTree and a cubed sphere has "
                "one tree per panel. Static refinement is supported";
    // FOFC: BOTH <hydro>/fofc and <mhd>/fofc are SUPPORTED on this grid. {Hydro,MHD}::
    // FOFC do their trial update with the face areas and cell volumes (the same form as
    // RKUpdate), their single-state solves apply the gnomonic rotations to the velocity,
    // the field and the returned momentum flux / face EMF, and the floor-TEST pass runs
    // the DEFERRED cubed-sphere floors (coordinates/gnomonic_raisevel{,_mhd}.hpp).
    } else if (pin->DoesParameterExist("hydro", "isotropic_viscosity") ||
               pin->DoesParameterExist("mhd", "isotropic_viscosity")) {
      missing = "viscosity (isotropic_viscosity): diffusion/viscosity.cpp has no "
                "curvilinear form at all";
    // the RADIATIVE branch is the exception: it reads the physical widths from the
    // coordinates (dr exact; r dtheta-like widths in x2/x3, whose gradients it treats
    // as orthogonal -- an approximation on the gnomonic grid, but the horizontal
    // radiative flux is negligible against the radial one it exists for)
    } else if ((pin->DoesParameterExist("hydro", "isotropic_conduction") &&
                pin->GetString("hydro", "isotropic_conduction") != "radiative" &&
                pin->GetString("hydro", "isotropic_conduction") != "none") ||
               (pin->DoesParameterExist("mhd", "isotropic_conduction") &&
                pin->GetString("mhd", "isotropic_conduction") != "radiative" &&
                pin->GetString("mhd", "isotropic_conduction") != "none")) {
      missing = "thermal conduction (isotropic_conduction): diffusion/conduction.cpp "
                "has no curvilinear form at all";
    // RADIATION. src/radiation/ contains not one mention of use_cubed_sphere, and not
    // even the use_spherical_polar branch other modules carry -- it is written for an
    // orthogonal grid throughout. Unlike fofc/viscosity/conduction this was never
    // refused, so a <radiation> block on this grid ran to completion and returned a
    // wrong answer.
    } else if (pin->DoesBlockExist("radiation")) {
      missing = "radiation (<radiation>): src/radiation/ has no cubed-sphere support of "
                "any kind -- no gnomonic areas or volumes in the flux divergence, and no "
                "tangent-basis handling. It is not merely untested, it is unwritten";
    // NB turbulence driving needs no guard here: <turb_driving> is not in
    // ParameterInput::CheckBlockNames' whitelist, so an input carrying that block is
    // rejected before this runs -- on every grid, which looks like a separate
    // pre-existing oddity given srcterms/turb_driver.cpp reads exactly that name.
    // SOURCE TERMS, and only the ones that are ACTUALLY geometry-dependent -- see below
    // for the two that are not, which are deliberately still allowed. NOTE the block is
    // <hydro_srcterms> / <mhd_srcterms>, NOT <hydro> / <mhd>: probing the latter is a
    // guard that can never fire, and a test that puts the parameter in the wrong block
    // agrees with it and looks like a pass.
    } else if (CSSrcTermOn(pin, "rel_cooling")) {
      missing = "relativistic cooling (rel_cooling): it forms the Lorentz factor as "
                "sqrt(1 + ux^2 + uy^2 + uz^2), a NORM, and the gnomonic tangent basis is "
                "not orthonormal, so that expression needs the metric";
    } else if (CSSrcTermOn(pin, "rad_beam")) {
      missing = "the radiation beam source (rad_beam): its position and direction are "
                "Cartesian and it writes angular momentum components directly";
    } else if (CSConstAccelOffRadial(pin, "hydro_srcterms") ||
               CSConstAccelOffRadial(pin, "mhd_srcterms")) {
      missing = "constant acceleration along x2 or x3 (const_accel_dir != 1): those are "
                "the panel-tangential directions, whose basis vectors are neither "
                "orthogonal nor of unit physical length, so a 'constant' acceleration "
                "there is not constant and not in the direction meant. Direction 1 is "
                "RADIAL and is allowed";
    }
    // DELIBERATELY STILL ALLOWED, because they are basis-INDEPENDENT:
    // const_accel with dir = 1 -- x1 is radial and rhat is orthogonal to the tangent
    // plane, so this is an honest radial gravity.
    // ism_cooling -- the drag it applies is -k*rho*v, whose components
    // are -k*rho*v_i in ANY basis, and its temperature comes from the EOS pointwise.
    // the EOS itself -- p(rho,e) is pointwise, so geometry never enters.
    // None of the three has been VALIDATED on this grid; they are allowed because their
    // expressions carry no geometry, not because anyone has measured them.
    if (!missing.empty()) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "mesh/use_cubed_sphere does not support " << missing
                << "." << std::endl;
      std::exit(EXIT_FAILURE);
    }
  }

  // FIXME: The shearing box is not currently compatible with SMR/AMR
  if (multilevel && pin->DoesBlockExist("shearing_box")) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
        << "Shearing box is not currently compatible with mesh refinement"
        << std::endl;
    std::exit(EXIT_FAILURE);
  }

  // error check physical size of mesh (root level) from input file.
  if (mesh_size.x1max <= mesh_size.x1min) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
        << "Input x1max must be larger than x1min: x1min=" << mesh_size.x1min
        << " x1max=" << mesh_size.x1max << std::endl;
    std::exit(EXIT_FAILURE);
  }
  if (mesh_size.x2max <= mesh_size.x2min) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
        << "Input x2max must be larger than x2min: x2min=" << mesh_size.x2min
        << " x2max=" << mesh_size.x2max << std::endl;
    std::exit(EXIT_FAILURE);
  }
  if (mesh_size.x3max <= mesh_size.x3min) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
        << "Input x3max must be larger than x3min: x3min=" << mesh_size.x3min
        << " x3max=" << mesh_size.x3max << std::endl;
    std::exit(EXIT_FAILURE);
  }

  // error check requested number of grid cells for entire root domain
  if ( mesh_indcs.nx1 < 4 ||
      (mesh_indcs.nx2 < 4 && multi_d) ||
      (mesh_indcs.nx3 < 4 && three_d) ) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "Mesh must be >= 4 cells in each active dimension" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  if (mesh_indcs.nx2 < 1 || mesh_indcs.nx3 < 1) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
        << "In <mesh> block nx2 and nx3 must both be >= 1" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  if (mesh_indcs.nx2 == 1 && mesh_indcs.nx3 > 1) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
        << "In <mesh> block in input file: nx2=1, nx3=" << mesh_indcs.nx3
        << ", but 2D problems in x1-x3 plane not supported" << std::endl;
    std::exit(EXIT_FAILURE);
  }

  // error check number of ghost zones
  if (mesh_indcs.ng < 2) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
      << "More than 2 ghost zones required, but nghost=" <<mesh_indcs.ng << std::endl;
    std::exit(EXIT_FAILURE);
  }
  if ((multilevel) && (mesh_indcs.ng % 2 != 0)) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
      << "Number of ghost zones must be divisible by two for SMR/AMR calculations, "
      << "but nghost=" << mesh_indcs.ng << std::endl;
    std::exit(EXIT_FAILURE);
  }

  // passed error checks, compute grid spacing in (virtual) mesh grid
  mesh_size.dx1 = (mesh_size.x1max-mesh_size.x1min)/static_cast<Real>(mesh_indcs.nx1);
  mesh_size.dx2 = (mesh_size.x2max-mesh_size.x2min)/static_cast<Real>(mesh_indcs.nx2);
  mesh_size.dx3 = (mesh_size.x3max-mesh_size.x3min)/static_cast<Real>(mesh_indcs.nx3);

  // Read # of cells in MeshBlock from input parameters, error check
  mb_indcs.nx1 = pin->GetOrAddInteger("meshblock", "nx1", mesh_indcs.nx1);
  if (multi_d) {
    mb_indcs.nx2 = pin->GetOrAddInteger("meshblock", "nx2", mesh_indcs.nx2);
  } else {
    mb_indcs.nx2 = mesh_indcs.nx2;
  }
  if (three_d) {
    mb_indcs.nx3 = pin->GetOrAddInteger("meshblock", "nx3", mesh_indcs.nx3);
  } else {
    mb_indcs.nx3 = mesh_indcs.nx3;
  }
  repro::tile_nx2 = mb_indcs.nx2;   // (layout_invariant_mode = tile: HistSums)
  // tile: fixed N x N (x2, x3) tiles of the mesh in place of MeshBlocks (repro::tile_n;
  // one MeshBlock along x1, checked by rad_vet). <mesh>/layout_tile default on a fresh
  // start: 16, so every layout of whole 16 x 16 tiles gives the same answer (8: as many
  // Krylov iterations, +18 % passes on star3d_sp); the square lateral MeshBlock where
  // such tiles do not fit (not a multiple of 16, more than one
  // MeshBlock along x1, SMR/AMR, an odd periodic line of MeshBlocks).
  // Recorded; without it (older restart files) the MeshBlock is the tile. A tile of
  // the MeshBlock's size is the MeshBlock (tile_n 0: the same sums and preconditioner).
  if (layout_invariant && repro::block_mode) {
    const int b2 = mb_indcs.nx2, b3 = three_d ? mb_indcs.nx3 : b2;
    if (lay_blk && b3 == b2) {
      pin->SetInteger("mesh", "layout_tile", b2);
    } else if (!global_variable::restart_run &&
               !pin->DoesParameterExist("mesh", "layout_tile")) {
      constexpr int nd = 16;   // (the fresh default tile)
      bool fit = multi_d && !multilevel && mesh_indcs.nx1 == mb_indcs.nx1 &&
                 b2 % nd == 0 && b3 % nd == 0;
      for (int d = 2; d <= (three_d ? 3 : 2) && multi_d && !use_cubed_sphere; ++d) {
        const int b = (d == 2) ? b2 : b3;
        const int nb = ((d == 2) ? mesh_indcs.nx2 : mesh_indcs.nx3)/b;
        const auto f = (d == 2) ? BoundaryFace::inner_x2 : BoundaryFace::inner_x3;
        if (mesh_bcs[f] == BoundaryFlag::periodic && b > nd && nb > 1 && nb % 2 == 1) {
          fit = false;
        }
      }
      if (fit || b3 == b2) {
        pin->SetInteger("mesh", "layout_tile", fit ? nd : b2);
        recipe::Log("<mesh>/layout_tile = " + std::to_string(fit ? nd : b2) +
                    (fit ? " (fresh default)" : " (fresh default: the MeshBlock, 16 x 16 "
                     "tiles do not fit its layout)"));
      }
    }
    const int nt = (pin->DoesParameterExist("mesh", "layout_tile") && !lay_blk) ?
                   pin->GetInteger("mesh", "layout_tile") : 0;
    if (nt != 0 && (nt < 1 || b2 % nt != 0 || b3 % nt != 0)) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "<mesh>/layout_tile " << nt << " must divide meshblock "
                << "nx2 and nx3 (" << b2 << ", " << b3 << "): name the new lateral "
                << "MeshBlock size" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    repro::tile_n = (nt == b2 && nt == b3) ? 0 : nt;
    // <mesh>/layout_tile_x1 L: x1 segments of L cells in the tiles (repro::tile_n1), so
    // every split along x1 into whole segments gives the same answer (rad_vet: FATAL
    // when unset with several MeshBlocks along x1); 0 or the single MeshBlock's nx1:
    // the MeshBlock's x1 extent
    if (pin->DoesParameterExist("mesh", "layout_tile_x1")) {
      const int l1 = pin->GetInteger("mesh", "layout_tile_x1");
      if (l1 < 0 || (l1 > 0 && mb_indcs.nx1 % l1 != 0)) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "<mesh>/layout_tile_x1 " << l1 << " must divide "
                  << "meshblock nx1 (" << mb_indcs.nx1 << ")" << std::endl;
        std::exit(EXIT_FAILURE);
      }
      repro::tile_n1 = (l1 == mesh_indcs.nx1) ? 0 : l1;
    }
  }

  // error check consistency of the block and mesh
  if (mesh_indcs.nx1 % mb_indcs.nx1 != 0 ||
      mesh_indcs.nx2 % mb_indcs.nx2 != 0 ||
      mesh_indcs.nx3 % mb_indcs.nx3 != 0) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "Mesh must be evenly divisible by MeshBlocks" << std::endl
              << "Check Mesh and MeshBlock dimensions in input file" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  if ((mb_indcs.nx1 < 4) ||
      (mb_indcs.nx2 < 4 && multi_d) ||
      (mb_indcs.nx3 < 4 && three_d) ) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "MeshBlock must be >= 4 cells in each active dimension" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  if ( (multilevel) &&
      ((mb_indcs.nx1 %2 != 0) ||
       (mb_indcs.nx2 %2 != 0 && multi_d) ||
       (mb_indcs.nx3 %2 != 0 && three_d)) ) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
      << "Number of cells in MeshBlock must be divisible by two in each dimension for "
      << "SMR/AMR calculations." << std::endl;
    std::exit(EXIT_FAILURE);
  }
  int32_t num_mb3 = mesh_indcs.nx3 / mb_indcs.nx3;
  if ( (use_polar_boundary) &&
         (num_mb3 %2 != 0 && multi_d) ) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
      << "Number of cells in MeshBlock must be divisible by two in x3 dimension for "
      << "polar boundaries." << std::endl;
    std::exit(EXIT_FAILURE);
  }

  // initialize indices for Mesh cells, MeshBlock cells, and MeshBlock coarse cells
  mb_indcs.ng  = mesh_indcs.ng;
  mb_indcs.cnx1 = mb_indcs.nx1/2;
  mb_indcs.cnx2 = std::max(1,(mb_indcs.nx2/2));
  mb_indcs.cnx3 = std::max(1,(mb_indcs.nx3/2));

  mesh_indcs.is = mesh_indcs.ng;
  mb_indcs.is   = mb_indcs.ng;
  mb_indcs.cis  = mb_indcs.ng;

  mesh_indcs.ie = mesh_indcs.is + mesh_indcs.nx1 - 1;
  mb_indcs.ie   = mb_indcs.is + mb_indcs.nx1 - 1;
  mb_indcs.cie  = mb_indcs.cis + mb_indcs.cnx1 - 1;

  if (multi_d) {
    mesh_indcs.js = mesh_indcs.ng;
    mb_indcs.js   = mb_indcs.ng;
    mb_indcs.cjs  = mb_indcs.ng;

    mesh_indcs.je = mesh_indcs.js + mesh_indcs.nx2 - 1;
    mb_indcs.je   = mb_indcs.js + mb_indcs.nx2 - 1;
    mb_indcs.cje  = mb_indcs.cjs + mb_indcs.cnx2 - 1;
  } else {
    mesh_indcs.js = 0;
    mb_indcs.js   = 0;
    mb_indcs.cjs  = 0;

    mesh_indcs.je = 0;
    mb_indcs.je   = 0;
    mb_indcs.cje  = 0;
  }

  if (three_d) {
    mesh_indcs.ks = mesh_indcs.ng;
    mb_indcs.ks   = mb_indcs.ng;
    mb_indcs.cks  = mb_indcs.ng;

    mesh_indcs.ke = mesh_indcs.ks + mesh_indcs.nx3 - 1;
    mb_indcs.ke   = mb_indcs.ks + mb_indcs.nx3 - 1;
    mb_indcs.cke  = mb_indcs.cks + mb_indcs.cnx3 - 1;
  } else {
    mesh_indcs.ks = 0;
    mb_indcs.ks   = 0;
    mb_indcs.cks  = 0;

    mesh_indcs.ke = 0;
    mb_indcs.ke   = 0;
    mb_indcs.cke  = 0;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void Mesh::CsPanelCheck
//! \brief the gnomonic chart of a panel ends at xi = +-pi/2. A panel side of nx cells
//! (90/nx degrees each) puts the outer face of ghost ng there when nx <= 2 ng: tan
//! diverges and the ghosts' coordinates, areas and potentials are undefined (NaN in the
//! ghosts, e.g. deep_hot_jupiter_rt's initial energy). who: the key that set nx.

void Mesh::CsPanelCheck(const int nx, const char *who) const {
  if (nx > 2*mesh_indcs.ng) return;
  std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
            << "Cubed sphere: a panel side of " << nx << " cells (" << who
            << ") puts the outer face of ghost " << mesh_indcs.ng
            << " on the gnomonic chart's edge (xi = pi/2); use more than 2 nghost = "
            << 2*mesh_indcs.ng << " cells" << std::endl;
  std::exit(EXIT_FAILURE);
}

//----------------------------------------------------------------------------------------
// destructor

Mesh::~Mesh() {
  delete [] cost_eachmb;
  delete [] rank_eachmb;
  delete [] lloc_eachmb;
  delete [] gids_eachrank;
  delete [] nmb_eachrank;
  delete play;
  delete pmb_pack;
  if (multilevel) {
    delete pmr;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void Mesh::PrintMeshDiagnostics
// \brief prints information about mesh structure, always called at start of every
// calculation at end of BuildTree

void Mesh::PrintMeshDiagnostics() {
  std::cout << std::endl;
  if (use_cubed_sphere) {
    std::cout <<"Cubed sphere: Root grid = "<< npanels <<" x "<< nmb_rootx1
              <<" x ("<< nmb_rootx2 <<" x "<< nmb_rootx3 <<")"
              <<" MeshBlocks"<< std::endl;
  } else {
  std::cout <<"Root grid = "<< nmb_rootx1 <<" x "<< nmb_rootx2 <<" x "<< nmb_rootx3
            <<" MeshBlocks"<< std::endl;
  }
  std::cout <<"Total number of MeshBlocks = " << nmb_total << std::endl;
  std::cout <<"Number of logical  levels of refinement = "<< max_level
            <<" (" << (max_level + 1) << " levels total)" << std::endl;
  std::cout <<"Number of physical levels of refinement = "<< (max_level - root_level)
            <<" (" << (max_level - root_level + 1) << " levels total)" << std::endl;

  // if more than one physical level: compute/output # of blocks and cost per level
  if ((max_level - root_level) > 1) {
    int nb_per_plevel[max_level];      // NOLINT(runtime/arrays)
    float cost_per_plevel[max_level];  // NOLINT(runtime/arrays)
    for (int i=0; i<max_level; ++i) {
      nb_per_plevel[i] = 0;
      cost_per_plevel[i] = 0.0;
    }
    for (int i=0; i<nmb_total; i++) {
      nb_per_plevel[(lloc_eachmb[i].level - root_level)]++;
      cost_per_plevel[(lloc_eachmb[i].level - root_level)] += cost_eachmb[i];
    }
    for (int i=root_level; i<=max_level; i++) {
      if (nb_per_plevel[i-root_level] != 0) {
        std::cout << "  Physical level = " << i-root_level << " (logical level = " << i
                  << "): " << nb_per_plevel[i-root_level] << " MeshBlocks, cost = "
                  << cost_per_plevel[i-root_level] <<  std::endl;
      }
    }
  }

  std::cout << "Number of parallel ranks = " << global_variable::nranks << std::endl;
  // if more than one rank: compute/output # of blocks and cost per rank
  if (global_variable::nranks > 1) {
    int nb_per_rank[global_variable::nranks];    // NOLINT(runtime/arrays)
    int cost_per_rank[global_variable::nranks];  // NOLINT(runtime/arrays)
    for (int i=0; i<global_variable::nranks; ++i) {
      nb_per_rank[i] = 0;
      cost_per_rank[i] = 0;
    }
    for (int i=0; i<nmb_total; i++) {
      nb_per_rank[rank_eachmb[i]]++;
      cost_per_rank[rank_eachmb[i]] += cost_eachmb[i];
    }
    int mincost = std::numeric_limits<int>::max();
    int maxcost = 0, totalcost = 0;
    for (int i=0; i<global_variable::nranks; ++i) {
      std::cout << "  Rank = " << i << ": " << nb_per_rank[i] <<" MeshBlocks, cost = "
                << cost_per_rank[i] << std::endl;
      mincost = std::min(mincost,cost_per_rank[i]);
      maxcost = std::max(maxcost,cost_per_rank[i]);
      totalcost += cost_per_rank[i];
    }

    // output normalized costs per rank
    std::cout << "Load Balancing:" << std::endl;
    std::cout << "  Maximum normalized cost = "
      << static_cast<float>(maxcost)/static_cast<float>(mincost) << ", Average = "
      << static_cast<float>(totalcost)/static_cast<float>(global_variable::nranks*mincost)
      << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void Mesh::WriteMeshStructure(int ndim)
// \brief writes file containing MeshBlock positions and sizes that can be used to create
// plots using 'plot_mesh.py' script. Only works for 2D/3D data. Called from main if
// '-m' option is given on command line.

void Mesh::WriteMeshStructure() {
  if (one_d) {
    std::cout << "WARNING in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "Mesh only 1D, so no 'mesh_structure.dat' file produced" << std::endl;
    return;
  }

  FILE *fp = nullptr;
  if ((fp = std::fopen("mesh_structure.dat","wb")) == nullptr) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
        << std::endl << "Cannot open 'mesh_structure.dat' file for output" << std::endl;
    std::exit(EXIT_FAILURE);
  }

  for (int i=root_level; i<=max_level; i++) {
    for (int j=0; j<nmb_total; j++) {
      if (lloc_eachmb[j].level == i) {
        MeshBlock block(this->pmb_pack, j, 1);
        std::int32_t &lx1 = lloc_eachmb[j].lx1;
        std::int32_t &lx2 = lloc_eachmb[j].lx2;
        std::int32_t &lx3 = lloc_eachmb[j].lx3;
        std::fprintf(fp,"#MeshBlock %d on rank=%d with cost=%g\n", j, rank_eachmb[j],
                     cost_eachmb[j]);
        std::fprintf(
            fp,"#  Logical level %d, location = (%" PRId32 " %" PRId32 " %" PRId32")\n",
            lloc_eachmb[j].level, lx1, lx2, lx3);
        if (two_d) { // 2D
          Real &x1min = block.mb_size.h_view(0).x1min;
          Real &x1max = block.mb_size.h_view(0).x1max;
          Real &x2min = block.mb_size.h_view(0).x2min;
          Real &x2max = block.mb_size.h_view(0).x2max;
          std::fprintf(fp,"%g %g\n", x1min, x2min);
          std::fprintf(fp,"%g %g\n", x1max, x2min);
          std::fprintf(fp,"%g %g\n", x1max, x2max);
          std::fprintf(fp,"%g %g\n", x1min, x2max);
          std::fprintf(fp,"%g %g\n", x1min, x2min);
          std::fprintf(fp,"\n\n");
        }
        if (three_d) { // 3D
          Real &x1min = block.mb_size.h_view(0).x1min;
          Real &x1max = block.mb_size.h_view(0).x1max;
          Real &x2min = block.mb_size.h_view(0).x2min;
          Real &x2max = block.mb_size.h_view(0).x2max;
          Real &x3min = block.mb_size.h_view(0).x3min;
          Real &x3max = block.mb_size.h_view(0).x3max;
          std::fprintf(fp,"%g %g %g\n", x1min, x2min, x3min);
          std::fprintf(fp,"%g %g %g\n", x1max, x2min, x3min);
          std::fprintf(fp,"%g %g %g\n", x1max, x2max, x3min);
          std::fprintf(fp,"%g %g %g\n", x1min, x2max, x3min);
          std::fprintf(fp,"%g %g %g\n", x1min, x2min, x3min);
          std::fprintf(fp,"%g %g %g\n", x1min, x2min, x3max);
          std::fprintf(fp,"%g %g %g\n", x1max, x2min, x3max);
          std::fprintf(fp,"%g %g %g\n", x1max, x2min, x3min);
          std::fprintf(fp,"%g %g %g\n", x1max, x2min, x3max);
          std::fprintf(fp,"%g %g %g\n", x1max, x2max, x3max);
          std::fprintf(fp,"%g %g %g\n", x1max, x2max, x3min);
          std::fprintf(fp,"%g %g %g\n", x1max, x2max, x3max);
          std::fprintf(fp,"%g %g %g\n", x1min, x2max, x3max);
          std::fprintf(fp,"%g %g %g\n", x1min, x2max, x3min);
          std::fprintf(fp,"%g %g %g\n", x1min, x2max, x3max);
          std::fprintf(fp,"%g %g %g\n", x1min, x2min, x3max);
          std::fprintf(fp,"%g %g %g\n", x1min, x2min, x3min);
          std::fprintf(fp, "\n\n");
        }
      }
    }
  }
  std::fclose(fp);
  std::cout << "See the 'mesh_structure.dat' file for MeshBlock data" << std::endl;
  std::cout << "Use 'plot_mesh.py' script to visualize data" << std::endl << std::endl;

  return;
}

//----------------------------------------------------------------------------------------
//! \fn GetBoundaryFlag(std::string input_string)
// \brief Parses input string to return scoped enumerator flag specifying boundary
// condition. Typically called in Mesh ctor and in pgen/*.cpp files.

BoundaryFlag Mesh::GetBoundaryFlag(const std::string& input_string) {
  if (input_string == "reflect") {
    return BoundaryFlag::reflect;
  } else if (input_string == "outflow") {
    return BoundaryFlag::outflow;
  } else if (input_string == "inflow") {
    return BoundaryFlag::inflow;
  } else if (input_string == "diode") {
    return BoundaryFlag::diode;
  } else if (input_string == "user") {
    return BoundaryFlag::user;
  } else if (input_string == "periodic") {
    return BoundaryFlag::periodic;
  } else if (input_string == "vacuum") {
    return BoundaryFlag::vacuum;
  } else if (input_string == "shear_periodic") {
    return BoundaryFlag::shear_periodic;
  } else if (input_string == "panel") {
    return BoundaryFlag::panel;
  } else if (input_string == "polar") {
    return BoundaryFlag::polar;
  } else if (input_string == "undef") {
    return BoundaryFlag::undef;
  } else {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "Input string = '" << input_string << "' is an invalid boundary type"
              << std::endl;
    std::exit(EXIT_FAILURE);
  }
}

//----------------------------------------------------------------------------------------
//! \fn GetBoundaryString(BoundaryFlag input_flag)
// \brief Parses enumerated type BoundaryFlag internal integer representation to return
// string describing the boundary condition. Typicall used to format descriptive errors
// or diagnostics. Inverse of GetBoundaryFlag.

std::string Mesh::GetBoundaryString(BoundaryFlag input_flag) {
  switch (input_flag) {
    case BoundaryFlag::block:  // 0
      return "block";
    case BoundaryFlag::reflect:
      return "reflect";
    case BoundaryFlag::inflow:
      return "inflow";
    case BoundaryFlag::outflow:
      return "outflow";
    case BoundaryFlag::diode:
      return "diode";
    case BoundaryFlag::user:
      return "user";
    case BoundaryFlag::periodic:
      return "periodic";
    case BoundaryFlag::shear_periodic:
      return "shear_periodic";
    case BoundaryFlag::panel:
      return "panel";
    case BoundaryFlag::polar:
      return "polar";
    case BoundaryFlag::undef:
      return "undef";
    default:
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
         << std::endl << "Input enum class BoundaryFlag=" << static_cast<int>(input_flag)
         << " is an invalid boundary type" << std::endl;
      std::exit(EXIT_FAILURE);
      break;
  }
}

//----------------------------------------------------------------------------------------
// \fn Mesh::NewTimeStep

void Mesh::NewTimeStep(const Real tlim) {
  // save old timestep
  dtold = dt;
  if (dt == std::numeric_limits<float>::max()) {
    dtold = 0.;
  }

  // cycle over all MeshBlocks on this rank and find minimum dt
  // Requires at least ONE of the physics modules to be defined.
  // limit increase in timestep to 2x old value
  dt = 2.0*dt;

  // A dt that falls off a cliff is nearly always one physics module going unstable, and
  // the cycle line alone does not say which. Keep each candidate so a collapse can name
  // its owner; the report is at the end of this function.
  Real dbg_hyd = -1.0, dbg_cnd = -1.0, dbg_vis = -1.0, dbg_src = -1.0, dbg_mhd = -1.0;
  if (pmb_pack->pmhd != nullptr) {
    dbg_mhd = (cfl_no)*(pmb_pack->pmhd->dtnew);
    if (pmb_pack->pmhd->pcond != nullptr) {
      dbg_cnd = (cfl_no)*(pmb_pack->pmhd->pcond->dtnew);
    }
    if (pmb_pack->pmhd->pvisc != nullptr) {
      dbg_vis = (cfl_no)*(pmb_pack->pmhd->pvisc->dtnew);
    }
    if (pmb_pack->pmhd->psrc != nullptr) {
      dbg_src = (cfl_no)*(pmb_pack->pmhd->psrc->dtnew);
    }
  }
  if (pmb_pack->phydro != nullptr) {
    dbg_hyd = (cfl_no)*(pmb_pack->phydro->dtnew);
    if (pmb_pack->phydro->pcond != nullptr) {
      dbg_cnd = (cfl_no)*(pmb_pack->phydro->pcond->dtnew);
    }
    if (pmb_pack->phydro->pvisc != nullptr) {
      dbg_vis = (cfl_no)*(pmb_pack->phydro->pvisc->dtnew);
    }
    if (pmb_pack->phydro->psrc != nullptr) {
      dbg_src = (cfl_no)*(pmb_pack->phydro->psrc->dtnew);
    }
  }

  // Hydro timestep
  if (pmb_pack->phydro != nullptr) {
    dt = std::min(dt, (cfl_no)*(pmb_pack->phydro->dtnew) );
    // viscosity timestep
    if (pmb_pack->phydro->pvisc != nullptr) {
      dt = std::min(dt, (cfl_no)*(pmb_pack->phydro->pvisc->dtnew) );
    }
    // thermal conduction timestep
    if (pmb_pack->phydro->pcond != nullptr) {
      dt = std::min(dt, (cfl_no)*(pmb_pack->phydro->pcond->dtnew) );
    }
    // source terms timestep
    if (pmb_pack->phydro->psrc != nullptr) {
      dt = std::min(dt, (cfl_no)*(pmb_pack->phydro->psrc->dtnew) );
    }
  }
  // MHD timestep
  if (pmb_pack->pmhd != nullptr) {
    dt = std::min(dt, (cfl_no)*(pmb_pack->pmhd->dtnew) );
    // viscosity timestep
    if (pmb_pack->pmhd->pvisc != nullptr) {
      dt = std::min(dt, (cfl_no)*(pmb_pack->pmhd->pvisc->dtnew) );
    }
    // resistivity timestep
    if (pmb_pack->pmhd->presist != nullptr) {
      if (pmb_pack->pmhd->presist->use_rkg_sts) {
        // with <mhd>/rkg_dt_safety dtnew is already safety x the forward-Euler
        // limit; the hyperbolic CFL number does not apply to it
        dt_diff = (pmb_pack->pmhd->presist->rkg_dt_fe) ? (pmb_pack->pmhd->presist->dtnew)
                  : (cfl_no)*(pmb_pack->pmhd->presist->dtnew);
      } else {
        dt = std::min(dt, (cfl_no)*(pmb_pack->pmhd->presist->dtnew) );
      }
    }
    // thermal conduction timestep
    if (pmb_pack->pmhd->pcond != nullptr) {
      dt = std::min(dt, (cfl_no)*(pmb_pack->pmhd->pcond->dtnew) );
    }
    // source terms timestep
    if (pmb_pack->pmhd->psrc != nullptr) {
      dt = std::min(dt, (cfl_no)*(pmb_pack->pmhd->psrc->dtnew) );
    }
  }
  // z4c timestep
  if (pmb_pack->pz4c != nullptr) {
    dt = std::min(dt, (cfl_no)*(pmb_pack->pz4c->dtnew) );
  }
  // Radiation timestep
  if (pmb_pack->prad != nullptr) {
    dt = std::min(dt, (cfl_no)*(pmb_pack->prad->dtnew) );
  }
  // rad_vet timestep. Only folded in when the module owns the mesh step (sub-cycling
  // off, or nothing else sets a dt); its own <rad_vet>/cfl_rad is already in dtnew, so
  // <time>/cfl_number is NOT applied a second time here.
  if (pmb_pack->pradvet != nullptr) {
    if (pmb_pack->pradvet->sets_mesh_dt) {
      dt = std::min(dt, (pmb_pack->pradvet->dtnew) );
    }
  }
  // Particles timestep
  if (pmb_pack->ppart != nullptr) {
    dt = std::min(dt, (pmb_pack->ppart->dtnew) );
  }

#if MPI_PARALLEL_ENABLED
  // get minimum dt over all MPI ranks
  MPI_Allreduce(MPI_IN_PLACE, &dt, 1, MPI_ATHENA_REAL, MPI_MIN, MPI_COMM_WORLD);
  if (pmb_pack->pmhd != nullptr) {
    if (pmb_pack->pmhd->presist != nullptr) {
      if (pmb_pack->pmhd->presist->use_rkg_sts) {
        MPI_Allreduce(MPI_IN_PLACE, &dt_diff, 1, MPI_ATHENA_REAL, MPI_MIN,
                      MPI_COMM_WORLD);
      }
    }
  }
#endif

  // A non-finite fluid state (hydro and MHD NewTimeStep flag it with dtnew = -1, see the
  // NON-FINITE GUARD there) or any non-finite / non-positive dt: stop here, with the
  // cell, instead of stepping on with a dt set by the cells that are still finite.
  if (!(dt > 0.0) || !std::isfinite(dt)) {
    if (pmb_pack->phydro != nullptr && !(pmb_pack->phydro->dtnew > 0.0)) {
      hydro::Hydro *ph = pmb_pack->phydro;
      std::cout << "### non-finite hydro state at cycle=" << ncycle << " time=" << time
                << " cell (m,k,j,i) = (" << ph->dtnew_m << "," << ph->dtnew_k << ","
                << ph->dtnew_j << "," << ph->dtnew_i << ") gid = "
                << (pmb_pack->gids + std::max(ph->dtnew_m, 0)) << " rank "
                << global_variable::my_rank;
      if (ph->dt_diag_valid) {
        auto &dd = ph->dt_diag.h_view;
        std::cout << " r=" << dd(0) << " rho=" << dd(1) << " T=" << dd(2)
                  << " p=" << dd(3) << " v=(" << dd(5) << "," << dd(6) << ","
                  << dd(7) << ")";
      }
      std::cout << std::endl;
    }
    // the same for MHD (mhd_newdt.cpp has the same NON-FINITE GUARD)
    if (pmb_pack->pmhd != nullptr && !(pmb_pack->pmhd->dtnew > 0.0)) {
      mhd::MHD *pq = pmb_pack->pmhd;
      std::cout << "### non-finite mhd state at cycle=" << ncycle << " time=" << time
                << " cell (m,k,j,i) = (" << pq->dtnew_m << "," << pq->dtnew_k << ","
                << pq->dtnew_j << "," << pq->dtnew_i << ") gid = "
                << (pmb_pack->gids + std::max(pq->dtnew_m, 0)) << " rank "
                << global_variable::my_rank;
      if (pq->dt_diag_valid) {
        auto &dd = pq->dt_diag.h_view;
        std::cout << " r=" << dd(0) << " rho=" << dd(1) << " T=" << dd(2)
                  << " p=" << dd(3) << " |B|^2=" << dd(4) << " v=(" << dd(6) << ","
                  << dd(7) << "," << dd(8) << ")";
      }
      std::cout << std::endl;
    }
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "dt = " << dt << " at cycle " << ncycle << " time " << time
              << ": non-finite or non-positive time step (rank "
              << global_variable::my_rank << ")" << std::endl;
    std::exit(EXIT_FAILURE);
  }

  // If dt just collapsed, say which module owns it. Only the rank holding the
  // global minimum reports, so the components printed are the ones that actually set
  // dt; every other rank's candidates are larger and would mislead. At most 20 lines.
  {
    static int ndbg = 0;
    // <time>/dt_collapse_med: dt against the running median of 100 dt
    bool med_hit = false;
    if (dt_collapse_med > 0.0) {
      if (dt_hist_.empty()) dt_hist_.assign(100, 0.0);
      if (dt_hist_n_ >= 20) {
        const int nh = std::min(dt_hist_n_, 100);
        std::vector<Real> w(dt_hist_.begin(), dt_hist_.begin() + nh);
        std::nth_element(w.begin(), w.begin() + nh/2, w.end());
        const Real med = w[nh/2];
        if (dt < med/dt_collapse_med) {
          if (!dt_med_latch_) {
            med_hit = true;
            dt_med_latch_ = true;
            std::cout << "### dt COLLAPSE (median) cycle=" << ncycle << " time=" << time
                      << " dt=" << dt << " < median(last " << nh << " dt)=" << med
                      << " / " << dt_collapse_med << std::endl;
          }
        } else if (dt > 0.5*med) {
          dt_med_latch_ = false;
        }
      }
      if (!dt_med_latch_) {   // a collapsed episode does not pull the median down
        dt_hist_[dt_hist_n_ % 100] = dt;
        ++dt_hist_n_;
      }
    }
    if (((dtold > 0.0 && dt < 0.25*dtold) || med_hit) && ndbg < 20) {
      Real mine = std::numeric_limits<Real>::max();
      if (dbg_hyd > 0.0) mine = std::min(mine, dbg_hyd);
      if (dbg_mhd > 0.0) mine = std::min(mine, dbg_mhd);
      if (dbg_cnd > 0.0) mine = std::min(mine, dbg_cnd);
      if (dbg_vis > 0.0) mine = std::min(mine, dbg_vis);
      if (dbg_src > 0.0) mine = std::min(mine, dbg_src);
      if (mine <= dt) {
        ++ndbg;
        std::cout << "### dt COLLAPSE cycle=" << ncycle << " time=" << time
                  << " dtold=" << dtold << " dt=" << dt
                  << " | hydro=" << dbg_hyd << " mhd=" << dbg_mhd
                  << " cond=" << dbg_cnd
                  << " visc=" << dbg_vis << " srcterms=" << dbg_src
                  << "  (rank " << global_variable::my_rank << ")" << std::endl;
        // the HYDRO cell, when hydro is what collapsed: a bare number says nothing
        // about which cell to look at, and 18 of I4's collapses printed exactly that
        if (pmb_pack->phydro != nullptr && dbg_hyd > 0.0 && dbg_hyd <= dt) {
          hydro::Hydro *ph = pmb_pack->phydro;
          std::cout << "    hydro dt is set by cell (m,k,j,i) = (" << ph->dtnew_m << ","
                    << ph->dtnew_k << "," << ph->dtnew_j << "," << ph->dtnew_i << ")"
                    << " gid = " << (pmb_pack->gids + std::max(ph->dtnew_m, 0))
                    << std::endl;
          if (ph->dt_diag_valid) {
            auto &h = ph->dt_diag;
            std::cout << "    r=" << h.h_view(0) << " rho=" << h.h_view(1)
                      << " T=" << h.h_view(2) << " p=" << h.h_view(3)
                      << " cs=" << h.h_view(4) << " v=(" << h.h_view(5) << ","
                      << h.h_view(6) << "," << h.h_view(7) << ")" << std::endl;
          }
        }
        // the MHD cell, when MHD is what collapsed: same question, and on an MHD run
        // the answer is usually one cell whose plasma beta has gone to nothing
        if (pmb_pack->pmhd != nullptr && dbg_mhd > 0.0 && dbg_mhd <= dt) {
          mhd::MHD *pm = pmb_pack->pmhd;
          std::cout << "    mhd dt is set by cell (m,k,j,i) = (" << pm->dtnew_m << ","
                    << pm->dtnew_k << "," << pm->dtnew_j << "," << pm->dtnew_i << ")"
                    << " gid = " << (pmb_pack->gids + std::max(pm->dtnew_m, 0))
                    << std::endl;
          if (pm->dt_diag_valid) {
            auto &b = pm->dt_diag;
            std::cout << "    r=" << b.h_view(0) << " rho=" << b.h_view(1)
                      << " T=" << b.h_view(2) << " p=" << b.h_view(3)
                      << " |B|^2=" << b.h_view(4) << " beta=" << b.h_view(5)
                      << " cf=" << b.h_view(9) << std::endl
                      << "    v=(" << b.h_view(6) << "," << b.h_view(7) << ","
                      << b.h_view(8) << ")" << std::endl;
          }
        }
        Conduction *pc = (pmb_pack->phydro != nullptr) ? pmb_pack->phydro->pcond
                       : ((pmb_pack->pmhd != nullptr) ? pmb_pack->pmhd->pcond : nullptr);
        if (pc != nullptr && dbg_cnd > 0.0 && dbg_cnd <= dt) {
          std::cout << "    conduction dt is set by cell (m,k,j,i) = ("
                    << pc->dtnew_m << "," << pc->dtnew_k << "," << pc->dtnew_j
                    << "," << pc->dtnew_i << ")" << std::endl;
          if (pc->dt_diag_valid) {
            auto &d = pc->dt_diag;
            std::cout << "    r=" << d.h_view(0) << " rho=" << d.h_view(1)
                      << " T=" << d.h_view(2) << " p=" << d.h_view(3)
                      << " kappa_R=" << d.h_view(4) << " kappa_rad=" << d.h_view(5)
                      << " rho*cv=" << d.h_view(6) << std::endl
                      << "    w=" << d.h_view(7) << "," << d.h_view(8)
                      << " tau=" << d.h_view(9) << "," << d.h_view(10)
                      << " s1=" << d.h_view(11) << " F_free=" << d.h_view(15)
                      << " | dt1="
                      << (pc->rad_implicit_x1 ? std::string("x1 implicit")
                          : std::to_string(cfl_no*d.h_view(12)))
                      << " dt2="
                      << (pc->rad_cap_ang > 0.0 ? std::string("capped")
                          : std::to_string(cfl_no*d.h_view(13)))
                      << " dt3="
                      << (pc->rad_cap_ang > 0.0 ? std::string("capped")
                          : std::to_string(cfl_no*d.h_view(14))) << std::endl;
          }
        }
      }
    }
  }

  // fin4-dtretry: the cap a dt-retry left (driver/dt_retry.cpp; none = -1, and then dt is
  // untouched, bit for bit)
  dt_uncapped = dt;
  if (dt_cap > 0.0 && dt > dt_cap) {
    dt = dt_cap;
    // (TEST env VET_DT_ALT = a: the steps at the cap are 1 + a and 1 - a of it in turn)
    if (const char *a = std::getenv("VET_DT_ALT")) {dt *= 1.0 + ((ncycle % 2) ? -1.0 : 1.0)*std::atof(a);}
  }
  // (TEST env TRK_SW = N, TRK_SR = R: from cycle N on every step is R caps, without the growth
  // limit: arms that share their first N cycles bit for bit)
  const char *sw_ = std::getenv("TRK_SW"), *sr_ = std::getenv("TRK_SR");
  if (sw_ != nullptr && sr_ != nullptr && dt_cap > 0.0 && ncycle >= std::atoi(sw_)) {
    dt = std::atof(sr_)*dt_cap;
  }

  // vet_gd_rotate_dt + vet_gd_rotate_align: land on the rotation times
  if (pmb_pack->pradvet != nullptr) {
    dt = pmb_pack->pradvet->RotAlignDt(time, dt);
  }

  // limit last time step to stop at tlim *exactly*
  if ( (time < tlim) && ((time + dt) > tlim) ) {
    dt = tlim - time;
  }

  return;
}

//----------------------------------------------------------------------------------------
// \fn Mesh::AddCoordinatesAndPhysics

void Mesh::AddCoordinatesAndPhysics(ParameterInput *pinput) {
  // cycle over MeshBlockPacks on this rank and add Coordinates and Physics
  for (int n=0; n<nmb_packs_thisrank; ++n) {
    pmb_pack->AddCoordinates(pinput);
    pmb_pack->AddPhysics(pinput);
  }
  if (layered) LayerCheck(pmb_pack);

  // Determine total number of particles across all ranks
  particles::Particles *ppart = pmb_pack->ppart;
  if (ppart != nullptr) {
    nprtcl_thisrank = 0;
    for (int n=0; n<nmb_packs_thisrank; ++n) {
      nprtcl_thisrank += pmb_pack->ppart->nprtcl_thispack;
    }
    nprtcl_eachrank = new int[global_variable::nranks];
    nprtcl_eachrank[global_variable::my_rank] = nprtcl_thisrank;
#if MPI_PARALLEL_ENABLED
    // Share number of particles on each rank with all ranks
    MPI_Allgather(&nprtcl_thisrank,1,MPI_INT,nprtcl_eachrank,1,MPI_INT,MPI_COMM_WORLD);
#endif
    for (int n=0; n<global_variable::nranks; ++n) {
      nprtcl_total += nprtcl_eachrank[n];
    }
    // Assign particle IDs
    if (pmb_pack->ppart != nullptr) {
      pmb_pack->ppart->CreateParticleTags(pinput);
    }
  }

  // Call RefinementCriteria constructor to enroll various criteria
  // can only be done after the physics modules have been constructed
  if (adaptive) {
    pmr->pmrc = new RefinementCriteria(this, pinput);
  }
}
