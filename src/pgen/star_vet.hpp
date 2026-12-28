//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file star_vet.hpp
//! \brief the star_vet problem generator's shared state and helpers (namespace star):
//! star_vet.cpp (the setup, gravity, sponge), star_vet_column.cpp (the initial column),
//! star_vet_bc.cpp (x1 boundaries), star_vet_mlt.cpp (the MLT flux), star_vet_ic.cpp (the
//! initial state and its passes, seed field, N^2 band), star_vet_io.cpp (history, restart
//! payload, final)

#ifndef PGEN_STAR_VET_HPP_
#define PGEN_STAR_VET_HPP_


#include <math.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"
#include "coordinates/coordinates.hpp"
#include "mesh/mesh.hpp"
#include "eos/eos.hpp"
#include "hydro/hydro.hpp"
#include "hydro/hydro_am.hpp"
#include "mhd/mhd.hpp"
#include "outputs/outputs.hpp"
#include "utils/wb_background.hpp"
#include "coordinates/cubed_sphere.hpp"
#include "coordinates/cell_locations.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rad_vet_closure.hpp"
#include "rad_vet/matter/rad_vet_opacity.hpp"
#include "rad_vet/matter/rad_vet_kirch.hpp"
#include "rad_vet/closure/rays/ray_segment.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "units/units.hpp"
#include "pgen/pgen.hpp"
#include "pgen/star_drive.hpp"
#include "driver/dt_retry.hpp"
#include "utils/eint_from_cons.hpp"
#include "utils/imex_sdirk2.hpp"
#include "utils/repro_sum.hpp"
#include "utils/p_ledger.hpp"
#include "utils/recipe.hpp"
#include "utils/x1_rows.hpp"

namespace star {
// the initial column on a uniform fine radial grid (device), read by the x1 BCs
inline DvceArray1D<Real> star_rho_, star_eint_;
inline Real star_rlo_ = 0.0, star_dr_ = 1.0;
inline int star_nf_ = 0;
inline Real star_gm_ = 0.0, star_rin_ = 1.0, star_rint_ = 0.0, star_fin_ = 0.0;
// problem/star_gm_column: the gravity of the initial column's enclosed mass, a static
// monopole: star_gmr_ = G m(r) = star_gm + G int_{r_in}^{r} 4 pi r'^2 rho dr',
// star_phig_ = Phi(r) = int_{r_in}^{r} G m/r'^2 dr', on the fine grid (false: the point
// mass star_gm)
inline bool star_gmc_ = false;
inline DvceArray1D<Real> star_phig_, star_gmr_;
inline Real star_sp_rate_ = 0.0, star_sp_r0_ = 0.0, star_rtop_ = 1.0;
inline DvceArray3D<Real> star_min_;   // (the top inflow mass flux removed, StarWallFlux)
// problem/star_bc_outer = hse (star_bhse_): the top ghosts continue the last active cell
// in hydrostatic balance (StarBC), T held.  star_sponge_mode = radial (star_sp_rad_): the
// top sponge damps v_r only.
// The sponge takes the integrating-factor form of the SSP-RK stages (2nd order in time,
// weights >= 0; star_sponge_form = lawson)
inline bool star_bhse_ = false;
inline bool star_sp_rad_ = false;
// star_sponge_dmax: the sponge also acts, at its full rate, on cells with rho below it
inline Real star_sp_dmax_ = 0.0;
// deviation-form Rayleigh damping layer above the inner wall (problem/star_damp_*,
// default off; StarDamp): over r_in .. r_in + D the momenta relax to 0 (the kinetic
// energy stays as heat) and the lateral deviations of rho and the total energy from their
// shell means to 0 (the means, so every shell's mass and energy, are kept), at the rate
// gmax sin^2(pi/2 (r_in + D - r)/D)
inline bool star_dmp_ = false;
inline int star_dmp_g1_ = -1;            // the layer's last global x1 index
inline DvceArray1D<Real> star_dmp_rt_;   // the rate per global x1 index g = i + nx1 lx1
inline std::vector<Real> star_dmp_rth_;  // (host copy of the rates)
// problem/star_ic_balance: the discretely balanced initial cells (the global column:
// all x1 cells incl. the end ghosts, index i + nx1 lx1; laterally uniform); rho and e_int
// also of a seeded star_ic_profile (StarN2Compute)
inline bool star_bal_ = false;
// StarIcEquil: the previous round's T; its divergence watch: the first round's residual,
// the rounds in a row above it
inline std::vector<Real> star_eq_tprev_;
inline Real star_eq_cfirst_ = 0.0;
inline int star_eq_nbad_ = 0;
inline DvceArray1D<Real> star_bd_, star_be_;
inline void StarSetColumn(const std::vector<Real> &d, const std::vector<Real> &e) {
  Kokkos::realloc(star_bd_, d.size());
  Kokkos::realloc(star_be_, e.size());
  Kokkos::deep_copy(star_bd_, HostArray1D<const Real>(d.data(), d.size()));
  Kokkos::deep_copy(star_be_, HostArray1D<const Real>(e.data(), e.size()));
}
inline DvceArray1D<int> star_x1r_;   // each MeshBlock's row along x1 (x1rows::Of)
// problem/star_ic_rad_atm_post (StarIcPost): the thin atmosphere's first
// mesh cell above R_ph (x1 index incl. ghosts) and the column's floor density
inline bool star_atp_ = false;
inline bool star_ash_ = false;   // problem/star_ic_aref_share (StarIcPost too)
// problem/star_top_diag_rmin, _rmax (test keys, read only when named): StarGravity
// prints the radial force split of the cells between them (k = ks, j = js), cycles 0-3
inline ParameterInput *star_pin_ = nullptr;   // the input (StarIcPost records a_ref)
inline int star_atp_ia_ = -1;
inline Real star_atp_dfl_ = 0.0;
// problem/star_bc_outer = outflow (star_bout_): the edge cell's rho, eint, v_t copied,
// v_r copied where it points out and 0 where it points in
inline bool star_bout_ = false;
// problem/star_bc_outer_r2 (with outflow): where the edge v_r >= 0 the ghost rho falls as
// r^-2 (the BSG reference setup's Outflow_X1)
inline bool star_bcr2_ = false;
// problem/mlt_flux_frozen: the frozen MLT flux of the IC on the x1 faces (index = face)
inline bool star_mlt_ = false;
inline DvceArray1D<Real> star_fm_;
// problem/mlt_ramp_start, mlt_ramp_time: the time-only weight w(t) on the frozen MLT
// deposit (1 before the start, cosine to 0 over the ramp time, 0 after; start < 0 = no
// ramp, w = 1 always; star_mrg_ > 0: 1 - exp(star_mrg_ (t - end)) in place of the
// cosine); star_mw_ = the w now in <rad_vet>/esrc; star_lmx_ = max over the
// x1 faces of the UNSCALED L_MLT = F_MLT r^2 Omega (the wedge's solid angle)
inline Real star_mrs_ = -1.0, star_mrt_ = 0.0, star_mw_ = 1.0, star_lmx_ = 0.0;
inline Real star_mrg_ = 0.0;
// mlt_ramp_start/_time = auto: from the column's convective growth rates at the fresh
// start; star_mr_store_: the two numbers travel in the restart file (trailer kStarRmpTag,
// the last one: start, time, tag)
inline bool star_mr_store_ = false;
inline constexpr char kStarRmpTag[8] = {'H', 'S', 'R', 'A', 'M', 'P', '0', '1'};
// (star_mrg_ > 0: its trailer, in front of kStarRlxTag)
inline constexpr char kStarRgrTag[8] = {'H', 'S', 'R', 'G', 'R', 'O', '0', '1'};
// mlt_relax_time = auto (adaptive closure): mlt_relax_turnovers x the MLT turnover at the
// sigma_max row, computed once at the fresh start (StarMltAutoScales); star_rlx_store_:
// it travels in the restart file (trailer kStarRlxTag, written in front of kStarRmpTag)
inline std::vector<Real> star_fmf_;   // the IC's F_MLT/F on the x1 faces (host)
inline Real star_rlx_auto_ = 0.0;
inline bool star_rlx_store_ = false;
inline constexpr char kStarRlxTag[8] = {'H', 'S', 'R', 'L', 'X', 'A', '0', '1'};
// the IC column's per-cell N^2 profile (StarN2Compute), computed once
struct StarN2Col {
  bool done = false;
  int is = 0, iex = -1, ipk = 0, iu0 = 0, iu1 = 0, nu = 0;
  Real smax = 0.0, med = 0.0;
  std::vector<Real> r, sg, dm, pt, dd, gg, tt, g1;
};
inline StarN2Col star_n2_;
// the seed of a fresh start (problem/star_seed*, StarSeedKeys): the keys, their defaults
// and the seeded layers (radii, l range; star_seed_band = old: one), read once for the
// initial state and for the ramp (amp = 0: no seed)
struct StarSeedBand {
  Real rlo = 0.0, rhi = 0.0;
  int lmin = 1, lmax = 1;
};
struct StarSeed {
  bool done = false, n2 = true, rad = false;
  Real amp = 0.0;
  int nk = 0;
  std::vector<StarSeedBand> lay;
};
inline StarSeed star_seed_;
// problem/mlt_closure = adaptive: the subgrid flux F_sub (x1 faces) relaxes toward
// s(r) max(0, L - L_rad - L_conv,res)/A over mlt_relax_time, updated at the start of
// every cycle: L_rad the last step's comoving luminosity (RadiationVet::StepLum),
// L_conv,res = A (<v_r h> - <rho v_r>/<rho> <h>), h = (e+p)_gas + (4/3) E + rho v^2/2:
// what the gas carries beside its mean mass flux, averaged to the face, the mean of the
// step's two ends, from shell sums over all ranks; s =
// clamp(fmlt_IC/mlt_closure_taper, 0, 1).  F_sub(t=0) = F_MLT of the IC.  star_fsub_ and
// the update clock star_ad_tl_ are restart state (the pgen block of pgen.hpp)
inline bool star_ad_ = false;
inline Real star_ad_tau_ = 1500.0, star_ad_tl_ = 0.0, star_lsub_ = 0.0;
inline int star_ad_cyc_ = -1;
inline DvceArray1D<Real> star_fsub_;
// problem/mlt_src_time = stage (star_mtc_, StarMltC): the ramp w and the adaptive esrc at
// the time t + c dt of each implicit stage (2nd order: sum b c = 1/2), else at t.
// adaptive: F_sub^n = F^{n-1} + a(t^n - t^{n-1}) (tgt - F^{n-1}), tgt the step's own, and
// the next step's stage F = F^n + a(c dt) (tgt - F^n), star_tgp_ = tgt.  star_lcp_ =
// L_conv,res at t^{n-1}, star_lrd_ = L_rad: restart state behind F_sub (hdr[1] = 2)
inline bool star_mtc_ = false;
inline DvceArray1D<Real> star_tgp_, star_lcp_;
inline std::vector<Real> star_lrd_;
inline DvceArray2D<Real> star_shs_;
inline std::vector<Real> star_tap_, star_r2o_;
// Picard counters at the previous history output (StarHist)
inline Real star_pic_n0_ = 0.0, star_pic_s0_ = 0.0;
// the open Picard window in the restart file (trailer: tag, solves, passes since the last
// history output): the first user.hst row after a restart is the continuous run's
inline constexpr char kStarPicTag[8] = {'H', 'S', 'P', 'I', 'C', 'W', '0', '1'};
inline Mesh *star_mesh_ = nullptr;   // (StarAdaptiveRstWrite: the rad_vet counters)
// problem/star_ic_equil (StarIcEquil): the discrete equilibrium of the initial state on
// the code's own operators.  star_eq_it_: the hook calls so far; star_eq_dfl_: the
// column's floor density; star_eq_a_: a_ref of the active cells (restart trailer
// kStarDicTag); star_sfac_: the star_seed factor of every cell, applied after the
// equilibrium
inline bool star_eq_ = false, star_eq_srad_ = false;
inline bool star_eq_seed_ = false, star_eq_last_ = false;
inline bool star_eq_acc_ = false;   // problem/star_ic_equil_accel
inline bool star_eq_hold_ = false;   // star_ic_equil with mlt_flux_frozen: the hold,
inline std::vector<bool> star_eq_held_;   // of the shells (cells of x1) not yet released
inline int star_eq_it_ = 0, star_eq_maxit_ = 30;
inline Real star_eq_tol_ = 1.0e-9, star_eq_dfl_ = 0.0;
inline Real star_eq_rmin_ = 0.0;   // the smallest residual so far, of round star_eq_imin_
inline int star_eq_imin_ = 0, star_eq_ibest_ = 0;   // (imin: the count of six from it)
inline Real star_eq_rgo_ = 1.0e300;   // star_eq_rmin_ at the last return to that round
inline bool star_eq_back_ = false;   // (the gas is back in round star_eq_imin_'s state:)
inline HostArray5D<Real> star_eq_bu_, star_eq_br_;   // (its gas and radiation)
inline std::vector<Real> star_eq_ba_, star_eq_bc_, star_eq_bf_;   // a_ref, Phi_eff
inline HostArray1D<Real> star_eq_bm_;   // (the hold: its scaffold)
// StarEquilMix: the last rounds' G(x) and G(x) - x; the shell means of T and E that this
// round began with
inline std::vector<std::vector<Real>> star_eq_g_, star_eq_f_;
inline std::vector<Real> star_eq_ts_, star_eq_es_;
inline std::vector<Real> star_eq_a_, star_eq_c0_, star_eq_f0_;
inline DvceArray4D<Real> star_sfac_;
inline constexpr char kStarDicTag[8] = {'H', 'S', 'D', 'I', 'C', 'E', '0', '1'};
// the trailer of a removed inner face: stripped from old restart files
inline constexpr char kStarLbcTag[8] = {'H', 'S', 'L', 'B', 'A', 'T', 'H', '1'};

//! the frozen-MLT weight w(t): a function of the time only (restart-safe)
inline Real StarMltW(const Real t) {
  if (star_mrs_ < 0.0 || t < star_mrs_) return 1.0;
  if (star_mrt_ <= 0.0 || t >= star_mrs_ + star_mrt_) return 0.0;
  if (star_mrg_ > 0.0) return -expm1(star_mrg_*(t - star_mrs_ - star_mrt_));
  return 0.5*(1.0 + cos(M_PI*(t - star_mrs_)/star_mrt_));
}
//! the stage time of the MLT source, c in t + c dt (mlt_src_time), of the hydro stage bdt
inline Real StarMltC(const Mesh *pm, const Real bdt) {
  if (!star_mtc_) return 0.0;
  const auto *pvet = pm->pmb_pack->pradvet;
  return (bdt == pvet->fref_hbeta[0]*pm->dt) ? pvet->t2_a21 + imex_sdirk2::Gamma() : 1.0;
}

//! the initial column, filled in turn by the steps of UserProblem.  Per node of the fine
//! grid (star_nf_ nodes from star_rlo_, spacing star_dr_) unless said otherwise
struct StarColumn {
  EOS_Data eos;
  Real star_tk = 1.0;             // kelvin per unit code temperature
  int cn1 = 0, cie = 0;           // global x1 cells incl. ghosts, the last active one
  std::vector<Real> gx1f, gx1v;   // global x1f (cn1 + 1), x1v (cn1)
  std::vector<Real> hr, hd, he, hF, hE, hM;   // r, rho, eint, F_r, E (< 0: none), F_MLT/F
  std::vector<Real> hTcol;        // the file's T [K] where tcol_read
  bool tcol_read = false, eft = false;        // eft: star_ic_eint_from_t
  std::vector<Real> hfr_keep, hfM_keep;       // the file's own r, F_MLT/F (per row)
  bool hatm_on = false;           // star_ic_rad_atm_force = module: a_module/a_continuum
  std::vector<Real> hatm_c, hatm_f;           // per global x1 cell; per node
  std::vector<Real> hphig;        // star_gm_column: the column's potential
};

//! the table of problem/star_ic_profile: r, T, rho, M, F_r per row, and the last row's r,
//! T, rho, g
struct StarProfile {
  std::string lfn;
  std::vector<Real> pr, pT, pd, pM, pF;
  bool gxi = false;               // star_ic_profile_gext = invsq
  Real lrmax = 0.0, ltmax = 0.0, ldmax = 0.0, lgmax = 0.0;
  void Read(ParameterInput *pin);
  void At(const Real x1, const EOS_Data &eos, const Real star_tk, Real &rho, Real &tem,
          Real &flx) const;
};

//! the trailer at the end of the pgen restart block blk: n Reals behind their tag (front)
//! or in front of it. True where it is there: its Reals into v, the trailer cut off
inline bool StarStripTrailer(std::vector<char> &blk, const char (&tag)[8], const int n,
                             Real *v, const bool front = false) {
  const std::size_t nv = n*sizeof(Real), nt = sizeof(tag) + nv;
  if (blk.size() < nt) return false;
  const char *t = blk.data() + blk.size() - nt;
  if (std::memcmp(front ? t : t + nv, &(tag[0]), sizeof(tag)) != 0) return false;
  std::memcpy(v, front ? t + sizeof(tag) : t, nv);
  blk.resize(blk.size() - nt);
  return true;
}

//! the secant iteration on x = log rho from x0 (second point x0 + 1e-6) to |res(x)| <=
//! tol: the last x and its residual
template <class F>
std::pair<Real, Real> StarSecant(Real x0, const F &res, const Real tol = 1.0e-15) {
  Real x1 = x0 + 1.0e-6;
  Real fa = res(x0), fb = res(x1);
  for (int it=0; it<60 && fabs(fb) > tol && fb != fa; ++it) {
    const Real x2 = x1 - fb*(x1 - x0)/(fb - fa);
    x0 = x1; fa = fb; x1 = x2;
    fb = res(x1);
  }
  return std::make_pair(x1, fb);
}

//! the rounds of a walked march (StarBalance, StarIcPost, StarIcEquil) end when rho moves
//! by less than kStarWalkEnd; it is said loudly when the last one still moved it by more
//! than kStarWalkTol, the residual a march accepts in a cell
constexpr Real kStarWalkEnd = 1.0e-13, kStarWalkTol = 1.0e-10;
inline void StarWalkSettled(const char *who, const Real ch) {
  if (ch <= kStarWalkTol || global_variable::my_rank != 0) return;
  std::cout << "### WARNING star_vet: " << who << ": the balanced rho still changes by "
            << ch << " in the last round: the start is not at rest to round-off"
            << std::endl;
}

//! hydrostatic balance at fixed T t on the fine grid, outward from node n0 (d[n0] kept):
//! P(d_{n+1}) + dr/2 d_{n+1} g_{n+1} = P(d_n) - dr/2 d_n g_n, g(n) the net inward
//! acceleration, x0(n) the first log d_{n+1}. From the first node without a root above
//! the floor dfl on, d = dfl. That node (-1: none) and the largest residual
template <class G, class X>
std::pair<int, Real> StarHseMarch(const EOS_Data &eos, const int n0, const Real dfl,
                                  const std::vector<Real> &t, const G &g, const X &x0,
                                  std::vector<Real> &d) {
  const int nf = static_cast<int>(d.size());
  Real rmx = 0.0, g0 = g(n0);
  for (int n=n0; n<nf-1; ++n) {
    const Real g1 = g(n + 1);
    Real e, p0, cr, ct, cv;
    eos.ThermoAt(d[n], t[n], e, p0, cr, ct, cv);
    const Real rhs = p0 - 0.5*star_dr_*d[n]*g0;
    const auto r = StarSecant(x0(n), [&](const Real lx) {
      Real p1;
      eos.ThermoAt(exp(lx), t[n+1], e, p1, cr, ct, cv);
      return (p1 + 0.5*star_dr_*exp(lx)*g1)/rhs - 1.0;
    }, 1.0e-14);
    rmx = std::max(rmx, fabs(r.second));
    if (!(rhs > 0.0) || !std::isfinite(r.first) || !(exp(r.first) > dfl)) {
      std::fill(d.begin() + n + 1, d.end(), dfl);
      return std::make_pair(n + 1, rmx);
    }
    d[n+1] = exp(r.first);
    g0 = g1;
  }
  return std::make_pair(-1, rmx);
}

//! the fine grid's (nf nodes from rlo, spacing dr) node n and weight w of r, clamped
KOKKOS_INLINE_FUNCTION
void StarProfIdx(const Real r, const Real rlo, const Real dr, const int nf, int &n,
                 Real &w) {
  const Real x = (r - rlo)/dr;
  n = static_cast<int>(floor(x));
  n = (n < 0) ? 0 : ((n > nf - 2) ? (nf - 2) : n);
  w = x - n;
  w = (w < 0.0) ? 0.0 : ((w > 1.0) ? 1.0 : w);
}

//! log-linear interpolation on the fine grid, clamped to its end nodes
KOKKOS_INLINE_FUNCTION
Real StarLogInterp(const DvceArray1D<Real> &a, const Real rlo, const Real dr,
                   const int nf, const Real r) {
  int i; Real w;
  StarProfIdx(r, rlo, dr, nf, i, w);
  return exp((1.0 - w)*log(a(i)) + w*log(a(i+1)));
}

//! F_r between two nodes: log-linear where both are > 0 (as d, e and E), linear where
//! either is 0 (the IC files have F_r = 0 rows: log gave 0 x -inf = NaN at w = 0 or 1
//! and a step to 0 one interval early)
KOKKOS_INLINE_FUNCTION
Real StarFluxInterp(const Real a, const Real b, const Real w) {
  return (a > 0.0 && b > 0.0) ? exp((1.0 - w)*log(a) + w*log(b))
                              : (1.0 - w)*a + w*b;
}

//! linear interpolation on the fine grid, clamped
KOKKOS_INLINE_FUNCTION
Real StarLinInterp(const DvceArray1D<Real> &a, const Real rlo, const Real dr,
                   const int nf, const Real r) {
  int i; Real w;
  StarProfIdx(r, rlo, dr, nf, i, w);
  return (1.0 - w)*a(i) + w*a(i+1);
}

//! (problem/star_ic_profile): a uniform deviate U in [0, 1) that depends only
//! on the GLOBAL cell index (and the key's seed): splitmix64 of the index.  Identical on
//! every layout, device and site (the per-block srand(gid)/rand() stream of the Athena++
//! pgen cannot be reproduced; only its statistics are).
KOKKOS_INLINE_FUNCTION
Real StarCellUniform(const std::uint64_t idx, const std::uint64_t seed) {
  std::uint64_t z = idx + seed*0x9E3779B97F4A7C15ULL + 0x632BE59BD9B4E019ULL;
  z = (z ^ (z >> 30))*0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27))*0x94D049BB133111EBULL;
  z = z ^ (z >> 31);
  return static_cast<Real>(z >> 11)*(1.0/9007199254740992.0);
}

[[noreturn]] inline void StarFatal(const std::string &msg, const char *file,
                                   const int line) {
  std::cout << "### FATAL ERROR in " << file << " at line " << line << std::endl
            << "star_vet: " << msg << std::endl;
  std::exit(EXIT_FAILURE);   // (main's FatalExit)
}

//! a star_ic_* or star_bc_* key that no option of this code begins with (a typo, an old
//! name) stops the run: it would start another star.  Input, command line, restart file
inline void StarCheckKeys(ParameterInput *pin) {
  static const char *const known[] = {
      "star_ic_aref_share", "star_ic_balance", "star_ic_cols", "star_ic_eint_from_t",
      "star_ic_equil", "star_ic_file", "star_ic_profile", "star_ic_rad",
      "star_ic_remap_file", "star_bc_inner", "star_bc_names", "star_bc_outer"};
  std::string bad;
  for (auto &b : pin->block) {
    if (b.block_name != "problem") continue;
    for (auto &l : b.line) {
      const std::string &k = l.param_name;
      bool ok = (k.compare(0, 8, "star_ic_") != 0 && k.compare(0, 8, "star_bc_") != 0);
      for (const char *q : known) {
        const std::size_t n = std::strlen(q);
        ok = ok || (k.compare(0, n, q) == 0 && (k.size() == n || k[n] == '_'));
      }
      if (!ok) bad += "\n###   problem/" + k + " = " + l.param_value;
    }
  }
  if (!bad.empty()) {
    StarFatal("input parameter(s) that AthenaK does not have (typo, or an old name; "
              "docs/vet_clean/KEYS.md):" + bad, __FILE__, __LINE__);
  }
}

//! the merged opacity table format of box_convection.cpp's ReadOpacityTable (comment
//! lines, one of them "# nT nD lTmin dlT lDmin dlD", then nT*nD values of log10 kappa,
//! T slowest), filled on the host and deep-copied to the device; the grid ranges are
//! returned for the startup range check
inline void StarReadOpacityTable(const std::string &fname, DvceArray2D<Real> &tab,
                          DvceArray1D<Real> &lT, DvceArray1D<Real> &lD, int &nT, int &nD,
                          Real &lt_lo, Real &lt_hi, Real &ld_lo, Real &ld_hi,
                          const Real ld_ext = 1.0e300) {
  std::ifstream f(fname);
  if (!f.good()) StarFatal("cannot open opacity table '" + fname + "'",
                           __FILE__, __LINE__);
  std::string line;
  Real lt0 = 0.0, dlt = 0.0, ld0 = 0.0, dld = 0.0;
  bool have_grid = false;
  std::vector<Real> vals;
  while (std::getline(f, line)) {
    if (line.empty()) continue;
    if (line[0] == '#') {
      if (!have_grid) {
        std::istringstream ss(line.substr(1));
        int a, b;
        Real c, d, e, g;
        if (ss >> a >> b >> c >> d >> e >> g) {
          nT = a; nD = b; lt0 = c; dlt = d; ld0 = e; dld = g;
          have_grid = true;
        }
      }
      continue;
    }
    vals.push_back(std::stod(line));
  }
  if (!have_grid || static_cast<int>(vals.size()) != nT*nD) {
    StarFatal("opacity table '" + fname + "' has no grid line or the wrong value count",
              __FILE__, __LINE__);
  }
  // problem/star_opac_logd_min (he-wind-bc, default none): the grid is EXTENDED to lower
  // density by nadd columns, log10 kappa continued linearly in log10 rho with the slope
  // of the table's first density interval clamped to [0, 1] (an absorption/scattering
  // opacity per unit mass does not grow as rho falls, and falls at most like rho, the
  // free-free/bound-free limit).  Where the slope lies inside [0, 1] the extension is
  // continuous in value AND slope; the stellar tables are edge-filled (constant in rho)
  // for log R < -8, i.e. flat (slope 0) at the edge for log T >= 4.2.
  if (ld_ext < ld0 - 1.0e-9*dld) {
    const int nadd = static_cast<int>(ceil((ld0 - ld_ext)/dld - 1.0e-9));
    const int nDn = nD + nadd;
    std::vector<Real> vn(static_cast<std::size_t>(nT)*nDn);
    int nclip = 0;
    for (int i=0; i<nT; ++i) {
      const Real v0 = vals[i*nD], v1 = vals[i*nD + 1];
      Real sl = (v1 - v0)/dld;
      if (sl < 0.0 || sl > 1.0) ++nclip;
      sl = (sl < 0.0) ? 0.0 : ((sl > 1.0) ? 1.0 : sl);
      for (int j=0; j<nadd; ++j) vn[i*nDn + j] = v0 - sl*(nadd - j)*dld;
      for (int j=0; j<nD; ++j) vn[i*nDn + nadd + j] = vals[i*nD + j];
    }
    if (global_variable::my_rank == 0) {
      std::cout << "star_vet: opacity table '" << fname << "' extended from log10 rho "
                << ld0 << " to " << ld0 - nadd*dld << " (" << nadd << " columns, slope "
                << "clamped to [0,1] in " << nclip << " of " << nT << " T rows)"
                << std::endl;
    }
    vals.swap(vn);
    nD = nDn;
    ld0 -= nadd*dld;
  }
  Kokkos::realloc(tab, nT, nD);
  Kokkos::realloc(lT, nT);
  Kokkos::realloc(lD, nD);
  auto htab = Kokkos::create_mirror_view(tab);
  auto hlT = Kokkos::create_mirror_view(lT);
  auto hlD = Kokkos::create_mirror_view(lD);
  for (int i=0; i<nT; ++i) {
    hlT(i) = lt0 + i*dlt;
    for (int j=0; j<nD; ++j) htab(i,j) = vals[i*nD + j];
  }
  for (int j=0; j<nD; ++j) hlD(j) = ld0 + j*dld;
  Kokkos::deep_copy(tab, htab);
  Kokkos::deep_copy(lT, hlT);
  Kokkos::deep_copy(lD, hlD);
  lt_lo = lt0; lt_hi = lt0 + (nT - 1)*dlt;
  ld_lo = ld0; ld_hi = ld0 + (nD - 1)*dld;
}

//----------------------------------------------------------------------------------------
// (problem/star_ic_rad = sph1d): helpers of the 1-D spherical grey
// radiative-equilibrium solve of the initial column (see UserProblem)

// kappa_t = of + os (the total, = kappa_R: the rays' extinction and the pgen's
// own ckt) of the module's tables at (d, t) [code units], one device thread per point
inline void StarKtEval(const radvet::VetOpacTab &ot, const std::vector<Real> &d,
                const std::vector<Real> &t, std::vector<Real> &k) {
  const int n = static_cast<int>(d.size());
  DvceArray1D<Real> dd("star_icr_d", n), dt("star_icr_t", n), dk("star_icr_k", n);
  auto hd = Kokkos::create_mirror_view(dd);
  auto ht = Kokkos::create_mirror_view(dt);
  for (int i=0; i<n; ++i) {
    hd(i) = d[i];
    ht(i) = t[i];
  }
  Kokkos::deep_copy(dd, hd);
  Kokkos::deep_copy(dt, ht);
  par_for("star_icr_kt", DevExeSpace(), 0, n-1, KOKKOS_LAMBDA(const int i) {
    Real op, oe, of, os;
    radvet::VetTableOpacities(ot, dd(i), dt(i), op, oe, of, os);
    dk(i) = of + os;
  });
  auto hk = Kokkos::create_mirror_view_and_copy(HostMemSpace(), dk);
  k.resize(n);
  for (int i=0; i<n; ++i) k[i] = hk(i);
}

// f[i], i0 <= i <= i1: the depth between the centres of a column's cells i-1 and i (rho
// d, T t) over the sum of their own half cells', by the run's own opacity (VetKirch)
template <class X>
void StarKirch(const radvet::RadiationVet *pv, const EOS_Data &eos,
               const std::vector<Real> &d, const std::vector<Real> &t, const X &xf,
               const X &xv, const int i0, const int i1, std::vector<Real> &f) {
  const int n = i1 - i0 + 1;
  if (n < 1) {return;}
  DvceArray2D<Real> a("star_kirch", n, 7);
  auto h = Kokkos::create_mirror_view(a);
  for (int q = 0; q < n; ++q) {
    const int i = i0 + q;
    for (int e = 0; e < 2; ++e) {   // (the cell below, the one above)
      const int c = i - 1 + e;
      h(q,3*e) = std::log(std::fmax(d[c], 1.0e-300));
      h(q,3*e+1) = 4.0*std::log(std::fmax(t[c], 1.0e-300));
      h(q,3*e+2) = d[c]*(e ? xv[i] - xf[i] : xf[i] - xv[i-1]);
    }
  }
  Kokkos::deep_copy(a, h);
  const radvet::VetKapLaw kap(pv, eos);
  par_for("star_kirch", DevExeSpace(), 0, n-1, KOKKOS_LAMBDA(const int q) {
    const Real k0 = kap(a(q,0), a(q,1)), k1 = kap(a(q,3), a(q,4));
    a(q,6) = radvet::VetKirch(kap, {a(q,0), a(q,1), k0, k0}, {a(q,3), a(q,4), k1, k1},
                              a(q,2)*exp(k0), a(q,5)*exp(k1));
  });
  Kokkos::deep_copy(h, a);
  for (int q = 0; q < n; ++q) {f[i0+q] = h(q,6);}
}

// mean of chi over an interval with chi log-linear in the path (the arithmetic mean
// where the two ends are equal or one vanishes)
inline Real StarLogMean(const Real c0, const Real c1) {
  if (c0 > 0.0 && c1 > 0.0 && std::fabs(c1 - c0) > 1.0e-8*c0) {
    return (c1 - c0)/std::log(c1/c0);
  }
  return 0.5*(c0 + c1);
}

// one first-order short-characteristic step (the positive weights VetSegW,
// source linear in tau): I = I_up e^-dtau + w0 S_0 + wu S_up
inline Real StarScStep(const Real iup, const Real dtau, const Real su, const Real s0) {
  Real ex, w0, wu;
  VetSegW(dtau, ex, w0, wu);
  return iup*ex + w0*s0 + wu*su;
}

// ONE VET pass on the solve grid rg (ascending; rg[0] = r_b, the inner boundary):
// (a) the p-z formal solution of n.grad I = chi (S - I), S = E (radiative equilibrium,
//     E units: I 4 pi/c), one ray per shell tangent plus ncore core rays p < r_b uniform
//     in p^2, no incoming intensity at the top, the diffusion intensity E_b + 3 mu F_b/c
//     at r_b; J, H, K by the trapezoid in mu (the rays reach every shell in descending
//     mu, so the sums are accumulated ray by ray);
// (b) the moment equation d(f E)/dr + (3f - 1) E/r = -chi F/c with f = K/J, integrated
//     inward (trapezoid; chi log-linear) from E_top = F_top/(c g_top), g = H/J.
// E is replaced by the new E; jout = J of the formal solution (for diagnostics).
inline void StarSph1dPass(const std::vector<Real> &rg, const std::vector<Real> &chi,
                   const std::vector<Real> &F, const int ncore, const Real cl,
                   std::vector<Real> &E, std::vector<Real> &jout, Real &gtop,
                   Real &ftop) {
  const int N = static_cast<int>(rg.size());
  std::vector<Real> J(N, 0.0), H(N, 0.0), K(N, 0.0), mup(N, -1.0), ap(N), bp(N);
  std::vector<Real> im(N), ip(N), z(N), dtau(N);
  const Real rb = rg[0];
  const int nr = ncore + N;
  for (int q=0; q<nr; ++q) {
    const bool core = (q < ncore);
    const Real p = core ? rb*std::sqrt(static_cast<Real>(q)/ncore) : rg[q - ncore];
    const int k0 = core ? 0 : (q - ncore);
    for (int k=k0; k<N; ++k) {
      z[k] = (!core && k == k0) ? 0.0
                                : std::sqrt(std::fmax((rg[k] - p)*(rg[k] + p), 0.0));
    }
    for (int k=k0; k<N-1; ++k) dtau[k] = (z[k+1] - z[k])*StarLogMean(chi[k], chi[k+1]);
    im[N-1] = 0.0;
    for (int k=N-2; k>=k0; --k) im[k] = StarScStep(im[k+1], dtau[k], E[k+1], E[k]);
    if (core) {
      const Real mub = std::sqrt(std::fmax(1.0 - (p/rb)*(p/rb), 0.0));
      ip[k0] = E[0] + 3.0*mub*F[0]/cl;
    } else {
      ip[k0] = im[k0];
    }
    for (int k=k0+1; k<N; ++k) ip[k] = StarScStep(ip[k-1], dtau[k-1], E[k-1], E[k]);
    for (int k=k0; k<N; ++k) {
      const Real mu = z[k]/rg[k], a = ip[k], b = im[k];
      if (mup[k] >= 0.0) {
        const Real dm = mup[k] - mu;
        J[k] += 0.25*dm*((ap[k] + bp[k]) + (a + b));
        H[k] += 0.25*dm*((ap[k] - bp[k])*mup[k] + (a - b)*mu);
        K[k] += 0.25*dm*((ap[k] + bp[k])*mup[k]*mup[k] + (a + b)*mu*mu);
      }
      mup[k] = mu;
      ap[k] = a;
      bp[k] = b;
    }
  }
  std::vector<Real> f(N), y(N);
  for (int k=0; k<N; ++k) f[k] = K[k]/J[k];
  gtop = H[N-1]/J[N-1];
  ftop = f[N-1];
  y[N-1] = f[N-1]*F[N-1]/(cl*gtop);
  for (int k=N-2; k>=0; --k) {
    const Real h = rg[k+1] - rg[k];
    const Real a0 = (3.0*f[k] - 1.0)/(f[k]*rg[k]);
    const Real a1 = (3.0*f[k+1] - 1.0)/(f[k+1]*rg[k+1]);
    const Real b = StarLogMean(chi[k], chi[k+1])*h*0.5*(F[k] + F[k+1])/cl;
    y[k] = (y[k+1]*(1.0 + 0.5*h*a1) + b)/(1.0 - 0.5*h*a0);
  }
  for (int k=0; k<N; ++k) E[k] = y[k]/f[k];
  jout = J;
}

//! the kinetic energy of a cell from the CONSERVED momenta.  On the cubed
//! sphere the transverse momenta are COVARIANT on the panel basis (angle cos c between
//! e_xi and e_eta), so KE = (m1^2 + (m2^2 + m3^2 - 2 c m2 m3)/(1 - c^2))/(2 d); the plain
//! sum of squares (the sp/Cartesian form, kept textually below) is wrong by the cross
//! term at every off-midline cell with transverse motion
KOKKOS_INLINE_FUNCTION
Real StarKeCs(const Real m1, const Real m2, const Real m3, const Real d, const Real c) {
  return CsKeMom(m1, m2, m3, c)/d;
}
void StarGravity(Mesh *pm, const Real bdt);
void StarSponge(Mesh *pm, const Real bdt);
void StarDamp(Mesh *pm, const Real bdt);
void StarDampSetup(ParameterInput *pin, Mesh *pm);
void StarGravMom(MeshBlockPack *pmbp, const Real bdt, DvceArray5D<Real> &u,
                 const int il, const int iu, const int jl, const int ju, const int kl,
                 const int ku);
void StarWallFlux(Mesh *pm);
//! |B|^2/2 of the cell field as the MHD C2P forms it: spherical polar the x_v-weighted
//! face means (VetEmagCell), the cubed sphere the metric form (VetEmagCs)
KOKKOS_INLINE_FUNCTION
Real StarEmagCell(const DvceArray4D<Real> &b1, const DvceArray4D<Real> &b2,
                  const DvceArray4D<Real> &b3, const bool cs, const DvceArray3D<Real> &cc,
                  const DvceArray3D<Real> &sn, const DvceArray2D<Real> &x1v,
                  const DvceArray2D<Real> &x1f, const DvceArray2D<Real> &x2v,
                  const DvceArray2D<Real> &x2f, const DvceArray2D<Real> &x3v,
                  const DvceArray2D<Real> &x3f, const int m, const int k, const int j,
                  const int i) {
  return cs ? radvet::VetEmagCs(b1, b2, b3, cc, sn, x1v, x1f, m, k, j, i) :
         radvet::VetEmagCell(b1, b2, b3, true, x1v, x1f, x2v, x2f, x3v, x3f, m, k, j, i);
}
//! the host copy of |B|^2/2 per cell (all cells) for the host-side rebalances
//! (StarIcPost, StarIcEquil): 0 without <mhd>
struct StarEmagH {
  bool on = false;
  HostArray4D<Real> h;
  Real operator()(const int m, const int k, const int j, const int i) const {
    return on ? h(m,k,j,i) : 0.0;
  }
};
StarEmagH StarEmagHost(MeshBlockPack *pmbp);
void StarBC(Mesh *pm);
void StarBcKeys(ParameterInput *pin, Mesh *pm, const bool restart, StarColumn &col);
void StarReadColumn(ParameterInput *pin, Mesh *pm, const std::string &fn,
                    const int ncols, StarColumn &col);
void StarSph1dColumn(ParameterInput *pin, Mesh *pm, const std::string &fn,
                     const std::string &icr, StarColumn &col);
void StarBalance(ParameterInput *pin, Mesh *pm, const bool hlin, const StarProfile &prof,
                 StarColumn &col);
void StarInitialState(ParameterInput *pin, Mesh *pm, const bool hlin,
                      const StarProfile &prof, const DvceArray1D<Real> &cE,
                      const DvceArray1D<Real> &cF, StarColumn &col);
void StarMltFlux(ParameterInput *pin, Mesh *pm, StarColumn &col);
void StarRampKeys(ParameterInput *pin, Mesh *pm, const bool restart,
                  std::vector<char> &pgen_rststate, StarColumn &col);
void StarAdaptiveSetup(ParameterInput *pin, Mesh *pm, const bool restart,
                       const std::vector<char> &pgen_rststate, StarColumn &col);
void StarSeedField(ParameterInput *pin, Mesh *pm);
void StarHist(HistoryData *pdata, Mesh *pm);
void StarApplyMltW(Mesh *pm, const Real w, const Real h);
void StarAdaptiveUpdate(Mesh *pm);
std::vector<char> StarAdaptiveRstWrite();
void StarFinal(ParameterInput *pin, Mesh *pm);
void StarIcPost(Mesh *pm);
void StarIcEquil(Mesh *pm);
void StarAtmPhiEff(const int ia, const int ie, const std::vector<Real> &a,
                   const std::vector<Real> &pc0, const std::vector<Real> &pf0,
                   const std::vector<Real> &p0c, const std::vector<Real> &p0f,
                   const std::vector<Real> &x1v, const std::vector<Real> &x1f,
                   std::vector<Real> &pc, std::vector<Real> &pf);
void StarAtmRadial(MeshBlockPack *pmbp, std::vector<Real> &pc0, std::vector<Real> &pf0,
                   std::vector<Real> &p0c, std::vector<Real> &p0f, std::vector<Real> &x1v,
                   std::vector<Real> &x1f, std::vector<Real> &ar0);
void StarAtmWrite(MeshBlockPack *pmbp, const int ia, const std::vector<Real> &a,
                  const std::vector<Real> &pc, const std::vector<Real> &pf);
void StarAtmSet(MeshBlockPack *pmbp, const int ia, const int ie,
                const std::vector<Real> &a, const std::vector<Real> &pc0,
                const std::vector<Real> &pf0, const std::vector<Real> &p0c,
                const std::vector<Real> &p0f, const std::vector<Real> &x1v,
                const std::vector<Real> &x1f);
std::vector<Real> StarPhiMatch(MeshBlockPack *pmbp, const Real rin);
void StarPhiReport(MeshBlockPack *pmbp, const std::vector<Real> &aref0,
                   const std::vector<Real> &cum);
void StarWalkFaceP(const EOS_Data &eos, const WBOption wbo, const std::vector<Real> &bd,
                   const std::vector<Real> &be, const std::vector<Real> &tc,
                   const std::vector<Real> &pc, const std::vector<Real> &pf,
                   const std::vector<Real> &x1f, const std::vector<Real> &x1v,
                   const std::vector<Real> &ps, const int i, const Real di, Real &pimh,
                   Real &piph);
std::vector<Real> StarPushSlope(const std::vector<Real> &p0f, const std::vector<Real> &pf,
                                const std::vector<Real> &x1f,
                                const std::vector<Real> &x1v);
void StarN2Compute(MeshBlockPack *pmbp, const EOS_Data &eos, const Real ar);
std::vector<StarSeedBand> StarSeedLayers(Mesh *pm, const StarColumn &col, const Real ppw);
Real StarN2Median(MeshBlockPack *pmbp, const EOS_Data &eos, const Real ar);
bool StarOnset(ParameterInput *pin, Mesh *pm, const StarColumn &col, Real &tsat,
               Real &rate);
const StarSeed &StarSeedKeys(ParameterInput *pin, Mesh *pm, const StarColumn &col,
                             const std::function<void()> &own = nullptr);
}  // namespace star

#endif  // PGEN_STAR_VET_HPP_
