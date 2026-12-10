//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file star_vet.hpp
//! \brief the star_vet problem generator's shared state and helpers (namespace star):
//! star_vet.cpp (the setup, gravity, x1 boundaries, adaptive MLT), star_vet_ic.cpp (the
//! initial-state passes, seed field, N^2 band), star_vet_io.cpp (history, restart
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
#include "rad_vet/closure/rays/sc_segment.hpp"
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
// problem/star_gm_column (read only when named, default false = the point
// mass GM = star_gm, bit for bit): the gravity of the ENCLOSED MASS of the initial
// column, G m(r) = star_gm + G int_{r_in}^{r} 4 pi r'^2 rho_IC dr' (star_gm = G m(r_in),
// the mass inside the wall), FROZEN at t = 0 (a static monopole, rebuilt from
// star_ic_file on every start).  star_phig_ = Phi(r) = int_{r_in}^{r} G m/r'^2 dr' and
// star_gmr_ = G m(r) on the uniform fine grid of the column (star_rlo_, star_dr_,
// star_nf_).
inline bool star_gmc_ = false;
inline DvceArray1D<Real> star_phig_, star_gmr_;
inline Real star_sp_rate_ = 0.0, star_sp_r0_ = 0.0, star_rtop_ = 1.0;
inline bool star_zflux_ = true;
inline DvceArray3D<Real> star_min_;   // (the top inflow mass flux removed, StarWallFlux)
// problem/star_wb_grav_window (read only when named, default false): the x1
// WB gravity source honours the fluid's wb_rmax / wb_phimax window -- the cells
// the reconstruction treats as plain (Hydro::wb_rmax) take the isodensity walk
// p -/+ rho dPhi_wb instead of the cached hydrostatic walk (see StarGravity)
inline bool star_wbwin_ = false;
// he-wind-bc: problem/star_bc_inner = inflow (star_binf_); default wall = the
// he-presn-m1 behaviour
inline bool star_binf_ = false;
// the initial column's rho, eint at r_in (scales of the table ghosts)
inline Real star_drv_d0_ = 1.0, star_drv_e0_ = 1.0;
// problem/star_bc_outer = hse (star_bhse_): the top ghosts are the HYDROSTATIC
// continuation of the last active cell (StarBC); star_bc_hse_gmax clamps the Eddington
// factor used there, star_bc_hse_tgrad continues T along the interior's dT/dPhi_eff
// (polytropic WB walk) instead of holding it (isothermal).  problem/star_sponge_mode =
// radial (star_sp_rad_) makes the top sponge damp v_r only (default all = v).
// problem/star_sponge_dmax (default 0 = off): the sponge also acts, at its full rate, on
// every cell with rho < star_sponge_dmax (the floor gas above the photosphere, which can
// not be hydrostatic and falls freely)
// problem/star_sponge_form (default lawson on a fresh start, recorded; a
// restart file without the key keeps exp, NOTE): exp = u0 *= exp(-bdt rate w)
// after each RK stage (1st order in time); lawson = the integrating-factor form of the
// SSP-RK stages (exact for the decay, 2nd order, weights >= 0): the stage's u^n part
// decays over c_s dt, the rest over (c_s - c_{s-1}) dt; w and the rho < dmax flag from
// u^n (u1), the same on every stage
inline bool star_bhse_ = false, star_bhse_tg_ = false;
inline bool star_sp_rad_ = false, star_sp_law_ = false;
// problem/star_bc_hse_flux = face (default on a fresh start) | cell: the radial flux in
// the hse top's Gamma.  face = the transported comoving face flux (f0x1, mean of the top
// cell's two x1 faces); cell = the old clipped lab-frame cell F1.  A restart whose
// embedded input lacks the key keeps cell (no silent change mid-run).
inline bool star_bhse_face_ = true;
inline Real star_bhse_gmax_ = 0.9, star_sp_dmax_ = 0.0;
// problem/star_ic_balance: the discretely balanced initial cells (the global column:
// all x1 cells incl. the end ghosts, index i + nx1 lx1; laterally uniform); rho and e_int
// also of a seeded star_ic_profile (StarN2Compute)
inline bool star_bal_ = false;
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
inline ParameterInput *star_pin_ = nullptr;   // the input (StarIcPost records a_ref)
inline int star_atp_ia_ = -1;
inline Real star_atp_dfl_ = 0.0;
// (Ma, Bildsten & Jiang 2026 setup, all three default off):
// problem/star_gravity = pointmass (star_pm_): NO well-balanced pair; the point-mass
//   momentum source in the Athena++ form rho GM <1/r>_vol/x1v (etotgrav keeps the
//   energy);
// problem/star_bc_inner = zerocontact (star_bzc_): every inner ghost holds the UNSCALED
//   initial column (rho, eint), v = 0, except the first ghost layer whose v_r is solved
//   so that the HLLC contact speed of the code's own PLM states at the wall face is 0;
// problem/star_bc_outer = outflow (star_bout_): the edge cell's rho, eint, v_t copied,
//   v_r copied where it points out and 0 where it points in.
inline bool star_pm_ = false, star_bzc_ = false, star_bout_ = false;
// problem/star_bc_outer_r2 (read only when named; default false = bitwise;
// needs star_bc_outer = outflow): bsg_star.cpp Outflow_X1 exactly: edge v_r < 0 -> rho
// copied, v_r = 0; else (v_r >= 0) ghost rho = previous ghost rho (r_{g-1}/r_g)^2 and v_r
// copied; P (here eint, ideal gas) and v_t copied in both branches
inline bool star_bcr2_ = false;
// problem/mlt_flux_frozen: the frozen MLT flux of the IC on the x1 faces (index = face)
inline bool star_mlt_ = false;
inline DvceArray1D<Real> star_fm_;
// problem/mlt_ramp_start, mlt_ramp_time: the time-only weight w(t) on the frozen MLT
// deposit (1 before the start, cosine to 0 over the ramp time, 0 after; start < 0 = no
// ramp, w = 1 always); star_mw_ = the w now in <rad_vet>/esrc; star_lmx_ = max over the
// x1 faces of the UNSCALED L_MLT = F_MLT r^2 Omega (the wedge's solid angle)
inline Real star_mrs_ = -1.0, star_mrt_ = 0.0, star_mw_ = 1.0, star_lmx_ = 0.0;
// mlt_ramp_start/_time = auto (default) resolved from the IC column's
// convective growth rates at the fresh start; star_mr_store_ = the two numbers travel in
// the restart file (trailer kStarRmpTag, the LAST one: start, time, tag)
inline bool star_mr_store_ = false;
inline constexpr char kStarRmpTag[8] = {'H', 'S', 'R', 'A', 'M', 'P', '0', '1'};
// the IC column's per-cell N^2 profile (StarN2Compute), computed once
struct StarN2Col {
  bool done = false;
  int is = 0, iex = -1, ipk = 0, iu0 = 0, iu1 = 0, nu = 0;
  Real smax = 0.0, med = 0.0;
  std::vector<Real> r, sg, dm, pt, dd, gg, tt, g1;
};
inline StarN2Col star_n2_;
// problem/star_esrc_const, star_esrc_rmax (the esrc test, kept when w is re-applied)
inline Real star_esc_ = 0.0, star_esrmx_ = 0.0;
// problem/mlt_closure = adaptive (default frozen): the ADAPTIVE SHELL-MEAN DEFICIT
// closure.  The applied subgrid flux F_sub (x1 faces) relaxes toward
// s(r) max(0, L - L_rad - L_conv,res)/A over problem/mlt_relax_time, updated every
// cycle at its START (before any stage), from
// shell sums over all ranks: L_rad = sum A F_0 (the VET comoving face flux), L_conv,res =
// the FLUCTUATION flux A (<v_r'(e+p)_gas'> + (4/3) <v_r'E'>) of the cell shells averaged
// to the face.  s = clamp(fmlt_IC/problem/mlt_closure_taper, 0, 1): the FeCZ of the IC
// (F_MLT > 0) with its edges tapered.  F_sub(t=0) = F_MLT of the IC.  star_fsub_ and the
// update clock star_ad_tl_ are RESTART STATE (the pgen block of pgen.hpp).
inline bool star_ad_ = false;
// problem/mlt_closure = pressure (opt-in): the same F_sub machinery (restart
// state, relaxation over mlt_relax_time, every cycle), but the target
// is the IC's F_MLT/F as a function of the SHELL-MEAN total pressure, F_sub =
// fm_IC(P_face) x F_tot,IC(face) with F_tot,IC = L/(4 pi r^2) of the IC: the scaffold is
// frozen in P instead of r and moves with the envelope.  star_plnp_/star_pfm_: ln P_tot,
// fm of the IC (ascending in ln P), star_ftot_: F_r + F_MLT of the IC on the faces.
inline bool star_adp_ = false;
inline std::vector<Real> star_plnp_, star_pfm_, star_ftot_;
inline DvceArray2D<Real> star_shp_;
inline Real star_ad_tau_ = 1500.0, star_ad_tl_ = 0.0;
inline Real star_ad_dout_ = 0.0, star_ad_tout_ = 0.0, star_lsub_ = 0.0;
inline int star_ad_cyc_ = -1;
inline DvceArray1D<Real> star_fsub_;
// problem/mlt_src_time = stage (default; StarMltC) | start (the old form, 1st order in
// time): the ramp w and the adaptive esrc at the time of each implicit stage, t + c dt,
// c = a21 + g and 1 (sdirk2 1, 1 with the FSAL slope K1 at 0; sdirk2 g, 1; the
// backward-Euler solves 1), 2nd order: sum b c = 1/2, and the stiffly accurate last stage
// has the source of t + dt.  adaptive: F_sub^n = F^{n-1} + a(t^n - t^{n-1})
// ((tgt^{n-1} + tgt^n)/2 - F^{n-1}) (exponential trapezoid; star_tgp_ = tgt^{n-1}, restart
// state behind F_sub, hdr[1] = 1) and the stage's F = F^n + a(c dt) (tgt^n - F^n)
inline bool star_mtc_ = false;
inline int star_tgp_ok_ = 0;
inline DvceArray1D<Real> star_tgp_;
inline DvceArray2D<Real> star_shs_;
inline std::vector<Real> star_tap_, star_r2o_;
inline char star_ad_file_[1024] = {0};
// Picard counters at the previous history output (StarHist)
inline Real star_pic_n0_ = 0.0, star_pic_s0_ = 0.0;
// the open Picard window travels in the pgen restart block as a tagged
// trailer (tag, solves, passes since the last history output), so the first user.hst row
// after a restart is the continuous run's
inline constexpr char kStarPicTag[8] = {'H', 'S', 'P', 'I', 'C', 'W', '0', '1'};
inline Mesh *star_mesh_ = nullptr;   // (StarAdaptiveRstWrite: the rad_vet counters)
// problem/star_ic_equil (StarIcEquil; read only when named, default false =
// nothing): the discrete equilibrium of the initial state on the code's own operators.
// star_eq_ on; star_eq_it_ the hook calls so far; star_eq_dfl_ the column's floor
// density; star_eq_a_ a_ref of the active cells is..ie (the restart trailer kStarDicTag);
// star_sfac_ the star_seed factor of every cell, applied after the equilibrium (deferred
// seed)
inline bool star_eq_ = false, star_eq_srad_ = false;
inline bool star_eq_seed_ = false, star_eq_last_ = false;
inline int star_eq_it_ = 0, star_eq_maxit_ = 30;
inline Real star_eq_tol_ = 1.0e-9, star_eq_dfl_ = 0.0;
inline std::vector<Real> star_eq_a_;
inline DvceArray4D<Real> star_sfac_;
inline constexpr char kStarDicTag[8] = {'H', 'S', 'D', 'I', 'C', 'E', '0', '1'};
// (the removed fixed-profile inner face's wall-luminosity trailer: stripped from old
// restart files)
inline constexpr char kStarLbcTag[8] = {'H', 'S', 'L', 'B', 'A', 'T', 'H', '1'};

//! the frozen-MLT weight w(t): a function of the time only (restart-safe)
inline Real StarMltW(const Real t) {
  if (star_mrs_ < 0.0 || t < star_mrs_) return 1.0;
  if (star_mrt_ <= 0.0 || t >= star_mrs_ + star_mrt_) return 0.0;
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
  bool wic = false;               // star_wind_ic: v_r, the column below it, its radius
  std::vector<Real> hV, hdc, hec;
  Real wrc = 0.0;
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

//! the problem key `k` (star_ic_profile*), or its deprecated name star_ic_linhao* when
//! only that one is in the input (older decks and restart files)
inline std::string StarIcKey(ParameterInput *pin, const std::string &k) {
  const std::string old = "star_ic_linhao" + k.substr(std::strlen("star_ic_profile"));
  return (!pin->DoesParameterExist("problem", k) &&
          pin->DoesParameterExist("problem", old)) ? old : k;
}

//! a restart file without problem/<key>: the old default v applies (NOTE)
inline void StarOldDefault(ParameterInput *pin, const char *key, const char *v) {
  if (global_variable::restart_run && !pin->DoesParameterExist("problem", key) &&
      global_variable::my_rank == 0) {
    std::cout << "star_vet: NOTE problem/" << key << " = " << v << " (a restart file "
              << "without the key: the old default)" << std::endl;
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
void StarSeedField(ParameterInput *pin, Mesh *pm);
void StarHist(HistoryData *pdata, Mesh *pm);
void StarApplyMltW(Mesh *pm, const Real w, const Real h);
void StarAdaptiveUpdate(Mesh *pm);
std::vector<char> StarAdaptiveRstWrite();
void StarFinal(ParameterInput *pin, Mesh *pm);
void StarIcPost(Mesh *pm);
void StarIcEquil(Mesh *pm);
void StarRemapLoad(Mesh *pm, const std::string &fn, const std::int64_t off,
                   const int *n);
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
void StarWalkFaceP(const EOS_Data &eos, const WBOption wbo, const std::vector<Real> &bd,
                   const std::vector<Real> &be, const std::vector<Real> &tc,
                   const std::vector<Real> &pc, const std::vector<Real> &pf, const int i,
                   const Real di, Real &pimh, Real &piph);
void StarN2Compute(MeshBlockPack *pmbp, const EOS_Data &eos, const Real ar);
bool StarN2Band(MeshBlockPack *pmbp, const EOS_Data &eos, const Real ar, const Real tk,
                const bool hcs, const Real frac, const int nmin, const int ngap,
                const Real ppw, const int lcap, Real &rlo, Real &rhi, int &lmin,
                int &lmax);
Real StarN2Median(MeshBlockPack *pmbp, const EOS_Data &eos, const Real ar);
}  // namespace star

#endif  // PGEN_STAR_VET_HPP_
