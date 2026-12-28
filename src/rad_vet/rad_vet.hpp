#ifndef RAD_VET_RAD_VET_HPP_
#define RAD_VET_RAD_VET_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet.hpp
//! \brief the grey two-moment (M1 / VET) radiation module <rad_vet>: the RadiationVet
//! class, its constants (array slots, key enums) and small inline helpers.

#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <algorithm>
#include <array>
#include <functional>
#include <future>  // NOLINT(build/c++11)
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <string>
#include <thread>  // NOLINT(build/c++11)
#include <utility>
#include <vector>
#include "athena.hpp"
#include "rad_vet/rad_vet_realloc.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"
#include "tasklist/task_list.hpp"
#include "bvals/bvals.hpp"
#include "outputs/io_wrapper.hpp"
#include "utils/host_pump.hpp"
#include "utils/time_table.hpp"
#include "rad_vet/params/rad_vet_defs.hpp"
#include "utils/host_list.hpp"

// forward declarations
class Driver;

namespace radvet {
struct LcData;   // rays/lc_data.hpp
struct LcMade;   // rays/lc_made.hpp
//----------------------------------------------------------------------------------------
//! \class RadiationVet
//! \brief the grey M1 / VET radiation module

class RadiationVet {
 public:
  RadiationVet(MeshBlockPack *ppack, ParameterInput *pin);
  ~RadiationVet();
  // the constructor's parts
  void ReadSchemeKeys(ParameterInput *pin);    // rad_vet_params.cpp
  void CheckGeometry(ParameterInput *pin);     // rad_vet_geometry.cpp
  void ReadMatterKeys(ParameterInput *pin);    // rad_vet_params_matter.cpp
  void ReadClosureKeys(ParameterInput *pin);   // rad_vet_params_closure.cpp

  // <time>/dt_retry: a failed cycle is retaken with a smaller dt
  bool dtr_on = false;
  bool dtr_fail = false;   // a solve that would stop the run asks for a retry
  int dtr_why = 0;   // 1 NON-CONVERGED, 2 DIVERGED, 3 DIVERGED (masked), 4 eint<=0,
                     // 6 vkick, 7 floor_pay_unpaid, 8 efloor_column, 9 forced,
                     // 10 closure_redo, 11 gas_speed, 12 write_back_closure
  Real dtr_resid = 0.0;
  template <class V> void DtRetryVisit(V &v);   // rad_vet_dtretry_visit.hpp (generated)
  void DtRetryQuiesce();   // the state at the checkpoint that no visitor holds
  void DtRetryAfterRestore();                   // make the async prefetch state safe

  // parameters read from <rad_vet>
  Real c_light{};      // speed of light in code units (required)
  Real chat{};         // = c_light (no reduced speed of light)
  Real e_floor{};      // floor on E

  // opacities per unit mass (code units): kappa0, or kappa0 (rho/rho_ref)^a (T/t_ref)^b
  int opacity_type{};           // VET_OPAC_*
  Real kappa_p{}, kappa_e{}, kappa_f{}, kappa_s{};
  Real opac_rho_ref{}, opac_t_ref{}, opac_a{}, opac_b{};
  bool opac_zero{};             // all four opacities are identically zero
  VetOpacTab otab;               // opacity = table: filled by SetOpacityTables

  // force_reference: the gas gets the residual of the radiative force and the reference
  // acceleration arad_ref of a well-balanced scheme (pgen, SetForceReference)
  int force_ref{};
  DvceArray4D<Real> arad_ref;   // (m,k,j,i), a reference x1 acceleration, code units
  // explicit radiation energy source set by a pgen: dt*(chat/c)*esrc into E's old
  // vector and slope
  DvceArray4D<Real> esrc;
  bool esrc_on = false;

  // the fluid (<hydro> or <mhd>, FluidRef); MHD: eint less emag0 = |B|^2/2
  bool fl_on = false;           // a fluid exists (<hydro> or <mhd>)
  bool fl_mhd = false;          // it is <mhd>
  bool emag_hold = false;       // Opacity must not rebuild emag0 (sdirk2's stage-1 field)
  DvceArray4D<Real> emag0;
  void EmagBuild(Real w);       // emag0 of the field b1 + w (b0 - b1); w = 1: b0
  // after a host write of the fluid's u0: restrict, exchange, BCs, prolongate, ConToPrim
  // (MHD exchanges u only through pbval_u)
  void FluidRefresh(Driver *pdrive, bool lat = true);
  // floorcap_rho: after the solve, cells with rho < floorcap_rho get |v| <= floorcap_v
  // and T_gas <= T_rad; the removed energy goes to E_rad (FloorGasCap)
  Real fcap_rho = 0.0, fcap_v = 0.0;
  int fcap_report = 0;
  bool fcap_lz = false;     // floorcap_lz: the velocity cap keeps the L_z momentum
  DualArray1D<Real> fcap_cnt;   // removed: 0 n_v, 1 dKE, 2 |dp|V, 3 dL_zV
  void FloorGasCap();
  void FloorEkinBook(const DvceArray5D<Real> &ekd);   // (floor_from_ekin, write-back)

  // matter coupling
  bool coupling{};     // run the implicit local solve at all
  bool gas_feedback{}; // write the solve's reaction back to the gas (off: static medium)
  Real arad{};         // radiation constant in code units: E_eq = arad*T^4 (EOS's T)

  // ---- a Cartesian mesh (rays/ray_setup_cart.cpp)
  bool vet_cart{};             // closure = sc on a Cartesian mesh
  bool VetBcEmit() const;    // the inner rule at the current implicit_bc_x1min is emit
  Real VetBathLo() const;    // entering inner intensity of emit (-1: diff)
  bool vet_x1per = false;    // periodic x1
  // a non-periodic x2 (x3) mesh boundary is a vacuum face (I = 0) for the rays
  bool vet_x2open = false, vet_x3open = false;
  Real vet_ncall{};           // formal solutions (the steady start's report)
  DvceArray5D<Real> vet_cell;  // (nmb, VETRAY_NC, k, j, i), VETRAY_*
  // vet_cell is read only by the outputs vet_vsc / vet_thsw (and the signal speed before
  // the first closure, whose zeros it held): made only where an output reads it
  // (vet_cello); vet_cellz: left unmade, the tensor's zeros then implied
  bool vet_cello = false, vet_cellz = false;
  bool VetCellOn() const {return vet_cell.extent(0) > 0 || vet_cellz;}
  void VetCellMake();   // (zeros: a restart's mode-4 tensor)

  // fold dtnew into Mesh::NewTimeStep (no sub-cycling, or no other module sets dt)
  bool sets_mesh_dt{};

  // implicit transport (rad_vet_defs.hpp)
  int nstage{};                 // 1: one stage solve per task-list pass
  Real impl_cfl{};              // <rad_vet>/implicit_cfl: dtnew = impl_cfl*dx/c (<=0 off)
  DvceArray1D<Real> opn_nskip_d;
  DvceArray1D<Real> pos_cnt_d;   // positivity counters (VET_POS_*), device
  Real pos_cnt[12] = {};   // all ranks (VET_POS_N)
  Real pos_un_drop = 0.0;   // E-floor energy of discarded attempts (rank-local)
  int dtr_ncut = 0, dtr_maxcut = 8;   // DtRetry cuts of this cycle, limit
  bool dtr_redo = false;   // this cycle's failed step is redone (CLEAN RETRY)
  Real marshak_q{};             // free-surface condition F_f = c*marshak_q*E
  int ibc_x1min{}, ibc_x1max{}; // VET_IBC_*
  // implicit_bc_x2min|x2max|x3min|x3max: auto (periodic on a periodic mesh, else
  // reflect) | reflect | marshak (F_f = c marshak_q E outward; rays I = 0)
  int ibc_x2min = 2, ibc_x2max = 2, ibc_x3min = 2, ibc_x3max = 2;
  Real iflux_x1min{}, iflux_x1max{}; // imposed face flux of VET_IBC_FLUX
  Real iebath_x1min{}, iebath_x1max{}; // VET_IBC_MARSHAK: incident bath
  // per-column inflow E_in(m,k,j) of the outer x1 Marshak face (SetX1maxBathColumns):
  // E_in > 0 a thick inflow face (enthalpy inflow v1 (1 + chi) E_in), 0 Marshak
  bool iebath_hi_col_on = false;
  DvceArray3D<Real> iebath_hi_col;
  // implicit_bc_x2min|max = flux: imposed lab-frame F_theta(m,k,i) (SetX2FaceFlux)
  bool ifx2_on = false;
  DvceArray3D<Real> ifx2_lo, ifx2_hi;
  DvceArray3D<Real> ibadv_x1max;   // lab-frame advective energy flux, outer face
  // implicit_beam_n > 0: up to 2 collimated beams entering x1min on an x2 patch, one ray
  // each; ibm_i(m,q,k,j) the intensity, ibm_f its face flux (replaces the Marshak row)
  int ibm_n = 0, ibm_nr = 0;
  int ibm_ray[4] = {-1, -1, -1, -1};
  DvceArray4D<Real> ibm_i;
  DvceArray3D<Real> ibm_f;
  DvceArray4D<Real> ibm_s;   // beams' stress column c sum w Omega_b mu1 I
  // (a beam's direction, intensity, y0, y1, its lines' place in a cell)
  std::vector<std::array<Real, 5>> ibm_t;
  void ImplBeamInit(ParameterInput *pin);
  void LcBaseSet(const bool box);   // (rays/lc_setup.cpp: the base lines' numbers)
  DvceArray4D<Real> f0x1;       // x1 face F (m,k,j,i), lab frame, last stage; restart
  DvceArray5D<Real> iw;         // per-cell work array of the solve, VET_NIW components
  Real impl_nstep{}, impl_itsum{}, impl_itmax{};  // Picard counters
  Real impl_res_fatal = 0.0;   // implicit_resid_fatal: stop above this resid (0 off)
  // force_reference_work: full = the solve gives the gas the full force's work; split =
  // the WB source gives rho arad_ref's work, the solve the residual's
  bool fref_wsplit = false;
  // force_reference_work_stiff (split): the gas eint funds sigma of the reference work,
  // E the rest, sigma = 1 - exp(-dt c kP rho (1 + 4 E/eint)) (StarGravity)
  bool fref_wstiff = true;
  // moving_order2, the reference work (split): E pays the whole work, stage 1's at the
  // velocity of its solve, stage 2 the rest of the gas's sum (FrefWaccNow), without
  // fref_wstiff's sigma
  bool fref_wstage = true;
  bool fref_wsplit_ok = false;  // set by a pgen whose WB source gives the reference work
  bool fref_wsplit_auto = false;  // force_reference_work = auto, not yet resolved
  bool fref_wnsplit = false;      // force_reference_work = split named (must resolve so)
  // force_reference = wb_level: arad_ref follows the radiation force over the level sets
  // of Phi (FrefLevel); its change from the pgen's (cln_fref 2) as half-cell potentials
  bool fref_lvl = false;
  bool fref_lvl_live = false;   // arad_ref holds the wb_level reference
  bool fref_lvl_meas = false;   // a solve with feedback set cln_fref 1 this step
  bool fref_lvl_nofile = false;   // a restart file without wb_level's channels
  bool FrefLvlRst() const {return fref_lvl && !fref_lvl_nofile;}   // rst channels
  int FrefSlots() const;   // the slots of cln_fref held (its file channels: 9, or 3)
  // wb_level_bins: phi = bins of Phi_eff (phicc0), a_ref = -grad psi(Phi) in the vector
  // layout (cln_fref 0..2, 3 + 2 d + s); auto decides once (FrefLevelMode)
  int fref_lvl_nb = 0;   // wb_level: the bin count
  bool fref_lvl_phi = false, fref_lvl_set = false;
  bool fref_wvec_ok = false;   // a pgen whose split work takes cln_fref 0..2
  DvceArray5D<Real> fref_lvl_f;   // phi: the force density of the last solve (m,3,k,j,i)
  // the reference's host tables (x1 shells: the acceleration of each row and cell; phi:
  // the Gamma of each bin) at the end of the last step and its rate of change; the dt of
  // the step being taken and that of the reference held.  In the restart file (the
  // channel of cln_fref_set, FrefTabPack); an attempt that dt_retry repeats does not
  // write them
  std::vector<Real> fref_te, fref_ts;
  bool fref_rate = false;   // a rate was there before: the next one is used
  bool fref_a0 = false;   // cln_fref 2 holds the pgen's a_ref (not restored by a retry)
  bool fref_try = false;   // (fref_te: of the first step's try, ClosureRedo; not kept)
  Real fref_tdt = 0.0, fref_tda = 0.0;
  void FrefMeasure(std::vector<Real> &te);
  void FrefApply(Real dt);
  std::vector<Real> FrefTabPack(size_t nmax) const;
  void FrefTabSet(const HostArray4D<Real> &w);
  // psi(Phi) = -int Gamma dPhi, Gamma linear between the bin centres, constant beyond;
  // t: the nb + 1 edge psi, the nb + 1 edge Gamma, the nb centre Gamma
  struct LvlPsi {
    DvceArray1D<Real> t;
    Real p0 = 0.0, dp = 1.0;
    int nb = 0;
    KOKKOS_INLINE_FUNCTION Real operator()(const Real f) const {
      const int b = Kokkos::min(Kokkos::max(static_cast<int>(Kokkos::floor((f - p0)/dp)),
                                            0), nb - 1);
      const Real h = 0.5*dp, s = f - (p0 + b*dp), ge = t(nb + 1 + b),
                 gc = t(2*nb + 2 + b);
      if (s < 0.0) return t(b) - ge*s;   // below the first edge
      if (s > dp) return t(b + 1) - t(nb + 2 + b)*(s - dp);   // above the last
      if (s <= h) return t(b) - (ge*s + (gc - ge)*s*s/(2.0*h));
      const Real u = s - h;
      return t(b) - ((ge + gc)*0.5*h + gc*u + (t(nb + 2 + b) - gc)*u*u/(2.0*h));
    }
  } fref_lvl_psi;
  int FrefKind() const {return fref_lvl_phi ? VET_FREF_VEC : force_ref;}   // RefForce
  int64_t fref_lvl_cnt[4] = {-1, -1, -1, -1};   // the last printed cut counts
  // split with be: the pgen accumulates its increments (acc = gam0_s acc + incr) and
  // the be write-back makes E pay exactly fref_wacc (times dt_solve/dt_mesh)
  DvceArray4D<Real> fref_wacc;
  int fref_hnst = 0;
  Real fref_hgam0[4] = {0.0, 0.0, 0.0, 0.0}, fref_hbeta[4] = {0.0, 0.0, 0.0, 0.0};
  bool FrefWaccOn() const;
  // sdirk2: each stage solve pays the reference work of the hydro stage before it
  bool FrefWaccStage() const;
  bool FrefWaccNow() const;   // this solve pays the work at its own velocity
  Real FrefWaccShare() const;   // the share of fref_wacc this solve pays
  // gam0 of the hydro stage whose beta dt is bdt (FATAL if none matches)
  Real FrefWaccGam0(Real bdt, Real dt_mesh) const;
  DvceArray4D<Real> FrefWacc();   // the accumulator, shaped as arad_ref

  // ---- implicit face fluxes (constants: rad_vet_defs.hpp)
  // time2_face_fct: the restart file carries K1's face energy flux t2pf1 (one slab per
  // direction, kVetFaxRstMagic); old files' implicit_hr_cmem_rst slabs: read, ignored
  int FaxRstNslab() const {
    const int nd = trans_on ? (trans_x3 ? 3 : 2) : 1;
    return (t2pf1_ok && t2pf1.extent_int(0) > 0) ? nd : 0;
  }
  void FaxRstPack(DvceArray5D<Real> out, int nmb);
  bool FaxRstUnpack(DvceArray5D<Real> in, int nmb, int nsl);
  // Zalesak rounds: R exchanged only when a cell within 2 ng of a face changed; a round
  // evaluates only cells whose stencil changed (bitwise). Counters: rounds, exchanges
  Real zl_rounds = 0.0, zl_halos = 0.0;
  // implicit_flux_beam = halfrange: F = (1 - w) F_central + w c (r+_L E_L + r-_R E_R),
  // r+- = H+-/J along the normal, w = exp(-(tau_f/tau0)^2) (implicit_blend = tau) or 1
  bool impl_beam_hr = false;
  // ---- implicit transverse (x2/x3) coupling
  bool trans_on{};              // transport == implicit and the mesh is multi-D
  bool trans_x3{};              // ...and three-dimensional
  DvceArray4D<Real> f0x2, f0x3;   // face-normal comoving x2 / x3 fluxes, restart state

  // ---- the linear solve (Krylov cost options: off, nothing allocated)
  DvceArray5D<Real> ost;        // (m,19,k,j,i) stencil
  DvceArray1D<Real> lay_part;   // layout_invariant_mode = block: VetLayReduce partials
  Kokkos::View<Real*, Kokkos::HostSpace> lay_part_h;   // their host copy
  bool pred_ok{};               // a previous-step increment is stored
  Real pred_dt{};               // dt of that step
  DvceArray5D<Real> ipred;      // (m,3,k,j,i): dE_prev, dT_prev, T^n of this step

  // ---- time_scheme = sdirk2: two implicit stage solves inside the Heun stages
  bool t2_ok{};                 // a valid FSAL slope K1 is stored
  int t2_solve{};               // what the next ImplicitSolve does (VET_T2S_*)
  bool t2_fail{};               // the last stage solve was not admissible
  void Time2Stash();
  // Ebnd (diagnostic, set by a pgen): radiation energy put in through the physical x1
  // faces over the accepted steps, the face flux L = sum A F1 of each solve weighted
  // as U^{n+1} (sdirk2 tableau, or backward Euler's own)
  bool ebnd_on = false;
  Real ebnd_acc = 0.0;            // accumulated energy (code units)
  bool ebnd_split = false;   // ebnd_split: inner and outer faces apart
  Real ebnd_acc_in = 0.0, ebnd_acc_out = 0.0;
  Real ebnd_acc_src = 0.0;   // ebnd_split: also the esrc deposit (chat/c) sum esrc V
  Real ebnd_s1 = 0.0, ebnd_s2 = 0.0;
  Real ebnd_s3 = 0.0;   // esrc sum of the last accepted solve (next K1; rst trailer)
  bool ebnd_s3_ok = false;
  // E the implicit_pos_floor write-backs created, same weights; u3 (K1) as s3
  Real ebnd_acc_un = 0.0, ebnd_u2 = 0.0, ebnd_u3 = 0.0;
  Real EbndEsrc();
  void EbndStart();
  void EbndStage1();
  void EbndAccept(Real dt, bool t2step);
  // implicit_hold: cells a pgen holds (hold_m = 1) are Dirichlet rows of every solve;
  // the write-back leaves them to the pgen
  DvceArray4D<Real> hold_m;
  Real t2_nstep{}, t2_nbe{}, t2_nfall{}; // stage steps, BE steps, fallbacks (counters)
  // time2_auto_be = N (0 off): after a stage fallback the next steps take backward
  // Euler; stages retried after 1, 2, 4, ... N skipped steps (restart state)
  int t2_abe = 16;              // N
  int t2_abe_len = 0;           // current skip-run length (0 = stage mode)
  int t2_abe_left = 0;          // skipped steps left in the current run
  bool t2_abe_now = false;      // this cycle skips the stages
  bool t2_beonly = false;   // time_scheme = be: sdirk2 with every step a skip step
  Real t2_abe_n = 0.0;          // steps taken by time2_auto_be (counter)
  Real t2_abe_ntry = 0.0;       // stage retries after a skip run
  Real t2_abe_nok = 0.0;        // of which succeeded
  // sdirk2 wall-time split (rank 0, diagnostic): clean stage steps, failed attempts,
  // their redo, auto_be steps, other BE steps, discarded dt_retry attempts
  Real t2w_clean = 0.0, t2w_fail = 0.0, t2w_redo = 0.0;
  Real t2w_abe = 0.0, t2w_be = 0.0, t2w_retry = 0.0;
  bool Time2AutoBeBegin();
  void Time2AutoBeEnd(int kind, Real tw_a, Real tw_b);
  Real t2_dtprev{};             // dt of the previous step (extrapolation)
  bool t2_vprev{};              // vet_prev holds the tensor of the previous step
  // the SDIRK2 tableau (utils/imex_sdirk2.hpp), g = 1 - 1/sqrt 2: stage 1 t2inc =
  // t2_a21 dt K1; stage 2 start = t2_w0 (U^n + Y2),
  // t2inc = dt (t2_c31 K1 + t2_c32 K2)
  Real t2_a21 = 0.0, t2_w0 = 0.5, t2_c31 = 0.0, t2_c32 = 0.0;
  DvceArray5D<Real> t2k1;       // (m,VET_T2_NK,k,j,i) the FSAL slope K1 (restart state)
  DvceArray5D<Real> t2k2;       // (m,VET_T2_NK,k,j,i) the stage-2 slope K2
  DvceArray5D<Real> t2inc;      // (m,VET_T2_NK,k,j,i) old vector - stage start state
  DvceArray4D<Real> t2f1, t2f2, t2f3;  // face fluxes of U^n (Heun average)
  bool pred2_ok{};
  Real pred2_dt{};
  DvceArray5D<Real> vet_prev;   // start-of-step tensor of the previous step
  void Time2Init(ParameterInput *pin);
  bool Time2Active();           // the next step runs the stages (else BE)
  void Time2FormStage(int stage, Real dt);
  // sdirk2 with Heun hydro: the stage-1 solve on the gas at t^n + g dt, the hydro's
  // stage-2 flux at t^{n+1} (t2hs: the gas U* of Heun stage 1)
  void Time2GasTime(Driver *pdrive, int which);
  // merged lateral groups (<hydro>/merge_lat) as one cell of the solve: MlatSolve
  bool MlatSolve() const;
  void MlatMean(const DvceArray5D<Real> &a, const int n);
  void MlatMean(const int slot);   // (of cln_w)
  Real MlatMomentum(const DvceArray5D<Real> &old);
  void MlatSlopes(const DvceArray5D<Real> &k);
  DvceArray5D<Real> t2hs;
  // the one build: K2 (t2k2, t2pf2) and U* live only while the spare moment set's
  // buffer holds nothing (a step's start .. its stage-2 sweep): there if they fit
  bool cln_hsmo = false;   // (t2hs there: ClosureExtrap must shift the sets)
  void StageScratch(const bool hs);   // hs: t2hs, before stage 1; else K2, in it
  int t2_gt = 0;   // last Time2GasTime step of this stage loop
  void Time2Restore(Driver *pdrive);

  static constexpr Real kPredTcap = 1.1;   // first iterate: T within this factor of T^n
  // implicit_pos_floor: the E floor creates no energy; the raise is paid by the cell's
  // gas above its floor, then by the radiation of its radial column (one MeshBlock:
  // local, exact, layout invariant), nearest cells first
  DvceArray4D<Real> pgc_def;      // (m,k,j,i) uncovered gas raise x volume
  DvceArray4D<Real> pfc_def;      // (m,k,j,i) uncovered floor energy of the cell
  void Time2Report();
  int Time2RstNchWant();        // restart channels this run keeps (0 unless sdirk2)
  int Time2RstNch();            // ...and writes (0 unless a slope is stored)
  // a file's channels fit
  bool Time2RstAccept(const int nfile, const int ver, const int fl);
  int t2_nfv = 0;               // conservative-ray intensity channels of the file
  int t2_ntd = 0;               // cubed sphere: the I^n channels, after those
  void Time2RstPack(DvceArray5D<Real> &a, int nmb, int m0 = 0, int w0 = 0);
  void Time2RstSet(int ch, const HostArray4D<Real> &w, int nmb);
  // the rays' light, a file's last nl channels, on the host until the first build
  // (LcTdInit): its array (nmb, nl, k, j, i), to be filled.  Time2RstNfh: of the
  // t2_nfv + t2_ntd channels those before it (the cubed sphere's)
  Real *Time2RstLight(int nmb, int nl, int n3, int n2, int n1);
  int Time2RstNfh() const {return RstCssc() ? t2_nfv : 0;}
  int Time2RstBytes(const int ch);  // its bytes per value in the file: 4, 5 (Rst40) or
                                    // whole Reals

  // ---- <hydro>/rad_signal_speed reads opac(VET_OP_T) and the closure tensor: in the
  // restart (kVetRssRstMagic), else filled before the first dt (RssPrime)
  //! the tensor the signal speed reads: 0 E/3, 4 vet_cell (D_dd), 5 cln_s (D)
  int RssMode() const;
  int RssRstMode() const;   // RssMode + 16 (extended restart state)
  int RssRstNch(int mode) const;  // channels written: opac(VET_OP_T) + the tensor's
  //! array and channel of restart channel n of a mode
  void RssSlot(int mode, int n, DvceArray5D<Real> *&a, int &c);
  void RssRstPack(DvceArray5D<Real> &dst, int nmb, int mode, int m0 = 0);
  void RssPrime(bool restart);
  DvceArray5D<Real> rss_stage;   // (nmb, nch, k, j, i) read from the restart file
  int rss_stage_mode = -1;       // mode of rss_stage, -1 = nothing staged

  // time2_face_fct: Zalesak positivity limiter on the face fluxes of the explicit stage
  // increment t2inc, face part G_f = A_f (c1 t2pf1 + c2 t2pf2). A cell with E + dE <= 0
  // gets R = (1 - 1e-12) Q/P (Q = V E + V dE + P - I + I(R), P/I its out/inflow); a face
  // takes its donor's R on both sides (energy and momentum exact); rounds until no cell
  // is newly limited, the rest goes to posfix
  DvceArray5D<Real> t2pf1, t2pf2;   // (m,3,k,j,i) (chat/c) F_applied of K1 / K2's solve
  bool t2pf1_ok = false, t2pf2_ok = false;
  // BoundaryEnergyAcc: cln_lacc(m,4,k,j) = energy through the physical x1 faces so far,
  // inner (0, + inward), outer (1, + outward), the old vector's face part (2, 3);
  // cln_ldt = the step's dt (0: none yet)
  DvceArray4D<Real> cln_lacc;
  Real cln_ldt = 0.0;
  void BoundaryEnergyAcc(int stage, Real c1, Real c2, Real w, Real dt);
  // ShellEnergyAcc (cln_lson, the star's history): the same of every x1 face, summed over
  // its shell and all ranks: cln_lsh[g] the energy A Phi that moved E through face g
  // (block index + nx1 x row of blocks) over the step, cln_lsh[n + g] the part (4/3) v E
  // the gas carries; cln_lsdt the step's dt.  StepLum: the luminosity, com the comoving
  bool cln_lson = false, t2_lim = false;   // (t2_lim: Time2FaceFct limited this stage)
  std::vector<Real> cln_lsh;
  Real cln_lsdt = 0.0, cln_lsrc = 0.0;   // (cln_lsrc: the energy that esrc gave)
  void ShellEnergyAcc(const Real wt, const bool cut = false);
  bool StepLumOk() const {return cln_lsdt > 0.0 && !cln_lsh.empty();}
  Real StepLum(const int g, const bool com) const {
    return (cln_lsh[g] - (com ? cln_lsh[cln_lsh.size()/2 + g] : 0.0))/cln_lsdt;
  }
  Real t2_ffct_calls = 0.0, t2_ffct_cells = 0.0, t2_ffct_left = 0.0;
  Real cln_wbn = 0.0, cln_wbr = 0.0, cln_wbk = 0.0;   // clean_wb_fct: fired, rounds, kept
  Real t2_ffct_rmax = 0.0, t2_ffct_de = 0.0, t2_ffct_nop = 0.0, t2_ffct_fill = 0.0;
  // t2_ffct_emin = th: a limited cell keeps th V E^n; counted: cells left below th E^n,
  // min E/E^n of limited cells
  static constexpr Real t2_ffct_emin = 0.1;
  Real t2_ffct_nemp = 0.0, t2_ffct_qmin = 1.0e300;
  // stage-start E raised to th E^n from the gas (OldVector); cells the gas did not cover
  Real t2_spos_n = 0.0, t2_spos_un = 0.0;
  void Time2FaceFct(int stage, Real c1, Real c2);
  // the stage-2 start's local pairs (theta): positive by construction
  void Time2StagePos();
  Real t2_spl_n = 0.0, t2_spl_left = 0.0;   // cells with theta < 1, cells still below
  bool am_vec = false;             // <hydro>/am_vector: the vector form
  DvceArray4D<Real> amk1;         // spin slope (FSAL)

  // evolved variables
  DvceArray5D<Real> u0;         // (E, F1, F2, F3)
  DvceArray5D<Real> u1;         // state at the start of the substep
  DvceArray5D<Real> coarse_u0;  // on 2x coarser grid (for SMR/AMR)
  DvceFaceFld5D<Real> uflx;     // fluxes on cell faces
  DvceArray5D<Real> opac;       // rho*kappa per cell, VET_NOPAC components

  DualArray1D<Real> cnt;   // implicit-solve counters (VET_CNT_*), Reals: cannot wrap

  MeshBoundaryValuesCC *pbval_u;   // boundary communication

  // timestep bookkeeping
  Real dtnew{};   // implicit_cfl*min(dx)/c (implicit_cfl > 0), else FLT_MAX
  Real dt_sub{};  // dt of the stage solve being taken
  int nsub{};     // always 1 (no sub-cycling)

  RadiationVetTaskIDs id;

  // functions
  void AssembleRadVetTasks(std::map<std::string, std::shared_ptr<TaskList>> tl);
  //! dt_sub = dt_mesh (nsub = 1); returns nsub
  int SetSubsteps(Real dt_mesh);
  //! print the implicit-solve counters (called from the destructor, rank 0)
  void ReportCounters();
  //! the two opacity tables (opacity = table), set by the pgen
  void SetOpacityTables(const DvceArray2D<Real> &kr, const DvceArray2D<Real> &kp,
                        const DvceArray1D<Real> &lT, const DvceArray1D<Real> &lD,
                        const int nT, const int nD);
  //! reference acceleration of force_reference = wb_arad (caller keeps it alive)
  void SetForceReference(const DvceArray4D<Real> &a);
  void FrefLevel(bool end);   // force_reference = wb_level: the next step's reference
  void FrefLevelMode();   // wb_level_bins: shell or phi, once
  void FrefLevelPhi(int mode, std::vector<Real> &tb);   // wb_level_bins = phi
  void SetX1maxBathColumns(const DvceArray3D<Real> &eb);
  void SetX2FaceFlux(const DvceArray3D<Real> &flo, const DvceArray3D<Real> &fhi);
  // ---- implicit transport (rad_vet_params_implicit.cpp)
  //! read the implicit-solver parameters, allocate its arrays
  void ImplicitInit(ParameterInput *pin);
  // icr_fmeas (pgen, fresh starts, rad_vet_steady.cpp): one more IcRadRun pass with the
  // force on the gas; its x1 momentum deposit dm - dt rho a_ref into icr_dm, gas restored
  bool icr_fmeas = false;
  // icr_mode, how far this round relaxes the light (star_ic_equil's mixed rounds): to
  // steady_tol of each cell's E; ROUGH: of the largest E (what thin layers lack then, the
  // next rounds give); ONE: one pass at the full step, the pgen mixes E and T of the
  // rounds.  icr_fac: the step factor the last round reached
  int icr_mode = VET_ICR_FULL;
  Real icr_fac = 0.0;
  DvceArray4D<Real> icr_dm;
  Real icr_dm_dt = 0.0;
  // (pgen, star_ic_equil with mlt_flux_frozen) > 0: the relax of SteadyStart holds this
  // cell's gas energy (its T stays the column's: convection, not radiative equilibrium,
  // sets it).  In the solve such gas has no response (a heat capacity without bound): it
  // emits and absorbs at its T, and what it gains or loses is what convection carries
  DvceArray4D<Real> icr_hold;
  bool GasHeld() const {
    return cln_insteady && cln_vzero && icr_hold.extent_int(0) == pmy_pack->nmb_thispack;
  }
  //! spherical-polar wedge: fatal on an unsupported configuration (after ImplicitInit)
  void SphericalCheck(ParameterInput *pin);
  // spherical-polar or cubed-sphere mesh: the kernels take the Coordinates geometry
  bool sph_geom = false;
  bool cs_geom = false;   // cubed sphere (sets sph_geom too)
  // cubed-sphere transverse operator (CubedInit):
  //   vetbcs    mb_bcs with BoundaryFlag::panel read as block (a seam is an open face)
  //   cs_seam   per MeshBlock: its inner_x2, outer_x2, inner_x3, outer_x3 face is a seam
  //   csg2/3    seam geometry (VetCsSeamGeom) of the x2 / x3 seam faces,
  //             (m, {dth, angm, sfoot, smid}, along-seam cell incl. ghosts, side lo/hi)
  DualArray2D<BoundaryFlag> vetbcs;
  DualArray2D<int> cs_seam;
  DvceArray4D<Real> csg2, csg3;
  void CubedInit();
  //! print the timers and positivity totals of the implicit transport
  void ImplicitReport();
  DvceArray1D<Real> acl_cnt_d;   // StageTimers clips (0 E raised, 1 |F| scaled)
  void EventTotals(Real *v);
  //! Cartesian rays: read <rad_vet>/vet_*, check the mesh, allocate
  void RayCartSetup(ParameterInput *pin);
  // 1 a Cartesian mesh, 0 none, -1 not known yet (RaySlabSelect)
  int vgd_slab = -1;
  void RaySlabSelect();
  // the x1 faces
  DvceArray2D<Real> vgd_sx1f;
  void RaySlabGeom();
  DvceArray4D<Real> vgd_cfa;      // (nmb, 3, nx3, nx2): r-face vector areas / r_f^2
  // ---- the implicit stage solve (rad_vet_tasks.cpp)
  TaskStatus StageSolve(Driver *d, int stage);
  // the step's radiation (rad_vet_imex.cpp), called by Driver::Execute
  void RunStage(Driver *pdrive, const int stage);
  bool Time2Stage(Driver *pdrive, const int stage);
  void Time2Accept(Driver *pdrive);
  void BackwardEuler(Driver *pdrive);
  // the steps of StageSolve, in order (rad_vet_tasks.cpp)
  void SolveBegin();
  void StageClosure();
  // closure = m1 | fld (closure/rad_vet_closure_local.cpp): the closure of the cells' own
  // E and F, no rays; cln_loc 0: vet
  int cln_loc = 0;
  Real loc_len = 0.0;        // the longest side of the mesh (fld)
  DvceArray5D<Real> loc_e;   // m1: |f_0|; fld: E_0, its gradient and rate (5)
  DvceArray5D<Real> loc_p;   // fld on the cubed sphere: E_0/E as a tensor (6); m1:
                             // the faces' upwind light (24, M1FaceLight)
  void ReadLocalClosure(ParameterInput *pin);
  void LocalArrays();
  void LocalClosure(const bool it);
  void LimiterClosure(const bool it);
  void M1Closure(const bool it);
  void LocalMix();
  void M1Carry();
  void M1FaceLight(const bool it);
  void M1Rates();
  Real loc_df = 0.0;         // m1: the largest change of a pass's flux factor
  // the closure's variable in the passes of a solve (LocalMix): what this pass reads,
  // what the solve makes of it, and the differences of the passes held
  static constexpr int kLocMix = 5;
  DvceArray5D<Real> loc_x, loc_g, loc_h;
  int loc_nh = 0;            // passes seen by the mixing
  bool loc_ren = false;      // m1: the next pass renews M1FaceLight's
  int loc_n0 = 0;            // m1: passes since they were made
  int loc_nr = 0;            // m1: times they were made in this stage's solve
  Real loc_r0 = 0.0;         // m1: loc_r2 of the second of them
  Real loc_m[kLocMix][kLocMix] = {}, loc_r2 = 0.0;
  void LimiterGradient();
  void LimiterFaces();
  void StressTables(const SolveArgs &x, const SolveArgs *px);
  void StressShares(const SolveArgs &x, const SolveArgs *px);
  void LimiterFlux(const int e);
  void LocalEnds();
  SolvePass PassSetup();
  void FirstPass();
  void PassClosure(SolvePass &p);
  void PassRows(const SolvePass &p);
  bool PassSolve(SolvePass &p);
  void PassUpdate(SolvePass &p);
  bool PassSettled(SolvePass &p);
  void SolveEnd(SolvePass &p);
  void VerdictSolve(const SolvePass &p);
  void UpdateState(const SolvePass &p);
  void VerdictState(const SolvePass &p);
  void InitArrays();
  void CheckKeys(ParameterInput *pin);
  void CsGeometry();
  void SteadyStart(Driver *pdrive);
  void InitFaceFluxes();
  void OldVector();
  void BuildClosure();
  void StartGas(const bool on);
  void PredictState();
  void RayMoments(HistArr5D dst, const bool solve = true);
  void ClosureExtrap();
  void ClosureAfterSolve();
  void ClosureIterate();
  void IterateState(const bool fit = false);
  void RayBuild();
  void StageOpacity(const bool op = true);
  void IterateOpacity();
  void TraceRays();
  void RaysNoBath();   // (what the cells alone send: the open x1 faces' row, BathRows)
  void BathRows();
  void RayCut();
  int RayShares();
  void RayHeadCut();
  // built: right after a ray build (TraceRays), where the solver's work vectors cln_w.o
  // are dead (the mem_arena lays them over the intensities a build rewrites): the fill's
  // scratch then lies in cln_w.o when that is its own allocation, else a per-call View
  void ClosureFill(const bool built = false);
  void FaceCoefficients(const bool fop = false);
  void FluxCeiling();
  void AdvectiveCoefficients();
  void FirstIterate();
  // beta: CLW_BT, CLW_RE only; lat false: CLW_L holds E_k's lateral sums
  void RightHandSide(const bool beta = false, const bool lat = true,
                     const bool faces = true);
  bool cln_bkeep = false;   // (its beta, lateral sums and p dV stand: PassRows)
  void PreconditionerSetup();
  void Precondition(const int src, const int dst);
  MgLevel GetMgLevel(const int l);
  void LineSolve(const MgLevel &lv, const int src, const int dst,
                 const int col, const int lim = -1);
  void CoarseSetup();
  void VCycle(const int l, const int src, const int dst);
  void ApplyOperator(const int src, const int dst, const int div = -1);
  int SolveBiCGStab();
  Real NewtonUpdate();
  Real VelocityUpdate();
  void CopyIterate();
  int CountUnrealizable();
  void FaceBracket();
  void FluxMemoryKeep(const bool save);
  // ray history a failed stage's builds change: kept at the stage-loop start, put back
  // with U^n (Time2Stash, Time2Restore) for the backward-Euler redo
  struct RayKeep {
    DvceArray5D<Real> v[5];
    int rcut = -1;
    bool k1ok = false;
    bool frs = false;   // cln_fref_set at the stage-loop start (Time2Stash)
  } cln_rk;
  void RayHistory(const bool save);
  void FluxMemoryInc(const bool two, const Real c1, const Real c2, const Real w1,
                     const Real w0);
  void FluxMemoryRetry(const bool save);   // dt_retry: d to / from cln_rstd
  int Time2FctSlot(const int q) const;   // time2_face_fct's two scratch slots of iw
  void Time2FctHalo(const int c);
  // closure components in the restart (extrap history) in RstSlot order
  int RstNq() const;
  int RstCs(const int n) const;
  // the rays' channels of the restart (I^n; cs: 12 of an old layout, zeros, before them)
  int RstNfv() const;
  bool RstCssc() const {return cln_cssc;}   // the cubed sphere's sc-ray channels
  DvceArray5D<Real> &RstFv() {
    HrTdRst();
    return vgd_tdr;   // I^n
  }
  // a dump before the first build after a restart: the file's channels as read, a
  // MeshBlock at a time from the host (vgd_tdrh), not all of them through the device
  bool RstFvHost() const {return !vgd_tds.is_allocated() && vgd_tdrh.is_allocated();}
  void CsFaceTie(const int nc, const int c0, const int c1 = 0, const int c2 = 0,
                 const DvceArray5D<Real> &fa = DvceArray5D<Real>(),
                 const bool flux = false);
  void CsLateralStress(const int e);
  // the work vector whose lateral sums CsLateralStress holds (-1: none): they are made
  // again only after a change of that E or of the closure's D.  Reset at every solve's
  // start (StageSolve, FirstIterate), so nothing outside the passes has to know it
  int cln_ysl = -1;
  void WriteBack();
  void WbFct(const SolveArgs &x, const SolveArgs *px, const DvceArray5D<Real> &fp,
             const bool pfo, const DvceArray5D<Real> &pf);
  SolveArgs MakeArgs();
  Real MeshBlock0Dx(const int d, const int row = 0) const;
  const void *DevCopy(const void *p, const size_t n, const int s);
  template <class T> const T *SolveDev(const T &x, const int s) {
    return static_cast<const T *>(DevCopy(&x, sizeof(T), s));
  }
  const SolveArgs *DevArgs(const SolveArgs &x, const int s);
  template <typename T>
  void GhostFillT(DvceArray5D<T> a, const int c0, const int nc, const bool phys,
                  const int part, const int dep = 0,
                  const std::array<uint32_t, 4> fm = {~0u, ~0u, ~0u, ~0u});
  void GhostFill(DvceArray5D<Real> a, const int c0, const int nc,
                 const bool phys = true, const int part = 0, const int dep = 0,
                 const std::array<uint32_t, 4> fm = {~0u, ~0u, ~0u, ~0u});
  // dep: ghost layers its readers need (0 = all ng); fm[f]: components (bit n for c0 + n)
  // the ghosts of face family f take (3 at edges and corners, HaloInit)
  template <typename T> struct GSeg {
    DvceArray5D<T> a; int c0, nc; bool phys; int dep = 0;
    std::array<uint32_t, 4> fm = {~0u, ~0u, ~0u, ~0u};
  };
  template <typename T>
  void GhostExchange(const std::vector<GSeg<T>> &sg, const int part);
  template <typename T>
  void GhostPhys(DvceArray5D<T> a, const int c0, const int nc);
  void GhostDefer(DvceArray5D<Real> a, const int c0, const int nc,
                  const int dep = 0, const bool phys = true);
  void GhostFill(const WorkVec &a, const int c0, const int nc,   // in one array
                 const int part = 0, const int dep = 0,
                 const std::array<uint32_t, 4> fm = {~0u, ~0u, ~0u, ~0u});
  void GhostDefer(const WorkVec &a, const int c0, const int nc, const int dep = 0);
  void GhostFlush();
  // layered cubed sphere: the x1 ghosts past a panel edge at an interface (LayerBV::
  // SeamCorners through cln_hpw, cln_hpb's x1_wide twin), after FillCC
  void LayerSeamCorners(DvceArray5D<Real> a, const int c0, const int nc);
  std::array<Real, 2> GlobalDots(WorkVec w, const int n, const std::array<int, 4> ab);
  Real GlobalReduce(Real v, const bool max);
  Real SumCells(const DvceArray4D<Real> &a);

  Real cln_c0 = 0.1;            // closure_w_c0: C1 below which w = 0
  Real cln_c1 = 0.5;            // closure_w_c1: C1 above which w = 1
  Real cln_tol = 1.0e-10;       // solver_tol: relative residual of the linear solve
  bool cln_insteady = false;    // in SteadyStart's passes
  int cln_maxit = 800;          // solver_maxit: BiCGStab iterations
  bool cln_swp2 = false;        // the solve is slow: VCycle's second sweeps
  std::array<Real, 2> cln_capr{};   // |r| and tol of the last solve at solver_maxit
  std::map<std::array<int, 7>, DvceArray1D<int>> cln_pcrl;   // PCR lines of a colour
  // the PCR line factorization of each mg level's x1 rows (cln_pcr2's multipliers per
  // round and final diagonal, by line), made by the first line solve of a colour in a
  // SolveBiCGStab and read by the rest of it (cln_pcrf_on); in the arena's solver region
  // (carve group 4, MemArenaCarves), live only within one linear solve
  bool cln_pcrf_on = false;
  std::vector<char> cln_pcrf_ok;   // (level, colour): made in this solve
  int64_t PcrFactorReals(const int nx, const int64_t nlines) const;
  int64_t PcrFactorNeed() const;   // all levels' Reals
  static constexpr int cln_optn = 3;   // opacities refreshed in passes < 3
  DvceArray5D<Real> cln_st;     // the operator's rows (CLN_ST per active cell; 7)
  bool cln_ysum = false;        // clean_stag_lat_sums: the sums Y off the cubed sphere
  DvceArray5D<Real> cln_yl;     //   in their own array
  int cln_maxnl = 50;           // newton_maxit: Newton iterations
  Real cln_tol_nl = 1.0e-11;    // newton_tol: Newton tolerance (relative dE, dT, dv)
  Real cln_flrun = 0.0;         // the last write-back's implicit_pos_floor creation
  int cln_flrid = -1;           // its cycle and t2s, 4 ncycle + t2_solve
  int lc_node = 0;             // dbg_lc_node (test): ranks taken as one node
  bool lc_edge = false;        // dbg_lc_edge (test): the held light lies across 2^32
  bool cln_laydbg = false;      // dbg_lay_book (test): the energy at a layer interface
  int cln_dbginf = -1;          // dbg_inf (test): the cycle of the injected inf
  // dbg_poison (TEST only): the poison of invalid slots (NaN or 1e300), cln_poisonon: on
  Real cln_poison = 0.0;
  bool cln_poisonon = false;
  Real cln_poisoncnt = 0.0;   // ghost slots left poisoned after the fills (rank 0, sum)
  template <typename T>
  void GhostPoison(const GSeg<T> &s, const bool pre);
  int cln_dbgrej = -1;          // dbg_reject (test): the cycle of the injected value
  int cln_dbgcone = -1;         // dbg_cone_state (test): the cycle of a stored-state cut
  // dbg_rst_sums C (diagnostic, read when named): cycles C .. C + 3 print layout-free
  // hashes of the cross-step state at each step's start and end (DbgSums)
  int cln_dbgsum = -1;
  void DbgSums(const char *where);
  int cln_edep = 1;             // the depth of E_k's ghosts (AdvectLight's slopes: 2)
  // ray_fvc: the rays' extra emission over kP a T^4 at the old vector's T, per cell
  // (OldVector from fvc_dsb; RightHandSide's emission factor)
  DvceArray4D<Real> fvc_er;
  // a restart file of a run with face_in = true (a key of the former ray sweep): six
  // channels more per closure record, read past; _ch: how many (RstNq, Time2RstAccept)
  bool cln_fin_rst = false;
  int cln_fin_ch = 0;
  bool cln_bth = false;         // light falls on an x1 end (a bath, a beam): cln_s holds
  // BathRows' slots; the file holds them; _ch: its channels
  bool cln_bth_rst = false;
  int cln_bth_ch = 0;
  DvceArray4D<Real> cln_bcf;    // RaysNoBath's end faces (m,k,j,end; 2 + end: J)
  bool cln_nbon = false;        // in RaysNoBath; cln_nbe: the baths it leaves out (lines
  // that move meanwhile take the light with them, LcMove)
  Real cln_nbe[2] = {0.0, 0.0};
  Real cln_raymin = 1.0e-3;     // closure_ray_min: centre of the rays' closure share
  // clean_ray_cut (RayCut): no rays below shell cln_rcut, the state's own in every build.
  // ray_cut_pad: the lines start that many shells below it (LcBase)
  bool cln_rcut_on = false;
  int cln_rcut = -1;
  int vgd_tdb0_rst = -1;       // a restart file's (rad_vet.cpp)
  // the cut's lower bound known at setup (RayHeadCut; 0 none): ray_cut_floor in a
  // restart file
  int cln_rcut_lo = 0, cln_rcut_lo_rst = 0;
  bool cln_rcut_lw = false;    // (a cut held at the bound: said once)
  int cln_rcut_pad = 16;
  Real cln_rcut_thick = 20.0;  // ray_cut_thick: chi dr exempting a cell's R (0 off)
  Real cln_rcut_r = 0.003;
  // ray_cut_err (0 off): the limit's rms error in K/J left in
  // a shell
  Real cln_rcut_err = 0.0;
  ParameterInput *pin_rcut_ = nullptr;
  bool cln_k1ok = false;        // K1 = f(U^n) valid: also for BE steps
  void FaceDonor(const bool first, const bool lat = true, const bool made = false);
  void CrossOperator(const int e, const int dst, const int div = -1);
  void WorstCell(const Real dnl, const Real dnl0);
  // clean_stag_xdonor: cross flux of the iterate as a donor-cell coefficient of its face
  bool cln_xd_on = false;
  bool cln_st7 = false;   // the operator's rows are 7-point (no cross factor; cs)
  bool cln_fwq = false;   // RhsFaces left the pass's al, ar in CLF_QL (2)
  bool cln_xop = false;   // the solve's passes from here on: C itself (CrossOperator)
  // 3 slots: qL >= 0, qR <= 0, the lagged explicit flux; CLF_XC: C(E_k), C's last
  // change (cln_xop: its factor)
  int cln_xqs = -1;
  bool cln_lzbook = false;  // the L_z ledger: cubed sphere, or 3-D spherical polar
  DvceArray1D<Real> cln_ccnt;    // silent clamps' counts (VET_CC_*, CLEAN CLAMP)
  bool cln_tfix = false;    // passes without gas coupling: T stays the first iterate's
  // L_z ledger (clean_cs_lz_abs = 2; VetLzKey): cln_lzl the L_z the gas does not take,
  // booked as the radiation's, with its slopes K1, K2, stage-start increment and
  // pending stage-1 part; cs: with the L_z that crossed the radial boundaries
  Real cln_lzl = 0.0, cln_lzs1 = 0.0, cln_lzs2 = 0.0, cln_lzc = 0.0, cln_lzp = 0.0;
  // 3-D sp: the radiation's torque through the physical x1 faces, a boundary flux booked
  // alike (l, K1, K2, increment, pending); Lz_rflx the last step's over its dt; cln_lzi,
  // cln_lzif, cln_lzia: the inner x1 face's part
  bool cln_lzro = false;
  Real cln_lzr[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
  Real cln_lzrf = 0.0, cln_lzra = 0.0;
  Real cln_lzi[5] = {0.0, 0.0, 0.0, 0.0, 0.0}, cln_lzif = 0.0, cln_lzia = 0.0;
  int cln_lzrc = -1;
  ParameterInput *cln_lzpin = nullptr;
  void LzBook(const Real s, const bool start, const Real sr = 0.0, const Real si = 0.0);
  void LzBookFluid(const Real s);   // the fluid's L_z not taken (hydro vceil_phi)
  // gas + radiation + ledger L_z (part 1: gas of ug or u0 alone, 2: radiation alone)
  Real LzTotal(const int part = 0, const DvceArray5D<Real> *ug = nullptr);
  bool cln_gpic = false;   // a stalled solve's passes without the gas Newton slope
  Real cln_dgas = 0.0;    // its pass's way left for E and T, over themselves
  Real cln_pmore = 0.0;   // and the passes that takes
  Real cln_ngnsw = 0.0;   // solves switched so far
  bool cln_opt = false;         // clean_stag_opac_update: opacities at the iterate's T
  static constexpr Real cln_trtol = 1.0e-13;   // residual stop of the exchange root
  int cln_wo_nc = 0;            // the slots of cln_w.o (BindWorkVecs)
  static constexpr int cln_hmax = 16;   // most variables of one ghost exchange
  bool cln_bon = false;         // this solve takes it (Newton passes with a valid K1)
  Real cln_tolb = 0.0;          // its tolerance of the pass (kappa x time error)
  Real cln_bmax = 1.0e-8;       // newton_conv_max
  bool cln_phirk = false;       // phi_rows (key)
  // the write-back's Phi = the rows' flux, al, ar, source of
  // the last linear solve (CLF_QL) at its solution
  bool cln_phir = false;
  Real cln_acc = 0.0;           // newton_acc: relative error wanted of E and T (0: the
                                // changes over the rows' gross terms, newton_conv_max)
  // the pass may be the last (its linear solve to newton_acc)
  bool cln_last = false;
  Real cln_rlin = 0.0;          // largest residual a linear solve left (its rows' norm)
  void NetChange(const int n);  // verbose >= 2: the pass's change of E over E itself
  Real LcColumn() const;
  // (the gas-coupled passes < cln_optn remake opacities and face coefficients)
  bool PassCoefs() const {return cln_feedback;}
  int cln_bookn = 1;           // books_every: cycles between HrBooks' printed sums
  Real cln_dvtol = 1.0e-7;     // newton_dv_tol (0: the velocity test takes tol_nl)
  DvceArray5D<Real> cln_wci;    // E before a backward-Euler solve's last pass
  Real cln_ewr = -1.0, cln_eta = 0.1;   // Eisenstat-Walker: last |r0|_S, forcing
  int cln_verbose = 0;          // verbose: 1 = also the per-solve diagnostics
  bool cln_steady = false;      // steady_init = steady: radiation relaxed before step 1
  int cln_steady_n = 50;        // steady_n: most pre-solve passes
  Real cln_steady_dtfac = 1.0e6, cln_steady_tol = 1.0e-11;  // the step factor, steady_tol
  std::vector<DvceArray5D<Real>> cln_mg;          // coarse levels of the multigrid
  std::vector<std::array<int, 3>> cln_mgn;        //   and their cells along x1..x3
  std::array<int, 3> cln_mgt = {0, 0, 0};       //   its tiles' cells (layout_tile)
  int cln_mgnl = 32;            //   most coarse levels (solver_mg_levels)
  // their ghost lines along x2, x3 (MgEdges, one list per level), read off the mesh's own
  // exchange (MgEdgesInit): on-rank ghost dl, slot ds <- source sl, ss; packed pl, ps;
  // received rl, rs; per message {rank, first line, lines}.  mge_wall: 1 at a wall
  struct MgEdgeList {
    int nl = 0, ns = 0, nr = 0, c2 = 1, c32 = 1, nx = 0;
    DvceArray1D<int> dl, ds, sl, ss, pl, ps, rl, rs;
    std::vector<std::array<int, 3>> snd, rcv;
    DvceArray1D<Real> sb, rb;
  };
  std::vector<MgEdgeList> mge;
  DvceArray2D<int> mge_wall;
  bool mge_made = false;
#if MPI_PARALLEL_ENABLED
  MPI_Comm mge_comm = MPI_COMM_NULL;
#endif
  void MgEdgesInit();
  void MgEdges(const int l, const int a);
  bool cln_dok = true;          // fkin: the last solve converged (memory d)
  int cln_nr1 = 0, cln_nr2 = 0;  // cells E < 0, faces |F| > c E_donor
  Real cln_fe = 0.0, cln_fv = 0.0;  // round-off levels of the Newton changes dE, dv
  // NewtonUpdate's relative floors of |E| and T (1e-12 x the global max, NORMAUDIT A3/A4)
  Real cln_efl = 1.0e-300, cln_tfl = 1.0e-300;
  bool cln_feedback = false;    // gas coupling active
  bool cln_init = false;        // arrays allocated
  bool cln_faces_set = false;   // starting face fluxes set
  bool cln_havec = false;       // a closure has been built
  bool cln_sout = false;        // cln_s holds a closure of this run (vet_vet output)
  bool cln_cip = false;         // a closure is in place
  bool cln_opsaved = false;     // opac holds predicted opacities during the rays
  Real cln_tc = -1.0e300;       // time of the closure build
  Real cln_dtb = 0.0;           // dt of the closure build
  DvceArray5D<Real> cln_s;      // closure (CLN_*)
  bool cln_cssc = false;        // the cubed sphere, clean_rays = sc
  DvceArray5D<Real> cln_v;      // closure fill, bracket, E < 0 flags (m,3,k,j,i)
  DvceArray5D<Real> cln_opb;    // opacities of the stage, kept during the closure build
  // closure_form = extrap1: ray moments (CLN_*, not normalised) at t^n (cln_mn) and of
  // the last stage-1 closure (cln_mc), with their times and validity
  // (5 bytes under Athena_VET_RAY_FLOAT; read as Real)
  HistArr5D cln_mn, cln_mc;
  HistArr5D cln_mo;   // the set before cln_mn (stage 1's line), then the spare
  // each cell's share (0 .. 1) of the line's step past a set, made
  // with the set (ClosureTrend): of cln_mc's (cln_lc), of cln_mn's (cln_ln); cln_lg:
  // cln_ln with ghosts, from stage 1 on (a face takes its two cells' smaller one), then
  // J of the line's two sets (LineShare)
  DvceArray4D<float> cln_lc, cln_ln;
  DvceArray5D<Real> cln_lg;
  Real cln_tp = 1.0e300;   // cln_mo's time where it is a set the trend may read
  void ClosureTrend();
  // layered mesh: the x1 face between a finer layer and a coarser one above it belongs to the
  // finer cells, as every such face does, but is no cell's low face: the slot of the sums that
  // the rays bring through it (CLN_FX ..) is a ghost's, which a fill gives the coarser
  // cell's.  Held beside the closure (cln_edg) and with each moment set (cln_edf: set, block
  // with such a face, sum, k, j; a set known by its buffer, cln_edk), by the finer block
  // alone; cln_edi: a MeshBlock's place in them, -1: none
  DvceArray4D<Real> cln_edg;
  HistArr5D cln_edf, cln_edr;   // (cln_edr: RedoMix's two)
  DvceArray1D<int> cln_edi;
  const void *cln_edk[4] = {nullptr, nullptr, nullptr, nullptr};
  int cln_edn = -1;             // (this rank's such blocks; -1: not counted)
  bool cln_eds = false;         // (cln_edg holds the closure's)
  bool EdgeFaces();
  int EdgeSet(const HistArr5D &a, const bool make);
  void EdgeKeep();
  void EdgeLine(const HistArr5D &a, const HistArr5D &b, const HistArr5D &c, const bool line,
                const Real w, const DvceArray3D<int> &rep);
  void EdgeMoments(const HistArr5D &dst);
  void EdgeRedo(const Real th);
  void ClosureGhosts();
  Real cln_tn = -1.0e300, cln_tm = -1.0e300;
  Real cln_to = 1.0e300;   // cln_mo's time, from stage 1's line on (1e300: no line)
  bool cln_have_n = false, cln_have_c = false;
  // ClosureRedo: the moments the first step's last attempt took, the redos so far (-2:
  // accepted, its HrTdAccept done)
  HistArr5D cln_redo_c;
  int cln_redo_n = 0;
  // I^0, for the redos: the step's last sweep may re-make it
  // the last redo's closure and residual (RedoMix; freed after the first step), in host
  // memory, staged through the device one (m, slot) slab at a time (a kernel's 5-byte
  // writes to pinned host memory are very slow); off the first step's peak
  RayArr5D::HostMirror vgd_td0h;
  HistArr5D::HostMirror cln_redo_o, cln_redo_r;
  Real RedoMix(const Real sc[]);
  int cln_redo_m = 1;        // closure_redo_min: redos made in any case
  bool ClosureRedo();
  void ClosureRedoSet();
  bool cln_cand_be = false;     // the step that made cln_mc ended with backward Euler
  // the closure line reaches at most this many set spacings ahead: 2, the most dt may
  // grow in a step (Mesh::NewTimeStep, dt_retry's regrowth), so a step after a retry is
  // one as any other; farther (a backward-Euler set's spacing g dt) it holds
  static constexpr Real cln_reach = 2.0;   // (set spacings the line reaches ahead)
  bool LineReaches(const Real ts, const Real tb, const Real ta) const {
    // (the times' round-off: dt doubled exactly counts as 2)
    const Real tol = 16.0*std::numeric_limits<Real>::epsilon()*std::abs(ts);
    return ts - tb <= cln_reach*(tb - ta) + tol;
  }
  int cln_neint = 0;            // cells of the write-back left with gas eint < 0
  int cln_nguard = 0;           // cells whose extrapolated moments fell back to t^n
  WorkVec cln_w;                 // work vectors (CLW_*)
  FaceVars cln_fc1, cln_fc2, cln_fc3;   // face variables (CLF_*)
  void LayerMatch(const FaceVars &f, const int n);   // rad_vet_layers.cpp
  void LayerBook(const DvceArray5D<Real> &own);
  void LayerRowBook(const FaceVars &f);
  void LayerShare(const SolveArgs &x);   // rad_vet_layers.cpp
  void LayerOperatorMatch(const int src, const int dst);   // rad_vet_layers.cpp
  DvceArray5D<Real> cln_lay;    // its scratch: the interface faces' flux, own and matched
  void LayerSlopeRHS();          // rad_vet_rhs.cpp
  template <bool bud, typename SA>
  void RhsCells(const SA *px, const SolveArgs &xh, const bool faces);
  void RhsFaces();
  DvceArray5D<Real> cln_lays;   // its scratch: E with sloped (0) / constant (1) ghosts
  bool cln_layc = false;        // inside the Krylov solve (GhostExchange: constant)
  DvceArray5D<Real> cln_fref;   // force_reference: reference force channels (m,n,k,j,i)
  // cell flux of the faces' energy flux Phi (m,3,k,j,i; output vet_phi)
  // (held where an output writes it, made by a step's last solve only)
  DvceArray5D<Real> cln_phic;
  bool cln_phion = false;       // an <output> block has variable = vet
  DvceArray5D<Real> cln_rstd;   // fkin: the restart's d and its K1 (m,6,k,j,i)
  DvceArray4D<Real> cln_ien;    // dt_retry: iw's E^n at the checkpoint (extrap1's fill)
  bool cln_fref_set = false;    // cln_fref holds the force of the first coupled solve
  bool cln_vzero = false;       // the iterates keep the gas momentum (steady start)
  void FrefSetsStep();          // wb_level: its arrays, before the first checkpoint
  // cubed sphere: face areas, centroid distances across the faces, normals and centroids
  DvceArray4D<Real> cln_ga[3], cln_gd[3];
  CsGeoArrays cln_gn;
  DvceArray3D<Real> cln_tg;   // spherical polar: SolveArgs::tg
  DvceArray2D<Real> cln_lidx;   // a layered mesh: SolveArgs::lidx
  // (vgd_wsg) SolveArgs' geometry with the theta-periodic seam's ghost rows
  // their periodic images' (SeamImage): vol, area x1f / x2f, dxface x2f / x3f, x2v, tg
  DvceArray4D<Real> cln_sgv, cln_sga0, cln_sga1, cln_sgd1, cln_sgd2;
  DvceArray2D<Real> cln_sgx;
  DvceArray3D<Real> cln_sgtg;
  void SeamImage();
  struct SolveHalo {            // ghost exchange of nc components: scratch array and
    DvceArray5D<Real> a, ca;    // its coarse dummy
  };
  std::map<int, SolveHalo> cln_halo;   // by nc
  DvceArray1D<char> cln_xdev;   // device copies of kernel arguments (DevCopy)
  std::array<std::string, 8> cln_xdev_h;   // their bytes last copied (DevCopy)
  // exchange object of every clean ghost fill (a fill sends only its own variables);
  // fills deferred to the next exchange (GhostDefer)
  std::unique_ptr<MeshBoundaryValuesCC> cln_hpb, cln_hpw;
  std::vector<GSeg<Real>> cln_hpend;
  DvceArray5D<Real> cln_hbuf;   // storage of every scratch array (<= 32)
  // clean_halo_direct: cell lists read once off cln_hpb's exchange (HaloInit);
  // on-rank ghosts by one copy, one message per neighbour rank, receives posted first
  struct SolveHaloList {
    int state = 0;              // 0 lists to make at first use, 1 on, -1 while made
    int n1 = 0, n2 = 0, n3 = 0, nl = 0, ns = 0, nr = 0, par = 0;
    DvceArray1D<int> ld, ls, sc, rc;   // on-rank ghost <- its source; sent; received
    std::vector<int> rank, soff, slen, roff, rlen;
    // lists ordered by ghost depth 1..ng; per message and depth d the entries of
    // depth <= d (slend/rlend[s ng + d - 1], nld[d - 1]); rd, ldp, sdp: depth of each
    // received / on-rank / sent entry; dcur: the exchange's depth
    int ng = 0, dcur = 0;
    std::vector<int> slend, rlend, nld;
    DvceArray1D<int> rd, ldp, sdp;
    // d < ng: the sent / received entries of depth <= d, in list order; nsx, nrx counts
    std::vector<DvceArray1D<int>> sdx, rdx;
    std::vector<int> nsx, nrx;
    // device buffers on HIP too (GPU-aware MPI; host staging is copy bound on MI300A)
    DvceArray1D<Real> sbuf, rbuf;      // rbuf: two halves, alternate exchanges
    // face family of each on-rank, sent and received ghost (hsf, hrf on the host); per
    // mask set each entry's buffer offset and the message lengths by depth
    DvceArray1D<int> lf, sf, rf;
    std::vector<int> hsf, hrf;
    struct Mask {
      DvceArray1D<int> so, ro;
      std::vector<int> slm, rlm;
    };
    std::map<std::array<uint32_t, 5>, Mask> mask;
#if MPI_PARALLEL_ENABLED
    MPI_Comm comm = MPI_COMM_NULL;
    std::vector<MPI_Request> rq, sq;
#endif
  };
  SolveHaloList cln_hdl;
  HostList cln_wallb[3];   // the blocks with a physical side along x1, x2, x3 (GhostPhys)
  void HaloInit(const int n3, const int n2, const int n1);
  template <typename T> void HaloPost(const std::vector<GSeg<T>> &sg);
  template <typename T> void HaloFinish(const std::vector<GSeg<T>> &sg);
  template <typename T>
  std::array<uint32_t, 5> HaloKey(const std::vector<GSeg<T>> &sg);
  SolveHaloList::Mask &HaloMask(const std::array<uint32_t, 5> &key);
  Real cln_nfail = 0.0, cln_nneg = 0.0;
  Real cln_nnfin = 0.0;   // solves ended at a non-finite pass change

  bool vray_ready{};            // VetRayInit has run
  bool vscat = false;   // vet_scatter: the electron-scattering opacity split
  bool cln_iwiter = false;   // iw holds the Newton iterate (IterateState), not u0's
  void VetRayInit();           // checks, buffers, the direction set (first call)
  void VetRayReport();

  // ---- the source (ln chi, ln S) of the rays (rays/ray_source.cpp)
  std::string vray_rat_keys;   // <mesh>/x2rat, x3rat != 1 named: VetRayInit refuses them
  int vray_icut = 0;           // first shell of the sweep (RayCut)
  int vray_iall = 0;           // the rays alone from this shell up (RayShares)
  DvceArray1D<Real> vray_shr;  // the rays' share of each shell of the mesh (RayShares)
  Real vray_ncall = 0.0;
  // (m, 2 | 5, k, j, i): ln chi, ln S (ghosts exchanged); a moving gas: + beta
  DvceArray5D<Real> vray_cs;
  DvceArray5D<Real> vray_bf;   // (m, 3, k, j, i): the step's gas v/c (Cartesian)
  void VetRayBeta(const bool it = false);   // vray_bf of the state a build traces
  // a moving gas: the rays' Gamma (vray_cs carries beta)
  bool RayDop() const {return cln_feedback && vray_bf.extent_int(0) > 0;}
  Real vray_bft = -1.0;        // the time of vray_bf (once per step)
  DvceArray5D<Real> vray_cs_c;
  // lateral reads clamped; the step's max beta^2 >= 1/4; a cell (+ 1) of the build whose
  // chi, E, S or beta is not finite
  DvceArray1D<Real> vray_cnt;
  bool cln_raybad = false;   // ray builds not finite since the last solve's end: it fails
  void RaysBad(const int c, const char *what);
  Real CellsWithoutRays();
  MeshBoundaryValuesCC *pbval_vs = nullptr;   // vray_cs
  void VetRaySource(const bool cut = true);   // ln chi, ln S of a build

  bool vgd_on = false;         // closure = sc on spherical polar, cubed sphere
  // the lines (rays/lc_*): shared straight lines through the whole mesh; the rows read
  // the light they book at the faces.
  // lc_store: GB of light per batch of shells (no bit depends on it).  Of the past the
  // lines hold nothing: vgd_tds, vgd_tdp, vgd_tdo, lc_cur are numbers of the MeshBlocks'
  // cells (LcNpast), which LcLoad takes the time term from
  // lc_set: the lines from the base, ray_lc_nc strata in p^2 and ray_lc_npsi azimuths
  // (a box: polar angles and azimuths), from ray_lc_ang where neither is named
  // (LcBaseSet); and the azimuths of a family of tangents: ray_lc_nta, by the angle
  // between the lines a cell sees near its horizon where that is 0 (LcSetup)
  int lc_set[3] = {12, 8, 0};
  int lc_nta = 0;
  bool lc_ncn = false;   // ray_lc_nc or _npsi named
  Real lc_ang = 0.3;
  Real lc_store = 3.0;
  // ray_lc_old: 0 static lines, the time derivative in the E row alone
  int lc_old = 3;
  int cln_sf_ch = 0;         // a closure record's channels of CLN_NSF (0: a file without)
  bool cln_sf_rst = false;   // the file's deck has ray_lc_sf = true (Time2RstAccept)
  DvceArray5D<Real> cln_kd;  // KirchFaces, over t_L + t_R, by face
  void KirchFaces();
  DvceArray5D<Real> cln_ps;  // PressShares: PressShare of a face's lower and upper cell
  void PressShares(const SolveArgs *px, const int nf);
  void SourceSlope(DvceArray5D<Real> fz);
  DvceArray5D<Real> lc_fz;  // (6 numbers a cell: VetRaySource)
  void LcFaceRise(LcData &D);
  // a cell's numbers a past state: chi, S, v/c, the digits chi and S as stored leave out;
  // E, what it leaves out, dS/dE, rho and T (the depths between two centres then)
  static constexpr int LcNpast() {return 12;}
  // a second-order build (vgd_tds: x, vgd_tdp: I^n): old light lc_b[0] x + lc_b[1] I^n
  bool lc_s2 = false;
  Real lc_b[2] = {1.0, 0.0};
  std::shared_ptr<LcData> lcs;
  bool lc_shell = true;   // ray_lc_shell: the shell-mean light told exactly
  RayArr5D lc_cur;
  // runs of lines tallied alone; 0: one a rank (rays/lc_data.hpp)
  int lc_leaves = 0;
  int lc_i0 = -1;        // the lines' first shell (also in a repeated step's copy)
  int lc_i00 = -1, lc_low = -1;   // that of the run's first lines; the lowest one the
                          // first step's tries needed (LcLower; in no copy)
  bool lc_low0 = false;   // I^0 has no lag: the first step can begin on other lines
  ParameterInput *pin_lc_ = nullptr;
  // the ladder that core lines hang on, on whole mesh's shells
  // where a family of tangents starts (lc::Edges), on the whole mesh's shells (in the
  // restart file), known or not; the mesh's radial faces
  std::vector<int> lc_faces;
  std::vector<int> lc_rim, lc_0e;
  bool lc_rimk = false;
  // (the first lines wait for the first build's opacity; a box has no tangents)
  bool LcNoRim() const {return vgd_slab != 1 && !lc_rimk;}
  std::vector<Real> lc_rfa;
  std::vector<Real> LcEdgeLight(const Real q, int &top);
  void LcRimMove();
  void LcRimTell();
  bool lc_put = false;   // (LcLoad: this build's cells are kept)
  std::vector<RayArr5D> lc_free;
  RayArr5D LcMake(const char *n) const;
  void LcSetup(int i0 = -1);
  void LcSetMesh(LcMade &H, int i0);   // (its steps, in this order)
  void LcSetLeaves(LcMade &H);
  void LcSetBlocks(LcMade &H);
  void LcSetStarts(LcMade &H);
  void LcSetHost(LcMade &H);
  void LcSetLines(LcMade &H);
  void LcSetSlots(LcMade &H);
  void LcSetOwn(LcMade &H);
  void LcSetVolumes(LcMade &H);
  void LcSetFrames(LcMade &H);
  void LcSetCrossings(LcMade &H);
  void LcSetLayers(LcMade &H);
  void LcSetBottom(LcMade &H);
  void LcSetStore(LcMade &H);
  void LcSetTell(LcMade &H);
  void LcSetUniform(LcMade &H);
  int LcBase() const;
  void LcMove(const int i0);
  bool LcLagNew();   // (false: no second state to make it from)
  int lc_nnew[2] = {0, 0};   // (new lines whose old light was made anew; lost)
  bool LcTurns(LcData &D, const bool dop, const bool td, const Real top);
  // the light's lag behind the static one at the lines' points (LcPts), with each state
  // of the cells; the stretches ray_lc_hold c dt long (0: every crossing)
  int lc_past = 0;   // (ray_lc_past: LcPts::k)
  Real lc_hold = 1.0, lc_holdr = 0.125;   // (and at most ray_lc_hold_r r)
  // (rows: those of the stretches that reach above the ray cut it was made with,
  // LcPts::up)
  struct LcLagOf {RayArr5D first; DvceArray1D<float> second; int m;};
  std::vector<LcLagOf> lc_lags;
  // (the state whose lag, of a restart file, has no parts)
  const void *lc_np = nullptr;
  DvceArray1D<float> LcLag(const RayArr5D &x, const bool make);
  DvceArray1D<float> LcLagMem(const size_t n) const;
  DvceArray1D<float> LcLagOver();
  // the light that enters at mirrors and periodic x1 ends, with each state (LcTurns)
  std::vector<std::pair<RayArr5D, DvceArray1D<Real>>> lc_ends;
  DvceArray1D<Real> LcEnds(const RayArr5D &x, const bool make), lc_0x;
  int LcHoldNow() const;
  void LcHoldTo(const int m);
  void LcThin();   // (an accepted step: fewer points for a longer step)
  Real LcLights(const RayArr5D &x = RayArr5D());
  void LcWalkRest(const DvceArray1D<float> &lag, const DvceArray1D<float> &to,
                  const bool steady);
  template <class F> void LcAllLight(const F &f);
  // light below half its steady light, on a line or held (LcWalk)
  bool lc_dim = false;
  // in the restart file, behind all records (its name, where, a file a rank)
  std::string lc_rstf;
  IOWrapperSizeT lc_rsta = 0;
  bool lc_rst1 = false;
  void LcLagWrite(IOWrapper &f, const IOWrapperSizeT at, const bool one);
  void LcLagRead();
  // I^0's lines (first shell), cut, points and lag, for the first step's redos
  int lc_0[3] = {0, 0, 0};
  HostArray1D<float> lc_0l;
  void LcRedo(const bool save);
  bool LcLower();
  void LcLeaves(LcData &D, const Real top, const std::function<void(int)> &walk,
                const bool sides = true);
  void LcLayOwn(const int ib, const DvceArray1D<Real> &own);
  void LcLayBook(const DvceArray1D<Real> &own, const DvceArray4D<Real> &raw);
  void LcHin();
  // the tallies and a batch's light, a build's alone, over the solver's scratch
  bool lc_inb = false;            // (a build is on: that scratch is dead)
  int64_t LcScratchNeed() const;
  int64_t LcScratchKeep() const;   // (of it up to what is read after the walk)
  void LcScratch();
  void LcScratchDrop();
  void LcSpent(const DvceArray1D<Real> &a);
  // (o: not the present cells but a state x held of them, its rates q (x - y)/x)
  struct LcPast {RayArr5D x, y; Real q;};
  void LcLoad(const LcPast *o = nullptr);
  void LcPass(const HostArray5D<Real> &old);   // (old: RayCompute's copy of the closure)
  template <int G, bool DOP, bool TD, int PA, bool DIM>
  void LcWalk(LcData &D, const int ib, const bool first);
  void LcWalkOn(LcData &D, const bool dop, const bool td, const int ib,
                const bool first);
  void LcBookOn(LcData &D, const int ib, const Real top, const int lv,
                const bool sides);
  template <int G> void LcWalkAs(LcData &D, const bool dop, const bool td, const int ib,
                 const bool first);
  template <int G> void LcAim(LcData &D, const int ib, const int b);
  template <int G> void LcBook(LcData &D, const int ib, const Real top, const int lv,
                               const bool sides);
  void LcClosure();
  bool LcFaceLevel();
  int lc_lvl = -1;   // the closure's LcFaceLevel: its answer, -1 to be made
  void LcTdInit();
  // static lines: the light's change while it crosses its path, against the lines' error
  void LcDelay();
  bool lc_dl = false;             // (above it at the last step)
  void LcRstLoad(const RayArr5D &x, const int q);
  void LcTdCopy();
  void LcTdSpare();
  void LcTdPoison();
  void LcTdVec(const bool bdf, const Real b0, const Real b1);
  // of the last sweep, (m, k, j, i) interior cells, 0-based: fvc_dsb, the mean over the
  // lines of chi (S on them - S of the cell), which the E rows' emission takes up
  DvceArray4D<Real> fvc_dsb;
  // the ring history header of an old restart file (kVetRaRstMagic): skipped
  static constexpr int VET_RA_RST_NH = 11;   // int64 header entries
  DvceArray4D<Real> vgd_hin;   // (m,k,j,0): sum w mu over mu = n . e_1 > 0
  // memory arena: the lines' tallies and the solve scratch dead across a RayCompute in
  // one allocation
  bool marena_on = false, marena_sealed = false;
  DvceArray1D<Real> marena;   // a build's arrays, then (first checkpoint) solve scratch
  bool marena_in = false;     // vray_cs lies in it (MemArenaTail)
  bool marena_bound = false;  // MemArenaBind done
  int64_t marena_hyd = 0;     // Reals of the hydro's fluxes at its start
  void MemArenaHydro();       // zeroes those (Hydro::Fluxes)
  bool marena_k2 = false;     // t2k2, t2pf2 in it (zeroed in stage 1's WriteBack)
  bool marena_k2live = false;   // they hold this step's K2: no sweep, no regrow
  void MemArenaBind(bool keep = false);   // the solver's and hydro's scratch over it
  void MemArenaOwn();         // own allocations for InitArrays' shapes left unbound
  // ScratchCarve: the carves' and the solver rows' shared region starts at marena_cv
  int64_t marena_cv = 0;
  std::array<int64_t, 5> MemArenaCarves() const;   // the most Reals per group
  void *ScratchCarve(const std::string &k, std::size_t b);   // ScratchHook's provider
  bool MemArenaIn(const Real *p) const {
    return p >= marena.data() && p < marena.data() + marena.extent(0);
  }
  void MemArenaMake();   // the first build's allocation
  // scratch of n Reals after a build (the binds and carves there are dead across one),
  // nullptr where the arena has no room for it
  int64_t MemArenaFree() const;
  int64_t MemArenaTailNeed() const;
  void MemArenaTail();
  Real *MemArenaBuild(const std::size_t n) const {
    return (static_cast<int64_t>(n) <= MemArenaFree()) ? marena.data() : nullptr;
  }
  void MemArenaInit(ParameterInput *pin, int nmb, int niw, int n3, int n2, int n1);
  void MemArenaGrow(int64_t need, bool keep = true);
  void MemArenaRemake(int64_t need);
  std::pair<const Real *, const Real *> MemArenaRange() const {
    return {marena.data(), marena.data() + marena.extent(0)};
  }
  void MemArenaSeal();
  void BindWorkVecs();   // cln_w.o, .s at the first solve (mem_arena)
  // the geometry of a theta-periodic seam's ghost rows is that of their images
  // (SeamImage)
  bool vgd_wsg = false;
  Real vgd_tsrc = 0.0, vgd_tswp = 0.0;
  void RaySetup();
  void RayCompute();
  void RaySource();
  void RaySourceCheck();
  void VetRaySourceEnd(const bool cut);
  // time-dependent rays (backward Euler or SDIRK2), one build per accepted step
  // (HrTdAccept): after a stretch's steady part I_sc, I = (I_sc + q l g)/(1 + q l a),
  // q = 1/(c dt), g the light I^n at that point.  vgd_tds (outside the mem_arena): the
  // cells' numbers that I^n is told from (LcNpast)
  bool vgd_tdf = false;   // I^0 not yet made: the next build's static sweep
  bool vgd_tdloc = false;   // rays_td_init = local: I^0 the cells' E (LcTdInit)
  Real vgd_tdq = 0.0;
  RayArr5D vgd_tds;
  // vgd_tdp: the SDIRK2 stage vector
  RayArr5D vgd_tdp;
  // hrflux_rays_td_sdirk2: SDIRK2 as the moments', I^{n+1} = Y2: a stage-1 sweep
  // Y1 = I^n + g dt R(Y1) leaves vgd_tdp = I^n + (1 - g)/g (Y1 - I^n) (clipped at 0),
  // the accepted step's sweep Y2 = vgd_tdp + g dt R(Y2); vgd_tdst: (t, dt) of stage 1
  bool vgd_tdnm = false;   // a build without moments (HrTdAccept)
  // a time step without I^n: the first of its two sweeps is the static one that makes it;
  // the step's q and stage flag meanwhile (TraceRays)
  bool vgd_tdnl = false, vgd_tdn1 = false;
  Real vgd_tdnq = 0.0;
  // ok: stage 2 solved
  bool vgd_tds2 = false, vgd_tds2ok = false;
  Real vgd_tdst[2] = {-1.0, -1.0};
  // stage 2's closure sweep (HrTdStage2): the stage-2 sweep of the rays from vgd_tdp,
  // made in stage 2's pass 1 from its first iterate (the stage's own closure, second
  // order); its I^{n+1} kept in vgd_tdp until HrTdAccept takes it; vgd_td2st: its (t, dt)
  Real vgd_td2st[2] = {-1.0, -1.0};
  bool HrTdStage2Ok() const;
  // one ray build per step:
  // the one build is stage 2's sweep, the rays BDF2 from I^n, I^{n-1} (vgd_tdo, at
  // vgd_tdot; HrTdBdfVec) with stage 2's source; stage 1 takes ClosureExtrap's line
  // through the last two t^{n+1} sets (cln_used1)
  bool cln_used1 = false, vgd_tdook = false;
  RayArr5D vgd_tdo;
  Real vgd_tdot = -1.0;
  bool HrTdLateReady() const;
  bool HrTdLate2() const;
  void HrTdBdfVec();
  void HrTdLatePrep();
  bool vgd_tds1 = false;  // a stage-1 build: HrTdKeep makes the stage vector
  void HrTdKeep();
  void HrTdStage1Vec();
  // restart channels: I^n, I^{n-1}, its time, iw's E^n and a 0 (HrTdRst)
  // HrTdNd: channels of one light: the cells' numbers (static lines: none)
  int HrTdNd() const {return ((lc_old != 0) ? LcNpast() : 0);}
  int HrTdNch() const {return 2*HrTdNd() + 3;}
  // a restart file's light (vgd_tdrh) is these lines'
  bool HrTdFileFits() const {
    return vgd_tdrh.extent_int(0) == pmy_pack->nmb_thispack &&
           vgd_tdrh.extent_int(1) == HrTdNch();
  }
  DvceArray5D<Real> vgd_tdr;   // the dump's cell-sized channels (HrTdRst)
  // a restart file's cell-sized ray channels (Time2RstSet), on the HOST until the first
  // build loads them (LcTdInit): on the device they overflowed it at a large restart
  HostArray5D<Real> vgd_tdrh;
  // a restart's first step: the BDF2 history's flags (vgd_tdook, vgd_tdot; vgd_tdo itself
  // is not rolled back) as its first build loaded them (LcTdInit, after the cycle's
  // checkpoints); a redo of that step takes them again
  Real vgd_tdrot = -1.0;
  bool vgd_tdrok = false;
  int vgd_tdrcyc = -1;   // that step's cycle n (-2 - n: a file without I^n), else -1
  void HrTdRedo();
  void HrTdStart();
  void HrTdAccept();
  void JudgeEndGas();
  void HrTdRst(const int mb = -1, const int c0 = 0, const int nc = 0);
  // dump writer: MeshBlock mb's restart channels q0 .. into dst (ch, k, j, i), kHrTdRstC
  // at a time through vgd_tdr (no nmb-sized scratch), on the device stream (no fence:
  // the writer fences); false: no I^n yet (RstFv's)
  template <typename V> bool HrTdRstTo(const V &dst, const int mb, const int q0 = 0) {
    if (!vgd_tds.is_allocated()) return false;
    const int nc = dst.extent_int(0);
    for (int c = 0; c < nc; c += kHrTdRstC) {
      const auto cr = std::make_pair(c, std::min(nc, c + kHrTdRstC));
      HrTdRst(mb, q0 + c, cr.second - c);
      Kokkos::deep_copy(DevExeSpace(),
                        Kokkos::subview(dst, cr, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL),
                        Kokkos::subview(vgd_tdr, 0, Kokkos::ALL, Kokkos::ALL,
                                        Kokkos::ALL, Kokkos::ALL));
    }
    return true;   // (vgd_tdr: freed by the writer after the dump, stream order)
  }
  static constexpr int kHrTdRstC = 8;
  // the record's only ray channels are I^n's: restart.cpp may window them
  bool HrTdRstWin() const {return vgd_tds.is_allocated() && !RstCssc();}
  DvceArray5D<Real> cln_fcell;    // the cell F rows' solution (HrCellFlux)
  DvceArray5D<Real> cln_fray;     // the rays' flux factor (cs: frame of y)
  void HrShapes();
  void HrCellFlux(const int e, const bool diag = true);
  void ConeCells(const int e, const bool diag);
  void SlipOwnTime();
  // sdirk2's stage 1: the gas row's old eint (CLW_EI) at the solve's v (StageWork);
  // cln_stw what it holds beyond the gas's own, never booked
  DvceArray4D<Real> cln_stw, cln_stn;   // (cln_stn: the pressure at t^n)
  bool cln_stwok = false;   // (this step's, for the flux state: Time2GasTime)
  bool cln_stnok = false;   // (cln_stn is this step's)
  bool StageWorkOn() const;
  void StageWork(const bool first);
  void StageWorkStart();
  int cln_wbrej = 0;    // this solve's state is rejected: its dtr_why
  Real cln_wbres = 0.0;   // and dtr_resid
  void RejectStep();
  bool DbgReject(const int at);
  // advect_face = hydro: the mass flux's normal velocity less the two cells' mean at each
  // low face (m, dir, k, j, i), for this stage's solve (FaceSlip); else empty
  DvceArray5D<Real> cln_slip;
  DvceArray5D<HalfReal> cln_slipd;   // (its change over the last step, cln_slipdt)
  Real cln_slipdt = 0.0;
  int cln_sd_ch = 0;             // (that change's channels in a restart file, 3 or 0)
  // bit d of cell (m, k, j, i): the gas crossed its low face along d
  // by the first-order flux (FOFC, rhof = 0) in a stage of this solve, the light too
  DvceArray4D<uint8_t> cln_sfo;
  void FaceSlip(Driver *pdrive, const int stage);
  void FluxConeBook(const DvceArray5D<Real> &fx, const bool wb);
  void FloorKick();
  void FluxConeState();
  Real cln_fcb[3] = {0.0, 0.0, 0.0};   // flux_cone: this write-back's cut momentum
  Real cln_fcn[4] = {0.0, 0.0, 0.0, 0.0};   // the run's: cells cut, signed momentum
  void HrFaceF();
  void HrBooks(const int phase);
  // HrBooks: the sums before the solve
  Real cln_books0[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

  // ...in "vet_before_stagen"
  TaskStatus InitRecv(Driver *d, int stage);
  // ...in "vet_stagen"
  TaskStatus CopyCons(Driver *d, int stage);
  TaskStatus StageTimers(Driver *d, int stage);
  TaskStatus Opacity(Driver *d, int stage);
  TaskStatus CalculateFluxes(Driver *d, int stage);
  TaskStatus SendFlux(Driver *d, int stage);
  TaskStatus RecvFlux(Driver *d, int stage);
  TaskStatus GasUpdate(Driver *d, int stage);
  TaskStatus RestrictU(Driver *d, int stage);
  TaskStatus SendU(Driver *d, int stage);
  TaskStatus RecvU(Driver *d, int stage);
  TaskStatus ApplyPhysicalBCs(Driver *d, int stage);
  TaskStatus Prolongate(Driver *d, int stage);
  TaskStatus NewTimeStep(Driver *d, int stage);
  // ...in "vet_after_stagen"
  TaskStatus ClearSend(Driver *d, int stage);
  TaskStatus ClearRecv(Driver *d, int stage);

 private:
  MeshBlockPack *pmy_pack;
};

} // namespace radvet
#endif // RAD_VET_RAD_VET_HPP_
