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

#include <array>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <future>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <string>
#include <thread>  // NOLINT(build/c++11)
#include <utility>
#include <vector>
#include "athena.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"
#include "tasklist/task_list.hpp"
#include "bvals/bvals.hpp"
#include "utils/time_table.hpp"
#include "rad_vet/params/rad_vet_defs.hpp"
#include "rad_vet/closure/rays/sc_band.hpp"
#include "rad_vet/closure/rays/sc_csc.hpp"

// forward declarations
class Driver;

namespace radvet {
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

  // <time>/dt_retry: dtr_on: a failed cycle is retaken with a smaller dt; a solve that
  // would stop the run raises dtr_fail with reason dtr_why instead
  bool dtr_on = false;
  bool dtr_fail = false;
  // 1 NON-CONVERGED, 2 DIVERGED, 3 DIVERGED (masked), 4 eint<=0
  int dtr_why = 0;
  Real dtr_resid = 0.0;
  template <class V> void DtRetryVisit(V &v);   // rad_vet_dtretry_visit.hpp (generated)
  void DtRetryQuiesce(bool restoring);          // no host thread writes while restoring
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

  // <rad_vet>/force_reference: with VET_FREF_WB_ARAD the gas gets the residual between
  // the radiative force and the reference acceleration arad_ref of an external
  // well-balanced scheme (filled by the pgen through SetForceReference)
  int force_ref{};
  DvceArray4D<Real> arad_ref;   // (m,k,j,i), a reference x1 acceleration, code units
  // optional explicit radiation energy source (code units), set by a pgen with
  // esrc_on = true (implicit only): adds dt*(chat/c)*esrc to E's old vector and slope
  DvceArray4D<Real> esrc;
  bool esrc_on = false;
  // vet_source_noesrc: the ray source reads E^n without the
  // explicit esrc deposit (be only)
  bool vsrc_noes = false;
  bool VsrcNoes() const;

  // the fluid is <hydro> or <mhd> (FluidRef). Under MHD the gas internal energy subtracts
  // emag0 = |B|^2/2 of the current field (b0), or of sdirk2's stage-1 field (EmagBuild);
  // hydro: an unread dummy
  bool fl_on = false;           // a fluid exists (<hydro> or <mhd>)
  bool fl_mhd = false;          // it is <mhd>
  bool emag_hold = false;       // Opacity must not rebuild emag0 (sdirk2's stage-1 field)
  DvceArray4D<Real> emag0;
  void EmagBuild(Real w);       // emag0 of the field b1 + w (b0 - b1); w = 1: b0
  // after a host write of the fluid's u0: restrict, exchange, BCs, prolongate, ConToPrim.
  // MHD exchanges u only through pbval_u (MHD::InitRecv would wait on B forever).
  void FluidRefresh(Driver *pdrive, bool lat = true);
  // floorcap_rho: after the implicit solve, cells with rho < floorcap_rho get
  // |v| <= floorcap_v and T_gas <= T_rad; the removed energy goes to E_rad (FloorGasCap)
  Real fcap_rho = 0.0, fcap_v = 0.0;
  int fcap_report = 0;
  bool fcap_lz = false;     // floorcap_lz: the velocity cap keeps the L_z momentum
  bool fcap_spin = false;   // floorcap_lz_spin: its L_z X the dense gas's dOmega = X/I
  DualArray1D<Real> fcap_cnt;   // removed: 0 n_v, 1 n_t, 2 dKE, 3 dEint, 4 |dp|V, 5 dL_zV
  void FloorGasCap();


  // matter coupling
  bool coupling{};     // run the implicit local solve at all
  bool gas_feedback{}; // write the solve's reaction back to the gas (off: static medium)
  Real arad{};         // radiation constant in CODE units: the equilibrium energy
                       // density is arad*T^4 with T the EOS's code temperature

  // debug: dbg_gas_force = false gives the gas no momentum and no work
  bool dbg_gas_force{};

  // ---- Cartesian short characteristics (rays/sc_cart_*.cpp): Eddington tensor K/J of a
  // grey
  // formal solution, once per hydro step from the start-of-step state
  bool vet_sc{};             // closure = sc on a Cartesian mesh
  int vet_nmu = 0, vet_nphi = 0, vet_nray = 0;  // mu nodes per hemisphere, azimuths, rays
  bool vet_bc_bath = false;  // a Marshak x1 end gives the rays its bath
  // x1 boundary intensity of vet_sc and vet_gd (VetBcInit). vet_bc_inner: entering
  // intensity at a Marshak / flux inner face, 0 diff, 1 emit, 2 auto (emit at Marshak,
  // diff at flux). vet_bc_reflect = mirror: reflecting ends mirror the leaving rays.
  int vet_bc_inner = 0;
  bool vet_bc_mirror = false;   // mirror at a reflecting x1min (vet_bc_reflect = mirror)
  bool vet_bc_mirror_hi = false;   // ... at a reflecting x1max (mirror or auto, vet_sc)
  void VetBcInit(ParameterInput *pin, const bool gd);
  bool VetBcEmit() const;    // the inner rule at the current implicit_bc_x1min is emit
  Real VetBathLo() const;    // vet_sc: entering inner intensity of emit (-1: diff)
  bool vet_bc_face = false;  // vet_bc_diff = face: inner diffusion I at the face
  bool vet_x1per = false;    // vet_x1_periodic: periodic x1 sweep
  int vet_x1npass = 0;       // its number of passes
  // vet_x1_ptol: stop the periodic sweep when d_p/(1 - q) < vet_x1_ptol (0: npass)
  Real vet_x1ptol = 0.0;
  DvceArray4D<Real> vet_x1ent;   // (nmb, nray, k, j): the previous pass's exit plane
  // a build has run, so the next adaptive sweep starts warm from vet_x1ent; both are in
  // the restart file (kVetX1eRstMagic; a file without them restarts the sweep cold)
  bool vet_x1_warm = false;
  int X1eRstNslab(const int n1) const {
    return vet_x1_warm ? (vet_x1ent.extent_int(1) + n1 - 1)/n1 : 0;
  }
  void X1eRstPack(DvceArray5D<Real> &dst, const int nmb) const;
  bool X1eRstUnpack(const DvceArray5D<Real> &src, const int nmb, const int nsl);
  Real vet_x1_nbuild = 0.0, vet_x1_npsum = 0.0, vet_x1_ncap = 0.0;
  int vet_x1_npmax = 0;
  int vet_mirror_npass = 4;  // passes of a cavity mirrored at both x1 ends
  bool vet_x1src = false;    // vet_x1_periodic_inflow = source
  // a non-periodic x2 (x3) mesh boundary is a vacuum face (I = 0) for the formal solution
  bool vet_x2open = false, vet_x3open = false;
  // vet_sc angle set and its rotation on the vet_gd clock (keys vet_gd_rotate_*).
  // Double-Gauss: azimuths about x1 turn by (2 pi/nphi) q; ring: in-plane angles by
  // 0.8 (q - 1/2)(2 pi/N); q in [0, 1) the block's low-discrepancy fraction.
  int vet_ring_n = 0, vet_ring_g = 1;   // vet_ring, vet_ring_groups (0: double-Gauss)
  bool vsc_rot = false;                 // vet_sc rotates (physical clock)
  Real vsc_beta = 0.0;                  // current rotation of the vet_sc set
  bool vsc_gd = false;       // vet_sc_set = gd: the vet_gd direction set, pole on x1
  int vsc_gdmir = 0;         // ray r + nray/2 is the x1 mirror of ray r (1) or not (-1)
  void ScCartAngles(const Real beta);
  void ScGdAngles(const Real beta);
  void ScBuildSet(std::vector<double> &d) const;
  void VetRotInit(ParameterInput *pin);   // (rays/sc_directions.cpp)
  Real VetRotBeta(const int64_t blk) const;   // rotation of block blk
  void VetRotSet(const Real beta);
  bool vet_full = false;     // vet_tensor = full: the solve reads all six D_ab = K_ab/J
  Real vet_ncall{};           // formal solutions (the steady start's report)
  DvceArray2D<Real> vet_ang;   // (nray, 4): mu1, mu2, mu3, weight (sum of weights = 1)
  DvceArray5D<Real> vet_cell;  // (nmb, VETRAY_NC, k, j, i), VETRAY_*

  // fold dtnew into Mesh::NewTimeStep (no sub-cycling, or no other module sets dt)
  bool sets_mesh_dt{};

  // implicit transport (rad_vet_defs.hpp)
  int nstage{};                 // 1: one stage solve per task-list pass
  Real impl_cfl{};              // <rad_vet>/implicit_cfl: dtnew = impl_cfl*dx/c (<=0 off)
  DvceArray1D<Real> opn_nskip_d;
  // an energy-conserving positivity limiter of the written-back gas eint;
  // implicit_pos_floor: the E floor takes its energy from the gas. pos_cnt_d: device
  // counters (VET_POS_*), pos_cnt the all-rank totals
  bool impl_pos_floor = false;
  DvceArray1D<Real> pos_cnt_d;
  Real pos_cnt[10] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  // E-floor energy created by discarded attempts (rank-local), not in pos_cnt
  Real pos_un_drop = 0.0;
  int dtr_ncut = 0, dtr_maxcut = 8;   // DtRetry cuts of this cycle, limit
  bool dtr_redo = false;   // this cycle's failed step is redone (CLEAN RETRY)
  Real marshak_q{};             // free-surface condition F_f = c*marshak_q*E
  int ibc_x1min{}, ibc_x1max{}; // VET_IBC_*
  // implicit_bc_x2min|x2max|x3min|x3max: auto (periodic on a periodic mesh, else
  // reflect) | reflect | marshak (F_f = c marshak_q E outward; formal solution I = 0)
  int ibc_x2min = 2, ibc_x2max = 2, ibc_x3min = 2, ibc_x3max = 2;
  Real iflux_x1min{}, iflux_x1max{}; // imposed face flux of VET_IBC_FLUX
  Real iebath_x1min{}, iebath_x1max{}; // VET_IBC_MARSHAK: incident bath
  // per-column inflow of the outer x1 Marshak face (SetX1maxBathColumns, (nmb, n3, n2)):
  // E_in > 0 is a thick inflow face, comoving flux 0 plus the enthalpy inflow
  // v1 (1 + chi) E_in; E_in = 0 keeps the Marshak face. ibadv_x1max: lab-frame advective
  // energy flux through the outer face.
  bool iebath_hi_col_on = false;
  DvceArray3D<Real> iebath_hi_col;
  // implicit_bc_x2min|max = flux: imposed lab-frame F_theta(m,k,i) (+ toward larger
  // theta) from SetX2FaceFlux, explicit in the solve
  bool ifx2_on = false;
  DvceArray3D<Real> ifx2_lo, ifx2_hi;
  DvceArray3D<Real> ibadv_x1max;
  // implicit_beam_n > 0 (vet_sc): up to 2 collimated beams entering x1min on an x2
  // patch, one SC ray each. ibm_i(m,q,k,j): entering intensity of beam ray q; ibm_f:
  // its face flux c sum w mu1 I, which replaces the Marshak row where > 0
  int ibm_n = 0, ibm_nr = 0;
  int ibm_ray[4] = {-1, -1, -1, -1};
  DvceArray4D<Real> ibm_i;
  DvceArray3D<Real> ibm_f;
  DvceArray4D<Real> ibm_s;   // beams' stress column c sum w Omega_b mu1 I (clean)
  void ImplBeamInit(ParameterInput *pin);
  DvceArray4D<Real> f0x1;       // face-normal comoving x1 flux (m,k,j,i), restart state
  DvceArray5D<Real> iw;         // per-cell work array of the solve, VET_NIW components
  Real impl_nstep{}, impl_itsum{}, impl_itmax{};  // Picard counters
  // implicit_resid_fatal (0 off): stop when a solve ends with resid above it or
  // non-finite, before the write-back
  Real impl_res_fatal = 0.0;
  // implicit_timers = N: fenced timers of the stage tasks and ImplicitSolve parts over
  // cycles >= N, printed by ImplicitReport (diagnostic)
  int tmr_c0 = 0;
  bool tmr_on = false;
  double tmr_acc[12] = {}, tmr_cnt[8] = {}, tmr_last = 0.0;
  Kokkos::Timer tmr_t;
  void TmrMark(int c);
  bool dbg_hydro_off = false;   // diagnostic: the Driver skips hydro stages
  // force_reference_work (wb_arad): full = the solve gives the gas the work of the full
  // force; split = the WB source gives rho arad_ref's work at its stage, the solve only
  // the residual's; the radiation pays both
  bool fref_wsplit = false;
  // force_reference_work_stiff (split): the gas eint funds sigma of the reference work,
  // E the rest, sigma = 1 - exp(-dt c kP rho (1 + 4 E/eint)) (StarGravity)
  bool fref_wstiff = true;
  bool fref_wsplit_ok = false;  // set by a pgen whose WB source gives the reference work
                                // (before SetForceReference, which resolves auto)
  bool fref_wsplit_auto = false;  // force_reference_work = auto, not yet resolved
  // force_reference = wb_level (wb_arad whose arad_ref follows the radiation): at each
  // cycle's start arad_ref = <-d_r(E/3)>/<rho> (D = I/3) of the state over
  // the level set of Phi (a spherical star: the global x1 shell); the x1 walks take its
  // change from the pgen's (cln_fref 2) as half-cell potentials (cln_fref 3, 4,
  // WbRadPhi); stateless
  bool fref_lvl = false;
  bool fref_lvl_live = false;   // (arad_ref holds the wb_level reference)
  bool fref_lvl_meas = false;   // (a solve with feedback set cln_fref 1 this step)
  bool fref_lvl_nofile = false;   // (a restart file without wb_level's channels)
  bool FrefLvlRst() const {return fref_lvl && !fref_lvl_nofile;}   // (rst channels)
  // wb_level_bins (auto | shell | phi; wbphi/DESIGN.md): phi = bins of Phi_eff (phicc0),
  // a_ref = -grad psi(Phi), psi = -int Gamma dPhi, in wb_arad_md's channel layout
  // (cln_fref 0..2 the cell vector, 3 + 2 dir + side the half-cell potentials); auto
  // decides once at the first FrefLevel (FrefLevelMode)
  int fref_lvl_bins = 0, fref_lvl_nb = 0;   // (0 auto, 1 shell, 2 phi; the bin count)
  bool fref_lvl_phi = false, fref_lvl_set = false;
  bool fref_wvec_ok = false;   // (a pgen whose split work takes cln_fref 0..2: rhse)
  DvceArray5D<Real> fref_lvl_f;   // phi: the force density of the last solve (m,3,k,j,i)
  // phi: psi(Phi) = -int Gamma dPhi on the device, Gamma linear between the bin centres
  // (the bins' means) and constant beyond the end centres; t: the nb + 1 edge psi, the
  // nb + 1 edge Gamma, the nb centre Gamma
  struct LvlPsi {
    DvceArray1D<Real> t;
    Real p0 = 0.0, dp = 1.0;
    int nb = 0;
    KOKKOS_INLINE_FUNCTION Real operator()(const Real f) const {
      const int b = Kokkos::min(Kokkos::max(static_cast<int>(Kokkos::floor((f - p0)/dp)),
                                            0), nb - 1);
      const Real h = 0.5*dp, s = f - (p0 + b*dp), ge = t(nb + 1 + b), gc = t(2*nb + 2 + b);
      if (s < 0.0) return t(b) - ge*s;   // (below the first edge)
      if (s > dp) return t(b + 1) - t(nb + 2 + b)*(s - dp);   // (above the last)
      if (s <= h) return t(b) - (ge*s + (gc - ge)*s*s/(2.0*h));
      const Real u = s - h;
      return t(b) - ((ge + gc)*0.5*h + gc*u + (t(nb + 2 + b) - gc)*u*u/(2.0*h));
    }
  } fref_lvl_psi;
  int FrefKind() const {return fref_lvl_phi ? VET_FREF_WB_MD : force_ref;}   // RefForce
  int64_t fref_lvl_cnt[4] = {-1, -1, -1, -1};   // (the last printed cut counts)
  // split with be: the pgen adds its increment to fref_wacc (acc = gam0_s acc + incr,
  // as the gas energy combines) and the be write-back makes E pay exactly fref_wacc
  // (times dt_solve/dt_mesh)
  DvceArray4D<Real> fref_wacc;
  int fref_hnst = 0;
  Real fref_hgam0[4] = {0.0, 0.0, 0.0, 0.0}, fref_hbeta[4] = {0.0, 0.0, 0.0, 0.0};
  bool FrefWaccOn() const;
  // clean staggered sdirk2 (time2_fref_wacc): each stage solve pays the reference work
  // of the hydro stage before it (gam0 = 0); no slope carries a payment
  bool FrefWaccStage() const;
  // gam0 of the hydro stage whose beta dt is bdt (FATAL if none matches)
  Real FrefWaccGam0(Real bdt, Real dt_mesh) const;
  // the accumulator, allocated to the shape of arad_ref
  DvceArray4D<Real> FrefWacc();

  // ---- implicit face fluxes (constants: rad_vet_defs.hpp)
  // time2_face_fct: the restart file carries K1's face energy flux t2pf1 (one slab per
  // direction, kVetFaxRstMagic). Old files' implicit_hr_cmem_rst slabs: read, ignored.
  int FaxRstNslab() const {
    const int nd = trans_on ? (trans_x3 ? 3 : 2) : 1;
    return (t2_pfst && t2pf1_ok && t2pf1.extent_int(0) > 0) ? nd : 0;
  }
  void FaxRstPack(DvceArray5D<Real> out, int nmb);
  bool FaxRstUnpack(DvceArray5D<Real> in, int nmb, int nsl);
  // Zalesak rounds exchange R only when a cell within 2 ng of a face
  // changed. Counters: rounds, exchanges done.
  // A round evaluates only cells whose stencil changed in the
  // previous round or its R exchange (others cannot be newly limited: bitwise)
  Real zl_rounds = 0.0, zl_halos = 0.0;
  // implicit_flux_beam = halfrange: F = (1 - w) F_central + w c (r+_L E_L + r-_R E_R),
  // r+- = H+-/J the half-range ratios along the normal, w = exp(-(tau_f/tau0)^2)
  // (implicit_blend = tau) or 1 (berthon)
  bool impl_beam_hr = false;
  DvceArray5D<Real> vgd_hr;   // (m, 6, k, j, i): r+_r r-_r r+_t r-_t r+_p r-_p
  Kokkos::View<Real*, Kokkos::SharedHostPinnedSpace> vgd_pin_cnt;
  // ---- implicit transverse (x2/x3) coupling
  bool trans_on{};              // transport == implicit and the mesh is multi-D
  bool trans_x3{};              // ...and three-dimensional
  DvceArray4D<Real> f0x2, f0x3;   // face-normal comoving x2 / x3 fluxes (m,k,j,i),
                                  // restart state (trans_on only)

  // ---- the linear solve
  // ---- Krylov GPU cost options (off: nothing allocated)
  DvceArray5D<Real> ost;        // (m,19,k,j,i) stencil
  int impl_onep{};              // implicit_one_pass: check period N (0 = off)
  Real onep_qa[3]{}, onep_qb[3]{};  // last two measured contractions (be, stage 1, 2)
  Real onep_cnt[3]{};           // solves since the last measurement
  bool impl_onep_auto{};        // implicit_one_pass_auto: switch one_pass off per kind
                                // of solve when it does not pay
  Real onep_off[3]{};           // 1: one_pass switched off for this kind (be, s1, s2)
  Real onep_actr[3]{};          // on: eligible solves since the last one-pass acceptance;
                                // off: switched-off solves since it was switched off
  Real onep_prb[3]{};           // 1: on as a re-probe, not yet confirmed by an acceptance
  int impl_pord = 2;            // implicit_predictor_order of an old restart file
  DvceArray1D<Real> lay_part;   // layout_invariant_mode = block: per-MeshBlock
                                // partials of VetLayReduce (sized on first use)
  Kokkos::View<Real*, Kokkos::HostSpace> lay_part_h;   // their host copy
  Real ew_fprev{}, ew_etaprev{}; // max|r0| and eta of the previous pass of this step
  bool pred_ok{};               // a previous-step increment is stored
  Real pred_dt{};               // dt of that step
  DvceArray5D<Real> ipred;      // (m,3,k,j,i): dE_prev, dT_prev, T^n of this step

  // ---- time_scheme = sdirk2: two implicit stage solves inside the Heun stages
  bool t2_ok{};                 // a valid FSAL slope K1 is stored
  int t2_solve{};               // what the next ImplicitSolve does (VET_T2S_*)
  bool t2_fail{};               // the last stage solve was not admissible
  int t2_dbg_fail{};            // debug time2_dbg_fail: fail stage 1 at this cycle
  void Time2Stash();
  // Ebnd (diagnostic, ebnd_on set by a pgen): radiation energy put in through the
  // physical x1 faces (inner minus outer) over the accepted steps. A sdirk2 step
  // weights the face flux L = sum A F1 of K1, K2, K3 with the tableau weights of
  // U^{n+1}; a backward-Euler step uses L of its solve.
  bool ebnd_on = false;
  Real ebnd_acc = 0.0;            // accumulated energy (code units)
  // ebnd_split: inner (in) and outer (leaving) faces accumulated apart, ebnd_acc their
  // difference
  bool ebnd_split = false;
  Real ebnd_acc_in = 0.0, ebnd_acc_out = 0.0;
  // with ebnd_split also the esrc deposit (chat/c) sum esrc V with the same tableau
  // weights (K1 carries the previous step's last solve, FSAL)
  Real ebnd_acc_src = 0.0;
  Real ebnd_s1 = 0.0, ebnd_s2 = 0.0;
  // esrc sum of the last accepted solve (in the next step's K1); a restart takes it from
  // the drive trailer
  Real ebnd_s3 = 0.0;
  bool ebnd_s3_ok = false;
  // and the E the implicit_pos_floor write-backs created (cln_flrun, in their slopes as
  // cln_flrun/h) with the same weights; u3 (K1) as s3
  Real ebnd_acc_un = 0.0, ebnd_u2 = 0.0, ebnd_u3 = 0.0;
  Real EbndEsrc();
  void EbndStart();
  void EbndStage1();
  void EbndAccept(Real dt, bool t2step);
  // implicit_hold: cells a pgen holds (hold_m = 1) are Dirichlet rows of every implicit
  // solve (E' = held E, no increment, kick or work); the write-back leaves them to the
  // pgen
  bool impl_hold = false;
  DvceArray4D<Real> hold_m;
  Real t2_nstep{}, t2_nbe{}, t2_nfall{}; // stage steps, BE steps, fallbacks (counters)
  // time2_auto_be = N (0 off): after a stage fallback the next steps take the
  // backward-Euler redo path at once; stages are retried after 1, 2, 4, ... N skipped
  // steps (reset on success). The skip-run state is in the restart file.
  int t2_abe = 16;              // N
  int t2_abe_len = 0;           // current skip-run length (0 = stage mode)
  int t2_abe_left = 0;          // skipped steps left in the current run
  bool t2_abe_now = false;      // this cycle skips the stages
  // time_scheme = be runs as sdirk2 with every step a time2_auto_be skip step
  // (Time2AutoBeBegin)
  bool t2_beonly = false;
  bool t2_rbe = false;          // the restart file read has no slope channels (old be)
  // the next step's hydro CFL dt is taken again after the radiation
  // update, on the gas it wrote (a backward-Euler kick can exceed the pre-coupling CFL)
  Real t2_abe_n = 0.0;          // steps taken by time2_auto_be (counter)
  Real t2_abe_ntry = 0.0;       // stage retries after a skip run
  Real t2_abe_nok = 0.0;        // of which succeeded
  // sdirk2 wall-time split (rank 0, diagnostic): clean stage steps, failed attempts,
  // their redo, auto_be steps, other BE steps, discarded dt_retry attempts
  Real t2w_clean = 0.0, t2w_fail = 0.0, t2w_redo = 0.0;
  Real t2w_abe = 0.0, t2w_be = 0.0, t2w_retry = 0.0;
  bool Time2AutoBeBegin();
  void Time2AutoBeEnd(int kind, Real tw_a, Real tw_b);
  Real t2_dtprev{};             // dt of the previous step (vet_sc extrapolation)
  bool t2_vprev{};              // vet_prev holds the tensor of the previous step
  // the SDIRK2 tableau (utils/imex_sdirk2.hpp). Time2FormStage: stage 1 t2inc = t2_a21 dt
  // K1; stage 2 start = t2_w0 Y2 + t2_w1 U^n, t2inc = dt (t2_c31 K1 + t2_c32 K2);
  // diagonal g = 1 - 1/sqrt 2.
  Real t2_a21 = 0.0, t2_w0 = 0.5, t2_w1 = 0.5, t2_c31 = 0.0, t2_c32 = 0.0;
  DvceArray5D<Real> t2k1;       // (m,VET_T2_NK,k,j,i) the FSAL slope K1 (restart state)
  DvceArray5D<Real> t2k2;       // (m,VET_T2_NK,k,j,i) the stage-2 slope K2
  DvceArray5D<Real> t2inc;      // (m,VET_T2_NK,k,j,i) old vector - stage start state
  DvceArray4D<Real> t2f1, t2f2, t2f3;  // face fluxes of U^n (Heun average)
  bool pred2_ok{};
  Real pred2_dt{};
  DvceArray5D<Real> vet_prev;   // vet_sc: start-of-step tensor of the previous step
  void Time2Init(ParameterInput *pin);
  bool Time2Active();           // the next step runs the stages (else BE)
  void Time2FormStage(int stage, Real dt);
  // sdirk2 with Heun hydro: the stage-1 solve on the gas at t^n + g dt, the hydro's
  // stage-2 flux at t^{n+1} (t2hs: the gas U* of Heun stage 1)
  void Time2GasTime(Driver *pdrive, int which);
  DvceArray5D<Real> t2hs;
  int t2_gt = 0;   // last Time2GasTime step of this stage loop
  void Time2Restore(Driver *pdrive);

  bool t2_x2old = false;        // a restart's time2_vet (time2_vet_col) = extrap2
  static constexpr Real kPredTcap = 1.1;   // first iterate: T within this factor of T^n
  // implicit_pos_floor: the E floor creates no energy.
  // The raise is paid by the cell's gas above its floor, then by the radiation above
  // e_floor of the same radial column, nearest cells first (donor slopes and
  // |F| <= c E kept). The column is in one MeshBlock: local, exact, layout invariant.
  // VET_POS_FLR_MV counts moves, VET_POS_FLR_UN columns with nothing left.
  // the gas raise the cell's E cannot cover also comes from the radial column's radiation
  DvceArray4D<Real> pgc_def;      // (m,k,j,i) uncovered gas raise x volume
  DvceArray4D<Real> pfc_def;      // (m,k,j,i) uncovered floor energy of the cell
  // old files (version < 4) carry time2_vet_col = extrap2 channels: read past
  static constexpr int VET_X2_NCH = 24;
  void Time2Report();
  int Time2RstNchWant();        // restart channels this run keeps (0 unless sdirk2)
  int Time2RstNch();            // ...and writes (0 unless a slope is stored)
  bool Time2RstAccept(const int nfile, const int ver);   // a file's channels fit (sets
                                                         // t2_nfv, t2_rstd3)
  int t2_nfv = 0;               // conservative-ray intensity channels of the file
  int t2_ntd = 0;               // (cubed sphere: hrflux_rays_td's, after cln_fh's)
  int t2_rskip = 0;             // a file's ring channels read with the ring off
  bool t2_rstd3 = false;        // version-1 file: the fkin block is d only (no K1_d)
  int t2_rstv = 5;              // clean file version: <= 3 zero predictor / extrap2
                                // channels and the ring in CLN_N ghosted slabs per
                                // record, 4 the cubed sphere's sc rays' cln_fvi ghosted
  void Time2RstPack(DvceArray5D<Real> &a, int nmb, int m0 = 0, int w0 = 0);
  void Time2RstSet(int ch, const HostArray4D<Real> &w, int nmb);

  // ---- off-diagonal Eddington terms and the closure lag (multi-D implicit)
  // <hydro>/rad_signal_speed reads opac(VET_OP_T) and the closure tensor of the last VET
  // step: they travel in the restart (kVetRssRstMagic), else are filled from the initial
  // state before the first dt (RssPrime).
  //! closure tensor the signal speed reads: 0 E/3, 4 vet_cell (D_dd), 5 cln_s (D, clean);
  //! 1 - 3 were removed closures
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
  // increment t2inc. Each stage solve stores t2pf(m,d,k,j,i) = (chat/c) F_applied with
  // its slope; the face part is G_f = A_f (c1 t2pf1 + c2 t2pf2), the rest cell-local.
  // A cell with E + dE <= 0 gets R = (1 - 1e-12) Q/P (Q = V E + V dE + P - I + I(R),
  // P/I its out/inflow); a face takes its donor's R and scales the E flux and face F
  // slope on both sides (energy and momentum exact). Rounds until no cell is newly
  // limited, R halo-exchanged; the rest (Q <= 0, gas eint) goes to posfix.
  DvceArray5D<Real> t2pf1, t2pf2;   // (m,3,k,j,i) (chat/c) F_applied of K1 / K2's solve
  bool t2pf1_ok = false, t2pf2_ok = false;
  // t2pf is stored with the limiter or with clean staggered (BoundaryEnergyAcc): cln_lacc
  // (m,4,k,j) = energy through the physical x1 faces so far, inner (0, + inward), outer
  // (1, + outward), and the old vector's face part (2, 3); cln_ldt = the step's dt
  // (0: none yet, the history reads the faces' F)
  bool t2_pfst = false;
  DvceArray4D<Real> cln_lacc;
  Real cln_ldt = 0.0;
  void BoundaryEnergyAcc(int stage, Real c1, Real c2, Real w, Real dt);
  Real t2_ffct_calls = 0.0, t2_ffct_cells = 0.0, t2_ffct_left = 0.0;
  Real cln_wbn = 0.0, cln_wbr = 0.0, cln_wbk = 0.0;   // clean_wb_fct: fired, rounds, kept
  Real t2_ffct_rmax = 0.0, t2_ffct_de = 0.0, t2_ffct_nop = 0.0, t2_ffct_fill = 0.0;
  // t2_ffct_emin = th: the limiter keeps th V E^n in a limited cell; counted: cells
  // left below th E^n, min E/E^n of limited cells
  Real t2_ffct_emin = 0.0, t2_ffct_nemp = 0.0, t2_ffct_qmin = 1.0e300;
  void Time2FaceFct(int stage, Real c1, Real c2);
  bool am_vec = false;             // <hydro>/am_vector: the vector form
  DvceArray4D<Real> amk1;         // spin slope (FSAL)

  // evolved variables
  DvceArray5D<Real> u0;         // (E, F1, F2, F3)
  DvceArray5D<Real> u1;         // state at the start of the substep
  DvceArray5D<Real> coarse_u0;  // on 2x coarser grid (for SMR/AMR)
  DvceFaceFld5D<Real> uflx;     // fluxes on cell faces
  DvceArray5D<Real> opac;       // rho*kappa per cell, VET_NOPAC components

  // implicit-solve counters (VET_CNT_*), Reals so that long-run sums cannot wrap
  DualArray1D<Real> cnt;

  // boundary communication
  MeshBoundaryValuesCC *pbval_u;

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
  void FrefLevelPhi(bool end);   // wb_level_bins = phi: FrefLevel
  void SetX1maxBathColumns(const DvceArray3D<Real> &eb);
  void SetX2FaceFlux(const DvceArray3D<Real> &flo, const DvceArray3D<Real> &fhi);
  //! print v_max*tau_max/chat once, from the first Opacity task with a filled array
  // ---- implicit transport (rad_vet_params_implicit.cpp)
  //! read the implicit-solver parameters, allocate its arrays
  void ImplicitInit(ParameterInput *pin);
  // IC radiation start, fresh starts only (rad_vet_steady.cpp)
  // icr_fmeas (set by a pgen): one more IcRadRun pass with the force on the gas; its net
  // x1 momentum deposit dm - dt rho a_ref goes to icr_dm (dt icr_dm_dt), the gas is
  // then restored
  bool icr_fmeas = false;
  DvceArray4D<Real> icr_dm;
  Real icr_dm_dt = 0.0;
  //! spherical-polar wedge: fatal on an unsupported configuration (after ImplicitInit)
  void SphericalCheck(ParameterInput *pin);
  // spherical-polar or cubed-sphere mesh: the implicit kernels take the Coordinates face
  // areas, volumes and centre distances
  bool sph_geom = false;
  // cubed sphere (sets sph_geom too)
  bool cs_geom = false;
  // cubed-sphere transverse operator (CubedInit):
  //   vetbcs     mb_bcs with BoundaryFlag::panel read as block (a seam is an open face)
  //   cs_seam   per MeshBlock: its inner_x2, outer_x2, inner_x3, outer_x3 face is a seam
  //   csg2/3    seam geometry (VetCsSeamGeom) of the x2 / x3 seam faces,
  //             (m, {dth, angm, sfoot, smid}, along-seam cell incl. ghosts, side lo/hi)
  DualArray2D<BoundaryFlag> vetbcs;
  DualArray2D<int> cs_seam;
  DvceArray4D<Real> csg2, csg3;
  void CubedInit();
  //! print the timers and positivity totals of the implicit transport
  void ImplicitReport();
  // acl_cnt_d: StageTimers clips over active cells (0 E raised, 1 |F| scaled)
  DvceArray1D<Real> acl_cnt_d;
  void EventTotals(Real *v);
  //! VET: read <rad_vet>/vet_*, check the mesh, allocate
  void ScCartInit(ParameterInput *pin);
  //! VET: short-characteristics formal solution and the uniaxial tensor (chi, n)
  //! VET, vet_tensor = full: guarded D = K/J (and its ghosts) for the solve
  //! VET: cost line at the end of the run
  void ScCartReport();
  //! VET, several MeshBlocks: allocate the banded buffers and neighbour tables
  // Cartesian sc rays on the curved shell sweep as a slab (x1 plays r), where it has
  // every feature of the run; decided at the first build (ScSlabSelect)
  int vgd_slab = -1;         // -1 undecided, 0 the Cartesian sweep, 1 the slab
  void ScSlabSelect();
  // its geometry (the Cartesian mesh keeps none): x1 centres / faces as r, r_f, cell
  // volumes and face areas for ClosureFromSc and RayFaceSums (ScSlabArgs)
  DvceArray2D<Real> vgd_sx1v, vgd_sx1f;
  DvceArray4D<Real> vgd_svol, vgd_sar[3];
  // x1 periodic: the half widths of the mesh's first cell (0: centre - face) and last
  // cell (1: face - centre), the periodic image's chord (one value for any split)
  DvceArray1D<Real> vgd_x1hw;
  void ScSlabGeom();
  void ScSlabArgs(SolveArgs &x) const;
  // its sets by key: the turn beta of the vet_sc set about x1, in [0, 2 pi) (ScRotate)
  std::map<Real, std::vector<double>> vgd_slabset;
  Real ScSlabKey(const int64_t blk);
  // x1 periodic: the passes of one build (ScSweepX1); vgd_x1p 0 off, 1 the first pass
  // from the entry rule, 2 from the periodic image (exit shells, ScX1Exit)
  int vgd_x1p = 0;
  void ScSweepX1();
  // the slab's closure_consistency face sums, made in the sweep (as the Cartesian
  // sweep's): the rays' scalars of two shells, (2 nmb, 5 n, nx3, nx2)
  DvceArray4D<Real> vgd_rgs;
  void ScSlabFaceZero();
  void ScSlabFaceSum(const int i, const int l, const int lv, const bool inw);
  void ScSlabFaceX1(const bool inw);
  // spherical polar and cubed sphere (VET_SP_FS): the r-face sums made in the sweep
  // (ScSweepSpFs, ScCsSweepT<true>), per shell from the rays' scalars in vgd_rgs (2 nmb,
  // VGD_SPFS_NS n, nx3, nx2) into the Cartesian sums of each cell's low r face (and the
  // top face), vgd_cfs (nmb, 4, nx3, nx2, nx1 + 1); RayFaceSums projects them
  // (vgd_spfs: made this sweep)
  DvceArray5D<Real> vgd_cfs;
  DvceArray4D<Real> vgd_rgs_xb;   // (the other cross-fade set's, swapped with it)
  DvceArray5D<Real> vgd_cfs_xb;
  DvceArray4D<Real> vgd_cfa;      // (nmb, 3, nx3, nx2): r-face vector areas / r_f^2
  bool vgd_spfs = false;
  bool ScSpFsOn() const;
  void ScSpFaceZero(const DevExeSpace &ex);
  void ScSpFacePass(const DevExeSpace &ex);
  void ScSpFaceSum(const int i, const int l, const int lv, const bool inw,
                   const DevExeSpace &ex, const bool alt);
  void ScSpFaceX1(const bool alt);
  Real ScX1Exit(const bool cmp, Real &amax);
  void ScX1Load();
  // ---- scheme = clean: the implicit stage solve (rad_vet_tasks.cpp)
  TaskStatus StageSolve(Driver *d, int stage);
  // the step's radiation (rad_vet_imex.cpp), called by Driver::Execute
  void RunStage(Driver *pdrive, const int stage);
  bool Time2Stage(Driver *pdrive, const int stage);
  void Time2Accept(Driver *pdrive);
  void BackwardEuler(Driver *pdrive);
  // the steps of StageSolve, in order (rad_vet_tasks.cpp)
  void SolveBegin();
  void StageClosure();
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
  void RestartFaces();
  void OldVector();
  void BuildClosure();
  void PredictState(const bool use_k1);
  void RayMoments(DvceArray5D<Real> dst, const bool solve = true);
  void ClosureExtrap();
  void ClosureAfterSolve();
  void ClosureIterate();
  void IterateState();
  void RayBuild();
  void StageOpacity();
  void TraceRays();
  void ClosureFromSc();
  void RayCut();
  void RayFaceSums();
  const SolveArgs *cln_gdx = nullptr;   // SolveArgs in device memory (slot 3)
  void RingSets(const Real tc, const int cyc);
  void RingMoments();
  void RingShift(const int64_t b);
  int64_t RingBlk(const Real dt) const;
  bool RingTwo() const;
  bool FhBuilt() const;
  void RingPreShift();   // dt_retry: shift before the checkpoint
  void RingJump();
  void RingSolveSet();
  void ClosureFill();
  void ClosureEddington();
  void FaceCoefficients();
  void AdvectiveCoefficients();
  void FirstIterate();
  // (beta: CLW_BT, CLW_RE only; lat false: CLW_L holds E_k's lateral sums)
  void RightHandSide(const bool beta = false, const bool lat = true);
  void PreconditionerSetup();
  void Precondition(const int src, const int dst);
  void HrPrecondition(const int src, const int dst);
  DvceArray3D<Real> hr_pc;   // (hrflux: HrPrecondition's line scratch)
  MgLevel GetMgLevel(const int l);
  void LineSolve(const MgLevel &lv, const int src, const int dst,
                 const int col, const int lim = -1);
  void CoarseSetup();
  void RingMatesInit(const int d, RingMates &rm);
  void VCycle(const int l, const int src, const int dst);
  void ApplyOperator(const int src, const int dst);
  int SolveBiCGStab();
  Real NewtonUpdate();
  Real VelocityUpdate();
  void CopyIterate();
  int CountUnrealizable();
  void FaceBracket();
  void FluxSolve(const int e, const bool tie = true, const bool lat = true);
  void FluxMemoryKeep(const bool save);
  // ray history a failed stage's builds change: kept at the stage-loop start, put back
  // with U^n (Time2Stash, Time2Restore) for the backward-Euler redo
  struct RayKeep {
    DvceArray5D<Real> v[6];
    DvceArray2D<Real> fvd;
    std::vector<DvceArray2D<Real>> fvdm;
    std::vector<Real> fvkey;
    std::vector<int64_t> fvblk;
    int64_t rb = 0, rpb = 0, rbld = 0;
    Real rpt = 0.0, rs = 0.0, rg = 0.0, ro = 0.0;
    int rns = 0, fvn = 0, rcut = -1, rcut_n = 0;
    bool rok = false, rfix = false, rlast = false, rjump = false, rfdone = false,
         rhist = false;
  } cln_rk;
  void RayHistory(const bool save);
  void FluxMemoryInc(const bool two, const Real c1, const Real c2, const Real w1,
                     const Real w0);
  void FluxMemoryRetry(const bool save);   // dt_retry: d to / from cln_rstd
  int RingFields(int *fm, const bool file = false) const;   // ring
  // time2_face_fct's two scratch slots of iw (clean: the line-solve slots)
  int Time2FctSlot(const int q) const;
  void Time2FctHalo(const int c);
  int RingRstN() const;            // ring channels in the restart (version 4)
  // vet_rotate_avg_ema: a fill takes 2 sets; cln_rr = EMA offsets e, aux J and D11 and
  // the set count n; cln_rpd = Delta, a_ch and the next set's J and D11 (RingEma)
  int RingK() const {return vra_ema ? 2 : vra_k;}
  int RingNr(const int nf) const {return vra_ema ? nf + 3 : (vra_k - 1)*nf;}
  int RingNd(const int nf) const {return vra_ema ? nf + 3 : nf;}
  void RingRstCopy(DvceArray5D<Real> &a, const int c, const int nmb, const int m0,
                   const bool pk, const bool have);
  // closure components in the restart (extrap history, ring), RstSlot
  // order; the cell layout keeps the first CLN_N - 1, CLN_JR is staggered only
  int RstNq() const;
  // ray intensity channels of the restart: the cs sc rays' (cln_fvi), and their last
  // build when a reflecting top mirrors it (cln_scmem: its top shell)
  int RstNfv() const;
  // (the cubed sphere's sc-ray restart channels; csc keeps its own state instead)
  bool RstCssc() const {return cln_cssc && !csc_on;}
  void RingUnion();
  void FaceHalf(const DvceArray2D<Real> &dv, const int o, const bool zero,
                const int fo);
  DvceArray5D<Real> &RstFv() {
    if (csc_on) {CscUnpack(); return csc_rv;}   // (csc: cell-sized, csc_nx unpacked)
    if (hr_td) {HrTdRst(); return vgd_tdr;}     // (hrflux_rays_td: the last build)
    return (cln_scmem && !cln_cssc) ? cln_top : cln_fvi;
  }
  void FaceDrag(const bool first, const bool vel = false, const bool lat = true);
  void FluxCsShared();
  void FluxCone(const int e, const int kd);
  void FluxBalanceProject(const int d, const int slot, const DvceArray4D<Real> &rs,
                          const DvceArray4D<Real> &rw,
                          const DvceArray1D<std::int64_t> &sl);
  void FluxTie(const int e, const int kd, const bool pt = false);
  void CsFaceTie(const int nc, const int c0, const int c1 = 0, const int c2 = 0);
  Real FluxSweepChange();
  void FluxSchur();
  void FluxSchurTile(const int gr[3], const int gs[3], const bool per[3],
                     const int ngd);
  void FluxTileGather(const int dir, const int nkd, const int nbd);
  void CsLateralStress(const int e, const bool st = false, const int part = 0);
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
                  const int dep = 0);
  void GhostFill(const WorkVec &a, const int c0, const int nc,   // (in one array)
                 const int part = 0, const int dep = 0,
                 const std::array<uint32_t, 4> fm = {~0u, ~0u, ~0u, ~0u});
  void GhostDefer(const WorkVec &a, const int c0, const int nc, const int dep = 0);
  void GhostFlush();
  // layered cubed sphere: the x1 ghosts past a panel edge at an interface (LayerBV::
  // SeamCorners through cln_hpw, cln_hpb's x1_wide twin), after FillCC
  void LayerSeamCorners(DvceArray5D<Real> a, const int c0, const int nc);
  std::array<Real, 2> GlobalDots(WorkVec w, const int nc, const int n,
                                 const std::array<int, 4> ab);
  Real GlobalReduce(Real v, const bool max);
  Real SumCells(const DvceArray4D<Real> &a);
  void ClosureSphere();

  Real cln_c0 = 0.1;            // closure_w_c0: C1 below which w = 0
  Real cln_c1 = 0.5;            // closure_w_c1: C1 above which w = 1
  Real cln_tol = 1.0e-10;       // solver_tol: relative residual of the linear solve
  // clean_init_cnorm: the steady start's per-cell test (0 off)
  bool cln_insteady = false;    // in SteadyStart's passes
  int cln_maxit = 800;          // solver_maxit: BiCGStab iterations
  std::map<std::array<int, 7>, DvceArray1D<int>> cln_pcrl;   // PCR lines of a colour
  int cln_optn = 3;             // gas_opac_passes: refreshed in passes < N
  // the operator's rows (CLN_ST per active cell, PreconditionerSetup)
  DvceArray5D<Real> cln_st;
  //   (cubed sphere: CLN_CSY coefficients of the lateral sums)
  DvceArray5D<Real> cln_csy;
  bool cln_csyok = false;       //   cln_csy is of the current closure (no rebuild)
  bool cln_ysum = false;        // clean_stag_lat_sums: the sums Y off the cubed sphere
  DvceArray5D<Real> cln_yl;     //   (in their own array: CLW_L is the F solve's scratch)
  int cln_fsweeps = 1;          // clean_stag_fsweeps: line-solve sweeps of the F solve
  bool cln_fschur = false;      // clean_stag_fschur: the F lines exact across MeshBlocks
  int cln_maxnl = 50;           // newton_maxit: Newton iterations
  Real cln_tol_nl = 1.0e-11;    // newton_tol: Newton tolerance (relative dE, dT, dv)
  bool cln_c1b = false;         // newton_closure_budget
  bool cln_bmn = false;         // newton_maxnorm
  bool cln_wbxl = false;        // update_exchange_local
  Real cln_fwba[3] = {0.0, 0.0, 0.0};   // the write-back's cut + fwb s in N1 (p_ledger)
  Real cln_flrun = 0.0;         // the last write-back's implicit_pos_floor creation
  int cln_flrid = -1;           // its cycle and t2s, 4 ncycle + t2_solve
  bool cln_wbmc = false;        // update_mcap
  int cln_wbfdg = 0;            // update_floor_diag (diagnostic)
  int cln_dbginf = -1;          // dbg_inf (test): the cycle of the injected inf
  Real cln_raymin = 1.0e-3;     // closure_ray_min: rays describe a cell when J >= this E
  // clean_ray_cut (RayCut): no rays below the shell where every deeper cell is
  // diffusive (|grad S|/(chi S) < ray_cut_r, none thinner than
  // vet_col_lat_cut_thin), less clean_ray_cut_margin optical depths, at
  // tau_top >= clean_ray_cut_taumin; rises only after ray_cut_wait builds
  bool cln_rcut_on = false;
  int cln_rcut_wait = 10, cln_rcut = -1, cln_rcut_n = 0;
  Real cln_rcut_r = 0.003;
  ParameterInput *pin_rcut_ = nullptr;
  bool cln_k1ok = false;        // K1 = f(U^n) valid (an accepted solve wrote it): the
                                // predictor and the budget's time error also in BE steps
  bool cln_gflux = false;       // clean_stag_gflux: rays' face flux as flux factors
  bool cln_rfdone = false;      // its fill taken
  bool cln_rmdone = false;      // its start taken
  void FaceDonor(const bool first, const bool lat = true, const bool hold = false);
  void WorstCell(const Real dnl, const Real dnl0);
  bool cln_freal = false;       // clean_stag_freal: realisable sb, restart faces
  // clean_stag_xdonor: cross flux of the iterate as a donor-cell coefficient of its face
  bool cln_xd_on = false;
  int cln_xqs = -1;   // (3 slots: qL >= 0, qR <= 0, the lagged explicit flux; CLF_XC: C(E_k),
                    //  C's last change)
  int cln_lza = 0;          // clean_cs_lz_abs
  bool cln_lzbook = false;  // (the L_z ledger: cubed sphere, or 3-D spherical polar)
  bool cln_lzt = false;     // lz_telescope
  bool cln_latwb = false;   // flux_balance_lat
  bool cln_thinf = false;   // face_thin
  DvceArray1D<Real> cln_mclc;    // (the Newton passes' momentum cap: the terms it moved)
  bool cln_fwb = false;     // clean_stag_fwb
  DvceArray3D<Real> cln_fsjt[3];   // (layout tile: the F join per tile, FluxTileArray)
  DvceArray3D<Real> cln_fsjg;      // (FluxTileGather: the line's raw tile segments)
  std::vector<int> cln_fsgp[3];    // (FluxTileGather: the MeshBlocks along each line)
  std::array<RingMates, 3> cln_fwr;   // (fwb: the lines' MeshBlocks)
  DvceArray1D<Real> cln_fwbc;    // (fwb: the faces, their momentum sums |dp|, x1 dp)
  bool cln_fcone = false;   // flux_cone
  bool cln_fclz = false;    // flux_cone_lz
  bool cln_fcemx = false;   // flux_cone_emax
  bool cln_lzsp = false;    // lz_spin
  DvceArray5D<Real> cln_fcx;   // (lz_spin: fcone's cut withheld, by face)
  DvceArray2D<Real> cln_cx[2];   // (lz_spin, Cartesian: the cell centres x, y)
  bool cln_fwbring = false;   // clean_stag_fwb_ring
  DvceArray1D<Real> cln_fconc;   // (fcone: the faces scaled, their momentum sum)
  int cln_xdfz = 0;         // face_xdonor_freeze
  bool cln_foxa = false;    // face_opacity_x1 = arithmetic
  int cln_frt = 2;          // face_ray_tau: 0 donor, 1 thin, 2 half (default)
  bool cln_xdh = false;     // (its hold in this pass)
  bool cln_tfix = false;    // (passes without gas coupling: T stays the first iterate's)
  // clean L_z ledger (clean_cs_lz_abs = 2; VetLzKey): cln_lzl the L_z the gas does not
  // take, booked as the radiation's; its sums as the gas momentum's slopes K1 (cln_lzs1),
  // K2 (cln_lzs2), stage-start increment (cln_lzc) and stage-1 part pending (cln_lzp).
  // 3-D spherical polar: the L_z that crossed the radial boundaries.
  Real cln_lzl = 0.0, cln_lzs1 = 0.0, cln_lzs2 = 0.0, cln_lzc = 0.0, cln_lzp = 0.0;
  // 3-D spherical polar: the radiation's torque through the physical x1 faces (FaceStress
  // rb), a boundary flux, not the ledger's: booked alike (l, K1, K2, increment, pending),
  // the last step's over its dt (Lz_rflx; cln_lzra its sum, cln_lzrc its cycle)
  bool cln_lzro = false;
  Real cln_lzr[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
  Real cln_lzrf = 0.0, cln_lzra = 0.0;
  int cln_lzrc = -1;
  ParameterInput *cln_lzpin = nullptr;
  void LzBook(const Real s, const bool start, const Real sr = 0.0);
  // gas + radiation + ledger L_z (part 1: gas of ug or u0 alone, 2: radiation alone)
  Real LzTotal(const int part = 0, const DvceArray5D<Real> *ug = nullptr);
  bool cln_gpic = false;   // a stalled solve's passes without the gas Newton slope
  Real cln_ngnsw = 0.0;   // solves switched so far
  int cln_fdg = -1;             // staggered bracket: face slot of its lagged flux DG
  bool cln_opt = false;         // clean_stag_opac_update: opacities at the iterate's T
  bool cln_consist = false;     // closure_consistency: bracket C = F_ray - f(Ur), cell
  bool cln_extrap = false;      // closure_form = extrap1 (the default)
  bool cln_edd = false;         // closure_form = eddington (D = I/3, no rays)
  bool cln_sphere = false;      // closure_form = sphere (spherical polar)
  Real cln_sph_r = 0.0;         // closure_sphere_radius
  static constexpr Real cln_trtol = 1.0e-13;   // residual stop of the exchange root
  int cln_wo_nc = 0;            // the slots of cln_w.o (BindWorkVecs)
  static constexpr int cln_hmax = 16;   // most variables of one ghost exchange
  bool cln_budget = false;      // newton_conv = budget (staggered default): StageSolve
  bool cln_bon = false;         // this solve takes it (Newton passes with a valid K1)
  Real cln_tolb = 0.0;          // its tolerance of the pass (kappa x time error)
  Real cln_bkap = 1.0;          // newton_conv_kappa
  Real cln_bmax = 1.0e-5;       // newton_conv_max
  DvceArray5D<Real> cln_wci;    // E before a backward-Euler solve's last pass
  Real cln_ewr = -1.0, cln_eta = 0.1;   // Eisenstat-Walker: last |r0|_S, forcing
  int cln_verbose = 0;          // verbose: 1 = also the per-solve diagnostics
  int cln_pcsweep = 0;          // solver_sweep: +1 a 2nd red pass, +2 a post-sweep
  bool cln_steady = false;      // steady_init = steady: radiation relaxed before step 1
  int cln_steady_n = 50;        // steady_n: most pre-solve passes
  Real cln_steady_dtfac = 1.0e6, cln_steady_tol = 1.0e-8;  // steady_dtfac, _tol
  std::vector<DvceArray5D<Real>> cln_mg;          // coarse levels of the multigrid
  std::vector<std::array<int, 3>> cln_mgn;        //   and their cells along x1..x3
  std::array<int, 3> cln_mgt = {0, 0, 0};       //   its tiles' cells (layout_tile)
  int cln_mgnl = 2;             //   most coarse levels (solver_mg_levels)
  bool cln_fsolve = false;      // staggered: the face F of a separate F solve
  bool cln_fkin = false;        // staggered fsolve: streaming share of the rays' kinetic
                                //   momentum flux
  bool cln_dok = true;          // staggered fkin: the last solve converged (memory d)
  bool cln_fwork = false;       // staggered fsolve: also in the Newton loop (the work W)
  bool cln_fsk = false;         //   CLF_N holds the F solve's F of the iterate
  bool cln_upw = false;         // staggered: donor-cell advective flux, lagged rest
  bool cln_split = false;       // staggered: energy flux apart from the face momentum
  int cln_nr1 = 0, cln_nr2 = 0;  // staggered: cells E < 0, faces |F| > c E_donor
  Real cln_fe = 0.0, cln_fv = 0.0;  // round-off levels of the Newton changes dE, dv
  bool cln_feedback = false;    // gas coupling active
  bool cln_init = false;        // arrays allocated
  bool cln_faces_set = false;   // starting face fluxes set
  bool cln_rstold = false;      // restart from a file without the clean state
  bool cln_havec = false;       // a closure has been built
  bool cln_sout = false;        // cln_s holds a closure of this run (vet_vet output)
  bool cln_cip = false;         // a closure is in place
  // opac holds predicted opacities during the formal solution
  bool cln_opsaved = false;
  Real cln_tc = -1.0e300;       // time of the closure build
  Real cln_dtb = 0.0;           // dt of the closure build
  DvceArray5D<Real> cln_s;      // closure (CLN_*)
  bool cln_cssc = false;        // the cubed sphere, clean_rays = sc (vet_gd sweep)
  bool cln_rfh = false;         // cs cell half ranges in the ring (CLN_HO)
  DvceArray5D<Real> cln_fvi;    // the sc rays' intensities (m, d, k, j, i)
  DvceArray2D<Real> cln_fvd;    // the swept directions (x, y, z, weight; RingSets)
  int cln_fvn = 0;              // their number
  std::vector<Real> cln_fvkey;  // the set (block key) in each slot of a rotating union
  // ring: the rotating union swept as the current and the next set only, the
  // K - 1 older sets carried as offsets of their ray moments (RingMoments)
  int cln_ring = 0;             // ring = live (1: + the next set) | jump (2)
  bool cln_rfuse = false;       // ring_fuse: live ring's two sets in one sweep
  bool cln_rfuse_said = false;
  bool cln_ring_named = false;  // ring named in the input
  bool cln_rlast = false;       // jump: the build closes its block (the next set swept)
  bool cln_rjump = false;       // jump: cln_rnew holds the next block's moments
  DvceArray5D<Real> cln_rnew;   // jump: moments of block b+1's window at the boundary
  bool cln_rfix = false;        // no build of this cycle shifts (RingPreShift)
  bool cln_rok = false;         // the ring holds the offsets of the sets before cln_rb
  bool cln_rhist = false;       // the restart file's EMA history is converged
  int64_t cln_rb = 0;           // the current set of the ring (rotation block)
  int64_t cln_rpb = 0;          // the block of the pending Delta
  Real cln_rpt = 0.0;           // its time (the block boundary)
  Real cln_rs = 0.0;            // the cross-fade fraction of the build
  int cln_rns = 0;              // the swept slots of the build
  int64_t cln_rbld = 0;         // the block of the build
  std::vector<int64_t> cln_fvblk;   // the set in each slot
  std::vector<DvceArray2D<Real>> cln_fvdm;   // the directions with only slot q weighted
  DvceArray5D<Real> cln_fh;     // the sc rays' face half-range sums (FaceHalf)
  DvceArray5D<Real> cln_gdgl;   // their ghost layers (RayFaceSums, scratch)
  // the slots' moments g = M/J (CLN_J: J); a build's scratch
  DvceArray5D<Real> cln_rl;
  DvceArray5D<Real> cln_rr;     // offsets g_{b-j} - g_b, J_{b-j}/J_b (< 0: none), K-1
  DvceArray5D<Real> cln_rpd;    // the pending Delta g_{b+1} - g_b, J_{b+1}/J_b
  bool cln_rpfree = false;      // its memory is scratch of the build (RayFaceSums)
  Real cln_rguard_sum = 0.0, cln_roff_sum = 0.0;   // guard falls, off-boundary shifts
  DvceArray5D<Real> cln_v;      // closure fill, bracket, E < 0 flags (m,3,k,j,i)
  DvceArray5D<Real> cln_vf;     // cubed sphere: the F solve's cells, faces (m,18,k,j,i)
  DvceArray5D<Real> cln_opb;    // opacities of the stage, kept during the closure build
  // closure_form = extrap1: ray moments (CLN_* layout, not normalised by J) of the
  // states at t^n (cln_mn) and of the last stage-1 closure (cln_mc), with their times
  // and validity
  DvceArray5D<Real> cln_mn, cln_mc;
  Real cln_tn = -1.0e300, cln_tm = -1.0e300;
  bool cln_have_n = false, cln_have_c = false;
  // hrflux: the fresh start's backward-Euler step redone with its end state's closure
  // (ClosureRedo): the moments its last attempt took, the redos so far (no checkpoint)
  DvceArray5D<Real> hr_c0b;
  int hr_c0n = 0;
  bool ClosureRedo();
  void ClosureRedoSet();
  bool cln_cand_be = false;     // the step that made cln_mc ended with backward Euler
  int cln_neint = 0;            // cells of the write-back left with gas eint < 0
  int cln_nguard = 0;           // cells whose extrapolated moments fell back to t^n
  Real cln_nguard_sum = 0.0, cln_next_sum = 0.0;   // guard falls, extrapolated closures
  WorkVec cln_w;                 // work vectors (CLW_*)
  FaceVars cln_fc1, cln_fc2, cln_fc3;   // face variables (CLF_*)
  void LayerMatch(const FaceVars &f, const int n);   // (rad_vet_update.cpp)
  void LayerShare(const SolveArgs &x);   // (rad_vet_update.cpp)
  DvceArray4D<Real> LayerTorque(const SolveArgs &x, const int e);   // (rad_vet_update.cpp)
  void LayerOperatorMatch(const int src, const int dst);   // (rad_vet_solver.cpp)
  DvceArray5D<Real> cln_lay;    // its scratch: the interface faces' flux, own and matched
  void LayerSlopeRHS();          // (rad_vet_rhs.cpp)
  DvceArray5D<Real> cln_lays;   // its scratch: E with sloped (0) / constant (1) ghosts
  bool cln_layc = false;        // inside the Krylov solve (GhostExchange: constant)
  DvceArray5D<Real> cln_fref;   // force_reference = clean: reference force (m,3,k,j,i)
  // staggered: cell flux of the faces' energy flux Phi (m,3,k,j,i; output vet_phi); u0 F
  // holds the face momenta's
  DvceArray5D<Real> cln_phic;
  DvceArray5D<Real> cln_rstd;   // staggered fkin: the restart's d and its K1 (m,6,k,j,i)
  DvceArray4D<Real> cln_ien;    // dt_retry: iw's E^n at the checkpoint (extrap1's fill)
  bool cln_fref_set = false;    // cln_fref holds the force of the first coupled solve
  bool cln_mdcap = false;       // wb_arad_md: the write-back captures cln_fref (steady)
  bool cln_vzero = false;       // the iterates keep the gas momentum (steady start)
  // cubed sphere: face areas, centroid distances across the faces, normals and centroids
  DvceArray4D<Real> cln_ga[3], cln_gd[3];
  CsGeoArrays cln_gn;
  DvceArray3D<Real> cln_tg;   // spherical polar: SolveArgs::tg
  DvceArray2D<Real> cln_lidx;   // a layered mesh: SolveArgs::lidx
  // vet_gd_theta_seam_sym: SolveArgs' geometry with the theta-periodic seam's ghost rows
  // their periodic images' (SeamImage): vol, area x1f / x2f, dxface x2f / x3f,
  // x2v, tg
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
    // (d < ng: the sent / received entries of depth <= d, in list order; nsx, nrx counts)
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
  void HaloInit(const int n3, const int n2, const int n1);
  template <typename T> void HaloPost(const std::vector<GSeg<T>> &sg);
  template <typename T> void HaloFinish(const std::vector<GSeg<T>> &sg);
  template <typename T>
  std::array<uint32_t, 5> HaloKey(const std::vector<GSeg<T>> &sg);
  SolveHaloList::Mask &HaloMask(const std::array<uint32_t, 5> &key);
  Real cln_nsolve = 0.0, cln_nit = 0.0, cln_nfail = 0.0, cln_nneg = 0.0;

  bool vray_ready{};            // VetRayInit has run
  // vet_scatter: electron scattering, the opacity split (otab.scat, opac VET_OP_S) and
  // VetScatterMix
  bool vscat = false;
  void VetRayInit();           // checks, buffers, the direction set (first call)
  void VetRayReport();

  // ---- the source (ln chi, ln S) of the vet_gd rays (rays/sc_source.cpp)
  // Athena++ <mesh>/x2rat, x3rat named != 1 (AthenaK grids are uniform): VetRayInit
  // refuses them
  std::string vray_rat_keys;
  int vray_icut = 0;           // first shell of the sweep (RayCut)
  Real vray_ncall = 0.0, vray_nclamp = 0.0;
  DvceArray5D<Real> vray_cs;   // (m, 2, k, j, i): ln chi, ln S (ghosts exchanged)
  DvceArray5D<Real> vray_cs_c;
  DvceArray1D<Real> vray_cnt;  // (1): gd: lateral reads clamped; Cartesian: I < 0 clipped
  MeshBoundaryValuesCC *pbval_vs = nullptr;   // vray_cs
  void VetRaySource();   // ln chi, ln S of a vet_gd build

  // ---- vet_gd (rays/sc_sph_sweep.cpp): Eddington tensor from an SC sweep along globally
  // fixed (Cartesian) HEALPix directions; sp wedge / cubed sphere
  bool vgd_on = false;         // closure = sc on spherical polar, cubed sphere
  // HEALPix nside of a set that names none (12 nside^2 directions)
  static constexpr int vgd_nside = 3;
  int vgd_n = 0;
  int vgd_ls = 0;              // vet_gd_ls = 6/8/10/12: level-symmetric LQ_N set instead
  double vgd_zper = 0.5*M_PI;  // z-rotation period of the set (ScInit)
  int vgd_gl_nmu = 0;          // vet_gd_gl_nmu > 0: product set GL(nmu in n_z) x nphi
  int vgd_gl_nphi = 12;        // vet_gd_gl_nphi (C_nphi about z)
  bool vgd_gl_stag = true;     // vet_gd_gl_stagger: alternate rings half a step
  int vgd_rot = 0;             // vet_gd_rotate_every: z-rotation every N cycles
  // vet_gd_rotate_dt > 0: rotate in physical time, block
  // b = floor((t + dt/2)/dt_rot); steps
  // land on block boundaries (RotAlignDt)
  Real vgd_rot_dt = 0.0;
  // vet_gd_rotate_dt = auto: vgd_rot_auto_fac x the first dt, recorded in pin_rot_
  bool vgd_rot_auto = false;
  // the unnamed default resolves from the uncapped first CFL dt (Mesh::dt_uncapped)
  bool vgd_rot_unc = false;
  Real vgd_rot_auto_fac = 20.0;
  ParameterInput *pin_rot_ = nullptr;
  double vgd_rot_nalign = 0.0;   // steps shortened by RotAlignDt (diagnostic)
  int64_t vgd_rot_lastblk = INT64_MIN;
  void RotNewBlock();
  Real vgd_alpha = -1.0;       // current z-angle (-1: tables not built)
  // vet_gd_rotate_axis = z | 3d (default z on sp, 3d on the cubed sphere). 3d: the set of
  // block b is R_b n, R_b a 3-D rotation about a quasi-random axis (ScRot3); vgd_alpha
  // is then the block key, not an angle
  bool vgd_rot3 = false;
  void ScRot3(const Real key, double r[9]) const;
  std::vector<double> ScRotate(const Real alpha) const;
  // vet_rotate_avg = K >= 2 (the ring, RingMoments): the closure is the mean over the
  // last K
  // rotated direction sets. A closure registers its normalised fields (ratios to J); the
  // mean is kept as offsets d_j = g_{b-j} - g_b, each from two sweeps of the same state:
  // used = g_b(now) + sum_j d_j / K. Needs a rotating closure.
  static constexpr int VET_RA_NF = 16;
  int vra_k = 0;               // vet_rotate_avg (K; 0/1 off)
  // vet_rotate_avg_ema = N: the K-window mean replaced by an exponential moving average
  // over the rotated sets, weight a = 1/N per block, in the same offset form (one slot
  // e = avg - g_b(now), r = Jbar/J_b, + an aux slot; vra_k = 3)
  bool vra_ema = false;
  Real vra_ema_n = 0.0;
  static constexpr Real kEmaEps = 0.05;   // the change test's relative change
  bool vra_ema_chstep = false; // vet_rotate_avg_ema_change_form = step | linear
  // curved meshes (clean ring): a = a_ch alone (no 1/N floor, no 1/(n + 1)
  // count): a static state keeps its closure
  bool vra_ema_wb = false;
  // vet_gd_rotate_xfade (needs vet_gd_rotate_dt > 0): clean ring live, the closure
  // cross-faded from the current to the next set over each block (RingSets); both
  // sets' tables on the device (ScXfTables)
  bool vgd_xf = false;
  // vgd_xff: both sets of a cross-fade build in one sweep (one launch per shell, one
  // message per partner), bitwise the two sweeps. The second set keeps its own
  // intensities (vgd_i_xb), shell and halo lists. Falls back where ScXffOk fails.
  bool vgd_xff = false;
  bool vgd_xff_now = false;      // this sweep carries the next set too (ScSweep)
  bool vgd_xff_prep = false;     // ScSweep: the set's lists only, no passes
  DvceArray1D<int> vgd_shl_xb[2];
  int vgd_shn_xb[2] = {0, 0};
  Real vgd_shl_alpha_xb = -3.0;
  DvceArray1D<char> vgd_bbufx;     // fused shell closure (device copy)
  DvceArray1D<int> vgd_cslst_xb;   // cs: the other set's pass lists
  DvceArray1D<Real> vgd_xff_sb, vgd_xff_rb;   // merged messages (sp)
  double vgd_xff_n = 0.0;          // fused builds (diagnostic)
  double vgd_xff_nmsg = 0.0;       // merged exchanges (diagnostic)
  double vgd_xff_nfb = 0.0;        // builds that fell back to two sweeps (diagnostic)
  bool ScXffOk();
  void ScXffSwap();
  void ScEs2Make();   // second stream (cs early send, sp interior with IPC)
  void ScGbSwap() {   // the compact global band's kept lists go with their set
    std::swap(vgd_gbcf, vgd_gbcf_xb);
    std::swap(vgd_gbcb, vgd_gbcb_xb);
    std::swap(vgd_gbrec, vgd_gbrec_xb);
  }
  bool ScHlXff(const int i, const int ws);
  bool ScGbHaloX(const int i, const int ws);   // vgd_raw: both sets, one message
  // early send (ScCsSweep): the shell's send cells first on a second high-priority
  // stream; the host exchanges while the shell kernel (skipping them) runs
  DevExeSpace vgd_es2;
  bool vgd_es2_made = false;
  DvceArray4D<int> vgd_est[2];     // per set (m, kb, jb, d): stamp of the early cells
  int vgd_esid = 0;                // stamp of the current early shell
  Real vgd_xf_alt = -9.0;        // angle of the tables in the second device set
  void ScXfTables(const Real alpha);
  bool vra_on = false;
  int64_t vra_gen = 0;        // bumped by every writer of the ring's offsets (cln_rr)
  void RotAvgParse(ParameterInput *pin);
  bool RotLastStep() const;    // the step is the last of its rotation block
  // history in the restart file (kVetRaRstMagic, rad_vet_restart.cpp: not written)
  static constexpr int VET_RA_RST_NH = 11;   // int64 header entries (10)
  bool RotAvgRstLoad(const int64_t *h, const DvceArray5D<Real> &src, const int nmb);
  void ScSweepPost();       // sweep, moments, ScPost
  bool vgd_tbath = false;   // the top (x1max Marshak) bath enters the sweep
  std::vector<double> vgd_base;   // unrotated set (x, y, z, w)
  DvceArray2D<Real> vgd_dir;   // (d, 0..3): n_x, n_y, n_z, weight (sum 1)
  // (m, d, k, j, i) intensities, ghosts lagged, as a ragged per-shell band: shell i keeps
  // only the lateral band it needs (depth wi(i) <= vgd_w) and only on sides whose
  // neighbour is off-rank. Index space (m, d, k, j, i) with k, j in the band space of
  // depth vgd_w; one slab per (m, i), d fastest, then k, then j. An access outside the
  // slab goes to a dummy element and is counted (ScRag::oos, must stay 0).
  struct ScRag {
    DvceArray1D<Real> d;
    Kokkos::View<int64_t**, DevMemSpace> off;  // (m, i): first element of slab (m, i)
    DvceArray1D<int> wi;                       // (i): band depth of shell i
    DvceArray2D<int> sb;                       // (m, 4): band on side k-, k+, j-, j+
    DvceArray1D<Real> oos;                     // (0): out-of-slab accesses
    int nmb = 0, n = 0, nx2 = 0, nx3 = 0, w = 0, c1 = 0;
    int64_t dummy = 0;
    Kokkos::View<int64_t**, DevMemSpace> offc;   // (m, i): compact slabs (vet_gd_band_ring)
    int64_t nth = 0;                             // thick shells' values (ScRagThick)
    // is (k, j) of shell i of block m stored?  (band index space of depth w)
    KOKKOS_INLINE_FUNCTION
    bool Has(const int m, const int k, const int j, const int i) const {
      const int wl = wi(i);
      const int k0 = w - sb(m,0)*wl, k1 = w + nx3 + sb(m,1)*wl;
      const int j0 = w - sb(m,2)*wl, j1 = w + nx2 + sb(m,3)*wl;
      return (k >= k0) && (k < k1) && (j >= j0) && (j < j1);
    }
    KOKKOS_INLINE_FUNCTION
    Real &operator()(const int m, const int v, const int k, const int j,
                     const int i) const {
      const int wl = wi(i);
      const int bk0 = sb(m,0)*wl, bj0 = sb(m,2)*wl;
      const int c3 = nx3 + bk0 + sb(m,1)*wl, c2 = nx2 + bj0 + sb(m,3)*wl;
      const int kk = k - (w - bk0), jj = j - (w - bj0);
      if (kk < 0 || kk >= c3 || jj < 0 || jj >= c2) {
        Kokkos::atomic_add(&oos(0), 1.0);
        return d(dummy);
      }
      return d(off(m,i) + v + static_cast<int64_t>(n)*(kk + static_cast<int64_t>(c3)*jj));
    }
    // slab (m, i) for repeated interior reads of one thread: value (v, k, j) of an
    // active cell (w <= k < w + nx3, w <= j < w + nx2) is d(b + v + n*(k + c3*j)),
    // the element operator() returns (no band test needed there)
    KOKKOS_INLINE_FUNCTION
    int64_t Base(const int m, const int i, int &c3) const {
      const int wl = wi(i);
      const int bk0 = sb(m,0)*wl, bj0 = sb(m,2)*wl;
      c3 = nx3 + bk0 + sb(m,1)*wl;
      return off(m,i) - static_cast<int64_t>(n)*((w - bk0) +
                                                 static_cast<int64_t>(c3)*(w - bj0));
    }
    int extent_int(const int r) const {
      return (r == 0) ? nmb : (r == 1) ? n : (r == 2) ? (nx3 + 2*w) : (r == 3) ?
             (nx2 + 2*w) : c1;
    }
    size_t extent(const int r) const {return static_cast<size_t>(extent_int(r));}
  };
  using ScIView = ScRag;
  ScIView vgd_i;
  ScIView vgd_i_xb;   // the other cross-fade set's intensities
  void ScRagAlloc(ScRag &a);
  int vgd_rag_cut = 0;   // shells below: one slab for both fused sets (ScRagThick)
  bool vgd_rag_said = false;
  void ScRagThick();
  // memory arena (with vet_gd): the intensity arrays and the solve scratch dead across a
  // ScBuild in one allocation
  bool marena_on = false, marena_sealed = false;
  DvceArray1D<Real> marena;   // intensities, then (first checkpoint) solve scratch
  int64_t marena_sw = 0;      // Reals of the intensity arrays bound so far
  bool marena_bound = false;  // MemArenaBind done
  int64_t marena_hyd = 0;     // Reals of the hydro's fluxes at its start
  void MemArenaHydro();       // zeroes those (Hydro::Fluxes)
  bool marena_k2 = false;     // t2k2, t2pf2 in it (zeroed in stage 1's WriteBack)
  void MemArenaBind(bool keep = false);   // the solver's and hydro's scratch over it
  void MemArenaOwn();         // own allocations for InitArrays' shapes left unbound
  int64_t marena_cv = 0;     // ScratchCarve: Reals of the arena given out (above binds)
  void *ScratchCarve(const std::string &k, std::size_t b);   // ScratchHook's provider
  bool MemArenaIn(const Real *p) const {
    return p >= marena.data() && p < marena.data() + marena.extent(0);
  }
  void MemArenaInit(ParameterInput *pin, int nmb, int niw, int n3, int n2, int n1);
  bool MemArenaRays(ScRag &a, int64_t n);
  void MemArenaGrow(int64_t need, bool keep = true);
  void MemArenaSeal();
  void BindWorkVecs();   // cln_w.o, .s at the first solve (mem_arena)
  // vet_gd_band_ring (MPI band with exact halo lists, or cs compact lists): the ragged
  // array keeps each shell's interior only and lends a shell one of VGD_RING_K slabs of
  // its full band depth while the sweep needs its band (outward pass: interior copied in,
  // the saved inward-exchange band put back). Only off(m, i) / wi(i) switch, so every
  // value read is the dense band's (bitwise).
  static constexpr int VGD_RING_K = 3;
  int vgd_rg_k = VGD_RING_K;          // slots of this allocation
  struct ScRingOp {
    int kind = 0;      // 1 save (inward band -> store), 2 release, 3 acquire
    int i = -1, slot = -1;
    int r = -1;        // save / restore record (level gate: per level), else i
    bool copyin = false, restore = false;
  };
  bool vgd_ring = false;              // ring layout allocated (both arrays)
  bool vgd_ring_par = true;   // vet_gd_band_ring
  bool vgd_ring_act = false;          // the ring runs in this sweep
  bool vgd_rg_two = false;            // this sweep carries a second array (vgd_i_xb)
  bool vgd_rg_xb = false;             // the other xfade set's array
  std::vector<int64_t> vgd_rg_sn2;    // (i) the other set's saved count
  bool vgd_rg_lastx = false;          // the last halo used an exact list
  int vgd_rg_lastx_e = -1;
  std::vector<int64_t> vgd_rg_soff;   // (s nmb + m): slot offsets (host)
  std::vector<int> vgd_rg_wfull;      // (i): a shell's band depth when lent a slot
  std::vector<int> vgd_rg_state;      // (i): -1 compact, else slot
  std::vector<int> vgd_rg_sown;       // (s): shell holding slot s, -1 free
  std::vector<int64_t> vgd_rg_so, vgd_rg_sn;   // (i): save store offset, count/array
  std::vector<int> vgd_rg_sk;         // (i): save kind: 1 exact list, 2 dense band, 3 raw
  std::vector<int> vgd_rg_se;         // (i): exact list record (3: the raw key)
  std::vector<int> vgd_rg_lv;         // (i): x1 level swept in the slot (-1: one level)
  // vgd_raw: band positions (as exact lists) each raw exchange writes, keyed as vgd_gbcf
  // (ScRawRec)
  std::map<int, DvceArray1D<int>> vgd_gbrec, vgd_gbrec_xb;
  int ScRawKey(const int i, const bool inw, const int ws) const;
  DvceArray1D<int> ScRawRec(const int key);
  int64_t vgd_rg_stop = 0;            // store fill this sweep
  // saved inward band values (main, then twin). HIP: in managed memory: on MI300A with
  // several processes per APU, values written into this freshly grown device allocation
  // were at times replaced later by older contents of that memory (docs/vet_clean/BUILD.md s.5)
#if defined(KOKKOS_ENABLE_HIP)
  Kokkos::View<Real *, LayoutWrapper, Kokkos::HIPManagedSpace> vgd_rg_store;
#else
  DvceArray1D<Real> vgd_rg_store;
#endif
  Kokkos::View<int64_t**, DevMemSpace> vgd_rg_dsoff;   // (s, m)
  std::vector<ScRingOp> vgd_rg_pend;
  Real vgd_rg_nk = 0.0, vgd_rg_ndense = 0.0;
  void ScRingFlush();
  void ScRingSweepBegin(const bool two);
  void ScRingSweepEnd();
  int ScRingFreeSlot(const int avoid) const;
  Kokkos::View<int ***, LayoutWrapper, DevMemSpace> vgd_wall;    // (m, k, j)
  // (direction indices: int16_t, vgd_n <= 32767, ScInit)
  Kokkos::View<int16_t ****, LayoutWrapper, DevMemSpace> vgd_map;    // (m, k, j, d)
  DvceArray4D<Real> vgd_mr;    // (m, k, j, d): n . r_hat of the value stored there (cs)
  //! \struct ScMrTab
  //! \brief sph: vgd_mr as its sign class over the band (0: < 0, 1: < 1e-12, else 2, the
  //! only tests made there) and its value on the active cells (a: k, j less the band)
  struct ScMrTab {
    Kokkos::View<int8_t ****, LayoutWrapper, DevMemSpace> c;
    DvceArray4D<Real> a;
    int w = 0;
  };
  ScMrTab vgd_mrt;
  void ScMrUp(ScMrTab &t, const DevExeSpace &ex);   // from the host table (sc_tables.cpp)
  // vet_gd_wall_interp: wall ghosts from the 3 nearest same-branch directions
  // (m, k, j, d, 3)
  bool vgd_wint = false;
  // vet_gd_wall_sym (needs _wall_interp): the set turned so a mirror plane is the wedge
  // mid-plane, phi-wall ghosts linear in azimuth on their ring (ScMirPick)
  bool vgd_wsym = false;
  bool vgd_wsx = false;       // and its phi wall map inexact: both-frame seam faces
  Real vgd_wsw = 0.0;         // phi period W
  DvceArray1D<int> vgd_mir;   // (n): mirror image of each direction
  // vet_gd_theta_seam_sym (needs _wall_interp): clean theta seam faces in both frames
  bool vgd_wst = false;
  DvceArray1D<int> vgd_mirz;  // (n): the equatorial mirror image of each direction
  ScLG vgd_lg;   // the vet_gd sweep geometry from the global index
  // (m, k, j, d, t) stored for the wall band cells only (ScWallUp): v(sl(m, k, j),
  // 3 d + t); every other cell reads slot 0 (zeros, as before)
  template <class T> struct ScWallTab {
    Kokkos::View<T **, LayoutWrapper, DevMemSpace> v;
    DvceArray3D<int> sl;
    KOKKOS_INLINE_FUNCTION
    T &operator()(const int m, const int k, const int j, const int d, const int t) const {
      return v(sl(m,k,j), 3*d + t);
    }
  };
  ScWallTab<int16_t> vgd_m3;
  ScWallTab<Real> vgd_w3;
  DvceArray3D<int> vgd_wsl;    // (m, k, j): slot of a wall cell (ScWallUp), else 0
  DvceArray3D<int> vgd_wslw;   // w3's: fixed rays, an all-exact wall cell reads row 0
  DvceArray1D<int> vgd_wsl_l;   // (slot - 1): the wall cell's (m c3 + k) c2 + j
  void ScWallUp(ScWallTab<int16_t> &m3, ScWallTab<Real> &w3, const DevExeSpace &ex,
                const bool sync);
  // vet_gd_theta_wall = periodic | mirror: mirror makes the theta walls specular; a theta
  // ghost at depth g reads the interior row at depth g across the wall, direction
  // (n.r, n.theta, n.phi) -> (n.r, -n.theta, n.phi), from up to 3 same-branch directions
  // (vgd_wall = 2, vgd_map / vgd_m3 / vgd_w3); ln chi, ln S from the mirror rows
  // (ScThMirCs)
  bool vgd_thmir = false;
  bool cln_scmem = false;      // clean sc rays, reflecting top: its mirror reads cln_top
  DvceArray5D<Real> cln_top;   // its last top shell: slot s, direction d at (s*nt + d/n1,
                               // i = d%n1), nt = ceil(n/n1) (ScTopCopy)
  void ScTopCopy();
  int cln_rq = 0;               // ring, sc rays: slot swept (RingSets)
  int cln_rqm = 0;              // its sp top-mirror slot (blk mod 2)
  void ScThMirCs(DvceArray5D<Real> &a, const int i0, const int i1);
  // vet_gd_theta_wall = vacuum (1) | extrap (2) at a physical theta wall (flag 3 / 4):
  // vacuum: I = 0 entering at the wall (ghost reads 0); extrap: ghosts read the edge
  // row's intensity (zero gradient); ln chi, ln S from the edge row (ScThVacCs)
  int vgd_thvac = 0;
  void ScThVacCs(DvceArray5D<Real> &a, const int i0, const int i1);
  MeshBoundaryValuesCC *pbval_gd = nullptr;
  // exact per-shell lateral halo: vgd_i and vgd_cs carry a ghost band of vgd_w cells,
  // filled shell by shell from the 8 lateral neighbours (on-rank copies + MPI)
  int vgd_w = 0;
  // clean closure on a wedge: band of any depth keyed on the global cell
  // (ScGlobalBandInit); the sweep reads an on-rank owner (vgd_own) directly, a remote
  // one from the band, and applies the wall map at the read
  bool vgd_raw = false;
  bool vgd_gbx = true;   // vet_gd_band_exact: the raw band sends only what the sweep reads
  DvceArray4D<int> vgd_own;   // (m, band k, band j, 3): owner's local index (-1 remote),
                              // its band k, j
  DvceArray5D<Real> vgd_cs;    // (m, 2, k, j, i): ln chi, ln S with the vgd_w band
  DvceArray1D<int> vgd_hloc;   // (8 nmb): local index of the slot's neighbour, -1 remote
  std::vector<int> vgd_hrank, vgd_hlid;   // (8 nmb): remote neighbour's rank, lid
  // flat message buffers, one piece per remote (block, slot), contiguous per rank pair in
  // the receiver's (block, slot) order; offsets per band depth ws in units of nv*ni:
  // (ws, 8 m + o), -1 for an on-rank slot
  DvceArray1D<Real> vgd_sbuf, vgd_rbuf;
  DvceArray2D<int> vgd_soff, vgd_roff;
  std::vector<int> vgd_prk;                  // partner ranks
  std::vector<std::vector<int>> vgd_pdsp, vgd_pscnt, vgd_prdsp, vgd_prcnt;   // (ws, p)
  int vgd_maxcnt = 0;
  bool vgd_hmpi = false;
  Real vgd_thalo = 0.0, vgd_tmpi = 0.0, vgd_ttab = 0.0;
  // halo diagnostics (rank 0; clamps all ranks)
  Real vgd_tpost = 0.0, vgd_nexch = 0.0, vgd_nbyte = 0.0, vgd_nclamp_all = 0.0;
  Real vgd_nrb = 0.0, vgd_trb = 0.0;
  MeshBoundaryValuesCC *pbval_hr = nullptr;
  void ScHaloInit();
  // vet_gd on the cubed sphere (rays/sc_cs_sweep.cpp): a block's band is its own panel's
  // index space with the four neighbour panels' strips unfolded at the edges; each band
  // position holds one global cell, filled per shell by exact keyed copies. The upwind
  // point is found in Cartesian (panel by the largest normal component, (xi, eta) by the
  // gnomonic chart); bilinear reads, linear across a seam strip, spherical barycentric
  // weights at a cube vertex.
  bool vgd_csg = false;               // vet_gd on the cubed sphere
  int vgd_csn = 0;                    // cells per panel edge
  DvceArray4D<Real> vgd_csr;          // (m, k, j, 3): band cell unit vector, 0 none
  std::vector<double> vgd_csr_h;      // same on the host (double), (m, k, j, 3)
  DvceArray2D<int> vgd_csblk;         // (m, 4): panel, global j0, k0, the row's lf
  DvceArray3D<int> vgd_cscm;          // (p, q, 7): q (a,t) -> p unfolded (J,K) affine
  DvceArray2D<int> vgd_csnb;          // (p, 4): panel across side -x2, +x2, -x3, +x3
  DvceArray2D<int> vgd_csloc;         // (e, 6): on-rank copy dst (m,k,j) <- src (m,k,j)
  DvceArray2D<int> vgd_cssl, vgd_csrl;   // (e, 3): MPI send src / recv dst (m,k,j)
  std::vector<int> vgd_csprk;         // partner ranks
  std::vector<int> vgd_csps, vgd_cspn, vgd_cspr, vgd_cspm;   // send/recv displ, count
  // message buffers in pinned host memory (pack/unpack kernels access them): MPI never
  // sees a GPU pointer here
  Kokkos::View<Real*, Kokkos::SharedHostPinnedSpace> vgd_cssb, vgd_csrb;
  int vgd_csnloc = 0, vgd_csnsnd = 0, vgd_csnrcv = 0;
  void ScCsInit();
  void ScCsSource();
  void ScCsSweep();
  template <bool FS> void ScCsSweepT();   // (FS: the r-face sums in the sweep)
  void ScCsTab(const std::vector<double> &d);   // into vgd_tabh (walls off, mr)
  template <class V>
  void ScCsHalo(V &a, const int nv, const int i0, const int i1, const bool loc,
                const int ws = -1);
  // several x1 levels and the ray cut: the source band (ScSource) of the swept levels'
  // blocks only, vgd_csgate[m] (empty: every block). ScCsGate: the kept entries of
  // ScCsHalo's lists (send, receive, on-rank) and per-partner counts, for one depth
  struct ScCsGate {
    std::vector<char> need;
    int wq = -2;
    const int *sl = nullptr;
    DvceArray1D<int> se, re, le;
    std::vector<int> sn, rn, so, ro;
    int ns = 0, nr = 0, nl = 0;
  };
  std::vector<char> vgd_csgate;
  ScCsGate vgd_csgt;
  const ScCsGate &ScCsGateGet(const bool dp, const int wq);
  Kokkos::View<int ****, LayoutWrapper, DevMemSpace> vgd_csown;   // (m, k, j, 3) owner
  // vet_gd_halo_compact > 0 on cs: chart-aware exact lists, per shell and pass only the
  // (remote band cell, direction) values the sweep reads (ScCsCompact: a read-mask
  // kernel replays the upwind stencils; masks sent to the owners once per set). Every
  // remote read is checked against the mask: fatal on a miss.
  struct ScCsCl {
    Real alpha = -9.0;
    int64_t use = 0;
    std::vector<int64_t> so, ro;     // ((pass*n1 + s)*(np + 1) + p): list offsets
    Kokkos::View<int *, LayoutWrapper, DevMemSpace> si, ri;   // e*n + d per value
    // (e_rcv, d, s): 1 in, 2 out, 0 not read; 2 bits per value, value
    // t = (e_rcv*n + d)*n1 + s in word t/16, bits 2 (t%16)
    Kokkos::View<uint32_t *, LayoutWrapper, DevMemSpace> msk;
  };
  bool vgd_cscomp = false;
  // vet_gd_cs_list_pad: read-mask stride per receive entry (n*nx1, or rounded up to 16);
  // list-build sub-timers (rank 0): mask kernel, download + check, mark exchange, host
  // lists, upload
  int64_t vgd_csper = 0;
  double vgd_cstb_k = 0.0, vgd_cstb_d = 0.0, vgd_cstb_m = 0.0, vgd_cstb_h = 0.0,
         vgd_cstb_u = 0.0;
  // persistent host buffers of the read-mask exchange: own marks (sent), the receivers'
  // (received)
  std::vector<uint32_t> vgd_csmw_h, vgd_csmw_r;
  // the cache holds max(2, vet_rotate_avg) sets (vgd_csncl): each set's lists made once
  static constexpr int VET_VGD_CSCL_MAX = 16;
  ScCsCl vgd_cscl[VET_VGD_CSCL_MAX];
  // read masks of two entries (the set in use and the next); the others keep lists only
  Kokkos::View<uint32_t *, LayoutWrapper, DevMemSpace> vgd_csmb[2];
  int vgd_csncl = 2;
  int vgd_cscur = 0;
  int64_t vgd_csuse = 0;
  Kokkos::View<int ***, LayoutWrapper, DevMemSpace> vgd_csrix;   // (m, k, j): e_rcv / -1
  Kokkos::View<int *, LayoutWrapper, DevMemSpace> vgd_csmiss;   // reads not in the mask
  double vgd_csnbuild = 0.0, vgd_cstbuild = 0.0, vgd_csvsent = 0.0, vgd_csvdense = 0.0;
  void ScCsCompact();
  void ScCsHaloC(const int pass, const int i, const bool packed = false);
  bool ScCsHaloCX(const int pass, const int i, const int eb);
  DvceArray1D<int> vgd_cslst;               // per-pass branch lists
  // vet_gd_halo_compact = 0 (off), 1 (pass branch), 2 (+ ray reach): compact messages
  int vgd_hcomp = 0;
  bool vgd_capped = false, vgd_allow_clamp = false;
  Real vgd_nclamp_seen = 0.0;
  bool vgd_hinw = true;
  int vgd_nb2 = 1, vgd_nb3 = 1;
  // several MeshBlocks along x1: the levels swept in turn
  int vgd_nb1 = 1;
  std::vector<int> vgd_x1nb, vgd_x1lv;   // (2 m + 0/1): gid below / above, -1 none; lx1
  DvceArray1D<int> vgd_x1f;   // (m): 1 innermost, 2 outermost level, 4 reflecting top,
                              // + 8 lx1
  DvceArray1D<int> vgd_x1mo;  // blocks by level (the shell list order)
  DvceArray2D<int> vgd_x1sl;  // (up, m): the on-rank block ScX1Pass hands to m, -1 none
  bool vgd_x1lay = false;     // a layered mesh with 1:2 x1 interfaces (ScX1Layer)
  DvceArray5D<Real> vgd_x1lay_t;   // ScX1Layer's records (grown to the widest nv)
  DvceArray1D<int> vgd_x1fi;  // (m): 1 / 2 its inner / outer side the finer of one
  std::vector<int> vgd_shlv[2];   // (level): first code of the level in vgd_shl[pass]
  DvceArray2D<Real> vgd_x1b, vgd_x1r;    // (m, v): one shell to / from the x1 neighbour
  void ScX1Hand(const bool up);
  void ScCutSet();
  void ScX1Pass(const bool up, const int nv = 0, const bool sums = false);
  void ScX1Layer(const bool up, const int nv, const bool sums, const bool col = false);
  DvceArray4D<int> vgd_rmap;   // (m, k, j, d): mirror direction at a reflecting top
  void ScTopMirror();
  DvceArray3D<Real> vgd_isc;   // (m, k, j): flux ratio of a reflecting inner x1
  void ScInnerMirror();
  Kokkos::View<int **, LayoutWrapper, DevMemSpace> vgd_lxy;   // (m, 0/1): lx2, lx3
  DvceArray1D<Real> vgd_csb, vgd_crb;
  // the next shell's compact mask is built while this shell's messages travel; 2 slots
  // of flags/positions (vgd_hfs/hfr) and partner bounds (vgd_hpb, pinned), tagged
  // (i, inw, ws, icut, sweep id, x1 level); several MeshBlocks along x1: the masks of the
  // level being swept (vgd_hlv), the others' blocks exchange nothing
  DvceArray1D<int> vgd_hfs[2], vgd_hfr[2];
  Kokkos::View<int*, Kokkos::SharedHostPinnedSpace> vgd_hpb[2];
  int vgd_htag[2][6] = {{-1, -1, -1, -1, -1, -1}, {-1, -1, -1, -1, -1, -1} };
  int vgd_hlast = 1, vgd_hsweep = 0, vgd_hlv = 0;
  // several x1 levels, raw exact band, no ring: each level's exchange carries only its
  // own blocks' reads (lists keyed by level; other levels' bands are not touched)
  bool vgd_lvgate = false;
  int vgd_hnext[4] = {-1, 0, 0, 0};
  void ScHcPrep(const int slot, const int i0, const bool inw0, const int ws,
                const int lv);
  Kokkos::View<int **, LayoutWrapper, DevMemSpace> vgd_pbd;   // (ws, 2 (np+1))
  std::vector<double> vgd_r1v, vgd_r1f;
  template <class V>
  bool ScHaloCompact(V &a, const int nv, const int i0, const int ws);
  // compact-halo lists per (pass, shell), built from the masks at the first exchange of a
  // mask set (direction set, cut, depth) and reused: gather pack, MPI, scatter (+ zeros
  // on the other pass's entries) instead of flag / scan / pack / expand / dense unpack
  struct ScHlEntry {
    DvceArray1D<int> sl;          // (ns): packed band address of each sent value
    DvceArray1D<int> dl, sr;      // (nr): packed band address, compact source position
    DvceArray1D<int> dw, sw;      // (nw), (3 nw): wall_interp ghosts: address, sources
    std::vector<int> sp, rp;      // (np + 1): partner bounds of the compact messages
  std::vector<int> dsto;        // (np): start of my values in each partner's receive
                                // layout (batch-made exact lists)
    Real alpha = -2.0;
    int scut = -1, ws = -1, ns = 0, nr = 0, nw = 0, mr = 0;   // (mr: ScMarkRule)
    int64_t gen = -1;             // build id (> 0) while valid
    bool nofit = false;           // over the budget for (alpha, scut, ws)
    size_t bytes = 0;
    // vet_gd_halo_exact: only the values the sweep reads (sr / sw = -1: a read ghost with
    // no source in the mask, written 0)
    bool exact = false;
  };
  static constexpr int vgd_hl_mb = 4096;   // MB per rank: budget of the halo lists
  // the shell kernel runs over the (m, k, j, d) of the pass's branch only (ScSweep)
  DvceArray1D<int> vgd_shl[2];
  int vgd_shn[2] = {0, 0};
  Real vgd_shl_alpha = -3.0;
  std::vector<ScHlEntry> vgd_hle;
  size_t vgd_hl_bytes = 0, vgd_hl_cap = 0;   // cap: bytes (set at the first build)
  int64_t vgd_hl_gen = 0;
  Real vgd_hl_nmade = 0.0, vgd_hl_nuse = 0.0, vgd_hl_ndense = 0.0;
  DvceArray1D<int> vgd_hl_fn, vgd_hl_fw;    // build scratch: dest flags -> positions
  // per band array and pass: build id of the entry whose exchange last wrote each shell's
  // band (0: never written, all zero; -1: unknown)
  std::map<const void *, std::array<std::vector<int64_t>, 2>> vgd_hl_gw;
  bool ScHlBuild(const int e, const int i, const bool inw, const int ws,
                 const DvceArray1D<int> &fs, const DvceArray1D<int> &fr,
                 const std::vector<int> &pbh);
  DvceArray4D<Real> vgd_trig;   // (m, k, j, 4): sin, cos of theta, phi (shell kernel)
  // vet_gd on a stretched theta and/or the full sphere (rays/sc_sph_globalband.cpp).
  // vgd_sth: band-row theta from the node table vgd_thn (extended chart: beyond a pole
  // theta continues as (-theta, phi + pi)), upwind rows linear between nodes. vgd_pol:
  // halo slots beyond a pole take the pole partner (lx2, lx3 + nb3/2) with rows reversed
  // (vgd_hpol 1 north, 2 south); reads beyond the stored band are clamped (counted).
  bool vgd_sth = false, vgd_pol = false;
  static constexpr Real vgd_bcolat = 30.0;   // (deg) full sphere's polar band zone
  DvceArray2D<Real> vgd_thn;              // (m, c2w) band-row theta (extended chart)
  std::vector<double> vgd_thn_h;          // host copy, m-major
  DvceArray1D<int> vgd_hpol;              // (8 nmb) pole slot flag
  DvceArray2D<int> vgd_wsd;               // (2, c1) per-shell halo depth: inward, outward
  // vet_gd_band_global (full sphere): a decomposition-independent band. Every band
  // position is an exact copy of its owner's value keyed on the global cell (the cs lists
  // vgd_cs*, ScCsHalo; any depth), per shell only within its halo depth; the upwind
  // stencil is clamped to the cell's own window (k +- wu, j +- wu), not the block's band
  bool vgd_gband = false;
  DvceArray2D<Real> vgd_phc;              // (m, band k): band-column phi, global index
  std::vector<double> vgd_phc_h;          // host copy, m-major
  DvceArray1D<int> vgd_gdps, vgd_gdpr;    // depth of every send / receive entry
  std::vector<int> vgd_gdnl;              // (ws): on-rank entries with depth <= ws
  std::vector<std::vector<int>> vgd_gdsn, vgd_gdrn;   // (ws)(partner): send / recv counts
  void ScGlobalBandInit();
  // vet_gd_halo_compact > 0 with vet_gd_band_global: per shell and pass only the values
  // ScHaloKeep passes at the source cell's global (J, K); rows in the polar zone
  // (colatitude < vet_gd_band_colat) + the band depth keep their whole branch
  bool vgd_gbc = false;
  DvceArray2D<int> vgd_gbjs, vgd_gbjr;    // (entry, 2): source cell global J, K
  DvceArray1D<Real> vgd_gbth, vgd_gbdt;   // (J): node theta, theta cell width
  DvceArray1D<int> vgd_gbcap;             // (J): 1 = polar zone (branch only)
  DvceArray1D<int> vgd_gbfs, vgd_gbfr;    // flags -> positions (entry*n + v; +1)
  Kokkos::View<int*, Kokkos::SharedHostPinnedSpace> vgd_gbpb;   // segment bounds
  // vgd_raw: scanned flags and bounds per (shell, pass, depth) (ScGbHaloC); _xb: the
  // other cross-fade set's
  std::map<int, std::array<DvceArray1D<int>, 2>> vgd_gbcf, vgd_gbcf_xb;
  std::map<int, std::vector<int>> vgd_gbcb, vgd_gbcb_xb;
  Real vgd_gbdmin = 0.0;
  template <class V>
  bool ScGbHaloC(V &a, const int i, const int ws);
  void ScThetaInit();                  // node table and checks
  double ScThetaDmin() const;          // narrowest lateral spacing for the band
  int ScPoleSlot(const int o, const int lx2, const int nb2) const;  // 0, 1 N, 2 S
  Kokkos::View<int64_t*, DevMemSpace> vgd_scan_sums;   // ScScan2 chunk sums
  // vet_gd_halo_exact: the compact-halo lists cut to the band values the sweep reads
  // (marked from its ray geometry), senders told by one request per list build
  bool vgd_hx_on = false;
  DvceArray1D<int> vgd_hx_mk;              // (m, v, k, j) dense band: read marks
  int vgd_hx_stamp = 0;                    // marks of the current build
  Kokkos::View<int, DevMemSpace> vgd_hx_oc;   // marked ghosts outside the region
  Kokkos::View<int*, Kokkos::SharedHostPinnedSpace> vgd_hx_pin, vgd_hx_pin2;
  DvceArray1D<int> vgd_hx_need, vgd_hx_nc, vgd_hx_ns;   // build scratch
  DvceArray1D<int> vgd_hx_t0, vgd_hx_t1;
  Kokkos::View<int*, Kokkos::SharedHostPinnedSpace> vgd_hx_hb;   // bounds, counts
  Real vgd_hx_nmade = 0.0, vgd_hx_nout = 0.0, vgd_hx_nfall = 0.0, vgd_hx_nun = 0.0;
  Real vgd_hx_vmask = 0.0, vgd_hx_vexact = 0.0;   // received values: mask lists, exact
  std::vector<ScHlEntry> vgd_hxe;         // (2 n1): exact lists per (pass, shell)
  std::vector<ScHlEntry> vgd_hxe_alt;     // the other xfade set's lists
  bool ScHxKey(const int e, const int ws) const;   // record e matches the masks' key
  // the read marks of the exact band lists: 1 once route C's tables exist (its gather's
  // reads and the plain rays', in every sweep), else the plain rays'; a list made under
  // the other rule is remade
  int ScMarkRule() const {return (csc_on && csc_lt.is_allocated()) ? 1 : 0;}
  bool ScHxCut(const int e, const ScHlEntry &X) const;   // ray-cut move test
  bool ScCutSame(const int l, const int a0) const;
  // the halo records' cut key: vgd_scut, several levels the ScCutSet cut (every
  // level's cut follows from it)
  int ScCutKey() const {return (vgd_nb1 > 1) ? vgd_icl : vgd_scut;}
  void ScHxBuild2(const int e, const int i, const int ws);
  // exact lists of many shells in a few collectives (ScHxBatch): scratch pools,
  // per-depth partner / piece tables, pinned bounds
  DvceArray1D<char> vgd_hxb_tmp;
  int vgd_hxb_g = 0, vgd_hxb_npc = 0;
  size_t vgd_hxb_rcap = 0, vgd_hxb_scap = 0;
  DvceArray1D<int> vgd_hxb_nd, vgd_hxb_f0, vgd_hxb_f1, vgd_hxb_rq, vgd_hxb_so, vgd_hxb_oc;
  Kokkos::View<int**, LayoutWrapper, DevMemSpace> vgd_hxb_pst, vgd_hxb_pcs, vgd_hxb_pci,
                                                  vgd_hxb_pds;
  Kokkos::View<int*, Kokkos::SharedHostPinnedSpace> vgd_hxb_hb, vgd_hxb_sp;
  Real vgd_hxb_t = 0.0, vgd_hxb_ngroup = 0.0, vgd_hxb_nrealloc = 0.0;
  void ScHxBatch(const std::vector<std::array<int, 4>> &jobs);
  // vet_gd_halo_ipc: per-shell exchange of the batch-made exact lists over node-local
  // CUDA IPC, driven by the GPU (the host never waits in the sweep)
  bool vgd_ipc_on = false;
  int vgd_ipc_state = 0;        // 0 not built, 1 on, -1 not possible (MPI path)
  Real *vgd_ipc_rbuf = nullptr;
  long long *vgd_ipc_sig = nullptr;
  int *vgd_ipc_err = nullptr;
  size_t vgd_ipc_cs = 0, vgd_ipc_half = 0;
  long long vgd_ipc_seq = 0;
  Real vgd_ipc_n = 0.0;
  DualArray1D<unsigned long long> vgd_ipc_prb, vgd_ipc_psig;
  DualArray1D<long long> vgd_ipc_phalf, vgd_ipc_pcs;
  DualArray1D<long long> vgd_ipc_poff;   // my region in partner p's buffer
  std::vector<long long> vgd_ipc_roff;   // partner p's region in mine (np + 1 bounds)
  std::vector<long long> vgd_ipc_pcap;   // the size of my region in partner p's buffer
  double vgd_ipc_kfr = 0.0;   // largest kept receive / its region (report)
  // regions start small (single set): a kept list that does not fit goes over MPI for
  // that pair (both ends see it), and the next ScIpcCheck regrows them collectively
  bool vgd_ipc_grow = false;
  std::vector<long long> vgd_ipc_rneed;   // largest kept receive per partner
  std::vector<size_t> vgd_ipc_dcap;      // the dense bound per partner (never above)
  double vgd_ipc_nmpi = 0.0;              // pair exchanges over MPI (report)
  void ScIpcRegrow();
  DualArray1D<int> vgd_ipc_pslot;
  std::vector<void *> vgd_ipc_open;
  // (cap: per-partner region sizes, else np regions of cs)
  void ScIpcInit(const std::vector<int> &prk, size_t cs, size_t half,
                 const std::vector<size_t> &cap = {});
  void ScIpcCheck();
  // pending list-path exchange of the overlap (ScHlBegin / ScHlEnd)
  struct ScHlPend {
    bool on = false, xe = false;                // xe: X is an exact (vgd_hxe) entry
    bool ipc = false;                           // the IPC path
    // IPC: begin + end as one kernel (pack, flags, wait, scatter). now: the end follows
    // the begin; done: the scatter ran; cnt: teams done packing
    bool now = false, done = false;
    Kokkos::View<int, DevMemSpace> cnt;
    long long seq = 0;
    int ex = -1, px = 0, i = -1;
    std::array<std::vector<int64_t>, 2> *gwa = nullptr;
    ScRag a;
#if MPI_PARALLEL_ENABLED
    std::vector<MPI_Request> req;
#endif
    Kokkos::Timer tq;
  };
  ScHlPend vgd_hlp;
  // sp sweep over MPI, interior / edge split: the next shell's interior items launched
  // behind this shell's pack (ScHlBegin, ScGbHaloC), while the host posts and waits for
  // the messages; the items whose stencil reaches the band are listed (vgd_edl, count
  // vgd_edn) and run after the unpack
  std::function<void()> vgd_mid;
  std::function<void()> vgd_gbmk;   // (vet_gd_band_exact: this exchange's read marks)
  void ScMidRun() {
    if (vgd_mid) {
      vgd_mid();
      vgd_mid = nullptr;
    }
  }
  DvceArray1D<int> vgd_edl;
  Kokkos::View<int, DevMemSpace> vgd_edn;
  template <class V>
  bool ScHlBegin(V &a, const int nv, const int i0, const int ws);
  void ScHlEnd();
  std::vector<int> vgd_wsh;    // (i): band depth the shell's data needs (<= vgd_w)
  // lateral cells a solve reads beyond its 2x2 upwind stencil (the max over the
  // features that read further); widens the band depth, the read boxes (ScCand: exact
  // lists, keep test) and the interior / edge split alike
  int vgd_xr = 0;
  std::vector<int> vgd_wsi, vgd_wso;   // (i): same per pass (inward, outward)
  std::vector<int> vgd_wlv;   // several x1 levels: (level) its blocks' deepest read
  template <class V>
  void ScHalo(V &a, const int nv, const int i0, const int i1, const int ws,
              const bool mapd);
  // multi-shell (ln chi, ln S) halo in chunks of shells that fit the per-shell buffers
  void ScHaloCs(DvceArray5D<Real> &a, const int i0, const int i1, const int ws = -1);
  Real vgd_tsrc = 0.0, vgd_tswp = 0.0;
  void ScInit();
  Real RotAngle(const int cyc) const;
  bool ScRotOn() const {return vgd_rot > 0 || vgd_rot_dt > 0.0 || vgd_rot_auto;}
  int64_t RotBlock(const int cyc) const;       // rotation block
  Real RotAngleBlk(const int64_t b) const;
  double RotPhase(const int64_t b) const;   // block -> fraction of period
  Real RotAlignDt(const Real time, const Real dt);
  void ScTables(const Real alpha);
  // host part of the tables in persistent pinned buffers; the next rotation's tables
  // prefetched (host thread + upload into a second device set on vgd_tex)
  struct ScTabHost {
    Kokkos::View<Real **, LayoutWrapper, Kokkos::SharedHostPinnedSpace> dir;
    Kokkos::View<int ***, LayoutWrapper, Kokkos::SharedHostPinnedSpace> w;
    Kokkos::View<int16_t ****, LayoutWrapper, Kokkos::SharedHostPinnedSpace> mp;
    Kokkos::View<Real ****, LayoutWrapper, Kokkos::SharedHostPinnedSpace> mr;
    Kokkos::View<int16_t *****, LayoutWrapper, Kokkos::SharedHostPinnedSpace> m3;
    Kokkos::View<Real *****, LayoutWrapper, Kokkos::SharedHostPinnedSpace> w3;
    std::vector<double> mt;
    Real alpha = -9.0;
    int nwall = 0, nexact = 0, nmap = 0, nphx = 0;   // nphx: inexact phi-only wall maps
    int nthx = 0;                                     // nthx: theta-only wall maps
  };
  struct ScTabDev {
    DvceArray2D<Real> dir;
    Kokkos::View<int ***, LayoutWrapper, DevMemSpace> wall;
    Kokkos::View<int16_t ****, LayoutWrapper, DevMemSpace> map;
    DvceArray4D<Real> mr;
    ScMrTab mrt;
    ScWallTab<int16_t> m3;
    ScWallTab<Real> w3;
  };
  ScTabHost vgd_tabh;
  ScTabDev vgd_tabd;
  std::future<void> vgd_tabf;
  int vgd_tab_state = 0;       // 0 idle, 1 host thread running, 3 uploaded (vgd_tabd)
  Real vgd_tab_nswap = 0.0;
  DevExeSpace vgd_tex;
  void ScTabCompute(const Real alpha, const int nthr);
  void ScTabAlloc(const bool dev);
  void ScTabPrefetch(const int cyc);
  void ScTabPoll();
  void ScBuild();
  void ScSweep();
  void ScSweepSp();     // (sc_sph_sweep_shell.inc: spherical polar)
  void ScSweepSlab();   // (the Cartesian slab, ScSlabSelect)
  void ScSweepSpFs();   // (spherical polar, closure_consistency: the face sums in it)
  // shell body closure in device memory, called through a pointer (ScClosureToDevice)
  DvceArray1D<char> vgd_bbuf0, vgd_bbuf1;
#if defined(KOKKOS_ENABLE_CUDA)
  DvceArray1D<char> vgd_bbuf2, vgd_bbuf3;   // CUDA gx-false closures
#endif
  int vgd_icl = 0;             // vray_icut of the last ScCutSet
  int vgd_scut = 0;            // vray_icut the running sweep uses (sync: = vray_icut;
                               // several x1 levels: the lowest cut of a swept level)
  // several x1 levels and the ray cut (ScCutSet): each level's own cut shell (n1: the
  // level not swept) and each block's first swept shell (-1: none of its own)
  std::vector<int> vgd_lcl;
  DvceArray1D<int> vgd_lcv;
  DevExeSpace vgd_cur;         // instance the sweep/halo use
#if MPI_PARALLEL_ENABLED
  MPI_Comm vgd_comm = MPI_COMM_WORLD;
#endif
  void ScSource();
  void ScPost();
  void VetRaySourceEnd();
  // <rad_vet>/csc (FELIM3 C1, read only when named; rays/sc_csc.cpp): the whole mesh is
  // the thin zone, its state the intensities of a fixed set, swept as conservative short
  // characteristics (pure transport and extinction, the gas frozen); the stage solve
  // is not run
  bool csc_on = false;
  bool csc_hr = false;            // hrflux: the csc rays are the closure (TraceRays)
  bool hr_gdx = false;            // (hrflux_gd_extrap)
  bool hr_gdc = false;            // (hrflux_gd_consistency: FaceBracket's face_thin tilt)
  bool hr_gd = false;             // hrflux_rays = gd: the shapes from the gd sweep instead
  // hrflux_rays_td (gd rays, extrap1): time-dependent gd short characteristics, backward
  // Euler (hrflux_rays_td_bdf2: BDF2), one build per accepted step (HrTdAccept): after a
  // point's steady segment I_sc, I = (I_sc + q l g)/(1 + q l a) (sweep body), q = 1/(c dt),
  // g = I^n_d of that point.  I^n (vgd_tds, outside the mem_arena) only on the shells
  // from vgd_tdb0 (<= the ray cut) up, no band: (m, shell - is - vgd_tdb0, j, k, d); -1
  // where the last accepted build did not sweep (below the cut): the point takes g = S
  bool hr_td = false;
  bool hr_tdf = false;   // (I^0 not yet made: the next build's static sweep)
  bool hr_tdi = false;   // (hrflux_rays_td_init = local: I^0 the cells' E, HrTdInit)
  bool hr_tdin = false;  // (hrflux_rays_td_init named: a restart file without I^n starts the rays)
  Real vgd_tdq = 0.0;
  DvceArray5D<Real> vgd_tds;
  int vgd_tdb0 = 0;
  // BDF2: (a0 I^{n+1} - (1 + om) I^n + om^2/(1 + om) I^{n-1})/dt, om = dt/dt_{n-1},
  // I^{n-1} vgd_tdp; the history clipped where g < 0 (counted, vgd_tdl); vgd_tdw = a0,
  // 1 + om, om^2/(1 + om) (0: BE); vgd_tdh dt_{n-1} (0: none yet)
  bool hr_tdb = false;
  DvceArray5D<Real> vgd_tdp;
  DvceArray1D<Real> vgd_tdl;
  Real vgd_tdw[3] = {0.0, 0.0, 0.0}, vgd_tdh = 0.0;
  Real hr_tdom = 2.0, vgd_tdnbe = 0.0;   // (hrflux_rays_td_bdf2_ratio; BE steps taken)
  // hrflux_rays_td_sdirk2: Alexander's SDIRK2 as the moments', I^{n+1} = Y2: after the
  // stage-1 solve a sweep Y1 = I^n + g dt R(Y1) (HrTdStage1) leaves vgd_tdp = I^n + (1 -
  // g)/g (Y1 - I^n) (clipped at 0, counted), the accepted step's sweep Y2 = vgd_tdp +
  // g dt R(Y2); vgd_tdst: the (t, dt) of that stage 1 (a retried or BE step: BE rays)
  bool vgd_tdnm = false;   // (hrflux_rays_td: a build without moments, HrTdAccept)
  bool hr_tds2 = false, hr_tds2ok = false, hr_tds2n = false;   // (ok: stage 2 solved; n: named)
  Real vgd_tdst[2] = {-1.0, -1.0};
  // (the sweeps' TD point step, one form for the sp/slab and cs sweeps (sweep body); q = 0
  // (steady) in a set other than I^n's (vgd_tda, a rotated set: HrTdKeep takes its
  // static sweep, CSCCOV's R1); q < 0: I^n itself)
  struct ScTdK {
    Real q = 0.0, w[3] = {0.0, 0.0, 0.0};
    DvceArray5D<Real> a, p;
    DvceArray1D<Real> nl;
    int b = 0, wb = 0;
    KOKKOS_INLINE_FUNCTION
    Real Step(const Real iv, const Real ch0, const Real ds, const Real s0, const int m,
              const int d, const int k, const int j, const int i) const {
      if (q == 0.0) return iv;
      const Real tl = q*((ch0*ds > 1.0e-8) ? (1.0 - exp(-ch0*ds))/ch0 : ds);
      const int it = i - b, jt = j - wb, kt = k - wb;
      Real g = a(m,it,jt,kt,d), aa = 1.0;
      if (!(g >= 0.0)) {   // (not swept at the last accept: S)
        g = s0;
      } else if (w[0] > 0.0 && p(m,it,jt,kt,d) >= 0.0) {
        g = w[1]*g - w[2]*p(m,it,jt,kt,d);
        aa = w[0];
        if (g < 0.0) {g = 0.0; Kokkos::atomic_add(&nl(0), 1.0);}
      }
      return (q < 0.0) ? g : (iv + tl*g)/(1.0 + tl*aa);
    }
  };
  ScTdK ScTd() const {
    ScTdK t;
    t.q = (vgd_alpha == vgd_tda) ? vgd_tdq : 0.0;
    for (int e = 0; e < 3; ++e) t.w[e] = vgd_tdw[e];
    t.a = vgd_tds;
    t.p = vgd_tdp;
    t.nl = vgd_tdl;
    t.b = pmy_pack->pmesh->mb_indcs.is + vgd_tdb0;
    t.wb = vgd_w;
    return t;
  }
  Real vgd_tda = 0.0;     // (the set of I^n: its vgd_alpha)
  bool vgd_tdal = false;  // (local I^0, isotropic: the next kept build's set)
  bool vgd_tds1 = false;  // (HrTdStage1's build: HrTdKeep makes the stage vector)
  void HrTdKeep();
  void HrTdStage1Vec();
  // (restart channels: I^n, BDF2's I^{n-1} and dt_{n-1}, iw's E^n, vgd_tda)
  int HrTdNch() const {return hr_tdb ? 2*vgd_n + 3 : vgd_n + 2;}
  ScIView HrTdVi();
  DvceArray1D<int> vgd_tdwi;   // (band ring: vgd_i's compact slabs, wi 0)
  DvceArray5D<Real> vgd_tdr;   // (the restart's cell-sized I^n (I^{n-1}, dt_{n-1}), HrTdRst)
  void HrTdStart();
  void HrTdInit();
  void HrTdAccept();
  void HrTdCopy();
  void HrTdRst(const int mb = -1, const int c0 = 0, const int nc = 0);
  // (a dump's writer: MeshBlock mb's restart channels q0 .. into dst (ch, k, j, i),
  // kHrTdRstC at a time through vgd_tdr (freed after): no cell-sized nmb x n-channel
  // device scratch; false: no I^n yet, the caller writes RstFv's)
  template <typename V> bool HrTdRstTo(const V &dst, const int mb, const int q0 = 0) {
    if (!hr_td || !vgd_tds.is_allocated()) return false;
    const int nc = dst.extent_int(0);
    for (int c = 0; c < nc; c += kHrTdRstC) {
      const auto cr = std::make_pair(c, std::min(nc, c + kHrTdRstC));
      HrTdRst(mb, q0 + c, cr.second - c);
      Kokkos::deep_copy(Kokkos::subview(dst, cr, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL),
                        Kokkos::subview(vgd_tdr, 0, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL,
                                        Kokkos::ALL));
    }
    vgd_tdr = DvceArray5D<Real>();
    return true;
  }
  static constexpr int kHrTdRstC = 8;
  // (the record's only ray channels are I^n's: restart.cpp may window them)
  bool HrTdRstWin() const {return hr_td && vgd_tds.is_allocated() && !RstCssc();}
  void HrTdBase();
  bool csc_q0 = false;            // (hrflux: BuildClosure's steady sweep, q = 0)
  bool csc_st0 = false;           // (hrflux: the last sweep was a static one)
  Real csc_hrk = 2.0;             // hrflux_kappa_max: the outflow's kappa bound (1: step)
  DvceArray5D<Real> hr_f;         // (hrflux: the cell F rows' solution, HrCellFlux)
  DvceArray5D<Real> hr_g;         // (hrflux, sph, cs: the rays' flux factor, frame of y)
  DvceArray4D<Real> hr_b;         // (hrflux, sph: the rays' inflow sum_d w_d B_d of the
                                  //  x1 end cells (m, low/high, k, j), FaceSource)
  DvceArray5D<Real> hr_q, hr_t;   // (hrflux: I_o/J per direction; the x2 faces'
  int hr_qm = 0;                  //  donor table, half reach hr_qm: HrShapes)
  DvceArray5D<Real> hr_c, hr_s[2];   // (hrflux, sph: the readers' pairs, the theta and
                                     //  phi faces' donor tables of a chunk: HrShapesSph)
  DvceArray1D<Real> hr_sv[2];        // (hr_s kept: each face's nonzero slots in slot
  DvceArray1D<int> hr_sx[2];         //  order, values and slots, the face's start << 20
  DvceArray4D<int64_t> hr_so[2];     //  | count, hr_sn in use: HrCompact)
  int64_t hr_sn[2] = {0, 0};
  DvceArray5D<Real> hr_qb, hr_wb;    // (hrflux, sph: hr_q; CLF_W of the x1 faces and the
                                     //  work vectors, with the lateral band: HrBand)
  void HrBand(const DvceArray5D<Real> &a, const int c0, const int nc, DvceArray5D<Real> &b,
              const int o, const int ws);
  void HrShapes();
  void HrShapesSph();
  void HrShapesCsFaces(const int D, const int i0, const int i1, const int nch);
  void HrCompact(const int D, const int i0, const int i1, const int ns);
  void HrCellFlux(const int e, const bool diag = true);
  void HrFaceF();
  void HrSweep();
  void HrBooks(const int phase);
  Real hr_b0[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};   // (HrBooks: before the solve)
  bool hr_have = false;           // (hr_q, hr_c, hr_s are of csc_nx and csc_ph: HrShapes)
  bool hr_ff = false;             // (hrflux_face_f: TDHOLO6 c3, HrFaceF)
  bool hr_tg = false;             // (hr_ff or hrflux_telegraph: the telegraph memory F_v)
  bool hr_tt = false;             // (hrflux_trunk_telegraph: the trunk's w and memory G)
  bool hr_ex = false;             // (hrflux_expo: Stone+92 eq. 26 face factors, HrTh)
  bool hr_pt = false;             // (hrflux_pi_tau: HrPi's D E faces, HcTauW)
  int hr_nsw = 2;                 // (hrflux_sweeps: closure sweeps per stage, HrSweep)
  double hr_tmb = 1024.0;        // (hrflux_table_mb: hr_c's chunk per rank, HrShapesSph)
  bool hr_pcc = false;            // (hrflux_pc_columns, cln_pcsetup)
  bool hr_bud = false;            // (hrflux_budget: PassSetup cln_bon)
  bool hr_p0b = false;            // (hrflux_pass0_budget: PassSolve's pass 0 norm)
  bool hr_pct = false;            // (hrflux_pass_contract: PassSettled)
  // (CscBin: per shell list range (codes, c0, c1) its S > 1 items, by shell from offset
  // second[l])
  std::map<std::array<int64_t, 3>, std::pair<DvceArray1D<int>, std::vector<int>>> csc_bin;
  std::vector<int64_t> csc_fh;  // (CscFeet: the shells' first foot, host; the window)
  int64_t csc_fw0 = 0, csc_fw1 = 0;
  int csc_sx = 0;                // (csc_split_spread: CscGeo sx, CscVisit)
  int csc_reach = 0;              // csc_reach: extra half width of the loss gather window
  CscK csc_k;                     // (the sweep's capture; on only in CscStep)
  // (slot, d) over csc_k.st (in, nx, lz, ps) or csc_k.sd (the rest; CscPack); csc_rv: the
  // restart's cell-sized csc_nx (m, d, k, j, i; CscUnpack, a read: CscInit repacks it)
  DvceArray2D<Real> csc_in, csc_nx;   // I^n, the last sweep
  DvceArray2D<Real> csc_io;           // (hrflux, sdirk2 stage 2: its old vector)
  bool csc_s2 = false;                // (csc_io formed for this stage 2)
  DvceArray2D<Real> csc_lt, csc_xt;   // loss L and its outflow part
  DvceArray2D<Real> csc_lh;   // (hrflux: L's readers in the shell above (d), below (n + d),
                              //  beyond the mesh there included)
  DvceArray2D<Real> csc_bt;           // inflow source B
  DvceArray4D<Real> csc_bs;           // (hrflux, a flux inner face: B's unit shares)
  DvceArray2D<Real> csc_ph;           // balance factor phi (CscBalance)
  DvceArray5D<Real> csc_rv;
  int csc_nst = 0;                    // the st slots of this rank
  void CscPack();
  // the state's channels per (slot): I; the mirror walls' transit; hrflux's outflows I_o
  int CscNch() const {return (csc_mir ? 2 : 1)*vgd_n + (csc_hr ? vgd_n : 0);}
  void CscUnpack();
  // route (C) zones (C2 writes zm, ps, sr; rays/sc_csc.cpp): zm(m, k, j, i) 1 DOM, 0 MOM
  // (cells with ghosts; unallocated: all DOM), set before the first step; ps(st, d) a
  // MOM cell's value P read by its DOM readers; sr(m, k, j, i) the DOM cells'
  // isotropic source (chi I units).  Out: lz(st, d) the part of L to readers of
  // the other zone (L's units); gm(m, 4, k, j, i) at MOM cells sum_d w_d
  // (1, n_d) G_d, G the gather from the DOM donors (cells with ghosts)
  DvceArray4D<int> csc_zm;
  DvceArray2D<Real> csc_ps, csc_lz;
  DvceArray5D<Real> csc_gm;
  DvceArray4D<Real> csc_sr;
  // O(v/c) (C2): in csc_bv(m, 3, k, j, i) Cartesian beta (cells with ghosts; unallocated:
  // static); out csc_xe(m, 4, k, j, i) = c dt sum_d w_d (1, n_d) (chi_d I_d - S_d) of a
  // DOM cell, chi_d = chi (1 - n_d.beta), S_d = (1 + n_d.beta)^3 S
  DvceArray5D<Real> csc_bv, csc_xe;
  bool csc_mir = false;          // mirror theta walls (CscInit): xw the wall share of X
  DvceArray2D<Real> csc_xw, csc_bw;   // (and bw the wall share of its gather)
  bool csc_bal = false;               // the set's gather balanced
  Real csc_t = -1.0;              // step start of the last sweep (-1: csc_nx not swept)
  bool csc_nxv = false;           // csc_nx holds a state (first step, restart)
  Real csc_res[3] = {0.0, 0.0, 0.0};   // max |energy|, |momentum|, |L_z| residual so far
  Real csc_nneg = 0.0;            // I < 0 found (must stay 0)
  void CscStep();
  void CscSource();
  void CscReady();
  void CscInit();
  void CscBuild();
  void CscSeam(const int X, CscGeo &g);
  void CscTrig(const int X);
  void CscFeet(const int l0, const int l1);
  int CscBin(const DvceArray1D<int> &cl, const int c0, const int c1, const int l,
             const int n1, const int ks, const int js, const int nkj, const int nj);
  void CscBalance();
  void CscKSet();
  void CscEmit(const int phase, const Real dt);
  // C4 moving interface (felim3/DESIGN.md sect. 11; C2b calls these at the end of an
  // accepted step): the global zone map; csc_lz after a re-zoning; MOM -> DOM (sw = +1)
  // and DOM -> MOM (sw = -1) conversions, amounts (m, 4, k, j, i): V E, V F/c Cartesian
  void CscZoneMap();
  void CscRezone();
  void CscToDom(const DvceArray4D<int> &sw, const DvceArray5D<Real> &em,
                const DvceArray5D<Real> &rem);
  void CscFromDom(const DvceArray4D<int> &sw, const DvceArray5D<Real> &em);
  int csc_rzx = 0;                // the measured reader reach X (CscBuild)
  Real csc_rzfmax = 0.99;         // <rad_vet>/csc_rz_fmax: the max-entropy |f| cap
  int csc_rzn[2] = {0, 0};        // MOM -> DOM conversions so far, of them clamped
  int csc_rztest = 0;             // <rad_vet>/csc_rz_test: the round-trip gate's cycle
  void CscRzTest();
  int csc_rzflip = 0;             // <rad_vet>/csc_rz_flip: the csc_lz gate's cycle
  void CscRzFlip();
  bool csc_em = false;            // csc_emit (C3): emission at T^{n+1}, the gas energy
  DvceArray4D<Real> csc_tn;       // (m, k, j, i) T^{n+1} of the DOM cells
  DvceArray5D<Real> csc_bn;       // (m, 3, k, j, i) beta^{n+1} (with csc_bv; ghosts)
  DvceArray1D<int> csc_fl;        // the local Newton's failures (CscEmit)
  void CscBudget(const Real dt);
  // <rad_vet>/csc_zones (FELIM3 C2, read only when named; solve/rad_vet_cscz.cpp): the
  // DOM zone (C1's state) and the MOM zone (the staggered rows, w = 0), fixed at the
  // first solve; one-sided interface faces, the DOM outflow buffer G as esrc
  bool cscz_on = false;
  Real cscz_taus = 1.0;           // csc_tau_s: DOM only where tau_c < this
  int cscz_ssw = 1;               // csc_steady_sweeps: DOM sweeps of a steady_init pass
  Real cscz_ztol = 0.0;           // csc_steady_tol: steady_init's tol on the DOM's change
  bool cscz_cap = false;          // force_reference = clean captured in this solve
  bool cscz_gas = false;          // csc_dom_gas: the DOM gas takes csc_xe
  bool cscz_emit = false;         // csc_emit (C3): csc_sr without the emission
  bool cscz_all = false;          // every cell DOM: no MOM rows, no staggered solve
  DvceArray5D<Real> cscz_z;       // (m, n, k, j, i; restart): n = 0 the zone (1 DOM, 0
                                  // MOM; ghosts), 1..4 the next step's G, an amount:
                                  // dt sum_d w_d (1, n_d) G_d; 5..7 the half-cell
                                  // force's reference (force_reference = clean); 8
                                  // the cycle of the last switch (C4; 0 none)
  static constexpr int kCsczN = 9;
  Real cscz_xdt = 0.0;            // dt of the DOM step that made csc_xe
  Real cscz_gdt = 0.0;            // > 0: the G buffer's dt, steady_init's last pass
  DvceArray5D<Real> cscz_u, cscz_r;     // gas and radiation u0 at the solve start
  DvceArray5D<Real> cscz_o;       // a DOM cell's kappa_P, kappa_E rho (inert in the solve)
  DvceArray4D<Real> cscz_f[3];    // face momentum at the solve start
  Real cscz_res[2] = {0.0, 0.0};  // max |energy|, |momentum| residual so far
  void CscZones();
  void CscZFaces();
  void CscZFaceJ(const int e);
  void CscZBefore();
  void CscZAfter();
  void CscZSteadyDt(const Real r);
  void CscZPledger(Real r[3]);
  // csc_rezone (C4, read only when named): csc_rz_f_lo, _f_hi, _d_lo, _d_hi, _dwell,
  // _every, _tau_max
  bool cscz_rz = false;
  Real cscz_rzk[7] = {0.1, 0.2, 0.05, 0.1, 20.0, 10.0, 1.0e3};
  void CscZRezone();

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
