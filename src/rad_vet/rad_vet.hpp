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

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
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
#include "rad_vet/closure/rays/sc_band.hpp"
#include "rad_vet/closure/rays/sc_cs_unfold.hpp"

// forward declarations
class Driver;

namespace radvet {
struct ScOverlap;    // rays/sc_overlap.hpp
struct ScShPlanes;
struct ScBkSph;     // rays/sc_book_sph.hpp
// ray_book_local_split: one shell and pass's parts' geometry (rays/sc_book_loc.inc)
struct ScBkLGeoT {
  DvceArray1D<Real> gU, gw, gdst;
  DvceArray2D<Real> gd;
  DvceArray1D<int> gst, gnp;
};
struct ScOvRd;
struct TrkData;   // rays/sc_trk.hpp
//----------------------------------------------------------------------------------------
//! \class RadiationVet
//! \brief the grey M1 / VET radiation module

// ray_fvc: tile T of MeshBlock m -> its slot in fvc_fr. Only the tile rows from r0(m)
// up are stored: the walked rows (fvc_wcb) and the row below them, which ScFvcCutFill
// fills; a tile below r0 maps to the one dead slot (never written by a walk; 0, NaN
// under dbg_fvc_wire: as the rows the wiring check poisoned when every row was stored)
struct FvcFrMap {
  DvceArray1D<int64_t> b;   // (m): the block's first slot
  DvceArray1D<int> r0;      // (m): its first stored tile row
  int nt1 = 1;
  int64_t dead = 0;         // the dead slot (= the stored tiles' count)
  KOKKOS_INLINE_FUNCTION int64_t operator()(const int m, const int T) const {
    const int r = r0(m), t = T % nt1;
    return (t >= r) ? b(m) + static_cast<int64_t>(T/nt1)*(nt1 - r) + (t - r) : dead;
  }
};

class RadiationVet {
 public:
  RadiationVet(MeshBlockPack *ppack, ParameterInput *pin);
  ~RadiationVet();
  // the constructor's parts
  void ReadSchemeKeys(ParameterInput *pin);    // rad_vet_params.cpp
  void BookLocalDefaults(ParameterInput *pin);  // ray_book_local's candidate set
  void CheckGeometry(ParameterInput *pin);     // rad_vet_geometry.cpp
  void ReadMatterKeys(ParameterInput *pin);    // rad_vet_params_matter.cpp
  void ReadClosureKeys(ParameterInput *pin);   // rad_vet_params_closure.cpp

  // <time>/dt_retry: a failed cycle is retaken with a smaller dt
  bool dtr_on = false;
  bool dtr_fail = false;   // a solve that would stop the run asks for a retry
  int dtr_why = 0;   // 1 NON-CONVERGED, 2 DIVERGED, 3 DIVERGED (masked), 4 eint<=0,
                     // 6 vkick, 7 floor_pay_unpaid, 8 efloor_column, 9 forced,
                     // 10 closure_redo, 12 write_back_closure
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

  // ---- Cartesian short characteristics (rays/sc_cart_*.cpp)
  bool vet_sc{};             // closure = sc on a Cartesian mesh
  int vet_nmu = 0, vet_nphi = 0, vet_nray = 0;  // mu nodes per hemisphere, azimuths, rays
  // the rays entering at the inner x1 face: emission at a Marshak face, the bottom cell's
  // diffusion intensity at a flux face (VetBcEmit); no mirror at a reflecting x1min
  bool vet_bc_mirror_hi = false;   // ... at a reflecting x1max (mirror or auto)
  void VetBcInit(ParameterInput *pin, const bool gd);
  bool VetBcEmit() const;    // the inner rule at the current implicit_bc_x1min is emit
  Real VetBathLo() const;    // entering inner intensity of emit (-1: diff)
  bool vet_x1per = false;    // vet_x1_periodic: periodic x1 sweep
  int vet_x1npass = 0;       // its number of passes
  Real vet_x1ptol = 0.0;     // vet_x1_ptol: stop when d_p/(1 - q) < it (0: npass)
  DvceArray4D<Real> vet_x1ent;   // (nmb, nray, k, j): the previous pass's exit plane
  // the next adaptive sweep starts warm from vet_x1ent; both in the restart file
  // (kVetX1eRstMagic; a file without them restarts the sweep cold)
  bool vet_x1_warm = false;
  int X1eRstNslab(const int n1) const {
    return vet_x1_warm ? (vet_x1ent.extent_int(1) + n1 - 1)/n1 : 0;
  }
  void X1eRstPack(DvceArray5D<Real> &dst, const int nmb) const;
  bool X1eRstUnpack(const DvceArray5D<Real> &src, const int nmb, const int nsl);
  Real vet_x1_nbuild = 0.0, vet_x1_npsum = 0.0, vet_x1_ncap = 0.0;
  int vet_x1_npmax = 0;
  bool vet_x1src = false;    // vet_x1_periodic_inflow = source
  // a non-periodic x2 (x3) mesh boundary is a vacuum face (I = 0) for the rays
  bool vet_x2open = false, vet_x3open = false;
  // Cartesian angle set and its rotation (keys vet_gd_rotate_*), q in [0, 1) the block's
  // low-discrepancy fraction: double-Gauss azimuths about x1 turn by (2 pi/nphi) q;
  // ring: in-plane angles by 0.8 (q - 1/2)(2 pi/N)
  int vet_ring_n = 0, vet_ring_g = 1;   // vet_ring, vet_ring_groups (0: double-Gauss)
  bool vsc_rot = false;                 // the set rotates (physical clock)
  Real vsc_beta = 0.0;                  // its current rotation
  bool vsc_gd = false;       // vet_sc_set = gd: the gd direction set, pole on x1
  int vsc_gdmir = 0;         // ray r + nray/2 is the x1 mirror of ray r (1) or not (-1)
  void ScCartAngles(const Real beta);
  void ScGdAngles(const Real beta);
  void ScBuildSet(std::vector<double> &d) const;
  void VetRotInit(ParameterInput *pin);   // rays/sc_directions.cpp
  Real VetRotBeta(const int64_t blk) const;   // rotation of block blk
  void VetRotSet(const Real beta);
  bool vet_full = false;     // vet_tensor = full: the solve reads all six D_ab = K_ab/J
  Real vet_ncall{};           // formal solutions (the steady start's report)
  DvceArray2D<Real> vet_ang;   // (nray, 4): mu1, mu2, mu3, weight (sum of weights = 1)
  DvceArray5D<Real> vet_cell;  // (nmb, VETRAY_NC, k, j, i), VETRAY_*
  // vet_cell is read only by the outputs vet_vsc / vet_thsw (and the signal speed before
  // the first closure, whose zeros it held): made only where an output reads it
  // (vet_cello); vet_cellz: the slab left it unmade, the tensor's zeros then implied
  bool vet_cello = false, vet_cellz = false;
  bool VetCellOn() const {return vet_cell.extent(0) > 0 || vet_cellz;}
  void VetCellMake();   // (the slab's shape, zeros: a restart's mode-4 tensor)

  // fold dtnew into Mesh::NewTimeStep (no sub-cycling, or no other module sets dt)
  bool sets_mesh_dt{};

  // implicit transport (rad_vet_defs.hpp)
  int nstage{};                 // 1: one stage solve per task-list pass
  Real impl_cfl{};              // <rad_vet>/implicit_cfl: dtnew = impl_cfl*dx/c (<=0 off)
  DvceArray1D<Real> opn_nskip_d;
  DvceArray1D<Real> pos_cnt_d;   // positivity counters (VET_POS_*), device
  Real pos_cnt[14] = {};   // all ranks (VET_POS_N)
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
  std::vector<std::array<Real, 4>> ibm_t;   // (ray_trk: a beam's direction, intensity, y0, y1)
  void ImplBeamInit(ParameterInput *pin);
  void TrkBoxSet();   // (rays/sc_trk.cpp: a Cartesian mesh's mu and azimuths)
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
  DvceArray5D<Real> vgd_hr;   // (m, 6, k, j, i): r+_r r-_r r+_t r-_t r+_p r-_p
  Kokkos::View<Real*, Kokkos::SharedHostPinnedSpace> vgd_pin_cnt;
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
  bool MlatSolve();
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
  bool Time2RstAccept(const int nfile, const int ver);   // a file's channels fit
  int t2_nfv = 0;               // conservative-ray intensity channels of the file
  int t2_ntd = 0;               // cubed sphere: the I^n channels, after cln_fh's
  void Time2RstPack(DvceArray5D<Real> &a, int nmb, int m0 = 0, int w0 = 0);
  void Time2RstSet(int ch, const HostArray4D<Real> &w, int nmb);
  // the rays' light, a file's last nl channels, on the host until the first build
  // (HrTdInit): its array (nmb, nl, k, j, i), to be filled.  Time2RstNfh: of the
  // t2_nfv + t2_ntd channels those before it (the cubed sphere's cln_fh)
  Real *Time2RstLight(int nmb, int nl, int n3, int n2, int n1);
  int Time2RstNfh() const {return RstCssc() ? t2_nfv : 0;}
  // ray_rst_light = drop, known before the light is read: this run's rays have local
  // directions by a named key (the default may turn itself off in ScInit) and the file's
  // tag is not that of such light
  bool RstLightDrop(const int tag) const {
    return vgd_rstdrop && sph_geom && tag != 1 &&
           (vgd_loc || (vgd_jlx && !(vgd_jlx_mu & 4096)));
  }
  bool Time2RstFlt(const int ch);   // Time2RstPack's channel ch holds float values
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
  Real cln_lsdt = 0.0;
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
  DvceArray4D<Real> icr_dm;
  Real icr_dm_dt = 0.0;
  // (pgen, star_ic_equil with mlt_flux_frozen) > 0: the relax of SteadyStart holds this cell's
  // gas energy (its T stays the column's: convection, not radiative equilibrium, sets it)
  DvceArray4D<Real> icr_hold;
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
  void ScCartInit(ParameterInput *pin);
  //! Cartesian rays: cost line at the end of the run
  void ScCartReport();
  // Cartesian sc rays sweep as a slab (x1 plays r) where it has every feature of the
  // run; decided at the first build (ScSlabSelect)
  int vgd_slab = -1;         // -1 undecided, 0 the Cartesian sweep, 1 the slab
  void ScSlabSelect();
  // slab geometry: x1 centres / faces as r, r_f, cell volumes and face areas (ScSlabArgs)
  DvceArray2D<Real> vgd_sx1v, vgd_sx1f;
  DvceArray4D<Real> vgd_svol, vgd_sar[3];
  // x1 periodic: the half widths of the mesh's first cell (0: centre - face) and last
  // cell (1: face - centre), the periodic image's chord (one value for any split)
  DvceArray1D<Real> vgd_x1hw;
  void ScSlabGeom();
  void ScSlabArgs(SolveArgs &x) const;
  // slab sets by key: the turn beta about x1, in [0, 2 pi) (ScRotate)
  std::map<Real, std::vector<double>> vgd_slabset;
  Real ScSlabKey(const int64_t blk);
  void ScSlabSetOf(const Real key);   // the set of key in vgd_slabset (made from key)
  // x1 periodic passes of one build (ScSweepX1): 0 off, 1 the first pass from the entry
  // rule, 2 from the periodic image (exit shells, ScX1Exit)
  int vgd_x1p = 0;
  void ScSweepX1();
  // slab face sums made in the sweep: the rays' scalars of two shells (2 nmb, 5 n, nx3,
  // nx2)
  DvceArray4D<Real> vgd_rgs;
  void ScSlabFaceZero();
  void ScSlabFaceSum(const int i, const int l, const int lv, const bool inw);
  // ray_book_lite on sp / cs: the x1 faces' crossing light (rad_vet_closure_book.cpp)
  void BookX1Zero();
  void BookX1Shell(const int i, const int l, const int lv, const bool inw,
                   const bool cur = true);
  void BookX1Mid();
  void BookX1Finish();
  // ray_book_lat (sp, ray_jiang_lean, with ray_book_lite): the lateral face sums booked from
  // the readers' lines in the sweep (ScBookLat, rays/sc_overlap_sweep.cpp), not the
  // upwind cells' light (cln_fadd slots 4 - 11)
  void ScBookLat(const bool inw, const int i, const int l, const int lv);
  const SolveArgs *vgd_bxpx = nullptr;   // (BookX1Zero: the face vectors' args, slot 6)
  Real vgd_bxaf = 1.0;                    // (axisymmetric face scale, rflux's)
  bool vgd_bxax = false;
  DvceArray4D<Real> vgd_bxr;   // (2 nmb, n, nx3, nx2): per shell, light at the x1
                               // crossing less the upwind centre's
  bool vgd_bx_open = false;    // (cln_fadd holds a sweep's sums not yet finished)
  void ScSlabFaceX1(const bool inw);
  // sp and cs (VET_SP_FS): the r-face sums made in the sweep, from the rays' scalars in
  // vgd_rgs into vgd_cfs (nmb, 4, nx3, nx2, nx1 + 1), the Cartesian sums of each cell's
  // low r face (and the top); RayFaceSums projects them
  DvceArray5D<Real> vgd_cfs;
  DvceArray4D<Real> vgd_cfa;      // (nmb, 3, nx3, nx2): r-face vector areas / r_f^2
  Real ScX1Exit(const bool cmp, Real &amax);
  void ScX1Load();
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
  void PredictState();
  void RayMoments(HistArr5D dst, const bool solve = true);
  void ClosureExtrap();
  void ClosureAfterSolve();
  void ClosureIterate();
  void IterateState(const bool fit = false);
  void RayBuild();
  void StageOpacity();
  void TraceRays();
  void RaysNoBath();   // (what the cells alone send: the open x1 faces' row, BathRows)
  void BathRows();
  void ClosureFromSc();
  void RayCut();
  int RayShares();
  void RayCutShare();
  void ScHeadCut();
  void RayFaceSums();
  const SolveArgs *cln_gdx = nullptr;   // SolveArgs in device memory (slot 3)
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
  void ApplyOperator(const int src, const int dst);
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
    DvceArray2D<Real> fvd;
    int fvn = 0, rcut = -1;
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
  // ray intensity channels of the restart: cln_fvi (cs), the top shell (cln_scmem), I^n
  int RstNfv() const;
  bool RstCssc() const {return cln_cssc;}   // the cubed sphere's sc-ray channels
  void FaceHalf(const DvceArray2D<Real> &dv, const int o, const bool zero,
                const int fo);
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
  std::array<Real, 2> GlobalDots(WorkVec w, const int nc, const int n,
                                 const std::array<int, 4> ab);
  Real GlobalReduce(Real v, const bool max);
  Real SumCells(const DvceArray4D<Real> &a);

  Real cln_c0 = 0.1;            // closure_w_c0: C1 below which w = 0
  Real cln_c1 = 0.5;            // closure_w_c1: C1 above which w = 1
  Real cln_tol = 1.0e-10;       // solver_tol: relative residual of the linear solve
  bool cln_insteady = false;    // in SteadyStart's passes
  int cln_maxit = 800;          // solver_maxit: BiCGStab iterations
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
  int trk_node = 0;             // dbg_trk_node (test): ranks taken as one node
  bool trk_edge = false;        // dbg_trk_edge (test): the held light lies across 2^32
  bool cln_laydbg = false;      // dbg_lay_book (test): the energy at a layer interface
  int cln_dbginf = -1;          // dbg_inf (test): the cycle of the injected inf
  // dbg_poison (TEST only): the poison of invalid slots (NaN or 1e300), cln_poisonon: on
  Real cln_poison = 0.0;
  bool cln_poisonon = false;
  // dbg_band_margin (TEST only): the band's cells past the reach (2; -1 puts the slab's
  // PLM foot reads past the band's edge: the geo_poison_cart arm band_edge)
  int cln_bandmg = 2;
  Real cln_poisoncnt = 0.0;   // ghost slots left poisoned after the fills (rank 0, sum)
  template <typename T>
  void GhostPoison(const GSeg<T> &s, const bool pre);
  int cln_dbgrej = -1;          // dbg_reject (test): the cycle of the injected value
  int cln_dbgcone = -1;         // dbg_cone_state (test): the cycle of a stored-state cut
  // dbg_rst_sums C (diagnostic, read when named): cycles C .. C + 3 print layout-free
  // hashes of the cross-step state at each step's start and end (DbgSums)
  int cln_dbgsum = -1;
  void DbgSums(const char *where);
  bool cln_fsf = false;         // face_surface
  bool cln_alg = false;         // advect_light = gas: E carried as the gas is (AdvectLight),
  int cln_edep = 1;             //   the depth of E_k's ghosts (its slopes: 2)
  bool ray_groot = true;        // ray_gas_root
  bool cln_fdb = false;         // face_donor_both
  static constexpr bool cln_walk = false;   // (the side cells' walk: removed, ray_walk)
  bool cln_rslope = false;      // ray_slope
  bool cln_rfown = false;       // ray_face_own (FaceBracket: RayFace itself)
  int cln_rfmask = 7;          // ray_face_own_mask (bisect)
  // ray_fvc: the rays' extra emission over kP a T^4 at the old vector's T, per cell
  // (OldVector from fvc_dsb; RightHandSide's emission factor)
  DvceArray4D<Real> fvc_er;
  // ray_book: the light booked on its way (rays/sc_book.cpp); two shells' books (parity x
  // block, slot, k, j, direction), the light on the face between, the shells' gas
  // (with them the rest above 1 a known flux and the books' source at the faces' w)
  bool cln_book = false;
  bool cln_bkff = false;   // ray_book_face_f (read only when named, false)
  void ScBookSweep();
  // spherical polar: ray_book_local's shells, folds and sums (rays/sc_book_sph.cpp)
  ScBkSph *vgd_bks = nullptr;
  void ScBkShell(const int i, const int pl = -1);
  void ScBkLists();
  void ScBkFold(const int s, const int v0, const int v1, const int dep);
  void ScBkFoldPost(const int s, const int v0, const int v1, const int dep);
  void ScBkFoldEnd();
  int ScBkDepth(const int i);
  void ScBkClose(const bool inw, const int i, const bool post = false);
  void ScBkCloseEnd();
  DvceArray5D<Real> vgd_bkb;
  DvceArray4D<Real> vgd_bkf, vgd_bkc;
  bool cln_fin = false;         // face_in; _rst: the run that wrote the restart file;
  bool cln_bk_rst = false;      //   ray_book's: and its source (CLN_NBK)
  bool cln_fin_rst = false;     //   _ch: its channels per closure record (RstNq)
  int cln_fin_ch = 0;
  bool cln_bth = false;         // light falls on an x1 end (a bath, a beam): cln_s holds
  bool cln_bth_rst = false;     //   BathRows' slots; the file holds them; _ch: its channels
  int cln_bth_ch = 0;
  DvceArray4D<Real> cln_bcf;    // RaysNoBath's end faces (m,k,j,end), read by BathRows
  bool cln_nbon = false;        // in RaysNoBath; cln_nbe: the baths it leaves out (lines
  Real cln_nbe[2] = {0.0, 0.0};   // that move meanwhile take the light with them, TrkMove)
  // ray_book: the x1 ends' bath sums vgd_hin, which the books' close sets from the
  // sweep (ScBkCloseEnd) and the next step's first solve reads before any sweep: one
  // restart channel (cln_bkh_ch, the file's or this run's) and its held copy until the
  // rays' set is made (ScHalfSum)
  int cln_bkh_ch = 0;
  bool cln_bkh_rst = false;     // the file holds that channel (ray_book_hin_rst in it)
  DvceArray4D<Real> cln_bkhin_rst;
  Kokkos::View<int, DevMemSpace> cln_fin_n;   // cells the last RayFaceIn worked on
  void RayFaceIn();
  Real cln_raymin = 1.0e-3;     // closure_ray_min: centre of the rays' closure share
  // clean_ray_cut (RayCut): no rays below shell cln_rcut, the state's own in every build.
  // ray_cut_pad: the TD ray arrays hold that many shells below it (HrTdBase), re-made
  // when it leaves them or rises 2 pads above their base
  bool cln_rcut_on = false;
  int cln_rcut = -1;
  int vgd_tdb0_rst = -1;       // a restart file's (rad_vet.cpp)
  // the cut's lower bound known at setup (ScHeadCut; 0 none): the shells below it take
  // no part in the band's depth or the foot's tables; ray_cut_floor in a restart file
  int cln_rcut_lo = 0, cln_rcut_lo_rst = 0;
  bool cln_rcut_lw = false;    // (a cut held at the bound: said once)
  int cln_rcut_pad = 16;
  Real cln_rcut_thick = 20.0;  // ray_cut_thick: chi dr exempting a cell's R (0 off)
  Real cln_rcut_r = 0.003;
  Real cln_rcut_err = 0.0;     // ray_cut_err (0 off): the limit's rms error in K/J left in
                               // a shell
  // sp and cs, ray_foot = overlap: the mixed rows (direct and turned donors) take the
  // reader-surface entry moments, ScOvK::FootSurf, on a 4x finer ratio lattice
  ParameterInput *pin_rcut_ = nullptr;
  bool cln_k1ok = false;        // K1 = f(U^n) valid: also for BE steps
  void FaceDonor(const bool first, const bool lat = true);
  void WorstCell(const Real dnl, const Real dnl0);
  // clean_stag_xdonor: cross flux of the iterate as a donor-cell coefficient of its face
  bool cln_xd_on = false;
  bool cln_st7 = false;   // the operator's rows are 7-point (no cross factor, not cs)
  bool cln_fwq = false;   // RhsFaces left the pass's al, ar in CLF_QL (2)
  // 3 slots: qL >= 0, qR <= 0, the lagged explicit flux; CLF_XC: C(E_k), C's last change
  int cln_xqs = -1;
  int cln_lza = 0;          // clean_cs_lz_abs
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
  Real cln_ngnsw = 0.0;   // solves switched so far
  bool cln_opt = false;         // clean_stag_opac_update: opacities at the iterate's T
  static constexpr bool cln_extrap = true;   // closure_form = extrap1 (the only form)
  static constexpr Real cln_trtol = 1.0e-13;   // residual stop of the exchange root
  int cln_wo_nc = 0;            // the slots of cln_w.o (BindWorkVecs)
  static constexpr int cln_hmax = 16;   // most variables of one ghost exchange
  bool cln_bon = false;         // this solve takes it (Newton passes with a valid K1)
  Real cln_tolb = 0.0;          // its tolerance of the pass (kappa x time error)
  Real cln_bmax = 1.0e-7;       // newton_conv_max
  bool cln_phirk = false;       // phi_rows (key)
  bool cln_phir = false;        // the write-back's Phi = the rows' flux, al, ar, source of
                                // the last linear solve (CLF_QL) at its solution
  Real cln_acc = 0.0;           // newton_acc: relative error wanted of E and T (0: the
                                // changes over the rows' gross terms, newton_conv_max)
  bool cln_last = false;        // the pass may be the last (its linear solve to newton_acc)
  Real cln_rlin = 0.0;          // largest residual a linear solve left (its rows' norm)
  void NetChange(const int n);  // verbose >= 2: the pass's change of E over E itself
  DvceArray4D<Real> cln_ftl;   // sph: (m, dir, b, j) the rays' face vector a.e_b/area
  Real cln_ftw = -1.0;         // the column width it was made with
  void FaceTilt(const SolveArgs &x);
  Real TrkColumn() const;
  // (the gas-coupled passes < cln_optn remake opacities and face coefficients)
  bool PassCoefs() const {return cln_feedback;}
  bool cln_cearly = false;     // closure_early: stage 2's sweep after pass 0 where stage
  Real cln_ctr[2] = {-1.0, -1.0};   // 1's contraction (E, v; < 0: none) puts it settled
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
  int cln_mgnl = 2;             //   most coarse levels (solver_mg_levels)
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
  DvceArray5D<Real> cln_fvi;    // the sc rays' intensities (m, d, k, j, i)
  DvceArray2D<Real> cln_fvd;    // the swept directions (x, y, z, weight)
  int cln_fvn = 0;              // their number
  DvceArray5D<Real> cln_fh;     // the sc rays' face half-range sums (FaceHalf)
  DvceArray5D<Real> cln_gdgl;   // their ghost layers (RayFaceSums, scratch)
  // RayFaceSums' additive face terms (ray_book_lite): (m, 4 or 12, k, j, i), slots 0-3 the
  // low x1 face (in the r face fluxes' units: the face's sums, not per area), with 12
  // also 4-7 low x2, 8-11 low x3 (per unit area, as CLN_F2..), each E and 3 momentum in
  // the face basis; added once to the finished sums; unallocated: none (today's bits)
  DvceArray5D<Real> cln_fadd;
  DvceArray5D<Real> cln_v;      // closure fill, bracket, E < 0 flags (m,3,k,j,i)
  DvceArray5D<Real> cln_opb;    // opacities of the stage, kept during the closure build
  // closure_form = extrap1: ray moments (CLN_*, not normalised) at t^n (cln_mn) and of
  // the last stage-1 closure (cln_mc), with their times and validity
  // (5 bytes under Athena_VET_RAY_FLOAT; read as Real)
  HistArr5D cln_mn, cln_mc;
  HistArr5D cln_mo;   // the set before cln_mn (stage 1's line), then the spare
  // closure_line_limit: each cell's share (0 .. 1) of the line's step past a set, made
  // with the set (ClosureTrend): of cln_mc's (cln_lc), of cln_mn's (cln_ln); cln_lg:
  // cln_ln with ghosts, from stage 1 on (a face takes its two cells' smaller one), then
  // J of the line's two sets (LineShare)
  bool cln_llim = true;
  DvceArray4D<float> cln_lc, cln_ln;
  DvceArray5D<Real> cln_lg;
  Real cln_tp = 1.0e300;   // cln_mo's time where it is a set the trend may read
  void ClosureTrend();
  Real cln_tn = -1.0e300, cln_tm = -1.0e300;
  Real cln_to = 1.0e300;   // cln_mo's time, from stage 1's line on (1e300: no line)
  bool cln_have_n = false, cln_have_c = false;
  // ClosureRedo: the moments the first step's last attempt took, the redos so far (-2:
  // accepted, its HrTdAccept done)
  HistArr5D cln_redo_c;
  int cln_redo_n = 0;
  RayArr5D::HostMirror vgd_td0h;   // I^0, for the redos, and its layout (vgd_tdb0, _tdm,
  int vgd_td0b = 0;                //   _tdmh): the step's last sweep may re-make it
  DvceArray1D<int> vgd_td0m;
  std::vector<int> vgd_td0mh;
  // the last redo's closure and residual (RedoMix; freed after the first step), in host
  // memory, staged through the device one (m, slot) slab at a time (a kernel's 5-byte
  // writes to pinned host memory took 40-70 s per redo, H200); off the first step's peak
  HistArr5D::HostMirror cln_redo_o, cln_redo_r;
  Real RedoMix(const Real sc[]);
  int cln_redo_m = 1;        // closure_redo_min: redos made in any case
  bool cln_mgop = true;      // solver_mg_operator: the mg's mesh residual, all couplings
  bool cln_lrat = false;     // closure_line_ratio: J and the ratios to it (ClosureLine)
  Real cln_redo_w = 1.0;     // closure_redo_relax: a redo's closure moves this share
                             // of the way to the end state's (1: all of it)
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
  static constexpr int kLineHalvings = 8;   // the closure line's halvings: then hold
  bool cln_scope_said = false;  // (the scope that ran, printed once)
  // a rotating set: stage 1's line reaches across a set switch (an anchor in another
  // rotation block than the stage: the switch step and the next), so its O(1) set jump
  // is the first iterate's closure error; one closure pass leaves an O(1) part of it,
  // O(dt) per switch (first order in time): those stages re-sweep the
  // closure at passes 1..kRotClosPasses (ClosureExtrap sets cln_rotx)
  static constexpr int kRotClosPasses = 2;
  bool cln_rotx = false;
  int cln_neint = 0;            // cells of the write-back left with gas eint < 0
  int cln_nguard = 0;           // cells whose extrapolated moments fell back to t^n
  WorkVec cln_w;                 // work vectors (CLW_*)
  FaceVars cln_fc1, cln_fc2, cln_fc3;   // face variables (CLF_*)
  void LayerMatch(const FaceVars &f, const int n);   // rad_vet_update.cpp
  void LayerBook(const DvceArray5D<Real> &own);
  void LayerRowBook(const FaceVars &f);
  void LayerShare(const SolveArgs &x);   // rad_vet_update.cpp
  void LayerOperatorMatch(const int src, const int dst);   // rad_vet_solver.cpp
  bool cln_tej = false;         // thin_ej (WriteBack): a thin cell's E toward the rays' J, E += e^-(tau/tej_tau) (J - E)
  Real cln_tejt = 1.0;          // thin_ej_tau
  int cln_tejm = 0;             // thin_ej_mode: 0 reset (E only), 1 faces (excess to the neighbours), 2 gas (the cell's gas pays)
  DvceArray5D<Real> cln_fbs;    // (thin_ej_mode 1 scratch: the cells' out-going excess, with ghosts)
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
  // force_reference = clean with a rotating set (ROTFIX2): each set's own reference
  // force.  bg: the state the first reference was measured on (the start of its coupled
  // solve: the fluid's conserved variables, the radiation's E and F, MHD bcc), dt its
  // step, key the set whose reference cln_fref holds.  At a step of another set
  // (FrefSetsStep, the top of the cycle) FrefSetSolve takes the reference of the new set
  // on bg (the steady start and the first coupled solve, as at t = 0) and puts the whole
  // state back: a static well-balanced state stays balanced across set switches.
  // Restart channels FrefBgNch.  (Owned, not in the dt_retry checkpoint: written only at
  // the top of a cycle, before it.)
  struct FrefSets {
    DvceArray5D<Real> bg;
    Real dt = 0.0, key = -7.0;
    bool have = false;    // bg holds the background
    bool quiet = false;   // inside FrefSetSolve (SteadyStart prints nothing)
    int nsolve = 0, npass = 0;
    double wall = 0.0;
  };
  std::unique_ptr<FrefSets> cln_frs;
  void FrefSetsStep(Driver *pdrive);
  void FrefSetSolve(Driver *pdrive, const Real key);
  int FrefBgNch() const;
  // cubed sphere: face areas, centroid distances across the faces, normals and centroids
  DvceArray4D<Real> cln_ga[3], cln_gd[3];
  CsGeoArrays cln_gn;
  DvceArray3D<Real> cln_tg;   // spherical polar: SolveArgs::tg
  DvceArray2D<Real> cln_lidx;   // a layered mesh: SolveArgs::lidx
  // vet_gd_theta_seam_sym: SolveArgs' geometry with the theta-periodic seam's ghost rows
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

  // ---- the source (ln chi, ln S) of the rays (rays/sc_source.cpp)
  std::string vray_rat_keys;   // <mesh>/x2rat, x3rat != 1 named: VetRayInit refuses them
  int vray_icut = 0;           // first shell of the sweep (RayCut)
  int vray_iall = 0;           // the rays alone from this shell up (RayShares)
  DvceArray1D<Real> vray_shr;  // the rays' share of each shell of the mesh (RayShares)
  Real vray_ncall = 0.0, vray_nclamp = 0.0;
  // (m, 2 | 5, k, j, i): ln chi, ln S (ghosts exchanged); a moving gas: + beta
  DvceArray5D<Real> vray_cs;
  DvceArray5D<Real> vray_bf;   // (m, 3, k, j, i): the step's gas v/c (Cartesian)
  void VetRayBeta(const bool it = false);   // vray_bf of the state a build traces
  // a moving gas: the rays' Gamma (ScGam, ScLab; vray_cs, vgd_cs carry beta)
  bool ScDop() const {return cln_feedback && vray_bf.extent_int(0) > 0;}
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

  // ---- curved-mesh rays (rays/sc_sph_sweep.cpp): an SC sweep along globally fixed
  // (Cartesian) HEALPix directions; sp wedge / cubed sphere
  bool vgd_on = false;         // closure = sc on spherical polar, cubed sphere
  static constexpr int vgd_nside = 3;   // default HEALPix nside (12 nside^2 directions)
  int vgd_n = 0;
  int vgd_ls = 0;              // -n: the geodesic set vet_gd_geo = n (0: none)
  double vgd_zper = 0.5*M_PI;  // z-rotation period of the set (ScInit)
  int vgd_gl_nmu = 0;          // vet_gd_gl_nmu > 0: product set GL(nmu in n_z) x nphi
  int vgd_gl_nphi = 12;        // vet_gd_gl_nphi (C_nphi about z)
  bool vgd_gl_stag = true;     // vet_gd_gl_stagger: alternate rings half a step
  // ray_local (sp prototype, default off): directions fixed in each cell's own frame,
  // angular advection between them (rays/sc_local.hpp, rays/sc_loc_sweep.cpp);
  // the angular interpolation limited quadratic (ScLocGrid order 2)
  bool vgd_loc = false;
  static constexpr int vgd_loc_ord = 2;
  // ray_local_mu (read only when named): 0 semi-Lagrangian in alpha (ScLocGrid::At); 1
  // flux form: a ring's light from the foot's rings by the overlap of its mu cell, mapped
  // along the lines, in the measure |mu| dmu (r^2 F kept in vacuum); 2 the same with the
  // foot's light limited-linear in mu per cell.  vgd_loc_mt, m1 (shell, ring, foot ring)
  // the weights, vgd_loc_c the cells' centres (ScLocMuTable)
  int vgd_loc_mu = 0;
  bool vgd_loc_cons = false;   // ray_local_cons
  DvceArray3D<Real> vgd_loc_mt, vgd_loc_m1, vgd_loc_mtt;
  bool vgd_jlx_seen = true;   // (m1's limb rows: made with the inner face in the rays' sight)
  DvceArray2D<Real> vgd_loc_mfv;
  std::vector<double> vgd_loc_c = std::vector<double>(16, 0.0);
  std::vector<double> vgd_loc_e = std::vector<double>(17, 0.0);
  bool vgd_loc_jo = false;    // ray_local_jout: the rays' raw J, K, H into vet_cell (vet_vsc)
  bool vgd_loc_said = false;
  bool vgd_loc_tab = false;      // ray_local_table: the feet per (block, shell, theta row, d)
  DvceArray5D<Real> vgd_loct;    // (its table, made at the first sweep)
  // ray_local_ring (read only when named, false): vet_gd_band_ring for ray_local's sweeps
  // (ScSweepLoc, ScBkLocPasses): every shell compact, a shell lent a full-depth slot from
  // its kernel until the next shell has read it; what the outward pass reads of a shell's
  // band from the inward pass (its turned rays' own-shell reads) saved at its inward
  // release and restored at its outward lend, by the band positions marked once per cut
  // (ScLocRingMarks: the outward kernel's own reads, no values), record r = i (+ lv c1)
  bool vgd_loc_ring = false;
  // the raw global band's message width per list entry (ScGlobalBandInit's buffers,
  // ScCsHalo's chunks; the same on every rank): 16 values, ray_local every direction
  // (one exchange per shell, not one per 16 directions; the same values)
  int ScCsHaloRawCap() const {return vgd_raw ? (vgd_loc ? std::max(vgd_n, 2*8) : 2*8)
                                             : std::max(vgd_n, 2*8);}
  std::vector<DvceArray1D<int>> vgd_rlmk;   // (r): the marked band positions (Rec kind 1)
  std::vector<int> vgd_rlmk_key;            // (the cut of the marks)
  int64_t vgd_rlmk_n = 0;                   // (their total)
  void ScLocRingMarks();
  void ScLocSet(std::vector<double> &d) const;
  void ScSweepLoc();
  // several MeshBlocks along x1: the blocks of each x1 level, vgd_loc_lvm[vgd_loc_lvo[lv]
  // .. vgd_loc_lvo[lv + 1]) (ScSweepLoc; the shell kernel runs one level's blocks)
  DvceArray1D<int> vgd_loc_lvm;
  std::vector<int> vgd_loc_lvo;
  void ScLocShell(const bool inw, const int i, const int l, void *sout = nullptr,
                  const int lv = -1);
  // ray_jiang_lean (rays/sc_jlx.hpp, sc_jlx.cpp): the 126 local directions held at
  // their local index; the angular tables (ScJlxTables, once): per ring (1 - e_lo^2)/W_r
  // (amu); by the sign of cot theta (0: > 0) and direction sin(zeta)|sin psi_f|/dpsi (g)
  // and the upwind psi node (up, -1: none); per direction the next ring toward mu = -1's
  // overlapping psi cells (oi, ow; -1 unused).  Loss per length A_d = amu/r + g |cot|/r
  bool vgd_jlx = false;   // ray_jiang_lean: Jiang's ray on today's sweep (rays/sc_jlx.hpp)
  // the lean set (bits): 1 the mu map, 2 the gain at the nearest corner, 8 limb, 16 turn,
  // 32..128 walk, 256 wrap, 512 walk_sel, 4096 on by default (not named)
  int vgd_jlx_mu = 0;
  DvceArray2D<Real> vgd_jlx_cm;   // (its (i, ring) share leaving the ring, < 0: none)
  DvceArray1D<Real> vgd_jlx_amu;
  DvceArray2D<Real> vgd_jlx_g, vgd_jlx_ow;
  DvceArray2D<int> vgd_jlx_up, vgd_jlx_oi;
  // (the mu map's image rings r+1 .. r+3 (r+3: and beyond): their shares hk (row, ring,
  // k), and per direction each image ring's overlapping psi cells oq, wq (d, k, x; -1
  // unused))
  DvceArray3D<Real> vgd_jlx_hk, vgd_jlx_wq;
  DvceArray3D<int> vgd_jlx_oq;
  DvceArray1D<int> vgd_jlx_rg, vgd_jlx_mi;   // (d): ring, mirror (ScJlxTables)
  void ScJlxTables();
  // ray_book_local (read only when named, false; with ray_local and ray_book): the books
  // in the local frame (rays/sc_book_loc.inc; the passes rays/sc_book_loc_drv.inc)
  bool vgd_bkloc = false;
  // ray_book_local_jown (read only when named, false): the books' J (by labels) from each
  // line's pieces in its reader's own shell only
  bool vgd_bkjo = false;
  static constexpr int vgd_bklb = 4;   // (the book kernels: CUDA blocks of 256 per SM)
  DvceArray5D<Real> vgd_bkt5;   // (the unit pass's coverage, m, 2, k, j, i)
  Kokkos::View<int, DevMemSpace> vgd_bkwf;   // (walks that failed, this sweep)
  int vgd_bkvd0 = -1;            // (the unit pass by directions: its first)
  // the walk table: each shell's walks recorded once per set and cut (the pieces' ends
  // and sides), read back by the readers' walk kernel
  // (ray_book_vd's labels' rings: mu cells' edges, offsets; ScBkLDirs, sc_book_loc.hpp)
  Kokkos::Array<Real, 17> vgd_bkme;
  Kokkos::Array<int, 17> vgd_bkoff;
  std::vector<DvceArray1D<int>> vgd_bkto;
  std::vector<Kokkos::View<double*, DevMemSpace>> vgd_bktu;
  std::vector<Kokkos::View<int8_t*, DevMemSpace>> vgd_bktw;
  std::vector<Kokkos::View<int8_t*, DevMemSpace>> vgd_bktl;   // (ray_book_local_tlab)
  bool vgd_bktlab = false;   // ray_book_local_tlab
  int64_t vgd_bktn = 0;
  // the readers as a feet kernel and a walk kernel: their tables and buffer
  std::vector<ScBkLGeoT> vgd_bkgeo;
  DvceArray1D<Real> vgd_bkfa;
  DvceArray4D<Real> vgd_bkvdf;   // (ray_book_vd: 1/(W v_d) per m, shell, band row, d)
  void ScBkLocPasses(const bool unit);
  // several MeshBlocks along x1: the books' current level (-1: one level), its blocks'
  // count and a pass's last shell (sc_book_loc.inc), the books' x1 ghost shells' gas
  int vgd_bklv = -1;
  int BkLNmb() const;
  bool BkLLast(const bool inw, const int l) const;
  Real BkLAreaF(const int lv) const;
  void ScBkLocGhost(const bool inw, const bool unit);
  // several MeshBlocks along x1: the books a reader of level lv made in its x1 ghost
  // shell (G: nmb x band cells rows, BKS_N slots) into the x1 neighbour's boundary shell
  // (rays/sc_book_loc_x1.cpp); vgd_bkx1r its receive buffer
  void ScBkX1Fold(const bool inw, const int lv, const DvceArray2D<int64_t> &G,
                  const bool unit);
  DvceArray2D<int64_t> vgd_bkx1r;
  // the owners' volume factors at each block's x1 ghost shells, in place: B.vf(n1 | n1 +
  // 1, m, c) the block above's is | below's ie, vgd_bkvdf's i = ie + 1 | is - 1 the same
  void ScBkX1Vf();
  DvceArray2D<Real> vgd_bkx1vs, vgd_bkx1vr;
  bool ScBkX1VfMsg(const int L);   // (its messages; MPI builds)
  // 2:1 lateral layers (vgd_x1lay): the same across the interfaces, through LayerBV's
  // kCC exchange (a coarse cell its 4 children's books summed, a fine one its exact
  // integer quarter; the factors: a fine ghost its coarse cell's, a coarse one the mean)
  void ScBkX1FoldLay(const bool inw, const int lv, const DvceArray2D<int64_t> &G,
                     const bool unit);
  void ScBkX1VfLay();
  void ScBkLocBegin();
  void ScBkLocRead(const bool inw, const int i, const int l, const bool unit);
  void ScBkLocGive(const bool inw, const int i, const int l, const bool unit);
  void ScBkLocGiveSet(const bool inw, const int i, const int l, const bool unit, void *g);
  void ScBkLocLoad(const int i, const bool unit);
  void ScBkLocClose(const bool inw, const int i, const bool unit, const bool post);
  // the frame kind of ray_local: 0 off, 1 spherical polar (vgd_loc), 2 cubed sphere
  // (vgd_loc; each cell's (e_r, e_a, e_b), rays/sc_loc_cs.cpp), 3 Cartesian (the frame
  // is the global one: today's slab sweep with the GLL-ring set, vgd_loc stays false)
  int vgd_locf = 0;
  bool vgd_loc_glob = false;   // ray_local_frame = global (cs): the rings fixed globally
  bool vgd_bkl = false;      // ray_book_lat (ScBookLat)
  bool vgd_blite = false;    // ray_book_lite: rays and face sums from one line walk
  // dbg_fvc_wire (TEST only; rays/sc_fvc_wire.cpp): under ray_fvc the old path's outputs
  // are NaN where it would make them (RayFaceSums, FaceHalf, RayFaceIn, ClosureFromSc's
  // face slots left for RayFaceSums, the book-lite and r-face sweep sums), and the rows'
  // reads of the walk's books are counted: fvc_wcnt (device) 0 RayFace (E rows'
  // face sums), 1 FaceRayPi (F rows' momentum sums); fvc_wrh (host) 0 fvc_dsb, 1 fvc_xn
  // (cells read by OldVector); fvc_wbk the books' checksums after the walk (0 interior
  // faces, 1 a MeshBlock's high faces in its ghost slots), fvc_wbr at the rows
  bool fvc_wire = false;
  DvceArray1D<Real> fvc_wcnt;
  Real fvc_wrh[2] = {0.0, 0.0}, fvc_wbk[2] = {0.0, 0.0}, fvc_wbr[2] = {0.0, 0.0};
  int fvc_wnb = 0;   // (walk builds since the last report)
  void FvcWirePoisonSlots(const int s0, const int ns);   // cln_s slots s0 .. s0+ns-1
  void FvcWirePoisonBuild();   // the old sweeps' arrays, after each walk
  void FvcWireBooks(Real *sum);   // checksums of the walk's face slots in cln_s
  void FvcWireReport(const int stage);   // FVCWIRE line (rank 0), counts reset
  // ray_fvc (rays/sc_fvc_cart.cpp): the one exact-crossing walk, Cartesian slab
  bool vgd_fvc = false, fvc_on = false, fvc_cold = true;
  // ray_trk (rays/sc_trk.cpp): shared straight tracks on a sp wedge in place of the walk's
  // pass (sets vgd_fvc: the rows then read the booked face sums).  trk_set: core p strata,
  // azimuths, tangent p strata; trk_store: GB of light per batch of shells (no bit depends on it).  Of
  // the past the lines hold nothing: vgd_tds, vgd_tdp, vgd_tdo, trk_cur are numbers of the
  // MeshBlocks' cells (TrkNpast), which TrkLoad takes the time term from
  bool vgd_trk = false;
  bool trk_ntn = false;   // ray_trk_nt named in the deck
  int trk_set[5] = {16, 12, 0, 0, 1};   // [3], [4]: ray_trk_nta, ray_trk_lock
  // no ray_trk_nt named: the tangent lines follow from the mesh and the angle between the
  // lines a cell sees near its horizon (TrkSetup)
  bool trk_angn = false;  // ray_trk_ang named in the deck
  bool trk_ncn = false;   // ray_trk_nc or _npsi named
  Real trk_ang = 2.0*M_PI/192.0;
  Real trk_store = 3.0;
  // ray_trk_old: 0 static lines, the time derivative in the E row alone
  int trk_old = 3;
  bool trk_fl = false;       // ray_trk_sf: the faces take the same S as the lines (CLN_NSF);
                             //   TEST env TRK_FL = 0: the cells' half ranges
  bool cln_ffon = false;     // TEST env TRK_FF = 1: SolveArgs::sff
  bool cln_ffdon = false;    // TEST env TRK_FF = 2: + SolveArgs::sfd
  bool cln_ffrad = false;    //   = 3, 4: as 1, 2 at x1 faces alone (SolveArgs::sfr)
  bool cln_ffhave = false;   //   (cln_ffd is of a sweep)
  DvceArray5D<Real> cln_ffd;   // (FaceHold: the lines' face sum less the face law's, by face)
  void FaceHold();
  bool cln_fqon = false;     // TEST env TRK_EQ = 1: SolveArgs::sfq
  bool cln_kdon = false;     // TEST env TRK_KD = 1: the solver's depths by VetKirch
  bool trk_ld = false;       // TEST env TRK_LD = 1 (with ray_trk_sf): the lines' depths too
  DvceArray5D<Real> cln_kd;  //   (KirchFaces: over t_L + t_R, by face)
  void KirchFaces();
  DvceArray5D<Real> KirchShare();   // (n, w of VetRhoShare a cell: the same file)
  static int KirchPhi() {   // TEST env FZ_KPH (matter/rad_vet_kirch.hpp; 0: rho held in each half)
    const char *c = std::getenv("FZ_KPH");
    return (c == nullptr) ? 0 : std::atoi(c);
  }
  void SourceSlope(DvceArray5D<Real> fz);
  int cln_sf_ch = 0;         // a closure record's channels of CLN_NSF (cln_sf_rst: the
  bool cln_sf_rst = false;   //   file's)
  bool trk_sf = false;       // TEST ray_trk_sf: with ray_trk_wall, S at a face from the light there
  DvceArray5D<Real> trk_fz;  // (13 numbers a cell: sc_trk_face.cpp)
  DvceArray5D<Real> trk_fr[2];   // r after the last two sweeps, of times 0 < 1; 2: the
  Real trk_frt[3] = {-1.0e300, -1.0e300, -1.0e300};   // sweep being made
  void TrkFaceLine();
  Real TrkFaceLight();
  void TrkFaceRise(TrkData &D);
  bool trk_wall = false;     // ray_trk_wall: S between the cells' shared values (TrkNodes)
  // a cell's numbers a past state: chi, S, v/c, the digits chi and S as stored leave out;
  // ray_trk_sf: E, what it leaves out, dS/dE
  int TrkNpast() const {return trk_sf ? 10 : 7;}
  // a second-order build (vgd_tds: x, vgd_tdp: I^n): old light trk_b[0] x + trk_b[1] I^n
  bool trk_s2 = false;
  Real trk_b[2] = {1.0, 0.0};
  std::shared_ptr<TrkData> trk;
  bool trk_shell = true;   // ray_trk_shell: the shell-mean light told exactly
  RayArr5D trk_cur;
  int trk_leaves = 8;     // runs of lines tallied alone: the most ranks (rays/sc_trk.hpp)
  // ray_trk_merge (rays/sc_trk.hpp, TrkRungs): lines merged on their way out above the
  // photosphere, from the mesh's shell trk_rung on (-1: nowhere, -2: not known yet, the
  // first lines wait for the first build's opacity; in the restart file)
  bool trk_merge = false;
  int trk_rung = -2;
  int trk_rungl = -2;     // (a restart: that of the file's lines, on which its lag lies)
  int trk_i0 = -1;        // the lines' first shell (also in a repeated step's copy)
  int trk_i00 = -1, trk_low = -1;   // that of the run's first lines; the lowest one the
                          // first step's tries needed (TrkLower; in no copy)
  int trk_own = 0;         // ray_trk_own: shells below this one have tangents of their own
  // the lines know the photosphere's rung: to merge above it, or for own tangents below
  bool TrkPhoto() const {return vgd_slab != 1 && (trk_merge || trk_own < 0);}   // (a box: no
                                                            // tangents, no ladder of radii)
  bool trk_thin = true;   // ray_trk_thin: fewer azimuths well below the rungs (trk::Rungs)
  ParameterInput *pin_trk_ = nullptr;
  std::vector<int> trk_faces;   // the rungs, on whole mesh's shells
  void TrkRungMove();
  void TrkRungStart(const std::vector<Real> &rf);
  void TrkRungSet(const int k);
  bool trk_put = false;   // (TrkLoad: this build's cells are kept)
  std::vector<RayArr5D> trk_free;
  RayArr5D TrkMake(const char *n) const;
  void TrkSetup(int i0 = -1);
  int TrkBase() const;
  void TrkMove(const int i0);
  bool TrkLagNew();   // (false: no second state to make it from)
  int trk_nnew[2] = {0, 0};   // (new lines whose old light was made anew; lost)
  void TrkTurns(TrkData &D, const bool dop, const bool td);
  // the light's lag behind the static one at the lines' points (TrkPts), with each state of
  // the cells; the stretches ray_trk_hold c dt long (0: every crossing)
  Real trk_hold = 1.0, trk_holdr = 0.25;   // (and at most ray_trk_hold_r r)
  // (rows: those of the stretches that reach above the ray cut it was made with, TrkPts::up)
  struct TrkLagOf {RayArr5D first; DvceArray1D<float> second; int cut, m;};
  std::vector<TrkLagOf> trk_lags;
  DvceArray1D<float> TrkLag(const RayArr5D &x, const bool make);
  // rays_td_old = host: a second-order build writes its lag over that of I^{n-1}, which it
  // alone reads: two lags on the device, not three.  A step tried again takes I^{n-1}'s from
  // its copy in pinned host memory, made a step before, when it was I^n's: sent behind that
  // build's batches (TrkLagSend).  trk_lagm: the copies, by the time of their light
  struct TrkLagHost {
    Kokkos::View<float*, LayoutWrapper, Kokkos::SharedHostPinnedSpace> v;
    size_t n = 0;
    Real t = 0.0;
    int cut = 0, m = 0;
    bool ok = false;
  };
  TrkLagHost trk_lagm[2];
  bool trk_lagh = false;
  void TrkLagDrop() {   // (they are of other lines, points or light now)
    hostpump::late.Finish();
    trk_lagm[0].ok = trk_lagm[1].ok = false;
  }
  TrkLagHost *TrkLagSlot(const Real t, const bool make);
  void TrkLagBack();
  DvceArray1D<float> TrkLagOver();
  size_t TrkLagSend(const DvceArray1D<float> &e);
  int TrkHoldNow() const;
  void TrkHoldTo(const int m);
  void TrkThin();   // (an accepted step: fewer points for a longer step)
  // in the restart file, behind all records (its name, where, a file a rank)
  std::string trk_rstf;
  IOWrapperSizeT trk_rsta = 0;
  bool trk_rst1 = false;
  void TrkLagWrite(IOWrapper &f, const IOWrapperSizeT at, const bool one);
  void TrkLagRead();
  // I^0's lines (first shell), cut, first rung, points and lag, for the first step's redos
  int trk_0[4] = {0, 0, -1, 0};
  HostArray1D<float> trk_0l;
  void TrkRedo(const bool save);
  bool TrkLower();
  void TrkLeaves(TrkData &D, const Real top, const std::function<void(int)> &walk,
                 const bool sides = true);
  void TrkLayOwn(const int ib, const DvceArray1D<Real> &own);
  void TrkLayBook(const DvceArray1D<Real> &own, const DvceArray4D<Real> &raw);
  void TrkHin();
  // the tallies and a batch's light, a build's alone, over the solver's scratch
  bool trk_inb = false;            // (a build is on: that scratch is dead)
  int64_t TrkScratchNeed() const;
  void TrkScratch();
  void TrkScratchDrop();
  void TrkSpent(const DvceArray1D<Real> &a);
  // (o: not the present cells but a state x held of them, its rates q (x - y)/x)
  struct TrkPast {RayArr5D x, y; Real q;};
  void TrkLoad(const TrkPast *o = nullptr);
  void TrkPass();
  template <int G, bool DOP, bool TD, bool RUNG>
  void TrkWalk(TrkData &D, const int ib, const bool first);
  void TrkWalkOn(TrkData &D, const bool dop, const bool td, const int ib, const bool first);
  void TrkBookOn(TrkData &D, const int ib, const Real top, const int lv,
                 const bool sides);
  template <int G> void TrkWalkAs(TrkData &D, const bool dop, const bool td, const int ib,
                 const bool first);
  template <int G> void TrkBook(TrkData &D, const int ib, const Real top, const int lv,
                                const bool sides);
  void TrkClosure();
  void TrkTdInit();
  // static lines: the light's change while it crosses its path, against the lines' error
  void TrkDelay();
  bool trk_dl = false;             // (above it at the last step)
  void TrkRstLoad(const RayArr5D &x, const int q);
  void TrkTdCopy();
  void TrkTdSpare();
  void TrkTdPoison();
  void TrkTdVec(const bool bdf, const Real b0, const Real b1);
  int fvc_t[3] = {1, 1, 1}, fvc_nt[3] = {1, 1, 1}, fvc_ntile = 1, fvc_tf = 1;
  int fvc_par = 0, fvc_maxo = 0, fvc_nlev = 0;
  bool fvc_nwp = false, fvc_psol = false;   // pass writes no planes; planes solved once
  int fvc_pib = 0;   // passes made in this build (vgd_i valid after one: mem_arena)
  int fvc_dbg = 0, fvc_np = 1;   // ray_fvc_dbg (1 no face slopes, 2 constant S), ray_fvc_npass
  Real fvc_alpha = -1.0e300;
  // ray_fvc_wave (default 1): the wave sweep runs each octant of every tile in the global
  // upwind order of its tile (launch per level: exact in one pass but for periodic wraps);
  // 1 on the cold start and every build of its step, 2 every build, 0 off (lagged planes)
  int fvc_wv = 1, fvc_cyc0 = -1, fvc_ng[3] = {1, 1, 1};
  bool fvc_wave = false, fvc_per = false, fvc_trk = false;   // (periodic wraps; tracking)
  DvceArray1D<Real> fvc_chg;          // (0): the pass's largest plane change (fvc_trk)
  DvceArray2D<int> fvc_gt;            // (m, a): the block's first global tile
  Kokkos::View<RayReal*, DevMemSpace> fvc_fr;   // tile exit planes (ring: team scratch)
  FvcFrMap fvc_frm;                   // (m, T) -> fvc_fr's slot (ScFvcFrLayout)
  std::vector<int> fvc_frr;           // the host's r0 per block (empty: no layout)
  Real fvc_frdm = 0.0;                // the largest |plane| of the rows not stored (frmax)
  DvceArray1D<int> fvc_od, fvc_oo;    // directions by octant, octant starts
  DvceArray1D<int> fvc_odi;           // d -> its place in its octant's list
  // ray_fvc on spherical polar (rays/sc_fvc_sp.cpp): fvc_geo 1; the global theta row of
  // each block's first row (fvc_gj), the global rows, the wrap table (-1: none); the
  // reader-applied composite remap tables (FvcRemapTab layout, 2 matrices per table:
  // 0 s -> t, 1 t -> s): main (same octant, in-pass) and cross-octant (lagged) entries
  int fvc_geo = 0, fvc_nx2g = 0, fvc_tw = -1;
  Real fvc_x2a = 0.0, fvc_dx2 = 0.0, fvc_dx3 = 0.0;
  DvceArray1D<int> fvc_gj, fvc_cmo, fvc_cms, fvc_cmxo, fvc_cmxs;
  // (per lateral factor class of a layered mesh, one class on a uniform mesh: each
  // block's class fvc_lcm(m); fvc_lci(3 c): rows, wrap table, table offset; fvc_lcr(2 c):
  // dtheta, dphi; the classes' tables concatenated in fvc_cm*, fvc_me, fvc_cq)
  DvceArray1D<int> fvc_lcm, fvc_lci;
  DvceArray1D<Real> fvc_lcr;
  DvceArray1D<Real> fvc_cmw, fvc_cmxw, fvc_cq;   // fvc_cq: FvcRemapHost::cq's booking factors
  // the lagged lateral inflow's energy scaling (sp; FvcGeo*::kRho): fvc_me ((tab*2 + s)
  // *126 + e) the reader's lagged column measure of source e per table side; fvc_rn (m,
  // F - 2, k, j, i) a cell's exit energy N_F = sum_e m_e I_exit,e per lateral face F (the
  // last pass's; -1 none yet), in Real (32 B per cell; summed over the octants'
  // launches, a 5-byte PackReal rounded each add at 2^-32: uniform light's rho 1 +- 1e-10,
  // cs uniform_E 5e-10 > 1e-12, line-3h #4 h4e) and in the restart (FvcRst*); fvc_rf its
  // rho_F = N_F / sum_e m_e X_e of this pass's X, live only within one pass: over the
  // mem_arena's build scratch (fvc_rfo: its own View where the arena has no room). Not
  // one array: a reader takes rho during the pass while its upwind sums N over its octants
  DvceArray1D<Real> fvc_me;
  DvceArray5D<Real> fvc_rf, fvc_rfo, fvc_rn;
  // the pair cache of every geometry whose pairs repeat along a tile axis (sc_fvc_pass.inc,
  // G::kPcK: cart x1 only, sp x1 and theta): per team slot the pairs of the tile's
  // columns for the octant's directions, filled per tile and octant; in the mem_arena's
  // build scratch where it fits (MemArenaBuild), else fvc_pcown
  DvceArray1D<Real> fvc_pcown;
  void ScFvcSpSetup();
  void ScFvcOneSp();
  // ray_fvc on the cubed sphere (rays/sc_fvc_cs.cpp): fvc_geo 2; per block (panel, first
  // global j, k, the seam code of lateral faces 2..5), the seam rows' index (FvcRemapCs
  // Seam layout), the seam combination buffer, np per panel edge
  DvceArray2D<int> fvc_cb;
  DvceArray1D<int> fvc_csi;
  DvceArray1D<int> fvc_csw;   // (rho, MeW) the reader's seam row block per (panel, face, t)
  DvceArray1D<Real> fvc_csb;
  int fvc_cnp = 0;
  void ScFvcCsSetup();
  void ScFvcOneCs();
  void ScFvcCsSeam();
  DvceArray2D<int> fvc_lv, fvc_nb;    // tile level cells (mirrored); block neighbours
  DvceArray1D<int> fvc_lo;            // level starts
  DvceArray1D<int> fvc_tcl;           // (m*ntile + T): the tile's colour, 0 .. fvc_ncol - 1
  int fvc_ncol = 2;
  // remote MeshBlock neighbours (rays/sc_fvc_halo.cpp): host tables of every block (the
  // neighbour gid / its face toward me per (m, f), each gid's first global tile and its
  // tiles' colours), one record r per (m, f) with a remote neighbour: fvc_nb(m,f) =
  // nmb + r; a record holds the neighbour's face cells (its layout): S, X^n (-1: none),
  // the memo fallback S/Gamma^4, the rays' cells, the exit planes, cs seam books (5), the
  // lagged inflow scaling rho of the face (1)
  std::vector<int> fvc_nbg, fvc_nbf, fvc_gtg, fvc_tclg;
  bool fvc_hon = false;
  // the restart file (kVetFvcRstMagic, io/rad_vet_restart.cpp): the planes, whether they
  // are solved and the cold start's cycle, so a restart neither re-seeds cold nor redoes
  // the cold start's wave step (bitwise the straight run); the file's slabs wait in
  // fvc_rst until ScFvcSetup allocates fvc_fr
  int64_t FvcRstBytes(int64_t *nbr) const;
  int FvcRstNslab(const int ncell) const;
  void FvcRstHdr(std::int32_t *h) const;
  void FvcRstPack(DvceArray5D<Real> &dst, const int nmb) const;
  void FvcRstStash(const DvceArray5D<Real> &src, const std::int32_t *h);
  bool FvcRstApply();
  int64_t FvcRstNdsb() const;   // (fvc_dsb's Reals per MeshBlock ahead of the planes)
  DvceArray5D<Real> fvc_rst;
  int64_t fvc_rst_nd = 0;   // (the file's fvc_dsb Reals per MeshBlock, FvcRstStash)
  bool fvc_rst_psol = false, fvc_rst_rn = false;
  int fvc_rst_cyc0 = -1;
  int fvc_nhr = 0;
  // (r, 0..6): m, f, the neighbour's face fs, its face cells Nr, received base, my face
  // cells Ns, send base
  DvceArray2D<int> fvc_hr;
  std::vector<int> fvc_hrh;           // its host copy (r*7 + c)
  // (a record's per-cell head: log S, chi L (the face S weight, sc_fvc_pass.inc))
  static constexpr int kFvcHh = 2;
  DvceArray1D<Real> fvc_hsb, fvc_hrb; // per record N (kFvcHh + 6 + 4 n): send / received
  std::vector<int> fvc_hrk, fvc_hps, fvc_hpr;   // ranks; send / receive order (tags)
  Kokkos::View<int64_t*, DevMemSpace> fvc_hks[2], fvc_hkr[2];   // per-launch keys
  std::vector<int64_t> fvc_hos[2], fvc_hor[2];   // (launch*nhr + r) offsets
  DvceArray1D<Real> fvc_hlb, fvc_hlr; // per-launch send / receive values
  int fvc_hnl[2] = {0, 0}, fvc_hnfm = 1;
  void FvcHaloSetup();
  void FvcHaloLists();
  void FvcHaloStart();
  void FvcHaloLaunch(const int mode, const int lam);
  void FvcHaloSeam();
  void FvcHaloRho();
  void FvcHaloMsg(const DvceArray1D<Real> &sb, const DvceArray1D<Real> &rb,
                  const std::vector<int64_t> &so, const std::vector<int64_t> &ro);
  int FvcHaloCell(const int f, const int ii, const int jj, const int kk) const;
  // the wave levels (sc_fvc_cart.cpp FvcWaveLevels): launch of (m*ntile + T)*8 + o, every
  // block's (gid*ntile + T)*8 + o for the halo lists; uniform: sum_a of the mirrored
  // global tile index (as before); layered: finest-tile units, x1 weighted
  DvceArray1D<int> fvc_wlt;
  std::vector<int> fvc_wltg;
  int fvc_nwl = 1;
  void FvcWaveLevels();
  // 2:1 lateral layer interfaces (rays/sc_fvc_layer.cpp): fvc_nb(m, x1 face) = -3; the
  // reader takes its interface inflow from fvc_lys (per receiving block side, in the
  // interface's coarse cells: a coarser receiver nx2 x nx3, a finer one its quarter; per
  // cell the directions that enter through that side, fvc_lyd's compact index), filled
  // at the pass start and after every launch from the senders' exit planes (memo: their
  // X^n): a coarser receiver the area mean of the 2 x 2 children, a finer one the coarse
  // value (ScX1Layer's rule); links = (fine block, its coarse neighbour), one transfer
  // each way, local copies or point-to-point messages
  bool fvc_lay = false;
  DvceArray1D<Real> fvc_lys, fvc_lysb, fvc_lyrb;   // staging; send / receive values
  DvceArray1D<int> fvc_lyo;    // (2 m + s): staging offset (-1: no interface), (+1) W
  DvceArray1D<int> fvc_lyd;    // (d): place among the directions of its x1 sense
  DvceArray1D<int> fvc_lydl;   // (s*n + h): direction of place h entering side s
  DvceArray2D<int> fvc_lyt;    // (e, 8): local sends: m, s, coarse?, qj, qk, recv side, off
  DvceArray2D<int> fvc_lyu;    // (e, 8): local receives: m, s, fine rcv?, qj, qk, src, off
  DvceArray2D<Real> fvc_lyw;   // (m, j): the block's x2 child weight (sp: d cos theta)
  int fvc_lynh[2] = {0, 0}, fvc_lyq = 0, fvc_lynt = 0, fvc_lynu = 0;
  std::vector<int> fvc_lyth, fvc_lyuh;   // host copies (8 per entry)
  std::vector<int> fvc_lyrk, fvc_lytg;   // (send e, recv e): peer rank (-1 local), tag
  void ScFvcLaySetup();
  void ScFvcLayXfer();
  // (m, k, j, i) interior cells, 0-based (k - ks, j - js, i - is), weights sum_d w_d = 1,
  // the latest pass: fvc_dsb = sum_d w_d chi_d (sbar_d - S_c,d) (the pieces' mean source less
  // the cell's own lab S, times the lab chi_d, for the E rows' explicit correction), fvc_xn = sum_d w_d X^n_d (the
  // memory the pieces used; S_c,d where no X^n is stored) -> since b58718: fvc_xn =
  // sum_d w_d (xbar_d - X^n_d), the pieces' memory mean (X^n + S's linear field) less X^n)
  DvceArray4D<Real> fvc_dsb, fvc_xn;
  // the ray cut (line-3y): the walk runs the tile rows from the cut's tile row up
  // (fvc_wcb(m): the block-local first walked shell, a tile multiple, <= 0 all, > nx1
  // none); the row below takes the diffusion limit ThickI on its exit planes
  // (ScFvcCutFill, as the closure's cells below the cut); faces below today's path
  DvceArray1D<int> fvc_wcb;
  std::vector<int> fvc_wcbh;
  bool fvc_cut = false, fvc_cutx1 = false;   // (x1: the walk's base on a block face)
  // the pass's live tiles per launch (wave level, colour; the cut's rows out): the list
  // fvc_lvt from fvc_lvo[launch], rebuilt when its key fvc_lvk changes; fvc_lvc the
  // launches' tile counters (the persistent teams take the next live tile)
  DvceArray1D<int> fvc_lvt, fvc_lvc;
  std::vector<int> fvc_lvo, fvc_lvk;
  void ScFvcCutSet();
  void ScFvcFrLayout(const std::vector<int> &r0);
  std::vector<int> ScFvcFrRows() const;
  void ScFvcCutFill();
  void ScFvcSetup();
  void ScFvcTables();
  void ScFvcPass();
  void ScFvcSeed(const DvceArray1D<int> &sel = DvceArray1D<int>(), bool dmax = false);
  void ScFvcOne();
  bool vgd_locset = false;   // ScBuildSet: the 126 GLL-ring set (vgd_loc or the slab's)
  // cs: the owner panel of every band position (m, k, j); with vgd_csr it gives the
  // cell's frame (ScLocCsFrame), from the owner cell alone (every rank alike)
  Kokkos::View<int ***, LayoutWrapper, DevMemSpace> vgd_lcp;
  void ScLocCsInit();
  void ScCsSweepLoc();
  void ScLocMuTable();
  void ScJlxLimbRows();
  // vet_gd_rotate_dt > 0: rotate in physical time, block b = floor((t + dt/2)/dt_rot);
  // steps land on block boundaries (RotAlignDt)
  Real vgd_rot_dt = 0.0;
  double vgd_rot_nalign = 0.0;   // steps shortened by RotAlignDt (diagnostic)
  Real vgd_alpha = -1.0;       // current z-angle (-1: tables not built)
  // vet_gd_rotate_axis = z | 3d: 3d sets are R_b n, R_b a 3-D rotation about a
  // quasi-random axis (ScRot3); vgd_alpha is then the block key, not an angle
  bool vgd_rot3 = false;
  void ScRot3(const Real key, double r[9]) const;
  std::vector<double> ScRotate(const Real alpha) const;
  void ScEs2Make();   // second stream (cs early send, sp interior with IPC)
  // early send (ScCsSweep): the shell's send cells first on a second high-priority
  // stream, exchanged while the shell kernel runs
  DevExeSpace vgd_es2;
  bool vgd_es2_made = false;
  DvceArray4D<int> vgd_est[2];     // per set (m, kb, jb, d): stamp of the early cells
  int vgd_esid = 0;                // stamp of the current early shell
  void RotAvgParse(ParameterInput *pin);
  // the ring history header of an old restart file (kVetRaRstMagic): skipped
  static constexpr int VET_RA_RST_NH = 11;   // int64 header entries
  void ScSweepPost();       // sweep, moments, ScPost
  std::vector<double> vgd_base;   // unrotated set (x, y, z, w)
  DvceArray2D<Real> vgd_dir;   // (d, 0..3): n_x, n_y, n_z, weight (sum 1)
  DvceArray4D<Real> vgd_hin;   // (m,k,j,0): the set's sum w mu over mu = n . e_1 > 0
                               // (1+c: its odd part, ScHalfSum)
  // (m, d, k, j, i) intensities as a ragged per-shell band: shell i keeps only the
  // lateral band it needs (depth wi(i) <= vgd_w), only on off-rank sides; one slab per
  // (m, i), d fastest, then k, then j. Out-of-slab accesses hit a dummy (oos, must be 0)
  struct ScRag {
    DvceArray1D<Real> d;
    Kokkos::View<int64_t**, DevMemSpace> off;  // (m, i): first element of slab (m, i)
    DvceArray1D<int> wi;                       // (i): band depth of shell i
    DvceArray2D<int> sb;                       // (m, 4): band on side k-, k+, j-, j+
    DvceArray1D<Real> oos;                     // (0): out-of-slab accesses
    int nmb = 0, n = 0, nx2 = 0, nx3 = 0, w = 0, c1 = 0;
    int64_t dummy = 0;
    Kokkos::View<int64_t**, DevMemSpace> offc;   // (m, i): compact slabs (band ring)
    // is (k, j) of shell i of block m stored? (band index space of depth w)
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
      return d(off(m,i) + v +
               static_cast<int64_t>(n)*(kk + static_cast<int64_t>(c3)*jj));
    }
    // the index of value 0 of band cell (k, j): value v is d(Cell + v), the element
    // operator() returns.  Out of the slab: counted as there (fatal, ScPost)
    KOKKOS_INLINE_FUNCTION
    int64_t Cell(const int m, const int k, const int j, const int i) const {
      const int wl = wi(i);
      const int bk0 = sb(m,0)*wl, bj0 = sb(m,2)*wl;
      const int c3 = nx3 + bk0 + sb(m,1)*wl, c2 = nx2 + bj0 + sb(m,3)*wl;
      const int kk = k - (w - bk0), jj = j - (w - bj0);
      if (kk < 0 || kk >= c3 || jj < 0 || jj >= c2) {
        Kokkos::atomic_add(&oos(0), 1.0);
        return off(m,i);
      }
      return off(m,i) + static_cast<int64_t>(n)*(kk + static_cast<int64_t>(c3)*jj);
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
  std::vector<int64_t> vgd_io;   // (m c1 + i): vgd_i's slab starts (host; the compact
                                 // slabs of a band ring), the last one's end at nmb c1
  void ScRagAlloc(ScRag &a);
  void ScPoisonBand(ScRag &a);   // dbg_poison: band slots and the out-of-slab slot
  // out-of-slab accesses of vgd_i summed over ranks (ScOosAll: at the end of the run;
  // every build: ScPost, fatal)
  Real vgd_oos_all = 0.0;
  Real ScOosAll();
  bool vgd_rag_said = false;
  // memory arena: the intensity arrays and the solve scratch dead across a ScBuild in
  // one allocation
  bool marena_on = false, marena_sealed = false;
  DvceArray1D<Real> marena;   // intensities, then (first checkpoint) solve scratch
  int64_t marena_sw = 0;      // Reals of the intensity arrays bound so far
  bool marena_bound = false;  // MemArenaBind done
  int64_t marena_hyd = 0;     // Reals of the hydro's fluxes at its start
  void MemArenaHydro();       // zeroes those (Hydro::Fluxes)
  bool marena_k2 = false;     // t2k2, t2pf2 in it (zeroed in stage 1's WriteBack)
  bool marena_k2live = false;   // they hold this step's K2: no sweep, no regrow
  void MemArenaBind(bool keep = false);   // the solver's and hydro's scratch over it
  void MemArenaOwn();         // own allocations for InitArrays' shapes left unbound
  // ScratchCarve: the carves' and the solver rows' shared region starts at marena_cv;
  // marena_cg: the Reals given out per group of carves never live together
  int64_t marena_cv = 0;
  std::array<int64_t, 5> marena_cg = {0, 0, 0, 0, 0};
  std::array<int64_t, 5> MemArenaCarves() const;   // the most Reals per group
  void *ScratchCarve(const std::string &k, std::size_t b);   // ScratchHook's provider
  bool MemArenaIn(const Real *p) const {
    return p >= marena.data() && p < marena.data() + marena.extent(0);
  }
  // build scratch of n Reals above the intensities (the binds and carves there are dead
  // across a build), nullptr where the arena has no room for it
  int64_t MemArenaBuildNeed() const;   // the build scratch's Reals (RayFaceSums)
  // the rays' sources vgd_cs, vray_cs and the ghost layers cln_gdgl, a build's alone,
  // above its scratch: MemArenaTail binds the sources (zeroed) as a build starts, the
  // layers' place is marena_gl (-1: own allocations)
  int64_t marena_gl = -1;
  int64_t MemArenaTailNeed() const;
  void MemArenaTail();
  Real *MemArenaBuild(const std::size_t n) const {
    return (marena_sw + static_cast<int64_t>(n) <= static_cast<int64_t>(marena.extent(0)))
           ? marena.data() + marena_sw : nullptr;
  }
  void MemArenaInit(ParameterInput *pin, int nmb, int niw, int n3, int n2, int n1);
  bool MemArenaRays(ScRag &a, int64_t n);
  void MemArenaGrow(int64_t need, bool keep = true);
  void MemArenaRemake(int64_t need);
  std::pair<const Real *, const Real *> MemArenaRange() const {
    return {marena.data(), marena.data() + marena.extent(0)};
  }
  void MemArenaRestored(const Real *lo, const Real *hi);
  void MemArenaSeal();
  void BindWorkVecs();   // cln_w.o, .s at the first solve (mem_arena)
  // vet_gd_band_ring: the ragged array keeps each shell's interior only and lends a shell
  // one of VGD_RING_K full-depth slabs while the sweep needs its band; only off(m, i) /
  // wi(i) switch, so every value read is the dense band's (bitwise)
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
  bool vgd_rg_lastx = false;          // the last halo used an exact list
  int vgd_rg_lastx_e = -1;
  std::vector<int64_t> vgd_rg_soff;   // (s nmb + m): slot offsets (host)
  std::vector<int> vgd_rg_wfull;      // (i): a shell's band depth when lent a slot
  std::vector<int> vgd_rg_state;      // (i): -1 compact, else slot
  std::vector<int> vgd_rg_sown;       // (s): shell holding slot s, -1 free
  std::vector<int64_t> vgd_rg_so, vgd_rg_sn;   // (i): save store offset, count/array
  std::vector<int> vgd_rg_sk;         // (i): save kind: 1 exact list, 2 dense band, 3 raw,
                                      // 4 ray_local_ring's marks vgd_rlmk[i]
  std::vector<int> vgd_rg_se;         // (i): exact list record (3: the raw key)
  std::vector<int> vgd_rg_lv;         // (i): x1 level swept in the slot (-1: one level)
  std::vector<int> vgd_rg_hd;         // (i): ray_local_ring, the first of the 63 directions
                                      // the pass wrote (the release copies only those
                                      // back); -1 all
  // vgd_raw: band positions each raw exchange writes, keyed as vgd_gbcf (ScRawRec)
  std::map<int, DvceArray1D<int>> vgd_gbrec;
  int ScRawKey(const int i, const bool inw, const int ws) const;
  DvceArray1D<int> ScRawRec(const int key);
  int64_t vgd_rg_stop = 0;            // store fill this sweep
  // saved inward band values (main, then twin); HIP: managed memory, since a freshly
  // grown device allocation could later read stale contents on MI300A with several
  // processes per APU
#if defined(KOKKOS_ENABLE_HIP)
  Kokkos::View<Real *, LayoutWrapper, Kokkos::HIPManagedSpace> vgd_rg_store;
#else
  DvceArray1D<Real> vgd_rg_store;
#endif
  Kokkos::View<int64_t**, DevMemSpace> vgd_rg_dsoff;   // (s, m)
  std::vector<ScRingOp> vgd_rg_pend;
  // queued ring ops of shell i: its inward band saved to record r (save), then its slab
  // released; a slab lent (acquire), its interior copied in, its band restored
  void ScRingRelease(const int i, const bool save, const int r = -1) {
    ScRingOp o;
    o.i = i;
    if (save) {o.kind = 1; o.r = r; vgd_rg_pend.push_back(o);}
    o.kind = 2;
    o.r = -1;
    vgd_rg_pend.push_back(o);
  }
  void ScRingAcquire(const int i, const int r, const bool copyin, const bool restore) {
    ScRingOp o;
    o.kind = 3;
    o.i = i;
    o.r = r;
    o.copyin = copyin;
    o.restore = restore;
    vgd_rg_pend.push_back(o);
  }
  Real vgd_rg_nk = 0.0, vgd_rg_ndense = 0.0;
  void ScRingFlush();
  void ScRingSweepBegin();
  void ScRingSweepEnd();
  int ScRingFreeSlot(const int avoid) const;
  Kokkos::View<int ***, LayoutWrapper, DevMemSpace> vgd_wall;    // (m, k, j)
  bool vgd_nowall = false;   // no band cell's wall changes a read (ScTables)
  // direction indices: int16_t, vgd_n <= 32767 (ScInit)
  Kokkos::View<int16_t ****, LayoutWrapper, DevMemSpace> vgd_map;    // (m, k, j, d)
  DvceArray4D<Real> vgd_mr;    // (m, k, j, d): n . r_hat of the value stored there (cs)
  //! \struct ScMrTab
  //! \brief sph: vgd_mr as its pass over the band (0: inward, ScInward;
  //! 1: outward) and its value on the active cells (a: k, j less the band)
  struct ScMrTab {
    Kokkos::View<int8_t ****, LayoutWrapper, DevMemSpace> c;
    DvceArray4D<Real> a;
    int w = 0;
  };
  ScMrTab vgd_mrt;
  void ScMrUp(ScMrTab &t, const DevExeSpace &ex);   // from the host table (sc_tables.cpp)
  bool vgd_wint = false;   // wall ghosts from several directions (off cs)
  bool vgd_wfx = true;     // vet_gd_wall_flux: their weights keep the wall's light
  void ScWallFlux(const std::vector<double> &d, const std::vector<char> &inx,
                  const int nthr);   // (ScTabCompute)
  // vet_gd_wall_sym (needs _wall_interp): the set turned so a mirror plane is the wedge
  // mid-plane, phi-wall ghosts linear in azimuth on their ring (ScMirPick)
  bool vgd_wsym = false;
  bool vgd_wsx = false;       // and its phi wall map inexact: both-frame seam faces
  Real vgd_wsw = 0.0;         // phi period W
  DvceArray1D<int> vgd_mir;   // (n): mirror image of each direction
  bool vgd_wst = false;   // vet_gd_theta_seam_sym: theta seam faces in both frames
  // (the seam's mirrored ghost geometry, SeamImage, that vet_gd_theta_seam_sym brings: kept
  // when a ray frame (ray_jiang_lean, ray_local) turns vgd_wst's face-sum part off)
  bool vgd_wsg = false;
  DvceArray1D<int> vgd_mirz;  // (n): the equatorial mirror image of each direction
  ScLG vgd_lg;   // the sweep geometry from the global index
  // (m, k, j, d, t) stored for the wall band cells only (ScWallUp): v(sl(m, k, j),
  // nt d + t); every other cell reads slot 0 (zeros)
  template <class T> struct ScWallTab {
    Kokkos::View<T **, LayoutWrapper, DevMemSpace> v;
    DvceArray3D<int> sl;
    int nt = 3;   // donors per direction (ScTabAlloc)
    KOKKOS_INLINE_FUNCTION
    T &operator()(const int m, const int k, const int j, const int d,
                  const int t) const {
      return v(sl(m,k,j), nt*d + t);
    }
  };
  ScWallTab<int16_t> vgd_m3;
  ScWallTab<Real> vgd_w3;
  // the light that leaves by a wall whose image turns the directions comes back in full:
  // a ghost's outward directions take s times its table's sums, s of the image cell's own
  // light once its shell is swept (inward directions are read before the outward ones are
  // known: no factor).  s = a1.I/a2.I: a1 the wall's light less what the inward readers
  // take, a2 what the outward ones take.  Uniform light: s = 1 (the set is turned to the
  // wedge's middle, vgd_wsym: the two walls' half ranges are then alike)
  struct ScWallFac {
    bool on = false;        // some wall of the mesh turns the directions (every rank)
    bool ph = false;        // the phi walls do (a corner beyond two such: no factor)
    int n = 0;
    // (m, k, j, side) of an own cell (k, j from 0; the wall its light leaves by: theta
    // low, high, phi low, high): its row in a, 0 none
    DvceArray4D<int> sl;
    DvceArray3D<int> gs;    // (m, k, j) of a band cell: the side it reads, -1: no factor
    Kokkos::View<Real ***, LayoutWrapper, DevMemSpace> a;   // (row, 2, n)
    //! s of the cell with row c of a, r[d] its intensities
    template <class Row> KOKKOS_INLINE_FUNCTION
    Real Scale(const int c, const Row &r) const {
      Real x = 0.0, y = 0.0;
      for (int d = 0; d < n; ++d) {
        x += a(c,0,d)*r[d];
        y += a(c,1,d)*r[d];
      }
      return (y > 0.0) ? fmax(x, 0.0)/y : 1.0;
    }
  };
  ScWallFac vgd_wf;
  // s of the shell swept last (ScWallScale, before its outward exchange) by the row of
  // its cell, [0] = 1: values sent across such a wall go scaled, readers of a block on
  // this rank scale their sums
  DvceArray1D<Real> vgd_wss;
  DvceArray2D<int> vgd_wsc;    // (row, 0..2): m, k, j of its own cell in the band
  struct ScWallS {
    bool on = false;
    int wb = 0;
    DvceArray1D<Real> s;
    DvceArray4D<int> sl;
    DvceArray3D<int> gs;
    Kokkos::View<int8_t ****, LayoutWrapper, DevMemSpace> br;   // (ScMrTab::c)
    //! the factor of direction d of band cell (kk, jj) of block m, whose image is cell
    //! (k, j) of block b on this rank
    KOKKOS_INLINE_FUNCTION
    Real operator()(const int m, const int kk, const int jj, const int d, const int b,
                    const int k, const int j) const {
      const int q = gs(m,kk,jj);
      return (q >= 0 && br(m,kk,jj,d) != 0) ? s(sl(b,k - wb,j - wb,q)) : 1.0;
    }
    //! the row of direction d of own cell (k, j) of block m for a reader across the low
    //! (-1) or high (1) theta wall t, phi wall p (0: not across); ph: phi walls turn too
    KOKKOS_INLINE_FUNCTION
    int Row(const int m, const int k, const int j, const int d, const int t, const int p,
            const bool ph) const {
      if ((t == 0 && (p == 0 || !ph)) || (t != 0 && p != 0 && ph) ||
          br(m,k,j,d) == 0) {
        return 0;
      }
      return sl(m,k - wb,j - wb,(t != 0) ? (t > 0 ? 1 : 0) : (p > 0 ? 3 : 2));
    }
  };
  ScWallS ScWallSc() const {
    ScWallS w;
    w.on = vgd_wf.on && vgd_wf.sl.is_allocated();
    w.wb = vgd_w;
    w.s = vgd_wss;
    w.sl = vgd_wf.sl;
    w.gs = vgd_wf.gs;
    w.br = vgd_mrt.c;
    return w;
  }
  void ScWallScale(const int i);
  DvceArray2D<int> vgd_gbsw;   // (raw band's send entry, 0..1): the walls t, p it crosses
  DvceArray3D<int> vgd_wsl;    // (m, k, j): slot of a wall cell (ScWallUp), else 0
  DvceArray3D<int> vgd_wslw;   // w3's: fixed rays, an all-exact wall cell reads row 0
  DvceArray1D<int> vgd_wsl_l;   // (slot - 1): the wall cell's (m c3 + k) c2 + j
  void ScWallUp(ScWallTab<int16_t> &m3, ScWallTab<Real> &w3, const DevExeSpace &ex,
                const bool sync);
  // vet_gd_theta_wall = mirror: specular theta walls; a ghost at depth g reads the
  // interior row across the wall, direction n.theta -> -n.theta (vgd_wall = 2, ScThMirCs)
  bool vgd_thmir = false;
  bool cln_scmem = false;      // reflecting top: its mirror reads cln_top
  // the last top shell: slot s, direction d at (s*nt + d/n1, i = d%n1), nt = ceil(n/n1)
  DvceArray5D<Real> cln_top;
  void ScTopCopy();
  void ScThMirCs(DvceArray5D<Real> &a, const int i0, const int i1);
  // vet_gd_theta_wall = vacuum: I = 0 entering; ScVacCs: any vacuum wall (slab too)
  bool vgd_thvac = false;
  void ScVacCs(DvceArray5D<Real> &a, const int i0, const int i1);
  // exact per-shell lateral halo: vgd_i and vgd_cs carry a ghost band of vgd_w cells,
  // filled shell by shell from the 8 lateral neighbours
  int vgd_w = 0;
  // wedge: band of any depth keyed on the global cell (ScGlobalBandInit); on-rank owners
  // read directly (vgd_own), remote ones from the band, wall map applied at the read
  bool vgd_raw = false;
  DvceArray4D<int> vgd_own;   // (m, band k, band j, 3): owner's index (-1 remote), k, j
  // (m, 2 | 5, k, j, i): ln chi, ln S (+ beta, global Cartesian) with the vgd_w band
  DvceArray5D<Real> vgd_cs;
  DvceArray1D<int> vgd_hloc;   // (8 nmb): local index of the slot's neighbour, -1 remote
  std::vector<int> vgd_hrank, vgd_hlid;   // (8 nmb): remote neighbour's rank, lid
  // flat message buffers, one piece per remote (block, slot), in the receiver's order;
  // offsets (ws, 8 m + o) per band depth in units of nv*ni, -1 on-rank
  DvceArray1D<Real> vgd_sbuf, vgd_rbuf;
  DvceArray2D<int> vgd_soff, vgd_roff;
  std::vector<int> vgd_prk;                  // partner ranks
  std::vector<std::vector<int>> vgd_pdsp, vgd_pscnt, vgd_prdsp, vgd_prcnt;   // (ws, p)
  int vgd_maxcnt = 0;
  bool vgd_hmpi = false;
  Real vgd_thalo = 0.0, vgd_tmpi = 0.0, vgd_ttab = 0.0;
  // halo diagnostics (rank 0; clamps all ranks)
  Real vgd_tpost = 0.0, vgd_nexch = 0.0, vgd_nbyte = 0.0, vgd_nclamp_all = 0.0;
  void ScHaloInit();
  // cubed-sphere rays (rays/sc_cs_sweep.cpp): a block's band is its panel's index space
  // with the neighbour panels' strips unfolded at the edges, filled per shell by exact
  // keyed copies; upwind points found in Cartesian, bilinear reads (barycentric at a
  // cube vertex)
  bool vgd_csg = false;               // rays on the cubed sphere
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
  // message buffers in pinned host memory: MPI never sees a GPU pointer here
  Kokkos::View<Real*, Kokkos::SharedHostPinnedSpace> vgd_cssb, vgd_csrb;
  int vgd_csnloc = 0, vgd_csnsnd = 0, vgd_csnrcv = 0;
  void ScCsInit();
  void ScCsSource();
  void ScCsSweep();
  void ScCsTab(const std::vector<double> &d);   // into vgd_tabh (walls off, mr)
  template <class V>
  void ScCsHalo(V &a, const int nv, const int i0, const int i1, const bool loc,
                const int ws = -1);
  // several x1 levels and the ray cut: the source band of the swept levels' blocks only,
  // vgd_csgate[x1 level] (empty: all); ScCsGate: the kept entries of ScCsHalo's lists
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
  // vet_gd_halo_compact > 0 on cs: exact lists of the (remote band cell, direction)
  // values the sweep reads (ScCsCompact replays the upwind stencils into read masks);
  // every remote read is checked against the mask: fatal on a miss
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
  int64_t vgd_csper = 0;   // vet_gd_cs_list_pad: read-mask stride per receive entry
  // list-build sub-timers (rank 0): mask kernel, download + check, mark exchange, host
  // lists, upload
  double vgd_cstb_k = 0.0, vgd_cstb_d = 0.0, vgd_cstb_m = 0.0, vgd_cstb_h = 0.0,
         vgd_cstb_u = 0.0;
  // host buffers of the read-mask exchange: own marks (sent), the receivers' (received)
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
  DvceArray1D<int> vgd_cslst;               // per-pass branch lists
  // vet_gd_halo_compact = 0 (off), 1 (pass branch), 2 (+ ray reach): compact messages
  int vgd_hcomp = 0;
  bool vgd_capped = false;
  Real vgd_nclamp_seen = 0.0;
  bool vgd_hinw = true;
  int vgd_nb2 = 1, vgd_nb3 = 1;
  // several MeshBlocks along x1: the levels swept in turn
  int vgd_nb1 = 1;
  std::vector<int> vgd_x1nb, vgd_x1lv;   // (2 m + 0/1): gid below / above, -1 none; lx1
  DvceArray1D<int> vgd_x1f;   // (m): 1 innermost, 2 outermost, 4 reflecting top, + 8 lx1
  DvceArray1D<int> vgd_x1mo;  // blocks by level (the shell list order)
  DvceArray2D<int> vgd_x1sl;  // (up, m): the on-rank block ScX1Pass hands to m, -1 none
  bool vgd_x1lay = false;     // a layered mesh with 1:2 x1 interfaces (ScX1Layer)
  DvceArray5D<Real> vgd_x1lay_t;   // ScX1Layer's records (grown to the widest nv)
  DvceArray1D<int> vgd_x1fi;  // (m): 1 / 2 its inner / outer side the finer of one
  std::vector<int> vgd_shlv[2];   // (level): first code of the level in vgd_shl[pass]
  DvceArray2D<Real> vgd_x1b, vgd_x1r;    // (m, v): one shell to / from the x1 neighbour
  void ScX1Hand(const bool up, const int ch = -1);
  void ScCutSet();
  void ScX1Pass(const bool up, const int nv = 0, const bool sums = false,
                const int ch = -1);
  void ScX1Layer(const bool up, const int nv, const bool sums, const bool col = false,
                 const int ch = -1);
  DvceArray4D<int> vgd_rmap;   // (m, k, j, d): mirror direction at a reflecting top
  void ScTopMirror();
  DvceArray3D<Real> vgd_isc;   // (m, k, j): flux ratio of a reflecting inner x1
  void ScInnerMirror();
  Kokkos::View<int **, LayoutWrapper, DevMemSpace> vgd_lxy;   // (m, 0/1): lx2, lx3
  DvceArray1D<Real> vgd_csb, vgd_crb;
  // the next shell's compact mask is built while this shell's messages travel: 2 slots
  // of flags/positions and partner bounds, tagged (i, inw, ws, icut, sweep id, x1 level)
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
  // mask set (direction set, cut, depth) and reused: gather pack, MPI, scatter
  struct ScHlEntry {
    DvceArray1D<int> sl;          // (ns): packed band address of each sent value
    DvceArray1D<int> sf;          // (ns): its row of vgd_wss (a wall's factor)
    DvceArray1D<int> dl, sr;      // (nr): packed band address, compact source position
    DvceArray1D<int> dw, sw;      // (nw), (nt nw): wall_interp ghosts: address, sources
    std::vector<int> sp, rp;      // (np + 1): partner bounds of the compact messages
    std::vector<int> dsto;        // (np): start of my values in each partner's receive
    Real alpha = -2.0;
    int scut = -1, ws = -1, ns = 0, nr = 0, nw = 0, mr = 0;   // mr: the read-mark rule
    int64_t gen = -1;             // build id (> 0) while valid
    bool nofit = false;           // over the budget for (alpha, scut, ws)
    size_t bytes = 0;
    // vet_gd_halo_exact: only the values the sweep reads (sr / sw = -1: written 0)
    bool exact = false;
  };
  void ScWallRows(ScHlEntry &E, const int ns) {   // (its sf, at least ns)
    if (E.sf.extent_int(0) < ns) {
      vgd_hl_bytes += sizeof(int)*(ns - E.sf.extent(0));
      Kokkos::realloc(E.sf, ns);
    }
  }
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
  // per band array and pass: build id of the list that last wrote each shell's band
  // (0: never written, all zero; -1: unknown)
  std::map<const void *, std::array<std::vector<int64_t>, 2>> vgd_hl_gw;
  bool ScHlBuild(const int e, const int i, const bool inw, const int ws,
                 const DvceArray1D<int> &fs, const DvceArray1D<int> &fr,
                 const std::vector<int> &pbh);
  DvceArray4D<Real> vgd_trig;   // (m, k, j, 4): sin, cos of theta, phi (shell kernel)
  // stretched theta and/or the full sphere (rays/sc_sph_globalband.cpp). vgd_sth:
  // band-row theta from vgd_thn (beyond a pole: (-theta, phi + pi)); vgd_pol: halo
  // slots beyond a pole take the pole partner, rows reversed; clamps counted
  bool vgd_sth = false, vgd_pol = false;
  Real vgd_bcolat = 30.0;   // deg: full sphere's polar band zone (vet_gd_band_colat)
  DvceArray2D<Real> vgd_thn;              // (m, c2w) band-row theta (extended chart)
  std::vector<double> vgd_thn_h;          // host copy, m-major
  DvceArray1D<int> vgd_hpol;              // (8 nmb) pole slot flag
  DvceArray2D<int> vgd_wsd;               // (2, c1) per-shell halo depth: inward, outward
  // vet_gd_band_global (full sphere): a decomposition-independent band, each position an
  // exact copy of its owner's value keyed on the global cell (ScCsHalo lists); the upwind
  // stencil is clamped to the cell's own window (k +- wu, j +- wu)
  bool vgd_gband = false;
  DvceArray2D<Real> vgd_phc;              // (m, band k): band-column phi, global index
  std::vector<double> vgd_phc_h;          // host copy, m-major
  DvceArray1D<int> vgd_gdps, vgd_gdpr;    // depth of every send / receive entry
  std::vector<int> vgd_gdnl;              // (ws): on-rank entries with depth <= ws
  std::vector<std::vector<int>> vgd_gdsn, vgd_gdrn;   // (ws)(partner): send / recv counts
  void ScGlobalBandInit();
  // vet_gd_halo_compact with vet_gd_band_global: only the values ScHaloKeep passes; rows
  // in the polar zone (colatitude < vet_gd_band_colat) keep their whole branch
  bool vgd_gbc = false;
  DvceArray2D<int> vgd_gbjs, vgd_gbjr;    // (entry, 2): source cell global J, K
  DvceArray1D<Real> vgd_gbth, vgd_gbdt;   // (J): node theta, theta cell width
  DvceArray1D<int> vgd_gbcap;             // (J): 1 = polar zone (branch only)
  DvceArray1D<int> vgd_gbfs, vgd_gbfr;    // flags -> positions (entry*n + v; +1)
  Kokkos::View<int*, Kokkos::SharedHostPinnedSpace> vgd_gbpb;   // segment bounds
  // vgd_raw: scanned flags and bounds per (shell, pass, depth) (ScGbHaloC)
  std::map<int, std::array<DvceArray1D<int>, 2>> vgd_gbcf;
  std::map<int, std::vector<int>> vgd_gbcb;
  Real vgd_gbdmin = 0.0;
  template <class V>
  bool ScGbHaloC(V &a, const int i, const int ws);
  void ScThetaInit();                  // node table and checks
  double ScThetaDmin() const;          // narrowest lateral spacing for the band
  int ScPoleSlot(const int o, const int lx2, const int nb2) const;  // 0, 1 N, 2 S
  Kokkos::View<int64_t*, DevMemSpace> vgd_scan_sums;   // ScScan2 chunk sums
  // vet_gd_halo_exact: the compact-halo lists cut to the band values the sweep reads
  bool vgd_hx_on = false;
  // (m, v, k, j) dense band: read marks, the current build's = vgd_hx_stamp (1 .. 255;
  // ScHxStamp clears them at the wrap)
  Kokkos::View<uint8_t *, DevMemSpace> vgd_hx_mk;
  int vgd_hx_stamp = 0;
  int ScHxStamp() {
    if (++vgd_hx_stamp > 255) {
      Kokkos::deep_copy(vgd_cur, vgd_hx_mk, 0);
      vgd_hx_stamp = 1;
    }
    return vgd_hx_stamp;
  }
  Kokkos::View<int, DevMemSpace> vgd_hx_oc;   // marked ghosts outside the region
  Kokkos::View<int*, Kokkos::SharedHostPinnedSpace> vgd_hx_pin, vgd_hx_pin2;
  DvceArray1D<int> vgd_hx_need, vgd_hx_nc, vgd_hx_ns;   // build scratch
  DvceArray1D<int> vgd_hx_t0, vgd_hx_t1;
  Kokkos::View<int*, Kokkos::SharedHostPinnedSpace> vgd_hx_hb;   // bounds, counts
  Real vgd_hx_nmade = 0.0, vgd_hx_nout = 0.0, vgd_hx_nfall = 0.0;
  std::vector<ScHlEntry> vgd_hxe;         // (2 n1): exact lists per (pass, shell)
  bool ScHxKey(const int e, const int ws) const;   // record e matches the masks' key
  bool ScHxCut(const int e, const ScHlEntry &X) const;   // ray-cut move test
  bool ScCutSame(const int l, const int a0) const;
  // the halo records' cut key: vgd_scut, several levels the ScCutSet cut
  int ScCutKey() const {return (vgd_nb1 > 1) ? vgd_icl : vgd_scut;}
  // ray_book: books in every shell (no ray_book_hybrid switch above the cut)
  void ScHxBuild2(const int e, const int i, const int ws);
  // exact lists of many shells in a few collectives (ScHxBatch): scratch, tables, bounds
  DvceArray1D<char> vgd_hxb_tmp;
  int vgd_hxb_g = 0, vgd_hxb_npc = 0;
  size_t vgd_hxb_rcap = 0, vgd_hxb_scap = 0;
  DvceArray1D<int> vgd_hxb_nd, vgd_hxb_f0, vgd_hxb_f1, vgd_hxb_rq, vgd_hxb_so,
                   vgd_hxb_oc;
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
  long long *vgd_ipc_sig = nullptr;  // NOLINT(runtime/int)
  int *vgd_ipc_err = nullptr;
  size_t vgd_ipc_cs = 0, vgd_ipc_half = 0;
  long long vgd_ipc_seq = 0;  // NOLINT(runtime/int)
  DualArray1D<unsigned long long> vgd_ipc_prb, vgd_ipc_psig;  // NOLINT(runtime/int)
  DualArray1D<long long> vgd_ipc_phalf, vgd_ipc_pcs;  // NOLINT(runtime/int)
  // NOLINTNEXTLINE(runtime/int)
  DualArray1D<long long> vgd_ipc_poff;   // my region in partner p's buffer
  // NOLINTNEXTLINE(runtime/int)
  std::vector<long long> vgd_ipc_roff;   // partner p's region in mine (np + 1 bounds)
  // NOLINTNEXTLINE(runtime/int)
  std::vector<long long> vgd_ipc_pcap;   // the size of my region in partner p's buffer
  double vgd_ipc_kfr = 0.0;   // largest kept receive / its region (report)
  // regions start small: a list that does not fit goes over MPI for that pair, and the
  // next ScIpcCheck regrows them collectively
  bool vgd_ipc_grow = false;
  // NOLINTNEXTLINE(runtime/int)
  std::vector<long long> vgd_ipc_rneed;   // largest kept receive per partner
  std::vector<size_t> vgd_ipc_dcap;      // the dense bound per partner (never above)
  double vgd_ipc_nmpi = 0.0;              // pair exchanges over MPI (report)
  void ScIpcRegrow();
  DualArray1D<int> vgd_ipc_pslot;
  std::vector<void *> vgd_ipc_open;
  // cap: per-partner region sizes, else np regions of cs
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
    long long seq = 0;  // NOLINT(runtime/int)
    int ex = -1, px = 0, i = -1;
    std::array<std::vector<int64_t>, 2> *gwa = nullptr;
    ScRag a;
#if MPI_PARALLEL_ENABLED
    std::vector<MPI_Request> req;
#endif
    Kokkos::Timer tq;
  };
  ScHlPend vgd_hlp;
  // sp sweep over MPI, interior / edge split: the next shell's interior items run while
  // the messages travel; the items whose stencil reaches the band (vgd_edl, vgd_edn) run
  // after the unpack
  std::function<void()> vgd_mid;
  std::function<void()> vgd_gbmk;   // vet_gd_band_exact: this exchange's read marks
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
  // lateral cells a solve reads beyond its 2x2 upwind stencil; widens the band depth,
  // the read boxes (ScCand) and the interior / edge split alike
  int vgd_xr = 0;
  // (a rotating set: the table of the set's angle; the last angles' tables are kept,
  // ScOvKept)
  ScOverlap *vgd_ov = nullptr;
  ScShPlanes *vgd_pl = nullptr;   // (sc_overlap.hpp)
  std::vector<ScOverlap *> vgd_ovc;
  int vgd_ov_n = 0;   // tables made (the first one's report lines)
  bool ScOvKept();
  void ScOvTable();
  void ScOvFoot(const bool inw, const int i, const int iu);
  void ScOvGeo();   // (sc_overlap_sweep.cpp)
  void ScPlanesNew();
  void ScPlanes(const DevExeSpace &ex, const int lv, const int i, const int iu);
  bool ScOvSweep(const bool inw, const int i, const int spe, const int l = -1);
  void ScCsOvTable();
  void ScCsOvBranch();
  void ScCsOvFoot(const bool inw, const int i, const int iu);
  void ScCsOvHand(const bool inw, const int ig);
  void ScOvHand(const bool inw, const int ig);
  ScOvRd ScOvReader() const;
  void ScOvMark(const int p, const int t, const int ir, const int stamp, const int ws,
                const int so);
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
  bool ScRotOn() const {return vgd_rot_dt > 0.0;}
  int64_t RotBlock(const int cyc) const;       // rotation block
  Real RotAngleBlk(const int64_t b) const;
  int64_t RotPrevBlock() const;
  double RotPhase(const int64_t b) const;   // block -> fraction of period
  Real RotAlignDt(const Real time, const Real dt);
  void ScTables(const Real alpha);
  void ScHalfSum();
  void ScHalfSumOf(const DvceArray2D<Real> &d, const DvceArray4D<Real> &h,
                   const bool odd);
  void ScHalfSumSet();   // vgd_hin of the current set (a rotating set: at each switch)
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
    double werr = 0.0;   // ScWallFlux: the worst donor sum
    // ScWallFac: the ghosts' side, the cells (m, k, j, side), their sums (cell, 2, n)
    std::vector<int> gs, fc;
    std::vector<double> fa;
    bool fon = false, fph = false;
    int njob = 0;
    int nwall = 0, nexact = 0, nmap = 0, nphx = 0;   // nphx: inexact phi-only wall maps
    int nthx = 0;                                     // nthx: theta-only wall maps
  };
  ScTabHost vgd_tabh;
  DevExeSpace vgd_tex;
  void ScTabCompute(const Real alpha, const int nthr);
  void ScTabAlloc();
  void ScBuild();
  void ScSweep();
  void ScSweepSp();     // spherical polar (sc_sph_sweep_shell.inc)
  void ScSweepPol();    // ray_jiang_lean on the full sphere (sc_sph_sweep_pol.cpp)
  void ScSweepSlab();   // the Cartesian slab (ScSlabSelect)
  // shell body closure in device memory, called through a pointer (ScClosureToDevice)
  DvceArray1D<char> vgd_bbuf0, vgd_bbuf1;
#if defined(KOKKOS_ENABLE_CUDA)
  DvceArray1D<char> vgd_bbuf2, vgd_bbuf3;   // CUDA gx-false closures
#endif
  int vgd_icl = 0;             // vray_icut of the last ScCutSet
  int vgd_scut = 0;            // the running sweep's cut (several levels: the lowest)
  // several x1 levels (ScCutSet): each level's own cut shell (n1: not swept) and each
  // block's first swept shell (-1: none of its own)
  std::vector<int> vgd_lcl;
  DvceArray1D<int> vgd_lcv;
  DevExeSpace vgd_cur;         // instance the sweep/halo use
#if MPI_PARALLEL_ENABLED
  MPI_Comm vgd_comm = MPI_COMM_WORLD;
#endif
  void ScSource();
  void ScPost();
  void VetRaySourceEnd(const bool cut);
  // time-dependent rays (backward Euler or SDIRK2), one build per accepted step
  // (HrTdAccept): after a point's steady segment I_sc, I = (I_sc + q l g)/(1 + q l a),
  // q = 1/(c dt), g = I^n_d of that point. I^n (vgd_tds, outside the mem_arena) only on
  // the shells from vgd_tdb0 (<= the ray cut) up of the blocks with such shells:
  // (vgd_tdm(m), shell - is - vgd_tdb0, j, k, d); -1 where the last accepted build did
  // not sweep (and on a block with vgd_tdm -1): the point takes g = S
  bool vgd_tdf = false;   // I^0 not yet made: the next build's static sweep
  bool vgd_tdloc = false;   // rays_td_init = local: I^0 the cells' E (HrTdInit)
  bool vgd_rstdrop = false;   // ray_rst_light = drop: old light of another frame (ScInit)
  bool vgd_tdal = false;  // local I^0, isotropic: the next kept build's set (HrTdKeep)
  Real vgd_tdq = 0.0;
  RayArr5D vgd_tds;
  int vgd_tdb0 = 0;
  DvceArray1D<int> vgd_tdm;   // (m): the block's slot of vgd_tds, -1 none (HrTdBase)
  std::vector<int> vgd_tdmh;  // (its host copy)
  // vgd_tdp: the SDIRK2 stage vector, its clips counted in vgd_tdl
  RayArr5D vgd_tdp;
  DvceArray1D<Real> vgd_tdl;
  // hrflux_rays_td_sdirk2: SDIRK2 as the moments', I^{n+1} = Y2: a stage-1 sweep
  // Y1 = I^n + g dt R(Y1) leaves vgd_tdp = I^n + (1 - g)/g (Y1 - I^n) (clipped at 0),
  // the accepted step's sweep Y2 = vgd_tdp + g dt R(Y2); vgd_tdst: (t, dt) of stage 1
  bool vgd_tdnm = false;   // a build without moments (HrTdAccept)
  // a time step without I^n: the first of its two sweeps is the static one that makes it;
  // the step's q and stage flag meanwhile (ScSweepPost, TraceRays)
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
  // vgd_tdoa: the set of I^{n-1} (a rotating set: the one build needs I^n, I^{n-1} on
  // the current set, so the switch step and the next take two builds)
  RayArr5D vgd_tdo;
  Real vgd_tdot = -1.0, vgd_tdoa = -1.0e300;
  // I^{n-1} is read once per step (HrTdBdfVec, which writes V over it in place: the
  // stage-2 sweep holds two arrays, not three); a dt_retry or stage-fallback redo reads
  // it again from its pinned HOST copy vgd_tdoh (made there, async, in ts's layout; a
  // re-make of the layout, HrTdBase, takes it back first). vgd_tdohv: vgd_tdoh holds
  // the current I^{n-1} (vgd_tdo then may be unallocated); HrTdOldDev: back on the device
  // (hostpump::late; vgd_tdoxp: pending, HrTdOldSync finishes it). The next step's
  // I^{n-1} is this step's I^n, which no kernel writes from HrTdBdfVec to the accept:
  // HrTdBdfVec queues it into a second pinned copy vgd_tdoh2 (vgd_tdoh still holds this
  // step's I^{n-1} for a redo), sent behind the walk's first pass (hostpump::Behind, the
  // step's longest kernel, far longer than the copy: both scale with the ray points);
  // the accept swaps the two when vgd_tdo is that array (vgd_tdo2p, at this step's
  // time vgd_tdo2t), else copies as before (HrTdOldPut behind the next stage 1, whose
  // short kernels between device-wide waits held the copy back: +2.1 % s/step, nsys L3O3n)
  Kokkos::View<RayReal*****, LayoutWrapper, Kokkos::SharedHostPinnedSpace> vgd_tdoh,
      vgd_tdoh2;
  bool vgd_tdohv = false, vgd_tdoxp = false;
  const void *vgd_tdo2p = nullptr;
  Real vgd_tdo2t[2] = {-1.0, -1.0};
  // <rad_vet>/rays_td_old = device (default) | host: device keeps I^{n-1} and V
  // apart on the device (three ray arrays in the stage-2 sweep, no host copy per step)
  bool vgd_tdoh_on = false;
  bool HrTdOldHave() const {return vgd_tdo.is_allocated() || vgd_tdohv;}
  void HrTdOldDev();
  void HrTdOldPut(const bool async);
  void HrTdOldSync() {
    if (vgd_tdoxp) {hostpump::late.Finish(); vgd_tdoxp = false;}
  }
  bool HrTdLateReady() const;
  bool HrTdLate2() const;
  void HrTdBdfVec();
  void HrTdLatePrep();
  // the sweeps' time-dependent point step (sp, slab and cs sweeps); I^n of another set
  // (vgd_tda, a rotation block's switch) is read remapped onto the swept set (vgd_tdx,
  // HrTdRemap); q = 0 (steady) only without I^n; q < 0: I^n itself
  struct ScTdK {
    Real q = 0.0;
    RayArr5D a;
    DvceArray1D<int> s;
    int b = 0, wb = 0;
    KOKKOS_INLINE_FUNCTION
    Real Step(const Real iv, const Real ch0, const Real ds, const Real s0, const int m,
              const int d, const int k, const int j, const int i) const {
      if (q == 0.0) return iv;
      // (1 - e^-x as -expm1(-x): no cancellation at small x, no switch to ds)
      const Real tl = q*((ch0*ds > 0.0) ? -expm1(-ch0*ds)/ch0 : ds);
      const int it = i - b, jt = j - wb, kt = k - wb;
      const int ms = s(m);
      Real g = (ms >= 0) ? a(ms,it,jt,kt,d) : -1.0;
      if (g < 0.0) g = s0;   // not swept at the last accept: S
      return (q < 0.0) ? g : (iv + tl*g)/(1.0 + tl);
    }
  };
  ScTdK ScTd() const {
    ScTdK t;
    const bool rm = HrTdRemapped();
    t.q = (vgd_alpha == vgd_tda || rm) ? vgd_tdq : 0.0;
    t.a = rm ? vgd_tdx : vgd_tds;
    t.s = vgd_tdm;
    t.b = pmy_pack->pmesh->mb_indcs.is + vgd_tdb0;
    t.wb = vgd_w;
    return t;
  }
  Real vgd_tda = 0.0;     // the set of I^n: its vgd_alpha
  Real vgd_tdpa = 0.0;    // the set of the SDIRK2 stage vector vgd_tdp (HrTdStage1Vec)
  // a rotation block's switch (ROTFIX2): I^n (set vgd_tda) remapped onto the swept set
  // vgd_alpha, remade at each build of the switching step from the untouched I^n (a
  // dt_retry or a restart redoes it); vgd_tdxs, vgd_tdxa: its sets
  RayArr5D vgd_tdx;
  Real vgd_tdxs = -7.0, vgd_tdxa = -7.0;
  bool HrTdRemapped() const {
    return vgd_tdx.is_allocated() && vgd_tdxa == vgd_alpha && vgd_tdxs == vgd_tda;
  }
  // ray_fvc: the stored rays' memory X^n (vgd_tds, kept at the last accept, I^0 made) is
  // on the set the E rows read (ScTd's a: its own set or the switch's remap)
  bool FvcMemReady() const {
    return vgd_fvc && !vgd_trk && vgd_tds.is_allocated() && !vgd_tdf &&
           (vgd_alpha == vgd_tda || HrTdRemapped());
  }
  // the E rows' memory: true the rays' sum_d w_d X^n_d (+ fvc_xn), false E^n
  static constexpr bool kFvcMemRays = false;
  // OldVector's sum V (sum_d w_d X^n_d - E^n): cln_fvc_dm where the rows use it (the
  // books' mem_E), cln_fvc_dg wherever the memory is ready (gap_E)
  Real cln_fvc_dm = 0.0, cln_fvc_dg = 0.0;
  // the remap's table (d of set kb): three directions of set ka (cols 0-2) and their
  // weights (3-5); col 6: set ka's quadrature weight of direction d, col 7 set kb's.
  // vgd_rmgen: the general (spherical barycentric) form, whose E is then rescaled
  DvceArray2D<Real> vgd_rmt;
  Real vgd_rmka = -7.0, vgd_rmkb = -7.0;
  bool vgd_rmgen = false;
  bool vgd_rmtest = false;   // the table's smooth-I(n) check printed (once)
  void HrTdRemapTable(const Real ka, const Real kb);
  void HrTdRemap();
  bool vgd_tds1 = false;  // a stage-1 build: HrTdKeep makes the stage vector
  void HrTdKeep();
  void HrTdStage1Vec();
  // restart channels: I^n, (the one build: I^{n-1} and its time, HrTdRst), iw's
  // E^n, vgd_tda
  // (the one build: I^{n-1}, its time and, with a rotating set, its set vgd_tdoa)
  // HrTdNd: channels of one light: the directions; ray_trk: chi and S (static lines: none)
  int HrTdNd() const {return !vgd_trk ? vgd_n : ((trk_old != 0) ? TrkNpast() : 0);}
  int HrTdNch() const {
    return 2*HrTdNd() + 3 + (ScRotOn() ? 1 : 0);
  }
  // HrTdOff: where a restart's I^n starts (0), -1: not this run's layout (also a file
  // without I^{n-1}, vgd_n + 2 channels, and one with or without the set of I^{n-1},
  // HrTdFileOld)
  int HrTdOff() const {
    if (vgd_tdrh.extent_int(1) == HrTdNch()) return 0;
    return (vgd_tdrh.extent_int(1) == HrTdNd() + 2 || HrTdFileOld()) ? 0 : -1;
  }
  bool HrTdFileOld() const {
    const int e = vgd_tdrh.extent_int(1);
    return e == 2*HrTdNd() + 3 || e == 2*HrTdNd() + 4;
  }
  ScIView HrTdVi();
  DvceArray1D<int> vgd_tdwi;   // band ring: vgd_i's compact slabs, wi 0
  DvceArray5D<Real> vgd_tdr;   // the dump's cell-sized channels (HrTdRst)
  // a restart file's cell-sized ray channels (Time2RstSet), on the HOST until the first
  // build loads them (HrTdInit, kHrTdRstC channels at a time through the device): with
  // I^n and I^{n-1} they are 2 vgd_n + 3 channels with ghosts, more than vgd_tds and
  // vgd_tdo together, and held on the device they overflowed it at a t9 restart (c408)
  HostArray5D<Real> vgd_tdrh;
  // a restart's first step: cln_top, vgd_tda and the BDF2 history's flags (vgd_tdook,
  // vgd_tdot, vgd_tdoa: vgd_tdo itself is not rolled back) as its first build loaded them
  // (HrTdInit, after the cycle's checkpoints); a redo of that step takes them again
  DvceArray5D<Real> vgd_tdrtop;
  Real vgd_tdrta = 0.0, vgd_tdrot = -1.0, vgd_tdroa = -1.0e300;
  bool vgd_tdrok = false;
  int vgd_tdrcyc = -1;   // that step's cycle n (-2 - n: a file without I^n), else -1
  void HrTdRedo();
  void HrTdStart();
  void HrTdInit();
  void HrTdAccept();
  void HrTdCopy();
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
  void HrTdBase();
  DvceArray5D<Real> cln_fcell;    // the cell F rows' solution (HrCellFlux)
  DvceArray5D<Real> cln_fray;     // the rays' flux factor (cs: frame of y)
  void HrShapes();
  void HrCellFlux(const int e, const bool diag = true);
  int cln_wbrej = 0;    // this solve's state is rejected: its dtr_why
  Real cln_wbres = 0.0;   // and dtr_resid
  void RejectStep();
  bool DbgReject(const int at);
  // advect_face = hydro: the mass flux's normal velocity less the two cells' mean at each
  // low face (m, dir, k, j, i), for this stage's solve (FaceSlip); else empty
  DvceArray5D<Real> cln_slip;
  // advect_light = gas: bit d of cell (m, k, j, i): the gas crossed its low face along d
  // by the first-order flux (FOFC, rhof = 0) in a stage of this solve, the light too
  DvceArray4D<uint8_t> cln_sfo;
  void FaceSlip(Driver *pdrive, const int stage);
  // implicit pdv: the gas pressure work, face flux P = p_f v_f, in the stage solves at
  // the pass iterate (PdvStage), not in the hydro's explicit stages (PdvHydro); cln_pdq
  // the solve's -h div P per cell (in CLW_EI)
  bool cln_pdv = false;
  DvceArray4D<Real> cln_pdq;
  DvceArray5D<Real> PdvFaces(const DvceArray5D<Real> &q, const bool hyd);
  void PdvHydro(Driver *pdrive, const int stage);
  void PdvStage(const bool first);
  void FluxConeBook(const DvceArray5D<Real> &fx, const bool wb);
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
