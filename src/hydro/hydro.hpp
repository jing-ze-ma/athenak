#ifndef HYDRO_HYDRO_HPP_
#define HYDRO_HYDRO_HPP_
//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file hydro.hpp
// \brief definitions for Hydro class

#include <cstdint>
#include <map>
#include <memory>
#include <string>

#include "athena.hpp"
#include "reconstruct/wb_plm_blend.hpp"
#include "parameter_input.hpp"
#include "tasklist/task_list.hpp"
#include "bvals/bvals.hpp"
#include "reconstruct/plm.hpp"
#include "eos/eos.hpp"
#include "coordinates/cell_locations.hpp"
#include "utils/wb_background.hpp"
#include "utils/fofc_report.hpp"
#include "mhd/mhd_tracers.hpp"
#include "hydro/dual_energy.hpp"
#include "reconstruct/wb_recon.hpp"

// forward declarations
class EquationOfState;
class Coordinates;
class Viscosity;
class Conduction;
class SourceTerms;
class OrbitalAdvectionCC;
class ShearingBoxCC;
class Driver;

// constants that enumerate Hydro Riemann Solver options
// non-relativistic
enum class Hydro_RSolver {advect, llf, hlle, hllc, lhllc, ausmpup, roe,
                          llf_sr, hlle_sr, hllc_sr,        // SR
                          llf_gr, hlle_gr};                // GR

//---------------------------------------------------------------------------------------
//! \struct HydroTaskIDs
// \brief container to hold TaskIDs of all hydro tasks

struct HydroTaskIDs {
  TaskID irecv;
  TaskID copyu;
  TaskID flux;
  TaskID sendf;
  TaskID recvf;
  TaskID rkupdt;
  TaskID srctrms;
  TaskID impcnd;
  TaskID imptrc;
  TaskID mrglat;
  TaskID sendu_oa;
  TaskID recvu_oa;
  TaskID restu;
  TaskID sendu;
  TaskID recvu;
  TaskID sendu_shr;
  TaskID recvu_shr;
  TaskID bcs;
  TaskID prol;
  TaskID c2p;
  TaskID newdt;
  TaskID csend;
  TaskID crecv;
  TaskID splitpre;
  TaskID splitpc2p;
  TaskID splitpst;
  TaskID splitsc2p;
  TaskID trcsrc;   // P4: <hydro>/floor_tracer pass
};

namespace hydro {
class AmModule;   // hydro_am.hpp
struct WbAllCtx;   // (hydro_wball.hpp)
class MergeLat;   // hydro_mergelat.hpp
class RingAvg;    // hydro_ringavg.hpp

// <problem>/nan_report: the HLLC in-kernel capture record (see hllc_hyd.hpp and the
// readback in Hydro::Fluxes). Pointers, not Views: a file-scope View outlives
// Kokkos::finalize. Never allocated unless the switch is on.
inline DvceArray1D<int> *rsolv_nanrep_cnt = nullptr;
inline DvceArray1D<Real> *rsolv_nanrep_rec = nullptr;
inline DvceArray1D<int> *wbrec_nanrep_cnt = nullptr;
inline DvceArray1D<Real> *wbrec_nanrep_rec = nullptr;
inline int wbrec_nanrep_lines = 0;
// the 1-element stand-ins passed to the solvers when nan_report is off, made
// once (were 4 device allocations + frees per Fluxes call); never written
inline DvceArray1D<int> *nanrep_dummy_i = nullptr;
inline DvceArray1D<Real> *nanrep_dummy_r = nullptr;
inline int rsolv_nanrep_lines = 0;

// <hydro>/fofc pgen-level default : false in the core; a problem generator
// whose inputs all run FOFC sets it true at static initialisation (star_vet,
// box_convection). Constant-initialised, so it is false before any dynamic initialiser
// runs; read once by the Hydro constructor. An input that names the key is unchanged; a
// RESTART whose embedded input lacks the key keeps the old default (off).
inline bool fofc_pgen_default = false;
// a problem generator's momentum source added to the FOFC trial state (u, beta dt, the
// trial's cell range; star_vet: StarGravMom), so the floor test sees the stage's gravity
// with its flux divergence: without it a hydrostatic cell's trial carries the whole
// pressure gradient as momentum (KE ~ eint (dt g/c_s)^2: false flags)
inline void (*fofc_trial_src)(MeshBlockPack *, const Real, DvceArray5D<Real> &, const int,
                              const int, const int, const int, const int,
                              const int) = nullptr;
// <hydro>/etotgrav pgen-level support flag. The default
// etotgrav = true (utils/recipe.hpp) applies only where SUPPORTED: a problem generator
// that fills the potential (phicc0/phi0) and writes its energy with rho*Phi sets this
// true at static initialisation (star_vet, ry_per_accretor); plus an energy equation
// (not the isothermal EOS) and no mesh refinement. Elsewhere the default stays off
// silently.
inline bool etotgrav_pgen_default = false;

//---------------------------------------------------------------------------------------
//! \class Hydro

class Hydro : public WbRecon {
 public:
  Hydro(MeshBlockPack *ppack, ParameterInput *pin);
  ~Hydro();
  template <class V> void DtRetryVisit(V &v);   // hydro_dtretry_visit.hpp (generated)

  // data
  ReconstructionMethod recon_method;
  Hydro_RSolver rsolver_method;
  EquationOfState *peos;  // chosen EOS

  int nhydro;             // number of hydro variables (5/4 for ideal/isothermal EOS)
  int nscalars;           // number of passive scalars
  // P4: the tracer slot layout shared with MHD (mhd/mhd_tracers.hpp): the
  // user's <hydro>/nscalars, then <hydro>/floor_tracer (last; read only when named,
  // default off). floor_tracer adds ONE scalar (index ifltr) holding the floor-added
  // mass: every ConsToPrim density-floor increment joins it, and once per cycle
  // (TracerSource, "before_timeintegrator") it is drained where the floor does not bind,
  // exactly as <mhd>/floor_tracer (floor density = dfloor; MHD::FloorTracerDrain).
  // nscalars counts it. fltr_dm/fltr_de: drained mass/energy (HistSums, active cells).
  mhd::TracerLayout tracers;
  bool floor_tracer = false;
  int ifltr = -1;
  // <hydro>/dual_energy, floor_pay, fofc_retest, floor_audit
  fluid::DualEnergy dual;
  Real fltr_margin = 2.0, fltr_fmax = 0.01;
  Real fltr_dm = 0.0, fltr_de = 0.0;
  DvceArray5D<Real> u0;   // conserved variables
  DvceArray5D<Real> w0;   // primitive variables

  DvceArray5D<Real> coarse_u0;  // conserved variables on 2x coarser grid (for SMR/AMR)
  DvceArray5D<Real> coarse_w0;  // primitive variables on 2x coarser grid (for SMR/AMR)

  // Derived thermodynamic variables (pressure, Gamma_1) for a general EOS. Evaluated once
  // per cell in ConsToPrim and reconstructed to interfaces, so the Riemann solvers never
  // call the EOS. Only allocated when the EOS is general; empty for an ideal gas.
  DvceArray5D<Real> wder;
  // Cached temperature, used as the warm start for the T(d,e) root find. Retaining the
  // previous step's value reduces the inversion to 1-2 Newton iterations. Only allocated
  // when the EOS is general.
  DvceArray4D<Real> wtemp;
  // <hydro>/dfloor_keep_velocity on the cubed sphere: fv = d_old/dfloor of the density
  // floor, per cell, handed from ConsToPrim to GnomonicEquiangleRaiseVel, which owns the
  // metric and so is the only place the kinetic-energy correction can be made correctly.
  // Allocated only when that flag AND defer_cons_floors are both set.
  DvceArray4D<Real> dfl_fv;

  // Boundary communication buffers and functions for u
  MeshBoundaryValuesCC *pbval_u;

  // Orbital advection and shearing box BCs
  OrbitalAdvectionCC *porb_u = nullptr;
  ShearingBoxCC *psbox_u = nullptr;

  // Object(s) for extra physics (viscosity, thermal conduction, srcterms)
  Viscosity *pvisc = nullptr;
  Conduction *pcond = nullptr;
  SourceTerms *psrc = nullptr;

  // following only used for time-evolving flow
  DvceArray5D<Real> u1;       // conserved variables at intermediate step
  DvceFaceFld5D<Real> uflx;   // fluxes of conserved quantities on cell faces
  // <rad_vet>/advect_face = hydro: the density of each low face's Riemann flux
  // (face_density.hpp; m, dir, k, j, i), 0 on a first-order (FOFC) face; else empty
  DvceArray5D<Real> rhof;
  Real dtnew;
  // The cell that set dtnew, and its state, for the `### dt COLLAPSE` report in
  // Mesh::NewTimeStep. Conduction has carried this since the radiative-diffusion
  // hunt; the hydro side did not, so a hydro-limited collapse printed a number and no
  // place -- 18 of them in the I4 run. Filled by one extra single-cell kernel, and only
  // when dtnew has just collapsed (or on the first call), so a healthy run pays nothing.
  int dtnew_m = -1, dtnew_k = -1, dtnew_j = -1, dtnew_i = -1;
  static constexpr int ndtdiag = 8;
  DualArray1D<Real> dt_diag;   // r, rho, T, p, cs, v1, v2, v3
  DvceArray4D<Real> dt_cell;   // per-cell CFL dt (<hydro>/dt_report only)
  bool dt_diag_valid = false;
  Real dtnew_prev = -1.0;
  // <hydro>/rad_signal_speed: the CFL signal speed includes the radiation pressure of
  // the VET field in optically thick cells (hydro_newdt.cpp). Read only when named.
  bool rad_signal_speed = false;
  // <hydro>/rad_signal_speed_inertia (read only when named; default false): the
  // radiation enthalpy (E + P_dd)/c^2 joins rho as the inertia of that speed
  bool rss_inertia = false;
  // <hydro>/rad_signal_speed_diff (read only when named; default false): the radiation
  // term counts only where it is trapped on the grid scale, tau_d c_eq/c_hat > 1
  bool rss_diff = false;
  // <hydro>/rad_signal_speed_phase (read only when named; default false; needs
  // rad_signal_speed_diff): that weight is 1 - exp(-x^2), the in-phase part
  bool rss_phase = false;

  // following used for FOFC
  DvceArray4D<bool> fofc;  // flag for each cell to indicate if FOFC is needed
  bool use_fofc = false;   // flag to enable FOFC
  // Per-cell count of FOFC flags, for the `hydro_fofc` output variable: incremented by
  // one in every stage in which the cell was flagged, so a dump answers "WHERE did FOFC
  // fire", which the scalar <output>/file_type=log column cannot. Allocated only when
  // use_fofc is true, and RESET TO ZERO each time the output variable is loaded, so a
  // dump holds the flags accumulated since the previous dump of it. Not carried in
  // restart files.
  DvceArray4D<Real> fofc_cnt;
  FofcReport fofc_rep;     // <hydro>/fofc_report (diagnostic, read only when named)
  // <hydro>/fofc_flag_exchange (utils/fofc_flags.hpp; default true): the flags of the
  // face ghosts are the owner's
  MeshBoundaryValuesCC *pbval_fofc = nullptr;
  DvceArray5D<Real> fofc_x;
  // <problem>/nan_report: scan the fluxes and the conserved state for a non-finite value
  // after each stage-level operator and report the first offender. Default false, in
  // which case not one extra kernel runs. See the NanScan* helpers in hydro_tasks.cpp.
  bool nan_report = false;
  // the angular-momentum module (hydro_am.hpp; nullptr unless one of
  // <hydro>/am_transport | am_vector | frame_omega is named)
  hydro::AmModule *pam = nullptr;
  // merged lateral cells near r_in (hydro_mergelat.hpp; nullptr unless
  // <hydro>/merge_lat_rc or merge_lat_diag is named)
  hydro::MergeLat *pmlat = nullptr;
  // polar ring averaging (hydro_ringavg.hpp; nullptr unless
  // <mesh>/polar_ring_avg = true)
  hydro::RingAvg *pravg = nullptr;
  DvceArray5D<Real> utest;  // scratch array for FOFC

  // following only used for including time-independent gravity in the conserved energy
  // equation
  bool use_etotgrav = false;   // flag to enable etotgrav
  DvceFaceFld4D<Real> phi0;     // face-centered gravitational potential energy
  DvceArray4D<Real> phicc0;     // cell-centered gravitational potential energy
  DvceArray5D<Real> wbq0;       // per-cell well-balanced background (BuildWBCache)
  DvceArray1D<Real> wbg_cnt;    // flattened walks: stellar, floor cells (CLEAN FALLBACK)
  // <hydro>/wb_dirs = all (hydro_wball.hpp/.cpp; read only when named): the
  // dynamic well-balanced scheme in x2/x3 too, with the validity weight w per cell and
  // direction (<hydro>/wb_weight, default true; thresholds wb_w_r0/r1, wb_w_m0/m1,
  // wb_w_eta)
  bool wb_all = false;
  bool wb_weight = true;
  Real wbw_r0 = 0.1, wbw_r1 = 0.3, wbw_m0 = 0.2, wbw_m1 = 0.5, wbw_eta = 1.0e-4;
  DvceArray5D<Real> wbq2, wbq3;   // x2 / x3 background stencils (the layout of wbq0)
  DvceArray5D<Real> wbw;          // (nmb, 3, n3, n2, n1) validity weight per direction
  void BuildWBCacheAll();
  void AddWbGravity(const Real bdt, const bool with_x1);
  // the zonal angular-momentum correction (am_transport / am_vector) of the BACKGROUND
  // pressure fluxes, subtracted from the WB source so the pair stays balanced
  DvceArray5D<Real> wbam_u, wbam_w;
  DvceFaceFld5D<Real> *wbam_f = nullptr;
  WbAllCtx WbCtx();
  // ---- THE EFFECTIVE POTENTIAL OF THE WELL-BALANCED x1 SCHEME.
  // Phi_eff = Phi - int a_rad dz, i.e. the potential of the EFFECTIVE gravity
  // g_eff = g - a_rad, where a_rad is a radiative acceleration that a separate module
  // (a grey two-stream, or VET) exerts on the gas. It is used ONLY by the x1
  // well-balanced walk (BuildWBCache and the WB x1 reconstruction) and by the problem
  // generator's WB gravity source, which together deliver -rho g_eff exactly. Every
  // other use of the potential -- the etotgrav energy bookkeeping (AddGravEtot /
  // RemoveGravEtot / AddGravFlux), the x2/x3 backgrounds, diagnostics -- keeps the TRUE
  // potential phicc0 / phi0, because the conserved energy carries rho*Phi and only the
  // true gravity is a potential force.
  // Unless EnableWBEffectivePotential is called these two Views ARE phicc0 and
  // phi0.x1f (a Kokkos View assignment is a shallow copy: same data pointer, same
  // extents), so the default path executes exactly the same arithmetic on exactly the
  // same memory and is bitwise unchanged.
  bool use_phi_wb = false;
  DvceArray4D<Real> phicc_wb;    // cell-centered potential seen by the x1 WB scheme
  DvceArray4D<Real> phi_wb_x1f;  // x1-face potential seen by the x1 WB scheme
  bool wb_guard_ideal = false;  // <hydro>/wb_guard_ideal (hydro.cpp)
  bool wb_clamp_ideal = false;  // <hydro>/wb_clamp_ideal (hydro.cpp)
  // Set by the restart reader when the file carried BOTH general-EOS caches (wtemp and
  // the derived p, Gamma_1). The very first ConToPrim of a restarted run must then not
  // re-derive them -- the inversion is not idempotent and would move them by a few ULP,
  // which is enough to make the restart stop being a bitwise continuation. Cleared by
  // that call; see GeneralHydro::ConsToPrimFrozen.
  bool c2p_freeze_derived = false;
  // The internal energy w0(IEN) the restart file carried (pgen/pgen.hpp kEintRstMagic).
  // The frozen first ConToPrim puts it into w0 and leaves u0(IEN) as the file had it;
  // then released. Empty (and c2p_eint_rst false) otherwise.
  bool c2p_eint_rst = false;
  DvceArray4D<Real> eint_rst;
  // ... and, with it, w0's density and velocities of that inversion (IDN, IVX..IVZ):
  // the floors and the velocity ceiling rescale m and v separately, so v is not
  // exactly g^ij m_j/rho of the dumped u0 there
  DvceArray5D<Real> w0v_rst;
  // The ideal-gas EOS carries w0(IEN) in the restart file too, as the general EOS
  // does, and the first ConToPrim of the restarted run takes it from there.
  // Re-deriving it from u0 is not bitwise where the last inversion of the straight run
  // applied a floor or etotgrav rounded, so a restart would diverge at round-off.
  // Changes no fresh run.
  bool RstEint() const {
    return peos->eos_data.IsGeneral() || peos->eos_data.is_ideal;
  }

  // FLOOR BOOKKEEPING (off unless a problem generator calls EnableC2PTrack): the energy
  // and mass ConToPrim adds to the ACTIVE cells (density/energy/temperature floors, the
  // cubed-sphere deferred floors, and the rounding of the etotgrav rho*Phi round trip),
  // volume integrated and weighted by the fraction that survives to the end of the step
  // (the product of the later stages' gam0; 1 outside the RK stages). c2p_acc(0, 0)
  // is energy, c2p_acc(1, 0) mass (conversions inside the RK stages), summed over the
  // mesh by repro::HistSums (rank 0 holds it with layout_invariant) since the owner
  // last zeroed it; rows 2/3 the same for the operator-split conversion
  // after the split radiation. Diagnostic only: the state is not touched.
  bool c2p_track = false;
  bool c2p_split = false;   // true while the operator-split ConToPrim task runs
  // <hydro>/split_bval_fast: the ghost refresh after the operator-split
  // source (RTOpSplitBvals) exchanges u0(IEN) only when a check proves the other
  // conserved variables in every ghost already hold what a full exchange would deliver.
  // See Hydro::SplitBvalFastOK in hydro_tasks.cpp. sbf_s is u0 at the input of the
  // first ConToPrim after the last ghost refresh (sbf_valid); sbf_want marks a refresh.
  bool sbf_on = false;
  bool sbf_want = false;
  bool sbf_valid = false;
  DvceArray5D<Real> sbf_s;
  std::int64_t sbf_nfast = 0, sbf_nfull = 0;
  bool SplitBvalFastOK();
  void SplitBvalSnap(Driver *pdrive, int stage);
  // <hydro>/split_c2p_once: skip the two ConToPrimSplit tasks when the
  // operator-split source is user_split_once (RTOpSplitBvals converts already).
  // Default true (hydro.cpp).
  bool scp_once = false;
  bool SplitC2POnce() const;
  DvceArray2D<Real> c2p_acc;
  DvceArray4D<Real> c2p_ref_e, c2p_ref_d;
  void EnableC2PTrack();
  void C2PTrack(Driver *pdrive, int stage, bool before);

  // following used for well-balanced scheme
  bool use_wellbalance_static = false;    // flag to enable static wellbalance
  // flag to enable reconstructing perturbed primitive variables (less robust against
  // large deviations)
  bool use_wellbalance_static_reconst_perturb = false;
  // flag to enable dynamical well-balanced method by Kappeli & Mishra 2014, 2016
  bool use_wellbalance_dynamic = false;
  bool use_wb_x1 = false;    // flag for directions
  // closed inner radial wall under a USER inner-x1 boundary (set by a problem
  // generator, e.g. dhj problem/wall_closed): the x1 flux at the is face is computed
  // from the mirror of the interior-side state, exactly as for ix1_bc = reflect, so
  // it carries zero mass and zero advected energy whatever the ghost cells hold.
  bool wall_closed_ix1 = false;
  // <hydro>/wall_wb_onesided (reconstruct/wb_wall.hpp): with the x1 dynamic
  // WB scheme, the wall cell of a closed x1 wall (reflect inner/outer, or a user inner
  // face under wall_closed_ix1; every geometry) reconstructs its WB deviation one-sided
  // towards the interior, and the wall face takes the mirror state. Removes the
  // closed-wall odd-even v_r mode. Default true with WB x1 (hydro.cpp).
  bool wall_wb_onesided = false;
  // ONE-WAY (diode) outer radial face under a USER outer-x1 boundary (set by
  // a problem generator, e.g. dhj problem/top_bc = outflow1): where the interior-side
  // state at the ie+1 face moves INWARD (v_r < 0) the ghost-side state is replaced by
  // its mirror image, exactly as for ox1_bc = reflect, so that face carries zero mass
  // and zero advected energy (pressure only); where it moves outward the ghost-side
  // state is left as the boundary built it. Default false: nothing changes.
  bool diode_ox1 = false;
  // <block>/top_ghost_prim_copy (bvals/top_ghost_prim_copy.hpp), default false
  bool top_ghost_prim_copy = false;
  // shared seam flux: each panel-seam face is ONE Riemann problem
  // whose two states are the two panels' OWN interior-side reconstructions (exchanged as
  // face states, tangential velocity re-expressed on the receiver's basis), instead of
  // each panel's own solve against its resampled ghosts. CsSeamFaceStates (hydro_fluxes
  // .cpp) fills *pseamfs with the NEIGHBOUR's face state at every seam face.
  bool cs_seam_shared = false;
  MeshBoundaryValuesCC *pbval_fs = nullptr;
  DvceFaceFld5D<Real> *pseamfs = nullptr;
  void CsSeamFaceStates();
  void SeamFsExchange();
  // <hydro>/merge_lat_blockend = flat | exchange (hydro_fluxes.cpp
  // MlatBlockendStates): with exchange, a 'narrow' merged group next to an INTERNAL
  // MeshBlock face is no longer flattened; the neighbour sends the one cell of the group
  // beyond the ghost group (pbval_ml, seam_raw + seam_same_panel, record *pmlfs at the
  // faces js / je+1 / ks / ke+1), so every block forms the group PLM a one-block layout
  // forms. mlat_imask(m): bits 1/2/4/8 = x2 lo/hi, x3 lo/hi face is internal.
  bool mlat_exch = false;
  MeshBoundaryValuesCC *pbval_ml = nullptr;
  DvceFaceFld5D<Real> *pmlfs = nullptr;
  bool mlat_own_rec = false;
  DvceArray1D<int> mlat_imask;
  void MlatBlockendStates();
  // flag to enable local well-balanced method also in reconstructing rho
  bool use_wb_rho = false;
  // Radius (x1v, which IS the radius on the spherical grids) beyond which the dynamic
  // well-balanced x1 reconstruction is switched off cell by cell; 0 = never. The
  // hydrostatic background is a statement about a SUPPORTED atmosphere: over an
  // unsupported ambient medium (a uniform cold background above the star) the
  // background the stencil builds has nothing to do with the state, and the deviation
  // it reconstructs is the whole state. Above wb_rmax those cells take the plain
  // reconstruction and the plain -rho g source, exactly as wellbalance_dynamic = false.
  Real wb_rmax = 0.0;
  // Equipotential version of wb_rmax, set by a problem generator (no input key): cells
  // whose x1 well-balanced potential phicc_wb exceeds wb_phimax take the plain
  // reconstruction, exactly as above wb_rmax. Default +huge = never (bitwise unchanged).
  Real wb_phimax = 1.0e300;
  WBOption wb_option = isodensity;
  DvceArray5D<Real> u0wb;   // background conserved variables
  DvceArray5D<Real> w0wb;   // background primitive variables
  DvceFaceFld5D<Real> w0facewb;   // face-centered background primitive variables

  // Background gas pressure, evaluated ONCE from the static background (w0wb, w0facewb)
  // rather than per cell per stage. Under a general EOS p(d,e) is a root find, so asking
  // the EOS for the background pressure inside the reconstruction, the flux correction
  // and the coordinate source terms -- roughly twenty calls per cell per stage -- would
  // cost more than the rest of the well-balanced scheme put together. The background does
  // not evolve, so none of that work is ever different. See SetWbBackgroundPressure.
  DvceArray4D<Real> pwb;        // cell-centered background gas pressure
  DvceFaceFld4D<Real> pfacewb;  // face-centered background gas pressure

  // container to hold names of TaskIDs
  HydroTaskIDs id;

  // functions...
  void AssembleHydroTasks(std::map<std::string, std::shared_ptr<TaskList>> tl);
  // ...in "before_stagen_tl" list
  TaskStatus InitRecv(Driver *d, int stage);
  // ...in "stagen_tl" list
  TaskStatus CopyCons(Driver *d, int stage);
  TaskStatus Fluxes(Driver *d, int stage);
  TaskStatus SendFlux(Driver *d, int stage);
  TaskStatus RecvFlux(Driver *d, int stage);
  TaskStatus RKUpdate(Driver *d, int stage);
  TaskStatus HydroSrcTerms(Driver *d, int stage);
  TaskStatus ImplicitConduction(Driver *d, int stage);
  TaskStatus ImplicitTransverseConduction(Driver *d, int stage);
  TaskStatus MergeLatTask(Driver *d, int stage);
  TaskStatus SendU_OA(Driver *d, int stage);
  TaskStatus RecvU_OA(Driver *d, int stage);
  TaskStatus RestrictU(Driver *d, int stage);
  TaskStatus SendU(Driver *d, int stage);
  TaskStatus RecvU(Driver *d, int stage);
  TaskStatus SendU_Shr(Driver *d, int stage);
  TaskStatus RecvU_Shr(Driver *d, int stage);
  TaskStatus ApplyPhysicalBCs(Driver* pdrive, int stage);
  TaskStatus Prolongate(Driver* pdrive, int stage);
  TaskStatus ConToPrim(Driver *d, int stage);
  TaskStatus ConToPrimSplit(Driver *d, int stage);
  TaskStatus RTStrangSplit(Driver *d, int stage);
  // P4 (mhd/mhd_tracers.cpp): the floor-tracer pass, its drain, the x1 ghosts
  TaskStatus TracerSource(Driver *d, int stage);
  void FloorTracerDrain();
  void TracerX1Ghosts(bool set_w);
  void RTOpSplitBvals(bool recv_posted, bool repost);
  TaskStatus NewTimeStep(Driver *d, int stage);
  // ...in "after_stagen_tl" list
  TaskStatus ClearSend(Driver *d, int stage);
  TaskStatus ClearRecv(Driver *d, int stage);  // also in Driver::Initialize

  // CalculateFluxes function templated over Riemann Solvers
  template <Hydro_RSolver T>
  void CalculateFluxes(Driver *d, int stage);

  // first-order flux correction
  void FOFC(Driver *d, int stage);
  // <hydro>/dfloor_flux_limit (read only when named; default false): the outflow
  // limiter that keeps rho >= dfloor by construction (hydro_fofc.cpp); dfl_n counts the
  // limited cell-stages, dfl_dp[2] the x1 momentum x vol and the kinetic energy x vol
  // (made heat) DflMomentum took from them
  bool use_dfl = false;
  bool dfl_pass = true;   // dfloor_flux_pass: DflMomentum's P goes out by the floor flux
  Real dfl_n = 0.0, dfl_dp[3] = {0.0, 0.0, 0.0};   // (2: P a lighter cell did not take)
  MeshBoundaryValuesCC *pbval_dfl = nullptr, *pbval_dfs = nullptr;
  DvceArray5D<Real> dfl_th, dfl_thc;
  DvceFaceFld5D<Real> *pdfl_fs = nullptr;   // cubed sphere: the seam record
  DvceFaceFld4D<Real> *pdfl_f0 = nullptr;   // the mass fluxes before the limiter
  DvceArray5D<Real> dfl_g[4];   // DflMomentum: the P taken V/A; 3 donor rho
  DvceArray5D<Real> dfl_lay;     // layered: the interface faces' sums (dfloor_flux.cpp)
  DvceArray1D<int> dfl_sm;                  // cubed sphere: the seam faces of each block
  void DfloorFluxInit();
  void DfloorFluxLimit(Driver *d, int stage);
  void DflMomentum(const Real bdt);
  // <hydro>/vceil_phi: m_phi above rho vceil, floor share taken, L_z ledger (VphiCap)
  bool use_vcap = false;
  void VphiCap(const Real w);

  void AddGravFlux(const DvceFaceFld4D<Real> &phi0, DvceFaceFld5D<Real> &flx);
  void AddGravEtot(const DvceArray4D<Real> &phicc0, DvceArray5D<Real> &cons,
                   const int il, const int iu, const int jl, const int ju, const int kl,
                   const int ku);
  void RemoveGravEtot(const DvceArray4D<Real> &phicc0, DvceArray5D<Real> &cons,
                      const int il, const int iu, const int jl, const int ju,
                      const int kl, const int ku);

  // evaluate the background pressure from the static background state
  void SetWbBackgroundPressure();
  void BuildWBCache(const int jl, const int ju, const int kl, const int ku);
  // give the x1 well-balanced scheme its own potential (see phicc_wb above). Must be
  // called before the problem generator fills it, on EVERY start INCLUDING a restart:
  // the potential is not restart state.
  void EnableWBEffectivePotential();
  // fill it from host arrays with the shapes of phicc0 and phi0.x1f. Provided so that a
  // later milestone can hand over a profile built from a radiation module's initial
  // state instead of from a file; the problem generator may equally fill the Views in a
  // device kernel of its own.
  void SetWBEffectivePotential(const HostArray4D<Real> &phicc_in,
                               const HostArray4D<Real> &phix1f_in);
  void RemoveWbFlux(const DvceFaceFld4D<Real> &pfacewb, DvceFaceFld5D<Real> &flx);
  void AddWbVar(const DvceArray5D<Real> &varwb, DvceArray5D<Real> &var);
  void RemoveWbVar(const DvceArray5D<Real> &varwb, DvceArray5D<Real> &var);
    // the well-balanced reconstruction helpers: WbRecon (reconstruct/wb_recon.hpp)
    using WbRecon::getWBq0;
    //! The static overload takes `wb_option` explicitly, so that a caller which is
    //! itself static -- GridPiecewiseLinearX1, which a device kernel calls -- does not
    //! need an object, and so the kernel's lambda does not capture `this`. The member
    //! version below just supplies the object's own wb_option, leaving every existing
    //! call site unchanged.
    KOKKOS_INLINE_FUNCTION
    void getWBq0(const EOS_Data &eos, const int var,
                const Real &rho_im1, const Real &rho_i, const Real &rho_ip1,
                const Real &e_im1, const Real &e_i, const Real &e_ip1,
                const Real &phi_im1, const Real &phi_imh, const Real &phi_i,
                const Real &phi_iph, const Real &phi_ip1,
                Real &q0_im1, Real &q0_imh, Real &q0_i, Real &q0_iph,
                Real &q0_ip1) const {
      getWBq0(eos, wb_option, var, rho_im1, rho_i, rho_ip1, e_im1, e_i, e_ip1,
              phi_im1, phi_imh, phi_i, phi_iph, phi_ip1,
              q0_im1, q0_imh, q0_i, q0_iph, q0_ip1, -1.0, -1.0, -1.0);
    }

 private:
  MeshBlockPack* pmy_pack;  // ptr to MeshBlockPack containing this Hydro
};

// the flux-correction send/recv tasks of a cell-centred fluid, shared by Hydro and MHD
// (hydro_tasks.cpp)
TaskStatus SendFluxCC(MeshBlockPack *pp, MeshBoundaryValuesCC *pb,
                      DvceFaceFld5D<Real> &flx);
TaskStatus RecvFluxCC(MeshBlockPack *pp, MeshBoundaryValuesCC *pb,
                      DvceFaceFld5D<Real> &flx, int stage);

} // namespace hydro
#endif // HYDRO_HYDRO_HPP_
