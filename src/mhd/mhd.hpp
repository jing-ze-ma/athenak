#ifndef MHD_MHD_HPP_
#define MHD_MHD_HPP_
//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file mhd.hpp
// \brief definitions for MHD class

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
#include "mhd/xe_tracer.hpp"
#include "mhd/mhd_tracers.hpp"
#include "hydro/dual_energy.hpp"
#include "reconstruct/wb_recon.hpp"

// forward declarations
class EquationOfState;
class Coordinates;
class Viscosity;
class Resistivity;
class Conduction;
class SourceTerms;
class OrbitalAdvectionCC;
class OrbitalAdvectionFC;
class ShearingBoxCC;
class ShearingBoxFC;
class Driver;

// function ptr for user-defined MHD boundary functions enrolled in problem generator
namespace mhd {
using MHDBoundaryFnPtr = void (*)(int m, Mesh* pm, MHD* pmhd, DvceArray5D<Real> &u);
// <mhd>/fofc pgen-level default, the MHD mirror of hydro::fofc_pgen_default (hydro.hpp):
// false in the core; star_vet and box_convection set it true at static initialisation.
// An input that names the key is unchanged; a RESTART whose embedded input lacks the key
// keeps the old default (off).
inline bool fofc_pgen_default = false;
// <mhd>/etotgrav pgen-level support flag (hydro::etotgrav_pgen_default)
inline bool etotgrav_pgen_default = false;
}

// constants that enumerate MHD Riemann Solver options
enum class MHD_RSolver {advect, llf, hlle, hlld, lhlld, roe,   // non-relativistic
                        llf_sr, hlle_sr,                // SR
                        llf_gr, hlle_gr};                       // GR

//---------------------------------------------------------------------------------------
//! \struct MHDTaskIDs
// \brief container to hold TaskIDs of all mhd tasks

struct MHDTaskIDs {
  TaskID splitpre;
  TaskID trcsrc;
  TaskID splitpst;
  TaskID savest;
  TaskID irecv;
  TaskID copyu;
  TaskID flux;
  TaskID sendf;
  TaskID recvf;
  TaskID rkupdt;
  TaskID srctrms;
  TaskID impcnd;
  TaskID imptrc;
  TaskID sendu_oa;
  TaskID recvu_oa;
  TaskID restu;
  TaskID sendu;
  TaskID recvu;
  TaskID sendu_shr;
  TaskID recvu_shr;
  TaskID efld;
  TaskID sende;
  TaskID recve;
  TaskID ct;
  TaskID sendb_oa;
  TaskID recvb_oa;
  TaskID restb;
  TaskID sendb;
  TaskID recvb;
  TaskID sendb_shr;
  TaskID recvb_shr;
  TaskID bcs;
  TaskID prol;
  TaskID c2p;
  TaskID newdt;
  TaskID csend;
  TaskID crecv;
};

namespace hydro {class AmModule; struct WbAllCtx;}

namespace mhd {
//----------------------------------------------------------------------------------------
//! \class MHD

void CsSeamRelease();   // (mhd_cs_seam.cpp)

class MHD : public WbRecon {
 public:
  MHD(MeshBlockPack *ppack, ParameterInput *pin);
  ~MHD();
  template <class V> void DtRetryVisit(V &v);   // mhd_dtretry_visit.hpp (generated)

  // data
  ReconstructionMethod recon_method;
  MHD_RSolver rsolver_method;
  EquationOfState *peos;   // chosen EOS

  int nmhd;                // number of mhd variables (5/4 for ideal/isothermal EOS)
  int nscalars;            // number of passive scalars
  // the passive-tracer slot layout (mhd_tracers.hpp): user scalars, then
  // x_e (ixe), then the floor mass (ifltr, always last). nscalars counts all of them.
  TracerLayout tracers;
  // <mhd>/xe_tracer = true adds ONE passive scalar (index ixe) carrying
  // y = n_e/n_H (electrons per H nucleus; per mass), relaxed to Saha once per cycle
  // (mhd_tracers.cpp); the Ohmic/ambipolar eos paths then read it instead of Saha.
  bool xe_tracer = false;
  int ixe = -1;
  bool xe_init_pending = false;   // set z = Saha at the next ConToPrim (fresh start or
                                  // a restart file written without the tracer)
  xetracer::XeTracerParams xe_par;
  void XeTracerUpdate(Real dt, bool init);
  // <mhd>/floor_tracer = true adds ONE passive scalar (index ifltr, the
  // last slot) holding the mass density the density floors added (dfloor and the
  // Alfven floor, booked in Ideal/GeneralMHD::ConsToPrim). FloorTracerDrain removes it
  // once per cycle where the floor does not bind (rho > fltr_margin x rho_floor), at the
  // same velocity and specific internal energy, at most fltr_fmax of the cell mass per
  // cycle. fltr_dm/fltr_de: the drained mass/energy (volume integrated, HistSums of the
  // active cells) since the owner last zeroed them (dhj history Mdrain/Edrain).
  bool floor_tracer = false;
  // <mhd>/tracer_strang (default false, read only when named): the
  // per-cycle tracer pass (TracerSource) Strang-split, x_e relaxation dt/2 before and
  // dt/2 after, both called by the Driver INSIDE the RKG halves:
  // R(dt/2) Tr(dt/2) [ck(dt/2)] H [ck(dt/2)] Tr(dt/2) R(dt/2).
  // The floor-tracer drain (not a rate) runs in the first half only. false: the task in
  // "before_timeintegrator" (full dt, Lie). FRESH-start default true whenever
  // rkg_strang_fuse is on and a tracer exists (removes the O(dt) tracer-split error at
  // +0.5 % cost; mhd.cpp).
  bool trc_strang = false;
  void TracerSourceHalf(int half);
  int ifltr = -1;
  // <mhd>/dual_energy, floor_pay, floor_audit (hydro/dual_energy.hpp)
  fluid::DualEnergy dual;
  Real fltr_margin = 2.0, fltr_fmax = 0.01;
  Real fltr_dm = 0.0, fltr_de = 0.0;
  void FloorTracerDrain();
  // both tracers: radial ghosts at physical x1 boundaries get the edge cell's specific
  // tracer value (zero gradient in s/rho); u0 only, or u0 and w0
  void TracerX1Ghosts(bool set_w);
  DvceArray5D<Real> u0;    // conserved variables
  DvceArray5D<Real> w0;    // primitive variables
  DvceFaceFld4D<Real> b0;  // face-centered magnetic fields
  DvceArray5D<Real> bcc0;  // cell-centered magnetic fields
  // the cell's field on its unit tangents, (B.rhat, B.e_xi, B.e_eta), which every sweep
  // reconstructs (TangentField): one array for x2 and x3, so that both directions of a
  // panel are treated alike; bcc0 itself on the other grids
  DvceArray5D<Real> bcv;
  void TangentField();

  DvceArray5D<Real> coarse_u0;    // conserved variables on 2x coarser grid (for SMR/AMR)
  DvceArray5D<Real> coarse_w0;    // primitive variables on 2x coarser grid (for SMR/AMR)
  DvceFaceFld4D<Real> coarse_b0;  // face-centered B-field on 2x coarser grid

  // Derived thermodynamic variables (pressure, Gamma_1) for a general EOS. Evaluated once
  // per cell in ConsToPrim and reconstructed to interfaces, so the Riemann solvers never
  // call the EOS. Only allocated when the EOS is general; empty for an ideal gas.
  DvceArray5D<Real> wder;
  // Cached temperature, the warm start for the T(d,e) root find. Only allocated when the
  // EOS is general.
  DvceArray4D<Real> wtemp;
  DvceArray4D<Real> dfl_fv;   // <mhd>/dfloor_keep_velocity on the cubed sphere (as Hydro)

  // Objects containing boundary communication buffers and routines for u and b
  MeshBoundaryValuesCC *pbval_u;
  MeshBoundaryValuesFC *pbval_b;
  // layered cubed sphere: the x1_wide twins of pbval_u, pbval_b (LayerBV::SeamCorners)
  MeshBoundaryValuesCC *pbval_uw = nullptr;
  MeshBoundaryValuesFC *pbval_bw = nullptr;
  MHDBoundaryFnPtr MHDBoundaryFunc[6];

  // Orbital advection and shearing box BCs
  OrbitalAdvectionCC *porb_u = nullptr;
  OrbitalAdvectionFC *porb_b = nullptr;
  ShearingBoxCC *psbox_u = nullptr;
  ShearingBoxFC *psbox_b = nullptr;

  // Object(s) for extra physics (viscosity, resistivity, thermal conduction, srcterms)
  Viscosity *pvisc = nullptr;
  Resistivity *presist = nullptr;
  Conduction *pcond = nullptr;
  SourceTerms *psrc = nullptr;

  // following only used for time-evolving flow
  DvceArray5D<Real> u1;       // conserved variables, second register
  DvceFaceFld4D<Real> b1;     // face-centered magnetic fields, second register
  DvceFaceFld5D<Real> uflx;   // fluxes of conserved quantities on cell faces
  DvceArray5D<Real> rhof;     // as Hydro::rhof
  DvceEdgeFld4D<Real> efld;   // edge-centered electric fields (fluxes of B)
  // temporary variables used to store face-centered electric fields returned by RS
  DvceArray4D<Real> e3x1, e2x1;
  DvceArray4D<Real> e1x2, e3x2;
  DvceArray4D<Real> e2x3, e1x3;
  Real dtnew;
  // The cell that set dtnew, and its state, for the `### dt COLLAPSE` report in
  // Mesh::NewTimeStep. Mirror of the hydro machinery in hydro.hpp: a dt set by the fast
  // speed says nothing about WHERE, and on an MHD run the usual answer is one cell whose
  // beta has gone to nothing. Filled by one extra single-cell kernel, and only when
  // dtnew has just collapsed (or on the first call), so a healthy run pays nothing.
  int dtnew_m = -1, dtnew_k = -1, dtnew_j = -1, dtnew_i = -1;
  static constexpr int ndtdiag = 10;
  DualArray1D<Real> dt_diag;   // r, rho, T, p, |B|^2, beta, v1, v2, v3, cf
  bool dt_diag_valid = false;
  Real dtnew_prev = -1.0;
  // <mhd>/rad_signal_speed: the CFL fast speed takes the radiation-modified sound speed
  // of the VET field in optically thick cells (mhd_newdt.cpp; the MHD form of
  // <hydro>/rad_signal_speed). Default on with an implicit VET transport.
  bool rad_signal_speed = false;
  bool rss_diff = false, rss_phase = false;   // (hydro.hpp)
  Real dfc_key = 0.0;   // <mhd>/dt_floor_courant (hydro_newdt.cpp)

  // following used for time derivatives in computation of jcon
  bool wbcc_saved = false;
  DvceArray5D<Real> wsaved;
  DvceArray5D<Real> bccsaved;

  // following used for FOFC algorithm
  DvceArray4D<bool> fofc;  // flag for each cell to indicate if FOFC is needed
  bool use_fofc = false;   // flag to enable FOFC
  // Per-cell count of FOFC flags, for the `mhd_fofc` output variable: incremented by
  // one in every stage in which the cell was flagged, so a dump answers "WHERE did FOFC
  // fire", which the scalar <output>/file_type=log column cannot. Allocated only when
  // use_fofc is true, and RESET TO ZERO each time the output variable is loaded, so a
  // dump holds the flags accumulated since the previous dump of it. Not carried in
  // restart files.
  DvceArray4D<Real> fofc_cnt;
  // <mhd>/fofc_flag_exchange (utils/fofc_flags.hpp, default true)
  MeshBoundaryValuesCC *pbval_fofc = nullptr;
  DvceArray5D<Real> fofc_x;
  FofcReport fofc_rep;     // <mhd>/fofc_report (diagnostic, read only when named)
  // <mhd>/fofc_rsolver = llf (default) | hlle -- which SINGLE-STATE solver the
  // first-order fallback uses. LLF is the most diffusive and the traditional FOFC
  // fallback; HLLE restores the contact-adjacent accuracy at a small cost in
  // robustness, and is the same solver the cubed-sphere low-beta fallback already
  // drops to. Non-relativistic only: there is no single-state HLLE for SR/GR MHD.
  bool fofc_hlle = false;

  // CUBED SPHERE: use the GS07 upwind corner EMF instead of the plain four-face average.
  // Needs the gnomonic cell-centred EMF, e_cc_3d_cs in mhd_corner_e.cpp.
  bool use_bs_emf = false;
  // <mhd>/emf_smooth (read only when named; < 0 = off): smooth GS07 corner
  // EMF upwind weights, see EmfSmoothW in mhd_corner_e.cpp
  Real emf_smooth = -1.0;
  // <mhd>/emf_scheme = gs07 (default) | uct | uct_hlld (read only when named; mhd.cpp):
  // UCT-HLL / UCT-HLLD corner EMF (Mignone & Del Zanna 2021) inside MHD::CornerE.
  // uct1/uct2/uct3 hold, per x1/x2/x3 face: 0 a^L (a^R = 1 - a^L), 1 d^L, 2 d^R, then the
  // a-weighted velocity of the face frame: 3 v_n, 4 v_t1, 5 v_t2 (UctFaceStore)
  // FRESH-start default uct_hlld with rsolver = hlld | lhlld where supported
  // (recipe::NewDefaults, mhd.cpp); a restart whose input lacks the key: gs07.
  bool emf_uct = false;
  bool emf_uct_hlld = false;
  DvceArray5D<Real> uct1, uct2, uct3;
  // <mhd>/cs_seam_mhd = shared_o (cubed sphere, emf_scheme = uct | uct_hlld): each
  // seam face is one Riemann problem on both panels' own PLM states, and the
  // seam-edge / cube-vertex EMFs are the sum of each panel's own-grid parts
  // (mhd_cs_seam.cpp). Fresh-start default on the cubed sphere (mhd.cpp).
  bool cs_seam_mhd = false;
  // the spherical-polar theta wrap: the same shared face states (x2 faces, no basis
  // transform), recorded by the x2 sweep's first pass (MhdFluxes)
  bool sp_seam_mhd = false;
  // <mhd>/wrap_check (read only when named; sp_seam_mhd, one MeshBlock along x2): the
  // largest difference of the wrap's two sides, x2 fluxes and EMFs (WrapCheck)
  bool wrap_check = false;
  MeshBoundaryValuesCC *pbval_fs = nullptr;
  MeshBoundaryValuesCC *pbval_us = nullptr;
  DvceFaceFld5D<Real> *pseamfs = nullptr;
  DvceFaceFld5D<Real> *pusown = nullptr;
  DvceFaceFld5D<Real> *pusnbr = nullptr;
  int cs_seam_nfs = 0;
  void CsSeamInit(ParameterInput *pin);
  void CsSeamFaceStates();
  void SeamFsExchange();
  void WrapCheck(const bool emf);
  void SpWrapUct();
  void UctSeamOwnSide();
  void CsVertexEmf3();
  // <mhd>/cs_seam_emf_exchange (cubed sphere, GS07 corner EMF, more than one MeshBlock;
  // default true): CornerE's upwind sides see the shared seam mass flux in ghost rows too
  bool cs_seam_emf_x = false;
  void CsSeamEmfXInit(ParameterInput *pin);
  void CsSeamEmfX();
  void SeamXRecord();
  void CsSeamResist(const DvceFaceFld4D<Real> &b0, const DvceArray4D<Real> &eta,
                    const DvceEdgeFld4D<Real> &jnorm, DvceEdgeFld4D<Real> &efld_);
  // Rusanov face-field dissipation on e2 in the polar rows // plain 4-face average corner
  // EMF (Balsara-Spicer) on ANY grid
  bool use_polar_emf_diss = false;

  // CUBED SPHERE: plasma beta below which the flux falls back from HLLD to HLLE, per
  // FACE. <= 0 disables it. See rsolvers/cs_lowbeta_fallback.hpp for why this exists.
  Real cs_lowbeta_fallback = 0.0;


  // following only used for including time-independent gravity in the conserved energy
  // equation
  bool use_etotgrav = false;   // flag to enable etotgrav
  DvceFaceFld4D<Real> phi0;     // face-centered gravitational potential energy
  DvceArray4D<Real> phicc0;     // cell-centered gravitational potential energy
  // the potential the x1 well-balanced scheme (BuildWBCache and the x1 WB
  // reconstruction) sees: the TRUE potential (these ARE phicc0 / phi0.x1f, shallow
  // copies) unless EnableWBEffectivePotential gives it its own, e.g. the effective
  // potential of g - a_rad_ref that <rad_vet>/force_reference = wb_arad needs. Mirror of
  // Hydro::phicc_wb (m1-mhd).
  bool use_phi_wb = false;
  DvceArray4D<Real> phicc_wb;    // cell-centered potential seen by the x1 WB scheme
  DvceArray4D<Real> phi_wb_x1f;  // x1-face potential seen by the x1 WB scheme
  DvceArray5D<Real> wbq0;       // per-cell well-balanced background (BuildWBCache)
  DvceArray1D<Real> wbg_cnt;    // flattened walks: stellar, floor cells (CLEAN FALLBACK)
  // <mhd>/wb_dirs = all (hydro/hydro_wball.hpp, the shared routines)
  bool wb_all = false;
  DvceArray5D<Real> wbq2, wbq3, wbw;
  DvceArray5D<Real> wbam_u, wbam_w;
  DvceFaceFld5D<Real> *wbam_f = nullptr;
  hydro::WbAllCtx WbCtx();
  void BuildWBCacheAll();
  void AddWbGravity(const Real bdt, const bool with_x1);
  bool wb_guard_ideal = false;  // <mhd>/wb_guard_ideal (mhd.cpp)
  bool wb_clamp_ideal = false;  // <mhd>/wb_clamp_ideal (mhd.cpp)
  // Set by the restart reader when the file carried BOTH general-EOS caches (wtemp and
  // the derived p, Gamma_1). The very first ConToPrim of a restarted run must then not
  // re-derive them -- the inversion is not idempotent and would move them by a few ULP,
  // which is enough to make the restart stop being a bitwise continuation. Cleared by
  // that call; see GeneralMHD::ConsToPrimFrozen.
  bool c2p_freeze_derived = false;
  // The internal energy w0(IEN) the restart file carried (pgen/pgen.hpp kEintRstMagic).
  // The frozen first ConToPrim puts it into w0 and leaves u0(IEN) as the file had it;
  // then released. Empty (and c2p_eint_rst false) otherwise.
  bool c2p_eint_rst = false;
  DvceArray4D<Real> eint_rst;
  DvceArray5D<Real> w0v_rst;   // ... and w0's density and velocities, as Hydro::w0v_rst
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
  // set by Resistivity::RKGCoeff under <mhd>/rkg_lean for the intermediate RKG
  // super-stages: no conserved-variable halo exchange (InitRecv/SendU/RecvU skip u0)
  bool rkg_skip_u = false;
  bool c2p_split = false;   // true while the operator-split ConToPrim task runs
  // split_bval_fast (MHD): the MHD twin of the hydro energy-only refresh
  // after the operator-split source (see mhd_splitbval.cpp). sbf_s = u0 at the input of
  // the first ConToPrim after the last u0 refresh (RK stage, RKG super-stage or split).
  bool sbf_on = false;
  bool sbf_want = false;
  bool sbf_valid = false;
  DvceArray5D<Real> sbf_s;
  std::int64_t sbf_nfast = 0, sbf_nfull = 0;
  bool SplitBvalFastOK();
  void SplitBvalSnap();
  // >= 0 while Resistivity::ConToPrimRKG runs: the weight of this super-
  // stage's IEN change in the state the RKG super-step ends with (1: ConToPrimRKG adds
  // the change to every register of the recurrence); the IDN change is carried in full
  Real c2p_wt_rkg = -1.0;
  DvceArray2D<Real> c2p_acc;
  DvceArray4D<Real> c2p_ref_e, c2p_ref_d;
  void EnableC2PTrack();
  void C2PTrack(Driver *pdrive, int stage, bool before);

  // following used for well-balanced scheme
  bool use_wellbalance_static = false;    // flag to enable static wellbalance
  // the angular-momentum module (hydro/hydro_am.hpp; nullptr unless one of
  // <mhd>/am_transport | am_vector | frame_omega is named)
  hydro::AmModule *pam = nullptr;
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
  // <mhd>/dfloor_flux_limit: the outflow limiter of <hydro> (hydro.hpp, dfloor_flux.cpp)
  bool use_dfl = false, dfl_wall = false;
  Real dfl_n = 0.0, dfl_dp[2] = {0.0, 0.0};
  MeshBoundaryValuesCC *pbval_dfl = nullptr, *pbval_dfs = nullptr;
  DvceArray5D<Real> dfl_th, dfl_thc;
  DvceFaceFld5D<Real> *pdfl_fs = nullptr;
  DvceFaceFld4D<Real> *pdfl_f0 = nullptr;
  DvceArray5D<Real> dfl_lay;     // layered: the interface faces' sums (dfloor_flux.cpp)
  DvceArray1D<int> dfl_sm;
  void DfloorFluxInit();
  // the arrays that live only within a flux stage or a super-step (rad_vet's mem_arena)
  template <class V> void FluxScratch(V &&v) {
    if (rsolver_method != MHD_RSolver::advect) {   // (it leaves IEN's fluxes zero)
      v(uflx.x2f, "uflx.x2f");
      v(uflx.x3f, "uflx.x3f");
    }
    for (auto *e : {&e3x1, &e2x1, &e1x2, &e3x2, &e2x3, &e1x3, &e1_cc, &e2_cc, &e3_cc,
                    &efld.x1e, &efld.x2e, &efld.x3e}) v(*e, "EMF");
    for (auto *e : {&uct1, &uct2, &uct3}) v(*e, "uct");
    v(wbq0, "wbq0");
    v(utest, "utest");
    v(bcctest, "bcctest");
    v(rhof, "rhof");
    for (auto *r : {pseamfs, pdfl_fs}) {
      if (r == nullptr) continue;
      v(r->x2f, "flux record x2f");
      v(r->x3f, "flux record x3f");
    }
  }
  void DfloorFluxLimit(Driver *d, int stage);
  void DflMomentum(const Real bdt);
  // <mhd>/wall_wb_onesided: as <hydro>/wall_wb_onesided (hydro.hpp,
  // reconstruct/wb_wall.hpp), the same helper; default true on a FRESH start with WB x1
  bool wall_wb_onesided = false;
  // ONE-WAY (diode) outer radial face under a USER outer-x1 boundary (set by
  // a problem generator, e.g. dhj problem/top_bc = outflow1): where the interior-side
  // state at the ie+1 face moves INWARD (v_r < 0) the ghost-side state is replaced by
  // its mirror image, exactly as for ox1_bc = reflect, so that face carries zero mass
  // and zero advected energy (pressure only); where it moves outward the ghost-side
  // state is left as the boundary built it. Default false: nothing changes.
  bool diode_ox1 = false;
  // (dhj <mhd>/top_bc_bt = sourcesurface): at a diode-closed (inflow) top
  // face the mirrored right state takes B_t ODD (B_t = 0 on the face, as the ghosts)
  bool diode_ox1_btodd = false;
  // (dhj <mhd>/top_bc_bt = charout): at a diode-closed (inflow) top face the
  // mirrored right state takes the tangential velocity v_t = -sgn(B_r) B_t/sqrt(rho)
  // (incoming Alfven characteristic zero, as the ghosts)
  bool diode_ox1_charout = false;
  // <block>/top_ghost_prim_copy (bvals/top_ghost_prim_copy.hpp), default false
  bool top_ghost_prim_copy = false;
  // ... and under MHD, the CONDUCTING wall (set by the dhj problem with wall_closed):
  // the edge EMFs tangential to the is face of the user inner x1 boundary are 0 (ideal
  // and resistive), so B_r on the wall is held, and the Riemann mass+energy fluxes are 0
  // (no Poynting flux; v_n = 0 already removes the advected part). Mirror as legacy.
  bool wall_conducting_ix1 = false;
  // <mhd>/wall_conducting : what a REFLECTING face is for the field.
  // 0 off legacy (wall edge EMFs as the corner / resistive EMF give them)
  // 1 resistive the RESISTIVE tangential edge EMF and the resistive Poynting
  // flux are 0 on reflect faces (ideal MHD is bitwise unchanged)
  // 2 full DEFAULT: also the IDEAL tangential edge EMF and the
  // Riemann mass+energy fluxes (perfectly conducting wall at rest:
  // no Poynting flux at all)
  int wall_conducting = 2;
  bool any_reflect_face = false;   // some mesh face is reflect (host, set in the ctor)
  // flag to enable local well-balanced method also in reconstructing rho
  bool use_wb_rho = false;
  // Radius (x1v, which IS the radius on the spherical grids) beyond which the dynamic
  // well-balanced x1 reconstruction is switched off cell by cell; 0 = never. The
  // hydrostatic background is a statement about a SUPPORTED atmosphere: over an
  // unsupported ambient medium (a uniform cold background above the star) the
  // background the stencil builds has nothing to do with the state, and the deviation
  // it reconstructs is the whole state. Above wb_rmax those cells take the plain
  // reconstruction and the plain -rho g source, exactly as wellbalance_dynamic = false.
  // Mirror of Hydro::wb_rmax; see the note there.
  Real wb_rmax = 0.0;
  // cells whose x1 WB potential exceeds it take plain PLM (Hydro::wb_phimax;
  // wb_dirs = all: w = 0). 1e300 = never. Set by the pgen.
  Real wb_phimax = 1.0e300;
  WBOption wb_option;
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
  MHDTaskIDs id;

  // functions...
  void SetSaveWBcc();
  void AssembleMHDTasks(std::map<std::string, std::shared_ptr<TaskList>> tl);
  // ...in "before_timeintegrator" task list
  TaskStatus SaveMHDState(Driver *d, int stage);
  // ...in "before_stagen_tl" task list
  TaskStatus InitRecv(Driver *d, int stage);
  // ...in "stagen_tl" task list
  TaskStatus CopyCons(Driver *d, int stage);
  TaskStatus Fluxes(Driver *d, int stage);
  TaskStatus SendFlux(Driver *d, int stage);
  TaskStatus RecvFlux(Driver *d, int stage);
  TaskStatus RKUpdate(Driver *d, int stage);
  TaskStatus MHDSrcTerms(Driver *d, int stage);
  TaskStatus ImplicitConduction(Driver *d, int stage);
  TaskStatus ImplicitTransverseConduction(Driver *d, int stage);
  TaskStatus SendU_OA(Driver *d, int stage);
  TaskStatus RecvU_OA(Driver *d, int stage);
  TaskStatus RestrictU(Driver *d, int stage);
  TaskStatus SendU(Driver *d, int stage);
  TaskStatus RecvU(Driver *d, int stage);
  TaskStatus SendU_Shr(Driver *d, int stage);
  TaskStatus RecvU_Shr(Driver *d, int stage);
  TaskStatus CornerE(Driver *d, int stage);
  TaskStatus EField(Driver *d, int stage);
  TaskStatus SendE(Driver *d, int stage);
  TaskStatus RecvE(Driver *d, int stage);
  TaskStatus CT(Driver *d, int stage);
  TaskStatus SendB_OA(Driver *d, int stage);
  TaskStatus RecvB_OA(Driver *d, int stage);
  TaskStatus RestrictB(Driver *d, int stage);
  TaskStatus SendB(Driver *d, int stage);
  TaskStatus RecvB(Driver *d, int stage);
  TaskStatus SendB_Shr(Driver *d, int stage);
  TaskStatus RecvB_Shr(Driver *d, int stage);
  TaskStatus ApplyPhysicalBCs(Driver* pdrive, int stage);
  TaskStatus Prolongate(Driver* pdrive, int stage);
  TaskStatus ConToPrim(Driver *d, int stage);
  TaskStatus RTStrangSplit(Driver *d, int stage);
  TaskStatus TracerSource(Driver *d, int stage);
  void RTOpSplitBvals();
  TaskStatus NewTimeStep(Driver *d, int stage);
  // ...in "after_stagen_tl" task list
  TaskStatus ClearSend(Driver *d, int stage);
  TaskStatus ClearRecv(Driver *d, int stage);  // also in Driver::Initialize

  // CalculateFluxes function templated over Riemann Solvers
  template <MHD_RSolver T>
  void CalculateFluxes(Driver *d, int stage);

  // first-order flux correction
  void FOFC(Driver *d, int stage);

  DvceArray5D<Real> utest, bcctest;  // scratch arrays for FOFC

    void PolarAzimuthalAverageEr(void);
    // zero the edge EMFs of `e` tangential to the reflect faces (refl) and/or to the is
    // face of a user inner x1 boundary (usr_ix1); mhd_corner_e.cpp
    void WallEmfZero(DvceEdgeFld4D<Real> &e, const bool refl, const bool usr_ix1);
    // Riemann mass, energy, scalar fluxes 0 on the same faces (wall_conducting = full;
    // dhj conducting)
    void WallFluxZero(const bool refl, const bool usr_ix1);
    DvceArray1D<Real> inner_local;
    DvceArray1D<Real> outer_local;
    // per-MeshBlock partial sums for the polar average, so the reduction can be spread
    // over (block, radius) instead of radius alone. Members, not locals, to keep the
    // polar average from allocating four Views on every call.
    DvceArray2D<Real> polar_part_in;
    DvceArray2D<Real> polar_part_out;
    DvceArray2D<Real>::HostMirror polar_inner_h;
    DvceArray2D<Real>::HostMirror polar_outer_h;
    DvceArray2D<int> polar_row;   // each MeshBlock's x1 row and phi cells (polar average)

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
    // the x1 well-balanced scheme's own potential (see phicc_wb); on EVERY start incl. a
    // restart, before the problem generator fills it. Mirror of the Hydro methods.
    void EnableWBEffectivePotential();
    void SetWBEffectivePotential(const HostArray4D<Real> &phicc_in,
                                 const HostArray4D<Real> &phix1f_in);
    void RemoveWbFlux(const DvceFaceFld4D<Real> &pfacewb, DvceFaceFld5D<Real> &flx);
    void AddWbVar(const DvceArray5D<Real> &varwb, DvceArray5D<Real> &var);
    void RemoveWbVar(const DvceArray5D<Real> &varwb, DvceArray5D<Real> &var);
    // the well-balanced reconstruction helpers: WbRecon (reconstruct/wb_recon.hpp)

 private:
  MeshBlockPack* pmy_pack;   // ptr to MeshBlockPack containing this MHD
  // temporary variables used to store face-centered electric fields returned by RS
  DvceArray4D<Real> e1_cc, e2_cc, e3_cc;
};

} // namespace mhd
#endif // MHD_MHD_HPP_
