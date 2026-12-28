#ifndef MESH_MESH_HPP_
#define MESH_MESH_HPP_
//========================================================================================
// Athena++K astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file mesh.hpp
//! \brief defines Mesh class.
//! The Mesh is the overall grid structure, which is divided into local patches called
//! MeshBlocks (potentially on different levels) that tile the entire domain. MeshBlocks
//! are grouped together into MeshBlockPacks for better performance on GPUs.

#include <cstdint>  // int32_t
#include <memory>
#include <string>
#include <vector>

#include "athena.hpp"
#include "coordinates/grid_stretch.hpp"
#include "mesh/nghbr_index.hpp"

// Define following structure before other "include" files to resolve declarations
//----------------------------------------------------------------------------------------
//! \struct RegionSize
//! \brief physical size in a Mesh or a MeshBlock

struct RegionSize {
  Real x1min, x2min, x3min;
  Real x1max, x2max, x3max;
  Real dx1, dx2, dx3;       // (uniform) grid spacing
};

//----------------------------------------------------------------------------------------
//! \struct RegionIndcs
//! \brief Cell indices and number of active and ghost cells in a Mesh or a MeshBlock

//! EVERY MEMBER IS ZERO INITIALISED, and that is not cosmetic: restart.cpp STEP 1 writes
//! `mesh_indcs` and `mb_indcs` to the file as raw structs, while the coarse-cell fields
//! `cnx1..cke` are only ever assigned on a MULTILEVEL mesh. On a uniform grid they were
//! indeterminate, so every restart file carried ~21 bytes of whatever had been on the
//! stack and two runs of the same binary wrote DIFFERENT files -- harmless to a restart
//! (the reader takes the coarse indices from the input) but it put uninitialised memory
//! on disk and made a byte-for-byte restart regression test impossible (tests_r7 B.2a).
struct RegionIndcs {
  int ng = 0;                   // number of ghost cells
  int nx1 = 0, nx2 = 0, nx3 = 0;  // number of active cells (not including ghost zones)
  int is = 0, ie = 0, js = 0, je = 0, ks = 0, ke = 0;   // indices of ACTIVE cells
  int cnx1 = 0, cnx2 = 0, cnx3 = 0;  // number of active coarse cells (not including gzs)
  int cis = 0, cie = 0, cjs = 0, cje = 0, cks = 0, cke = 0;  // ACTIVE coarse cells
};

//----------------------------------------------------------------------------------------
//! \struct NeighborBlock
//! \brief Information about neighboring MeshBlocks stored as 2D DualArray in MeshBlock

struct NeighborBlock {
  int gid;     // global ID
  int lev;     // logical level
  int rank;    // MPI rank
  int dest;    // index of recv buffer in target NeighborBlocks
  int panel;   // panel ID
  int polar;   // 1 = polar boundary; -1 = otherwise
};

//----------------------------------------------------------------------------------------
//! \struct LogicalLocation
//! \brief logical location and level of MeshBlock stored as POD
//! lx1/2/3 = logical location in x1/2/3 = index in array of nodes at current level
//! WARNING: values of lx? can exceed the range of std::int32_t with >30 levels
//! of AMR, even if the root grid consists of a single MeshBlock, since the corresponding
//! max index = 1*2^31 > INT_MAX = 2^31 -1 for most 32-bit signed integer types

struct LogicalLocation {
  std::int32_t lx1, lx2, lx3, level, panel;
};

//----------------------------------------------------------------------------------------
//! \struct EventCounters
//! \brief stores various counters used as diagnostics throughout the code

// Counters are 64-bit: they accumulate per-launch (per-rank, int) kernel counts over all
// cycles between two event-log outputs and overflowed int32 on long runs.
struct EventCounters {
  std::int64_t nfofc, neos_dfloor, neos_efloor, neos_tfloor, neos_vceil, neos_fail;
  std::int64_t maxit_c2p;
  // Cells whose tabulated (rho,e) -> T inversion had to be CLAMPED to the table's own
  // lowest or highest tabulated temperature, because the energy handed to it lies
  // outside the tabulated range at that density (EOSTable::ClampLogT). Not a floor:
  // it says the state has left the EOS, and without the clamp the root find pins on
  // its own bracket three decades outside the table and returns a saturated
  // temperature and sound speed that no longer depend on e at all.
  std::int64_t neos_tclamp;
  // Cells whose FLOORED state was rebuilt from a TEMPERATURE, under
  // <block>/efloor_as_tfloor: e was set to e(rho,T) for the T the floors and the table
  // clamp left, so that re-inverting the cell returns that same T and the cached p,
  // Gamma_1 and sound speed belong to the energy the cell actually carries. Counted
  // separately from neos_efloor because it is a repair OF a floor, not a floor.
  std::int64_t neos_tset;
  // Energy density CREATED by the internal-energy/pressure floor since the counters were
  // last reset, summed over cells (code units, not volume weighted -- a cell count's
  // worth of erg/cm^3). A floor that fires is only a diagnostic; a floor that fires
  // while donating a large energy is the run being driven by its own repair.
  Real efloor_de;
  // Kinetic energy density the VELOCITY CEILING removed from the conserved total since
  // the counters were last reset, summed over cells the same way efloor_de is. HYDRO
  // only: the general-MHD and ideal-MHD inversions have no accumulator for it.
  Real vceil_de;
  // F4: kinetic energy density <hydro>/dfloor_keep_velocity removed from
  // the total energy (sum over cells of (1 - fv^3) KE, not volume weighted, general
  // hydro EOS, off the cubed sphere), since the last row
  Real dfloor_ke;
  // s3c: mass and energy the hydro inversions' floors created, sum over active cells of
  // vol x (u_new - u_old), this rank, since the start of the run (never reset by the
  // event log; a discarded attempt's part is rolled back, dtretry::CounterKeep)
  Real flr_dm_v, flr_de_v;
  // and the active cells the hydro density floor raised (all conversions; CLEAN FALLBACK)
  Real flr_dn;
  // the density floor / velocity ceiling cells' mass and the energy E_rad does not pay
  // there (DualEnergy::Post), this rank, since the star_drive ledger last took them
  Real drv_dm, drv_de;
  // the FOFC cell-stages of the event-log rows written so far, this rank (nfofc counts
  // since the last row): the run total is nfofc_run + nfofc
  std::int64_t nfofc_run;
  // F4: <rad_vet> solver/limiter totals since the start of this run (or
  // restart), filled at each event-log output (RadiationVet::EventTotals)
  static constexpr int kNVetTot = 13;
  bool veton;
  Real vettot[kNVetTot];
  EventCounters() : nfofc(0), neos_dfloor(0), neos_efloor(0), neos_tfloor(0),
                    neos_vceil(0), neos_fail(0), maxit_c2p(0), neos_tclamp(0),
                    neos_tset(0), efloor_de(0.0), vceil_de(0.0), dfloor_ke(0.0),
                    flr_dm_v(0.0), flr_de_v(0.0), flr_dn(0.0), drv_dm(0.0), drv_de(0.0),
                    nfofc_run(0),
                    veton(false), vettot{} {}
};

//----------------------------------------------------------------------------------------
//! \struct PanelNeighbors
//! \brief stores connectivity table
//!
// NOTE ON AXES. On the cubed sphere x1 is the RADIAL direction, matching
// CoordSphericalPolar, and the two PANEL-TANGENTIAL axes are x2 (xi) and x3 (eta). A
// panel seam therefore permutes and reflects x2 and x3 only; x1 is never touched by
// one. The two tangential axes are named `a` (= x2) and `b` (= x3) throughout the
// panel tables below, deliberately NOT `x1`/`x2`, which would read as mesh axes (and
// reversing the radial index across a seam is the error such a reading produces).
// Face ordering everywhere in the panel tables: 0:-x2, 1:+x2, 2:-x3, 3:+x3.

struct PanelNeighbors {
  int nb_panel;   // neighbor panel id (0-6)
  int nb_face;    // which face of neighbor we enter (0:-x2, 1:+x2, 2:-x3, 3:+x3)
  int rev_ax;     // whether along-edge index is reversed (0/1)
  int swap_ax;    // whether to swap the two tangential axes a,b (0/1)
};

struct PanelBoundaries {
  int swap_ax;    // whether to swap the two tangential axes a,b (0/1)
  int rev_a;      // whether (after being swapped) the a = x2 index is reversed (0/1)
  int rev_b;      // whether (after being swapped) the b = x3 index is reversed (0/1)
  int end_face;   // which face of the starting panel (0:-x2, 1:+x2, 2:-x3, 3:+x3)
};

//----------------------------------------------------------------------------------------
//! \fn GetPanelBoundary
//! \brief How panel `ps` meets panel `pe`: whether the two tangential axes swap, and
//! whether either index reverses.
//!
//! A FREE function, not a member of Mesh, and deliberately so: every caller is a device
//! kernel, and reaching it through `pmy_pack->pmesh->` made the lambda capture `this` and
//! dereference a host pointer on the device -- which hipcc warns about
//! (-Wgpu-maybe-wrong-side) and which is an illegal access on any GPU that does not share
//! memory with the host. It reads nothing but its two arguments, so it never needed to be
//! a member. See also cubed_sphere::PanelTangents, which is a free function for the same
//! reason.
KOKKOS_INLINE_FUNCTION
constexpr PanelBoundaries GetPanelBoundary(int ps, int pe) {
  constexpr PanelBoundaries table[6][6] = {
    // … your SAME initializer …
      // [i][j]: transforming from i panel to j panel
      // panel 0:
      {
        {0, 0, 0, -1}, // 00
        {0, 0, 0, 1},  // 01
        {0, 0, 0, -1}, // 02
        {0, 0, 0, 3},  // 03
        {0, 0, 0, 0},  // 04
        {0, 0, 0, 2}   // 05
      },

      // panel 1:
      {
        {0, 0, 0, 0},  // 10
        {0, 0, 0, -1}, // 11
        {0, 0, 0, 1},  // 12
        {1, 1, 0, 3},  // 13
        {0, 0, 0, -1}, // 14
        {1, 0, 1, 2}   // 15
      },

      // panel 2:
      {
        {0, 0, 0, -1}, // 20
        {0, 0, 0, 0},  // 21
        {0, 0, 0, -1}, // 22
        {0, 1, 1, 3},  // 23
        {0, 0, 0, 1},  // 24
        {0, 1, 1, 2}   // 25
      },

      // panel 3:
      {
        {0, 0, 0, 2},  // 30
        {1, 0, 1, 1},  // 31
        {0, 1, 1, 3},  // 32
        {0, 0, 0, -1}, // 33
        {1, 1, 0, 0},  // 34
        {0, 0, 0, -1}  // 35
      },

      // panel 4:
      {
        {0, 0, 0, 1},  // 40
        {0, 0, 0, -1}, // 41
        {0, 0, 0, 0},  // 42
        {1, 0, 1, 3},  // 43
        {0, 0, 0, -1}, // 44
        {1, 1, 0, 2}   // 45
      },

      // panel 5:
      {
        {0, 0, 0, 3},  // 50
        {1, 1, 0, 1},  // 51
        {0, 1, 1, 2},  // 52
        {0, 0, 0, -1}, // 53
        {1, 0, 1, 0},  // 54
        {0, 0, 0, -1}   // 55
      }
  };
  return table[ps][pe];
}

// Forward declarations required due to recursive definitions amongst mesh classes
class MeshBlock;
class MeshBlockPack;
class LayerBV;
class MeshBlockTree;
class Mesh;

#include "parameter_input.hpp"
#include "meshblock.hpp"
#include "meshblock_pack.hpp"
#include "meshblock_tree.hpp"
#include "mesh_refinement.hpp"

//----------------------------------------------------------------------------------------
//! \struct PanelEdgeMap
//! \brief How a cubed-sphere EDGE direction looks from the neighbouring panel.
//!
//! Everything a mixed-level cross-panel diagonal needs. Three things differ across a
//! seam, and all three matter at a level boundary:
//!
//! * the OFFSETS pointing back at this block, which decide which of the neighbour's
//! children touch it (`GetLeaf` is indexed in the NEIGHBOUR's axes, not ours);
//! * WHICH of the neighbour's axes is the free one along the edge -- a seam can send
//! our x2 to their x3, so enumerating their children along the wrong axis picks the
//! wrong two blocks entirely. That is what made a coarse block list the two fine
//! blocks stacked in x3 when its actual neighbours were the two stacked in x2, and
//! it is the reason those slots did not pair;
//! * whether that free axis is REVERSED, which swaps the two subblock halves.
//!
//! Reduces to the identity when the two panels share a chart, so the same-panel path is
//! untouched.

struct PanelEdgeMap {
  int ox1r, ox2r, ox3r;   // offsets in the NEIGHBOUR's axes, pointing back at us
  int free_axis;          // which of the NEIGHBOUR's axes runs ALONG the edge (1, 2, 3)
  int rev_free;           // 1 if our free axis maps to a reversed neighbour axis
};

KOKKOS_INLINE_FUNCTION
PanelEdgeMap GetPanelEdgeMap(int ox1, int ox2, int ox3, int ps, int pe) {
  const PanelBoundaries pb = GetPanelBoundary(ps, pe);
  PanelEdgeMap pm;
  int ia = (pb.swap_ax == 1) ? (-ox3) : (-ox2);
  int ib = (pb.swap_ax == 1) ? (-ox2) : (-ox3);
  if (pb.rev_a == 1) ia = -ia;
  if (pb.rev_b == 1) ib = -ib;
  pm.ox1r = -ox1;   pm.ox2r = ia;   pm.ox3r = ib;
  pm.free_axis = 1;                          // x2x3 edge: the edge runs along x1
  pm.rev_free = 0;                           // and x1 is radial, which no seam crosses
  if (ox2 == 0 && ox3 != 0) {                // x3x1 edge: our free axis is x2
    pm.free_axis = (pb.swap_ax == 1) ? 3 : 2;
    pm.rev_free = (pb.swap_ax == 1) ? pb.rev_b : pb.rev_a;
  } else if (ox3 == 0 && ox2 != 0) {         // x1x2 edge: our free axis is x3
    pm.free_axis = (pb.swap_ax == 1) ? 2 : 3;
    pm.rev_free = (pb.swap_ax == 1) ? pb.rev_a : pb.rev_b;
  }
  return pm;
}

//----------------------------------------------------------------------------------------
//! \class Mesh
//! \brief data/functions associated with the overall mesh

class Mesh {
  // mesh classes (Mesh, MeshBlock, MeshBlockPack, MeshBlockTree, MeshRefinement)
  // like to play together
  friend class MeshBlock;
  friend class MeshBlockPack;
  friend class MeshBlockTree;
  friend class MeshRefinement;
  // needs to access tree to find target MB offset by shear
  friend class ShearingBox;

 public:
  explicit Mesh(ParameterInput *pin);
  ~Mesh();

  // data
  RegionSize  mesh_size;      // (physical) size of mesh (physical root level)
  RegionIndcs mesh_indcs;     // indices of cells in mesh (physical root level)
  RegionIndcs mb_indcs;       // indices of cells in MeshBlocks (same for all MeshBlocks)
  BoundaryFlag mesh_bcs[6];   // physical boundary conditions at 6 faces of mesh
  bool strictly_periodic;     // true if all boundaries are periodic

  bool use_cubed_sphere;      // true if using cubed sphere
  bool cs_vertex_fill_cc;     // cube-vertex corner fill for cell-centred data
  bool cs_vertex_3cell = false;   // no operator reads the cube-vertex corner block
  bool cs_seam_fc_nolimit;    // no monotonicity clamp in the FC seam resample (mesh.cpp)
  // <mesh>/layout_invariant: global sums that feed the state use the order-independent
  // repro::ReproSum and sp coordinates come from the global index
  bool layout_invariant = false;
  int cs_seam_fc_order = 2;   // 3 = third-order FC seam ghost fields (mesh.cpp)
  int cs_seam_flux;           // seam flux: 0 average of the two solves, 3 shared states
  // sp_wrap_x2: spherical polar, x2 periodic: the wedge's theta = x2min and x2max faces
  // are one face (one flux, FluxSeamCC); flux_seam: that exchange runs each stage (it or
  // the cubed sphere)
  bool sp_wrap_x2 = false, flux_seam = false;
  Real cs_seam_rho_guard;     // seam ghost density guard ratio, 0 = off (mesh.cpp)
  bool cs_seam_resample_linear;  // convex linear along-seam resample (mesh.cpp)
  int npanels;                // 6 if using cubed sphere; 1 otherwise
  bool use_spherical_polar;   // true if using spherical polar grid
  bool use_grid_stretch_r;      // true if using grid stretching in r
  bool use_grid_stretch_r_poly; // true if using the polynomial radial stretch
  bool cart_str1;               // a Cartesian mesh with either stretch along x1
  bool use_grid_stretch_theta;  // true if using grid stretching in theta
  Real fStretchR, fStretchTheta;
  // mesh/theta_plateau: uniform core + geometric caps (StretchThetaPlateau);
  // sets use_grid_stretch_theta too; fStretchThetaPlat[2] = 0 means the sinh map
  bool use_theta_plateau;
  Real fStretchThetaPlat[8];
  // Coefficients of the polynomial radial stretch. See StretchRPoly in coordinates.hpp.
  Real fStretchRPoly[NSTRETCH_R_POLY];
  bool use_x1_head = false;     // mesh/x1_head_*: geometric cells below x1min
  Real x1min_grid = 0.0;        // the input's x1min (the old grid's inner face)
  Real x1min_phys = 0.0;        // the physical inner face (x1min without the head)
  // the head's cells: the active cells i < X1HeadCells() of the mesh's x1 column lie
  // below x1min (0 without a head)
  int X1HeadCells() const {
    return use_x1_head ? static_cast<int>(fStretchRPoly[NSTRETCH_R_XHEAD_OFF]) : 0;
  }
  bool use_polar_boundary;      // true if using polar boundaries
  // SPHERICAL POLAR + RESISTIVITY: the polar azimuthal average of the edge EMF E_r runs
  // at the end of CornerE, but the RESISTIVE EMF is added to the same array afterwards,
  // so the resistive part of E_r at the axis was never averaged and is free to be
  // multi-valued there. On the cubed sphere the order is the other way round. This
  // re-applies the average after the resistive add. Default OFF: it changes every
  // spherical-polar resistive answer, and sp_polavg was launched without it.
  bool use_polar_average_eresist;

  bool one_d, two_d, three_d; // flags to indicate 1D or 2D or 3D calculations
  bool multi_d;               // flag to indicate 2D and 3D calculations
  bool multilevel;            // true for SMR and AMR
  bool adaptive;              // true only for AMR
  // x1 layers with their own resolution (<mesh>/layer_f, layer_f1; mesh/mesh_layers.cpp):
  // factors of each MeshBlock row (1 = the mesh's nx1, nx2, nx3); not multilevel
  bool layered = false;
  int lay_nrow = 0;                // MeshBlock rows along x1
  std::vector<int> lay_f, lay_f1;  // lateral and x1 factor of each row
  std::vector<Real> lay_x1e;       // x1 edges of the rows
  LayerBV *play = nullptr;
  int LayF(int lx1) const {return layered ? lay_f[lx1] : 1;}
  bool lay_rows = false;         // <mesh>/layer_rows (rows of their own x1 spacing)
  bool LayX1() const {   // x1 layers: rows of their own x1 spacing (layer_f1, layer_rows)
    for (int q : lay_f1) {if (q != 1) return true;}
    return lay_rows;
  }
  bool X1Uneven() const {   // dr varies along x1 (a stretch or x1 layers)
    return use_grid_stretch_r || use_grid_stretch_r_poly || use_x1_head || LayX1();
  }
  void LayerSetup(ParameterInput *pin);
  // cubed sphere: FATAL unless a panel side of nx cells keeps its ghosts inside the chart
  void CsPanelCheck(const int nx, const char *who) const;
  std::vector<LogicalLocation> LayerList() const;
  int LayerColumn(const LogicalLocation &a, const LogicalLocation &b) const;
  void LayerCuts(int *rlist, int *slist, int *nlist, const int nb) const;
  void LayerGids();
  bool lay_col = false;          // <mesh>/layer_order = column
  std::vector<int> lay_gid;      // gid by row-order index (LayerGids)

  int nmb_rootx1, nmb_rootx2, nmb_rootx3; // # of MeshBlocks at root level in each dir
  int nmb_total;           // total number of MeshBlocks across all levels/ranks
  int nmb_thisrank;        // number of MeshBlocks on this MPI rank (local)
  int nmb_maxperrank;      // max allowed number of MBs per device (memory limit for AMR)

  int root_level; // logical level of root (physical) grid (e.g. Fig. 3 of method paper)
  int max_level;  // logical level of maximum refinement grid in Mesh

  int nprtcl_thisrank;     // number of particles this rank
  int nprtcl_total;        // total number of particles across all ranks

  // following 3x arrays allocated with length [nmb_total] in BuildTreeFromXXXX
  float *cost_eachmb;            // cost of each MeshBlock
  int *rank_eachmb;              // rank of each MeshBlock
  LogicalLocation *lloc_eachmb;  // LogicalLocations for each MeshBlock

  // following 2x arrays allocated with length [nranks] in BuildTreeFromXXXX
  int *gids_eachrank;      // starting global ID of MeshBlocks in each rank
  int *nmb_eachrank;       // number of MeshBlocks on each rank
  // following 1x arrays allocated with length [nranks] in AddCoordinatesAndPhysics
  int *nprtcl_eachrank;    // number of particles on each rank

  Real time, dt, dtold, cfl_no;
  // fin4-dtretry: cap on dt after a dt-retry (driver/dt_retry.cpp; < 0 = none) and the
  // dt NewTimeStep found before the cap (the recovery compares against it); dt_cfl: of the
  // state alone, before the growth limit too
  Real dt_cap = -1.0, dt_uncapped = 0.0, dt_cfl = 0.0;
  Real dt_diff;
  int ncycle;
  EventCounters ecounter;

  int nmb_packs_thisrank;                  // number of MBPacks on this rank
  MeshBlockPack* pmb_pack;                 // container for MeshBlocks on this rank
  std::unique_ptr<ProblemGenerator> pgen;  // class containing functions to set ICs
  MeshRefinement *pmr=nullptr;             // mesh refinement data/functions (if needed)

  // functions
  void BuildTreeFromScratch(ParameterInput *pin);
  void BuildTreeFromRestart(ParameterInput *pin, IOWrapper &resfile,
                            bool single_file_per_rank=false);
  void PrintMeshDiagnostics();
  void WriteMeshStructure();
  void NewTimeStep(const Real tlim);
  void AddCoordinatesAndPhysics(ParameterInput *pinput);
  BoundaryFlag GetBoundaryFlag(const std::string& input_string);
  std::string GetBoundaryString(BoundaryFlag input_flag);

    KOKKOS_INLINE_FUNCTION
    int NeighborIndexPanel(int ix, int iy, int iz, int n1, int n2, int panel_start,
                           int panel_end) {
        // ix is the RADIAL (x1) offset and is passed through untouched: a panel seam
        // never crosses it. Only the tangential pair a = x2 (iy), b = x3 (iz) is
        // remapped.
        const PanelBoundaries pb = GetPanelBoundary(panel_start, panel_end);
        int iia = (pb.swap_ax == 1) ? iz : iy;
        int iib = (pb.swap_ax == 1) ? iy : iz;
        if (pb.rev_a == 1) iia = -iia;
        if (pb.rev_b == 1) iib = -iib;

        return NeighborIndex(ix,iia,iib,n1,n2);
    }

  // comparison function for sorting LogicalLocations based on level
  static bool GreaterLevel(const LogicalLocation & left, const LogicalLocation &right) {
    return left.level > right.level;
  }

  // accessors
  int FindMeshBlockIndex(int tgid) {
    for (int m=0; m<pmb_pack->nmb_thispack; ++m) {
      if (pmb_pack->pmb->mb_gid.h_view(m) == tgid) return m;
    }
    return -1;
  }
  int NumberOfMeshBlockCells() const {
    return (mb_indcs.nx1)*(mb_indcs.nx2)*(mb_indcs.nx3);
  }
  // Monotonic counter of mesh-topology update events (AMR and any resulting load
  // balancing). Used by the rank-packed boundary communication path in the multigrid
  // module to detect when its cached communication metadata must be rebuilt.
  void MarkMeshUpdated() { ++amr_lb_seq_; }
  int GetAMRLoadBalanceUpdateSeq() const { return amr_lb_seq_; }

    // github.com/chengcli/snapy/blob/main/src/layout/cubed_sphere_layout.cpp
    /* Cubed sphere. Borrowed from SNAPY https:
    *                                            z  y
    *                 ___________                | /
    *                 |\        .\               |/---x
    *                 | \   3   . \             (3)
    *                 |  \_________\
    *      y          | 4 |     .  |
    *      |          \. .|......  |
    *  z___|(4)        \  |    0 . |
    *     /             \ |       .|             y
    *   x/               \|________|             |
    *                                        (0) |___x
    *                                           /
    *                                         z/
    *
    *
    *
    *                                         y  x
    *                 __________              | /
    *                 |\       .\             |/___z
    *                 | \      . \           (1)
    *      y  z       |  \________\
    *      | /        |  |  2  .  |
    *  x___|/         |..|......  |
    *       (2)       \  |     . 1|        (5)  ___ x
    *                  \ |  5   . |           /|
    *                   \|_______.|         y/ |
    *                                          z
    *
    * --------------------------
    * Cubed-sphere connectivity
    * --------------------------
    * Face numbering (editable):
    *
    *           -------
    *           |  3  |
    *     |-----|-----|-----|-----|
    *     |  4  |  0  |  1  |  2  |
    *     |-----|-----|-----|-----|
    *           |  5  |
    *           |-----|
    *
    */

    // Face ordering (panel-tangential faces only; a = x2, b = x3):
    // 0:-x2, 1:+x2, 2:-x3, 3:+x3

    static constexpr PanelNeighbors panel_neighbors[6][4] = {
      // panel 0: neighbors 4(L),1(R),5(B),3(T)
      {
        {4, 1, 0, 0},  // L
        {1, 0, 0, 0},  // R
        {5, 3, 0, 0},  // B
        {3, 2, 0, 0}   // T
      },

      // panel 1: neighbors 0(L),2(R),5(B),3(T)
      {
        {0, 1, 0, 0},  // L
        {2, 0, 0, 0},  // R
        {5, 1, 1, 1},  // B
        {3, 1, 0, 1}   // T
      },

      // panel 2: neighbors 1(L),4(R),5(B),3(T)
      {
        {1, 1, 0, 0},  // L
        {4, 0, 0, 0},  // R
        {5, 2, 1, 0},  // B
        {3, 3, 1, 0}   // T
      },

      // panel 3: neighbors 4(L),1(R),0(B),2(T)
      {
        {4, 3, 1, 1},  // L
        {1, 3, 0, 1},  // R
        {0, 3, 0, 0},  // B
        {2, 3, 1, 0}   // T
      },

      // panel 4: neighbors 2(L),0(R),5(B),3(T)
      {
        {2, 1, 0, 0},  // L
        {0, 0, 0, 0},  // R
        {5, 0, 0, 1},  // B
        {3, 0, 1, 1}   // T
      },

      // panel 5: neighbors 4(L),1(R),2(B),0(T)
      {
        {4, 2, 0, 1},  // L
        {1, 2, 1, 1},  // R
        {2, 2, 1, 0},  // B
        {0, 2, 0, 0}   // T
      }
    };

// static constexpr PanelNeighbors panel_neighbors[2][4] = {
// // panel 0
// {
// {0, 1, 0, 0}, // L
// {0, 0, 0, 0}, // R
// {1, 0, 0, 1}, // B
// {1, 1, 0, 1}, // T
// },
//
// // panel 1
// {
// {0, 2, 0, 1}, // L
// {0, 3, 0, 1}, // R
// {1, 3, 0, 0}, // B
// {1, 2, 0, 0} // T
// }
// };
//
// KOKKOS_INLINE_FUNCTION
// constexpr PanelBoundaries GetPanelBoundary(int ps, int pe) const {
// constexpr PanelBoundaries table[2][2] = {
// // … your SAME initializer …
// // [i][j]: transforming from i panel to j panel
// // panel 0:
// {
// {0, 0, 0, -1}, // 00
// {1, 1, 0, 0}, // 01
// },
//
// // panel 1:
// {
// {1, 0, 1, 0}, // 10
// {0, 0, 0, -1}, // 11
// }
// };
// return table[ps][pe];
// }


 private:
  // The panel trees OWN every node. There is one panel for an ordinary mesh and six for a
  // cubed sphere, each with its own root and its own z-ordering.
  std::vector<std::unique_ptr<MeshBlockTree>> panel_trees;
  // Non-owning pointer to the root of the first panel tree; most of the code reaches the
  // tree through this, and it is the whole tree unless the mesh is a cubed sphere. It
  // MUST be set wherever panel_trees is built (adaptive refinement dereferences it in
  // MeshBlockTree::FindMeshBlock).
  MeshBlockTree *ptree = nullptr;
  void LoadBalance(float *clist, int *rlist, int *slist, int *nlist, int nb);
  int amr_lb_seq_ = 0;
};
#endif  // MESH_MESH_HPP_
