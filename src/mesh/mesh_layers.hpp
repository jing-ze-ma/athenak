#ifndef MESH_MESH_LAYERS_HPP_
#define MESH_MESH_LAYERS_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file mesh_layers.hpp
//! \brief LAYERED REFINEMENT: x1 layers of MeshBlocks, each with its own uniform
//! resolution, 2:1 between neighbouring layers; every coarse-fine face is an x1 face.
//!
//! <mesh>/layer_f = f_0, f_1, ... (lateral coarsening of each layer from x1min up,
//! relative to the mesh's nx2, nx3; powers of 2, neighbours differ by at most 2),
//! <mesh>/layer_f1 (the same along x1, relative to the mesh's nx1; default all 1: x1 not
//! refined) and <mesh>/layer_x1 = x_1, ... (the interfaces, on MeshBlock x1 edges).
//! Every MeshBlock has the same cells and sits on the root level; the mesh is NOT
//! multilevel. Inside a layer everything is the uniform mesh; only the x1 faces between
//! layers (interfaces) are new, and LayerBV couples them:
//! - ghost cells across an interface: fine side = limited mean-preserving lateral
//! prolongation of the coarse cells (minmod; a cell whose prolonged state has no positive
//! density or internal energy takes the coarse value, counted: LAYER line at the end of
//! the run), coarse side = mean of the fine cells; along x1 (layer_f1) nothing is
//! prolonged or restricted: an x1 ghost slot is the other layer's own cell at that depth
//! and its x1 geometry the other layer's (Coordinates, X1Glob; Cartesian: the arrays of a
//! stretched x1), so the stencils across the interface are those of a non-uniform x1;
//! - face fields: the same, divergence-free (the 2 x 2 x 1 children's interior faces
//! solve div B = 0 cell by cell), the fine side's own interface face B1 kept;
//! etotgrav: E carries rho Phi and is moved as it is, so Phi must depend on x1 alone
//! (the same in a coarse cell and its children), as for gravity along x1.
//! - the coarse interface face's fluxes = mean of its fine sub-face fluxes, and its CT
//! EMFs = mean of the fine edges on it: M, E, P exact, div B at round-off.
//! Spherical polar (hydro, lateral layers): the same with the cells' volumes and the
//! faces' areas (the fine side's, staged once): a coarse ghost is the volume mean, its
//! momentum m_r the volume mean and its tangential part the one that keeps the
//! children's L = sum V rhat x m (perpendicular to its rhat; merge_lat's basis moves);
//! the prolongation keeps the volume mean (each child's offset from the parent's
//! centroid);
//! the coarse face's flux is sum A_f F_f / A_c, and of m_phi the torque form
//! sum A_f Rbar_f F_f / (A_c Rbar_c) (Rbar the face's mean arm, as am_transport): M, E,
//! the radial budget and L_z telescope.  <rad_vet> takes the same sums: its x1 faces
//! carry E and the radial momentum, no L_z (with <hydro> or <mhd>).  <mhd> takes the
//! coordinate areas and edge lengths (the other side's, staged once): a coarse ghost face
//! is the area mean of its children, a coarse interface edge's EMF the length mean of
//! the fine edges on it (L_c E_c = sum L_f E_f), and the fine ghost faces solve the
//! finite-volume div B = 0 (sum A B over each child) in A B, the children of each parent
//! face summing to its coarse A B.
//! Cubed sphere (<hydro>, lateral layers): the same sums with the gnomonic volumes and
//! areas; the stored tangential pair is covariant: a coarse ghost keeps the children's
//! L = sum V rhat x t, and the coarse face's (IM2, IM3) flux is the children's Cartesian
//! sum A F, tangential to its rhat, plus the zonal part that makes its L_z flux
//! A r (rhat x F)_z the children's sum (HydroAmTorque's radial faces): M, E, the radial
//! budget and L_z telescope.  The fine ghosts' slopes keep the solid-angle mean; at a
//! panel edge their outer neighbour is the coarse block's seam ghost.  The x1 ghosts
//! beyond a panel edge are not filled (hydro does not read them).  <mhd> (lateral
//! layers): the spherical-polar face and edge forms with the gnomonic areas and arc
//! lengths; the ghosts' positivity test takes GnomonicEquiangleRaiseVelMHD's cell field.
//! MHD's seam states and corner EMFs read the x1 ghosts beyond a panel edge: SeamCorners
//! fills them from the same-row seam neighbour's interface ghosts.  <rad_vet> takes the
//! scalar sums (im = -1, SeamCorners after FillCC): its cell vectors (r_hat, e_xi, e_eta
//! frame) are moved as components, its x1 faces carry E and the radial push (force along
//! the face's vector solid angle, no L_z); its geometry keeps the block's own grid in the
//! interface ghosts (CsGeometry), each row its own N (ScCsInit, CubedInit).
//! Spherical polar with polar x2 boundaries: an element beyond a pole is its mirror
//! across the axis (theta -> -theta or 2 pi - theta, phi + pi), its theta and phi
//! components negated, as the uniform mesh's polar neighbours; the x1 ghosts beyond the
//! pole are then filled as interior ones (a zero-area pole face or edge takes 0, the
//! polar boundary sets it).
//! The exchanges copy values (plans built once, static mesh), each receiver forms its
//! ghosts in a fixed order: bitwise across rank counts and layouts.

#include <vector>
#include "athena.hpp"
#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

class MeshBlockPack;
class MeshBoundaryValuesCC;
class MeshBoundaryValuesFC;

// FATAL on a module the layered mesh does not support yet (mesh/mesh.cpp, after physics)
void LayerCheck(MeshBlockPack *pp);

class LayerBV {
 public:
  explicit LayerBV(MeshBlockPack *pp);
  ~LayerBV();
  // ghost cells (u: conserved; b: face field of MHD or nullptr; ien: energy index or -1;
  // phi: the potential with etotgrav or nullptr, for the positivity test only)
  // (components c0 .. c0 + nc - 1 only; nc < 0: to the last; slope false: the fine side
  // takes its coarse cell's value, linear in u)
  // (im: index of m_r in u, its basis moves on spherical polar; -1: scalars only)
  // (wait false, from a task: the first call posts the exchange and every call returns
  // false while its messages are in flight, so the task list keeps cycling; true: done)
  // (ns >= 0: only the first ns components take the slope, the others the constant;
  // nd > 0: only the first nd ghost layers, the ones the readers need)
  bool FillCC(const DvceArray5D<Real> &u, const DvceFaceFld4D<Real> *b, int ien,
              const DvceArray4D<Real> *phi, const int c0 = 0, int nc = -1,
              const bool slope = true, const int im = -1, const bool wait = true,
              const int ns = -1, const int nd = 0);
  bool FillFC(const DvceFaceFld4D<Real> &b, const bool wait = true);   // ghost face field
  // coarse interface faces (x1 fluxes; components c0 .. c0 + nc - 1, nc < 0: to the
  // last; im: index of m_r, m_phi = im + 2 in the torque form on spherical polar)
  bool FixFlux(const DvceArray5D<Real> &flx, const int c0 = 0, int nc = -1,
               const int im = -1, const bool wait = true);
  // coarse interface edges (E2, E3)
  bool FixEMF(const DvceEdgeFld4D<Real> &e, const bool wait = true);
  // (2 m + side, 0): the interface's role on side 0 (x1 inner) / 1 of MeshBlock m: 0
  // none, 1 this side is the finer, 2 the coarser (device view)
  DvceArray2D<int> Roles() const {return inf.d_view;}
  // Roles()' columns: the first global lateral cell of this block (x2, x3) and the
  // staging bases of the ghost kinds (the other layer's first staged cell, x2, x3)
  static constexpr int kInfG2 = 2, kInfG3 = 3, kInfB2 = 6, kInfB3 = 7;
  // the staging of kind k after a blocking Exchange: (2 m + side, v, t3, t2, d), t the
  // other layer's lateral index less the base, d the depth from the interface
  const DvceArray5D<Real> &Staged(const int k) const {return stg[k];}
  // cubed sphere: the x1 ghost rows past a panel edge at an interface (seam x interface
  // corners; FillCC / FillFC skip them), after FillCC / FillFC: one blocking exchange of
  // the whole halo through x1_wide twins of the caller's exchanges (bc for u and its
  // coarse array cu, bf for b and cb; nullptr: none), so they are the same-row seam
  // neighbour's interface ghosts, seam-transformed; the rest of the halo is rewritten
  // with the values it holds
  static void SeamCorners(MeshBoundaryValuesCC *bc, DvceArray5D<Real> &u,
                          DvceArray5D<Real> &cu, MeshBoundaryValuesFC *bf,
                          DvceFaceFld4D<Real> *b, DvceFaceFld4D<Real> *cb);
  void Geometry();   // sp, cs: stages the other side's volumes, angles, areas
  enum Kind {kCC, kFlx, kB1, kB2, kB3, kE2, kE3, kNKind};
  // an exchange (of kind k; -1: any) posted and not yet taken (the task's next call)
  bool Pending(const int k = -1) const {
    for (int q = 0; q < kNKind; ++q) {
      if ((k < 0 || q == k) && plan[q].st) return true;
    }
    return false;
  }
  // (public: CUDA's extended device lambdas need an accessible enclosing function)
  // (neg: bit v set, variable v changes sign on an element mapped across a pole)
  bool Exchange(Kind k, const Real *src, int mstride, int vstride, int nv, int e2,
                int e1, const bool wait = true, const int neg = 0);
  // FillCC's exchange begun early, before the caller's own halo: PackCC launches the pack
  // (false: nothing for other ranks, or the cubed sphere, which sends seam ghosts), the
  // caller fences DevExeSpace() once for both packs, SendCC posts the messages.  The next
  // kCC exchange must be the blocking one of the same variables; it only waits and unpacks
  void Pack(Kind k, const Real *src, int mstride, int vstride, int nv, int e2, int e1);
  bool PackCC(const DvceArray5D<Real> &u, const int c0, const int nv);
  void SendCC();

 private:
  struct Plan {
    std::vector<int> peer, scnt, rcnt;   // peer ranks, elements sent / received
    DvceArray1D<int> sm, so, rm, ro;     // send: block, offset; recv: slot, offset
    DvceArray1D<int> rp;                 // recv: 1 = mapped across a pole
    DvceArray1D<Real> sbuf, rbuf;
    int ns = 0, nr = 0;
    int st = 0;   // 0 idle, 1 in flight, 2 staged (its consumer resets it), 3 packed by
                  // PackCC, 4 sent by SendCC
    const Real *esrc = nullptr;   // PackCC's first variable and number of variables
    int env = 0;
    // same-node IPC (IpcInit): own receive buffer (2 parities of hx Reals), flags and
    // spin error; per IPC peer its buffer (2 parities), flags and my slot there; per
    // send element its IPC peer (-1: self) and its element in that peer's receive layout
    int ipc = 0, npi = 0, nvx = 0;
    std::size_t hx = 0;
    long long seq = 0;  // NOLINT(runtime/int)
    Real *ib = nullptr;
    long long *isg = nullptr;  // NOLINT(runtime/int)
    int *ier = nullptr;
    DvceArray1D<unsigned long long> pbuf, psig;  // NOLINT(runtime/int)
    DvceArray1D<int> pslt, eps, epo;
#if MPI_PARALLEL_ENABLED
    std::vector<MPI_Request> req;
#endif
  };
  MeshBlockPack *pmy_pack;
  Plan plan[kNKind];
  DvceArray5D<Real> stg[kNKind];   // staging (2 m + side, var, t3, t2, d)
  DualArray2D<int> inf;            // (2 m + side): the interface (iTyp .., .cpp)
  DvceArray1D<int> nfb;            // positivity fallbacks (cells)
  DvceFaceFld4D<Real> nob;         // FillCC without a face field / potential: stand-ins
  DvceArray4D<Real> nophi;
  int n1s, n2s, n3s;
  bool per2, per3;
  bool pol2;       // spherical polar with polar x2 boundaries
  bool sp = false, cs = false;
  // staged (vol, x2v, x3v) cells, x1 faces (A, A Rbar/r) (sp) or (A, x2v, x3v) (cs)
  DvceArray5D<Real> sgeo, sfa;
  DvceArray5D<Real> sfc[5];      // <mhd>: staged face areas (kB1 .. kB3), edge lengths
                                 // (kE2, kE3)
#if MPI_PARALLEL_ENABLED
  MPI_Comm comm;
#endif
  void BuildPlan(Kind k);
  // the staging and message buffers for nv variables; the element range of the message to
  // this rank; true: some message goes to or comes from another rank
  bool Buffers(Kind k, int nv, int &r0, int &s0, int &nsf);
  void Post(Kind k, int nv);
  void IpcInit(Kind k, int nvx);   // collective
};
#endif  // MESH_MESH_LAYERS_HPP_
