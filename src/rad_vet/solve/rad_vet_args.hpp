#ifndef RAD_VET_SOLVE_RAD_VET_ARGS_HPP_
#define RAD_VET_SOLVE_RAD_VET_ARGS_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_args.hpp
//! \brief array slots, kernel launchers and SolveArgs, what the device functions of the
//! solve read.

#include <cmath>
#include <cstdio>
#include <functional>
#include <iostream>
#include <limits>
#include <string>
#include <type_traits>
#include "athena.hpp"
#include "globals.hpp"
#include "bvals/bvals.hpp"
#include "eos/eos.hpp"
#include "rad_vet/params/rad_vet_defs.hpp"
#include "reconstruct/plm.hpp"
#include "utils/repro_sum.hpp"

// CUDA: the face flux is not inlined (inlined, nvcc takes over an hour)
#if defined(__CUDACC__)
#define CLEAN_DEVICE_NOINLINE __noinline__
#else
#define CLEAN_DEVICE_NOINLINE
#endif
// HIP: face flux, stress and source forced inline (as calls they need a large scratch
// frame); on paths a pass does not take they stay calls (FaceFluxCall, ...) to
// keep the register use of the taken path low
#if defined(__HIPCC__)
#define CLEAN_HIP_INLINE __attribute__((always_inline))
#define CLEAN_HIP_NOINLINE __attribute__((noinline))
#else
#define CLEAN_HIP_INLINE
#define CLEAN_HIP_NOINLINE
#endif
// HIP: kernels read SolveArgs from a device copy (DevArgs), since a capture indexed
// at run time is copied to each lane's stack; CUDA keeps the capture
#if defined(KOKKOS_ENABLE_HIP)
#define CLEAN_HIPX(...) __VA_ARGS__
#else
#define CLEAN_HIPX(...)
#endif

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

namespace radvet {

//! \fn void MaxOverRanks
//! \brief max of v[0..n-1] over all ranks; non-finite -> inf so all ranks agree
inline void MaxOverRanks(Real *v, const int n) {
  for (int q = 0; q < n; ++q) {
    if (!std::isfinite(v[q])) v[q] = std::numeric_limits<Real>::infinity();
  }
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, v, n, MPI_ATHENA_REAL, MPI_MAX, MPI_COMM_WORLD);
#endif
}

//! \fn void SumOverRanks
//! \brief sum of v[0..n-1] over all ranks in one reduction (for counts: exact in any
//! order)
inline void SumOverRanks(Real *v, const int n) {
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, v, n, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#else
  (void)v; (void)n;
#endif
}

// SolveFor: a 4-D clean pass.  CUDA: launch bounds of kCudaMb blocks of 256 per SM (a
// register cap), par_for's index arithmetic (bitwise).  HIP: kHipMb blocks if > 0
// (4: 128 VGPRs), else par_for.  Host: par_for
#if defined(ATHENA_CLEAN_FOR_MB)   // build-time override (register cap only, bitwise)
constexpr int kSolveForMb = ATHENA_CLEAN_FOR_MB;
#elif defined(KOKKOS_ARCH_HOPPER90)
constexpr int kSolveForMb = 3;
#else
constexpr int kSolveForMb = 2;
#endif
template <int kHipMb = 0, int kCudaMb = kSolveForMb, typename F>
inline void SolveFor(const char *name, const int nmb1, const int ks, const int ke,
                     const int js, const int je, const int is, const int ie,
                     const F &f) {
#if defined(KOKKOS_ENABLE_HIP)
  constexpr int mb = kHipMb;
#elif defined(KOKKOS_ENABLE_CUDA)
  constexpr int mb = kCudaMb;
#else
  constexpr int mb = 0;
#endif
  if constexpr (mb > 0) {
    const int ni = ie - is + 1, nji = (je - js + 1)*ni, nkji = (ke - ks + 1)*nji;
    AthFor(name, Kokkos::RangePolicy<DevExeSpace, Kokkos::LaunchBounds<256, mb>>(
           DevExeSpace(), 0, (nmb1 + 1)*nkji),
    KOKKOS_LAMBDA(const int idx) {
      const int m = idx/nkji, k = (idx - m*nkji)/nji, j = (idx - m*nkji - k*nji)/ni;
      f(m, ks + k, js + j, is + idx - m*nkji - k*nji - j*ni);
    });
  } else {
    par_for(name, DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie, f);
  }
}

// CUDA blocks of 256 per SM per pass (register cap 65536/(256 mb): mb 3 = 80, 2 = 128,
// 1 = 255 registers); 2 for the passes that spill at the default; drag and the face
// RHS 4 (64, faster on H200, c247).  Build-time overrides; a cap changes only
// register allocation and occupancy: bitwise
#ifndef ATHENA_LB_GD_FS
#define ATHENA_LB_GD_FS 2
#endif
// (ray_local's face sums, cln_gd_fs_loc: 1, 255 registers, k fastest (SolveForKK); m35mms
// on 4 H200 1.140 s/step against 1.238 (i fastest at 2), 1.157 (i fastest at 1), 1.160
// (k fastest at 2); i fastest at 3 1.362, at 4 1.413)
#ifndef ATHENA_LB_GD_FS_LOC
#define ATHENA_LB_GD_FS_LOC 1
#endif
#ifndef ATHENA_LB_RHSAF
#define ATHENA_LB_RHSAF 4
#endif
#ifndef ATHENA_LB_FS0
#define ATHENA_LB_FS0 kSolveForMb
#endif
#ifndef ATHENA_LB_FACECOEF
#define ATHENA_LB_FACECOEF 2
#endif

// SolveFor with k fastest on HIP (the row order of a ScRag slab), so adjacent lanes
// read adjacent intensity rows; only for passes with independent cells (bitwise)
template <int kCudaMb = kSolveForMb, typename F>
inline void SolveForK(const char *name, const int nmb1, const int ks, const int ke,
                      const int js, const int je, const int is, const int ie,
                      const F &f) {
#if defined(KOKKOS_ENABLE_HIP)
  par_for(name, DevExeSpace(), 0, nmb1, is, ie, js, je, ks, ke,
  KOKKOS_LAMBDA(const int m, const int i, const int j, const int k) {f(m, k, j, i);});
#else
  SolveFor<0, kCudaMb>(name, nmb1, ks, ke, js, je, is, ie, f);
#endif
}

// SolveForK with k fastest on CUDA too (cln_gd_fs_loc); the same cells and arithmetic,
// only the threads' order: bitwise (independent cells)
template <int kCudaMb = kSolveForMb, typename F>
inline void SolveForKK(const char *name, const int nmb1, const int ks, const int ke,
                       const int js, const int je, const int is, const int ie,
                       const F &f) {
#if defined(KOKKOS_ENABLE_CUDA)
  const int nk = ke - ks + 1, njk = (je - js + 1)*nk, nijk = (ie - is + 1)*njk;
  AthFor(name, Kokkos::RangePolicy<DevExeSpace, Kokkos::LaunchBounds<256, kCudaMb>>(
         DevExeSpace(), 0, (nmb1 + 1)*nijk),
  KOKKOS_LAMBDA(const int idx) {
    const int m = idx/nijk, r = idx - m*nijk, i = r/njk, j = (r - i*njk)/nk;
    f(m, ks + r - i*njk - j*nk, js + j, is + i);
  });
#else
  SolveForK<kCudaMb>(name, nmb1, ks, ke, js, je, is, ie, f);
#endif
}

// a pass of columns (one thread per (m, k, j), marching in i); HIP: blocks of 64 with
// k fastest to spread few columns over more CUs
template <typename F>
inline void SolveForCol(const char *name, const int nmb1, const int ks, const int ke,
                        const int js, const int je, const F &f) {
#if defined(KOKKOS_ENABLE_HIP)
  const int nk = ke - ks + 1, njk = (je - js + 1)*nk;
  Kokkos::parallel_for(name, Kokkos::RangePolicy<DevExeSpace, Kokkos::LaunchBounds<64,
                       1>>(DevExeSpace(), 0, (nmb1 + 1)*njk),
  KOKKOS_LAMBDA(const int idx) {
    const int m = idx/njk, j = (idx - m*njk)/nk;
    f(m, ks + idx - m*njk - j*nk, js + j);
  });
#else
  par_for(name, DevExeSpace(), 0, nmb1, ks, ke, js, je, f);
#endif
}

// closure variables (arrays cln_c and cln_s); cln_s holds the first CLN_FH (cubed
// sphere: CLN_F1)
constexpr int CLN_D11 = 0;   // Eddington tensor D11 D22 D33 D12 D13 D23
constexpr int CLN_HP = 6;    // h+_a = H+_a/J, a = 1,2,3
constexpr int CLN_HM = 9;    // h-_a = H-_a/J (<= 0)
constexpr int CLN_C1 = 12;   // non-locality C1 = <|I - S|>/J
constexpr int CLN_J = 13;    // J of the rays (energy-density units)
constexpr int CLN_F2 = 14;   // rays' flux through the low x2 face (not normalised)
constexpr int CLN_FX = 18;   // rays' flux through the low x1 face
constexpr int CLN_F3 = 22;   // rays' flux through the low x3 face
constexpr int CLN_JR = 26;   // J also below closure_ray_min E (CLN_J is 0 there)
constexpr int CLN_FH = 27;   // cubed sphere: flux through the high x2, x3 face of a
                             // MeshBlock's last cell (+4; differs from a seam ghost's)
constexpr int CLN_F1 = 35;   // rays' flux through an x1 boundary face
constexpr int CLN_KP = 39;   // k+^d_b = K+^d_bd/J (stress of mu_d > 0), slot 3 d + b
constexpr int CLN_KMX = CLN_FH;   // off the cubed sphere: k-^1_b of the x1 outflow (3)
constexpr int CLN_N = 48;
constexpr int CLN_KMC = CLN_N;   // cubed sphere: k-^d_b, slot 3 d + b (HrPi)
constexpr int CLN_NFI = 6;       // face_in: the half ranges' face correction (FiSlot)
constexpr int CLN_NBT = 3;       // a bath: the x1 ends' outflow in two parts (BathRows)
// ray_book (spherical polar): after the CLN_NFI face slots the books' source over J,
// the light that the remap and the walls' maps make per volume (sc_book_sph.hpp BKS_S)
constexpr int CLN_NBK = 1;
// ray_trk_sf: the last slots of cln_s (SolveArgs::sfs on), what the faces' law reads of the
// sweep's source beside its moments: S/J, E/J, beta (global Cartesian, 3), dS/dE
constexpr int CLN_NSF = 6;
constexpr int CLN_NQ = CLN_KMC + 9 + CLN_NFI + CLN_NBK + CLN_NBT +
                       CLN_NSF;   // (the most slots of
                                                // cln_s: a moment vector's size)

// the first k+ slot of cln_s (and of a moment vector q): off the cubed sphere right
// after CLN_KMX, in place of the cubed sphere's CLN_FH 3.. and CLN_F1 (not held there)
KOKKOS_INLINE_FUNCTION
int KpSlot(const bool cub) {return cub ? CLN_KP : CLN_KMX + 3;}

// the slots of cln_s (kp: also the stress k+)
inline int NumClosureSlots(const bool cub, const bool kp = false) {
  return (cub && !kp) ? CLN_F1 :
         (kp ? KpSlot(cub) + 9 + (cub ? 9 : 0) : CLN_FH);   // (cs: and k-, CLN_KMC)
}

// face_in: the first of the CLN_NFI slots after all others, slot 2 q + s: what the cell's
// half range toward its face s (0 low, 1 high) of family q gains at the face, over J
KOKKOS_INLINE_FUNCTION
int FiSlot(const bool cub) {return KpSlot(cub) + 9 + (cub ? 9 : 0);}

// the first normalised stress slot: off the cubed sphere k-^1 (CLN_KMX), then k+
KOKKOS_INLINE_FUNCTION
int KmSlot(const int kb) {return (kb == CLN_KMX + 3) ? CLN_KMX : kb;}

// cell moments (D, h+-, C1, J, the stress from KmSlot); the others are face sums
KOKKOS_INLINE_FUNCTION
bool CellMoment(const int n, const int kb = CLN_KP) {
  return n <= CLN_J || n >= KmSlot(kb);
}

// cln_s's slot of a restart file's slot s (RstSlot's, k+ at CLN_KP; -1: not held)
inline int FileSlot(const int s, const int kb) {
  return (s < 0) ? -1 : ((s >= CLN_KP) ? s - CLN_KP + kb : ((s >= kb) ? -1 : s));
}

// slot of restart channel n; restart files order them D h+ h- k+ C1 J F2 F1 FX F3 FH G JR
// (kRstClos channels; G, the stress curvature, is no longer held: -1, zeros in the file)
constexpr int kRstClos = 50;
constexpr int kRstLine = 47;   // (such a channel of the last set: closure_line_limit)
inline int RstSlot(const int n) {
  constexpr int o[8] = {0, 12, 21, 23, 27, 31, 39, 47};
  constexpr int s[7] = {CLN_D11, CLN_KP, CLN_C1, CLN_F2, CLN_F1, CLN_FX, CLN_FH};
  if (n >= kRstClos) return CLN_KMC + n - kRstClos;   // (cs: k-)
  if (n >= o[7]) return (n == kRstClos - 1) ? CLN_JR : -1;
  int g = 0;
  while (n >= o[g+1]) ++g;
  return s[g] + n - o[g];
}

// face variables (cln_fc1, cln_fc2, cln_fc3: FaceVars).  Slots below CLF_NS live across a
// closure build; the others are rebuilt after one before they are read
constexpr int CLF_N = 0;     // CLF_N .. CLF_N + 3: face F, the dissipation term, F^H
                             // and the energy flux's memory d
constexpr int CLF_DS = 4;    // d at the stage-loop start
constexpr int CLF_KD = 5;    // slopes K1, K2 of d (2)
constexpr int CLF_XC = 7;    // cross donor: C(E_k) and its last change (2)
// (CLF_NS = 9, rad_vet_defs.hpp)
constexpr int CLF_W = CLF_NS;         // blend weight w
constexpr int CLF_TH = CLF_NS + 1;    // theta = 1/(1 + h c chi_f)
constexpr int CLF_G = CLF_NS + 2;     // flux of the old vector G_f
constexpr int CLF_HP = CLF_NS + 3;    // h+_f
constexpr int CLF_HM = CLF_NS + 4;    // h-_f
constexpr int CLF_QL = CLF_NS + 5;    // al, ar (FaceWeights), cross factor
                                      // -(1-w) theta h c^2 (3)
constexpr int CLF_PT = CLF_QL;        // outside the solve: face momentum terms
                                      // and the RHS's a E (cln_rhsaf)
constexpr int CLF_SR = CLF_QL + 2;    //   and the RHS's face sources (FaceSource)
constexpr int CLF_NF = CLF_QL + 3;    // cross donor q_L, q_R and its explicit part (3)
constexpr int CLF_SG = CLF_NF + 3;    // the face's stress sigma_L E_L + sigma_R E_R per E
                                      // of its low, high cell (3 + 3, FaceStressTable)
constexpr int CLF_DW = CLF_SG + 6;    // DiffusionWeights' stress of E_L, E_R (2)
constexpr int CLF_NO = CLF_DW + 2;
constexpr int CLF_GC = CLF_NO;       // ray_trk_sf: the thin share's part that the gas carries
                                     // (CarryShare); this slot is held with that key alone
constexpr Real CLN_MEMUP = 1.0/6.0;  // memory outflow above this share
                                     // of the donor's E_old goes upwind
constexpr Real CLN_SEAM_SMOOTH = 0.1;   // cs seam extrapolant (CsSeamCoef) clamped only
                                        // where |second difference| > this x min E^n

// work vectors (array cln_w): CLW_NS shared, then the layout's own
constexpr int CLW_EO = 0;    // E of the old vector
constexpr int CLW_EK = 1;    // Newton iterate of E
constexpr int CLW_T = 2;     // gas temperature of the iterate
constexpr int CLW_EI = 3;    // gas internal energy of the old vector
// exchange linearisation r = s/(d cv + s), s = 4 h c kP a T^3
constexpr int CLW_RR = 4;
constexpr int CLW_A1 = 5;    // advective coefficients a_1, a_2, a_3
constexpr int CLW_DM = 8;    // momentum change of the iterate (3)
constexpr int CLW_B = 11;    // right-hand side
constexpr int CLW_X = 12;    // solution
constexpr int CLW_BT = 13;   // beta = v/c of the iterate (3)
constexpr int CLW_RE = 16;   // h S_E = hc kP G a T^4 - hc kE E + RE E + RY.y - W (Ma et
constexpr int CLW_GM = 17;   //   al. 2025, eq. 56, G = CLW_GM): beta terms (RY: 3);
                             //   RE = hc kP a T^4, RY 1 - r
constexpr int CLW_EP = 18;   // -(RE E + RY.y) of the solution (gas eint)
constexpr int CLW_JV = 19;   // (1 - r) dA/dbeta/(c^2 rho), dS_p/dbeta/(c^2 rho) (3 + 1):
constexpr int CLW_GX = 22;   //   implicit gas velocity; gflux: JV + 1 = hc kE dop
constexpr int CLW_RY = 23;
constexpr int CLW_NS = 24;
constexpr int CLW_AM = 24;   // x1-line coefficient of E_{i-1}
constexpr int CLW_A0 = 25;   // diagonal
constexpr int CLW_AP = 26;   // x1-line coefficient of E_{i+1}
constexpr int CLW_CP = 27;   // tridiagonal solve scratch
constexpr int CLW_R = 28;    // BiCGStab vectors
constexpr int CLW_R0 = 29;
constexpr int CLW_P = 30;
constexpr int CLW_V = 31;
constexpr int CLW_S = 32;
constexpr int CLW_Q = 33;
constexpr int CLW_Y = 34;
constexpr int CLW_Z = 35;
constexpr int CLW_TM = 36;   // mg: coefficients of E_{j-1}, E_{j+1}, E_{k-1}, E_{k+1} (4)
constexpr int CLW_SE = 40;   // the budget: gross terms S of the E and gas rows
constexpr int CLW_SG = 41;   //   (their scales), the weighted B and a preconditioner
constexpr int CLW_BW = 42;   //   input (SolveBiCGStab)
constexpr int CLW_PW = 43;
constexpr int CLW_ES = 44;   // face_surface: E* = B/d without transport, and d, the
constexpr int CLW_ED = 45;   //   row's diagonal without transport
constexpr int CLW_PD = 46;   // the rows' diagonal of the work
constexpr int CLW_XA = 47;   // B less the linearised exchange,
constexpr int CLW_XW = 48;   //   the row's work W
constexpr int CLW_TW = 49;   // the cell's thin share w and its rate sx (CellThinW, 2),
constexpr int CLW_FB = 51;   //   the budget's face flux scale (FaceCoefficients)
constexpr int CLW_GS = 52;   // FaceCross: the stress share g of the cell
                             // (CellStressShare, ghosts filled: FaceCross)
constexpr int CLW_BC = 53;   //   and its beta, the layers' ghosts unsloped (3); cs: c,
                             //   with CLW_VP next to it (one exchange of 6)
constexpr int CLW_NXF = 56;  // (the slots off the cubed sphere)
constexpr int CLW_VP = 56;   // cubed sphere: beta_phi/R and its X, Y moments
                             //   (CsTorque's lever, 3)
constexpr int CLW_L = 59;    // cubed sphere: lateral stress sums Y of face family q at
                             // CLW_L + 3 q (CsLateralStress)
constexpr int CLW_NX = 68;

//----------------------------------------------------------------------------------------
//! \struct SolveArgs
//! \brief everything the device functions of the clean solve read

struct SolveArgs {
  // (true in InnerArgs, CaseArgs<V, true>: a kernel of a direction's inner faces only)
  static constexpr bool inr = false;
  DvceArray5D<Real> cs;        // closure of the stage
  WorkVec w;                    // work vectors
  FaceVars fc[3];                // face variables in x1, x2, x3
  DvceArray3D<Real> beam;      // boundary beam flux at x1min (m, k-ks, j-js)
  DvceArray4D<Real> bstress;   // beam stress column c K_b1 at x1min (m, b, k-ks, j-js)
  Real h, c, idx[3];           // stage step, light speed, inverse cell widths
  bool lay;                    // a layered mesh: the inverse widths by MeshBlock,
  DvceArray2D<Real> lidx;      //   lidx(m, d) of its row (InvDx)
  int bc[6];                   // boundary types x1min, x1max, ..., x3max
  DvceArray2D<BoundaryFlag> mbc;  // boundary flags of the six faces of each MeshBlock
  Real ebath[6];               // boundary bath energy densities
  DvceArray4D<Real> hin;       // a bath: incoming flux over c ebath, odd part (ScHalfSum)
  Real iflux[2];               // imposed fluxes of x1 flux faces, x1min/max
  DvceArray3D<Real> ifx2[2];   // imposed fluxes of x2 flux faces (m, k, i), x2min/max
  bool use_beam;
  bool feedback;               // gas coupling (advective flux, exchange linearisation)
  bool slp;                    // advect_face = hydro:
  DvceArray5D<Real> slip;      //   the faces' mass-flux velocity less the cells' mean
  bool mg;                     // merge_lat_one: merged lateral groups, their
  DvceArray2D<int> mf;         //   factor mf(m, i) (GroupWidth)
  bool ffr;                    // the thin share of a face's momentum tied to the rays' own
                               // (FaceRayK; not with face_surface)
  bool vzero;                  // gas momentum frozen (cln_vzero, steady start)
  bool fs;                     // face F stored (CLF_N)
  bool hi;                     // face momentum state F^H (w = 0)
  int xq;                      // face slots qL, qR of the lagged cross donor part,
                               // explicit part, C(E_k) (-1: central)
  DvceArray1D<Real> ccnt;      // clamp counts (VET_CC_*, ClampReport)
  bool fa;                     // the faces' momentum terms in CLF_PT (LayerShare)
  bool fwc;                    // al, ar and the cross factor from CLF_QL
  bool wz = false;             // (HrFaceF: FaceFlux at w = 0)
  DvceArray5D<Real> fcell;     // (the cell F of the iterate, m, 3, k, j, i)
  DvceArray5D<Real> fray;      // (the rays' flux factor h+ + h-, m, 3, k, j, i)
  DvceArray5D<Real> op;        // opacities (VET_OP_*)
  int nf;                      // number of flux components (dimensions)
  int is, ie, js, je, ks, ke;
  bool multi_d, three_d;
  bool sph;                    // spherical polar (r, theta, phi), orthonormal basis
  bool icd;                    // sp, cs without a ray cut: D = I/3 at the inner x1 face
  bool str1;                   // Cartesian with a stretched x1 (Mesh::cart_str1)
  bool geo;                    // sph, cub or str1: the metric arrays below are set
  bool fsf;                    // face_surface (SurfaceFace)
  bool alg = false;            // advect_light = gas (AdvectLight),
  int edep = 1;                //   the depth of E_k's ghosts,
  DvceArray4D<uint8_t> sfo;    //   the gas's first-order faces (FaceSlip; may be empty)
  bool fdb;                    // face_donor_both (RayFaceDepth)
  bool rsl;                    // ray_slope (RayFaceDepth, x1 faces)
  bool bfr = false;            // ray_face_own: the bracket takes the rays' own face sum
  bool bfq = false;            // ray_face_own: the donors' E_old blend
  bool bfl = false;            // ray_book_lite on cs: the x1 face sums are the face's own
  bool bfn1 = false, bfnt = false, bfg = false;   // (ray_face_own_mask 8 / 16, diagnostic: bit 1 not on x1 / lateral; 32: lateral sums without the area ratio)
  bool ffv = false;            // ray_fvc: the rays' booked face sums are the faces' own
  // ray_fvc under the ray cut (line-3y): the walk runs the cells from fvc_wcb(m) up
  // (block-local); the faces of the cells below are today's (RayFaceSums, RayFaceIn,
  // no ray_face_own, capped g+-, face_in as cln_fin): FvcBelow
  bool fcut = false;
  DvceArray1D<int> fcb;
  bool fina = false;           // face_in as without ray_fvc (cln_fin), below the walk
  int sfs = -1;                // the face law's slots of cs (CLN_NSF, SbracketDir; -1 none)
  bool sff = false;            // TEST env TRK_FF: the lines' own face sum at every depth
  bool sfr = false;            //   (at x1 faces alone)
  DvceArray5D<Real> sfd;       //   (= 2: what it is above the face law's, FaceHold)
  bool sfq = false;            // TEST env TRK_EQ: an opaque cell's light per E, not per J
  DvceArray5D<Real> kd;        // the faces' depth over t_L + t_R (KirchFaces; empty: 1)
  bool trk = false;            // ray_trk: an open x1 face too carries the rays' own flux
  Real *fvw = nullptr;         // dbg_fvc_wire: the rows' read counts (fvc_wcnt), or none
  bool fin;                    // face_in (FaceBracket)
  int bsl = -1;                // light falls on an x1 end: the first of cln_s's CLN_NBT
                               // slots (BathRows); -1 none
  bool bok = false;            // ray_book: a face's half ranges are the rays' books
  bool bkr = false;            // ray_book_rest: at most 1, the rest a known flux
  bool bksw = false;           // ray_book_srcw: the books' source at the faces' w
  bool bkff = false;           // ray_book_face_f: a thin cell's x1 F from its x1 faces
  bool fsl = true;             //   with its flux of E* (FaceSource)
  bool rfl = true;             // a reflecting wall on some side of the mesh
  DvceArray4D<Real> vol;       // cell volumes
  DvceArray4D<Real> area[3];   // face areas normal to x1, x2, x3
  DvceArray4D<Real> dxf[3];    // distances between the cell centres across those faces
  DvceArray2D<Real> x1v, x1f;  // cell-centre (volume centroid) and face radii
  bool x1w, x2w;               // dr, sp's dtheta vary along x1, x2 (FaceMeanL)
  DvceArray2D<Real> x2v, x2f;  // cell-centre and face polar angles
  DvceArray3D<Real> tg;         // tan, tan, sin, sin of x2v, x2f, x2v, x2f by (m, q, j)
  Real cseam;                  // cot of a theta-periodic seam face: its two copies' mean
  // cubed sphere: y in the cell's frame (r, theta, phi); g the geometry (CLG_*)
  bool cub;
  bool ys = false;    // lateral sums Y off the cubed sphere
  DvceArray5D<Real> yl;   //   (cln_yl, LatSlots; the cubed sphere's: CLW_L + 3 q)
  DvceArray4D<Real> ae0;   // cubed sphere: pcoord's radial face area (DivW)
  DvceArray4D<Real> ftl;   // sph: the rays' face vectors (m, dir, b, j) (cln_ftl)
  DvceArray4D<Real> cfa;   // cubed sphere: r-face vector area / r_f^2 (vgd_cfa, CsFaceS)
  CsGeoArrays g;
  // the gas energy also holds d phi (<hydro>/etotgrav) and |B|^2/2 (<mhd>)
  bool etg, mhd;
  DvceArray4D<Real> phi, emag;
};

//----------------------------------------------------------------------------------------
//! \struct CaseArgs
//! \brief SolveArgs of the 3-D star solve with gas, spherical polar or (Cub) the cubed
//! sphere (UseCase), with its switches as constants that hide the members: a kernel on it
//! compiles the one case it runs, so it needs less stack and fewer spilled registers; the
//! same operations in the same order.  V: 0 the args, 1 RhsFaces' F^H state, 2 its source
//! args (no donor split), 3 these at w = 0 (HrFaceF's telegraph branch), 4 the F^H state
//! without stored faces, 5 the args without the gas terms (FaceBracket).
//! A layered mesh (lay) stays a run-time switch.  Adds no data: a SolveArgs pointer
//! is read as one (WithCase)

template <int V = 0, bool In = false, bool Cub = false>
struct CaseArgs : public SolveArgs {
  static constexpr bool inr = In;
  static constexpr bool sph = !Cub, cub = Cub, str1 = false, geo = true;
  static constexpr bool multi_d = true, three_d = true, ys = !Cub;
  static constexpr bool feedback = (V != 5);
  static constexpr bool fsf = false, fsl = (V != 2 && V != 3), rfl = false, fwc = false;
  static constexpr bool hi = (V == 1 || V == 4), fs = (V == 1), wz = (V == 3);
  static constexpr int nf = 3, xq = (V == 2 || V == 3) ? -1 : CLF_NF;
};

// slots of the lateral sums Y off the cubed sphere (CsLateralStress): a face along d
// reads component d of the two other families, slots 2 d, 2 d + 1 (the lower family
// first); spherical-polar phi faces take the torque form (FaceStress), so none
inline int LatSlots(const Mesh *pm) {return pm->use_spherical_polar ? 4 : 6;}

template <bool Cub>
inline bool UseCase(const SolveArgs &x) {
  return x.sph == !Cub && x.cub == Cub && !x.str1 && x.geo && x.multi_d && x.three_d &&
         x.ys == !Cub && x.feedback && !x.fsf && !x.rfl && !x.fwc && !x.wz && !x.hi &&
         x.nf == 3 && x.xq == CLF_NF;
}

//----------------------------------------------------------------------------------------
//! \struct InnerArgs
//! \brief SolveArgs (any mesh) of a kernel over a direction's faces that end no
//! MeshBlock: IsBoundaryFace of its own face is false at compile time, so the boundary
//! conditions' code and the forms without a FacePre are not in it (a kernel larger than
//! the GPU's instruction cache waits for its code)

struct InnerArgs : public SolveArgs {
  static constexpr bool inr = true, fwc = false;   // (fwc: set after the faces' passes)
};

inline const InnerArgs *AsInner(const SolveArgs *px) {
  static_assert(sizeof(InnerArgs) == sizeof(SolveArgs), "InnerArgs adds no data");
  return static_cast<const InnerArgs *>(px);
}

//----------------------------------------------------------------------------------------
//! \fn void WithCase
//! \brief f(c) with the case c of the solve's args x: c.As<V, In>(px) reads device args
//! as that case's CaseArgs; any other mesh or switch: as they are (In: InnerArgs), from pg
//! where given (args whose switches CaseArgs' V holds as constants)

template <bool Cub>
struct StarCase {
  template <int V = 0, bool In = false>
  static const CaseArgs<V, In, Cub> *As(const SolveArgs *px,
                                        const SolveArgs * = nullptr) {
    static_assert(sizeof(CaseArgs<V, In, Cub>) == sizeof(SolveArgs), "adds no data");
    return static_cast<const CaseArgs<V, In, Cub> *>(px);
  }
};

struct AnyCase {
  template <int V = 0, bool In = false>
  static auto As(const SolveArgs *px, const SolveArgs *pg = nullptr) {
    if constexpr (In) {
      return AsInner(pg ? pg : px);
    } else {
      return pg ? pg : px;
    }
  }
};

template <typename F>
inline void WithCase(const SolveArgs &x, const F &f) {
  if (UseCase<false>(x)) {
    f(StarCase<false>());
  } else if (UseCase<true>(x)) {
    f(StarCase<true>());
  } else {
    f(AnyCase());
  }
}

// the cubed sphere's geometry slot C + n (g.At<C>, for an args type SA)
template <int C, typename SA>
KOKKOS_FORCEINLINE_FUNCTION
Real CsG(const SA &x, const int m, const int n, const int k, const int j, const int i) {
  return x.g.template At<C>(m,n,k,j,i);
}

// inverse cell width along x(d+1) of MeshBlock m (a layered mesh: its row's)
template <typename SA>
KOKKOS_INLINE_FUNCTION
Real InvDx(const SA &x, const int d, const int m) {
  return x.lay ? x.lidx(m,d) : x.idx[d];
}

// operator row: coefficients of E at the cell and its 18 face/edge neighbours.
// Slot of (dk, dj, di): 0 the cell; 1 + 2 a + (d > 0) faces along axis a (i, j, k);
// 7 + 4 p + 2 (d1 > 0) + (d2 > 0) edges in plane p of axes (j, i), (k, i), (k, j)
constexpr int CLN_ST = 19;

KOKKOS_INLINE_FUNCTION
constexpr int StSlot(const int dk, const int dj, const int di) {
  return ((dk != 0) + (dj != 0) + (di != 0) == 0) ? 0 :
         ((dk != 0) + (dj != 0) + (di != 0) == 1) ?
         1 + 2*((dk != 0) ? 2 : (dj != 0)) + (dk + dj + di > 0) :
         7 + 4*((dk == 0) ? 0 : ((dj == 0) ? 1 : 2)) + 2*(((dk == 0) ? dj : dk) > 0) +
         (((di == 0) ? dj : di) > 0);
}

KOKKOS_INLINE_FUNCTION
void StOff(const int s, int &dk, int &dj, int &di) {   // (the offset of slot s)
  dk = dj = di = 0;
  if (s > 0 && s < 7) {
    const int d = ((s - 1) % 2) ? 1 : -1;
    ((s < 3) ? di : ((s < 5) ? dj : dk)) = d;
  } else if (s >= 7) {
    const int p = (s - 7)/4, d1 = (((s - 7)/2) % 2) ? 1 : -1, d2 = ((s - 7) % 2) ? 1 : -1;
    ((p == 0) ? dj : dk) = d1;
    ((p == 2) ? dj : di) = d2;
  }
}

//----------------------------------------------------------------------------------------
//! \fn Real GasEint
//! \brief gas internal energy of uh at (k,j,i): total less ekin, d phi (etotgrav) and
//! the magnetic energy, as RadiationVet::Opacity forms it

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real GasEint(const SA &x, const DvceArray5D<Real> &uh, const Real ekin,
             const int m, const int k, const int j, const int i) {
  Real eint = uh(m,IEN,k,j,i) - ekin;
  if (x.etg) eint -= uh(m,IDN,k,j,i)*x.phi(m,k,j,i);
  if (x.mhd) eint -= x.emag(m,k,j,i);
  return eint;
}

//----------------------------------------------------------------------------------------
//! \fn bool FvcBelow
//! \brief ray_fvc under the ray cut: true if the face of cell (m, i) (its low x1 face,
//! or its lateral faces) lies below the walk (cell i below fvc_wcb(m)): today's rows

template <typename SA>
KOKKOS_INLINE_FUNCTION
bool FvcBelow(const SA &x, const int m, const int i) {
  return x.ffv && x.fcut && (i - x.is) < x.fcb(m);
}

//----------------------------------------------------------------------------------------
//! \fn int FaceBc
//! \brief boundary type of side s of MeshBlock m: the mesh's on a physical boundary,
//! VET_IBC_PERIODIC on a face shared with a MeshBlock or panel

template <typename SA>
KOKKOS_INLINE_FUNCTION
int FaceBc(const SA &x, const int m, const int s) {
  const BoundaryFlag f = x.mbc(m,s);
  return (f == BoundaryFlag::block || f == BoundaryFlag::periodic ||
          f == BoundaryFlag::panel) ? VET_IBC_PERIODIC : x.bc[s];
}

//----------------------------------------------------------------------------------------
//! \fn bool IsOpenFace
//! \brief true if side s of MeshBlock m lets the rays' flux through (not wall or flux)

template <typename SA>
KOKKOS_INLINE_FUNCTION
bool IsOpenFace(const SA &x, const int m, const int s) {
  const int bc = FaceBc(x, m, s);
  return bc != VET_IBC_REFLECT && bc != VET_IBC_FLUX;
}

//----------------------------------------------------------------------------------------
//! \struct HaloShell
//! \brief cells of an n3 x n2 x n1 array outside the inner box [k0,k1]x[j0,j1]x[i0,i1]
//! (inset by g), numbered plane by plane

struct HaloShell {
  int n1, n2, n3, i0, i1, j0, j1, k0, k1;
  int nio, ncell;
  HaloShell(const int n3_, const int n2_, const int n1_, const int g, const int is,
            const int ie, const int js, const int je, const int ks, const int ke,
            const bool md, const bool td) :
      n1(n1_), n2(n2_), n3(n3_), i0(is + g), i1(ie - g), j0(md ? js + g : 0),
      j1(md ? je - g : n2_ - 1), k0(td ? ks + g : 0), k1(td ? ke - g : n3_ - 1) {
    nio = n1 - (i1 - i0 + 1);
    ncell = n3*n2*n1 - (k1 - k0 + 1)*(j1 - j0 + 1)*(i1 - i0 + 1);
  }
  bool Empty() const {return i1 < i0 || j1 < j0 || k1 < k0;}
};

//----------------------------------------------------------------------------------------
//! \fn void HaloShellCell
//! \brief cell (k,j,i) number q of the shell s

KOKKOS_INLINE_FUNCTION
void HaloShellCell(const HaloShell &s, int q, int &k, int &j, int &i) {
  const int np = s.n2*s.n1, nj = s.j1 - s.j0 + 1;
  const int pl = np - nj*(s.i1 - s.i0 + 1), nb = s.k0*np, nm = (s.k1 - s.k0 + 1)*pl;
  if (q < nb || q >= nb + nm) {
    if (q >= nb) q -= nb + nm - (s.k1 + 1)*np;
    k = q/np;
    j = (q - k*np)/s.n1;
    i = q - k*np - j*s.n1;
    return;
  }
  q -= nb;
  k = s.k0 + q/pl;
  int r = q%pl;
  const int rb = s.j0*s.n1, rm = nj*s.nio;
  if (r < rb || r >= rb + rm) {
    if (r >= rb) r -= rb + rm - (s.j1 + 1)*s.n1;
    j = r/s.n1;
    i = r%s.n1;
    return;
  }
  r -= rb;
  j = s.j0 + r/s.nio;
  const int t = r%s.nio;
  i = (t < s.i0) ? t : s.i1 + 1 + (t - s.i0);
}

//----------------------------------------------------------------------------------------
//! \fn void SlotAdd, SlotSum
//! \brief counters of a kernel over many faces or cells: exact, utils/repro_sum.hpp

using repro::SlotView;
using repro::SlotScratch;
using repro::SlotAdd;
using repro::SlotSum;

//----------------------------------------------------------------------------------------
//! \struct MgLevel
//! \brief one level of the multigrid: its blocks, vectors and their slots

struct MgLevel {
  WorkVec u;                    // blocks and vectors (m, slot, k, j, i)
  int o[3];                    // index of the first active cell along x1, x2, x3
  int n[3];                    // active cells along x1, x2, x3
  int t[3];                    // cells of a tile along x1, x2, x3 (layout_tile)
  int a0;                      // diagonal block
  int sm[3], sp[3];            // blocks of the lower and upper neighbour along each dir
  int lev = 0;                 // the level (0: the mesh)
};

// slots of a coarse mg level (cln_mg): x1-line coefficients, diagonal and Thomas scratch
// as CLW_AM..CLW_CP, then as CLW_TM
constexpr int CLS_A0 = 1;    // diagonal (CLS_A0 -+ 1: E_{i-1}, E_{i+1}; + 2: scratch)
constexpr int CLS_TM = 4;    // E_{j-1}, E_{j+1}, E_{k-1}, E_{k+1}
constexpr int CLS_B = 8;     // right-hand side
constexpr int CLS_X = 9;     // solution
constexpr int CLS_N = 10;

// heavy per-cell reductions at 256 threads per block (HIP's 1024 default caps VGPRs at
// 128 on gfx942 and spills); max reductions and counts are bitwise.
using SolveRp256 = Kokkos::RangePolicy<DevExeSpace, Kokkos::LaunchBounds<256, 1>>;

// heavy per-cell passes: 2 blocks of 256 per SM (<= 128 registers) on CUDA, 1 on HIP
#if defined(KOKKOS_ENABLE_CUDA)
static constexpr int SolveLbMb(int mb) {return mb;}
#else
static constexpr int SolveLbMb(int) {return 1;}
#endif

using SolveRpLb2 =
    Kokkos::RangePolicy<DevExeSpace, Kokkos::LaunchBounds<256, SolveLbMb(2)>>;

//----------------------------------------------------------------------------------------
//! \fn void RadVetFatal
//! \brief stops the run with a message about an unsupported clean-scheme setup

static inline void RadVetFatal(const std::string &msg) {
  std::cout << "### FATAL ERROR in " << __FILE__ << std::endl << msg << std::endl;
  std::exit(EXIT_FAILURE);   // (main's FatalExit)
}

}  // namespace radvet

#endif  // RAD_VET_SOLVE_RAD_VET_ARGS_HPP_
