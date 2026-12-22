#ifndef RAD_VET_PARAMS_RAD_VET_DEFS_HPP_
#define RAD_VET_PARAMS_RAD_VET_DEFS_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_defs.hpp
//! \brief array slots, key values, small structs, restart block markers and device-inline
//! helpers of <rad_vet>.

#include <math.h>

#include <array>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <map>
#include <memory>
#include <string>
#include <future>  // NOLINT(build/c++11)
#include <iostream>
#include <thread>  // NOLINT(build/c++11)
#include <vector>
#include "athena.hpp"
#include "globals.hpp"
#include "eos/eos_table.hpp"
#include "parameter_input.hpp"
#include "tasklist/task_list.hpp"
#include "bvals/bvals.hpp"
#include "utils/time_table.hpp"

namespace radvet {
struct SolveArgs;   // rad_vet_args.hpp
struct MgLevel;  // rad_vet_args.hpp

//! \struct WorkVec
//! \brief the clean work vectors cln_w (CLW_*): slots n < ns in s, the layout's own
//! slots in o (n - ns; in mem_arena, MemArenaSeal)

struct WorkVec {
  DvceArray5D<Real> s, o;
  int ns = 1 << 30;
  WorkVec() = default;
  WorkVec(const DvceArray5D<Real> &a) : s(a) {}   // NOLINT (one array)
  KOKKOS_FORCEINLINE_FUNCTION
  Real &operator()(const int m, const int n, const int k, const int j,
                   const int i) const {
    return (n < ns) ? s(m,n,k,j,i) : o(m,n-ns,k,j,i);
  }
  // (host) slot n's array and its index there
  const DvceArray5D<Real> &Arr(const int n) const {return (n < ns) ? s : o;}
  int Idx(const int n) const {return (n < ns) ? n : n - ns;}
};

//! \struct FaceVars
//! \brief the face variables of one direction (CLF_*): slots n < CLF_NS in s, the others
//! (dead across a closure build) in o (n - CLF_NS; over the intensities, MemArenaBind)

constexpr int CLF_NS = 11;

struct FaceVars {
  DvceArray5D<Real> s, o;
  KOKKOS_FORCEINLINE_FUNCTION
  Real &operator()(const int m, const int n, const int k, const int j,
                   const int i) const {
    return (n < CLF_NS) ? s(m,n,k,j,i) : o(m,n-CLF_NS,k,j,i);
  }
  KOKKOS_FORCEINLINE_FUNCTION
  int extent_int(const int r) const {return s.extent_int(r);}   // (not of the slots)
};

// cubed-sphere geometry (array cln_gn), Cartesian components
constexpr int CLG_N = 0;     // unit normal of the lower face along dir: CLG_N + 3 dir
constexpr int CLG_X = 9;     // cell centroid
constexpr int CLG_R = 12;    // r_hat of the cell centre (the hydro's, hydro_am.hpp)
constexpr int CLG_E = 15;    // the hydro's unit panel tangents e_xi, e_eta (+3)
constexpr int CLG_M = 21;    // first moment int x dA of the lower x2, x3 face (+3)
constexpr int CLG_F = 27;    // exchanged: normal of the lower x2 face, volume
                             // (+3), normal of the lower x3 face (+4), MeshBlock gid (+7)
constexpr int CLG_A = 35;    // exchanged: x1 area at the volume centroid; mean area
                             // of the two faces of family x2, x3 (+1, +2), AreaRatio
constexpr int CLG_Q = 38;    // face family and orientation in the owner's axes
                             // (CsSlotQ), 4 bits per x2 (low) and x3 face
constexpr int CLG_L = 39;    // shift of the lower x2, x3 (+1) face's stress along a panel
                             // seam (CsSeamShift), > 0 towards +x3, +x2; 0 off a seam
constexpr int CLG_NV = 41;
constexpr int CLG_NA = 27;   // components of CsGeoArrays::a

//! \struct CsGeoArrays
//! \brief cln_gn (CLG_*) in two arrays: components constant along x1 (CLG_N, CLG_R,
//! CLG_E, CLG_F, CLG_F + 4..6, CLG_Q, CLG_L) once per (m,k,j) and x1 range (low ghosts,
//! active, high ghosts) in a; the others (CLG_X, CLG_M, CLG_F + 3, CLG_F + 7, CLG_A) in r

struct CsGeoArrays {
  DvceArray5D<Real> r, a;
  int is = 0, ie = 0;
  KOKKOS_FORCEINLINE_FUNCTION
  static constexpr int Slot(const int n) {   // a: n >= 0, r: -1 - n
    // a table, not a branch chain: keeps the face kernels' registers on the GPU
    constexpr signed char t[CLG_NV] = {0, 1, 2, 3, 4, 5, 6, 7, 8, -1, -2, -3, 9, 10, 11,
      12, 13, 14, 15, 16, 17, -4, -5, -6, -7, -8, -9, 18, 19, 20, -10, 21, 22, 23, -11,
      -12, -13, -14, 24, 25, 26};
    return t[n];
  }
  // component B + o with B a compile-time start of a contiguous run: no table lookup
  template <int B>
  KOKKOS_FORCEINLINE_FUNCTION
  Real At(const int m, const int o, const int k, const int j, const int i) const {
    constexpr int s = Slot(B);
    if constexpr (s >= 0) {
      return a(m,s+o,k,j,(i < is) ? 0 : ((i > ie) ? 2 : 1));
    } else {
      return r(m,-1-s+o,k,j,i);
    }
  }
  KOKKOS_FORCEINLINE_FUNCTION
  Real operator()(const int m, const int n, const int k, const int j, const int i) const {
    const int s = Slot(n);
    return (s >= 0) ? a(m,s,k,j,(i < is) ? 0 : ((i > ie) ? 2 : 1)) : r(m,-1-s,k,j,i);
  }
};

// indices of the evolved moments in u0(m,n,k,j,i)
constexpr int VET_E  = 0;
constexpr int VET_F1 = 1;
constexpr int VET_F2 = 2;
constexpr int VET_F3 = 3;
constexpr int VET_NVAR = 4;

// explicit stages of the PD-ARS (Chu et al. 2019) integrator per substep
constexpr int VET_NSTAGE = 2;

//! \fn VetCurvedRays
//! \brief spherical polar, cubed sphere: the rays of closure = sc (vet_gd = false is
//! refused by CheckKeys)
inline bool VetCurvedRays(ParameterInput *pin) {
  return true;
}
//! \fn VetLzKey
//! \brief key of the clean L_z ledger (k1: and K1's sum) on every mesh
inline const char *VetLzKey(const bool k1) {return k1 ? "lz_ledger_k1" : "lz_ledger";}

// components of RadiationVet::vet_cell (closure = sc)
constexpr int VETRAY_CHX = 0;   // extinction rho (kappa_F + kappa_s) [1/length]
constexpr int VETRAY_SRC = 1;   // source function in E units (4 pi S / c)
constexpr int VETRAY_J   = 2;   // E of the formal solution (4 pi J / c)
constexpr int VETRAY_K11 = 3;   // K_ab in E units: 11 22 33 12 13 23
constexpr int VETRAY_H1  = 9;   // F_a / c of the formal solution: 1 2 3
constexpr int VETRAY_CHI = 12;  // the uniaxial projection: chi, n1, n2, n3
constexpr int VETRAY_N1  = 13;
constexpr int VETRAY_D11 = 16;  // vet_tensor = full: guarded D = K/J, 11 22 33 12 13 23
constexpr int VETRAY_GD  = 22;  // full: |D_guarded - D_raw| (max norm) of the cell
constexpr int VETRAY_HP1 = 23;  // sum w I max(mu_a, 0), a = 1 2 3 (half-range)
constexpr int VETRAY_NL  = 26;  // sum w |I - S| (C1 non-locality), fs only
constexpr int VETRAY_EPS = 27;  // thermal fraction min(kappa_P/chi, 1) (fs)
constexpr int VETRAY_NC  = 28;
// closure_consistency (ScSlabFaceSum, the slots of VetScFaceSum): ray fluxes sum w g
// Phi, sum w g Phi Omega_b (g = |mu_1| dx2/dx1) through the low x2 face; sum w mu_1 I,
// sum w mu_1 I Omega_b through the x1 boundary face and the low x1 face; x3 as x2
constexpr int VETRAY_F2  = 37;
constexpr int VETRAY_F1  = 41;
constexpr int VETRAY_FX  = 45;
constexpr int VETRAY_F3  = 49;
constexpr int VETRAY_NFS = 16;  // the face sums F2, F1, FX, F3
// extra vgd_hr components of the vet_gd thin switch (ScHalfRange)
constexpr int VET_VGD_HRC1 = 6;     // C1 = sum w |I - S| / J
constexpr int VET_VGD_HREP = 7;     // eps = min(kappa_P/chi, 1) (1 where chi = 0)
constexpr int VET_VGD_HRJ  = 8;     // J (E units)
constexpr int VET_VGD_HRNX = 9;
// Storage with cmake -D Athena_VET_RAY_FLOAT=ON (values are loaded into Real, computed
// in Real and rounded once when stored), 5 bytes each: RayReal, the rays kept between
// sweeps (I^n, I^{n-1}, V, the stage vectors); HistReal, the closure's moment history.
// Not float rays: the change of a step below a float's last digit is lost in the same
// direction every step, which costs the second order in time.  Not a float history: its
// 6e-8 drives a star at rest (wb_sp, wb_cs) and breaks its symmetry (wedge_sym).  Not
// the sweep's own intensities: rounded there, the star decks' first closure and L_z do
// not settle

//! \struct PackReal
//! \brief a Real in 5 bytes, to nearest: a float's sign and exponent, 31 mantissa bits
//! (2.3e-10; 0 below 2^-126, the largest value from 2^128 on)

struct PackReal {
  std::uint8_t b[5];
  PackReal() = default;
  PackReal(const PackReal &) = default;
  KOKKOS_FORCEINLINE_FUNCTION PackReal &operator=(const PackReal &o) {
    Put(o.Bits());
    return *this;
  }
  // the 40 bits.  GPU: from the two aligned 32-bit words that hold the 5 bytes (both hold
  // at least one of them, so no read leaves the allocation), not byte by byte
  KOKKOS_FORCEINLINE_FUNCTION std::uint64_t Bits() const {
#if defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__)
    const std::uintptr_t p = reinterpret_cast<std::uintptr_t>(b);
    const auto *q = reinterpret_cast<const std::uint32_t *>(p & ~std::uintptr_t{3});
    const std::uint64_t u = (static_cast<std::uint64_t>(q[1]) << 32) | q[0];
    return (u >> (8*(p & 3))) & 0xffffffffffULL;
#else
    std::uint64_t u = 0;
    for (int i = 0; i < 5; ++i) u |= static_cast<std::uint64_t>(b[i]) << (8*i);
    return u;
#endif
  }
  KOKKOS_FORCEINLINE_FUNCTION void Put(const std::uint64_t u) {
#if (defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__))
    const std::uintptr_t p = reinterpret_cast<std::uintptr_t>(b);
    if (p & 1) {
      b[0] = static_cast<std::uint8_t>(u);
      *reinterpret_cast<std::uint16_t *>(p + 1) = static_cast<std::uint16_t>(u >> 8);
      *reinterpret_cast<std::uint16_t *>(p + 3) = static_cast<std::uint16_t>(u >> 24);
    } else {
      *reinterpret_cast<std::uint16_t *>(p) = static_cast<std::uint16_t>(u);
      *reinterpret_cast<std::uint16_t *>(p + 2) = static_cast<std::uint16_t>(u >> 16);
      b[4] = static_cast<std::uint8_t>(u >> 32);
    }
#else
    for (int i = 0; i < 5; ++i) b[i] = static_cast<std::uint8_t>(u >> (8*i));
#endif
  }
  KOKKOS_FORCEINLINE_FUNCTION explicit PackReal(const Real v) {Set(v);}
  KOKKOS_FORCEINLINE_FUNCTION PackReal &operator=(const Real v) {Set(v); return *this;}
  KOKKOS_FORCEINLINE_FUNCTION PackReal &operator+=(const Real v) {
    Set(Real(*this) + v);
    return *this;
  }
  KOKKOS_FORCEINLINE_FUNCTION PackReal &operator*=(const Real v) {
    Set(Real(*this)*v);
    return *this;
  }
  KOKKOS_FORCEINLINE_FUNCTION void Set(const double v) {
    // (the double's exponent rebiased to 8 bits; its mantissa rounded to 31)
    const std::uint64_t w = Kokkos::bit_cast<std::uint64_t>(v);
    std::uint64_t u = (w & 0x7fffffffffffffffULL) + (1ULL << 20);
    const std::int64_t e = static_cast<std::int64_t>(u >> 52) - 896;
    u = (e <= 0) ? 0 : ((e >= 255) ? 0x7fffffffffULL : ((u - (896ULL << 52)) >> 21));
    Put(u | ((w >> 63) << 39));
  }
  KOKKOS_FORCEINLINE_FUNCTION operator Real() const {return Get();}
  KOKKOS_FORCEINLINE_FUNCTION double Get() const {
    const std::uint64_t u = Bits(), a = u & 0x7fffffffffULL;
    return Kokkos::bit_cast<double>(((a == 0) ? 0 : ((a << 21) + (896ULL << 52))) |
                                    ((u >> 39) << 63));
  }
};

// a restart channel's 5 bytes (Time2RstBytes; exact for PackReal's values)
struct Rst40 {
  static void Put(const double v, unsigned char *p) {
    PackReal x;
    x.Set(v);
    std::memcpy(p, x.b, 5);
  }
  static double Get(const unsigned char *p) {
    PackReal x;
    std::memcpy(x.b, p, 5);
    return x.Get();
  }
};

#if defined(VET_RAY_FLOAT) && VET_RAY_FLOAT
static_assert(sizeof(Real) == 8, "Athena_VET_RAY_FLOAT with single precision");
using RayReal = PackReal;
using HistReal = PackReal;
constexpr Real kRayRound = 1.0/4294967296.0;   // a stored ray's rounding: 2^-32 of it
#else
using RayReal = Real;
using HistReal = Real;
constexpr Real kRayRound = 0.0;
#endif
using HistArr5D = DvceArray5D<HistReal>;
using RayArr5D = DvceArray5D<RayReal>;

#ifdef VET_VGD_NMAX_BUILD
constexpr int VET_VGD_NMAX = VET_VGD_NMAX_BUILD;   // cmake -D Athena_M1_VGD_NMAX
#else
constexpr int VET_VGD_NMAX = 432;   // vet_gd: max directions
#endif
// components of opac, all stored as rho*kappa (inverse length)
constexpr int VET_OP_P = 0;  // rho kappa_P, Planck (emission) mean
constexpr int VET_OP_E = 1;   // rho kappa_E, energy (absorption) mean
constexpr int VET_OP_T = 2;   // rho (kappa_F + kappa_s): transport opacity (flux source,
                             // tau_face)
constexpr int VET_NOPAC = 3;

// <rad_vet>/opacity
constexpr int VET_OPAC_CONST    = 0;
constexpr int VET_OPAC_POWERLAW = 1;
constexpr int VET_OPAC_USER     = 2;
constexpr int VET_OPAC_TABLE    = 3;   // stellar Rosseland + Planck tables

// <rad_vet>/force_reference: what the momentum coupling subtracts from the radiative
// force (arad_ref)
constexpr int VET_FREF_NONE    = 0;
constexpr int VET_FREF_WB_ARAD = 1;
constexpr int VET_FREF_CLEAN   = 2;   // its own force of the first solve
// (internal, no key value) a stored vector reference, cln_fref 0..2: wb_level's phi bins
constexpr int VET_FREF_VEC     = 3;

//----------------------------------------------------------------------------------------
//! \struct VetOpacTab
//! \brief the stellar opacity tables as device Views held by value (capturable in a
//! device lambda); one (log10 T, log10 rho) grid, read with RosselandTable.
//! Lookup in K and g/cm^3: T[K] = T_code*tunit, rho = rho_code*dunit; kunit converts
//! cm^2/g to code units.

struct VetOpacTab {
  DvceArray2D<Real> kr;        // log10 kappa_Rosseland [cm^2/g], (iT, iD)
  DvceArray2D<Real> kp;        // log10 kappa_Planck    [cm^2/g], same grid
  DvceArray1D<Real> lT, lD;    // log10 T[K], log10 rho[g/cm^3]
  int nT = 0, nD = 0;
  Real tunit = 1.0;
  Real dunit = 1.0;
  Real kunit = 1.0;
  // vet_scatter: split of kappa_R into kappa_a = kappa_R - kappa_e and kappa_e.
  // scat 0 none, 1 constant kes, 2 kxe x_e/mu (VetScatterEos); code units (times kunit)
  int scat = 0;
  Real kes = 0.0;    // constant kappa_e (vet_kappa_es)
  Real kfl = 0.0;    // floor: kappa_e <= kappa_R - kfl (vet_kappa_floor)
  Real kxe = 0.0;    // sigma_T/m_u: kappa_e = kxe n_e/(n_tot mu)
  // rt:I's floor gas: kP = kE -> kR + (1 - dfl/rho) (kP - kR); dfl = the EOS dfloor
  // (code units), 0 = off (no hydro)
  Real dfl = 0.0;
  DvceArray1D<Real> cnt;   // clamp counts (cln_ccnt, VET_CC_*)
};

//----------------------------------------------------------------------------------------
//! \fn VetScatterGuard
//! \brief guarded kappa_e (per mass) for total kt: kappa_a = kt - kappa_e >= kfl
KOKKOS_INLINE_FUNCTION
Real VetScatterGuard(const Real kt, const Real ke, const Real kfl) {
  return (kt < ke + kfl) ? fmax(kt - kfl, 0.0) : ke;
}

// entries of the implicit-solve diagnostic counter (see RadiationVet::cnt)
constexpr int VET_CNT_NSOLVE = 0;   // cells handed to the bracketed Newton
constexpr int VET_CNT_ITSUM  = 1;   // total iterations over those cells
constexpr int VET_CNT_ITMAX  = 2;   // largest iteration count of any one cell
constexpr int VET_CNT_NFAIL  = 3;   // cells that hit maxit without reaching the tolerance
constexpr int VET_CNT_NBRAK  = 4;   // cells for which no bracket [T_lo, T_hi] was found
constexpr int VET_NCNT = 5;

// clamps that change a value silently, counted per stage solve (cln_ccnt, CLEAN CLAMP)
constexpr int VET_CC_Y = 0;      // sb takes the comoving E0 below 0 (rhs; counted, not cut)
constexpr int VET_CC_YR = 1;     // the same in the rays' E0 (VetRaySource)
constexpr int VET_CC_H = 2;      // face h+ outside [0, 1] or h- outside [-1, 0]
constexpr int VET_CC_G = 3;      // tilted g+- cut at 1 (FaceBracket)
constexpr int VET_CC_KM = 4;     // telegraph branch at its bound c E (FluxCeiling)
constexpr int VET_CC_TAB = 5;    // opacity table read outside its (T, rho) grid
constexpr int VET_CC_NAN = 6;    // ... with T or rho not finite
constexpr int VET_CC_EI = 7;     // opacity / rays' T: eint <= 0 (rays: < tfloor)
constexpr int VET_CC_RS = 8;     // the rays' rt:I source S <= 0 (VetRaySource: the start)
constexpr int VET_CC_N = 9;
KOKKOS_INLINE_FUNCTION
void ClampCount(const DvceArray1D<Real> &c, const int n) {
  if (c.extent_int(0) <= n) return;
#if defined(__CUDA_ARCH__)
  // one atomic per warp and counter, not per thread: a clamp that hits most cells
  // serialises on one address (an integer count, exact in any order)
  const unsigned g = __match_any_sync(__activemask(), n);
  unsigned l;
  asm("mov.u32 %0, %%laneid;" : "=r"(l));
  if (l == __ffs(g) - 1) atomicAdd(&c(n), static_cast<Real>(__popc(g)));
#else
  Kokkos::atomic_add(&c(n), 1.0);
#endif
}

//----------------------------------------------------------------------------------------
//! \struct RadiationVetTaskIDs
//! \brief container to hold TaskIDs of all rad_vet tasks
struct RadiationVetTaskIDs {
  TaskID irecv;
  TaskID copyu;
  TaskID closure;
  TaskID flux;
  TaskID sendf;
  TaskID recvf;
  TaskID opac;
  TaskID update;
  TaskID coupl;
  TaskID c2p;
  TaskID restu;
  TaskID sendu;
  TaskID recvu;
  TaskID bcs;
  TaskID prol;
  TaskID csend;
  TaskID crecv;
};
//----------------------------------------------------------------------------------------
//! \struct SolvePass
//! \brief state of the passes of one stage solve (StageSolve); host only

struct SolvePass {
  int n = 0, nmax = 1;         // pass, cap of the passes
  bool iterate = false;        // passes (gas coupling, lagged closure), else one solve
  bool clos1 = false;          // the solve takes its own closure once (pass cpass)
  int cpass = 1;
  bool t2stage = false;        // a stage solve (its failure: the backward-Euler redo)
  bool converged = false;
  bool clos = false, opr = false;   // this pass takes a new closure, new opacities
  bool lp = false;             // implicit_lin_maxit: the linear solve ended at its cap
  int nsw = 0;                 // sweeps of the solve
  int nit = 0, nit_sum = 0, nsolve = 0, nneg = 0;
  int ncap = 0;                // restarts of linear solves at their cap (PassSolve)
  std::array<int, 2> nfirst = {0, 0};
  Real tol_nl = 0.0, trel = 0.0;    // tolerance of the changes
  Real de = 0.0, dv = 0.0;     // the pass's changes of E and v, the ones before
  Real de0 = 1.0e300, dv0 = 1.0e300;
  Real dnl = 0.0, dnl0 = -1.0; // the last pass's change and the one before
  std::vector<Real> rhist;     // changes of the passes (clean_gas_newton_switch)
  // a change that stopped decreasing within 100 x both its round-off level (cln_fe,
  // cln_fv) and tol_nl is converged too
  bool Settled(const Real d, const Real d0, const Real f) const {
    return Settled(d, d0, f, tol_nl);
  }
  // (the same against tolerance t: the velocity test under newton_dv_tol)
  bool Settled(const Real d, const Real d0, const Real f, const Real t) const {
    return d < t || (d > 0.5*d0 && d < 100.0*fmin(f, t));
  }
};

// ---- implicit transport: key values, work-array layouts, restart block markers
// Restart block markers (8 bytes).  Each block is written behind the previous one only
// when its state exists; a file without it restarts from the cold state.
// implicit_predictor = step: int32 have, int32 ncomp, Real pred_dt; ncomp slabs of ipred
constexpr char kVetPredRstMagic[8] = {'M', '1', 'P', 'R', 'E', 'D', '0', '1'};

// t2_solve: what the next ImplicitSolve does
constexpr int VET_T2S_NONE = 0;     // plain backward Euler
constexpr int VET_T2S_BESTORE = 1;  // backward Euler, K1 = (Y - rhs)/dt stored
constexpr int VET_T2S_STAGE1 = 2;   // stage solve 1 (gamma dt), K2 stored
constexpr int VET_T2S_STAGE2 = 3;   // stage solve 2 (gamma dt), K1 (FSAL) stored
// p_ledger: the slope a write-back's sums take (stage 1: K2, else K1; -1 none)
inline int PSlope(const int t2s) {
  return (t2s == VET_T2S_NONE) ? -1 : t2s == VET_T2S_STAGE1;}
// channels of t2k1 / t2k2 / t2inc: E, gas momentum, total energy, face fluxes F0 x1..x3
constexpr int VET_T2_E = 0;
constexpr int VET_T2_M1 = 1;
constexpr int VET_T2_EN = 4;
constexpr int VET_T2_F1 = 5;
constexpr int VET_T2_NK = 8;
// vet_sc: extrapolated components of vet_cell (VETRAY_CHI .. VETRAY_D11+5)
constexpr int VET_T2_NVET = 10;
// sdirk2 slope: int32 have, int32 nch, Real pred2_dt, dt_prev, vprev; nch slabs
// (K1, ipred2, vet_prev) behind the predictor slabs
constexpr char kVetTime2RstMagic[8] = {'M', '1', 'T', 'I', 'M', 'E', '2', 'A'};
// the layout version of that block (Time2RstNchWant); a file of another one is refused
constexpr int kVetRstVersion = 11;
// (independent I/O: then one RstBox per channel, its fill bits and the box (k, j, i) of
// its other cells on every MeshBlock; the record holds the boxes alone, nch counting its
// whole slabs, and the reader refills the rest: the same channels, fewer bytes)
struct RstBox {std::uint64_t f; std::int32_t lo[3], hi[3];};
// (this bit of the header's version: an int32 per channel behind the boxes, 1 where the
// record holds the channel as float, padded to whole Reals: float in memory,
// Time2RstFlt. The reader widens it, exact; older binaries stop at the header)
constexpr int kRstFltBit = 0x100;
// (with this bit that int32 may also be 5: 5 bytes per value, Rst40)
constexpr int kRst40Bit = 0x400;
// (and this one: a packed file, <output>/compress, so that older binaries stop there too)
constexpr int kRstPackBit = 0x200;
// implicit_one_pass > 0: 9 Reals (last two contractions, solve counters)
constexpr char kVetOnePassRstMagic[8] = {'M', '1', 'O', 'N', 'E', 'P', '0', '1'};
// implicit_mr_every / vet_sc_every > 1: multi-rate window and tensor cadence, 10 Reals
constexpr char kVetMRRstMagic[8] = {'M', '1', 'M', 'R', 'W', 'I', 'N', '1'};
// time2_auto_be back-off while active: int32 len, int32 left
constexpr char kVetAutoBeRstMagic[8] = {'M', '1', 'A', 'U', 'T', 'O', 'B', 'E'};
// old files: closure memory (skipped): int32 have, nch = 4; slabs last
constexpr char kVetCtrRstMagic[8] = {'M', '1', 'C', 'T', 'R', 'L', 'X', '1'};
// rad_signal_speed inputs: int32 have = 1, nch, mode, 0; nch slabs (opac T, tensor)
constexpr char kVetRssRstMagic[8] = {'M', '1', 'R', 'S', 'S', 'I', 'G', '1'};
// vet_gd_async pending source (ln chi, ln S): int32 have = 1, nch = 2, ncycle, 0
constexpr char kVetVgdRstMagic[8] = {'M', '1', 'V', 'G', 'D', 'A', 'S', '1'};
// conservative gas source with sdirk2: int32 have = 1, nch (3 | 0), csk1_ok, 0; nch
// slabs of csk1
constexpr char kVetCskRstMagic[8] = {'M', '1', 'C', 'S', 'K', '1', 'S', '1'};
// time2_face_fct: face fluxes t2pf1 (FaxRst*)
constexpr char kVetFaxRstMagic[8] = {'M', '1', 'F', 'A', 'X', 'R', 'S', '1'};
// vet_rotate_avg history: VET_RA_RST_NH int64 words (older files), then nslab slabs
constexpr char kVetRaRstMagic[8] = {'M', '1', 'R', 'O', 'T', 'A', 'V', '1'};
// old files: stage-2 drop slabs (skipped)
constexpr char kVetThcRstMagic[8] = {'M', '1', 'T', 'H', 'C', 'R', 'S', '1'};
// old files: cross-fade state behind the thc slabs (skipped)
constexpr char kVetXfdRstMagic[8] = {'M', '1', 'X', 'F', 'D', 'R', 'S', '1'};
constexpr int kVetXfdRstNi = 24;  // int64 header words
constexpr int kVetXfdRstNr = 8;   // Real header words
// vet_x1_periodic (adaptive): the last build's exit plane vet_x1ent, ray r of row (k, j)
// at slab r / n1, cell i = r % n1 (RadiationVet::X1eRst*), behind the fax slabs
constexpr char kVetX1eRstMagic[8] = {'M', '1', 'X', '1', 'E', 'R', 'S', '1'};
// ray_fvc: the tile exit planes fvc_fr, each MeshBlock's RayReal bytes in order, 8 per
// Real of its slabs (RadiationVet::FvcRst*), behind the vet_x1 slabs, then (kRho
// geometries) the block's lagged inflow exit energies fvc_rn; header int32 {1, slabs,
// flags (1: planes solved, fvc_psol; + 2 sizeof(RayReal); + 64: fvc_dsb ahead of the
// planes; + 128: fvc_rn behind them), the cold start's cycle fvc_cyc0}
constexpr char kVetFvcRstMagic[8] = {'M', '1', 'F', 'V', 'C', 'R', 'S', '1'};

// boundary types of the implicit solve, as the total normal flux F_f at the face
constexpr int VET_IBC_MARSHAK  = 0;  // free surface, F_f = +- c marshak_q E
constexpr int VET_IBC_FLUX     = 1;  // imposed F_f = implicit_flux_x1min/max
constexpr int VET_IBC_REFLECT  = 2;  // F_f = 0
constexpr int VET_IBC_PERIODIC = 3;  // cyclic tridiagonal (Sherman-Morrison)
constexpr int VET_IBC_EFIX     = 4;  // Dirichlet: boundary cell E frozen at its start
constexpr int VET_IBC_OUTFLOW  = 5;  // x2: F_f = max(+-F2_cell, 0), lagged
constexpr int VET_IBC_X2FLUX   = 6;  // x2: F_f = ifx2_lo/hi from the pgen (SetX2FaceFlux)

// vet-positivity counters (pos_cnt_d / pos_cnt); energies volume-weighted
constexpr int VET_POS_EOS    = 0;  // cells whose gas raise the chain handed to the
                                   // inversion's tfloor raise (floor_pay, EOS ledger)
constexpr int VET_POS_GAS    = 1;  // cell-solves where the gas eint limiter fired
constexpr int VET_POS_GAS_DE = 2;  // energy moved gas <- radiation
constexpr int VET_POS_FLR    = 3;  // cell-solves where E was raised to e_floor
constexpr int VET_POS_FLR_DE = 4;  // floor energy taken from the gas
constexpr int VET_POS_FLR_UN = 5;  // floor energy not covered by the gas (created)
constexpr int VET_POS_CONE   = 6;  // cell-solves where the closure's rd < 0 would take
                                   // E below max(e_floor, |F|/c): the gas raise's chain
constexpr int VET_POS_CONE_DE = 7;  // the energy E kept (the chain funds it)
constexpr int VET_POS_FLRS   = 8;  // residual raise below 1e-6 e_floor
constexpr int VET_POS_FLR_MV = 9;  // floor energy taken from the column's radiation
constexpr int VET_POS_EKIN   = 10; // cell-solves whose gas raise the kinetic energy paid
constexpr int VET_POS_EKIN_DE = 11; // that energy, kinetic -> internal (floor_from_ekin)
constexpr int VET_POS_TEJ    = 12; // thin_ej: the energy E took from the rays' J (signed)
constexpr int VET_POS_TEJA   = 13; //   and its absolute value (both x volume; non-conservative)
constexpr int VET_POS_N      = 14;

// implicit work array iw (m,n,k,j,i): per solve, except the start-of-step EN / EGN
constexpr int VET_IW_EN   = 0;   // E^n
constexpr int VET_IW_TP   = 1;   // T of the state the rays read
constexpr int VET_IW_F1   = 2;   // cell-centred flux of that state (3)
constexpr int VET_IW_F2   = 3;
constexpr int VET_IW_F3   = 4;
constexpr int VET_IW_KT   = 5;   // copy of opac(VET_OP_T), for the x1 halo exchange
constexpr int VET_IW_S1   = 6;   // FCT scratch (Time2FctSlot)
constexpr int VET_IW_S2   = 7;
constexpr int VET_NIW = 8;

//! \fn VetCsSeamGeom
//! \brief cubed-sphere seam geometry of cell q of n along a panel edge
KOKKOS_INLINE_FUNCTION
void VetCsSeamGeom(const int q, const int n, Real &dth, Real &angm, Real &sfoot,
                  Real &smid) {
  const bool flip = (q > n - 1 - q);
  const int qq = flip ? (n - 1 - q) : q;
  const Real dl = 0.5*M_PI/static_cast<Real>(n);
  const Real el = -0.25*M_PI + static_cast<Real>(qq)*dl;
  const Real er = -0.25*M_PI + static_cast<Real>(qq + 1)*dl;
  const Real ec = -0.25*M_PI + (static_cast<Real>(qq) + 0.5)*dl;
  const Real xc = tan(0.25*M_PI - 0.5*dl);
  const Real yl = tan(el), yr = tan(er), yc = tan(ec);
  const Real r2 = sqrt(2.0);
  const Real sl = atan(yl/r2), sr = atan(yr/r2);
  dth = sr - sl;
  smid = 0.5*(sl + sr);
  sfoot = atan(yc*r2/(1.0 + xc));
  angm = 2.0*asin((1.0 - xc)/(r2*sqrt(1.0 + xc*xc + yc*yc)));
  if (flip) {
    smid = -smid;
    sfoot = -sfoot;
  }
}

}  // namespace radvet

#endif  // RAD_VET_PARAMS_RAD_VET_DEFS_HPP_
