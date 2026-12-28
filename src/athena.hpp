#ifndef ATHENA_HPP_
#define ATHENA_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics & numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the AthenaK collaboration
// Licensed under the 3-clause BSD License, see LICENSE file for details
//========================================================================================
//! \file athena.hpp
//  \brief contains Athena++ general purpose types, structures, enums, etc.

#include <stdexcept>
#include <type_traits>
#include <string>
#include <cstdint>
#include <map>
#include <utility>

#include <Kokkos_Core.hpp>
#include <Kokkos_DualView.hpp>
#include <Kokkos_Macros.hpp>
#include "config.hpp"

//----------------------------------------------------------------------------------------
// type alias that allows code to run with either floats or doubles

#if SINGLE_PRECISION_ENABLED

using Real = float;
#if MPI_PARALLEL_ENABLED
#define MPI_ATHENA_REAL MPI_FLOAT
#endif

#else

using Real = double;
#if MPI_PARALLEL_ENABLED
#define MPI_ATHENA_REAL MPI_DOUBLE
#endif

#endif // SINGLE_PRECISION_ENABLED

class Coordinates;

//----------------------------------------------------------------------------------------
// general purpose macros (never modified)

// number of bits used to store MeshBlock local ID in MPI message tags.  Thus maximum
// number of MBs per rank is 2^(NUM_BITS_LID). This limit is required because the MPI
// standard requires signed int tag, with MPI_TAG_UB>=2^15-1 = 32,767 (inclusive). In fact
// virtually every library allows this limit to be exceeded. As of 2025, the Intel MPI
// library provided the most stringent limit of 20 bits per tag. Six bits are needed to
// store the buffer ID, leaving NUM_BITS_LID=14
#define NUM_BITS_LID 14

#define SQR(x) ( (x)*(x) )
#define SIGN(x) ( ((x) < 0.0) ? -1.0 : 1.0 )
#define ONE_3RD  0.3333333333333333
#define TWO_3RDS 0.6666666666666667
#define FOUR_3RDS 1.333333333333333
// include self gravity? default=0 (false)
#define SELF_GRAVITY_ENABLED 0



// data types only used in physics modules (defined here to avoid recursive dependencies)

// constants that determine array index of Hydro/MHD variables
// array indices for conserved: density, momemtum, total energy
enum VariableIndex {IDN=0, IM1=1, IVX=1, IM2=2, IVY=2, IM3=3, IVZ=3, IEN=4, IPR=4, IYF=5};
// array indices for components of magnetic field
enum BFieldIndex {IBX=0, IBY=1, IBZ=2, NMAG=3};
// array indices for derived thermodynamic variables used by the general EOS. Unlike an
// ideal gas, a general EOS cannot cheaply return p or Gamma_1 from (d,e): it requires a
// root find. These are therefore evaluated ONCE per cell in ConsToPrim, stored, and
// reconstructed to interfaces alongside the primitives, so the Riemann solvers consume
// pressure directly and never call the EOS. Unused (and unallocated) for an ideal gas.
enum DerivedIndex {IDPR=0, IDG1=1, NDERIVED=2};
// array indices for metric matrices in GR
enum MetricIndex {I00=0, I01=1, I02=2, I03=3, I11=4, I12=5, I13=6, I22=7, I23=8, I33=9,
                  NMETRIC=10};
// array indices for particle arrays
enum ParticlesIndex {PGID=0, PTAG=1, IPX=0, IPVX=1, IPY=2, IPVY=3, IPZ=4, IPVZ=5};

// integer constants to specify spatial reconstruction methods
enum ReconstructionMethod {dc, plm, ppm4, ppmx, wenoz};

// constants that enumerate dynamical well-balanced scheme options
enum WBOption {isodensity, isothermal, isentropic, adaptive, polytropic, isentropic_dt,
               adaptive_fast};

// constants that enumerate time evolution options
enum TimeEvolution {tstatic, kinematic, dynamic};

// constants that enumerate Physics Modules implemented in code
enum PhysicsModule {HydroDynamics, MagnetoHydroDynamics,
                    SpaceTimeDynamics, UserDefined}; //SpaceTimeDynamics = Z4c

// structs to store primitive/conserved variables in one-dimension
// (density, velocity/momentum, internal/total energy, [transverse magnetic field])
struct HydPrim1D {
  Real d, vx, vy, vz, e;
};
struct HydCons1D {
  Real d, mx, my, mz, e;
};
struct MHDPrim1D {
  Real d, vx, vy, vz, e, bx, by, bz;
};
struct MHDCons1D {
  Real d, mx, my, mz, e, bx, by, bz;
  Real v;   // HLLE flux: the velocity it gives a density without a jump
};

inline std::int64_t rotl(std::int64_t i, int s) {
  return (i << s) | (i >> (64 - s));
}

//----------------------------------------------------------------------------------------
// define default Kokkos execution and memory spaces

using DevExeSpace = Kokkos::DefaultExecutionSpace;
using HostExeSpace = Kokkos::DefaultHostExecutionSpace;
using DevMemSpace = Kokkos::DefaultExecutionSpace::memory_space;
using HostMemSpace = Kokkos::HostSpace;
using ScratchMemSpace = DevExeSpace::scratch_memory_space;
using LayoutWrapper = Kokkos::LayoutRight;                // increments last index fastest
using TeamMember_t = Kokkos::TeamPolicy<>::member_type;   // for Kokkos thread teams

//----------------------------------------------------------------------------------------
// alias template declarations for various array types (formerly AthenaArrays)
// mostly used to store cell-centered variables (volume averaged)

// template declarations for construction of Kokkos::View on device
template <typename T>
using DvceArray1D = Kokkos::View<T *, LayoutWrapper, DevMemSpace>;
template <typename T>
using DvceArray2D = Kokkos::View<T **, LayoutWrapper, DevMemSpace>;
template <typename T>
using DvceArray3D = Kokkos::View<T ***, LayoutWrapper, DevMemSpace>;
template <typename T>
using DvceArray4D = Kokkos::View<T ****, LayoutWrapper, DevMemSpace>;
template <typename T>
using DvceArray5D = Kokkos::View<T *****, LayoutWrapper, DevMemSpace>;
template <typename T>
using DvceArray6D = Kokkos::View<T ******, LayoutWrapper, DevMemSpace>;

// template declarations for construction of Kokkos::View on host
template <typename T>
using HostArray1D = Kokkos::View<T *, LayoutWrapper, HostMemSpace>;
template <typename T>
using HostArray2D = Kokkos::View<T **, LayoutWrapper, HostMemSpace>;
template <typename T>
using HostArray3D = Kokkos::View<T ***, LayoutWrapper, HostMemSpace>;
template <typename T>
using HostArray4D = Kokkos::View<T ****, LayoutWrapper, HostMemSpace>;
template <typename T>
using HostArray5D = Kokkos::View<T *****, LayoutWrapper, HostMemSpace>;

// template declarations for construction of Kokkos::DualViews
template <typename T>
using DualArray1D = Kokkos::DualView<T *, LayoutWrapper, DevMemSpace>;
template <typename T>
using DualArray2D = Kokkos::DualView<T **, LayoutWrapper, DevMemSpace>;
template <typename T>
using DualArray3D = Kokkos::DualView<T ***, LayoutWrapper, DevMemSpace>;
template <typename T>
using DualArray4D = Kokkos::DualView<T ****, LayoutWrapper, DevMemSpace>;
template <typename T>
using DualArray5D = Kokkos::DualView<T *****, LayoutWrapper, DevMemSpace>;

// template declarations for construction of Kokkos::View in scratch memory
template <typename T>
using ScrArray1D = Kokkos::View<T *, LayoutWrapper, ScratchMemSpace,
                                     Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
template <typename T>
using ScrArray2D = Kokkos::View<T **, LayoutWrapper, ScratchMemSpace,
                                     Kokkos::MemoryTraits<Kokkos::Unmanaged>>;

//----------------------------------------------------------------------------------------
// struct for storing face-centered (area-averaged) variables, e.g. magnetic field
//                 ___________
//                 |x3f[k+1,j,i]
//                 | \    X    \
//                 |  \_________\
//          x1f[k,j,i] |         |
//                 \ X |  x2f[k,j,i]
//   x2 x3          \  |    X    |
//    \ |            \ |         |
//     \|__x1         \|_________|

template <typename T>
struct DvceFaceFld4D {
  DvceArray4D<T> x1f, x2f, x3f;  // name indicates both direction and location
  DvceFaceFld4D(const std::string &label, int nmb, int n3, int n2, int n1) :
    x1f(label + ".x1f", nmb, n3, n2, n1+1),
    x2f(label + ".x2f", nmb, n3, n2+1, n1),
    x3f(label + ".x3f", nmb, n3+1, n2, n1) {}
  ~DvceFaceFld4D() = default;
};

template <typename T>
struct DvceFaceFld5D {
  DvceArray5D<T> x1f, x2f, x3f;  // name indicates both direction and location
  DvceFaceFld5D(const std::string &label, int nmb, int nvar, int n3, int n2, int n1) :
    x1f(label + ".x1f", nmb, nvar, n3, n2, n1+1),
    x2f(label + ".x2f", nmb, nvar, n3, n2+1, n1),
    x3f(label + ".x3f", nmb, nvar, n3+1, n2, n1) {}
  ~DvceFaceFld5D() = default;
};

template <typename T>
struct HostFaceFld4D {
  HostArray4D<T> x1f, x2f, x3f;  // name indicates both direction and location
  HostFaceFld4D(const std::string &label, int nmb, int n3, int n2, int n1) :
    x1f(label + ".x1f", nmb, n3, n2, n1+1),
    x2f(label + ".x2f", nmb, n3, n2+1, n1),
    x3f(label + ".x3f", nmb, n3+1, n2, n1) {}
  ~HostFaceFld4D() = default;
};

//----------------------------------------------------------------------------------------
// struct for storing edge-centered (line-averaged) variables, e.g. EMF
//             _____________
//             |\           \
//             | \           \
//             |  \___________\
//             |   |           |
//             \   |           |
//    x2e[k,j,i]*  *x3e[k,j,i] |
//               \ |           |
//                \|_____*_____|
//                    x1e[k,j,i]

template <typename T>
struct DvceEdgeFld4D {
  DvceArray4D<T> x1e, x2e, x3e;   // name refers to direction NOT location
  DvceEdgeFld4D(const std::string &label, int nmb, int n3, int n2, int n1) :
    x1e(label + ".x1e", nmb, n3+1, n2+1, n1),
    x2e(label + ".x2e", nmb, n3+1, n2, n1+1),
    x3e(label + ".x3e", nmb, n3, n2+1, n1+1) {}
  ~DvceEdgeFld4D() = default;
};

//----------------------------------------------------------------------------------------
// wrappers for Kokkos::parallel_for
// These wrappers implement a variety of parallel execution strategies, including
// 1D-range, and thread teams for use with inner vector threads. Experiments in K-Athena
// and Parthenon indicate that 1D-range policy is generally faster than multidimensional
// MD-range policy, so the latter is not used.
// the policy of the par_for wrappers below.  On HIP a plain RangePolicy
// kernel is compiled for up to 1024 threads per block, which caps it at 128 VGPRs on
// gfx942: the heavy per-cell kernels (EOS, opacity tables, Riemann solvers) then SPILL to
// scratch (rocprofv3: 92-2288 B per lane).  LaunchBounds<256, 2> (as radvet::par_for_lb)
// lets the register allocator use up to 256 VGPRs; Kokkos launches 256-thread blocks.
// par_for has no reductions: the arithmetic and the result are unchanged (bitwise).
// -DATHENA_HIP_PARFOR_LB=0: the old policy.
//: src/CMakeLists.txt sets ATHENA_HIP_PARFOR_LB=1 for the
// dhj build (PROBLEM=deep_hot_jupiter_rt; TOI-1518b 1 MI300A, apudev 13088323:
// 45.8 -> 42.2 ms/cycle); the ck CkParFor4 uses the same policy.
#if defined(KOKKOS_ENABLE_HIP) && !defined(ATHENA_HIP_PARFOR_LB)
#define ATHENA_HIP_PARFOR_LB 2
#endif
#if defined(KOKKOS_ENABLE_HIP) && (ATHENA_HIP_PARFOR_LB > 0)
template <typename ExeSpace>
using AthenaRangePolicy =
    Kokkos::RangePolicy<ExeSpace, Kokkos::LaunchBounds<256, ATHENA_HIP_PARFOR_LB>>;
#else
template <typename ExeSpace>
using AthenaRangePolicy = Kokkos::RangePolicy<ExeSpace>;
#endif
// ATHENA_CUDA_BODY_GLOBAL = B > 0 (CUDA; set for deep_hot_jupiter_rt
// in src/CMakeLists.txt): a 4D par_for body (and a ck CkParFor4 / boundary BvalsTeamFor
// functor) of >= B bytes is copied to device memory (cudaMemcpyAsync on the launch
// stream: a pageable copy this small is staged at once, no host or device sync) and the
// kernel gets only its address.  A body passed BY VALUE as the kernel argument (the
// light-weight launch) is copied by nvcc into every thread's local memory before its
// first use (ptxas: a stack frame of about the body's size, 1.4-3.5 kB on the dhj
// kernels); through the pointer its fields are read straight from global memory.  One
// device copy per body type, reused in stream order (the next copy queues behind the
// previous kernel), never freed.  Same arithmetic, same index map: bitwise.  0 = the
// launches as before.
#ifndef ATHENA_CUDA_BODY_GLOBAL
#define ATHENA_CUDA_BODY_GLOBAL 0
#endif
#if defined(KOKKOS_ENABLE_CUDA) && (ATHENA_CUDA_BODY_GLOBAL > 0)
template <typename F>
inline const F *AthBodyToDevice(const Kokkos::Cuda &exec, const F &f) {
  static void *buf = nullptr;   // one per body type
  if (buf == nullptr) {
    if (cudaMalloc(&buf, sizeof(F)) != cudaSuccess) {
      throw std::runtime_error("AthBodyToDevice: cudaMalloc failed");
    }
  }
  if (cudaMemcpyAsync(buf, &f, sizeof(F), cudaMemcpyHostToDevice, exec.cuda_stream())
      != cudaSuccess) {
    throw std::runtime_error("AthBodyToDevice: cudaMemcpyAsync failed");
  }
  return reinterpret_cast<const F *>(buf);
}
// parallel_for(name, policy, body) with that rule (any policy; the
// RangePolicy / TeamPolicy wrappers below use it for every rank of par_for and
// par_for_outer that has no light-weight launch of its own)
template <typename Policy, typename F>
inline void AthFor(const std::string &name, const Policy &policy, const F &body) {
  if constexpr (std::is_same_v<typename Policy::execution_space, Kokkos::Cuda> &&
                sizeof(F) >= ATHENA_CUDA_BODY_GLOBAL) {
    const F *bp_ = AthBodyToDevice(policy.space(), body);
    if constexpr (std::is_same_v<typename Policy::member_type, TeamMember_t>) {
      Kokkos::parallel_for(name, policy, KOKKOS_LAMBDA(TeamMember_t tm) {(*bp_)(tm);});
    } else {
      Kokkos::parallel_for(name, policy, KOKKOS_LAMBDA(const int &idx) {(*bp_)(idx);});
    }
  } else {
    Kokkos::parallel_for(name, policy, body);
  }
}
// AthReduce(name, policy, body, reducers...): parallel_reduce with the same rule
// (h200-1120: a body of 512 B .. 32 kB otherwise takes Kokkos' constant-memory launch,
// whose cudaEventSynchronize on the previous such kernel is a host sync per launch).  The
// kernel changes, so its block size may: only for reductions exact in any order (Max /
// Min / whole-number counts)
template <typename F>
struct AthRedBody {
  const F *f;
  template <typename... A>
  KOKKOS_INLINE_FUNCTION void operator()(A &&...a) const {(*f)(a...);}
};
template <typename Policy, typename F, typename... R>
inline void AthReduce(const std::string &name, const Policy &policy, const F &body,
                      R &&...r) {
  if constexpr (std::is_same_v<typename Policy::execution_space, Kokkos::Cuda> &&
                sizeof(F) >= ATHENA_CUDA_BODY_GLOBAL) {
    Kokkos::parallel_reduce(name, policy, AthRedBody<F>{AthBodyToDevice(policy.space(),
                            body)}, std::forward<R>(r)...);
  } else {
    Kokkos::parallel_reduce(name, policy, body, std::forward<R>(r)...);
  }
}
#else
template <typename Policy, typename F>
inline void AthFor(const std::string &name, const Policy &policy, const F &body) {
  Kokkos::parallel_for(name, policy, body);
}
template <typename Policy, typename F, typename... R>
inline void AthReduce(const std::string &name, const Policy &policy, const F &body,
                      R &&...r) {
  Kokkos::parallel_reduce(name, policy, body, std::forward<R>(r)...);
}
#endif

//------------------------------
// a par_for whose flattened count does not fit an int (the 32-bit idx below would wrap,
// a negative bound: Kokkos' "unsafe implicit conversion", then a hang or a crash) is
// launched as pieces: its outermost index of extent > 1 halved, each half the same
// par_for (the same body type: no new kernels).  Every index is visited once with the
// same arguments, so a parallel_for is unchanged (bitwise); counts below 2^31 (all
// production launches) take the single launch as before.
inline bool ParForTooBig(int64_t n) {return n > INT32_MAX;}

//------------------------------
// 1D loop using Kokkos 1D Range
template <typename ExeSpace, typename Function>
inline void par_for(const std::string &name, ExeSpace exec_space,
                    const int &il, const int &iu, const Function &function) {
  // compute total number of elements and call Kokkos::parallel_for()
  const int ni = iu - il + 1;
  AthFor(name, AthenaRangePolicy<ExeSpace>(exec_space, 0, ni),
  KOKKOS_LAMBDA(const int &idx) {
    // compute i indices of thread and call function
    int i = (idx) + il;
    function(i);
  });
}

//------------------------------
// 2D loop using Kokkos 1D Range
template <typename ExeSpace, typename Function>
inline void par_for(const std::string &name, ExeSpace exec_space,
                    const int &jl, const int &ju,
                    const int &il, const int &iu, const Function &function) {
  // compute total number of elements and call Kokkos::parallel_for()
  const int nj = ju - jl + 1;
  const int ni = iu - il + 1;
  if (ParForTooBig(static_cast<int64_t>(nj)*ni) && nj > 1) {
    const int h = jl + nj/2 - 1;
    par_for(name, exec_space, jl, h, il, iu, function);
    par_for(name, exec_space, h + 1, ju, il, iu, function);
    return;
  }
  const int nji  = nj * ni;
  AthFor(name, AthenaRangePolicy<ExeSpace>(exec_space, 0, nji),
  KOKKOS_LAMBDA(const int &idx) {
    // compute j,i indices of thread and call function
    int j = (idx)/ni;
    int i = (idx - j*ni) + il;
    j += jl;
    function(j, i);
  });
}

//------------------------------
// 3D loop using Kokkos 1D Range
template <typename ExeSpace, typename Function>
inline void par_for(const std::string &name, ExeSpace exec_space,
                    const int &kl, const int &ku, const int &jl, const int &ju,
                    const int &il, const int &iu, const Function &function) {
  // compute total number of elements and call Kokkos::parallel_for()
  const int nk = ku - kl + 1;
  const int nj = ju - jl + 1;
  const int ni = iu - il + 1;
  if (ParForTooBig(static_cast<int64_t>(nk)*nj*ni) && (nk > 1 || nj > 1)) {
    if (nk > 1) {
      const int h = kl + nk/2 - 1;
      par_for(name, exec_space, kl, h, jl, ju, il, iu, function);
      par_for(name, exec_space, h + 1, ku, jl, ju, il, iu, function);
    } else {
      const int h = jl + nj/2 - 1;
      par_for(name, exec_space, kl, ku, jl, h, il, iu, function);
      par_for(name, exec_space, kl, ku, h + 1, ju, il, iu, function);
    }
    return;
  }
  const int nkji = nk * nj * ni;
  const int nji  = nj * ni;
  AthFor(name, AthenaRangePolicy<ExeSpace>(exec_space, 0, nkji),
  KOKKOS_LAMBDA(const int &idx) {
    // compute k,j,i indices of thread and call function
    int k = (idx)/nji;
    int j = (idx - k*nji)/ni;
    int i = (idx - k*nji - j*ni) + il;
    k += kl;
    j += jl;
    function(k, j, i);
  });
}

//------------------------------
// largest 4D par_for body launched as a kernel argument (bytes; CUDA's
// kernel-argument limit is 4096 incl. the policy); 0 = never (the old launch everywhere)
#ifndef ATHENA_LW_LAUNCH_MAX
#define ATHENA_LW_LAUNCH_MAX 3584
#endif



//------------------------------
// 4D loop using Kokkos 1D Range
template <typename ExeSpace, typename Function>
inline void par_for(const std::string &name, ExeSpace exec_space,
                    const int &nl, const int &nu, const int &kl, const int &ku,
                    const int &jl, const int &ju, const int &il, const int &iu,
                    const Function &function) {
  // compute total number of elements and call Kokkos::parallel_for()
  const int nn = nu - nl + 1;
  const int nk = ku - kl + 1;
  const int nj = ju - jl + 1;
  const int ni = iu - il + 1;
  if (ParForTooBig(static_cast<int64_t>(nn)*nk*nj*ni) && (nn > 1 || nk > 1 || nj > 1)) {
    if (nn > 1) {
      const int h = nl + nn/2 - 1;
      par_for(name, exec_space, nl, h, kl, ku, jl, ju, il, iu, function);
      par_for(name, exec_space, h + 1, nu, kl, ku, jl, ju, il, iu, function);
    } else if (nk > 1) {
      const int h = kl + nk/2 - 1;
      par_for(name, exec_space, nl, nu, kl, h, jl, ju, il, iu, function);
      par_for(name, exec_space, nl, nu, h + 1, ku, jl, ju, il, iu, function);
    } else {
      const int h = jl + nj/2 - 1;
      par_for(name, exec_space, nl, nu, kl, ku, jl, h, il, iu, function);
      par_for(name, exec_space, nl, nu, kl, ku, h + 1, ju, il, iu, function);
    }
    return;
  }
  const int nnkji = nn * nk * nj * ni;
  const int nkji  = nk * nj * ni;
  const int nji   = nj * ni;
  auto body = KOKKOS_LAMBDA(const int &idx) {
    // compute n,k,j,i indices of thread and call function
    int n = (idx)/nkji;
    int k = (idx - n*nkji)/nji;
    int j = (idx - n*nkji - k*nji)/ni;
    int i = (idx - n*nkji - k*nji - j*ni) + il;
    n += nl;
    k += kl;
    j += jl;
    function(n, k, j, i);
  };
  // a body of 0.5-3.5 kB is launched as a kernel ARGUMENT (HintLightWeight)
  // instead of through constant memory, whose reuse makes the host wait
  // (cudaEventSynchronize) on the previous constant-memory kernel before every such
  // launch, ~250 per r1m cycle.  Larger bodies keep the default (constant memory; a
  // light-weight hint above the 4 kB argument limit would fall back to the slower
  // global-memory path).  Only the launch mechanism changes: bitwise.
#if defined(KOKKOS_ENABLE_CUDA) && (ATHENA_CUDA_BODY_GLOBAL > 0)
  if constexpr (std::is_same_v<ExeSpace, Kokkos::Cuda> &&
                sizeof(body) >= ATHENA_CUDA_BODY_GLOBAL) {
    // the body in device memory, the kernel argument its address only
    const auto *bp_ = AthBodyToDevice(exec_space, body);
    Kokkos::parallel_for(name, Kokkos::Experimental::require(
        AthenaRangePolicy<ExeSpace>(exec_space, 0, nnkji),
        Kokkos::Experimental::WorkItemProperty::HintLightWeight),
        KOKKOS_LAMBDA(const int &idx) {(*bp_)(idx);});
  } else  // NOLINT (the launches below are not instantiated then)
#endif
  if constexpr (sizeof(body) <= ATHENA_LW_LAUNCH_MAX) {
    Kokkos::parallel_for(name, Kokkos::Experimental::require(
        AthenaRangePolicy<ExeSpace>(exec_space, 0, nnkji),
        Kokkos::Experimental::WorkItemProperty::HintLightWeight), body);
  } else {
    Kokkos::parallel_for(name, AthenaRangePolicy<ExeSpace>(exec_space, 0, nnkji), body);
  }
}

//------------------------------
// 5D loop using Kokkos 1D Range
template <typename ExeSpace, typename Function>
inline void par_for(const std::string &name, ExeSpace exec_space,
                    const int &ml, const int &mu,
                    const int &nl, const int &nu, const int &kl, const int &ku,
                    const int &jl, const int &ju, const int &il, const int &iu,
                    const Function &function) {
  // compute total number of elements and call Kokkos::parallel_for()
  const int nm = mu - ml + 1;
  const int nn = nu - nl + 1;
  const int nk = ku - kl + 1;
  const int nj = ju - jl + 1;
  const int ni = iu - il + 1;
  if (ParForTooBig(static_cast<int64_t>(nm)*nn*nk*nj*ni) &&
      (nm > 1 || nn > 1 || nk > 1 || nj > 1)) {
    if (nm > 1) {
      const int h = ml + nm/2 - 1;
      par_for(name, exec_space, ml, h, nl, nu, kl, ku, jl, ju, il, iu, function);
      par_for(name, exec_space, h + 1, mu, nl, nu, kl, ku, jl, ju, il, iu, function);
    } else if (nn > 1) {
      const int h = nl + nn/2 - 1;
      par_for(name, exec_space, ml, mu, nl, h, kl, ku, jl, ju, il, iu, function);
      par_for(name, exec_space, ml, mu, h + 1, nu, kl, ku, jl, ju, il, iu, function);
    } else if (nk > 1) {
      const int h = kl + nk/2 - 1;
      par_for(name, exec_space, ml, mu, nl, nu, kl, h, jl, ju, il, iu, function);
      par_for(name, exec_space, ml, mu, nl, nu, h + 1, ku, jl, ju, il, iu, function);
    } else {
      const int h = jl + nj/2 - 1;
      par_for(name, exec_space, ml, mu, nl, nu, kl, ku, jl, h, il, iu, function);
      par_for(name, exec_space, ml, mu, nl, nu, kl, ku, h + 1, ju, il, iu, function);
    }
    return;
  }
  const int nmnkji = nm * nn * nk * nj * ni;
  const int nnkji  = nn * nk * nj * ni;
  const int nkji   = nk * nj * ni;
  const int nji    = nj * ni;
  AthFor(name, AthenaRangePolicy<ExeSpace>(exec_space, 0, nmnkji),
  KOKKOS_LAMBDA(const int &idx) {
    // compute m,n,k,j,i indices of thread and call function
    int m = (idx)/nnkji;
    int n = (idx - m*nnkji)/nkji;
    int k = (idx - m*nnkji - n*nkji)/nji;
    int j = (idx - m*nnkji - n*nkji - k*nji)/ni;
    int i = (idx - m*nnkji - n*nkji - k*nji - j*ni) + il;
    m += ml;
    n += nl;
    k += kl;
    j += jl;
    function(m, n, k, j, i);
  });
}

//------------------------------
// up to three INDEPENDENT 4D loops in one launch.  Each loop keeps its own
// (k,j,i) box over m = 0..nmb1 and its own body; a thread of the bounding box runs every
// body whose box holds its index, in the order given.  Bitwise the separate launches
// provided no body reads what another body of the same launch writes.
struct LoopBox3 {int kl, ku, jl, ju, il, iu;};
template <typename F1, typename F2, typename F3>
inline void par_for_fused3(const std::string &name, DevExeSpace exec_space,
                           const int nmb1,
                           const LoopBox3 b1, const F1 &f1, const LoopBox3 b2,
                           const F2 &f2, const LoopBox3 b3, const F3 &f3) {
  auto mn = [](int a, int b) {return (a < b) ? a : b;};
  auto mx = [](int a, int b) {return (a > b) ? a : b;};
  const int kl = mn(b1.kl, mn(b2.kl, b3.kl)), ku = mx(b1.ku, mx(b2.ku, b3.ku));
  const int jl = mn(b1.jl, mn(b2.jl, b3.jl)), ju = mx(b1.ju, mx(b2.ju, b3.ju));
  const int il = mn(b1.il, mn(b2.il, b3.il)), iu = mx(b1.iu, mx(b2.iu, b3.iu));
  par_for(name, exec_space, 0, nmb1, kl, ku, jl, ju, il, iu,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    if (k >= b1.kl && k <= b1.ku && j >= b1.jl && j <= b1.ju && i >= b1.il && i <= b1.iu)
      f1(m, k, j, i);
    if (k >= b2.kl && k <= b2.ku && j >= b2.jl && j <= b2.ju && i >= b2.il && i <= b2.iu)
      f2(m, k, j, i);
    if (k >= b3.kl && k <= b3.ku && j >= b3.jl && j <= b3.ju && i >= b3.il && i <= b3.iu)
      f3(m, k, j, i);
  });
}

//------------------------------------------
// Team scratch level that can be launched: returns scr_level unchanged unless it is 0 and
// the device cannot fit scr_size bytes of level-0 (on-chip) team scratch, in which case
// it returns 1 (global memory). team_size = 0 probes a Kokkos::AUTO team (any team size
// that fits), team_size > 0 probes that explicit team size. The probe asks Kokkos itself
// (team_size_recommended / team_size_max): on HIP an oversized request throws, on CUDA
// it returns 0 (A100/H100 give 48 KB per block without opt-in; MHD fluxes at nx1 > ~264
// on a 64 KB-LDS AMD GPU, hydro fluxes at nx1 ~400 on an A100). Every size that
// launches on level 0 today stays on level 0. Host backends are never changed. Kernels
// must use the returned level in team_scratch().
struct TeamScratchProbe {
  KOKKOS_INLINE_FUNCTION void operator()(const TeamMember_t &) const {}
};
inline int TeamScratchLevel(size_t scr_size, int scr_level, int team_size = 0) {
  if constexpr (std::is_same_v<DevExeSpace, Kokkos::DefaultHostExecutionSpace>) {
    return scr_level;
  } else {
    if (scr_level != 0 || scr_size <= 32768) return scr_level;
    // cache of (size, team size) pairs already probed (few and fixed per run)
    static std::map<std::pair<size_t, int>, int> probed;
    const auto key = std::make_pair(scr_size, team_size);
    const auto it = probed.find(key);
    if (it != probed.end()) return it->second;
    int lev = 0;
    try {
      if (team_size > 0) {
        Kokkos::TeamPolicy<> policy(DevExeSpace(), 1, team_size);
        policy.set_scratch_size(0, Kokkos::PerTeam(scr_size));
        if (policy.team_size_max(TeamScratchProbe(), Kokkos::ParallelForTag()) <
            team_size) lev = 1;
      } else {
        Kokkos::TeamPolicy<> policy(DevExeSpace(), 1, Kokkos::AUTO);
        policy.set_scratch_size(0, Kokkos::PerTeam(scr_size));
        if (policy.team_size_recommended(TeamScratchProbe(),
                                         Kokkos::ParallelForTag()) <= 0) lev = 1;
      }
    } catch (const std::runtime_error &) {
      lev = 1;
    }
    probed[key] = lev;
    return lev;
  }
}

//------------------------------------------
// Teams of the outer loops below.  On an NVIDIA card a team takes a whole block of
// threads (128) when left to Kokkos; the pencil of a short MeshBlock keeps few of them
// busy.  Teams of 32 or 64 threads where the pencils (x1 with ghosts, set by Mesh) are no
// longer than that
inline int &TeamPencil() {static int n = 0; return n;}
inline Kokkos::TeamPolicy<> PencilTeams(DevExeSpace exec_space, const int nleague) {
#if defined(KOKKOS_ENABLE_CUDA)
  const int n = TeamPencil();
  if (n > 0 && n <= 64) {
    return Kokkos::TeamPolicy<>(exec_space, nleague, n <= 32 ? 32 : 64);
  }
#endif
  return Kokkos::TeamPolicy<>(exec_space, nleague, Kokkos::AUTO);
}

//------------------------------------------
// 1D outer parallel loop using Kokkos Teams
template <typename Function>
inline void par_for_outer(const std::string &name, DevExeSpace exec_space,
                          size_t scr_size, const int scr_level,
                          const int kl, const int ku, const Function &function) {
  const int nk = ku - kl + 1;
  Kokkos::TeamPolicy<> policy = PencilTeams(exec_space, nk);
  AthFor(name, policy.set_scratch_size(scr_level, Kokkos::PerTeam(scr_size)),
  KOKKOS_LAMBDA(TeamMember_t tmember) {
    const int k = tmember.league_rank() + kl;
    function(tmember, k);
  });
}

//------------------------------------------
// 2D outer parallel loop using Kokkos Teams
template <typename Function>
inline void par_for_outer(const std::string &name, DevExeSpace exec_space,
                          size_t scr_size, const int scr_level,
                          const int kl, const int ku, const int jl, const int ju,
                          const Function &function) {
  const int nk = ku - kl + 1;
  const int nj = ju - jl + 1;
  const int nkj = nk*nj;
  Kokkos::TeamPolicy<> policy = PencilTeams(exec_space, nkj);
  AthFor(name, policy.set_scratch_size(scr_level, Kokkos::PerTeam(scr_size)),
  KOKKOS_LAMBDA(TeamMember_t tmember) {
    const int k = tmember.league_rank()/nj + kl;
    const int j = tmember.league_rank()%nj + jl;
    function(tmember, k, j);
  });
}

//------------------------------------------
// 3D outer parallel loop using Kokkos Teams
template <typename Function>
inline void par_for_outer(const std::string &name, DevExeSpace exec_space,
                          size_t scr_size, const int scr_level,
                          const int nl, const int nu, const int kl, const int ku,
                          const int jl, const int ju, const Function &function) {
  const int nn = nu - nl + 1;
  const int nk = ku - kl + 1;
  const int nj = ju - jl + 1;
  const int nkj  = nk*nj;
  const int nnkj = nn*nk*nj;
  Kokkos::TeamPolicy<> policy = PencilTeams(exec_space, nnkj);
  AthFor(name, policy.set_scratch_size(scr_level, Kokkos::PerTeam(scr_size)),
  KOKKOS_LAMBDA(TeamMember_t tmember) {
    int n = (tmember.league_rank())/nkj;
    int k = (tmember.league_rank() - n*nkj)/nj;
    int j = (tmember.league_rank() - n*nkj - k*nj) + jl;
    n += nl;
    k += kl;
    function(tmember, n, k, j);
  });
}

//------------------------------------------
// 4D outer parallel loop using Kokkos Teams
template <typename Function>
inline void par_for_outer(const std::string &name, DevExeSpace exec_space,
                          size_t scr_size, const int scr_level,
                          const int ml, const int mu,
                          const int nl, const int nu, const int kl, const int ku,
                          const int jl, const int ju, const Function &function) {
  const int nm = mu - ml + 1;
  const int nn = nu - nl + 1;
  const int nk = ku - kl + 1;
  const int nj = ju - jl + 1;
  const int nkj   = nk*nj;
  const int nnkj  = nn*nk*nj;
  const int nmnkj = nm*nn*nk*nj;
  Kokkos::TeamPolicy<> policy = PencilTeams(exec_space, nmnkj);
  AthFor(name, policy.set_scratch_size(scr_level, Kokkos::PerTeam(scr_size)),
  KOKKOS_LAMBDA(TeamMember_t tmember) {
    int m = (tmember.league_rank())/nnkj;
    int n = (tmember.league_rank() - m*nnkj)/nkj;
    int k = (tmember.league_rank() - m*nnkj - n*nkj)/nj;
    int j = (tmember.league_rank() - m*nnkj - n*nkj - k*nj) + jl;
    m += ml;
    n += nl;
    k += kl;
    function(tmember, m, n, k, j);
  });
}

//---------------------------------------------
// 1D inner parallel loop using TeamVectorRange
template <typename Function>
KOKKOS_INLINE_FUNCTION void par_for_inner(TeamMember_t tmember, const int il,const int iu,
                                          const Function &function) {
  // Note Kokkos::TeamVectorRange only iterates from ibegin to iend-1, so must pass iu+1
  Kokkos::parallel_for(Kokkos::TeamVectorRange(tmember, il, iu+1), function);
}

//---------------------------------------------
// the part g*old of a Runge-Kutta sum; not read at g = 0 (stage 1), where old may be a
// failed attempt's NaN
KOKKOS_INLINE_FUNCTION Real OldPart(const Real g, const Real &old) {
  return (g == 0.0) ? 0.0 : g*old;
}

#define NREDUCTION_VARIABLES 64
//----------------------------------------------------------------------------------------
//! \struct summed_array_type
// Following code is copied from Kokkos wiki pages on building custom reducers.  It allows
// an arbitrary number (set by the compile time constant NREDUCTION_VARIABLES above) of
// sum reductions to be computed simultaneously.  Used for history outputs, etc.

namespace array_sum {  // namespace helps with name resolution in reduction identity
template< class ScalarType, int N >
struct array_type {
  ScalarType the_array[N];
  KOKKOS_INLINE_FUNCTION   // Default constructor - Initialize to 0's
  array_type() {
    for (int i = 0; i < N; i++ ) { the_array[i] = 0; }
  }
  KOKKOS_INLINE_FUNCTION   // Copy Constructor
  array_type(const array_type & rhs) {
    for (int i = 0; i < N; i++ ) {
      the_array[i] = rhs.the_array[i];
    }
  }
  KOKKOS_INLINE_FUNCTION   // add operator
  array_type& operator += (const array_type& src) {
    for ( int i = 0; i < N; i++ ) {
       the_array[i]+=src.the_array[i];
    }
    return *this;
  }
  KOKKOS_INLINE_FUNCTION   // volatile add operator
  void operator += (const volatile array_type& src) volatile {
    for ( int i = 0; i < N; i++ ) {
      the_array[i]+=src.the_array[i];
    }
  }
};
// Number of reductions templated by (NHISTORY_VARIABLES)
typedef array_type<Real,(NREDUCTION_VARIABLES)> GlobalSum;  // simplifies code below
} // namespace array_sum

namespace Kokkos { //reduction identity must be defined in Kokkos namespace
template<>
struct reduction_identity< array_sum::GlobalSum > {
  KOKKOS_FORCEINLINE_FUNCTION static array_sum::GlobalSum sum() {
    return array_sum::GlobalSum();
  }
};
}

#endif // ATHENA_HPP_
