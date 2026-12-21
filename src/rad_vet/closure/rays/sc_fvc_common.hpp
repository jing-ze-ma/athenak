#ifndef RAD_VET_CLOSURE_RAYS_SC_FVC_COMMON_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_FVC_COMMON_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_fvc_common.hpp
//! \brief the small pieces of the shared ray_fvc pass (sc_fvc_pass.inc) every geometry's
//! translation unit takes: the lanes' reduction type, a piece's mean S, the limiters

#include "athena.hpp"

namespace radvet {
namespace fvcd {
// a cell's sums over an octant's directions (the vector lanes' reduction)
struct FvcAcc {
  Real v[26];
  KOKKOS_INLINE_FUNCTION FvcAcc() {for (int q = 0; q < 26; ++q) {v[q] = 0.0;}}
  KOKKOS_INLINE_FUNCTION FvcAcc &operator+=(const FvcAcc &o) {
    for (int q = 0; q < 26; ++q) {v[q] += o.v[q];}
    return *this;
  }
};

// a piece's mean S (FvcPieceLin's sbar)
KOKKOS_INLINE_FUNCTION
Real sbr0(const Real sout, const Real sl, const Real chi, const Real l) {
  return sout - 0.5*sl*chi*l;
}

KOKKOS_INLINE_FUNCTION
Real FvcMinmod(const Real a, const Real b) {   // (and MC from it)
  return (a*b <= 0.0) ? 0.0 : ((fabs(a) < fabs(b)) ? a : b);
}
}  // namespace fvcd
}  // namespace radvet

namespace Kokkos {
template <> struct reduction_identity<radvet::fvcd::FvcAcc> {
  KOKKOS_FORCEINLINE_FUNCTION static radvet::fvcd::FvcAcc sum() {
    return radvet::fvcd::FvcAcc();
  }
};
}  // namespace Kokkos

#endif  // RAD_VET_CLOSURE_RAYS_SC_FVC_COMMON_HPP_
