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

#include <type_traits>

#include "athena.hpp"

namespace radvet {
namespace fvcd {
// a cell's sums over an octant's directions (the vector lanes' reduction): NR slots,
// low faces 0..11, sbar 12, X^n 13 and (NR 26) a block's high faces 14..25
template <int NR>
struct FvcAccT {
  static constexpr int kN = NR;
  Real v[NR];
  KOKKOS_INLINE_FUNCTION FvcAccT() {for (int q = 0; q < NR; ++q) {v[q] = 0.0;}}
  KOKKOS_INLINE_FUNCTION FvcAccT &operator+=(const FvcAccT &o) {
    for (int q = 0; q < NR; ++q) {v[q] += o.v[q];}
    return *this;
  }
};
using FvcAcc = FvcAccT<26>;

// the lagged lateral inflow's energy scaling (sc_fvc_pass.inc): a geometry with lagged
// lateral reads (sp) declares kRho = true and MeW(cell, Fp, e), the measure m_e with
// which the reader across its face Fp takes direction e's X^n lagged; others (cart): none
template <class G, class = void> struct FvcHasRho : std::false_type {};
template <class G>
struct FvcHasRho<G, std::void_t<decltype(G::kRho)>>
    : std::integral_constant<bool, G::kRho> {};
template <class G>
KOKKOS_INLINE_FUNCTION
Real FvcMeW(const G &g, const typename G::Cell &c, const int Fp, const int e) {
  if constexpr (FvcHasRho<G>::value) {
    return g.MeW(c, Fp, e);
  } else {
    (void) g; (void) c; (void) Fp; (void) e;
    return 0.0;
  }
}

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
template <int NR> struct reduction_identity<radvet::fvcd::FvcAccT<NR>> {
  KOKKOS_FORCEINLINE_FUNCTION static radvet::fvcd::FvcAccT<NR> sum() {
    return radvet::fvcd::FvcAccT<NR>();
  }
};
}  // namespace Kokkos

#endif  // RAD_VET_CLOSURE_RAYS_SC_FVC_COMMON_HPP_
