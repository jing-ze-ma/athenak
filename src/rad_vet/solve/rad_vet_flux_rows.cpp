//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_flux_rows.cpp
//! \brief the cell F's rows (HrRow) and the faces that they read (HrPiFacesDir,
//! HrFluxX1Faces), all cases
//!
//!  called from: rad_vet_flux.cpp, rad_vet_flux_rows.hpp

#include <type_traits>

#include "rad_vet/solve/rad_vet_flux_rows.hpp"

namespace radvet {

template <int n, typename SA>
void HrPiFacesDir(const SA *px, const int e, const DvceArray5D<Real> &pq,
                  const HrFaceGrid &g) {
  constexpr int di = (n == 0), dj = (n == 1), dk = (n == 2);
  const int nl = (n == 0) ? g.is + g.n1 : ((n == 1) ? g.js + g.n2 : g.ks + g.n3);
  auto pq_ = pq;
  SolveFor("cln_hrpq", g.nmb1, g.ks, g.ks+g.n3-1+dk, g.js, g.js+g.n2-1+dj, g.is,
           g.is+g.n1-1+di,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    // (face (k,j,i) along n: the low face of cell (k,j,i), the last from its cell)
    const int s = ((n == 0) ? i : ((n == 1) ? j : k)) == nl;
    Real p[3];
    HrPi3(*px, e, n, m, k - s*dk, j - s*dj, i - s*di, s, p);
    for (int c = 0; c < 3; ++c) pq_(m,3*n+c,k,j,i) = p[c];
  });
}

// (WithCase's three cases)
#define VET_HR_PI(C) \
  template void HrPiFacesDir<0>(decltype(C::As(nullptr)), const int, \
                                const DvceArray5D<Real> &, const HrFaceGrid &); \
  template void HrPiFacesDir<1>(decltype(C::As(nullptr)), const int, \
                                const DvceArray5D<Real> &, const HrFaceGrid &); \
  template void HrPiFacesDir<2>(decltype(C::As(nullptr)), const int, \
                                const DvceArray5D<Real> &, const HrFaceGrid &)
VET_HR_PI(AnyCase);
VET_HR_PI(StarCase<false>);
VET_HR_PI(StarCase<true>);
#undef VET_HR_PI

template <typename SA>
void HrFluxX1Faces(const SA *px, const int e, const DvceArray5D<Real> &pq,
                   const int fx, const HrFaceGrid &g) {
  auto pq_ = pq;
  const int nl = g.is + g.n1;
  SolveFor("cln_hrfx", g.nmb1, g.ks, g.ks+g.n3-1, g.js, g.js+g.n2-1, g.is, nl,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SA &x = *px;   // in device memory: no per-thread copy
    Real s;
    if ((i > g.is && CellThinW(x, m, k, j, i - 1, s) != 0.0) ||
        (i < nl && CellThinW(x, m, k, j, i, s) != 0.0)) {
      pq_(m,fx,k,j,i) = FaceFlux(x, e, 0, m, k, j, i, true);
    }
  });
}

// (WithCase's three cases)
#define VET_HR_FX(C) template void HrFluxX1Faces(decltype(C::As(nullptr)), const int, \
    const DvceArray5D<Real> &, const int, const HrFaceGrid &)
VET_HR_FX(AnyCase);
VET_HR_FX(StarCase<false>);
VET_HR_FX(StarCase<true>);
#undef VET_HR_FX


#ifndef ATHENA_LB_HRCF   // (build-time register cap of the rows)
#define ATHENA_LB_HRCF 2
#endif

template <typename SA>
void HrRowRun(const HrRow<SA> &row, const int nt, const bool prt, Real *dp) {
  using HrPol = Kokkos::RangePolicy<DevExeSpace,
                                    Kokkos::LaunchBounds<256, ATHENA_LB_HRCF>>;
  if (prt) {
    Kokkos::parallel_reduce("cln_hrcf", HrPol(DevExeSpace(), 0, nt), row, dp[0], dp[1],
                            dp[2]);
  } else {
    Kokkos::parallel_for("cln_hrcf", HrPol(DevExeSpace(), 0, nt), row);
  }
}

// (WithCase's three cases)
#define VET_HR_ROW(C) template void HrRowRun(const HrRow< \
    std::remove_const_t<std::remove_pointer_t<decltype(C::As(nullptr))>>> &, const int, \
    const bool, Real *)
VET_HR_ROW(AnyCase);
VET_HR_ROW(StarCase<false>);
VET_HR_ROW(StarCase<true>);
#undef VET_HR_ROW

}  // namespace radvet
