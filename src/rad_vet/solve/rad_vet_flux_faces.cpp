//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_flux_faces.cpp
//! \brief the faces' energy flux at the write-back (HrFaceFDir), all cases
//!
//!  called from: rad_vet_flux.cpp (HrFaceFDir), rad_vet_flux_rows.hpp (HrFaceFDir)

#include "rad_vet/solve/rad_vet_flux_rows.hpp"

namespace radvet {

template <int n, typename SA, typename SZ>
void HrFaceFDir(const SA *px, const SZ *pz, const HrFaceGrid &g, const bool dok,
                const int kd, const bool phr) {
  constexpr int di = (n == 0), dj = (n == 1), dk = (n == 2);
  SolveFor("cln_hrff", g.nmb1, g.ks, g.ks+g.n3-1+dk, g.js, g.js+g.n2-1+dj, g.is,
           g.is+g.n1-1+di,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SA &x = *px;   // in device memory: no per-thread copy
    const auto &fc = x.fc[n];
    const bool b = IsBoundaryFace(x, n, m, k, j, i);
    const Real f = (b && !phr) ? FaceFlux<n>(x, CLW_X, n, m, k, j, i, true) :
                                 fc(m,CLF_PT,k,j,i);
    const Real v = b ? 0.0 : FaceFluxBody<n>(*pz, CLW_X, n, m, k, j, i, true);
    if (dok && kd > 0) fc(m,kd,k,j,i) = (v - fc(m,CLF_N+3,k,j,i))/x.h;
    if (dok) fc(m,CLF_N+3,k,j,i) = v;
    fc(m,CLF_N,k,j,i) = f;
  });
}

// (WithCase's three cases)
#define VET_HR_FF(n, C) template void HrFaceFDir<n>( \
    decltype(C::As<2>(nullptr)), decltype(C::As<3>(nullptr)), const HrFaceGrid &, \
    const bool, const int, const bool)
VET_HR_FF(0, AnyCase);
VET_HR_FF(1, AnyCase);
VET_HR_FF(2, AnyCase);
VET_HR_FF(0, StarCase<false>);
VET_HR_FF(1, StarCase<false>);
VET_HR_FF(2, StarCase<false>);
VET_HR_FF(0, StarCase<true>);
VET_HR_FF(1, StarCase<true>);
VET_HR_FF(2, StarCase<true>);
#undef VET_HR_FF

}  // namespace radvet
