#ifndef RAD_VET_SOLVE_RAD_VET_UPDATE_FACES_HPP_
#define RAD_VET_SOLVE_RAD_VET_UPDATE_FACES_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_update_faces.hpp
//! \brief the body of WbCrossFaces, for the two files that compile it

#include "rad_vet/solve/rad_vet_update_cell.hpp"

namespace radvet {

template <int n, typename SI, typename SE>
void WbCrossFaces(const SI *pi, const SE *pe, const DvceArray5D<Real> &v,
                  const FaceGrid &g) {
  static_assert(SI::inr, "inner faces' args");
  auto v_ = v;
  SolveFor("cln_wbxc", g.nmb1, g.ks+(n == 2), g.ke, g.js+(n == 1), g.je, g.is+(n == 0),
           g.ie, KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    FacePre pre;
    FacePreFill(*pi, n, m, k, j, i, pre);
    v_(m,n,k,j,i) = FaceFluxBody<n>(*pi, CLW_X, n, m, k, j, i, true, &pre);
  });
  const int lo = (n == 0) ? g.is : ((n == 1) ? g.js : g.ks);
  const int hi = (n == 0) ? g.ie + 1 : ((n == 1) ? g.je + 1 : g.ke + 1);
  SolveFor("cln_wbxce", g.nmb1, (n == 2) ? 0 : g.ks, (n == 2) ? 1 : g.ke,
           (n == 1) ? 0 : g.js, (n == 1) ? 1 : g.je, (n == 0) ? 0 : g.is,
           (n == 0) ? 1 : g.ie,
  KOKKOS_LAMBDA(const int m, const int k0, const int j0, const int i0) {
    const int f = ((n == 0) ? i0 : ((n == 1) ? j0 : k0)) ? hi : lo;
    const int k = (n == 2) ? f : k0, j = (n == 1) ? f : j0, i = (n == 0) ? f : i0;
    v_(m,n,k,j,i) = FaceFluxBody<n>(*pe, CLW_X, n, m, k, j, i, true);
  });
}

}  // namespace radvet
#endif  // RAD_VET_SOLVE_RAD_VET_UPDATE_FACES_HPP_
