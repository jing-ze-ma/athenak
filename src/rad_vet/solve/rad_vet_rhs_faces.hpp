#ifndef RAD_VET_SOLVE_RAD_VET_RHS_FACES_HPP_
#define RAD_VET_SOLVE_RAD_VET_RHS_FACES_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_rhs_faces.hpp
//! \brief the right-hand side's kernels over the faces: their launchers, and the body for
//! the two files that compile them beside each other (nvcc takes one thread a file):
//! rad_vet_rhs_faces_any.cpp, _star.cpp

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "eos/eos.hpp"
#include "hydro/hydro.hpp"
#include "hydro/hydro_mergelat.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/solve/rad_vet_faces.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RhsFaceBody
//! \brief RhsFaces' work on face (k,j,i) normal to n: args x, source args xr

template <int n, typename SA, typename SR>
KOKKOS_FORCEINLINE_FUNCTION
void RhsFaceBody(const SA &x, const SR &xr, const int m, const int k, const int j,
                 const int i) {
  const bool xsp = (x.xq >= 0);   // (the donor split)
  Real al, ar, u[3] = {0.0, 0.0, 0.0};   // (the sources of FaceWeights, once)
  // (the face's w- and variant-free terms, once for xr's and x's evaluations)
  FacePre pre;
  FacePreFill(x, n, m, k, j, i, pre);
  if (xsp) FaceWeights(xr, n, m, k, j, i, al, ar, u, &pre);
  if (xsp) XSplit(x, xr, n, m, k, j, i, u, &pre);
  // (the operator's face weights, FaceWeights of x = those of xr plus the donor
  // q XSplit just set; CLF_QL + 2, their cross factor, is not read then: CLF_SR)
  if (xsp) {
    const bool bf = IsBoundaryFace(x, n, m, k, j, i);
    x.fc[n](m,CLF_QL,k,j,i) = bf ? al : al + x.fc[n](m,x.xq,k,j,i);
    x.fc[n](m,CLF_QL+1,k,j,i) = bf ? ar : ar + x.fc[n](m,x.xq+1,k,j,i);
  }
  x.fc[n](m,CLF_SR,k,j,i) = FaceSource(x, n, m, k, j, i,
                                       xsp ? u : nullptr, &pre);
}

//----------------------------------------------------------------------------------------
//! \fn void RhsFacesDir, RhsFacesEnd
//! \brief RhsFaces' kernels for faces normal to n, n a template argument: one face body
//! per kernel (with a run-time switch over the three directions two of the bodies would
//! stay device calls with spill frames).  RhsFacesDir: the faces inside the MeshBlocks,
//! on args with inr; RhsFacesEnd: the blocks' two end planes, which may be physical
//! boundaries.  One kernel of both would be too large for the instruction cache

template <int n, typename SA, typename SR>
void RhsFacesDir(const SA *px, const SR *pxr, const FaceGrid &g) {
  static_assert(SA::inr && SR::inr, "inner faces' args");
  SolveFor<4, ATHENA_LB_RHSAF>("cln_rhsaf", g.nmb1, g.ks+(n == 2), g.ke, g.js+(n == 1),
                               g.je, g.is+(n == 0), g.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    RhsFaceBody<n>(*px, *pxr, m, k, j, i);   // (args in device memory)
  });
}

template <int n, typename SA, typename SR>
void RhsFacesEnd(const SA *px, const SR *pxr, const FaceGrid &g) {
  const int lo = (n == 0) ? g.is : ((n == 1) ? g.js : g.ks);
  const int hi = (n == 0) ? g.ie + 1 : ((n == 1) ? g.je + 1 : g.ke + 1);
  SolveFor<4, ATHENA_LB_RHSAF>("cln_rhsafe", g.nmb1, (n == 2) ? 0 : g.ks,
                               (n == 2) ? 1 : g.ke, (n == 1) ? 0 : g.js,
                               (n == 1) ? 1 : g.je, (n == 0) ? 0 : g.is,
                               (n == 0) ? 1 : g.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const int s = (n == 0) ? i : ((n == 1) ? j : k), f = s ? hi : lo;
    RhsFaceBody<n>(*px, *pxr, m, (n == 2) ? f : k, (n == 1) ? f : j,
                   (n == 0) ? f : i);
  });
}

}  // namespace radvet
#endif  // RAD_VET_SOLVE_RAD_VET_RHS_FACES_HPP_
