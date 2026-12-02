//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file c2p_track.cpp
//! \brief the device kernels of the ConToPrim floor bookkeeping (see c2p_track.hpp)

#include "utils/c2p_track.hpp"
#include "utils/repro_sum.hpp"

namespace c2p_track {

void Before(MeshBlockPack *pmbp, const DvceArray5D<Real> &u0,
            DvceArray4D<Real> re, DvceArray4D<Real> rd) {
  auto &indcs = pmbp->pmesh->mb_indcs;
  const int is = indcs.is, js = indcs.js, ks = indcs.ks;
  const int ie = indcs.ie, je = indcs.je, ke = indcs.ke;
  const int nmb1 = pmbp->nmb_thispack - 1;
  par_for("c2p_track_b", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    re(m,k-ks,j-js,i-is) = u0(m,IEN,k,j,i);
    rd(m,k-ks,j-js,i-is) = u0(m,IDN,k,j,i);
  });
}

void After(MeshBlockPack *pmbp, const DvceArray5D<Real> &u0,
           DvceArray4D<Real> re, DvceArray4D<Real> rd, DvceArray2D<Real> acc,
           const Real w, const bool split, const Real wmass) {
  const int r0 = split ? 2 : 0;
  const Real wm = (wmass < 0.0) ? w : wmass;
  auto &indcs = pmbp->pmesh->mb_indcs;
  const int is = indcs.is, js = indcs.js, ks = indcs.ks;
  auto vol = pmbp->pcoord->volume;
  const int nx1 = indcs.nx1, nji = indcs.nx2*nx1, nkji = indcs.nx3*nji;
  array_sum::GlobalSum s;
  repro::HistSums("c2p_track_a", pmbp->nmb_thispack, nkji, nx1,
  KOKKOS_LAMBDA(const int idx, array_sum::GlobalSum &a) {
    const int m = idx/nkji, k = (idx - m*nkji)/nji + ks;
    const int j = (idx%nji)/nx1 + js, i = idx%nx1 + is;
    a.the_array[0] += w*(u0(m,IEN,k,j,i) - re(m,k-ks,j-js,i-is))*vol(m,k,j,i);
    a.the_array[1] += wm*(u0(m,IDN,k,j,i) - rd(m,k-ks,j-js,i-is))*vol(m,k,j,i);
  }, s);
  const Real se = s.the_array[0], sm = s.the_array[1];
  par_for("c2p_track_s", DevExeSpace(), 0, 0, KOKKOS_LAMBDA(const int) {
    acc(r0,0) += se;
    acc(r0+1,0) += sm;
  });
}

}  // namespace c2p_track
