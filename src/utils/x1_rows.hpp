#ifndef UTILS_X1_ROWS_HPP_
#define UTILS_X1_ROWS_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file x1_rows.hpp
//! \brief the MeshBlock rows along x1, for a problem generator that walks a column from
//! x1min (rad_vet_rhse; the star's IC later): x1rows::Rows(pm) rows in order, Of(pack)
//! each local block's row on the device.  A walk runs row by row: row r starts from the
//! x1-inner ghost of its first cell, which an exchange after row r - 1 filled (on a
//! layered mesh the ghosts across an interface are its transfers, mesh_layers.cpp).

#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "mesh/meshblock_pack.hpp"

namespace x1rows {

inline int Rows(const Mesh *pm) {return pm->layered ? pm->lay_nrow : pm->nmb_rootx1;}

inline DvceArray1D<int> Of(MeshBlockPack *pp) {
  DvceArray1D<int> r("x1rows", pp->nmb_thispack);
  auto h = Kokkos::create_mirror_view(r);
  for (int m = 0; m < pp->nmb_thispack; ++m) {
    h(m) = pp->pmesh->lloc_eachmb[pp->gids + m].lx1;
  }
  Kokkos::deep_copy(r, h);
  return r;
}

}  // namespace x1rows
#endif  // UTILS_X1_ROWS_HPP_
