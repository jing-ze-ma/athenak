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
//! Column(pack, nc, q): the GLOBAL radial column of a laterally uniform quantity;
//! Grid(pack, &x1f, &x1v): the column's x1 faces and centres.

#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "mesh/meshblock_pack.hpp"
#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

namespace x1rows {

inline int Rows(const Mesh *pm) {return pm->layered ? pm->lay_nrow : pm->nmb_rootx1;}
//! the global column's last active x1 index and its cells incl. ghosts (Column's nc)
inline int Ie(const Mesh *pm) {return pm->mb_indcs.ie + pm->mb_indcs.nx1*(Rows(pm) - 1);}
inline int Nc(const Mesh *pm) {return Ie(pm) + 1 + pm->mb_indcs.ng;}

inline DvceArray1D<int> Of(MeshBlockPack *pp) {
  DvceArray1D<int> r("x1rows", pp->nmb_thispack);
  auto h = Kokkos::create_mirror_view(r);
  for (int m = 0; m < pp->nmb_thispack; ++m) {
    h(m) = pp->pmesh->lloc_eachmb[pp->gids + m].lx1;
  }
  Kokkos::deep_copy(r, h);
  return r;
}

//! the radial column of q(m, i) (host; block cell or x1 face i, nc = the block's count
//! incl. ghosts) over every row: index i + nx1 lx1, each row (its block lx2 = lx3 = 0 of
//! panel 0) writing its own cells / lower faces and the end rows their ghosts, each index
//! exactly once, summed over the ranks (exact).  Root grid only.
template <class F>
std::vector<Real> Column(MeshBlockPack *pp, const int nc, const F &q) {
  Mesh *pm = pp->pmesh;
  const int is = pm->mb_indcs.is, ie = pm->mb_indcs.ie, nx1 = pm->mb_indcs.nx1;
  const int nr = Rows(pm);
  std::vector<Real> c(nc + (nr - 1)*nx1, 0.0);
  for (int m = 0; m < pp->nmb_thispack; ++m) {
    const LogicalLocation &ll = pm->lloc_eachmb[pp->gids + m];
    if (ll.lx2 != 0 || ll.lx3 != 0 || ll.panel > 0) {continue;}
    for (int i = 0; i < nc; ++i) {
      if ((i < is && ll.lx1 > 0) || (i > ie && ll.lx1 < nr - 1)) {continue;}
      c[i + nx1*ll.lx1] = q(m, i);
    }
  }
#if MPI_PARALLEL_ENABLED
  if (global_variable::nranks > 1) {
    MPI_Allreduce(MPI_IN_PLACE, c.data(), static_cast<int>(c.size()), MPI_ATHENA_REAL,
                  MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  return c;
}

//! the global column's x1 faces (block count incl. ghosts + 1) and centres (Column)
inline void Grid(MeshBlockPack *pp, std::vector<Real> *x1f, std::vector<Real> *x1v) {
  const int nc = pp->pmesh->mb_indcs.nx1 + 2*pp->pmesh->mb_indcs.ng;
  auto hf = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pp->pcoord->xx1f);
  auto hv = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pp->pcoord->x1v);
  *x1f = Column(pp, nc + 1, [&](const int m, const int i) {return hf(m,i);});
  *x1v = Column(pp, nc, [&](const int m, const int i) {return hv(m,i);});
}

}  // namespace x1rows
#endif  // UTILS_X1_ROWS_HPP_
