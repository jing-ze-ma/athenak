#ifndef OUTPUTS_GRID_POINTS_HPP_
#define OUTPUTS_GRID_POINTS_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file grid_points.hpp
//! \brief Host-side face and centre positions of every cell (incl. ghosts) of the
//! MeshBlocks of this rank, in all three directions, the same on every geometry:
//!  - spherical polar, cubed sphere and stretched Cartesian (Mesh::cart_str1): the
//!    Coordinates arrays xx?f / x?v themselves (host copies; x1v is the code's radial
//!    volume centroid there, not the midpoint)
//!  - uniform Cartesian: LeftEdgeX / CellCenterX of the block's extents, the very
//!    functions the kernels evaluate.
//! Index i runs over 0..ncells-1 (centres) and 0..ncells (faces) with the active cells
//! at is..ie (Mesh::mb_indcs); a direction without cells (nx2 = 1 or nx3 = 1) has one
//! cell (two faces) and no ghosts.  Used by the grid output (outputs/grid.cpp) and
//! x1rows::Grid (star_vet's x1grid.txt).

#include "athena.hpp"
#include "coordinates/cell_locations.hpp"
#include "coordinates/coordinates.hpp"
#include "mesh/mesh.hpp"
#include "mesh/meshblock.hpp"
#include "mesh/meshblock_pack.hpp"

class GridPoints {
 public:
  explicit GridPoints(MeshBlockPack *pp) : pm_(pp->pmesh) {
    const auto &ic = pm_->mb_indcs;
    nc_[0] = ic.nx1 + 2*ic.ng;
    nc_[1] = (ic.nx2 > 1) ? ic.nx2 + 2*ic.ng : 1;
    nc_[2] = (ic.nx3 > 1) ? ic.nx3 + 2*ic.ng : 1;
    st_[0] = ic.is; st_[1] = ic.js; st_[2] = ic.ks;
    nx_[0] = ic.nx1; nx_[1] = ic.nx2; nx_[2] = ic.nx3;
    coord_ = pm_->use_spherical_polar || pm_->use_cubed_sphere || pm_->cart_str1;
    if (coord_) {
      auto *pc = pp->pcoord;
      f_[0] = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pc->xx1f);
      f_[1] = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pc->xx2f);
      f_[2] = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pc->xx3f);
      v_[0] = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pc->x1v);
      v_[1] = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pc->x2v);
      v_[2] = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pc->x3v);
    } else {
      sz_ = pp->pmb->mb_size.h_view;
    }
  }
  //! cells incl. ghosts along direction d (0, 1, 2)
  int Ncells(int d) const {return nc_[d];}
  //! face i (0..Ncells) and centre i (0..Ncells-1) of local MeshBlock m along d
  Real Face(int d, int m, int i) const {
    if (coord_) return f_[d](m, i);
    Real lo, hi;
    Ext(d, m, &lo, &hi);
    return LeftEdgeX(i - st_[d], nx_[d], lo, hi);
  }
  Real Center(int d, int m, int i) const {
    if (coord_) return v_[d](m, i);
    Real lo, hi;
    Ext(d, m, &lo, &hi);
    return CellCenterX(i - st_[d], nx_[d], lo, hi);
  }

 private:
  void Ext(int d, int m, Real *lo, Real *hi) const {
    const RegionSize &s = sz_(m);
    *lo = (d == 0) ? s.x1min : ((d == 1) ? s.x2min : s.x3min);
    *hi = (d == 0) ? s.x1max : ((d == 1) ? s.x2max : s.x3max);
  }
  Mesh *pm_;
  int nc_[3], st_[3], nx_[3];
  bool coord_ = false;
  HostArray2D<Real> f_[3], v_[3];
  DualArray1D<RegionSize>::t_host sz_;
};

#endif  // OUTPUTS_GRID_POINTS_HPP_
