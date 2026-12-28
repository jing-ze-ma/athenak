//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file ray_setup.cpp
//! \brief the rays' set-up on every mesh: which boundaries the lines can take, the
//! moment solve's inflow at a bath.
//!
//!  called from: rays/ray_source.cpp (RaySetup)
//!  calls into: rays/lc_pass.cpp (LcHin), rays/ray_setup_cart.cpp (RaySlabGeom),
//!  rad_vet_memory.cpp (MemArenaMake)

#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "bvals/bvals.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/ray_segment.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RaySetup
//! \brief checks the mesh and its boundaries, then the baths' inflow vgd_hin

void RadiationVet::RaySetup() {
  Mesh *pm = pmy_pack->pmesh;
  const bool box = (vgd_slab == 1);
  if (!pm->multi_d) {RayFatal("needs a 3-D wedge or a 2-D axisymmetric mesh");}
  if (!pm->three_d && !box && impl_beam_hr) {
    RayFatal("2-D axisymmetric: no implicit_flux_beam");
  }
  if (ibc_x1max != VET_IBC_MARSHAK && ibc_x1max != VET_IBC_REFLECT &&
      ibc_x1max != VET_IBC_OUTFLOW && !(box && vet_x1per)) {
    RayFatal("outer x1 needs implicit_bc_x1max = marshak or reflect");
  }
  if (!box && (ibc_x2min == VET_IBC_MARSHAK || ibc_x2max == VET_IBC_MARSHAK ||
               ibc_x3min == VET_IBC_MARSHAK || ibc_x3max == VET_IBC_MARSHAK)) {
    RayFatal("implicit_bc_x2*/x3* = marshak: only on a Cartesian mesh");
  }
  if (box) {RaySlabGeom();}
  if (pm->layered) {
    if (pm->use_grid_stretch_theta) {
      RayFatal("a stretched theta grid on a layered mesh is not supported yet");
    }
    bool step = false;   // (a 1:2 interface between two rows)
    auto ro = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pm->play->Roles());
    for (int q = 0; q < 2*pmy_pack->nmb_thispack; ++q) {step = step || (ro(q,0) != 0);}
    const auto &id = pm->mb_indcs;
    if (step && (id.nx2 % 2 != 0 || (id.nx3 > 1 && id.nx3 % 2 != 0))) {
      RayFatal("a 1:2 x1 layer interface needs even meshblock nx2 (nx3)");
    }
  }
  // a periodic theta wedge: the ghost rows beyond the seam take the geometry of the
  // cells they are copies of (SeamImage)
  vgd_wsg = !box && !pm->use_cubed_sphere && !pm->use_polar_boundary && pm->three_d &&
            pm->mesh_bcs[BoundaryFace::inner_x2] == BoundaryFlag::periodic;
  MemArenaMake();
  // vgd_hin(m,k,j,4 s + c), side s = 0 inner, 1 outer x1 face: the inflow h of a bath of
  // unit intensity over c (1/4 for isotropic light) and its three tangential parts
  RV_REALLOC(vgd_hin, pmy_pack->nmb_thispack, u0.extent_int(2), u0.extent_int(3), 8);
  Kokkos::deep_copy(vgd_hin, 0.0);
  for (int s = 0; s < 2; ++s) {
    Kokkos::deep_copy(Kokkos::subview(vgd_hin, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL,
                                      4*s), 0.25);
  }
  LcHin();
}

}  // namespace radvet
