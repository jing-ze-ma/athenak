//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_loc_cs.cpp
//! \brief rad_vet/ray_local = true on the cubed sphere: the owner panel of every band
//! position (each cell's frame (e_r, e_a, e_b), rays/sc_loc_frame.hpp).  The sweep is
//! ScLocSolve's with the cubed sphere's geometry (rays/sc_loc_sweep.cpp, ScCsSweepLoc).

#include <math.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <string>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"
#include "rad_vet/closure/rays/sc_cs.hpp"
#include "rad_vet/closure/rays/sc_local.hpp"
#include "rad_vet/closure/rays/sc_loc_frame.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScLocCsInit
//! \brief ray_local on the cubed sphere (from ScInit, after ScCsInit): the owner panel
//! of every band position, the panel whose face normal is nearest its unit vector
//! (a cell centre is never on a cube edge); 0 where no cell

void RadiationVet::ScLocCsInit() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack;
  const int c2 = indcs.nx2 + 2*vgd_w, c3 = indcs.nx3 + 2*vgd_w;
  Kokkos::realloc(vgd_lcp, nmb, c3, c2);
  auto h = Kokkos::create_mirror_view(vgd_lcp);
  for (int m = 0; m < nmb; ++m) {
    for (int k = 0; k < c3; ++k) {
      for (int j = 0; j < c2; ++j) {
        const double *rh = &vgd_csr_h[((static_cast<size_t>(m)*c3 + k)*c2 + j)*3];
        int best = 0;
        double bv = -2.0;
        for (int p = 0; p < 6; ++p) {
          Real a[3], b[3], nn[3];
          cubed_sphere::PanelFrame(p, a, b, nn);
          const double v = rh[0]*nn[0] + rh[1]*nn[1] + rh[2]*nn[2];
          if (v > bv) {bv = v; best = p;}
        }
        h(m,k,j) = vgd_loc_glob ? -1 : best;   // (-1: the global frame)
      }
    }
  }
  Kokkos::deep_copy(vgd_lcp, h);
}

}  // namespace radvet
