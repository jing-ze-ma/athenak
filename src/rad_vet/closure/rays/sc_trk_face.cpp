//========================================================================================
// Athena++ (Kokkos version) astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_trk_face.cpp
//! \brief TEST ray_trk_sf: a cell's S up to the places it shares with others (TrkNodes):
//!   S_n = S + s (E_n - E) >= 0, s = dS/dE of gas in balance with its light (1; T held: the
//!   scattered part), E_n the one value of E at a face, an edge, a corner of all cells that
//!   touch there, by 1/delta (at a face: the line in tau between the two centres).  The
//!   faces' rises added up at an edge gave each cell its own value there: a cell above its
//!   neighbours fell below them at its corners and took light from them, and cell-to-cell
//!   differences in thick gas grew x 1.5 a step

#include <cmath>

#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "rad_vet/closure/rays/sc_trk.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::TrkFaceRise
//! \brief E and dS/dE of the own cells (D.eg) of the state in vray_cs, for TrkNodes

void RadiationVet::TrkFaceRise(TrkData &D) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const TrkCells ce = D.ce;
  auto org = D.org;
  auto eg = D.eg;
  const int64_t ne = D.nge;
  auto v = vray_cs;
  par_for("trk_rise", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke, id.js,
          id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    if (org(m,0) + i < id.is) {return;}   // (below the lines)
    const int64_t t = ce.Num(org(m,0) + i - id.is, org(m,1) + j - id.js,
                             org(m,2) + k - id.ks);
    eg(ne*t) = exp(v(m,5,k,j,i));
    for (int l = 1; l < ne; ++l) {eg(ne*t+l) = v(m,5+l,k,j,i);}
  });
}

}  // namespace radvet
