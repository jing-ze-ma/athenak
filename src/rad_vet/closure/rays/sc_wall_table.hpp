#ifndef RAD_VET_CLOSURE_RAYS_SC_WALL_TABLE_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_WALL_TABLE_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_wall_table.hpp
//! \brief curved-mesh rays: the weights of a wall whose image turns the directions

#include <cstdint>
#include <map>
#include <string>
#include <vector>

namespace radvet {

//! one wall point and its image: reader q (a direction of the ghost) takes
//! Sum_t w(q,t) I(r(q,t)) of the image cell
struct ScWallJob {
  double th, ph;       // the wall point: the wall's own angle, the other the ghost's
  double dt, dp;       // the image is at (th + dt, ph + dp)
  bool flip;           // a mirror: the image's e_theta reversed
  bool phi;            // the wall's normal is e_phi (else e_theta)
  std::string br;      // 2 n: 1 where reader q (donor n + r) points inward at its cell
  std::vector<int> r3;      // (n, 3), and their weights w3: the 3 nearest donors
  std::vector<double> w3;
  std::vector<int16_t> r;
  std::vector<double> w;
  std::vector<char> on;   // (n): the row is made (else: the 3 nearest, as before)
  double err = 0.0;       // the worst donor sum's misfit over the light of its class
};

//! the wall points made in a fresh start's first step: its redos (ClosureRedo) put the
//! tables' state back and make them again for the same directions d.  Not in the
//! dt_retry checkpoint; dropped once the step stands
struct ScWallKept {
  std::vector<double> d;
  std::map<std::string, int> key;   // (the wall point, its turn and branches: ScWallFlux)
  std::vector<ScWallJob> job;       // (r, w, on and err alone)
};
extern ScWallKept g_vgd_wkept;

void ScWallWeights(const std::vector<double> &d, const int n, const int nt, ScWallJob &a);

}  // namespace radvet

#endif  // RAD_VET_CLOSURE_RAYS_SC_WALL_TABLE_HPP_
