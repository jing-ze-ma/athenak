//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_overlap_layer.cpp
//! \brief <rad_vet>/ray_foot = overlap across the 2:1 interfaces of a layered mesh: one
//! more table per interface (sc_overlap.cpp), the cells of either side overlapped with
//! the other side's own ones.  Their light comes through the x1 ghost shell (ScX1Hand): a
//! coarse donor is read as the mean of the finer ghost cells in it, the four fine donors
//! in a coarser ghost cell one after the other.

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"
#include "rad_vet/closure/rays/sc_halo.hpp"
#include "rad_vet/closure/rays/sc_overlap.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void ScOverlap::Layers
//! \brief after Ratios: one table per interface (fl: the level below it) at the two
//! shells' own ratio, read by the shells on either side (ray_strip: at ratio 1, between
//! the two sides' cells of the one face); the arguments as in Ratios

void ScOverlap::Layers(const std::vector<double> &r, const std::vector<int> &lev,
                       const int n1, const int is, const std::vector<int> &sh,
                       const int nc) {
  const int nq = static_cast<int>(fl.size()), nlv = static_cast<int>(r.size())/n1;
  std::vector<char> u0 = use;
  use.assign(nlv*(nt + nq), 0);   // (an interface's table: by ScOvTable, per pass)
  for (int lv = 0; lv < nlv; ++lv) {
    for (int a = 0; a < nt; ++a) {use[lv*(nt + nq) + a] = u0[lv*nt + a];}
  }
  for (int q = 0; q < nq; ++q) {
    const int g = (fl[q] + 1)*n1;
    lam.push_back(face ? 1.0 : (r[g]/r[g-1]));
    for (int p = 0; p < 2 && !face; ++p) {
      auto nh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), na[p]);
      auto fh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), cf[p]);
      for (int m = 0; m < static_cast<int>(lev.size()); ++m) {
        if (lev[m] != fl[q] + p) {continue;}
        const int i = p ? is : (is + n1 - 1);
        nh(m,i,0) = nh(m,i,1) = sh[m] + (nt + q)*nc;
        fh(m,i,0) = 1.0;
        fh(m,i,1) = 0.0;
      }
      Kokkos::deep_copy(na[p], nh);
      Kokkos::deep_copy(cf[p], fh);
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScOvHand
//! \brief ScX1Hand onto the swept level across an interface, with the donors' intensities
//! and limited slopes from the ghost shell ig; last the shell as the corners read it

void RadiationVet::ScOvHand(const bool inw, const int ig) {
  ScOverlap &T = *vgd_ov;
  const int p = inw ? 0 : 1, lv = vgd_hlv, n = vgd_n;
  Mesh *pm = pmy_pack->pmesh;
  const int f = pm->LayF(lv), fu = pm->LayF(inw ? (lv + 1) : (lv - 1));
  if (f == fu) {
    ScX1Hand(!inw);
    return;
  }
  const int c2 = pm->mb_indcs.nx2 + 2*vgd_w, c3 = pm->mb_indcs.nx3 + 2*vgd_w;
  const int a = T.nd[p][0] - T.nl[p];
  const ScOvRd rd = ScOvReader();
  auto D_ = T.dl[p];
  auto z_ = T.lz[p];
  auto v_ = T.v5;
  auto mc_ = T.mc;
  auto q_ = T.q;
  const ScLG lg_ = vgd_lg;
  const int wb = vgd_w, N2 = pm->mesh_indcs.nx2/f;
  const bool pol = vgd_gband;
  for (int ch = (fu < f) ? 0 : 4; ch < 5; ++ch) {
    ScX1Hand(!inw, (ch < 4) ? ch : -1);
    Kokkos::parallel_for("vet_foot_child", Kokkos::RangePolicy<>(vgd_cur, 0, T.nl[p]),
    KOKKOS_LAMBDA(const int o) {
      int d, l, k, j;
      ScShCode(D_(a + o), n, c3*c2, c2, 0, 0, d, l, k, j);
      const int m = mc_(lv,l);
      if (m < 0 || ((z_(o)/2 == 4) != (fu > f))) {return;}
      for (int e = 0; e < ((z_(o) & 1) ? 5 : 1); ++e) {
        int kk, jj;
        int c = ScOvNb(z_(o)/2, k, j, e, kk, jj);
        // (a ghost cell over a pole: the band's rows run back, its owner's child
        // (ScX1Layer's) has the other j)
        const int J = lg_.o(m,0) + jj - wb;
        if (pol && c < 4 && (J < 0 || J >= N2)) {c ^= 1;}
        // (a coarser donor: the mean of its 2x2 finer ghost cells, each with its own wall
        // map as the corners read them; one of them alone takes its map at a wall)
        if (c == ch) {
          v_(o,e) = (ch < 4) ? rd(m, d, kk, jj, ig) :
                    0.25*((rd(m, d, kk, jj, ig) + rd(m, d, kk, jj + 1, ig)) +
                          (rd(m, d, kk + 1, jj, ig) + rd(m, d, kk + 1, jj + 1, ig)));
        }
      }
    });
  }
  Kokkos::parallel_for("vet_foot_lslope", Kokkos::RangePolicy<>(vgd_cur, 0, T.nl[p]),
  KOKKOS_LAMBDA(const int o) {
    const Real v[5] = {v_(o,0), v_(o,1), v_(o,2), v_(o,3), v_(o,4)};
    q_(a+o,0) = v[0];
    ScOvSlope(v, (z_(o) & 1), q_(a+o,1), q_(a+o,2));
  });
}
}  // namespace radvet
