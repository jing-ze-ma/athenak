//========================================================================================
// AthenaK astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_jang.cpp
//! \brief rad_vet/ray_jiang: pass B of a shell (the cell's angular flux, then the step).
//! STUB (skeleton): the step only, no angular gain; the kernel is a009's.

#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScJaAng
//! \brief pass B: the pass's 63 directions of every cell of shell i on level lv's blocks

void RadiationVet::ScJaAng(const bool inw, const int i, const int lv) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb0 = pmy_pack->nmb_thispack, nx2 = indcs.nx2, nx3 = indcs.nx3;
  const bool lev = (lv >= 0 && vgd_nb1 > 1);
  const int nmb = lev ? (vgd_loc_lvo[lv + 1] - vgd_loc_lvo[lv]) : nmb0;
  const int mo0 = lev ? vgd_loc_lvo[lv] : 0, wb = vgd_w, d0 = inw ? 63 : 0;
  auto mo = vgd_loc_lvm;
  auto vi = vgd_i;
  auto X = vgd_ja_x;
  const RadiationVet::ScTdK tdk = ScTd();
  Kokkos::parallel_for("vet_ja_ang", ScLight(vgd_cur, 0, nmb*nx3*nx2*63),
  KOKKOS_LAMBDA(const int c) {
    const int dd = c % 63;
    int t = c/63;
    const int j = wb + t % nx2;
    t /= nx2;
    const int k = wb + t % nx3;
    int m = t/nx3;
    if (lev) {m = mo(mo0 + m);}
    const int d = d0 + dd;
    vi(m,d,k,j,i) = tdk.StepTl(vi(m,d,k,j,i), X(1,c), X(2,c), m, d, k, j, i);
  });
}

}  // namespace radvet
