//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file ray_setup_cart.cpp
//! \brief the rays on a Cartesian mesh: x1 is the vertical, the lines cross the box.
//! Boundaries, boundary beams, the x1 faces.
//!
//!  called from: rad_vet_params_implicit.cpp, rad_vet_newdt.cpp (VetCellMake),
//!  rad_vet_closure_td.cpp (RaySlabSelect), rad_vet_closure_trace.cpp (RaySlabSelect)
//!  and others
//!  calls into: rays/lc_setup.cpp (LcBaseSet), rad_vet_geometry.cpp (MeshBlock0Dx),
//!  rad_vet_params_closure.cpp (VetBcEmit)

#include <math.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "rad_vet/closure/rays/lc_box.hpp"
#include "parameter_input.hpp"
#include "mesh/mesh.hpp"
#include "bvals/bvals.hpp"
#include "coordinates/coordinates.hpp"
#include "coordinates/cell_locations.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/ray_segment.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn Real RadiationVet::VetBathLo
//! \brief isotropic intensity entering the sweep at the inner x1 face when VetBcEmit:
//! Marshak bath, 0 at outflow; -1 = diffusion

Real RadiationVet::VetBathLo() const {
  if (!VetBcEmit()) {return -1.0;}
  if (ibc_x1min == VET_IBC_OUTFLOW) return 0.0;
  return iebath_x1min;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RayCartSetup
//! \brief the box's lateral boundaries, the cells' moments for an output

void RadiationVet::RayCartSetup(ParameterInput *pin) {
  Mesh *pm = pmy_pack->pmesh;
  if (!trans_on) {
    RayFatalAt(__FILE__, "",
               "<rad_vet>/closure = sc needs transport = implicit on a MULTI-D mesh");
  }
  // a non-periodic x2 (x3) boundary is a vacuum face of the formal solution (I = 0
  // entering); the moment solve's faces must be the same vacuum (marshak | outflow)
  auto open = [&](const BoundaryFace lo, const BoundaryFace hi) {
    return pm->mesh_bcs[lo] != BoundaryFlag::periodic ||
           pm->mesh_bcs[hi] != BoundaryFlag::periodic;
  };
  auto vac = [](const int b) {return b == VET_IBC_MARSHAK || b == VET_IBC_OUTFLOW;};
  vet_x2open = open(BoundaryFace::inner_x2, BoundaryFace::outer_x2);
  vet_x3open = trans_x3 && open(BoundaryFace::inner_x3, BoundaryFace::outer_x3);
  if ((vet_x2open && !(vac(ibc_x2min) && vac(ibc_x2max))) ||
      (vet_x3open && !(vac(ibc_x3min) && vac(ibc_x3max)))) {
    RayFatalAt(__FILE__, "",
               "<rad_vet>/closure = sc on a non-periodic x2 (x3) mesh needs "
               "implicit_bc_x2min = implicit_bc_x2max (x3min, x3max) = marshak: the "
               "vacuum face of both the formal solution and the moment solve");
  }
  vet_x1per = (pm->mesh_bcs[BoundaryFace::inner_x1] == BoundaryFlag::periodic);
  // the raw moments J, K, H for the vet_cart outputs: only where an output reads them
  // (vet_cello)
  vet_cell = DvceArray5D<Real>();
  vet_cellz = true;
  if (vet_cello) {VetCellMake();}
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::VetCellMake
//! \brief vet_cell at the slab's shape, zeros (what RayCartSetup makes for an output): a
//! restart's mode-4 signal-speed tensor needs it

void RadiationVet::VetCellMake() {
  if (vet_cell.extent(0) > 0) return;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb = std::max((pmy_pack->nmb_thispack), (pmy_pack->pmesh->nmb_maxperrank));
  const int ncells1 = indcs.nx1 + 2*(indcs.ng);
  const int ncells2 = (indcs.nx2 > 1)? (indcs.nx2 + 2*(indcs.ng)) : 1;
  const int ncells3 = (indcs.nx3 > 1)? (indcs.nx3 + 2*(indcs.ng)) : 1;
  RV_REALLOC(vet_cell, nmb, VETRAY_NC, ncells3, ncells2, ncells1);
  Kokkos::deep_copy(vet_cell, 0.0);
  vet_cellz = false;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ImplBeamInit
//! \brief boundary-injected collimated beams (Jiang et al. 2012 / Jiang 2021 beam and
//! shadow tests).  implicit_beam_n = 1 or 2; beam b: implicit_beam<b>_e (E_b),
//! _ang (degrees from +x1 toward +x2, |ang| < 90), _y0 / _y1 (x2 patch of the x1min
//! face).  Carried by the up ray nearest the beam direction (2-D: plus its mu3 mirror),
//! entering intensity frac E_b/(n w_r) added to the face's own; the moment solve takes
//! F_in = c frac E_b mu1 as an imposed flux there.  Needs vet_cart, implicit_bc_x1min =
//! marshak, no periodic x1.

void RadiationVet::ImplBeamInit(ParameterInput *pin) {
  ibm_n = 0;
  if (!pin->DoesParameterExist("rad_vet", "implicit_beam_n")) return;
  ibm_n = pin->GetInteger("rad_vet", "implicit_beam_n");
  if (ibm_n <= 0) {ibm_n = 0; return;}
  if (ibm_n > 2) RayFatalAt(__FILE__, "", "<rad_vet>/implicit_beam_n must be 0, 1 or 2");
  if (!vet_cart && !(cln_loc && !sph_geom)) {
    RayFatalAt(__FILE__, "", "<rad_vet>/implicit_beam_n needs a Cartesian mesh");
  }
  if (ibc_x1min != VET_IBC_MARSHAK)
    RayFatalAt(__FILE__, "",
               "<rad_vet>/implicit_beam_n needs implicit_bc_x1min = marshak");
  if (vet_x1per)
    RayFatalAt(__FILE__, "", "<rad_vet>/implicit_beam_n is not for a periodic x1");
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = trans_x3 ? indcs.nx3 : 1;
  const int nmb = pmy_pack->nmb_thispack;
  // (the lines' directions upwards, mu then azimuth: lc::Build)
  LcBaseSet(true);
  std::vector<double> mu, wm;
  lc::Gauss01(lc_set[0], mu, wm);
  const int nray = lc_set[0]*lc_set[1];
  HostArray2D<Real> ah("lc_ang", nray, 4);
  for (int r = 0; r < nray; ++r) {
    const double z = mu[r/lc_set[1]], s = std::sqrt((1.0 - z)*(1.0 + z));
    const double v = lc::Azimuth(!trans_x3, r % lc_set[1], lc_set[1]);
    ah(r,0) = z; ah(r,1) = s*std::cos(v); ah(r,2) = s*std::sin(v);
    ah(r,3) = 0.5*wm[r/lc_set[1]]/lc_set[1];
  }
  ibm_nr = 0;
  RV_REALLOC(ibm_i, nmb, 4, nx3, nx2);
  RV_REALLOC(ibm_f, nmb, nx3, nx2);
  RV_REALLOC(ibm_s, nmb, 3, nx3, nx2);
  auto hi = Kokkos::create_mirror_view(ibm_i);
  auto hf = Kokkos::create_mirror_view(ibm_f);
  auto hs = Kokkos::create_mirror_view(ibm_s);
  Kokkos::deep_copy(hi, 0.0);
  Kokkos::deep_copy(hf, 0.0);
  Kokkos::deep_copy(hs, 0.0);
  auto &msz = pmy_pack->pmb->mb_size;
  for (int b = 0; b < ibm_n; ++b) {
    const std::string p = "implicit_beam" + std::to_string(b) + "_";
    const Real eb = pin->GetReal("rad_vet", p + "e");
    const Real ang = pin->GetReal("rad_vet", p + "ang")*M_PI/180.0;
    const Real y0 = pin->GetReal("rad_vet", p + "y0");
    const Real y1 = pin->GetReal("rad_vet", p + "y1");
    int rb = -1;
    Real best = 1.0e30;
    for (int r = 0; r < nray; ++r) {
      if (!(ah(r,0) > 0.0)) continue;
      // ray nearest the in-plane beam direction (cos ang, sin ang, 0)
      const Real d = -(ah(r,0)*std::cos(ang) + ah(r,1)*std::sin(ang))
                     + 1.0e-9*std::fabs(ah(r,2));
      if (d < best - 1.0e-12) {best = d; rb = r;}
    }
    int rs[2] = {rb, -1};
    int nr = 1;
    if (!trans_x3) {
      for (int r = 0; r < nray; ++r) {
        if (r != rb && std::fabs(ah(r,0) - ah(rb,0)) < 1.0e-12 &&
            std::fabs(ah(r,1) - ah(rb,1)) < 1.0e-12 &&
            std::fabs(ah(r,2) + ah(rb,2)) < 1.0e-12) {
          rs[1] = r;
          nr = 2;
          break;
        }
      }
    }
    for (int q = 0; q < nr; ++q) {
      const int qq = ibm_nr++;
      ibm_ray[qq] = rs[q];
      const Real wr = ah(rs[q],3);
      double at[2];
      lc::Start(rs[q]/lc_set[1], rs[q] % lc_set[1], lc_set[1], !trans_x3, !trans_x3,
                at);
      const Real pl = at[0];
      ibm_t.push_back({static_cast<Real>(rs[q]), eb/(nr*wr), y0, y1, pl});
      for (int m = 0; m < nmb; ++m) {
        // beams enter through the x1min face of the mesh
        auto bf = pmy_pack->pmb->mb_bcs.h_view(m,BoundaryFace::inner_x1);
        if (bf == BoundaryFlag::block) continue;
        // (no layers: the cell's global row on the mesh's width, any split bitwise)
        Mesh *pm = pmy_pack->pmesh;
        const bool one = !pm->layered;
        const int j0 = one ? pm->lloc_eachmb[pmy_pack->gids + m].lx2*nx2 : 0;
        const Real x2a = one ? pm->mesh_size.x2min : msz.h_view(m).x2min;
        const Real dx2 = one ? MeshBlock0Dx(1) : msz.h_view(m).dx2;
        const Real xa = pm->mesh_size.x2min;
        const int n2 = static_cast<int>(std::lround((pm->mesh_size.x2max - xa)/dx2));
        const int jb = j0 + static_cast<int>(std::lround((x2a - xa)/dx2));
        const bool per = (pm->mesh_bcs[BoundaryFace::inner_x2] == BoundaryFlag::periodic);
        const int lf = pm->LayF(0);
        for (int k = 0; k < nx3; ++k) {
          for (int j = 0; j < nx2; ++j) {
            // (what the cell's own lines of this direction carry, one in each of the finest
            // layer's columns: LcBeams)
            Real fr = 0.0;
            for (int s = 0; s < lf; ++s) {
              fr += lc::BeamShare((jb + j)*lf + s, n2*lf, dx2/lf, per, pl, y0 - xa, y1 - xa);
            }
            fr /= lf;
            if (!(fr > 0.0)) continue;
            hi(m,qq,k,j) += fr*eb/(nr*wr);
            hf(m,k,j) += c_light*wr*ah(rs[q],0)*fr*eb/(nr*wr);
            for (int a = 0; a < 3; ++a) {
              hs(m,a,k,j) += c_light*wr*ah(rs[q],a)*ah(rs[q],0)*fr*eb/(nr*wr);
            }
          }
        }
      }
    }
    if (global_variable::my_rank == 0) {
      std::cout << "  implicit_beam" << b << ": E_b=" << eb << " requested ang="
                << ang*180.0/M_PI << " deg -> ray " << rb << " (mu1 mu2 mu3) = ("
                << ah(rb,0) << " " << ah(rb,1) << " " << ah(rb,2) << "), in-plane ang="
                << std::atan2(ah(rb,1), ah(rb,0))*180.0/M_PI << " deg, " << nr
                << " ray(s), x2 patch [" << y0 << ", " << y1 << "]" << std::endl;
    }
  }
  Kokkos::deep_copy(ibm_i, hi);
  Kokkos::deep_copy(ibm_f, hf);
  Kokkos::deep_copy(ibm_s, hs);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RaySlabSelect
//! \brief before the first build on a Cartesian mesh: what the lines do not cover stops
//! the run

void RadiationVet::RaySlabSelect() {
  Mesh *pm = pmy_pack->pmesh;
  std::string lack;
  if (vet_x1per != (ibc_x1min == VET_IBC_PERIODIC)) {
    lack += " a periodic x1 mesh needs periodic x1 rays;";
  }
  if (!pm->multi_d || pm->mb_indcs.nx1 < 3) {
    lack += " a multi-D mesh, MeshBlock nx1 >= 3;";
  }
  if (!lack.empty()) {
    RayFatalAt(__FILE__, "",
               "<rad_vet>/closure = sc on a Cartesian mesh does not cover:" + lack);
  }
  vgd_slab = 1;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RaySlabGeom
//! \brief the box's x1 faces vgd_sx1f, with ghosts, by the cell's index in the mesh: the
//! same bits for any split along x1; a stretched x1 (Mesh::cart_str1): the Coordinates'
//! faces (also by the global index)

void RadiationVet::RaySlabGeom() {
  Mesh *pm = pmy_pack->pmesh;
  const auto &indcs = pm->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, is = indcs.is;
  const int c1 = indcs.nx1 + 2*indcs.ng;
  RV_REALLOC(vgd_sx1f, nmb, c1 + 1);
  auto f_ = vgd_sx1f;
  auto &mbs = pmy_pack->pmb->mb_size;
  const bool str1 = pm->cart_str1;
  auto px1f = pmy_pack->pcoord->xx1f;
  const Real ma = pm->mesh_size.x1min, mb = pm->mesh_size.x1max;
  const int mn = pm->mesh_indcs.nx1;
  par_for("vet_vgd_slab_geom", DevExeSpace(), 0, nmb - 1, 0, c1,
  KOKKOS_LAMBDA(const int m, const int i) {
    const int g = static_cast<int>(Kokkos::round((mbs.d_view(m).x1min - ma)
                                                 /mbs.d_view(m).dx1)) + i - is;
    f_(m,i) = str1 ? px1f(m,i) : LeftEdgeX(g, mn, ma, mb);
  });
}

}  // namespace radvet
