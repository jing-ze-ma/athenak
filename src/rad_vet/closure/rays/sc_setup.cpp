//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_setup.cpp
//! \brief curved-mesh rays: keys, arrays, halo partners, GPU IPC handles.
//!
//!  called from: rays/sc_build.cpp, rays/sc_cs_sweep.cpp, rays/sc_source.cpp,
//!    rays/sc_sph_globalband.cpp, rays/sc_sph_sweep.cpp
//!  calls into: rad_vet_init.cpp, rays/sc_cs_setup.cpp, rays/sc_directions.cpp,
//!    rays/sc_sph_globalband.cpp, rays/sc_sph_walls.cpp, rays/sc_tables.cpp

#include <math.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <numeric>
#include <string>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "bvals/bvals.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_halo.hpp"
#include "rad_vet/closure/rays/sc_loc_frame.hpp"
#include "rad_vet/closure/rays/sc_overlap.hpp"

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

namespace radvet {

namespace {

// moment errors of a direction set (rows x y z w): max |sum w - 1|, |sum w n|,
// |sum w n_i n_j - delta_ij/3|, |sum w n_i n_j n_k n_l - (dd + dd + dd)/15|
void ScMomentCheck(const std::vector<double> &d, double e[4]) {
  const int n = static_cast<int>(d.size()/4);
  double m0 = 0.0, m1[3] = {0, 0, 0}, m2[3][3] = {{0} }, m4[3][3][3][3] = {{{{0} } } };
  for (int q = 0; q < n; ++q) {
    const double *x = &d[4*q], w = d[4*q+3];
    m0 += w;
    for (int i = 0; i < 3; ++i) {
      m1[i] += w*x[i];
      for (int j = 0; j < 3; ++j) {
        m2[i][j] += w*x[i]*x[j];
        for (int k = 0; k < 3; ++k) {
          for (int l = 0; l < 3; ++l) {m4[i][j][k][l] += w*x[i]*x[j]*x[k]*x[l];}
        }
      }
    }
  }
  e[0] = std::fabs(m0 - 1.0);
  e[1] = e[2] = e[3] = 0.0;
  for (int i = 0; i < 3; ++i) {
    e[1] = std::max(e[1], std::fabs(m1[i]));
    for (int j = 0; j < 3; ++j) {
      e[2] = std::max(e[2], std::fabs(m2[i][j] - ((i == j) ? 1.0/3.0 : 0.0)));
      for (int k = 0; k < 3; ++k) {
        for (int l = 0; l < 3; ++l) {
          const double iso = ((i == j && k == l) + (i == k && j == l) +
                              (i == l && j == k))/15.0;
          e[3] = std::max(e[3], std::fabs(m4[i][j][k][l] - iso));
        }
      }
    }
  }
}

}  // namespace

// the restart file's rays' frame tag (pgen.cpp from the t2 header's bits 8, 16): -2 no
// restart read, -1 a file without the tag, 0 global directions, 1 local (lean, ray_local)
// (already inside namespace radvet: a nested radvet::radvet left pgen.cpp's extern
// radvet::g_rst_frame undefined at link)
int g_rst_frame = -2;

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScInit
//! \brief direction table, intensity array, exchange object, wall maps (from VetRayInit)

void RadiationVet::ScInit() {
  Mesh *pm = pmy_pack->pmesh;
  // nx3 = 1: axisymmetric; the phi band columns are the cell's own column with the
  // directions rotated by their phi offset (must map the set onto itself)
  if (!pm->multi_d) {ScFatal("needs a 3-D wedge or a 2-D axisymmetric mesh");}
  if (!pm->three_d && vgd_slab != 1 && impl_beam_hr) {
    ScFatal("2-D axisymmetric: no implicit_flux_beam");
  }
  if (ibc_x1max != VET_IBC_MARSHAK &&
      !(ibc_x1max == VET_IBC_REFLECT || ibc_x1max == VET_IBC_OUTFLOW) &&
      !(vgd_slab == 1 && vet_x1per)) {
    // the sweep has a vacuum top, or a mirror (ScTopMirror)
    ScFatal("outer x1 needs implicit_bc_x1max = marshak or "
            "reflect with scheme = clean");
  }
  if (vgd_slab != 1 && (ibc_x2min == VET_IBC_MARSHAK || ibc_x2max == VET_IBC_MARSHAK ||
                         ibc_x3min == VET_IBC_MARSHAK || ibc_x3max == VET_IBC_MARSHAK)) {
    // the curved sweep has no vacuum transverse face (the Cartesian slab has)
    ScFatal("implicit_bc_x2*/x3* = marshak is not wired into the vet_gd sweep");
  }
  auto &indcs = pm->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack;
  const int c1 = indcs.nx1 + 2*indcs.ng;
  if (vgd_slab == 1) {ScSlabGeom();}   // (the Cartesian mesh keeps no x1 arrays)
  auto cx1v = (vgd_slab == 1) ? vgd_sx1v : pmy_pack->pcoord->x1v;
  auto cx1f = (vgd_slab == 1) ? vgd_sx1f : pmy_pack->pcoord->xx1f;
  // cubed sphere (rays/sc_cs_sweep.cpp): wedge-only options are refused; the cs band
  // is filled by its own exact copies (compact lists, see ScCsSweep); no walls
  vgd_csg = pm->use_cubed_sphere;
  // <mesh>/layout_invariant: the sweep's (theta, phi) from the global index
  // (rays/sc_band.hpp); a uniform single-level sp mesh. The overlap foot on sp: always
  // (its table places every block by its global origin)
  vgd_lg.on = false;
  if (!vgd_csg && (pm->layout_invariant || vgd_slab != 1)) {
    vgd_lg.on = true;
    vgd_lg.x2a = pm->mesh_size.x2min;
    vgd_lg.dx2 = (pm->mesh_size.x2max - pm->mesh_size.x2min)/pm->mesh_indcs.nx2;
    vgd_lg.x3a = pm->mesh_size.x3min;
    vgd_lg.dx3 = (pm->mesh_size.x3max - pm->mesh_size.x3min)/pm->mesh_indcs.nx3;
    RV_REALLOC(vgd_lg.o, pmy_pack->nmb_thispack, 4);
    vgd_lg.oh = Kokkos::create_mirror_view(vgd_lg.o);
    for (int m = 0; m < pmy_pack->nmb_thispack; ++m) {
      const auto &ll = pm->lloc_eachmb[pmy_pack->gids + m];
      if (ll.level != pm->root_level) {
        ScFatal("layout_invariant / ray_foot = overlap: the global vet_gd geometry "
                "needs a single-level mesh");
      }
      vgd_lg.oh(m,0) = static_cast<int>(ll.lx2)*pm->mb_indcs.nx2;
      vgd_lg.oh(m,1) = static_cast<int>(ll.lx3)*pm->mb_indcs.nx3;
      vgd_lg.oh(m,2) = pm->LayF(ll.lx1);   // (a layered mesh: the row's spacing)
      vgd_lg.oh(m,3) = pm->three_d ? pm->LayF(ll.lx1) : 1;   // (2-D: x3 not coarsened)
    }
    Kokkos::deep_copy(vgd_lg.o, vgd_lg.oh);
  }
  if (vgd_csg) {
    std::string bad;
    if (!bad.empty()) {ScFatal("not available on the cubed sphere:" + bad);}
    vgd_wint = false;
    vgd_ipc_on = false;
    vgd_hx_on = false;
    // the unfused twin always uses this build's cut (as the fused twin); the previous
    // build's cut would make it decomposition-dependent
    if (global_variable::my_rank == 0 && !vgd_trk) {
      std::cout << "<rad_vet> vet_gd on the CUBED SPHERE: seam "
                << "strip + vertex triangle upwind stencil, exact per-shell band copies "
                << "(the sp halo lists / IPC / overlap keys do not apply)"
                << std::endl;
    }
  }
  // stretched theta / full sphere (rays/sc_sph_globalband.cpp): options that assume the
  // uniform index formula are refused; the compact halo falls back to the dense one
  // (same values)
  if (vgd_sth) {
    std::string bad;
    if (vgd_thmir || vgd_thvac) {bad += " vet_gd_theta_wall = mirror|vacuum;";}
    if (!bad.empty()) {
      ScFatal("not available on a stretched theta / the full sphere:" +
              bad);
    }
    // with vet_gd_band_global or the overlap foot on a stretched wedge (the raw band,
    // below) the compact halo is the keep-tested global-band exchange (ScGbHaloC, the
    // true rows); otherwise the dense halo (the slot keep test assumes uniform theta)
    if (vgd_hcomp > 0 && !vgd_gband && !(!vgd_pol && pm->three_d)) {
      if (global_variable::my_rank == 0) {
        std::cout << "<rad_vet> vet_gd: vet_gd_halo_compact = " << vgd_hcomp
                  << " -> 0 (the dense per-shell slot halo; the compact keep test is "
                  << "ported only to vet_gd_band_global; speed only)" << std::endl;
      }
      vgd_hcomp = 0;
    }
    if (vgd_hcomp > 0) {
      // the slot-path speed machinery does not apply to the global band
      vgd_hx_on = false;
    }
    vgd_ipc_on = false;
  }
  // several MeshBlocks along x1: levels swept in turn, the boundary shell handed to the
  // next (ScX1Hand); flags 1 innermost, 2 outermost
  vgd_nb1 = 1;
  for (int g = 0; g < pm->nmb_total; ++g) {
    vgd_nb1 = std::max(vgd_nb1, pm->lloc_eachmb[g].lx1 + 1);
  }
  vgd_x1nb.assign(2*nmb, -1);
  vgd_x1lv.assign(nmb, 0);
  RV_REALLOC(vgd_x1f, nmb);
  auto xf_h = Kokkos::create_mirror_view(vgd_x1f);
  for (int m = 0; m < nmb; ++m) {
    const LogicalLocation &l = pm->lloc_eachmb[pmy_pack->gids + m];
    vgd_x1lv[m] = l.lx1;
    xf_h(m) = (l.lx1 == 0 ? 1 : 0) + (l.lx1 == vgd_nb1 - 1 ? 2 : 0);
    if (l.lx1 == vgd_nb1 - 1 && ibc_x1max == VET_IBC_REFLECT &&
        (vgd_slab != 1 || vet_bc_mirror_hi)) {xf_h(m) += 4;}
    xf_h(m) += 8*l.lx1;
    for (int g = 0; g < pm->nmb_total; ++g) {
      const LogicalLocation &o = pm->lloc_eachmb[g];
      // (a layered mesh: rows of one lateral grid only; ScX1Layer across 1:2 interfaces)
      if (o.level == l.level && o.panel == l.panel && o.lx2 == l.lx2 && o.lx3 == l.lx3 &&
          std::abs(o.lx1 - l.lx1) == 1 && pm->LayF(o.lx1) == pm->LayF(l.lx1)) {
        vgd_x1nb[2*m + (o.lx1 > l.lx1 ? 1 : 0)] = g;
      }
    }
  }
  // x1 periodic (the slab): the end levels linked over the wrap (ScSweepX1,
  // ScSlabFaceX1)
  for (int m = 0; m < nmb && vgd_slab == 1 && vet_x1per && vgd_nb1 > 1; ++m) {
    const LogicalLocation &l = pm->lloc_eachmb[pmy_pack->gids + m];
    if (l.lx1 != 0 && l.lx1 != vgd_nb1 - 1) {continue;}
    for (int g = 0; g < pm->nmb_total; ++g) {
      const LogicalLocation &o = pm->lloc_eachmb[g];
      if (o.lx2 == l.lx2 && o.lx3 == l.lx3 && o.lx1 == vgd_nb1 - 1 - l.lx1) {
        vgd_x1nb[2*m + (l.lx1 == 0 ? 0 : 1)] = g;
      }
    }
  }
  Kokkos::deep_copy(vgd_x1f, xf_h);
  vgd_x1lay = false;
  RV_REALLOC(vgd_x1fi, nmb);
  auto fi_h = Kokkos::create_mirror_view(vgd_x1fi);
  for (int m = 0; m < nmb; ++m) {fi_h(m) = 0;}
  if (pm->layered) {
    if (pm->use_grid_stretch_theta) {   // (ScThetaInit's row nodes: uniform theta)
      ScFatal("a stretched theta grid on a layered mesh is not supported yet");
    }
    auto ro = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pm->play->Roles());
    for (int q = 0; q < 2*nmb; ++q) {
      vgd_x1lay = vgd_x1lay || (ro(q,0) != 0);
      if (ro(q,0) == 1) {fi_h(q/2) += 1 + (q % 2);}
    }
    if (vgd_x1lay && (indcs.nx2 % 2 != 0 || (indcs.nx3 > 1 && indcs.nx3 % 2 != 0))) {
      ScFatal("a 1:2 x1 layer interface needs even meshblock nx2 (nx3)");
    }
  }
  Kokkos::deep_copy(vgd_x1fi, fi_h);
  RV_REALLOC(vgd_x1sl, 2, nmb);
  auto sl_h = Kokkos::create_mirror_view(vgd_x1sl);
  for (int u = 0; u < 2; ++u) {
    for (int m = 0; m < nmb; ++m) {
      const int gs = vgd_x1nb[2*m + (u ? 0 : 1)];
      sl_h(u,m) = (gs >= 0 && pm->rank_eachmb[gs] == global_variable::my_rank)
                  ? gs - pmy_pack->gids : -1;
    }
  }
  Kokkos::deep_copy(vgd_x1sl, sl_h);
  RV_REALLOC(vgd_x1mo, nmb);
  auto mo_h = Kokkos::create_mirror_view(vgd_x1mo);
  for (int m = 0; m < nmb; ++m) {mo_h(m) = m;}
  std::stable_sort(mo_h.data(), mo_h.data() + nmb,
                   [&](const int a, const int b) {return vgd_x1lv[a] < vgd_x1lv[b];});
  Kokkos::deep_copy(vgd_x1mo, mo_h);
  if (vgd_nb1 > 1) {
    if (indcs.nx1 < 2) {
      ScFatal("several MeshBlocks along x1 need MeshBlock nx1 >= 2");
    }
    // the compact halo per level (ScHcPrep: the swept level's blocks, their own radii
    // and row spacing); the exact lists mark every block's reads of a shell index, so
    // they and their IPC serve each level (cs: no compact lists, so no band ring,
    // rad_vet_params_closure.cpp)
    if (vgd_csg) {vgd_hcomp = 0;}
  }
  // vgd_raw: the raw band where the exact-list band would clamp (same values where
  // nothing clamps)
  const bool raw_ok = !vgd_csg && !vgd_pol && !vgd_sth;
  vgd_raw = false;
  // (the overlap table: donors and slopes beyond the 2x2 corners)
  if (!vgd_csg && vgd_slab != 1 && VET_VGD_SHELL_PREFETCH != 1 &&
      VET_VGD_SHELL_PREFETCH != 2) {
    ScFatal("ray_foot = overlap: spherical polar only in builds with "
            "VET_VGD_SHELL_PREFETCH 1 or 2");
  }
  if (vgd_slab != 1) {vgd_xr = 3;}
  // (the poles: a donor is read at its owner; a 3-D stretched wedge: the true rows)
  vgd_raw = vgd_gband || (vgd_sth && !vgd_pol && pm->three_d) ||
            (cln_book && raw_ok && vgd_slab != 1 && pm->three_d);   // (ray_book: the
            // directions beyond a wall apart, each with its own way; ray_local: the books'
            // lists fold by its owner table vgd_own)
  // nx3 = 1: the dense halo (the compact / exact lists mark 3-D band reads)
  if (!pm->three_d) {vgd_hcomp = 0;}
  auto raw_halo = [&]() {
    if (vgd_raw || !pm->three_d) {   // the compact halo: ScGbHaloC
      vgd_hx_on = false;
      vgd_ipc_on = vgd_ipc_on && vgd_raw && pm->three_d;   // ScGbHaloC's own IPC
    }
  };
  raw_halo();
  // the mirror-paired phi walls (wall_sym) and the theta seam from both sides
  // (theta_seam_sym), on with the wall interpolation, do nothing without a phi wall or a
  // periodic theta seam
  const bool sp3 = !vgd_csg && !vgd_pol && pm->three_d;
  vgd_wsym = vgd_wsym && sp3 &&
             pm->mesh_size.x3max - pm->mesh_size.x3min < 2.0*M_PI - 1.0e-12;
  vgd_wst = vgd_wst && sp3 &&
            pm->mesh_bcs[BoundaryFace::inner_x2] == BoundaryFlag::periodic;
  // (the seam's ghost geometry is the mesh's, not the rays': kept below where a local
  // frame turns the seam's face-sum averaging off.  ray_jiang_lean without it: the ghost
  // rows' own centroid, volume and faces beside a copy of the other wall's cells, the
  // seam rows' E first order in dt, order_thin_shell's flux 0.8)
  vgd_wsg = vgd_wst;
  // ray_book off a Cartesian slab: only ray_book_local's books (the global spherical books
  // were removed)
  if (cln_book && vgd_slab != 1 && !(vgd_loc && vgd_bkloc)) {
    ScFatal("ray_book on a curved mesh needs ray_local and ray_book_local");
  }
  // ray_local: local-frame directions need no wall maps at periodic seams (identity,
  // ScTables), so no wall interpolation or pairing; every band value of all directions
  // (the exact / compact lists mark today's reads only): the dense per-shell halo
  if (vgd_loc) {
    std::string bad;
    // (the cubed sphere: each cell's (e_r, e_a, e_b), rays/sc_loc_cs.cpp; a Cartesian
    // mesh never sets vgd_loc: its frame is the global one, vgd_locf = 3)
    vgd_locf = vgd_csg ? 2 : 1;
    if (vgd_slab == 1 || (!vgd_csg && (vgd_sth || vgd_pol || vgd_gband))) {
      bad += " spherical polar with uniform theta, no poles, or the cubed sphere;";
    }
    if (!vgd_csg && (vgd_thmir || vgd_thvac)) {bad += " periodic theta walls;";}
    // (the sp levers of rays/sc_loc_sweep.cpp; the cubed sphere has its own kernel)
    if (vgd_loc_glob && (!vgd_csg || vgd_loc_mu != 0)) {
      bad += " ray_local_frame = global on the cubed sphere, ray_local_mu 0;";
    }
    if (vgd_csg && vgd_loc_tab) {bad += " no ray_local_table on the cubed sphere;";}
    if (ScRotOn()) {bad += " a fixed set (no vet_gd_rotate_dt);";}
    if (ibc_x1min == VET_IBC_REFLECT || ibc_x1max == VET_IBC_REFLECT) {
      bad += " no reflecting x1 face;";
    }
    // (layer_f: a level's x1 ghost shell across a 2:1 interface through ScX1Layer, a
    // finer level its coarse cell's light, a coarser the mean of its 2 x 2 children, in
    // each cell's own frame; no x1 factor, layer_f1)
    if (vgd_csg && pm->layered) {bad += " no layer_f on the cubed sphere;";}
    if (pm->layered && pm->lay_f1.size() > 0 &&
        *std::max_element(pm->lay_f1.begin(), pm->lay_f1.end()) > 1) {
      bad += " no layer_f1;";
    }
    for (int f = BoundaryFace::inner_x2; f <= BoundaryFace::outer_x3 && !vgd_csg; ++f) {
      if (pm->mesh_bcs[f] != BoundaryFlag::periodic) {bad += " periodic theta, phi;"; break;}
    }
    if (!bad.empty()) {ScFatal("ray_local needs" + bad);}
    vgd_wint = vgd_wsym = vgd_wst = false;
    vgd_wfx = false;
    vgd_hcomp = 0;
    vgd_hx_on = false;
    vgd_ipc_on = false;
    // (ray_local_ring: the band ring, its own lend / save protocol, ScSweepLoc and
    // ScBkLocPasses; else the dense per-shell band)
    vgd_ring_par = vgd_loc_ring;
    // (ray_book: the raw band stays, its owner table vgd_own names the cells the books'
    // lists fold, ScBkLists; without it the lists read an empty table)
    if (!cln_book) {vgd_raw = false;}
  }
  // ray_jiang_lean (rays/sc_jlx.hpp): ray_local's 126 local-frame directions on today's
  // sweep (ScSweepSp); the closure's local branches (vgd_locf = 1, not vgd_loc: the
  // dispatch stays ScSweepSp); identity seam maps (ScTables), so no wall interpolation or
  // pairing; the compact / exact halo with the angular term's indices marked
  if (vgd_jlx) {
    std::string bad;
    // the full sphere (vgd_pol): the global band (vgd_gband: polar x2 faces, 2 pi in phi),
    // its raw band read at the owner; the rows beyond a pole carry the pole's index map
    // (ScTabCompute: e_theta, e_phi flip, (mu, mu_t, mu_p) -> (mu, -mu_t, -mu_p)).  A
    // stretched theta (vgd_sth): the theta node table vgd_thn (rows, cell trig, feet,
    // marks, wall maps) and the raw band, as today's rays
    const bool pol = vgd_pol && vgd_gband;
    if (vgd_slab == 1 || (!vgd_csg && ((vgd_pol && !pol) || (vgd_gband && !vgd_pol)))) {
      bad += " spherical polar: a periodic theta wedge (uniform or stretched theta) or "
             "the full sphere (polar x2 faces, 2 pi in phi);";
    }
    if (vgd_csg) {
      // (a layered row's 2:1 hand-over: ScX1Hand through ScX1Layer, as sp: a finer row's
      // x1 ghost cell takes its coarse cell's light, a coarser one the mean of its 2 x 2
      // children, index by index in each cell's own panel frame; _wrap: sp's periodic
      // theta wedge)
      if (vgd_jlx_mu & 8192) {vgd_jlx_mu &= ~(256 | 8192);}   // (the default: off here)
      if (vgd_jlx_mu & 256) {bad += " no ray_jiang_lean_wrap on the cubed sphere;";}
    }
    if (vgd_thmir || vgd_thvac) {bad += " periodic theta walls;";}
    if (ScRotOn()) {bad += " a fixed set (no vet_gd_rotate_dt);";}
    if (ibc_x1min == VET_IBC_REFLECT || ibc_x1max == VET_IBC_REFLECT) {
      bad += " no reflecting x1 face;";
    }
    if (cln_book) {bad += " no ray_book;";}
    for (int f = BoundaryFace::inner_x2; f <= BoundaryFace::outer_x3 && !vgd_csg; ++f) {
      const bool px2 = pol && f <= BoundaryFace::outer_x2 &&
                       pm->mesh_bcs[f] == BoundaryFlag::polar;
      if (pm->mesh_bcs[f] != BoundaryFlag::periodic && !px2) {
        bad += " periodic theta, phi;";
        break;
      }
    }
    if ((vgd_jlx_mu & 4096) && !pm->three_d) {bad += " 3-D;";}
    if (!bad.empty() && (vgd_jlx_mu & 4096)) {
      // (the default: today's rays here, as ray_jiang_lean = false)
      std::cout << "<rad_vet> ray_jiang_lean (default) off: it needs" << bad << std::endl;
      vgd_jlx = false;
      vgd_jlx_mu &= ~4096;   // (as named false)
    } else if (!bad.empty()) {
      ScFatal("ray_jiang_lean needs" + bad);
    }
  }
  // a restart file's old light I^n of the other frame would be read as this one's (the
  // sets have the same number of directions, no exact conversion): stop.  A file without
  // the tag (an older code) does not say which it holds: read only with the global
  // directions, which every such production file has; ray_rst_light = drop: not read
  const int nold = RstCssc() ? t2_ntd : t2_nfv;   // (its channels; the cs file's cln_fh)
  if (radvet::g_rst_frame != -2 && nold > 0) {
    // (a Cartesian mesh: the frame is one, but their set of 126 is not its other sets;
    // files before 12-23 do not tell them apart)
    const bool slb = (vgd_slab == 1), loc = vgd_jlx || vgd_loc || (slb && vgd_locset);
    const int rf = radvet::g_rst_frame, ff = !slb ? rf : ((rf >= 2) ? rf - 2 : -1);
    if (loc != (ff == 1)) {
      const std::string own = loc ? "local directions (ray_jiang_lean)" :
                                    "global directions (ray_jiang_lean = false)";
      const std::string has = (ff < 0) ? "does not say which directions its old light "
                                         "belongs to (written by an older code)" :
                              std::string("holds old light of ") +
                              (ff ? "local" : "global") + " directions";
      if (!vgd_rstdrop) {
        ScFatal("restart: the file " + has + "; this run's rays have " + own + ". Name "
                "rad_vet/ray_rst_light = drop to start the rays without the file's old "
                "light, or rad_vet/ray_jiang_lean = " + (loc ? "false" : "true") +
                " to go on with rays of the other directions");
      }
      vgd_tdrh = HostArray5D<Real>();   // (HrTdInit: a file without I^n)
      (RstCssc() ? t2_ntd : t2_nfv) = 0;
      if (global_variable::my_rank == 0) {
        std::cout << "<rad_vet> NOTE ray_rst_light = drop: the file " << has
                  << "; not read" << std::endl;
      }
    }
  }
  if (vgd_jlx) {
    // (the cubed sphere: each cell's panel frame, read as ray_local's closure reads it,
    // vgd_locf = 2, vgd_lcp; its sweep ScCsSweep's lean instantiation)
    vgd_locf = vgd_csg ? 2 : 1;
    // (the cubed sphere: its compact lists mark the rings lean's reads touch, ScCsCompact;
    // the band ring as today's)
    // (its own set, ScBuildSet: the deck's product / geodesic set keys not read, as the
    // slab's ray_local set; their wall-map checks below do not apply)
    vgd_gl_nmu = 0;
    vgd_ls = 0;
    vgd_wint = vgd_wsym = vgd_wst = false;
    vgd_wfx = false;
    // (today's compact + exact halo: the keep is the local mu's branch, the exact marks
    // list every index the angular term reads, rays/sc_jlx_halo.hpp; IPC not ported)
    vgd_ipc_on = false;
    // (the full sphere, a stretched theta: the global band's / the true rows' raw reads,
    // as today's rays)
    vgd_raw = (vgd_pol && vgd_gband) || (vgd_sth && !vgd_pol && pm->three_d);
  }
  // the direction set: any table of unit vectors + weights with sum w = 1,
  // sum w nn = I/3
  if (vgd_gl_nmu > 0 && vgd_slab != 1 && !vgd_jlx) {   // (lean: its own set)
    // product set: the azimuth step must divide the phi period (exact walls);
    // nphi >= 4 on the cubed sphere
    const double per = pm->mesh_size.x3max - pm->mesh_size.x3min;
    const double m = per*vgd_gl_nphi/(2.0*M_PI);
    if (vgd_gl_nphi < 4 ||
        (!vgd_csg && !vgd_wsym && std::fabs(m - std::round(m)) > 1.0e-9)) {
      ScFatal("vet_gd_gl_nphi must be >= 4 with 2 pi/nphi dividing the phi period of "
              "the wedge (exact wall maps), or vet_gd_wall_interp = true");
    }
  }
  if (vgd_slab == 1) {
    // Cartesian slab: the vet_sc set (mu1, mu2, mu3, w), x1 in the role of r
    auto ah = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vet_ang);
    vgd_base.resize(4*vet_nray);
    for (int q = 0; q < 4*vet_nray; ++q) {vgd_base[q] = ah(q/4, q%4);}
  } else {
    ScBuildSet(vgd_base);
  }
  // the set's image under (x, y, z) -> (c x - t s y, s x + t c y, tz z): a turn about z
  // (t = 1), a meridian mirror (t = -1) or the equatorial mirror (tz = -1); -1 where
  // the image is not in the set
  const size_t nb = vgd_base.size()/4;
  auto img = [&](const double c, const double s, const double t, const double tz) {
    std::vector<int> p(nb, -1);
    for (size_t q = 0; q < nb; ++q) {
      const double *u = &vgd_base[4*q];
      const double mx = c*u[0] - t*s*u[1], my = s*u[0] + t*c*u[1];
      for (size_t r = 0; r < nb && p[q] < 0; ++r) {
        const double *v = &vgd_base[4*r];
        if (mx*v[0] + my*v[1] + tz*u[2]*v[2] > 1.0 - 1.0e-12 &&
            std::fabs(v[3] - u[3]) <= 1.0e-12*u[3]) {p[q] = static_cast<int>(r);}
      }
    }
    return p;
  };
  auto dev = [&](const std::vector<int> &p, const char *nm) {
    if (*std::min_element(p.begin(), p.end()) < 0) {
      ScFatal(std::string(nm) + ": the set is not mirror-symmetric about the wedge "
              "mid-plane");
    }
    DvceArray1D<int> v(std::string(nm), nb);
    auto h = Kokkos::create_mirror_view(v);
    for (size_t q = 0; q < nb; ++q) {h(q) = p[q];}
    Kokkos::deep_copy(v, h);
    return v;
  };
  if (vgd_wsym && ScRotOn()) {
    // a set turning about z on a wedge of whole azimuthal periods: the turn by the period
    // W maps every turned set onto itself (the two turns commute), so its phi wall maps
    // are exact and there is nothing to symmetrise
    const double w = pm->mesh_size.x3max - pm->mesh_size.x3min;
    const std::vector<int> pw = img(std::cos(w), std::sin(w), 1.0, 1.0);
    if (vgd_rot3 || *std::min_element(pw.begin(), pw.end()) < 0) {
      ScFatal("a rotating set on a phi wedge needs a turn about z and a wedge of whole "
              "azimuthal periods of the set (exact phi wall maps)");
    }
    if (global_variable::my_rank == 0) {
      std::cout << "<rad_vet> vet_gd_wall_sym: the turning set's phi wall maps are exact "
                << "(no pairing)" << std::endl;
    }
    vgd_wsym = false;
  }
  if (!pm->three_d && vgd_lg.on && vgd_slab != 1) {
    // the overlap foot, nx3 = 1 (axisymmetric): the rays see a 3-D wedge of columns of
    // q turns of the set's azimuthal symmetry 2 pi/nr (q: as wide as the narrowest row
    // at least), centred on the cell; every band column is the cell turned (exact phi
    // wall maps, ScTabCompute), so the table and the stencils are the 3-D wedge's
    int nr = static_cast<int>(nb);
    auto turn = [&](const int r) {
      const std::vector<int> p = img(std::cos(2.0*M_PI/r), std::sin(2.0*M_PI/r), 1.0,
                                     1.0);
      return *std::min_element(p.begin(), p.end()) >= 0;
    };
    while (nr > 1 && !turn(nr)) {--nr;}
    if (nr < 2 || (vgd_rot3 && ScRotOn())) {
      ScFatal("ray_foot = overlap with nx3 = 1: the direction set needs an azimuthal "
              "symmetry (turns about z that map it onto itself, also when it rotates)");
    }
    double dth = 1.0e300;
    for (int j = 0; j < pm->mesh_indcs.nx2; ++j) {
      dth = std::min(dth, ScThetaFace(pm, j + 1) - ScThetaFace(pm, j));
    }
    const double sm = std::min(std::sin(ScThetaFace(pm, 0)),
                               std::sin(ScThetaFace(pm, pm->mesh_indcs.nx2)));
    const int q = std::max(1, static_cast<int>(std::ceil(dth*nr/(2.0*M_PI*sm) - 1.0e-9)));
    vgd_lg.dx3 = 2.0*M_PI*q/nr;
    vgd_lg.x3a = 0.5*(pm->mesh_size.x3min + pm->mesh_size.x3max) - 0.5*vgd_lg.dx3;
    if (global_variable::my_rank == 0) {
      std::cout << "<rad_vet> ray_foot = overlap, nx3 = 1: the rays' phi columns "
                << vgd_lg.dx3*180.0/M_PI << " deg (" << q << " of the set's " << nr
                << " turns), centred on the cell" << std::endl;
    }
  }
  if (vgd_wsym) {
    // vet_gd_wall_sym: turn the set about z by the least angle that puts one of its
    // mirror planes (GL k pi/nphi, the octahedral sets k pi/4) on the wedge mid-plane
    const double pc = 0.5*(pm->mesh_size.x3min + pm->mesh_size.x3max);
    const double pp = (vgd_gl_nmu > 0) ? M_PI/vgd_gl_nphi : 0.25*M_PI;
    const double da = pc - pp*std::round(pc/pp);
    const double ca = std::cos(da), sa = std::sin(da);
    if (std::fabs(da) > 1.0e-12) {
      for (size_t q = 0; q < nb; ++q) {
        const double x = vgd_base[4*q], y = vgd_base[4*q+1];
        vgd_base[4*q] = ca*x - sa*y;
        vgd_base[4*q+1] = sa*x + ca*y;
      }
    }
    vgd_mir = dev(img(std::cos(2.0*pc), std::sin(2.0*pc), -1.0, 1.0), "vet_gd_wall_sym");
    // inexact phi wall map (the turn by the period is not a set map): the seam faces in
    // both frames (RayFaceSums)
    vgd_wsw = pm->mesh_size.x3max - pm->mesh_size.x3min;
    const std::vector<int> pw = img(std::cos(vgd_wsw), std::sin(vgd_wsw), 1.0, 1.0);
    vgd_wsx = *std::min_element(pw.begin(), pw.end()) < 0;
  }
  if (vgd_wst) {
    // vet_gd_theta_seam_sym: the theta seam faces in both frames, with the equatorial
    // mirror (a theta wedge centred on the equator).  A turn about z keeps the set's
    // equatorial mirror (the permutation of every turned set); a 3-D one does not
    if ((ScRotOn() && vgd_rot3) ||
        std::fabs(pm->mesh_size.x2min + pm->mesh_size.x2max - M_PI) > 1.0e-12) {
      ScFatal("vet_gd_theta_seam_sym: a theta-periodic wedge needs to be centred on the "
              "equator, with no 3-D set rotation");
    }
    vgd_mirz = dev(img(1.0, 0.0, 1.0, -1.0), "vet_gd_theta_seam_sym");
  }
  // the moments of the set, as built and after a fixed random 3-D rotation: Sum w = 1,
  // Sum w n = 0, Sum w nn = I/3 to 1e-12 (USER rule; every rank alike, fatal)
  {
    double e[4], er[4];
    ScMomentCheck(vgd_base, e);
    const double ax[3] = {0.3713906763541037, -0.5570860145311556, 0.7427813527082074};
    const double an = 0.987654321, ca = std::cos(an), sa = std::sin(an);
    std::vector<double> rb(vgd_base);
    for (size_t q = 0; q < rb.size()/4; ++q) {   // Rodrigues
      const double *x = &vgd_base[4*q];
      const double kx = ax[1]*x[2] - ax[2]*x[1], ky = ax[2]*x[0] - ax[0]*x[2],
                   kz = ax[0]*x[1] - ax[1]*x[0];
      const double kd = ax[0]*x[0] + ax[1]*x[1] + ax[2]*x[2];
      rb[4*q] = x[0]*ca + kx*sa + ax[0]*kd*(1.0 - ca);
      rb[4*q+1] = x[1]*ca + ky*sa + ax[1]*kd*(1.0 - ca);
      rb[4*q+2] = x[2]*ca + kz*sa + ax[2]*kd*(1.0 - ca);
    }
    ScMomentCheck(rb, er);
    if (global_variable::my_rank == 0) {
      std::cout << "<rad_vet> vet_gd direction set: " << vgd_base.size()/4
                << " directions; moment errors |sum w - 1| " << e[0] << ", |sum w n| "
                << e[1]
                << ", |sum w nn - I/3| " << e[2] << " (rotated " << er[2]
                << "), 4th-moment anisotropy " << e[3] << " (rotated " << er[3] << ")"
                << std::endl;
    }
    if (!(std::max({e[0], e[1], e[2], er[1], er[2]}) <= 1.0e-12)) {
      ScFatal("the direction set's moments are not sum w = 1, sum w n = 0, sum w nn = "
              "I/3 (to 1e-12): choose another set");
    }
  }
  vgd_n = static_cast<int>(vgd_base.size()/4);
  // the set's z-rotation period: product 2 pi/nphi, geodesic pi, HEALPix / LQ_N pi/2
  vgd_zper = (vgd_gl_nmu > 0) ? 2.0*M_PI/vgd_gl_nphi : ((vgd_ls < 0) ? M_PI : 0.5*M_PI);
  // (ray_jiang_lean: local-frame components, a phi turn is the identity)
  if (!pm->three_d && vgd_slab != 1 && !vgd_jlx) {
    const double per = pm->mesh_size.x3max - pm->mesh_size.x3min;
    const double c = std::cos(per), s = std::sin(per);
    for (int q = 0; q < vgd_n; ++q) {
      const double *u = &vgd_base[4*q];
      double bd = -2.0;
      for (int r = 0; r < vgd_n; ++r) {
        const double *v = &vgd_base[4*r];
        bd = std::max(bd, (c*u[0] - s*u[1])*v[0] + (s*u[0] + c*u[1])*v[1] + u[2]*v[2]);
      }
      if (bd < 1.0 - 1.0e-12) {
        ScFatal("2-D axisymmetric: the phi extent of the mesh must rotate the direction "
                "set onto itself (e.g. 2 pi/vet_gd_gl_nphi, pi/2 for HEALPix)");
      }
    }
  }
  if (vgd_n > VET_VGD_NMAX) {ScFatal("too many directions");}
  const int n = vgd_n;
  RV_REALLOC(vgd_dir, n, 4);
  // (one shell's n intensities, or the 6 face-sum columns of RayFaceSums: 4 sums, the
  // volume below and the volume of the column's levels)
  // (also the slab's 12 face-sum slots, ScSlabFaceX1)
  // ray_trk: the lines hold their own light, sources and walls (rays/sc_trk.cpp), so none
  // of the sweep's x1 buffers, lateral band, direction maps and halo lists is made
  const int nx1b = vgd_trk ? 0 : std::max(n, 12)*indcs.nx3*indcs.nx2;
  RV_REALLOC(vgd_x1b, nmb, nx1b);
  RV_REALLOC(vgd_x1r, nmb, nx1b);
  // lateral band: the deepest reach of an upwind point in cells over every shell (cell
  // sizes r dtheta, r sin(theta) dphi); on the cubed sphere ScCsInit
  if (vgd_csg && !vgd_trk) {
    ScCsInit();
    // (ray_local, ray_jiang_lean: the band positions' frames)
    if (vgd_loc || vgd_jlx) {ScLocCsInit();}
  } else if (vgd_trk) {
    vgd_w = 0;
    for (auto *v : {&vgd_wsh, &vgd_wsi, &vgd_wso}) {v->assign(c1, 0);}
    vgd_wlv.assign(vgd_nb1, 0);
  } else {
    auto x1v_h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), cx1v);
    auto &mbs = pmy_pack->pmb->mb_size;
    // the narrowest lateral cells (layout independent): block 0's; a layered mesh's
    // finest rows, factor 1 (LayerSetup), whichever row a rank's first block is in
    auto dx2n = [&]() {return pm->layered ? pm->mesh_size.dx2 : vgd_lg.Dx2H(mbs, 0);};
    auto dx3n = [&]() {return pm->layered ? pm->mesh_size.dx3 : vgd_lg.Dx3H(mbs, 0);};
    const double t0 = pm->mesh_size.x2min, t1 = pm->mesh_size.x2max;
    const double smin = std::min(std::sin(t0), std::sin(t1));
    // stretched theta / full sphere: the narrowest row and the band latitude limit
    // (ScThetaDmin)
    const double dmin = vgd_sth ? ScThetaDmin() : std::min(dx2n(), smin*dx3n());
    // shell s is read (a) by s-1 inward, chord <= sqrt(r_s^2 - r_{s-1}^2), (b) by s+1
    // outward, chord <= sqrt(r_{s+1}^2 - r_s^2), (c) by s itself (turn / inner face),
    // chord <= 2 sqrt(r_s^2 - r_lo^2); angular offset <= chord / r_lo; + 2 cells
    auto x1f_h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), cx1f);
    // Cartesian slab: lateral cells per unit x1 chord, max over the set (constant feet)
    const bool slb = (vgd_slab == 1);
    double tsl = 0.0;
    // (a set turning about x1: the bound of every turn, |n_perp| over the finer side)
    const bool srot = slb && vsc_rot && ScRotOn();
    const double dxm = std::min(dx2n(), pm->three_d ? dx3n() : 1.0e300);
    // (a turning vet_ring changes n_1: both ends of its turn range, VetRotBeta, where
    // the rays come closest to the x1 layers)
    const bool rring = srot && vet_ring_n > 0;
    for (int e = 0; e < (rring ? 2 : 1); ++e) {
      std::vector<double> sb(vgd_base);
      if (rring) {
        VetRotSet(((e == 0) ? -0.4 : 0.4)*2.0*M_PI/vet_ring_n);
        auto ah = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vet_ang);
        for (int q = 0; q < 4*vet_nray; ++q) {sb[q] = ah(q/4, q%4);}
      }
      for (size_t q = 0; slb && q < sb.size()/4; ++q) {
        const double *u = &sb[4*q];
        const double t = (srot && !rring) ? std::sqrt(u[1]*u[1] + u[2]*u[2])/dxm
                         : std::max(std::fabs(u[1])/dx2n(), pm->three_d ?
                                    std::fabs(u[2])/dx3n() : 0.0);
        tsl = std::max(tsl, t/std::fabs(u[0]));
      }
    }
    if (rring) {VetRotSet(vsc_beta);}
    // (the shells below the cut's bound are never swept: no band, no tables; a level's
    // first one above it)
    auto lo1 = [&](const int lv) {
      return indcs.is + std::max(cln_rcut_lo - lv*indcs.nx1, 0);
    };
    // the overlap foot: a shell also reads the table of the lattice's next ratio
    double hs = 0.0;
    if (!slb && vgd_nb1 == 1) {   // (else every shell: full band)
      std::vector<double> r1;
      for (int l = lo1(0); l <= indcs.ie; ++l) {r1.push_back(x1v_h(0,l));}
      hs = ScOverlap().Lattice(r1, indcs.nx1, dx2n(), {1});
    }
    // pass 1: the raw band, where pass 0's exact lists would clamp
    for (int pass = 0; pass < 2; ++pass) {
      int nmax = vgd_raw ? std::numeric_limits<int>::max()
                         : (pm->three_d ? std::min(indcs.nx2, indcs.nx3) : indcs.nx2);
      // vet_gd_band_global: the band is filled from any block, so its depth is capped
      // by the sphere (half a ring in phi, pole-to-pole in theta): layout independent
      if (vgd_gband) {
        if (!vgd_pol) {
          ScFatal("vet_gd_band_global needs the full sphere (mesh/use_polar_boundary)");
        }
        nmax = std::min(pm->mesh_indcs.nx3/2, pm->mesh_indcs.nx2);
      }
      vgd_wsh.assign(indcs.nx1 + 2*indcs.ng, 0);
      vgd_wsi.assign(indcs.nx1 + 2*indcs.ng, 0);
      vgd_wso.assign(indcs.nx1 + 2*indcs.ng, 0);
      vgd_wlv.assign(vgd_nb1, 0);
      int wneed = 0;
      for (int m = 0; m < ((vgd_nb1 > 1) ? nmb : 1); ++m) {
        // shells next to another level: radii from the x1 ghosts
        const bool lo = (xf_h(m) & 1), hi = (xf_h(m) & 2);
        for (int l = lo1(vgd_x1lv[m]); l <= indcs.ie; ++l) {
          const double r = x1v_h(m,l);
          const double rlo = ((l > indcs.is || !lo) ? x1v_h(m,l-1) : x1f_h(m,l)) - hs*r;
          const bool up = (l < indcs.ie || !hi);
          // inward-pass halo of shell s serves (a) and (c), the outward-pass halo (b);
          // slab: the x1 chords to the shells below and above
          const double ain = slb ? (r - rlo)
                                 : 2.0*std::sqrt(std::max(r*r - rlo*rlo, 0.0));
          const double rup = up ? x1v_h(m,l+1) : r, rd = r - hs*rup;
          const double aout = !up ? 0.0 : slb ? (rup - r) : std::sqrt(rup*rup - rd*rd);
          // (a wedge's foot can lie beyond its theta walls, where the rows are narrower in
          // phi: a chord's angular reach psi = a/rlo moves the longitude by up to
          // asin(sin psi / sin tp), tp the wedge's distance to the nearer pole, and by up
          // to pi where psi >= tp (over the pole).  Taken where it exceeds the reach
          // above by more than its 2 + vgd_xr cells' margin: geo_wall_sp at N = 24, 32,
          // 48 near the inner wall; the production decks' bands are unchanged)
          const bool wpl = !slb && !vgd_sth && !vgd_pol && pm->three_d;
          const double tp = std::min(t0, M_PI - t1);
          auto cells = [&](const double a) {
            const int c0 = static_cast<int>(std::ceil(slb ? a*tsl : a/(rlo*dmin))) +
                           cln_bandmg + vgd_xr;
            if (!wpl || !(tp > 0.0)) {return c0;}
            const double psi = a/rlo;
            const double dph = (psi >= tp) ? M_PI
                               : std::asin(std::min(1.0, std::sin(psi)/std::sin(tp)));
            const int c1 = static_cast<int>(std::ceil(std::max(psi/dx2n(), dph/dx3n()))) + 1;
            return std::max(c0, c1);
          };
          const int wl = cells(std::max(ain, aout));
          wneed = std::max(wneed, wl);
          // (several MeshBlocks along x1: shell l's depth over every block, all ranks)
          vgd_wsh[l] = std::max(vgd_wsh[l], std::min(wl, nmax));
          if (vgd_nb1 > 1) {
            vgd_wlv[vgd_x1lv[m]] = std::max(vgd_wlv[vgd_x1lv[m]], std::min(wl, nmax));
          }
          vgd_wsi[l] = std::max(vgd_wsi[l], std::min(cells(ain), nmax));
          vgd_wso[l] = std::max(vgd_wso[l], std::min(cells(aout), nmax));
        }
      }
  #if MPI_PARALLEL_ENABLED
      if (vgd_nb1 > 1) {
        MPI_Allreduce(MPI_IN_PLACE, &wneed, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        for (auto *v : {&vgd_wsh, &vgd_wsi, &vgd_wso, &vgd_wlv}) {
          MPI_Allreduce(MPI_IN_PLACE, v->data(), static_cast<int>(v->size()), MPI_INT,
                        MPI_MAX, MPI_COMM_WORLD);
        }
      }
  #endif
      if (vgd_gband) {wneed = nmax;}   // (at a pole: donors all around)
      vgd_w = std::min(wneed, nmax);
      if (pass == 0 && raw_ok && wneed > nmax) {
        vgd_raw = true;
        raw_halo();
        if (global_variable::my_rank == 0) {
          std::cout << "<rad_vet> vet_gd: the exact-list band needs "
                    << wneed << " cells, MeshBlocks of " << indcs.nx2 << " x "
                    << indcs.nx3 << " (theta x phi) hold " << nmax << ": the raw "
                    << "global band (no clamped reads)" << std::endl;
        }
        continue;
      }
      // several MeshBlocks along x1, x1 periodic slab (the exit shells' bands are read
      // by the next pass), a table's reads near the poles: every shell at the full band,
      // the x1 ghosts too
      if (vgd_nb1 > 1 || (slb && vet_x1per) || vgd_gband) {
        vgd_wsh.assign(c1, vgd_w);
        vgd_wsi = vgd_wsh;
        vgd_wso = vgd_wsh;
      }
      vgd_capped = (vgd_w < wneed);
      if (global_variable::my_rank == 0) {
        std::cout << "<rad_vet> vet_gd: exact per-shell lateral halo, band " << vgd_w
                  << " cells (needed " << wneed << "), per-shell depth mean "
                  << std::accumulate(vgd_wsh.begin(), vgd_wsh.end(), 0.0)/indcs.nx1
                  << (vgd_capped ? ": MeshBlocks too small, the deepest near-tangent "
                                   "reads are clamped (counted)" : "") << std::endl;
      }
      break;
    }
  }
  const int c2w = indcs.nx2 + 2*vgd_w, c3w = indcs.nx3 + 2*vgd_w;
  if (vgd_sth) {ScThetaInit();}   // rays/sc_sph_globalband.cpp
  // (+ beta; a shape: MemArenaTail allocates it)
  if (!vgd_trk) {
    vgd_cs = DvceArray5D<Real>(static_cast<Real *>(nullptr), nmb, vray_cs.extent_int(1),
                               c3w, c2w, c1);
    RV_REALLOC(vgd_wall, nmb, c3w, c2w);
    if (n > INT16_MAX) {ScFatal("vet_gd: more than 32767 directions (int16_t maps)");}
    RV_REALLOC(vgd_map, nmb, c3w, c2w, n);
  }
  if (vgd_csg && !vgd_trk) {
    RV_REALLOC(vgd_mr, nmb, c3w, c2w, n);
  } else if (!vgd_trk) {   // (sph: ScMrTab)
    RV_REALLOC(vgd_mrt.c, nmb, c3w, c2w, n);
    RV_REALLOC(vgd_mrt.a, nmb, indcs.nx3, indcs.nx2, n);
    vgd_mrt.w = vgd_w;
  }
  if (!vgd_csg && !vgd_trk) {ScHaloInit();}   // cs lists made by ScCsInit
  if ((vgd_gband || vgd_raw) && !vgd_trk) {ScGlobalBandInit();}   // sph2.inc: after the slots
  if (vgd_thmir) {
    // vet_gd_theta_wall = mirror: the theta neighbour across a wall is the block itself
    // (one MeshBlock in theta): corner slots are phi-edge slots
    if (vgd_csg) {
      ScFatal("vet_gd_theta_wall = mirror: no theta walls on the cubed sphere");
    }
    if (vgd_nb2 != 1) {
      ScFatal("vet_gd_theta_wall = mirror needs ONE MeshBlock along x2 (theta)");
    }
    if (pm->mesh_bcs[BoundaryFace::inner_x2] == BoundaryFlag::periodic) {
      ScFatal("vet_gd_theta_wall = mirror on a theta-periodic mesh (a theta seam: "
              "vet_gd_theta_wall = periodic)");
    }
    if (vgd_ipc_on) {ScFatal("vet_gd_theta_wall = mirror: vet_gd_halo_ipc not ported");}
  }
  if (vgd_thvac) {
    // vet_gd_theta_wall = vacuum: only the theta ghosts beyond a physical wall change
    // (ScTabCompute flag 3); any MeshBlock count in theta
    if (vgd_csg) {ScFatal("vet_gd_theta_wall = vacuum: not on the cubed sphere");}
    if (vgd_ipc_on) {ScFatal("vet_gd_theta_wall = vacuum: vet_gd_halo_ipc not ported");}
  }
  // vet_gd_halo_exact marks the reads in the shell-list sweep
  if (vgd_hx_on && (vgd_trk || !vgd_hmpi || vgd_hcomp <= 0)) {
    vgd_hx_on = false;         // does not apply (or nothing to exchange)
  }
#if MPI_PARALLEL_ENABLED
  // (the lists and their IPC are built collectively: on every rank or none; several
  // levels can leave a rank without remote partners)
  if (vgd_nb1 > 1) {
    int on = vgd_hx_on ? 1 : 0;
    MPI_Allreduce(MPI_IN_PLACE, &on, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    vgd_hx_on = (on == 1);
  }
#endif
  if (vgd_trk) {
    vgd_ring = false;
  } else {
    // vet_gd_band_ring: only where every band value the sweep reads comes from this
    // sweep's exact-list (cs: compact; vgd_raw: own) exchange and some block has a
    // remote side; without the cs compact lists the rays keep the ragged band
    // (ray_local: the dense band is its own, every direction: ScCsSweepLoc)
    if (vgd_csg && vgd_hcomp == 0 && vgd_nb1 == 1 && !vgd_loc && !vgd_jlx) {
      ScFatal("vet_gd_halo_compact = 0 on the cubed sphere with the clean sc rays (no "
              "compact lists, no band ring: the full band); name vet_gd_halo_compact "
              "= 2");
    }
    // (ray_local: each pass's halo sends every band value of its shell that the pass reads,
    // what the outward pass reads of the inward band is saved by ScLocRingMarks)
    const bool hxok = vgd_loc ? true
                    : vgd_raw ? vgd_hmpi
                    : vgd_csg ? (vgd_cscomp && vgd_hmpi)
                              : (vgd_hx_on && vgd_hmpi && (vgd_hcomp > 0));
    bool anyside = false;
    auto hl_h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_hloc);
    for (size_t q = 0; q < hl_h.extent(0); ++q) {anyside = anyside || (hl_h(q) < 0);}
    // (several levels: sp)
    vgd_ring = vgd_ring_par && hxok && anyside && (vgd_nb1 == 1 || !vgd_csg);
  }
  // ray_fvc (cart, sp, cs alike): the walk replaces the sweep (ScSweep) and reads a
  // lateral neighbour at its owner's interior (on-rank: the pass's nbc) or from its own
  // halo records (remote); RayFaceSums's ghost layers come from interiors too (gl). No
  // reader of vgd_i's lateral band is left, so the band holds no cells: interior slabs
  // only (t9l62 NR=4: 63.65 -> 17.1 GB on rank 0; the band was 3.7x the interior on
  // 128 x 128 blocks with a 60-cell band). vgd_w stays the index offset; the TD restore's
  // exchanges (HrTdLoad) then have depth 0; any read left counts out-of-slab (ledger)
  if (vgd_fvc) {
    std::fill(vgd_wsh.begin(), vgd_wsh.end(), 0);
    std::fill(vgd_wsi.begin(), vgd_wsi.end(), 0);
    std::fill(vgd_wso.begin(), vgd_wso.end(), 0);
  }
  ScRagAlloc(vgd_i);   // after the halo init: band sides follow vgd_hloc
  vgd_alpha = -1.0;
  // table prefetch (own device instance for the upload)
  if (ScRotOn()) {
    vgd_tex = Kokkos::Experimental::partition_space(DevExeSpace(), 1)[0];
  }
  // a restart (cycle > 0) of a rotating set: the tables and x1 bath sums the straight
  // run holds at this cycle's start, the last step's set's; a switch step's build turns
  // them (ScBuild), as in the straight run (rot_bath_rst: bitwise)
  if (vgd_slab == 1) {
    ScTables(ScSlabKey(RotBlock(pm->ncycle)));
  } else {
    ScTables((ScRotOn() && pm->ncycle > 0) ? RotAngleBlk(RotPrevBlock())
                                           : RotAngle(pm->ncycle));
  }
  ScHalfSum();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScHalfSum
//! \brief the set's half-range sum h = sum w mu over mu = n . e_1 > 0 of each column: the
//! moment solve's incoming flux h c E of an x1 bath, as the rays' H+- (ClosureFromSc), so
//! an isotropic field E has no net flux. Cartesian: a turn about x1 keeps h. A rotating
//! set: the current set's (ScHalfSumSet); slots 4 + c: the outer x1 face's.
//! Slots 1+c: the odd part o_c = sum w |mu| n_c/2 (HrPi's components c), so the bath's
//! incoming pressure is the set's own half, D/2 + o (0 with exact opposites)

void RadiationVet::ScHalfSum() {
  const int nmb = pmy_pack->nmb_thispack;
  RV_REALLOC(vgd_hin, nmb, u0.extent_int(2), u0.extent_int(3), 8);   // inner, outer
  Kokkos::deep_copy(vgd_hin, 0.0);
  for (int s = 0; s < 2; ++s) {
    Kokkos::deep_copy(Kokkos::subview(vgd_hin, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL,
                                      4*s), 0.25);
  }
  ScHalfSumSet();
  // ray_book: a restart's x1 bath sums, as the books' last close of the straight run
  // left them (Time2RstSet)
  if (cln_bkhin_rst.is_allocated()) {
    if (cln_bkhin_rst.extent_int(0) == vgd_hin.extent_int(0) &&
        cln_bkhin_rst.extent_int(1) == vgd_hin.extent_int(1) &&
        cln_bkhin_rst.extent_int(2) == vgd_hin.extent_int(2)) {
      Kokkos::deep_copy(vgd_hin, cln_bkhin_rst);
    }
    cln_bkhin_rst = DvceArray4D<Real>();
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScHalfSumSet
//! \brief vgd_hin's slots of the current set (a rotating set: its turned set, remade in
//! place at each switch, ScBuild), the odd part the set's own as a fixed set's

void RadiationVet::ScHalfSumSet() {
  if (vgd_trk) {TrkHin(); return;}   // (the lines' own)
  const int n = vgd_n;
  const std::vector<double> b = ScRotOn() ? ScRotate(vgd_alpha) : vgd_base;
  DvceArray2D<Real> d_("vgd_base", n, 4);
  auto h = Kokkos::create_mirror_view(d_);
  for (int q = 0; q < 4*n; ++q) {h(q/4,q%4) = b[q];}
  Kokkos::deep_copy(d_, h);
  ScHalfSumOf(d_, vgd_hin, true);
}

//! ScHalfSumOf: the sums of the directions d (weights d(.,3)) into h(m,k,j,c), and
//! h(m,k,j,4 + c) when h holds two sides; odd = false: no odd part
void RadiationVet::ScHalfSumOf(const DvceArray2D<Real> &d_, const DvceArray4D<Real> &h,
                               const bool odd) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n = d_.extent_int(0), is = indcs.is;
  const bool sph = pmy_pack->pmesh->use_spherical_polar, cub = vgd_csg;
  const bool two = h.extent_int(3) == 8;
  const bool loc = (vgd_locf == 1);
  // (ray_local on cs: the local components; the odd part Cartesian, as today's cs)
  const bool lcs = (vgd_locf == 2), lgl = lcs && vgd_loc_glob;
  const int wk = vgd_w - indcs.ks, wj = vgd_w - indcs.js;
  auto cr_ = vgd_csr;
  auto lp_ = vgd_lcp;
  auto hin = h;
  auto gn = cln_gn;
  auto x2v = pmy_pack->pcoord->x2v, x3v = pmy_pack->pcoord->x3v;
  par_for("vgd_hin", DevExeSpace(), 0, nmb - 1, indcs.ks, indcs.ke, indcs.js, indcs.je,
  KOKKOS_LAMBDA(const int m, const int k, const int j) {
    Real e[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0} }, s = 0.0, r[3];
    Real o[3] = {0.0, 0.0, 0.0};
    if (sph && !loc) {LocalBasis(x2v(m,j), x3v(m,k), e);}   // (ray_local: own frame)
    Real ec[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0} };
    if (lcs) {ScLocCsCell(cr_, lp_, m, k + wk, j + wj, ec);}
    for (int c = 0; c < 3; ++c) {r[c] = cub ? gn.At<CLG_R>(m,c,k,j,is) : e[0][c];}
    for (int d = 0; d < n; ++d) {
      Real nc[3] = {d_(d,0), d_(d,1), d_(d,2)};
      if (lcs) {ScLocToCart(d_(d,0), d_(d,1), d_(d,2), ec, nc);}
      const Real mu = (lcs && !lgl) ? d_(d,0) : (d_(d,0)*r[0] + d_(d,1)*r[1] + d_(d,2)*r[2]);
      s += d_(d,3)*fmax(mu, 0.0);
      for (int c = 0; c < 3; ++c) {
        o[c] += 0.5*d_(d,3)*fabs(mu)*
                (nc[0]*e[c][0] + nc[1]*e[c][1] + nc[2]*e[c][2]);
      }
    }
    for (int t = 0; t < (two ? 2 : 1); ++t) {
      hin(m,k,j,4*t) = s;
      for (int c = 0; c < 3; ++c) {hin(m,k,j,4*t+1+c) = odd ? o[c] : 0.0;}
    }
  });
}

namespace {

// second, high-priority stream of the cubed sphere's early send (ScEs2Make)
#if defined(KOKKOS_ENABLE_HIP)
DevExeSpace ScPrioSpace() {
  int lo = 0, hi = 0;
  (void)hipDeviceGetStreamPriorityRange(&lo, &hi);
  hipStream_t s;
  (void)hipStreamCreateWithPriority(&s, hipStreamNonBlocking, hi);
  return DevExeSpace(s, Kokkos::Impl::ManageStream::yes);
}
#elif defined(KOKKOS_ENABLE_CUDA)
DevExeSpace ScPrioSpace() {
  int lo = 0, hi = 0;
  (void)cudaDeviceGetStreamPriorityRange(&lo, &hi);
  cudaStream_t s;
  (void)cudaStreamCreateWithPriority(&s, cudaStreamNonBlocking, hi);
  return DevExeSpace(s, Kokkos::Impl::ManageStream::yes);
}
#else
DevExeSpace ScPrioSpace() {return DevExeSpace();}
#endif

}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScEs2Make
//! \brief the early send's second, high-priority stream vgd_es2 (made once)

void RadiationVet::ScEs2Make() {
  if (!vgd_es2_made) {
    vgd_es2 = ScPrioSpace();
    vgd_es2_made = true;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScHaloInit
//! \brief the 8 lateral neighbour slots of every local MeshBlock (same x1 level; theta
//! and phi periodic by wrapping the logical location) and the message buffers

void RadiationVet::ScHaloInit() {
  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack;
  const int g0 = pmy_pack->gids;
  const int me = global_variable::my_rank;
  int nb2 = 1, nb3 = 1;
  for (int g = 0; g < pm->nmb_total; ++g) {
    nb2 = std::max(nb2, pm->lloc_eachmb[g].lx2 + 1);
    nb3 = std::max(nb3, pm->lloc_eachmb[g].lx3 + 1);
  }
  std::vector<int> gof(vgd_nb1*nb2*nb3, -1);
  for (int g = 0; g < pm->nmb_total; ++g) {
    LogicalLocation &l = pm->lloc_eachmb[g];
    gof[(l.lx1*nb3 + l.lx3)*nb2 + l.lx2] = g;
  }
  // (a layered mesh: each row its own lateral block counts)
  auto rb2 = [&](const int lx1) {
    return pm->layered ? pm->nmb_rootx2/pm->LayF(lx1) : nb2;
  };
  auto rb3 = [&](const int lx1) {
    return (pm->layered && pm->three_d) ? pm->nmb_rootx3/pm->LayF(lx1) : nb3;
  };
  for (int r = 0; r < vgd_nb1; ++r) {
    for (int t = 0; t < rb2(r)*rb3(r); ++t) {
      if (gof[(r*nb3 + t/rb2(r))*nb2 + t % rb2(r)] < 0) {
        ScFatal("incomplete MeshBlock grid (SMR/AMR not supported)");
      }
    }
  }
  RV_REALLOC(vgd_hloc, 8*nmb);
  auto hl_h = Kokkos::create_mirror_view(vgd_hloc);
  vgd_hrank.assign(8*nmb, me);
  vgd_hlid.assign(8*nmb, -1);
  vgd_hmpi = false;
  vgd_nb2 = nb2;
  vgd_nb3 = nb3;
  RV_REALLOC(vgd_lxy, nmb, 2);
  {
    auto lx_h = Kokkos::create_mirror_view(vgd_lxy);
    for (int m = 0; m < nmb; ++m) {
      lx_h(m,0) = pm->lloc_eachmb[g0 + m].lx2;
      lx_h(m,1) = pm->lloc_eachmb[g0 + m].lx3;
    }
    Kokkos::deep_copy(vgd_lxy, lx_h);
  }
  // full sphere: a slot beyond a pole takes the pole partner (lx2, lx3 + dk + nb3/2),
  // rows reversed (vgd_hpol 1 north, 2 south, else 0)
  if (vgd_pol && (nb3 % 2 != 0)) {
    ScFatal("the full sphere needs an EVEN number of MeshBlocks in phi (pole partners)");
  }
  RV_REALLOC(vgd_hpol, 8*nmb);
  auto hp_h = Kokkos::create_mirror_view(vgd_hpol);
  for (int m = 0; m < nmb; ++m) {
    LogicalLocation &l = pm->lloc_eachmb[g0 + m];
    for (int o = 0; o < 8; ++o) {
      const int oo = (o < 4) ? o : (o + 1);       // skip the centre of the 3x3
      const int dk = oo/3 - 1, dj = oo%3 - 1;
      const int n2 = rb2(l.lx1), n3 = rb3(l.lx1);
      const int pol = ScPoleSlot(o, l.lx2, n2);
      hp_h(8*m + o) = pol;
      const int l2 = (pol != 0) ? l.lx2 : (l.lx2 + dj + n2) % n2;
      const int l3 = (pol != 0) ? (l.lx3 + dk + n3/2 + n3) % n3
                                : (l.lx3 + dk + n3) % n3;
      const int g = gof[(l.lx1*nb3 + l3)*nb2 + l2];
      const int rk = pm->rank_eachmb[g];
      if (rk == me) {
        hl_h(8*m + o) = g - g0;
      } else {
        hl_h(8*m + o) = -1;
        vgd_hrank[8*m + o] = rk;
        vgd_hlid[8*m + o] = g - pm->gids_eachrank[rk];
        vgd_hmpi = true;
      }
    }
  }
#if MPI_PARALLEL_ENABLED
  // the overlap foot with several levels: every rank takes the exchange (an empty plan
  // where it has no remote partner), so the exact lists that carry the table's donor
  // reads (ScOvMark) are on everywhere rather than off on all (ScInit's MPI_MIN)
  if (vgd_slab != 1 && vgd_nb1 > 1 && !vgd_raw && !vgd_gband) {
    int any = vgd_hmpi ? 1 : 0;
    MPI_Allreduce(MPI_IN_PLACE, &any, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    vgd_hmpi = (any == 1);
  }
#endif
  Kokkos::deep_copy(vgd_hloc, hl_h);
  Kokkos::deep_copy(vgd_hpol, hp_h);
  // the largest region (edge slot: nx x W) times the most variables per message
  const int c1 = indcs.nx1 + 2*indcs.ng;
  const int nreg = std::max(indcs.nx2, indcs.nx3)*vgd_w;
  // one shell of all directions (the multi-shell ln chi, ln S exchange is chunked to
  // fit, ScHaloCs)
  (void) c1;
  vgd_maxcnt = nreg*std::max(vgd_n, 2);
  if (vgd_hmpi) {
    RV_REALLOC(vgd_sbuf, static_cast<size_t>(nmb)*8*vgd_maxcnt);
    RV_REALLOC(vgd_rbuf, static_cast<size_t>(nmb)*8*vgd_maxcnt);
    // message plan: pieces sorted by (rank, receiver block, receiver slot) on both
    // sides; piece size kn*jn with kn, jn in {nx, ws}
    std::vector<std::array<int, 4>> ps, pr;
    for (int m = 0; m < nmb; ++m) {
      for (int o = 0; o < 8; ++o) {
        if (hl_h(8*m + o) >= 0) {continue;}
        // the receiver's slot pointing back here: the opposite one, or across a pole
        // the one with the same theta side and the opposite phi side
        int orc = 7 - o;
        if (hp_h(8*m + o) != 0) {
          const int oo = (o < 4) ? o : (o + 1);
          const int dk = oo/3 - 1, dj = oo%3 - 1;
          const int ob = 3*(-dk + 1) + (dj + 1);
          orc = (ob < 4) ? ob : (ob - 1);
        }
        ps.push_back({vgd_hrank[8*m + o], vgd_hlid[8*m + o], orc, 8*m + o});
        pr.push_back({vgd_hrank[8*m + o], m, o, 8*m + o});
      }
    }
    std::sort(ps.begin(), ps.end());
    std::sort(pr.begin(), pr.end());
    vgd_prk.clear();
    for (const auto &x : ps) {
      if (vgd_prk.empty() || vgd_prk.back() != x[0]) {vgd_prk.push_back(x[0]);}
    }
    const int np = static_cast<int>(vgd_prk.size());
    RV_REALLOC(vgd_soff, vgd_w + 1, 8*nmb);
    RV_REALLOC(vgd_roff, vgd_w + 1, 8*nmb);
    auto so_h = Kokkos::create_mirror_view(vgd_soff);
    auto ro_h = Kokkos::create_mirror_view(vgd_roff);
    vgd_pdsp.assign(vgd_w + 1, std::vector<int>(np, 0));
    vgd_pscnt = vgd_pdsp;
    vgd_prdsp = vgd_pdsp;
    vgd_prcnt = vgd_pdsp;
    auto sz = [&](const int o, const int ws) {
      const int oo = (o < 4) ? o : (o + 1);
      const int dk = oo/3 - 1, dj = oo%3 - 1;
      return ((dk == 0) ? indcs.nx3 : ws)*((dj == 0) ? indcs.nx2 : ws);
    };
    for (int ws = 0; ws <= vgd_w; ++ws) {
      for (int t = 0; t < 8*nmb; ++t) {so_h(ws,t) = -1; ro_h(ws,t) = -1;}
      for (int side = 0; side < 2; ++side) {
        const auto &L = (side == 0) ? ps : pr;
        int off = 0, p = -1, prev = -1;
        for (const auto &x : L) {
          if (x[0] != prev) {
            ++p;
            prev = x[0];
            ((side == 0) ? vgd_pdsp : vgd_prdsp)[ws][p] = off;
          }
          const int o = x[3] % 8;
          ((side == 0) ? so_h : ro_h)(ws, x[3]) = off;
          // piece size: the receiver's slot 7 - o has the shape of my slot o
          off += sz(o, ws);
          ((side == 0) ? vgd_pscnt : vgd_prcnt)[ws][p] += sz(o, ws);
        }
      }
    }
    Kokkos::deep_copy(vgd_soff, so_h);
    Kokkos::deep_copy(vgd_roff, ro_h);
    if (vgd_hcomp > 0) {
      // partner boundaries of both dense layouts per depth ws (in units of nv*ni)
      const int npp = static_cast<int>(vgd_prk.size());
      RV_REALLOC(vgd_pbd, vgd_w + 1, 2*(npp + 1));
      auto pb_h = Kokkos::create_mirror_view(vgd_pbd);
      for (int ws = 0; ws <= vgd_w; ++ws) {
        for (int p = 0; p < npp; ++p) {
          pb_h(ws,p) = vgd_pdsp[ws][p];
          pb_h(ws,npp + 1 + p) = vgd_prdsp[ws][p];
        }
        pb_h(ws,npp) = (npp > 0) ? (vgd_pdsp[ws][npp-1] + vgd_pscnt[ws][npp-1]) : 0;
        pb_h(ws,2*npp + 1) = (npp > 0) ? (vgd_prdsp[ws][npp-1] + vgd_prcnt[ws][npp-1])
                                       : 0;
      }
      Kokkos::deep_copy(vgd_pbd, pb_h);
      for (int sl = 0; sl < 2; ++sl) {
        Kokkos::realloc(vgd_hpb[sl], 2*(npp + 1));
      }
      auto x1v_h = Kokkos::create_mirror_view_and_copy(HostMemSpace(),
                                                       pmy_pack->pcoord->x1v);
      auto x1f_h = Kokkos::create_mirror_view_and_copy(HostMemSpace(),
                                                       pmy_pack->pcoord->xx1f);
      vgd_r1v.assign(x1v_h.extent(1), 0.0);
      vgd_r1f.assign(x1f_h.extent(1), 0.0);
      for (size_t q = 0; q < vgd_r1v.size(); ++q) {vgd_r1v[q] = x1v_h(0,q);}
      for (size_t q = 0; q < vgd_r1f.size(); ++q) {vgd_r1f[q] = x1f_h(0,q);}
      // exact per-shell sizes (ni = 1, nv = vgd_n) at the deepest band: sums of the
      // remote pieces (only the dense sbuf / rbuf carry the multi-shell exchange)
      // (the global band's own exchange, sph2.inc, never reaches these)
      const bool gb = vgd_gband || vgd_raw;
      const size_t ns = gb ? 0 : static_cast<size_t>(pb_h(vgd_w,npp))*vgd_n;
      const size_t nr = gb ? 0 : static_cast<size_t>(pb_h(vgd_w,2*npp + 1))*vgd_n;
      RV_REALLOC(vgd_csb, std::max<size_t>(ns, 1));
      RV_REALLOC(vgd_crb, std::max<size_t>(nr, 1));
      // mask slots: this shell's and the next one's
      for (int sl = 0; sl < 2; ++sl) {
        Kokkos::realloc(vgd_hfs[sl], ns + 1);
        Kokkos::realloc(vgd_hfr[sl], nr + 1);
      }
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScIpcInit
//! \brief vet_gd_halo_ipc: node-local CUDA IPC halo of the exact lists: raw receive
//! buffer (2 parities x half, cs the partner stride) and flags, handles swapped with
//! every partner and opened. Off unless every partner is on this node. Collective.

void RadiationVet::ScIpcInit(const std::vector<int> &prk, size_t cs, size_t half,
                             const std::vector<size_t> &cap) {
  vgd_ipc_state = -1;
#if MPI_PARALLEL_ENABLED && (defined(KOKKOS_ENABLE_CUDA) || defined(KOKKOS_ENABLE_HIP))
  const int me = global_variable::my_rank;
  const int np = static_cast<int>(prk.size());
  int ok = (np <= VGD_IPC_NS) ? 1 : 0;
  MPI_Comm node;
  MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, me, MPI_INFO_NULL, &node);
  int nn;
  MPI_Comm_size(node, &nn);
  std::vector<int> nodeg(nn);
  MPI_Allgather(&me, 1, MPI_INT, nodeg.data(), 1, MPI_INT, node);
  MPI_Comm_free(&node);
  // vgd_comm is MPI_COMM_WORLD or a duplicate (vet_gd_async): the same ranks
  for (int p = 0; p < np; ++p) {
    if (std::find(nodeg.begin(), nodeg.end(), prk[p]) == nodeg.end()) {ok = 0;}
  }
  vgd_ipc_cs = cs;
  vgd_ipc_half = half;
  vgd_ipc_roff.assign(np + 1, 0);
  for (int p = 0; p < np; ++p) {
    // NOLINTNEXTLINE(runtime/int)
    vgd_ipc_roff[p + 1] = vgd_ipc_roff[p] + static_cast<long long>(cap.empty() ? cs
                                                                               : cap[p]);
  }
  if (ok) {
    if (VETG(Malloc)(reinterpret_cast<void **>(&vgd_ipc_rbuf),
                     2*vgd_ipc_half*sizeof(Real))
        != VETG(Success)) {ok = 0;}
#if defined(KOKKOS_ENABLE_HIP)
    if (ok && hipExtMallocWithFlags(reinterpret_cast<void **>(&vgd_ipc_sig),
                                    // NOLINTNEXTLINE(runtime/int)
                                    2*VGD_IPC_NS*sizeof(long long),
                                    hipDeviceMallocUncached) != hipSuccess) {ok = 0;}
#else
    if (ok && cudaMalloc(reinterpret_cast<void **>(&vgd_ipc_sig),
                         // NOLINTNEXTLINE(runtime/int)
                         2*VGD_IPC_NS*sizeof(long long)) != cudaSuccess) {ok = 0;}
#endif
    if (ok && VETG(Malloc)(reinterpret_cast<void **>(&vgd_ipc_err), sizeof(int))
        != VETG(Success)) {ok = 0;}
    if (ok) {
      // NOLINTNEXTLINE(runtime/int)
      (void)VETG(Memset)(vgd_ipc_sig, 0, 2*VGD_IPC_NS*sizeof(long long));
      (void)VETG(Memset)(vgd_ipc_err, 0, sizeof(int));
      (void)VETG(Memset)(vgd_ipc_rbuf, 0, 2*vgd_ipc_half*sizeof(Real));
      (void)VETG(DeviceSynchronize)();
    }
  }
  {
    int g = ok;
    MPI_Allreduce(&ok, &g, 1, MPI_INT, MPI_MIN, vgd_comm);
    ok = g;
  }
  if (ok) {
    VETG(IpcMemHandle_t) hb, hs;
    (void)VETG(IpcGetMemHandle)(&hb, vgd_ipc_rbuf);
    (void)VETG(IpcGetMemHandle)(&hs, vgd_ipc_sig);
    // NOLINTNEXTLINE(runtime/int)
    struct Info {VETG(IpcMemHandle_t) b, s; long long half, cs, off, cap; int slot;};
    std::vector<Info> mine(np), theirs(np);
    std::vector<MPI_Request> rq(2*np);
    for (int p = 0; p < np; ++p) {
      mine[p] = Info{hb, hs, static_cast<long long>(vgd_ipc_half),  // NOLINT(runtime/int)
                     // NOLINTNEXTLINE(runtime/int)
                     static_cast<long long>(vgd_ipc_cs), vgd_ipc_roff[p],
                     vgd_ipc_roff[p + 1] - vgd_ipc_roff[p], p};
      MPI_Irecv(&theirs[p], sizeof(Info), MPI_BYTE, prk[p], 7010, vgd_comm, &rq[p]);
    }
    for (int p = 0; p < np; ++p) {
      MPI_Isend(&mine[p], sizeof(Info), MPI_BYTE, prk[p], 7010, vgd_comm,
                &rq[np + p]);
    }
    MPI_Waitall(2*np, rq.data(), MPI_STATUSES_IGNORE);
    // NOLINTNEXTLINE(runtime/int)
    vgd_ipc_prb = DualArray1D<unsigned long long>("vet_vgd_ipc_prb", std::max(np, 1));
    // NOLINTNEXTLINE(runtime/int)
    vgd_ipc_psig = DualArray1D<unsigned long long>("vet_vgd_ipc_psig", std::max(np, 1));
    // NOLINTNEXTLINE(runtime/int)
    vgd_ipc_phalf = DualArray1D<long long>("vet_vgd_ipc_phalf", std::max(np, 1));
    // NOLINTNEXTLINE(runtime/int)
    vgd_ipc_pcs = DualArray1D<long long>("vet_vgd_ipc_pcs", std::max(np, 1));
    vgd_ipc_pslot = DualArray1D<int>("vet_vgd_ipc_pslot", std::max(np, 1));
    // NOLINTNEXTLINE(runtime/int)
    vgd_ipc_poff = DualArray1D<long long>("vet_vgd_ipc_poff", std::max(np, 1));
    vgd_ipc_pcap.assign(np, 0);
    vgd_ipc_open.assign(2*np, nullptr);
    for (int p = 0; p < np; ++p) {
      void *pb = nullptr, *ps = nullptr;
      if (VETG(IpcOpenMemHandle)(&pb, theirs[p].b, VETG(IpcMemLazyEnablePeerAccess))
          != VETG(Success)) {ok = 0;}
      if (VETG(IpcOpenMemHandle)(&ps, theirs[p].s, VETG(IpcMemLazyEnablePeerAccess))
          != VETG(Success)) {ok = 0;}
      vgd_ipc_open[2*p] = pb;
      vgd_ipc_open[2*p + 1] = ps;
      // NOLINTNEXTLINE(runtime/int)
      vgd_ipc_prb.h_view(p) = reinterpret_cast<unsigned long long>(pb);
      // NOLINTNEXTLINE(runtime/int)
      vgd_ipc_psig.h_view(p) = reinterpret_cast<unsigned long long>(ps);
      vgd_ipc_phalf.h_view(p) = theirs[p].half;
      vgd_ipc_pcs.h_view(p) = theirs[p].cs;
      vgd_ipc_pslot.h_view(p) = theirs[p].slot;
      vgd_ipc_poff.h_view(p) = theirs[p].off;
      vgd_ipc_pcap[p] = theirs[p].cap;
    }
    (void)VETG(GetLastError)();
    vgd_ipc_prb.modify_host(); vgd_ipc_prb.sync_device();
    vgd_ipc_psig.modify_host(); vgd_ipc_psig.sync_device();
    vgd_ipc_phalf.modify_host(); vgd_ipc_phalf.sync_device();
    vgd_ipc_pcs.modify_host(); vgd_ipc_pcs.sync_device();
    vgd_ipc_pslot.modify_host(); vgd_ipc_pslot.sync_device();
    vgd_ipc_poff.modify_host(); vgd_ipc_poff.sync_device();
    int g = ok;
    MPI_Allreduce(&ok, &g, 1, MPI_INT, MPI_MIN, vgd_comm);
    ok = g;
    MPI_Barrier(vgd_comm);   // every peer's flags are zero before any exchange
  }
  vgd_ipc_state = ok ? 1 : -1;
  vgd_ipc_seq = 0;
  if (me == 0) {
    std::cout << "<rad_vet> vet_gd_halo_ipc: "
              << (ok ? "ON (node-local GPU IPC, GPU-driven per-shell halo of the exact "
                       "lists, no host wait)"
                     : "not possible (a partner off-node, or IPC failed): MPI path")
              << (ok ? "; receive buffer " +
                       std::to_string(2*vgd_ipc_half*sizeof(Real)/1.0e9) + " GB on rank 0"
                     : std::string()) << std::endl;
  }
#endif
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScIpcCheck
//! \brief vet_gd_halo_ipc: after a (fenced) sweep, fatal if a spin timed out

void RadiationVet::ScIpcCheck() {
#if MPI_PARALLEL_ENABLED && (defined(KOKKOS_ENABLE_CUDA) || defined(KOKKOS_ENABLE_HIP))
  if (vgd_ipc_state != 1) {return;}
  ScIpcRegrow();
  int h = 0;
  (void)VETG(Memcpy)(&h, vgd_ipc_err, sizeof(int), VETG(MemcpyDeviceToHost));
  if (h != 0) {
    std::cout << "### FATAL ERROR in rad_vet vet_gd_halo_ipc: a halo spin timed out "
                 "(rank "
              << global_variable::my_rank << ", exchange " << vgd_ipc_seq << ")"
              << std::endl;
    MPI_Abort(MPI_COMM_WORLD, 1);
  }
#endif
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScIpcRegrow
//! \brief vet_gd_halo_ipc: after a (fenced) build, collective: if any rank had a kept
//! list beyond its region, every rank remakes its regions (the largest kept receive per
//! partner + 1/4, at most the dense bound) and swaps the handles again (ScIpcInit)

void RadiationVet::ScIpcRegrow() {
#if MPI_PARALLEL_ENABLED && (defined(KOKKOS_ENABLE_CUDA) || defined(KOKKOS_ENABLE_HIP))
  int g = vgd_ipc_grow ? 1 : 0;
  MPI_Allreduce(MPI_IN_PLACE, &g, 1, MPI_INT, MPI_MAX, vgd_comm);
  if (g == 0) {return;}
  const int np = static_cast<int>(vgd_csprk.size());
  std::vector<size_t> cap(np);
  size_t cs = 1, half = 0;
  for (int p = 0; p < np; ++p) {
    const size_t r = static_cast<size_t>(vgd_ipc_roff[p+1] - vgd_ipc_roff[p]);
    const size_t n = (p < static_cast<int>(vgd_ipc_rneed.size())) ? vgd_ipc_rneed[p] : 0;
    cap[p] = std::min(std::max(r, n + n/4 + 64), vgd_ipc_dcap[p]);
    cs = std::max(cs, cap[p]);
    half += cap[p];
  }
  // every partner is done with my buffer (fenced builds, then a barrier)
  (void)VETG(DeviceSynchronize)();
  MPI_Barrier(vgd_comm);
  for (void *q : vgd_ipc_open) {
    if (q != nullptr) {(void)VETG(IpcCloseMemHandle)(q);}
  }
  vgd_ipc_open.clear();
  (void)VETG(Free)(vgd_ipc_rbuf);
  (void)VETG(Free)(vgd_ipc_sig);
  (void)VETG(Free)(vgd_ipc_err);
  vgd_ipc_rbuf = nullptr;
  vgd_ipc_sig = nullptr;
  vgd_ipc_err = nullptr;
  vgd_ipc_grow = false;
  ScIpcInit(vgd_csprk, cs, std::max<size_t>(half, 1), cap);
  if (vgd_ipc_state != 1) {ScFatal("vet_gd_halo_ipc: regrow failed");}
#endif
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScRagAlloc
//! \brief the ragged intensity array (ScRag, rad_vet.hpp): shell i gets band depth
//! vgd_wsh[i] (its data's deepest read), ghost shells none; zero-filled

void RadiationVet::ScRagAlloc(ScRag &a) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int c1 = indcs.nx1 + 2*indcs.ng;
  a.nmb = pmy_pack->nmb_thispack;
  a.n = vgd_n;
  // ray_trk: the lines keep no light by direction: empty slabs (every read is counted
  // as out of the slab, fatal in ScPost)
  a.nx2 = vgd_trk ? 0 : indcs.nx2;
  a.nx3 = vgd_trk ? 0 : indcs.nx3;
  a.w = vgd_w;
  a.c1 = c1;
  RV_REALLOC(a.off, a.nmb, c1);
  RV_REALLOC(a.wi, c1);
  RV_REALLOC(a.sb, a.nmb, 4);
  RV_REALLOC(a.oos, 1);
  auto off_h = Kokkos::create_mirror_view(a.off);
  auto wi_h = Kokkos::create_mirror_view(a.wi);
  auto sb_h = Kokkos::create_mirror_view(a.sb);
  // a side carries the band when any of its three neighbours (edge, two corners) is
  // not on this rank (vgd_hloc < 0)
  auto hl_h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_hloc);
  for (int m = 0; m < a.nmb; ++m) {
    int side[4] = {0, 0, 0, 0};
    for (int o = 0; o < (vgd_trk ? 0 : 8); ++o) {   // (ray_trk: no halo lists)
      if (hl_h(8*m + o) >= 0) {continue;}
      const int oo = (o < 4) ? o : (o + 1);
      const int dk = oo/3 - 1, dj = oo%3 - 1;
      if (dk < 0) {side[0] = 1;}
      if (dk > 0) {side[1] = 1;}
      if (dj < 0) {side[2] = 1;}
      if (dj > 0) {side[3] = 1;}
    }
    for (int q = 0; q < 4; ++q) {sb_h(m,q) = side[q];}
  }
  if (vgd_csg && !vgd_trk) {
    // cubed sphere: a side carries the band only where one of
    // its band cells is received from another rank (vgd_csrix >= 0, a corner cell: both
    // sides); on-rank band cells are read at their owner (vgd_csown: sweep, overlap
    // donors, ScX1Hand) and cells beyond a cube vertex are never read, so those sides
    // hold no band (the same values read; out-of-slab accesses counted, ledger)
    auto rx_h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_csrix);
    const int w = vgd_w;
    for (int m = 0; m < a.nmb; ++m) {
      for (int q = 0; q < 4; ++q) {sb_h(m,q) = 0;}
      for (int kk = 0; kk < a.nx3 + 2*w; ++kk) {
        for (int jj = 0; jj < a.nx2 + 2*w; ++jj) {
          if (rx_h(m,kk,jj) < 0) {continue;}
          sb_h(m,0) |= (kk < w);
          sb_h(m,1) |= (kk >= w + a.nx3);
          sb_h(m,2) |= (jj < w);
          sb_h(m,3) |= (jj >= w + a.nx2);
        }
      }
    }
  }
  if (vgd_raw) {
    // raw band (every slot remote): a side carries it only where a band position has
    // no on-rank owner (vgd_own < 0); on-rank owners are read directly
    auto ow_h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_own);
    const int w = vgd_w;
    for (int m = 0; m < a.nmb; ++m) {
      for (int q = 0; q < 4; ++q) {sb_h(m,q) = 0;}
      for (int kk = 0; kk < a.nx3 + 2*w; ++kk) {
        for (int jj = 0; jj < a.nx2 + 2*w; ++jj) {
          if (ow_h(m,kk,jj,0) >= 0) {continue;}
          sb_h(m,0) |= (kk < w);
          sb_h(m,1) |= (kk >= w + a.nx3);
          sb_h(m,2) |= (jj < w);
          sb_h(m,3) |= (jj >= w + a.nx2);
        }
      }
    }
  }
  // (several MeshBlocks along x1: the x1 ghost shells next to the interior too, the
  // only ones ScX1Hand fills)
  const int x1g = (vgd_nb1 > 1) ? 1 : 0;
  for (int i = 0; i < c1; ++i) {
    int wl = 0;
    if (i >= indcs.is - x1g && i <= indcs.ie + x1g) {
      wl = std::max(vgd_wsh[i], std::max(vgd_wsi[i], vgd_wso[i]));
      wl = std::min(wl, vgd_w);
    }
    wi_h(i) = wl;
  }
  int64_t tot = 0;
  if (vgd_ring) {
    // vet_gd_band_ring: every shell compact (depth 0) at [0, ...), then vgd_rg_k wide
    // slots of one shell each at the deepest band; shell i's full depth in
    // vgd_rg_wfull (same for both arrays)
    vgd_rg_wfull.assign(c1, 0);
    for (int i = 0; i < c1; ++i) {vgd_rg_wfull[i] = wi_h(i);}
    for (int m = 0; m < a.nmb; ++m) {
      for (int i = 0; i < c1; ++i) {
        off_h(m,i) = tot;
        tot += static_cast<int64_t>(a.n)*a.nx3*a.nx2;
      }
    }
    const int64_t ncomp = tot;
    vgd_rg_k = VGD_RING_K;
    vgd_rg_soff.assign(static_cast<size_t>(vgd_rg_k)*a.nmb, 0);
    for (int s = 0; s < vgd_rg_k; ++s) {
      for (int m = 0; m < a.nmb; ++m) {
        int64_t mx = 0;
        for (int i = 0; i < c1; ++i) {
          const int wl = wi_h(i);
          mx = std::max(mx, static_cast<int64_t>(a.n)*
                            (a.nx3 + (sb_h(m,0) + sb_h(m,1))*wl)*
                            (a.nx2 + (sb_h(m,2) + sb_h(m,3))*wl));
        }
        vgd_rg_soff[static_cast<size_t>(s)*a.nmb + m] = tot;
        tot += mx;
      }
    }
    for (int i = 0; i < c1; ++i) {wi_h(i) = 0;}
    vgd_rg_state.assign(c1, -1);
    vgd_rg_sown.assign(vgd_rg_k, -1);
    vgd_rg_so.assign(c1*vgd_nb1, 0);   // (records per shell and x1 level)
    vgd_rg_sn.assign(c1*vgd_nb1, 0);
    vgd_rg_sk.assign(c1*vgd_nb1, 0);
    vgd_rg_lv.assign(c1, -1);
    vgd_rg_hd.assign(c1, -1);
    vgd_rg_se.assign(c1*vgd_nb1, -1);
    vgd_rg_pend.clear();
    RV_REALLOC(a.offc, a.nmb, c1);
    RV_REALLOC(vgd_rg_dsoff, vgd_rg_k, a.nmb);
    auto so_h = Kokkos::create_mirror_view(vgd_rg_dsoff);
    for (int m = 0; m < a.nmb; ++m) {
      for (int s = 0; s < vgd_rg_k; ++s) {
        so_h(s,m) = vgd_rg_soff[static_cast<size_t>(s)*a.nmb + m];
      }
    }
    Kokkos::deep_copy(a.offc, off_h);
    Kokkos::deep_copy(vgd_rg_dsoff, so_h);
    if (global_variable::my_rank == 0) {
      std::cout << "<rad_vet> vet_gd_band_ring: compact intensities "
                << ncomp*sizeof(Real)/1.0e9 << " GB + "
                << vgd_rg_k << " band slots "
                << (tot - ncomp)*sizeof(Real)/1.0e9 << " GB on rank 0" << std::endl;
    }
  } else {
  for (int m = 0; m < a.nmb; ++m) {
    for (int i = 0; i < c1; ++i) {
      const int wl = wi_h(i);
      off_h(m,i) = tot;
      tot += static_cast<int64_t>(a.n)*
             (a.nx3 + (sb_h(m,0) + sb_h(m,1))*wl)*(a.nx2 + (sb_h(m,2) + sb_h(m,3))*wl);
    }
  }
  }
  // (the slabs of a block lie one after the other, shell by shell)
  const size_t nsl = static_cast<size_t>(a.nmb)*c1;
  vgd_io.resize(nsl + 1);
  for (size_t q = 0; q < nsl; ++q) {vgd_io[q] = off_h(q/c1,q%c1);}
  vgd_io[nsl] = vgd_ring ? vgd_io[nsl-1] + static_cast<int64_t>(a.n)*a.nx3*a.nx2 : tot;
  a.dummy = tot;
  Kokkos::deep_copy(a.off, off_h);
  Kokkos::deep_copy(a.wi, wi_h);
  Kokkos::deep_copy(a.sb, sb_h);
  const int64_t nd = tot + 1;
  if (!MemArenaRays(a, nd)) {RV_REALLOC(a.d, nd);}
  Kokkos::deep_copy(a.d, 0.0);
  Kokkos::deep_copy(a.oos, 0.0);
  ScPoisonBand(a);
  if (global_variable::my_rank == 0) {
    const double dense = static_cast<double>(a.nmb)*a.n*(a.nx3 + 2*vgd_w)*
                         (a.nx2 + 2*vgd_w)*c1;
    std::cout << "<rad_vet> vet_gd: ragged per-shell band intensity array "
              << nd*sizeof(Real)/1.0e9 << " GB on rank 0 (dense band "
              << dense*sizeof(Real)/1.0e9 << " GB)" << std::endl;
  }
}

}  // namespace radvet

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScPoisonBand
//! \brief dbg_poison (TEST only): the ragged array's out-of-slab slot (what a read
//! outside a shell's slab returns) and every band slot of every slab get cln_poison,
//! before a sweep: the band's fill (ScHalo, ScCsHalo) overwrites what it fills, a read
//! of the rest is a poisoned value.  The active cells are kept (a reflecting outer x1
//! face reads the previous build).  Band ring (compact slabs): the slot only

void RadiationVet::ScPoisonBand(ScRag &a) {
  if (!cln_poisonon || !a.d.is_allocated()) return;
  const Real pv = cln_poison;
  auto d = a.d;
  const int64_t dm = a.dummy;
  par_for("vgd_poison_slot", DevExeSpace(), 0, 0, KOKKOS_LAMBDA(const int) {
    d(dm) = pv;
  });
  if (vgd_ring) return;
  const int nx2 = a.nx2, nx3 = a.nx3, n = a.n;
  auto off = a.off;
  auto wi = a.wi;
  auto sb = a.sb;
  par_for("vgd_poison_band", DevExeSpace(), 0, a.nmb - 1, 0, a.c1 - 1,
  KOKKOS_LAMBDA(const int m, const int i) {
    const int wl = wi(i);
    const int bk0 = sb(m,0)*wl, bj0 = sb(m,2)*wl;
    const int c3 = nx3 + bk0 + sb(m,1)*wl, c2 = nx2 + bj0 + sb(m,3)*wl;
    if (c3 == nx3 && c2 == nx2) return;
    for (int jj = 0; jj < c2; ++jj) {
      for (int kk = 0; kk < c3; ++kk) {
        if (kk >= bk0 && kk < bk0 + nx3 && jj >= bj0 && jj < bj0 + nx2) continue;
        const int64_t b = off(m,i) + static_cast<int64_t>(n)*(kk +
                          static_cast<int64_t>(c3)*jj);
        for (int v = 0; v < n; ++v) d(b + v) = pv;
      }
    }
  });
}

}  // namespace radvet
