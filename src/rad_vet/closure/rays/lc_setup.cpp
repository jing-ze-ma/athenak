//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file lc_setup.cpp
//! \brief the lines of the global mesh, made once and again when their base moves: which
//! mesh, where lines start, the set, its cells, this rank's share.  Where the geometry
//! enters: LcSetMesh, LcSetHost, LcSetLines, LcSetSlots
//!
//! LcSetup is called by LcPass, LcHin (lc_pass.cpp), LcMove, LcFaceLevel and
//! LcTdInit; the lines themselves: lc_geo.hpp (spheres), lc_box.hpp (box); the tables
//! on the device: lc_tables.cpp
//!
//!  called from: rays/lc_pass.cpp (LcSetup), rays/lc_closure.cpp (LcSetup),
//!  rays/lc_edges.cpp (LcSetup), rays/lc_lag.cpp (LcSetup) and others
//!  calls into: rays/lc_tables.cpp, rays/lc_ranks.cpp, rays/lc_edges.cpp

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <memory>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/lc_data.hpp"
#include "rad_vet/closure/rays/lc_made.hpp"
#include "rad_vet/closure/rays/lc_ranks.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcBaseSet
//! \brief the lines from the base from the one angle.  A Cartesian mesh (all its lines):
//! as far apart in azimuth as in mu.  A sphere: 12 rings of 8 azimuths at 0.3, both
//! numbers as 1/angle (the ratio 12 : 8 is not derived; 6 x 24 was no better in stars)

void RadiationVet::LcBaseSet(const bool box) {
  if (lc_ncn) {return;}
  auto up = [](const Real x) {
    return std::max(1, static_cast<int>(std::ceil(x - 1.0e-9)));
  };
  lc_set[1] = 4*up((box ? 0.5*M_PI : 0.6)/lc_ang);
  lc_set[0] = box ? lc_set[1]/4 : up(3.6/lc_ang);
}

//----------------------------------------------------------------------------------------
//! \fn Real RadiationVet::LcColumn
//! \brief a sphere of one cell along x3: the width in phi of the column that the lines
//! cross (through its phi faces they go on in it): a whole part of the cell's, about as
//! wide as the cell is along theta.  In the whole width a line's direction, held in the
//! frame of the cell's centre, would turn against the radius by up to half of it

Real RadiationVet::LcColumn() const {
  const auto &m = pmy_pack->pmesh->mesh_size;
  const Real w = m.x3max - m.x3min;
  const Real d = (m.x2max - m.x2min)/pmy_pack->pmesh->mesh_indcs.nx2;
  return w/std::max(1L, std::lround(w/d));
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcSetup
//! \brief the lines of the global mesh from shell i0 up and the tables of the own ones.
//! i0: ray_cut_pad shells under the ray cut, so that it can move; none below it
//! is walked.  i0 < 0: the restart file's, else chosen here

void RadiationVet::LcSetup(int i0) {
  LcMade H;
  // the mesh and its lines, on the host
  LcSetMesh(H, i0);
  LcSetLeaves(H);
  LcSetBlocks(H);
  LcSetStarts(H);
  LcSetHost(H);
  LcSetLines(H);
  LcSetSlots(H);
  LcSetOwn(H);
  // the tables on the device (lc_tables.cpp)
  LcSetVolumes(H);
  LcSetFrames(H);
  LcSetCrossings(H);
  LcSetLayers(H);
  LcSetBottom(H);
  LcSetStore(H);
  LcSetTell(H);
  LcSetUniform(H);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcSetMesh
//! \brief H's mesh: what of it the lines can run on, its shells from i0 up, its lanes

void RadiationVet::LcSetMesh(LcMade &H, int i0) {
  Mesh *pm = pmy_pack->pmesh;
  auto &id = pm->mb_indcs;
  const bool cub = H.cub = pm->use_cubed_sphere, box = H.box = (vgd_slab == 1);
  const bool flat = H.flat = !cub && !pm->three_d;
  if (!cub && !box &&
      (!pm->use_spherical_polar || !pm->multi_d || pm->use_grid_stretch_theta)) {
    LcFatal("the cubed sphere, a spherical-polar wedge with uniform theta or a "
            "Cartesian mesh");
  }
  if (cub && pm->mesh_indcs.nx2 != pm->mesh_indcs.nx3) {LcFatal("square panels only");}
  for (auto f : {BoundaryFace::inner_x3, BoundaryFace::outer_x3}) {
    // (flat: a line through a phi face goes on in its cell)
    if (cub || box || flat) {break;}
    if (pm->mesh_bcs[f] != BoundaryFlag::periodic) {LcFatal("periodic x3 only");}
  }
  // the theta ends: periodic, a mirror (a line goes on in the same cell with u_theta
  // turned) or the pole (a line passes the axis into the cells across it)
  auto &wt = H.wt;
  for (int e = 0; e < 2 && !cub && !box; ++e) {
    const auto f = pm->mesh_bcs[e ? BoundaryFace::outer_x2 : BoundaryFace::inner_x2];
    wt[e] = (f == BoundaryFlag::periodic) ? 0 : ((f == BoundaryFlag::reflect) ? 1 :
            ((f == BoundaryFlag::polar) ? 2 : -1));
    if (wt[e] < 0) {LcFatal("periodic, reflecting or polar x2 only");}
    if (wt[e] == 2 && (pm->mesh_indcs.nx3 % 2 != 0 ||
        fabs(pm->mesh_size.x3max - pm->mesh_size.x3min - 2.0*M_PI) > 1.0e-9)) {
      LcFatal("a pole: an even number of cells over 2 pi in x3 only");
    }
  }
  if (ibm_n > 0 && !box) {LcFatal("beams at the x1 faces of a Cartesian mesh only");}
  lcs = std::make_shared<LcData>();
  LcData &D = *lcs;
  auto &mi = pm->mesh_indcs;
  if (i0 < 0) {i0 = (vgd_tdb0_rst >= 0) ? vgd_tdb0_rst : LcBase();}
  if (cln_rcut_on) {   // (a restart has the same lines)
    vgd_tdb0_rst = i0;
    pin_rcut_->SetInteger("rad_vet", "ray_td_base", i0);
  }
  D.i0 = lc_i0 = i0;
  if (lc_i00 < 0) {lc_i00 = i0;}
  // (the mesh's shells; the lines' and the finest cells)
  const int nsh = H.nsh = pm->layered ? pm->lay_nrow*id.nx1 : mi.nx1;
  const int n1 = H.n1 = nsh - i0, n2 = H.n2 = mi.nx2;
  const int n3f = H.n3f = mi.nx3*pm->npanels;
  // the coarsest layer that lines may ever reach (the same lanes for any i0): not the
  // attached cells below the cut's lower bound (RayHeadCut), coarser than all others
  int &fm = H.fm;
  for (int r = std::min(i0, cln_rcut_lo)/id.nx1; r < nsh/id.nx1; ++r) {
    fm = std::max(fm, pm->LayF(r));
  }
  if (flat && !box && fm > 1) {LcFatal("no layers on a sphere of one cell along x3");}
  // (Cartesian: the finest layer's cells, open sides)
  lc::MeshBox &Mb = H.Mb;
  Mb.n1 = n1; Mb.n[0] = n2; Mb.n[1] = n3f; Mb.m = fm;
  Mb.open[0] = vet_x2open; Mb.open[1] = vet_x3open;
  Mb.ring = vet_x1per || (ibc_x1min == VET_IBC_REFLECT && ibc_x1max == VET_IBC_REFLECT);
  const int l3 = box ? Mb.Lanes(1) : 1;
  const int n3 = H.n3 = cub ? 24 : (box ? Mb.Lanes(0)*l3 : n3f/fm);   // (lanes)
  if (box && std::max(Mb.Lanes(0), l3) >= (1 << lc::kBoxBits)) {
    LcFatal("fewer than 4096 cells of the coarsest layer along x2 and x3");
  }
  if (cub && (n2/fm) % 2 != 0) {LcFatal("an even number of cells along a panel's edge");}
  D.n1 = n1; D.n3 = n3;
  D.ce.g = cub ? LC_CS : (box ? LC_CART : LC_SP);
  D.ce.l3 = l3; D.ce.flat = flat;
  for (int d = 0; d < 2; ++d) {D.ce.op[d] = box && Mb.open[d];}
  D.ce.w[0] = wt[0]; D.ce.w[1] = wt[1];
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcSetLeaves
//! \brief the ranks and the leaves of their sums

void RadiationVet::LcSetLeaves(LcMade &H) {
  LcData &D = *lcs;
  D.nr = global_variable::nranks; D.me = global_variable::my_rank;
  // (a leaf a rank: round-off between numbers of ranks)
  const bool each = (lc_leaves == 0);
  D.ng = each ? D.nr : lc_leaves;
  if (!each && (D.ng < 1 || (D.ng & (D.ng - 1)) != 0)) {
    LcFatal("ray_lc_leaves a power of two, or 0: one a rank");
  }
  // (more ranks than leaves: as many as they need; a restart keeps them)
  if (D.nr > D.ng) {
    while (D.ng < D.nr) {D.ng *= 2;}
    if (D.me == 0) {
      std::printf(
          "### NOTE ray_lc: %d ranks need as many leaves: ray_lc_leaves = %d taken "
          "in place of %d (the same bits on fewer ranks only where that is named; "
          "against %d leaves the results change by round-off)\n",
          D.nr, D.ng, lc_leaves, lc_leaves);
    }
    lc_leaves = D.ng;
    if (pin_rcut_ != nullptr) {pin_rcut_->SetInteger("rad_vet", "ray_lc_leaves", D.ng);}
  }
  static bool told = false;
  if (!told && !each && D.me == 0 && (D.nr & (D.nr - 1)) != 0) {
    std::printf(
        "### NOTE ray_lc: %d ranks are no power of two: every rank sends its sums of "
        "the whole star to all others, and a step can take longer than on fewer GPUs "
        "(m35: .53 s on 8, .56 to .77 s on 12): take ray_lc_leaves = 0 (.40 s), or "
        "4, 8, 16 .. GPUs\n",
        D.nr);
  }
  told = true;
  H.nop = LcShare(D);
  // (a node's ranks' sums are a branch of the tree where the ranks are a power of two; a
  // leaf a rank: any order)
  D.np = (each || (D.nr & (D.nr - 1)) == 0) ? LcNode(D.nr, lc_node) : D.nr;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcSetBlocks
//! \brief where every MeshBlock's cells are (LcMap), and the faces of all shells

void RadiationVet::LcSetBlocks(LcMade &H) {
  Mesh *pm = pmy_pack->pmesh;
  auto &id = pmy_pack->pmesh->mb_indcs;
  auto &mi = pm->mesh_indcs;
  const int nmb = pmy_pack->nmb_thispack;
  LcData &D = *lcs;
  const int i0 = D.i0;
  const bool cub = H.cub, box = H.box;
  const int nsh = H.nsh, n1 = H.n1, n2 = H.n2, n3f = H.n3f;
  D.rf.assign(D.n1 + 1, 0.0);
  D.tf.assign(n2 + 1, 0.0);
  // the MeshBlocks of all ranks: where their cells are
  LcMap &P = D.mp;
  P.nx1 = id.nx1; P.nx2 = id.nx2; P.nx3 = id.nx3; P.i0 = i0;
  P.row = DvceArray2D<int>("lc_grow", nsh/id.nx1, 2);
  P.g0 = pmy_pack->gids; P.g1 = P.g0 + nmb;
  P.gid = DvceArray1D<int>("lc_gid", pm->nmb_total);
  P.org = DvceArray2D<int>("lc_gorg", pm->nmb_total, 4);
  P.base = DvceArray1D<int64_t>("lc_base", pm->nmb_total + 1);
  D.org = DvceArray2D<int>("lc_org", nmb, 5);
  {
    auto gh = Kokkos::create_mirror_view(P.gid);
    auto go = Kokkos::create_mirror_view(P.org);
    auto bh = Kokkos::create_mirror_view(P.base);
    auto oh = Kokkos::create_mirror_view(D.org);
    auto rh = Kokkos::create_mirror_view(P.row);
    for (int r = 0, a = 0; r < nsh/id.nx1; ++r) {
      const int f = pm->LayF(r);
      rh(r,0) = a;
      rh(r,1) = n2/f/id.nx2;
      a += rh(r,1)*(n3f/H.F3(f)/id.nx3);
    }
    Kokkos::deep_copy(P.row, rh);
    P.dv = DvceArray2D<int>("lc_gdv", 3, std::max({n1, n2, n3f}));
    auto dh = Kokkos::create_mirror_view(P.dv);
    for (int q = 0; q < static_cast<int>(dh.extent(1)); ++q) {
      dh(0,q) = std::min((q + i0)/id.nx1, nsh/id.nx1 - 1);
      dh(1,q) = q/id.nx2;
      dh(2,q) = q/id.nx3;
    }
    Kokkos::deep_copy(P.dv, dh);
    bh(0) = 0;
    for (int g = 0; g < pm->nmb_total; ++g) {
      auto &l = pm->lloc_eachmb[g];
      // (cs: the panels one after the other along x3)
      const int l3 = l.lx3 + (cub ? l.panel*(mi.nx3/pm->LayF(l.lx1)/id.nx3) : 0);
      gh(rh(l.lx1,0) + l3*rh(l.lx1,1) + l.lx2) = g;
      const int a = l.lx1*id.nx1 - i0;
      go(g,0) = std::max(a, 0);
      go(g,1) = l.lx2*id.nx2;
      go(g,2) = l3*id.nx3;
      go(g,3) = std::max(a + id.nx1 - go(g,0), 0);
      bh(g+1) = bh(g) + static_cast<int64_t>(go(g,3))*id.nx2*id.nx3;
      if (g >= P.g0 && g < P.g1) {
        oh(g-P.g0,0) = a; oh(g-P.g0,1) = go(g,1); oh(g-P.g0,2) = go(g,2);
        oh(g-P.g0,3) = n2/pm->LayF(l.lx1); oh(g-P.g0,4) = n3f/H.F3(pm->LayF(l.lx1));
      }
    }
    Kokkos::deep_copy(P.gid, gh); Kokkos::deep_copy(P.org, go);
    Kokkos::deep_copy(P.base, bh); Kokkos::deep_copy(D.org, oh);
    for (int r = 0; r < D.nr; ++r) {D.rb.push_back(bh(pm->gids_eachrank[r]));}
    D.rb.push_back(bh(pm->nmb_total));
  }
  // the radial faces of all shells (each from the one MeshBlock that names it first)
  {
    std::vector<Real> x(nsh + 1, -std::numeric_limits<Real>::max());
    auto xf = Kokkos::create_mirror_view_and_copy(
        HostMemSpace(), box ? vgd_sx1f : pmy_pack->pcoord->xx1f);
    for (int m = 0; m < nmb; ++m) {
      const int a = pm->lloc_eachmb[P.g0 + m].lx1*id.nx1;
      for (int i = 0; i <= id.nx1; ++i) {
        x[a+i] = std::max(x[a+i], static_cast<Real>(xf(m, id.is + i)));
      }
    }
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, x.data(), nsh + 1, MPI_ATHENA_REAL, MPI_MAX,
                  MPI_COMM_WORLD);
#endif
    for (int i = 0; i <= D.n1; ++i) {D.rf[i] = x[i0 + i];}
    H.rfa.assign(x.begin(), x.end());
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcSetStarts
//! \brief where lines start: the shells of the tangent families, the core lines' face

void RadiationVet::LcSetStarts(LcMade &H) {
  Mesh *pm = pmy_pack->pmesh;
  auto &id = pmy_pack->pmesh->mb_indcs;
  LcData &D = *lcs;
  const int i0 = D.i0;
  const bool box = H.box;
  const int nsh = H.nsh, n1 = H.n1;
  auto &rfa = H.rfa;
  lc::Starts &rg = H.rg;
  if (!box) {   // the shells where a family of tangents starts (lc::Edges)
    lc_rfa = rfa;
    if (!lc_rimk) {LcRimMove();}
    for (int i : lc_rim) {if (i > i0 && i < i0 + n1) {rg.edge.push_back(i - i0);}}
    D.rim = lc_rim;
    rg.wm = 0.5*SQR(lc_ang);
  }
  // under a ray cut the core lines hang on a face of a ladder above the base, so that a
  // moved base draws no line anew until it passes the next one (lc::Starts): the faces
  // nearest to r_top cos(ang)^(2 n), each between two shells of one layer.  It is the
  // next one up and of the base alone: lines that depended on where the base was before
  // would give another answer at the same base
  if (!box && cln_rcut_on && lc_faces.empty()) {
    auto same = [&](const int i) {return pm->LayF((i - 1)/id.nx1) == pm->LayF(i/id.nx1);};
    for (int n = 1; ; ++n) {
      const Real r = rfa[nsh]*pow(cos(lc_ang), 2*n);
      if (r < rfa[0]) {break;}
      int i = std::lower_bound(rfa.begin(), rfa.end(), r) - rfa.begin();
      if (i > 0 && r - rfa[i-1] < rfa[i] - r) {--i;}
      while (i > 0 && i < nsh && !same(i)) {++i;}
      if (i > 0 && i < nsh && (lc_faces.empty() || i < lc_faces.front())) {
        lc_faces.insert(lc_faces.begin(), i);
      }
    }
  }
  if (cln_rcut_on) {
    const int nk = lc_faces.size();
    int q = 0;
    while (q < nk && lc_faces[q] < i0 + 2) {++q;}
    rg.hang = (q < nk) ? lc_faces[q] - i0 : 0;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcSetHost
//! \brief the mesh as the host's lines see it: sphere, cube, box

void RadiationVet::LcSetHost(LcMade &H) {
  Mesh *pm = pmy_pack->pmesh;
  auto &id = pmy_pack->pmesh->mb_indcs;
  auto &ms = pm->mesh_size;
  LcData &D = *lcs;
  const int i0 = D.i0;
  const bool box = H.box, flat = H.flat;
  const int n1 = H.n1, n2 = H.n2, n3f = H.n3f, fm = H.fm;
  auto &Mb = H.Mb;
  lc::Mesh &M = H.M;
  lc::MeshCs &Mc = H.Mc;
  M.n1 = n1; M.n2 = n2; M.n3 = n3f; M.m = fm;
  for (int i = 0; i < n1 && pm->layered; ++i) {M.f.push_back(pm->LayF((i0 + i)/id.nx1));}
  Mc.n1 = n1; Mc.n2 = n2; Mc.n3 = n3f; Mc.f = M.f; Mc.rf = D.rf;
  Mc.N2 = n2/2; Mc.h = 0.5*M_PI/n2;
  for (int j = 0; j <= n2/2; ++j) {
    Mc.tn.push_back(j == n2/2 ? 1.0 : tan(0.25*M_PI*(2.0*j)/n2));
  }
  M.ta = ms.x2min;
  M.dt = (ms.x2max - ms.x2min)/n2;
  M.dp = (flat && !box) ? LcColumn() : (ms.x3max - ms.x3min)/n3f;
  M.rf = D.rf;
  Mb.h[0] = M.dt; Mb.h[1] = M.dp;
  Mb.f = M.f; Mb.rf = D.rf;
  for (int j = 0; j <= n2; ++j) {
    D.tf[j] = ms.x2min + j*M.dt;
    M.cf.push_back(cos(D.tf[j]));
  }
  M.tf = D.tf;
  M.wt[0] = H.wt[0]; M.wt[1] = H.wt[1];
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcSetLines
//! \brief the set of lines, each rank its share, their records on every rank

void RadiationVet::LcSetLines(LcMade &H) {
  LcData &D = *lcs;
  const bool cub = H.cub, box = H.box;
  auto &M = H.M;
  LcBaseSet(box);
  if (!box) {
    lc_set[2] = lc_nta;
    if (lc_nta == 0) {
      // As many azimuths that a line stands for the same solid angle in every mesh.  Seen
      // from a cell at the angle mu to the radius a family w = d ln r wide takes 2 pi
      // w/mu: 4 azimuths for the ladder's, more where shells are thicker than that, up to
      // lines lc_ang apart
      const Real fd = SQR(lc_ang)/8.0;
      int nf = 1;
      for (int i = M.n1 - 1; i > 0; --i) {nf += lc::Step(M.rf, fd, i) ? 1 : 0;}
      const Real w = log(M.rf[M.n1]/M.rf[0])/nf;
      lc_set[2] = 4*static_cast<int>(lround(std::min(2.0*M_PI/lc_ang,
                                      std::max(4.0, 4.0*w/fd))/4.0));
    }
  }
  const int nth = H.nth =
      std::min(std::max(1u, std::thread::hardware_concurrency()/D.nr), 16u);
  // Every rank makes its share of the lines to count their crossings and forgets them; a
  // line's record (lc::Line) is on every rank, its crossings on the one that walks it
  auto share = [&](std::vector<lc::Line> &v) {
#if MPI_PARALLEL_ENABLED
    if (D.nr > 1) {   // (the records of the other ranks' lines are zeros)
      char *x = reinterpret_cast<char *>(v.data());
      const size_t n = v.size()*sizeof(lc::Line), mx = size_t{1} << 30;
      for (size_t a = 0; a < n; a += mx) {
        MPI_Allreduce(MPI_IN_PLACE, x + a, static_cast<int>(std::min(mx, n - a)),
                      MPI_BYTE, MPI_BOR, MPI_COMM_WORLD);
      }
    }
#else
    (void) v;
#endif
  };
  auto make = [&](const auto &m) {
    auto v = lc::Build(m, lc_set[0], lc_set[1], lc_set[2], nth, H.rg, D.me, D.nr);
    share(v);
    // (starts in the finer cells of a coarser shell: none)
    v.erase(
        std::remove_if(v.begin(), v.end(), [](const lc::Line &l) {return l.ns == 0;}),
        v.end());
    for (size_t l = 0; l < v.size(); ++l) {v[l].id = l;}
    return v;
  };
  auto &all = H.all;
  if (box) {
    all = lc::BoxLines(H.Mb, lc_set[0], lc_set[1], nth, nullptr, D.me, D.nr).ln;
    share(all);
  } else {
    all = cub ? make(H.Mc) : make(M);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcSetSlots
//! \brief the cells held: a shell's slots, the faces kept beside them, the lanes' tables

void RadiationVet::LcSetSlots(LcMade &H) {
  LcData &D = *lcs;
  const bool cub = H.cub, box = H.box, flat = H.flat;
  const int n1 = H.n1, n2 = H.n2, n3f = H.n3f, n3 = H.n3, fm = H.fm;
  auto &M = H.M;
  // the slots, the rows (i, j) and the layers' face frames
  auto &sl = H.sl;
  auto &fr = H.fr, &lof = H.lof;
  fr.assign(2*fm, -1);
  int &nrw = H.nrw, &nro = H.nro;
  for (int i = 0; i <= n1; ++i) {
    LcShell h = {static_cast<int>(sl.size()), nrw, 1, 0, 0, {-1, -1}, -1, -1};
    if (i < n1) {
      const int F = M.F(i);
      h.u = fm/F; h.n2 = n2/F; h.n3 = n3f/H.F3(F);
      // (cs: every slot its own areas and frames)
      // (Cartesian: u by u slots with one row of areas, frames)
      const int nj = cub ? h.n2/2 : (box ? h.u : h.n2), nk = cub ? nj : (flat ? 1 : h.u);
      const int no = cub ? nj*nk : (box ? 1 : nj);
      if (cub) {h.u = 1;}
      if (fr[F] < 0) {
        fr[F] = nro;
        nro += no;
        lof.push_back(F);
      }
      for (int j = 0; j < nj; ++j) {
        for (int k = 0; k < nk; ++k) {
          const int r = cub ? j*nk + k : (box ? 0 : j);
          sl.push_back({i, j, k, nrw + r, fr[F] + r});
        }
      }
      nrw += no;
      for (int f = 0; f < 2; ++f) {
        const int o = i + 2*f - 1;
        if (o >= 0 && o < n1 && M.F(o) > F) {
          h.ld[f] = D.nld;
          D.nld += nj*nk;
        }
      }
    }
    D.hs.push_back(h);
  }
  D.nct = D.hs[1].c0;
  D.nbu = D.nct + D.nld;
  std::vector<int> hc;
  for (int i = 0; i < n1; ++i) {
    LcShell &h = D.hs[i];
    D.hz.push_back(hc.size());
    if (i == n1 - 1 || M.F(i+1) > M.F(i)) {
      h.hr = D.nbu + hc.size();
      for (int q = h.c0; q < D.hs[i+1].c0; ++q) {hc.push_back(q);}
    }
    if (cub) {   // (the last xi faces, the last eta faces)
      const int nh = h.n2/2, nc = sl.size();
      h.ht = D.nbu + hc.size();
      for (int k = 0; k < nh; ++k) {hc.push_back(nc + h.c0 + (nh - 1)*nh + k);}
      for (int j = 0; j < nh; ++j) {hc.push_back(2*nc + h.c0 + j*nh + nh - 1);}
    }
    if (box && (D.ce.op[0] || D.ce.op[1])) {   // (the last x2 faces, the last x3 faces)
      const int u = h.u, v = flat ? 1 : u, nc = sl.size();
      h.ht = D.nbu + hc.size();
      for (int k = 0; k < v && D.ce.op[0]; ++k) {hc.push_back(nc + h.c0 + (u - 1)*v + k);}
      for (int j = 0; j < u && D.ce.op[1]; ++j) {hc.push_back(2*nc + h.c0 + j*v + v - 1);}
    }
    if (H.wt[1] != 0) {
      h.ht = D.nbu + hc.size();
      for (int k = 0; k < h.u; ++k) {hc.push_back(sl.size() + h.c0 + (h.n2 - 1)*h.u + k);}
    }
  }
  D.hz.push_back(hc.size());
  D.nbu += hc.size();
  Put(D.hc, "lc_hc", hc);
  D.ce.n = n3;
  Put(D.ce.sh, "lc_sh", D.hs); Put(D.ce.sl, "lc_sl", sl);
  if (cub) {
    const lc::CsLanes &G = lc::MeshCs::Lanes();
    std::vector<unsigned char> gr(1152);
    D.la = DvceArray2D<Real>("lc_la", 24, 9);
    auto la_h = Kokkos::create_mirror_view(D.la);
    for (int a = 0; a < 24; ++a) {
      for (int b = 0; b < 24; ++b) {
        gr[24*a+b] = G.mul[a][b];
        gr[576+24*a+b] = G.div[a][b];
      }
      for (int b = 0; b < 9; ++b) {la_h(a,b) = G.L[a][b/3][b%3];}
    }
    Kokkos::deep_copy(D.la, la_h);
    Put(D.ce.gr, "lc_gr", gr);
    for (int f = 0; f < 4; ++f) {D.ce.ov[f] = G.over[f];}
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcSetOwn
//! \brief the lines dealt to the leaves and ranks; this rank's crossings

void RadiationVet::LcSetOwn(LcMade &H) {
  LcData &D = *lcs;
  const bool cub = H.cub, box = H.box;
  const int n3 = H.n3, nth = H.nth;
  auto &all = H.all;
  size_t &nsg = H.nsg;
  for (auto &l : all) {l.s0 = nsg; nsg += l.ns;}
  D.nsg = nsg; D.nc = H.sl.size(); D.w = all[0].wd;
  const int nlg = all.size();
  auto &lf = H.lf;
  std::vector<int> od;   // the lines as they are dealt
  {
    if (nlg < D.ng) {LcFatal("fewer lines than leaves");}
    D.lns.clear();
    for (const auto &l : all) {D.lns.push_back(l.ns);}
    D.nru = LcDeal(D.lns, nsg, n3, D.ng, od, lf);
    std::vector<lc::Line> T;
    T.reserve(nlg);
    size_t n = 0;
    for (int l : od) {
      T.push_back(all[l]);
      T.back().s0 = n;
      n += all[l].ns;
    }
    std::swap(all, T);
  }
  lf.push_back(nlg);
  H.lf0 = D.lo[D.me];
  H.nlf = D.lo[D.me+1] - H.lf0;
  for (int r = 0; r <= D.nr; ++r) {D.lr.push_back(lf[D.lo[r]]);}
  const int la = H.la = D.lr[D.me], nl = H.nl = D.lr[D.me+1] - la;
  D.lid.assign(od.begin() + la, od.begin() + la + nl);
  const size_t s1 = all[la].s0;
  const size_t nw = H.nw = all[la+nl-1].s0 + all[la+nl-1].ns - s1;
  const std::vector<lc::Line> mine(all.begin() + la, all.begin() + la + nl);
  // (the own lines, segments from 0 on)
  lc::Set &S = H.S;
  S = box ? lc::BoxLines(H.Mb, lc_set[0], lc_set[1], nth, &mine) :
               cub ? lc::Segments(H.Mc, nth, mine) : lc::Segments(H.M, nth, mine);
  if (cub) {lc::BandPaths(H.Mc, S);} else if (!box) {lc::BandPaths(H.M, S);}
  // dbg_lc_edge: segments of no line before the own ones, so many that the held light's
  // place 2^32 is in the middle of the own ones (a small run then sees what a large one
  // does)
  const int no = H.no = lc_edge ? static_cast<int>((int64_t{1} << 31)/n3 -
                                             static_cast<int64_t>(nw/2)) : 0;
  if (no < 0) {LcFatal("dbg_lc_edge: the lines hold 2^32 numbers without it");}
  const size_t ns = H.ns = nw + no;
  D.nl = nl; D.ns = ns; D.sa = s1; D.no = no;
  {   // what the kernels and tables count in 32 bits (all else in 64)
    const int64_t n_ = n3;
    const std::pair<const char *, int64_t> q[] = {
      {"crossings of this rank's lines, two ways", 2*static_cast<int64_t>(ns)},
      {"line ends x lanes", 2*static_cast<int64_t>(nlg)*n_},
      {"cells held x lanes", static_cast<int64_t>(H.sl.size())*n_},
      {"entering light's slots x lanes x 5", 5*static_cast<int64_t>(D.nbu)*n_}};
    for (auto &x : q) {
      if (x.second > std::numeric_limits<int>::max()) {
        LcFatal(
            std::string(x.first) + ": " + std::to_string(x.second) + " is more than " +
            "the 2^31 - 1 a 32-bit count holds; fewer lines (ray_lc_ang, ray_lc_n) "
            "or, for this rank's, more ranks");
      }
    }
  }
}

}  // namespace radvet
