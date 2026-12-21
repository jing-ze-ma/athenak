//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_fvc_cs.cpp
//! \brief rad_vet/ray_fvc on the cubed sphere with ray_local's 126 local-frame directions:
//! the same pass as the slab and sp (sc_fvc_pass.inc), with the cs geometry hooks
//! (FvcGeoCs):
//!  - the cell: FvcCellCs (r spheres, lateral great-circle planes), built on panel 0 for
//!    every panel (the panels are rotation-equivalent: a cell's local-frame geometry
//!    depends on its (i, j, k) only), its vector areas in its local frame
//!    (FvcCellLocal; frame ScLocCsFrame: e_r, the b tangent, e_r x b: as sp's); the pairs on the
//!    fly (FvcCellPairs), centroids logical, as sp;
//!  - entry / exit by the exact projections (kAll, as sp); grazing against-order entries
//!    lagged (owner #3 decision A);
//!  - lateral entries inside a panel through the interior composite tables (built from
//!    panel 0, FvcRemapBuildCs: C+ = M1 M0, C- = M3 M2, same-octant part in-pass, the
//!    rest from the upwind cell's X^n, lagged);
//!  - a panel seam (always a block and a tile boundary): the neighbour's own exit plane
//!    (its face, its axis, its directions) read in step (1) through the seam's composite
//!    row into this cell's frame (kSeam hooks): the in-order exits of the neighbour from
//!    its plane, the rest from its X^n (lagged);
//!  - booking (line-3c, 12-20): density per unit of the rows' face area (DivW: pcoord's
//!    x1 area ae0, the cs lateral areas cln_ga), momentum in CARTESIAN components; a
//!    panel seam's face computed ONCE: each side books only its own exits (the upwind
//!    owner), ScFvcCsSeam then writes outflow(me) - outflow(neighbour) into both sides'
//!    slots (equal and opposite: the old seam leak cured by construction);
//!  - tile colours: a global greedy colouring of the cube surface's tiles (the corner
//!    tiles of three panels touch in threes: two colours cannot work) plus the x1 tile
//!    index, so no face, seams included, joins two tiles of one colour (checked);
//!  - Doppler: Gamma from the Cartesian n = E^T l.
//! Stage 1 as the slab and sp: on-rank MeshBlocks, one x1 level (no layered rows).

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <set>
#include <string>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "coordinates/cubed_sphere.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/closure/rays/sc_band.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"
#include "rad_vet/closure/rays/sc_local.hpp"
#include "rad_vet/closure/rays/sc_loc_frame.hpp"
#include "rad_vet/closure/rays/sc_fvc_geo.hpp"
#include "rad_vet/closure/rays/sc_fvc_piece.hpp"
#include "rad_vet/closure/rays/sc_fvc_remap.hpp"
#include "rad_vet/closure/rays/sc_fvc_common.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"

namespace radvet {

namespace {
[[noreturn]] void ScFatal(const std::string &msg) {
  ScFatalAt(__FILE__, "<rad_vet>/ray_fvc (cubed sphere): ", msg);
}

// the frame of panel p's cell (jg, kg) of np: rows e_r, e_1, e_r x e_1 (ScLocCsFrame at
// the equiangular centre, as sc_cs_setup's cen and FvcCsCellFrame)
KOKKOS_INLINE_FUNCTION
void FvcCsFrameAt(const int p, const int np, const int jg, const int kg, Real e[3][3]) {
  const Real q4 = 0.25*M_PI, h = 0.5*M_PI/np;
  Real r[3];
  cubed_sphere::PanelToCart(p, -q4 + (jg + 0.5)*h, -q4 + (kg + 0.5)*h, r);
  ScLocCsFrame(p, r, e);
}

// the cubed-sphere geometry hooks of the shared pass (sc_fvc_pass.inc)
struct FvcGeoCs {
  static constexpr bool kAll = true;    // every axis's ring and planes (grazing senses)
  static constexpr bool kSeam = true;   // panel seams
  DvceArray2D<Real> x1f;
  DvceArray2D<int> cb;   // (m, 0) panel, 1 j0, 2 k0 (global first cell), 3..6 the seam
                         // code of lateral face 2..5: fn + 8 rev, -1 none
  DvceArray2D<int> nb;   // fvc_nb
  DvceArray4D<Real> a0, a1, a2;   // the rows' face areas (DivW): x1, x2, x3
  DvceArray1D<int> cmo, cms, cmxo, cmxs, csi;
  DvceArray1D<Real> cmw, cmxw, cq;
  // the lagged lateral inflow's energy scaling (as FvcGeoSp): me(b*126 + e) per reader
  // row block b (table*2 + side), csw the reader's b across a seam per (panel, face, t)
  static constexpr bool kRho = true;
  DvceArray1D<Real> me;
  DvceArray1D<int> csw;
  int np = 1, wb = 0, bko = 0, bjo = 0, nx2 = 1, nx3 = 1;
  struct Cell {
    FvcCell cl;      // local-frame vector areas (panel 0's equivalent cell)
    Real e[3][3];    // the cell's frame (Cartesian rows): Doppler, momentum
    Real ia[6];      // 1/(the rows' face area)
    Real hw[3];      // physical widths along x1, x2, x3 (V / mean lateral area)
    int p, jg, kg;
    int sm;          // bit F: lateral face F is a panel seam
    Real bq[4];      // faces 2..5: the half-range flux factor c of this cell's frame
                     // (FvcHalfFlux; the remap's flux measure c w |mu|, as FvcGeoSp)
  };
  KOKKOS_INLINE_FUNCTION
  void CellInit(const int m, const int i, const int, const int jb, const int kb,
                Cell &c) const {
    c.p = cb(m,0);
    c.jg = cb(m,1) + (jb - wb);
    c.kg = cb(m,2) + (kb - wb);
    const Real r1 = x1f(m,i), r2 = x1f(m,i+1);
    FvcCell c0;
    FvcCellCs(0, r1, r2, FvcCsTan(c.jg, np), FvcCsTan(c.jg + 1, np), FvcCsTan(c.kg, np),
              FvcCsTan(c.kg + 1, np), c0);
    Real e0[3][3];
    FvcCsFrameAt(0, np, c.jg, c.kg, e0);
    FvcCellLocal(c0, e0, c.cl);
    FvcCsFrameAt(c.p, np, c.jg, c.kg, c.e);
    const int km = kb + bko, jm = jb + bjo;
    const Real ar[6] = {a0(m,km,jm,i), a0(m,km,jm,i+1), a1(m,km,jm,i), a1(m,km,jm+1,i),
                        a2(m,km,jm,i), a2(m,km+1,jm,i)};
    for (int f = 0; f < 6; ++f) {c.ia[f] = (ar[f] > 0.0) ? 1.0/ar[f] : 0.0;}
    auto nrm = [&](const int f) {
      return sqrt(SQR(c.cl.a[f][0]) + SQR(c.cl.a[f][1]) + SQR(c.cl.a[f][2]));
    };
    c.hw[0] = r2 - r1;
    c.hw[1] = c.cl.vol/(0.5*(nrm(2) + nrm(3)));
    c.hw[2] = c.cl.vol/(0.5*(nrm(4) + nrm(5)));
    c.sm = ((c.jg == 0) ? 4 : 0) | ((c.jg == np - 1) ? 8 : 0) |
           ((c.kg == 0) ? 16 : 0) | ((c.kg == np - 1) ? 32 : 0);
    // (cq per table: [s -> t: s cell, t cell, t -> s: s cell, t cell]; inside a panel the
    // cell is its low faces' t and its high faces' s; a seam: its side as built, csi)
    for (int F = 2; F < 6; ++F) {
      const int s = F & 1, ix = (F < 4) ? c.jg : c.kg, al = (F < 4) ? c.kg : c.jg;
      int tab, side;
      if ((c.sm >> F) & 1) {
        const int v = csi((c.p*4 + F - 2)*np + al);
        tab = v >> 1; side = (v & 1) ? 0 : 1;
      } else {
        tab = (F < 4) ? FvcRemapCsX2(np, ix + s, al) : FvcRemapCsX3(np, ix + s, al);
        side = 1 - s;
      }
      c.bq[F - 2] = cq(4*tab + side);
    }
  }
  KOKKOS_INLINE_FUNCTION void CellK(const int, const int, Cell &) const {}   // (kPcK 3: unused)
  KOKKOS_INLINE_FUNCTION Real Hw(const Cell &c, const int a) const {return c.hw[a];}
  KOKKOS_INLINE_FUNCTION
  void Cart(const Cell &c, const Real nv[3], Real n[3]) const {
    ScLocToCart(nv[0], nv[1], nv[2], c.e, n);
  }
  KOKKOS_INLINE_FUNCTION
  void CartAt(const int m, const int k, const int j, const Real l0, const Real l1,
              const Real l2, Real n[3]) const {
    Real e[3][3];
    FvcCsFrameAt(cb(m,0), np, cb(m,1) + (j - wb), cb(m,2) + (k - wb), e);
    ScLocToCart(l0, l1, l2, e, n);
  }
  KOKKOS_INLINE_FUNCTION
  void Cls(const Cell &c, const Real nva[3], const int *, signed char cls[6]) const {
    Real p[6];
    FvcFaceProj(c.cl, nva, p);
    for (int f = 0; f < 6; ++f) {cls[f] = (p[f] < 0.0) ? 1 : ((p[f] > 0.0) ? -1 : 0);}
  }
  // flux component through face F per unit of the rows' area, along +axis: (l.a_F)/A_F;
  // a panel seam's face: the cell's own exits only (the upwind owner; ScFvcCsSeam adds
  // the neighbour's)
  KOKKOS_INLINE_FUNCTION
  Real Mu(const Cell &c, const int F, const Real nv[3]) const {
    const Real pr = nv[0]*c.cl.a[F][0] + nv[1]*c.cl.a[F][1] + nv[2]*c.cl.a[F][2];
    if (((c.sm >> F) & 1) && !(pr > 0.0)) {return 0.0;}
    return ((F & 1) ? pr : -pr)*c.ia[F]*((F < 2) ? 1.0 : c.bq[F - 2]);
  }
  // the momentum slots' normal component: (l.a_F)/A_F with the seam's own-exits rule
  // (line-3c: HrPi's cs rows divide the Cartesian momentum by the same area as the
  // energy row), WITHOUT the half-range factor c (bq, Mu's one-way energy measure): the
  // momentum is a second moment, sum_d w_d (l.a) l = a/3 over the set (any rotation) and,
  // the set being antipodal, a/6 over each half range exactly, so uniform light books
  // K a_F/A_F inside a panel and across a seam (both sides' own exits); with c it booked
  // c K a_F/A_F (cs uniform_wF 1.7e-3; sp drops c alike)
  KOKKOS_INLINE_FUNCTION
  Real MuP(const Cell &c, const int F, const Real nv[3], const Real *) const {
    const Real pr = nv[0]*c.cl.a[F][0] + nv[1]*c.cl.a[F][1] + nv[2]*c.cl.a[F][2];
    if (((c.sm >> F) & 1) && !(pr > 0.0)) {return 0.0;}
    return ((F & 1) ? pr : -pr)*c.ia[F];
  }
  // momentum: Cartesian components (line-3c: HrPi's rows are Cartesian)
  KOKKOS_INLINE_FUNCTION
  void Mom(const Cell &c, const int, const Real nv[3], Real mc[3]) const {
    ScLocToCart(nv[0], nv[1], nv[2], c.e, mc);
  }
  // the pairs (FvcCellPairs) of panel 0's equivalent cell: they depend on (i, j, k), no
  // tile axis repeats them (kPcK 3: on the fly in the lane); emit(q, g, f, a, l, xi[3]
  // logical, xe[3] physical)
  static constexpr int kPcK = 3;
  template <class Em>
  KOKKOS_INLINE_FUNCTION
  void PairsEach(const Cell &c, const Real *nva, Em &&emit) const {
    FvcPair p[9];
    const int np = FvcCellPairs(c.cl, nva, p);
    for (int q = 0; q < np; ++q) {
      Real xe[3];
      for (int a = 0; a < 3; ++a) {xe[a] = p[q].xe[a]*c.hw[a];}   // (physical offsets)
      emit(q, p[q].g, p[q].f, p[q].a, p[q].l, p[q].xi, xe);
    }
  }
  KOKKOS_INLINE_FUNCTION bool Remap(const int a) const {return a != 0;}
  template <class R, class X>
  KOKKOS_INLINE_FUNCTION
  Real Row(const int b, const R &rl, const X &xl) const {
    Real v = 0.0;
    for (int e = cmo(b); e < cmo(b + 1); ++e) {v += cmw(e)*rl(cms(e));}
    for (int e = cmxo(b); e < cmxo(b + 1); ++e) {v += cmxw(e)*xl(cmxs(e));}
    return v;
  }
  // the interior composite row of target d for the reader's face F (2..5); a seam face:
  // step (1) put the value in this cell's frame already (ring position 0)
  template <class R, class X>
  KOKKOS_INLINE_FUNCTION
  Real Comp(const Cell &c, const int F, const int d, const R &rl, const X &xl) const {
    if ((c.sm >> F) & 1) {return rl(d);}
    const int s = F & 1;
    const int tab = (F < 4) ? FvcRemapCsX2(np, c.jg + s, c.kg)
                            : FvcRemapCsX3(np, c.kg + s, c.jg);
    return Row((tab*2 + s)*127 + d, rl, xl);
  }
  // the seam row's composite block for panel p's face F at along index t
  KOKKOS_INLINE_FUNCTION
  int SeamRow(const int p, const int F, const int t, const int d) const {
    const int v = csi((p*4 + F - 2)*np + t);
    return ((v >> 1)*2 + ((v & 1) ? 1 : 0))*127 + d;   // (reader s: C- = M3 M2, side 1)
  }
  template <class X>
  KOKKOS_INLINE_FUNCTION
  Real CompLag(const Cell &c, const int F, const int d, const X &xl) const {
    if ((c.sm >> F) & 1) {
      return Row(SeamRow(c.p, F, (F < 4) ? c.kg : c.jg, d), xl, xl);
    }
    return Comp(c, F, d, xl, xl);
  }
  // m_e of this cell's direction e for the reader across lateral face Fp (2..5): inside
  // a panel the reader's face is Fp ^ 1 and its row block Comp's (tab, side 1 - s); across
  // a seam the reader's seam row block (csw); 0 on x1 faces
  KOKKOS_INLINE_FUNCTION
  Real MeW(const Cell &c, const int Fp, const int e) const {
    if (Fp < 2) {return 0.0;}
    int b;
    if ((c.sm >> Fp) & 1) {
      b = csw((c.p*4 + Fp - 2)*np + ((Fp < 4) ? c.kg : c.jg));
    } else {
      const int s = Fp & 1;
      const int tab = (Fp < 4) ? FvcRemapCsX2(np, c.jg + s, c.kg)
                               : FvcRemapCsX3(np, c.kg + s, c.jg);
      b = tab*2 + 1 - s;
    }
    return me(b*FvcDirs::kN + e);
  }
  KOKKOS_INLINE_FUNCTION bool Seam(const int m, const int F) const {
    return F >= 2 && cb(m,1 + F) >= 0;
  }
  KOKKOS_INLINE_FUNCTION int SeamFn(const int m, const int F) const {
    return cb(m,1 + F) & 7;
  }
  // a band position (kk, jj) of block m just outside a seam face: the neighbour block's
  // cell (mm, its band kk, jj); false: not across a seam
  KOKKOS_INLINE_FUNCTION
  bool Nbc(const int m, const int ki, const int ji, int &mm, int &kk, int &jj) const {
    int F = -1, t = 0;
    if (ji < wb) {F = 2; t = ki - wb;}
    if (ji >= wb + nx2) {F = 3; t = ki - wb;}
    if (ki < wb) {F = 4; t = ji - wb;}
    if (ki >= wb + nx3) {F = 5; t = ji - wb;}
    if (F < 0 || !Seam(m, F)) {return false;}
    const int code = cb(m,1 + F), fn = code & 7;
    const int nal = (F < 4) ? nx3 : nx2;
    const int tn = (code & 8) ? nal - 1 - t : t;
    mm = nb(m,F);
    if (fn < 4) {
      jj = (fn == 2) ? wb : wb + nx2 - 1;
      kk = wb + tn;
    } else {
      kk = (fn == 4) ? wb : wb + nx3 - 1;
      jj = wb + tn;
    }
    return true;
  }
  template <class R, class X>
  KOKKOS_INLINE_FUNCTION
  Real SeamIn(const int m, const int F, const int jb, const int kb, const int d,
              const R &fre, const X &xne) const {
    const int t = (F < 4) ? cb(m,2) + (kb - wb) : cb(m,1) + (jb - wb);
    return Row(SeamRow(cb(m,0), F, t, d), fre, xne);
  }
};
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvcCsSetup
//! \brief cs: block panels and seams, neighbours, tile colours, the direction set check,
//! the interior and seam composite tables

void RadiationVet::ScFvcCsSetup() {
  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n = vgd_n;
  const int nx1 = indcs.nx1, nx2 = indcs.nx2, nx3 = indcs.nx3;
  const int np = pm->mesh_indcs.nx2;
  if (vgd_locf != 2 || vgd_loc_glob) {
    ScFatal("needs ray_local with the cells' own frames (ray_local_frame not global)");
  }
  if (pm->mesh_indcs.nx3 != np || nx2 != nx3 || np % nx2 != 0 || nx2 < 2) {
    ScFatal("needs mesh nx2 = nx3 per panel and square MeshBlocks dividing it");
  }
  if (fvc_t[1] != fvc_t[2]) {ScFatal("needs square lateral tiles");}
  fvc_cnp = np;
  // the direction set must be the tables' (FvcLocDirs = ScLocSet)
  FvcDirs D;
  FvcLocDirs(D);
  if (n != FvcDirs::kN) {ScFatal("needs the 126 local directions");}
  {
    auto dir_h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_dir);
    double dev = 0.0;
    for (int d = 0; d < n; ++d) {
      for (int c = 0; c < 3; ++c) {dev = std::max(dev, std::fabs(dir_h(d,c) - D.l[d][c]));}
      dev = std::max(dev, std::fabs(dir_h(d,3) - D.w[d]));
    }
    if (dev > 1.0e-12) {ScFatal("the direction set is not ray_local's GLL rings");}
  }
  // blocks: (lx1, panel, lx3, lx2) -> gid
  const int nbj = np/nx2;
  int nb1 = 1;
  for (int g = 0; g < pm->nmb_total; ++g) {
    const LogicalLocation &l = pm->lloc_eachmb[g];
    if (pm->LayF(l.lx1) != 1) {ScFatal("a layered mesh is not in stage 1");}
    if (l.panel < 0 || l.panel > 5 || l.lx2 < 0 || l.lx2 >= nbj || l.lx3 < 0 ||
        l.lx3 >= nbj) {
      ScFatal("unexpected MeshBlock location (panel / lx2 / lx3)");
    }
    nb1 = std::max(nb1, static_cast<int>(l.lx1) + 1);
  }
  std::vector<int> gof(nb1*6*nbj*nbj, -1);
  auto gidx = [&](const int l1, const int p, const int b3, const int b2) {
    return ((l1*6 + p)*nbj + b3)*nbj + b2;
  };
  for (int g = 0; g < pm->nmb_total; ++g) {
    const LogicalLocation &l = pm->lloc_eachmb[g];
    gof[gidx(l.lx1, l.panel, l.lx3, l.lx2)] = g;
  }
  for (const int g : gof) {if (g < 0) {ScFatal("incomplete MeshBlock grid");}}
  const int me = global_variable::my_rank, g0 = pm->gids_eachrank[me];
  RV_REALLOC(fvc_cb, nmb, 7);
  auto cb_h = Kokkos::create_mirror_view(fvc_cb);
  auto nb_h = Kokkos::create_mirror_view(fvc_nb);
  for (int m = 0; m < nmb; ++m) {
    const LogicalLocation &l = pm->lloc_eachmb[g0 + m];
    const int p = l.panel, j0 = l.lx2*nx2, k0 = l.lx3*nx3;
    cb_h(m,0) = p; cb_h(m,1) = j0; cb_h(m,2) = k0;
    nb_h(m,6) = 0;
    // x1
    for (int f = 0; f < 2; ++f) {
      const int q = l.lx1 + ((f == 0) ? -1 : 1);
      nb_h(m,f) = -1;
      if (q < 0 || q >= nb1) {
        if ((f == 0 && ibc_x1min == VET_IBC_REFLECT) ||
            (f == 1 && ibc_x1max == VET_IBC_REFLECT)) {
          ScFatal("a mirror face is not in stage 1");
        }
        continue;
      }
      const int g = gof[gidx(q, p, l.lx3, l.lx2)];
      fvc_nbg[m*6 + f] = g;
      fvc_nbf[m*6 + f] = f ^ 1;
      nb_h(m,f) = (pm->rank_eachmb[g] != me) ? -2 : g - g0;
    }
    // lateral: inside the panel, or across a seam (FvcCsAcross at the face's first cell)
    for (int f = 2; f < 6; ++f) {
      cb_h(m,1 + f) = -1;
      int b2 = l.lx2, b3 = l.lx3;
      if (f == 2) {--b2;} else if (f == 3) {++b2;} else if (f == 4) {--b3;} else {++b3;}
      if (b2 >= 0 && b2 < nbj && b3 >= 0 && b3 < nbj) {
        nb_h(m,f) = gof[gidx(l.lx1, p, b3, b2)];
      } else {
        const int j = (f == 2) ? j0 : ((f == 3) ? j0 + nx2 - 1 : j0);
        const int k = (f == 4) ? k0 : ((f == 5) ? k0 + nx3 - 1 : k0);
        int pn, jn, kn, fn;
        bool rev;
        FvcCsAcross(p, np, j, k, f, pn, jn, kn, fn, rev);
        // (with rev the first cell maps to the far end of the neighbour's face)
        nb_h(m,f) = gof[gidx(l.lx1, pn, kn/nx3, jn/nx2)];
        cb_h(m,1 + f) = fn + (rev ? 8 : 0);
      }
      const int g = nb_h(m,f);
      // (a remote neighbour: a halo record, FvcHaloSetup; its face toward me)
      fvc_nbg[m*6 + f] = g;
      fvc_nbf[m*6 + f] = (f >= 2 && cb_h(m,1 + f) >= 0) ? (cb_h(m,1 + f) & 7) : (f ^ 1);
      nb_h(m,f) = (pm->rank_eachmb[g] != me) ? -2 : g - g0;
    }
  }
  Kokkos::deep_copy(fvc_cb, cb_h);
  Kokkos::deep_copy(fvc_nb, nb_h);
  // tile colours: a greedy colouring of the lateral tile graph of the cube surface
  // (global tile (panel, TJ, TK), fixed order: layout-invariant), plus the x1 tile index
  {
    const int ntl = np/fvc_t[1];   // tiles per panel edge
    auto tid = [&](const int p, const int tj, const int tk) {return (p*ntl + tk)*ntl + tj;};
    std::vector<std::set<int>> adj(6*ntl*ntl);
    const int tl = fvc_t[1];
    for (int p = 0; p < 6; ++p) {
      for (int tk = 0; tk < ntl; ++tk) {
        for (int tj = 0; tj < ntl; ++tj) {
          const int me_t = tid(p, tj, tk);
          for (int f = 2; f < 6; ++f) {
            for (int u = 0; u < tl; ++u) {   // (each cell along the tile's face)
              int j, k;
              if (f < 4) {j = (f == 2) ? tj*tl - 1 : (tj + 1)*tl; k = tk*tl + u;
              } else {k = (f == 4) ? tk*tl - 1 : (tk + 1)*tl; j = tj*tl + u;}
              int q = p, jn = j, kn = k;
              if (j < 0 || j >= np || k < 0 || k >= np) {
                const int jc = std::min(std::max(j, 0), np - 1);
                const int kc = std::min(std::max(k, 0), np - 1);
                int fn;
                bool rev;
                FvcCsAcross(p, np, jc, kc, f, q, jn, kn, fn, rev);
              }
              const int o = tid(q, jn/tl, kn/tl);
              if (o != me_t) {adj[me_t].insert(o); adj[o].insert(me_t);}
            }
          }
        }
      }
    }
    std::vector<int> lc(adj.size(), -1);
    int K = 1;
    for (size_t t = 0; t < adj.size(); ++t) {
      int c = 0;
      for (;; ++c) {
        bool used = false;
        for (const int o : adj[t]) {if (lc[o] == c) {used = true; break;}}
        if (!used) {break;}
      }
      lc[t] = c;
      K = std::max(K, c + 1);
    }
    K = std::max(K, 2);
    for (size_t t = 0; t < adj.size(); ++t) {   // (check: no face joins one colour)
      for (const int o : adj[t]) {
        if (lc[o] == lc[t]) {ScFatal("tile colouring: a face joins two tiles of one colour");}
      }
    }
    RV_REALLOC(fvc_tcl, nmb*fvc_ntile);
    auto tcl_h = Kokkos::create_mirror_view(fvc_tcl);
    for (int m = 0; m < nmb; ++m) {
      const LogicalLocation &l = pm->lloc_eachmb[g0 + m];
      for (int T = 0; T < fvc_ntile; ++T) {
        const int Tc[3] = {T % fvc_nt[0], (T/fvc_nt[0]) % fvc_nt[1],
                           T/(fvc_nt[0]*fvc_nt[1])};
        const int tj = l.lx2*fvc_nt[1] + Tc[1], tk = l.lx3*fvc_nt[2] + Tc[2];
        const int t1 = l.lx1*fvc_nt[0] + Tc[0];
        tcl_h(m*fvc_ntile + T) = (lc[tid(l.panel, tj, tk)] + t1) % K;
      }
    }
    Kokkos::deep_copy(fvc_tcl, tcl_h);
    fvc_ncol = K;
    // (every block's, for the halo's lists of a remote neighbour: FvcHaloLists)
    for (int g = 0; g < pm->nmb_total; ++g) {
      const LogicalLocation &l = pm->lloc_eachmb[g];
      for (int T = 0; T < fvc_ntile; ++T) {
        const int Tc[3] = {T % fvc_nt[0], (T/fvc_nt[0]) % fvc_nt[1],
                           T/(fvc_nt[0]*fvc_nt[1])};
        const int tj = l.lx2*fvc_nt[1] + Tc[1], tk = l.lx3*fvc_nt[2] + Tc[2];
        const int t1 = l.lx1*fvc_nt[0] + Tc[0];
        fvc_tclg[static_cast<size_t>(g)*fvc_ntile + T] = (lc[tid(l.panel, tj, tk)] + t1) % K;
      }
    }
  }
  // the tables: interior faces (panel 0, any panel), then one per seam face
  FvcRemapHost H;
  FvcRemapBuildCs(D, np, H);
  const int nint = 2*(np - 1)*np;
  // each seam table's faces: of its s cell (fs) and its t cell (ft), as built
  std::vector<int> sfs, sft;
  for (int p = 0; p < 6; ++p) {
    for (int f = 2; f < 6; ++f) {
      for (int a = 0; a < np; ++a) {
        const int j = (f == 2) ? 0 : ((f == 3) ? np - 1 : a);
        const int k = (f == 4) ? 0 : ((f == 5) ? np - 1 : a);
        int pn, jn, kn, fn;
        bool rev;
        FvcCsAcross(p, np, j, k, f, pn, jn, kn, fn, rev);
        if (pn < p) {continue;}
        sfs.push_back(f);
        sft.push_back(fn);
      }
    }
  }
  if (nint + static_cast<int>(sfs.size()) != H.ntab) {ScFatal("seam table count");}
  // composites C+ = M1 M0 (s -> t), C- = M3 M2 (t -> s).  Split: an interior face reads
  // the in-pass ring (same octant as d) + the rest lagged; a seam reads the neighbour's
  // plane, which holds its in-order exits through that face, + the rest lagged
  const int ntab = H.ntab, N = FvcDirs::kN;
  int oct[FvcDirs::kN];
  for (int d = 0; d < N; ++d) {oct[d] = FvcOctantH(D.l[d]);}
  std::vector<int> mo, mxo, ms, mxs;
  std::vector<double> mw, mxw;
  std::vector<double> row(N);
  auto ent = [&](const int tab, const int mt, const int d, auto &&f) {
    const int b = (tab*4 + mt)*127 + d;
    for (int e = H.off[b]; e < H.off[b + 1]; ++e) {f(H.src[e], H.wt[e]);}
    for (int e = H.xoff[b]; e < H.xoff[b + 1]; ++e) {f(H.xsrc[e], H.xwt[e]);}
  };
  for (int tab = 0; tab < ntab; ++tab) {
    for (int s = 0; s < 2; ++s) {
      const int mA = (s == 0) ? 0 : 2, mB = (s == 0) ? 1 : 3;
      const int fsrc = (tab < nint) ? -1 : ((s == 0) ? sfs[tab - nint] : sft[tab - nint]);
      for (int d = 0; d < N; ++d) {
        std::fill(row.begin(), row.end(), 0.0);
        ent(tab, mB, d, [&](const int f, const double wB) {
          ent(tab, mA, f, [&](const int e, const double wA) {row[e] += wB*wA;});
        });
        mo.push_back(static_cast<int>(ms.size()));
        mxo.push_back(static_cast<int>(mxs.size()));
        for (int e = 0; e < N; ++e) {
          if (row[e] == 0.0) {continue;}
          bool main;
          if (fsrc < 0) {
            main = (oct[e] == oct[d]);
          } else {   // (the source's in-order exit face along fsrc's axis is fsrc)
            const bool neg = ((oct[e] >> (fsrc/2)) & 1) != 0;
            main = (neg == ((fsrc & 1) == 0));
          }
          if (main) {
            ms.push_back(e); mw.push_back(row[e]);
          } else {
            mxs.push_back(e); mxw.push_back(row[e]);
          }
        }
      }
      mo.push_back(static_cast<int>(ms.size()));
      mxo.push_back(static_cast<int>(mxs.size()));
    }
  }
  auto up_i = [&](DvceArray1D<int> &v, const std::vector<int> &h) {
    RV_REALLOC(v, std::max<int64_t>(1, h.size()));
    auto vh = Kokkos::create_mirror_view(v);
    for (size_t q = 0; q < h.size(); ++q) {vh(q) = h[q];}
    Kokkos::deep_copy(v, vh);
  };
  auto up_r = [&](DvceArray1D<Real> &v, const std::vector<double> &h) {
    RV_REALLOC(v, std::max<int64_t>(1, h.size()));
    auto vh = Kokkos::create_mirror_view(v);
    for (size_t q = 0; q < h.size(); ++q) {vh(q) = h[q];}
    Kokkos::deep_copy(v, vh);
  };
  {
    std::vector<int> o2, x2;   // (127 offsets per row block, as sp)
    for (int b = 0; b < 2*ntab; ++b) {
      for (int d = 0; d <= N; ++d) {
        o2.push_back(mo[b*(N + 1) + d]);
        x2.push_back(mxo[b*(N + 1) + d]);
      }
    }
    up_i(fvc_cmo, o2);
    up_i(fvc_cmxo, x2);
  }
  up_i(fvc_cms, ms);
  up_i(fvc_cmxs, mxs);
  up_r(fvc_cmw, mw);
  up_r(fvc_cmxw, mxw);
  up_i(fvc_csi, H.seam);
  // the lagged lateral inflow's energy scaling (as ScFvcSpSetup): per reader row block b
  // the lagged column measure m_e = sum_d w_d |l_d . a_F|/|a_F| x (b's lagged weight of e:
  // the cross-octant part if F is d's in-order entry face, else the whole row, CompLag),
  // over the directions d entering the reader's face F (its exact projections; the
  // reader's panel-0 cell in its local frame, as CellInit); csw: the reader's b across
  // each seam face of each panel
  {
    auto seamb = [&](const int p, const int F, const int t) {
      const int v = H.seam[(p*4 + F - 2)*np + t];
      return (v >> 1)*2 + ((v & 1) ? 1 : 0);
    };
    std::vector<double> me(static_cast<size_t>(2*ntab)*N, 0.0);
    std::vector<char> done(2*ntab, 0);
    for (int p = 0; p < 6; ++p) {
      for (int kg = 0; kg < np; ++kg) {
        for (int jg = 0; jg < np; ++jg) {
          for (int F = 2; F < 6; ++F) {
            const int a = F/2, s = F & 1;
            const bool sm = (F == 2 && jg == 0) || (F == 3 && jg == np - 1) ||
                            (F == 4 && kg == 0) || (F == 5 && kg == np - 1);
            if (!sm && p != 0) {continue;}   // (interior tables: panel 0's, any panel)
            const int b = sm ? seamb(p, F, (F < 4) ? kg : jg)
                : ((F < 4) ? FvcRemapCsX2(np, jg + s, kg) : FvcRemapCsX3(np, kg + s, jg))*2 + s;
            if (done[b]) {continue;}
            done[b] = 1;
            FvcCell c0, cl;   // (lateral projections: r-invariant up to r^2)
            FvcCellCs(0, 0.5, 1.0, FvcCsTan(jg, np), FvcCsTan(jg + 1, np), FvcCsTan(kg, np),
                      FvcCsTan(kg + 1, np), c0);
            Real e0[3][3];
            FvcCsFrameAt(0, np, jg, kg, e0);
            FvcCellLocal(c0, e0, cl);
            const double am = std::sqrt(SQR(cl.a[F][0]) + SQR(cl.a[F][1]) + SQR(cl.a[F][2]));
            if (am <= 0.0) {continue;}
            for (int d = 0; d < N; ++d) {
              Real nr[3] = {D.l[d][0], D.l[d][1], D.l[d][2]}, nc[3], pr[6];
              FvcCleanDir(nr, nc);
              FvcFaceProj(cl, nc, pr);
              if (!(pr[F] < 0.0)) {continue;}   // (d does not enter by F)
              const double mu = std::fabs(D.l[d][0]*cl.a[F][0] + D.l[d][1]*cl.a[F][1] +
                                          D.l[d][2]*cl.a[F][2])/am;
              const bool ino = ((oct[d] >> a) & 1) == s;   // (F is d's in-order entry)
              const int bd = b*(N + 1) + d;
              if (!ino) {
                for (int e = mo[bd]; e < mo[bd + 1]; ++e) {me[b*N + ms[e]] += D.w[d]*mu*mw[e];}
              }
              for (int e = mxo[bd]; e < mxo[bd + 1]; ++e) {
                me[b*N + mxs[e]] += D.w[d]*mu*mxw[e];
              }
            }
          }
        }
      }
    }
    for (int b = 0; b < 2*ntab; ++b) {
      if (!done[b]) {ScFatal("lagged inflow scaling: a row block without its reader");}
    }
    up_r(fvc_me, me);
    std::vector<int> cw(static_cast<size_t>(24)*np, -1);
    for (int p = 0; p < 6; ++p) {
      for (int F = 2; F < 6; ++F) {
        for (int t = 0; t < np; ++t) {
          const int j = (F == 2) ? 0 : ((F == 3) ? np - 1 : t);
          const int k = (F == 4) ? 0 : ((F == 5) ? np - 1 : t);
          int pn, jn, kn, fn;
          bool rev;
          FvcCsAcross(p, np, j, k, F, pn, jn, kn, fn, rev);
          cw[(p*4 + F - 2)*np + t] = seamb(pn, fn, (fn < 4) ? kn : jn);
        }
      }
    }
    up_i(fvc_csw, cw);
    auto &ix = pm->mb_indcs;
    fvc_rn = DvceArray5D<Real>("vet_fvc_rn", nmb, 4, ix.nx3, ix.nx2, ix.nx1);
    Kokkos::deep_copy(fvc_rn, -1.0);   // (no exit energy yet; rho: the pass's arena)
  }
  // the booking factors (FvcRemapHost::cq, 4 per table; both senses agree by the set's
  // symmetry, checked)
  {
    double asym = 0.0;
    for (int tab = 0; tab < ntab; ++tab) {
      for (int c = 0; c < 2; ++c) {
        asym = std::max(asym, std::fabs(H.cq[4*tab + c] - H.cq[4*tab + 2 + c]));
      }
    }
    if (asym > 1.0e-13) {ScFatal("rad_vet/ray_fvc on cs: the half-range flux factors "
                                 "differ between the two senses of a face");}
    up_r(fvc_cq, H.cq);
  }
  RV_REALLOC(fvc_csb, std::max<int64_t>(1, static_cast<int64_t>(nmb)*4*nx2*nx1*4));
  // the rows' geometry against the walk's (one geometry: line-3c / owner #5): the code's
  // cell volume and lateral face areas over FvcCellCs's exact ones (report only)
  double dv = 0.0, da = 0.0;
  {
    auto vol_h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pmy_pack->pcoord->volume);
    auto a1_h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), cln_ga[1]);
    auto x1f_h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pmy_pack->pcoord->xx1f);
    const int is = indcs.is, js = indcs.js, ks = indcs.ks;
    for (int m = 0; m < nmb; ++m) {
      for (int k = 0; k < nx3; ++k) {
        for (int j = 0; j < nx2; ++j) {
          for (int i = 0; i < nx1; ++i) {
            FvcCell c;
            const int jg = cb_h(m,1) + j, kg = cb_h(m,2) + k;
            FvcCellCs(cb_h(m,0), x1f_h(m,is+i), x1f_h(m,is+i+1), FvcCsTan(jg, np),
                      FvcCsTan(jg + 1, np), FvcCsTan(kg, np), FvcCsTan(kg + 1, np), c);
            dv = std::max(dv, std::fabs(vol_h(m,ks+k,js+j,is+i)/c.vol - 1.0));
            const double an = std::sqrt(SQR(c.a[2][0]) + SQR(c.a[2][1]) + SQR(c.a[2][2]));
            da = std::max(da, std::fabs(a1_h(m,ks+k,js+j,is+i)/an - 1.0));
          }
        }
      }
    }
  }
  if (global_variable::my_rank == 0) {
    std::cout << "rad_vet/ray_fvc cs: np " << np << ", " << ntab << " face tables ("
              << nint << " interior + " << sfs.size() << " seam), composite entries "
              << ms.size() << " in-pass + " << mxs.size() << " lagged, remap max row dev "
              << H.maxdev << ", max xo flux " << H.maxxflux << ", tile colours " << fvc_ncol
              << ", max |vol/V - 1| " << dv << ", max |A_x2/|a| - 1| " << da << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvcCsSeam
//! \brief a panel seam's face computed once: each side booked only its own exits (Mu);
//! both slots get s (A_me S_me s_me - A_nb S_nb s_nb) / A_me, i.e. outflow(me) -
//! outflow(neighbour) along each side's +axis, equal and opposite (energy and the
//! Cartesian momentum)

void RadiationVet::ScFvcCsSeam() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, nx1 = indcs.nx1, nx2 = indcs.nx2;
  const int nx3 = indcs.nx3, is = indcs.is, js = indcs.js, ks = indcs.ks, wb = vgd_w;
  const int bko = ks - wb, bjo = js - wb;
  auto cb_ = fvc_cb;
  auto nb_ = fvc_nb;
  auto cl_ = cln_s;
  auto sb_ = fvc_csb;
  auto a1_ = cln_ga[1];
  auto a2_ = cln_ga[2];
  // the slot base (k, j mesh) and the area of face F of the band cell (kb, jb), block m
  auto slot = [=] KOKKOS_FUNCTION (const int F, const int kb, const int jb, int &base,
                                   int &km, int &jm, int &ka, int &ja) {
    km = kb + bko; jm = jb + bjo; ka = km; ja = jm;
    if (F == 2) {base = CLN_F2;
    } else if (F == 4) {base = CLN_F3;
    } else if (F == 3) {base = CLN_FH; ja = jm + 1;
    } else {base = CLN_FH + 4; ka = km + 1;}
  };
  // a remote seam neighbour (sc_fvc_halo.cpp): my seam faces' books and areas (5 per face
  // cell, after each record's first N (1 + 4 n) values) to it, its into its record
  const int n = vgd_n;
  auto hr_ = fvc_hr;
  auto hrb_ = fvc_hrb;
  if (fvc_hon) {
    auto hsb_ = fvc_hsb;
    par_for("vet_fvc_cs_seam_pack", DevExeSpace(), 0, fvc_nhr - 1, 0, nx2 - 1, 0, nx1 - 1,
    KOKKOS_LAMBDA(const int r, const int t, const int ii) {
      const int m = hr_(r,0), F = hr_(r,1);
      if (F < 2 || cb_(m,1 + F) < 0) {return;}
      const int i = is + ii;
      const int jb = (F == 2) ? wb : ((F == 3) ? wb + nx2 - 1 : wb + t);
      const int kb = (F == 4) ? wb : ((F == 5) ? wb + nx3 - 1 : wb + t);
      int base, km, jm, ka, ja;
      slot(F, kb, jb, base, km, jm, ka, ja);
      const int64_t Ns = hr_(r,5);
      const int64_t q = hr_(r,6) + Ns*(kFvcHh + 4*n) + (static_cast<int64_t>(ii) + nx1*t)*5;
      for (int c = 0; c < 4; ++c) {hsb_(q + c) = cl_(m,base+c,km,jm,i);}
      hsb_(q + 4) = (F < 4) ? a1_(m,ka,ja,i) : a2_(m,ka,ja,i);
    });
    FvcHaloSeam();
  }
  for (int ph = 0; ph < 2; ++ph) {
    par_for("vet_fvc_cs_seam", DevExeSpace(), 0, nmb - 1, 2, 5, 0, nx2 - 1, 0, nx1 - 1,
    KOKKOS_LAMBDA(const int m, const int F, const int t, const int ii) {
      const int code = cb_(m,1 + F);
      if (code < 0) {return;}
      const int i = is + ii;
      const int jb = (F == 2) ? wb : ((F == 3) ? wb + nx2 - 1 : wb + t);
      const int kb = (F == 4) ? wb : ((F == 5) ? wb + nx3 - 1 : wb + t);
      const int64_t q = ((((static_cast<int64_t>(m)*4 + F - 2)*nx2 + t)*nx1) + ii)*4;
      int base, km, jm, ka, ja;
      slot(F, kb, jb, base, km, jm, ka, ja);
      if (ph == 1) {
        for (int c = 0; c < 4; ++c) {cl_(m,base+c,km,jm,i) = sb_(q + c);}
        return;
      }
      const int fn = code & 7;
      const int tn = (code & 8) ? ((F < 4) ? nx3 : nx2) - 1 - t : t;
      const int mm = nb_(m,F);
      const int jn = (fn == 2) ? wb : ((fn == 3) ? wb + nx2 - 1 : wb + tn);
      const int kn = (fn == 4) ? wb : ((fn == 5) ? wb + nx3 - 1 : wb + tn);
      int bn, kmn, jmn, kan, jan;
      slot(fn, kn, jn, bn, kmn, jmn, kan, jan);
      const Real am = (F < 4) ? a1_(m,ka,ja,i) : a2_(m,ka,ja,i);
      // (a remote neighbour: its record's books, cell (ii, tn) of its face fn)
      const bool rem = mm >= nmb;
      int64_t hq = 0;
      if (rem) {
        const int64_t N = hr_(mm - nmb,3);
        hq = hr_(mm - nmb,4) + N*(kFvcHh + 4*n) + (static_cast<int64_t>(ii) + nx1*tn)*5;
      }
      const Real an = rem ? hrb_(hq + 4)
                          : ((fn < 4) ? a1_(mm,kan,jan,i) : a2_(mm,kan,jan,i));
      const Real sm = (F & 1) ? 1.0 : -1.0, sn = (fn & 1) ? 1.0 : -1.0;
      for (int c = 0; c < 4; ++c) {
        const Real bnv = rem ? hrb_(hq + c) : cl_(mm,bn+c,kmn,jmn,i);
        const Real r = sm*am*cl_(m,base+c,km,jm,i) - sn*an*bnv;
        sb_(q + c) = sm*r/am;
      }
    });
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvcOneCs
//! \brief one pass over every (block, tile), cubed sphere

void RadiationVet::ScFvcOneCs() {
  using G = FvcGeoCs;
  G geo;
  {
    auto &ix = pmy_pack->pmesh->mb_indcs;
    geo.x1f = pmy_pack->pcoord->xx1f;
    geo.cb = fvc_cb;
    geo.nb = fvc_nb;
    geo.a0 = pmy_pack->pcoord->area.x1f;
    geo.a1 = cln_ga[1];
    geo.a2 = cln_ga[2];
    geo.cmo = fvc_cmo; geo.cms = fvc_cms; geo.cmw = fvc_cmw;
    geo.cmxo = fvc_cmxo; geo.cmxs = fvc_cmxs; geo.cmxw = fvc_cmxw;
    geo.csi = fvc_csi; geo.cq = fvc_cq;
    geo.me = fvc_me; geo.csw = fvc_csw;
    geo.np = fvc_cnp; geo.wb = vgd_w;
    geo.bko = ix.ks - vgd_w; geo.bjo = ix.js - vgd_w;
    geo.nx2 = ix.nx2; geo.nx3 = ix.nx3;
  }
  {
#include "rad_vet/closure/rays/sc_fvc_pass.inc"
  }
  ScFvcCsSeam();
}

}  // namespace radvet
