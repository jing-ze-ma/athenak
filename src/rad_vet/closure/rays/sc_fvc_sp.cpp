//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_fvc_sp.cpp
//! \brief rad_vet/ray_fvc on spherical polar with ray_local's 126 local-frame directions:
//! the same pass as the Cartesian slab (sc_fvc_pass.inc), with the sp geometry hooks
//! (FvcGeoSp):
//!  - the cell: FvcSpCellLocalRow (r1..r2, t1..t2, phi about 0, the frame at the cell's
//!    theta: k-invariant), its exact vector areas in the local frame; the pairs from
//!    it (FvcCellPairs, sc_fvc_geo.hpp; cached per tile column by the pass), centroids
//!    logical;
//!  - the faces' entry / exit sense from the exact projections, so a grazing direction
//!    enters (or leaves) by both theta (phi) faces; the one against the octant's order is
//!    lagged (owner #3 decision A): its entry is the neighbour's memory X^n through the
//!    same composite row, its exit is booked but not passed on;
//!  - lateral entries through the reader-applied composite remap rows (sc_fvc_remap.hpp:
//!    C+ = M1 M0 when the reader is the face's t cell, C- = M3 M2 when it is s) over the
//!    upwind cell's exit values in its own frame (same octant: the ring, in-pass) plus the
//!    cross-octant part from the upwind cell's X^n (lagged; exact in uniform fields);
//!    r faces: the same frame, no remap;
//!  - the periodic theta wrap is an ordinary theta face: one extra table built between
//!    the last row's frame and that frame turned by one more dtheta (the reader's own
//!    face differs from it at O(dphi^2) for grazing directions: a known approximation);
//!  - booking (owner #3 decision B): flux per unit area along the face's unit normal
//!    (+axis), sum_d w_d mu_F,d I_F, from the cell's own frame; momentum components in it;
//!  - Doppler: Gamma from the Cartesian n = E^T l.
//! Stage 1 as the slab: on-rank MeshBlocks; a mirror face is fatal; a uniform theta grid.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/closure/rays/sc_band.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"
#include "rad_vet/closure/rays/sc_local.hpp"
#include "rad_vet/closure/rays/sc_fvc_geo.hpp"
#include "rad_vet/closure/rays/sc_fvc_piece.hpp"
#include "rad_vet/closure/rays/sc_fvc_remap.hpp"
#include "rad_vet/closure/rays/sc_fvc_common.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"

namespace radvet {

namespace {
[[noreturn]] void ScFatal(const std::string &msg) {
  ScFatalAt(__FILE__, "<rad_vet>/ray_fvc: ", msg);
}

// the spherical-polar geometry hooks of the shared pass (sc_fvc_pass.inc)
struct FvcGeoSp {
  static constexpr bool kAll = true;   // every axis's ring and planes (grazing senses)
  static constexpr bool kSeam = false;   // (cs panel seams only: stubs)
  KOKKOS_INLINE_FUNCTION bool Seam(const int, const int) const {return false;}
  KOKKOS_INLINE_FUNCTION
  bool Nbc(const int, const int, const int, int &, int &, int &) const {return false;}
  KOKKOS_INLINE_FUNCTION int SeamFn(const int, const int) const {return 0;}
  template <class R, class X>
  KOKKOS_INLINE_FUNCTION
  Real SeamIn(const int, const int, const int, const int, const int, const R &,
              const X &) const {return 0.0;}
  DvceArray2D<Real> x1f;
  ScLG lg;
  DualArray1D<RegionSize> mbsize;
  DvceArray1D<int> gj, cmo, cms, cmxo, cmxs;
  DvceArray1D<Real> cmw, cmxw, cq;
  // the lagged lateral inflow's energy scaling: me((tab*2 + s)*126 + e) (ScFvcSpSetup)
  static constexpr bool kRho = true;
  DvceArray1D<Real> me;
  Real x2a = 0.0, dx2 = 0.0, dx3 = 0.0;
  int nx2g = 0, tw = -1, wb = 0;
  // (per lateral factor class, ScFvcSpSetup: a block's class lcm(m); lci(3 c): rows,
  // wrap table (class-local, -1 none), table offset; lcr(2 c): dtheta, dphi)
  DvceArray1D<int> lcm, lci;
  DvceArray1D<Real> lcr;
  struct Cell {
    FvcCell cl;     // local-frame vector areas (k-invariant row cell)
    Real ia[6];     // 1/(the face's coordinate area) (0: none: a pole)
    Real bq[4];     // faces 2..5: the half-range flux factor c of this cell's frame
                    // (FvcHalfFlux; the remap's flux measure c w |mu|)
    Real cd, sd, ce, se;   // cos, sin of dtheta/2 and dphi/2 (the face frames' turns)
    Real hw[3];     // physical widths dr, r dth, r sin th dph at the centre
    Real st, ct, sp, cp;
    int jg;         // global theta row (of the block's class)
    int nxc, twc, toc;   // its class's rows, wrap table, table offset
  };
  KOKKOS_INLINE_FUNCTION
  void CellInit(const int m, const int i, const int, const int jb, const int kb,
                Cell &c) const {
    const int cl = lcm(m);
    c.nxc = lci(3*cl); c.twc = lci(3*cl + 1); c.toc = lci(3*cl + 2);
    const Real dx2 = lcr(2*cl), dx3 = lcr(2*cl + 1);
    const int nx2g = c.nxc, tw = c.twc;
    c.jg = gj(m) + (jb - wb);
    const Real t1 = x2a + c.jg*dx2, t2 = x2a + (c.jg + 1)*dx2;
    const Real tc = x2a + (c.jg + 0.5)*dx2;
    const Real r1 = x1f(m,i), r2 = x1f(m,i+1);
    FvcSpCellLocalRow(r1, r2, t1, t2, tc, dx3, c.cl);
    // (the E rows multiply the booked density by the Coordinates' face areas: sphere
    // r^2 (cos t1 - cos t2) dphi, cone (r2^2 - r1^2)/2 sin t dphi, half plane
    // (r2^2 - r1^2)/2 dtheta)
    {
      const Real ar[6] = {SQR(r1)*(cos(t1) - cos(t2))*dx3, SQR(r2)*(cos(t1) - cos(t2))*dx3,
                          0.5*(SQR(r2) - SQR(r1))*sin(t1)*dx3,
                          0.5*(SQR(r2) - SQR(r1))*sin(t2)*dx3,
                          0.5*(SQR(r2) - SQR(r1))*dx2, 0.5*(SQR(r2) - SQR(r1))*dx2};
      for (int f = 0; f < 6; ++f) {c.ia[f] = (ar[f] > 0.0) ? 1.0/ar[f] : 0.0;}
    }
    {   // (cq per table: [s -> t: s cell, t cell, t -> s: s cell, t cell]; the cell is
        // its low faces' t and its high faces' s)
      const int tl = (c.jg > 0) ? c.jg - 1 : tw, th = (c.jg < nx2g - 1) ? c.jg : tw;
      const int tp = nx2g - 1 + c.jg, to = c.toc;
      c.bq[0] = (tl >= 0) ? cq(4*(tl + to) + 1) : 1.0;
      c.bq[1] = (th >= 0) ? cq(4*(th + to)) : 1.0;
      c.bq[2] = cq(4*(tp + to) + 1);
      c.bq[3] = cq(4*(tp + to));
    }
    c.cd = cos(0.5*dx2); c.sd = sin(0.5*dx2);
    c.ce = cos(0.5*dx3); c.se = sin(0.5*dx3);
    const Real ph = lg.Ph(mbsize, m, kb, wb);
    c.st = sin(tc); c.ct = cos(tc); c.sp = sin(ph); c.cp = cos(ph);
    const Real rc = 0.5*(r1 + r2);
    c.hw[0] = r2 - r1;
    c.hw[1] = rc*dx2;
    c.hw[2] = rc*c.st*dx3;
  }
  // the k part of CellInit (the pass's column cells): the centre's phi
  KOKKOS_INLINE_FUNCTION
  void CellK(const int m, const int kb, Cell &c) const {
    const Real ph = lg.Ph(mbsize, m, kb, wb);
    c.sp = sin(ph); c.cp = cos(ph);
  }
  KOKKOS_INLINE_FUNCTION Real Hw(const Cell &c, const int a) const {return c.hw[a];}
  // the pairs: a cell's depend on (i, global theta row, direction) only
  // (FvcSpCellLocalRow: the k-invariant row cell; hw k-invariant too): kPcK 2, the pass
  // caches them per tile (x1, theta) column and octant, read by the column's t3 cells
  static constexpr int kPcK = 2;
  // emit(g, f, a, l, xi[3], xe[3]) per pair, xe physical (V = a l in the reader, as
  // FvcCellPairs's own V)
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
  KOKKOS_INLINE_FUNCTION
  void Cart(const Cell &c, const Real nv[3], Real n[3]) const {
    ScLocCart(nv[0], nv[1], nv[2], c.st, c.ct, c.sp, c.cp, n[0], n[1], n[2]);
  }
  KOKKOS_INLINE_FUNCTION
  void CartAt(const int m, const int k, const int j, const Real l0, const Real l1,
              const Real l2, Real n[3]) const {
    const Real tc = x2a + (gj(m) + (j - wb) + 0.5)*lcr(2*lcm(m));
    const Real ph = lg.Ph(mbsize, m, k, wb);
    ScLocCart(l0, l1, l2, sin(tc), cos(tc), sin(ph), cos(ph), n[0], n[1], n[2]);
  }
  // entry (+1) / exit (-1) / none by the exact projections, as FvcCellPairs
  KOKKOS_INLINE_FUNCTION
  void Cls(const Cell &c, const Real nva[3], const int *, signed char cls[6]) const {
    Real p[6];
    FvcFaceProj(c.cl, nva, p);
    for (int f = 0; f < 6; ++f) {cls[f] = (p[f] < 0.0) ? 1 : ((p[f] > 0.0) ? -1 : 0);}
  }
  // the direction's flux component through face F per unit coordinate area, oriented
  // along +axis: c (l . a_F)/area_F (a_F the exact vector area; c the remap's flux
  // measure factor of this frame on a lateral face, so the booked flux is what the
  // composite columns keep and a uniform field's is the same from both sides)
  KOKKOS_INLINE_FUNCTION
  Real Mu(const Cell &c, const int F, const Real nv[3]) const {
    const Real pr = nv[0]*c.cl.a[F][0] + nv[1]*c.cl.a[F][1] + nv[2]*c.cl.a[F][2];
    return ((F & 1) ? pr : -pr)*c.ia[F]*((F < 2) ? 1.0 : c.bq[F - 2]);
  }
  // the momentum slots' normal component: l . n_F, n_F the face's unit normal at its
  // centre (+axis), i.e. Mom's face-frame component along the axis (mc).  HrPi reads the
  // slots under ffv as the face's P . n_F per its coordinate area (FaceRayPi, no turn):
  // uniform light books K n_F exactly (sum_d w_d l l = 1/3); through Mu's exact vector
  // area a_F/A_F it booked |a_F|/A_F x K, 1 - O(dtheta^2) on the curved faces
  // (uniform_wF 4.1e-5).  The energy slot keeps Mu (a_F: closed cells, div of a uniform
  // flux 0).  No half-range factor c (bq, Mu's lateral one-way energy measure): the
  // momentum is a second moment over both senses, and the face-frame directions'
  // sum_d w_d (l.n)^2 = 1/3 exactly (the set's 2nd moments, any rotation); with c the
  // theta faces booked K_nn (1/3) x (1 - 1e-3) in uniform light.  0 at a pole (no face)
  KOKKOS_INLINE_FUNCTION
  Real MuP(const Cell &c, const int F, const Real *, const Real mc[3]) const {
    return (c.ia[F] > 0.0) ? mc[F/2] : 0.0;
  }
  // the direction's components in face F's frame (e_r, e_theta, e_phi at the face
  // centre): r faces the cell's own; theta faces turned by -+dtheta/2 about e_phi; phi
  // faces by -+dphi/2 about z
  KOKKOS_INLINE_FUNCTION
  void Mom(const Cell &c, const int F, const Real nv[3], Real mc[3]) const {
    const int a = F/2;
    const Real sg = (F & 1) ? 1.0 : -1.0;
    if (a == 0) {
      mc[0] = nv[0]; mc[1] = nv[1]; mc[2] = nv[2];
    } else if (a == 1) {
      const Real sd = sg*c.sd;
      mc[0] = c.cd*nv[0] + sd*nv[1];
      mc[1] = -sd*nv[0] + c.cd*nv[1];
      mc[2] = nv[2];
    } else {
      const Real se = sg*c.se, cm = c.ce - 1.0;
      const Real st = c.st, ct = c.ct;
      mc[0] = (SQR(st)*c.ce + SQR(ct))*nv[0] + st*ct*cm*nv[1] + st*se*nv[2];
      mc[1] = st*ct*cm*nv[0] + (SQR(ct)*c.ce + SQR(st))*nv[1] + ct*se*nv[2];
      mc[2] = -st*se*nv[0] - ct*se*nv[1] + c.ce*nv[2];
    }
  }
  KOKKOS_INLINE_FUNCTION bool Remap(const int a) const {return a != 0;}
  // the composite row of target d for the reader's face F (2..5): rl(e) the upwind
  // cell's in-pass exit value of direction e (same octant), xl(e) its X^n (lagged)
  template <class R, class X>
  KOKKOS_INLINE_FUNCTION
  Real Comp(const Cell &c, const int F, const int d, const R &rl, const X &xl) const {
    const int a = F/2, s = F & 1;
    const int nx2g = c.nxc, tw = c.twc;
    int tab;
    if (a == 1) {
      tab = (s == 0) ? ((c.jg > 0) ? c.jg - 1 : tw) : ((c.jg < nx2g - 1) ? c.jg : tw);
    } else {
      tab = nx2g - 1 + c.jg;
    }
    if (tab < 0) {return 0.0;}
    const int b = ((tab + c.toc)*2 + s)*127 + d;
    Real v = 0.0;
    for (int e = cmo(b); e < cmo(b + 1); ++e) {v += cmw(e)*rl(cms(e));}
    for (int e = cmxo(b); e < cmxo(b + 1); ++e) {v += cmxw(e)*xl(cmxs(e));}
    return v;
  }
  template <class X>
  KOKKOS_INLINE_FUNCTION
  Real CompLag(const Cell &c, const int F, const int d, const X &xl) const {
    return Comp(c, F, d, xl, xl);
  }
  // m_e of this cell's direction e for the reader across lateral face Fp (2..5): the
  // reader's face is Fp ^ 1 and its table side is Comp's for that face (the reader's row
  // jg +- 1 on theta faces, the same row on phi faces); 0 on r faces and at a pole
  KOKKOS_INLINE_FUNCTION
  Real MeW(const Cell &c, const int Fp, const int e) const {
    const int a = Fp/2, s = (Fp ^ 1) & 1;
    const int nx2g = c.nxc, tw = c.twc;
    int tab;
    if (a == 0) {return 0.0;}
    if (a == 1) {
      tab = (Fp == 3) ? ((c.jg < nx2g - 1) ? c.jg : tw) : ((c.jg > 0) ? c.jg - 1 : tw);
    } else {
      tab = nx2g - 1 + c.jg;
    }
    return (tab < 0) ? 0.0 : me(((tab + c.toc)*2 + s)*FvcDirs::kN + e);
  }
};
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvcSpSetup
//! \brief sp: the mesh's theta rows, the direction set check and the composite tables

void RadiationVet::ScFvcSpSetup() {
  Mesh *pm = pmy_pack->pmesh;
  const int nmb = pmy_pack->nmb_thispack, n = vgd_n;
  if (vgd_sth || vgd_pol) {ScFatal("rad_vet/ray_fvc on sp: a uniform theta wedge only");}
  if (pm->mb_indcs.nx2 < 2 || pm->mb_indcs.nx3 < 2) {
    ScFatal("rad_vet/ray_fvc on sp: 3-D only");
  }
  const int nx2g = pm->mesh_indcs.nx2, nx3g = pm->mesh_indcs.nx3;
  fvc_nx2g = nx2g;
  fvc_x2a = pm->mesh_size.x2min;
  fvc_dx2 = (pm->mesh_size.x2max - pm->mesh_size.x2min)/nx2g;
  fvc_dx3 = (pm->mesh_size.x3max - pm->mesh_size.x3min)/nx3g;
  const bool tper = pm->mesh_bcs[BoundaryFace::inner_x2] == BoundaryFlag::periodic;
  // the direction set must be the tables' (FvcLocDirs = ScLocSet)
  FvcDirs D;
  FvcLocDirs(D);
  if (n != FvcDirs::kN) {ScFatal("rad_vet/ray_fvc on sp: needs the 126 local directions");}
  {
    auto dir_h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_dir);
    double dev = 0.0;
    for (int d = 0; d < n; ++d) {
      for (int c = 0; c < 3; ++c) {dev = std::max(dev, std::fabs(dir_h(d,c) - D.l[d][c]));}
      dev = std::max(dev, std::fabs(dir_h(d,3) - D.w[d]));
    }
    if (dev > 1.0e-12) {
      ScFatal("rad_vet/ray_fvc on sp: the direction set is not ray_local's GLL rings");
    }
  }
  // the face tables per lateral factor (a layered mesh: each row's own theta and phi
  // spacing; class c's tables at fvc_lci(3 c + 2) on: one concatenated set, so FvcGeoSp
  // indexes them by its block's offset); a uniform mesh: one class, the tables as before
  std::vector<int> fcl;   // (the mesh's lateral factors, ascending)
  for (int g = 0; g < pm->nmb_total; ++g) {
    const int f = pm->LayF(pm->lloc_eachmb[g].lx1);
    if (std::find(fcl.begin(), fcl.end(), f) == fcl.end()) {fcl.push_back(f);}
  }
  std::sort(fcl.begin(), fcl.end());
  const int ncl = static_cast<int>(fcl.size());
  std::vector<int> ms, mxs, Go2, Gx2, lci;
  std::vector<double> mw, mxw, Gme, Gcq, lcr;
  int toff = 0;
  for (int cl = 0; cl < ncl; ++cl) {
    const int nxc = nx2g/fcl[cl];
    const int nx3c = nx3g/fcl[cl];
    const double x2ac = fvc_x2a;
    const double dx2c = (pm->mesh_size.x2max - pm->mesh_size.x2min)/nxc;
    const double dx3c = (pm->mesh_size.x3max - pm->mesh_size.x3min)/nx3c;
    int twc = -1;
    const size_t ms0 = ms.size(), mxs0 = mxs.size();
    // the face tables (4 matrices each): theta faces, phi faces, the theta wrap
    std::vector<double> x2f(nxc + 1), x2v(nxc);
    for (int j = 0; j <= nxc; ++j) {x2f[j] = x2ac + j*dx2c;}
    for (int j = 0; j < nxc; ++j) {x2v[j] = x2ac + (j + 0.5)*dx2c;}
    FvcRemapHost H;
    FvcRemapBuildSp(D, nxc, x2f.data(), x2v.data(), dx3c, H);
    twc = -1;
    if (tper) {
      FvcRemapMat M[4];
      double Es[3][3], Et[3][3], nu[3];
      FvcSpFrame(x2v[nxc - 1], 0.0, Es);
      FvcSpFrame(x2v[nxc - 1] + dx2c, 0.0, Et);
      FvcCell c;
      FvcCellSp(0.5, 1.0, x2f[nxc - 1], x2f[nxc], -0.5*dx3c, 0.5*dx3c, c);
      FvcUnit(c.a[3], nu);
      FvcRemapBuildFace(D, Es, Et, nu, true, M);
      twc = H.ntab;
      H.Add(M);
    }
    // the composites: C+ = M1 M0 (s -> t), C- = M3 M2 (t -> s); entries split by octant
    const int ntab = H.ntab, N = FvcDirs::kN;
    int oct[FvcDirs::kN];
    for (int d = 0; d < N; ++d) {oct[d] = FvcOctantH(D.l[d]);}
    std::vector<int> mo, mxo;
    std::vector<double> row(N), col(N);
    double rdev = 0.0;   // largest |composite row sum - 1| (a uniform field: exact)
    auto ent = [&](const int tab, const int mt, const int d, auto &&f) {
      const int b = (tab*4 + mt)*127 + d;
      for (int e = H.off[b]; e < H.off[b + 1]; ++e) {f(H.src[e], H.wt[e]);}
      for (int e = H.xoff[b]; e < H.xoff[b + 1]; ++e) {f(H.xsrc[e], H.xwt[e]);}
    };
    for (int tab = 0; tab < ntab; ++tab) {
      for (int s = 0; s < 2; ++s) {
        const int mA = (s == 0) ? 0 : 2, mB = (s == 0) ? 1 : 3;
        std::fill(col.begin(), col.end(), 0.0);
        for (int d = 0; d < N; ++d) {
          std::fill(row.begin(), row.end(), 0.0);
          ent(tab, mB, d, [&](const int f, const double wB) {
            ent(tab, mA, f, [&](const int e, const double wA) {row[e] += wB*wA;});
          });
          mo.push_back(static_cast<int>(ms.size()));
          mxo.push_back(static_cast<int>(mxs.size()));
          double rs = 0.0;
          for (int e = 0; e < N; ++e) {rs += row[e];}
          if (rs > 0.0) {rdev = std::max(rdev, std::fabs(rs - 1.0));}
          for (int e = 0; e < N; ++e) {
            if (row[e] == 0.0) {continue;}
            if (oct[e] == oct[d]) {
              ms.push_back(e); mw.push_back(row[e]);
            } else {
              mxs.push_back(e); mxw.push_back(row[e]);
            }
            col[e] += row[e]*D.w[d];
          }
        }
        mo.push_back(static_cast<int>(ms.size()));
        mxo.push_back(static_cast<int>(mxs.size()));
        (void) col;
      }
    }
    // (the layout keeps 127 offsets per row block: one past the last row of a matrix is
    // the next matrix's first; FvcGeoSp::Comp indexes (tab*2 + s)*127 + d)
    {
      std::vector<int> o2, x2;
      for (int b = 0; b < 2*ntab; ++b) {
        for (int d = 0; d <= N; ++d) {
          o2.push_back(mo[b*(N + 1) + d]);
          x2.push_back(mxo[b*(N + 1) + d]);
        }
      }
      Go2.insert(Go2.end(), o2.begin(), o2.end());
      Gx2.insert(Gx2.end(), x2.begin(), x2.end());
    }
    // the lagged lateral inflow's energy scaling: per table side the reader's lagged column
    // measure m_e = sum_d c w_d (l_d . a_F)/A_F x (its row's lagged weight of e: the
    // cross-octant part if F is d's in-order entry face, else the whole row, CompLag), over
    // the directions d entering the reader's face F (Cls: the exact projections); c (the
    // side's booking factor) is common to a side and cancels in rho.  The reader's booked
    // lagged energy through F is then sum_e m_e X_e (x c / A_F), and the upwind cell's
    // rho_F = sum_e m_e I_exit,e (its last pass) / sum_e m_e X_e makes it that exit energy
    // (the remap's columns keep c w |mu|: the in-pass part is exact already)
    {
      std::vector<double> me(static_cast<size_t>(2*ntab)*N, 0.0);
      for (int tab = 0; tab < ntab; ++tab) {
        for (int s = 0; s < 2; ++s) {
          // the reader's row and face: theta tables (tab < nxc - 1, the wrap twc) s 0
          // the row above (low face 2), s 1 the row below (high face 3); phi tables the row
          // tab - (nxc - 1), face 4 + s
          int jr, F;
          if (tab == twc) {
            jr = (s == 0) ? 0 : nxc - 1; F = 2 + s;
          } else if (tab < nxc - 1) {
            jr = (s == 0) ? tab + 1 : tab; F = 2 + s;
          } else {
            jr = tab - (nxc - 1); F = 4 + s;
          }
          const int a = F/2;
          FvcCell cl;   // (lateral projections: r-invariant)
          FvcSpCellLocalRow(0.5, 1.0, x2f[jr], x2f[jr + 1], x2v[jr], dx3c, cl);
          const double am = std::sqrt(SQR(cl.a[F][0]) + SQR(cl.a[F][1]) + SQR(cl.a[F][2]));
          const int b = tab*2 + s;
          for (int d = 0; d < N; ++d) {
            Real nr[3] = {D.l[d][0], D.l[d][1], D.l[d][2]}, nc[3], p[6];
            FvcCleanDir(nr, nc);
            FvcFaceProj(cl, nc, p);
            if (!(p[F] < 0.0) || am <= 0.0) {continue;}   // (d does not enter by F)
            const double mu = std::fabs(D.l[d][0]*cl.a[F][0] + D.l[d][1]*cl.a[F][1] +
                                        D.l[d][2]*cl.a[F][2])/am;
            const bool ino = ((oct[d] >> a) & 1) == s;   // (F is d's in-order entry face)
            const int bd = b*(N + 1) + d;
            if (!ino) {
              for (int e = mo[bd]; e < mo[bd + 1]; ++e) {
                me[b*N + ms[e]] += D.w[d]*mu*mw[e];
              }
            }
            for (int e = mxo[bd]; e < mxo[bd + 1]; ++e) {
              me[b*N + mxs[e]] += D.w[d]*mu*mxw[e];
            }
          }
        }
      }
      Gme.insert(Gme.end(), me.begin(), me.end());
    }
    // the booking factors (one per table side: both senses agree by the set's symmetry)
    {
      std::vector<double> cq(H.cq.size());
      double asym = 0.0;
      for (int tab = 0; tab < ntab; ++tab) {
        for (int c = 0; c < 2; ++c) {
          cq[4*tab + c] = H.cq[4*tab + c];
          asym = std::max(asym, std::fabs(H.cq[4*tab + c] - H.cq[4*tab + 2 + c]));
        }
      }
      if (asym > 1.0e-13) {ScFatal("rad_vet/ray_fvc on sp: the half-range flux factors "
                                   "differ between the two senses of a face");}
      Gcq.insert(Gcq.end(), cq.begin(), cq.end());
    }

    if (global_variable::my_rank == 0) {
      std::cout << "rad_vet/ray_fvc sp: " << ntab << " face tables (theta wrap "
                << ((twc >= 0) ? "yes" : "no") << "), composite entries " << ms.size()
                << " in-pass + " << mxs.size() - mxs0 << " lagged (" << (ms.size() - ms0)/(2.0*ntab*N)
                << " per row), remap max row dev " << H.maxdev << ", composite max |row sum"
                << " - 1| " << rdev << ", max xo flux "
                << H.maxxflux << std::endl;
    }
    lci.insert(lci.end(), {nxc, twc, toff});
    lcr.insert(lcr.end(), {dx2c, dx3c});
    toff += ntab;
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
  up_i(fvc_cmo, Go2);
  up_i(fvc_cmxo, Gx2);
  up_i(fvc_cms, ms);
  up_i(fvc_cmxs, mxs);
  up_r(fvc_cmw, mw);
  up_r(fvc_cmxw, mxw);
  up_r(fvc_me, Gme);
  up_r(fvc_cq, Gcq);
  up_i(fvc_lci, lci);
  up_r(fvc_lcr, lcr);
  // each block's class and its first global row in that class's rows
  {
    RV_REALLOC(fvc_lcm, nmb);
    RV_REALLOC(fvc_gj, nmb);
    auto lc_h = Kokkos::create_mirror_view(fvc_lcm);
    auto gj_h = Kokkos::create_mirror_view(fvc_gj);
    auto &mbs = pmy_pack->pmb->mb_size;
    const int g0 = pm->gids_eachrank[global_variable::my_rank];
    for (int m = 0; m < nmb; ++m) {
      const int f = pm->LayF(pm->lloc_eachmb[g0 + m].lx1);
      const int cl = static_cast<int>(std::find(fcl.begin(), fcl.end(), f) - fcl.begin());
      lc_h(m) = cl;
      gj_h(m) = static_cast<int>(std::lround((mbs.h_view(m).x2min - fvc_x2a)/lcr[2*cl]));
    }
    Kokkos::deep_copy(fvc_lcm, lc_h);
    Kokkos::deep_copy(fvc_gj, gj_h);
  }
  fvc_tw = lci[1];
  {
    auto &ix = pm->mb_indcs;
    fvc_rn = DvceArray5D<Real>("vet_fvc_rn", nmb, 4, ix.nx3, ix.nx2, ix.nx1);
    Kokkos::deep_copy(fvc_rn, -1.0);   // (no exit energy yet)
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvcOneSp
//! \brief one pass over every (block, tile), spherical polar

void RadiationVet::ScFvcOneSp() {
  using G = FvcGeoSp;
  G geo;
  geo.x1f = pmy_pack->pcoord->xx1f;
  geo.lg = vgd_lg;
  geo.mbsize = pmy_pack->pmb->mb_size;
  geo.gj = fvc_gj;
  geo.cmo = fvc_cmo; geo.cms = fvc_cms; geo.cmw = fvc_cmw;
  geo.cmxo = fvc_cmxo; geo.cmxs = fvc_cmxs; geo.cmxw = fvc_cmxw; geo.cq = fvc_cq;
  geo.me = fvc_me;
  geo.x2a = fvc_x2a; geo.dx2 = fvc_dx2; geo.dx3 = fvc_dx3;
  geo.nx2g = fvc_nx2g; geo.tw = fvc_tw; geo.wb = vgd_w;
  geo.lcm = fvc_lcm; geo.lci = fvc_lci; geo.lcr = fvc_lcr;
#include "rad_vet/closure/rays/sc_fvc_pass.inc"
}

}  // namespace radvet
