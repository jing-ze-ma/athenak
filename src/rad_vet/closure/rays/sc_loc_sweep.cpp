//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_loc_sweep.cpp
//! \brief rad_vet/ray_local = true (prototype, default off): the spherical-polar shell
//! sweep with directions fixed in each cell's own frame (rays/sc_local.hpp).
//!
//! A ray of local direction d at cell (k, j, i) is the straight line through the cell
//! centre along n = the local d in Cartesian components; its foot on the upwind shell,
//! chord and own-cell part are today's (ScRayChord, ScOvRay's foot).  The upwind
//! intensity is that of the line itself: at each of the foot's four lateral cells the
//! cell's own light interpolated in angle at the line's direction there, in the foot's
//! frame (angular advection over the segment, semi-Lagrangian: the mu and psi turns of
//! the line, both senses, are exact; only the interpolation smears), then bilinear in
//! space as today.  Inward rays and turned rays (own shell) read inward directions only:
//! every value read is final when read (inward pass, then outward), no iteration.
//! The segment (source rule, corner rule at material edges, ray_slope, ray_walk, the
//! time-dependent step, a moving gas's Gamma along the line) is today's
//! (ScSegFinish).  One thread per (block, cell, direction of the pass); the halo: dense,
//! every direction, per shell.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <type_traits>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"
#include "rad_vet/closure/rays/sc_halo.hpp"
#include "rad_vet/closure/rays/sc_overlap.hpp"
#include "rad_vet/closure/rays/sc_local.hpp"
#include "rad_vet/closure/rays/sc_cs.hpp"
#include "rad_vet/closure/rays/sc_loc_frame.hpp"
#include "rad_vet/closure/rays/sc_book_loc.hpp"
#include "rad_vet/rad_vet_realloc.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"

namespace radvet {

namespace {

constexpr int kLocCnt[8] = {1, 4, 6, 8, 10, 10, 12, 12};   // ring counts, pole to equator

// Gauss-Lobatto-Legendre nodes x (ascending, -1 .. 1) and weights w of np points
void ScGll(const int np, std::vector<double> &x, std::vector<double> &w) {
  const int nd = np - 1;
  auto leg = [&](const double t, double &p, double &dp) {
    double p0 = 1.0, p1 = t;
    for (int k = 2; k <= nd; ++k) {
      const double p2 = ((2.0*k - 1.0)*t*p1 - (k - 1.0)*p0)/k;
      p0 = p1;
      p1 = p2;
    }
    p = p1;
    dp = nd*(t*p1 - p0)/(t*t - 1.0);   // (interior t only)
  };
  x.assign(np, 0.0);
  w.assign(np, 0.0);
  x[0] = -1.0;
  x[nd] = 1.0;
  for (int q = 1; q < nd; ++q) {
    double t = -std::cos(M_PI*q/nd);
    for (int it = 0; it < 100; ++it) {
      double p, dp;
      leg(t, p, dp);
      const double d2 = (2.0*t*dp - nd*(nd + 1.0)*p)/(1.0 - t*t);
      const double dt = dp/d2;
      t -= dt;
      if (std::fabs(dt) < 1.0e-16) {break;}
    }
    x[q] = t;
  }
  for (int q = 1; q < nd; ++q) {   // (exact mirror pairs)
    if (q < nd - q) {
      const double a = 0.5*(x[nd - q] - x[q]);
      x[q] = -a;
      x[nd - q] = a;
    }
  }
  if (nd % 2 == 0) {x[nd/2] = 0.0;}
  for (int q = 0; q <= nd; ++q) {
    double p0 = 1.0, p1 = x[q];
    for (int k = 2; k <= nd; ++k) {
      const double p2 = ((2.0*k - 1.0)*x[q]*p1 - (k - 1.0)*p0)/k;
      p0 = p1;
      p1 = p2;
    }
    w[q] = 2.0/(nd*(nd + 1.0)*p1*p1);
  }
  for (int q = 0; q < np/2; ++q) {   // (exact mirror pairs)
    const double a = 0.5*(w[q] + w[nd - q]);
    w[q] = w[nd - q] = a;
  }
}

ScLocGrid LocGrid(const int ord, const std::vector<double> &base) {
  ScLocGrid g;
  g.ord = ord;
  int o = 0;
  for (int r = 0; r < ScLocGrid::kR; ++r) {
    const int h = (r < ScLocGrid::kIn) ? r : (ScLocGrid::kR - 1 - r);
    g.off[r] = o;
    g.nr[r] = kLocCnt[h];
    g.al[r] = std::acos(std::min(std::max(base[4*o], -1.0), 1.0));
    o += kLocCnt[h];
  }
  g.off[ScLocGrid::kR] = o;
  g.al[0] = 0.0;
  g.al[ScLocGrid::kR - 1] = M_PI;
  return g;
}

// the shell kernel's gas: vgd_cs, or (ray_local_layout = k) its copy (m, v, i, j, k)
struct ScCsL {
  DvceArray5D<Real> a;
  bool kf = false;
  KOKKOS_INLINE_FUNCTION
  Real operator()(const int m, const int v, const int k, const int j, const int i) const {
    return kf ? a(m,v,i,j,k) : a(m,v,k,j,i);
  }
};

// a reader's foot (ScLocSolve::Geom): chord type, upwind shell, the foot cell's offsets
// from the reader and fractions, chord and own part, the line's angles at the foot
struct ScLocG {
  int typ, iu, dj, dk;
  Real ds, dso, uj, uk, al, ps;
};

// the cubed sphere's foot (ScLocSolve::GeomCs): chord type, upwind shell, chord and own
// part, the line's Cartesian direction, the foot's unit vector and its cs stencil
// (ScCsStencil: bilinear in a panel, linear across a seam strip, barycentric at a cube
// vertex)
struct ScLocCsG {
  int typ, iu;
  bool sok;
  Real ds, dso;
  Real nv[3], xh[3];
  ScCsSt st;
};

// one shell's readers of the pass: c -> (m, k, j, d0 + dd).  The geometry is a policy of
// the kernel's template CSG (the same reads, rings, mu tables and segment otherwise):
//  - spherical polar (false): the foot from (theta, phi) (Geom, Foot, the table T), the
//    2 x 2 corners, one angle (al, ps) at the foot in the foot's own frame (Corners);
//  - cubed sphere (true): the foot from the cs stencil (GeomCs), each stencil cell read in
//    its own panel's frame at the foot (CornersCs, ScLocTurn: a seam's turn is part of
//    the angle read, no seam direction map), a cell's frame from vgd_lcp / vgd_csr.
//  (Cartesian: the frame is the global one, nothing turns: the slab's own sweep with
//  ray_local's set, rays/sc_cart_setup.cpp)
// the band read of a corner outside the block's interior, out of line: taken by the few
// lanes at a row's ends, its code (walls, maps, the owner's lookup) kept out of every
// ring read's inlined copy; the same arithmetic
KOKKOS_FUNCTION __attribute__((noinline))
Real ScLocRdOut(const ScOvRd &rd, const int m, const int q, const int kk, const int jj,
                const int iu) {
  return rd(m, q, kk, jj, iu);
}

struct ScLocSolve {
  bool inw, emi, tbh, dop;
  int wk;
  int si, sl, lcb, n1, is, ie, wb, nx2, nx3, c2, c3, n, d0, nd, spe, bko, bjo;
  // tsel (ray_local_turned): 0 every ray; 1 (outward pass) all but the turned rays; 2 the
  // turned rays of every outward shell from sl, one launch after the inward pass
  int tsel = 0, ncl = 1;
  // ray_local_turned_list: tsel 2 over the pairs tl (l << 8 | d), ncl = nmb nx2 nx3 lanes
  // each, phi fastest
  bool tlo = false;
  DvceArray1D<int> tl;
  bool kt = false;        // ray_local_layout = kt: sin, cos from tgk (m, j-wb, 4, k-wb)
  DvceArray4D<Real> tgk;
  Real iemit, itop;
  ScLocGrid g;
  decltype(RadiationVet::vgd_dir) dir;
  decltype(RadiationVet::vgd_trig) tg;
  decltype(MeshBlock::mb_size) sz;
  ScLG lg;
  DvceArray2D<Real> x1v, x1f;
  ScCsL cs;
  decltype(RadiationVet::vray_bf) bv;
  decltype(RadiationVet::vray_cnt) cnt;
  decltype(RadiationVet::vgd_x1f) xf;
  RadiationVet::ScIView vi;
  RadiationVet::ScTdK tdk;
  ScOvRd rd;
  bool rw = false;   // ray_local_ringwin: Corners reads each ring once
  // ray_local_cons: the psi read conservative (RingC); with ray_book_local, a turned reader
  // whose ring's mu cell straddles the turning mu also takes its lit part from the foot
  // (ScBkLocR, ray_local_cons_t3: 0 none, 1 both parts at their centres, 2 the turned part
  // along the reader's own line).  CS: the key's own kernel instantiations (ScLocSolveCs,
  // ScBkCs), so that the key's off kernels are the code before it
  bool cons = false;
  int ct3 = 2;
  int mf = 0;   // (ray_local_mu: the rings' weights mwt, m1 (i, ring, foot ring), c)
  int mni = 0;  // (the tables' rows: x1 level lv's shell i at mni lv + i, ScLocMuTable)
  DvceArray3D<Real> mwt, mw1;
  DvceArray3D<Real> mtt;   // (ray_local_mu 3: the turned part's weights, own shell's rings)
  DvceArray2D<Real> mfv;   // (ray_local_mu 3: (i, ring) the cell's share imaged in the foot,
                           // its turned part's centre mu (1: none))
  Kokkos::Array<Real, ScLocGrid::kR> mc;
  Kokkos::Array<Real, ScLocGrid::kR + 1> me;   // (the rings' mu cells' edges, from mu = 1)
  bool kl = false;        // ray_local_map = k
  bool dr = false;        // ray_local_direct
  bool ve = false;        // ray_local_edge: the corner rule only in shells with an edge
  DvceArray2D<int> edg;   // (m, i): 1 where some 2x2 stencil of shell i has an edge
  bool tab;               // ray_local_table: the geometry from T
  DvceArray5D<Real> T;    // (m, l, j - wb, d, 10)
  // several MeshBlocks along x1: the launch runs one level's blocks mo(mo0 + t), t <
  // its count; each block's first swept shell lcv(m) (ScCutSet: the cut on level 0, -1
  // above, whose first shell reads its x1 ghost shell, ScX1Hand)
  bool lev = false;
  int mo0 = 0;
  DvceArray1D<int> mo, lcv;
  KOKKOS_INLINE_FUNCTION
  int Lc(const int m) const {return lev ? lcv(m) : lcb;}
  // ray_local_ring's marks (Body<true>, ScLocRingMarks): no values read or written; each
  // band position of shell mki that a read of direction >= mkq0 takes (where the reader
  // ScOvRd's rd would read it, outside that block's interior) set in mk, band index
  // ((b n + q) c3 + k) c2 + j
  Kokkos::View<uint8_t*, DevMemSpace> mk;
  int mki = -1, mkq0 = 0;
  // the cubed sphere (CSG): the band cells' unit vectors cr and owner panels lp, the
  // blocks' panels bl, the unfold tables cm, nb, the band's owners ow, cells per panel
  // edge nc; glob (ray_local_frame = global): the rings fixed in the global frame, each
  // cell on its pass's branch; lvf (several MeshBlocks along x1): the launch's level
  bool glob = false;
  int nc = 0, lvf = -1;
  decltype(RadiationVet::vgd_csr) cr;
  decltype(RadiationVet::vgd_lcp) lp;
  decltype(RadiationVet::vgd_csblk) bl;
  decltype(RadiationVet::vgd_cscm) cm;
  decltype(RadiationVet::vgd_csnb) nb;
  decltype(RadiationVet::vgd_csown) ow;

  // the geometry of direction d at (m, j) in shell i (l), phi-free: the column at phi = 0
  // (the foot's phi offset is the same in every column); lc: the pass's first shell
  KOKKOS_INLINE_FUNCTION
  void Geom(const bool in, const int ii, const int ll, const int lc, const int m,
            const int j, const int d, ScLocG &o) const {
    GeomV(in, ii, ll, lc, m, j, dir(d,0), dir(d,1), dir(d,2), o);
  }
  // (the same for a direction (mu, mt, mp) of its own: ray_local_mu 3's turned part)
  KOKKOS_INLINE_FUNCTION
  void GeomV(const bool in, const int ii, const int ll, const int lc, const int m,
             const int j, const Real mu, const Real mt, const Real mp, ScLocG &o) const {
    const Real st = tg(m,0,j-wb,0), ct = tg(m,0,j-wb,1);
    // (n at phi = 0: e_r = (st, 0, ct), e_theta = (ct, 0, -st), e_phi = (0, 1, 0))
    const Real nx = mu*st + mt*ct, ny = mp, nz = mu*ct - mt*st;
    const Real r = x1v(m,ii), zr = r*fabs(mu), p2 = fmax(r*r - zr*zr, 0.0);
    ScRayChord(in, ll, lc, m, ii, zr, p2, x1v, x1f, true, o.typ, o.iu, o.ds, o.dso);
    const Real xu = r*st - o.ds*nx, yu = -o.ds*ny, zu = r*ct - o.ds*nz;
    const Real ru = sqrt(xu*xu + yu*yu + zu*zu);
    const Real thu = acos(fmin(fmax(zu/ru, -1.0), 1.0));
    const Real dph = atan2(yu, xu);
    const int sj = lg.Sj(m, wb);
    const Real fj = (j + sj) + (thu - lg.Th(sz, m, j, wb))/lg.Dx2(sz, m);
    const Real fk = dph/lg.Dx3(sz, m);
    o.dj = static_cast<int>(floor(fj)) - sj - j;
    o.dk = static_cast<int>(floor(fk));
    o.uj = fj - floor(fj);
    o.uk = fk - floor(fk);
    // the line's direction at the foot, in the foot's frame
    const Real stu = sin(thu), ctu = cos(thu), spu = sin(dph), cpu = cos(dph);
    const Real mur = (nx*xu + ny*yu + nz*zu)/ru;
    const Real at = nx*ctu*cpu + ny*ctu*spu - nz*stu;
    const Real ap = -nx*spu + ny*cpu;
    o.al = atan2(sqrt(at*at + ap*ap), mur);
    o.ps = atan2(ap, at);
  }

  // the foot of direction d at (m, j) in shell i (l): the table's or made here (the
  // first outward shell always here: the cut)
  KOKKOS_INLINE_FUNCTION
  void Foot(const int m, const int j, const int d, const int i, const int l,
            ScLocG &gm) const {
    if (tab && !(!inw && l == Lc(m))) {
      const int dq = d;
      gm.typ = static_cast<int>(T(m,l,j-wb,dq,0));
      gm.iu = i + static_cast<int>(T(m,l,j-wb,dq,1));
      gm.dj = static_cast<int>(T(m,l,j-wb,dq,2));
      gm.dk = static_cast<int>(T(m,l,j-wb,dq,3));
      gm.ds = T(m,l,j-wb,dq,4);
      gm.dso = T(m,l,j-wb,dq,5);
      gm.uj = T(m,l,j-wb,dq,6);
      gm.uk = T(m,l,j-wb,dq,7);
      gm.al = T(m,l,j-wb,dq,8);
      gm.ps = T(m,l,j-wb,dq,9);
    } else {
      Geom(inw, i, l, Lc(m), m, j, d, gm);
    }
  }

  // the cubed sphere's foot of the line through cell (m, k, j) of shell i (frame ec, unit
  // vector rh) along the local direction (l0, mt, mp), mu = n . r_hat (the chord's)
  KOKKOS_INLINE_FUNCTION
  void GeomCs(const bool in, const int i, const int ll, const int lc, const int m,
              const int k, const int j, const Real ec[3][3], const Real rh[3],
              const Real mu, const Real l0, const Real mt, const Real mp,
              ScLocCsG &o) const {
    ScLocToCart(l0, mt, mp, ec, o.nv);
    const Real r = x1v(m,i), zr = r*fabs(mu), p2 = fmax(r*r - zr*zr, 0.0);
    ScRayChord(in, ll, lc, m, i, zr, p2, x1v, x1f, true, o.typ, o.iu, o.ds, o.dso);
    for (int q = 0; q < 3; ++q) {o.xh[q] = r*rh[q] - o.ds*o.nv[q];}
    const Real iru = 1.0/sqrt(o.xh[0]*o.xh[0] + o.xh[1]*o.xh[1] + o.xh[2]*o.xh[2]);
    for (int q = 0; q < 3; ++q) {o.xh[q] *= iru;}
    const int lf = bl(m,3), ncm = nc >> lf;
    o.sok = ScCsStencil(o.xh, bl(m,0), bl(m,1), bl(m,2), wb, c2, c3, ncm, 0.5*M_PI/ncm,
                        cm, nb, o.st, lf);
    if (!o.sok) {Kokkos::atomic_add(&cnt(0), 1.0);}
    if (o.st.n == 0) {   // nothing in the band (counted): own column
      o.st.n = 1;
      o.st.k[0] = k;
      o.st.j[0] = j;
      o.st.w[0] = 1.0;
    }
  }

  // a corner's light at the line's angle (al, ps: in the corner's frame at the foot) from
  // its directions' values fv(q); rr the reader's ring, tm ray_local_mu 3's turned part,
  // typ the chord's, ino inward rings only.  Every geometry's
  template <bool CS, class F>
  KOKKOS_INLINE_FUNCTION
  Real Ang(const int typ, const bool tm, const int rr, const bool ino, const int m,
           const int i, const Real al, const Real ps, const F &fv) const {
    // (ray_local_cons: each ring's light by its mean over the reader's psi cell, RingC)
    const Real hwr = CS ? M_PI/g.nr[rr] : -1.0;
    if (mf > 0 && (typ == 1 || tm)) {   // (flux form in mu; psi ring by ring)
      // (the hemisphere read: the ring's, the turned part's the other)
      const int h0 = ((rr < ScLocGrid::kIn) != tm) ? 0 : ScLocGrid::kIn;
      const int h1 = h0 + ScLocGrid::kIn - 1;
      // (a polar ring, mu = +-1: its mu cell is a cap about the line, whose image at
      // the foot is a cap about the foot's own radial, every psi alike: each ring's
      // mean over psi.  The line's psi there, atan2 of round-off, is no azimuth)
      const Real hq = (g.nr[rr] == 1) ? M_PI : hwr;
      Real v = 0.0, ws = 0.0;
      if (rw) {
        // ray_local_ringwin: each ring's value once (rings q - 1, q, q + 1 kept as
        // named scalars and shifted along q; the same values as below, so the same
        // bits)
        Real vm = 0.0, vc = 0.0, vp = 0.0;
        bool hm = false, hc = false, hp = false;
#pragma unroll 1
        for (int q = h0; q <= h1; ++q) {
          if (q > h0) {vm = vc; hm = hc; vc = vp; hc = hp; hp = false;}
          const Real w = tm ? mtt((mni*(xf(m) >> 3) + i),rr,q) : mwt((mni*(xf(m) >> 3) + i),rr,q);
          if (w == 0.0) {continue;}
          ws += w;
          if (!hc) {vc = g.RingX(q, ps, hq, fv); hc = true;}
          const Real v0 = vc;
          v += w*v0;
          if (mf >= 2 && !tm && mw1((mni*(xf(m) >> 3) + i),rr,q) != 0.0) {   // (the limited slope in mu)
            Real sl = 0.0;
            if (q > h0 && q < h1) {
              if (!hm) {vm = g.RingX(q - 1, ps, hq, fv); hm = true;}
              if (!hp) {vp = g.RingX(q + 1, ps, hq, fv); hp = true;}
              const Real ga = (vm - v0)/(mc[q-1] - mc[q]);
              const Real gb = (v0 - vp)/(mc[q] - mc[q+1]);
              sl = (ga*gb > 0.0) ? ((fabs(ga) < fabs(gb)) ? ga : gb) : 0.0;
            }
            v += mw1((mni*(xf(m) >> 3) + i),rr,q)*sl;
          }
        }
      } else {
#pragma unroll 1
        for (int q = h0; q <= h1; ++q) {
          const Real w = tm ? mtt((mni*(xf(m) >> 3) + i),rr,q) : mwt((mni*(xf(m) >> 3) + i),rr,q);
          if (w == 0.0) {continue;}
          ws += w;
          const Real v0 = g.RingX(q, ps, hq, fv);
          v += w*v0;
          if (mf >= 2 && !tm && mw1((mni*(xf(m) >> 3) + i),rr,q) != 0.0) {   // (the limited slope in mu)
            Real sl = 0.0;
            if (q > h0 && q < h1) {
              const Real ga = (g.RingX(q - 1, ps, hq, fv) - v0)/(mc[q-1] - mc[q]);
              const Real gb = (v0 - g.RingX(q + 1, ps, hq, fv))/(mc[q] - mc[q+1]);
              sl = (ga*gb > 0.0) ? ((fabs(ga) < fabs(gb)) ? ga : gb) : 0.0;
            }
            v += mw1((mni*(xf(m) >> 3) + i),rr,q)*sl;
          }
        }
      }
      // (a cell straddling the turning mu: today's read, ScLocMuTable)
      return (ws > 0.0) ? fmax(v, 0.0) : g.At(al, ps, ino, fv, hwr);
    } else {
      return g.At(al, ps, ino, fv, hwr);
    }
  }

  // the cubed sphere's corners: each stencil cell of G read in its own panel's frame at
  // the foot G.xh (the in-panel turn and a seam's turn in one angle read), from its band
  // owner's values in shell G.iu
  template <bool CS = false>
  KOKKOS_INLINE_FUNCTION
  void CornersCs(const ScLocCsG &G, const bool tm, const int rr, const bool ino,
                 const int m, const int i, Real iq[4]) const {
    const int iu = G.iu;
    for (int e = 0; e < G.st.n; ++e) {
      const int kk = G.st.k[e], jj = G.st.j[e];
      Real ef[3][3], al, ps;
      ScLocCsFrame(lp(m,kk,jj), G.xh, ef);
      ScLocTurn(G.nv, ef, al, ps);
      const int om = ow(m,kk,jj,0), ok = ow(m,kk,jj,1), oj = ow(m,kk,jj,2);
      auto fv = [&](const int q) -> Real {return vi(om,q,ok,oj,iu);};
      iq[e] = Ang<CS>(G.typ, tm, rr, ino, m, i, al, ps, fv);
    }
  }

  // the cubed sphere's ray from its foot G (Body's ray for CSG): the inner face, or the
  // stencil cells' light (CornersCs) and the segment (ScSegFinish) as sp's; global frame
  // (glob): only the stencil cells on the pass's branch (today's cs, ScUpwindI)
  template <bool CS = false>
  KOKKOS_INLINE_FUNCTION
  Real RayCs(const ScLocCsG &G, const bool tm, const int rr, const int m, const int k,
             const int j, const int i, const int l, const int lc, const Real p2,
             const Real zr, const Real ch0, const Real s0, const Real nx, const Real ny,
             const Real nz) const {
    const int ty = G.typ, iu = G.iu;
    const ScCsA acc{G.st};
    ScLabMemo lab;
    auto fC = [&](const int v, const int kk, const int jj, const int ii) -> Real {
      return lab(cs, dop, v, m, kk, jj, ii, nx, ny, nz);
    };
    if (ty == 2) {
      // the inner face: emission, or the diffusion intensity (as the body kernel)
      return ScInnerFace(acc, fC, i, emi, iemit, x1f(m,i), x1v(m,i), x1v(m,i+1), p2,
                         ch0, G.ds, s0, -1.0, 0.0, nullptr, emi ? nullptr : &cnt(3));
    }
    // (global frame: the cell's own direction, read over the full range)
    const bool ino = !glob && (inw || (ty == 3));
    Real iq[4] = {0.0, 0.0, 0.0, 0.0};
    CornersCs<CS>(G, tm, rr, ino, m, i, iq);
    auto fI = [&](const int kk, const int jj) -> Real {
      for (int e = 0; e < G.st.n; ++e) {
        if (G.st.k[e] == kk && G.st.j[e] == jj) {return iq[e];}
      }
      return 0.0;
    };
    // (global frame: only the stencil cells where the line is on the pass's branch, as
    // today's cs; the others are not final.  Local: every cell is, mu per d)
    bool okv[4] = {true, true, true, true};
    bool all = true;
    if (glob) {
      const bool win = inw || (ty == 3);
      for (int e = 0; e < G.st.n; ++e) {
        const int kk = G.st.k[e], jj = G.st.j[e];
        const Real me = G.nv[0]*cr(m,kk,jj,0) + G.nv[1]*cr(m,kk,jj,1) +
                        G.nv[2]*cr(m,kk,jj,2);
        okv[e] = (win == ScInward(me));
        all = all && okv[e];
      }
    }
    Real ivu = 0.0;
    if (all) {
      for (int e = 0; e < G.st.n; ++e) {ivu += G.st.w[e]*iq[e];}
    } else {
      ivu = ScUpwindI(acc, fI, okv, false);
    }
    auto lin = [&](const int v) {
      Real sm = 0.0;
      for (int e = 0; e < G.st.n; ++e) {sm += G.st.w[e]*fC(v, G.st.k[e], G.st.j[e], iu);}
      return exp(sm);
    };
    const Real chu = lin(0), su = lin(1);
    const int iu2 = 2*iu - i;
    const int iuu = (ty == 1 && iu2 >= is && iu2 <= ie) ? iu2 : iu;
    const int id2 = 2*i - iu;
    const int idd = (ty == 1 && id2 >= is && id2 <= ie) ? id2 : i;
    // (ray_slope: the own cell's step of S toward the next shell, as sp's)
    const Real dv = (spe == 4 && ty == 1) ?
                    ScOwnD0(cs, x1f, xf(m), 1, m, k, j, i, id2, is, ie, s0) : 0.0;
    return ScSegFinish(acc, fI, fI, fC, okv, iu, k, j, i, ivu, ivu, chu, su, ch0, s0,
                       G.ds, G.dso, true, spe, ty, l, lc, p2, x1f(m,i), zr, 3, iuu, idd,
                       nullptr, G.sok ? wk : 0, dv);
  }

  // ray_local's read of a foot's four corners: each corner's light at the line's angle
  // (al, ps in the foot's frame), from its directions' values in shell G.iu (rr: the
  // reader's ring; tm: ray_local_mu 3's turned part); also ray_book_local's shares
  template <bool MK = false, bool CS = false>
  KOKKOS_INLINE_FUNCTION
  void Corners(const ScLocG &G, const bool tm, const int rr, const int m, const int i,
               const ScSt4 &st4, Real iq[4], const int ne = 4) const {
    const int typ = G.typ, iu = G.iu;
    const Real al = G.al, ps = G.ps;
    const bool ino = inw || (typ == 3);
    int c3s;
    const int64_t b = vi.Base(m, iu, c3s);
    // (loops kept rolled: unrolled, each corner and ring had its own inlined copy of the
    // ring reads and the band read, and the kernels were instruction-fetch bound; the
    // same operations in the same order, so the same bits)
#pragma unroll 1
    for (int e = 0; e < ne; ++e) {
      const int kk = st4.K(e), jj = st4.J(e);
      const bool act = (kk >= wb && kk < wb + nx3 && jj >= wb && jj < wb + nx2);
      // (ray_local_layout = k: value (q, kk, jj) at b + kk + c3s (q + n jj); else at
      // b + q + n (kk + c3s jj))
      const int64_t be = vi.kf ? (b + kk + static_cast<int64_t>(c3s)*n*jj)
                               : (b + static_cast<int64_t>(n)*(kk + static_cast<int64_t>(c3s)*jj));
      const int64_t sq = vi.kf ? static_cast<int64_t>(c3s) : 1;
      // the corner's light at the line's angle from its directions' values fv(q)
      auto ang = [&](const auto &fv) -> Real {
        return Ang<CS>(typ, tm, rr, ino, m, i, al, ps, fv);
      };
      // (one read for every corner: an active corner's light from vi.d, with or without
      // ray_local_direct, else the band read rd; one instantiation of ang)
      auto fvc = [&](const int q) -> Real {
        if constexpr (MK) {   // (ray_local_ring: mark where rd reads, outside interiors)
          if (!act && iu == mki && q >= mkq0) {
            rd.Reads(m, q, kk, jj, [&](const ScOvAt &a, const int qq, const Real, const Real) {
              if (a.k >= wb && a.k < wb + nx3 && a.j >= wb && a.j < wb + nx2) {return;}
              mk(((static_cast<int64_t>(a.b)*n + qq)*c3 + a.k)*c2 + a.j) = 1;
            });
          }
          return 0.0;
        } else {
          return act ? vi.d(be + sq*q) : ScLocRdOut(rd, m, q, kk, jj, iu);
        }
      };
      iq[e] = ang(fvc);
    }
  }

  KOKKOS_INLINE_FUNCTION
  void operator()(const int c) const {Op<false>(c);}

  template <bool CS, bool CSG = false>
  KOKKOS_INLINE_FUNCTION
  void Op(const int c) const {
    if (tsel == 2 && tlo) {   // (c -> pair c / ncl; (m, j, k) of c % ncl, k fastest)
      const int pr = tl(c/ncl), r = c % ncl;
      const int l = pr >> 8;
      Body<false, CS>(pr & 0xff, wb + (r/nx3) % nx2, wb + r % nx3, r/(nx3*nx2), is + l, l);
      return;
    }
    if (tsel == 2) {   // (c -> shell sl + c / ncl, the shell's item c % ncl)
      const int l = sl + c/ncl;
      Run<false, CS>(c % ncl, is + l, l);
      return;
    }
    Run<false, CS, CSG>(c, si, sl);
  }

  template <bool MK = false, bool CS = false, bool CSG = false>
  KOKKOS_INLINE_FUNCTION
  void Run(const int c, const int i, const int l) const {
    // (kl, ray_local_map = k: lanes along phi, consecutive k at one (m, j, d): one
    // geometry per warp; else lanes along the directions)
    int d, j, k, m;
    if (kl) {
      k = wb + c % nx3;
      int t = c/nx3;
      d = d0 + t % nd;
      t /= nd;
      j = wb + t % nx2;
      m = t/nx2;
    } else {
      d = d0 + c % nd;
      int t = c/nd;
      j = wb + t % nx2;
      t /= nx2;
      k = wb + t % nx3;
      m = t/nx3;
    }
    if (lev) {m = mo(mo0 + m);}
    Body<MK, CS, CSG>(d, j, k, m, i, l);
  }

  // MK (ray_local_ring's marks): the same feet and reads, marked, nothing else; CS:
  // ray_local_cons; CSG: the cubed sphere's geometry (GeomCs, CornersCs)
  template <bool MK = false, bool CS = false, bool CSG = false>
  KOKKOS_INLINE_FUNCTION
  void Body(const int d, const int j, const int k, const int m, const int i,
            const int l) const {
    static_assert(!(MK && CSG), "ray_local_ring: spherical polar only");
    if constexpr (CSG) {   // (several MeshBlocks along x1: this level's)
      if (lvf >= 0 && (xf(m) >> 3) != lvf) {return;}
    }
    // (the block's first swept shell; the cubed sphere's per block, ScCutSet)
    const int lc = CSG ? lcv(m) : Lc(m);
    Real nx, ny, nz;
    using GT = std::conditional_t<CSG, ScLocCsG, ScLocG>;
    Real ec[3][3], rh[3];   // (the cubed sphere: the cell's frame and unit vector)
    // (cubed sphere, ray_local_frame = global: mu = n . r_hat, the pass's branch per cell)
    Real mu = dir(d,0);
    if constexpr (CSG) {
      for (int q = 0; q < 3; ++q) {rh[q] = cr(m,k,j,q);}
      ScLocCsFrame(lp(m,k,j), rh, ec);
      Real nv[3];
      ScLocToCart(dir(d,0), dir(d,1), dir(d,2), ec, nv);
      if (glob) {
        mu = nv[0]*rh[0] + nv[1]*rh[1] + nv[2]*rh[2];
        if (inw != ScInward(mu)) {return;}
      }
      nx = nv[0];
      ny = nv[1];
      nz = nv[2];
    } else {
    Real st, ct, sp, cp;
    if (kt) {
      st = tgk(m,j-wb,0,k-wb);
      ct = tgk(m,j-wb,1,k-wb);
      sp = tgk(m,j-wb,2,k-wb);
      cp = tgk(m,j-wb,3,k-wb);
    } else {
      st = tg(m,k-wb,j-wb,0);
      ct = tg(m,k-wb,j-wb,1);
      sp = tg(m,k-wb,j-wb,2);
      cp = tg(m,k-wb,j-wb,3);
    }
    ScLocCart(mu, dir(d,1), dir(d,2), st, ct, sp, cp, nx, ny, nz);
    }
    const Real r = x1v(m,i), zr = r*fabs(mu), p2 = fmax(r*r - zr*zr, 0.0);
    const Real gc = ScGam(bv, dop, m, k + bko, j + bjo, i, nx, ny, nz);
    const Real gs = 1.0/SQR(SQR(gc));
    const Real ch0 = exp(cs(m,0,k,j,i))*gc, s0 = exp(cs(m,1,k,j,i))*gs;
    Real iv, dst;
    if (inw && l == n1 - 1 && (xf(m) & 2)) {
      // top face: extrapolated S (vacuum) or the bath, attenuated (as the body kernel)
      const Real rtop = x1f(m,ie+1);
      const Real ds = sqrt(fmax(rtop*rtop - p2, 0.0)) - zr;
      const Real sbl = exp(ScLab(cs, dop, 1, m, k, j, i-1, nx, ny, nz));
      iv = ScTopInflow(ch0, ds, s0, sbl, tbh, itop);
      dst = ds;
    } else {
      // the foot's geometry (phi-free: the same in every column of a theta row), from the
      // table (ray_local_table) or made here; the first outward shell always here (cut)
      GT gm;
      if constexpr (CSG) {
        GeomCs(inw, i, l, lc, m, k, j, ec, rh, mu, dir(d,0), dir(d,1), dir(d,2), gm);
      } else {
        Foot(m, j, d, i, l, gm);
      }
      // (the foot of the line along (mu, mt, mp) in the frame of d, the parts below)
      auto geov = [&](const Real a, const Real b, const Real c, GT &o) {
        if constexpr (CSG) {
          GeomCs(inw, i, l, lc, m, k, j, ec, rh, a, a, b, c, o);
        } else {
          GeomV(inw, i, l, lc, m, j, a, b, c, o);
        }
      };
      const int typ = gm.typ;
      int rr = 0;   // (the ring of d)
      while (rr < ScLocGrid::kR - 1 && g.off[rr + 1] <= d) {++rr;}
      // (ray_local_turned: the turned rays in their own launch, after the inward pass)
      if ((tsel == 1 && typ == 3) || (tsel == 2 && typ != 3)) {return;}
      dst = (typ == 2) ? 0.0 : gm.ds;
      // the ray's light from its foot: G the geometry; tm, ray_local_mu 3's turned part of a
      // straddling ring (typ 3, the own shell's inward rings by mtt)
      auto ray = [&](const GT &G, const bool tm) -> Real {
      if constexpr (CSG) {
        return RayCs<CS>(G, tm, rr, m, k, j, i, l, lc, p2, zr, ch0, s0, nx, ny, nz);
      } else {
      const int typ = G.typ, iu = G.iu;
      const Real ds = G.ds, dso = G.dso;
      Real iv;
      int j0 = j + G.dj, k0 = k + G.dk;
      Real uj = G.uj, uk = G.uk;
      bool clp = false;
      if (j0 < 0) {j0 = 0; uj = 0.0; clp = true;}
      if (j0 > c2 - 2) {j0 = c2 - 2; uj = 1.0; clp = true;}
      if (k0 < 0) {k0 = 0; uk = 0.0; clp = true;}
      if (k0 > c3 - 2) {k0 = c3 - 2; uk = 1.0; clp = true;}
      if (clp && !MK) {Kokkos::atomic_add(&cnt(0), 1.0);}
      const ScSt4 st4{k0, k0 + 1, j0, j0 + 1, uj, uk};
      if constexpr (MK) {
        if (typ != 2) {
          Real iq[4];
          Corners<true, CS>(G, tm, rr, m, i, st4, iq);
        }
        return 0.0;
      }
      ScLabMemo lab;
      auto fC = [&](const int v, const int kk, const int jj, const int ii) -> Real {
        return lab(cs, dop, v, m, kk, jj, ii, nx, ny, nz);
      };
      if (typ == 2) {
        // the inner face: emission, or the diffusion intensity (as the body kernel)
        iv = ScInnerFace(st4, fC, i, emi, iemit, x1f(m,i), x1v(m,i), x1v(m,i+1), p2, ch0,
                         ds, s0, -1.0, 0.0, nullptr, emi ? nullptr : &cnt(3));
      } else {
        Real iq[4];
        Corners<false, CS>(G, tm, rr, m, i, st4, iq);
        auto fI4 = [&](const int kk, const int jj) -> Real {
          return (kk == k0) ? ((jj == j0) ? iq[0] : iq[1]) : ((jj == j0) ? iq[2] : iq[3]);
        };
        const Real ivu = st4.Interp(fI4);
        auto lin = [&](const int v) {
          return exp(st4.Interp([&](const int kk, const int jj) {
            return fC(v, kk, jj, iu);
          }));
        };
        const Real chu = lin(0), su = lin(1);
        const bool ok[4] = {true, true, true, true};
        // (ray_local_edge: no corner rule where no stencil of shell iu has an edge, whose
        // share is 0 there: the same bits)
        const int vm = (ve && edg(m,iu) == 0) ? 0 : 3;
        const int iu2 = 2*iu - i;
        const int iuu = (typ == 1 && iu2 >= is && iu2 <= ie) ? iu2 : iu;
        const int id2 = 2*i - iu;
        const int idd = (typ == 1 && id2 >= is && id2 <= ie) ? id2 : i;
        // (ray_slope: the own cell's step of S toward the next shell, as the plain
        // shells' kernel)
        const Real dv = (spe == 4 && typ == 1) ?
                        ScOwnD0(cs, x1f, xf(m), 1, m, k, j, i, id2, is, ie, s0) : 0.0;
        iv = ScSegFinish(st4, fI4, fI4, fC, ok, iu, k, j, i, ivu, ivu, chu, su, ch0, s0,
                         ds, dso, true, spe, typ, l, lc, p2, x1f(m,i), zr, vm, iuu, idd,
                         nullptr, clp ? 0 : wk, dv);
      }
      return iv;
      }
      };
      iv = ray(gm, false);
      // (ray_local_mu 3: a straddling ring's turned part, its own line at the part's
      // centre mu, psi as d's, booked by its share of the cell)
      if (mf == 3 && typ == 1 && !inw && mfv((mni*(xf(m) >> 3) + i),rr) < 1.0) {
        const Real fv0 = mfv((mni*(xf(m) >> 3) + i),rr), mr = mfv((mni*(xf(m) >> 3) + i),ScLocGrid::kR + rr);
        const Real mtd = dir(d,1), mpd = dir(d,2), sr = sqrt(fmax(mtd*mtd + mpd*mpd, 1.0e-300));
        const Real sn = sqrt(fmax(1.0 - mr*mr, 0.0))/sr;
        GT g2;
        geov(mr, mtd*sn, mpd*sn, g2);
        if (g2.typ == 3) {iv = fv0*iv + (1.0 - fv0)*ray(g2, true);}
      }
      // (ray_local_cons: no lit part for a turned ray whose ring's mu cell straddles mu_t,
      // unlike ray_book_local's readers: plain ray_local carries a point value per node, the
      // light along the node's own line, and that line turns; the split would make the
      // reader the |mu| dmu mean of its cell, whose centre is off the node by a share that
      // changes with dr (the books carry the cells' means and book the lit part's light))
      // (ray_local_mu >= 1, the first outward shell on an inner face: the ring whose mu cell
      // holds the face's cone edge mu_c takes the face's light over the lit part of its
      // cell (mu > mu_c) and the turned light over the rest, each by its share of |mu| dmu,
      // each along its own line at the part's centre mu)
      if (mf > 0 && !inw && l == lc && (typ == 2 || typ == 3)) {
        const Real rc = x1f(m,i)/x1v(m,i);
        const Real muc = sqrt(fmax(1.0 - rc*rc, 0.0));
        const Real ea = me[rr+1], eb = me[rr];
        if (rr < ScLocGrid::kIn && ea < muc && muc < eb) {
          auto F = [](const Real x) {return 0.5*x*fabs(x);};
          auto Gm = [](const Real x) {return x*x*fabs(x)/3.0;};
          const Real fl = (F(eb) - F(muc))/(F(eb) - F(ea));
          const Real ml = (Gm(eb) - Gm(muc))/(F(eb) - F(muc));
          const Real mt0 = (Gm(muc) - Gm(ea))/(F(muc) - F(ea));
          const Real mtd = dir(d,1), mpd = dir(d,2);
          const Real sr = sqrt(fmax(mtd*mtd + mpd*mpd, 1.0e-300));
          GT gl, gt;
          Real sn = sqrt(fmax(1.0 - ml*ml, 0.0))/sr;
          geov(ml, mtd*sn, mpd*sn, gl);
          sn = sqrt(fmax(1.0 - mt0*mt0, 0.0))/sr;
          geov(mt0, mtd*sn, mpd*sn, gt);
          if (gl.typ == 2 && gt.typ == 3) {
            iv = fl*ray(gl, false) + (1.0 - fl)*ray(gt, false);
          }
        }
      }
    }
    if constexpr (!MK) {vi(m,d,k,j,i) = tdk.Step(iv, ch0, dst, s0, m, d, k, j, i);}
  }
};

// ray_local_ring: the marks of one shell's outward readers (ScLocRingMarks); CS:
// ray_local_cons's reads (RingC reads more of a ring's nodes)
template <bool CS = false>
struct ScLocMarkK {
  ScLocSolve s;
  KOKKOS_INLINE_FUNCTION
  void operator()(const int c) const {s.template Run<true, CS>(c, s.si, s.sl);}
};

// the cubed sphere's shell kernel (CS: ray_local_cons's own instantiation)
template <bool CS>
struct ScLocSolveCsg {
  ScLocSolve s;
  KOKKOS_INLINE_FUNCTION void operator()(const int c) const {s.template Op<CS, true>(c);}
};

// ray_local_cons: the shell kernel's conservative instantiation (its own kernel)
struct ScLocSolveCs {
  ScLocSolve s;
  KOKKOS_INLINE_FUNCTION void operator()(const int c) const {s.template Op<true>(c);}
};

}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScLocSet
//! \brief ray_local's 126 directions (mu_r, mu_theta, mu_phi, w), local components,
//! ring by ring from mu = +1 (sc_local.hpp)

void RadiationVet::ScLocSet(std::vector<double> &d) const {
  std::vector<double> x, w;
  ScGll(ScLocGrid::kR, x, w);   // (x[15] = 1: the outward radial direction)
  d.clear();
  for (int r = 0; r < ScLocGrid::kR; ++r) {
    const int h = (r < ScLocGrid::kIn) ? r : (ScLocGrid::kR - 1 - r);
    const double mu = (r < ScLocGrid::kIn) ? x[ScLocGrid::kR - 1 - h]
                                            : -x[ScLocGrid::kR - 1 - h];
    const double wr = w[ScLocGrid::kR - 1 - h];
    const int nn = kLocCnt[h];
    const double s = (h == 0) ? 0.0 : std::sqrt(std::max(1.0 - mu*mu, 0.0));
    for (int k = 0; k < nn; ++k) {
      const double p = (k + 0.5)*2.0*M_PI/nn;
      d.push_back(mu);
      d.push_back(s*std::cos(p));
      d.push_back(s*std::sin(p));
      d.push_back(0.5*wr/nn);
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScLocMuTable
//! \brief ray_local_mu 1: per shell i and ring r, the weights of the foot's rings q.  Ring
//! r's mu cell [e_(r+1), e_r] (edges at the rings' cumulative weights from mu = 1) maps
//! along the straight lines to the foot's shell (r_i^2 (1 - mu^2) = r_u^2 (1 - mu'^2), the
//! same sign), where it overlaps the foot's cells; each overlap weighs by its measure
//! |mu'| dmu', over the whole image's.  The flux through the sphere, r^2 |mu| dmu, is the
//! same on both ends, so r^2 F is kept in vacuum; the weights add up to 1 (uniform light
//! stays uniform).  Lines that turn before the foot (outward rays below
//! mu_t = sqrt(1 - r_u^2/r_i^2)) are not in a typ 1 ray's image: it is clipped there.
//! ray_local_mu 2: the foot's light linear in mu within each cell about its |mu|-weighted
//! centre c_q (its mean there, so the cell's flux is kept), the slope limited (minmod of
//! the neighbours' differences, the pass's hemisphere only); m1 the slopes' weights

void RadiationVet::ScLocMuTable() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int ni = indcs.nx1 + 2*indcs.ng, kR = ScLocGrid::kR;
  // (several MeshBlocks along x1, the cubed sphere: one table per x1 level lv, rows
  // lv ni + i, from the radii of a local block of that level; one level: rows i)
  const int nlv = std::max(vgd_nb1, 1), nr = nlv*ni;
  if (vgd_loc_mt.extent_int(0) == nr) {return;}
  vgd_loc_mt = DvceArray3D<Real>("vet_loc_mt", nr, kR, kR);
  vgd_loc_m1 = DvceArray3D<Real>("vet_loc_m1", nr, kR, kR);
  vgd_loc_mtt = DvceArray3D<Real>("vet_loc_mtt", nr, kR, kR);
  vgd_loc_mfv = DvceArray2D<Real>("vet_loc_mfv", nr, 2*kR);
  auto h = Kokkos::create_mirror_view(vgd_loc_mt);
  auto h1 = Kokkos::create_mirror_view(vgd_loc_m1);
  auto ht = Kokkos::create_mirror_view(vgd_loc_mtt);
  auto hf = Kokkos::create_mirror_view(vgd_loc_mfv);
  std::vector<double> x, w;
  ScGll(kR, x, w);
  // edges, ring r from mu = 1 down: ring r's weight is w[kR - 1 - r] (x ascending)
  std::vector<double> e(kR + 1, 1.0);
  for (int r = 0; r < kR; ++r) {e[r+1] = e[r] - w[kR - 1 - r];}
  e[kR] = -1.0;
  vgd_loc_e = e;
  auto x1v = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pmy_pack->pcoord->x1v);
  auto xfh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_x1f);
  std::vector<int> mlv(nlv, -1);   // (a local block of each level; -1: none, rows unread)
  for (int m = pmy_pack->nmb_thispack - 1; m >= 0; --m) {
    const int lv = (nlv > 1) ? (xfh(m) >> 3) : 0;
    if (lv >= 0 && lv < nlv) {mlv[lv] = m;}
  }
  auto F = [](const double a) {return 0.5*a*std::fabs(a);};   // (int |mu| dmu)
  auto G = [](const double a) {return a*a*std::fabs(a)/3.0;};   // (int |mu| mu dmu)
  // (ray_local_mu 2: each cell's |mu|-weighted centre, where its linear light is its mean)
  for (int q = 0; q < kR; ++q) {
    const double d1 = F(e[q]) - F(e[q+1]);
    vgd_loc_c[q] = (d1 != 0.0) ? (G(e[q]) - G(e[q+1]))/d1 : 0.5*(e[q] + e[q+1]);
  }
  for (int lv = 0; lv < nlv; ++lv) {
  const int mb = (mlv[lv] >= 0) ? mlv[lv] : 0;   // (radii of the level's block)
  for (int i = 0; i < ni; ++i) {
    const int ir = lv*ni + i;
    for (int r = 0; r < kR; ++r) {
      for (int q = 0; q < kR; ++q) {h(ir,r,q) = 0.0; h1(ir,r,q) = 0.0; ht(ir,r,q) = 0.0;}
      hf(ir,r) = 1.0;
      hf(ir,kR + r) = 0.0;
      const bool out = (r < ScLocGrid::kIn);
      const int iu = out ? i - 1 : i + 1;
      if (iu < 0 || iu >= ni || mlv[lv] < 0) {continue;}
      const double q2 = std::pow(x1v(mb,i)/x1v(mb,iu), 2);
      auto mp = [&](const double mu) {   // (the image; NaN: the line turns)
        const double a = 1.0 - q2*(1.0 - mu*mu);
        return (a < 0.0) ? std::nan("") : std::copysign(std::sqrt(a), mu);
      };
      double a = e[r+1], b = e[r];
      if (out) {   // (outward: mu' real for mu >= mu_t)
        const double mt = (q2 > 1.0) ? std::sqrt(1.0 - 1.0/q2) : 0.0;
        // (a cell that straddles the turning mu: part of it turns in its own shell, no
        // image in the foot's.  mu 1, 2: such a ring keeps the semi-Lagrangian read; 3:
        // the part above mu_t by the foot's rings, the part below by the own shell's
        // inward rings (the turned line comes back at -mu), each by its share of the
        // cell's |mu| dmu)
        if (mt > a) {
          if (vgd_loc_mu != 3 || !(b > mt)) {continue;}
          const double ft = (F(mt) - F(a))/(F(b) - F(a));
          hf(ir,r) = 1.0 - ft;
          hf(ir,kR + r) = (G(mt) - G(a))/(F(mt) - F(a));
          for (int q = 0; q < kR; ++q) {   // (image [-mt, -a] on the inward rings)
            const double lo = std::max(-mt, e[q+1]), hi = std::min(-a, e[q]);
            if (hi > lo) {ht(ir,r,q) = (F(hi) - F(lo))/(F(-a) - F(-mt));}
          }
          a = mt;
        }
      } else {   // (inward: q2 < 1, always real; the same for any mu)
        if (q2 > 1.0) {
          const double mt = -std::sqrt(1.0 - 1.0/q2);
          b = std::min(b, mt);
          if (!(b > a)) {continue;}
        }
      }
      const double A = mp(a), B = mp(b), tot = F(B) - F(A);
      if (!(std::fabs(tot) > 0.0)) {continue;}
      for (int q = 0; q < kR; ++q) {
        const double lo = std::max(A, e[q+1]), hi = std::min(B, e[q]);
        if (hi > lo) {
          h(ir,r,q) = (F(hi) - F(lo))/tot;
          // (the slope's weight: int |mu'| (mu' - c_q) dmu' over the overlap)
          h1(ir,r,q) = ((G(hi) - G(lo)) - vgd_loc_c[q]*(F(hi) - F(lo)))/tot;
        }
      }
    }
  }
  }
  // ray_jiang_lean_limb (rays/sc_jlx.hpp, ScJlx::G): ray_local's slope weights are not
  // read by the lean ray, so their rows hold its built-once limb profile per (row, outward
  // ring r): [0] ft, the share of r's cell below the turning mu (it turns in its own
  // shell); [1] wo, the own part's weight of a two-level ring r straddling the core's limb
  // mu_c at the foot (own = id + (ik - id) wo); [2] f1, the lit share of ring r+1 when it
  // straddles mu_c; [3] pl, the lit weight of r's image slice in ring r+1 (low = pl il +
  // (1 - pl) id).  wo, f1 < 0: none (wo = 0 is a ring whose own part is all dark)
  if (vgd_jlx && (vgd_jlx_mu & 24)) {
    const bool lbk = (vgd_jlx_mu & 8) != 0, tuk = (vgd_jlx_mu & 16) != 0;
    const double rcore = pmy_pack->pmesh->mesh_size.x1min;
    for (int lv = 0; lv < nlv; ++lv) {
      if (mlv[lv] < 0) {continue;}
      const int mb = mlv[lv];
      for (int i = 1; i < ni; ++i) {
        const int ir = lv*ni + i;
        const double r = x1v(mb,i), ru = x1v(mb,i-1);
        const double mt = (r > ru) ? std::sqrt(1.0 - (ru*ru)/(r*r)) : 0.0;
        const double mc = std::sqrt(std::max(1.0 - (rcore*rcore)/(ru*ru), 0.0));
        const double s2 = (r/ru)*(r/ru);
        auto back = [&](const double x) {return std::sqrt(std::max(1.0 - s2*(1.0 - x*x), 0.0));};
        for (int r0 = 0; r0 < ScLocGrid::kIn; ++r0) {
          h1(ir,r0,0) = 0.0;
          h1(ir,r0,1) = -1.0;
          h1(ir,r0,2) = -1.0;
          h1(ir,r0,3) = 0.0;
          h1(ir,r0,4) = 0.0;
          const double b = e[r0], a = e[r0+1], a1 = (r0 + 1 < ScLocGrid::kIn) ? e[r0+2] : a;
          if (tuk && a < mt && mt < b) {h1(ir,r0,0) = (F(mt) - F(a))/(F(b) - F(a));}
          if (lbk && a < mc && mc < b) {
            const double fl = (F(b) - F(mc))/(F(b) - F(a));
            const double hi = std::min(std::max(back(b), a), b);
            const double ml = std::max(F(hi) - F(std::max(a, mc)), 0.0);
            const double md = std::max(F(std::min(hi, mc)) - F(a), 0.0);
            h1(ir,r0,1) = ((ml + md > 0.0) ? ml/(ml + md) : 1.0)/fl;
          }
          if (lbk && r0 + 1 < ScLocGrid::kIn && a1 < mc && mc < a) {
            h1(ir,r0,2) = (F(a) - F(mc))/(F(a) - F(a1));
            const double ap = back(a);
            if (ap >= a1) {
              const double ml = std::max(F(a) - F(std::max(ap, mc)), 0.0);
              const double md = std::max(F(std::min(a, mc)) - F(ap), 0.0);
              h1(ir,r0,3) = (ml + md > 0.0) ? ml/(ml + md) : 1.0;
            } else {   // (the image reaches below ring r+1: that part at the dark level)
              const double mi = F(a) - F(a1), mo = F(a1) - F(ap);
              h1(ir,r0,3) = (F(a) - F(mc))/(mi + mo);
            }
          }
          // ([4] the reader's flag: any profile at all, one load in the kernel)
          h1(ir,r0,4) = (h1(ir,r0,0) > 0.0 || h1(ir,r0,1) >= 0.0 || h1(ir,r0,2) >= 0.0)
                        ? 1.0 : 0.0;
        }
      }
    }
  }
  Kokkos::deep_copy(vgd_loc_mt, h);
  Kokkos::deep_copy(vgd_loc_m1, h1);
  Kokkos::deep_copy(vgd_loc_mtt, ht);
  Kokkos::deep_copy(vgd_loc_mfv, hf);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScSweepLoc
//! \brief one sweep of ray_local: inward pass top-down, outward bottom-up, each shell's
//! band exchanged after it (every direction)

void RadiationVet::ScSweepLoc() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int n1 = indcs.nx1, is = indcs.is, lcut = vgd_scut, wb = vgd_w;
  const int nmb = pmy_pack->nmb_thispack;
  vgd_hsweep += 1;
  if (static_cast<int>(vgd_trig.extent(0)) != nmb) {
    Kokkos::realloc(vgd_trig, nmb, indcs.nx3, indcs.nx2, 4);
    auto tw_ = vgd_trig;
    const ScLG lg_ = vgd_lg;
    auto &mbsize = pmy_pack->pmb->mb_size;
    par_for("vet_loc_trig", vgd_cur, 0, nmb - 1, wb, wb + indcs.nx3 - 1, wb,
            wb + indcs.nx2 - 1,
    KOKKOS_LAMBDA(const int m, const int k, const int j) {
      const Real th = lg_.Th(mbsize, m, j, wb), ph = lg_.Ph(mbsize, m, k, wb);
      tw_(m,k-wb,j-wb,0) = sin(th);
      tw_(m,k-wb,j-wb,1) = cos(th);
      tw_(m,k-wb,j-wb,2) = sin(ph);
      tw_(m,k-wb,j-wb,3) = cos(ph);
    });
  }
  if (vgd_loc_kf) {
    // ray_local_layout = k: the kernel's gas phi-fastest, vgd_cs transposed (the same
    // values; the closure and the face kernels keep reading vgd_cs)
    const int nv = ScDop() ? vgd_cs.extent_int(1) : 2;
    const int c3 = vgd_cs.extent_int(2), c2 = vgd_cs.extent_int(3);
    const int c1 = vgd_cs.extent_int(4);
    if (vgd_csk.extent_int(0) != nmb || vgd_csk.extent_int(1) != nv ||
        vgd_csk.extent_int(2) != c1 || vgd_csk.extent_int(3) != c2 ||
        vgd_csk.extent_int(4) != c3) {
      vgd_csk = DvceArray5D<Real>(Kokkos::view_alloc("vet_loc_csk",
                                  Kokkos::WithoutInitializing), nmb, nv, c1, c2, c3);
    }
    auto ck_ = vgd_csk;
    auto cw_ = vgd_cs;
    par_for("vet_loc_csk", vgd_cur, 0, nmb - 1, 0, nv - 1, 0, c1 - 1, 0, c2 - 1, 0,
            c3 - 1,
    KOKKOS_LAMBDA(const int m, const int v, const int i, const int j, const int k) {
      ck_(m,v,i,j,k) = cw_(m,v,k,j,i);
    });
  }
  if (vgd_loc_kt) {
    // ray_local_layout = kt: the kernel's sin, cos and the step's I^n phi-fastest copies
    const int nx2 = indcs.nx2, nx3 = indcs.nx3;
    if (vgd_trigk.extent_int(0) != nmb) {
      vgd_trigk = DvceArray4D<Real>("vet_loc_trigk", nmb, nx2, 4, nx3);
      auto tk_ = vgd_trigk;
      auto tw_ = vgd_trig;
      par_for("vet_loc_trigk", vgd_cur, 0, nmb - 1, 0, nx2 - 1, 0, 3, 0, nx3 - 1,
      KOKKOS_LAMBDA(const int m, const int j, const int c, const int k) {
        tk_(m,j,c,k) = tw_(m,k,j,c);
      });
    }
    const ScTdK t = ScTd();
    if (t.q != 0.0) {
      const int e0 = t.a.extent_int(0), e1 = t.a.extent_int(1), e2 = t.a.extent_int(2);
      const int e3 = t.a.extent_int(3), e4 = t.a.extent_int(4);
      if (vgd_tdk.extent_int(0) != e0 || vgd_tdk.extent_int(1) != e1 ||
          vgd_tdk.extent_int(2) != e2 || vgd_tdk.extent_int(3) != e4 ||
          vgd_tdk.extent_int(4) != e3) {
        vgd_tdk = RayArr5D();
        vgd_tdk = RayArr5D(Kokkos::view_alloc("vet_loc_tdk", Kokkos::WithoutInitializing),
                           e0, e1, e2, e4, e3);
      }
      auto ak_ = vgd_tdk;
      auto a_ = t.a;
      par_for("vet_loc_tdk", vgd_cur, 0, e0 - 1, 0, e1 - 1, 0, e2 - 1, 0, e4 - 1, 0,
              e3 - 1,
      KOKKOS_LAMBDA(const int ms, const int it, const int jt, const int d, const int kq) {
        ak_(ms,it,jt,d,kq) = a_(ms,it,jt,kq,d);
      });
    }
  }
  if (vgd_loc_ve || vgd_ja) {   // (ray_jiang: its corner rule only where an edge is)
    // ray_local_edge: the shells with a stencil whose chi ratio may exceed the corner
    // rule's (ScOvGeo's test: conservative, a moving gas widened by 2 atanh|beta|)
    const int c1 = n1 + 2*indcs.ng, c2 = indcs.nx2 + 2*wb, c3 = indcs.nx3 + 2*wb;
    if (vgd_loced.extent_int(0) != nmb) {
      vgd_loced = DvceArray2D<int>("vet_loc_edge", nmb, c1);
    }
    Kokkos::deep_copy(vgd_cur, vgd_loced, 0);
    auto ed_ = vgd_loced;
    auto cs_ = vgd_cs;
    const bool dop = ScDop();
    // (several MeshBlocks along x1: the x1 ghost shells too, read by a level's end shells;
    // the band only as deep as ScBuild filled it, the swept levels' deepest read, as
    // ScOvGeo: deeper cells are not filled on a layered mesh)
    const int x1g = (vgd_nb1 > 1) ? 1 : 0;
    int wf = wb;
    if (x1g == 1 && static_cast<int>(vgd_wlv.size()) == vgd_nb1 && !vgd_thmir &&
        !vgd_thvac) {
      wf = 0;
      for (int lv = 0; lv < vgd_nb1; ++lv) {
        if (vgd_lcl[lv] < indcs.nx1) {wf = std::max(wf, vgd_wlv[lv]);}
      }
      wf = std::max(1, std::min(wf, wb));
    }
    par_for("vet_loc_edge", vgd_cur, 0, nmb - 1, wb - wf, c3 - 2 - (wb - wf), wb - wf,
            c2 - 2 - (wb - wf), indcs.is - x1g, indcs.ie + x1g,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int q) {
      const Real a = cs_(m,0,k,j,q), b = cs_(m,0,k,j+1,q), c = cs_(m,0,k+1,j,q);
      const Real d = cs_(m,0,k+1,j+1,q);
      Real bm = 0.0;
      for (int e = 0; dop && e < 4; ++e) {
        const int kk = k + e/2, jj = j + e%2;
        bm = fmax(bm, sqrt(SQR(cs_(m,2,kk,jj,q)) + SQR(cs_(m,3,kk,jj,q)) +
                           SQR(cs_(m,4,kk,jj,q))));
      }
      if (!(fmax(fmax(a, b), fmax(c, d)) - fmin(fmin(a, b), fmin(c, d)) <
            (1.0 - 1.0e-9)*log(kVetCornerRatio) - (dop ? 2.0*atanh(bm) : 0.0)) &&
          ed_(m,q) == 0) {
        ed_(m,q) = 1;
      }
    });
  }
  // ray_book_local: the books' passes (rays/sc_book_loc_drv.inc)
  if (cln_book && vgd_bkloc) {
    ScBkLocPasses(false);
    return;
  }
  // several MeshBlocks along x1 (ScCutSet, ScSource): the levels in the pass's order, each
  // from its own cut (a level below the cut not swept), its first shell from the x1 ghost
  // shell handed on by ScX1Hand (every direction, its band exchanged); one level: lv -1
  const int nlv = vgd_nb1;
  if (nlv > 1 && (static_cast<int>(vgd_loc_lvo.size()) != nlv + 1 ||
                  vgd_loc_lvm.extent_int(0) != nmb)) {
    vgd_loc_lvo.assign(nlv + 1, 0);
    std::vector<int> ml;
    for (int lv = 0; lv < nlv; ++lv) {
      vgd_loc_lvo[lv] = static_cast<int>(ml.size());
      for (int m = 0; m < nmb; ++m) {
        if (vgd_x1lv[m] == lv) {ml.push_back(m);}
      }
    }
    vgd_loc_lvo[nlv] = static_cast<int>(ml.size());
    vgd_loc_lvm = DvceArray1D<int>("vet_loc_lvm", std::max(nmb, 1));
    auto mh = Kokkos::create_mirror_view(vgd_loc_lvm);
    for (int q = 0; q < static_cast<int>(ml.size()); ++q) {mh(q) = ml[q];}
    Kokkos::deep_copy(vgd_loc_lvm, mh);
  }
  // ray_local_ring: a shell lent a slot from its kernel until the next shell has read it,
  // the inward pass's release saving what the outward pass reads of its band
  // (ScLocRingMarks), the outward lend restoring it; record (shell, level)
  const bool rg = vgd_ring;
  const int rgc = static_cast<int>(vgd_rg_state.size());
  auto rgr = [&](const int il, const int lvl) {return (nlv > 1) ? il + lvl*rgc : il;};
  if (rg) {
    ScLocRingMarks();
    ScRingSweepBegin();
  }
  for (int pass = 0; pass < 2; ++pass) {
    const bool inw = (pass == 0);
    // (level, shell, the level's cut) in the pass's order
    std::vector<std::array<int, 3>> qs;
    for (int s = 0; s < std::max(nlv, 1); ++s) {
      const int lv = (nlv > 1) ? (inw ? (nlv - 1 - s) : s) : -1;
      const int lc = (nlv > 1) ? vgd_lcl[lv] : lcut;
      for (int q = 0; q < n1 - lc; ++q) {
        qs.push_back({lv, inw ? (n1 - 1 - q) : (lc + q), lc});
      }
    }
    // ray_local_turned: the outward pass's turned rays (own shell's inward light only) of
    // every shell (of each level) in one launch before it; the pass then skips them (same
    // bits)
    for (int s = 0; !inw && vgd_loc_turn && s < std::max(nlv, 1); ++s) {
      const int lv = (nlv > 1) ? s : -1, lc = (nlv > 1) ? vgd_lcl[lv] : lcut;
      if (lc < n1) {ScLocShell(false, is + lc, lc, 2, nullptr, lv);}
    }
    for (int qq = 0; qq < static_cast<int>(qs.size()); ++qq) {
      const int lv = qs[qq][0], l = qs[qq][1], lc = qs[qq][2];
      const int i = is + l;
      const int q = inw ? (n1 - 1 - l) : (l - lc);   // (in the level's pass)
      if (nlv > 1) {
        vgd_hlv = lv;
        // (the band exchanges of this level's blocks only, vgd_csgate: the other levels'
        // shells are not changed by this one; the raw global band, ScCsHalo)
        vgd_csgate.assign(nlv, 0);
        vgd_csgate[lv] = 1;
      }
      if (nlv > 1 && qq > 0 && l == (inw ? (n1 - 1) : lc)) {
        // a level's first shell: the x1 ghost shell from the level swept before
        if (rg) {
          // (the ghost shell lent until the level's first shell has read it; the level
          // before's last shell saved, inward, and back)
          const int ig = inw ? (is + n1) : (is - 1);
          ScRingAcquire(ig, -1, true, false);
          vgd_rg_lv[ig] = -1;
          vgd_rg_hd[ig] = -1;   // (ScX1Hand writes every block's interior)
          const int il = is + qs[qq - 1][1];
          if (vgd_rg_state[il] >= 0) {ScRingRelease(il, inw, rgr(il, qs[qq - 1][0]));}
          ScRingFlush();
        }
        vgd_hinw = inw;
        ScX1Hand(!inw);
      }
      if (rg) {
        // this shell's slot: its interior in, outward its saved band
        if (vgd_rg_state[i] < 0) {
          ScRingAcquire(i, rgr(i, lv), true, !inw);
          vgd_rg_lv[i] = (nlv > 1) ? lv : -1;
          vgd_rg_hd[i] = inw ? 63 : 0;   // (the pass writes its own 63 directions)
        }
        ScRingFlush();
      }
      if (vgd_ja) {   // ray_jiang: the rhumb-line readers, then the angular flux
        ScJaShell(inw, i, l, lv);
        ScJaAng(inw, i, lv);
      } else {
        ScLocShell(inw, i, l, (!inw && vgd_loc_turn) ? 1 : 0, nullptr, lv);
      }
      if (rg) {
        // the shell before has been read (stream order): inward, its band saved; back
        // to its compact slab (q 0: the x1 ghost shell, or none)
        const int ip = inw ? (i + 1) : (i - 1);
        if (ip >= 0 && ip < rgc && vgd_rg_state[ip] >= 0) {
          ScRingRelease(ip, inw && q > 0, rgr(ip, lv));
        }
        ScRingFlush();
      }
      Kokkos::Timer th;
      vgd_hinw = inw;
      const int ws = inw ? vgd_wsi[i] : vgd_wso[i];
      // (half: the pass's own 63 directions; outward, only where the inward band is as
      // deep as this exchange)
      // (the dense slot halo and the raw global band's ScCsHalo, both from vgd_hd0)
      const bool hf = vgd_loc_half && (inw || vgd_wsi[i] >= vgd_wso[i]);
      vgd_hd0 = (hf && inw) ? 63 : 0;
      ScHalo(vgd_i, hf ? 63 : vgd_n, i, i, ws, true);
      vgd_hd0 = 0;
      if (vgd_ja) {ScJaLagSave(inw, i);}   // (ray_jiang foot = cell, steady: its lag)
      vgd_thalo += th.seconds();
    }
    if (rg && !qs.empty()) {   // (the pass's last shell: inward saved, and back)
      const int il = is + qs.back()[1];
      if (vgd_rg_state[il] >= 0) {ScRingRelease(il, inw, rgr(il, qs.back()[0]));}
      ScRingFlush();
    }
  }
  if (rg) {ScRingSweepEnd();}
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScLocRingMarks
//! \brief ray_local_ring: per outward shell i (each x1 level), the band positions of
//! shell i that the outward pass reads from what the inward pass left there: its own
//! readers' reads in shell i (turned rays, ray_local_mu 3's turned parts, the inner
//! face's cone ring), and with ray_local_halo = half where shell i's outward exchange
//! sends only the outward directions, shell i + 1's reads of its inward directions.  Made
//! by the outward kernel itself (ScLocSolve::Body<true>: the same feet, rings and
//! corners, ScOvRd's own read positions; no value read or written) once per cut; the
//! inward release of shell i saves them (vgd_rg_sk 4), its outward lend restores them

void RadiationVet::ScLocRingMarks() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int n1 = indcs.nx1, is = indcs.is, nmb = pmy_pack->nmb_thispack;
  const int nlv = std::max(vgd_nb1, 1), rgc = static_cast<int>(vgd_rg_state.size());
  std::vector<int> key = vgd_lcl;
  key.push_back(vgd_scut);
  key.push_back(nlv);
  if (key == vgd_rlmk_key && static_cast<int>(vgd_rlmk.size()) == rgc*nlv) {return;}
  const int c2 = indcs.nx2 + 2*vgd_w, c3 = indcs.nx3 + 2*vgd_w, n = vgd_n;
  const int64_t nb = static_cast<int64_t>(nmb)*n*c3*c2;
  if (nb >= static_cast<int64_t>(INT32_MAX)) {
    ScFatal("ray_local_ring: band index space >= 2^31 (32-bit records)");
  }
  Kokkos::View<uint8_t*, DevMemSpace> mk("vet_loc_rgmk", nb);
  vgd_rlmk.assign(static_cast<size_t>(rgc)*nlv, DvceArray1D<int>());
  vgd_rlmk_n = 0;
  int64_t nmax = 0;
  // (the marks of shell ii's outward readers (level lvv) in shell mi, directions >= q0)
  auto mark = [&](const int ii, const int ll, const int lvv, const int mi, const int q0) {
    if (vgd_ja) {   // (ray_jiang: its own feet and reads, ScJaShell's marks)
      vgd_ja_mko = true;
      vgd_ja_mk = mk;
      vgd_ja_mki = mi;
      vgd_ja_mkq0 = q0;
      ScJaShell(false, ii, ll, lvv);
      vgd_ja_mko = false;
      vgd_ja_mk = Kokkos::View<uint8_t*, DevMemSpace>();
      return;
    }
    ScLocMarkK<> K;
    ScLocShell(false, ii, ll, 0, &K.s, lvv);
    K.s.tsel = 0;
    K.s.mk = mk;
    K.s.mki = mi;
    K.s.mkq0 = q0;
    const int nml = (lvv >= 0 && vgd_nb1 > 1) ? (vgd_loc_lvo[lvv + 1] - vgd_loc_lvo[lvv])
                                              : nmb;
    const int nt = nml*indcs.nx3*indcs.nx2*K.s.nd;
    if (nt > 0 && K.s.cons) {
      Kokkos::parallel_for("vet_loc_rgmark_cs", Kokkos::RangePolicy<>(vgd_cur, 0, nt),
                           ScLocMarkK<true>{K.s});
    } else if (nt > 0) {
      Kokkos::parallel_for("vet_loc_rgmark", Kokkos::RangePolicy<>(vgd_cur, 0, nt), K);
    }
  };
  using RP64 = Kokkos::RangePolicy<DevExeSpace, Kokkos::IndexType<int64_t>>;
  for (int lv = 0; lv < nlv; ++lv) {
    const int lvv = (nlv > 1) ? lv : -1, lc = (nlv > 1) ? vgd_lcl[lv] : vgd_scut;
    for (int l = lc; l < n1; ++l) {
      const int i = is + l, r = i + ((nlv > 1) ? lv*rgc : 0);
      Kokkos::deep_copy(vgd_cur, mk, static_cast<uint8_t>(0));
      mark(i, l, lvv, i, 0);
      // (ray_local_halo = half: shell i's outward exchange sends 0 .. 62 only, as the
      // passes' hf)
      const bool hf = vgd_loc_half && !vgd_raw && !vgd_gband && (vgd_wsi[i] >= vgd_wso[i]);
      if (hf && l + 1 < n1) {mark(i + 1, l + 1, lvv, i, 63);}
      auto mk_ = mk;
      int64_t tot = 0;
      Kokkos::parallel_reduce("vet_loc_rgcnt", RP64(vgd_cur, 0, nb),
      KOKKOS_LAMBDA(const int64_t t, int64_t &a) {a += mk_(t);}, tot);
      DvceArray1D<int> ls("vet_loc_rglst", tot);
      if (tot > 0) {
        Kokkos::parallel_scan("vet_loc_rgscan", RP64(vgd_cur, 0, nb),
        KOKKOS_LAMBDA(const int64_t t, int64_t &u, const bool fin) {
          if (fin && mk_(t)) {ls(u) = static_cast<int>(t);}
          u += mk_(t);
        });
      }
      vgd_rlmk[r] = ls;
      vgd_rg_sk[r] = 4;
      vgd_rg_se[r] = r;
      vgd_rlmk_n += tot;
      nmax = std::max(nmax, tot);
    }
  }
  Kokkos::fence();
  vgd_rlmk_key = key;
  if (global_variable::my_rank == 0) {
    const double band = static_cast<double>(nmb)*n*(static_cast<double>(c3)*c2 -
                        static_cast<double>(indcs.nx3)*indcs.nx2)*(n1 - vgd_scut);
    std::cout << "<rad_vet> ray_local_ring (rank 0): the outward pass's reads of the "
              << "inward band, " << vgd_rlmk_n << " values marked ("
              << vgd_rlmk_n*(sizeof(Real) + sizeof(int))/1.0e9 << " GB with their "
              << "lists; " << 100.0*vgd_rlmk_n/std::max(band, 1.0) << " % of the full "
              << "band at depth w), the most in one shell " << nmax << std::endl;
  }
  vgd_csgate.clear();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScLocShell
//! \brief the pass's directions of shell i on every block

void RadiationVet::ScLocShell(const bool inw, const int i, const int l, const int tsel,
                              void *sout, const int lv) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb0 = pmy_pack->nmb_thispack, nx2 = indcs.nx2, nx3 = indcs.nx3;
  // (lv >= 0, several MeshBlocks along x1: the launch's blocks are level lv's)
  const bool lev = (lv >= 0 && vgd_nb1 > 1);
  const int nmb = lev ? (vgd_loc_lvo[lv + 1] - vgd_loc_lvo[lv]) : nmb0;
  const int wb = vgd_w, n = vgd_n;
  if (n != 126) {ScFatal("ray_local: the set is not its own 126 directions");}
  // (outward 0 .. 62, inward 63 .. 125)
  const int d0 = inw ? 63 : 0, nd = 63;
  ScLocSolve s;
  s.inw = inw;
  s.emi = VetBcEmit() && (vray_icut == 0) && ibc_x1min != VET_IBC_REFLECT;
  s.tbh = (ibc_x1max == VET_IBC_MARSHAK) && (iebath_x1max != 0.0);
  s.dop = cln_feedback && vray_bf.extent_int(0) > 0;
  s.wk = (vgd_loc_wk >= 2) ? vgd_loc_wk : (cln_walk ? 1 : 0);
  s.si = i;
  s.sl = l;
  s.lev = (vgd_nb1 > 1);
  s.mo0 = lev ? vgd_loc_lvo[lv] : 0;
  s.mo = vgd_loc_lvm;
  s.lcv = vgd_lcv;
  if (s.lev && !lev && sout == nullptr) {
    ScFatal("ray_local: several MeshBlocks along x1, a launch without its level");
  }
  s.tsel = tsel;
  s.ncl = nmb*nx3*nx2*nd;
  s.lcb = vgd_scut;
  s.n1 = indcs.nx1;
  s.is = indcs.is;
  s.ie = indcs.ie;
  s.wb = wb;
  s.nx2 = nx2;
  s.nx3 = nx3;
  s.c2 = nx2 + 2*wb;
  s.c3 = nx3 + 2*wb;
  s.n = n;
  s.d0 = d0;
  s.nd = nd;
  s.spe = cln_rslope ? 4 : 3;
  s.bko = indcs.ks - wb;
  s.bjo = indcs.js - wb;
  s.iemit = VetBathLo();
  s.itop = s.tbh ? iebath_x1max : 0.0;
  s.g = LocGrid(vgd_loc_ord, vgd_base);
  s.dir = vgd_dir;
  s.tg = vgd_trig;
  s.sz = pmy_pack->pmb->mb_size;
  s.lg = vgd_lg;
  s.x1v = pmy_pack->pcoord->x1v;
  s.x1f = pmy_pack->pcoord->xx1f;
  s.cs.kf = vgd_loc_kf;
  s.cs.a = vgd_loc_kf ? vgd_csk : vgd_cs;
  s.bv = vray_bf;
  s.cnt = vray_cnt;
  s.xf = vgd_x1f;
  s.vi = vgd_i;
  s.tdk = ScTd();
  if (vgd_loc_kt && s.tdk.q != 0.0) {   // (ray_local_layout = kt: ScSweepLoc's copy)
    s.tdk.kf = true;
    s.tdk.ak = vgd_tdk;
  }
  s.kt = vgd_loc_kt;
  s.tgk = vgd_trigk;
  s.rd = ScOvReader();
  s.mf = vgd_loc_mu;
  s.rw = vgd_loc_rw;
  s.cons = vgd_loc_cons;
  s.ct3 = vgd_loc_ct3;
  if (s.mf > 0) {
    ScLocMuTable();
    for (int q = 0; q < ScLocGrid::kR; ++q) {s.mc[q] = vgd_loc_c[q];}
    for (int q = 0; q <= ScLocGrid::kR; ++q) {s.me[q] = vgd_loc_e[q];}
  }
  s.mni = indcs.nx1 + 2*indcs.ng;
  s.mwt = vgd_loc_mt;
  s.mw1 = vgd_loc_m1;
  s.mtt = vgd_loc_mtt;
  s.mfv = vgd_loc_mfv;
  s.tab = vgd_loc_tab;
  if (vgd_loc_tab && vgd_loct.extent_int(0) != nmb0) {
    // the table, once: every shell's both passes as plain shells (the first outward
    // shell of a cut is made in the kernel)
    const int n1 = indcs.nx1, is = indcs.is;
    vgd_loct = DvceArray5D<Real>("vet_loc_tab", nmb0, n1, nx2, n, 10);
    auto T_ = vgd_loct;
    const ScLocSolve g0 = s;
    par_for("vet_loc_tab", vgd_cur, 0, nmb0 - 1, 0, n1 - 1, 0, nx2 - 1, 0, n - 1,
    KOKKOS_LAMBDA(const int m, const int l, const int jq, const int d) {
      ScLocG o;
      g0.Geom(d >= 63, is + l, l, -1, m, jq + g0.wb, d, o);
      T_(m,l,jq,d,0) = o.typ;
      T_(m,l,jq,d,1) = o.iu - (is + l);
      T_(m,l,jq,d,2) = o.dj;
      T_(m,l,jq,d,3) = o.dk;
      T_(m,l,jq,d,4) = o.ds;
      T_(m,l,jq,d,5) = o.dso;
      T_(m,l,jq,d,6) = o.uj;
      T_(m,l,jq,d,7) = o.uk;
      T_(m,l,jq,d,8) = o.al;
      T_(m,l,jq,d,9) = o.ps;
    });
  }
  s.T = vgd_loct;
  s.kl = vgd_loc_kl;
  s.dr = vgd_loc_dr;
  s.ve = vgd_loc_ve;
  s.edg = vgd_loced;
  // (ray_book_local: the solver as set up for this shell, no launch)
  if (sout != nullptr) {
    *static_cast<ScLocSolve *>(sout) = s;
    return;
  }
  int nt = nmb*nx3*nx2*nd*((tsel == 2) ? (indcs.nx1 - l) : 1);
  if (tsel == 2 && vgd_loc_tl) {
    // ray_local_turned_list: the (shell, direction) pairs of the outward shells from l
    // where some (block, theta row) turns (Foot, as the kernel), made once per cut
    if (vgd_loc_tlk != l) {
      const int n1 = indcs.nx1, np = (n1 - l)*nd;
      DvceArray1D<int> fl("vet_loc_tlfl", np);
      const ScLocSolve g0 = s;
      par_for("vet_loc_tlfl", vgd_cur, 0, n1 - 1 - l, 0, nd - 1, 0, nmb - 1, 0, nx2 - 1,
      KOKKOS_LAMBDA(const int q, const int dd, const int m, const int jq) {
        ScLocG o;
        g0.Foot(m, jq + g0.wb, g0.d0 + dd, g0.is + l + q, l + q, o);
        if (o.typ == 3) {fl(q*g0.nd + dd) = 1;}
      });
      auto fh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), fl);
      std::vector<int> pr;
      for (int q = 0; q < np; ++q) {
        if (fh(q) != 0) {pr.push_back(((l + q/nd) << 8) | (d0 + q % nd));}
      }
      vgd_loc_tln = static_cast<int>(pr.size());
      vgd_loc_tlst = DvceArray1D<int>("vet_loc_tlst", std::max(vgd_loc_tln, 1));
      auto th = Kokkos::create_mirror_view(vgd_loc_tlst);
      for (int q = 0; q < vgd_loc_tln; ++q) {th(q) = pr[q];}
      Kokkos::deep_copy(vgd_loc_tlst, th);
      vgd_loc_tlk = l;
    }
    s.tlo = true;
    s.tl = vgd_loc_tlst;
    s.ncl = nmb*nx2*nx3;
    nt = vgd_loc_tln*s.ncl;
    if (nt == 0) {return;}
  }
#if defined(KOKKOS_ENABLE_CUDA)
  if (vgd_loc_lb == 1) {   // (ray_local_lb 1: 256 threads, 2 blocks per SM; same bits)
    if (s.cons) {
      Kokkos::parallel_for("vet_loc_shell_lb_cs", Kokkos::RangePolicy<DevExeSpace,
                           Kokkos::LaunchBounds<256, 2>>(vgd_cur, 0, nt), ScLocSolveCs{s});
      return;
    }
    Kokkos::parallel_for("vet_loc_shell_lb", Kokkos::RangePolicy<DevExeSpace,
                         Kokkos::LaunchBounds<256, 2>>(vgd_cur, 0, nt), s);
    return;
  }
#endif
  if (s.cons) {
    Kokkos::parallel_for("vet_loc_shell_cs", Kokkos::RangePolicy<>(vgd_cur, 0, nt),
                         ScLocSolveCs{s});
    return;
  }
  Kokkos::parallel_for("vet_loc_shell", Kokkos::RangePolicy<>(vgd_cur, 0, nt), s);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScCsSweepLoc
//! \brief one sweep of ray_local on the cubed sphere: ScLocSolve with the cubed sphere's
//! geometry (CSG: GeomCs, CornersCs), inward pass top-down, outward bottom-up, each
//! shell's dense band exchanged after it (every direction; ScCsHalo, on-rank owners read
//! directly)

void RadiationVet::ScCsSweepLoc() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int n1 = indcs.nx1, is = indcs.is, lcut = vgd_scut, wb = vgd_w;
  const int nmb = pmy_pack->nmb_thispack, nx2 = indcs.nx2, nx3 = indcs.nx3;
  const int n = vgd_n;
  if (n != 126) {ScFatal("ray_local: the set is not its own 126 directions");}
  vgd_hsweep += 1;
  ScLocSolve s;
  s.emi = VetBcEmit() && (vray_icut == 0) && ibc_x1min != VET_IBC_REFLECT;
  s.tbh = (ibc_x1max == VET_IBC_MARSHAK) && (iebath_x1max != 0.0);
  s.dop = cln_feedback && vray_bf.extent_int(0) > 0;
  s.kl = vgd_loc_kl;
  s.glob = vgd_loc_glob;
  s.wk = (vgd_loc_wk >= 2) ? vgd_loc_wk : (cln_walk ? 1 : 0);
  s.lev = false;   // (the levels by lvf: every block launched, the level's run)
  s.lcv = vgd_lcv;
  s.lcb = lcut;
  s.n1 = n1;
  s.is = is;
  s.ie = indcs.ie;
  s.wb = wb;
  s.nx2 = nx2;
  s.nx3 = nx3;
  s.c2 = nx2 + 2*wb;
  s.c3 = nx3 + 2*wb;
  s.n = n;
  s.nd = 63;
  s.spe = cln_rslope ? 4 : 3;
  s.bko = indcs.ks - wb;
  s.bjo = indcs.js - wb;
  s.nc = vgd_csn;
  s.iemit = VetBathLo();
  s.itop = s.tbh ? iebath_x1max : 0.0;
  s.g = LocGrid(vgd_loc_ord, vgd_base);
  s.dir = vgd_dir;
  s.cr = vgd_csr;
  s.lp = vgd_lcp;
  s.bl = vgd_csblk;
  s.cm = vgd_cscm;
  s.nb = vgd_csnb;
  s.ow = vgd_csown;
  s.x1v = pmy_pack->pcoord->x1v;
  s.x1f = pmy_pack->pcoord->xx1f;
  s.cs.kf = false;
  s.cs.a = vgd_cs;
  s.bv = vray_bf;
  s.cnt = vray_cnt;
  s.xf = vgd_x1f;
  s.vi = vgd_i;
  s.tdk = ScTd();
  s.mf = vgd_loc_mu;
  s.rw = vgd_loc_rw;
  s.cons = vgd_loc_cons;
  s.ct3 = vgd_loc_ct3;
  s.tab = false;
  if (s.mf > 0) {   // (sp's tables: per shell and ring, radii only)
    ScLocMuTable();
    for (int q = 0; q < ScLocGrid::kR; ++q) {s.mc[q] = vgd_loc_c[q];}
    for (int q = 0; q <= ScLocGrid::kR; ++q) {s.me[q] = vgd_loc_e[q];}
  }
  s.mni = indcs.nx1 + 2*indcs.ng;
  s.mwt = vgd_loc_mt;
  s.mw1 = vgd_loc_m1;
  s.mtt = vgd_loc_mtt;
  s.mfv = vgd_loc_mfv;
  // several MeshBlocks along x1 (no layer_f): the levels in turn, as ScCsSweep, each
  // from its own cut; a level's first shell reads the x1 ghost shell (ScX1Hand)
  const int nst = vgd_nb1;
  for (int pass = 0; pass < 2; ++pass) {
    const bool inw = (pass == 0);
    s.inw = inw;
    s.d0 = inw ? 63 : 0;   // (outward 0 .. 62, inward 63 .. 125)
    if (s.glob) {s.d0 = 0; s.nd = n;}   // (global frame: every direction, per-cell branch)
    std::vector<std::array<int, 3>> qs;   // (level, shell, the level's cut)
    for (int t = 0; t < nst; ++t) {
      const int lv = inw ? (nst - 1 - t) : t, lc = (nst > 1) ? vgd_lcl[lv] : lcut;
      for (int q = 0; q < n1 - lc; ++q) {
        qs.push_back({lv, inw ? (n1 - 1 - q) : (lc + q), lc});
      }
    }
    for (int qq = 0; qq < static_cast<int>(qs.size()); ++qq) {
      const int lv = qs[qq][0], l = qs[qq][1];
      const int q = inw ? (n1 - 1 - l) : (l - qs[qq][2]);
      vgd_hlv = lv;
      if (nst > 1 && q == 0 && qq > 0) {ScX1Hand(!inw);}
      const int i = is + l;
      s.lvf = lv;
      s.si = i;
      s.sl = l;
      const int nt = nmb*nx3*nx2*s.nd;
      if (s.cons) {
        Kokkos::parallel_for("vet_loc_cs_shell_cs", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                             nt), ScLocSolveCsg<true>{s});
      } else {
        Kokkos::parallel_for("vet_loc_cs_shell", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                             nt), ScLocSolveCsg<false>{s});
      }
      Kokkos::Timer th;
      ScCsHalo(vgd_i, n, i, i, false);   // (remote band only; on-rank owners read direct)
      vgd_thalo += th.seconds();
    }
  }
  Kokkos::fence();
}

}  // namespace radvet

// ray_book_local (rays/sc_book_loc.hpp): its kernels and passes, in this translation unit
// for ScLocSolve
#include "rad_vet/closure/rays/sc_book_loc.inc"
#include "rad_vet/closure/rays/sc_book_loc_drv.inc"
