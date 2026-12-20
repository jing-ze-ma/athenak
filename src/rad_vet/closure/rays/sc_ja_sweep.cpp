//========================================================================================
// AthenaK astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_ja_sweep.cpp
//! \brief rad_vet/ray_jiang (read only when named, false): pass A of a shell, and the
//! tables of both passes.
//!
//! The directions are ray_local's 126, held at their local (mu, psi) index (frame e_r,
//! e_theta, e_phi).  A reader's path is the fixed-local characteristic, the rhumb line:
//! r' = mu, the angular rate sin(zeta)/r at the constant heading psi, so
//!   lambda = (sin zeta/|mu|) |ln(r/r_u)|,  theta_u = theta - cos(psi) lambda,
//!   phi - phi_u = tan(psi) ln(tan(theta/2)/tan(theta_u/2)),  ds = |r - r_u|/|mu|,
//! every foot on the upwind shell (no turned rays), phi-free.  The foot's light is the
//! bilinear read of the same index d.  The curvature is the cell's angular flux (Jiang
//! 2021, first-order upwind, advective form): loss per length A_d = a_mu + a_psi, gain
//! Q_d = a_mu Ibar_up + a_psi I_psiup from the cell's other directions.  With
//! c = chi + A, tau = c ds, e = exp(-tau), g = (1 - e)/tau the segment is
//!   I = I_f e + [chi S/c part, today's split segment] + Q_f (g - e)/c + Q (1 - g)/c
//! (ray_jiang_lin, Q linear along the path from Q_f, the same neighbours read at the
//! foot; false: Q held, R = (1 - e)/c, no Q_f).  Pass A (here, per cell x direction)
//! leaves P (all but the Q term) in vgd_i and R, the step's factor, S in vgd_ja_x; pass
//! B (sc_jang.cpp, per cell, directions in increasing mu) adds R Q and takes the step.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <map>
#include <utility>
#include <vector>

#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"
#include "rad_vet/closure/rays/sc_halo.hpp"
#include "rad_vet/closure/rays/sc_overlap.hpp"
#include "rad_vet/closure/rays/sc_local.hpp"
#include "rad_vet/closure/rays/sc_jang.hpp"
#include "rad_vet/closure/rays/sc_jlx.hpp"

namespace radvet {

namespace {
constexpr int kJaCnt[8] = {1, 4, 6, 8, 10, 10, 12, 12};   // (ray_local's ring counts)

// the rhumb foot of local direction (mu, mt, mp) at band row j of block m, radius r, to
// radius ru: the foot's offsets from the reader (dj, dk), fractions, theta there
struct ScJaFoot {
  int dj, dk;
  Real uj, uk, thu;
};
// the cell foot (ScJaSolve::CellFoot)
struct ScJaCellFoot {
  Real ds, px, py, pz, rp, uj, uk, t;
  int j0, k0, so;
  bool lo, face;
};

// the band read of a value outside the block's interior: out of line (a rare path; its
// inlined copies made the shell kernels instruction-fetch bound)
__attribute__((noinline)) KOKKOS_FUNCTION
Real ScJaBand(const ScOvRd &rd, const int m, const int d, const int kk, const int jj,
              const int s) {
  return rd(m, d, kk, jj, s);
}

// ray_local_ring's marks (ScLocRingMarks): each band position that rd would read for
// direction d at band cell (kk, jj) of block m, outside that block's interior, set in mk
// (band index ((b n + q) c3 + k) c2 + j, as ScLocSolve's marks); no value read
__attribute__((noinline)) KOKKOS_FUNCTION
void ScJaMark(const ScOvRd &rd, const Kokkos::View<uint8_t*, DevMemSpace> &mk, const int n,
              const int c2, const int c3, const int wb, const int nx2, const int nx3,
              const int m, const int d, const int kk, const int jj) {
  rd.Reads(m, d, kk, jj, [&](const ScOvAt &a, const int qq, const Real, const Real) {
    if (a.k >= wb && a.k < wb + nx3 && a.j >= wb && a.j < wb + nx2) {return;}
    mk(((static_cast<int64_t>(a.b)*n + qq)*c3 + a.k)*c2 + a.j) = 1;
  });
}

struct ScJaSolve {
  bool inw, emi, tbh, dop, lin, lev;
  bool fl = true;   // (ray_jiang_foot: line, the straight chord; false: rhumb)
  // (ray_jiang_ang = exp: the angular exchange explicit along the path, every input read
  // at the foot: the foot light (1 - C) I_d + C-weighted neighbours, C = A ds (> 1:
  // scaled to 1), the segment with chi, S alone, the step here; no pass B)
  bool xp = false;
  // ray_local_ring's marks: the same feet and reads, the band reads of shell mki
  // (directions >= mkq0) marked in mk, nothing written (ScLocRingMarks)
  bool mko = false;
  Kokkos::View<uint8_t*, DevMemSpace> mk;
  int mki = -1, mkq0 = 0;
  KOKKOS_INLINE_FUNCTION
  Real Bnd(const int m, const int q, const int kk, const int jj, const int s) const {
    if (mko) {
      if (s == mki && q >= mkq0) {ScJaMark(rd, mk, n, c2, c3, wb, nx2, nx3, m, q, kk, jj);}
      return 0.0;
    }
    return ScJaBand(rd, m, q, kk, jj, s);
  }
  int lcb, n1, is, ie, wb, nx2, nx3, c2, c3, n, d0, spe, bko, bjo, mo0;
  Real iemit, itop;
  Kokkos::Array<int, 17> off;
  decltype(RadiationVet::vgd_dir) dir;
  decltype(RadiationVet::vgd_trig) tg;
  decltype(MeshBlock::mb_size) sz;
  ScLG lg;
  DvceArray2D<Real> x1v, x1f;
  DvceArray5D<Real> cs;
  decltype(RadiationVet::vray_bf) bv;
  decltype(RadiationVet::vray_cnt) cnt;
  decltype(RadiationVet::vgd_x1f) xf;
  RadiationVet::ScIView vi;
  RadiationVet::ScTdK tdk;
  ScOvRd rd;
  DvceArray1D<int> mo, lcv;
  ScJaRec rec;   // (the angular reconstruction: loss and gain, sc_jang.hpp)
  DvceArray2D<int> edg;   // (m, i): 1 where a 2x2 stencil of shell i has a material edge
  DvceArray1D<int> rg, mi;   // (d): its ring, its mirror (ring 15 - r, the same node)
  DvceArray2D<Real> X;

  KOKKOS_INLINE_FUNCTION
  int Lc(const int m) const {return lev ? lcv(m) : lcb;}


  KOKKOS_INLINE_FUNCTION
  void Foot(const int m, const int j, const Real mu, const Real mt, const Real mp,
            const Real r, const Real ru, ScJaFoot &o) const {
    const Real th = lg.Th(sz, m, j, wb);
    const Real sz2 = mt*mt + mp*mp;
    Real dth = 0.0, dph = 0.0;
    if (sz2 > 0.0) {
      const Real sn = sqrt(sz2), cps = mt/sn, sps = mp/sn;
      const Real lam = sn/fabs(mu)*fabs(log(r/ru));
      dth = cps*lam;
      const Real thu = th - dth;
      if (fabs(dth) > 1.0e-8) {
        dph = sps/cps*log(tan(0.5*th)/tan(0.5*thu));
      } else {
        dph = sps*lam/sin(th);
      }
    }
    o.thu = th - dth;
    const int sj = lg.Sj(m, wb);
    const Real fj = (j + sj) + (o.thu - th)/lg.Dx2(sz, m);
    const Real fk = -dph/lg.Dx3(sz, m);
    o.dj = static_cast<int>(floor(fj)) - sj - j;
    o.dk = static_cast<int>(floor(fk));
    o.uj = fj - floor(fj);
    o.uk = fk - floor(fk);
  }

  KOKKOS_INLINE_FUNCTION
  void operator()(const int c) const {
    const int dd = c % 63;
    int t = c/63;
    const int j = wb + t % nx2;
    t /= nx2;
    const int k = wb + t % nx3;
    int m = t/nx3;
    if (lev) {m = mo(mo0 + m);}
    Body<0, false, true>(d0 + dd, j, k, m, si, sl, c);
  }
  template <int FT, bool XP, bool LIN>
  KOKKOS_INLINE_FUNCTION
  void Op(const int c) const {
    const int dd = c % 63;
    int t = c/63;
    const int j = wb + t % nx2;
    t /= nx2;
    const int k = wb + t % nx3;
    int m = t/nx3;
    if (lev) {m = mo(mo0 + m);}
    Body<FT, XP, LIN>(d0 + dd, j, k, m, si, sl, c);
  }
  int si = 0, sl = 0;

  // the straight line's foot (ray_local's GeomV, phi-free: the column at phi = 0): chord
  // type, upwind shell, chord and own part, the foot's offsets and fractions, theta and
  // the line's signed mu there
  KOKKOS_INLINE_FUNCTION
  void FootL(const bool in, const int i, const int l, const int lc, const int m,
             const int j, const Real mu, const Real mt, const Real mp, int &typ, int &iu,
             Real &ds, Real &dso, ScJaFoot &o, Real &muf) const {
    const Real st = tg(m,0,j-wb,0), ct = tg(m,0,j-wb,1);
    const Real nx = mu*st + mt*ct, ny = mp, nz = mu*ct - mt*st;
    const Real r = x1v(m,i), zr = r*fabs(mu), p2 = fmax(r*r - zr*zr, 0.0);
    ScRayChord(in, l, lc, m, i, zr, p2, x1v, x1f, true, typ, iu, ds, dso);
    const Real xu = r*st - ds*nx, yu = -ds*ny, zu = r*ct - ds*nz;
    const Real ru = sqrt(xu*xu + yu*yu + zu*zu);
    o.thu = acos(fmin(fmax(zu/ru, -1.0), 1.0));
    const Real dph = atan2(yu, xu);
    const int sj = lg.Sj(m, wb);
    const Real fj = (j + sj) + (o.thu - lg.Th(sz, m, j, wb))/lg.Dx2(sz, m);
    const Real fk = dph/lg.Dx3(sz, m);
    o.dj = static_cast<int>(floor(fj)) - sj - j;
    o.dk = static_cast<int>(floor(fk));
    o.uj = fj - floor(fj);
    o.uk = fk - floor(fk);
    muf = (nx*xu + ny*yu + nz*zu)/ru;
  }

  // FootL and the angular terms' path factor ir = Lr/ds (Body's line foot; the table's
  // entries, ray_local_table)
  KOKKOS_INLINE_FUNCTION
  void FootLr(const bool in, const int i, const int l, const int lc, const int m,
              const int j, const Real mu, const Real mt, const Real mp, int &typ, int &iu,
              Real &ds, Real &dso, ScJaFoot &o, Real &ir) const {
    Real muf;
    FootL(in, i, l, lc, m, j, mu, mt, mp, typ, iu, ds, dso, o, muf);
    const Real ru = (typ == 2) ? x1f(m,i) : x1v(m,iu);
    // (turned: Lr over both branches, from r_u at -mu... to r; ds > 0 always)
    ir = ChordLr(x1v(m,i), mu, ru, muf)/fmax(ds, 1.0e-300);
  }
  // ray_local_table under ray_jiang: the line feet of every (block, shell, theta row, d),
  // both passes as plain shells (lc -1; the first outward shell of a cut in the kernel)
  bool tab = false;
  DvceArray5D<Real> T;

  // int ds/r over a straight chord from the foot (radius rf, the line's mu there muf) to
  // the cell (r, mu): asinh(z/p) between the ends, z = r mu, in the form without the
  // cancellation of the radial ray
  KOKKOS_INLINE_FUNCTION
  static Real ChordLr(const Real r, const Real mu, const Real rf, const Real muf) {
    return (mu < 0.0) ? log((rf - rf*muf)/(r - r*mu)) : log((r + r*mu)/(rf + rf*muf));
  }

  // ray_jiang_foot = cell (a4ef's T foot): the back ray from the cell's centre to the cell's
  // own boundary (its radial faces, theta cones, phi half planes; the column at phi = 0:
  // phi-free), the light there trilinear in the 8 centres around it (radius-linear between
  // shells), the segment wholly in the cell with its own chi + A, S chi/(chi + A).  The
  // upwind shell's light is final; the own shell's and the outward pass's shell above are
  // lagged: the time step's I^n (Lag).  At the mesh's inner face (or the cut) the face
  // light, at the top the bath (0 in vacuum).  ray_jiang_cell_mu: rings with |mu| at or
  // above it take the line foot instead
  bool fc = false;
  Real cmu = 2.0;   // (ray_jiang_cell_mu: rings with |mu| >= cmu take the line foot)
  // (a steady run: the lag from vgd_ja_lst, the previous sweep's light of shells is..ie with
  // a one-cell band; sok bit 0 shell si saved, bit 1 shell si + 1)
  bool st = false;
  int sok = 0;
  DvceArray5D<Real> lst;

  // the back ray's length to the cell's boundary, from x = r (st, 0, ct) along -u
  KOKKOS_INLINE_FUNCTION
  Real CellS(const int m, const int i, const int j, const Real u[3]) const {
    const Real st = tg(m,0,j-wb,0), ct = tg(m,0,j-wb,1), r = x1v(m,i);
    const Real x[3] = {r*st, 0.0, r*ct};
    const Real xu = x[0]*u[0] + x[2]*u[2], x2 = r*r, eps = 1.0e-12*r;
    Real best = 1.0e300;
    auto take = [&](const Real s, const bool ok) {
      if (ok && s > eps && s < best) {best = s;}
    };
    for (int f = 0; f < 2; ++f) {   // (the spheres)
      const Real rf = x1f(m,i+f), disc = xu*xu - x2 + rf*rf;
      if (disc >= 0.0) {
        const Real sq = sqrt(disc);
        take(xu - sq, true);
        take(xu + sq, true);
      }
    }
    const Real h3 = 0.5*lg.Dx3(sz, m);
    for (int f = -1; f <= 1; f += 2) {   // (the phi half planes)
      const Real pf = f*h3, nvx = -sin(pf), nvy = cos(pf);
      const Real un = u[0]*nvx + u[1]*nvy;
      if (un != 0.0) {
        const Real s = (x[0]*nvx)/un;
        const Real px = x[0] - s*u[0], py = -s*u[1];
        take(s, px*cos(pf) + py*sin(pf) > 0.0);
      }
    }
    const Real th = lg.Th(sz, m, j, wb), h2 = 0.5*lg.Dx2(sz, m);
    for (int f = -1; f <= 1; f += 2) {   // (the theta cones)
      const Real c = cos(th + f*h2), uz = u[2], z = x[2];
      if (fabs(c) < 1.0e-12) {
        if (uz != 0.0) {take(z/uz, true);}
        continue;
      }
      const Real a2 = uz*uz - c*c, b2 = -2.0*z*uz + 2.0*c*c*xu, c2q = z*z - c*c*x2;
      const Real disc = b2*b2 - 4.0*a2*c2q;
      if (disc < 0.0 || fabs(a2) < 1.0e-300) {continue;}
      const Real sq = sqrt(disc);
      for (int g = -1; g <= 1; g += 2) {
        const Real s = (-b2 + g*sq)/(2.0*a2), pz = z - s*uz;
        take(s, (pz > 0.0) == (c > 0.0));
      }
    }
    return best;
  }

  // the lagged light of direction d at band cell (kk, jj) of shell ii: the time step's
  // I^n (vgd_tds: persistent, in the restart file; vgd_i is not, the mem_arena reuses it
  // between sweeps).  Where it has none (a steady run, not swept at the last accept, a
  // remote band cell: its exchange is not built yet) the cell's S
  KOKKOS_INLINE_FUNCTION
  Real Lag(const int m, const int d, const int kk, const int jj, const int ii) const {
    const Real sc = exp(cs(m,1,kk,jj,ii));
    if (st) {   // (a steady run: the previous sweep's light, ScJaLagSave's store)
      if (ii < is || ii > ie || !(sok & ((ii == si) ? 1 : 2))) {return sc;}
      const int kr = kk - wb + 1, jr = jj - wb + 1;
      if (kr < 0 || kr > nx3 + 1 || jr < 0 || jr > nx2 + 1) {return sc;}
      if (kk >= wb && kk < wb + nx3 && jj >= wb && jj < wb + nx2) {
        return lst(m, ii - is, kr, jr, d);
      }
      const ScOvAt a = rd.bd(m, kk, jj);   // (on-rank: the owner's; remote: the band's)
      return a.sent ? lst(m, ii - is, kr, jr, d)
                    : lst(a.b, ii - is, a.k - wb + 1, a.j - wb + 1, d);
    }
    if (tdk.q == 0.0) {return sc;}
    int b = m, ka = kk, ja = jj;
    if (!(kk >= wb && kk < wb + nx3 && jj >= wb && jj < wb + nx2)) {
      const ScOvAt a = rd.bd(m, kk, jj);
      if (a.sent) {return sc;}
      b = a.b;
      ka = a.k;
      ja = a.j;
    }
    const int ms = tdk.s(b);
    const Real g = (ms >= 0) ? tdk.a(ms, ii - tdk.b, ja - wb, ka - wb, d) : -1.0;
    return (g < 0.0) ? sc : g;
  }

  // the cell foot's geometry (BodyCell's; the books read it too, ray_jiang_book): the back
  // ray's length ds to the own cell's boundary, the point (column phi = 0), its 2 x 2
  // lateral stencil (k0, j0, uk, uj: clamped to the band), the other layer so = i -+ 1 (lo:
  // below), face (that layer is the inner face / cut or the top), t its radial weight
  KOKKOS_INLINE_FUNCTION
  void CellFoot(const int m, const int i, const int j, const int k, const int l,
                const Real mu, const Real mt, const Real mp, ScJaCellFoot &o) const {
    const Real r = x1v(m,i);
    const Real st0 = tg(m,0,j-wb,0), ct0 = tg(m,0,j-wb,1);
    const Real u[3] = {mu*st0 + mt*ct0, mp, mu*ct0 - mt*st0};
    const Real ds = CellS(m, i, j, u);
    const Real px = r*st0 - ds*u[0], py = -ds*u[1], pz = r*ct0 - ds*u[2];
    const Real rp = sqrt(px*px + py*py + pz*pz);
    const Real thp = acos(fmin(fmax(pz/rp, -1.0), 1.0)), php = atan2(py, px);
    const int sj = lg.Sj(m, wb);
    const Real fj = (j + sj) + (thp - lg.Th(sz, m, j, wb))/lg.Dx2(sz, m);
    const Real fk = php/lg.Dx3(sz, m);
    int j0 = static_cast<int>(floor(fj)) - sj, k0 = k + static_cast<int>(floor(fk));
    Real uj = fj - floor(fj), uk = fk - floor(fk);
    if (j0 < 0) {j0 = 0; uj = 0.0;}
    if (j0 > c2 - 2) {j0 = c2 - 2; uj = 1.0;}
    if (k0 < 0) {k0 = 0; uk = 0.0;}
    if (k0 > c3 - 2) {k0 = c3 - 2; uk = 1.0;}
    const int lc = Lc(m);
    // the other layer: below (rp < r) or above; t its weight
    const bool lo = (rp < r);
    // (below the pass's first shell, the mesh's inner face or the ray cut: the face)
    const bool face = lo ? (l == lc) : (l == n1 - 1 && (xf(m) & 2));
    const int so = lo ? (i - 1) : (i + 1);
    const Real ro = face ? x1f(m, lo ? i : (i + 1)) : x1v(m,so);
    // (an outward ray above the top's centre: the own layer only)
    const bool own = (!lo && face && !inw);
    o.ds = ds; o.px = px; o.py = py; o.pz = pz; o.rp = rp;
    o.j0 = j0; o.k0 = k0; o.uj = uj; o.uk = uk;
    o.lo = lo; o.face = face; o.so = so;
    o.t = own ? 0.0 : fmin(fmax((rp - r)/(ro - r), 0.0), 1.0);
  }

  KOKKOS_INLINE_FUNCTION
  void BodyCell(const int d, const int j, const int k, const int m, const int i,
                const int l, const int c) const {
    const Real mu = dir(d,0), mt = dir(d,1), mp = dir(d,2);
    const Real st = tg(m,k-wb,j-wb,0), ct = tg(m,k-wb,j-wb,1);
    const Real sp = tg(m,k-wb,j-wb,2), cp = tg(m,k-wb,j-wb,3);
    Real nx, ny, nz;
    ScLocCart(mu, mt, mp, st, ct, sp, cp, nx, ny, nz);
    const int rr = rg(d);
    const Real r = x1v(m,i), cot = ct/st;
    const Real gc = ScGam(bv, dop, m, k + bko, j + bjo, i, nx, ny, nz);
    const Real gs = 1.0/SQR(SQR(gc));
    const Real ch0 = exp(cs(m,0,k,j,i))*gc, s0 = exp(cs(m,1,k,j,i))*gs;
    // the foot (column phi = 0)
    ScJaCellFoot cf;
    CellFoot(m, i, j, k, l, mu, mt, mp, cf);
    const Real ds = cf.ds;
    const ScSt4 st4{cf.k0, cf.k0 + 1, cf.j0, cf.j0 + 1, cf.uj, cf.uk};
    const bool lo = cf.lo, face = cf.face;
    const int so = cf.so;
    const Real t = cf.t;
    const Real io = st4.Interp([&](const int kk, const int jj) {return Lag(m, d, kk, jj, i);});
    Real iother = 0.0;
    if (t > 0.0) {
      if (face && lo) {   // (the inner face's light, ScInnerFace's)
        const Real zr = r*fabs(mu), p2 = fmax(r*r - zr*zr, 0.0);
        ScLabMemo lab;
        auto fC = [&](const int v, const int kk, const int jj, const int ii) -> Real {
          return lab(cs, dop, v, m, kk, jj, ii, nx, ny, nz);
        };
        ScInnerFace(st4, fC, i, emi, iemit, x1f(m,i), x1v(m,i), x1v(m,i+1), p2, ch0, ds,
                    s0, -1.0, 0.0, &iother, emi ? nullptr : &cnt(3));
      } else if (face) {
        iother = tbh ? itop : 0.0;
      } else {
        int c3s;
        const int64_t b = vi.Base(m, so, c3s);
        const bool lg2 = (!inw && so == i + 1);   // (lagged: not swept yet in this pass)
        iother = st4.Interp([&](const int kk, const int jj) -> Real {
          if (lg2) {return Lag(m, d, kk, jj, so);}
          const bool act = (kk >= wb && kk < wb + nx3 && jj >= wb && jj < wb + nx2);
          return act ? vi.d(b + d + static_cast<int64_t>(n)*(kk + static_cast<int64_t>(c3s)*jj))
                     : Bnd(m, d, kk, jj, so);
        });
      }
    }
    const Real ifo = (1.0 - t)*io + t*iother;
    const Real A = rec.Loss(d, rr, 1.0/r, cot);
    const Real ce = ch0 + A, se = s0*(ch0/ce), tau = ce*ds;
    const Real ex = exp(-tau);
    const Real omx = (tau > 1.0e-6) ? (1.0 - ex) : tau*(1.0 - 0.5*tau);
    if (mko) {return;}   // (ray_local_ring's marks: nothing written)
    vi(m,d,k,j,i) = ifo*ex + se*omx;
    X(0,c) = (tau > 1.0e-6) ? ds*omx/tau : ds*(1.0 - 0.5*tau);
    X(1,c) = tdk.Tl(ce, ds);
    X(2,c) = s0;
    X(3,c) = 1.0/r;
  }

  // the first outward shell's reader from the inner face (or the cut): the face light,
  // its segment, Qf from the neighbours' face light (Body's typ 2; out of line)
  template <bool FL_, bool XP, bool LIN>
  __attribute__((noinline)) KOKKOS_FUNCTION
  void Face(const int d, const int rr, const int m, const int k, const int j, const int i,
            const ScSt4 &st4, const Real mu, const Real r, const Real p2, const Real ch0,
            const Real ce, const Real se, const Real ds, const Real ir, const Real cot,
            const Real Cc, const Real sc, const Real nx, const Real ny, const Real nz,
            Real &iv, Real &tau, Real &qf) const {
    const Real amu_ = fabs(mu);
    ScLabMemo lab;
    auto fC = [&](const int v, const int kk, const int jj, const int ii) -> Real {
      return lab(cs, dop, v, m, kk, jj, ii, nx, ny, nz);
    };
    // the inner face: emission, or the diffusion intensity at the face's mu (line:
    // from the impact parameter, as today; rhumb: mu kept)
    const Real mus = FL_ ? -1.0 : amu_;
    Real ifc = 0.0;
    ScInnerFace(st4, fC, i, emi, iemit, x1f(m,i), x1v(m,i), x1v(m,i+1), p2, ce, ds,
                se, mus, 0.0, &ifc, emi ? nullptr : &cnt(3));
    // the face light of each neighbour at its own mu; an inward neighbour, or one that
    // does not reach the face: its own shell's light at the foot, final after the
    // inward pass (a turned outward one its mirror, as the turned rays read)
    const Real rfi = x1f(m,i);
    int c3o;
    const int64_t bo = vi.Base(m, i, c3o);
    auto fnb = [&](const int q) -> Real {
      const Real mq = dir(q,0);
      if (mq == mu) {return ifc;}
      const Real p2q = r*r*(1.0 - mq*mq);
      if (!(mq > 0.0) || (FL_ && p2q > rfi*rfi)) {
        const int qq = (mq > 0.0) ? mi(q) : q;
        return st4.Interp([&](const int kk, const int jj) -> Real {
          const bool act = (kk >= wb && kk < wb + nx3 && jj >= wb && jj < wb + nx2);
          return act ? vi.d(bo + qq + static_cast<int64_t>(n)*(kk + static_cast<int64_t>(c3o)*jj))
                     : Bnd(m, qq, kk, jj, i);
        });
      }
      Real iq = 0.0;
      ScInnerFace(st4, fC, i, emi, iemit, rfi, x1v(m,i), x1v(m,i+1), p2q, ce, ds, se,
                  FL_ ? -1.0 : mq, 0.0, &iq, nullptr);
      return iq;
    };
    const Real ifx = XP ? ((1.0 - Cc)*ifc + sc*ds*rec.Gain(d, rr, ir, cot, fnb)) : ifc;
    // (the segment from the face light: ScInnerFace's, with the face S taken as the
    // cell's S is, times chi/(chi + A), so that the angular gain closes it)
    {
      const Real cf = (x1v(m,i) - x1f(m,i))/(x1v(m,i+1) - x1v(m,i));
      const Real qv = st4.Interp([&](const int kk, const int jj) {
        return fmax((1.0 + cf)*exp(fC(1,kk,jj,i)) - cf*exp(fC(1,kk,jj,i+1)), 1.0e-300);
      });
      Real ex0, w00, wu0;
      VetSegW(ce*ds, ex0, w00, wu0);
      iv = ifx*ex0 + wu0*qv*(ch0/ce) + w00*se;
    }
    tau = ce*ds;
    if (LIN) {qf = rec.Gain(d, rr, ir, cot, fnb);}
  }

  template <int FT, bool XP, bool LIN>
  KOKKOS_INLINE_FUNCTION
  void Body(const int d, const int j, const int k, const int m, const int i, const int l,
            const int c) const {
    // (the policies at compile time: each launch's kernel holds only its own paths)
    constexpr bool FL_ = (FT != 1), FC_ = (FT == 2);
    if constexpr (FC_) {
      if (fabs(dir(d,0)) < cmu) {BodyCell(d, j, k, m, i, l, c); return;}
    }
    const Real mu = dir(d,0), mt = dir(d,1), mp = dir(d,2);
    const Real st = tg(m,k-wb,j-wb,0), ct = tg(m,k-wb,j-wb,1);
    const Real sp = tg(m,k-wb,j-wb,2), cp = tg(m,k-wb,j-wb,3);
    Real nx, ny, nz;
    ScLocCart(mu, mt, mp, st, ct, sp, cp, nx, ny, nz);
    const int rr = rg(d);
    const Real r = x1v(m,i), cot = ct/st;
    const Real gc = ScGam(bv, dop, m, k + bko, j + bjo, i, nx, ny, nz);
    const Real gs = 1.0/SQR(SQR(gc));
    const Real ch0 = exp(cs(m,0,k,j,i))*gc, s0 = exp(cs(m,1,k,j,i))*gs;
    const Real amu_ = fabs(mu);
    const Real zr = r*amu_, p2 = fmax(r*r - zr*zr, 0.0);
    const int lc = Lc(m);
    // the chord: typ 0 top face, 1 upwind shell, 2 inner face, 3 turned (own shell);
    // its foot; ir the angular terms' path factor (Lr/ds, rhumb: 1/r)
    int typ = 1, iu = i;
    Real ds = 0.0, dso = 0.0, ru = r, ir = 1.0/r;
    ScJaFoot f{0, 0, 0.0, 0.0, 0.0};
    const bool top = (inw && l == n1 - 1 && (xf(m) & 2));
    if (top) {
      const Real rtop = x1f(m,ie+1);
      typ = 0;
      ru = rtop;
      if (FL_) {
        ds = sqrt(fmax(rtop*rtop - p2, 0.0)) - zr;
        const Real zf = -sqrt(fmax(rtop*rtop - p2, 0.0));
        ir = ChordLr(r, mu, rtop, zf/rtop)/fmax(ds, 1.0e-300);
      } else {
        ds = (rtop - r)/amu_;
      }
      dso = ds;
    } else if (FL_ && tab && (inw || l != lc)) {   // (ray_local_table: FootT's, once)
      const int jq = j - wb;
      typ = static_cast<int>(T(m,l,jq,d,0));
      iu = i + static_cast<int>(T(m,l,jq,d,1));
      f.dj = static_cast<int>(T(m,l,jq,d,2));
      f.dk = static_cast<int>(T(m,l,jq,d,3));
      ds = T(m,l,jq,d,4);
      dso = T(m,l,jq,d,5);
      f.uj = T(m,l,jq,d,6);
      f.uk = T(m,l,jq,d,7);
      ir = T(m,l,jq,d,8);
    } else if (FL_) {
      FootLr(inw, i, l, lc, m, j, mu, mt, mp, typ, iu, ds, dso, f, ir);
    } else {
      typ = (!inw && l == lc) ? 2 : 1;
      iu = inw ? (i + 1) : ((typ == 2) ? i : (i - 1));
      ru = (typ == 2) ? x1f(m,i) : x1v(m,iu);
      ds = fabs(r - ru)/amu_;
      const Real rf = inw ? x1f(m,i+1) : x1f(m,i);
      dso = (typ == 2) ? ds : fmin(fabs(r - rf)/amu_, ds);
      Foot(m, j, mu, mt, mp, r, ru, f);
    }
    const bool trn = (typ == 3), mon = !trn;   // (a turned ray: no mu term)
    const Real A = XP ? 0.0 : rec.Loss(d, rr, ir, cot, mon);
    // (explicit: the foot's mix, (1 - Cc) I_d + sc ds Gain)
    const Real Cx = XP ? rec.Loss(d, rr, ir, cot, mon)*ds : 0.0;
    const Real Cc = fmin(Cx, 1.0), sc = (Cx > 1.0) ? 1.0/Cx : 1.0;
    const Real ce = ch0 + A, se = s0*(ch0/ce);
    Real iv, tau, qf = 0.0;
    if (top) {
      // top face: extrapolated S (vacuum) or the bath, attenuated; Qf the bath's
      const Real sbl = exp(ScLab(cs, dop, 1, m, k, j, i-1, nx, ny, nz));
      iv = ScTopInflow(ce, ds, se, sbl*(ch0/ce), tbh, itop);
      tau = ce*ds;
      if (LIN && tbh) {qf = A*itop;}
    } else {
      int j0 = j + f.dj, k0 = k + f.dk;
      Real uj = f.uj, uk = f.uk;
      bool clp = false;   // (ScJaTables stops on a foot beyond the band: none here)
      if (j0 < 0) {j0 = 0; uj = 0.0; clp = true;}
      if (j0 > c2 - 2) {j0 = c2 - 2; uj = 1.0; clp = true;}
      if (k0 < 0) {k0 = 0; uk = 0.0; clp = true;}
      if (k0 > c3 - 2) {k0 = c3 - 2; uk = 1.0; clp = true;}
      if (clp && !mko) {Kokkos::atomic_add(&cnt(0), 1.0);}
      const ScSt4 st4{k0, k0 + 1, j0, j0 + 1, uj, uk};
      ScLabMemo lab;
      auto fC = [&](const int v, const int kk, const int jj, const int ii) -> Real {
        return lab(cs, dop, v, m, kk, jj, ii, nx, ny, nz);
      };
      // (every cell with the reader's angular loss: ln(chi + A), ln(S chi/(chi + A)))
      // (the foot's four corners in shell iu made once: the segment, the corner rule and
      // the line read take them from registers, selected, not indexed)
      Real ce4[4], se4[4];
      for (int e = 0; e < 4; ++e) {
        const Real lc0 = fC(0, st4.K(e), st4.J(e), iu);
        const Real a = (A > 0.0) ? log1p(A*exp(-lc0)) : 0.0;
        ce4[e] = lc0 + a;
        se4[e] = fC(1, st4.K(e), st4.J(e), iu) - a;
      }
      auto fCe = [&](const int v, const int kk, const int jj, const int ii) -> Real {
        const int dk = kk - st4.k0, dj = jj - st4.j0;
        if (ii == iu && dk >= 0 && dk < 2 && dj >= 0 && dj < 2) {
          const Real c0 = (dk == 0) ? ((dj == 0) ? ce4[0] : ce4[1])
                                    : ((dj == 0) ? ce4[2] : ce4[3]);
          const Real s1 = (dk == 0) ? ((dj == 0) ? se4[0] : se4[1])
                                    : ((dj == 0) ? se4[2] : se4[3]);
          return (v == 0) ? c0 : s1;
        }
        const Real lc0 = fC(0, kk, jj, ii);
        const Real a = (A > 0.0) ? log1p(A*exp(-lc0)) : 0.0;
        return (v == 0) ? (lc0 + a) : (fC(1, kk, jj, ii) - a);
      };
      if (typ == 2) {   // (the first outward shell: out of line, a rare path)
        Face<FL_, XP, LIN>(d, rr, m, k, j, i, st4, mu, r, p2, ch0, ce, se, ds, ir, cot, Cc, sc,
                           nx, ny, nz, iv, tau, qf);
      } else {
        int c3s;
        const int64_t b = vi.Base(m, iu, c3s);
        auto fIq = [&](const int q, const int kk, const int jj) -> Real {
          const bool act = (kk >= wb && kk < wb + nx3 && jj >= wb && jj < wb + nx2);
          return act ? vi.d(b + q + static_cast<int64_t>(n)*(kk + static_cast<int64_t>(c3s)*jj))
                     : Bnd(m, q, kk, jj, iu);
        };
        // (a turned ray reads d's mirror in its own shell: final after the inward pass)
        const int dr = trn ? mi(d) : d;
        // (Gain's stencil once, its mirrors already taken for a turned ray)
        ScJaGs gs;
        if (XP || LIN) {gs = ScJaGs(rec, d, rr, ir, cot, mon, trn, mi);}
        auto fI4 = [&](const int kk, const int jj) -> Real {
          if (!XP) {return fIq(dr, kk, jj);}
          return (1.0 - Cc)*fIq(dr, kk, jj) + sc*ds*gs(
              [&](const int q) -> Real {return fIq(q, kk, jj);});
        };
        const Real ivu = st4.Interp(fI4);
        auto line = [&](const int v) {
          return exp(st4.Interp([&](const int kk, const int jj) {
            return fCe(v, kk, jj, iu);
          }));
        };
        const Real chu = line(0), su = line(1);
        const bool ok[4] = {true, true, true, true};
        const int iu2 = 2*iu - i;
        const int iuu = (typ == 1 && iu2 >= is && iu2 <= ie) ? iu2 : iu;
        const int id2 = 2*i - iu;
        const int idd = (typ == 1 && id2 >= is && id2 <= ie) ? id2 : i;
        const Real dv = (spe == 4 && typ == 1) ?
                        ScOwnD0(cs, x1f, xf(m), 1, m, k, j, i, id2, is, ie, s0) : 0.0;
        iv = ScSegFinish(st4, fI4, fI4, fCe, ok, iu, k, j, i, ivu, ivu, chu, su, ce, se,
                         ds, dso, true, spe, typ, l, lc, p2, x1f(m,i), zr,
                         (edg(m,iu) == 0) ? 0 : 3, iuu, idd,
                         nullptr, 0, dv);
        tau = chu*(ds - dso) + ce*dso;
        if (LIN) {   // (the same neighbours' reads at d's foot; turned: their mirrors)
          qf = gs([&](const int q) -> Real {
            return st4.Interp([&](const int kk, const int jj) {return fIq(q, kk, jj);});
          });
        }
      }
    }
    if (mko) {return;}   // (the marks: nothing written)
    const Real dst = (typ == 2) ? 0.0 : ds;
    if (XP) {   // (explicit: done; the step here, today's)
      vi(m,d,k,j,i) = tdk.Step(iv, ch0, dst, s0, m, d, k, j, i);
      return;
    }
    // the Q terms' weights over the path (c = tau/ds)
    const Real ex = exp(-tau);
    const bool big = (tau > 1.0e-6);
    const Real gq = big ? (1.0 - ex)/tau : 0.0;
    Real R;
    if (LIN) {   // (1 - g)/c and (g - e)/c, small tau by their series
      R = ds*(big ? (1.0 - gq)/tau : (0.5 - tau/6.0));
      iv += qf*ds*(big ? (gq - ex)/tau : (0.5 - tau/3.0));
    } else {     // (1 - e)/c
      R = ds*(big ? gq : (1.0 - 0.5*tau));
    }
    vi(m,d,k,j,i) = iv;
    X(0,c) = R;
    X(1,c) = tdk.Tl(ce, dst);
    X(2,c) = s0;
    X(3,c) = mon ? ir : -ir;   // (pass B's path factor; < 0: no mu term)
  }
};
// one launch's policies (foot FT: 0 line, 1 rhumb, 2 cell; XP explicit angular step;
// LIN the gain linear along the path)
template <int FT, bool XP, bool LIN>
struct ScJaRun {
  ScJaSolve s;
  KOKKOS_INLINE_FUNCTION void operator()(const int c) const {s.template Op<FT, XP, LIN>(c);}
};
// (lb, ray_jiang_lb: 0 none, 1 or 2 blocks of 256 per SM, CUDA: the same arithmetic, only
// registers and occupancy change: bitwise)
template <int FT, bool XP, bool LIN>
void ScJaLaunch(const char *nm, const DevExeSpace &ex, const int nt, const ScJaSolve &s,
                const int lb) {
#if defined(KOKKOS_ENABLE_CUDA)
  if (lb == 1) {
    Kokkos::parallel_for(nm, Kokkos::Experimental::require(
        Kokkos::RangePolicy<DevExeSpace, Kokkos::LaunchBounds<256, 1>>(ex, 0, nt),
        Kokkos::Experimental::WorkItemProperty::HintLightWeight), ScJaRun<FT, XP, LIN>{s});
    return;
  }
  if (lb == 2) {
    Kokkos::parallel_for(nm, Kokkos::Experimental::require(
        Kokkos::RangePolicy<DevExeSpace, Kokkos::LaunchBounds<256, 2>>(ex, 0, nt),
        Kokkos::Experimental::WorkItemProperty::HintLightWeight), ScJaRun<FT, XP, LIN>{s});
    return;
  }
#endif
  Kokkos::parallel_for(nm, ScLight(ex, 0, nt), ScJaRun<FT, XP, LIN>{s});
}
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn ScJlx ScJlxMake
//! \brief ray_jiang_lean's device helper (rays/sc_jlx.hpp)

ScJlx ScJlxMake(RadiationVet *pr, const Real ta, const Real tb) {
  ScJlx x;
  if (!pr->vgd_jlx) {return x;}
  pr->ScJaTables();
  x.on = true;
  x.wb = pr->vgd_w;
  x.rec = ScJaRec{1, pr->vgd_ja_amu, pr->vgd_ja_g, pr->vgd_ja_ow, pr->vgd_ja_up,
                  pr->vgd_ja_oi};
  x.rg = pr->vgd_ja_rg;
  x.mi = pr->vgd_ja_mi;
  x.dir = pr->vgd_dir;
  x.tg = pr->vgd_trig;
  x.gn = (pr->vgd_jlx_mu & 2) != 0;
  // (ray_jiang_lean_wrap, bit 256 of vgd_jlx_mu: the chords across the periodic theta
  // wedge's walls, ScJlx::Wrap)
  x.ta = ta;
  x.tb = tb;
  // (the full sphere: no theta wall, the chart continues behind the axis: off)
  x.tw = (pr->vgd_jlx_mu & 256) != 0 && !pr->vgd_pol;
  if (pr->vgd_jlx_mu & 1) {   // (the exact map's shares, once)
    if (pr->vgd_jlx_cm.extent_int(0) == 0) {
      // (ray_jiang_lean_limb: a reader ring cut by the turning mu keeps the map for its
      // part above mu_t (ScLocMuTable's mu 3 rows) instead of an empty row, Jiang's rate;
      // its turned part is ScJlxTurn's)
      const int lmu = pr->vgd_loc_mu;
      if (pr->vgd_jlx_mu & 16) {pr->vgd_loc_mu = 3;}
      pr->ScLocMuTable();
      pr->vgd_loc_mu = lmu;
      auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pr->vgd_loc_mt);
      const int nr = h.extent_int(0), kR = h.extent_int(1);
      pr->vgd_jlx_cm = DvceArray2D<Real>("vet_jlx_cm", nr, kR);
      auto c = Kokkos::create_mirror_view(pr->vgd_jlx_cm);
      for (int i = 0; i < nr; ++i) {
        for (int r = 0; r < kR; ++r) {
          Real ws = 0.0;
          for (int q = 0; q < kR; ++q) {ws += h(i,r,q);}
          c(i,r) = (ws > 0.0) ? (1.0 - h(i,r,r)/ws) : -1.0;
        }
      }
      Kokkos::deep_copy(pr->vgd_jlx_cm, c);
    }
    x.mr = true;
    x.cm = pr->vgd_jlx_cm;
    x.nl = std::max(pr->vgd_nb1, 1);
    x.ni = pr->vgd_jlx_cm.extent_int(0)/x.nl;   // (ScLocMuTable: nl levels of ni rows)
    x.xf = pr->vgd_x1f;
  }
  if ((pr->vgd_jlx_mu & 24) && (pr->vgd_jlx_mu & 1)) {   // (ray_jiang_lean_limb | _turn)
    // the rings' mu cell edges from the set's weights (a ring's cell width 2 sum w), the
    // cell radii, the core radius
    // (made once per set: the two copies to the host fence the device, and this helper is
    // made for every shell's vet_foot_shell launch)
    static std::map<const void *, std::pair<std::array<const void *, 2>,
                                            Kokkos::Array<Real, 17>>> egc;
    auto &ec = egc[pr];
    const std::array<const void *, 2> key{pr->vgd_dir.data(), pr->vgd_ja_rg.data()};
    if (ec.first != key) {
      auto dh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pr->vgd_dir);
      auto rh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pr->vgd_ja_rg);
      double wr[17] = {0.0};
      for (int d = 0; d < dh.extent_int(0); ++d) {wr[rh(d)] += dh(d,3);}
      double e = 1.0;
      for (int q = 0; q < 17; ++q) {
        ec.second[q] = static_cast<Real>(e);
        if (q < 16) {e -= 2.0*wr[q];}
      }
      ec.second[16] = -1.0;
      ec.first = key;
    }
    x.eg = ec.second;
    x.lb = (pr->vgd_jlx_mu & 8) != 0;
    x.tu = (pr->vgd_jlx_mu & 16) != 0;
    x.lk = true;
    x.lt = pr->vgd_loc_m1;   // (ScLocMuTable's limb rows, made with the table)
  }
  return x;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScJaLagSave
//! \brief foot = cell in a steady run: shell i's pass light after its exchange (interior and
//! a one-cell band) into the lag store for the next sweep

void RadiationVet::ScJaLagSave(const bool inw, const int i) {
  if (!(vgd_ja && vgd_ja_foot == 2 && !(vgd_tdq > 0.0))) {return;}
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, nx2 = indcs.nx2, nx3 = indcs.nx3, n1 = indcs.nx1;
  if (vgd_ja_lst.extent_int(0) != nmb) {
    vgd_ja_lst = DvceArray5D<Real>("vet_ja_lst", nmb, n1, nx3 + 2, nx2 + 2, vgd_n);
    vgd_ja_lsk.assign(2*(n1 + 2), 0);
  }
  auto L_ = vgd_ja_lst;
  auto vi_ = vgd_i;
  const int wb = vgd_w, d0 = inw ? 63 : 0, is = indcs.is;
  par_for("vet_ja_lsave", vgd_cur, 0, nmb - 1, 0, nx3 + 1, 0, nx2 + 1, 0, 62,
  KOKKOS_LAMBDA(const int m, const int kr, const int jr, const int dd) {
    L_(m,i-is,kr,jr,d0+dd) = vi_(m,d0+dd,kr+wb-1,jr+wb-1,i);
  });
  vgd_ja_lsk[(inw ? 0 : 1)*(n1 + 2) + (i - is + 1)] = 1;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScJaTables
//! \brief ray_jiang's angular tables (once), and that every foot lies in the band

void RadiationVet::ScJaTables() {
  if (vgd_ja_amu.extent_int(0) == 16) {return;}
  const int n = vgd_n;
  if (n != 126) {ScFatal("ray_jiang: the set is not ray_local's 126 directions");}
  const std::vector<double> &B = vgd_base;
  int off[17], nr[16];
  double W[16], e[17];
  {
    int o = 0;
    for (int r = 0; r < 16; ++r) {
      off[r] = o;
      nr[r] = kJaCnt[(r < 8) ? r : (15 - r)];
      o += nr[r];
    }
    off[16] = o;
  }
  e[0] = 1.0;
  for (int r = 0; r < 16; ++r) {
    W[r] = 2.0*nr[r]*B[4*off[r] + 3];   // (the ring's GLL weight)
    e[r+1] = e[r] - W[r];
  }
  e[8] = 0.0;
  e[16] = -1.0;
  vgd_ja_amu = DvceArray1D<Real>("vet_ja_amu", 16);
  vgd_ja_g = DvceArray2D<Real>("vet_ja_g", 2, n);
  vgd_ja_up = DvceArray2D<int>("vet_ja_up", 2, n);
  vgd_ja_oi = DvceArray2D<int>("vet_ja_oi", n, 4);
  vgd_ja_ow = DvceArray2D<Real>("vet_ja_ow", n, 4);
  auto ah = Kokkos::create_mirror_view(vgd_ja_amu);
  auto gh = Kokkos::create_mirror_view(vgd_ja_g);
  auto uh = Kokkos::create_mirror_view(vgd_ja_up);
  auto oih = Kokkos::create_mirror_view(vgd_ja_oi);
  auto owh = Kokkos::create_mirror_view(vgd_ja_ow);
  for (int r = 0; r < 16; ++r) {
    ah(r) = (r == 15) ? 0.0 : (1.0 - e[r+1]*e[r+1])/W[r];
    const int N = nr[r];
    const double dp = 2.0*M_PI/N;
    for (int q = 0; q < N; ++q) {
      const int d = off[r] + q;
      const double mu = B[4*d];
      const double sz = std::sqrt(std::max(1.0 - mu*mu, 0.0));
      for (int s = 0; s < 2; ++s) {
        int u = -1;
        double pf = 0.0;
        if (N > 1) {
          // cot > 0 (s 0): flow pi -> 0; cot < 0 (s 1): flow 0 -> pi
          const bool lo = (q < N/2);
          if (s == 0) {
            u = lo ? ((q + 1 == N/2) ? -1 : (q + 1)) : ((q == N/2) ? -1 : (q - 1));
            pf = lo ? (q + 1)*dp : q*dp;
          } else {
            u = lo ? ((q == 0) ? -1 : (q - 1)) : ((q == N - 1) ? -1 : (q + 1));
            pf = lo ? q*dp : (q + 1)*dp;
          }
        }
        uh(s,d) = (u < 0) ? -1 : (off[r] + u);
        gh(s,d) = (u < 0) ? 0.0 : sz*std::fabs(std::sin(pf))/dp;
      }
      // the next ring toward mu = -1: its psi cells over this one's
      for (int x = 0; x < 4; ++x) {oih(d,x) = -1; owh(d,x) = 0.0;}
      if (r < 15) {
        const int M = nr[r+1];
        const double a0 = q*dp, a1 = (q + 1)*dp, dq = 2.0*M_PI/M;
        int x = 0;
        for (int p = 0; p < M; ++p) {
          const double ov = std::min(a1, (p + 1)*dq) - std::max(a0, p*dq);
          if (ov > 1.0e-12*dp) {
            if (x == 4) {ScFatal("ray_jiang: more than 4 overlapping psi cells");}
            oih(d,x) = off[r+1] + p;
            owh(d,x) = ov/dp;
            ++x;
          }
        }
      }
    }
  }
  vgd_ja_rg = DvceArray1D<int>("vet_ja_rg", n);
  vgd_ja_mi = DvceArray1D<int>("vet_ja_mi", n);
  {
    auto rh = Kokkos::create_mirror_view(vgd_ja_rg);
    auto mh = Kokkos::create_mirror_view(vgd_ja_mi);
    for (int r = 0; r < 16; ++r) {
      for (int q = 0; q < nr[r]; ++q) {
        rh(off[r] + q) = r;
        mh(off[r] + q) = off[15 - r] + q;
      }
    }
    Kokkos::deep_copy(vgd_ja_rg, rh);
    Kokkos::deep_copy(vgd_ja_mi, mh);
  }
  // pass B's chain schedule (its team kernel): a direction's step in its pass, by the
  // sign of cot theta (s 0: cot > 0); rings in increasing mu, in a ring both half-chains
  // from the repelling psi face (as ScJaB's order and the up table)
  vgd_ja_st = DvceArray2D<int>("vet_ja_st", 2, n);
  {
    auto sh = Kokkos::create_mirror_view(vgd_ja_st);
    for (int p = 0; p < 2; ++p) {   // (inward rings 15 .. 8, outward 7 .. 0)
      int base = 0;
      for (int u = 0; u < 8; ++u) {
        const int r = (p == 0) ? (15 - u) : (7 - u), N = nr[r], h = (N > 1) ? N/2 : 1;
        for (int q = 0; q < N; ++q) {
          const int d = off[r] + q;
          for (int s2 = 0; s2 < 2; ++s2) {
            int t = 0;
            if (N > 1) {
              if (s2 == 0) {t = (q < h) ? (h - 1 - q) : (q - h);}
              else {t = (q < h) ? q : (N - 1 - q);}
            }
            sh(s2,d) = base + t;
          }
        }
        base += h;
      }
    }
    Kokkos::deep_copy(vgd_ja_st, sh);
  }
  Kokkos::deep_copy(vgd_ja_amu, ah);
  Kokkos::deep_copy(vgd_ja_g, gh);
  Kokkos::deep_copy(vgd_ja_up, uh);
  Kokkos::deep_copy(vgd_ja_oi, oih);
  Kokkos::deep_copy(vgd_ja_ow, owh);
  // (the cubed sphere: its stencil counts a read beyond the band itself, ScCsStencil)
  if (vgd_csg) {return;}
  // every plain foot (both passes, every block, shell, theta row) within the band
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  ScJaSolve g0;
  g0.wb = vgd_w;
  g0.sz = pmy_pack->pmb->mb_size;
  g0.lg = vgd_lg;
  g0.x1v = pmy_pack->pcoord->x1v;
  g0.x1f = pmy_pack->pcoord->xx1f;
  g0.tg = vgd_trig;
  const bool fl = (vgd_ja_foot == 0);
  const bool fc = (vgd_ja_foot == 2);
  const int lc0 = std::max(vgd_scut, 0);
  auto x1v = pmy_pack->pcoord->x1v;
  auto x1f = pmy_pack->pcoord->xx1f;
  auto dir_ = vgd_dir;
  const int nmb = pmy_pack->nmb_thispack, n1 = indcs.nx1, is = indcs.is;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, wb = vgd_w;
  const int c2 = nx2 + 2*wb, c3 = nx3 + 2*wb;
  int nbad = 0;
  // (uniform theta only: a stretched theta / the full sphere reads the node table, the
  // sweep's own clamp count is fatal)
  if (!vgd_sth) {
  Kokkos::parallel_reduce("vet_ja_band", Kokkos::MDRangePolicy<Kokkos::Rank<4>>(
      DevExeSpace(), {0, 0, 0, 0}, {nmb, n1, nx2, n}),
  KOKKOS_LAMBDA(const int m, const int l, const int jq, const int d, int &bad) {
    const int i = is + l, j = wb + jq;
    const bool in = (dir_(d,0) < 0.0);
    const Real r = x1v(m,i);
    if (fc) {return;}   // (the cell foot: within a cell of its centre)
    if (!in && l < lc0) {return;}   // (below the cut: not swept)
    // (the faces of the mesh: x1v of the ghosts, as the sweep reads them)
    if (fl) {   // (the straight chord, as the sweep's: every chord type)
      int typ, iu;
      Real ds, dso, muf;
      ScJaFoot f;
      g0.FootL(in, i, l, lc0, m, j, dir_(d,0), dir_(d,1), dir_(d,2), typ, iu, ds, dso, f,
               muf);
      bad += (j + f.dj < 0 || j + f.dj > c2 - 2 || wb + f.dk < 0 ||
              wb + nx3 - 1 + f.dk > c3 - 2);
      return;
    }
    // (rhumb, outward: the inner face too, where a cut or the mesh's face makes l a
    // first shell)
    for (int z = 0; z < (in ? 1 : 2); ++z) {
      const Real ru = in ? x1v(m,i+1) : ((z == 1) ? x1f(m,i) : x1v(m,i-1));
      ScJaFoot f;
      g0.Foot(m, j, dir_(d,0), dir_(d,1), dir_(d,2), r, ru, f);
      bad += (j + f.dj < 0 || j + f.dj > c2 - 2 || wb + f.dk < 0 ||
              wb + nx3 - 1 + f.dk > c3 - 2);
    }
  }, nbad);
  }
  if (nbad > 0 && global_variable::my_rank == 0) {
    // (as ray_local's: such a foot is clamped to the band's edge, its reads counted in the
    // run's clamped-read line)
    std::cout << "<rad_vet> ray_jiang: WARNING " << nbad << " (block, shell, row, "
              << "direction) feet beyond the band on rank 0: clamped to its edge" << std::endl;
  }
  if (global_variable::my_rank == 0) {
    std::cout << "<rad_vet> ray_jiang: 126 local directions, feet on "
              << (fl ? "the straight chord (same index; turned rays the mirror)"
                     : "rhumb lines") << ", Jiang's "
              << "angular flux (first-order upwind), gain "
              << (vgd_ja_lin ? "linear along the path (ray_jiang_lin)" : "held")
              << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScJaShell
//! \brief pass A: the pass's 63 directions of shell i on level lv's blocks

void RadiationVet::ScJaShell(const bool inw, const int i, const int l, const int lv) {
  ScJaTables();
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb0 = pmy_pack->nmb_thispack, nx2 = indcs.nx2, nx3 = indcs.nx3;
  const bool lev = (lv >= 0 && vgd_nb1 > 1);
  const int nmb = lev ? (vgd_loc_lvo[lv + 1] - vgd_loc_lvo[lv]) : nmb0;
  const int nt = nmb*nx3*nx2*63;
  if (vgd_ja_x.extent_int(1) < nmb0*nx3*nx2*63) {
    vgd_ja_x = DvceArray2D<Real>("vet_ja_x", 4, nmb0*nx3*nx2*63);
  }
  ScJaSolve s;
  s.inw = inw;
  s.emi = VetBcEmit() && (vray_icut == 0) && ibc_x1min != VET_IBC_REFLECT;
  s.tbh = (ibc_x1max == VET_IBC_MARSHAK) && (iebath_x1max != 0.0);
  s.dop = cln_feedback && vray_bf.extent_int(0) > 0;
  // (foot = cell's near-radial rings, ray_jiang_cell_mu, take the line foot)
  s.fl = (vgd_ja_foot == 0 || vgd_ja_foot == 2);
  s.fc = (vgd_ja_foot == 2);
  s.xp = (vgd_ja_ang == 1) && !s.fc;
  s.lin = vgd_ja_lin && !s.xp;
  s.cmu = vgd_ja_cmu;
  // (a steady run: the lag from the previous sweep's store, ScJaLagSave)
  s.st = s.fc && !(vgd_tdq > 0.0);
  if (s.st) {
    const int nr = indcs.nx1;
    auto sv = [&](const int ii) {
      const size_t q = static_cast<size_t>(inw ? 0 : 1)*(nr + 2) + (ii - indcs.is + 1);
      return (ii >= indcs.is && ii <= indcs.ie && q < vgd_ja_lsk.size()) ? vgd_ja_lsk[q] : 0;
    };
    s.sok = (sv(i) ? 1 : 0) | (sv(i + 1) ? 2 : 0);
    s.lst = vgd_ja_lst;
  }
  s.lev = (vgd_nb1 > 1);
  if (s.lev && !lev) {ScFatal("ray_jiang: several MeshBlocks along x1 need the level");}
  s.mo0 = lev ? vgd_loc_lvo[lv] : 0;
  s.mo = vgd_loc_lvm;
  s.lcv = vgd_lcv;
  s.lcb = vgd_scut;
  s.n1 = indcs.nx1;
  s.is = indcs.is;
  s.ie = indcs.ie;
  s.wb = vgd_w;
  s.nx2 = nx2;
  s.nx3 = nx3;
  s.c2 = nx2 + 2*vgd_w;
  s.c3 = nx3 + 2*vgd_w;
  s.n = vgd_n;
  s.d0 = inw ? 63 : 0;
  s.spe = cln_rslope ? 4 : 3;
  s.bko = indcs.ks - vgd_w;
  s.bjo = indcs.js - vgd_w;
  s.iemit = VetBathLo();
  s.itop = s.tbh ? iebath_x1max : 0.0;
  {
    int o = 0;
    for (int r = 0; r < 16; ++r) {
      s.off[r] = o;
      o += kJaCnt[(r < 8) ? r : (15 - r)];
    }
    s.off[16] = o;
  }
  s.dir = vgd_dir;
  s.tg = vgd_trig;
  s.sz = pmy_pack->pmb->mb_size;
  s.lg = vgd_lg;
  s.x1v = pmy_pack->pcoord->x1v;
  s.x1f = pmy_pack->pcoord->xx1f;
  s.cs = vgd_cs;
  s.bv = vray_bf;
  s.cnt = vray_cnt;
  s.xf = vgd_x1f;
  s.vi = vgd_i;
  s.tdk = ScTd();
  if (s.fc && s.tdk.q != 0.0 && !s.tdk.a.is_allocated()) {
    ScFatal("ray_jiang_foot = cell needs I^n on the device (rays_td_old = device)");
  }
  s.rd = ScOvReader();
  s.edg = vgd_loced;
  s.rg = vgd_ja_rg;
  s.mi = vgd_ja_mi;
  s.rec = ScJaRec{1, vgd_ja_amu, vgd_ja_g, vgd_ja_ow, vgd_ja_up, vgd_ja_oi};
  s.X = vgd_ja_x;
  s.si = i;
  s.sl = l;
  if (vgd_ja_mko) {   // (ray_local_ring's marks, ScLocRingMarks)
    s.mko = true;
    s.mk = vgd_ja_mk;
    s.mki = vgd_ja_mki;
    s.mkq0 = vgd_ja_mkq0;
  }
  s.tab = vgd_loc_tab && s.fl;
  if (s.tab && vgd_loct.extent_int(0) != nmb0) {
    const int n1 = indcs.nx1, is = indcs.is;
    vgd_loct = DvceArray5D<Real>("vet_ja_tab", nmb0, n1, nx2, vgd_n, 10);
    auto T_ = vgd_loct;
    const ScJaSolve g0 = s;
    auto dir_ = vgd_dir;
    par_for("vet_ja_tab", vgd_cur, 0, nmb0 - 1, 0, n1 - 1, 0, nx2 - 1, 0, vgd_n - 1,
    KOKKOS_LAMBDA(const int m, const int l, const int jq, const int d) {
      int typ, iu;
      Real ds, dso, ir;
      ScJaFoot o{0, 0, 0.0, 0.0, 0.0};
      g0.FootLr(d >= 63, is + l, l, -1, m, jq + g0.wb, dir_(d,0), dir_(d,1), dir_(d,2),
                typ, iu, ds, dso, o, ir);
      T_(m,l,jq,d,0) = typ;
      T_(m,l,jq,d,1) = iu - (is + l);
      T_(m,l,jq,d,2) = o.dj;
      T_(m,l,jq,d,3) = o.dk;
      T_(m,l,jq,d,4) = ds;
      T_(m,l,jq,d,5) = dso;
      T_(m,l,jq,d,6) = o.uj;
      T_(m,l,jq,d,7) = o.uk;
      T_(m,l,jq,d,8) = ir;
      T_(m,l,jq,d,9) = 0.0;
    });
  }
  s.T = vgd_loct;
  const int ft = s.fc ? 2 : (s.fl ? 0 : 1);
  const char *nm = s.mko ? "vet_ja_rgmark" : "vet_ja_shell";
  const int lb = vgd_ja_lb;
  if (ft == 1) {ScFatal("ray_jiang_foot = rhumb: not built (dropped, design v1.2)");}
  if (ft == 0 && !s.xp && s.lin) {ScJaLaunch<0, false, true>(nm, vgd_cur, nt, s, lb);}
  else if (ft == 0 && !s.xp) {ScJaLaunch<0, false, false>(nm, vgd_cur, nt, s, lb);}
  else if (ft == 0) {ScJaLaunch<0, true, false>(nm, vgd_cur, nt, s, lb);}
  else if (s.lin) {ScJaLaunch<2, false, true>(nm, vgd_cur, nt, s, lb);}
  else {ScJaLaunch<2, false, false>(nm, vgd_cur, nt, s, lb);}
}

}  // namespace radvet
