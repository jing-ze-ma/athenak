#ifndef RAD_VET_CLOSURE_RAYS_SC_BOOK_SPH_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_BOOK_SPH_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_book_sph.hpp
//! \brief <rad_vet>/ray_book on spherical polar: the stems of a ray (docs/vet_clean/
//! RAY_BOOK.md) and the sweep's arrays (sc_book_sph.cpp)

#include <vector>

#include "athena.hpp"
#include "mesh/meshblock.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"
#include "rad_vet/closure/rays/sc_overlap.hpp"
#include "rad_vet/closure/rays/sc_cs.hpp"

namespace radvet {

//! the books of the shells in work: 64-bit integers, so that the sums do not depend on the
//! order of the rays, the threads, the blocks or the ranks.  (slot s: shell i at i % kP;
//! np band cells each), 0 the standing light x its length, 1 .. 6 the light that leaves
//! the cell through its low, high x1 | x2 | x3 face
constexpr int BKS_J = 0, BKS_X1 = 1, BKS_X2 = 3, BKS_X3 = 5;
// light of the cell's rays that readers took by a wall that turns the directions, and by
// other ways (near such walls)
constexpr int BKS_W = 7, BKS_O = 8;
// a mesh end's bath: the rays' weights that enter the cell through the end's face, per unit
// of the bath's light (its incoming flux in the books' measure, as their outflow)
constexpr int BKS_I = 9;
// light that the remap of the shells and the walls' maps made (> 0) or lost (< 0) at a
// stem's end: what the readers took of a ray less what it gave (a wall that turns the
// directions brings a donor's light back c(r) != 1 times, sc_wall_table.cpp); the cells'
// source, so that the books' face fluxes balance to round-off
constexpr int BKS_S = 10, BKS_N = 11;
constexpr int kBkNone = 0x7fffffff;   // (ScBkSph::rv: not a turned donor's ray)
struct ScBkAdd {
  DvceArray2D<int64_t> b;
  Real sc;     // units per light
  bool on;     // false: a sweep whose moments nobody reads
  KOKKOS_INLINE_FUNCTION
  void operator()(const int c, const int v, const Real a) const {
    if (on) {Kokkos::atomic_add(&b(c,v), static_cast<int64_t>(a*sc));}
  }
};

//! a shell whose stems do not cover its cells alike in every direction (the mesh's ends):
//! each direction's own coverage, so that J = sum_d w_d <I>_d (e < 0: one factor a cell)
struct ScBkVd {
  DvceArray2D<Real> f;   // (block x band cell, end x direction) 1 / (W v_d): a cell's
                         // directions side by side (a warp's rays read one line)
  int e = -1, n = 1;
  bool dm = false;       // (ray_book_geo 2) f is (end x direction, block x band cell): a
                         // warp of one direction in neighbouring cells reads one line
  // a band cell beyond a wall that turns the directions holds its owner's light of the
  // directions the map takes: a track there is the owner's track of those directions
  ScOvRd rd;
  bool img = false;
  int nc = 1, c2 = 1, wb = 0, nx2 = 1, nx3 = 1;
  KOKKOS_INLINE_FUNCTION
  Real operator()(const int d, const int c) const {
    if (e < 0) {return 1.0;}
    if (img) {
      const int m = c/nc, k = (c % nc)/c2, j = c % c2;
      if (k < wb || k >= wb + nx3 || j < wb || j >= wb + nx2) {
        if (rd.bd(m, k, j).wall) {
          Real x = 0.0;
          rd.Reads(m, d, k, j, [&](const ScOvAt &, const int ee, const Real y, const Real) {
            x += y*(dm ? f(e*n + ee, c) : f(c, e*n + ee));
          });
          return x;
        }
      }
    }
    return dm ? f(e*n + d, c) : f(c, e*n + d);
  }
};

//! J alone, the walker's direction d's light into the slot of the direction it is in the
//! cell's own frame (beyond a turning wall: the map's), for slots d0 .. d0 + BKS_N - 1
struct ScBkAddSlot {
  DvceArray2D<int64_t> b;
  Real sc;
  int d, d0;
  ScOvRd rd;
  bool img;
  int nc, c2, wb, nx2, nx3;
  KOKKOS_INLINE_FUNCTION
  void operator()(const int c, const int s, const Real a) const {
    if (s != BKS_J) {return;}
    if (img) {
      const int m = c/nc, k = (c % nc)/c2, j = c % c2;
      if ((k < wb || k >= wb + nx3 || j < wb || j >= wb + nx2) && rd.bd(m, k, j).wall) {
        rd.Reads(m, d, k, j, [&](const ScOvAt &, const int ee, const Real y, const Real) {
          if (ee >= d0 && ee < d0 + BKS_N) {
            Kokkos::atomic_add(&b(c,ee - d0), static_cast<int64_t>(a*y*sc));
          }
        });
        return;
      }
    }
    if (d >= d0 && d < d0 + BKS_N) {
      Kokkos::atomic_add(&b(c,d - d0), static_cast<int64_t>(a*sc));
    }
  }
};

//! (ray_book_geo 1) a donor of the overlap table as ScBkRead takes it, one 32-byte line:
//! its light and slopes (ScOvK::q), its global cell (ScBkPack) | bit 29: beyond a wall
//! (ScBkSph::wx >= 0), its stem's moves (ScBkSph::hq)
struct alignas(32) ScBkDon {
  Real q0, q1, q2;
  int g, h;
};

//! the half of a ray in one shell: from the cell's centre to the face it goes to (sg 1) or
//! came from (sg -1), h2, h3 whole moves away from the centre
struct ScBkStem {
  int h2, h3;
  Real s2, s3;   // the whole shift of the segment (cells)
  Real len;      // length over the cell's radius
  Real ds;       // of the whole segment
  Real top;      // how far toward the face it gets (a turned ray: less than 1)
  bool turned;
  bool last;     // the pass's last shell: to the mesh's (the cut's) face
  // ray_book_foot, a reader's stem: the face's place t on the line to the upwind centre
  // sphere (len/ds); > 0: each cell its own piece of the line (the sides crossed at
  // t = (e + 1/2)/|s|), else equal pieces
  Real tf = -1.0;
};

struct ScBkGeo {
  DvceArray2D<Real> x1v, x1f, dir;
  decltype(MeshBlock::mb_size) sz;
  ScLG lg;
  int wb, N2, N3, is, ie, lcut;
  bool w2, w3;   // the theta | phi walls turn the directions

  //! the angles of band cell (k, j) of block m; beyond a wall: its image's
  KOKKOS_INLINE_FUNCTION
  void Angles(const int m, const int k, const int j, Real &th, Real &ph) const {
    int J = lg.o(m,0) + j - wb, K = lg.o(m,1) + k - wb;
    J = (J % N2 + N2) % N2;
    K = (K % N3 + N3) % N3;
    th = lg.x2a + (J + 0.5)*lg.dx2;
    ph = lg.x3a + (K + 0.5)*lg.dx3;
  }
  //! is band cell (k, j) of block m the image of a cell beyond such a wall?
  KOKKOS_INLINE_FUNCTION
  bool Beyond(const int m, const int k, const int j) const {
    const int J = lg.o(m,0) + j - wb, K = lg.o(m,1) + k - wb;
    return (w2 && (J < 0 || J >= N2)) || (w3 && (K < 0 || K >= N3));
  }
  //! is global cell (J, K) within d cells of a wall that turns the directions?
  KOKKOS_INLINE_FUNCTION
  bool NearWall(const int J, const int K, const int d) const {
    return (w2 && (J < d || J >= N2 - d)) || (w3 && (K < d || K >= N3 - d));
  }
  //! does a ray from cell (J, K) to (J + a2, K + a3) come near a wall that turns the
  //! directions?  (two cells more than it needs: every donor with a reader beyond it)
  KOKKOS_INLINE_FUNCTION
  bool Near(const Real J, const Real a2, const int n, const bool on) const {
    return on && (J + fmin(a2, 0.0) < 2.0 || J + fmax(a2, 0.0) > n - 3.0);
  }
  //! n . r_hat at (th, ph)
  KOKKOS_INLINE_FUNCTION
  Real Mu(const int d, const Real th, const Real ph) const {
    return (dir(d,0)*cos(ph) + dir(d,1)*sin(ph))*sin(th) + dir(d,2)*cos(th);
  }
  KOKKOS_INLINE_FUNCTION
  ScBkStem operator()(const int d, const int m, const Real th, const Real ph, const int i,
                      const Real sg) const {
    const Real st = sin(th), ct = cos(th), sp = sin(ph), cp = cos(ph);
    const Real e[3] = {st*cp, st*sp, ct};
    const Real mu = dir(d,0)*e[0] + dir(d,1)*e[1] + dir(d,2)*e[2];
    const bool down = (ScInward(mu) == (sg > 0.0));
    const Real z = fabs(mu), p2 = fmax(1.0 - z*z, 0.0), r = x1v(m,i);
    const bool last = down ? (i <= is + lcut) : (i >= ie);
    ScBkStem q;
    Real D;
    q.turned = false;
    q.last = last;
    q.top = 1.0;
    if (down) {
      const Real rf = x1f(m,i)/r, rn = last ? rf : x1v(m,i-1)/r;
      if (p2 > rn*rn*(1.0 + 1.0e-13)) {
        q.turned = true;
        q.len = z;
        D = 2.0*z;
        q.top = fmin((1.0 - sqrt(p2))/(1.0 - rf), 1.0);
      } else {
        // (a ray that misses the face's sphere but not the next centre's: can't be)
        q.len = z - sqrt(fmax(rf*rf - p2, 0.0));
        D = last ? q.len : (z - sqrt(fmax(rn*rn - p2, 0.0)));
      }
    } else {
      const Real rf = x1f(m,i+1)/r, rn = last ? rf : x1v(m,i+1)/r;
      q.len = sqrt(rf*rf - p2) - z;
      D = last ? q.len : (sqrt(rn*rn - p2) - z);
    }
    q.ds = D;
    const Real t = sg*D;
    const Real x = e[0] + t*dir(d,0), y = e[1] + t*dir(d,1), w = e[2] + t*dir(d,2);
    Real dp = atan2(y, x) - ph;
    dp -= 2.0*M_PI*floor((dp + M_PI)/(2.0*M_PI));
    q.s2 = (acos(fmin(fmax(w/sqrt(x*x + y*y + w*w), -1.0), 1.0)) - th)/lg.dx2;
    q.s3 = dp/lg.dx3;
    // a donor's ray through a wall that turns the directions: the half chord all in its
    // own cell, so that the light that the wall's map gives to other directions leaves
    // the same cell (ScBkWall).  Near the tangent point: some readers of the cell lie twice as far
    const bool tan = down && !q.turned && !last && (p2 > SQR(x1v(m,i-1)/r - 3.0*lg.dx2));
    const Real yt = tan ? 2.0*z/fmax(D, 1.0e-30) : 1.0;
    // (only the donor's half: the reader's own stem may walk)
    if (sg > 0.0 && (Near((th - lg.x2a)/lg.dx2 - 0.5, yt*q.s2, N2, w2) ||
        Near((ph - lg.x3a)/lg.dx3 - 0.5, yt*q.s3, N3, w3))) {
      q.h2 = q.h3 = 0;
      return q;
    }
    const Real f = (last && !q.turned) ? 1.0 : 0.5;
    q.h2 = static_cast<int>(floor(f*fabs(q.s2) + 0.5))*((q.s2 < 0.0) ? -1 : 1);
    q.h3 = static_cast<int>(floor(f*fabs(q.s3) + 0.5))*((q.s3 < 0.0) ? -1 : 1);
    return q;
  }
};

//! the gas of two shells: chi, S, S at the low and high face, beta, sqrt(1 - beta^2)
struct ScBkGas {
  DvceArray2D<Real> g;
  DvceArray2D<Real> dir;
  bool dop;
  bool fm = false;   // (ray_book_geo 8) g is (field, cell): a warp of one direction in
                     // neighbouring cells reads one line per field
  KOKKOS_INLINE_FUNCTION Real G(const int q, const int f) const {
    return fm ? g(f,q) : g(q,f);
  }
  //! f: 2 the low, 3 the high face
  KOKKOS_INLINE_FUNCTION
  void operator()(const int q, const int d, const int f, Real &chi, Real &s,
                  Real &sf) const {
    chi = G(q,0), s = G(q,1), sf = G(q,f);
    if (dop) {
      const Real l = (1.0 - (dir(d,0)*G(q,4) + dir(d,1)*G(q,5) + dir(d,2)*G(q,6)))/G(q,7);
      const Real l4 = 1.0/SQR(SQR(l));
      chi *= l;
      s *= l4;
      sf *= l4;
    }
  }
};

//! light a through depth x with S linear from sa to sb; me: the mean of I - S on the way;
//! w0: the share of the mean light that the way's own S made (0 thin, 1 thick)
KOKKOS_INLINE_FUNCTION
void ScBkCell(const Real x, const Real sa, const Real sb, Real &a, Real &me, Real &ex,
              Real &w0) {
  Real wu;
  VetSegW(x, ex, w0, wu);
  const Real o = a*ex + wu*sa + w0*sb, sm = 0.5*(sa + sb);
  me = (x < 1.0e-3) ? a*(1.0 - x*(0.5 - x/6.0)) + x*(sa/3.0 + sb/6.0) - sm : (a - o)/x;
  a = o;
}

//! a stem of cell (k, j) of a band plane (q0: its first cell of the gas and of the books;
//! c2 its row).  back: from the face to the centre.  a: the light; ap its area and weight,
//! dr the shell's width over the radius of len; tr: the factor that dims it.  Every cell
//! holds its own S plus the mean of I - S, so that the sum over the rays keeps S
template <class AD>
KOKKOS_INLINE_FUNCTION
void ScBkWalk(const AD &add, const ScBkGas &gas, const int g0, const int b0, const int c2,
              const int k0, const int j0, const int d, const ScBkStem &q, const int face,
              const bool back, const Real ap, const Real dr, Real &a, Real &tr,
              const ScBkVd &vd = ScBkVd(), const int cb = 0) {
  const int n2 = abs(q.h2), n3 = abs(q.h3), N = n2 + n3;
  const int g2 = (q.h2 > 0) ? 1 : -1, g3 = (q.h3 > 0) ? 1 : -1;
  const Real t2 = fabs(q.s2), t3 = fabs(q.s3), l1 = 1.0/(N + 0.5);
  int k = k0, j = j0, e2 = 0, e3 = 0;
  // the crossings in order from the centre (the straight line's)
  uint64_t mv = 0;
  // (q.tf > 0: where the line crosses them, as a share of the stem; ScBkWalkUp's places)
  constexpr int kNx = 64;
  Real fx[kNx];
  const bool gl = (q.tf > 0.0) && (N <= kNx);
  for (int c = 0; c < N; ++c) {
    const bool x3 = (e2 == n2) || (e3 < n3 && (e2 + 0.5)*t3 > (e3 + 0.5)*t2);
    if (gl) {
      const Real f = x3 ? (e3 + 0.5)/t3 : (e2 + 0.5)/t2;
      fx[c] = fmin(fmax(f/q.tf, (c > 0) ? fx[c-1] : 0.0), 1.0);
    }
    if (x3) {mv |= (static_cast<uint64_t>(1) << c), ++e3;} else {++e2;}
  }
  if (back) {k += q.h3, j += q.h2;}
  tr = 1.0;
  for (int c = 0; c <= N; ++c) {
    const int e = back ? N - c : c;   // (cells from the centre)
    Real f0 = (e == 0) ? 0.0 : (e - 0.5)*l1, f1 = (N == 0) ? 1.0 : (e + 0.5)*l1;
    if (gl) {
      f0 = (e == 0) ? 0.0 : fx[e-1];
      f1 = (e == N) ? 1.0 : fx[e];
    }
    Real chi, s, sf, me, ex, w0;
    gas(g0 + k*c2 + j, d, face, chi, s, sf);
    const Real sa = s + (sf - s)*q.top*(back ? f1 : f0);
    const Real sb = s + (sf - s)*q.top*(back ? f0 : f1);
    const Real len = (f1 - f0)*q.len;
    ScBkCell(chi*len, sa, sb, a, me, ex, w0);
    tr *= ex;
    // the cell's light: the way's mean I, with the S that the way made itself taken at
    // the centre's (thick: s + me, so that E = J = S stays exact; thin: the mean I alone,
    // which an S that bends over the cell must not move)
    const Real sm = 0.5*(sa + sb);
    add(b0 + k*c2 + j, BKS_J, ap*(len/dr)*(me + sm + w0*(s - sm))*vd(d, cb + k*c2 + j));
    if (c == N) {break;}
    if ((mv >> (back ? N - 1 - c : c)) & 1) {
      const int g = back ? -g3 : g3;
      add(b0 + k*c2 + j, BKS_X3 + (g > 0), ap*a);
      k += g;
    } else {
      const int g = back ? -g2 : g2;
      add(b0 + k*c2 + j, BKS_X2 + (g > 0), ap*a);
      j += g;
    }
  }
}

//! ray_book_foot, a reader's stem (sg -1, not turned): the moves to the face that the line
//! itself makes (round(|s| t_f), t_f = len/ds the face's place on it), its pieces where it
//! crosses the cells' sides (ScBkWalk with tf > 0)
KOKKOS_INLINE_FUNCTION
void ScBkFootStem(ScBkStem &q) {
  if (q.turned || !(q.ds > 0.0)) {return;}
  q.tf = fmin(fmax(q.len/q.ds, 0.0), 1.0);
  q.h2 = static_cast<int>(floor(fabs(q.s2)*q.tf + 0.5))*((q.s2 < 0.0) ? -1 : 1);
  q.h3 = static_cast<int>(floor(fabs(q.s3)*q.tf + 0.5))*((q.s3 < 0.0) ? -1 : 1);
}

//! ray_book_exact: the crossings of a line with the cells' sides, exact.  The line P(t) =
//! e + t m (unit: the radius of its start, the centre of cell (th, ph); m = +-D n), t from
//! 0 to t1, crosses the theta cones and the phi half planes of the cells it lies in; the
//! march finds each next side by its own root (a cone: the quadratic's root on the cone's
//! own nappe; a half plane: the linear root on its side), so the moves need not keep the
//! sign of the whole shift (a line whose theta turns), and the end cell is where the line
//! ends.  t[c] in increasing order; bit c of ax: an x3 side (else x2), of up: toward the
//! higher index; o2, o3 the end cell's offset; n = -1: more than kBkX sides
constexpr int kBkX = 48;
struct ScBkCross {
  Real t[kBkX];
  uint64_t ax, up;
  int n, o2, o3;
};

KOKKOS_INLINE_FUNCTION
void ScBkCrossings(const Real th, const Real ph, const Real dx2, const Real dx3,
                   const Real mx, const Real my, const Real mz, const Real t1,
                   ScBkCross &X) {
  const Real st = sin(th), ct = cos(th), sp = sin(ph), cp = cos(ph);
  const Real ex = st*cp, ey = st*sp, ez = ct;
  const Real em = ex*mx + ey*my + ez*mz, D2 = mx*mx + my*my + mz*mz;
  X.ax = X.up = 0;
  X.n = 0;
  int o2 = 0, o3 = 0, nx = -1;   // nx: the side just crossed (0, 1 theta lo | hi; 2, 3 phi)
  Real t = 0.0;
  while (true) {
    Real tb = t1;
    int w = -1;
    for (int f = 0; f < 4; ++f) {
      if (f == nx) {continue;}
      if (f < 2) {   // the cone theta_f: (P_z)^2 = c^2 |P|^2, P_z c > 0
        const Real c = cos(th + (o2 + ((f == 1) ? 0.5 : -0.5))*dx2);
        const Real A = mz*mz - c*c*D2, B = ez*mz - c*c*em, C = ez*ez - c*c;
        // (B^2 - A C = c^2 G, with no cancellation of the large terms)
        const Real G = mz*mz + ez*ez*D2 - 2.0*ez*mz*em - c*c*(D2 - em*em);
        if (!(G >= 0.0)) {continue;}
        const Real q = -(B + copysign(fabs(c)*sqrt(G), B));
        Real r[2];
        r[0] = (A != 0.0) ? q/A : -1.0;
        r[1] = (q != 0.0) ? C/q : -1.0;
        for (int e = 0; e < 2; ++e) {
          const Real u = r[e];
          if (!(u > t && u < tb)) {continue;}
          if (!((ez + u*mz)*c > 0.0) && fabs(c) > 1.0e-12) {continue;}
          tb = u, w = f;
        }
      } else {   // the half plane phi_f: -sin P_x + cos P_y = 0, cos P_x + sin P_y > 0
        const Real pf = ph + (o3 + ((f == 3) ? 0.5 : -0.5))*dx3;
        const Real sf = sin(pf), cf = cos(pf);
        const Real h1 = -sf*mx + cf*my;
        if (h1 == 0.0) {continue;}
        const Real u = -(-sf*ex + cf*ey)/h1;
        if (!(u > t && u < tb)) {continue;}
        if (!(cf*(ex + u*mx) + sf*(ey + u*my) > 0.0)) {continue;}
        tb = u, w = f;
      }
    }
    if (w < 0) {break;}
    if (X.n == kBkX) {X.n = -1; break;}
    const int c = X.n++;
    X.t[c] = tb;
    const bool hi = (w & 1);
    if (w >= 2) {X.ax |= (static_cast<uint64_t>(1) << c); o3 += hi ? 1 : -1;} else {
      o2 += hi ? 1 : -1;
    }
    if (hi) {X.up |= (static_cast<uint64_t>(1) << c);}
    nx = w ^ 1;   // (the same side, the new cell's other one)
    t = tb;
  }
  X.o2 = o2, X.o3 = o3;
}

//! ray_book_exact: the light w crosses side c of X (toward lower t) out of cell (kk, jj)
template <class A>
KOKKOS_INLINE_FUNCTION
void ScBkXMove(const A &ad, const ScBkCross &X, const int c, const int b0, const int c2,
               int &kk, int &jj, const Real w, const bool book) {
  const int g = ((X.up >> c) & 1) ? -1 : 1;
  if ((X.ax >> c) & 1) {
    if (book) {ad(b0 + kk*c2 + jj, BKS_X3 + (g > 0), w);}
    kk += g;
  } else {
    if (book) {ad(b0 + kk*c2 + jj, BKS_X2 + (g > 0), w);}
    jj += g;
  }
}

//! ray_book_exact, a reader's line (ScBkCrossings from its centre, m = -D n, t1 = 1; the
//! face at tf): up, the part in the upwind shell iu from the foot to the face (as
//! ScBkWalkUp: g0u, b0u, rr, dru, vdu, cbu; returns the face's cell kf, jf); stem, the
//! reader's stem from the face to its centre (as ScBkWalk back: g0, b0, dr, vd, cb).
//! Light a, its factor tr over the stem
template <class AD, class AU>
KOKKOS_INLINE_FUNCTION
void ScBkLine(const AD &add, const AU &addu, const ScBkGas &gas, const ScBkCross &X,
              const Real tf, const bool up, const bool stem, const int c2, const int k,
              const int j, const int d, const ScBkStem &q, const int g0u, const int b0u,
              const int faceu, const Real apu, const Real rr, const Real dru,
              const ScBkVd &vdu, const int cbu, const int g0, const int b0, const int face,
              const Real ap, const Real dr, const ScBkVd &vd, const int cb, Real &a,
              Real &tr, int &kf, int &jf, const Real *ded = nullptr, const int nd = 0) {
  int nf = 0;   // (the sides before the face)
  while (nf < X.n && X.t[nf] < tf) {++nf;}
  int kk = k + X.o3, jj = j + X.o2;
  Real tc = 1.0;
  const Real L = q.ds*rr;
  for (int c = X.n - 1; c >= nf - 1; --c) {   // (c = nf - 1: the piece to the face)
    const Real tn = (c >= nf) ? X.t[c] : tf;
    const Real len = (tc - tn)*L;
    if (up && len > 0.0) {
      Real chi, s, sf, me, ex, w0;
      gas(g0u + kk*c2 + jj, d, faceu, chi, s, sf);
      const Real sa = s + (sf - s)*(1.0 - tc)/(1.0 - tf);
      const Real sb = s + (sf - s)*(1.0 - tn)/(1.0 - tf);
      ScBkCell(chi*len, sa, sb, a, me, ex, w0);
      const Real sm = 0.5*(sa + sb);
      addu(b0u + kk*c2 + jj, BKS_J, apu*(len/dru)*(me + sm + w0*(s - sm))*
           vdu(d, cbu + kk*c2 + jj));
    }
    tc = tn;
    if (c >= nf) {
      const int u = X.n - 1 - c;
      if (up && ded != nullptr && u < nd) {
        // (ray_book_net: the side books the line's light less what the shares' ways took
        // back across it, the other way out of the other cell when that is more)
        const int g = ((X.up >> c) & 1) ? -1 : 1;
        const bool x3 = (X.ax >> c) & 1;
        const Real w = apu*a - ded[u];
        const int kn = kk + (x3 ? g : 0), jn = jj + (x3 ? 0 : g);
        if (w >= 0.0) {
          addu(b0u + kk*c2 + jj, (x3 ? BKS_X3 : BKS_X2) + (g > 0), w);
        } else {
          addu(b0u + kn*c2 + jn, (x3 ? BKS_X3 : BKS_X2) + (g < 0), -w);
        }
        kk = kn, jj = jn;
      } else {
        ScBkXMove(addu, X, c, b0u, c2, kk, jj, apu*a, up);
      }
    }
  }
  kf = kk, jf = jj;
  tr = 1.0;
  if (!stem) {return;}
  for (int c = nf - 1; c >= -1; --c) {   // (c = -1: the piece at the centre)
    const Real tn = (c >= 0) ? X.t[c] : 0.0;
    const Real f1 = tc/tf, f0 = tn/tf;
    Real chi, s, sf, me, ex, w0;
    gas(g0 + kk*c2 + jj, d, face, chi, s, sf);
    const Real sa = s + (sf - s)*q.top*f1, sb = s + (sf - s)*q.top*f0;
    const Real len = (f1 - f0)*q.len;
    ScBkCell(chi*len, sa, sb, a, me, ex, w0);
    tr *= ex;
    const Real sm = 0.5*(sa + sb);
    add(b0 + kk*c2 + jj, BKS_J, ap*(len/dr)*(me + sm + w0*(s - sm))*vd(d, cb + kk*c2 + jj));
    tc = tn;
    if (c >= 0) {ScBkXMove(add, X, c, b0, c2, kk, jj, ap*a, true);}
  }
}

//! ray_book_exact in the set's coverage (ScBkBegin): a reader's stem q (sg -1, not turned)
//! by its exact crossings; up: its upwind part, booked in the shell of plane g0u, else its
//! own stem (plane g0).  false: not done (the key off, or more than kBkX sides)
template <class AD>
KOKKOS_INLINE_FUNCTION
bool ScBkExLine(const bool on, const ScBkGeo &geo, const Real th, const Real ph,
                const int d, const ScBkStem &q, const AD &add, const ScBkGas &gas,
                const bool up, const int c2, const int k, const int j, const int g0u,
                const int faceu, const Real apu, const Real rr, const Real dru,
                const int g0, const int face, const Real ap, const Real dr, Real &a) {
  if (!on || q.turned || !(q.ds > 0.0)) {return false;}
  ScBkCross X;
  ScBkCrossings(th, ph, geo.lg.dx2, geo.lg.dx3, -q.ds*geo.dir(d,0), -q.ds*geo.dir(d,1),
                -q.ds*geo.dir(d,2), 1.0, X);
  if (X.n < 0) {return false;}
  const Real tf = fmin(fmax(q.len/q.ds, 0.0), 1.0);
  Real tr;
  int kf, jf;
  ScBkLine(add, add, gas, X, tf, up, !up, c2, k, j, d, q, g0u, g0u, faceu, apu, rr, dru,
           ScBkVd(), 0, g0, g0, face, ap, dr, ScBkVd(), 0, a, tr, kf, jf);
  return true;
}

//! ray_book_foot: the upwind half of a reader's line, from its foot on the upwind shell's
//! centre sphere to the face it crosses into the reader's shell, through the upwind
//! shell's cells (g0, b0: their gas and books; c2 its row).  q: the reader's stem (sg -1,
//! shell of radius r); its line goes from the reader's centre (t = 0) through the face
//! (t = len/ds) to the foot (t = 1), sideways by (s2, s3) cells, linearly in t; it crosses
//! the cells' sides at t = (e + 1/2)/|s|, e = |h| .. round|s| - 1 (the reader's stem
//! takes the first |h|).  Each cell its own piece of the line, S linear across x1 from
//! the centre sphere to the face (face: 2 low, 3 high).  a: the light at the foot, then at
//! the face.  ap: the ray's weight in the upwind shell's books, rr = r/r_u, dru its width
//! over r_u.  kf, jf: the foot's cell, where the donors' shares arrive
template <class AD>
KOKKOS_INLINE_FUNCTION
void ScBkWalkUp(const AD &add, const ScBkGas &gas, const int g0, const int b0, const int c2,
                const int k, const int j, const int d, const ScBkStem &q, const int face,
                const Real ap, const Real rr, const Real dru, Real &a, int &kf, int &jf,
                const ScBkVd &vd = ScBkVd(), const int cb = 0) {
  const Real t2 = fabs(q.s2), t3 = fabs(q.s3);
  const int g2 = (q.s2 < 0.0) ? -1 : 1, g3 = (q.s3 < 0.0) ? -1 : 1;
  const int n2 = static_cast<int>(floor(t2 + 0.5)), n3 = static_cast<int>(floor(t3 + 0.5));
  const int l2 = abs(q.h2), l3 = abs(q.h3);
  const Real tf = fmin(fmax(q.len/q.ds, 0.0), 1.0), L = q.ds*rr;
  // from the foot back toward the face: the crossings in order of decreasing t
  int e2 = n2 - 1, e3 = n3 - 1;
  int kk = k + g3*n3, jj = j + g2*n2;
  kf = kk, jf = jj;
  Real t = 1.0;
  while (true) {
    const Real c2t = (e2 >= l2 && t2 > 0.0) ? fmax((e2 + 0.5)/t2, tf) : -1.0;
    const Real c3t = (e3 >= l3 && t3 > 0.0) ? fmax((e3 + 0.5)/t3, tf) : -1.0;
    const bool x3 = (c3t > c2t);
    const Real tn = fmax(fmax(c2t, c3t), tf);
    const Real len = (t - tn)*L;
    if (len > 0.0) {
      Real chi, s, sf, me, ex, w0;
      gas(g0 + kk*c2 + jj, d, face, chi, s, sf);
      const Real sa = s + (sf - s)*(1.0 - t)/(1.0 - tf);
      const Real sb = s + (sf - s)*(1.0 - tn)/(1.0 - tf);
      ScBkCell(chi*len, sa, sb, a, me, ex, w0);
      const Real sm = 0.5*(sa + sb);
      add(b0 + kk*c2 + jj, BKS_J, ap*(len/dru)*(me + sm + w0*(s - sm))*vd(d, cb + kk*c2 + jj));
    }
    t = tn;
    if (!(c2t > -0.5) && !(c3t > -0.5)) {break;}
    if (x3) {
      add(b0 + kk*c2 + jj, BKS_X3 + (g3 < 0), ap*a);
      kk -= g3;
      --e3;
    } else {
      add(b0 + kk*c2 + jj, BKS_X2 + (g2 < 0), ap*a);
      jj -= g2;
      --e2;
    }
  }
}

//! the spherical sweep's books (made and kept by sc_book_sph.cpp)
//! a band cell's number in a block's books and gas (kk, jj: band indices): kk c2 + jj,
//! or (ray_book_local_kf) jj c3 + kk, phi fastest
struct ScBkIx {
  int c2 = 1, c3 = 1;
  bool pk = false;
  KOKKOS_INLINE_FUNCTION int operator()(const int kk, const int jj) const {
    return pk ? (jj*c3 + kk) : (kk*c2 + jj);
  }
  KOKKOS_INLINE_FUNCTION void KJ(const int c, int &kk, int &jj) const {
    if (pk) {
      jj = c/c3;
      kk = c % c3;
    } else {
      kk = c/c2;
      jj = c % c2;
    }
  }
};

struct ScBkSph;
ScBkIx ScBkIxOf(const ScBkSph &B, const int c2, const int c3);

struct ScBkSph {
  double alpha = -9.0;        // the set and cut of the volume factors
  ScBkIx ix;                  // (the band cells' numbering, ScBkLocBegin)
  int cut = -1;
  ScBkAdd add;
  DvceArray2D<Real> gas;      // (two shells x band cells, 0..7)
  DvceArray1D<Real> ip, tr;   // (ray's code) the light at the end of its stem, its factor
  DvceArray1D<int> hs;        // its moves, packed
  DvceArray1D<int> hq;        // (donor of the table) the same
  Kokkos::View<ScBkDon*, DevMemSpace> dr[2];   // (pass, donor) ray_book_geo 1
  DvceArray1D<int> dg[2];     // (pass, donor) its global cell, packed (ScBkPack)
  DvceArray1D<int> wx[2];     // (pass, donor) its place among those beyond a wall | -1
  DvceArray2D<int> wh;        // (place, t) the moves of the wall map's directions
  DvceArray2D<Real> wp;       // their shares of its light
  DvceArray3D<Real> vf;       // (shell kind, block, band cell) volume factor
  DvceArray1D<int> vk;        // (shell) its kind
  ScBkVd vd;                  // the ends' coverage by direction (ray_book_vd)
  DvceArray2D<Real> cov;      // (kind x direction, block x band cell) v_d (ray_book_jc 2)
  DvceArray1D<int> ved;       // (shell) 1: J by direction already (vd)
  // balanced shares at the turning walls (ray_book_wall 1): per kind of shell x pass, the
  // readers' factors (sr: shell list code) and the donors' (sv: band cell x direction)
  bool bal = false;
  DvceArray2D<Real> sr, sv;
  std::vector<int> kq;        // (shell) its kind
  std::vector<int> ve;        // (shell) its place in vd | -1
  std::vector<int> vkh;       // the same on the host
  // the donors' stems (sg 1) of every kind of shell, made with its first shell's radii:
  // (kind x block x band cell x direction) the moves packed (ScBkPack) + bit 29 inward
  // (ScInward of n . r_hat) + bit 30 turned; s2, s3, len, ds, top.  Empty: geo() each time
  DvceArray1D<int> sth;
  DvceArray2D<Real> stv;
  int nt = 1;
  // several ranks: the band cells whose owner is elsewhere (li: their place | -1; addresses
  // of all blocks x band cells, by the partners pr with offsets so, ro)
  DvceArray1D<int> li, ls, lr;
  std::vector<int> pr, so, ro;
  std::vector<int> sd, rd;     // (partner, depth): how many of its list lie within it
  DvceArray1D<int> rov;
  DvceArray1D<int64_t> sb, rb;
  // walls that turn the directions: (block x cell, shell) the light that the cell's rays
  // gave less what was taken; (block x band cell) the factor of what they give outward
  // through such a wall, so that a cell's light is taken whole (ScBkWall)
  bool wall = false;
  DvceArray2D<int64_t> ac;
  DvceArray1D<Real> fw;
  DvceArray1D<Real> sf, rf;
  Kokkos::View<int, DevMemSpace> bad;
  // ScBkFoot: (pass, donor) the code of the owner's ray whose stem's end it takes as it is
  // (on this rank, not turned, not beyond a wall that turns the directions) | -1; the
  // other donors (walked again), how many
  DvceArray1D<int> ft[2], fc[2];
  int fn[2] = {0, 0};
  // ScBkGive: (pass, block x cell) the first place of the cell's rays in vgd_shl, + 1 end
  DvceArray1D<int> lo[2];
  // ray_book_order: (pass) its list in the kernels' order (ScBkPrep), else the list itself
  DvceArray1D<int> pl[2], plk;
  // ray_book_order -1: (kind x 2 + pass) the list by the work of each ray (Give: its stem's
  // cells, turned; Read: its stem's cells, its overlap entries, turned), then direction,
  // then cell; made once per set of directions (oal: the set's angle)
  std::vector<DvceArray1D<int>> og, orl;
  Real oal = -9.0;
  int ons[2] = {-1, -1};
  // ray_book_hybrid: books in shells >= ib (today's sweep below); ib = is + cut: all
  int ib = 0;
  DvceArray1D<Real> tmin;      // (shell) the least chi dr over its cells
  // the turned donors of the outward pass on this rank: (ray's code) their place | -1;
  // (shell, place) the inward light at the stem's end, its factor, its moves (ScBkGive)
  DvceArray1D<int> rv;
  DvceArray2D<Real> tsi, tst;
  DvceArray2D<int> tsh;
  int tsn = 0;
  // a fold whose messages wait (ScBkFoldPost | End), a close (ScBkClose | End)
  ScCsEv ev;
  bool fp = false, cp = false, cinw = false;
  int fs = 0, fv0 = 0, fv1 = 0, fdep = 0, ci = 0;
  DvceArray1D<int> lmd;        // (depth, partner) ScBkFoldEnd's limits
  double tmpi = 0.0;          // the books' messages, s (rank 0's wait included)
  int nsw = 0;   // books beyond the lists (must stay 0)
};

//! the books' numbering at band widths c2, c3 (ray_book_local_kf: B.ix.pk)
inline ScBkIx ScBkIxOf(const ScBkSph &B, const int c2, const int c3) {
  ScBkIx x;
  x.c2 = c2;
  x.c3 = c3;
  x.pk = B.ix.pk;
  return x;
}

//! a stem of the table (ScBkSph::sth, stv)
template <class H, class V>
KOKKOS_INLINE_FUNCTION
ScBkStem ScBkTab(const H &sth, const V &stv, const int e, bool &inward) {
  const int x = sth(e), h = x & ((1 << 28) - 1);
  ScBkStem q;
  q.h2 = (h & 16383) - 8192;
  q.h3 = (h >> 14) - 8192;
  q.s2 = stv(e,0), q.s3 = stv(e,1), q.len = stv(e,2), q.ds = stv(e,3), q.top = stv(e,4);
  q.turned = (x >> 30) & 1;
  q.last = false;   // (the table: the donors of shells that have readers)
  inward = (x >> 29) & 1;
  return q;
}

KOKKOS_INLINE_FUNCTION int ScBkPack(const int h2, const int h3) {
  return (h2 + 8192) + ((h3 + 8192) << 14);
}
KOKKOS_INLINE_FUNCTION int ScBkH2(const int p) {return (p & 16383) - 8192;}
KOKKOS_INLINE_FUNCTION int ScBkH3(const int p) {return (p >> 14) - 8192;}

}  // namespace radvet

#endif  // RAD_VET_CLOSURE_RAYS_SC_BOOK_SPH_HPP_
