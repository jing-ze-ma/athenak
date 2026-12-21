#ifndef RAD_VET_CLOSURE_RAYS_SC_FVC_REMAP_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_FVC_REMAP_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_fvc_remap.hpp
//! \brief the exact-crossing walk's face-frame remap (ray_fvc, design note
//! l3_1220/o2/DESIGN_walk.md v2 section B) for local-frame directions (sp, cs).
//!
//! Every cell carries the 126 ScLocSet directions in its own frame (rows e_r, e_1, e_2,
//! sc_loc_frame.hpp).  A lateral face carries its values in the FACE frame E_f.  The
//! upwind cell remaps its exit values into E_f (M_out), the reader remaps them into its
//! own frame (M_in).  r faces (both frames equal) and Cartesian cells need no remap.
//!
//! Face frame.  A = E_t E_s^T is the local rotation from the low cell s to the high cell
//! t (l_t = A l_s).  Its twist about e_r is split off to the nearest multiple of a
//! quarter turn, Z = Rz(k pi/2) (k = 0 inside a panel and on sp; cs seams have k = 1, 2),
//! and the rest A' = Z^T A is halved: H = A'^(1/2) (axis-angle).  E_f = H E_s, so
//! s -> f is H and f -> t is Z H.  sp theta faces: H = the turn by (theta_t - theta_s)/2
//! about e_phi; sp phi faces: dphi/2 about z seen in the local frame; inside a cs panel
//! the geodesic midpoint of the two frames.  A quarter-turn twist is an exact
//! permutation on the rings of 4, 8, 12 directions; on the rings of 6 and 10 it costs one
//! interpolation (the code's cs frames turn by a quarter at some seams, as today's local
//! path already reads them).
//!
//! The matrices.  For a source frame and a target frame with l_tgt = R l_src and the
//! face's unit normal nu (pointing along the light's crossing, from upwind to reader):
//!  - rows: target directions d' with mu_t = nu.l_d' > 0 (in the target frame), columns:
//!    source directions d with mu_s > 0 (in the source frame);
//!  - weights: positive bilinear interpolation at the target direction seen in the
//!    source frame, linear in alpha between the two bracketing GLL rings and linear in
//!    psi between the two bracketing nodes of each ring (<= 4 neighbours; 1 node at a
//!    pole ring);
//!  - truncation (octant mode, the kernel's ordering, owner #3): a source must have the
//!    target's octant (FvcOctant), bit k = (cleaned l_k < 0) of the local components in its own frame, and
//!    must be in the source's sense set; dropped neighbours' weight goes to the kept ones;
//!    a row left empty takes its nearest admissible source;
//!  - flipped directions: a source column no row reads (it changes sense or octant
//!    under the turn, grazing |mu| < the turn) gives its flux to its nearest admissible
//!    target (same octant, same sense);
//!  - balance (Sinkhorn on the fixed pattern): rows to a common kappa, columns to the
//!    exact face energy flux w_d mu_s,d; the LAST step is the column step, so
//!    sum_d' w_d' mu_t,d' (M I)_d' = sum_d w_d mu_s,d I_d to round-off for any I.  kappa
//!    = (source flux total)/(target flux total) is the quadrature's own ratio for the
//!    turned hemisphere (1 + O(1e-3)): a uniform field maps to the uniform field kappa.
//! Per face four matrices, table s/t = the low/high cell (cs seams: the canonical side):
//!   0: s -> face, 1: face -> t (light going s -> t, nu = the s cell's outward normal),
//!   2: t -> face, 3: face -> s (light going t -> s, nu reversed).
//! A cell that is the table's s: out 0, in 3; the table's t: out 2, in 1 (FvcRemapMatOut /
//! FvcRemapMatIn).
//!
//! Bitwise across layouts: the tables are built on the host from GLOBAL analytic geometry
//! only (sp: global theta faces / centres and dphi; cs: np), identical on every rank, and
//! applied as a gather in a fixed entry order (FvcRemapRow), no atomics.  sp tables are
//! phi- and r-invariant (one per theta row); cs interior tables are the same on all six
//! panels (right-handed panel frames, rotation-equivalent), seam tables per physical face.
//!
//! Also: FvcSpCellLocalRow, the k-invariant local sp cell (identical bits for every phi
//! index k, so FvcCellPairs is computed once per (i, j, direction) and reused across a
//! tile's k range), and FvcPairPacked (a compact pair record for storing them).
//!
//! Host unit test: tests/vet_clean/unit/fvc_remap.cpp.

#include <math.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#include "athena.hpp"
#include "coordinates/cubed_sphere.hpp"
#include "rad_vet/closure/rays/sc_fvc_geo.hpp"
#include "rad_vet/closure/rays/sc_loc_frame.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
// device side

//! the packed tables (pointers into device or host copies of FvcRemapHost's vectors)
struct FvcRemapTab {
  const int *off = nullptr;             // [(tab*4 + mat)*127 + d], entry ranges per row
  const unsigned char *src = nullptr;   // source direction of each entry
  const Real *wt = nullptr;             // weight of each entry
  const unsigned char *oct = nullptr;   // [(tab*4 + mat)*126 + d]: target d's octant,
                                        // 255: d not a row (other sense)
  const int *xoff = nullptr;            // cross-octant entries (same layout as off):
  const unsigned char *xsrc = nullptr;  // grazing sources whose turned direction lies in
  const Real *xwt = nullptr;            // another octant (kernel: lagged, or dropped)
};

//! the remapped value of target direction d of table tab, matrix mat; fv(d_src) gives
//! the source value.  Rows not in the matrix's sense set return 0.
template <class F>
KOKKOS_INLINE_FUNCTION
Real FvcRemapRow(const FvcRemapTab &t, const int tab, const int mat, const int d,
                 const F &fv) {
  const int b = (tab*4 + mat)*127 + d;
  Real v = 0.0;
  for (int e = t.off[b]; e < t.off[b + 1]; ++e) {v += t.wt[e]*fv(t.src[e]);}
  return v;
}

//! the cross-octant part of the same row (its sources lie in other octants: the kernel
//! applies it from the previous pass's values, or drops it; FvcRemapMat::xflux)
template <class F>
KOKKOS_INLINE_FUNCTION
Real FvcRemapRowX(const FvcRemapTab &t, const int tab, const int mat, const int d,
                  const F &fv) {
  const int b = (tab*4 + mat)*127 + d;
  Real v = 0.0;
  for (int e = t.xoff[b]; e < t.xoff[b + 1]; ++e) {v += t.xwt[e]*fv(t.xsrc[e]);}
  return v;
}

//! which matrix a cell uses on a face: is_s = the cell is the table's s (low) cell
KOKKOS_INLINE_FUNCTION int FvcRemapMatOut(const bool is_s) {return is_s ? 0 : 2;}
KOKKOS_INLINE_FUNCTION int FvcRemapMatIn(const bool is_s) {return is_s ? 3 : 1;}

//! a direction's octant: bit k = (l_k < 0) of its FvcCleanDir'd local components (the
//! one round-off rule of every geometry, sc_fvc_geo.hpp: a component below 1e-12 of the
//! largest is 0).  Components that are 0 in exact arithmetic (the radial poles' l1, l2;
//! the psi = 90 / 270 deg nodes of the 6- and 10-rings: l1 = s cos psi = +-1e-16) count
//! as +, not by their round-off sign.  The kernel must order by this same function.
KOKKOS_INLINE_FUNCTION
int FvcOctant(const Real l0, const Real l1, const Real l2) {
  const Real nv[3] = {l0, l1, l2};
  Real nc[3];
  FvcCleanDir(nv, nc);
  return ((nc[0] < 0.0) ? 1 : 0) | ((nc[1] < 0.0) ? 2 : 0) | ((nc[2] < 0.0) ? 4 : 0);
}

//! table index of a lateral face (index helpers; the host layout of FvcRemapBuildSp /
//! FvcRemapBuildCs):
//!  sp: theta face between global rows j - 1 and j (j = 1 .. nx2 - 1): tab = j - 1 (the
//!      pole faces have no area and no table); phi face between k and k + 1 in row j
//!      (any k, incl. the periodic one): tab = (nx2 - 1) + j.  s = the low-index cell.
KOKKOS_INLINE_FUNCTION int FvcRemapSpTheta(const int j) {return j - 1;}
KOKKOS_INLINE_FUNCTION int FvcRemapSpPhi(const int nx2, const int j) {return nx2 - 1 + j;}
//!  cs: interior x2 face s between panel cells (s - 1, k) and (s, k), s = 1 .. np - 1:
//!      tab = (s - 1) np + k; interior x3 face s between (j, s - 1) and (j, s):
//!      tab = (np - 1) np + (s - 1) np + j; s = the low-index cell; any panel.
//!      Seam faces (a panel-edge cell's off-panel lateral face f, 2..5): seam[] from
//!      FvcRemapBuildCs, entry ((p*4 + f - 2)*np + along) (along = k for f 2, 3; j for
//!      f 4, 5) = tab*2 + (1 if the cell is the table's s).
KOKKOS_INLINE_FUNCTION
int FvcRemapCsX2(const int np, const int s, const int k) {return (s - 1)*np + k;}
KOKKOS_INLINE_FUNCTION
int FvcRemapCsX3(const int np, const int s, const int j) {
  return (np - 1)*np + (s - 1)*np + j;
}
KOKKOS_INLINE_FUNCTION
void FvcRemapCsSeam(const int *seam, const int np, const int p, const int f,
                    const int along, int &tab, bool &is_s) {
  const int v = seam[(p*4 + f - 2)*np + along];
  tab = v >> 1;
  is_s = (v & 1) != 0;
}

//----------------------------------------------------------------------------------------
//! the sp cell in its local frame, independent of the phi index k: the cell r1..r2,
//! t1..t2 with phi in [-dp/2, dp/2] and the frame at (tc, 0) (tc = the code's frame
//! theta, x2v).  A cell at any phi_k with its frame at (tc, phi_k) is this one turned by
//! phi_k about z, so its local vector areas are these (to round-off); using this one for
//! every k makes FvcCellPairs(cl, nl) identical in bits along the row, so it is computed
//! once per (i, j, direction) and reused across the tile's k range.
KOKKOS_INLINE_FUNCTION
void FvcSpCellLocalRow(const Real r1, const Real r2, const Real t1, const Real t2,
                       const Real tc, const Real dp, FvcCell &cl) {
  FvcCell c;
  FvcCellSp(r1, r2, t1, t2, -0.5*dp, 0.5*dp, c);
  const Real st = sin(tc), ct = cos(tc);
  const Real e[3][3] = {{st, 0.0, ct}, {ct, 0.0, -st}, {0.0, 1.0, 0.0}};
  FvcCellLocal(c, e, cl);
}

//! a compact (entry, exit) pair for storing pairs per (i, j, direction): 6 Real + 1 int
//! (56 B vs FvcPair's 80 B): g, f packed; the entry centroid's two in-plane coordinates
//! (on face g, axes (g/2+1)%3, (g/2+2)%3) and the exit centroid's (on f); V = a l
struct FvcPairPacked {
  Real a, l, xi1, xi2, xe1, xe2;
  int gf;
};
KOKKOS_INLINE_FUNCTION
void FvcPairPack(const FvcPair &p, FvcPairPacked &q) {
  const int gi = p.g/2, fi = p.f/2;
  q.a = p.a;
  q.l = p.l;
  q.xi1 = p.xi[(gi + 1) % 3];
  q.xi2 = p.xi[(gi + 2) % 3];
  q.xe1 = p.xe[(fi + 1) % 3];
  q.xe2 = p.xe[(fi + 2) % 3];
  q.gf = p.g | (p.f << 3);
}
KOKKOS_INLINE_FUNCTION
void FvcPairUnpack(const FvcPairPacked &q, FvcPair &p) {
  p.g = q.gf & 7;
  p.f = q.gf >> 3;
  p.a = q.a;
  p.l = q.l;
  p.V = q.a*q.l;
  const int gi = p.g/2, fi = p.f/2;
  p.xi[gi] = (p.g & 1) ? 0.5 : -0.5;
  p.xi[(gi + 1) % 3] = q.xi1;
  p.xi[(gi + 2) % 3] = q.xi2;
  p.xe[fi] = (p.f & 1) ? 0.5 : -0.5;
  p.xe[(fi + 1) % 3] = q.xe1;
  p.xe[(fi + 2) % 3] = q.xe2;
}

//----------------------------------------------------------------------------------------
// host side: direction set, frames, builders

//! the 126 local directions (= RadiationVet::ScLocSet: same GLL nodes and order), their
//! weights (sum 1) and ring structure
struct FvcDirs {
  enum : int {kN = 126, kR = 16, kIn = 8};
  double l[kN][3], w[kN];
  int off[kR + 1], nr[kR];
  double al[kR];
};

inline void FvcGll(const int np, std::vector<double> &x, std::vector<double> &w) {
  // (a copy of sc_loc_sweep.cpp's ScGll, same bits)
  const int nd = np - 1;
  auto leg = [&](const double t, double &p, double &dp) {
    double p0 = 1.0, p1 = t;
    for (int k = 2; k <= nd; ++k) {
      const double p2 = ((2.0*k - 1.0)*t*p1 - (k - 1.0)*p0)/k;
      p0 = p1;
      p1 = p2;
    }
    p = p1;
    dp = nd*(t*p1 - p0)/(t*t - 1.0);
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
  for (int q = 1; q < nd; ++q) {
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
  for (int q = 0; q < np/2; ++q) {
    const double a = 0.5*(w[q] + w[nd - q]);
    w[q] = w[nd - q] = a;
  }
}

inline void FvcLocDirs(FvcDirs &D) {
  static const int cnt[8] = {1, 4, 6, 8, 10, 10, 12, 12};
  std::vector<double> x, w;
  FvcGll(FvcDirs::kR, x, w);
  int o = 0;
  for (int r = 0; r < FvcDirs::kR; ++r) {
    const int h = (r < FvcDirs::kIn) ? r : (FvcDirs::kR - 1 - r);
    const double mu = (r < FvcDirs::kIn) ? x[FvcDirs::kR - 1 - h] : -x[FvcDirs::kR - 1 - h];
    const double wr = w[FvcDirs::kR - 1 - h];
    const int nn = cnt[h];
    const double s = (h == 0) ? 0.0 : std::sqrt(std::max(1.0 - mu*mu, 0.0));
    D.off[r] = o;
    D.nr[r] = nn;
    D.al[r] = std::acos(std::min(std::max(mu, -1.0), 1.0));
    for (int k = 0; k < nn; ++k) {
      const double p = (k + 0.5)*2.0*M_PI/nn;
      D.l[o][0] = mu;
      D.l[o][1] = s*std::cos(p);
      D.l[o][2] = s*std::sin(p);
      D.w[o] = 0.5*wr/nn;
      ++o;
    }
  }
  D.off[FvcDirs::kR] = o;
  D.al[0] = 0.0;
  D.al[FvcDirs::kR - 1] = M_PI;
}

// small 3x3 helpers (rows)
inline void FvcMul(const double a[3][3], const double b[3][3], double c[3][3]) {
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      c[i][j] = a[i][0]*b[0][j] + a[i][1]*b[1][j] + a[i][2]*b[2][j];
    }
  }
}
inline void FvcMulT(const double a[3][3], const double b[3][3], double c[3][3]) {  // a b^T
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      c[i][j] = a[i][0]*b[j][0] + a[i][1]*b[j][1] + a[i][2]*b[j][2];
    }
  }
}
inline void FvcTr(const double a[3][3], double t[3][3]) {
  for (int i = 0; i < 3; ++i) {for (int j = 0; j < 3; ++j) {t[i][j] = a[j][i];}}
}
inline void FvcApply(const double a[3][3], const double x[3], double y[3]) {
  for (int i = 0; i < 3; ++i) {y[i] = a[i][0]*x[0] + a[i][1]*x[1] + a[i][2]*x[2];}
}
//! rotation by angle th about the unit axis u (Rodrigues)
inline void FvcRotAxis(const double u[3], const double th, double R[3][3]) {
  const double c = std::cos(th), s = std::sin(th), C = 1.0 - c;
  R[0][0] = c + u[0]*u[0]*C;
  R[0][1] = u[0]*u[1]*C - u[2]*s;
  R[0][2] = u[0]*u[2]*C + u[1]*s;
  R[1][0] = u[1]*u[0]*C + u[2]*s;
  R[1][1] = c + u[1]*u[1]*C;
  R[1][2] = u[1]*u[2]*C - u[0]*s;
  R[2][0] = u[2]*u[0]*C - u[1]*s;
  R[2][1] = u[2]*u[1]*C + u[0]*s;
  R[2][2] = c + u[2]*u[2]*C;
}
//! the half rotation of A (|angle| < pi - 1e-6 after the twist split)
inline void FvcHalfRot(const double A[3][3], double H[3][3]) {
  const double v[3] = {A[2][1] - A[1][2], A[0][2] - A[2][0], A[1][0] - A[0][1]};
  const double s2 = std::sqrt(v[0]*v[0] + v[1]*v[1] + v[2]*v[2]);   // 2 sin th
  const double c2 = A[0][0] + A[1][1] + A[2][2] - 1.0;                // 2 cos th
  const double th = std::atan2(s2, c2);
  if (s2 == 0.0) {
    for (int i = 0; i < 3; ++i) {for (int j = 0; j < 3; ++j) {H[i][j] = (i == j);}}
    return;
  }
  const double u[3] = {v[0]/s2, v[1]/s2, v[2]/s2};
  FvcRotAxis(u, 0.5*th, H);
}

//! the face's rotations from the two cells' frames (rows, Cartesian): s -> f is Hs,
//! f -> t is Ht (Ht Hs = A = E_t E_s^T)
inline void FvcFaceRots(const double Es[3][3], const double Et[3][3], double Hs[3][3],
                        double Ht[3][3]) {
  double A[3][3];
  FvcMulT(Et, Es, A);
  // twist about e_r, split off to the nearest quarter turn
  const double tw = std::atan2(A[2][1] - A[1][2], A[1][1] + A[2][2]);
  const int k = static_cast<int>(std::lround(tw/(0.5*M_PI)));
  const int km = ((k % 4) + 4) % 4;
  const double cz = (km == 0) ? 1.0 : ((km == 2) ? -1.0 : 0.0);
  const double sz = (km == 1) ? 1.0 : ((km == 3) ? -1.0 : 0.0);
  const double Z[3][3] = {{1.0, 0.0, 0.0}, {0.0, cz, -sz}, {0.0, sz, cz}};
  double Zt[3][3], Ap[3][3];
  FvcTr(Z, Zt);
  FvcMul(Zt, A, Ap);
  FvcHalfRot(Ap, Hs);
  FvcMul(Z, Hs, Ht);
}

//! one matrix in build form: main (in-pass) entries and cross-octant entries (xo)
struct FvcRemapMat {
  std::vector<int> off, xoff;      // 127 each
  std::vector<unsigned char> src, xsrc;
  std::vector<double> wt, xwt;
  unsigned char oct[FvcDirs::kN];  // 255: not a row
  double kmin = 1.0, kmax = 1.0;   // the row groups' (octants') kappa range
  double rowdev = 0.0;             // max |row sum - kappa_g|/kappa_g after the balance
  double lost = 0.0;               // source flux fraction no row could take (0 expected)
  double xflux = 0.0;              // source flux fraction carried by xo entries
  bool filled = false;             // built with the psi-neighbour filler (retry)
  double cs = 1.0, ct = 1.0;       // the source / target frame's half-range flux
                                   // factors (FvcHalfFlux): flux measure c w_d |mu_d|
  int nflip = 0, nxo = 0;          // columns given to their nearest target (xo: across
                                   // an octant plane)
};

constexpr double kFvcMuEps = 1.0e-12;   // |mu| below: parallel to the face, no flux
constexpr double kFvcWEps = 1.0e-13;    // stencil weights below: round-off, dropped

//! the bilinear (alpha ring, psi node) stencil of local direction x (unit)
inline int FvcStencil(const FvcDirs &D, const double x[3], int id[4], double wv[4]) {
  const double al = std::acos(std::min(std::max(x[0], -1.0), 1.0));
  const double ps = std::atan2(x[2], x[1]);
  int r = 0;
  while (r < FvcDirs::kR - 2 && D.al[r + 1] <= al) {++r;}
  double f = (al - D.al[r])/(D.al[r + 1] - D.al[r]);
  f = std::min(std::max(f, 0.0), 1.0);
  int n = 0;
  for (int q = r; q <= r + 1; ++q) {
    const double wq = (q == r) ? (1.0 - f) : f;
    if (wq <= kFvcWEps) {continue;}
    const int nn = D.nr[q], o = D.off[q];
    if (nn == 1) {id[n] = o; wv[n] = wq; ++n; continue;}
    double u = ps*(nn/(2.0*M_PI)) - 0.5;
    u -= nn*std::floor(u/nn);
    int k0 = static_cast<int>(std::floor(u));
    const double t = u - k0;
    k0 = (k0 >= nn) ? (k0 - nn) : k0;
    const int k1 = (k0 + 1 == nn) ? 0 : (k0 + 1);
    if (1.0 - t > kFvcWEps) {id[n] = o + k0; wv[n] = wq*(1.0 - t); ++n;}
    if (t > kFvcWEps) {id[n] = o + k1; wv[n] = wq*t; ++n;}
  }
  return n;
}

inline int FvcOctantH(const double l[3]) {return FvcOctant(l[0], l[1], l[2]);}

//! the discrete one-way flux of a uniform unit field through a surface of unit normal n
//! in a frame: sum_{n.l_d > 0} w_d n.l_d.  Exact (pi I / 4 pi) is 1/4 for every n; the
//! 126 rings give 1/4 x (0.993 .. 1.018), and it changes with the normal's tilt.  The
//! remap's flux measure is c w_d |mu_d| with c = q_face/q_cell per face side: the face
//! frame's value in BOTH frames, so a uniform field's flux is the same seen from either
//! side and the rows can sum to 1 while the columns keep the flux (c = 1 where the
//! cell's normal is the face frame's: r faces, Cartesian cells).  The kernel books with
//! the same c (FvcRemapHost::cq), so the booked flux is the measure the columns keep
static inline double FvcHalfFlux(const FvcDirs &D, const double n[3]) {
  double q = 0.0;
  for (int d = 0; d < FvcDirs::kN; ++d) {
    const double m = n[0]*D.l[d][0] + n[1]*D.l[d][1] + n[2]*D.l[d][2];
    if (m > kFvcMuEps) {q += D.w[d]*m;}
  }
  return q;
}

//! build one matrix: l_tgt = R l_src, nut = the face normal in the target frame (the
//! light's crossing sense); octant: truncate to same-octant sources.  Row groups: the
//! target's octant (octant mode) or one group; each group's rows balance to their own
//! kappa_g (in octant mode no in-pass entry crosses an octant, so each octant's flux is
//! kept by itself); a flipped column with no same-octant target goes to its nearest
//! target in another octant as an xo entry (applied by the kernel lagged, or dropped:
//! xflux says how much)
inline void FvcRemapBuildMatTry(const FvcDirs &D, const double R[3][3],
                                const double nut[3], const bool octant, FvcRemapMat &M,
                                const int xmode, const double fill, const double qref) {
  const int N = FvcDirs::kN;
  double Rt[3][3];
  FvcTr(R, Rt);
  double nus[3];
  FvcApply(Rt, nut, nus);
  // (the flux measure c w |mu| on each side, c = qref/q of that frame: FvcHalfFlux)
  M.cs = qref/FvcHalfFlux(D, nus);
  M.ct = qref/FvcHalfFlux(D, nut);
  std::vector<double> mt(N), ms(N);
  std::vector<int> ot(N), gr(N);
  std::vector<double> wt_(N), ws_(N);
  for (int d = 0; d < N; ++d) {
    mt[d] = nut[0]*D.l[d][0] + nut[1]*D.l[d][1] + nut[2]*D.l[d][2];
    ms[d] = nus[0]*D.l[d][0] + nus[1]*D.l[d][1] + nus[2]*D.l[d][2];
    wt_[d] = M.ct*D.w[d];   // (target / source measure weights)
    ws_[d] = M.cs*D.w[d];
    ot[d] = FvcOctantH(D.l[d]);
    gr[d] = octant ? ot[d] : 0;
  }
  auto isrc = [&](const int s) {return ms[s] > kFvcMuEps;};
  auto itgt = [&](const int d) {return mt[d] > kFvcMuEps;};
  auto adm = [&](const int s, const int dt) {   // source s admissible for target dt
    return isrc(s) && (!octant || ot[s] == ot[dt]);
  };
  // entries (col, w, xo), in row order then stencil order
  struct En {int s; double w; bool xo;};
  std::vector<std::vector<En>> rows(N);
  for (int d = 0; d < N; ++d) {
    if (!itgt(d)) {continue;}
    double x[3];
    FvcApply(Rt, D.l[d], x);
    int id[4];
    double wv[4];
    const int n = FvcStencil(D, x, id, wv);
    double sw = 0.0;
    for (int q = 0; q < n; ++q) {
      if (xmode == 1) {   // (all sources of the right sense; other octants as xo)
        if (isrc(id[q])) {rows[d].push_back({id[q], wv[q], !adm(id[q], d)}); sw += wv[q];}
      } else if (adm(id[q], d)) {
        rows[d].push_back({id[q], wv[q], false});
        sw += wv[q];
      }
    }
    if (fill > 0.0) {   // (retry: the kept nodes' psi neighbours, small prior weight)
      const int nk = static_cast<int>(rows[d].size());
      for (int q = 0; q < nk; ++q) {
        const int s0 = rows[d][q].s;
        int r = 0;
        while (D.off[r + 1] <= s0) {++r;}
        const int nn = D.nr[r], o = D.off[r];
        if (nn < 3) {continue;}
        for (int dk = -1; dk <= 1; dk += 2) {
          const int s1 = o + (s0 - o + dk + nn) % nn;
          if (!isrc(s1) || (xmode != 1 && !adm(s1, d))) {continue;}
          bool have = false;
          for (auto &e : rows[d]) {have = have || (e.s == s1);}
          if (have) {continue;}
          rows[d].push_back({s1, fill*rows[d][q].w, !adm(s1, d)});
          sw += fill*rows[d][q].w;
        }
      }
    }
    if (sw > 0.0) {for (auto &e : rows[d]) {e.w /= sw;}}
    // (xmode 0: a row whose stencil holds no admissible source stays empty: the
    // direction enters through this face only with what the flipped columns give it)
  }
  // xmode 1: a target row whose stencil holds no source of the right sense (grazing)
  // reads its nearest one, so every row can sum to 1 (a uniform field stays uniform)
  for (int d = 0; xmode == 1 && d < N; ++d) {
    if (!itgt(d) || !rows[d].empty()) {continue;}
    double x[3];
    FvcApply(Rt, D.l[d], x);
    int best = -1;
    double bd = -2.0;
    for (int s = 0; s < N; ++s) {
      if (!isrc(s)) {continue;}
      const double v = x[0]*D.l[s][0] + x[1]*D.l[s][1] + x[2]*D.l[s][2];
      if (v > bd) {bd = v; best = s;}
    }
    if (best >= 0) {rows[d].push_back({best, 1.0, !adm(best, d)});}
  }
  // columns no row reads: to the nearest target (same octant first, else xo)
  std::vector<double> cs(N, 0.0);
  for (int d = 0; d < N; ++d) {for (auto &e : rows[d]) {cs[e.s] += e.w;}}
  M.nflip = 0;
  M.nxo = 0;
  double ftot = 0.0, flost = 0.0, fxo = 0.0;
  for (int s = 0; s < N; ++s) {
    if (!isrc(s)) {continue;}
    ftot += ws_[s]*ms[s];
    if (cs[s] > 0.0) {continue;}
    double y[3];
    FvcApply(R, D.l[s], y);
    int best = -1;
    bool xo = false;
    for (int pass = 0; pass < 2 && best < 0; ++pass) {
      double bd = -2.0;
      for (int d = 0; d < N; ++d) {
        if (!itgt(d) || (pass == 0 && octant && ot[d] != ot[s])) {continue;}
        const double dd = y[0]*D.l[d][0] + y[1]*D.l[d][1] + y[2]*D.l[d][2];
        if (dd > bd) {bd = dd; best = d;}
      }
      xo = (pass == 1);
      if (!octant) {break;}
    }
    if (best < 0) {flost += ws_[s]*ms[s]; continue;}
    rows[best].push_back({s, 1.0, xo});
    ++M.nflip;
    if (xo) {++M.nxo; fxo += ws_[s]*ms[s];}
  }
  M.lost = (ftot > 0.0) ? flost/ftot : 0.0;
  M.xflux = (ftot > 0.0) ? fxo/ftot : 0.0;   // (xmode 1: completed after the balance)
  // retry: capacity.  A grazing column read only by rows of much smaller |mu| cannot
  // give them its flux with row sums near 1 (and a row whose columns hold little flux
  // cannot reach its sum): such patterns admit no balance.  Each column gets more of its
  // nearest targets until the rows reading it carry twice its flux, each row more of its
  // nearest sources until they carry twice its flux (same sense; octant if truncated)
  if (fill > 0.0) {
    for (int s = 0; s < N; ++s) {
      if (!isrc(s)) {continue;}
      double cap = 0.0;
      for (int d = 0; d < N; ++d) {
        for (auto &e : rows[d]) {if (e.s == s) {cap += wt_[d]*mt[d];}}
      }
      double y[3];
      FvcApply(R, D.l[s], y);
      for (int add = 0; add < 8 && cap < 2.0*ws_[s]*ms[s]; ++add) {
        int best = -1;
        double bd = -2.0;
        for (int d = 0; d < N; ++d) {
          if (!itgt(d) || (xmode != 1 && !adm(s, d))) {continue;}
          bool have = false;
          for (auto &e : rows[d]) {have = have || (e.s == s);}
          if (have) {continue;}
          const double dd = y[0]*D.l[d][0] + y[1]*D.l[d][1] + y[2]*D.l[d][2];
          if (dd > bd) {bd = dd; best = d;}
        }
        if (best < 0) {break;}
        double rw = 0.0;
        for (auto &e : rows[best]) {rw += e.w;}
        rows[best].push_back({s, fill*((rw > 0.0) ? rw : 1.0), !adm(s, best)});
        cap += wt_[best]*mt[best];
      }
    }
    for (int d = 0; d < N; ++d) {
      if (!itgt(d)) {continue;}
      double cap = 0.0;
      for (auto &e : rows[d]) {cap += ws_[e.s]*ms[e.s];}
      double x[3];
      FvcApply(Rt, D.l[d], x);
      for (int add = 0; add < 8 && cap < 2.0*wt_[d]*mt[d]; ++add) {
        int best = -1;
        double bd = -2.0;
        for (int s = 0; s < N; ++s) {
          if (!isrc(s) || (xmode != 1 && !adm(s, d))) {continue;}
          bool have = false;
          for (auto &e : rows[d]) {have = have || (e.s == s);}
          if (have) {continue;}
          const double dd = x[0]*D.l[s][0] + x[1]*D.l[s][1] + x[2]*D.l[s][2];
          if (dd > bd) {bd = dd; best = s;}
        }
        if (best < 0) {break;}
        double rw = 0.0;
        for (auto &e : rows[d]) {rw += e.w;}
        rows[d].push_back({best, fill*((rw > 0.0) ? rw : 1.0), !adm(best, d)});
        cap += ws_[best]*ms[best];
      }
    }
  }
  // balance per connected component of the (row, column) pattern: rows to kappa_c =
  // (its columns' flux)/(its rows' flux), columns to w_s ms_s.  Sinkhorn first; where
  // it is slow (weakly linked blocks: the octants joined by few cross entries), Newton
  // on the log scalings (dense, per component); a last exact column step
  if (xmode == 1) {for (int d = 0; d < N; ++d) {gr[d] = 0;}}
  std::vector<int> par(2*N);   // union-find: rows 0..N-1, columns N..2N-1
  auto fnd = [&](int q) {while (par[q] != q) {par[q] = par[par[q]]; q = par[q];} return q;};
  auto unite = [&]() {
    for (int q = 0; q < 2*N; ++q) {par[q] = q;}
    for (int d = 0; d < N; ++d) {
      for (auto &e : rows[d]) {
        const int x = fnd(d), y = fnd(N + e.s);
        if (x != y) {par[std::max(x, y)] = std::min(x, y);}
      }
    }
  };
  unite();
  // xmode 1: join the pattern's components (the octant blocks the bilinear stencils do
  // not link: e.g. the r octants at a theta face, which the tilt shifts flux between)
  // by the closest (row, column) pair each way, small prior weight; the balance then
  // carries the transfer the tilt needs, so a uniform field stays uniform
  for (int guard = 0; xmode == 1 && guard < 16; ++guard) {
    std::vector<int> cr;
    for (int d = 0; d < N; ++d) {
      if (rows[d].empty()) {continue;}
      const int c = fnd(d);
      if (std::find(cr.begin(), cr.end(), c) == cr.end()) {cr.push_back(c);}
    }
    if (cr.size() <= 1) {break;}
    {   // (components whose kappa already agree need no link: e.g. no turn)
      std::vector<double> ks(2*N, 0.0), kt(2*N, 0.0);
      std::vector<char> us(N, 0);
      for (int d = 0; d < N; ++d) {for (auto &e : rows[d]) {us[e.s] = 1;}}
      for (int d = 0; d < N; ++d) {if (!rows[d].empty()) {kt[fnd(d)] += wt_[d]*mt[d];}}
      for (int s2 = 0; s2 < N; ++s2) {if (us[s2]) {ks[fnd(N + s2)] += ws_[s2]*ms[s2];}}
      double lo = 1.0e30, hi = -1.0e30;
      for (int c : cr) {
        if (kt[c] > 0.0) {lo = std::min(lo, ks[c]/kt[c]); hi = std::max(hi, ks[c]/kt[c]);}
      }
      if (hi - lo <= 1.0e-12*hi) {break;}
    }
    const int ca = cr[0];
    for (size_t b = 1; b < cr.size(); ++b) {
      for (int way = 0; way < 2; ++way) {
        const int crow = way ? cr[b] : ca, ccol = way ? ca : cr[b];
        int bd = -1, bs = -1;
        double bv = -2.0;
        for (int d = 0; d < N; ++d) {
          if (rows[d].empty() || fnd(d) != crow) {continue;}
          double x[3];
          FvcApply(Rt, D.l[d], x);
          for (int s2 = 0; s2 < N; ++s2) {
            if (!isrc(s2) || fnd(N + s2) != ccol) {continue;}
            const double v = x[0]*D.l[s2][0] + x[1]*D.l[s2][1] + x[2]*D.l[s2][2];
            if (v > bv) {bv = v; bd = d; bs = s2;}
          }
        }
        if (bd >= 0) {
          double rw = 0.0;
          for (auto &e : rows[bd]) {rw += e.w;}
          rows[bd].push_back({bs, 1.0e-3*rw, !adm(bs, bd)});
        }
      }
    }
    unite();
  }
  std::vector<int> comp(2*N, -1);
  std::vector<double> ksrc(2*N, 0.0), ktgt(2*N, 0.0), kap(2*N, 1.0);
  std::vector<char> used(N, 0);
  for (int d = 0; d < N; ++d) {for (auto &e : rows[d]) {used[e.s] = 1;}}
  for (int d = 0; d < N; ++d) {
    if (!rows[d].empty()) {comp[d] = fnd(d); ktgt[comp[d]] += wt_[d]*mt[d];}
  }
  for (int s = 0; s < N; ++s) {
    if (used[s]) {comp[N + s] = fnd(N + s); ksrc[comp[N + s]] += ws_[s]*ms[s];}
  }
  M.kmin = 1.0e30;
  M.kmax = -1.0e30;
  for (int q = 0; q < 2*N; ++q) {
    if (ktgt[q] > 0.0) {
      kap[q] = ksrc[q]/ktgt[q];
      M.kmin = std::min(M.kmin, kap[q]);
      M.kmax = std::max(M.kmax, kap[q]);
    }
  }
  if (M.kmin > M.kmax) {M.kmin = M.kmax = 1.0;}
  std::vector<double> cf(N);
  auto colstep = [&]() {
    std::fill(cf.begin(), cf.end(), 0.0);
    for (int d = 0; d < N; ++d) {for (auto &e : rows[d]) {cf[e.s] += wt_[d]*mt[d]*e.w;}}
    for (int d = 0; d < N; ++d) {
      for (auto &e : rows[d]) {e.w *= ws_[e.s]*ms[e.s]/cf[e.s];}
    }
  };
  auto rowdev = [&]() {
    double dev = 0.0;
    for (int d = 0; d < N; ++d) {
      if (rows[d].empty()) {continue;}
      double s = 0.0;
      for (auto &e : rows[d]) {s += e.w;}
      dev = std::max(dev, std::fabs(s - kap[comp[d]])/kap[comp[d]]);
    }
    return dev;
  };
  for (int it = 0; it < ((fill > 0.0) ? 2000 : 200); ++it) {
    for (int d = 0; d < N; ++d) {
      double s = 0.0;
      for (auto &e : rows[d]) {s += e.w;}
      if (s > 0.0) {for (auto &e : rows[d]) {e.w *= kap[comp[d]]/s;}}
    }
    colstep();
    M.rowdev = rowdev();
    if (M.rowdev < 2.0e-15) {break;}
  }
  std::vector<std::vector<En>> keep;
  const double dev0 = M.rowdev;
  if (M.rowdev >= 2.0e-15) {keep = rows;}
  if (M.rowdev >= 2.0e-15) {   // Newton per component: W'_ds = om_d e.w e^(u_d + v_s)
    for (int c = 0; c < 2*N; ++c) {
      if (!(ktgt[c] > 0.0)) {continue;}
      std::vector<int> R, C, ri(N, -1), ci(N, -1);
      for (int d = 0; d < N; ++d) {if (comp[d] == c) {ri[d] = R.size(); R.push_back(d);}}
      for (int s = 0; s < N; ++s) {
        if (comp[N + s] == c) {ci[s] = C.size(); C.push_back(s);}
      }
      const int nr = R.size(), nc = C.size(), nu = nr + nc - 1;   // (v of the last
      if (nc < 1 || nr < 1) {continue;}                           // column fixed: gauge)
      std::vector<double> u(nr, 0.0), v(nc, 0.0), F(nu), J(static_cast<size_t>(nu)*nu),
                          du(nu);
      auto resid = [&](const std::vector<double> &uu, const std::vector<double> &vv,
                       std::vector<double> &FF, std::vector<double> *JJ) {
        std::vector<double> rs(nr, 0.0), cs2(nc, 0.0);
        if (JJ) {std::fill(JJ->begin(), JJ->end(), 0.0);}
        for (int a = 0; a < nr; ++a) {
          const int d = R[a];
          const double om = wt_[d]*mt[d];
          for (auto &e : rows[d]) {
            const int b = ci[e.s];
            const double x = om*e.w*std::exp(uu[a] + vv[b]);
            rs[a] += x;
            cs2[b] += x;
            if (JJ && b < nc - 1) {
              (*JJ)[static_cast<size_t>(a)*nu + nr + b] += x;
              (*JJ)[static_cast<size_t>(nr + b)*nu + a] += x;
            }
          }
        }
        double mx = 0.0;
        for (int a = 0; a < nr; ++a) {
          const double tgt = wt_[R[a]]*mt[R[a]]*kap[c];
          FF[a] = rs[a] - tgt;
          mx = std::max(mx, std::fabs(FF[a])/tgt);
          if (JJ) {(*JJ)[static_cast<size_t>(a)*nu + a] = rs[a];}
        }
        for (int b = 0; b < nc - 1; ++b) {
          const double tgt = ws_[C[b]]*ms[C[b]];
          FF[nr + b] = cs2[b] - tgt;
          mx = std::max(mx, std::fabs(FF[nr + b])/tgt);
          if (JJ) {(*JJ)[static_cast<size_t>(nr + b)*nu + nr + b] = cs2[b];}
        }
        return mx;
      };
      double err = resid(u, v, F, &J);
      for (int it = 0; it < 60 && err > 1.0e-15; ++it) {
        // solve J du = -F (Gaussian elimination, partial pivoting)
        std::vector<double> A = J, rhs(nu);
        for (int q = 0; q < nu; ++q) {rhs[q] = -F[q];}
        for (int k = 0; k < nu; ++k) {
          int piv = k;
          for (int q = k + 1; q < nu; ++q) {
            if (std::fabs(A[static_cast<size_t>(q)*nu + k]) >
                std::fabs(A[static_cast<size_t>(piv)*nu + k])) {piv = q;}
          }
          if (piv != k) {
            for (int q = 0; q < nu; ++q) {
              std::swap(A[static_cast<size_t>(k)*nu + q], A[static_cast<size_t>(piv)*nu + q]);
            }
            std::swap(rhs[k], rhs[piv]);
          }
          const double pk = A[static_cast<size_t>(k)*nu + k];
          if (pk == 0.0) {continue;}
          for (int q = k + 1; q < nu; ++q) {
            const double f = A[static_cast<size_t>(q)*nu + k]/pk;
            if (f == 0.0) {continue;}
            for (int r2 = k; r2 < nu; ++r2) {
              A[static_cast<size_t>(q)*nu + r2] -= f*A[static_cast<size_t>(k)*nu + r2];
            }
            rhs[q] -= f*rhs[k];
          }
        }
        for (int k = nu - 1; k >= 0; --k) {
          double x = rhs[k];
          for (int q = k + 1; q < nu; ++q) {x -= A[static_cast<size_t>(k)*nu + q]*du[q];}
          const double pk = A[static_cast<size_t>(k)*nu + k];
          du[k] = (pk != 0.0) ? x/pk : 0.0;
        }
        double step = 1.0, enew = err;
        std::vector<double> un(nr), vn(nc), Fn(nu);
        for (int ls = 0; ls < 40; ++ls) {
          for (int a = 0; a < nr; ++a) {un[a] = u[a] + step*du[a];}
          for (int b = 0; b < nc; ++b) {vn[b] = (b < nc - 1) ? v[b] + step*du[nr + b] : 0.0;}
          enew = resid(un, vn, Fn, nullptr);
          if (enew < err) {break;}
          step *= 0.5;
        }
        if (!(enew < err)) {break;}
        u = un;
        v = vn;
        err = resid(u, v, F, &J);
      }
      for (int a = 0; a < nr; ++a) {
        for (auto &e : rows[R[a]]) {e.w *= std::exp(u[a] + v[ci[e.s]]);}
      }
    }
    colstep();
    M.rowdev = rowdev();
    bool ok = M.rowdev < dev0;
    for (int d = 0; d < N; ++d) {
      for (auto &e : rows[d]) {ok = ok && std::isfinite(e.w) && e.w > 0.0;}
    }
    if (!ok) {   // (Newton failed: back to the Sinkhorn weights, columns exact)
      rows = keep;
      colstep();
      M.rowdev = rowdev();
    }
  }
  // pack (main, then xo), each row in its build order
  M.off.assign(N + 1, 0);
  M.xoff.assign(N + 1, 0);
  M.src.clear();
  M.wt.clear();
  M.xsrc.clear();
  M.xwt.clear();
  for (int d = 0; d < N; ++d) {
    M.off[d] = static_cast<int>(M.src.size());
    M.xoff[d] = static_cast<int>(M.xsrc.size());
    M.oct[d] = rows[d].empty() ? 255 : static_cast<unsigned char>(ot[d]);
    for (auto &e : rows[d]) {
      if (e.xo) {
        M.xsrc.push_back(static_cast<unsigned char>(e.s));
        M.xwt.push_back(e.w);
      } else {
        M.src.push_back(static_cast<unsigned char>(e.s));
        M.wt.push_back(e.w);
      }
    }
  }
  M.off[N] = static_cast<int>(M.src.size());
  M.xoff[N] = static_cast<int>(M.xsrc.size());
  if (ftot > 0.0) {   // xo flux fraction: sum over xo entries of w_d mu_t,d M_ds
    double fx = 0.0;
    for (int d = 0; d < N; ++d) {
      for (int e = M.xoff[d]; e < M.xoff[d + 1]; ++e) {fx += wt_[d]*mt[d]*M.xwt[e];}
    }
    M.xflux = fx/ftot;
  }
}

//! one matrix (FvcRemapBuildMatTry); if the balance cannot reach uniform rows (the
//! bilinear pattern too thin for the marginals: large turns, cs seams), once more with
//! the kept nodes' psi neighbours added at a 1e-3 prior weight
inline void FvcRemapBuildMat(const FvcDirs &D, const double R[3][3], const double nut[3],
                             const bool octant, FvcRemapMat &M, const int xmode,
                             const double qref) {
  FvcRemapBuildMatTry(D, R, nut, octant, M, xmode, 0.0, qref);
  M.filled = false;
  bool pos = true;
  for (double w : M.wt) {pos = pos && w > 0.0;}
  for (double w : M.xwt) {pos = pos && w > 0.0;}
  if (M.rowdev > 1.0e-10 || !pos) {
    FvcRemapMat M2;
    FvcRemapBuildMatTry(D, R, nut, octant, M2, xmode, 1.0e-3, qref);
    bool pos2 = true;
    for (double w : M2.wt) {pos2 = pos2 && w > 0.0;}
    for (double w : M2.xwt) {pos2 = pos2 && w > 0.0;}
    if (pos2 && (M2.rowdev < M.rowdev || !pos)) {M = M2; M.filled = true;}
  }
}

//! all four matrices of one face: frames Es, Et (rows, Cartesian), nu the unit normal
//! pointing from s into t (Cartesian)
inline void FvcRemapBuildFace(const FvcDirs &D, const double Es[3][3],
                              const double Et[3][3], const double nu[3], const bool octant,
                              FvcRemapMat M[4], const int xmode = 1) {
  double Hs[3][3], Ht[3][3], Hst[3][3], Htt[3][3], Ef[3][3];
  FvcFaceRots(Es, Et, Hs, Ht);
  FvcTr(Hs, Hst);
  FvcTr(Ht, Htt);
  FvcMul(Hs, Es, Ef);
  double nf[3], nt[3], ns[3];
  FvcApply(Ef, nu, nf);
  FvcApply(Et, nu, nt);
  FvcApply(Es, nu, ns);
  const double mf[3] = {-nf[0], -nf[1], -nf[2]}, mns[3] = {-ns[0], -ns[1], -ns[2]};
  // (the face frame's half-range flux, each sense: the measure's reference on both sides)
  const double qp = FvcHalfFlux(D, nf), qm = FvcHalfFlux(D, mf);
  FvcRemapBuildMat(D, Hs, nf, octant, M[0], xmode, qp);    // s -> f
  FvcRemapBuildMat(D, Ht, nt, octant, M[1], xmode, qp);    // f -> t
  FvcRemapBuildMat(D, Htt, mf, octant, M[2], xmode, qm);   // t -> f
  FvcRemapBuildMat(D, Hst, mns, octant, M[3], xmode, qm);  // f -> s
}

//! the packed host tables (copy each vector to the device and point FvcRemapTab at it)
struct FvcRemapHost {
  int ntab = 0;
  std::vector<int> off, xoff;
  std::vector<unsigned char> src, oct, xsrc;
  std::vector<double> wt, xwt;
  std::vector<int> seam;   // cs only
  // the kernel's booking factor c of each side's cell frame, per (tab, sense, side):
  // cq[(tab*2 + l)*2 + c], l = 0 light s -> t, 1 t -> s; c = 0 the s cell, 1 the t cell
  // (flux measure c w_d |mu_d|, FvcHalfFlux; 1 where the frame's normal is the face's)
  std::vector<double> cq;
  double maxdev = 0.0, maxlost = 0.0, maxxflux = 0.0, kmin = 1.0, kmax = 1.0;
  void Add(const FvcRemapMat M[4]) {
    for (int m = 0; m < 4; ++m) {
      const int b = static_cast<int>(src.size()), xb = static_cast<int>(xsrc.size());
      for (int d = 0; d <= FvcDirs::kN; ++d) {off.push_back(b + M[m].off[d]);}
      for (int d = 0; d <= FvcDirs::kN; ++d) {xoff.push_back(xb + M[m].xoff[d]);}
      for (int d = 0; d < FvcDirs::kN; ++d) {oct.push_back(M[m].oct[d]);}
      src.insert(src.end(), M[m].src.begin(), M[m].src.end());
      wt.insert(wt.end(), M[m].wt.begin(), M[m].wt.end());
      xsrc.insert(xsrc.end(), M[m].xsrc.begin(), M[m].xsrc.end());
      xwt.insert(xwt.end(), M[m].xwt.begin(), M[m].xwt.end());
      maxdev = std::max(maxdev, M[m].rowdev);
      maxlost = std::max(maxlost, M[m].lost);
      maxxflux = std::max(maxxflux, M[m].xflux);
      kmin = std::min(kmin, M[m].kmin);
      kmax = std::max(kmax, M[m].kmax);
    }
    cq.push_back(M[0].cs); cq.push_back(M[1].ct);   // s -> t: s cell, t cell
    cq.push_back(M[3].ct); cq.push_back(M[2].cs);   // t -> s: s cell, t cell
    ++ntab;
  }
  FvcRemapTab View() const {
    FvcRemapTab t;
    t.off = off.data();
    t.src = src.data();
    t.wt = wt.data();
    t.oct = oct.data();
    t.xoff = xoff.data();
    t.xsrc = xsrc.data();
    t.xwt = xwt.data();
    return t;
  }
  size_t Bytes() const {
    return (off.size() + xoff.size() + seam.size())*sizeof(int) + src.size() + oct.size()
           + xsrc.size() + (wt.size() + xwt.size())*sizeof(double);
  }
};

//! sp frame rows at (theta, phi): e_r, e_theta, e_phi
inline void FvcSpFrame(const double t, const double p, double e[3][3]) {
  const double st = std::sin(t), ct = std::cos(t), sp = std::sin(p), cp = std::cos(p);
  e[0][0] = st*cp; e[0][1] = st*sp; e[0][2] = ct;
  e[1][0] = ct*cp; e[1][1] = ct*sp; e[1][2] = -st;
  e[2][0] = -sp;   e[2][1] = cp;    e[2][2] = 0.0;
}

inline void FvcUnit(const Real a[3], double u[3]) {
  const double s = std::sqrt(a[0]*a[0] + a[1]*a[1] + a[2]*a[2]);
  for (int q = 0; q < 3; ++q) {u[q] = (s > 0.0) ? a[q]/s : 0.0;}
}

//! sp tables from the GLOBAL mesh: x2f[0..nx2] theta faces, x2v[0..nx2-1] the frames'
//! theta (the code's x2v), dp the (uniform) phi width.  Layout: FvcRemapSpTheta /
//! FvcRemapSpPhi.  Octant truncation on (all sp faces are tile-interior candidates).
inline void FvcRemapBuildSp(const FvcDirs &D, const int nx2, const double *x2f,
                            const double *x2v, const double dp, FvcRemapHost &H,
                            const bool octant = true, const int xmode = 1) {
  FvcRemapMat M[4];
  for (int j = 1; j < nx2; ++j) {   // theta faces (canonical phi cell [-dp/2, dp/2])
    double Es[3][3], Et[3][3], nu[3];
    FvcSpFrame(x2v[j - 1], 0.0, Es);
    FvcSpFrame(x2v[j], 0.0, Et);
    FvcCell c;
    FvcCellSp(0.5, 1.0, x2f[j - 1], x2f[j], -0.5*dp, 0.5*dp, c);
    FvcUnit(c.a[3], nu);
    FvcRemapBuildFace(D, Es, Et, nu, octant, M, xmode);
    H.Add(M);
  }
  for (int j = 0; j < nx2; ++j) {   // phi faces at phi = 0
    double Es[3][3], Et[3][3], nu[3];
    FvcSpFrame(x2v[j], -0.5*dp, Es);
    FvcSpFrame(x2v[j], 0.5*dp, Et);
    FvcCell c;
    FvcCellSp(0.5, 1.0, x2f[j], x2f[j + 1], -dp, 0.0, c);
    FvcUnit(c.a[5], nu);
    FvcRemapBuildFace(D, Es, Et, nu, octant, M, xmode);
    H.Add(M);
  }
}

//! cs: the frame of panel p's cell (j, k) of np (equiangular centres, as sc_cs_setup's
//! cen and ScLocCsFrame)
inline void FvcCsCellFrame(const int p, const int np, const int j, const int k,
                           double e[3][3]) {
  const double q4 = 0.25*M_PI, h = 0.5*M_PI/np;
  Real r[3], ee[3][3];
  cubed_sphere::PanelToCart(p, -q4 + (j + 0.5)*h, -q4 + (k + 0.5)*h, r);
  ScLocCsFrame(p, r, ee);
  for (int u = 0; u < 3; ++u) {for (int c = 0; c < 3; ++c) {e[u][c] = ee[u][c];}}
}

//! cs tables: interior faces from panel 0 (FvcRemapCsX2 / X3, octant-truncated), then one
//! table per physical seam face (canonical side: the lower panel; untruncated: seams are
//! block / tile boundaries); seam[] as FvcRemapCsSeam
inline void FvcRemapBuildCs(const FvcDirs &D, const int np, FvcRemapHost &H,
                            const bool octant = true, const int xmode = 1) {
  FvcRemapMat M[4];
  auto cell = [&](const int p, const int j, const int k, FvcCell &c) {
    FvcCellCs(p, 0.5, 1.0, FvcCsTan(j, np), FvcCsTan(j + 1, np), FvcCsTan(k, np),
              FvcCsTan(k + 1, np), c);
  };
  for (int s = 1; s < np; ++s) {   // x2 faces
    for (int k = 0; k < np; ++k) {
      double Es[3][3], Et[3][3], nu[3];
      FvcCsCellFrame(0, np, s - 1, k, Es);
      FvcCsCellFrame(0, np, s, k, Et);
      FvcCell c;
      cell(0, s - 1, k, c);
      FvcUnit(c.a[3], nu);
      FvcRemapBuildFace(D, Es, Et, nu, octant, M, xmode);
      H.Add(M);
    }
  }
  for (int s = 1; s < np; ++s) {   // x3 faces
    for (int j = 0; j < np; ++j) {
      double Es[3][3], Et[3][3], nu[3];
      FvcCsCellFrame(0, np, j, s - 1, Es);
      FvcCsCellFrame(0, np, j, s, Et);
      FvcCell c;
      cell(0, j, s - 1, c);
      FvcUnit(c.a[5], nu);
      FvcRemapBuildFace(D, Es, Et, nu, octant, M, xmode);
      H.Add(M);
    }
  }
  H.seam.assign(6*4*np, -1);
  for (int p = 0; p < 6; ++p) {
    for (int f = 2; f < 6; ++f) {
      for (int a = 0; a < np; ++a) {
        const int j = (f == 2) ? 0 : ((f == 3) ? np - 1 : a);
        const int k = (f == 4) ? 0 : ((f == 5) ? np - 1 : a);
        int pn, jn, kn, fn;
        bool rev;
        FvcCsAcross(p, np, j, k, f, pn, jn, kn, fn, rev);
        if (pn < p) {continue;}   // (built from the lower panel's side)
        double Es[3][3], Et[3][3], nu[3];
        FvcCsCellFrame(p, np, j, k, Es);
        FvcCsCellFrame(pn, np, jn, kn, Et);
        FvcCell c;
        cell(p, j, k, c);
        FvcUnit(c.a[f], nu);
        FvcRemapBuildFace(D, Es, Et, nu, false, M);
        const int tab = H.ntab;
        H.Add(M);
        H.seam[(p*4 + f - 2)*np + a] = tab*2 + 1;
        const int an = (fn < 4) ? kn : jn;
        H.seam[(pn*4 + fn - 2)*np + an] = tab*2;
      }
    }
  }
}

}  // namespace radvet

#endif  // RAD_VET_CLOSURE_RAYS_SC_FVC_REMAP_HPP_
