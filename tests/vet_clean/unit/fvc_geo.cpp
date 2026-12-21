//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
// fvc_geo.cpp: host unit test of rad_vet/closure/rays/sc_fvc_geo.hpp (ray_fvc geometry)
//  1. closure: sum_f a_f = 0 to round-off (cart, sp incl. a pole cell, cs incl. panel edges)
//  2. Monte Carlo: the signed n.a_f of each face against line counts (lines along n through
//     a disc covering the cell, each entry's face found by stepping + bisection with the
//     geometry's own inside test): independent of the closed forms; V against the
//     inside fraction of a box
//  3. box (entry, exit) pairs FvcBoxPairs: sum_g a_gf = n.A_f, sum V = V, the pairs'
//     centroids tile each face; V, a, centroids against Monte Carlo (diff3d_pair.py geo)
//  4. FvcBoxPairsFast (closed form) = FvcBoxPairs (polygons) to round-off; host cost of
//     FvcCellPairs per (cell, direction)
//  5. curved cells' pairs on the fly (FvcCellLocal + FvcCellPairs) vs Monte Carlo of the
//     exact pair definition: sp m35-like / interior / inner wall / next to pole / pole,
//     cs interior / seam / panel corner (np 16, 256, dr/r .37), 10 local directions;
//     exact face sums, entry tiling and sum V (1e-13); areas loosely (5 % A); report table
//  6. cs seam map FvcCsAcross: neighbour face antiparallel and equal, the map an involution
// Build (no Kokkos; -fopenmp optional, section 5 takes ~7 min on 16 obs cores):
//   g++ -std=c++17 -O2 -fopenmp -I tests/vet_clean/unit/fvc_shim -I src
//       tests/vet_clean/unit/fvc_geo.cpp -o fvc_geo && ./fvc_geo
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <functional>
#include <random>
#include "rad_vet/closure/rays/sc_fvc_geo.hpp"
#include "rad_vet/closure/rays/sc_loc_frame.hpp"

using radvet::FvcCell;
static int nfail = 0;
static void check(const char *what, const double v, const double tol) {
  const bool ok = (v <= tol);
  if (!ok) ++nfail;
  std::printf("%-58s %10.3e (tol %.1e) %s\n", what, v, tol, ok ? "ok" : "FAIL");
}

static double closure(const FvcCell &c) {
  double s[3] = {0, 0, 0}, t = 0;
  for (int f = 0; f < 6; ++f)
    for (int q = 0; q < 3; ++q) {s[q] += c.a[f][q]; t += std::fabs(c.a[f][q]);}
  return std::sqrt(s[0]*s[0] + s[1]*s[1] + s[2]*s[2])/t;
}

// inside test: returns -1 inside, else the face index (0..5) most violated
using Inside = std::function<int(const double *)>;

// MC: lines along n through uniform points of a disc normal to n (centre cc, radius R)
// covering the cell; every exit (+1) and entry (-1), found by stepping h and bisection,
// counted on the face it crosses: count_f / N * pi R^2 = n.a_f, signed (a non-convex
// face, the sp / cs inner sphere, can be crossed out and in by one line: its net).
// Returns max_f |p_f,MC - p_f| / A and the box volume error
static void mc(const char *tag, const FvcCell &c, const Inside &in, const double lo[3],
               const double hi[3], const double n[3], const double h, const int N,
               double &ef, double &ev) {
  std::mt19937_64 g(7);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  double cc[3], R = 0.0;
  for (int q = 0; q < 3; ++q) {cc[q] = 0.5*(lo[q] + hi[q]); R += 0.25*(hi[q] - lo[q])*(hi[q] - lo[q]);}
  R = std::sqrt(R);
  // an orthonormal pair normal to n
  double e1[3] = {n[1], -n[0], 0.0};
  if (std::fabs(n[2]) > 0.9) {e1[0] = 0.0; e1[1] = n[2]; e1[2] = -n[1];}
  double z = std::sqrt(e1[0]*e1[0] + e1[1]*e1[1] + e1[2]*e1[2]);
  for (int q = 0; q < 3; ++q) e1[q] /= z;
  const double e2[3] = {n[1]*e1[2] - n[2]*e1[1], n[2]*e1[0] - n[0]*e1[2], n[0]*e1[1] - n[1]*e1[0]};
  double cnt[6] = {0, 0, 0, 0, 0, 0};
  const int ns = static_cast<int>(2.0*R/h) + 2;
  for (int t = 0; t < N; ++t) {
    double a, b;
    do {a = 2*u(g) - 1; b = 2*u(g) - 1;} while (a*a + b*b > 1.0);
    double x0[3], y[3];
    for (int q = 0; q < 3; ++q) x0[q] = cc[q] + R*(a*e1[q] + b*e2[q]) - R*n[q];
    int prev = 0;
    for (int s = 0; s <= ns; ++s) {
      for (int q = 0; q < 3; ++q) y[q] = x0[q] + s*h*n[q];
      const int f = in(y);
      if (s > 0 && ((f < 0) != (prev < 0))) {   // an entry (-1) or exit (+1) on the way
        const bool ent = (f < 0);
        double lo1 = (s - 1)*h, hi1 = s*h;
        for (int it = 0; it < 60; ++it) {
          const double m = 0.5*(lo1 + hi1);
          for (int q = 0; q < 3; ++q) y[q] = x0[q] + m*n[q];
          if ((in(y) < 0) == ent) hi1 = m; else lo1 = m;
        }
        // (the outside point next to the crossing names the face)
        const double so = ent ? (lo1 - 1e-9*h) : (hi1 + 1e-9*h);
        for (int q = 0; q < 3; ++q) y[q] = x0[q] + so*n[q];
        const int fe = in(y);
        if (fe >= 0) cnt[fe] += ent ? -1.0 : 1.0;
      }
      prev = f;
    }
  }
  // volume: inside fraction of the box
  long nin = 0;
  const int NV = 400000;
  double box = 1.0;
  for (int q = 0; q < 3; ++q) box *= hi[q] - lo[q];
  for (int t = 0; t < NV; ++t) {
    double x[3];
    for (int q = 0; q < 3; ++q) x[q] = lo[q] + (hi[q] - lo[q])*u(g);
    if (in(x) < 0) ++nin;
  }
  ev = std::fabs(box*double(nin)/NV - c.vol)/c.vol;
  double p[6];
  radvet::FvcFaceProj(c, n, p);
  double A = 0;
  for (int f = 0; f < 6; ++f) if (p[f] < 0) A -= p[f];
  ef = 0;
  const double disc = M_PI*R*R;
  for (int f = 0; f < 6; ++f) {   // (signed: exits less entries, the net n.a_f)
    ef = std::fmax(ef, std::fabs(disc*cnt[f]/N - p[f])/A);
  }
  std::printf("  %s n=(%.2f %.2f %.2f) A=%.4e L=%.4e\n", tag, n[0], n[1], n[2], A, c.vol/A);
}

// a tight box around a cell from its parameter map x(u, v, w), u, v, w in [0, 1]
static void bbox(const std::function<void(double, double, double, double *)> &map,
                 double lo[3], double hi[3]) {
  for (int q = 0; q < 3; ++q) {lo[q] = 1e300; hi[q] = -1e300;}
  for (int a = 0; a <= 20; ++a)
    for (int b = 0; b <= 20; ++b)
      for (int c = 0; c <= 20; ++c) {
        double x[3];
        map(a/20.0, b/20.0, c/20.0, x);
        for (int q = 0; q < 3; ++q) {lo[q] = std::fmin(lo[q], x[q]); hi[q] = std::fmax(hi[q], x[q]);}
      }
  for (int q = 0; q < 3; ++q) {
    const double m = 0.02*(hi[q] - lo[q]) + 1e-6;
    lo[q] -= m;
    hi[q] += m;
  }
}

// ---- curved cells' (entry, exit) pairs on the fly (FvcCellLocal + FvcCellPairs) against
// Monte Carlo of the exact pair definition (uniform points in the exact cell; each point's
// line along n: backward exit = entry face g, forward exit = exit face f, by stepping +
// bisection with the geometry's own inside test; pair area = V <1/chord>, pair volume =
// V <1>, length = volume / area, exit centroid = <(x + t_f n)/chord> / <1/chord>).
// Directions are given in the cell's local frame (rows e_r, e_1, e_2 of sc_loc_frame.hpp),
// as the walk indexes them.  Report: per case the worst per-pair area error / A, the worst
// per-pair length error / l (pairs with a > 2 % A), the area-weighted mean length error,
// the exit-centroid error / h_max weighted by a/A; exact checks: balance (face sums), V.
struct CurvedCase {const char *tag; int geo; double r1, r2, a1, a2, b1, b2; int p, np;};
struct CurvedOut {double ea, el, elw, ex, bal, ev, lam; int npmax;};

using Logical = std::function<void(const double *, double *)>;
static void curved_setup(const CurvedCase &K, FvcCell &c, double e[3][3], Inside &in,
                         std::function<void(double, double, double, double *)> &map,
                         Logical &lg) {
  if (K.geo == 0) {
    radvet::FvcCellSp(K.r1, K.r2, K.a1, K.a2, K.b1, K.b2, c);
    const double tc = 0.5*(K.a1 + K.a2), pc = 0.5*(K.b1 + K.b2);
    const double st = std::sin(tc), ct = std::cos(tc), sp = std::sin(pc), cp = std::cos(pc);
    const double E[3][3] = {{st*cp, st*sp, ct}, {ct*cp, ct*sp, -st}, {-sp, cp, 0.0}};
    for (int a = 0; a < 3; ++a) for (int q = 0; q < 3; ++q) e[a][q] = E[a][q];
    const double r1 = K.r1, r2 = K.r2, t1 = K.a1, t2 = K.a2, p1 = K.b1, p2 = K.b2;
    in = [=](const double *x) {
      const double r = std::sqrt(x[0]*x[0] + x[1]*x[1] + x[2]*x[2]);
      const double t = std::acos(x[2]/r), p = std::atan2(x[1], x[0]);
      const double v[6] = {r1 - r, r - r2, (t1 - t)*r, (t - t2)*r,
                           (p1 - p)*r*std::sin(t), (p - p2)*r*std::sin(t)};
      int f = -1; double w = 0;
      for (int q = 0; q < 6; ++q) if (v[q] > w) {w = v[q]; f = q;}
      return f;
    };
    lg = [=](const double *x, double *y) {
      const double r = std::sqrt(x[0]*x[0] + x[1]*x[1] + x[2]*x[2]);
      y[0] = (r - 0.5*(r1 + r2))/(r2 - r1);
      y[1] = (std::acos(x[2]/r) - 0.5*(t1 + t2))/(t2 - t1);
      y[2] = (std::atan2(x[1], x[0]) - 0.5*(p1 + p2))/(p2 - p1);
    };
    map = [=](double u, double v, double w, double *x) {
      const double r = r1 + (r2 - r1)*u, t = t1 + (t2 - t1)*v, p = p1 + (p2 - p1)*w;
      x[0] = r*std::sin(t)*std::cos(p); x[1] = r*std::sin(t)*std::sin(p); x[2] = r*std::cos(t);
    };
  } else {
    const int p = K.p, npc = K.np, j = int(K.a1), k = int(K.b1);
    const double x0 = radvet::FvcCsTan(j, npc), x1 = radvet::FvcCsTan(j + 1, npc);
    const double y0 = radvet::FvcCsTan(k, npc), y1 = radvet::FvcCsTan(k + 1, npc);
    const double r1 = K.r1, r2 = K.r2;
    radvet::FvcCellCs(p, r1, r2, x0, x1, y0, y1, c);
    double A[3], B[3], Nn[3], q0[3];
    cubed_sphere::PanelFrame(p, A, B, Nn);
    // the cell's unit centre ray (mid gnomonic angles), its frame as ScLocCsFrame
    const double xc = std::tan(0.5*(std::atan(x0) + std::atan(x1)));
    const double yc = std::tan(0.5*(std::atan(y0) + std::atan(y1)));
    radvet::FvcCsPoint(p, xc, yc, q0);
    const double z = std::sqrt(q0[0]*q0[0] + q0[1]*q0[1] + q0[2]*q0[2]);
    for (int q = 0; q < 3; ++q) q0[q] /= z;
    radvet::ScLocCsFrame(p, q0, e);
    in = [=](const double *x) {
      const double r = std::sqrt(x[0]*x[0] + x[1]*x[1] + x[2]*x[2]);
      const double xn = x[0]*Nn[0] + x[1]*Nn[1] + x[2]*Nn[2];
      if (xn <= 0) return 0;
      const double X = (x[0]*A[0] + x[1]*A[1] + x[2]*A[2])/xn;
      const double Y = (x[0]*B[0] + x[1]*B[1] + x[2]*B[2])/xn;
      const double v[6] = {r1 - r, r - r2, (x0 - X)*r, (X - x1)*r, (y0 - Y)*r, (Y - y1)*r};
      int f = -1; double w = 0;
      for (int q = 0; q < 6; ++q) if (v[q] > w) {w = v[q]; f = q;}
      return f;
    };
    lg = [=](const double *x, double *y) {
      const double r = std::sqrt(x[0]*x[0] + x[1]*x[1] + x[2]*x[2]);
      const double xn = x[0]*Nn[0] + x[1]*Nn[1] + x[2]*Nn[2];
      const double X = (x[0]*A[0] + x[1]*A[1] + x[2]*A[2])/xn;
      const double Y = (x[0]*B[0] + x[1]*B[1] + x[2]*B[2])/xn;
      const double ax0 = std::atan(x0), ax1 = std::atan(x1), ay0 = std::atan(y0), ay1 = std::atan(y1);
      y[0] = (r - 0.5*(r1 + r2))/(r2 - r1);
      y[1] = (std::atan(X) - 0.5*(ax0 + ax1))/(ax1 - ax0);
      y[2] = (std::atan(Y) - 0.5*(ay0 + ay1))/(ay1 - ay0);
    };
    map = [=](double u, double v, double w, double *x) {
      const double r = r1 + (r2 - r1)*u, X = x0 + (x1 - x0)*v, Y = y0 + (y1 - y0)*w;
      double q[3];
      radvet::FvcCsPoint(p, X, Y, q);
      const double zz = std::sqrt(q[0]*q[0] + q[1]*q[1] + q[2]*q[2]);
      for (int cc = 0; cc < 3; ++cc) x[cc] = r*q[cc]/zz;
    };
  }
}

// one case, one local direction nl: Monte Carlo vs FvcCellPairs
static void curved_one(const CurvedCase &K, const double nl[3], const int NM,
                       CurvedOut &o, double tab[6][6][4]) {
  FvcCell c, cl;
  double e[3][3], lo[3], hi[3];
  Inside in;
  std::function<void(double, double, double, double *)> map;
  Logical lg;
  curved_setup(K, c, e, in, map, lg);
  radvet::FvcCellLocal(c, e, cl);
  bbox(map, lo, hi);
  double n[3];
  for (int q = 0; q < 3; ++q) n[q] = nl[0]*e[0][q] + nl[1]*e[1][q] + nl[2]*e[2][q];
  radvet::FvcPair pr[9];
  const int np = radvet::FvcCellPairs(cl, nl, pr);
  o.npmax = np;
  double pf[6];
  radvet::FvcFaceProj(cl, nl, pf);
  double A = 0, Ao = 0;
  for (int f = 0; f < 6; ++f) {if (pf[f] < 0) A -= pf[f]; else Ao += pf[f];}
  double rs[6] = {0}, cs[6] = {0}, sv = 0;
  for (int q = 0; q < np; ++q) {rs[pr[q].g] += pr[q].a; cs[pr[q].f] += pr[q].a; sv += pr[q].V;}
  o.bal = 0;
  for (int f = 0; f < 6; ++f) {
    o.bal = std::fmax(o.bal, std::fabs(rs[f] - std::fmax(-pf[f], 0.0))/A);
    o.bal = std::fmax(o.bal, std::fabs(cs[f] - std::fmax(pf[f], 0.0)*A/Ao)/A);
  }
  o.ev = std::fabs(sv - c.vol)/c.vol;
  // entry centroids tile each entry face (logical in-plane coordinates average to 0)
  double tl[6][3] = {{0}};
  for (int q = 0; q < np; ++q) for (int k = 0; k < 3; ++k) tl[pr[q].g][k] += pr[q].a*pr[q].xi[k];
  for (int f = 0; f < 6; ++f) for (int k = 0; k < 3; ++k)
    if (k != f/2) o.bal = std::fmax(o.bal, std::fabs(tl[f][k])/A);
  // the cell's centre for centroids: the local box centre = the exact centroid of volume
  // is not needed; compare exit centroids relative to the MC volume centroid on both sides
  std::mt19937_64 g(13);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  double hmin = 1e300;   // (the bbox's smallest width; a pole wedge: its phi width)
  for (int q = 0; q < 3; ++q) hmin = std::fmin(hmin, hi[q] - lo[q]);
  const double h = hmin/80.0;
  auto leave = [&](const double *x, const double sgn, double &len) -> int {
    double a0 = 0.0, b0 = h, y[3];
    for (long it = 0; it < 100000000; ++it) {
      for (int q = 0; q < 3; ++q) y[q] = x[q] + sgn*b0*n[q];
      if (in(y) >= 0) break;
      a0 = b0; b0 += h;
    }
    for (int it = 0; it < 50; ++it) {
      const double mm = 0.5*(a0 + b0);
      for (int q = 0; q < 3; ++q) y[q] = x[q] + sgn*mm*n[q];
      if (in(y) >= 0) b0 = mm; else a0 = mm;
    }
    len = b0;
    for (int q = 0; q < 3; ++q) y[q] = x[q] + sgn*(b0 + 1e-6*h)*n[q];
    return in(y);
  };
  double mA[6][6] = {{0}}, mV[6][6] = {{0}}, mX[6][6][3] = {{{0}}};
  int nin = 0;
  while (nin < NM) {
    double x[3];
    for (int q = 0; q < 3; ++q) x[q] = lo[q] + (hi[q] - lo[q])*u(g);
    if (in(x) >= 0) continue;
    ++nin;
    double lb, lf;
    const int gb = leave(x, -1.0, lb), ff = leave(x, 1.0, lf);
    if (gb < 0 || ff < 0) continue;
    const double w = 1.0/(lb + lf);
    mA[gb][ff] += w;
    mV[gb][ff] += 1.0;
    double xe[3], ye[3];
    for (int q = 0; q < 3; ++q) xe[q] = x[q] + lf*n[q];
    lg(xe, ye);
    for (int q = 0; q < 3; ++q) mX[gb][ff][q] += w*ye[q];
  }
  o.ea = o.el = o.elw = o.ex = 0;
  double wsum = 0;
  for (int gq = 0; gq < 6; ++gq) for (int fq = 0; fq < 6; ++fq) {
    const double am = c.vol*mA[gq][fq]/NM, vm = c.vol*mV[gq][fq]/NM;
    int qq = -1;
    for (int q = 0; q < np; ++q) if (pr[q].g == gq && pr[q].f == fq) qq = q;
    const double ap = (qq >= 0) ? pr[qq].a : 0.0, lp = (qq >= 0) ? pr[qq].l : 0.0;
    tab[gq][fq][0] = am/A; tab[gq][fq][1] = ap/A;
    tab[gq][fq][2] = (am > 0) ? vm/am : 0.0; tab[gq][fq][3] = lp;
    o.ea = std::fmax(o.ea, std::fabs(am - ap)/A);
    if (std::fmin(am, ap) > 0.02*A) {   // (pairs of both: 2 % of A or more)
      const double lm = vm/am;
      o.el = std::fmax(o.el, std::fabs(lp - lm)/lm);
      o.elw += am*std::fabs(lp - lm)/lm;
      wsum += am;
      double dmax = 0;
      for (int a = 0; a < 3; ++a) {   // (logical coordinates: fractions of the cell)
        dmax = std::fmax(dmax, std::fabs(mX[gq][fq][a]/mA[gq][fq] - pr[qq].xe[a]));
      }
      o.ex = std::fmax(o.ex, dmax*std::fmin(am, ap)/A);
    }
  }
  if (wsum > 0) o.elw /= wsum;
}

// host cost proxy: ns per FvcCellPairs call (one core; GPU cost UNMEASURED)
static void curved_timing() {
  FvcCell c, cl;
  radvet::FvcCellCs(3, 1.0, 1.003, radvet::FvcCsTan(255, 256), 1.0, -1.0, radvet::FvcCsTan(1, 256), c);
  double e[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
  radvet::FvcCellLocal(c, e, cl);
  std::mt19937_64 g(3);
  std::uniform_real_distribution<double> u(-1.0, 1.0);
  const int ND = 126;
  double dir[ND][3];
  for (int d = 0; d < ND; ++d) {
    double z = 0;
    for (int q = 0; q < 3; ++q) {dir[d][q] = u(g); z += dir[d][q]*dir[d][q];}
    for (int q = 0; q < 3; ++q) dir[d][q] /= std::sqrt(z);
  }
  radvet::FvcPair pr[9];
  double sink = 0;
  const int NR = 20000;
  auto t0 = std::chrono::steady_clock::now();
  for (int r = 0; r < NR; ++r)
    for (int d = 0; d < ND; ++d) {
      const int np = radvet::FvcCellPairs(cl, dir[d], pr);
      sink += pr[np - 1].l;
    }
  auto t1 = std::chrono::steady_clock::now();
  const double ns = std::chrono::duration<double, std::nano>(t1 - t0).count()/(double(NR)*ND);
  std::printf("  FvcCellPairs host cost: %.1f ns per (cell, direction) (sink %.3e)\n", ns, sink);
}

static void curved_pairs() {
  const CurvedCase cases[] = {
    {"sp m35-like (dr/r 1e-3, dth 1.4e-3)", 0, 1.0, 1.001, 1.5, 1.5014, 0.0, 0.0014, 0, 0},
    {"sp interior (dr/r .02, dth .02)", 0, 1.0, 1.02, 1.2, 1.22, 0.0, 0.02, 0, 0},
    {"sp inner wall (dr/r .37, dth .1)", 0, 1.0, 1.37, 1.2, 1.3, 0.0, 0.1, 0, 0},
    {"sp next to pole (th .05-.10, dph .1)", 0, 1.0, 1.05, 0.05, 0.10, 0.0, 0.1, 0, 0},
    {"sp pole cell (th 0-.05, dph .1)", 0, 1.0, 1.05, 0.0, 0.05, 0.0, 0.1, 0, 0},
    {"sp pole cell m35-like (th 0-.0014)", 0, 1.0, 1.001, 0.0, 0.0014, 0.0, 0.0014*64, 0, 0},
    {"cs interior np 16 (dr/r .05)", 1, 1.0, 1.05, 6.0, 7.0, 9.0, 10.0, 1, 16},
    {"cs seam (edge) np 16", 1, 1.0, 1.05, 15.0, 16.0, 7.0, 8.0, 3, 16},
    {"cs panel corner np 16", 1, 1.0, 1.05, 15.0, 16.0, 0.0, 1.0, 3, 16},
    {"cs panel corner np 16, dr/r .37", 1, 1.0, 1.37, 15.0, 16.0, 0.0, 1.0, 3, 16},
    {"cs panel corner np 256 (m35-like)", 1, 1.0, 1.003, 255.0, 256.0, 0.0, 1.0, 3, 256},
  };
  // local-frame directions (e_r, e_1, e_2): generic, near-radial, grazing r faces,
  // along the axes, the 126-set-like diagonals
  const double dl[10][3] = {{0.6, 0.48, 0.64}, {-0.3, 0.9, -0.316228}, {0.95, 0.2, -0.24},
                            {0.02, 0.7, 0.71}, {-0.02, -0.6, 0.8}, {1.0, 0.0, 0.0},
                            {0.0, 0.0, 1.0}, {0.0, 1.0, 0.0}, {0.577350269, -0.577350269, 0.577350269},
                            {-0.8, 0.0, 0.6}};
  const int NC = sizeof(cases)/sizeof(cases[0]), ND = 10;
  const int NM = 200000;
  static CurvedOut out[16][10];
  static double tab[16][10][6][6][4];
#pragma omp parallel for collapse(2) schedule(dynamic)
  for (int ic = 0; ic < NC; ++ic)
    for (int id = 0; id < ND; ++id) {
      double nl[3], z = 0;
      for (int q = 0; q < 3; ++q) z += dl[id][q]*dl[id][q];
      for (int q = 0; q < 3; ++q) nl[q] = dl[id][q]/std::sqrt(z);
      for (auto &a : tab[ic][id]) for (auto &b : a) for (auto &v : b) v = 0;
      curved_one(cases[ic], nl, NM, out[ic][id], tab[ic][id]);
    }
  std::printf("  curved pairs vs MC (%d points / direction, %d local directions; MC noise ~1 %%):\n", NM, ND);
  std::printf("  %-38s %9s %9s %9s %9s %9s %9s\n", "case", "area/A", "len max", "len mean", "xe*a/A", "balance", "sumV");
  for (int ic = 0; ic < NC; ++ic) {
    CurvedOut w = {0, 0, 0, 0, 0, 0, 0, 0};
    for (int id = 0; id < ND; ++id) {
      const CurvedOut &o = out[ic][id];
      w.ea = std::fmax(w.ea, o.ea); w.el = std::fmax(w.el, o.el); w.elw = std::fmax(w.elw, o.elw);
      w.ex = std::fmax(w.ex, o.ex); w.bal = std::fmax(w.bal, o.bal); w.ev = std::fmax(w.ev, o.ev);
    }
    std::printf("  %-38s %9.2e %9.2e %9.2e %9.2e %9.1e %9.1e\n", cases[ic].tag, w.ea, w.el, w.elw,
                w.ex, w.bal, w.ev);
    char what[120];
    std::snprintf(what, sizeof(what), "pairs exact face sums, entry tiling: %s", cases[ic].tag);
    check(what, w.bal, 1e-13);
    std::snprintf(what, sizeof(what), "pairs exact sum V: %s", cases[ic].tag);
    check(what, w.ev, 1e-13);
    std::snprintf(what, sizeof(what), "pairs area vs MC (loose, 5 %% A): %s", cases[ic].tag);
    check(what, w.ea, 5e-2);
  }
  // the worst direction's pairs per case (by area error, then length error)
  for (int ic = 0; ic < NC; ++ic) {
    int w = 0;
    for (int id = 1; id < ND; ++id)
      if (out[ic][id].ea + out[ic][id].elw > out[ic][w].ea + out[ic][w].elw) w = id;
    std::printf("  %s, direction %d: (g,f) a_MC/A a/A l_MC l\n", cases[ic].tag, w);
    for (int gq = 0; gq < 6; ++gq) for (int fq = 0; fq < 6; ++fq) {
      const double *t = tab[ic][w][gq][fq];
      if (t[0] > 0.003 || t[1] > 0.003)
        std::printf("     (%d,%d) %.4f %.4f  %.4e %.4e\n", gq, fq, t[0], t[1], t[2], t[3]);
    }
  }
  // per-direction detail of the worst area errors
  std::printf("  per direction (area/A err, len max err, len mean err):\n");
  for (int ic = 0; ic < NC; ++ic) {
    std::printf("  %-38s", cases[ic].tag);
    for (int id = 0; id < ND; ++id) std::printf(" %.3f/%.2f/%.3f", out[ic][id].ea, out[ic][id].el, out[ic][id].elw);
    std::printf("\n");
  }
}

// FvcBoxPairsFast against FvcBoxPairs (polygons): the same pairs to round-off
static void fast_box() {
  std::mt19937_64 g(5);
  std::uniform_real_distribution<double> u(-1.0, 1.0);
  double err = 0;
  int bad = 0;
  for (int t = 0; t < 20000; ++t) {
    double d[3] = {0.1 + std::fabs(u(g)), 0.1 + std::fabs(u(g)), 0.1 + std::fabs(u(g))}, n[3];
    for (int q = 0; q < 3; ++q) n[q] = u(g);
    if (t % 7 == 0) n[t % 3] = 0.0;
    if (t % 11 == 0) {n[0] = 0.0; n[1] = 0.0; n[2] = 1.0;}
    double z = std::sqrt(n[0]*n[0] + n[1]*n[1] + n[2]*n[2]);
    for (int q = 0; q < 3; ++q) n[q] /= z;
    radvet::FvcPair a[9], b[9];
    const int na = radvet::FvcBoxPairs(d, n, a), nb = radvet::FvcBoxPairsFast(d, n, b);
    double A = 0, V = d[0]*d[1]*d[2];
    for (int q = 0; q < 3; ++q) A += std::fabs(n[q])*d[(q+1)%3]*d[(q+2)%3];
    for (int q = 0; q < na; ++q) {
      int h = -1;
      for (int r = 0; r < nb; ++r) if (b[r].g == a[q].g && b[r].f == a[q].f) h = r;
      if (h < 0) {if (a[q].a > 1e-12*A) ++bad; continue;}
      err = std::fmax(err, std::fabs(a[q].a - b[h].a)/A);
      err = std::fmax(err, std::fabs(a[q].V - b[h].V)/V);
      for (int k = 0; k < 3; ++k) {
        err = std::fmax(err, std::fabs(a[q].xi[k] - b[h].xi[k])/d[k]*a[q].a/A);
        err = std::fmax(err, std::fabs(a[q].xe[k] - b[h].xe[k])/d[k]*a[q].a/A);
      }
    }
    for (int r = 0; r < nb; ++r) {
      int h = -1;
      for (int q = 0; q < na; ++q) if (b[r].g == a[q].g && b[r].f == a[q].f) h = q;
      if (h < 0 && b[r].a > 1e-12*A) ++bad;
    }
  }
  check("FvcBoxPairsFast = FvcBoxPairs (a, V, centroids)", err, 1e-10);
  check("FvcBoxPairsFast pair set = FvcBoxPairs'", bad, 0);
}

int main() {
  const double dirs[3][3] = {{0.6, 0.48, 0.64}, {-0.3, 0.9, -0.316228}, {0.05, -0.2, 0.978}};
  const int N = 100000;
  const double tolmc = 2.5e-2;   // (MC: a few sigma of the line and box counts)
  // ---- Cartesian
  {
    FvcCell c;
    radvet::FvcCellCart(0.3, 0.2, 0.5, c);
    check("cart closure", closure(c), 1e-15);
    const double lo[3] = {0, 0, 0}, hi[3] = {0.3, 0.2, 0.5};
    Inside in = [&](const double *x) {
      int f = -1; double w = 0;
      for (int q = 0; q < 3; ++q) {
        const double d = x[q] < lo[q] ? lo[q] - x[q] : (x[q] > hi[q] ? x[q] - hi[q] : 0);
        if (d > w) {w = d; f = 2*q + (x[q] > hi[q]);}
      }
      return f;
    };
    for (auto &d : dirs) {
      double ef, ev;
      mc("cart", c, in, lo, hi, d, 1e-3, N, ef, ev);
      check("cart MC face projections", ef, tolmc);
      check("cart MC volume", ev, tolmc);
    }
  }
  // ---- spherical polar (one ordinary cell, one at the pole: zero-area cone)
  for (int pole = 0; pole < 2; ++pole) {
    const double r1 = 1.0, r2 = 1.3, t1 = pole ? 0.0 : 1.1, t2 = pole ? 0.25 : 1.4;
    const double p1 = 0.3, p2 = 0.75;
    FvcCell c;
    radvet::FvcCellSp(r1, r2, t1, t2, p1, p2, c);
    check(pole ? "sp closure (pole cell)" : "sp closure", closure(c), 1e-14);
    if (pole) {
      double a = 0; for (int q = 0; q < 3; ++q) a += std::fabs(c.a[2][q]);
      check("sp pole cone area", a, 1e-15);
    }
    Inside in = [&](const double *x) {
      const double r = std::sqrt(x[0]*x[0] + x[1]*x[1] + x[2]*x[2]);
      const double t = std::acos(x[2]/r), p = std::atan2(x[1], x[0]);
      const double v[6] = {r1 - r, r - r2, (t1 - t)*r, (t - t2)*r,
                           (p1 - p)*r*std::sin(t), (p - p2)*r*std::sin(t)};
      int f = -1; double w = 0;
      for (int q = 0; q < 6; ++q) if (v[q] > w) {w = v[q]; f = q;}
      return f;
    };
    double lo[3], hi[3];
    bbox([&](double u, double v, double w, double *x) {
      const double r = r1 + (r2 - r1)*u, t = t1 + (t2 - t1)*v, p = p1 + (p2 - p1)*w;
      x[0] = r*std::sin(t)*std::cos(p); x[1] = r*std::sin(t)*std::sin(p); x[2] = r*std::cos(t);
    }, lo, hi);
    for (auto &d : dirs) {
      double ef, ev;
      mc(pole ? "sp pole" : "sp", c, in, lo, hi, d, 1e-3, N, ef, ev);
      check("sp MC face projections", ef, tolmc);
      check("sp MC volume", ev, tolmc);
    }
  }
  // ---- cubed sphere: an interior cell and a panel-corner cell
  for (int edge = 0; edge < 2; ++edge) {
    const int p = edge ? 3 : 1, np = 8;
    const int j = edge ? 7 : 3, k = edge ? 0 : 5;
    const double x0 = radvet::FvcCsTan(j, np), x1 = radvet::FvcCsTan(j + 1, np);
    const double y0 = radvet::FvcCsTan(k, np), y1 = radvet::FvcCsTan(k + 1, np);
    const double r1 = 1.0, r2 = 1.25;
    FvcCell c;
    radvet::FvcCellCs(p, r1, r2, x0, x1, y0, y1, c);
    check(edge ? "cs closure (panel corner cell)" : "cs closure", closure(c), 1e-14);
    double A[3], B[3], Nn[3];
    cubed_sphere::PanelFrame(p, A, B, Nn);
    Inside in = [&](const double *x) {
      const double r = std::sqrt(x[0]*x[0] + x[1]*x[1] + x[2]*x[2]);
      const double xn = x[0]*Nn[0] + x[1]*Nn[1] + x[2]*Nn[2];
      if (xn <= 0) return 0;
      const double X = (x[0]*A[0] + x[1]*A[1] + x[2]*A[2])/xn;
      const double Y = (x[0]*B[0] + x[1]*B[1] + x[2]*B[2])/xn;
      const double v[6] = {r1 - r, r - r2, (x0 - X)*r, (X - x1)*r, (y0 - Y)*r, (Y - y1)*r};
      int f = -1; double w = 0;
      for (int q = 0; q < 6; ++q) if (v[q] > w) {w = v[q]; f = q;}
      return f;
    };
    double lo[3], hi[3];
    bbox([&](double u, double v, double w, double *x) {
      const double r = r1 + (r2 - r1)*u, X = x0 + (x1 - x0)*v, Y = y0 + (y1 - y0)*w;
      double q[3];
      radvet::FvcCsPoint(p, X, Y, q);
      const double z = std::sqrt(q[0]*q[0] + q[1]*q[1] + q[2]*q[2]);
      for (int c = 0; c < 3; ++c) x[c] = r*q[c]/z;
    }, lo, hi);
    for (auto &d : dirs) {
      double ef, ev;
      mc(edge ? "cs corner" : "cs", c, in, lo, hi, d, 5e-4, N, ef, ev);
      check("cs MC face projections", ef, tolmc);
      check("cs MC volume", ev, tolmc);
    }
  }
  // ---- box (entry, exit) pairs: closed-form identities, then Monte Carlo
  {
    const double dd[3] = {0.3, 0.2, 0.5};
    const double pd[5][3] = {{0.6, 0.48, 0.64}, {-0.3, 0.9, -0.316228}, {0.05, -0.2, 0.978},
                             {0.8, 0.0, -0.6}, {0.0, 0.0, -1.0}};
    FvcCell c;
    radvet::FvcCellCart(dd[0], dd[1], dd[2], c);
    double eid = 0, emc = 0;
    int nmax = 0;
    for (auto &n : pd) {
      radvet::FvcPair pr[9];
      const int np = radvet::FvcBoxPairs(dd, n, pr);
      nmax = std::max(nmax, np);
      double pf[6];
      radvet::FvcFaceProj(c, n, pf);
      double A = 0;
      for (int f = 0; f < 6; ++f) if (pf[f] > 0) A += pf[f];
      // identities: sum_g a_gf = n.A_f; sum V = V; per g (f) the a-weighted entry (exit)
      // centroids average to the face's centre
      double sa[6] = {0}, ga[6] = {0}, gx[6][3] = {{0}}, fx[6][3] = {{0}}, sv = 0;
      for (int q = 0; q < np; ++q) {
        sa[pr[q].f] += pr[q].a; ga[pr[q].g] += pr[q].a; sv += pr[q].V;
        for (int k = 0; k < 3; ++k) {gx[pr[q].g][k] += pr[q].a*pr[q].xi[k]; fx[pr[q].f][k] += pr[q].a*pr[q].xe[k];}
      }
      for (int f = 0; f < 6; ++f) {
        eid = std::fmax(eid, std::fabs(sa[f] - std::fmax(pf[f], 0.0))/A);
        eid = std::fmax(eid, std::fabs(ga[f] - std::fmax(-pf[f], 0.0))/A);
        for (int k = 0; k < 3; ++k) {
          const double ctr = (k == f/2) ? ((f & 1) ? 0.5 : -0.5)*dd[k] : 0.0;
          if (ga[f] > 0) eid = std::fmax(eid, std::fabs(gx[f][k]/ga[f] - ctr)/dd[k]);
          if (sa[f] > 0) eid = std::fmax(eid, std::fabs(fx[f][k]/sa[f] - ctr)/dd[k]);
        }
      }
      eid = std::fmax(eid, std::fabs(sv - c.vol)/c.vol);
      // Monte Carlo (diff3d_pair.py geo()): uniform points, forward / backward exits
      std::mt19937_64 g(11);
      std::uniform_real_distribution<double> u(0.0, 1.0);
      const int NM = 400000;
      double mV[6][6] = {{0}}, mA[6][6] = {{0}}, mX[6][6][3] = {{{0}}}, mI[6][6][3] = {{{0}}};
      for (int t = 0; t < NM; ++t) {
        double x[3], tf = 1e300, tb = 1e300;
        int af = -1, ab = -1;
        for (int k = 0; k < 3; ++k) x[k] = (u(g) - 0.5)*dd[k];
        for (int k = 0; k < 3; ++k) {
          if (n[k] == 0) continue;
          const double sg = (n[k] > 0) ? 1 : -1;
          const double f1 = (0.5*sg*dd[k] - x[k])/n[k], b1 = (x[k] + 0.5*sg*dd[k])/n[k];
          if (f1 < tf) {tf = f1; af = 2*k + (n[k] > 0);}
          if (b1 < tb) {tb = b1; ab = 2*k + (n[k] < 0);}
        }
        const double l = tf + tb, w = 1.0/l;
        mV[ab][af] += 1; mA[ab][af] += w;
        for (int k = 0; k < 3; ++k) {mX[ab][af][k] += w*(x[k] + tf*n[k]); mI[ab][af][k] += w*(x[k] - tb*n[k]);}
      }
      for (int q = 0; q < np; ++q) {
        const int gq = pr[q].g, fq = pr[q].f;
        const double V = c.vol*mV[gq][fq]/NM, a = c.vol*mA[gq][fq]/NM;
        emc = std::fmax(emc, std::fabs(V - pr[q].V)/c.vol);
        emc = std::fmax(emc, std::fabs(a - pr[q].a)/A);
        for (int k = 0; k < 3; ++k) {
          if (mA[gq][fq] > 0 && pr[q].a > 1e-3*A) {
            emc = std::fmax(emc, std::fabs(mX[gq][fq][k]/mA[gq][fq] - pr[q].xe[k])/dd[k]*pr[q].a/A);
            emc = std::fmax(emc, std::fabs(mI[gq][fq][k]/mA[gq][fq] - pr[q].xi[k])/dd[k]*pr[q].a/A);
          }
        }
      }
      // every MC pair with volume is one of the closed form's
      for (int gq = 0; gq < 6; ++gq) for (int fq = 0; fq < 6; ++fq) {
        if (mV[gq][fq] == 0) continue;
        bool found = false;
        for (int q = 0; q < np; ++q) found = found || (pr[q].g == gq && pr[q].f == fq);
        if (!found) emc = std::fmax(emc, mV[gq][fq]/NM);
      }
    }
    std::printf("  box pairs: at most %d per direction\n", nmax);
    check("box pairs identities (sum a, tiling centroids, sum V)", eid, 1e-13);
    check("box pairs vs MC (V, a, centroids x a/A)", emc, 1e-2);
  }
  // ---- box pairs in closed form; curved cells' pairs on the fly vs Monte Carlo
  fast_box();
  curved_timing();
  curved_pairs();
  // ---- cs seam map: every lateral face of every cell, np = 4
  {
    const int np = 4;
    double worst = 0;
    int bad = 0, nseam = 0;
    for (int p = 0; p < 6; ++p)
      for (int j = 0; j < np; ++j)
        for (int k = 0; k < np; ++k)
          for (int f = 2; f < 6; ++f) {
            int pn, jn, kn, fn, pb, jb, kb, fb;
            bool rv, rb;
            radvet::FvcCsAcross(p, np, j, k, f, pn, jn, kn, fn, rv);
            radvet::FvcCsAcross(pn, np, jn, kn, fn, pb, jb, kb, fb, rb);
            if (pb != p || jb != j || kb != k || fb != f || rb != rv) ++bad;
            if (pn != p) ++nseam;
            FvcCell c, d;
            radvet::FvcCellCs(p, 1, 2, radvet::FvcCsTan(j, np), radvet::FvcCsTan(j + 1, np),
                              radvet::FvcCsTan(k, np), radvet::FvcCsTan(k + 1, np), c);
            radvet::FvcCellCs(pn, 1, 2, radvet::FvcCsTan(jn, np),
                              radvet::FvcCsTan(jn + 1, np), radvet::FvcCsTan(kn, np),
                              radvet::FvcCsTan(kn + 1, np), d);
            double s = 0, t = 0;
            for (int q = 0; q < 3; ++q) {
              s += (c.a[f][q] + d.a[fn][q])*(c.a[f][q] + d.a[fn][q]);
              t += c.a[f][q]*c.a[f][q];
            }
            worst = std::fmax(worst, std::sqrt(s/t));
            // interior faces: the adjacent cell of the same panel, not reversed
            if (pn == p) {
              const int ej = (f == 2) ? j - 1 : (f == 3 ? j + 1 : j);
              const int ek = (f == 4) ? k - 1 : (f == 5 ? k + 1 : k);
              if (jn != ej || kn != ek || fn != (f ^ 1) || rv) ++bad;
            }
          }
    std::printf("  cs seam map: %d seam faces of %d\n", nseam, 6*np*np*4);
    check("cs seam faces antiparallel, equal (rel)", worst, 1e-14);
    check("cs seam map involution / interior adjacency errors", bad, 0);
    check("cs seam face count (6 panels x 4 edges x np)", std::fabs(nseam - 6*4*np), 0);
  }
  {  // round-off direction components (cos 90 deg = 6e-17, a pole's 1e-19): FvcCleanDir
     // inside FvcBoxPairsEach makes them 0, so no 1e14-cell pair, same as the exact 0
    const double dd[3] = {0.3, 0.7, 1.1};
    double lmax = 0.0, dmax = 0.0;
    const double tiny[4] = {6.123233995736766e-17, -6.1e-17, 1.0e-19, -3.0e-13};
    for (int t = 0; t < 4; ++t) {
      for (int ax = 0; ax < 3; ++ax) {
        double nv[3] = {0.6, -0.48, 0.64}, n0[3] = {0.6, -0.48, 0.64};
        nv[ax] = tiny[t];
        n0[ax] = 0.0;
        radvet::FvcPair p[9], q[9];
        const int np = radvet::FvcBoxPairsFast(dd, nv, p);
        const int nq = radvet::FvcBoxPairsFast(dd, n0, q);
        for (int k = 0; k < np; ++k) {lmax = std::fmax(lmax, p[k].l);}
        double va = 0.0, vb = 0.0;
        for (int k = 0; k < np; ++k) {va += p[k].V;}
        for (int k = 0; k < nq; ++k) {vb += q[k].V;}
        dmax = std::fmax(dmax, std::fabs(va - vb)/vb + ((np == nq) ? 0.0 : 1.0));
      }
    }
    check("tiny components: longest pair / longest box chord", lmax/2.0, 1.0);
    check("tiny components: pairs and volume as with an exact 0", dmax, 1.0e-14);
  }
  std::printf("%s (%d failures)\n", nfail ? "FAIL" : "PASS", nfail);
  return nfail ? 1 : 0;
}
