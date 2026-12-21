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
//  4. cs seam map FvcCsAcross: neighbour face antiparallel and equal, the map an involution
// Build (no Kokkos):
//   g++ -std=c++17 -O2 -I tests/vet_clean/unit/fvc_shim -I src
//       tests/vet_clean/unit/fvc_geo.cpp -o fvc_geo && ./fvc_geo
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <random>
#include "rad_vet/closure/rays/sc_fvc_geo.hpp"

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
  // ---- curved cells' pairs on the fly (FvcCellPairs) against Monte Carlo of the exact
  // pair definition: uniform points, each one's line through the cell (entry face g and
  // exit face f by stepping + bisection), weight 1/chord; report-only numbers + loose checks
  {
    struct Case {const char *tag; int geo; double r1, r2, a1, a2, b1, b2; int p;};
    const int npc = 16;
    const Case cases[] = {
      {"sp m35-like (dr/r 1e-3, dth 1.4e-3)", 0, 1.0, 1.001, 1.5, 1.5014, 0.0, 0.0014, 0},
      {"sp ordinary (dr/r .02, dth .02)", 0, 1.0, 1.02, 1.2, 1.22, 0.0, 0.02, 0},
      {"sp inner wall (dr/r .37)", 0, 1.0, 1.37, 1.2, 1.3, 0.0, 0.1, 0},
      {"sp next to pole (th .05-.10)", 0, 1.0, 1.05, 0.05, 0.10, 0.0, 0.1, 0},
      {"sp pole cell (th 0-.05)", 0, 1.0, 1.05, 0.0, 0.05, 0.0, 0.1, 0},
      {"cs panel corner np 16", 1, 1.0, 1.05, double(npc - 1), double(npc), 0.0, 1.0, 3},
      {"cs panel corner np 16, dr/r .37", 1, 1.0, 1.37, double(npc - 1), double(npc), 0.0, 1.0, 3},
    };
    const double pd[3][3] = {{0.6, 0.48, 0.64}, {-0.3, 0.9, -0.316228}, {0.05, -0.2, 0.978}};
    for (const Case &K : cases) {
      FvcCell c;
      double e[3][3], dw[3], ctr[3], lo[3], hi[3];
      Inside in;
      std::function<void(double, double, double, double *)> map;
      if (K.geo == 0) {
        radvet::FvcCellSp(K.r1, K.r2, K.a1, K.a2, K.b1, K.b2, c);
        const double rc = 0.5*(K.r1 + K.r2), tc = 0.5*(K.a1 + K.a2), pc = 0.5*(K.b1 + K.b2);
        const double st = std::sin(tc), ct = std::cos(tc), sp = std::sin(pc), cp = std::cos(pc);
        const double E[3][3] = {{st*cp, st*sp, ct}, {ct*cp, ct*sp, -st}, {-sp, cp, 0.0}};
        for (int a = 0; a < 3; ++a) for (int q = 0; q < 3; ++q) e[a][q] = E[a][q];
        dw[0] = K.r2 - K.r1; dw[1] = rc*(K.a2 - K.a1); dw[2] = rc*st*(K.b2 - K.b1);
        for (int q = 0; q < 3; ++q) ctr[q] = rc*E[0][q];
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
        map = [=](double u, double v, double w, double *x) {
          const double r = r1 + (r2 - r1)*u, t = t1 + (t2 - t1)*v, p = p1 + (p2 - p1)*w;
          x[0] = r*std::sin(t)*std::cos(p); x[1] = r*std::sin(t)*std::sin(p); x[2] = r*std::cos(t);
        };
      } else {
        const int p = K.p, j = int(K.a1), k = int(K.b1);
        const double x0 = radvet::FvcCsTan(j, npc), x1 = radvet::FvcCsTan(j + 1, npc);
        const double y0 = radvet::FvcCsTan(k, npc), y1 = radvet::FvcCsTan(k + 1, npc);
        const double r1 = K.r1, r2 = K.r2, rc = 0.5*(r1 + r2);
        radvet::FvcCellCs(p, r1, r2, x0, x1, y0, y1, c);
        double A[3], B[3], Nn[3], q0[3], qa[3], qb[3];
        cubed_sphere::PanelFrame(p, A, B, Nn);
        const double xc = std::tan(0.5*(std::atan(x0) + std::atan(x1)));
        const double yc = std::tan(0.5*(std::atan(y0) + std::atan(y1)));
        auto unit = [&](double X, double Y, double *u) {
          radvet::FvcCsPoint(p, X, Y, u);
          const double z = std::sqrt(u[0]*u[0] + u[1]*u[1] + u[2]*u[2]);
          for (int q = 0; q < 3; ++q) u[q] /= z;
        };
        unit(xc, yc, q0);
        unit(x1, yc, qa); unit(x0, yc, qb);
        double ex[3], ey[3], t[3];
        for (int q = 0; q < 3; ++q) ex[q] = qa[q] - qb[q];
        double s = 0; for (int q = 0; q < 3; ++q) s += ex[q]*q0[q];
        for (int q = 0; q < 3; ++q) ex[q] -= s*q0[q];
        s = std::sqrt(ex[0]*ex[0] + ex[1]*ex[1] + ex[2]*ex[2]);
        for (int q = 0; q < 3; ++q) ex[q] /= s;
        ey[0] = q0[1]*ex[2] - q0[2]*ex[1]; ey[1] = q0[2]*ex[0] - q0[0]*ex[2]; ey[2] = q0[0]*ex[1] - q0[1]*ex[0];
        unit(xc, y1, qa); unit(xc, y0, qb);
        for (int q = 0; q < 3; ++q) t[q] = qa[q] - qb[q];
        if (t[0]*ey[0] + t[1]*ey[1] + t[2]*ey[2] < 0) for (int q = 0; q < 3; ++q) ey[q] = -ey[q];
        for (int q = 0; q < 3; ++q) {e[0][q] = q0[q]; e[1][q] = ex[q]; e[2][q] = ey[q]; ctr[q] = rc*q0[q];}
        double ua[3], ub[3];
        unit(x0, yc, ua); unit(x1, yc, ub);
        dw[1] = rc*std::acos(ua[0]*ub[0] + ua[1]*ub[1] + ua[2]*ub[2]);
        unit(xc, y0, ua); unit(xc, y1, ub);
        dw[2] = rc*std::acos(ua[0]*ub[0] + ua[1]*ub[1] + ua[2]*ub[2]);
        dw[0] = r2 - r1;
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
        map = [=](double u, double v, double w, double *x) {
          const double r = r1 + (r2 - r1)*u, X = x0 + (x1 - x0)*v, Y = y0 + (y1 - y0)*w;
          double q[3];
          radvet::FvcCsPoint(p, X, Y, q);
          const double z = std::sqrt(q[0]*q[0] + q[1]*q[1] + q[2]*q[2]);
          for (int cc = 0; cc < 3; ++cc) x[cc] = r*q[cc]/z;
        };
      }
      bbox(map, lo, hi);
      double hmin = 1e300, hmax = 0;
      for (int q = 0; q < 3; ++q) {hmin = std::fmin(hmin, dw[q]); hmax = std::fmax(hmax, dw[q]);}
      double ea = 0, ex = 0, bal = 0, miss = 0;
      for (auto &n : pd) {
        radvet::FvcPair pr[9];
        const int np = radvet::FvcCellPairs(c, e, dw, n, pr);
        double pf[6];
        radvet::FvcFaceProj(c, n, pf);
        double A = 0;
        for (int f = 0; f < 6; ++f) if (pf[f] > 0) A += pf[f];
        double rs[6] = {0}, cs[6] = {0};
        for (int q = 0; q < np; ++q) {rs[pr[q].g] += pr[q].a; cs[pr[q].f] += pr[q].a;}
        for (int f = 0; f < 6; ++f) {
          bal = std::fmax(bal, std::fabs(rs[f] - std::fmax(-pf[f], 0.0))/A);
          bal = std::fmax(bal, std::fabs(cs[f] - std::fmax(pf[f], 0.0))/A);
        }
        // MC truth
        std::mt19937_64 g(13);
        std::uniform_real_distribution<double> u(0.0, 1.0);
        const double h = hmin/400.0;
        auto leave = [&](const double *x, const double sgn, double &len) -> int {
          double a0 = 0.0, b0 = h, y[3];
          for (int it = 0; it < 4000000; ++it) {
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
        const int NM = 20000;
        double mA[6][6] = {{0}}, mX[6][6][3] = {{{0}}};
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
          for (int q = 0; q < 3; ++q) {
            const double xe = x[q] + lf*n[q] - ctr[q];
            mX[gb][ff][q] += w*xe;
          }
        }
        for (int gq = 0; gq < 6; ++gq) for (int fq = 0; fq < 6; ++fq) {
          const double am = c.vol*mA[gq][fq]/NM;
          int qq = -1;
          for (int q = 0; q < np; ++q) if (pr[q].g == gq && pr[q].f == fq) qq = q;
          const double ap = (qq >= 0) ? pr[qq].a : 0.0;
          ea = std::fmax(ea, std::fabs(am - ap)/A);
          if (qq < 0) miss += am/A/3.0;
          if (qq >= 0 && mA[gq][fq] > 0) {
            double dmax = 0;
            for (int a = 0; a < 3; ++a) {   // (exit centroid, in the cell frame)
              double xm = 0;
              for (int q = 0; q < 3; ++q) xm += e[a][q]*mX[gq][fq][q]/mA[gq][fq];
              dmax = std::fmax(dmax, std::fabs(xm - pr[qq].xe[a]));
            }
            ex = std::fmax(ex, dmax/hmax*std::fmin(am, ap)/A);
          }
        }
      }
      std::printf("  %-36s pair area err %.2e  exit centroid err %.2e  missed %.2e  balance %.1e\n",
                  K.tag, ea, ex, miss, bal);
      char what[96];
      std::snprintf(what, sizeof(what), "pairs balance (exact face sums) %s", K.tag);
      check(what, bal, 1e-10);
    }
  }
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
  std::printf("%s (%d failures)\n", nfail ? "FAIL" : "PASS", nfail);
  return nfail ? 1 : 0;
}
