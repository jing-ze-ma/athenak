//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_trk_geo.hpp
//! \brief rad_vet/ray_trk: the line tables (host only; port of
//! tests/vet_clean/unit/ray_trk/trk_geo.hpp, with the directions in the cells' and faces'
//! own frames)
// ray_trk: shared straight tracks on an sp wedge (host tables). A line = (impact parameter p, azimuth psi, theta, phi);
// the phi rotation is a symmetry of the mesh, so one segment list serves nx3/m lanes. Seg::dk = phi cell of lane 0.
#ifndef RAD_VET_CLOSURE_RAYS_SC_TRK_GEO_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_TRK_GEO_HPP_
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <thread>
#include <vector>
namespace radvet {
namespace trk {
struct Mesh { int n1, n2, n3; double ta, dt, dp; std::vector<double> rf, tf, cf;   // faces: r, theta, cos(theta)
  int wt[2] = {0, 0};   // the theta ends: 0 periodic, 1 mirror, 2 pole (no face)
  // layers (empty: none): shell i's cells are f[i] x f[i] lateral cells of this mesh, the finest one; j, k of a crossing
  // count shell i's own cells.  Build's m: the coarsest layer's f, the phi step of one lane.  A line starts once for
  // each lf x lf fine cells (0: at the finest layer it meets)
  std::vector<int> f; int lf = 0;
  int F(int i) const { return f.empty() ? 1 : f[i]; } };
// the volume centre of a cell in theta
inline double ThetaV(const double t0, const double t1) { return t1 - t0 < 1e-3 ? 0.5*(t0 + t1) : (sin(t1) - t1*cos(t1) - sin(t0) + t0*cos(t0))/(cos(t0) - cos(t1)); }
struct Seg { short i, j; short dk; unsigned char xf, xb; float len, n[3], xi[6], fe[3], fx[3]; };   // n: in the cell centre's frame; fe, fx: in the frame of the face entered, left
          // xf, xb: face left through forward /
                                                                                       // backward (0 r-,1 r+,2 t-,3 t+,4 p-,5 p+)
struct Line { int s0, ns; int core; int j0, k0; float w, n0[3]; double wd, ue[2][3]; };   // ue: direction of travel out of the start, the end (at that place)
              // w = p dp dpsi domega (one direction)
struct Set { std::vector<Line> ln; std::vector<Seg> sg; std::vector<double> wl; int nfam, nc; };

// one half line from (r0, th0, ph0) along the local direction u = (r,theta,phi): appends segments until the top (or the cut)
struct Raw { int i, j, k; int x, e; double l, n[3], xi[6], fe[3], fx[3]; };   // xi: place in the cell (r, theta, phi; -1..1 about the volume centre) where the line enters, leaves
inline bool March(const Mesh &M, double r0, double th0, double ph0, int i, int j, int k, const double u0[3], std::vector<Raw> &out, double *ue = nullptr) {
  double u[3] = {u0[0], u0[1], u0[2]}, r = r0, th = th0, ph = ph0; int ent = -1;
  double X[3], n[3];
  auto set = [&]() { double st = sin(th), ct = cos(th), sp = sin(ph), cp = cos(ph);
    double er[3] = {st*cp, st*sp, ct}, et[3] = {ct*cp, ct*sp, -st}, ef[3] = {-sp, cp, 0};
    for (int a = 0; a < 3; ++a) { X[a] = r*er[a]; n[a] = u[0]*er[a] + u[1]*et[a] + u[2]*ef[a]; } };
  auto loc = [&](double *q) { const double a = M.rf[i], b = M.rf[i+1], h = b - a, m = 0.5*(a + b), rv = m*(1 + h*h/(6*m*m))/(1 + h*h/(12*m*m)), dt = M.dt*M.F(i), dp = M.dp*M.F(i), t0 = M.ta + j*dt, t1 = t0 + dt,
      tv = dt < 1e-3 ? 0.5*(t0 + t1) : (sin(t1) - t1*cos(t1) - sin(t0) + t0*cos(t0))/(cos(t0) - cos(t1)), pc = (k + 0.5)*dp, c = cos(pc), s = sin(pc), rc = sqrt(X[0]*X[0] + X[1]*X[1]);
    q[0] = 2*(sqrt(rc*rc + X[2]*X[2]) - rv)/h; q[1] = 2*(atan2(rc, X[2]) - tv)/dt; q[2] = 2*atan2(c*X[1] - s*X[0], c*X[0] + s*X[1])/dp; };
  // the direction in the frame (e_r, e_theta, e_phi) at (t, f)
  auto comp = [&](const double t, const double f, double *q) { const double st = sin(t), ct = cos(t), sp = sin(f), cp = cos(f), h = cp*n[0] + sp*n[1];
    q[0] = st*h + ct*n[2]; q[1] = ct*h - st*n[2]; q[2] = cp*n[1] - sp*n[0]; };
  auto tvc = [&](int jj) { const double dt = M.dt*M.F(i), t0 = M.ta + jj*dt, t1 = t0 + dt; return dt < 1e-3 ? 0.5*(t0 + t1) : (sin(t1) - t1*cos(t1) - sin(t0) + t0*cos(t0))/(cos(t0) - cos(t1)); };
  auto face = [&](const int f, double *q) { const double dt = M.dt*M.F(i), dp = M.dp*M.F(i), pc = (k + 0.5)*dp; if (f < 2) comp(tvc(j), pc, q); else if (f < 4) comp(M.ta + (j + (f == 3))*dt, pc, q); else comp(tvc(j), (k + (f == 5))*dp, q); };
  set();
  for (int it = 0; it < 100000; ++it) {
    const double b = X[0]*n[0] + X[1]*n[1] + X[2]*n[2], r2 = X[0]*X[0] + X[1]*X[1] + X[2]*X[2], p2 = r2 - b*b;
    const int F = M.F(i); double s = 1e300; int x = -1; const double eps = -1e-9*r0;
    auto cand = [&](double q, int f) { if (q < 0) q = 0; if (q < s) { s = q; x = f; } };
    { double q = M.rf[i+1]*M.rf[i+1] - p2; if (q > 0) cand(-b + sqrt(q), 1);
      double qi = M.rf[i]*M.rf[i] - p2; if (qi > 0 && b < 0 && ent != 0) cand(-b - sqrt(qi), 0); }
    for (int f = 2; f < 4; ++f) {
      const double c = M.cf[(j + (f == 3))*F], sg = (f == 2) ? 1.0 : -1.0;   // leave t-: z - c r grows
      if (fabs(c) > 1 - 1e-12) continue;   // the polar axis: no face
      if (fabs(c) < 1e-12) { if (sg*n[2] > 0 && ent != f) cand(-X[2]/n[2], f); continue; }
      const double A = n[2]*n[2] - c*c, B = X[2]*n[2] - c*c*b, C = X[2]*X[2] - c*c*r2, D = B*B - A*C;
      if (D < 0 || fabs(A) < 1e-14) continue;
      const double sD = sqrt(D), q = -(B + (B >= 0 ? sD : -sD)); double rt[2] = {q/A, q != 0 ? C/q : 1e300};
      for (double t : rt) { if (!(t > eps) || t > 1e290) continue; const double z = X[2] + t*n[2]; if (z*c < 0) continue;
        const double rr = sqrt(r2 + 2*t*b + t*t); if (sg*(n[2] - c*(b + t)/rr) <= 0) continue; if (ent == f && t < 1e-9*r0) continue; cand(t, f); }
    }
    { const double tz = X[0]*n[1] - X[1]*n[0]; const int f = tz > 0 ? 5 : 4; const double pf = (k + (f == 5))*(M.dp*F);
      const double m0 = -sin(pf), m1 = cos(pf), nm = n[0]*m0 + n[1]*m1; if (nm != 0) { const double t = -(X[0]*m0 + X[1]*m1)/nm; if (t > eps) cand(t, f); } }
    if (x < 0) { std::fprintf(stderr, "no exit\n"); std::exit(1); }
    Raw R; R.i = i; R.j = j; R.k = k; R.x = x; R.e = ent; R.l = s;
    comp(tvc(j), (k + 0.5)*(M.dp*F), R.n); face(ent < 0 ? 0 : ent, R.fe); face(x, R.fx);
    loc(R.xi); for (int a = 0; a < 3; ++a) X[a] += s*n[a];
    loc(R.xi + 3); out.push_back(R);
    if (x == 1) { if (++i == M.n1) { if (ue) comp(atan2(sqrt(X[0]*X[0] + X[1]*X[1]), X[2]), atan2(X[1], X[0]), ue); return true; } ent = 0; }
    if (x == 0) { if (--i < 0) return false; ent = 1; }
    if (x < 2 && M.F(i) != F) { const int G = M.F(i);   // into another layer: its cell at this point
      if (G > F) { const int q = G/F; j /= q; k = (k >= 0) ? k/q : -((-k + q - 1)/q); }
      else { const int q = F/G; const double tx = atan2(sqrt(X[0]*X[0] + X[1]*X[1]), X[2]), p0 = (k + 0.5)*M.dp*F, c = cos(p0), s1 = sin(p0),
          y = (tx - M.ta)/(M.dt*G) - j*q, z = atan2(c*X[1] - s1*X[0], c*X[0] + s1*X[1])/(M.dp*G) + 0.5*q;
        j = j*q + std::min(std::max((int)floor(y), 0), q - 1); k = k*q + std::min(std::max((int)floor(z), 0), q - 1); } }
    if (x == 4) { --k; ent = 5; } if (x == 5) { ++k; ent = 4; }
    if (x == 2 || x == 3) { ent = 5 - x; j += (x == 3) ? 1 : -1;
      if ((j < 0 && M.wt[0] == 1) || (j == M.n2/F && M.wt[1] == 1)) {   // mirror: the same cell, u_theta turned
        const double rc = sqrt(X[0]*X[0] + X[1]*X[1]); r = sqrt(rc*rc + X[2]*X[2]); const double ct = X[2]/r, st = rc/r, cp = X[0]/rc, sp = X[1]/rc;
        u[0] = st*(cp*n[0] + sp*n[1]) + ct*n[2]; u[1] = -(ct*(cp*n[0] + sp*n[1]) - st*n[2]); u[2] = cp*n[1] - sp*n[0];
        ph = atan2(X[1], X[0]); j = (j < 0) ? 0 : M.n2/F - 1; th = (x == 2) ? M.tf[0] : M.tf[M.n2]; ent = x; set();
      } else if (j < 0 || j == M.n2/F) {   // periodic theta: same r, phi and local direction on the other side
        const double rc = sqrt(X[0]*X[0] + X[1]*X[1]); r = sqrt(rc*rc + X[2]*X[2]); const double ct = X[2]/r, st = rc/r, cp = X[0]/rc, sp = X[1]/rc;
        u[0] = st*(cp*n[0] + sp*n[1]) + ct*n[2]; u[1] = ct*(cp*n[0] + sp*n[1]) - st*n[2]; u[2] = cp*n[1] - sp*n[0];
        ph = atan2(X[1], X[0]); j = (j < 0) ? M.n2/F - 1 : 0; th = (x == 3) ? M.tf[0] : M.tf[M.n2]; set(); }
    }
  }
  std::fprintf(stderr, "track too long\n"); std::exit(1);
}
// equal-weight lines, w = p dp dpsi domega; both ways along every line.  Unit cell: all theta rows x m phi cells, repeated
// nx3/m times in phi.
// lay 0: nc = 0, Kronecker points (p^2, psi, cos theta, phi), nd directions per cell at one track per cell cross-section at the cut.
// lay 1..3: every surface cell starts one line of each of nc x npsi core strata (p^2, psi) and nt x npsi/2 tangent strata;
// inside its stratum p^2 (lay >= 2) and psi (lay 3) step with the cell (low-discrepancy), so every shell and cell sees all of it.
// nt_ = 0 (strict set): the pairs.  One tangent family for two shells i, i+1: its tangent radius, in shell i, and its
// weight are the two numbers that make the lines' volume of both shells exact, solved from the inside out after the core lines
// and the inner families (a chord depends on p alone).  The core p: the chord in the first shell is the mean chord of the
// line's own ring in p^2, so that shell is exact too.  nta: azimuths of a tangent family over 2 pi (two half circles, one line both
// ways); lock: that many neighbouring core strata share p and psi and split the start cell (less F2 noise)
inline Set Build(const Mesh &M, int lay, double nd, int nc, int npsi, int nt_, int m, int nthr, int nta = 0, int lock = 1) {
  const double rc = M.rf[0], R = M.rf[M.n1], om = (M.cf[0] - M.cf[M.n2])*M.dp*m, w0 = rc*M.dt*rc*M.dp*4*M_PI/nd;
  const bool vol = lay == 4 && nt_ <= 0, pair = vol && nt_ == 0; const int nt = pair ? (M.n1 + 1)/2 : vol ? M.n1 : nt_ > 0 ? nt_ : std::max(1, (int)lround(nc*(R*R/(rc*rc) - 1))), ncol = M.n2*m, npt = (nta > 0 ? nta : npsi)/2;
  int Nc = lay ? nc*npsi*ncol : (int)lround(M_PI*rc*rc*om/w0), Nt = lay ? nt*npt*ncol : (int)lround(M_PI*(R*R - rc*rc)*om/(2*w0)), nl = Nc + Nt;
  double g = 1.0; for (int t = 0; t < 100; ++t) g = pow(1 + g, 0.2);   // root of g^5 = g + 1
  double al[4]; for (int a = 0; a < 4; ++a) al[a] = fmod(pow(1/g, a + 1), 1.0);
  const double q1 = 0.7548776662466927, q2 = 0.5698402909980532; auto fr = [](double x) { return x - floor(x); };
  Set S; S.nfam = nt; S.ln.resize(nl); std::vector<std::vector<Seg>> G(nl); std::vector<std::vector<double>> L(nl);
  if (lay == 4 && (npsi < 4 || npsi%4 || npt < 2 || npt%2 || lock < 1 || nc%lock)) { std::fprintf(stderr, "ray_trk: npsi, nta multiples of 4, nc of lock\n"); std::exit(1); }
  std::vector<double> yp(nt), wp(nt);
  auto corep = [&](int ag, int qf) { const int h = npsi/4; const double ya = rc*rc*lock*(ag + (double)qf/h)/nc, yb = std::min(rc*rc*lock*(ag + (qf + 1.0)/h)/nc, rc*rc), r1 = M.rf[1];
    if (!vol) return lock*(ag + (qf + 0.5)/h)/nc;
    auto Q = [&](double y) { return pow(r1*r1 - y, 1.5) - pow(std::max(0.0, rc*rc - y), 1.5); }; const double cm = 2*(Q(ya) - Q(yb))/(3*(yb - ya)); double lo = ya, hi = yb;
    for (int t = 0; t < 80; ++t) { const double y = 0.5*(lo + hi); (sqrt(r1*r1 - y) - sqrt(std::max(0.0, rc*rc - y)) < cm ? lo : hi) = y; } return 0.5*(lo + hi)/(rc*rc); };
  // nt_ = -1: a family for each shell, nta/4 lines and their images in the phi mirror; p^2 in nta/4 equal
  // layers of the shell, in an order and with starts in the cell that follow a low-discrepancy sequence; one weight a family, from the volumes.
  // The theta mirror: a row and its image about the wedge's middle hold each other's mirrored starts (a middle row: the cell's centre).  All
  // starts at the centre would hold it too, but bias the light at the edge of a shadow by some %
  // nt_ <= 0: the azimuths turn inside their strata from family to family (v, then 1 - v, both mirrors in each family): a cell sees the light
  // near its horizon along several families, whose azimuths would else all be the same few
  auto turn = [&](int f) { const double v = fr(0.5 + 0.6180339887498949*(f/2)); return (f & 1) ? 1 - v : v; };
  const int nl4 = std::max(1, npt/2); const double g1 = 0.8191725133961645, g2 = 0.6710436067037893, g3 = 0.5497004779019703;
  auto tanp = [&](int k, int id) { const double z = fr(0.5 + g1*(k*nl4 + id)); int rk = 0; for (int q = 0; q < nl4; ++q) rk += fr(0.5 + g1*(k*nl4 + q)) < z;
    return M.rf[k]*M.rf[k] + (rk + 0.5)/nl4*(M.rf[k+1]*M.rf[k+1] - M.rf[k]*M.rf[k]); };
  if (vol) { const int N = M.n1, h = npsi/4, na = nc/lock;
    auto ch = [&](int i, double y) { return sqrt(std::max(0.0, M.rf[i+1]*M.rf[i+1] - y)) - sqrt(std::max(0.0, M.rf[i]*M.rf[i] - y)); };   // half chord
    std::vector<double> V(N); for (int i = 0; i < N; ++i) V[i] = 2*(pow(M.rf[i+1],3) - pow(M.rf[i],3))/3;   // the sum over the rings of d(p^2) x half chord
    for (int ag = 0; ag < na; ++ag) for (int qf = 0; qf < h; ++qf) { const double y = rc*rc*corep(ag, qf); for (int i = 0; i < N; ++i) V[i] -= rc*rc/(na*h)*ch(i, y); }
    if (!pair) { for (int k = 0; k < nt; ++k) { double c = 0; for (int q = 0; q < nl4; ++q) c += ch(k, tanp(k, q))/nl4; const double w = V[k]/c;
        if (!(w > 0)) { std::fprintf(stderr, "ray_trk: shell %d full of core and inner lines\n", k); std::exit(1); }
        for (int q = 0; q < nl4; ++q) { const double y = tanp(k, q); for (int i = k; i < N; ++i) V[i] -= w/nl4*ch(i, y); } wp[k] = w/(R*R - rc*rc); } }
    else for (int k = 0; k < nt; ++k) { const int i = 2*k; const double y0 = M.rf[i]*M.rf[i], y1 = M.rf[i+1]*M.rf[i+1]; double y = 0.5*(y0 + y1);
      if (i + 1 < N) { double lo = y0, hi = y1; for (int t = 0; t < 100; ++t) { y = 0.5*(lo + hi); (ch(i+1, y)*V[i] < V[i+1]*ch(i, y) ? lo : hi) = y; } }
      const double w = V[i]/ch(i, y); for (int q = 0; q < N; ++q) V[q] -= w*ch(q, y);
      if (!(w > 0) || (i + 1 < N && fabs(V[i+1]) > 1e-9*w*ch(i+1, y))) { std::fprintf(stderr, "ray_trk: no line pair holds the volumes of shells %d, %d: more core lines (ray_trk_nc)\n", i, i + 1); std::exit(1); }
      yp[k] = (y - rc*rc)/(R*R - rc*rc); wp[k] = w/(R*R - rc*rc); } }
  std::vector<std::thread> T;
  for (int t = 0; t < nthr; ++t) T.emplace_back([&, t]() { std::vector<Raw> a, b;
    for (int l = t; l < nl; l += nthr) { Line &ln = S.ln[l]; const int core = l < Nc, q0 = core ? l : l - Nc; double u4[4], wst = 1;
      if (!lay) { for (int c = 0; c < 4; ++c) u4[c] = fr(0.5 + (q0 + 1)*al[c]); }
      else { const int fam = q0/ncol, col = q0%ncol, jj = col/m, kk = col%m, np = core ? npsi : npt, a0 = fam/np, q = fam%np, f0 = fam + (core ? 0 : nc*npsi);
        const double z = jj*q1 + kk*q2 + f0*0.6180339887498949, z2 = jj*q2 + kk*0.8191725133961645 + f0*0.4142135623730951;
        u4[0] = (a0 + ((lay == 2 || lay == 3) ? fr(z) : 0.5))/(core ? nc : nt); u4[1] = (q + (lay == 3 ? fr(z2) : ((a0 & 1) ? 0.75 : 0.25)))/np;
        u4[2] = (M.cf[0] - (M.cf[jj] + fr(0.5 + q1*f0)*(M.cf[jj+1] - M.cf[jj])))/(M.cf[0] - M.cf[M.n2]); u4[3] = (kk + fr(0.5 + q2*f0))/m;
        if (lay == 4) {   // strict: ONE set (p, psi, offset in units of the cell) for every surface cell; psi strata in mirror
          const int h = core ? npsi/4 : npt/2; int qf = q, st = 0, sf = 0;   // pairs with mirrored offsets: no net lateral bias
          if (core) { if (q >= npsi/2) { qf = npsi - 1 - q; sf = 1; } if (qf >= npsi/4) { qf = npsi/2 - 1 - qf; st = 1; } } else if (q >= h) { qf = npt - 1 - q; sf = 1; }
          const int lck = core ? lock : 1, ag = a0/lck, fb = ag*lck*h + qf + (core ? 0 : nc*(npsi/4)); double oj = fr(0.5 + q1*fb), ok = fr(0.5 + q2*fb); if (st) oj = 1 - oj; if (sf) ok = 1 - ok; if (core && lck > 1) { const double lo = (a0%lck + 0.5)/lck; oj = fr(oj + (st ? -lo : lo)); ok = fr(ok + (sf ? -lo : lo)); } if (!core) oj = ok = 0.5;   // the pairs start at the cell centre: both mirrors hold
          u4[1] = (q + 0.5)/np;
          if (vol) { double x = (qf + turn(core ? ag : a0))/np; if (st) x = 0.5 - x; if (sf) x = 1 - x; u4[1] = x; }
          // p steps inside its stratum from one folded psi to the next (still one set for all cells): h times finer in p.
          // tangent strata: borders ((a/nt)^1.5) of the way from the cut to the top, thin ones next to the cut
          const double sb = (qf + 0.5)/h; if (core) { u4[0] = corep(ag, qf); } else if (pair) { u4[0] = yp[a0]; wst = wp[a0]*nt; }
          else if (vol) { u4[0] = (tanp(a0, qf) - rc*rc)/(R*R - rc*rc); wst = wp[a0]*nt; } else { const double y0 = pow((double)a0/nt, 1.5), y1 = pow((a0 + 1.0)/nt, 1.5); u4[0] = y0 + sb*(y1 - y0); wst = (y1 - y0)*nt; }
          int FL = 1;
          if (!M.f.empty()) { FL = M.lf; if (!FL) { const double p = core ? 0 : sqrt(rc*rc + (R*R - rc*rc)*u4[0]); int i = 0; while (M.rf[i+1] <= p) ++i; FL = M.f[i]; for (; i < M.n1; ++i) FL = std::min(FL, M.f[i]); }
            if (jj%FL || kk%FL) { ln.ns = 0; ln.wd = 0; continue; } wst *= FL; }
          if (vol && !pair && !core && 2*jj + FL != M.n2) { const int id = a0*nl4 + qf; oj = fr(0.5 + g2*id); ok = fr(0.5 + g3*id); if (sf) ok = 1 - ok;
            if (2*jj + FL > M.n2) { oj = 1 - oj; ok = 1 - ok; } }   // (a line runs both ways: its theta image is the phi image of the start turned by half a turn)
          u4[3] = (kk + ok*FL)/m;
          // (w: the cell's own solid angle)
          wst *= (M.cf[jj] - M.cf[jj+FL])*M.n2/(M.cf[0] - M.cf[M.n2]); u4[2] = (M.cf[0] - (M.cf[jj] + oj*(M.cf[jj+FL] - M.cf[jj])))/(M.cf[0] - M.cf[M.n2]); } }
      const double p2 = core ? rc*rc*u4[0] : rc*rc + (R*R - rc*rc)*u4[0], psi = (core ? 2 : 1)*M_PI*u4[1], cth = M.cf[0] + u4[2]*(M.cf[M.n2] - M.cf[0]);
      const double th = acos(cth), ph = u4[3]*m*M.dp, p = sqrt(p2); int j = (int)((th - M.ta)/M.dt), k0 = (int)(u4[3]*m); j = std::min(std::max(j, 0), M.n2 - 1);
      const double mu = core ? sqrt(1 - p2/(rc*rc)) : 0.0, sm = sqrt(1 - mu*mu); double u[3] = {mu, sm*cos(psi), sm*sin(psi)}, v[3] = {-u[0], -u[1], -u[2]};
      a.clear(); b.clear(); int i = 0; if (!core) { while (M.rf[i+1] <= p) ++i; }
      j /= M.F(i); k0 /= M.F(i);
      if (!March(M, core ? rc : p, th, ph, i, j, k0, u, a, ln.ue[1])) { std::fprintf(stderr, "line fell below the cut\n"); std::exit(1); }
      if (!core) { if (!March(M, p, th, ph, i, j, k0, v, b, ln.ue[0])) { std::fprintf(stderr, "tangent below the cut\n"); std::exit(1); }
        std::vector<Raw> c; for (int q = (int)b.size() - 1; q >= 0; --q) { Raw r = b[q]; std::swap(r.x, r.e); for (int z = 0; z < 3; ++z) { std::swap(r.xi[z], r.xi[z+3]); const double q0 = r.fe[z]; r.fe[z] = -r.fx[z]; r.fx[z] = -q0; } for (double &z : r.n) z = -z; c.push_back(r); }
        Raw &mm = c.back(); mm.l += a[0].l; mm.x = a[0].x; for (int z = 3; z < 6; ++z) mm.xi[z] = a[0].xi[z]; for (int q = 0; q < 3; ++q) { mm.n[q] = a[0].n[q]; mm.fx[q] = a[0].fx[q]; } for (size_t q = 1; q < a.size(); ++q) c.push_back(a[q]); a.swap(c); a[0].e = 1; }
      else { a[0].e = 0; for (int q = 0; q < 3; ++q) ln.ue[0][q] = v[q]; }
      ln.ns = a.size(); ln.core = core; ln.j0 = j; ln.k0 = k0; ln.wd = (core || !lay) ? M_PI*rc*rc*om/Nc : M_PI*(R*R - rc*rc)*om/(2.0*Nt); ln.wd *= wst; ln.w = ln.wd; for (int q = 0; q < 3; ++q) ln.n0[q] = u[q];
      for (auto &r : a) { Seg s; s.i = r.i; s.j = r.j; const int nk = M.n3/M.F(r.i); s.dk = ((r.k%nk) + nk)%nk; s.xf = r.x; s.xb = r.e; s.len = r.l; for (int q = 0; q < 3; ++q) { s.n[q] = r.n[q]; s.fe[q] = r.fe[q]; s.fx[q] = r.fx[q]; } for (int q = 0; q < 6; ++q) s.xi[q] = r.xi[q]; G[l].push_back(s); L[l].push_back(r.l); } } });
  for (auto &t : T) t.join();
  if (!M.f.empty()) {   // (the starts left out)
    int q = 0, c = 0; for (int l = 0; l < nl; ++l) { if (!S.ln[l].ns) continue; c += S.ln[l].core; if (q != l) { S.ln[q] = S.ln[l]; G[q].swap(G[l]); L[q].swap(L[l]); } ++q; }
    S.ln.resize(q); G.resize(q); L.resize(q); nl = q; Nc = c; }
  size_t n = 0; for (int l = 0; l < nl; ++l) { S.ln[l].s0 = n; n += G[l].size(); } S.sg.reserve(n); S.wl.reserve(n);
  for (int l = 0; l < nl; ++l) { S.sg.insert(S.sg.end(), G[l].begin(), G[l].end()); S.wl.insert(S.wl.end(), L[l].begin(), L[l].end()); }
  S.nc = Nc; return S;
}
}  // namespace trk
}  // namespace radvet
#endif  // RAD_VET_CLOSURE_RAYS_SC_TRK_GEO_HPP_
