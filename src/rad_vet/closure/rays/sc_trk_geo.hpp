//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_trk_geo.hpp
//! \brief rad_vet/ray_trk: the line tables (host only; port of
//! tests/vet_clean/unit/ray_trk/trk_geo.hpp, with the directions in the cells' and faces'
//! own frames).
//! A line = (impact parameter p, azimuth psi, place on the sphere).  Which p, psi and weights: Build, from the
//! radii alone, one for every sphere.  Where a line starts and the cells it meets: the mesh's (Mesh: spherical
//! polar; MeshCs: the cubed sphere).  Its symmetries make the images, so a table holds the starts in one phi step
//! of the coarsest layer, or in one quarter of one panel
#ifndef RAD_VET_CLOSURE_RAYS_SC_TRK_GEO_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_TRK_GEO_HPP_
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <map>
#include <thread>
#include <utility>
#include <vector>
#include "athena.hpp"
#include "coordinates/cubed_sphere.hpp"
namespace radvet {
namespace trk {
struct Mesh { int n1, n2, n3; double ta, dt, dp; std::vector<double> rf, tf, cf;   // faces: r, theta, cos(theta)
  int wt[2] = {0, 0};   // the theta ends: 0 periodic, 1 mirror, 2 pole (no face)
  // layers (empty: none): shell i's cells are f[i] x f[i] lateral cells of this mesh, the finest one; j, k of a crossing
  // count shell i's own cells.  A line starts once for each cell of the finest layer it meets
  std::vector<int> f;
  int m = 1;   // the coarsest layer's f: the phi step of one lane
  int F(int i) const { return f.empty() ? 1 : f[i]; }
  struct Pt { double th, ph; };
  // the surface cells that start lines, their solid angle, a cell's share of it (over 1/Cols, for FL cells along phi)
  int Cols() const { return n2*m; }
  double Om() const { return (cf[0] - cf[n2])*dp*m; }
  void Col(int c, int &j, int &k) const { j = c/m; k = c%m; }
  double Share(int j, int, int FL) const { return (cf[j] - cf[j+FL])*n2/(cf[0] - cf[n2]); }
  // of c neighbouring columns the q-th starts a line for them all: is it (j, k), and their share; which of two pairs it is of
  int Neigh(int FL, int c) const { while (c > 1 && (n2/FL) % c) { c /= 2; } return c; }
  bool Kept(int j, int k, int FL, int c, int q, double &w) const { const int u = j/FL; if (u % c != q) { return false; } w = Share(u/c*c*FL, k, c*FL); return true; }
  int Pair(int j, int, int FL, int c) const { return ((j/(FL*c) + 1)/2)&1; }   // (0 1 1 0: the theta mirror holds)
  // a start in the FL x FL cells from (j, k) on at the shares oj, ok of their solid angle, and the finest cell there
  Pt Begin(int &j, int &k, double oj, double ok, int FL) const {
    const double u2 = (cf[0] - (cf[j] + oj*(cf[j+FL] - cf[j])))/(cf[0] - cf[n2]), u3 = (k + ok*FL)/m, th = acos(cf[0] + u2*(cf[n2] - cf[0]));
    j = std::min(std::max((int)((th - ta)/dt), 0), n2 - 1); k = (int)(u3*m); return {th, u3*m*dp}; }
  // a slot's cell in lane 0, and a place there (x2, x3: Raw::xi's)
  void Cell(int i, int c, int &j, int &k) const { const int u = m/F(i); j = c/u; k = c%u; }
  inline Pt Place(int i, int j, int k, double x2, double x3) const;
  // a crossing's slot in its shell and its lane
  void Slot(int i, int j, int k, int, int &c, int &l) const { const int nk = n3/F(i), u = m/F(i), q = ((k%nk) + nk)%nk; c = j*u + q%u; l = q/u; } };
// the volume centre of a cell in theta
inline double ThetaV(const double t0, const double t1) { return t1 - t0 < 1e-3 ? 0.5*(t0 + t1) : (sin(t1) - t1*cos(t1) - sin(t0) + t0*cos(t0))/(cos(t0) - cos(t1)); }
inline Mesh::Pt Mesh::Place(int i, int j, int k, double x2, double x3) const { const double d = dt*F(i), t0 = ta + j*d; return {ThetaV(t0, t0 + d) + 0.5*x2*d, (k + 0.5 + 0.5*x3)*dp*F(i)}; }
struct Seg { short i, j; int dk; unsigned char xf, xb; float len, n[3], xi[6], fe[3], fx[3]; };   // j: the slot in shell i, dk: lane 0's lane there; n: in the cell centre's frame; fe, fx: in the frame of the face entered, left
          // xf, xb: face left through forward /
                                                                                       // backward (0 r-,1 r+,2 t-,3 t+,4 p-,5 p+)
struct Line { int64_t s0; int id, ns, core, e[2][3]; double wd, ue[2][3], xe[2][2], at[3], r, u[3], y = 0, y0 = 0, y1 = 0; int c0[3], to[2]; };   // s0: its first segment in the set's; id: its place in
              // Build's order; e: shell, slot, lane of its first and last cell; wd = p dp dpsi domega (one direction); ue: the
              // direction of travel out of the start, the end (at that place); xe: the place in the cell's face there.
              // core: 1 from the base, 0 tangent; merged lines (Merge) start on a rung: 2 one of the disc's, 3 a tangent's.
              // at, r, u, c0: the start, its direction, its cell i, j, k; to: the merged line (id) that takes the light at the
              // start, the end (-1: none)
// where lines are merged on their way out: the faces of the shells in on, from the lowest one (f0) on; a line within um of
// the horizon goes on whole
// thin: below shell thin a family of tangents (two shells, one p) keeps one of its pairs of azimuths, the next one in
// the next family, at the family's weight: far below the first rung the light is that of the
// source nearby
// base: the mesh's shell that is shell 0 here (even).  hang > 0: the core lines hang on the sphere of face hang: their strata
// are p^2 over its radius^2, up to the base's p, and they start in its cells, followed down to the base.  With the tangent
// families numbered from the mesh's shell 0 a line then is the same one for every base below its own p: a moved base makes
// lines longer or shorter, draws none anew, and shifts light only by the few lines between the two bases
// bal: as many lines at 90 deg - psi as at psi: every other one of the core lines that share p and psi, and of the
// tangent columns every other pair.  Then K_tt = K_pp in a shell's mean of any light that depends on mu alone (a tangent
// family's partner used to be the next shell's, which a cell meets with another weight: K_tt - K_pp was 2-6e-2 of J)
// col: a tangent family starts in one of col neighbouring columns, with the solid angle of them all, the next family in
// another one (a line runs through dozens of cells about its tangent shell)
// ccol: the same for the lines from the base: first the lock's places of one direction go to different columns, then the
// directions
// fam: one family of tangents for fam shells (the mesh's shells fam q .. on), tangent to the lowest; its weight fills their
// volume together (at 2/3 of that shell's r^2 it fills it as much as the next), a cell's scale does the rest.  mix: the lock's lines of a stratum have a p and an azimuth of their own
// (else lock starts of one direction).  Both leave one set for every column
struct Rungs { std::vector<char> on; int f0 = -1, nc = 0, npsi = 0, nz = 0, thin = 0, base = 0, hang = 0, own = 0, bal = 0, col = 1, ccol = 1, fam = 0, mix = 0, band = 0; double fd = 0, um = 0, da = 0, dl = 0; std::vector<int> edge;
  bool Stops(int f, int core, double mu) const { return f0 >= 0 && on[f] && core != 2 && mu > um; } };
struct Set { std::vector<Line> ln; std::vector<Seg> sg; std::vector<double> wl; };

// a line left cell (i, j, k) by no face of it: stop, its directions and lengths would be wrong from here on
inline void Inside(const bool in, const int i, const int j, const int k) { if (!in) { std::fprintf(stderr, "### FATAL ERROR ray_trk: a line left cell (shell %d, slot %d, lane %d) without meeting a face\n", i, j, k); std::exit(1); } }
// one half line from (r0, th0, ph0) along the local direction u = (r,theta,phi): appends segments until the top (or the cut)
struct Raw { int i, j, k, a; int x, e; double l, n[3], xi[6], fe[3], fx[3]; };   // xi: place in the cell (r, theta, phi; -1..1 about the volume centre) where the line enters, leaves
inline bool March(const Mesh &M, double r0, const Mesh::Pt &p0, int i, int j, int k, const double u0[3], std::vector<Raw> &out, double *ue, const Rungs &g_, int core) {
  double u[3] = {u0[0], u0[1], u0[2]}, r = r0, th = p0.th, ph = p0.ph; int ent = -1;
  double X[3], n[3], tz = 0;
  auto set = [&]() { double st = sin(th), ct = cos(th), sp = sin(ph), cp = cos(ph);
    double er[3] = {st*cp, st*sp, ct}, et[3] = {ct*cp, ct*sp, -st}, ef[3] = {-sp, cp, 0};
    for (int a = 0; a < 3; ++a) { X[a] = r*er[a]; n[a] = u[0]*er[a] + u[1]*et[a] + u[2]*ef[a]; } tz = X[0]*n[1] - X[1]*n[0]; };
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
      const double cr = c*sqrt(r2), A = n[2]*n[2] - c*c, B = X[2]*n[2] - c*c*b, C = (X[2] - cr)*(X[2] + cr);
      // (B^2 - A C with c^2 taken out by hand: near the equator the two products agree to all digits)
      const double D = c*c*(r2*n[2]*n[2] + X[2]*(X[2] - 2*b*n[2]) - c*c*p2);
      if (D < 0) continue;   // (A = 0: q/A infinite, the other root stands)
      const double sD = sqrt(D), q = -(B + (B >= 0 ? sD : -sD)); double rt[2] = {q/A, q != 0 ? C/q : 1e300};
      for (double t : rt) { if (!(t > eps) || t > 1e290) continue; const double z = X[2] + t*n[2]; if (z*c < 0) continue;
        const double rr = sqrt(r2 + 2*t*b + t*t); if (sg*(n[2] - c*(b + t)/rr) <= 0) continue; if (ent == f && t < 1e-9*r0) continue; cand(t, f); }
    }
    // the phi face ahead: a line turns one way about the axis (tz from its start: at the axis its digits are noise) and
    // meets a face's half plane, not the half beyond the axis (nm of the turn's sign); so a line on the axis turns half round
    { const int f = tz > 0 ? 5 : 4; const double pf = (k + (f == 5))*(M.dp*F);
      const double m0 = -sin(pf), m1 = cos(pf), nm = n[0]*m0 + n[1]*m1; if (f == 5 ? nm > 0 : nm < 0) { const double t = -(X[0]*m0 + X[1]*m1)/nm; if (t > eps) cand(t, f); } }
    if (x < 0) { std::fprintf(stderr, "no exit\n"); std::exit(1); }
    Raw R; R.i = i; R.j = j; R.k = k; R.a = 0; R.x = x; R.e = ent; R.l = s;
    comp(tvc(j), (k + 0.5)*(M.dp*F), R.n); face(ent < 0 ? 0 : ent, R.fe); face(x, R.fx);
    loc(R.xi); for (int a = 0; a < 3; ++a) X[a] += s*n[a];
    loc(R.xi + 3); out.push_back(R);
    // (its end lies in the cell: a missed face would carry it on in the wrong one)
    { const double r = sqrt(X[0]*X[0] + X[1]*X[1] + X[2]*X[2]), tol = 1e-9*r, p0 = k*(M.dp*F), p1 = (k + 1)*(M.dp*F); const double *cf = M.cf.data();
      Inside(r - M.rf[i] > -tol && M.rf[i+1] - r > -tol && cf[j*F]*r - X[2] > -tol && X[2] - cf[(j + 1)*F]*r > -tol &&
             cos(p0)*X[1] - sin(p0)*X[0] > -tol && sin(p1)*X[0] - cos(p1)*X[1] > -tol, i, j, k); }
    if (x == 1) { if (++i == M.n1 || (g_.f0 >= 0 && g_.on[i] && g_.Stops(i, core, (X[0]*n[0] + X[1]*n[1] + X[2]*n[2])/sqrt(X[0]*X[0] + X[1]*X[1] + X[2]*X[2])))) { if (ue) comp(atan2(sqrt(X[0]*X[0] + X[1]*X[1]), X[2]), atan2(X[1], X[0]), ue); return true; } ent = 0; }
    if (x == 0) { if (--i < 0) { if (ue) comp(atan2(sqrt(X[0]*X[0] + X[1]*X[1]), X[2]), atan2(X[1], X[0]), ue); return false; } ent = 1; }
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
// The cubed sphere's lanes: the 24 rotations of the cube.  Lane g = 4 p + q takes the quarter xi, eta > 0 of a panel
// to the quarter q of panel p (q quarter turns about its middle): L[g] has as columns the images of the quarter's own
// axes (a along xi, b along eta, n outwards), its cells j, k counted from the panel's middle to its edges
struct CsLanes {
  double L[24][3][3]; unsigned char mul[24][24], div[24][24]; int over[4];   // over: the lane beside a lane through its
  // quarter's xi-, xi+, eta-, eta+ side (from the right: lane a's is mul[a][over])
  int Find(const double (&Q)[3][3]) const { for (int g = 0; g < 24; ++g) { double d = 0; for (int a = 0; a < 9; ++a) d += fabs(Q[a/3][a%3] - L[g][a/3][a%3]); if (d < 1e-9) return g; }
    std::fprintf(stderr, "ray_trk: no such rotation of the cube\n"); std::exit(1); }
  CsLanes() {
    for (int p = 0; p < 6; ++p) { Real a[3], b[3], n[3]; cubed_sphere::PanelFrame(p, a, b, n);
      for (int q = 0; q < 4; ++q) for (int c = 0; c < 3; ++c) { const double x[4] = {a[c], b[c], -a[c], -b[c]};
        L[4*p+q][c][0] = x[q]; L[4*p+q][c][1] = x[(q+1)%4]; L[4*p+q][c][2] = n[c]; } }
    // R_g = L_g L_0^T: the images of images
    for (int a = 0; a < 24; ++a) for (int d = 0; d < 24; ++d) { double Q[3][3];
      for (int r = 0; r < 3; ++r) for (int c = 0; c < 3; ++c) { Q[r][c] = 0; for (int x = 0; x < 3; ++x) for (int y = 0; y < 3; ++y) Q[r][c] += L[a][r][x]*L[0][y][x]*L[d][y][c]; }
      mul[a][d] = Find(Q); }
    for (int a = 0; a < 24; ++a) for (int d = 0; d < 24; ++d) div[mul[a][d]][d] = a;
    for (int f = 0; f < 4; ++f) { double Q[3][3]; for (int c = 0; c < 3; ++c) { const double e[3] = {L[0][c][0], L[0][c][1], L[0][c][2]};
        const double x[4][3] = {{e[1], -e[0], e[2]}, {e[1], e[2], e[0]}, {-e[1], e[0], e[2]}, {e[2], e[0], e[1]}};   // the neighbour quarter's a, b, n
        for (int d = 0; d < 3; ++d) Q[c][d] = x[f][d]; }
      over[f] = Find(Q); } }
};
struct MeshCs { int n1, n2, n3; std::vector<double> rf, tn; std::vector<int> f; int N2 = 0; double h = 0;   // N2: the finest layer's cells
  // from a panel's middle to its edge, h their angle, tn the tangents of their faces
  static const CsLanes &Lanes() { static const CsLanes l; return l; }
  int F(int i) const { return f.empty() ? 1 : f[i]; }
  struct Pt { double x[3]; };   // on the unit sphere, in the quarter's axes a, b, n
  double Solid(int j, int k, int n) const { return cubed_sphere::GnomonicSolidAngle(tn[j], tn[j+n], tn[k], tn[k+n]); }
  int Cols() const { return N2*N2; }
  double Om() const { return 4*M_PI/24; }
  void Col(int c, int &j, int &k) const { j = c/N2; k = c%N2; }
  double Share(int j, int k, int FL) const { return Solid(j, k, FL)*Cols()/Om()/FL; }
  int Neigh(int FL, int c) const { while (c > 1 && (N2/FL) % c) { c /= 2; } return c; }
  bool Kept(int j, int k, int FL, int c, int q, double &w) const { const int u = k/FL; if ((u + j/FL) % c != q) { return false; }
    w = 0; for (int z = 0; z < c; ++z) { w += Share(j, (u/c*c + z)*FL, FL); } return true; }
  int Pair(int j, int k, int FL, int c) const { return ((j/FL + 1)/2 + (k/(FL*c) + 1)/2)&1; }
  Pt Begin(int &j, int &k, double oj, double ok, int FL) const {   // the shares: of the cells below xi, then below eta on that line
    const double x0 = tn[j], x1 = tn[j+FL], y0 = tn[k], y1 = tn[k+FL], om = Solid(j, k, FL); double a = x0, b = x1;
    for (int t = 0; t < 60; ++t) { const double m = 0.5*(a + b); (cubed_sphere::GnomonicSolidAngle(x0, m, y0, y1) < oj*om ? a : b) = m; }
    const double x = 0.5*(a + b); auto P = [&](double y) { return y/sqrt(1 + x*x + y*y); }; const double p0 = P(y0), p1 = P(y1); a = y0; b = y1;
    for (int t = 0; t < 60; ++t) { const double m = 0.5*(a + b); (P(m) - p0 < ok*(p1 - p0) ? a : b) = m; }
    const double y = 0.5*(a + b), n = 1/sqrt(1 + x*x + y*y);
    while (j + 1 < N2 && tn[j+1] <= x) ++j;
    while (k + 1 < N2 && tn[k+1] <= y) ++k;
    return {{x*n, y*n, n}}; }
  void Slot(int i, int j, int k, int a, int &c, int &l) const { c = j*(N2/F(i)) + k; l = a; }
  void Cell(int i, int c, int &j, int &k) const { const int q = N2/F(i); j = c/q; k = c%q; }
  // the angle at the place x in cell c, w wide, of the row whose middle is v (March's put, the other way)
  static double Angle(int c, double x, double v, double w) { const double m = (c + 0.5)*w, a = tan(m), b = tan(v); return m + w*w/12*(2*a - 3*a*(1 + a*a)/(1 + a*a + b*b)) + 0.5*x*w; }
  Pt Place(int i, int j, int k, double x2, double x3) const { const double w = h*F(i), x = tan(Angle(j, x2, (k + 0.5)*w, w)), y = tan(Angle(k, x3, (j + 0.5)*w, w)), q = 1/sqrt(1 + x*x + y*y); return {{x*q, y*q, q}}; }
  // a cell's frame: r at its middle, the mean normal of its xi faces (level with r), their cross product; a face's
  // (f = 2 .. 5): r at its middle, its normal (towards larger xi or eta) and the third one, near xi, eta in this order.
  // j, k of F x F finest cells
  void Frame(int f, int j, int k, int F, double (&e)[3][3]) const { const double u = h*F, x = u*(j + (f == 2 ? 0.0 : f == 3 ? 1.0 : 0.5)), y = u*(k + (f == 4 ? 0.0 : f == 5 ? 1.0 : 0.5));
    double *r = e[0], *t = e[1], *z = e[2]; r[0] = tan(x); r[1] = tan(y); r[2] = 1; const double q = 1/sqrt(r[0]*r[0] + r[1]*r[1] + 1); for (int a = 0; a < 3; ++a) r[a] *= q;
    auto cross = [](const double *a, const double *b, double *c) { for (int d = 0; d < 3; ++d) c[d] = a[(d+1)%3]*b[(d+2)%3] - a[(d+2)%3]*b[(d+1)%3]; };
    if (f < 4) { t[0] = cos(x); t[1] = 0; t[2] = -sin(x); cross(r, t, z); } else { z[0] = 0; z[1] = cos(y); z[2] = -sin(y); cross(z, r, t); } }
};

inline bool March(const MeshCs &M, double r0, const MeshCs::Pt &p0, int i, int j, int k, const double u0[3], std::vector<Raw> &out, double *ue, const Rungs &g_, int core) {
  const CsLanes &G = MeshCs::Lanes(); int g = 0, ent = -1; double X[3], n[3], e[3][3]; const double *x = p0.x;
  {   // the start's direction: about r there, from the cell's xi normal turned level
    double t[3] = {x[2], 0, -x[0]}; const double q = 1/sqrt(t[0]*t[0] + t[2]*t[2]); for (double &a : t) a *= q;
    for (int a = 0; a < 3; ++a) { const int b = (a + 1)%3, c = (a + 2)%3; X[a] = r0*x[a]; n[a] = u0[0]*x[a] + u0[1]*t[a] + u0[2]*(x[b]*t[c] - x[c]*t[b]); } }
  auto dot = [](const double (&e)[3][3], const double *v, double *q) { for (int a = 0; a < 3; ++a) q[a] = e[a][0]*v[0] + e[a][1]*v[1] + e[a][2]*v[2]; };
  // an angle's place in the cell, in half cells from its volume centre on: the middle + w^2/12 d ln(solid angle per
  // d xi d eta)/d xi
  auto put = [](const int c, const double u, const double v, const double w) { const double m = (c + 0.5)*w, a = tan(m), b = tan(v);
    return 2*(u - m - w*w/12*(2*a - 3*a*(1 + a*a)/(1 + a*a + b*b)))/w; };
  auto loc = [&](double *q) { const double a = M.rf[i], b = M.rf[i+1], hr = b - a, m = 0.5*(a + b), rv = m*(1 + hr*hr/(6*m*m))/(1 + hr*hr/(12*m*m)), w = M.h*M.F(i);
    q[0] = 2*(sqrt(X[0]*X[0] + X[1]*X[1] + X[2]*X[2]) - rv)/hr; q[1] = put(j, atan2(X[0], X[2]), (k + 0.5)*w, w); q[2] = put(k, atan2(X[1], X[2]), (j + 0.5)*w, w); };
  auto way = [&](double *ue) { double z[3], y[3]; const double r = sqrt(X[0]*X[0] + X[1]*X[1] + X[2]*X[2]), q = 1/sqrt(X[0]*X[0] + X[2]*X[2]); for (int a = 0; a < 3; ++a) z[a] = X[a]/r;
    const double t[3] = {X[2]*q, 0, -X[0]*q}; for (int a = 0; a < 3; ++a) y[a] = z[(a+1)%3]*t[(a+2)%3] - z[(a+2)%3]*t[(a+1)%3];
    for (int a = 0; a < 3; ++a) ue[a] = 0; for (int a = 0; a < 3; ++a) { ue[0] += z[a]*n[a]; ue[1] += t[a]*n[a]; ue[2] += y[a]*n[a]; } };   // the direction in the frame of r, xi here
  for (int it = 0; it < 100000; ++it) {
    const double b = X[0]*n[0] + X[1]*n[1] + X[2]*n[2], r2 = X[0]*X[0] + X[1]*X[1] + X[2]*X[2], p2 = r2 - b*b; const int F = M.F(i), nh = M.N2/F; double s = 1e300; int x = -1;
    auto cand = [&](double q, int f) { if (q < 0) q = 0; if (q < s) { s = q; x = f; } };
    { double q = M.rf[i+1]*M.rf[i+1] - p2; if (q > 0) cand(-b + sqrt(q), 1); double qi = M.rf[i]*M.rf[i] - p2; if (qi > 0 && b < 0 && ent != 0) cand(-b - sqrt(qi), 0); }
    for (int d = 0; d < 2; ++d) for (int u = 0; u < 2; ++u) {   // the four side planes, all through the centre
      const double t = M.tn[((d ? k : j) + u)*F], v = n[d] - t*n[2]; if ((u ? v : -v) > 0 && ent != 2 + 2*d + u) cand(-(X[d] - t*X[2])/v, 2 + 2*d + u); }
    if (x < 0) { std::fprintf(stderr, "no exit\n"); std::exit(1); }
    Raw R; R.i = i; R.j = j; R.k = k; R.a = g; R.x = x; R.e = ent; R.l = s;
    M.Frame(0, j, k, F, e); dot(e, n, R.n); M.Frame(ent < 2 ? 0 : ent, j, k, F, e); dot(e, n, R.fe); M.Frame(x < 2 ? 0 : x, j, k, F, e); dot(e, n, R.fx);
    loc(R.xi); for (int a = 0; a < 3; ++a) X[a] += s*n[a];
    loc(R.xi + 3); out.push_back(R);
    { const double r = sqrt(X[0]*X[0] + X[1]*X[1] + X[2]*X[2]), tol = 1e-9*r;
      Inside(r - M.rf[i] > -tol && M.rf[i+1] - r > -tol && X[0] - M.tn[j*F]*X[2] > -tol && M.tn[(j + 1)*F]*X[2] - X[0] > -tol &&
             X[1] - M.tn[k*F]*X[2] > -tol && M.tn[(k + 1)*F]*X[2] - X[1] > -tol, i, j, k); }
    if (x == 1) { if (++i == M.n1 || (g_.f0 >= 0 && g_.on[i] && g_.Stops(i, core, (X[0]*n[0] + X[1]*n[1] + X[2]*n[2])/sqrt(X[0]*X[0] + X[1]*X[1] + X[2]*X[2])))) { if (ue) way(ue); return true; } ent = 0; }
    if (x == 0) { if (--i < 0) { if (ue) way(ue); return false; } ent = 1; }
    if (x < 2 && M.F(i) != F) { const int H = M.F(i);   // into another layer: its cell at this point
      if (H > F) { j /= H/F; k /= H/F; }
      else { const int q = F/H; const double w = M.h*H; j = j*q + std::min(std::max((int)floor(atan2(X[0], X[2])/w - j*q), 0), q - 1); k = k*q + std::min(std::max((int)floor(atan2(X[1], X[2])/w - k*q), 0), q - 1); } }
    if (x > 1) { const int d = (x - 2)/2, u = x & 1; int &c = d ? k : j; const int o = d ? j : k; ent = x ^ 1; c += u ? 1 : -1;
      if (c < 0 || c == nh) {   // into another quarter: its lane, its axes
        const int f = x - 2; double y[2][3]; for (int v = 0; v < 2; ++v) { const double *w = v ? n : X;
          if (f == 0) { y[v][0] = w[1]; y[v][1] = -w[0]; y[v][2] = w[2]; } if (f == 1) { y[v][0] = w[1]; y[v][1] = w[2]; y[v][2] = w[0]; }
          if (f == 2) { y[v][0] = -w[1]; y[v][1] = w[0]; y[v][2] = w[2]; } if (f == 3) { y[v][0] = w[2]; y[v][1] = w[0]; y[v][2] = w[1]; } }
        for (int a = 0; a < 3; ++a) { X[a] = y[0][a]; n[a] = y[1][a]; }
        g = G.mul[g][G.over[f]]; const int e0 = u ? nh - 1 : 0; j = d ? e0 : o; k = d ? o : e0; ent = x ^ 6; } }
  }
  std::fprintf(stderr, "track too long\n"); std::exit(1);
}

// Lines w = p dp dpsi domega, both ways along every one.  Every surface cell starts the same set: nc x npsi core strata
// (p^2, psi), whose p steps inside its stratum from one folded psi to the next, and nt x nta/2 tangent strata.
// nt_ > 0: strata in p.  nt_ = 0: the pairs.  One tangent family for two shells i, i+1: its tangent radius, in shell i, and its
// weight are the two numbers that make the lines' volume of both shells exact, solved from the inside out after the core lines
// and the inner families (a chord depends on p alone).  The core p: the chord in the first shell is the mean chord of the
// line's own ring in p^2, so that shell is exact too.  nta: azimuths of a tangent family over 2 pi (two half circles, one line both
// ways); lock: that many neighbouring core strata share p and psi and split the start cell (less F2 noise)
// me, nr: this rank makes the lines me, me + nr .. alone, the others' records are zeros
template <class M_>
void Trace(const M_ &M, Line &ln, const Rungs &g, std::vector<Raw> &a, std::vector<Raw> &b) {
  typename M_::Pt at; { double *x = reinterpret_cast<double *>(&at); for (size_t q = 0; q < sizeof(at)/sizeof(double); ++q) x[q] = ln.at[q]; }
  const double *u = ln.u, v[3] = {-u[0], -u[1], -u[2]}; const int i = ln.c0[0], j = ln.c0[1], k = ln.c0[2]; a.clear(); b.clear();
  if (!March(M, ln.r, at, i, j, k, u, a, ln.ue[1], g, ln.core)) { std::fprintf(stderr, "line fell below the cut\n"); std::exit(1); }
  if (ln.core == 0) { if (!March(M, ln.r, at, i, j, k, v, b, ln.ue[0], g, 0)) { std::fprintf(stderr, "tangent below the cut\n"); std::exit(1); }
    std::vector<Raw> c; for (int q = (int)b.size() - 1; q >= 0; --q) { Raw r = b[q]; std::swap(r.x, r.e); for (int z = 0; z < 3; ++z) { std::swap(r.xi[z], r.xi[z+3]); const double q0 = r.fe[z]; r.fe[z] = -r.fx[z]; r.fx[z] = -q0; } for (double &z : r.n) z = -z; c.push_back(r); }
    Raw &mm = c.back(); mm.l += a[0].l; mm.x = a[0].x; for (int z = 3; z < 6; ++z) mm.xi[z] = a[0].xi[z]; for (int q = 0; q < 3; ++q) { mm.n[q] = a[0].n[q]; mm.fx[q] = a[0].fx[q]; } for (size_t q = 1; q < a.size(); ++q) c.push_back(a[q]); a.swap(c); a[0].e = 1; }
  else { a[0].e = 0; for (int q = 0; q < 3; ++q) ln.ue[0][q] = v[q]; }
  if (ln.ns != 0 && ln.ns != static_cast<int>(a.size())) { std::fprintf(stderr, "ray_trk: a line made twice differs\n"); std::exit(1); }
  ln.ns = a.size();
  for (int d = 0; d < 2; ++d) { const Raw &r = d ? a.back() : a[0]; ln.e[d][0] = r.i; M.Slot(r.i, r.j, r.k, r.a, ln.e[d][1], ln.e[d][2]); for (int q = 0; q < 2; ++q) ln.xe[d][q] = r.xi[(d ? 4 : 1) + q]; }
}
// f(o, scratch) for o = a, a + step .. < n, on nthr threads
inline void Each(int nthr, int a, int step, int n, const std::function<void(int, std::vector<Raw> &, std::vector<Raw> &)> &f) { std::vector<std::thread> T;
  for (int t = 0; t < nthr; ++t) T.emplace_back([&, t]() { std::vector<Raw> x, y; for (int64_t o = a + (int64_t)t*step; o < n; o += (int64_t)nthr*step) f((int)o, x, y); });
  for (auto &t : T) t.join(); }
// the segments of the lines want, in this order
template <class M_>
Set Segments(const M_ &M, int nthr, const Rungs &g, const std::vector<Line> &want) {
  Set S; S.ln = want; int64_t n = 0; for (Line &l : S.ln) { l.s0 = n; n += l.ns; } S.sg.resize(n); S.wl.resize(n);
  Each(nthr, 0, 1, S.ln.size(), [&](int o, std::vector<Raw> &a, std::vector<Raw> &b) { Line &ln = S.ln[o]; Trace(M, ln, g, a, b); int64_t at_ = ln.s0;
    for (auto &r : a) { Seg s; int c, z; M.Slot(r.i, r.j, r.k, r.a, c, z); s.i = r.i; s.j = c; s.dk = z; s.xf = r.x; s.xb = r.e; s.len = r.l; for (int q = 0; q < 3; ++q) { s.n[q] = r.n[q]; s.fe[q] = r.fe[q]; s.fx[q] = r.fx[q]; } for (int q = 0; q < 6; ++q) s.xi[q] = r.xi[q]; S.sg[at_] = s; S.wl[at_++] = r.l; } });
  return S;
}
// Lines merged on their way out.  At a rung (the lower face of shell f) the ends that stop there are sorted by the cell of the
// face they leave through and by their direction at that point: on the lowest rung into the nc rings of equal area times npsi
// azimuths of the disc of the star below it, for good; on the others into bins about da wide, again on every rung, and no wider
// than dl in ln p, the rungs' own spacing (far out, all the light of the star's rim comes from less than da: its lines keep the
// p they had where they were tangent).  A bin's line starts at the mean place, in the mean azimuth; its weight w' = sum w keeps
// the energy that crosses the face, its mu'^2 = sum(w mu)/sum(w/mu) the light's <mu^2> (1/mu' as the mean of 1/mu would lose
// the spread of mu: K_rr/J too small by it).  Up it carries sum(w I)/w', down it gives its light to every one of them.
// ln: all ranks' lines, the merged ones after them, a line's number its id; all(v, n): every rank's records v[n ..] from their parts
template <class M_>
void Merge(const M_ &M, std::vector<Line> &ln, const Rungs &g, int nthr, int me, int nr, const std::function<void(std::vector<Line> &, size_t)> &all) {
  struct Sum { double w = 0, wm = 0, wu = 0, x[2] = {0, 0}, v[3] = {0, 0, 0}; std::vector<std::pair<int, int>> of; };
  const double dz = 0.5*M_PI/g.nz;
  for (int f = g.f0; f > 0 && f < M.n1; ++f) { if (!g.on[f]) continue;
    std::map<std::pair<int, int>, Sum> B; const int n0 = ln.size();
    std::vector<double> ed = {-0.5*M_PI};   // (the rings' outer edges, - the angle to the normal)
    for (double t = 0.5*M_PI; ; ) { t = std::max(t - dz, asin(sin(t)*exp(-g.dl))); if (sin(t) < M.rf[g.f0]/M.rf[f]) break; ed.push_back(-t); }
    for (int l = 0; l < n0; ++l) for (int d = ln[l].core == 0 ? 0 : 1; d < 2; ++d) { const Line &q = ln[l]; if (q.ns == 0 || q.e[d][0] != f - 1) continue;
      const double mu = std::min(1.0, q.ue[d][0]), ps = atan2(q.ue[d][2], q.ue[d][1])/(2*M_PI), y = ps - floor(ps); int a, b, na;
      if (f == g.f0) { a = std::min(g.nc - 1, (int)(g.nc*(1 - mu*mu))); na = g.npsi; b = (int)floor(na*y + 0.5*(a & 1))%na; }
      else { a = std::upper_bound(ed.begin(), ed.end(), -acos(mu)) - ed.begin(); const double t = -0.5*(ed[a-1] + (a < (int)ed.size() ? ed[a] : 0));
        na = std::max(4, 4*(int)lround(2*M_PI*sin(t)/g.da/4)); b = std::min(na - 1, (int)(na*y)); }
      Sum &z = B[{q.e[d][1], a*4096 + b}]; z.w += q.wd; z.wm += q.wd/mu; z.wu += q.wd*mu; for (int c = 0; c < 2; ++c) z.x[c] += q.wd*q.xe[d][c]; for (int c = 0; c < 3; ++c) z.v[c] += q.wd*q.ue[d][c]; z.of.push_back({l, d}); }
    for (auto &p : B) { const Sum &z = p.second; Line q = Line{}; q.id = ln.size(); q.core = (f == g.f0) ? 2 : 3; q.wd = z.w; q.r = M.rf[f]; q.c0[0] = f; M.Cell(f, p.first.first, q.c0[1], q.c0[2]);
      const auto at = M.Place(f, q.c0[1], q.c0[2], z.x[0]/z.w, z.x[1]/z.w); const double *x = reinterpret_cast<const double *>(&at); for (size_t c = 0; c < sizeof(at)/sizeof(double); ++c) q.at[c] = x[c];
      const double mu = std::min(1.0, sqrt(z.wu/z.wm)), h = sqrt(z.v[1]*z.v[1] + z.v[2]*z.v[2]), sn = h > 0 ? sqrt(1 - mu*mu)/h : 0; q.u[0] = h > 0 ? mu : 1; q.u[1] = sn*z.v[1]; q.u[2] = sn*z.v[2];
      for (auto &o : z.of) ln[o.first].to[o.second] = q.id;
      ln.push_back(q); }
    Each(nthr, n0 + me, nr, ln.size(), [&](int o, std::vector<Raw> &a, std::vector<Raw> &b) { Trace(M, ln[o], g, a, b); });
    all(ln, n0); for (size_t l = n0; l < ln.size(); ++l) ln[l].to[0] = ln[l].to[1] = -1; } }
// a family by the ladder R exp(-n fd) starts at shell i of the faces rf
inline bool Step(const std::vector<double> &rf, double fd, int i) { auto l = [&](int k) { return (int)floor(log(rf.back()/rf[k])/fd + 1e-9); }; return l(i) > l(i+1); }
// The light of a line depends on its p most at the star's edge, where the depth of the shells along it falls below 1: from 1 to 0
// over some shells.  Where it turns, a family w = d ln r wide takes sqrt(2 w) of a cell's directions (mu from 0 to there), and its one
// line gives them one light: J is wrong by their product with the change of light over the family, dJ = sqrt(2 w) dI (measured on an
// uneven star: E .4 dJ too high).  Edges: the shells where a family starts: the ladder, and further ones so that dJ stays below q; I:
// the mean light of the lines tangent to each shell, RadiationVet::TrkEdgeLight.  EdgeStep: the largest dJ of the starts e in a family
// of more than one shell (one cannot be cut)
inline double EdgeJ(const std::vector<double> &rf, const std::vector<double> &I, int i, int e) { return sqrt(2*log(rf[e]/rf[i]))*fabs(I[i] - I[e]); }
inline std::vector<int> Edges(const std::vector<double> &rf, const std::vector<double> &I, double fd, double q) {
  std::vector<int> o; const int n = rf.size() - 1; for (int i = n - 1, e = n; i >= 0; --i) { if (i + 1 < e && EdgeJ(rf, I, i, e) > q) { o.push_back(i + 1); e = i + 1; } if (i == 0 || Step(rf, fd, i)) { o.push_back(i); e = i; } }
  std::reverse(o.begin(), o.end()); return o; }
inline double EdgeStep(const std::vector<double> &rf, const std::vector<double> &I, const std::vector<int> &e) {
  double m = 0; int o = I.size() - 1; for (size_t q = e.size(); q-- > 0; o = e[q]) if (o > e[q] + 1) m = std::max(m, EdgeJ(rf, I, e[q], o));
  return m; }
// A line stands for the lines whose p^2 lies in [y0, y1).  In a shell only those with p below its outer radius are there, each on
// a path of its own: the line's paths there are scaled to their mean, so that the lines' paths fill every shell's volume, from
// every direction's its own share, and the line's depth is the band's mean.  (Else the lowest family, level where it turns, took the
// share of the lit directions above it: J of a star seen from outside 12 % low there, 10 % high under the next family)
template <class M_>
void BandPaths(const M_ &M, Set &S) {
  auto f = [](double a) { return a > 0 ? a*sqrt(a) : 0.0; }; auto g = [](double a) { return a > 0 ? sqrt(a) : 0.0; };
  for (const Line &l : S.ln) { if (!(l.y1 > l.y0)) continue;
    int i = -1; double x = 1;
    for (int64_t s = l.s0; s < l.s0 + l.ns; ++s) {
      if (S.sg[s].i != i) { i = S.sg[s].i; const double a = M.rf[i]*M.rf[i], b = M.rf[i+1]*M.rf[i+1];
        x = 2*((f(b - l.y0) - f(b - l.y1)) - (f(a - l.y0) - f(a - l.y1)))/(3*(l.y1 - l.y0)*(g(b - l.y) - g(a - l.y))); }
      S.wl[s] *= x; } } }
template <class M_>
std::vector<Line> Build(const M_ &M, int nc, int npsi, int nt_, int nthr, int nta, int lock, const Rungs &g_, int me, int nr) {
  const double rc = M.rf[0], R = M.rf[M.n1], om = M.Om();
  const bool vol = nt_ <= 0, pair = nt_ == 0; const int fm = vol ? g_.fam : 0, f1 = fm > 0 ? fm - g_.base%fm : 0;
  // (fam < 0: a family where the ladder R exp(-n fd), the same for any base, has a step, or at every shell where those are thicker)
  std::vector<int> fs, fn;
  // (or at the shells edge: Edges.  Numbered from the top down)
  if (fm < 0) { for (int i = M.n1 - 1; i >= 0; --i) if (i == 0 || (g_.edge.empty() ? Step(M.rf, g_.fd, i) : std::find(g_.edge.begin(), g_.edge.end(), i) != g_.edge.end())) { fn.push_back(fs.size()); fs.push_back(i); }
    std::reverse(fs.begin(), fs.end()); std::reverse(fn.begin(), fn.end()); }
  const int no = fm ? 0 : pair ? std::min(g_.own, M.n1) : vol ? M.n1 : 0, nt = fm < 0 ? (int)fs.size() : fm ? 1 + (std::max(0, M.n1 - f1) + fm - 1)/fm : vol ? no + (M.n1 - no + 1)/2 : nt_, ncol = M.Cols(), npt = (nta > 0 ? nta : npsi)/2;
  const int Nc = nc*npsi*ncol, Nt = nt*npt*ncol, nl = Nc + Nt;
  const double q1 = 0.7548776662466927, q2 = 0.5698402909980532; auto fr = [](double x) { return x - floor(x); };
  std::vector<Line> S(nl);
  if (npsi < 4 || npsi%4 || npt < 2 || npt%2 || lock < 1 || nc%lock) { std::fprintf(stderr, "ray_trk: npsi, nta multiples of 4, nc of lock\n"); std::exit(1); }
  std::vector<double> yp(nt), wp(nt);
  // the first no shells have a family of their own, two shells share one above (Rungs::own).  sh: a family's (lower) shell; num: its number on the mesh
  auto sh = [&](int k) { return fm < 0 ? fs[k] : fm ? (k ? f1 + (k - 1)*fm : 0) : k < no ? k : no + 2*(k - no); }; auto num = [&](int k) { return fm < 0 ? fn[k] : fm ? (g_.base + sh(k))/fm : k < no ? g_.base + k : (g_.base + sh(k))/2; };
  const double rh = M.rf[g_.hang], dy = rh*rh*lock/(nc*(npsi/4)); auto width = [&](int ag, int qf) { return std::max(0.0, std::min(dy, rc*rc - dy*(ag*(npsi/4) + qf))); };   // a stratum's in p^2
  auto corep = [&](int ag, int qf) { const int h = npsi/4; if (g_.hang > 0) return (dy*(ag*h + qf) + 0.5*width(ag, qf))/(rc*rc);
    const double ya = rc*rc*lock*(ag + (double)qf/h)/nc, yb = std::min(rc*rc*lock*(ag + (qf + 1.0)/h)/nc, rc*rc), r1 = M.rf[1];
    if (!vol) return lock*(ag + (qf + 0.5)/h)/nc;
    auto Q = [&](double y) { return pow(r1*r1 - y, 1.5) - pow(std::max(0.0, rc*rc - y), 1.5); }; const double cm = 2*(Q(ya) - Q(yb))/(3*(yb - ya)); double lo = ya, hi = yb;
    for (int t = 0; t < 80; ++t) { const double y = 0.5*(lo + hi); (sqrt(r1*r1 - y) - sqrt(std::max(0.0, rc*rc - y)) < cm ? lo : hi) = y; } return 0.5*(lo + hi)/(rc*rc); };
  // nt_ = -1: a family for each shell, nta/4 lines and their images in the phi mirror; p^2 in nta/4 equal
  // layers of the shell, in an order that follows a low-discrepancy sequence; one weight a family, from the volumes.  All start at the cell's
  // centre: only there is a line's phi image its theta image too (a line runs both ways), and the set holds both mirrors.  Known bias: the
  // light at the edge of a grazing shadow is ~ 3 % high (geo_graze_sp, 8 draws of the lines: 1.029 +- .003)
  // nt_ <= 0: the azimuths turn inside their strata from family to family (v, then 1 - v, both mirrors in each family): a cell sees the light
  // near its horizon along several families, whose azimuths would else all be the same few
  auto turn = [&](int f) { const double v = fr(0.5 + 0.6180339887498949*(f/2)); return (f & 1) ? 1 - v : v; };
  const int nl4 = std::max(1, npt/2); const double g1 = 0.8191725133961645;
  auto tanp = [&](int k, int id) { const int64_t s0 = (int64_t)(vol ? num(k) : k)*nl4; const double z = fr(0.5 + g1*(s0 + id)); int rk = 0; for (int q = 0; q < nl4; ++q) rk += fr(0.5 + g1*(s0 + q)) < z;
    return M.rf[k]*M.rf[k] + (rk + 0.5)/nl4*(M.rf[k+1]*M.rf[k+1] - M.rf[k]*M.rf[k]); };
  if (vol) { const int N = M.n1, h = npsi/4, na = nc/lock;
    auto ch = [&](int i, double y) { return sqrt(std::max(0.0, M.rf[i+1]*M.rf[i+1] - y)) - sqrt(std::max(0.0, M.rf[i]*M.rf[i] - y)); };   // half chord
    std::vector<double> V(N); for (int i = 0; i < N; ++i) V[i] = 2*(pow(M.rf[i+1],3) - pow(M.rf[i],3))/3;   // the sum over the rings of d(p^2) x half chord
    for (int ag = 0; ag < na; ++ag) for (int qf = 0; qf < h; ++qf) { const double w = g_.hang > 0 ? width(ag, qf) : rc*rc/(na*h); if (!(w > 0)) continue; const int T = g_.mix ? lock : 1; for (int c = 0; c < T; ++c) { const double y = rc*rc*corep(ag, qf) + (g_.hang > 0 ? w*((c + 0.5)/T - 0.5) : 0); for (int i = 0; i < N; ++i) V[i] -= w/T*ch(i, y); } }
    { for (int k = 0; k < no; ++k) { double c = 0; for (int q = 0; q < nl4; ++q) c += ch(k, tanp(k, q))/nl4; const double w = V[k]/c;
        if (!(w > 0)) { std::fprintf(stderr, "ray_trk: shell %d full of core and inner lines\n", k); std::exit(1); }
        for (int q = 0; q < nl4; ++q) { const double y = tanp(k, q); for (int i = k; i < N; ++i) V[i] -= w/nl4*ch(i, y); } wp[k] = w/(R*R - rc*rc); } }
    for (int k = 0; fm && k < nt; ++k) { const int i0 = sh(k), i1 = k + 1 < nt ? sh(k+1) : N; const double y = M.rf[i0]*M.rf[i0] + 2.0/3*(M.rf[i0+1]*M.rf[i0+1] - M.rf[i0]*M.rf[i0]); double v = 0, c = 0; for (int i = i0; i < i1; ++i) { v += V[i]; c += ch(i, y); }
      const double w = g_.band ? M.rf[i1]*M.rf[i1] - M.rf[i0]*M.rf[i0] : v/c; if (!(w > 0)) { std::fprintf(stderr, "ray_trk: shells %d on are full of core and inner lines\n", i0); std::exit(1); } for (int i = i0; i < N; ++i) V[i] -= w*ch(i, y); yp[k] = (y - rc*rc)/(R*R - rc*rc); wp[k] = w/(R*R - rc*rc); }
    for (int k = fm ? nt : no; k < nt; ++k) { const int i = sh(k); const double y0 = M.rf[i]*M.rf[i], y1 = M.rf[i+1]*M.rf[i+1]; double y = 0.5*(y0 + y1);
      if (i + 1 < N) { double lo = y0, hi = y1; for (int t = 0; t < 100; ++t) { y = 0.5*(lo + hi); (ch(i+1, y)*V[i] < V[i+1]*ch(i, y) ? lo : hi) = y; } }
      const double w = V[i]/ch(i, y); for (int q = 0; q < N; ++q) V[q] -= w*ch(q, y);
      if (!(w > 0) || (i + 1 < N && fabs(V[i+1]) > 1e-9*w*ch(i+1, y))) { std::fprintf(stderr, "ray_trk: no line pair holds the volumes of shells %d, %d: more core lines (ray_trk_nc)\n", i, i + 1); std::exit(1); }
      yp[k] = (y - rc*rc)/(R*R - rc*rc); wp[k] = w/(R*R - rc*rc); } }
  Each(nthr, me, nr, nl, [&](int l, std::vector<Raw> &a, std::vector<Raw> &b) { Line &ln = S[l]; const int  core = l < Nc, q0 = core ? l : l - Nc; double wst = 1;
      const int fam = q0/ncol, np = core ? npsi : npt, a0 = fam/np, q = fam%np; int j, k0; M.Col(q0%ncol, j, k0);
      // ONE set (p, psi, offset in units of the cell) for every surface cell; psi strata in mirror
      const int h = core ? npsi/4 : npt/2; int qf = q, st = 0, sf = 0;   // pairs with mirrored offsets: no net lateral bias
      if (core) { if (q >= npsi/2) { qf = npsi - 1 - q; sf = 1; } if (qf >= npsi/4) { qf = npsi/2 - 1 - qf; st = 1; } } else if (q >= h) { qf = npt - 1 - q; sf = 1; }
      const int lck = core ? lock : 1, ag = a0/lck, fb = ag*lck*h + qf + (core ? 0 : nc*(npsi/4)); double oj = fr(0.5 + q1*fb), ok = fr(0.5 + q2*fb); if (st) oj = 1 - oj; if (sf) ok = 1 - ok; if (core && lck > 1) { const double lo = (a0%lck + 0.5)/lck; oj = fr(oj + (st ? -lo : lo)); ok = fr(ok + (sf ? -lo : lo)); } if (!core) oj = ok = 0.5;   // tangent lines start at the cell centre: both mirrors hold
      if (!core && vol && a0 >= no && sh(a0) < g_.thin) { if (qf != num(a0)%h) { return; } wst = h; }
      double u0, u1 = (q + 0.5)/np;
      // p steps inside its stratum from one folded psi to the next (still one set for all cells): h times finer in p.
      // tangent strata: borders ((a/nt)^1.5) of the way from the cut to the top, thin ones next to the cut
      const double sb = (qf + 0.5)/h; if (core) { u0 = corep(ag, qf); if (g_.hang > 0) { wst = width(ag, qf)*nc*(npsi/4)/(rc*rc*lock); if (!(wst > 0)) { return; } } } else if (vol && a0 >= no) { u0 = yp[a0]; wst *= wp[a0]*nt; }
      else if (vol) { u0 = (tanp(a0, qf) - rc*rc)/(R*R - rc*rc); wst = wp[a0]*nt; } else { const double y0 = pow((double)a0/nt, 1.5), y1 = pow((a0 + 1.0)/nt, 1.5); u0 = y0 + sb*(y1 - y0); wst = (y1 - y0)*nt; }
      int FL = 1;
      if (!M.f.empty()) { const double p = core ? 0 : sqrt(rc*rc + (R*R - rc*rc)*u0); int i = 0; while (M.rf[i+1] <= p) ++i; FL = M.f[i]; for (; i < M.n1; ++i) FL = std::min(FL, M.f[i]);
        if (j%FL || k0%FL) { return; }   // (no such start)
        wst *= FL; }
      double oc = M.Share(j, k0, FL);   // (the cell's own solid angle)
      const int nb = vol ? M.Neigh(FL, core ? g_.ccol : g_.col) : 1;
      if (nb > 1) { int t = (core ? a0%lck + lck*(ag*h + qf) : num(a0)) % nb, d = 0; for (int b = 1; b < nb; b *= 2, t /= 2) { d = 2*d + t%2; }   // (the next family far from this one's; the mirrored line in the mirrored column)
        if (!M.Kept(j, k0, FL, nb, (core ? st : sf) ? nb - 1 - d : d, oc)) { return; } }
      const int mc = (core && vol && g_.mix) ? a0%lck : -1; if (mc >= 0 && g_.hang > 0) { double x = 0, f = 0.5; for (int n = lck, c = mc; n > 1; n /= 2, c /= 2, f *= 0.5) { x += f*(c%2); } u0 += width(ag, qf)*(x + 0.5/lck - 0.5)/(rc*rc); }
      wst *= oc;
      if (vol) { double t = turn(core ? ag : num(a0)); int qa = qf; if (mc > 0) { t = fr(t + 0.6180339887498949*mc); }
        if (g_.bal && (core ? (lck > 1 && ((a0 % lck)&1)) : M.Pair(j, k0, FL, nb))) { qa = h - 1 - qf; t = 1 - t; }   // 90 deg - psi
        double x = (qa + t)/np; if (st) x = 0.5 - x; if (sf) x = 1 - x; u1 = x; }
      const double p2 = core ? rc*rc*u0 : rc*rc + (R*R - rc*rc)*u0, psi = (core ? 2 : 1)*M_PI*u1, p = sqrt(p2);
      auto at = M.Begin(j, k0, oj, ok, FL);
      const int hg = core ? g_.hang : 0; const double r0 = M.rf[hg], mu = core ? sqrt(1 - p2/(r0*r0)) : 0.0, sm = sqrt(1 - mu*mu); double u[3] = {mu, sm*cos(psi), sm*sin(psi)};
      int i = hg > 0 ? hg - 1 : 0; if (!core) { while (M.rf[i+1] <= p) ++i; }
      j /= M.F(i); k0 /= M.F(i);
      ln.id = l; ln.core = core; ln.wd = core ? M_PI*rc*rc*om/Nc : M_PI*(R*R - rc*rc)*om/(2.0*Nt); ln.wd *= wst;
      if (hg > 0) {   // down to the base: the line starts there, in lane 0 (the place and the direction are the same in every lane)
        const double v[3] = {-u[0], -u[1], -u[2]}; double w[3]; int c, z;
        if (March(M, r0, at, i, j, k0, v, a, w, g_, 1) || a.back().i != 0) { std::fprintf(stderr, "ray_trk: a core line misses the base\n"); std::exit(1); }
        const Raw &e = a.back(); M.Slot(0, e.j, e.k, e.a, c, z); M.Cell(0, c, j, k0); at = M.Place(0, j, k0, e.xi[4], e.xi[5]); i = 0; for (int q = 0; q < 3; ++q) u[q] = -w[q]; }
      ln.y = p2; ln.y0 = ln.y1 = 0;
      if (g_.band && fm) {   // (the lines [y0, y1) in p^2 it stands for: BandPaths)
        if (!core) { const int e = a0 + 1 < nt ? sh(a0+1) : M.n1; ln.y0 = M.rf[sh(a0)]*M.rf[sh(a0)]; ln.y1 = M.rf[e]*M.rf[e]; }
        else if (g_.hang > 0) { const double w = width(ag, qf)/(g_.mix ? lck : 1); ln.y0 = p2 - 0.5*w; ln.y1 = p2 + 0.5*w; }
        else { ln.y0 = rc*rc*lck*(ag + (double)qf/h)/nc; ln.y1 = std::min(rc*rc*lck*(ag + (qf + 1.0)/h)/nc, rc*rc); } }
      ln.r = core ? rc : p; ln.c0[0] = i; ln.c0[1] = j; ln.c0[2] = k0; for (int q = 0; q < 3; ++q) ln.u[q] = u[q];
      const double *x = reinterpret_cast<const double *>(&at); for (size_t q = 0; q < sizeof(at)/sizeof(double); ++q) ln.at[q] = x[q];
      Trace(M, ln, g_, a, b); });
  return S;
}
}  // namespace trk
}  // namespace radvet
#endif  // RAD_VET_CLOSURE_RAYS_SC_TRK_GEO_HPP_
