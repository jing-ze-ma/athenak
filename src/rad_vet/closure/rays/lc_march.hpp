//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file lc_march.hpp
//! \brief the lines' spheres on the host: spherical polar (Mesh) and the cubed sphere
//! (MeshCs), their layers, and the way of one line through their cells (March).
//!
//! A mesh gives: Cols, Col, Share, Begin, the surface cells that start lines; Slot, Cell,
//! the slot and the lane of a cell; Place, a place in a cell on the unit sphere.  One
//! lane is one phi step of the coarsest layer, or one quarter of one panel: the mesh's
//! symmetries make the other lanes' lines.
//!
//!  called from: rays/lc_geo.hpp (Trace, Build), rays/lc_setup.cpp, rays/lc_ends.cpp
//!  calls into: coordinates/cubed_sphere.hpp

#ifndef RAD_VET_CLOSURE_RAYS_LC_MARCH_HPP_
#define RAD_VET_CLOSURE_RAYS_LC_MARCH_HPP_

#include <math.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "athena.hpp"
#include "coordinates/cubed_sphere.hpp"

namespace radvet {
namespace lc {

//----------------------------------------------------------------------------------------
//! \struct Raw
//! \brief one crossing of a line: cell (i, j, k), panel lane a, the faces left (x) and
//! entered (e), length l; the line's direction in the frame of the cell's centre (n) and
//! of the faces entered (fe) and left (fx); xi: the place in the cell (r, theta, phi;
//! -1..1 about the volume centre) where the line enters, leaves

struct Raw {
  int i, j, k, a;
  int x, e;
  double l, n[3], xi[6], fe[3], fx[3];
};

//----------------------------------------------------------------------------------------
//! \fn void Inside
//! \brief a line that left cell (i, j, k) by no face of it: stop, its directions and
//! lengths would be wrong from here on

inline void Inside(const bool in, const int i, const int j, const int k) {
  if (!in) {
    std::fprintf(stderr,
                 "### FATAL ERROR ray_lc: a line left cell (shell %d, slot %d, lane %d) "
                 "without meeting a face\n",
                 i, j, k);
    std::exit(1);
  }
}

//----------------------------------------------------------------------------------------
//! \fn double ThetaV
//! \brief the volume centre in theta of a cell between t0 and t1

inline double ThetaV(const double t0, const double t1) {
  return t1 - t0 < 1e-3
             ? 0.5*(t0 + t1)
             : (sin(t1) - t1*cos(t1) - sin(t0) + t0*cos(t0))/(cos(t0) - cos(t1));
}

//----------------------------------------------------------------------------------------
//! \fn double RadiusV
//! \brief the volume centre in r of a shell between a and b

inline double RadiusV(const double a, const double b) {
  const double h = b - a, m = 0.5*(a + b);
  return m*(1 + h*h/(6*m*m))/(1 + h*h/(12*m*m));
}

//----------------------------------------------------------------------------------------
//! \struct Mesh
//! \brief a spherical polar mesh, its lateral cells those of the finest layer.  Layers (f
//! empty: none): shell i's cells are F(i) x F(i) of them, and j, k of a crossing count
//! shell i's own cells.  A line starts once for each cell of the finest layer it meets

struct Mesh {
  int n1, n2, n3;
  double ta, dt, dp;                // the first theta face, a cell's width
  std::vector<double> rf, tf, cf;   // faces: r, theta, cos(theta)
  int wt[2] = {0, 0};   // the theta ends: 0 periodic, 1 mirror, 2 pole (no face)
  std::vector<int> f;
  int m = 1;   // the coarsest layer's f: the phi step of one lane
  struct Pt {double th, ph;};

  int F(int i) const {return f.empty() ? 1 : f[i];}
  // the surface cells that start lines, their solid angle, a cell's share of it (over
  // 1/Cols, for FL cells along phi)
  int Cols() const {return n2*m;}
  double Om() const {return (cf[0] - cf[n2])*dp*m;}
  void Col(int c, int &j, int &k) const {
    j = c/m;
    k = c%m;
  }
  double Share(int j, int, int FL) const {
    return (cf[j] - cf[j+FL])*n2/(cf[0] - cf[n2]);
  }
  // a start in the FL x FL cells from (j, k) on at the shares oj, ok of their solid
  // angle, and the finest cell there
  Pt Begin(int &j, int &k, double oj, double ok, int FL) const {
    const double u2 = (cf[0] - (cf[j] + oj*(cf[j+FL] - cf[j])))/(cf[0] - cf[n2]);
    const double u3 = (k + ok*FL)/m, th = acos(cf[0] + u2*(cf[n2] - cf[0]));
    j = std::min(std::max(static_cast<int>((th - ta)/dt), 0), n2 - 1);
    k = static_cast<int>(u3*m);
    return {th, u3*m*dp};
  }
  // slot c's cell in lane 0, and a place in it (x2, x3: Raw::xi's)
  void Cell(int i, int c, int &j, int &k) const {
    const int u = m/F(i);
    j = c/u;
    k = c%u;
  }
  Pt Place(int i, int j, int k, double x2, double x3) const {
    const double d = dt*F(i), t0 = ta + j*d;
    return {ThetaV(t0, t0 + d) + 0.5*x2*d, (k + 0.5 + 0.5*x3)*dp*F(i)};
  }
  // a crossing's slot in its shell and its lane
  void Slot(int i, int j, int k, int, int &c, int &l) const {
    const int nk = n3/F(i), u = m/F(i), q = ((k%nk) + nk)%nk;
    c = j*u + q%u;
    l = q/u;
  }
};

//----------------------------------------------------------------------------------------
//! \fn bool March
//! \brief one half line from (r0, th0, ph0), in cell (i, j, k), along the local direction
//! u0 = (r, theta, phi): appends its crossings to out until the top (true) or the base
//! (false); ue: its direction where it ends.  all = false, to count them: of the
//! crossings only cells, faces and lengths, and the first's and the last's place

inline bool March(const Mesh &M, double r0, const Mesh::Pt &p0, int i, int j, int k,
                  const double u0[3], std::vector<Raw> &out, double *ue,
                  const bool all = true) {
  double u[3] = {u0[0], u0[1], u0[2]}, r = r0, th = p0.th, ph = p0.ph;
  int ent = -1;
  double X[3], n[3], tz = 0;
  // X, n: the place and the direction in Cartesian axes, from (r, th, ph) and u
  auto set = [&]() {
    double st = sin(th), ct = cos(th), sp = sin(ph), cp = cos(ph);
    double er[3] = {st*cp, st*sp, ct}, et[3] = {ct*cp, ct*sp, -st}, ef[3] = {-sp, cp, 0};
    for (int a = 0; a < 3; ++a) {
      X[a] = r*er[a];
      n[a] = u[0]*er[a] + u[1]*et[a] + u[2]*ef[a];
    }
    tz = X[0]*n[1] - X[1]*n[0];
  };
  // a cell's volume centre in theta, and the place of X in the cell (Raw::xi)
  auto tvc = [&](int jj) {
    const double dt = M.dt*M.F(i), t0 = M.ta + jj*dt, t1 = t0 + dt;
    return dt < 1e-3
               ? 0.5*(t0 + t1)
               : (sin(t1) - t1*cos(t1) - sin(t0) + t0*cos(t0))/(cos(t0) - cos(t1));
  };
  auto loc = [&](double *q) {
    const double a = M.rf[i], b = M.rf[i+1], dt = M.dt*M.F(i), dp = M.dp*M.F(i);
    const double pc = (k + 0.5)*dp, c = cos(pc), s = sin(pc);
    const double rc = sqrt(X[0]*X[0] + X[1]*X[1]);
    q[0] = 2*(sqrt(rc*rc + X[2]*X[2]) - RadiusV(a, b))/(b - a);
    q[1] = 2*(atan2(rc, X[2]) - tvc(j))/dt;
    q[2] = 2*atan2(c*X[1] - s*X[0], c*X[0] + s*X[1])/dp;
  };
  // the direction in the frame (e_r, e_theta, e_phi) at (t, f)
  auto comp = [&](const double t, const double f, double *q) {
    const double st = sin(t), ct = cos(t), sp = sin(f), cp = cos(f),
                 h = cp*n[0] + sp*n[1];
    q[0] = st*h + ct*n[2];
    q[1] = ct*h - st*n[2];
    q[2] = cp*n[1] - sp*n[0];
  };
  // the direction in the frame of face f
  auto face = [&](const int f, double *q) {
    const double dt = M.dt*M.F(i), dp = M.dp*M.F(i), pc = (k + 0.5)*dp;
    if (f < 2) {
      comp(tvc(j), pc, q);
    } else if (f < 4) {
      comp(M.ta + (j + (f == 3))*dt, pc, q);
    } else {
      comp(tvc(j), (k + (f == 5))*dp, q);
    }
  };
  set();
  for (int it = 0; it < 100000; ++it) {
    const double b = X[0]*n[0] + X[1]*n[1] + X[2]*n[2],
                 r2 = X[0]*X[0] + X[1]*X[1] + X[2]*X[2], p2 = r2 - b*b;
    const int F = M.F(i);
    double s = 1e300;   // (the way to the nearest face, x)
    int x = -1;
    const double eps = -1e-9*r0;
    auto cand = [&](double q, int f) {
      q = (q < 0) ? 0 : q;
      if (q < s) {
        s = q;
        x = f;
      }
    };
    const double qo = M.rf[i+1]*M.rf[i+1] - p2, qi = M.rf[i]*M.rf[i] - p2;
    if (qo > 0) {cand(-b + sqrt(qo), 1);}
    if (qi > 0 && b < 0 && ent != 0) {cand(-b - sqrt(qi), 0);}
    for (int f = 2; f < 4; ++f) {
      // leave t-: z - c r grows
      const double c = M.cf[(j + (f == 3))*F], sg = (f == 2) ? 1.0 : -1.0;
      if (fabs(c) > 1 - 1e-12) continue;   // the polar axis: no face
      if (fabs(c) < 1e-12) {
        if (sg*n[2] > 0 && ent != f) {cand(-X[2]/n[2], f);}
        continue;
      }
      const double cr = c*sqrt(r2), A = n[2]*n[2] - c*c,
                   B = X[2]*n[2] - c*c*b, C = (X[2] - cr)*(X[2] + cr);
      // (B^2 - A C with c^2 taken out by hand: near the equator the two products agree to
      // all digits)
      const double D = c*c*(r2*n[2]*n[2] + X[2]*(X[2] - 2*b*n[2]) - c*c*p2);
      if (D < 0) continue;   // (A = 0: q/A infinite, the other root stands)
      const double sD = sqrt(D), q = -(B + (B >= 0 ? sD : -sD));
      double rt[2] = {q/A, q != 0 ? C/q : 1e300};
      for (double t : rt) {
        if (!(t > eps) || t > 1e290) continue;
        const double z = X[2] + t*n[2];
        if (z*c < 0) continue;
        const double rr = sqrt(r2 + 2*t*b + t*t);
        if (sg*(n[2] - c*(b + t)/rr) <= 0) continue;
        if (ent == f && t < 1e-9*r0) continue;
        cand(t, f);
      }
    }
    // the phi face ahead: a line turns one way about the axis (tz from its start: at the
    // axis its digits are noise) and meets a face's half plane, not the half beyond the
    // axis (nm of the turn's sign); so a line on the axis turns half round
    {
      const int f = tz > 0 ? 5 : 4;
      const double pf = (k + (f == 5))*(M.dp*F);
      const double m0 = -sin(pf), m1 = cos(pf), nm = n[0]*m0 + n[1]*m1;
      if (f == 5 ? nm > 0 : nm < 0) {
        const double t = -(X[0]*m0 + X[1]*m1)/nm;
        if (t > eps) cand(t, f);
      }
    }
    if (x < 0) {
      std::fprintf(stderr, "no exit\n");
      std::exit(1);
    }
    Raw R = {i, j, k, 0, x, ent, s, {}, {}, {}, {}};
    const bool at = all || it == 0 || (x == 1 && i + 1 == M.n1) || (x == 0 && i == 0);
    if (all) {
      comp(tvc(j), (k + 0.5)*(M.dp*F), R.n);
      face(ent < 0 ? 0 : ent, R.fe);
      face(x, R.fx);
    }
    if (at) {loc(R.xi);}
    for (int a = 0; a < 3; ++a) {X[a] += s*n[a];}
    if (at) {loc(R.xi + 3);}
    out.push_back(R);
    // (its end lies in the cell: a missed face would carry it on in the wrong one)
    {
      const double r = sqrt(X[0]*X[0] + X[1]*X[1] + X[2]*X[2]), tol = 1e-9*r,
                   p0 = k*(M.dp*F), p1 = (k + 1)*(M.dp*F);
      const double *cf = M.cf.data();
      Inside(r - M.rf[i] > -tol && M.rf[i+1] - r > -tol &&
                 cf[j*F]*r - X[2] > -tol && X[2] - cf[(j + 1)*F]*r > -tol &&
                 cos(p0)*X[1] - sin(p0)*X[0] > -tol &&
                 sin(p1)*X[0] - cos(p1)*X[1] > -tol,
             i, j, k);
    }
    if (x == 1) {
      if (++i == M.n1) {
        if (ue) comp(atan2(sqrt(X[0]*X[0] + X[1]*X[1]), X[2]), atan2(X[1], X[0]), ue);
        return true;
      }
      ent = 0;
    }
    if (x == 0) {
      if (--i < 0) {
        if (ue) comp(atan2(sqrt(X[0]*X[0] + X[1]*X[1]), X[2]), atan2(X[1], X[0]), ue);
        return false;
      }
      ent = 1;
    }
    // into another layer: its cell at this point
    if (x < 2 && M.F(i) != F) {
      const int G = M.F(i);
      if (G > F) {
        const int q = G/F;
        j /= q;
        k = (k >= 0) ? k/q : -((-k + q - 1)/q);
      } else {
        const int q = F/G;
        const double tx = atan2(sqrt(X[0]*X[0] + X[1]*X[1]), X[2]),
                     p0 = (k + 0.5)*M.dp*F, c = cos(p0), s1 = sin(p0),
                     y = (tx - M.ta)/(M.dt*G) - j*q,
                     z = atan2(c*X[1] - s1*X[0], c*X[0] + s1*X[1])/(M.dp*G) +
                         0.5*q;
        j = j*q + std::min(std::max(static_cast<int>(floor(y)), 0), q - 1);
        k = k*q + std::min(std::max(static_cast<int>(floor(z)), 0), q - 1);
      }
    }
    if (x == 4) {
      --k;
      ent = 5;
    }
    if (x == 5) {
      ++k;
      ent = 4;
    }
    if (x == 2 || x == 3) {
      ent = 5 - x;
      j += (x == 3) ? 1 : -1;
      // past an end in theta: a mirror sends the line back into the same cell, u_theta
      // turned; a periodic end takes it to the same r, phi and local direction on the
      // other side
      const bool lo = j < 0;
      if (lo || j == M.n2/F) {
        const bool back = M.wt[lo ? 0 : 1] == 1;
        const double rc = sqrt(X[0]*X[0] + X[1]*X[1]);
        r = sqrt(rc*rc + X[2]*X[2]);
        const double ct = X[2]/r, st = rc/r, cp = X[0]/rc, sp = X[1]/rc;
        const double ut = ct*(cp*n[0] + sp*n[1]) - st*n[2];
        u[0] = st*(cp*n[0] + sp*n[1]) + ct*n[2];
        u[1] = back ? -ut : ut;
        u[2] = cp*n[1] - sp*n[0];
        ph = atan2(X[1], X[0]);
        j = (lo == back) ? 0 : M.n2/F - 1;
        th = ((x == 2) == back) ? M.tf[0] : M.tf[M.n2];
        if (back) {ent = x;}
        set();
      }
    }
  }
  std::fprintf(stderr, "a line too long\n");
  std::exit(1);
}

//----------------------------------------------------------------------------------------
//! \struct CsLanes
//! \brief the cubed sphere's lanes: the 24 rotations of the cube.  Lane g = 4 p + q takes
//! the quarter xi, eta > 0 of a panel to the quarter q of panel p (q quarter turns about
//! its middle)

struct CsLanes {
  // columns: the images of the quarter's own axes (a along xi, b along eta, n outwards);
  // its cells j, k count from the panel's middle to its edges
  double L[24][3][3];
  unsigned char mul[24][24], div[24][24];   // the rotations' products and quotients
  // the lane beside a lane through its quarter's xi-, xi+, eta-, eta+ side (from the
  // right: lane a's is mul[a][over])
  int over[4];

  // the rotation Q's number
  int Find(const double (&Q)[3][3]) const {
    for (int g = 0; g < 24; ++g) {
      double d = 0;
      for (int a = 0; a < 9; ++a) d += fabs(Q[a/3][a%3] - L[g][a/3][a%3]);
      if (d < 1e-9) return g;
    }
    std::fprintf(stderr, "ray_lc: no such rotation of the cube\n");
    std::exit(1);
  }
  CsLanes() {
    for (int p = 0; p < 6; ++p) {
      Real a[3], b[3], n[3];
      cubed_sphere::PanelFrame(p, a, b, n);
      for (int q = 0; q < 4; ++q) {
        for (int c = 0; c < 3; ++c) {
          const double x[4] = {a[c], b[c], -a[c], -b[c]};
          L[4*p+q][c][0] = x[q];
          L[4*p+q][c][1] = x[(q+1)%4];
          L[4*p+q][c][2] = n[c];
        }
      }
    }
    // R_g = L_g L_0^T: the images of images
    for (int a = 0; a < 24; ++a) {
      for (int d = 0; d < 24; ++d) {
        double Q[3][3];
        for (int r = 0; r < 3; ++r) {
          for (int c = 0; c < 3; ++c) {
            Q[r][c] = 0;
            for (int x = 0; x < 3; ++x) {
              for (int y = 0; y < 3; ++y) {Q[r][c] += L[a][r][x]*L[0][y][x]*L[d][y][c];}
            }
          }
        }
        mul[a][d] = Find(Q);
      }
    }
    for (int a = 0; a < 24; ++a) {
      for (int d = 0; d < 24; ++d) {div[mul[a][d]][d] = a;}
    }
    for (int f = 0; f < 4; ++f) {
      double Q[3][3];
      for (int c = 0; c < 3; ++c) {
        const double e[3] = {L[0][c][0], L[0][c][1], L[0][c][2]};
        // the neighbour quarter's a, b, n
        const double x[4][3] = {{e[1], -e[0], e[2]},
                                {e[1], e[2], e[0]},
                                {-e[1], e[0], e[2]},
                                {e[2], e[0], e[1]}};
        for (int d = 0; d < 3; ++d) {Q[c][d] = x[f][d];}
      }
      over[f] = Find(Q);
    }
  }
};

//----------------------------------------------------------------------------------------
//! \struct MeshCs
//! \brief a cubed sphere, layers as Mesh's

struct MeshCs {
  int n1, n2, n3;
  std::vector<double> rf, tn;   // faces: r, the tangents of the finest layer's angles
  std::vector<int> f;
  int N2 = 0;     // the finest layer's cells from a panel's middle to its edge
  double h = 0;   // their angle
  struct Pt {double x[3];};   // on the unit sphere, in the quarter's axes a, b, n

  static const CsLanes &Lanes() {
    static const CsLanes l;
    return l;
  }
  int F(int i) const {return f.empty() ? 1 : f[i];}
  double Solid(int j, int k, int n) const {
    return cubed_sphere::GnomonicSolidAngle(tn[j], tn[j+n], tn[k], tn[k+n]);
  }
  int Cols() const {return N2*N2;}
  double Om() const {return 4*M_PI/24;}
  void Col(int c, int &j, int &k) const {
    j = c/N2;
    k = c%N2;
  }
  double Share(int j, int k, int FL) const {return Solid(j, k, FL)*Cols()/Om()/FL;}
  // the shares: of the cells below xi, then below eta on that line
  Pt Begin(int &j, int &k, double oj, double ok, int FL) const {
    const double x0 = tn[j], x1 = tn[j+FL], y0 = tn[k], y1 = tn[k+FL];
    const double om = Solid(j, k, FL);
    double a = x0, b = x1;
    for (int t = 0; t < 60; ++t) {
      const double m = 0.5*(a + b);
      (cubed_sphere::GnomonicSolidAngle(x0, m, y0, y1) < oj*om ? a : b) = m;
    }
    const double x = 0.5*(a + b);
    auto P = [&](double y) {return y/sqrt(1 + x*x + y*y);};
    const double p0 = P(y0), p1 = P(y1);
    a = y0;
    b = y1;
    for (int t = 0; t < 60; ++t) {
      const double m = 0.5*(a + b);
      (P(m) - p0 < ok*(p1 - p0) ? a : b) = m;
    }
    const double y = 0.5*(a + b), n = 1/sqrt(1 + x*x + y*y);
    while (j + 1 < N2 && tn[j+1] <= x) {++j;}
    while (k + 1 < N2 && tn[k+1] <= y) {++k;}
    return {{x*n, y*n, n}};
  }
  void Slot(int i, int j, int k, int a, int &c, int &l) const {
    c = j*(N2/F(i)) + k;
    l = a;
  }
  void Cell(int i, int c, int &j, int &k) const {
    const int q = N2/F(i);
    j = c/q;
    k = c%q;
  }
  // the angle at the place x in cell c, w wide, of the row whose middle is v (March's
  // put, the other way)
  static double Angle(int c, double x, double v, double w) {
    const double m = (c + 0.5)*w, a = tan(m), b = tan(v);
    return m + w*w/12*(2*a - 3*a*(1 + a*a)/(1 + a*a + b*b)) + 0.5*x*w;
  }
  Pt Place(int i, int j, int k, double x2, double x3) const {
    const double w = h*F(i), x = tan(Angle(j, x2, (k + 0.5)*w, w)),
                 y = tan(Angle(k, x3, (j + 0.5)*w, w)), q = 1/sqrt(1 + x*x + y*y);
    return {{x*q, y*q, q}};
  }
  // a cell's frame: r at its middle, the mean normal of its xi faces (level with r),
  // their cross product; a face's (f = 2 .. 5): r at its middle, its normal (towards
  // larger xi or eta) and the third one, near xi, eta in this order. j, k of F x F finest
  // cells
  void Frame(int f, int j, int k, int F, double (&e)[3][3]) const {
    const double u = h*F;
    const double x = u*(j + ((f == 2) ? 0.0 : ((f == 3) ? 1.0 : 0.5)));
    const double y = u*(k + ((f == 4) ? 0.0 : ((f == 5) ? 1.0 : 0.5)));
    double *r = e[0], *t = e[1], *z = e[2];
    r[0] = tan(x);
    r[1] = tan(y);
    r[2] = 1;
    const double q = 1/sqrt(r[0]*r[0] + r[1]*r[1] + 1);
    for (int a = 0; a < 3; ++a) r[a] *= q;
    auto cross = [](const double *a, const double *b, double *c) {
      for (int d = 0; d < 3; ++d) {
        c[d] = a[(d+1)%3]*b[(d+2)%3] - a[(d+2)%3]*b[(d+1)%3];
      }
    };
    if (f < 4) {
      t[0] = cos(x);
      t[1] = 0;
      t[2] = -sin(x);
      cross(r, t, z);
    } else {
      z[0] = 0;
      z[1] = cos(y);
      z[2] = -sin(y);
      cross(z, r, t);
    }
  }
};

inline bool March(const MeshCs &M, double r0, const MeshCs::Pt &p0, int i, int j, int k,
                  const double u0[3], std::vector<Raw> &out, double *ue,
                  const bool all = true) {
  const CsLanes &G = MeshCs::Lanes();
  int g = 0, ent = -1;
  double X[3], n[3], e[3][3];
  const double *x = p0.x;
  {   // the start's direction: about r there, from the cell's xi normal turned level
    double t[3] = {x[2], 0, -x[0]};
    const double q = 1/sqrt(t[0]*t[0] + t[2]*t[2]);
    for (double &a : t) a *= q;
    for (int a = 0; a < 3; ++a) {
      const int b = (a + 1)%3, c = (a + 2)%3;
      X[a] = r0*x[a];
      n[a] = u0[0]*x[a] + u0[1]*t[a] + u0[2]*(x[b]*t[c] - x[c]*t[b]);
    }
  }
  auto dot = [](const double(&e)[3][3], const double *v, double *q) {
    for (int a = 0; a < 3; ++a) q[a] = e[a][0]*v[0] + e[a][1]*v[1] + e[a][2]*v[2];
  };
  // an angle's place in the cell, in half cells from its volume centre on: the middle +
  // w^2/12 d ln(solid angle per d xi d eta)/d xi
  auto put = [](const int c, const double u, const double v, const double w) {
    const double m = (c + 0.5)*w, a = tan(m), b = tan(v);
    return 2*(u - m - w*w/12*(2*a - 3*a*(1 + a*a)/(1 + a*a + b*b)))/w;
  };
  auto loc = [&](double *q) {
    const double a = M.rf[i], b = M.rf[i+1], w = M.h*M.F(i);
    q[0] = 2*(sqrt(X[0]*X[0] + X[1]*X[1] + X[2]*X[2]) - RadiusV(a, b))/(b - a);
    q[1] = put(j, atan2(X[0], X[2]), (k + 0.5)*w, w);
    q[2] = put(k, atan2(X[1], X[2]), (j + 0.5)*w, w);
  };
  // the direction in the frame of r, xi here
  auto way = [&](double *ue) {
    double z[3], y[3];
    const double r = sqrt(X[0]*X[0] + X[1]*X[1] + X[2]*X[2]),
                 q = 1/sqrt(X[0]*X[0] + X[2]*X[2]);
    for (int a = 0; a < 3; ++a) z[a] = X[a]/r;
    const double t[3] = {X[2]*q, 0, -X[0]*q};
    for (int a = 0; a < 3; ++a) {
      y[a] = z[(a+1)%3]*t[(a+2)%3] - z[(a+2)%3]*t[(a+1)%3];
    }
    ue[0] = ue[1] = ue[2] = 0;
    for (int a = 0; a < 3; ++a) {
      ue[0] += z[a]*n[a];
      ue[1] += t[a]*n[a];
      ue[2] += y[a]*n[a];
    }
  };
  for (int it = 0; it < 100000; ++it) {
    const double b = X[0]*n[0] + X[1]*n[1] + X[2]*n[2],
                 r2 = X[0]*X[0] + X[1]*X[1] + X[2]*X[2], p2 = r2 - b*b;
    const int F = M.F(i), nh = M.N2/F;
    double s = 1e300;
    int x = -1;
    auto cand = [&](double q, int f) {
      q = (q < 0) ? 0 : q;
      if (q < s) {
        s = q;
        x = f;
      }
    };
    const double qo = M.rf[i+1]*M.rf[i+1] - p2, qi = M.rf[i]*M.rf[i] - p2;
    if (qo > 0) {cand(-b + sqrt(qo), 1);}
    if (qi > 0 && b < 0 && ent != 0) {cand(-b - sqrt(qi), 0);}
    // the four side planes, all through the centre
    for (int d = 0; d < 2; ++d) {
      for (int u = 0; u < 2; ++u) {
        const double t = M.tn[((d ? k : j) + u)*F], v = n[d] - t*n[2];
        if ((u ? v : -v) > 0 && ent != 2 + 2*d + u) {
          cand(-(X[d] - t*X[2])/v, 2 + 2*d + u);
        }
      }
    }
    if (x < 0) {
      std::fprintf(stderr, "no exit\n");
      std::exit(1);
    }
    Raw R = {i, j, k, g, x, ent, s, {}, {}, {}, {}};
    const bool at = all || it == 0 || (x == 1 && i + 1 == M.n1) || (x == 0 && i == 0);
    if (all) {
      M.Frame(0, j, k, F, e);
      dot(e, n, R.n);
      M.Frame(ent < 2 ? 0 : ent, j, k, F, e);
      dot(e, n, R.fe);
      M.Frame(x < 2 ? 0 : x, j, k, F, e);
      dot(e, n, R.fx);
    }
    if (at) {loc(R.xi);}
    for (int a = 0; a < 3; ++a) {X[a] += s*n[a];}
    if (at) {loc(R.xi + 3);}
    out.push_back(R);
    {
      const double r = sqrt(X[0]*X[0] + X[1]*X[1] + X[2]*X[2]), tol = 1e-9*r;
      Inside(r - M.rf[i] > -tol && M.rf[i+1] - r > -tol &&
                 X[0] - M.tn[j*F]*X[2] > -tol &&
                 M.tn[(j + 1)*F]*X[2] - X[0] > -tol &&
                 X[1] - M.tn[k*F]*X[2] > -tol &&
                 M.tn[(k + 1)*F]*X[2] - X[1] > -tol,
             i, j, k);
    }
    if (x < 2) {
      i += (x == 1) ? 1 : -1;
      if (i == M.n1 || i < 0) {
        if (ue) {way(ue);}
        return i == M.n1;
      }
      ent = 1 - x;
    }
    // into another layer: its cell at this point
    if (x < 2 && M.F(i) != F) {
      const int H = M.F(i);
      if (H > F) {
        j /= H/F;
        k /= H/F;
      } else {
        const int q = F/H;
        const double w = M.h*H;
        const int dj = static_cast<int>(floor(atan2(X[0], X[2])/w - j*q));
        const int dk = static_cast<int>(floor(atan2(X[1], X[2])/w - k*q));
        j = j*q + std::min(std::max(dj, 0), q - 1);
        k = k*q + std::min(std::max(dk, 0), q - 1);
      }
    }
    if (x > 1) {
      const int d = (x - 2)/2, u = x & 1;
      int &c = d ? k : j;
      const int o = d ? j : k;
      ent = x ^ 1;
      c += u ? 1 : -1;
      if (c < 0 || c == nh) {   // into another quarter: its lane, its axes
        const int f = x - 2;
        // (the old axes that the new ones are, and the old signs)
        const int ax[4][3] = {{1, 0, 2}, {1, 2, 0}, {1, 0, 2}, {2, 0, 1}};
        for (double *w : {X, n}) {
          const double v[3] = {w[0], w[1], w[2]};
          for (int a = 0; a < 3; ++a) {w[a] = v[ax[f][a]];}
          if (f == 0) {w[1] = -w[1];}
          if (f == 2) {w[0] = -w[0];}
        }
        g = G.mul[g][G.over[f]];
        const int e0 = u ? nh - 1 : 0;
        j = d ? e0 : o;
        k = d ? o : e0;
        ent = x ^ 6;
      }
    }
  }
  std::fprintf(stderr, "a line too long\n");
  std::exit(1);
}

}  // namespace lc
}  // namespace radvet
#endif  // RAD_VET_CLOSURE_RAYS_LC_MARCH_HPP_
