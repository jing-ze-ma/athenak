//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_trk_box.hpp
//! \brief rad_vet/ray_trk: the line tables of a Cartesian box (host only; the spheres': sc_trk_geo.hpp).
//!
//! A line = (mu to x1, azimuth psi, place in a cell of the bottom x1 face).  The box maps onto itself by shifts of one
//! coarsest cell along x2 and x3: the lanes.  Every finest cell of the bottom face starts the same set, nmu Gauss-Legendre
//! mu in (0, 1) times npsi azimuths, one line each, so every shell's cells are sampled alike and their volumes exactly:
//! wd = mu dmu dpsi A, a line's length in a shell dx1/mu.  Its mu-moments are exact to order 2 nmu - 1, the azimuths' second
//! moments for npsi >= 4.  The places: a low-discrepancy sequence, mirrored with the azimuth (no net sideways bias).
//! One cell along x3 (or x2 and x3): one lane there and no faces, the lines keep their full length (a 2-D, 1-D mesh).
//! An open side: the lanes' ring has two cells more there, the high side's and then the low side's, which the mesh does
//! not hold
#ifndef RAD_VET_CLOSURE_RAYS_SC_TRK_BOX_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_TRK_BOX_HPP_
#include "rad_vet/closure/rays/sc_trk_geo.hpp"

namespace radvet {
namespace trk {
constexpr int kBoxBits = 12;   // a lane shift: (steps along x2) << kBoxBits | steps along x3

struct MeshBox {
  int n1, n[2];               // cells: x1; x2, x3 (of the finest layer)
  double h[2];                // widths of the finest cells along x2, x3
  bool open[2] = {false, false};
  bool ring = false;          // no open x1 end
  std::vector<double> rf;     // the x1 faces
  std::vector<int> f;         // layers (empty: none): shell i's cells are f[i] finest cells wide
  int m = 1;                  // the coarsest layer's f
  // (a direction of one cell has no layers and no faces)
  int F(const int i, const int d) const {return (f.empty() || n[d] == 1) ? 1 : f[i];}
  int Coarse(const int d) const {return (n[d] == 1) ? 1 : m;}
  int Lanes(const int d) const {return n[d]/Coarse(d) + (open[d] ? 2 : 0);}
  // the slot of cell j, k (counted on past the mesh's sides) of shell i, and its lane shift
  void Slot(const int i, const int j, const int k, int &c, int &l) const {
    const int x[2] = {j, k};
    int q[2], s[2], u[2];
    for (int d = 0; d < 2; ++d) {
      u[d] = Coarse(d)/F(i, d);
      s[d] = ((x[d] % u[d]) + u[d]) % u[d];
      const int a = (x[d] - s[d])/u[d], nl = Lanes(d);
      q[d] = ((a % nl) + nl) % nl;
    }
    c = s[0]*u[1] + s[1];
    l = (q[0] << kBoxBits) | q[1];
  }
};

// nodes and weights of Gauss-Legendre on (0, 1)
inline void Gauss01(const int n, std::vector<double> &x, std::vector<double> &w) {
  x.assign(n, 0.0);
  w.assign(n, 0.0);
  for (int a = 0; a < n; ++a) {
    double z = cos(M_PI*(a + 0.75)/(n + 0.5)), dp = 1.0;
    for (int t = 0; t < 100; ++t) {
      double p0 = 1.0, p1 = z;
      for (int l = 2; l <= n; ++l) {
        const double p2 = ((2*l - 1)*z*p1 - (l - 1)*p0)/l;
        p0 = p1;
        p1 = p2;
      }
      dp = n*(z*p1 - p0)/(z*z - 1.0);
      const double dz = p1/dp;
      z -= dz;
      if (fabs(dz) < 1.0e-15) {break;}
    }
    x[a] = 0.5*(1.0 + z);
    w[a] = 1.0/((1.0 - z*z)*dp*dp);
  }
}

// azimuth q of npsi equal steps (the second moments exact).  In 3-D half a step off the axes: no line through the cells'
// edges.  One cell along x3 (axis): from the plane of the mesh on, where a beam's direction is, if an x1 end is open:
// else a line along x1 alone has no end, and past the only body of a box it would never meet it
inline double Azimuth(const bool axis, const int q, const int npsi) {return 2.0*M_PI*(q + (axis ? 0.0 : 0.5))/npsi;}

// where in its bottom cell (x2, x3 from 0 to 1) the line of mu im and azimuth q starts
inline void Start(const int im, const int q, const int npsi, const bool flat, const bool axis, double p[2]) {
  const double q1 = 0.7548776662466927, q2 = 0.5698402909980532;
  auto fr = [](const double x) {return x - floor(x);};
  // (the azimuth folded into the first quarter; the place with it)
  const int h = npsi/4, o1 = axis ? 0 : 1;
  int qf = q, st = 0, sf = 0;
  if (q >= npsi/2 + 1 - o1) {qf = npsi - o1 - q; sf = 1;}
  if (qf >= h + 1 - o1) {qf = npsi/2 - o1 - qf; st = 1;}
  // (x2 and x3 are alike: psi and 90 deg - psi, one of the two exchanged, have each
  // other's places)
  const int qs = flat ? qf : std::min(qf, h - 1 - qf), nq = flat ? h + 1 : (h + 1)/2;
  const int fb = im*nq + qs;
  p[0] = fr(0.5 + q1*fb);
  p[1] = fr(0.5 + q2*fb);
  if (qf != qs) {std::swap(p[0], p[1]);}
  if (!flat && 2*qf == h - 1) {p[1] = p[0];}
  if (st) {p[0] = 1.0 - p[0];}
  if (sf) {p[1] = 1.0 - p[1];}
}

// a beam that enters the bottom face between y0 and y1 (x2 from the mesh's corner): its share in the line that starts at
// p (Start) in cell j of n, each dx wide.  A line stands for the light one cell wide about itself, not for its cell's:
// the cell's share would set the whole beam p - 1/2 cells off.  At a wall it stands for all light up to the wall
KOKKOS_INLINE_FUNCTION
Real BeamShare(const int j, const int n, const Real dx, const bool per, const Real p, const Real y0, const Real y1) {
  const bool lo = !per && j == 0, hi = !per && j == n - 1;
  const Real a = (j + p - 0.5)*dx, b = a + dx;
  Real w = 0.0;
  for (int s = per ? -1 : 0; s <= (per ? 1 : 0); ++s) {
    const Real o = s*n*dx;
    w += fmax((hi ? y1 : fmin(b, y1 + o)) - (lo ? y0 : fmax(a, y0 + o)), 0.0);
  }
  return w/dx;
}

// a line from the bottom face at y0 (x2, x3 from the mesh's corner) along u (u[0] > 0): its crossings
inline void March(const MeshBox &M, const double u[3], const double y0[2], std::vector<Raw> &out) {
  int c[2], e = 0;   // (the cell; the face entered)
  double y[2] = {y0[0], y0[1]}, z = M.rf[0];
  for (int d = 0; d < 2; ++d) {c[d] = static_cast<int>(floor(y[d]/(M.h[d]*M.F(0, d))));}
  for (int i = 0; i < M.n1; ) {
    double s = (M.rf[i+1] - z)/u[0];
    int x = 1;
    for (int d = 0; d < 2; ++d) {
      if (M.n[d] == 1 || u[1+d] == 0.0) {continue;}
      const int hi = (u[1+d] > 0.0);
      const double t = fmax(((c[d] + hi)*(M.h[d]*M.F(i, d)) - y[d])/u[1+d], 0.0);
      if (t < s) {s = t; x = 2 + 2*d + hi;}
    }
    Raw R;
    R.i = i; R.j = c[0]; R.k = c[1]; R.a = 0; R.x = x; R.e = e; R.l = s;
    auto loc = [&](double *q) {
      q[0] = (2.0*z - M.rf[i] - M.rf[i+1])/(M.rf[i+1] - M.rf[i]);
      for (int d = 0; d < 2; ++d) {
        q[1+d] = (M.n[d] == 1) ? 0.0 : 2.0*(y[d]/(M.h[d]*M.F(i, d)) - c[d]) - 1.0;
      }
    };
    loc(R.xi);
    z = (x == 1) ? M.rf[i+1] : z + s*u[0];
    for (int d = 0; d < 2; ++d) {
      const int f = x - 2 - 2*d;
      y[d] = (f == 0 || f == 1) ? (c[d] + f)*(M.h[d]*M.F(i, d)) : y[d] + s*u[1+d];
    }
    loc(R.xi + 3);
    for (int a = 0; a < 3; ++a) {R.n[a] = R.fe[a] = R.fx[a] = u[a];}
    out.push_back(R);
    if (out.size() > 10000000) {std::fprintf(stderr, "ray_trk: track too long\n"); std::exit(1);}
    if (x > 1) {
      c[(x-2)/2] += (x & 1) ? 1 : -1;
      e = x ^ 1;
      continue;
    }
    if (++i == M.n1) {return;}
    e = 0;
    for (int d = 0; d < 2; ++d) {   // (into another layer: its cell at this point)
      const int a = M.F(i-1, d), b = M.F(i, d);
      if (b > a) {
        c[d] = static_cast<int>(floor(static_cast<double>(c[d])/(b/a)));
      } else if (b < a) {
        const int q = a/b, o = static_cast<int>(floor(y[d]/(M.h[d]*b))) - c[d]*q;
        c[d] = c[d]*q + std::min(std::max(o, 0), q - 1);
      }
    }
  }
}

// the lines of the box: their records (want null; rank all of nr makes its share), or the crossings of the lines want
// (as the spheres' Build and Segments)
inline Set BoxLines(const MeshBox &M, const int nmu, const int npsi, const int nthr, const std::vector<Line> *want,
                    const int all = 0, const int nr = 1) {
  if (npsi < 4 || npsi % 4 || nmu < 1) {
    std::fprintf(stderr, "ray_trk: ray_trk_npsi a multiple of 4\n");
    std::exit(1);
  }
  const int m2 = M.Coarse(0), m3 = M.Coarse(1), nl = nmu*npsi*m2*m3;
  const bool flat = (M.n[1] == 1), axis = flat && !M.ring;
  std::vector<double> mu, wm;
  Gauss01(nmu, mu, wm);
  Set S;
  if (want) {
    S.ln = *want;
    int64_t n = 0;
    for (Line &l : S.ln) {l.s0 = n; n += l.ns;}
    S.sg.resize(n);
    S.wl.resize(n);
  } else {
    S.ln.resize(nl);
  }
  std::vector<std::thread> T;
  for (int t = 0; t < nthr; ++t) {
    T.emplace_back([&, t]() {
      std::vector<Raw> a;
      const int no = S.ln.size();
      for (int o = want ? t : all + t*nr; o < no; o += want ? nthr : nthr*nr) {
        Line &ln = S.ln[o];
        const int l = want ? ln.id : o, q = (l/(m2*m3)) % npsi, im = l/(m2*m3*npsi);
        double p[2];
        Start(im, q, npsi, flat, axis, p);
        const double v = Azimuth(axis, q, npsi), sn = sqrt((1.0 - mu[im])*(1.0 + mu[im]));
        const double u[3] = {mu[im], sn*cos(v), sn*sin(v)};
        const double y[2] = {((l % (m2*m3))/m3 + p[0])*M.h[0], (l % m3 + p[1])*M.h[1]};
        a.clear();
        March(M, u, y, a);
        if (!want) {
          ln.id = l; ln.ns = a.size(); ln.core = 1;
          ln.wd = mu[im]*wm[im]*(2.0*M_PI/npsi)*M.h[0]*M.h[1];
          for (int d = 0; d < 2; ++d) {
            const Raw &r = d ? a.back() : a[0];
            ln.e[d][0] = r.i;
            M.Slot(r.i, r.j, r.k, ln.e[d][1], ln.e[d][2]);
            for (int b = 0; b < 3; ++b) {ln.ue[d][b] = d ? u[b] : -u[b];}
          }
          continue;
        }
        if (ln.ns != static_cast<int>(a.size())) {
          std::fprintf(stderr, "ray_trk: a line made twice differs\n");
          std::exit(1);
        }
        int64_t at = ln.s0;
        for (const Raw &r : a) {
          Seg s;
          int c, z;
          M.Slot(r.i, r.j, r.k, c, z);
          s.i = r.i; s.j = c; s.dk = z; s.xf = r.x; s.xb = r.e; s.len = r.l;
          for (int b = 0; b < 3; ++b) {s.n[b] = r.n[b]; s.fe[b] = r.fe[b]; s.fx[b] = r.fx[b];}
          for (int b = 0; b < 6; ++b) {s.xi[b] = r.xi[b];}
          S.sg[at] = s;
          S.wl[at++] = r.l;
        }
      }
    });
  }
  for (auto &x : T) {x.join();}
  return S;
}
}  // namespace trk
}  // namespace radvet
#endif  // RAD_VET_CLOSURE_RAYS_SC_TRK_BOX_HPP_
