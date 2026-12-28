//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file lc_geo.hpp
//! \brief the lines' line sets on a sphere, on the host.
//!
//! A line = (impact parameter p, azimuth psi, place on the sphere).  Which p, psi and
//! weights: Build, from the radii alone, one set for every column of the surface.  Where
//! a line starts and the cells it meets: the mesh's (lc_march.hpp).
//!
//!  called from: rays/lc_setup.cpp, rays/lc_edges.cpp, rays/lc_ends.cpp,
//! rays/lc_box.hpp
//!  calls into: rays/lc_march.hpp
#ifndef RAD_VET_CLOSURE_RAYS_LC_GEO_HPP_
#define RAD_VET_CLOSURE_RAYS_LC_GEO_HPP_

#include <math.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <thread>   // NOLINT(build/c++11)
#include <utility>
#include <vector>

#include "athena.hpp"
#include "rad_vet/closure/rays/lc_march.hpp"

namespace radvet {
namespace lc {

//----------------------------------------------------------------------------------------
//! \struct Seg
//! \brief one crossing of a line, as the tables hold it: shell i, the slot j in it, lane
//! 0's lane there dk; the faces left forward (xf) and backward (xb) (0 r-, 1 r+, 2 t-, 3
//! t+, 4 p-, 5 p+); the direction in the frames of the cell's centre (n) and of the faces
//! entered (fe) and left (fx); xi as Raw's

struct Seg {
  int16_t i, j;
  int dk;
  unsigned char xf, xb;
  float len, n[3], xi[6], fe[3], fx[3];
};

//----------------------------------------------------------------------------------------
//! \struct Line
//! \brief a line of a set, from its start upwards (core 0, a tangent: from one end at the
//! top to the other; 1: from the base)

struct Line {
  int64_t s0;               // its first segment in the set's
  int id, ns, core;         // its place in Build's order, its segments
  int e[2][3];              // shell, slot, lane of its first and last cell
  double wd;                // its weight: p dp dpsi domega (one direction)
  double ue[2][3];          // the direction of travel out of the start, the end (there)
  double xe[2][2];          // the place in the cell's face there
  double at[3], r, u[3];    // the start: its place (Pt), radius, direction
  double y = 0, y0 = 0, y1 = 0;   // p^2, and the range of p^2 it stands for (BandPaths)
  int c0[3];                // the start's cell i, j, k
};

//----------------------------------------------------------------------------------------
//! \struct Starts
//! \brief where lines start.  hang > 0: the core lines hang on the sphere of face hang:
//! their strata are p^2 over its radius^2, up to the base's p, and they start in its
//! cells, followed down to the base.  With the tangent families numbered from the top a
//! line then is the same one for every base below its own p: a moved base makes lines
//! longer or shorter, draws none anew, and shifts light only by the few lines between the
//! two bases

struct Starts {
  // the shells where a family of tangents starts (Edges), for all shells up to the next
  // one's: tangent 2/3 up its first shell
  std::vector<int> edge;
  int hang = 0;
  double wm = 0;   // the widest family in ln r (Bands; 0: no bound)
};

//----------------------------------------------------------------------------------------
//! \struct Set
//! \brief lines, their segments, and the segments' lengths (BandPaths)

struct Set {
  std::vector<Line> ln;
  std::vector<Seg> sg;
  std::vector<double> wl;
};

//----------------------------------------------------------------------------------------
//! \fn void Count
//! \brief line ln's number of crossings; made a second time it must be the same

inline void Count(Line &ln, const std::vector<Raw> &a) {   // NOLINT(runtime/references)
  if (ln.ns != 0 && ln.ns != static_cast<int>(a.size())) {
    std::fprintf(stderr, "ray_lc: a line made twice differs\n");
    std::exit(1);
  }
  ln.ns = a.size();
}

//----------------------------------------------------------------------------------------
//! \fn void Trace
//! \brief follows the line ln from its start: its crossings from end to end into a, its
//! ends' cells and directions into ln (b: scratch); all = false: to count them (March)

template <class M_>
void Trace(const M_ &M, Line &ln, std::vector<Raw> &a, std::vector<Raw> &b,
           const bool all = true) {
  typename M_::Pt at;
  {
    double *x = reinterpret_cast<double *>(&at);
    for (size_t q = 0; q < sizeof(at)/sizeof(double); ++q) x[q] = ln.at[q];
  }
  const double *u = ln.u, v[3] = {-u[0], -u[1], -u[2]};
  const int i = ln.c0[0], j = ln.c0[1], k = ln.c0[2];
  a.clear();
  b.clear();
  if (!March(M, ln.r, at, i, j, k, u, a, ln.ue[1], all)) {
    std::fprintf(stderr, "line fell below the cut\n");
    std::exit(1);
  }
  if (ln.core == 0) {
    if (!March(M, ln.r, at, i, j, k, v, b, ln.ue[0], all)) {
      std::fprintf(stderr, "tangent below the cut\n");
      std::exit(1);
    }
    std::vector<Raw> c;
    for (int q = static_cast<int>(b.size()) - 1; q >= 0; --q) {
      Raw r = b[q];   // (the half that runs down, turned round)
      std::swap(r.x, r.e);
      for (int z = 0; z < 3; ++z) {
        std::swap(r.xi[z], r.xi[z+3]);
        const double q0 = r.fe[z];
        r.fe[z] = -r.fx[z];
        r.fx[z] = -q0;
      }
      for (double &z : r.n) z = -z;
      c.push_back(r);
    }
    Raw &mm = c.back();
    mm.l += a[0].l;
    mm.x = a[0].x;
    for (int z = 3; z < 6; ++z) mm.xi[z] = a[0].xi[z];
    for (int q = 0; q < 3; ++q) {
      mm.n[q] = a[0].n[q];
      mm.fx[q] = a[0].fx[q];
    }
    for (size_t q = 1; q < a.size(); ++q) c.push_back(a[q]);
    a.swap(c);
    a[0].e = 1;
  } else {
    a[0].e = 0;
    for (int q = 0; q < 3; ++q) ln.ue[0][q] = v[q];
  }
  Count(ln, a);
  for (int d = 0; d < 2; ++d) {
    const Raw &r = d ? a.back() : a[0];
    ln.e[d][0] = r.i;
    M.Slot(r.i, r.j, r.k, r.a, ln.e[d][1], ln.e[d][2]);
    for (int q = 0; q < 2; ++q) ln.xe[d][q] = r.xi[(d ? 4 : 1) + q];
  }
}

//----------------------------------------------------------------------------------------
//! \fn void Team
//! \brief f(t) on nthr threads, t = 0 .. nthr - 1

template <class F>
inline void Team(const int nthr, const F &f) {
  std::vector<std::thread> T;
  for (int t = 0; t < nthr; ++t) {T.emplace_back([&f, t]() {f(t);});}
  for (auto &t : T) {t.join();}
}

//----------------------------------------------------------------------------------------
//! \fn void Each
//! \brief f(o, scratch) for o = a, a + step .. < n, on nthr threads

inline void Each(
    int nthr, int a, int step, int n,
    const std::function<void(int, std::vector<Raw> &, std::vector<Raw> &)> &f) {
  Team(nthr, [&](const int t) {
    std::vector<Raw> x, y;
    const int64_t d = static_cast<int64_t>(nthr)*step;
    for (int64_t o = a + static_cast<int64_t>(t)*step; o < n; o += d) {
      f(static_cast<int>(o), x, y);
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn Set Room
//! \brief the set of the lines want, in this order, with room for their segments

inline Set Room(const std::vector<Line> &want) {
  Set S;
  S.ln = want;
  int64_t n = 0;
  for (Line &l : S.ln) {
    l.s0 = n;
    n += l.ns;
  }
  S.sg.resize(n);
  S.wl.resize(n);
  return S;
}

//----------------------------------------------------------------------------------------
//! \fn void Store
//! \brief line ln's crossings a into its segments; M.Slot gives a cell's slot and lane

template <class M_>
void Store(const M_ &M, const Line &ln, const std::vector<Raw> &a, Set *S) {
  int64_t at = ln.s0;
  for (const Raw &r : a) {
    Seg s;
    int c, z;
    M.Slot(r.i, r.j, r.k, r.a, c, z);
    s.i = r.i;
    s.j = c;
    s.dk = z;
    s.xf = r.x;
    s.xb = r.e;
    s.len = r.l;
    for (int q = 0; q < 3; ++q) {
      s.n[q] = r.n[q];
      s.fe[q] = r.fe[q];
      s.fx[q] = r.fx[q];
    }
    for (int q = 0; q < 6; ++q) {s.xi[q] = r.xi[q];}
    S->sg[at] = s;
    S->wl[at++] = r.l;
  }
}

//----------------------------------------------------------------------------------------
//! \fn Set Segments
//! \brief the segments of the lines want, in this order

template <class M_>
Set Segments(const M_ &M, int nthr, const std::vector<Line> &want) {
  Set S = Room(want);
  Each(nthr, 0, 1, S.ln.size(), [&](int o, std::vector<Raw> &a, std::vector<Raw> &b) {
    Line &ln = S.ln[o];
    Trace(M, ln, a, b);
    Store(M, ln, a, &S);
  });
  return S;
}

//----------------------------------------------------------------------------------------
//! \fn bool Step
//! \brief true where a family by the ladder R exp(-n fd) starts at shell i of the faces
//! rf

inline bool Step(const std::vector<double> &rf, double fd, int i) {
  auto l = [&](int k) {
    return static_cast<int>(floor(log(rf.back()/rf[k])/fd + 1e-9));
  };
  return l(i) > l(i+1);
}

//----------------------------------------------------------------------------------------
//! \fn double EdgeJ
//! \brief by how much J is wrong with one family from shell i to e.  The light of a line
//! depends on its p most at the star's edge, where the depth of the shells along it falls
//! below 1: from 1 to 0 over some shells.  Where it turns, a family w = d ln r wide takes
//! sqrt(2 w) of a cell's directions (mu from 0 to there), and its one line gives them one
//! light: J is wrong by their product with the change of light over the family,
//! dJ = sqrt(2 w) dI (on an uneven star E comes out .4 dJ too high).  I: the mean light
//! of the lines tangent to each shell, RadiationVet::LcEdgeLight

inline double EdgeJ(const std::vector<double> &rf, const std::vector<double> &I, int i,
                    int e) {
  return sqrt(2*log(rf[e]/rf[i]))*fabs(I[i] - I[e]);
}

//----------------------------------------------------------------------------------------
//! \fn std::vector<int> Edges
//! \brief the shells where a family starts: the ladder, and further ones so that dJ
//! (EdgeJ) stays below q.  Beyond face top no cell gives such a line a light of q, and
//! the ladder keeps every nw-th start only: families nw fd wide, of which the one level
//! in a cell takes the directions from 0 to sqrt(2 nw fd) in mu.  They start where that
//! ends below the limb of the edge's disc, rf[top]/sqrt(1 - 2 nw fd), so that no wide
//! family has a line on both sides of the limb

inline std::vector<int> Edges(const std::vector<double> &rf, const std::vector<double> &I,
                              double fd, double q, int top) {
  std::vector<int> o;
  const int n = rf.size() - 1, nw = 4;
  const double c = 1 - 2*nw*fd, far = c > 0 ? rf[top]/sqrt(c) : 2*rf[n];
  for (int i = n - 1, e = n; i >= 0; --i) {
    if (i + 1 < e && EdgeJ(rf, I, i, e) > q) {
      o.push_back(i + 1);
      e = i + 1;
    }
    if (i == 0 || Step(rf, rf[i] < far ? fd : nw*fd, i)) {
      o.push_back(i);
      e = i;
    }
  }
  std::reverse(o.begin(), o.end());
  return o;
}

//----------------------------------------------------------------------------------------
//! \fn bool EdgeFine
//! \brief true if the starts e have the whole ladder below top (else something shining or
//! dark has risen through theirs)

inline bool EdgeFine(const std::vector<double> &rf, double fd, int top,
                     const std::vector<int> &e) {
  for (int i = 1; i < top; ++i) {
    if (Step(rf, fd, i) && !std::binary_search(e.begin(), e.end(), i)) {return false;}
  }
  return true;
}

//----------------------------------------------------------------------------------------
//! \fn double EdgeStep
//! \brief the largest dJ (EdgeJ) of the starts e in a family of more than one shell (one
//! cannot be cut)

inline double EdgeStep(const std::vector<double> &rf, const std::vector<double> &I,
                       const std::vector<int> &e) {
  double m = 0;
  int o = I.size() - 1;
  for (size_t q = e.size(); q-- > 0; o = e[q]) {
    if (o > e[q] + 1) {m = std::max(m, EdgeJ(rf, I, e[q], o));}
  }
  return m;
}

//----------------------------------------------------------------------------------------
//! \fn void BandPaths
//! \brief a line stands for the lines whose p^2 lies in [y0, y1).  In a shell only those
//! with p below its outer radius are there, each on a path of its own: the line's paths
//! there are scaled to their mean (Set::wl), so that the lines' paths fill every shell's
//! volume, from every direction its own share, and the line's depth is the band's mean.
//! (Else the lowest family, level where it turns, would take the share of the lit
//! directions above it: J of a star seen from outside 10 % off, high and low in turn)

template <class M_>
void BandPaths(const M_ &M, Set &S) {
  auto f = [](double a) {return a > 0 ? a*sqrt(a) : 0.0;};
  auto g = [](double a) {return a > 0 ? sqrt(a) : 0.0;};
  for (const Line &l : S.ln) {
    if (!(l.y1 > l.y0)) {continue;}
    int i = -1;
    double x = 1;
    for (int64_t s = l.s0; s < l.s0 + l.ns; ++s) {
      if (S.sg[s].i != i) {
        i = S.sg[s].i;
        const double a = M.rf[i]*M.rf[i], b = M.rf[i+1]*M.rf[i+1];
        x = 2*((f(b - l.y0) - f(b - l.y1)) - (f(a - l.y0) - f(a - l.y1)))/
            (3*(l.y1 - l.y0)*(g(b - l.y) - g(a - l.y)));
      }
      S.wl[s] *= x;
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn double FaceCosine
//! \brief the mean cosine to a sphere's face of radius r of the lines that l stands for
//! (p^2 in [y0, y1), those that reach r), as BandPaths' mean of their paths.  LcFace sets
//! the part of the light that is even in direction to its third; the rest of it presses
//! by this cosine.  With l's own, the middle's of its cell, the rest has the error of
//! where the lines happen to lie in their bands, which jumps from face to face

inline double FaceCosine(const Line &l, double r) {
  auto f = [&](double y) {
    const double a = std::max(0.0, 1 - y/(r*r));
    return a*sqrt(a);
  };
  return 2*r*r*(f(l.y0) - f(l.y1))/(3*(l.y1 - l.y0));
}

//----------------------------------------------------------------------------------------
//! \fn int Bands
//! \brief the families that start in shell i: one, more where the shell is so thick that
//! one would leave the lines further apart than their angle.  A cell sees a family
//! w = d ln r wide under sqrt(2 w) from its horizon: w <= wm = ang^2/2, whatever the mesh

inline int Bands(const std::vector<double> &rf, int i, double wm) {
  return wm > 0 ? std::max(1, static_cast<int>(ceil(log(rf[i+1]/rf[i])/wm - 1e-9))) : 1;
}

//----------------------------------------------------------------------------------------
//! \fn std::vector<Line> Build
//! \brief the lines, one set (p, psi, the place in the cell) for every column of the
//! surface.  nc strata in p^2 and npsi azimuths of lines from the base; a family (Bands)
//! of lines tangent to each shell of g_.edge, nta/2 azimuths (each line runs both ways).
//! Mirrored offsets in pairs: no net sideways bias.  The azimuths turn inside their
//! strata from family to family (v, then 1 - v, both mirrors in each family): a cell sees
//! the light near its horizon along several families, whose azimuths would else all be
//! the same few.  me, nr: this rank makes the lines me, me + nr .. alone, the others'
//! records are zeros

template <class M_>
std::vector<Line> Build(const M_ &M, int nc, int npsi, int nta, int nthr,
                        const Starts &g_, int me, int nr) {
  const double rc = M.rf[0], R = M.rf[M.n1], om = M.Om(), q1 = 0.7548776662466927,
               q2 = 0.5698402909980532;
  if (npsi < 4 || npsi%4 || nta < 4 || nta%4 || nc < 1) {
    std::fprintf(stderr,
                 "ray_lc: ray_lc_nc >= 1, ray_lc_npsi and _nta multiples of 4\n");
    std::exit(1);
  }
  auto fr = [](double x) {return x - floor(x);};
  // the families' shells, from the base up; their numbers count from the top down: the
  // same ones for every base (ya: p^2 where a family begins; it ends where the next one
  // does)
  std::vector<int> fs, fn;
  std::vector<double> ya;
  for (int i = M.n1 - 1; i >= 0; --i) {
    if (i == 0 || std::find(g_.edge.begin(), g_.edge.end(), i) != g_.edge.end()) {
      const int nb = Bands(M.rf, i, g_.wm);
      const double a = M.rf[i]*M.rf[i], b = M.rf[i+1]*M.rf[i+1];
      for (int t = nb - 1; t >= 0; --t) {
        fn.push_back(fs.size());
        fs.push_back(i);
        ya.push_back(t > 0 ? a + t*(b - a)/nb : a);
      }
    }
  }
  std::reverse(fs.begin(), fs.end());
  std::reverse(fn.begin(), fn.end());
  std::reverse(ya.begin(), ya.end());
  ya.push_back(R*R);
  const int nt = fs.size(), ncol = M.Cols(), npt = nta/2, Nc = nc*npsi*ncol,
            Nt = nt*npt*ncol;
  // a stratum's width in p^2 where the lines hang on a face above the base
  // (Starts::hang), and p^2/rc^2 of its line: the middle, else where the line's path in
  // the first shell is the stratum's mean one
  const double rh = M.rf[g_.hang], dy = rh*rh/(nc*(npsi/4));
  auto width = [&](int ag, int qf) {
    return std::max(0.0, std::min(dy, rc*rc - dy*(ag*(npsi/4) + qf)));
  };
  auto corep = [&](int ag, int qf) {
    const int h = npsi/4;
    if (g_.hang > 0) return (dy*(ag*h + qf) + 0.5*width(ag, qf))/(rc*rc);
    const double ya = rc*rc*(ag + static_cast<double>(qf)/h)/nc,
                 yb = std::min(rc*rc*(ag + (qf + 1.0)/h)/nc, rc*rc),
                 r1 = M.rf[1];
    auto Q = [&](double y) {
      return pow(r1*r1 - y, 1.5) - pow(std::max(0.0, rc*rc - y), 1.5);
    };
    const double cm = 2*(Q(ya) - Q(yb))/(3*(yb - ya));
    double lo = ya, hi = yb;
    for (int t = 0; t < 80; ++t) {
      const double y = 0.5*(lo + hi);
      (sqrt(r1*r1 - y) - sqrt(std::max(0.0, rc*rc - y)) < cm ? lo : hi) = y;
    }
    return 0.5*(lo + hi)/(rc*rc);
  };
  auto turn = [&](int f) {
    const double v = fr(0.5 + 0.6180339887498949*(f/2));
    return (f & 1) ? 1 - v : v;
  };
  // a family's p^2 (2/3 up its first shell, or its part of it) and width in p^2, over R^2
  // - rc^2: from its shell to the next family's
  std::vector<double> yp(nt), wp(nt);
  for (int k = 0; k < nt; ++k) {
    const double b = std::min(ya[k+1], M.rf[fs[k]+1]*M.rf[fs[k]+1]),
                 y = ya[k] + 2.0/3*(b - ya[k]);
    yp[k] = (y - rc*rc)/(R*R - rc*rc);
    wp[k] = (ya[k+1] - ya[k])/(R*R - rc*rc);
  }
  std::vector<Line> S(Nc + Nt);
  Each(nthr, me, nr, Nc + Nt, [&](int l, std::vector<Raw> &a, std::vector<Raw> &b) {
    Line &ln = S[l];
    const int core = l < Nc, q0 = core ? l : l - Nc;
    double wst = 1;
    // (a0: the stratum in p, or the family)
    const int fam = q0/ncol, np = core ? npsi : npt, a0 = fam/np, q = fam%np;
    int j, k0;
    M.Col(q0%ncol, j, k0);
    // (psi folded into its mirrors)
    const int h = core ? npsi/4 : npt/2;
    int qf = q, st = 0, sf = 0;
    if (core) {
      if (q >= npsi/2) {
        qf = npsi - 1 - q;
        sf = 1;
      }
      if (qf >= npsi/4) {
        qf = npsi/2 - 1 - qf;
        st = 1;
      }
    } else if (q >= h) {
      qf = npt - 1 - q;
      sf = 1;
    }
    // where in the cell a line starts; a tangent one in the middle: both mirrors hold
    double oj = 0.5, ok = 0.5;
    if (core) {
      const int fb = a0*h + qf;
      oj = fr(0.5 + q1*fb);
      ok = fr(0.5 + q2*fb);
      if (st) oj = 1 - oj;
      if (sf) ok = 1 - ok;
    }
    double u0;   // (p^2 over rc^2; a tangent's between rc^2 and R^2)
    if (core) {
      u0 = corep(a0, qf);
      if (g_.hang > 0) {
        wst = width(a0, qf)*nc*(npsi/4)/(rc*rc);
        if (!(wst > 0)) {return;}
      }
    } else {
      u0 = yp[a0];
      wst *= wp[a0]*nt;
    }
    int FL = 1;
    if (!M.f.empty()) {
      const double p = core ? 0 : sqrt(rc*rc + (R*R - rc*rc)*u0);
      int i = 0;
      while (M.rf[i+1] <= p) ++i;
      FL = M.f[i];
      for (; i < M.n1; ++i) FL = std::min(FL, M.f[i]);
      if (j%FL || k0%FL) {return;}   // (no such start)
      wst *= FL;
    }
    wst *= M.Share(j, k0, FL);   // (the cell's own solid angle)
    double u1 = (qf + turn(core ? a0 : fn[a0]))/np;
    if (st) u1 = 0.5 - u1;
    if (sf) u1 = 1 - u1;
    const double p2 = core ? rc*rc*u0 : rc*rc + (R*R - rc*rc)*u0,
                 psi = (core ? 2 : 1)*M_PI*u1, p = sqrt(p2);
    auto at = M.Begin(j, k0, oj, ok, FL);
    const int hg = core ? g_.hang : 0;
    const double r0 = M.rf[hg], mu = core ? sqrt(1 - p2/(r0*r0)) : 0.0,
                 sm = sqrt(1 - mu*mu);
    double u[3] = {mu, sm*cos(psi), sm*sin(psi)};
    int i = hg > 0 ? hg - 1 : 0;
    if (!core) {
      while (M.rf[i+1] <= p) ++i;
    }
    j /= M.F(i);
    k0 /= M.F(i);
    ln.id = l;
    ln.core = core;
    ln.wd = core ? M_PI*rc*rc*om/Nc : M_PI*(R*R - rc*rc)*om/(2.0*Nt);
    ln.wd *= wst;
    // down to the base: the line starts there, in lane 0 (the place and the direction are
    // the same in every lane)
    if (hg > 0) {
      const double v[3] = {-u[0], -u[1], -u[2]};
      double w[3];
      int c, z;
      if (March(M, r0, at, i, j, k0, v, a, w, false) || a.back().i != 0) {
        std::fprintf(stderr, "ray_lc: a core line misses the base\n");
        std::exit(1);
      }
      const Raw &e = a.back();
      M.Slot(0, e.j, e.k, e.a, c, z);
      M.Cell(0, c, j, k0);
      at = M.Place(0, j, k0, e.xi[4], e.xi[5]);
      i = 0;
      for (int q = 0; q < 3; ++q) u[q] = -w[q];
    }
    ln.y = p2;   // (the lines [y0, y1) in p^2 it stands for: BandPaths)
    if (!core) {
      ln.y0 = ya[a0];
      ln.y1 = ya[a0+1];
    } else if (g_.hang > 0) {
      const double w = width(a0, qf);
      ln.y0 = p2 - 0.5*w;
      ln.y1 = p2 + 0.5*w;
    } else {
      ln.y0 = rc*rc*(a0 + static_cast<double>(qf)/h)/nc;
      ln.y1 = std::min(rc*rc*(a0 + (qf + 1.0)/h)/nc, rc*rc);
    }
    ln.r = core ? rc : p;
    ln.c0[0] = i;
    ln.c0[1] = j;
    ln.c0[2] = k0;
    for (int q = 0; q < 3; ++q) ln.u[q] = u[q];
    const double *x = reinterpret_cast<const double *>(&at);
    for (size_t q = 0; q < sizeof(at)/sizeof(double); ++q) ln.at[q] = x[q];
    Trace(M, ln, a, b, false);
  });
  return S;
}

}  // namespace lc
}  // namespace radvet
#endif  // RAD_VET_CLOSURE_RAYS_LC_GEO_HPP_
