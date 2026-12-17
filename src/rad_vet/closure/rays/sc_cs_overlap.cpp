//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_cs_overlap.cpp
//! \brief <rad_vet>/ray_foot = overlap on the cubed sphere: the overlap table
//! (sc_overlap.hpp) of cells given by their four corners, made by sc_ov_build.cpp.
//!
//! A shell is the convex polyhedron of its cells' corners, each cell two triangles (cut
//! along its convex diagonal). Along n each triangle faces out or in, and the triangles
//! of either kind tile the same silhouette, across seams and cube vertices alike. A
//! cell's branch is the sign of its projected area; a triangle of the other kind (cells
//! seen nearly edge-on) counts to the next cell of its kind. So each cell's light goes on
//! whole, with weights >= 0. Outward readers beyond the shell before: turned light, the
//! inward cells of their own shell.
//!
//!  called from: rays/sc_cs_halo.cpp, rays/sc_cs_sweep.cpp

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <map>
#include <string>
#include <utility>
#include <vector>

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/sc_cs.hpp"
#include "rad_vet/closure/rays/sc_cs_unfold.hpp"
#include "rad_vet/closure/rays/sc_ov_build.hpp"
#include "rad_vet/closure/rays/sc_overlap.hpp"

namespace radvet {

namespace {
using Ldb = long double;

// the unit shell: cells ((panel, eta), xi), their corners, centres and two triangles
struct CsHull {
  int N, nc;
  std::vector<std::array<Ldb, 3>> cor, cen;
  std::vector<std::array<int, 4>> ngb;        // the cells across -xi, xi, -eta, eta
  std::vector<std::array<int, 4>> qd;         // a cell's corners, as pt's e
  std::vector<std::array<int, 3>> tri, tnb;   // (2 c + h): corners, neighbours
  explicit CsHull(const int n) : N(n), nc(6*n*n), cen(nc), ngb(nc), qd(nc), tri(2*nc),
                                tnb(2*nc) {
    const Ldb q4 = 0.25L*std::acos(-1.0L);
    std::map<std::array<int64_t, 3>, int> id;
    std::map<std::pair<int, int>, int> es, et;   // directed edge -> cell side, triangle
    auto det = [&](const int a, const int b, const int c, const int d) {
      Ldb u[3][3];
      const int v[3] = {b, c, d};
      for (int i = 0; i < 3; ++i) {
        for (int e = 0; e < 3; ++e) {u[i][e] = cor[v[i]][e] - cor[a][e];}
      }
      return u[0][0]*(u[1][1]*u[2][2] - u[1][2]*u[2][1]) -
             u[0][1]*(u[1][0]*u[2][2] - u[1][2]*u[2][0]) +
             u[0][2]*(u[1][0]*u[2][1] - u[1][1]*u[2][0]);
    };
    // (tan exact at the panel's edges and middle: one value per shared corner)
    auto tanx = [&](const int i2) -> Ldb {
      return (i2 == 0) ? -1.0L : ((i2 == 2*N) ? 1.0L : ((i2 == N) ? 0.0L :
                                                        std::tan(q4*(i2 - N)/N)));
    };
    for (int c = 0; c < nc; ++c) {
      const int p = c/(N*N), t = (c/N) % N, a = c % N;
      Real fa[3], fb[3], fn[3];
      cubed_sphere::PanelFrame(p, fa, fb, fn);
      auto pt = [&](const int a2, const int t2) {
        const Ldb x = tanx(a2), y = tanx(t2), s = 1.0L/std::sqrt(1.0L + x*x + y*y);
        std::array<Ldb, 3> v;
        for (int e = 0; e < 3; ++e) {v[e] = s*(fa[e]*x + fb[e]*y + fn[e]);}
        return v;
      };
      cen[c] = pt(2*a + 1, 2*t + 1);
      int q[4];
      for (int e = 0; e < 4; ++e) {
        const auto v = pt(2*(a + (e == 1 || e == 2)), 2*(t + (e >= 2)));
        const std::array<int64_t, 3> key = {std::llround(v[0]*1.0e10L),
                                            std::llround(v[1]*1.0e10L),
                                            std::llround(v[2]*1.0e10L)};
        const auto f = id.emplace(key, static_cast<int>(cor.size()));
        if (f.second) {cor.push_back(v);}
        q[e] = f.first->second;
        qd[c][e] = q[e];
      }
      const int side[4] = {2, 1, 3, 0};   // of edge e = (q[e], q[e+1])
      for (int e = 0; e < 4; ++e) {es[{q[e], q[(e + 1) % 4]}] = 4*c + side[e];}
      const int o = (det(q[0], q[1], q[2], q[3]) <= 0.0) ? 0 : 1;   // the convex diagonal
      tri[2*c] = {q[o], q[o+1], q[o+2]};
      tri[2*c+1] = {q[o], q[o+2], q[(o + 3) % 4]};
      for (int h = 0; h < 2; ++h) {
        for (int e = 0; e < 3; ++e) {
          et[{tri[2*c+h][e], tri[2*c+h][(e + 1) % 3]}] = 2*c + h;
        }
      }
    }
    for (const auto &x : es) {
      ngb[x.second/4][x.second % 4] = es.at({x.first.second, x.first.first})/4;
    }
    for (int t = 0; t < 2*nc; ++t) {
      for (int e = 0; e < 3; ++e) {tnb[t][e] = et.at({tri[t][(e + 1) % 3], tri[t][e]});}
    }
  }
};

KOKKOS_INLINE_FUNCTION
Real CsCross(const DvceArray2D<Real> &P, const int i, const int j, const int k) {
  return (P(j,0) - P(i,0))*(P(k,1) - P(i,1)) - (P(j,1) - P(i,1))*(P(k,0) - P(i,0));
}

// the mean of nv corners in the plane
KOKKOS_INLINE_FUNCTION
void CsMid(const DvceArray2D<Real> &P, const int *v, const int nv, Real &x, Real &y) {
  x = y = 0.0;
  for (int e = 0; e < nv; ++e) {
    x += P(v[e],0);
    y += P(v[e],1);
  }
  x /= nv;
  y /= nv;
}

// band positions and global cells of this rank's blocks.  A layered mesh: block m's row
// has N 2^-lf cells per panel edge, lf = bl(m,3); the cells of all rows are numbered
// one after the other, row lf's from Off(lf)
struct CsBand {
  int N, w, c2, c3;
  DvceArray2D<int> bl, nb;
  DvceArray3D<int> cm;
  DvceArray4D<int> ow;
  KOKKOS_INLINE_FUNCTION
  int Off(const int lf) const {
    int o = 0;
    for (int l = 0; l < lf; ++l) {o += 6*(N >> l)*(N >> l);}
    return o;
  }
  // the position of cell g of m's row next to block m (-1: none), its owner's if on
  // this rank
  KOKKOS_INLINE_FUNCTION
  int At(const int m, const int g0) const {
    const int lf = bl(m,3), n = N >> lf, g = g0 - Off(lf);
    int j, k;
    if (!ScCsUnfold(cm, 6*lf + bl(m,0), bl(m,0), g/(n*n), g % n, (g/n) % n, j, k)) {
      return -1;
    }
    j += w - bl(m,1);
    k += w - bl(m,2);
    if (j < 0 || j >= c2 || k < 0 || k >= c3) {return -1;}
    return (ow(m,k,j,0)*c3 + ow(m,k,j,1))*c2 + ow(m,k,j,2);
  }
  // the cell at a position (-1: beyond a cube vertex)
  KOKKOS_INLINE_FUNCTION
  int Cell(const int x) const {
    const int m = x/(c3*c2), lf = bl(m,3), n = N >> lf;
    const int J = bl(m,1) + x % c2 - w, K = bl(m,2) + (x/c2) % c3 - w;
    const bool oj = (J < 0 || J >= n), ok = (K < 0 || K >= n);
    if ((oj && ok) || J < -n || J >= 2*n || K < -n || K >= 2*n) {return -1;}
    int q, a, t;
    ScCsFold(cm, nb, bl(m,0), J, K, n, q, a, t, 6*lf);
    return Off(lf) + (q*n + t)*n + a;
  }
  // across a 2:1 x1 interface: cell g of row lu (lu = lf -+ 1) as block m reads it in
  // its x1 ghost shell (ScX1Hand): returns the position, z its child (0..3, ScX1Layer's
  // ch) in a coarser ghost cell, 4 a coarser donor (read at its first child)
  KOKKOS_INLINE_FUNCTION
  int Across(const int m, const int g0, const int lu, int &z) const {
    const int lf = bl(m,3), n = N >> lf, u = N >> lu, g = g0 - Off(lu);
    const int q = g/(u*u), a = g % u, t = (g/u) % u;
    z = (lu > lf) ? 4 : (2*(t % 2) + a % 2);
    return (lu > lf) ? At(m, Off(lf) + (q*n + 2*t)*n + 2*a)
                     : At(m, Off(lf) + (q*n + t/2)*n + a/2);
  }
  // its inverse: the cell of row lu read at position x as z
  KOKKOS_INLINE_FUNCTION
  int Back(const int x, const int z) const {
    const int lf = bl(x/(c3*c2),3), n = N >> lf, g = Cell(x) - Off(lf);
    const int q = g/(n*n), a = g % n, t = (g/n) % n;
    if (z == 4) {return Off(lf + 1) + (q*n/2 + t/2)*(n/2) + a/2;}
    return Off(lf - 1) + (2*q*n + 2*t + z/2)*(2*n) + 2*a + z % 2;
  }
};

// the hull on the device, and the shell that it is along a direction.  F: the hull of the
// facets, s = F.N/N times finer (ray_foot_layers = finest: the finest layer's, so that
// the shells of all layers are one polyhedron scaled and nest); a cell's 2 s^2 own
// triangles in co
struct CsShell {
  int N, nc, nco, s, mt;
  DvceArray2D<Real> cor, cen;   // (corner, 0..5): x, y, z and what doubles leave out
  DvceArray2D<int> tri, tnb, ngb;
  DvceArray1D<int> tw, tc;      // (triangle): faces in; (cell): its triangles,
  DvceArray2D<int> tl;          // listed in tl
  DvceArray1D<int> tcl;         // (triangle): its own cell
  DvceArray2D<int> co, cq;      // (cell): its own triangles; its four corners
  CsShell(const CsHull &H, const CsHull &F)
      : N(H.N), nc(H.nc), nco(static_cast<int>(F.cor.size())), s(F.N/H.N),
        mt((s > 1) ? (2*s*s + 10) : 12), cor("vet_cs_cor", nco, 6),
        cen("vet_cs_cen", nc, 3), tri("vet_cs_tri", 2*F.nc, 3),
        tnb("vet_cs_tnb", 2*F.nc, 3), ngb("vet_cs_ngb", nc, 4),
        tw("vet_cs_tw", 2*F.nc), tc("vet_cs_tc", nc), tl("vet_cs_tl", nc, mt),
        tcl("vet_cs_tcl", 2*F.nc), co("vet_cs_co", nc, 2*s*s), cq("vet_cs_cq", nc, 4) {
    auto ch = Kokkos::create_mirror_view(cor);
    auto eh = Kokkos::create_mirror_view(cen);
    auto th = Kokkos::create_mirror_view(tri);
    auto nh = Kokkos::create_mirror_view(tnb);
    auto gh = Kokkos::create_mirror_view(ngb);
    auto lh = Kokkos::create_mirror_view(tcl);
    auto oh = Kokkos::create_mirror_view(co);
    auto qh = Kokkos::create_mirror_view(cq);
    for (int c = 0; c < nco; ++c) {
      for (int e = 0; e < 3; ++e) {
        ch(c,e) = static_cast<double>(F.cor[c][e]);
        ch(c,3+e) = static_cast<double>(F.cor[c][e] - static_cast<Ldb>(ch(c,e)));
      }
    }
    for (int c = 0; c < nc; ++c) {
      for (int e = 0; e < 3; ++e) {eh(c,e) = static_cast<double>(H.cen[c][e]);}
      for (int e = 0; e < 4; ++e) {gh(c,e) = H.ngb[c][e];}
      // (fine cell (panel, eta, xi) = (p, s t + u/s, s a + u % s))
      const int p = c/(N*N), t = (c/N) % N, a = c % N, M = F.N;
      auto fc = [&](const int u, const int v) {return (p*M + s*t + u)*M + s*a + v;};
      for (int u = 0; u < s*s; ++u) {
        const int f = fc(u/s, u % s);
        oh(c,2*u) = 2*f;
        oh(c,2*u+1) = 2*f + 1;
        lh(2*f) = lh(2*f+1) = c;
      }
      // (s = 1: the triangles' order, as the corners were always summed)
      const int f0 = fc(0, 0);
      const int q1[4] = {F.tri[2*f0][0], F.tri[2*f0][1], F.tri[2*f0][2],
                         F.tri[2*f0+1][2]};
      const int qs[4] = {F.qd[f0][0], F.qd[fc(0, s - 1)][1], F.qd[fc(s - 1, s - 1)][2],
                         F.qd[fc(s - 1, 0)][3]};
      for (int e = 0; e < 4; ++e) {qh(c,e) = (s > 1) ? qs[e] : q1[e];}
    }
    for (int t = 0; t < 2*F.nc; ++t) {
      for (int e = 0; e < 3; ++e) {
        th(t,e) = F.tri[t][e];
        nh(t,e) = F.tnb[t][e];
      }
    }
    Kokkos::deep_copy(cor, ch);
    Kokkos::deep_copy(cen, eh);
    Kokkos::deep_copy(tri, th);
    Kokkos::deep_copy(tnb, nh);
    Kokkos::deep_copy(ngb, gh);
    Kokkos::deep_copy(tcl, lh);
    Kokkos::deep_copy(co, oh);
    Kokkos::deep_copy(cq, qh);
  }
  void Along(const Real *n, ScOvShell &r) const;
};

void CsShell::Along(const Real *n, ScOvShell &r) const {
  const CsShell h = *this;
  ScOvShell g = r;
  g.nc = nc;
  g.cell = SQR(0.5*M_PI/N);
  const Kokkos::Array<Real, 6> a = ScOvAxes(n);
  ScOvFit(g.P, nco, 4);
  ScOvFit(g.br, nc);
  ScOvFit(g.ps, nc + 1);
  ScOvFit(g.pc, tri.extent_int(0), 4);
  ScOvFit(g.fr, nc, 4);
  ScOvFit(g.qd, nc, 4);
  ScOvFit(g.zq, nco);
  const Real dn0 = n[0], dn1 = n[1], dn2 = n[2];
  Kokkos::deep_copy(h.tc, 0);
  Kokkos::parallel_for("vet_cs_corner", Kokkos::RangePolicy<>(DevExeSpace(), 0, nco),
  KOKKOS_LAMBDA(const int c) {
    const ScDd x[3] = {ScDd(h.cor(c,0), h.cor(c,3)), ScDd(h.cor(c,1), h.cor(c,4)),
                       ScDd(h.cor(c,2), h.cor(c,5))};
    ScOvAcross(g, c, a, x);
    g.zq(c) = dn0*(h.cor(c,0) + h.cor(c,3)) + dn1*(h.cor(c,1) + h.cor(c,4)) +
              dn2*(h.cor(c,2) + h.cor(c,5));
  });
  // the sphere moments: each cell's grid corners labelled by the index steps of its
  // slopes (the neighbours' centres, as the slopes' maps below), on every cell
  Kokkos::parallel_for("vet_cs_label", Kokkos::RangePolicy<>(DevExeSpace(), 0, nc),
  KOKKOS_LAMBDA(const int c) {
    Real j[3], l[3];
    for (int e = 0; e < 3; ++e) {
      j[e] = h.cen(h.ngb(c,1),e) - h.cen(h.ngb(c,0),e);
      l[e] = h.cen(h.ngb(c,3),e) - h.cen(h.ngb(c,2),e);
    }
    int lb[4] = {-1, -1, -1, -1};
    for (int e = 0; e < 4; ++e) {
      const int q = h.cq(c,e);
      Real dj = 0.0, dl = 0.0;
      for (int f = 0; f < 3; ++f) {
        dj += (h.cor(q,f) - h.cen(c,f))*j[f];
        dl += (h.cor(q,f) - h.cen(c,f))*l[f];
      }
      const int x = 2*(dj >= 0.0) + (dl >= 0.0);
      lb[x] = (lb[x] < 0) ? q : -2;
    }
    const bool ok = (lb[0] >= 0 && lb[1] >= 0 && lb[2] >= 0 && lb[3] >= 0);
    for (int e = 0; e < 4; ++e) {g.qd(c,e) = ok ? lb[e] : -1;}
  });
  Kokkos::parallel_for("vet_cs_side", Kokkos::RangePolicy<>(DevExeSpace(), 0, nc),
  KOKKOS_LAMBDA(const int c) {
    Real x = 0.0;
    for (int i = 0; i < 2*h.s*h.s; ++i) {
      const int t = h.co(c,i);
      const Real y = CsCross(g.P, h.tri(t,0), h.tri(t,1), h.tri(t,2));
      h.tw(t) = (y < 0.0);
      x += y;
    }
    g.br(c) = (x < 0.0) ? 0 : 1;
  });
  // a triangle's cell: its own, or of the cells of its kind next to triangles of its
  // kind the one whose centre lies nearest its centroid in the plane (not the first
  // found: the search's order has a handedness, the nearest cell none)
  const int nc_ = nc;
  int bad = 0;
  const int nt = tri.extent_int(0);
  Kokkos::parallel_reduce("vet_cs_own", Kokkos::RangePolicy<>(DevExeSpace(), 0, nt),
  KOKKOS_LAMBDA(const int t, int &nb) {
    int o = h.tcl(t), Q[24], m = 1;
    Q[0] = t;
    const int w = h.tw(t);
    const int vt[3] = {h.tri(t,0), h.tri(t,1), h.tri(t,2)};
    Real tx, ty, dm = 0.0;
    CsMid(g.P, vt, 3, tx, ty);
    for (int i = 0; g.br(h.tcl(t)) == w && i < m; ++i) {
      for (int e = 0; e < 3; ++e) {
        const int x = h.tnb(Q[i],e), c = h.tcl(x);
        if (h.tw(x) != w) {continue;}
        if (g.br(c) != w) {
          const int vc[4] = {h.cq(c,0), h.cq(c,1), h.cq(c,2), h.cq(c,3)};
          Real cx, cy;
          CsMid(g.P, vc, 4, cx, cy);
          const Real dd = SQR(cx - tx) + SQR(cy - ty);
          if (g.br(o) == w || dd < dm || (dd == dm && c < o)) {
            o = c;
            dm = dd;
          }
          continue;
        }
        bool old = false;
        for (int q = 0; q < m; ++q) {old = old || (Q[q] == x);}
        if (!old && m < 24) {Q[m++] = x;}
      }
    }
    const int p = Kokkos::atomic_fetch_add(&h.tc(o), 1);
    if (g.br(o) == w || p >= h.mt) {
      ++nb;
      return;
    }
    h.tl(o,p) = t;
  }, bad);
  if (bad > 0) {ScCsFatal("ray_foot: a facet without a cell of its branch");}
  Kokkos::parallel_scan("vet_cs_pieces", Kokkos::RangePolicy<>(DevExeSpace(), 0, nc + 1),
  KOKKOS_LAMBDA(const int c, int &v, const bool fin) {
    if (fin) {g.ps(c) = v;}
    if (c == nc_) {return;}
    // (its own two triangles in one piece if that is convex)
    bool one = (h.s == 1 && h.tc(c) == 2 && h.tl(c,0)/2 == c && h.tl(c,1)/2 == c);
    const int q[4] = {h.cq(c,0), h.cq(c,1), h.cq(c,2), h.cq(c,3)};
    const Real sg = (g.br(c) == 0) ? -1.0 : 1.0;
    Real x[4], y = 0.0;
    for (int e = 0; e < 4; ++e) {
      x[e] = sg*CsCross(g.P, q[e], q[(e + 1) % 4], q[(e + 2) % 4]);
      y = fmax(y, x[e]);
    }
    for (int e = 0; e < 4; ++e) {one = one && x[e] > 1.0e-6*y;}
    v += one ? 1 : h.tc(c);
  });
  const ScOvShell q = g;
  Kokkos::parallel_for("vet_cs_list", Kokkos::RangePolicy<>(DevExeSpace(), 0, nc),
  KOKKOS_LAMBDA(const int c) {
    const int k = h.tc(c), p0 = q.ps(c), in = (q.br(c) == 0);
    for (int i = 1; i < k; ++i) {   // (by triangle: the same order on every layout)
      const int t = h.tl(c,i);
      int j = i;
      for (; j > 0 && h.tl(c,j-1) > t; --j) {h.tl(c,j) = h.tl(c,j-1);}
      h.tl(c,j) = t;
    }
    if (q.ps(c+1) - p0 < k) {
      const int v[4] = {h.cq(c,0), h.cq(c,1), h.cq(c,2), h.cq(c,3)};
      for (int e = 0; e < 4; ++e) {q.pc(p0,e) = v[in ? (3 - e) : e];}
    } else {
      for (int i = 0; i < k; ++i) {
        const int t = h.tl(c,i);
        q.pc(p0+i,0) = h.tri(t,0);
        q.pc(p0+i,1) = h.tri(t,in ? 2 : 1);
        q.pc(p0+i,2) = h.tri(t,in ? 1 : 2);
        q.pc(p0+i,3) = q.pc(p0+i,2);
      }
    }
    // the slopes' steps from the neighbours' centres, if all are of its branch and it has
    // its own triangles only
    bool ok = (k == 2*h.s*h.s);
    for (int i = 0; ok && i < k; ++i) {ok = (h.tcl(h.tl(c,i)) == c);}
    for (int e = 0; e < 4; ++e) {ok = ok && q.br(h.ngb(c,e)) == q.br(c);}
    Real v[4] = {0.0, 0.0, 0.0, 0.0};
    for (int e = 0; ok && e < 3; ++e) {
      const Real j = 0.5*(h.cen(h.ngb(c,1),e) - h.cen(h.ngb(c,0),e));
      const Real l = 0.5*(h.cen(h.ngb(c,3),e) - h.cen(h.ngb(c,2),e));
      v[0] += a[e]*j;
      v[1] += a[3+e]*j;
      v[2] += a[e]*l;
      v[3] += a[3+e]*l;
    }
    for (int e = 0; e < 4; ++e) {q.fr(c,e) = v[e];}
  });
  r = q;
  r.Finish();
}
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScCsOvTable
//! \brief the table of this rank's readers, once per set (before the compact lists, as
//! ScOvTable); vgd_mr takes the branch of the projected areas

void RadiationVet::ScCsOvTable() {
  if (vgd_ov != nullptr && vgd_ov->alpha == g_vgd_tab_alpha) {return;}
  if (ScOvKept()) {   // (a kept table: vgd_mr may be the set's fresh ScTables one)
    ScCsOvBranch();
    return;
  }
  Kokkos::Timer tbuild;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, n = vgd_n, wb = vgd_w, N = vgd_csn;
  const int nmb = pmy_pack->nmb_thispack, c2 = nx2 + 2*wb, c3 = nx3 + 2*wb;
  const int nkj = nx3*nx2, nb = nmb*c3*c2;
  vgd_ov = new ScOverlap;
  ScOverlap &T = *vgd_ov;
  T.alpha = g_vgd_tab_alpha;
  const bool say = (global_variable::my_rank == 0) && (vgd_ov_n++ == 0);
  T.check = (cln_verbose > 1);
  // the mixed rows' surface moments (ScOvK::FootSurf), the ratio lattice 4x finer (a
  // blend of two tables costs the moments' order ~.3); true-sphere surface moments, 4
  // samples per reader edge (CSEX 2.19/1.88 vs 2.16/1.64, cost in the noise, 1|4|5 ranks
  // bitwise)
  // (ray_strip: every strip is walked from its own entry point, no moments)
  T.face = cln_strip;
  T.sw = !T.face;
  T.sq = T.sw ? 4 : 0;
  // (with the true-sphere moments a 2x finer ratio lattice: a mixed reader's value
  // blended linearly in s^2 between two ratios errs by ~ step^2 x its curvature, which
  // grows as 1/h with the turned share sweeping a cell: O(h) at 0.25, below h^2 at 0.125)
  T.hsf = T.sw ? ((T.sq > 0) ? 0.125 : 0.25) : 1.0;
  // (several MeshBlocks along x1: the radii of every level, each block's rows its own,
  // a level's first shell read from its x1 ghost shell, ScX1Hand, as sp's ScOvTable;
  // a layered mesh: one shell per row lf, a table per 2:1 interface, Layers, whose
  // donors on the other row ScCsOvHand reads)
  const int n1 = indcs.nx1, nl = vgd_nb1;
  const std::vector<double> r = ScOvRadii();
  std::vector<int> lf(nl), ex(nl, 0), sh(nmb, 0);
  for (int lv = 0; lv < nl; ++lv) {
    lf[lv] = pmy_pack->pmesh->LayF(lv);
    while ((1 << ex[lv]) < lf[lv]) {++ex[lv];}
  }
  const int nlf = *std::max_element(ex.begin(), ex.end()) + 1;
  const CsBand B = {N, wb, c2, c3, vgd_csblk, vgd_csnb, vgd_cscm, vgd_csown};
  auto blh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_csblk);
  std::vector<CsShell> H;
  // ray_foot_layers = finest: every row's cells of the finest row's facets
  const int emin = *std::min_element(ex.begin(), ex.end());
  const CsHull hf(N >> emin);
  for (int e = 0; e < nlf; ++e) {
    const CsHull hc(N >> e);
    H.emplace_back(hc, (e > emin) ? hf : hc);
  }
  // ray_strip: the readers beside each block (Rims), their cells g on its row
  const int nrc = T.face ? c3*c2 : 0;
  DvceArray2D<int> rcl("vet_cs_rcl", nmb, nrc);
  if (T.face) {
    DvceArray3D<Real> ruv("vet_cs_ruv", nmb, nrc, 3);
    std::vector<ScOvNear> at(nmb);
    std::vector<int> cl(nmb);
    double lmax = 1.0;
    for (size_t q = 1; q < r.size(); ++q) {
      if (r[q-1] > 0.0) {lmax = std::max(lmax, r[q]/r[q-1]);}
    }
    for (int m = 0; m < nmb; ++m) {
      const int e = blh(m,3), nm = N >> e, o = B.Off(e);
      const double h = 0.5*M_PI/nm, q4 = 0.25*M_PI;
      cl[m] = m;
      at[m].cs = true;
      cubed_sphere::PanelFrame(blh(m,0), at[m].a, at[m].b, at[m].c);
      at[m].lo[0] = (blh(m,1) - 1.5)*h - q4;
      at[m].hi[0] = (blh(m,1) + nx2 + 1.5)*h - q4;
      at[m].lo[1] = (blh(m,2) - 1.5)*h - q4;
      at[m].hi[1] = (blh(m,2) + nx3 + 1.5)*h - q4;
      auto cen = H[e].cen;
      par_for("vet_cs_beside", DevExeSpace(), 0, nrc - 1, KOKKOS_LAMBDA(const int c) {
        const int k = c/c2, j = c % c2;
        const bool own = (k >= wb && k < wb + nx3 && j >= wb && j < wb + nx2);
        const int g = own ? -1 : (B.Cell(m*nrc + c) - o);
        rcl(m,c) = -1;
        if (g < 0) {return;}
        // (a cell that two places of the band show: the one that its donors' have)
        int ju, ku;
        if (!ScCsUnfold(B.cm, 6*e + B.bl(m,0), B.bl(m,0), g/(nm*nm), g % nm, (g/nm) % nm,
                        ju, ku) || ju - B.bl(m,1) + wb != j || ku - B.bl(m,2) + wb != k) {
          return;
        }
        rcl(m,c) = g;
        for (int x = 0; x < 3; ++x) {ruv(m,c,x) = cen(g,x);}
      });
    }
    T.Rims(rcl, ruv, at, vgd_dir, n, lmax, 0.5*M_PI/N, c2);
    T.RimRows(cl, sh, nkj, n);
  }
  const int nc1 = nmb*(nkj + T.nrim)*n;
  T.Ratios(r, vgd_x1lv, n1, indcs.is, pmy_pack->pcoord->x1v.extent_int(1), 0.5*M_PI/N,
           lf, sh, nc1);
  const int nt = T.nt = static_cast<int>(T.lam.size());
  for (int lv = 0; lv + 1 < nl; ++lv) {
    if (lf[lv] != lf[lv+1]) {T.fl.push_back(lv);}
  }
  T.Layers(r, vgd_x1lv, n1, indcs.is, sh, nc1);
  const int nk = static_cast<int>(T.lam.size()), nq = nk - nt;
  std::vector<int> ka;
  std::vector<double> la;
  for (int a = 0; a < nk; ++a) {
    bool u = false;
    for (int lv = 0; lv < nl; ++lv) {u = u || T.use[lv*nk + a];}
    if (!u) {continue;}
    ka.push_back(a);
    la.push_back(T.lam[a]);
  }
  const int ng = H[0].nc, NG = B.Off(nlf);
  DvceArray2D<int> ngb_("vet_cs_ngb", NG, 4);   // (the rows' cells one after the other)
  for (int e = 0; e < nlf; ++e) {
    auto h_ = H[e].ngb;
    const int o = B.Off(e);
    par_for("vet_cs_ngb", DevExeSpace(), 0, H[e].nc - 1, 0, 3,
    KOKKOS_LAMBDA(const int c, const int f) {ngb_(o + c,f) = o + h_(c,f);});
  }
  auto dh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_dir);
  RV_REALLOC(T.ar, nc1);
  auto ar_ = T.ar;
  T.br = DvceArray2D<char>("vet_cs_br", NG, n);
  auto br = T.br;
  if (1.0*nk*nc1 >= 2147483647.0 || 6.0*nb >= 2147483647.0) {
    ScCsFatal("ray_foot: too many donors on a rank");
  }
  const int nx = (nq > 0) ? 6*nb : nb;   // (across an interface: nb + 5 position + child)
  ScOvBuild tab[2] = {{nk, nc1, n, nx}, {nk, nc1, n, nx} };
  DvceArray1D<int> rd("vet_cs_rd", nkj), mp("vet_cs_mp", ng), mi("vet_cs_mi", ng);
  DvceArray1D<int> rr("vet_cs_rr", T.nrim);
  auto rim_ = T.rim;
  for (int p = 0; p < 2; ++p) {
    tab[p].Tables(ka, la);
    tab[p].sw = T.sw;
    tab[p].sq = T.sq;
  }
  std::vector<ScOvShell> gs(nlf);
  for (int d = 0; d < n; ++d) {
    const Real v[3] = {dh(d,0), dh(d,1), dh(d,2)};
    for (int e = 0; e < nlf; ++e) {
      H[e].Along(v, gs[e]);
      const ScOvShell g = gs[e];
      const int o = B.Off(e);
      par_for("vet_cs_branch", DevExeSpace(), 0, H[e].nc - 1, KOKKOS_LAMBDA(const int c) {
        br(o + c,d) = g.br(c) + ((g.fr(c,0) != 0.0 || g.fr(c,1) != 0.0) ? 2 : 0);
      });
    }
    for (int m = 0; m < nmb; ++m) {
      const int e = blh(m,3), nm = N >> e, o = B.Off(e), lv = vgd_x1lv[m];
      const ScOvShell g = gs[e];
      par_for("vet_cs_readers", DevExeSpace(), 0, nkj - 1, KOKKOS_LAMBDA(const int t) {
        rd(t) = (B.bl(m,0)*nm + B.bl(m,2) + t/nx2)*nm + B.bl(m,1) + t % nx2;
        ar_((m*nkj + t)*n + d) = g.S(rd(t),0);
      });
      par_for("vet_cs_place", DevExeSpace(), 0, H[e].nc - 1, KOKKOS_LAMBDA(const int c) {
        int x = B.At(m, o + c);
        for (int f = 0; f < 4 && br(o + c,d) > 1; ++f) {
          if (B.At(m, ngb_(o + c,f)) < 0) {x = -1;}
        }
        mp(c) = x;
      });
      par_for("vet_cs_rr", DevExeSpace(), 0, T.nrim - 1, KOKKOS_LAMBDA(const int t) {
        rr(t) = (rim_(m,d,t) < 0) ? -1 : rcl(m,rim_(m,d,t));
      });
      for (int p = 0; p < 2; ++p) {
        tab[p].Add(g, g, rd, p, d, m*nkj, mp, mp);
        if (T.nrim > 0) {tab[p].Add(g, g, rr, p, d, nmb*nkj + m*T.nrim, mp, mp);}
      }
      for (int q = 0; q < nq; ++q) {   // (m's level next to interface q)
        const int p = lv - T.fl[q];
        if (p < 0 || p > 1) {continue;}
        const int u = ex[T.fl[q] + 1 - p], ou = B.Off(u);
        par_for("vet_cs_across", DevExeSpace(), 0, H[u].nc - 1,
                KOKKOS_LAMBDA(const int c) {
          int z, zf, y = B.Across(m, ou + c, u, z);
          int x = (y < 0) ? -1 : (nb + 5*y + z);
          for (int f = 0; f < 4 && br(ou + c,d) > 1; ++f) {
            if (B.Across(m, ngb_(ou + c,f), u, zf) < 0) {x = -1;}
          }
          mi(c) = x;
        });
        tab[p].Tables({nt + q}, {T.lam[nt + q]});
        tab[p].Add(g, gs[u], rd, p, d, m*nkj, mi, mp);
        tab[p].Tables(ka, la);
      }
    }
  }
  const double worst = fmax(tab[0].worst, tab[1].worst);
  if (!(worst < 1.0e-12)) {
    ScCsFatal("ray_foot: a reader is not covered, off by " + std::to_string(worst));
  }
  // the donors' cells and those of their slopes (without slopes: itself); across an
  // interface their children too (ScCsOvHand), packed: slopes, then 3 bits per cell
  int ndm = 1, bad = 0;
  double mib = 0.0;
  for (int p = 0; p < 2; ++p) {
    DvceArray1D<int64_t> dl("vet_cs_dl", 1);
    tab[p].End(T.st[p], T.of[p], T.w[p], dl, T.nd[p]);
    const int n0 = T.nd[p][0], nd = n0 + T.nd[p][1];
    Kokkos::parallel_reduce("vet_cs_nl", Kokkos::RangePolicy<>(DevExeSpace(), 0, n0),
    KOKKOS_LAMBDA(const int o, int &x) {x += (dl(o) >= int64_t{nb}*n);}, T.nl[p]);
    const int na = n0 - T.nl[p];
    Kokkos::realloc(T.ad[p], std::max(nd, 1), 6);
    Kokkos::realloc(T.lz[p], std::max(T.nl[p], 1));
    auto ad_ = T.ad[p];
    auto z_ = T.lz[p];
    int b = 0;
    const bool sph = (T.sq > 0);
    Kokkos::parallel_reduce("vet_cs_donors", Kokkos::RangePolicy<>(DevExeSpace(), 0, nd),
    KOKKOS_LAMBDA(const int o, int &s) {
      const int x = static_cast<int>(dl(o)/n), d = static_cast<int>(dl(o) % n);
      ad_(o,5) = d;
      if (x < nb) {
        const int c = B.Cell(x);
        ad_(o,0) = x;
        // (the sphere moments: limb cells too, from the neighbours in the band on the
        // donor's branch: the others are not swept yet in this pass, or not sent
        // (the read mask); one missing of a pair: the one-sided slope, ScCsOvFoot)
        const bool mp = (br(c,d) > 1);
        for (int f = 0; f < 4; ++f) {
          const int g = ngb_(c,f), y = B.At(x/(c3*c2), g);
          const bool own = mp || (sph && g >= 0 && y >= 0 &&
                                  (br(g,d) & 1) == (br(c,d) & 1));
          ad_(o,1+f) = own ? y : x;
        }
        return;
      }
      const int y = (x - nb)/5, z = (x - nb) % 5, c = B.Back(y, z), m = y/(c3*c2);
      const int u = B.bl(m,3) + ((z == 4) ? 1 : -1);
      const bool on = (br(c,d) > 1);
      int zz = 2*z + on;
      ad_(o,0) = y;
      for (int f = 0; f < 4; ++f) {
        int zf = z;
        ad_(o,1+f) = on ? B.Across(m, ngb_(c,f), u, zf) : y;
        zz |= zf << (4 + 3*f);
        s += (ad_(o,1+f) < 0);
      }
      z_(o - na) = zz;
    }, b);
    bad += b;
    ndm = std::max(ndm, nd);
    mib += (28.0*tab[p].ne + 4.0*T.st[p].size() + 24.0*nd)/1048576.0;
  }
  if (bad > 0) {ScCsFatal("ray_foot: a donor's slope cell across a 2:1 interface is not "
                          "in the band (vet_gd_band_width)");}
  RV_REALLOC(T.q, ndm, 3);
  RV_REALLOC(T.v5, std::max(1, std::max(T.nl[0], T.nl[1])), 5);
  DevExeSpace().fence();
  const double tmade = tbuild.seconds();
  ScCsOvBranch();
  // are the donors read in full?  (a portion of the directions at a time) Each table on
  // each level that reads it, then each interface: its readers on either side, its
  // donors the inward cells above it and the outward ones below
  const int nd1 = std::min(n, std::max(1, (1 << 22)/NG));
  DvceArray1D<Real> gt("vet_cs_got", 3*NG*nd1), aa("vet_cs_area", NG*nd1);
  auto xf_ = vgd_x1f;
  auto mr_ = vgd_mr;
  const int nka = static_cast<int>(ka.size());
  for (int y = 0; y < nka*nl + nq; ++y) {
    const int q = y - nka*nl, a = (q < 0) ? ka[y % nka] : (nt + q);
    const int L[2] = {(q < 0) ? (y/nka) : T.fl[q], (q < 0) ? (y/nka) : (T.fl[q] + 1)};
    if (q < 0 && !T.use[L[0]*nk + a]) {continue;}
    ScOvFull full(SQR(0.5*M_PI*std::max(lf[L[0]], lf[L[1]])/N));
    const int a0 = a*nc1;
    const Real lay = T.lam[a];
    for (int d0 = 0; d0 < n; d0 += nd1) {
      const int nd = std::min(nd1, n - d0), nv = NG*nd;
      Kokkos::deep_copy(gt, 0.0);
      Kokkos::deep_copy(aa, 0.0);
      for (int p = 0; p < 2; ++p) {
        auto st_ = T.st[p];
        auto of_ = T.of[p];
        auto w_ = T.w[p];
        auto ad_ = T.ad[p];
        auto z_ = T.lz[p];
        const int n0 = T.nd[p][0], na = n0 - T.nl[p], lp = L[p];
        const Real l2 = p ? SQR(lay) : 1.0/SQR(lay);
        par_for("vet_cs_full", DevExeSpace(), 0, nmb*nkj - 1, 0, nd - 1,
        KOKKOS_LAMBDA(const int t, const int dd) {
          const int c = t*n + d0 + dd, m = t/nkj, k = (t/nx2) % nx3, j = t % nx2;
          if ((xf_(m) >> 3) != lp) {return;}
          const bool row = (st_(a0 + c + 1) != st_(a0 + c));
          if ((q < 0) ? row : (ScInward(mr_(m,wb + k,wb + j,d0 + dd)) == (p == 1))) {
            aa(dd*NG + B.Cell((m*c3 + wb + k)*c2 + wb + j)) = ar_(c);
          }
          for (int e = st_(a0 + c); e < st_(a0 + c + 1); ++e) {
            const int o = of_(e), x = ad_(o,0);
            const int u = dd*NG + ((o >= na && o < n0) ? B.Back(x, (z_(o - na) >> 1) & 7)
                                                       : B.Cell(x));
            const Real f = ar_(c)*((o < n0) ? l2 : 1.0);
            for (int z = 0; z < 3; ++z) {Kokkos::atomic_add(&gt(z*nv + u), w_(e,z)*f);}
          }
        });
      }
      auto gh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), gt);
      auto ah = Kokkos::create_mirror_view_and_copy(HostMemSpace(), aa);
      std::vector<double> got(gh.data(), gh.data() + 3*nv);
      std::vector<double> area(ah.data(), ah.data() + nv);
      std::vector<char> ok(nv, 1);
      full.Add(got, area, {}, ok);
    }
    // (the donors: every cell of the level's row | an interface's two classes)
    int64_t want = static_cast<int64_t>(6*SQR(N/lf[L[0]]))*n;
    if (q >= 0) {
      const int o0 = B.Off(ex[L[0]]), o1 = B.Off(ex[L[1]]), n0c = 6*SQR(N/lf[L[0]]);
      Kokkos::parallel_reduce("vet_cs_want", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                              (n0c + 6*SQR(N/lf[L[1]]))*n),
      KOKKOS_LAMBDA(const int x, int64_t &s) {
        const int c = x/n, d = x % n;
        s += (c < n0c) ? (br(o0 + c,d) % 2 == 1) : (br(o1 + c - n0c,d) % 2 == 0);
      }, want);
    }
    const std::string what = (q >= 0) ? ("interface " + std::to_string(q)) :
                             ("table " + std::to_string(a) +
                              ((nl > 1) ? (", x1 level " + std::to_string(L[0])) : ""));
    if (full.End(what) != want) {
      ScCsFatal("ray_foot: " + what + ": not every donor was checked");
    }
  }
  T.H.assign(2*nl*n1*2*n, 0.0);
  if (T.face) {
    RV_REALLOC(T.mc, nl, nmb);
    auto mh = Kokkos::create_mirror_view(T.mc);
    for (int x = 0; x < nl*nmb; ++x) {
      mh(x/nmb,x % nmb) = (vgd_x1lv[x % nmb] == x/nmb) ? (x % nmb) : -1;
    }
    Kokkos::deep_copy(T.mc, mh);
    const std::string t = T.Turned(lf, n1, nc1, nkj*n, n);
    if (say) {std::cout << t;}
  }
  if (say) {
    const double nr = tab[0].rows + tab[1].rows;
    std::cout << "<rad_vet> ray_foot = overlap (cubed sphere): " << nk << " tables, "
              << (tab[0].ne + tab[1].ne)/nr << " donors per ray (at most "
              << std::max(tab[0].longest, tab[1].longest) << "), "
              << mib + 8.0*(T.q.size() + T.ar.size())/1048576.0 << " MiB, cover - 1 "
              << worst << ", with two doubles " << (tab[0].fine + tab[1].fine)/nr
              << " of the rows, " << T.nsw << " branches by area, across interfaces "
              << T.nl[0] << " | " << T.nl[1] << " donors, made in " << tmade
              << " s, donors checked in " << tbuild.seconds() - tmade << " s";
    if (T.face) {
      std::cout << "; light per (shell, direction) kept to " << T.wface
                << ", readers beside a block: at most " << T.nrim << " per direction";
    }
    std::cout << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScCsOvBranch
//! \brief the table's branch at every band position of vgd_mr, each time ScTables has
//! filled it; a reader without a row in its pass stops the run

void RadiationVet::ScCsOvBranch() {
  ScOverlap &T = *vgd_ov;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int n = vgd_n, wb = vgd_w, nx2 = indcs.nx2, nkj = indcs.nx3*nx2;
  const int nmb = pmy_pack->nmb_thispack, c2 = nx2 + 2*wb, c3 = indcs.nx3 + 2*wb;
  const CsBand B = {vgd_csn, wb, c2, c3, vgd_csblk, vgd_csnb, vgd_cscm, vgd_csown};
  auto br = T.br;
  auto mr_ = vgd_mr;
  Kokkos::parallel_reduce("vet_cs_side_mu", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                                                                  nmb*c3*c2),
  KOKKOS_LAMBDA(const int x, int &s) {
    const int c = B.Cell(x), m = x/(c3*c2), kk = (x/c2) % c3, jj = x % c2;
    for (int d = 0; c >= 0 && d < n; ++d) {
      const bool in = (br(c,d) % 2 == 0);
      Real &u = mr_(m,kk,jj,d);
      if (ScInward(u) == in) {continue;}
      u = in ? -fabs(u) : fmax(fabs(u), 2.0e-12);
      ++s;
    }
  }, T.nsw);
  int bad = 0;
  const int nk = static_cast<int>(T.lam.size());
  auto xf_ = vgd_x1f;
  for (int a = 0; a < nk; ++a) {
    const int a0 = a*nmb*(nkj + T.nrim)*n, fq = (a < T.nt) ? -1 : T.fl[a - T.nt];
    bool u = (fq >= 0);   // (read by a shell of any level along x1; an interface's by
    for (int lv = 0; lv < vgd_nb1; ++lv) {u = u || T.use[lv*nk + a];}   // its two)
    const auto s0 = T.st[0], s1 = T.st[1];
    int b = 0;
    Kokkos::parallel_reduce("vet_cs_rows", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                                                    u ? nmb*nkj*n : 0),
    KOKKOS_LAMBDA(const int c, int &s) {
      const int t = c/n, e = a0 + c;
      const bool in = ScInward(mr_(t/nkj,wb + (t/nx2) % (nkj/nx2),wb + t % nx2,c % n));
      if (fq >= 0 && (xf_(t/nkj) >> 3) != fq + (in ? 0 : 1)) {return;}
      s += (in ? (s0(e+1) == s0(e)) : (s1(e+1) == s1(e)));
    }, b);
    bad += b;
  }
  if (bad > 0) {ScCsFatal("ray_foot: a reader without a row in its pass");}
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScCsOvFoot
//! \brief the donors' intensities and limited slopes for the readers on shell i from
//! shell iu (summed in the sweep, ScOvK::Foot); turn: as ScOvFoot's

void RadiationVet::ScCsOvFoot(const bool inw, const int i, const int iu,
                              const bool turn) {
  ScOverlap &T = *vgd_ov;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int p = inw ? 0 : 1, n0 = T.nd[p][0], nt = n0 + T.nd[p][1], n = vgd_n;
  const int c2 = indcs.nx2 + 2*vgd_w, c3 = indcs.nx3 + 2*vgd_w, na = n0 - T.nl[p];
  auto A_ = T.ad[p];
  auto q_ = T.q;
  auto vi_ = vgd_i;
  const bool face = T.face;
  ScOvStep Q(face, inw, turn, i, iu, iu, n0, nt);
  Kokkos::parallel_for("vet_vgdcs_donor", Kokkos::RangePolicy<>(DevExeSpace(), Q.c0,
                                                              Q.c1),
  KOKKOS_LAMBDA(const int c) {
    if (c >= na && c < n0) {return;}   // (across an interface: ScCsOvHand)
    const int s = (c < n0) ? iu : Q.it, d = A_(c,5);
    auto rd = [&](const int f) -> Real {
      const int x = A_(c,f);
      return vi_(x/(c3*c2),d,(x/c2) % c3,x % c2,s);
    };
    const Real u = rd(0);
    q_(c,0) = u;
    Real sl[2] = {0.0, 0.0};
    const bool e0 = A_(c,1) != A_(c,0), e1 = A_(c,2) != A_(c,0);
    const bool e2 = A_(c,3) != A_(c,0), e3 = A_(c,4) != A_(c,0);
    if (e0 || e1 || e2 || e3) {
      const Real v0 = rd(1), v1 = rd(2), v2 = rd(3), v3 = rd(4);
      // (central; a neighbour off the donor's branch (itself here): one-sided)
      sl[0] = (e0 && e1) ? 0.5*(v1 - v0) : (e1 ? v1 - u : (e0 ? u - v0 : 0.0));
      sl[1] = (e2 && e3) ? 0.5*(v3 - v2) : (e3 ? v3 - u : (e2 ? u - v2 : 0.0));
      const Real hi = fmax(u, fmax(fmax(v0, v1), fmax(v2, v3))) - u;
      const Real lo = u - fmin(u, fmin(fmin(v0, v1), fmin(v2, v3)));
      // (2^-50 below the bound: no round-off below zero)
      const Real h = 0.5*(fabs(sl[0]) + fabs(sl[1])), b = fmin(hi, lo)*(1.0 - 8.9e-16);
      if (h > b) {
        sl[0] *= b/h;
        sl[1] *= b/h;
      }
    }
    q_(c,1) = sl[0];
    q_(c,2) = sl[1];
  });
  if (!T.check) {return;}
  // the light per (class, shell, direction): 0 what the cells hold, 1 what their readers
  // take; class 0 inward light (the shell below and its own turned rays), 1 outward
  const int ks = vgd_w, nx2 = indcs.nx2, nx3 = indcs.nx3, n1 = indcs.nx1, is = indcs.is;
  // (several MeshBlocks along x1: the swept level's readers, shells by global index g;
  // across a 2:1 interface what the donors hold on their own row, level lb shell sb)
  const int lv = vgd_hlv, g0 = lv*n1 - is, ng1 = vgd_nb1*n1;
  const int lu = face ? lv : ((iu < is) ? (lv - 1) : ((iu > indcs.ie) ? (lv + 1) : lv));
  Mesh *pm = pmy_pack->pmesh;
  const bool xs = (pm->LayF(lu) != pm->LayF(lv));
  const int lb = xs ? lu : lv, sb = xs ? (inw ? is : indcs.ie) : iu;
  auto xf_ = vgd_x1f;
  const ScOvK ov_ = T.Get(p);
  auto ar_ = T.ar;
  auto mr_ = vgd_mr;
  auto xu = face ? pmy_pack->pcoord->xx1f : pmy_pack->pcoord->x1v;
  if (!face) {Q.qu = sb;}
  // (per cell, each written by one thread, added up on the host in a fixed order: the
  // same bits on every run, no atomics)
  const int nca = T.ar.extent_int(0);
  DvceArray2D<Real> B("vet_foot_b", 3, nca);
  Real mn = 0.0;
  Kokkos::parallel_reduce("vet_vgdcs_footck",
                          Kokkos::RangePolicy<>(DevExeSpace(), 0, nca),
  KOKKOS_LAMBDA(const int c, Real &v) {
    const int d = c % n, j = (c/n) % nx2, k = (c/(n*nx2)) % nx3, m = c/(n*nx2*nx3);
    if (ScInward(mr_(m,ks + k,ks + j,d)) != inw) {return;}
    if ((xf_(m) >> 3) == lb && !turn) {
      B(0,c) = SQR(xu(m,Q.qu))*ar_(c)*vi_(m,d,ks + k,ks + j,sb);
    }
    if ((xf_(m) >> 3) != lv) {return;}
    Real x = 0.0;
    for (int z = 0; z < 2; ++z) {
      const int s = c + ov_.na(m,i,z);
      for (int e = ov_.st(s); ov_.cf(m,i,z) != 0.0 && e < ov_.st(s+1); ++e) {
        const int o = ov_.of(e);
        if (Q.Other(o >= n0)) {continue;}
        const Real y = ov_.cf(m,i,z)*(ov_.w(e,0)*q_(o,0) +
                                      (ov_.w(e,1)*q_(o,1) + ov_.w(e,2)*q_(o,2)));
        x += y;
        B((o < n0) ? 1 : 2,c) += SQR(xu(m,Q.qr))*ar_(c)*y;
      }
    }
    v = fmin(v, x);
  }, Kokkos::Min<Real>(mn));
  T.mn = fmin(T.mn, mn);
  auto Bc = Kokkos::create_mirror_view_and_copy(HostMemSpace(), B);
  HostArray2D<Real> Bh("vet_foot_bh", 3, n);
  for (int c = 0; c < 3*nca; ++c) {Bh(c/nca,(c % nca) % n) += Bc(c/nca,c % nca);}
  for (int d = 0; d < n; ++d) {
    if (!turn) {
      T.H[((p*ng1 + g0 + Q.ig)*2)*n + d] = Bh(0,d);
      T.H[((p*ng1 + g0 + Q.ig)*2 + 1)*n + d] = Bh(1,d);
    }
    if (p == 1) {T.H[((g0 + i)*2 + 1)*n + d] += Bh(2,d);}
  }
  if (p == 0 || turn || i != indcs.ie || lv != vgd_nb1 - 1) {return;}
  std::vector<double> S = T.H;
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(T.H.data(), S.data(), static_cast<int>(S.size()), MPI_DOUBLE, MPI_SUM,
                MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, &T.mn, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
#endif
  if (global_variable::my_rank != 0) {return;}
  double wd[2] = {0.0, 0.0};
  int np = 0;
  for (int cl = 0; cl < 2; ++cl) {
    for (int l = vgd_scut + 1; l < ng1 - 1 + (1 - cl); ++l) {
      for (int d = 0; d < n; ++d) {
        const double *b = &S[((cl*ng1 + l)*2)*n + d];
        if (!(b[0] <= 0.0)) {
          wd[cl] = ScOvMax(wd[cl], fabs(b[n]/b[0] - 1.0));
          ++np;
        }
      }
    }
  }
  std::cout << "CLEAN FOOT light per (shell, direction) in | out " << wd[0] << " | "
            << wd[1] << "; min I before the guard (all sweeps) " << T.mn
            << " (" << np << " pairs; of this set's table, " << vgd_ov_n
            << " tables made)"
            << std::endl;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScCsOvHand
//! \brief ScX1Hand onto the swept level across a 2:1 interface (sp's ScOvHand): the
//! donors on the other row, a coarser ghost cell's children one after the other, and
//! their limited slopes from the ghost shell ig; last the shell as the corners read it

void RadiationVet::ScCsOvHand(const bool inw, const int ig) {
  ScOverlap &T = *vgd_ov;
  const int p = inw ? 0 : 1, lv = vgd_hlv;
  Mesh *pm = pmy_pack->pmesh;
  const int f = pm->LayF(lv), fu = pm->LayF(inw ? (lv + 1) : (lv - 1));
  if (f == fu) {
    ScX1Hand(!inw);
    return;
  }
  const int c2 = pm->mb_indcs.nx2 + 2*vgd_w, c3 = pm->mb_indcs.nx3 + 2*vgd_w;
  const int a = T.nd[p][0] - T.nl[p];
  auto A_ = T.ad[p];
  auto z_ = T.lz[p];
  auto v_ = T.v5;
  auto q_ = T.q;
  auto vi_ = vgd_i;
  auto xf_ = vgd_x1f;
  for (int ch = (fu < f) ? 0 : 4; ch < 5; ++ch) {
    ScX1Hand(!inw, (ch < 4) ? ch : -1);
    Kokkos::parallel_for("vet_cs_foot_child", Kokkos::RangePolicy<>(vgd_cur, 0, T.nl[p]),
    KOKKOS_LAMBDA(const int o) {
      if ((xf_(A_(a+o,0)/(c3*c2)) >> 3) != lv) {return;}
      for (int e = 0; e < ((z_(o) & 1) ? 5 : 1); ++e) {
        const int x = A_(a+o,e);
        if (((z_(o) >> (1 + 3*e)) & 7) != ch) {continue;}
        v_(o,e) = vi_(x/(c3*c2),A_(a+o,5),(x/c2) % c3,x % c2,ig);
      }
    });
  }
  Kokkos::parallel_for("vet_cs_foot_lslope", Kokkos::RangePolicy<>(vgd_cur, 0, T.nl[p]),
  KOKKOS_LAMBDA(const int o) {
    if ((xf_(A_(a+o,0)/(c3*c2)) >> 3) != lv) {return;}
    // (ScOvSlope's order: it, eta -+ 1, xi -+ 1)
    const Real v[5] = {v_(o,0), v_(o,3), v_(o,4), v_(o,1), v_(o,2)};
    q_(a+o,0) = v[0];
    ScOvSlope(v, (z_(o) & 1), q_(a+o,1), q_(a+o,2));
  });
}

}  // namespace radvet
