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
  std::vector<std::array<int, 3>> tri, tnb;   // (2 c + h): corners, neighbours
  explicit CsHull(const int n) : N(n), nc(6*n*n), cen(nc), ngb(nc), tri(2*nc), tnb(2*nc) {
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

// band positions and global cells of this rank's blocks
struct CsBand {
  int N, w, c2, c3;
  DvceArray2D<int> bl, nb;
  DvceArray3D<int> cm;
  DvceArray4D<int> ow;
  // the position of global cell g next to block m (-1: none), its owner's if on this rank
  KOKKOS_INLINE_FUNCTION
  int At(const int m, const int g) const {
    int j, k;
    if (!ScCsUnfold(cm, bl(m,0), bl(m,0), g/(N*N), g % N, (g/N) % N, j, k)) {return -1;}
    j += w - bl(m,1);
    k += w - bl(m,2);
    if (j < 0 || j >= c2 || k < 0 || k >= c3) {return -1;}
    return (ow(m,k,j,0)*c3 + ow(m,k,j,1))*c2 + ow(m,k,j,2);
  }
  // the global cell at a position (-1: beyond a cube vertex)
  KOKKOS_INLINE_FUNCTION
  int Cell(const int x) const {
    const int m = x/(c3*c2), J = bl(m,1) + x % c2 - w, K = bl(m,2) + (x/c2) % c3 - w;
    const bool oj = (J < 0 || J >= N), ok = (K < 0 || K >= N);
    if ((oj && ok) || J < -N || J >= 2*N || K < -N || K >= 2*N) {return -1;}
    int q, a, t;
    ScCsFold(cm, nb, bl(m,0), J, K, N, q, a, t);
    return (q*N + t)*N + a;
  }
};

// the hull on the device, and the shell that it is along a direction
struct CsShell {
  int N, nc, nco;
  DvceArray2D<Real> cor, cen;   // (corner, 0..5): x, y, z and what doubles leave out
  DvceArray2D<int> tri, tnb, ngb;
  DvceArray1D<int> tw, tc;      // (triangle): faces in; (cell): its triangles,
  DvceArray2D<int> tl;          // listed in tl
  explicit CsShell(const CsHull &H)
      : N(H.N), nc(H.nc), nco(static_cast<int>(H.cor.size())), cor("vet_cs_cor", nco, 6),
        cen("vet_cs_cen", nc, 3), tri("vet_cs_tri", 2*nc, 3), tnb("vet_cs_tnb", 2*nc, 3),
        ngb("vet_cs_ngb", nc, 4), tw("vet_cs_tw", 2*nc), tc("vet_cs_tc", nc),
        tl("vet_cs_tl", nc, MT) {
    auto ch = Kokkos::create_mirror_view(cor);
    auto eh = Kokkos::create_mirror_view(cen);
    auto th = Kokkos::create_mirror_view(tri);
    auto nh = Kokkos::create_mirror_view(tnb);
    auto gh = Kokkos::create_mirror_view(ngb);
    for (int c = 0; c < nco; ++c) {
      for (int e = 0; e < 3; ++e) {
        ch(c,e) = static_cast<double>(H.cor[c][e]);
        ch(c,3+e) = static_cast<double>(H.cor[c][e] - static_cast<Ldb>(ch(c,e)));
      }
    }
    for (int c = 0; c < nc; ++c) {
      for (int e = 0; e < 3; ++e) {eh(c,e) = static_cast<double>(H.cen[c][e]);}
      for (int e = 0; e < 4; ++e) {gh(c,e) = H.ngb[c][e];}
    }
    for (int t = 0; t < 2*nc; ++t) {
      for (int e = 0; e < 3; ++e) {
        th(t,e) = H.tri[t][e];
        nh(t,e) = H.tnb[t][e];
      }
    }
    Kokkos::deep_copy(cor, ch);
    Kokkos::deep_copy(cen, eh);
    Kokkos::deep_copy(tri, th);
    Kokkos::deep_copy(tnb, nh);
    Kokkos::deep_copy(ngb, gh);
  }
  static constexpr int MT = 12;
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
  ScOvFit(g.pc, 2*nc, 4);
  ScOvFit(g.fr, nc, 4);
  Kokkos::deep_copy(h.tc, 0);
  Kokkos::parallel_for("vet_cs_corner", Kokkos::RangePolicy<>(DevExeSpace(), 0, nco),
  KOKKOS_LAMBDA(const int c) {
    const ScDd x[3] = {ScDd(h.cor(c,0), h.cor(c,3)), ScDd(h.cor(c,1), h.cor(c,4)),
                       ScDd(h.cor(c,2), h.cor(c,5))};
    ScOvAcross(g, c, a, x);
  });
  Kokkos::parallel_for("vet_cs_side", Kokkos::RangePolicy<>(DevExeSpace(), 0, nc),
  KOKKOS_LAMBDA(const int c) {
    Real x[2];
    for (int t = 0; t < 2; ++t) {
      x[t] = CsCross(g.P, h.tri(2*c+t,0), h.tri(2*c+t,1), h.tri(2*c+t,2));
      h.tw(2*c+t) = (x[t] < 0.0);
    }
    g.br(c) = (x[0] + x[1] < 0.0) ? 0 : 1;
  });
  // a triangle's cell: its own, or the next one of its kind over triangles of its kind
  const int nc_ = nc;
  int bad = 0;
  Kokkos::parallel_reduce("vet_cs_own", Kokkos::RangePolicy<>(DevExeSpace(), 0, 2*nc),
  KOKKOS_LAMBDA(const int t, int &nb) {
    int o = t/2, Q[24], m = 1;
    Q[0] = t;
    const int w = h.tw(t);
    for (int i = 0; g.br(o) == w && i < m; ++i) {
      for (int e = 0; e < 3; ++e) {
        const int x = h.tnb(Q[i],e);
        if (h.tw(x) != w || g.br(o) != w) {continue;}
        if (g.br(x/2) != w) {
          o = x/2;
          continue;
        }
        bool old = false;
        for (int q = 0; q < m; ++q) {old = old || (Q[q] == x);}
        if (!old && m < 24) {Q[m++] = x;}
      }
    }
    const int p = Kokkos::atomic_fetch_add(&h.tc(o), 1);
    if (g.br(o) == w || p >= MT) {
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
    bool one = (h.tc(c) == 2 && h.tl(c,0)/2 == c && h.tl(c,1)/2 == c);
    const int q[4] = {h.tri(2*c,0), h.tri(2*c,1), h.tri(2*c,2), h.tri(2*c+1,2)};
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
      const int v[4] = {h.tri(2*c,0), h.tri(2*c,1), h.tri(2*c,2), h.tri(2*c+1,2)};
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
    // its own two triangles
    bool ok = (k == 2 && h.tl(c,0)/2 == c && h.tl(c,1)/2 == c);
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
  const int nkj = nx3*nx2, nc1 = nmb*nkj*n, ng = 6*N*N;
  if (vgd_x1lay) {
    ScCsFatal("ray_foot = overlap: no 2:1 x1 layer interface (several MeshBlocks along "
              "x1 of one lateral grid are fine)");
  }
  vgd_ov = new ScOverlap;
  ScOverlap &T = *vgd_ov;
  T.alpha = g_vgd_tab_alpha;
  const bool say = (global_variable::my_rank == 0) && (vgd_ov_n++ == 0);
  T.check = (cln_verbose > 1);
  // (several MeshBlocks along x1: the radii of every level, each block's rows its own,
  // a level's first shell read from its x1 ghost shell, ScX1Hand, as sp's ScOvTable)
  auto x1h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pmy_pack->pcoord->x1v);
  const int n1 = indcs.nx1, nl = vgd_nb1;
  std::vector<double> r(nl*n1, 0.0);
  for (int m = 0; m < nmb; ++m) {
    for (int i = 0; i < n1; ++i) {r[vgd_x1lv[m]*n1 + i] = x1h(m,indcs.is+i);}
  }
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, r.data(), nl*n1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
#endif
  T.Ratios(r, vgd_x1lv, n1, indcs.is, x1h.extent_int(1), 0.5*M_PI/N,
           std::vector<int>(nl, 1), std::vector<int>(nmb, 0), nc1);
  const int nk = static_cast<int>(T.lam.size());
  std::vector<int> ka;
  std::vector<double> la;
  for (int a = 0; a < nk; ++a) {
    bool u = false;
    for (int lv = 0; lv < nl; ++lv) {u = u || T.use[lv*nk + a];}
    if (!u) {continue;}
    ka.push_back(a);
    la.push_back(T.lam[a]);
  }
  const CsBand B = {N, wb, c2, c3, vgd_csblk, vgd_csnb, vgd_cscm, vgd_csown};
  const CsShell H((CsHull(N)));
  auto ngb_ = H.ngb;
  auto dh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_dir);
  Kokkos::realloc(T.ar, nc1);
  auto ar_ = T.ar;
  T.br = DvceArray2D<char>("vet_cs_br", ng, n);
  auto br = T.br;
  ScOvBuild tab[2] = {{nk, nc1, n, nmb*c3*c2}, {nk, nc1, n, nmb*c3*c2}};
  DvceArray1D<int> rd("vet_cs_rd", nkj), mp("vet_cs_mp", ng);
  for (int p = 0; p < 2; ++p) {tab[p].Tables(ka, la);}
  ScOvShell s;
  for (int d = 0; d < n; ++d) {
    const Real v[3] = {dh(d,0), dh(d,1), dh(d,2)};
    H.Along(v, s);
    const ScOvShell g = s;
    par_for("vet_cs_branch", DevExeSpace(), 0, ng - 1, KOKKOS_LAMBDA(const int c) {
      br(c,d) = g.br(c) + ((g.fr(c,0) != 0.0 || g.fr(c,1) != 0.0) ? 2 : 0);
    });
    for (int m = 0; m < nmb; ++m) {
      par_for("vet_cs_readers", DevExeSpace(), 0, nkj - 1, KOKKOS_LAMBDA(const int t) {
        rd(t) = (B.bl(m,0)*N + B.bl(m,2) + t/nx2)*N + B.bl(m,1) + t % nx2;
        ar_((m*nkj + t)*n + d) = g.S(rd(t),0);
      });
      par_for("vet_cs_place", DevExeSpace(), 0, ng - 1, KOKKOS_LAMBDA(const int c) {
        int x = B.At(m, c);
        for (int f = 0; f < 4 && br(c,d) > 1; ++f) {
          if (B.At(m, ngb_(c,f)) < 0) {x = -1;}
        }
        mp(c) = x;
      });
      for (int p = 0; p < 2; ++p) {tab[p].Add(g, g, rd, p, d, m*nkj, mp, mp);}
    }
  }
  const double worst = fmax(tab[0].worst, tab[1].worst);
  if (!(worst < 1.0e-12)) {
    ScCsFatal("ray_foot: a reader is not covered, off by " + std::to_string(worst));
  }
  // the donors' cells and those of their slopes (without slopes: itself)
  int ndm = 1;
  double mib = 0.0;
  for (int p = 0; p < 2; ++p) {
    DvceArray1D<int> dl("vet_cs_dl", 1);
    tab[p].End(T.st[p], T.of[p], T.w[p], dl, T.nd[p]);
    const int nd = T.nd[p][0] + T.nd[p][1];
    Kokkos::realloc(T.ad[p], std::max(nd, 1), 6);
    auto ad_ = T.ad[p];
    par_for("vet_cs_donors", DevExeSpace(), 0, nd - 1, KOKKOS_LAMBDA(const int o) {
      const int x = dl(o)/n, d = dl(o) % n, c = B.Cell(x);
      ad_(o,0) = x;
      ad_(o,5) = d;
      for (int f = 0; f < 4; ++f) {
        ad_(o,1+f) = (br(c,d) > 1) ? B.At(x/(c3*c2), ngb_(c,f)) : x;
      }
    });
    ndm = std::max(ndm, nd);
    mib += (28.0*tab[p].ne + 4.0*T.st[p].size() + 24.0*nd)/1048576.0;
  }
  Kokkos::realloc(T.q, ndm, 3);
  DevExeSpace().fence();
  const double tmade = tbuild.seconds();
  ScCsOvBranch();
  // are the donors read in full?  (a portion of the directions at a time)
  const int nd1 = std::min(n, std::max(1, (1 << 22)/ng));
  DvceArray1D<Real> gt("vet_cs_got", 3*ng*nd1), aa("vet_cs_area", ng*nd1);
  auto xf_ = vgd_x1f;
  for (size_t y = 0; y < ka.size()*nl; ++y) {
    const int lv = static_cast<int>(y/ka.size());   // (the level whose readers count)
    if (!T.use[lv*nk + ka[y % ka.size()]]) {continue;}
    ScOvFull full(SQR(0.5*M_PI/N));
    const int a0 = ka[y % ka.size()]*nc1;
    const Real lay = la[y % ka.size()];
    for (int d0 = 0; d0 < n; d0 += nd1) {
      const int nd = std::min(nd1, n - d0), nv = ng*nd;
      Kokkos::deep_copy(gt, 0.0);
      Kokkos::deep_copy(aa, 0.0);
      for (int p = 0; p < 2; ++p) {
        auto st_ = T.st[p];
        auto of_ = T.of[p];
        auto w_ = T.w[p];
        auto ad_ = T.ad[p];
        const int n0 = T.nd[p][0];
        const Real l2 = p ? SQR(lay) : 1.0/SQR(lay);
        par_for("vet_cs_full", DevExeSpace(), 0, nmb*nkj - 1, 0, nd - 1,
        KOKKOS_LAMBDA(const int t, const int dd) {
          const int c = t*n + d0 + dd, m = t/nkj, k = (t/nx2) % nx3, j = t % nx2;
          if (st_(a0 + c + 1) == st_(a0 + c) || (xf_(m) >> 3) != lv) {return;}
          aa(dd*ng + (B.bl(m,0)*N + B.bl(m,2) + k)*N + B.bl(m,1) + j) = ar_(c);
          for (int e = st_(a0 + c); e < st_(a0 + c + 1); ++e) {
            const int u = dd*ng + B.Cell(ad_(of_(e),0));
            const Real f = ar_(c)*((of_(e) < n0) ? l2 : 1.0);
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
    const std::string what = "table " + std::to_string(ka[y % ka.size()]) +
                             ((nl > 1) ? (", x1 level " + std::to_string(lv)) : "");
    if (full.End(what) != static_cast<int64_t>(ng)*n) {
      ScCsFatal("ray_foot: " + what + ": not every donor was checked");
    }
  }
  T.H.assign(2*nl*n1*2*n, 0.0);
  if (say) {
    const double nr = tab[0].rows + tab[1].rows;
    std::cout << "<rad_vet> ray_foot = overlap (cubed sphere): " << nk << " tables, "
              << (tab[0].ne + tab[1].ne)/nr << " donors per ray (at most "
              << std::max(tab[0].longest, tab[1].longest) << "), "
              << mib + 8.0*(T.q.size() + T.ar.size())/1048576.0 << " MiB, cover - 1 "
              << worst << ", with two doubles " << (tab[0].fine + tab[1].fine)/nr
              << " of the rows, " << T.nsw << " branches by area, made in " << tmade
              << " s, donors checked in " << tbuild.seconds() - tmade << " s"
              << std::endl;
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
  for (int a = 0; a < nk; ++a) {
    const int a0 = a*nmb*nkj*n;
    bool u = false;   // (read by a shell of any level along x1)
    for (int lv = 0; lv < vgd_nb1; ++lv) {u = u || T.use[lv*nk + a];}
    const auto s0 = T.st[0], s1 = T.st[1];
    int b = 0;
    Kokkos::parallel_reduce("vet_cs_rows", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                                                    u ? nmb*nkj*n : 0),
    KOKKOS_LAMBDA(const int c, int &s) {
      const int t = c/n, e = a0 + c;
      const bool in = ScInward(mr_(t/nkj,wb + (t/nx2) % (nkj/nx2),wb + t % nx2,c % n));
      s += (in ? (s0(e+1) == s0(e)) : (s1(e+1) == s1(e)));
    }, b);
    bad += b;
  }
  if (bad > 0) {ScCsFatal("ray_foot: a reader without a row in its pass");}
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScCsOvFoot
//! \brief the donors' intensities and limited slopes for the readers on shell i from
//! shell iu (summed in the sweep, ScOvK::Foot)

void RadiationVet::ScCsOvFoot(const bool inw, const int i, const int iu) {
  if (vgd_xff_now) {ScCsFatal("ray_foot = overlap: no fused two-set sweep");}
  ScOverlap &T = *vgd_ov;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int p = inw ? 0 : 1, n0 = T.nd[p][0], nt = n0 + T.nd[p][1], n = vgd_n;
  const int c2 = indcs.nx2 + 2*vgd_w, c3 = indcs.nx3 + 2*vgd_w;
  auto A_ = T.ad[p];
  auto q_ = T.q;
  auto vi_ = vgd_i;
  Kokkos::parallel_for("vet_vgdcs_donor", Kokkos::RangePolicy<>(DevExeSpace(), 0, nt),
  KOKKOS_LAMBDA(const int c) {
    const int s = (c < n0) ? iu : i, d = A_(c,5);
    auto rd = [&](const int f) -> Real {
      const int x = A_(c,f);
      return vi_(x/(c3*c2),d,(x/c2) % c3,x % c2,s);
    };
    const Real u = rd(0);
    q_(c,0) = u;
    Real sl[2] = {0.0, 0.0};
    if (A_(c,1) != A_(c,0)) {
      const Real v0 = rd(1), v1 = rd(2), v2 = rd(3), v3 = rd(4);
      sl[0] = 0.5*(v1 - v0);
      sl[1] = 0.5*(v3 - v2);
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
  // (several MeshBlocks along x1: the swept level's readers, shells by global index g)
  const int lv = vgd_hlv, g0 = lv*n1 - is, ng1 = vgd_nb1*n1;
  auto xf_ = vgd_x1f;
  const ScOvK ov_ = T.Get(p);
  auto ar_ = T.ar;
  auto mr_ = vgd_mr;
  auto x1v = pmy_pack->pcoord->x1v;
  DvceArray2D<Real> B("vet_foot_b", 3, n);
  Real mn = 0.0;
  Kokkos::parallel_reduce("vet_vgdcs_footck", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                                                              T.ar.extent_int(0)),
  KOKKOS_LAMBDA(const int c, Real &v) {
    const int d = c % n, j = (c/n) % nx2, k = (c/(n*nx2)) % nx3, m = c/(n*nx2*nx3);
    if (ScInward(mr_(m,ks + k,ks + j,d)) != inw || (xf_(m) >> 3) != lv) {return;}
    Kokkos::atomic_add(&B(0,d), SQR(x1v(m,iu))*ar_(c)*vi_(m,d,ks + k,ks + j,iu));
    Real x = 0.0;
    for (int z = 0; z < 2; ++z) {
      const int s = c + ov_.na(m,i,z);
      for (int e = ov_.st(s); ov_.cf(m,i,z) != 0.0 && e < ov_.st(s+1); ++e) {
        const int o = ov_.of(e);
        const Real y = ov_.cf(m,i,z)*(ov_.w(e,0)*q_(o,0) +
                                      (ov_.w(e,1)*q_(o,1) + ov_.w(e,2)*q_(o,2)));
        x += y;
        Kokkos::atomic_add(&B((o < n0) ? 1 : 2,d), SQR(x1v(m,i))*ar_(c)*y);
      }
    }
    v = fmin(v, x);
  }, Kokkos::Min<Real>(mn));
  T.mn = fmin(T.mn, mn);
  auto Bh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), B);
  for (int d = 0; d < n; ++d) {
    T.H[((p*ng1 + g0 + iu)*2)*n + d] = Bh(0,d);
    T.H[((p*ng1 + g0 + iu)*2 + 1)*n + d] = Bh(1,d);
    if (p == 1) {T.H[((g0 + i)*2 + 1)*n + d] += Bh(2,d);}
  }
  if (p == 0 || i != indcs.ie || lv != vgd_nb1 - 1) {return;}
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
            << " (" << np << " pairs; of this set's table, " << vgd_ov_n << " tables made)"
            << std::endl;
}

}  // namespace radvet
