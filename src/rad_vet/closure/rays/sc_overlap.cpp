//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_overlap.cpp
//! \brief STUDY (scfoot): the spherical-polar ray foot as the exact overlap of two shells'
//! cells in the plane perpendicular to the ray, from ONE table for all shells of a
//! logarithmic grid.  SCF_TABLE=1 first order, 2 limited slopes; SCF_CHECK=1 prints the
//! light balance per (shell, direction) over the whole wedge.
//!
//! A shell's cells are the facets of the polyhedron circumscribed to its sphere; along n
//! their projections tile the silhouette, so I_c A_c = sum_u int_{c ^ u} I_u dA keeps each
//! donor's light.  The outward readers beyond the donor shell's silhouette are filled by
//! their own shell's inward cells (turned light, entry flag t = 1).  Slopes are in units
//! of the donor's index square, scaled so that the facet lies inside it.

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <vector>

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"
#include "rad_vet/closure/rays/sc_halo.hpp"

namespace radvet {

namespace {
// (long double: the nearly edge-on cells' areas to round-off)
using Ldb = long double;
struct Poly {int n = 0; Ldb x[24], y[24];};

void Mom(const Poly &p, Ldb &a, Ldb &mx, Ldb &my) {
  a = mx = my = 0.0;
  for (int e = 2; e < p.n; ++e) {
    const Ldb t = 0.5*((p.x[e-1] - p.x[0])*(p.y[e] - p.y[0])
                          - (p.x[e] - p.x[0])*(p.y[e-1] - p.y[0]));
    a += t;
    mx += t*(p.x[0] + p.x[e-1] + p.x[e])/3.0;
    my += t*(p.y[0] + p.y[e-1] + p.y[e])/3.0;
  }
}

// p cut by the convex counter-clockwise polygon c
Poly Clip(Poly p, const Poly &c) {
  for (int e = 0; e < c.n && p.n > 0; ++e) {
    const int f = (e + 1) % c.n;
    const Ldb ex = c.x[f] - c.x[e], ey = c.y[f] - c.y[e];
    Poly o;
    for (int a = 0; a < p.n; ++a) {
      const int b = (a + 1) % p.n;
      const Ldb sa = ex*(p.y[a] - c.y[e]) - ey*(p.x[a] - c.x[e]);
      const Ldb sb = ex*(p.y[b] - c.y[e]) - ey*(p.x[b] - c.x[e]);
      if (sa >= 0.0) {o.x[o.n] = p.x[a]; o.y[o.n++] = p.y[a];}
      if ((sa >= 0.0) != (sb >= 0.0)) {
        const Ldb t = sa/(sa - sb);
        o.x[o.n] = p.x[a] + t*(p.x[b] - p.x[a]);
        o.y[o.n++] = p.y[a] + t*(p.y[b] - p.y[a]);
      }
    }
    p = o;
  }
  return p;
}

// one block's facets on the unit shell for one direction; k, j are band indices
struct Facets {
  int w, n2, n3;
  Ldb th0, ph0, dt, dp, n[3], a[3], b[3];
  std::vector<Ldb> sf, cf, sp, cp, st, ct, sc, cc;
  Facets(const int w_, const int n2_, const int n3_, const Ldb th, const Ldb ph,
         const Ldb dt_, const Ldb dp_, const int jg, const int kg)
      : w(w_), n2(n2_), n3(n3_), th0(th + jg*dt_), ph0(ph + kg*dp_), dt(dt_), dp(dp_) {
    // (angles from the mesh's corner and the global index: the same on every layout)
    for (int j = -w; j <= n2 + w; ++j) {
      sf.push_back(std::sin(th + (jg + j)*dt)/(std::cos(0.5*dt)*std::cos(0.5*dp)));
      cf.push_back(std::cos(th + (jg + j)*dt)/std::cos(0.5*dt));
      st.push_back(std::sin(th + (jg + j + 0.5)*dt)); ct.push_back(std::cos(th + (jg + j + 0.5)*dt));
    }
    for (int k = -w; k <= n3 + w; ++k) {
      sp.push_back(std::sin(ph + (kg + k)*dp)); cp.push_back(std::cos(ph + (kg + k)*dp));
      sc.push_back(std::sin(ph + (kg + k + 0.5)*dp)); cc.push_back(std::cos(ph + (kg + k + 0.5)*dp));
    }
  }
  bool In(const int k, const int j) const {
    return k >= 0 && k < n3 + 2*w && j >= 0 && j < n2 + 2*w;
  }
  void Dir(const Ldb x, const Ldb y, const Ldb z) {
    n[0] = x; n[1] = y; n[2] = z;
    const bool zh = std::fabs(z) < 0.9;
    const Ldb u0 = zh ? -y : 0.0, u1 = zh ? x : -z, u2 = zh ? 0.0 : y;
    const Ldb s = 1.0/std::sqrt(u0*u0 + u1*u1 + u2*u2);
    a[0] = u0*s; a[1] = u1*s; a[2] = u2*s;
    b[0] = y*a[2] - z*a[1]; b[1] = z*a[0] - x*a[2]; b[2] = x*a[1] - y*a[0];
  }
  Ldb Mu(const int k, const int j) const {
    return n[0]*st[j]*cc[k] + n[1]*st[j]*sc[k] + n[2]*ct[j];
  }
  void Cen(const int k, const int j, const Ldb r, Ldb &x, Ldb &y) const {
    const Ldb X = st[j]*cc[k], Y = st[j]*sc[k], Z = ct[j];
    x = r*(a[0]*X + a[1]*Y + a[2]*Z); y = r*(b[0]*X + b[1]*Y + b[2]*Z);
  }
  Poly Tile(const int k, const int j, const Ldb r, const Ldb ox,
            const Ldb oy, bool *rev = nullptr) const {
    Poly p;
    p.n = 4;
    for (int e = 0; e < 4; ++e) {
      const int kk = k + (e >= 2), jj = j + (e == 1 || e == 2);
      const Ldb X = sf[jj]*cp[kk], Y = sf[jj]*sp[kk], Z = cf[jj];
      p.x[e] = r*(a[0]*X + a[1]*Y + a[2]*Z) - ox;
      p.y[e] = r*(b[0]*X + b[1]*Y + b[2]*Z) - oy;
    }
    Ldb A, mx, my;
    Mom(p, A, mx, my);
    if (rev != nullptr) {*rev = (A < 0.0);}
    if (A < 0.0) {
      std::swap(p.x[0], p.x[3]); std::swap(p.y[0], p.y[3]);
      std::swap(p.x[1], p.x[2]); std::swap(p.y[1], p.y[2]);
    }
    return p;
  }
};

struct Hit {int k, j; Poly p; Ldb a, x, y;};

// the facets of branch s (1 out, 0 in) on radius r over polygon c about (ox, oy)
void Over(const Facets &g, const Poly &c, const Ldb r, const int s, const Ldb ox,
          const Ldb oy, const int wide, std::vector<Hit> &H) {
  static std::vector<int> st, seen;
  static std::vector<int> mark;
  static int stamp = 0;
  const int c2 = g.n2 + 2*g.w;
  if (mark.size() != static_cast<size_t>(c2*(g.n3 + 2*g.w))) {
    mark.assign(c2*(g.n3 + 2*g.w), 0);
    stamp = 0;
  }
  ++stamp;
  H.clear(); st.clear();
  Ldb x = ox, y = oy, p2 = x*x + y*y;
  if (p2 > r*r*0.999999) {
    const Ldb q = r*0.9999995/std::sqrt(p2);
    x *= q; y *= q; p2 = x*x + y*y;
  }
  const Ldb h = (s ? 1.0 : -1.0)*std::sqrt(std::fmax(r*r - p2, 0.0L));
  Ldb v[3];
  for (int q = 0; q < 3; ++q) {v[q] = x*g.a[q] + y*g.b[q] + h*g.n[q];}
  const Ldb th = std::acos(std::fmin(std::fmax(v[2]/r, -1.0L), 1.0L));
  Ldb ph = std::atan2(v[1], v[0]) - (g.ph0 + 0.5*g.n3*g.dp);
  ph -= 2.0*M_PI*std::floor((ph + M_PI)/(2.0*M_PI));
  const int j0 = static_cast<int>(std::floor((th - g.th0)/g.dt - 0.5)) + g.w;
  const int k0 = static_cast<int>(std::floor(ph/g.dp + 0.5*g.n3 - 0.5)) + g.w;
  auto push = [&](const int k, const int j) {
    if (!g.In(k,j) || mark[k*c2 + j] == stamp) {return;}
    mark[k*c2 + j] = stamp;
    st.push_back(k*c2 + j);
  };
  for (int p = -wide; p <= wide + 1; ++p) {
    for (int q = -wide; q <= wide + 1; ++q) {push(k0 + p, j0 + q);}
  }
  Ldb c0 = 1e99L, c1 = -1e99, d0 = 1e99L, d1 = -1e99;
  for (int e = 0; e < c.n; ++e) {
    c0 = std::fmin(c0, c.x[e]); c1 = std::fmax(c1, c.x[e]);
    d0 = std::fmin(d0, c.y[e]); d1 = std::fmax(d1, c.y[e]);
  }
  while (!st.empty()) {
    const int q = st.back();
    st.pop_back();
    Hit t;
    t.k = q/c2; t.j = q % c2;
    if (ScInward(static_cast<Real>(g.Mu(t.k,t.j))) != (s == 0)) {continue;}
    const Poly f = g.Tile(t.k, t.j, r, ox, oy);
    Ldb a0 = 1e99L, a1 = -1e99, b0 = 1e99L, b1 = -1e99;
    for (int e = 0; e < 4; ++e) {
      a0 = std::fmin(a0, f.x[e]); a1 = std::fmax(a1, f.x[e]);
      b0 = std::fmin(b0, f.y[e]); b1 = std::fmax(b1, f.y[e]);
    }
    if (a1 <= c0 || c1 <= a0 || b1 <= d0 || d1 <= b0) {continue;}
    t.p = Clip(c, f);
    Mom(t.p, t.a, t.x, t.y);
    if (!(t.a > 1.0e-22*g.dt*g.dt)) {continue;}
    H.push_back(t);
    for (int p = -1; p <= 1; ++p) {
      for (int z = -1; z <= 1; ++z) {push(t.k + p, t.j + z);}
    }
  }
  // (the order of the sums: by cell, not by the search)
  std::sort(H.begin(), H.end(), [](const Hit &u, const Hit &v) {
    return (u.k != v.k) ? (u.k < v.k) : (u.j < v.j);
  });
}

struct OvTab {
  bool made = false;
  int order = 0;
  bool check = false;
  double lam = 1.0;
  DvceArray1D<int> st[2], of[2], dl[2];   // (pass): row starts; donor per entry; donors
  int nd[2][2] = {{0, 0}, {0, 0}};        // donors of the shell before | turned light
  int e0[2] = {0, 0}, ne[2] = {0, 0};     // first, number of those with remote reads
  Kokkos::View<int8_t*, DevMemSpace> ed[2];   // (code): the reader has such a donor
  DvceArray2D<Real> w[2], q;              // (entry, 0..2): area, moments; (donor, 0..2): I,
                                          // slopes
  DvceArray1D<Real> ar, cv;               // facet area per code; SCF_CHECK: donors' cover
  std::vector<double> H;                  // SCF_CHECK sums (class, shell, what, d)
};
OvTab *ot = nullptr;   // (never freed: outlives Kokkos::finalize without a destructor)
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn int ScOvOrder
//! \brief SCF_TABLE: 0 off, 1 first order, 2 slopes

int ScOvOrder() {
  static const int o = (getenv("SCF_TABLE") != nullptr) ? atoi(getenv("SCF_TABLE")) : 0;
  return o;
}

ScOvK ScOvGet(const int p) {
  return {ot->st[p], ot->of[p], ot->w[p], ot->q, ot->ed[p], ot->order == 2};
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScOvTable
//! \brief the table of this rank's readers, once (before the exact halo lists)

void RadiationVet::ScOvTable() {
  if (ot == nullptr) {ot = new OvTab;}
  OvTab &T = *ot;
  if (T.made) {return;}
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, n = vgd_n, wb = vgd_w;
  const int nmb = pmy_pack->nmb_thispack, nkj = nx2*nx3, nj = nx2;
  const int c2 = nx2 + 2*wb, c3 = nx3 + 2*wb;
  auto &mbsize = pmy_pack->pmb->mb_size;
    T.made = true;
    Kokkos::Timer tbuild;
    T.order = ScOvOrder();
    T.check = (getenv("SCF_CHECK") != nullptr);
    if (vgd_sth || vgd_pol || vgd_thmir || vgd_thvac > 0 || vgd_nb1 > 1 || nx3 == 1 ||
        ScRotOn() || (vgd_hmpi && (vgd_raw || !vgd_hx_on || vgd_hcomp <= 0))) {
      ScFatal("SCF_TABLE: plain 3-D wedges, fixed directions, one block along x1, "
              "exact halo lists only");
    }
    auto x1h = Kokkos::create_mirror_view_and_copy(HostMemSpace(),
                                                   pmy_pack->pcoord->x1v);
    T.lam = pow(x1h(0,indcs.ie)/x1h(0,indcs.is), 1.0/(indcs.nx1 - 1));
    double sprd = 0.0;
    for (int ii = indcs.is; ii < indcs.ie; ++ii) {
      sprd = fmax(sprd, fabs(x1h(0,ii+1)/x1h(0,ii)/T.lam - 1.0));
    }
    if (sprd > 1.0e-10) {ScFatal("SCF_TABLE: the shells are not logarithmic");}
    auto mh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_mrt.c);
    auto dh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_dir);
    Kokkos::realloc(T.ar, nmb*nkj*n);
    auto arh = Kokkos::create_mirror_view(T.ar);
    double worst = 0.0;
    int nwide = 0;
    for (int p = 0; p < 2; ++p) {
      auto Lh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_shl[p]);
      const int nc = vgd_shn[p];
      std::vector<int> st(nmb*nkj*n + 1, 0), of;   // (st: by code)
      std::vector<double> wv;
      std::vector<std::vector<int>> by(nmb*n);
      for (int c = 0; c < nc; ++c) {by[(Lh(c)/(n*nkj))*n + Lh(c) % n].push_back(c);}
      std::vector<std::vector<double>> row(nc);   // (offset, w, mj, mk) per entry
      std::vector<Hit> H, U;
      const Ldb rc = p ? T.lam : 1.0, ru = p ? 1.0 : T.lam;
      for (int m = 0; m < nmb; ++m) {
        const auto &z = mbsize.h_view(m);
        const ScLG &G = vgd_lg;
        Facets g(wb, nx2, nx3, G.on ? G.x2a : z.x2min, G.on ? G.x3a : z.x3min,
                 G.on ? G.dx2*G.oh(m,2) : z.dx2, G.on ? G.dx3*G.oh(m,3) : z.dx3,
                 G.on ? G.oh(m,0) : 0, G.on ? G.oh(m,1) : 0);
        for (int d = 0; d < n; ++d) {
          g.Dir(dh(d,0), dh(d,1), dh(d,2));
          for (const int c : by[m*n + d]) {
            const int t = (Lh(c)/n) % nkj, k = wb + t/nj, j = wb + t % nj;
            if ((mh(m,k,j,d) == 0) != (p == 0)) {continue;}   // (the list's widening)
            if (ScInward(static_cast<Real>(g.Mu(k,j))) != (p == 0)) {
              ScFatal("SCF_TABLE: a reader's branch differs from the sweep's");
            }
            Ldb ox, oy, A, ax, ay, sum = 0.0;
            g.Cen(k, j, rc, ox, oy);
            const Poly f = g.Tile(k, j, rc, ox, oy);
            Mom(f, A, ax, ay);
            arh(Lh(c)) = A/(rc*rc);
            std::vector<double> &R = row[c];
            for (int wide = 1; wide <= 25; wide += 8) {
              R.clear();
              sum = 0.0;
              auto add = [&](const Hit &h, const int tt, const Ldb r) {
                Ldb cx, cy, ua, ux, uy;
                g.Cen(h.k, h.j, r, cx, cy);
                bool rev;
                const Poly q = g.Tile(h.k, h.j, r, cx, cy, &rev);
                Mom(q, ua, ux, uy);
                ux /= ua; uy /= ua;   // (centroid about the cell centre)
                const int e0 = rev ? 3 : 0, e1 = rev ? 2 : 1, e2 = rev ? 1 : 2,
                          e3 = rev ? 0 : 3;
                const Ldb jx = 0.5*(q.x[e1] - q.x[e0] + q.x[e2] - q.x[e3]);
                const Ldb jy = 0.5*(q.y[e1] - q.y[e0] + q.y[e2] - q.y[e3]);
                const Ldb kx = 0.5*(q.x[e3] - q.x[e0] + q.x[e2] - q.x[e1]);
                const Ldb ky = 0.5*(q.y[e3] - q.y[e0] + q.y[e2] - q.y[e1]);
                const Ldb det = jx*ky - jy*kx;
                Ldb kap = 1.0;
                for (int e = 0; e < 4; ++e) {
                  const Ldb X = q.x[e] - ux, Y = q.y[e] - uy;
                  kap = std::fmax(kap, 2.0*std::fabs((ky*X - kx*Y)/det));
                  kap = std::fmax(kap, 2.0*std::fabs((jx*Y - jy*X)/det));
                }
                const Ldb X = h.x + h.a*(ox - cx - ux), Y = h.y + h.a*(oy - cy - uy);
                if (h.k < 1 || h.k > c3 - 2 || h.j < 1 || h.j > c2 - 2) {
                  ScFatal("SCF_TABLE: a donor's neighbour is beyond the band");
                }
                R.push_back((((static_cast<double>(tt)*nmb + m)*c3 + h.k)*c2 + h.j)*n + d);
                R.push_back(h.a/A);
                R.push_back((ky*X - kx*Y)/(det*kap*A));
                R.push_back((jx*Y - jy*X)/(det*kap*A));
                sum += h.a/A;
              };
              Over(g, f, ru, p, ox, oy, wide, H);
              for (const Hit &h : H) {add(h, 0, ru);}
              if (p == 1 && sum < 1.0 - 1.0e-12) {
                Over(g, f, rc, 0, ox, oy, wide, U);
                for (Hit h : U) {
                  for (const Hit &v : H) {
                    const Poly z = Clip(h.p, g.Tile(v.k, v.j, ru, ox, oy));
                    if (z.n < 3) {continue;}
                    Ldb b, bx, by_;
                    Mom(z, b, bx, by_);
                    h.a -= b; h.x -= bx; h.y -= by_;
                  }
                  if (h.a > 1.0e-14*A) {add(h, 1, rc);}
                }
              }
              if (std::fabs(sum - 1.0) < 1.0e-8) {break;}
              ++nwide;
            }
            worst = std::max(worst, static_cast<double>(std::fabs(sum - 1.0)));
            if (!(std::fabs(sum - 1.0) < 1.0e-7)) {
              std::cout << "SCF_TABLE reader pass " << p << " d " << d << " k " << k - wb
                        << " j " << j - wb << " mu " << g.Mu(k,j) << " cover " << sum
                        << std::endl;
              ScFatal("SCF_TABLE: a reader is not covered (band too narrow?)");
            }
            for (size_t e = 1; e < R.size(); e += 4) {R[e] /= sum;}
          }
        }
      }
      // the donors read, band cells as the reader's block sees them: (t, m, k, j, d) order
      const size_t ntot = static_cast<size_t>(nmb)*c3*c2*n;
      std::vector<int> id(2*ntot, -1), dv;
      for (const auto &R : row) {
        for (size_t e = 0; e < R.size(); e += 4) {id[static_cast<size_t>(R[e])] = -2;}
      }
      // (the donors with remote reads between the others of t = 0 and of t = 1: ScOvFoot)
      auto hlh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_hloc);
      auto rem = [&](const size_t c) -> bool {
        const int q = static_cast<int>(c/n), m = q/(c3*c2), k = (q/c2) % c3, j = q % c2;
        const int d = static_cast<int>(c % n), br = mh(m,k,j,d);
        const bool sl = T.order == 2 && mh(m,k-1,j,d) == br && mh(m,k+1,j,d) == br &&
                        mh(m,k,j-1,d) == br && mh(m,k,j+1,d) == br;   // (has slopes)
        for (int f = 0; vgd_hmpi && f < (sl ? 5 : 1); ++f) {
          const int kk = k + ((f == 1) ? -1 : (f == 2)), jj = j + ((f == 3) ? -1 : (f == 4));
          const int oo = 3*((kk >= wb) + (kk >= wb + nx3)) + (jj >= wb) + (jj >= wb + nx2);
          if (oo != 4 && hlh(8*m + ((oo < 4) ? oo : (oo - 1))) < 0) {return true;}
        }
        return false;
      };
      for (int u = 0; u < 4; ++u) {
        const int t = u/2;
        const bool re = (u == 1 || u == 2);
        if (u == 1) {T.e0[p] = static_cast<int>(dv.size());}
        for (size_t c = 0; c < ntot; ++c) {
          if (id[t*ntot + c] != -2 || rem(c) != re) {continue;}
          T.ne[p] += re;
          id[t*ntot + c] = static_cast<int>(dv.size());
          dv.push_back(static_cast<int>(c));
          ++T.nd[p][t];
        }
      }
      for (int c = 0; c < nc; ++c) {
        st[Lh(c)+1] = static_cast<int>(row[c].size()/4);
        for (size_t e = 0; e < row[c].size(); e += 4) {
          of.push_back(id[static_cast<size_t>(row[c][e])]);
          for (int z = 1; z < 4; ++z) {wv.push_back(row[c][e+z]);}
        }
        std::vector<double>().swap(row[c]);
      }
      for (size_t c = 1; c < st.size(); ++c) {st[c] += st[c-1];}
      const int ne = st.back();
      Kokkos::realloc(T.st[p], st.size());
      Kokkos::realloc(T.of[p], ne);
      Kokkos::realloc(T.w[p], ne, 3);
      auto sh = Kokkos::create_mirror_view(T.st[p]);
      auto oh = Kokkos::create_mirror_view(T.of[p]);
      auto wh = Kokkos::create_mirror_view(T.w[p]);
      for (size_t c = 0; c < st.size(); ++c) {sh(c) = st[c];}
      for (int e = 0; e < ne; ++e) {
        oh(e) = of[e];
        for (int z = 0; z < 3; ++z) {wh(e,z) = wv[3*e+z];}
      }
      Kokkos::deep_copy(T.st[p], sh);
      Kokkos::deep_copy(T.of[p], oh);
      Kokkos::deep_copy(T.w[p], wh);
      Kokkos::realloc(T.ed[p], nmb*nkj*n);
      auto eh = Kokkos::create_mirror_view(T.ed[p]);
      int nre = 0;
      for (int c = 0; c < nmb*nkj*n; ++c) {
        eh(c) = 0;
        for (int e = st[c]; e < st[c+1]; ++e) {
          if (of[e] >= T.e0[p] && of[e] < T.e0[p] + T.ne[p]) {eh(c) = 1;}
        }
        nre += eh(c);
      }
      Kokkos::deep_copy(T.ed[p], eh);
      Kokkos::realloc(T.dl[p], dv.size());
      auto vh = Kokkos::create_mirror_view(T.dl[p]);
      for (size_t c = 0; c < dv.size(); ++c) {vh(c) = dv[c];}
      Kokkos::deep_copy(T.dl[p], vh);
      if (global_variable::my_rank == 0) {
        std::cout << "SCF_TABLE pass " << p << ": readers " << nc << ", donors "
                  << static_cast<double>(ne)/nc << " per reader, "
                  << (ne*28.0 + st.size()*4.0)/1048576.0 << " MiB; donor cells "
                  << T.nd[p][0] << " + turned " << T.nd[p][1]
                  << "; with remote reads " << T.ne[p] << " donors, " << nre << " readers"
                  << std::endl;
      }
    }
    Kokkos::deep_copy(T.ar, arh);
    const int ndm = std::max(T.nd[0][0] + T.nd[0][1], T.nd[1][0] + T.nd[1][1]);
    Kokkos::realloc(T.q, ndm, (T.order == 2) ? 3 : 1);
    if (global_variable::my_rank == 0) {
      std::cout << "SCF_TABLE order " << T.order << ", prefetch mode "
                << VET_VGD_SHELL_PREFETCH << ", ratio - 1 " << T.lam - 1.0
                << " (spread " << sprd << "), cover before scaling " << worst
                << ", wide searches " << nwide << ", work arrays "
                << (nmb*n*nkj + T.q.size())*8.0/1048576.0 << " MiB, built once in "
                << tbuild.seconds() << " s (inside the first sweep)" << std::endl;
    }
  if (!T.check) {return;}
  // SCF_CHECK: how much of each donor (class 0 inward, 1 outward) the whole wedge's
  // readers take, without the reads across the wedge's walls (other directions)
  if (!vgd_lg.on) {ScFatal("SCF_CHECK needs layout_invariant (the global cell index)");}
  const int N2 = pmy_pack->pmesh->mesh_indcs.nx2, N3 = pmy_pack->pmesh->mesh_indcs.nx3;
  Kokkos::realloc(T.cv, 2*N3*N2*n);
  T.H.assign(2*indcs.nx1*4*n, 0.0);
  const ScLG lg_ = vgd_lg;
  auto cv_ = T.cv;
  auto ar_ = T.ar;
  auto wl_ = vgd_wall;
  for (int p = 0; p < 2; ++p) {
    auto L_ = vgd_shl[p];
    auto st_ = T.st[p];
    auto of_ = T.of[p];
    auto D_ = T.dl[p];
    auto wt_ = T.w[p];
    const int n0 = T.nd[p][0];
    const Real l2 = p ? T.lam*T.lam : 1.0/(T.lam*T.lam);
    par_for("scf_cover", DevExeSpace(), 0, vgd_shn[p] - 1, KOKKOS_LAMBDA(const int c) {
      for (int e = st_(L_(c)); e < st_(L_(c)+1); ++e) {
        int d, m, k, j;
        ScShCode(D_(of_(e)), n, c3*c2, c2, 0, 0, d, m, k, j);
        if (wl_(m,k,j) != 0) {continue;}
        const bool t = (of_(e) >= n0);
        const int g = ((lg_.o(m,1) + k - wb)*N2 + lg_.o(m,0) + j - wb)*n + d;
        Kokkos::atomic_add(&cv_(((p == 1 && !t) ? N3*N2*n : 0) + g),
                           wt_(e,0)*ar_(L_(c))*(t ? 1.0 : l2));
      }
    });
    // (the donor's area: its own rank's)
  }
  DvceArray1D<Real> ag("scf_ag", 2*N3*N2*n);
  for (int p = 0; p < 2; ++p) {
    auto L_ = vgd_shl[p];
    auto st_ = T.st[p];
    par_for("scf_area", DevExeSpace(), 0, vgd_shn[p] - 1, KOKKOS_LAMBDA(const int c) {
      if (st_(L_(c)+1) == st_(L_(c))) {return;}
      int d, m, k, j;
      ScShCode(L_(c), n, nkj, nj, 0, 0, d, m, k, j);
      ag(p*N3*N2*n + ((lg_.o(m,1) + k)*N2 + lg_.o(m,0) + j)*n + d) = ar_(L_(c));
    });
  }
  DevExeSpace().fence();
  auto ch = Kokkos::create_mirror_view_and_copy(HostMemSpace(), cv_);
  auto ah = Kokkos::create_mirror_view_and_copy(HostMemSpace(), ag);
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, ch.data(), 2*N3*N2*n, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, ah.data(), 2*N3*N2*n, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
#endif
  for (int g = 0; g < 2*N3*N2*n; ++g) {
    ch(g) = (ah(g) > 0.0 && fabs(ch(g)/ah(g) - 1.0) < 1.0e-9) ? 1.0 : 0.0;
  }
  Kokkos::deep_copy(cv_, ch);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScOvMark
//! \brief the remote band cells that pass p's table reads (t 0: the shell before, 1: the
//! readers' own) in the exact halo lists' marks; oc counts reads beyond the depth ws

void RadiationVet::ScOvMark(const int p, const int t, const int stamp, const int ws,
                            const int so) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, n = vgd_n, wb = vgd_w;
  const int c2 = nx2 + 2*wb, c3 = nx3 + 2*wb;
  const bool o2 = (ot->order == 2);
  auto mr_ = vgd_mrt;
  auto D_ = ot->dl[p];
  auto hl_ = vgd_hloc;
  auto mk_ = vgd_hx_mk;
  auto oc_ = vgd_hxb_oc;
  const int a = t ? ot->nd[p][0] : 0;
  Kokkos::parallel_for("scf_mark", Kokkos::RangePolicy<>(vgd_cur, a, a + ot->nd[p][t]),
  KOKKOS_LAMBDA(const int c) {
    int d, m, k, j;
    ScShCode(D_(c), n, c3*c2, c2, 0, 0, d, m, k, j);
    const int br = mr_.c(m,k,j,d);
    const bool sl = o2 && mr_.c(m,k-1,j,d) == br && mr_.c(m,k+1,j,d) == br &&
                    mr_.c(m,k,j-1,d) == br && mr_.c(m,k,j+1,d) == br;   // (has slopes)
    for (int f = 0; f < (sl ? 5 : 1); ++f) {
      const int kk = k + ((f == 1) ? -1 : (f == 2)), jj = j + ((f == 3) ? -1 : (f == 4));
      const int ek = (kk < wb) ? -1 : ((kk >= wb + nx3) ? 1 : 0);
      const int ej = (jj < wb) ? -1 : ((jj >= wb + nx2) ? 1 : 0);
      const int oo = 3*(ek + 1) + (ej + 1);
      if (oo == 4 || hl_(8*m + ((oo < 4) ? oo : (oo - 1))) >= 0) {continue;}
      mk_(((m*n + d)*c3 + kk)*c2 + jj) = stamp;
      if (jj < wb - ws || jj >= wb + nx2 + ws || kk < wb - ws || kk >= wb + nx3 + ws) {
        Kokkos::atomic_add(&oc_(so), 1);
      }
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScOvFoot
//! \brief the donors' intensities and slopes of this pass's readers on shell i from shell
//! iu (summed in the sweep, ScOvK::Foot); part 0 without remote reads, 1 the rest, 2 all

void RadiationVet::ScOvFoot(const bool inw, const int i, const int iu, const int part,
                            const DevExeSpace &ex) {
  if (vgd_xff_now) {ScFatal("SCF_TABLE: no fused two-set sweep");}
  OvTab &T = *ot;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, n = vgd_n, wb = vgd_w;
  const int nkj = nx2*nx3, nj = nx2, c2 = nx2 + 2*wb, c3 = nx3 + 2*wb;
  const bool raw_ = vgd_raw, wint = vgd_wint;
  auto own_ = vgd_own;
  auto hl_ = vgd_hloc;
  auto wl_ = vgd_wall;
  auto mp_ = vgd_map;
  auto m3_ = vgd_m3;
  auto w3_ = vgd_w3;
  auto mr_ = vgd_mrt;
  auto vi_ = vgd_i;
  const int p = inw ? 0 : 1, n0 = T.nd[p][0];
  auto q_ = T.q;
  auto D_ = T.dl[p];
  const bool o2 = (T.order == 2);
  // the donors' intensities and limited slopes; a band cell as the sweep's rd0 reads it
  // (the band copy holds the wall map already): the same values on every layout
  const int e0 = T.e0[p], ne = T.ne[p], nt = n0 + T.nd[p][1];
  Kokkos::parallel_for("scf_slope", Kokkos::RangePolicy<>(ex, 0, (part == 0) ? (nt - ne)
                                                          : ((part == 1) ? ne : nt)),
  KOKKOS_LAMBDA(const int c0) {
    const int c = c0 + ((part == 1) ? e0 : ((part == 0 && c0 >= e0) ? ne : 0));
    int d, m, k, j;
    ScShCode(D_(c), n, c3*c2, c2, 0, 0, d, m, k, j);
    const int s = (c < n0) ? iu : i;
    auto rd = [&](const int kk, const int jj) -> Real {
      const int ek = (kk < wb) ? -1 : ((kk >= wb + nx3) ? 1 : 0);
      const int ej = (jj < wb) ? -1 : ((jj >= wb + nx2) ? 1 : 0);
      if (ek == 0 && ej == 0) {return vi_(m,d,kk,jj,s);}
      const int oo = 3*(ek + 1) + (ej + 1);
      const int ow = raw_ ? own_(m,kk,jj,0) : hl_(8*m + ((oo < 4) ? oo : (oo - 1)));
      if (ow < 0) {return vi_(m,d,kk,jj,s);}
      const int kn = raw_ ? own_(m,kk,jj,1) : (kk - ek*nx3);
      const int jn = raw_ ? own_(m,kk,jj,2) : (jj - ej*nx2);
      if (wint && wl_(m,kk,jj) != 0) {
        Real v = 0.0;
        for (int z = 0; z < 3; ++z) {
          v += w3_(m,kk,jj,d,z)*vi_(ow,m3_(m,kk,jj,d,z),kn,jn,s);
        }
        return v;
      }
      return vi_(ow,(wl_(m,kk,jj) != 0) ? mp_(m,kk,jj,d) : d,kn,jn,s);
    };
    if (!o2) {
      q_(c,0) = rd(k, j);
      return;
    }
    Real v[5];   // the cell, k -+ 1, j -+ 1
    if (k > wb && k < wb + nx3 - 1 && j > wb && j < wb + nx2 - 1) {
      int c3s;
      const int64_t b = vi_.Base(m, s, c3s) + d, sk = n, sj = sk*c3s;
      const Real *a = &vi_.d(b + sk*k + sj*j);
      v[0] = a[0]; v[1] = a[-sk]; v[2] = a[sk]; v[3] = a[-sj]; v[4] = a[sj];
    } else {
      for (int f = 0; f < 5; ++f) {
        v[f] = rd(k + ((f == 1) ? -1 : (f == 2)), j + ((f == 3) ? -1 : (f == 4)));
      }
    }
    const Real u = v[0];
    q_(c,0) = u;
    const int br = mr_.c(m,k,j,d);
    Real sj = 0.0, sk = 0.0;
    if (mr_.c(m,k-1,j,d) == br && mr_.c(m,k+1,j,d) == br && mr_.c(m,k,j-1,d) == br &&
        mr_.c(m,k,j+1,d) == br) {
      sk = 0.5*(v[2] - v[1]);
      sj = 0.5*(v[4] - v[3]);
      const Real hi = fmax(u, fmax(fmax(v[1], v[2]), fmax(v[3], v[4]))) - u;
      const Real lo = u - fmin(u, fmin(fmin(v[1], v[2]), fmin(v[3], v[4])));
      // (2^-50 below the bound: no round-off below zero)
      const Real h = 0.5*(fabs(sj) + fabs(sk)), b = fmin(hi, lo)*(1.0 - 8.9e-16);
      if (h > b) {
        const Real l = b/h;
        sj *= l;
        sk *= l;
      }
    }
    q_(c,1) = sj;
    q_(c,2) = sk;
  });
  if (!T.check || part == 0) {return;}
  auto L_ = vgd_shl[p];
  auto st_ = T.st[p];
  auto of_ = T.of[p];
  auto wt_ = T.w[p];
  // SCF_CHECK.  Sums per direction: 0 given, 1 received, over the donors whose light stays
  // in the wedge; 2, 3 the same over all donors and reads (walls too).  Class 0 inward
  // light of a shell (read by the shell below and by its own turned rays), 1 outward
  const int N2 = pmy_pack->pmesh->mesh_indcs.nx2, N3 = pmy_pack->pmesh->mesh_indcs.nx3;
  const int is = indcs.is, n1 = indcs.nx1, ng = N3*N2*n;
  const ScLG lg_ = vgd_lg;
  auto cv_ = T.cv;
  auto ar_ = T.ar;
  DvceArray2D<Real> B("scf_b", 6, n);
  auto x1v = pmy_pack->pcoord->x1v;
  Real mn = 0.0;
  Kokkos::parallel_reduce("scf_ck", Kokkos::RangePolicy<>(vgd_cur, 0, vgd_shn[p]),
  KOKKOS_LAMBDA(const int c, Real &v) {
    int d, m, k, j;
    ScShCode(L_(c), n, nkj, nj, wb, wb, d, m, k, j);
    if (st_(L_(c)+1) == st_(L_(c))) {return;}
    const Real ru = x1v(m,iu), r = x1v(m,i), g = ru*ru*ar_(L_(c))*vi_(m,d,k,j,iu);
    Kokkos::atomic_add(&B(2,d), g);
    if (cv_(p*ng + ((lg_.o(m,1) + k - wb)*N2 + lg_.o(m,0) + j - wb)*n + d) > 0.5) {
      Kokkos::atomic_add(&B(0,d), g);
    }
    Real x = 0.0;
    for (int e = st_(L_(c)); e < st_(L_(c)+1); ++e) {
      const int o = of_(e), t = (o >= n0);
      Real y = wt_(e,0)*q_(o,0);
      if (o2) {y += wt_(e,1)*q_(o,1) + wt_(e,2)*q_(o,2);}
      x += y;
      y *= r*r*ar_(L_(c));
      int dd, mm, kk, jj;
      ScShCode(D_(o), n, c3*c2, c2, 0, 0, dd, mm, kk, jj);
      Kokkos::atomic_add(&B(3 + 2*t,d), y);
      if (wl_(mm,kk,jj) == 0 && cv_(((p == 1 && !t) ? ng : 0) + ((lg_.o(mm,1) + kk - wb)*N2
                                     + lg_.o(mm,0) + jj - wb)*n + d) > 0.5) {
        Kokkos::atomic_add(&B(1 + 3*t,d), y);
      }
    }
    v = fmin(v, x);
  }, Kokkos::Min<Real>(mn));
  auto Bh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), B);
  auto at = [&](const int cl, const int sh, const int a, const int d) -> double & {
    return T.H[((cl*n1 + sh - is)*4 + a)*n + d];
  };
  static double mna = 0.0;
  mna = fmin(mna, mn);
  for (int d = 0; d < n; ++d) {
    for (int a = 0; a < 4; ++a) {at(p,iu,a,d) = Bh(a,d);}   // (inward: turned light below)
    if (p == 1) {
      at(0,i,1,d) += Bh(4,d);
      at(0,i,3,d) += Bh(5,d);
    }
  }
  if (p == 0 || i != indcs.ie) {return;}
  std::vector<double> S = T.H;
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(T.H.data(), S.data(), static_cast<int>(S.size()), MPI_DOUBLE, MPI_SUM,
                MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, &mna, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
#endif
  if (global_variable::my_rank != 0) {return;}
  auto dh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_dir);
  double wd[2] = {0.0, 0.0}, ws[2] = {0.0, 0.0}, wl = 0.0, sh[2] = {0.0, 0.0};
  int np = 0;
  for (int l = vgd_scut + 1; l < n1 - 1; ++l) {
    double dl = 0.0, lt = 0.0;
    for (int cl = 0; cl < 2; ++cl) {
      double s[4] = {0.0, 0.0, 0.0, 0.0};
      for (int d = 0; d < n; ++d) {
        const double *b = &S[((cl*n1 + l)*4)*n + d];
        for (int a = 0; a < 4; ++a) {s[a] += dh(d,3)*b[a*n];}
        if (b[0] > 0.0) {wd[cl] = fmax(wd[cl], fabs(b[n]/b[0] - 1.0)); ++np;}
      }
      ws[cl] = fmax(ws[cl], fabs(s[3]/s[2] - 1.0));
      sh[cl] += s[0]/s[2]/(n1 - 2 - vgd_scut);
      dl += (cl ? 1.0 : -1.0)*(s[3] - s[2]);
      lt += (cl ? 1.0 : -1.0)*s[2];
    }
    wl = fmax(wl, fabs(dl/lt));
  }
  std::cout << "SCF_CHECK sweep: light per (shell, direction) in | out " << wd[0] << " | "
            << wd[1] << " (" << np << " pairs, " << sh[0] << " | " << sh[1]
            << " of the light; the rest crosses a wedge wall); all directions with the "
            << "walls " << ws[0] << " | " << ws[1] << ", net L " << wl
            << "; min I before the guard (all sweeps) " << mna << std::endl;
}

}  // namespace radvet
