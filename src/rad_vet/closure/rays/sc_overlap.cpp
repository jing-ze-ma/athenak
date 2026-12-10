//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_overlap.cpp
//! \brief STUDY (scfoot): the spherical-polar ray foot as the exact overlap of two shells'
//! cells in the plane perpendicular to the ray, from ONE table for all shells of a
//! logarithmic grid.  SCF_TABLE=1 first order, 2 limited slopes; SCF_CHECK=1 prints the
//! light balance per (shell, direction) over the donors all of whose readers are here.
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
struct Poly {int n = 0; double x[24], y[24];};

void Mom(const Poly &p, double &a, double &mx, double &my) {
  a = mx = my = 0.0;
  for (int e = 2; e < p.n; ++e) {
    const double t = 0.5*((p.x[e-1] - p.x[0])*(p.y[e] - p.y[0])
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
    const double ex = c.x[f] - c.x[e], ey = c.y[f] - c.y[e];
    Poly o;
    for (int a = 0; a < p.n; ++a) {
      const int b = (a + 1) % p.n;
      const double sa = ex*(p.y[a] - c.y[e]) - ey*(p.x[a] - c.x[e]);
      const double sb = ex*(p.y[b] - c.y[e]) - ey*(p.x[b] - c.x[e]);
      if (sa >= 0.0) {o.x[o.n] = p.x[a]; o.y[o.n++] = p.y[a];}
      if ((sa >= 0.0) != (sb >= 0.0)) {
        const double t = sa/(sa - sb);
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
  double th0, ph0, dt, dp, n[3], a[3], b[3];
  std::vector<double> sf, cf, sp, cp, st, ct, sc, cc;
  Facets(const int w_, const int n2_, const int n3_, const double th, const double ph,
         const double dt_, const double dp_)
      : w(w_), n2(n2_), n3(n3_), th0(th), ph0(ph), dt(dt_), dp(dp_) {
    for (int j = -w; j <= n2 + w; ++j) {
      sf.push_back(sin(th0 + j*dt)/(cos(0.5*dt)*cos(0.5*dp)));
      cf.push_back(cos(th0 + j*dt)/cos(0.5*dt));
      st.push_back(sin(th0 + (j + 0.5)*dt)); ct.push_back(cos(th0 + (j + 0.5)*dt));
    }
    for (int k = -w; k <= n3 + w; ++k) {
      sp.push_back(sin(ph0 + k*dp)); cp.push_back(cos(ph0 + k*dp));
      sc.push_back(sin(ph0 + (k + 0.5)*dp)); cc.push_back(cos(ph0 + (k + 0.5)*dp));
    }
  }
  bool In(const int k, const int j) const {
    return k >= 0 && k < n3 + 2*w && j >= 0 && j < n2 + 2*w;
  }
  void Dir(const double x, const double y, const double z) {
    n[0] = x; n[1] = y; n[2] = z;
    const bool zh = fabs(z) < 0.9;
    const double u0 = zh ? -y : 0.0, u1 = zh ? x : -z, u2 = zh ? 0.0 : y;
    const double s = 1.0/sqrt(u0*u0 + u1*u1 + u2*u2);
    a[0] = u0*s; a[1] = u1*s; a[2] = u2*s;
    b[0] = y*a[2] - z*a[1]; b[1] = z*a[0] - x*a[2]; b[2] = x*a[1] - y*a[0];
  }
  double Mu(const int k, const int j) const {
    return n[0]*st[j]*cc[k] + n[1]*st[j]*sc[k] + n[2]*ct[j];
  }
  void Cen(const int k, const int j, const double r, double &x, double &y) const {
    const double X = st[j]*cc[k], Y = st[j]*sc[k], Z = ct[j];
    x = r*(a[0]*X + a[1]*Y + a[2]*Z); y = r*(b[0]*X + b[1]*Y + b[2]*Z);
  }
  Poly Tile(const int k, const int j, const double r, const double ox,
            const double oy, bool *rev = nullptr) const {
    Poly p;
    p.n = 4;
    for (int e = 0; e < 4; ++e) {
      const int kk = k + (e >= 2), jj = j + (e == 1 || e == 2);
      const double X = sf[jj]*cp[kk], Y = sf[jj]*sp[kk], Z = cf[jj];
      p.x[e] = r*(a[0]*X + a[1]*Y + a[2]*Z) - ox;
      p.y[e] = r*(b[0]*X + b[1]*Y + b[2]*Z) - oy;
    }
    double A, mx, my;
    Mom(p, A, mx, my);
    if (rev != nullptr) {*rev = (A < 0.0);}
    if (A < 0.0) {
      std::swap(p.x[0], p.x[3]); std::swap(p.y[0], p.y[3]);
      std::swap(p.x[1], p.x[2]); std::swap(p.y[1], p.y[2]);
    }
    return p;
  }
};

struct Hit {int k, j; Poly p; double a, x, y;};

// the facets of branch s (1 out, 0 in) on radius r over polygon c about (ox, oy)
void Over(const Facets &g, const Poly &c, const double r, const int s, const double ox,
          const double oy, const int wide, std::vector<Hit> &H) {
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
  double x = ox, y = oy, p2 = x*x + y*y;
  if (p2 > r*r*0.999999) {
    const double q = r*0.9999995/sqrt(p2);
    x *= q; y *= q; p2 = x*x + y*y;
  }
  const double h = (s ? 1.0 : -1.0)*sqrt(fmax(r*r - p2, 0.0));
  double v[3];
  for (int q = 0; q < 3; ++q) {v[q] = x*g.a[q] + y*g.b[q] + h*g.n[q];}
  const double th = acos(fmin(fmax(v[2]/r, -1.0), 1.0));
  double ph = atan2(v[1], v[0]) - (g.ph0 + 0.5*g.n3*g.dp);
  ph -= 2.0*M_PI*floor((ph + M_PI)/(2.0*M_PI));
  const int j0 = static_cast<int>(floor((th - g.th0)/g.dt - 0.5)) + g.w;
  const int k0 = static_cast<int>(floor(ph/g.dp + 0.5*g.n3 - 0.5)) + g.w;
  auto push = [&](const int k, const int j) {
    if (!g.In(k,j) || mark[k*c2 + j] == stamp) {return;}
    mark[k*c2 + j] = stamp;
    st.push_back(k*c2 + j);
  };
  for (int p = -wide; p <= wide + 1; ++p) {
    for (int q = -wide; q <= wide + 1; ++q) {push(k0 + p, j0 + q);}
  }
  double c0 = 1e99, c1 = -1e99, d0 = 1e99, d1 = -1e99;
  for (int e = 0; e < c.n; ++e) {
    c0 = fmin(c0, c.x[e]); c1 = fmax(c1, c.x[e]);
    d0 = fmin(d0, c.y[e]); d1 = fmax(d1, c.y[e]);
  }
  while (!st.empty()) {
    const int q = st.back();
    st.pop_back();
    Hit t;
    t.k = q/c2; t.j = q % c2;
    if (ScInward(g.Mu(t.k,t.j)) != (s == 0)) {continue;}
    const Poly f = g.Tile(t.k, t.j, r, ox, oy);
    double a0 = 1e99, a1 = -1e99, b0 = 1e99, b1 = -1e99;
    for (int e = 0; e < 4; ++e) {
      a0 = fmin(a0, f.x[e]); a1 = fmax(a1, f.x[e]);
      b0 = fmin(b0, f.y[e]); b1 = fmax(b1, f.y[e]);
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
}

struct OvTab {
  bool made = false;
  int order = 0;
  bool check = false;
  double lam = 1.0;
  DvceArray1D<int> st[2], of[2], dl[2][2];   // (pass): row starts, offsets; donors (pass, t)
  int nd[2][2] = {{0, 0}, {0, 0}};
  DvceArray2D<Real> w[2];                    // (entry, 0..2): area, moments j, k
  DvceArray5D<Real> q;                       // (6, m, d, k, j): I, slopes of t = 0, 1
  DvceArray2D<Real> ar;                      // facet area (m, code)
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

// (never freed, as ot)
DvceArray4D<Real> &ScOvX() {
  static auto *x = new DvceArray4D<Real>("scf_x", 1, 1, 1, 1);
  return *x;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScOvFoot
//! \brief the foot intensities ScOvX of this pass's readers on shell i from shell iu

void RadiationVet::ScOvFoot(const bool inw, const int i, const int iu) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, n = vgd_n, wb = vgd_w;
  const int nmb = pmy_pack->nmb_thispack, nkj = nx2*nx3, nj = nx2;
  const int c2 = nx2 + 2*wb;
  auto &mbsize = pmy_pack->pmb->mb_size;
  const bool raw_ = vgd_raw, wint = vgd_wint;
  auto own_ = vgd_own;
  auto hl_ = vgd_hloc;
  auto wl_ = vgd_wall;
  auto mp_ = vgd_map;
  auto m3_ = vgd_m3;
  auto w3_ = vgd_w3;
  auto mr_ = vgd_mrt;
  auto vi_ = vgd_i;
  // owner of a band cell: block (-1: the band copy), k, j
  auto owner = KOKKOS_LAMBDA(const int m, const int kk, const int jj, int &kn, int &jn) {
    kn = kk; jn = jj;
    const int ek = (kk < wb) ? -1 : ((kk >= wb + nx3) ? 1 : 0);
    const int ej = (jj < wb) ? -1 : ((jj >= wb + nx2) ? 1 : 0);
    if (ek == 0 && ej == 0) {return m;}
    if (raw_) {
      const int ow = own_(m,kk,jj,0);
      if (ow >= 0) {kn = own_(m,kk,jj,1); jn = own_(m,kk,jj,2);}
      return ow;
    }
    const int oo = 3*(ek + 1) + (ej + 1);
    kn = kk - ek*nx3; jn = jj - ej*nx2;
    return hl_(8*m + ((oo < 4) ? oo : (oo - 1)));
  };
  if (ot == nullptr) {ot = new OvTab;}
  OvTab &T = *ot;
  if (!T.made) {
    T.made = true;
    Kokkos::Timer tbuild;
    T.order = ScOvOrder();
    T.check = (getenv("SCF_CHECK") != nullptr);
    if (vgd_sth || vgd_pol || vgd_thmir || vgd_thvac > 0 || vgd_nb1 > 1 || nx3 == 1) {
      ScFatal("SCF_TABLE: plain 3-D wedges with one block along x1 only");
    }
    auto x1h = Kokkos::create_mirror_view_and_copy(HostMemSpace(),
                                                   pmy_pack->pcoord->x1v);
    T.lam = pow(x1h(0,indcs.ie)/x1h(0,indcs.is), 1.0/(indcs.nx1 - 1));
    double sprd = 0.0;
    for (int ii = indcs.is; ii < indcs.ie; ++ii) {
      sprd = fmax(sprd, fabs(x1h(0,ii+1)/x1h(0,ii)/T.lam - 1.0));
    }
    if (sprd > 1.0e-10) {ScFatal("SCF_TABLE: the shells are not logarithmic");}
    auto dh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_dir);
    Kokkos::realloc(T.ar, 1, nmb*nkj*n);
    auto arh = Kokkos::create_mirror_view(T.ar);
    double worst = 0.0;
    int nwide = 0;
    for (int p = 0; p < 2; ++p) {
      auto Lh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_shl[p]);
      const int nc = vgd_shn[p];
      std::vector<int> st(nc + 1, 0), of;
      std::vector<double> wv;
      std::vector<std::vector<int>> by(nmb*n);
      for (int c = 0; c < nc; ++c) {by[(Lh(c)/(n*nkj))*n + Lh(c) % n].push_back(c);}
      std::vector<std::vector<double>> row(nc);   // (offset, w, mj, mk) per entry
      std::vector<Hit> H, U;
      const double rc = p ? T.lam : 1.0, ru = p ? 1.0 : T.lam;
      for (int m = 0; m < nmb; ++m) {
        Facets g(wb, nx2, nx3, vgd_lg.ThH(mbsize, m, wb, wb) - 0.5*mbsize.h_view(m).dx2,
                 mbsize.h_view(m).x3min, mbsize.h_view(m).dx2, mbsize.h_view(m).dx3);
        for (int d = 0; d < n; ++d) {
          g.Dir(dh(d,0), dh(d,1), dh(d,2));
          for (const int c : by[m*n + d]) {
            const int t = (Lh(c)/n) % nkj, k = wb + t/nj, j = wb + t % nj;
            if (ScInward(g.Mu(k,j)) != (p == 0)) {continue;}   // (the list's widening)
            double ox, oy, A, ax, ay, sum = 0.0;
            g.Cen(k, j, rc, ox, oy);
            const Poly f = g.Tile(k, j, rc, ox, oy);
            Mom(f, A, ax, ay);
            arh(0,Lh(c)) = A/(rc*rc);
            std::vector<double> &R = row[c];
            for (int wide = 1; wide <= 25; wide += 8) {
              R.clear();
              sum = 0.0;
              auto add = [&](const Hit &h, const int tt, const double r) {
                double cx, cy, ua, ux, uy;
                g.Cen(h.k, h.j, r, cx, cy);
                bool rev;
                const Poly q = g.Tile(h.k, h.j, r, cx, cy, &rev);
                Mom(q, ua, ux, uy);
                ux /= ua; uy /= ua;   // (centroid about the cell centre)
                const int e0 = rev ? 3 : 0, e1 = rev ? 2 : 1, e2 = rev ? 1 : 2,
                          e3 = rev ? 0 : 3;
                const double jx = 0.5*(q.x[e1] - q.x[e0] + q.x[e2] - q.x[e3]);
                const double jy = 0.5*(q.y[e1] - q.y[e0] + q.y[e2] - q.y[e3]);
                const double kx = 0.5*(q.x[e3] - q.x[e0] + q.x[e2] - q.x[e1]);
                const double ky = 0.5*(q.y[e3] - q.y[e0] + q.y[e2] - q.y[e1]);
                const double det = jx*ky - jy*kx;
                double kap = 1.0;
                for (int e = 0; e < 4; ++e) {
                  const double X = q.x[e] - ux, Y = q.y[e] - uy;
                  kap = fmax(kap, 2.0*fabs((ky*X - kx*Y)/det));
                  kap = fmax(kap, 2.0*fabs((jx*Y - jy*X)/det));
                }
                const double X = h.x + h.a*(ox - cx - ux), Y = h.y + h.a*(oy - cy - uy);
                R.push_back(2.0*((h.k - k + 1024)*2048 + (h.j - j + 1024)) + tt);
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
                    double b, bx, by_;
                    Mom(z, b, bx, by_);
                    h.a -= b; h.x -= bx; h.y -= by_;
                  }
                  if (h.a > 1.0e-14*A) {add(h, 1, rc);}
                }
              }
              if (fabs(sum - 1.0) < 1.0e-8) {break;}
              ++nwide;
            }
            worst = fmax(worst, fabs(sum - 1.0));
            if (!(fabs(sum - 1.0) < 1.0e-7)) {
              std::cout << "SCF_TABLE reader pass " << p << " d " << d << " k " << k - wb
                        << " j " << j - wb << " mu " << g.Mu(k,j) << " cover " << sum
                        << std::endl;
              ScFatal("SCF_TABLE: a reader is not covered (band too narrow?)");
            }
            for (size_t e = 1; e < R.size(); e += 4) {R[e] /= sum;}
          }
        }
      }
      for (int c = 0; c < nc; ++c) {
        st[c+1] = st[c] + static_cast<int>(row[c].size()/4);
        for (size_t e = 0; e < row[c].size(); e += 4) {
          of.push_back(static_cast<int>(row[c][e]));
          for (int z = 1; z < 4; ++z) {wv.push_back(row[c][e+z]);}
        }
        std::vector<double>().swap(row[c]);
      }
      const int ne = st[nc];
      Kokkos::realloc(T.st[p], nc + 1);
      Kokkos::realloc(T.of[p], ne);
      Kokkos::realloc(T.w[p], ne, 3);
      auto sh = Kokkos::create_mirror_view(T.st[p]);
      auto oh = Kokkos::create_mirror_view(T.of[p]);
      auto wh = Kokkos::create_mirror_view(T.w[p]);
      for (int c = 0; c <= nc; ++c) {sh(c) = st[c];}
      for (int e = 0; e < ne; ++e) {
        oh(e) = of[e];
        for (int z = 0; z < 3; ++z) {wh(e,z) = wv[3*e+z];}
      }
      Kokkos::deep_copy(T.st[p], sh);
      Kokkos::deep_copy(T.of[p], oh);
      Kokkos::deep_copy(T.w[p], wh);
      // the donors read (per t), as (m, d, k, j) codes of their owners
      const int ntot = nmb*nkj*n;
      DvceArray1D<int> mk("scf_mk", 2*ntot);
      auto L_ = vgd_shl[p];
      auto st_ = T.st[p];
      auto of_ = T.of[p];
      par_for("scf_mark", DevExeSpace(), 0, nc - 1, KOKKOS_LAMBDA(const int c) {
        int d, m, k, j;
        ScShCode(L_(c), n, nkj, nj, wb, wb, d, m, k, j);
        for (int e = st_(c); e < st_(c+1); ++e) {
          const int o = of_(e) >> 1, kk = k + o/2048 - 1024, jj = j + o % 2048 - 1024;
          int kn, jn;
          const int ow = owner(m, kk, jj, kn, jn), wf = wl_(m,kk,jj);
          if (ow < 0) {continue;}
          for (int t = 0; t < ((wf != 0 && wint) ? 3 : 1); ++t) {
            const int dq = (wf == 0) ? d : (wint ? m3_(m,kk,jj,d,t) : mp_(m,kk,jj,d));
            mk((of_(e) & 1)*ntot + ((ow*nx3 + kn - wb)*nx2 + jn - wb)*n + dq) = 1;
          }
        }
      });
      auto mh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), mk);
      for (int t = 0; t < 2; ++t) {
        std::vector<int> v;
        for (int c = 0; c < ntot; ++c) {if (mh(t*ntot + c)) {v.push_back(c);}}
        T.nd[p][t] = static_cast<int>(v.size());
        Kokkos::realloc(T.dl[p][t], v.size());
        auto vh = Kokkos::create_mirror_view(T.dl[p][t]);
        for (size_t c = 0; c < v.size(); ++c) {vh(c) = v[c];}
        Kokkos::deep_copy(T.dl[p][t], vh);
      }
      if (global_variable::my_rank == 0) {
        std::cout << "SCF_TABLE pass " << p << ": readers " << nc << ", donors "
                  << static_cast<double>(ne)/nc << " per reader, "
                  << (ne*28.0 + nc*4.0)/1048576.0 << " MiB; donor cells " << T.nd[p][0]
                  << " + turned " << T.nd[p][1] << std::endl;
      }
    }
    Kokkos::deep_copy(T.ar, arh);
    Kokkos::realloc(T.q, 6, nmb, n, nx3, nx2);
    if (global_variable::my_rank == 0) {
      std::cout << "SCF_TABLE order " << T.order << ", ratio - 1 " << T.lam - 1.0
                << " (spread " << sprd << "), cover before scaling " << worst
                << ", wide searches " << nwide << ", work arrays "
                << 7.0*nmb*n*nkj*8.0/1048576.0 << " MiB, built once in "
                << tbuild.seconds() << " s (inside the first sweep)" << std::endl;
    }
  }
  const int p = inw ? 0 : 1;
  auto q_ = T.q;
  auto ox_ = ScOvX();
  const bool o2 = (T.order == 2);
  // the donors' intensities and limited slopes (one launch per t)
  for (int t = 0; t < 2; ++t) {
    if (T.nd[p][t] == 0) {continue;}
    auto D_ = T.dl[p][t];
    const int s = (t == 0) ? iu : i, q0 = 3*t;
    Kokkos::parallel_for("scf_slope", Kokkos::RangePolicy<>(vgd_cur, 0, T.nd[p][t]),
    KOKKOS_LAMBDA(const int c) {
      int d, m, k, j;
      ScShCode(D_(c), n, nkj, nj, wb, wb, d, m, k, j);
      const Real u = vi_(m,d,k,j,s);
      Real sj = 0.0, sk = 0.0;
      if (o2) {
        const int br = mr_.c(m,k,j,d);
        Real v[4];
        bool ok = true;
        for (int f = 0; f < 4; ++f) {
          const int kk = k + ((f == 0) ? -1 : (f == 1)), jj = j + ((f == 2) ? -1 : (f == 3));
          ok = ok && (mr_.c(m,kk,jj,d) == br);
          int kn, jn;
          const int ow = owner(m, kk, jj, kn, jn), wf = wl_(m,kk,jj);
          if (ow == m && kn == kk && jn == jj) {
            v[f] = vi_(m,d,kk,jj,s);
          } else if (ow < 0) {
            v[f] = 0.0;
            ok = false;   // (remote: not in this study)
          } else if (wf != 0 && wint) {
            v[f] = 0.0;
            for (int z = 0; z < 3; ++z) {
              v[f] += w3_(m,kk,jj,d,z)*vi_(ow,m3_(m,kk,jj,d,z),kn,jn,s);
            }
          } else {
            v[f] = vi_(ow,(wf != 0) ? mp_(m,kk,jj,d) : d,kn,jn,s);
          }
        }
        if (ok) {
          sk = 0.5*(v[1] - v[0]);
          sj = 0.5*(v[3] - v[2]);
          const Real hi = fmax(u, fmax(fmax(v[0], v[1]), fmax(v[2], v[3]))) - u;
          const Real lo = u - fmin(u, fmin(fmin(v[0], v[1]), fmin(v[2], v[3])));
          // (2^-50 below the bound: no round-off below zero)
          const Real h = 0.5*(fabs(sj) + fabs(sk)), b = fmin(hi, lo)*(1.0 - 8.9e-16);
          if (h > b) {
            const Real l = b/h;
            sj *= l;
            sk *= l;
          }
        }
      }
      q_(q0,m,d,k-wb,j-wb) = u;
      q_(q0+1,m,d,k-wb,j-wb) = sj;
      q_(q0+2,m,d,k-wb,j-wb) = sk;
    });
  }
  auto L_ = vgd_shl[p];
  auto st_ = T.st[p];
  auto of_ = T.of[p];
  auto wt_ = T.w[p];
  Kokkos::parallel_for("scf_gather", Kokkos::RangePolicy<>(vgd_cur, 0, vgd_shn[p]),
  KOKKOS_LAMBDA(const int c) {
    int d, m, k, j;
    ScShCode(L_(c), n, nkj, nj, wb, wb, d, m, k, j);
    Real x = 0.0;
    for (int e = st_(c); e < st_(c+1); ++e) {
      const int o = of_(e) >> 1, q0 = 3*(of_(e) & 1);
      const int kk = k + o/2048 - 1024, jj = j + o % 2048 - 1024;
      const Real w0 = wt_(e,0), w1 = wt_(e,1), w2 = wt_(e,2);
      if (kk >= wb && kk < wb + nx3 && jj >= wb && jj < wb + nx2) {
        x += w0*q_(q0,m,d,kk-wb,jj-wb);
        if (o2) {x += w1*q_(q0+1,m,d,kk-wb,jj-wb) + w2*q_(q0+2,m,d,kk-wb,jj-wb);}
        continue;
      }
      int kn, jn;
      const int ow = owner(m, kk, jj, kn, jn), wf = wl_(m,kk,jj);
      if (ow < 0) {continue;}
      for (int z = 0; z < ((wf != 0 && wint) ? 3 : 1); ++z) {
        const int dq = (wf == 0) ? d : (wint ? m3_(m,kk,jj,d,z) : mp_(m,kk,jj,d));
        const Real wz = (wf != 0 && wint) ? w3_(m,kk,jj,d,z) : 1.0;
        Real y = w0*q_(q0,ow,dq,kn-wb,jn-wb);
        if (o2) {y += w1*q_(q0+1,ow,dq,kn-wb,jn-wb) + w2*q_(q0+2,ow,dq,kn-wb,jn-wb);}
        x += wz*y;
      }
    }
    ox_(m,d,k-wb,j-wb) = fmax(x, 0.0);   // (a sum of terms >= 0 up to the last bit)
  });
  if (!T.check) {return;}
  // the light of the donors read only by this block's cells: given = received, with the
  // code's radii, per direction; min of the unguarded sums
  DvceArray2D<Real> B("scf_b", 2, n);
  DvceArray1D<Real> cv("scf_cv", 2*nmb*nkj*n);
  auto ar_ = T.ar;
  const Real l2 = T.lam*T.lam, rc2 = p ? l2 : 1.0, ru2 = p ? 1.0 : l2;
  auto x1v = pmy_pack->pcoord->x1v;
  const int nt = nmb*nkj*n, nc = vgd_shn[p];
  auto visit = KOKKOS_LAMBDA(const int c, const bool second) {
    int d, m, k, j;
    ScShCode(L_(c), n, nkj, nj, wb, wb, d, m, k, j);
    for (int e = st_(c); e < st_(c+1); ++e) {
      const int o = of_(e) >> 1, t = of_(e) & 1;
      const int kk = k + o/2048 - 1024, jj = j + o % 2048 - 1024;
      if (kk < wb || kk >= wb + nx3 || jj < wb || jj >= wb + nx2) {continue;}
      const int u = t*nt + ((m*nx3 + kk - wb)*nx2 + jj - wb)*n + d;
      if (!second) {
        Kokkos::atomic_add(&cv(u), wt_(e,0)*ar_(0,L_(c))*rc2);
      } else if (t == 0 && fabs(cv(u)/(ar_(0,u)*ru2) - 1.0) < 1.0e-9) {
        const Real r = x1v(m,i);
        Kokkos::atomic_add(&B(1,d), r*r*ar_(0,L_(c))*(wt_(e,0)*q_(0,m,d,kk-wb,jj-wb)
          + wt_(e,1)*q_(1,m,d,kk-wb,jj-wb) + wt_(e,2)*q_(2,m,d,kk-wb,jj-wb)));
      }
    }
  };
  par_for("scf_ck1", vgd_cur, 0, nc - 1, KOKKOS_LAMBDA(const int c) {visit(c, false);});
  par_for("scf_ck2", vgd_cur, 0, nc - 1, KOKKOS_LAMBDA(const int c) {visit(c, true);});
  par_for("scf_ck3", vgd_cur, 0, nt - 1, KOKKOS_LAMBDA(const int u) {
    int d, m, k, j;
    ScShCode(u, n, nkj, nj, wb, wb, d, m, k, j);
    if (mr_.c(m,k,j,d) != p || !(ar_(0,u) > 0.0) ||
        !(fabs(cv(u)/(ar_(0,u)*ru2) - 1.0) < 1.0e-9)) {return;}
    const Real r = x1v(m,iu);
    Kokkos::atomic_add(&B(0,d), r*r*ar_(0,u)*q_(0,m,d,k-wb,j-wb));
  });
  auto Bh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), B);
  Real mn = 0.0;
  Kokkos::parallel_reduce("scf_min", Kokkos::RangePolicy<>(vgd_cur, 0, nc),
  KOKKOS_LAMBDA(const int c, Real &v) {
    int d, m, k, j;
    ScShCode(L_(c), n, nkj, nj, wb, wb, d, m, k, j);
    v = fmin(v, ox_(m,d,k-wb,j-wb));
  }, Kokkos::Min<Real>(mn));
  static double wst[2] = {0.0, 0.0};
  static int64_t cnt[2] = {0, 0};
  double e = 0.0;
  int nl = 0;
  for (int d = 0; d < n; ++d) {
    if (Bh(0,d) > 0.0) {e = fmax(e, fabs(Bh(1,d)/Bh(0,d) - 1.0)); ++nl;}
  }
  cnt[p] += nl;
  if (e > wst[p]) {
    wst[p] = e;
    std::cout << "SCF_CHECK pass " << p << " shell " << i - indcs.is << ": light balance, "
              << "worst direction " << e << " (" << cnt[p] << " (shell, direction) so far)"
              << " min I " << mn << std::endl;
  }
}

}  // namespace radvet
