//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_overlap_geo.hpp
//! \brief the overlap tables' geometry on the host: a shell's facets along a direction,
//! their polygons' overlaps, one reader's row (sc_overlap.cpp)

#ifndef RAD_VET_CLOSURE_RAYS_SC_OVERLAP_GEO_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_OVERLAP_GEO_HPP_

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <vector>

#include "athena.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"

namespace radvet {
// (long double: the nearly edge-on cells' areas to round-off)
using Ldb = long double;
// (the corners' positions: long double rounds them differently on each radius, which is
// 4e-12 of a nearly edge-on cell's area)
#if LDBL_MANT_DIG >= 113
using Qdb = long double;
#else
using Qdb = __float128;
#endif
struct Poly {int n = 0; Ldb x[24], y[24];};

inline void Mom(const Poly &p, Ldb &a, Ldb &mx, Ldb &my) {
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
inline Poly Clip(Poly p, const Poly &c) {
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
  std::vector<Qdb> cx, cy;   // (the corners across the ray, unit shell)
  Facets(const int w_, const int n2_, const int n3_, const Ldb th, const Ldb ph,
         const Ldb dt_, const Ldb dp_, const int jg, const int kg)
      : w(w_), n2(n2_), n3(n3_), th0(th + jg*dt_), ph0(ph + kg*dp_), dt(dt_), dp(dp_) {
    // (angles from the mesh's corner and the global index: the same on every layout)
    for (int j = -w; j <= n2 + w; ++j) {
      sf.push_back(std::sin(th + (jg + j)*dt)/(std::cos(0.5*dt)*std::cos(0.5*dp)));
      cf.push_back(std::cos(th + (jg + j)*dt)/std::cos(0.5*dt));
      st.push_back(std::sin(th + (jg + j + 0.5)*dt));
      ct.push_back(std::cos(th + (jg + j + 0.5)*dt));
    }
    for (int k = -w; k <= n3 + w; ++k) {
      sp.push_back(std::sin(ph + (kg + k)*dp)); cp.push_back(std::cos(ph + (kg + k)*dp));
      sc.push_back(std::sin(ph + (kg + k + 0.5)*dp));
      cc.push_back(std::cos(ph + (kg + k + 0.5)*dp));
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
    cx.clear(); cy.clear();
    for (size_t k = 0; k < sp.size(); ++k) {
      for (size_t j = 0; j < sf.size(); ++j) {
        const Qdb f = sf[j], X = f*cp[k], Y = f*sp[k], Z = cf[j];
        cx.push_back(a[0]*X + a[1]*Y + a[2]*Z);
        cy.push_back(b[0]*X + b[1]*Y + b[2]*Z);
      }
    }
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
      const size_t c = (k + (e >= 2))*sf.size() + j + (e == 1 || e == 2);
      p.x[e] = r*cx[c] - ox;
      p.y[e] = r*cy[c] - oy;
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
inline void Over(const Facets &g, const Poly &c, const Ldb r, const int s, const Ldb ox,
                 const Ldb oy, const int wide, std::vector<Hit> &H) {
  thread_local std::vector<int> st, mark;
  thread_local int stamp = 0;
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

// one entry of a reader's row: the donor (band indices; t = 1: the reader's own shell's
// inward, turned light), its share of the reader's area and the two moments
struct OvEnt {int t, k, j; double a, mj, mk;};

// reader (k, j) of grid gc on radius rc, branch p (1 out, 0 in), from the shell ru of
// grid gu (both with the same direction set); returns the cover before the scaling to 1,
// A the facet's area, nwide the searches that had to be widened
inline Ldb Row(const Facets &gc, const Facets &gu, const int k, const int j, const int p,
               const Ldb rc, const Ldb ru, std::vector<OvEnt> &R, Ldb &A, int &nwide) {
  thread_local std::vector<Hit> H, U;
  Ldb ox, oy, ax, ay, sum = 0.0;
  gc.Cen(k, j, rc, ox, oy);
  const Poly f = gc.Tile(k, j, rc, ox, oy);
  Mom(f, A, ax, ay);
  for (int wide = 1; wide <= 25; wide += 8) {
    R.clear();
    sum = 0.0;
    auto add = [&](const Facets &g, const Hit &h, const int tt, const Ldb r) {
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
      R.push_back({tt, h.k, h.j, static_cast<double>(h.a/A),
                   static_cast<double>((ky*X - kx*Y)/(det*kap*A)),
                   static_cast<double>((jx*Y - jy*X)/(det*kap*A))});
      sum += h.a/A;
    };
    Over(gu, f, ru, p, ox, oy, wide, H);
    for (const Hit &h : H) {add(gu, h, 0, ru);}
    if (p == 1 && sum < 1.0 - 1.0e-12) {
      Over(gc, f, rc, 0, ox, oy, wide, U);
      for (Hit h : U) {
        for (const Hit &v : H) {
          const Poly z = Clip(h.p, gu.Tile(v.k, v.j, ru, ox, oy));
          if (z.n < 3) {continue;}
          Ldb b, bx, by;
          Mom(z, b, bx, by);
          h.a -= b; h.x -= bx; h.y -= by;
        }
        if (h.a > 1.0e-14*A) {add(gc, h, 1, rc);}
      }
    }
    if (std::fabs(sum - 1.0) < 1.0e-12) {break;}
    ++nwide;
  }
  for (OvEnt &e : R) {e.a /= sum; e.mj /= sum; e.mk /= sum;}
  return sum;
}
}  // namespace radvet
#endif  // RAD_VET_CLOSURE_RAYS_SC_OVERLAP_GEO_HPP_
