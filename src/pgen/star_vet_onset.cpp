//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file star_vet_onset.cpp
//! \brief star_vet (piece): when the gas's own convection has grown from the seed to the
//! initial column's convective flux, from the linear equations of that column.

#include <algorithm>
#include <cmath>
#include <complex>
#include <iostream>
#include <map>
#include <utility>
#include <vector>

#include "pgen/star_vet.hpp"

namespace star {

namespace {

struct M4 {   // a 4 x 4 block
  Real a[4][4] = {};
};

//! inv = b^-1 (Gauss-Jordan, partial pivots)
void Invert(M4 b, M4 &inv) {
  inv = M4();
  for (int i=0; i<4; ++i) inv.a[i][i] = 1.0;
  for (int k=0; k<4; ++k) {
    int p = k;
    for (int i=k+1; i<4; ++i) if (fabs(b.a[i][k]) > fabs(b.a[p][k])) p = i;
    std::swap(b.a[k], b.a[p]);
    std::swap(inv.a[k], inv.a[p]);
    const Real d = 1.0/b.a[k][k];
    for (int j=0; j<4; ++j) {
      b.a[k][j] *= d;
      inv.a[k][j] *= d;
    }
    for (int i=0; i<4; ++i) {
      const Real f = b.a[i][k];
      if (i == k || f == 0.0) continue;
      for (int j=0; j<4; ++j) {
        b.a[i][j] -= f*b.a[k][j];
        inv.a[i][j] -= f*inv.a[k][j];
      }
    }
  }
}

//! y += s a x
inline void AddMul(const M4 &a, const Real *x, const Real s, Real *y) {
  for (int i=0; i<4; ++i) {
    y[i] += s*(a.a[i][0]*x[0] + a.a[i][1]*x[1] + a.a[i][2]*x[2] + a.a[i][3]*x[3]);
  }
}

//! one side wavelength l: y' = M y with y = (d rho/rho, d T/T, u_h, v) per cell, u_h the
//! side velocity's amplitude (u = u_h r grad Y_lm), v the radial velocity at the cell's
//! upper face; M is block tridiagonal (lo, di, up)
struct Mode {
  Real wt;                      // its share of the seed's mean square
  std::vector<M4> lo, di, up;
  std::vector<M4> bi, cp;       // (1 - g dt M factored: the inverse pivots, bi up)
  std::vector<Real> y;
};

//! the column below r_int: r, rho, T, g, d(rho T s) = ut dT - tpt drho/rho, dP = pr
//! drho/rho + tpt dT/T, the gas's internal energy eg, volumes, face areas, F_r of a face,
//! ds = rho T dS/dr between cells i and i + 1 (< 0: unstable)
struct LinCol {
  int n = 0;
  std::vector<Real> r, d, t, g, ut, tpt, pr, eg, vol, af, fr, ds;
};

void Stratify(LinCol &c) {   // (ds)
  c.ds.clear();
  for (int i=0; i<c.n-1; ++i) {
    c.ds.push_back((0.5*(c.ut[i] + c.ut[i+1])*(c.t[i+1] - c.t[i]) -
                    0.5*(c.tpt[i]/c.d[i] + c.tpt[i+1]/c.d[i+1])*(c.d[i+1] - c.d[i]))/
                   (c.r[i+1] - c.r[i]));
  }
}

LinCol LinColumn(MeshBlockPack *pmbp, const StarColumn &col) {
  const StarN2Col &c2 = star_n2_;
  const auto &eos = col.eos;
  const Real ar = pmbp->pradvet->arad;
  LinCol c;
  const int ia = c2.is, n = c2.iex - c2.is + 1;
  c.n = n;
  for (auto *a : {&c.r, &c.d, &c.t, &c.g, &c.ut, &c.tpt, &c.pr, &c.eg, &c.vol}) {
    a->resize(n);
  }
  c.af.resize(n+1);
  c.fr.resize(n+1);
  for (int i=0; i<n; ++i) {
    const int q = ia + i;
    c.r[i] = c2.r[q]; c.d[i] = c2.dd[q]; c.t[i] = c2.tt[q]; c.g[i] = c2.gg[q];
    Real pg, crg, ctg, cvg;
    eos.ThermoAt(c.d[i], c.t[i], c.eg[i], pg, crg, ctg, cvg);
    const Real at4 = ar*SQR(SQR(c.t[i]));
    c.ut[i] = c.d[i]*cvg + 4.0*at4/c.t[i];
    c.tpt[i] = pg*ctg + 4.0*at4/3.0;
    c.pr[i] = pg*crg;
    const Real a = col.gx1f[q], b = col.gx1f[q+1];
    c.vol[i] = (b*b*b - a*a*a)/3.0;
  }
  for (int i=0; i<=n; ++i) {
    const Real a = col.gx1f[ia+i];
    int m; Real w;
    StarProfIdx(a, star_rlo_, star_dr_, star_nf_, m, w);
    c.af[i] = SQR(a);
    c.fr[i] = fabs(StarFluxInterp(col.hF[m], col.hF[m+1], w));
  }
  Stratify(c);
  return c;
}

//! the column with every two cells made one (from cell p on)
LinCol Halved(const LinCol &c, const int p) {
  LinCol h;
  h.n = (c.n - p)/2;
  for (int i=0; i<h.n; ++i) {
    const int a = p + 2*i, b = a + 1;
    const Real v = c.vol[a] + c.vol[b], w = c.vol[a]/v;
    for (auto q : {&LinCol::r, &LinCol::d, &LinCol::t, &LinCol::g, &LinCol::ut,
                   &LinCol::tpt, &LinCol::pr, &LinCol::eg}) {
      (h.*q).push_back(w*(c.*q)[a] + (1.0 - w)*(c.*q)[b]);
    }
    h.vol.push_back(v);
  }
  for (int i=0; i<=h.n; ++i) {
    h.af.push_back(c.af[p+2*i]);
    h.fr.push_back(c.fr[p+2*i]);
  }
  Stratify(h);
  return h;
}

//! the matrix M of the side wave k^2 = ll on the unit sphere
void ModeMatrix(const LinCol &c, const Real ll, Mode &o) {
  const int n = c.n;
  const auto &r = c.r, &d = c.d, &t = c.t, &g = c.g, &ut = c.ut, &tpt = c.tpt, &pr = c.pr,
             &vol = c.vol, &af = c.af, &fr = c.fr;
  o.lo.assign(n, M4()); o.di = o.lo; o.up = o.lo; o.bi = o.lo; o.cp = o.lo;
  o.y.assign(4*n, 0.0);
  for (int i=0; i<n; ++i) {
    M4 &lo = o.lo[i], &di = o.di[i], &up = o.up[i];
    // d(drho/rho)/dt
    if (i < n-1) di.a[0][3] -= af[i+1]*0.5*(d[i] + d[i+1])/(vol[i]*d[i]);
    if (i > 0) lo.a[0][3] += af[i]*0.5*(d[i-1] + d[i])/(vol[i]*d[i]);
    di.a[0][2] += ll/r[i];
    // u_h
    di.a[2][0] -= pr[i]/(d[i]*r[i]);
    di.a[2][1] -= tpt[i]/(d[i]*r[i]);
    // v at the upper face (the top one stays 0)
    if (i < n-1) {
      const Real df = 0.5*(d[i] + d[i+1]), dr = r[i+1] - r[i], gf = 0.5*(g[i] + g[i+1]);
      di.a[3][0] += (pr[i]/dr - 0.5*gf*d[i])/df;
      up.a[3][0] -= (pr[i+1]/dr + 0.5*gf*d[i+1])/df;
      di.a[3][1] += tpt[i]/(dr*df);
      up.a[3][1] -= tpt[i+1]/(dr*df);
    }
    // rho T ds/dt = -v rho T dS/dr - div dF, then dT/T
    Real kc = 0.0;
    int nk = 0;
    const Real ci = 1.0/(ut[i]*t[i]);
    for (int s=0; s<2; ++s) {   // the lower and the upper face
      const int f = i - 1 + s;   // (between cells f and f + 1)
      if (f < 0 || f > n-2) continue;
      const Real dr = r[f+1] - r[f], sg = (s == 0) ? 1.0 : -1.0;
      const Real dtr = (t[f+1] - t[f])/dr, k = fr[f+1]/std::max(fabs(dtr), 1.0e-300);
      ((s == 0) ? lo : di).a[1][3] -= 0.5*c.ds[f]*ci;
      kc += k;
      ++nk;
      const Real w = sg*af[f+1]/vol[i]*ci, tf = 0.5*(t[f] + t[f+1]),
                 df = 0.5*(d[f] + d[f+1]);
      M4 &ba = (s == 0) ? lo : di, &bb = (s == 0) ? di : up;   // cells f, f + 1
      ba.a[1][1] += w*(k/dr + 1.5*fr[f+1]/tf)*t[f];
      bb.a[1][1] += w*(-k/dr + 1.5*fr[f+1]/tf)*t[f+1];
      ba.a[1][0] -= w*0.5*fr[f+1]/df*d[f];
      bb.a[1][0] -= w*0.5*fr[f+1]/df*d[f+1];
    }
    if (i == n-1) di.a[1][1] -= af[n]/vol[i]*4.0*fr[n]*ci;
    di.a[1][1] -= kc/nk*ll/SQR(r[i])*t[i]*ci;
    const Real a = tpt[i]*ci;
    for (int j=0; j<4; ++j) {
      lo.a[1][j] += a*lo.a[0][j];
      di.a[1][j] += a*di.a[0][j];
    }
  }
}

//! the block factors of a - b M
void Factor(Mode &o, const Real a, const Real h) {
  const int n = static_cast<int>(o.di.size());
  for (int i=0; i<n; ++i) {
    M4 b, u;
    for (int j=0; j<4; ++j) {
      for (int k=0; k<4; ++k) b.a[j][k] = a*(j == k) - h*o.di[i].a[j][k];
    }
    if (i > 0) {   // - lo C' (lo and up enter with -h each)
      for (int j=0; j<4; ++j) {
        for (int k=0; k<4; ++k) {
          for (int m=0; m<4; ++m) {
            b.a[j][k] += h*o.lo[i].a[j][m]*o.cp[i-1].a[m][k];
          }
        }
      }
    }
    Invert(b, o.bi[i]);
    for (int j=0; j<4; ++j) {
      for (int k=0; k<4; ++k) {
        for (int m=0; m<4; ++m) {
          u.a[j][k] -= h*o.bi[i].a[j][m]*o.up[i].a[m][k];
        }
      }
    }
    o.cp[i] = u;
  }
}

//! x = (a - h M)^-1 x (Factor)
void Solve(const Mode &o, const Real h, std::vector<Real> &x) {
  const int n = static_cast<int>(o.di.size());
  for (int i=0; i<n; ++i) {
    Real b[4];
    for (int j=0; j<4; ++j) b[j] = x[4*i+j];
    if (i > 0) AddMul(o.lo[i], &x[4*(i-1)], h, b);
    for (int j=0; j<4; ++j) x[4*i+j] = 0.0;
    AddMul(o.bi[i], b, 1.0, &x[4*i]);
  }
  for (int i=n-2; i>=0; --i) AddMul(o.cp[i], &x[4*(i+1)], -1.0, &x[4*i]);
}

//! the number of eigenvalues of M in the disc about the real axis from s0 to s1: the
//! turns of det(z - M), the product of the block pivots, along its upper half (M is real:
//! the lower one is the mirror image), pivot by pivot: many eigenvalues close to the disc
//! turn the product fast, each pivot little.  Holds for any matrix, symmetric or not.
//! (Growing oscillations faster than the disc's radius lie outside it: they are not
//! overturning, and are not counted.)
int Count(const Mode &o, const Real s0, const Real s1) {
  using Z = std::complex<Real>;
  const int n = static_cast<int>(o.di.size());
  auto det = [&](const Real th) {   // the direction of every pivot's determinant
    const Z z(0.5*(s0 + s1) + 0.5*(s1 - s0)*cos(th), 0.5*(s1 - s0)*sin(th));
    std::vector<Z> d(n);
    Z x[4][4];                      // x = (pivot of the block below)^-1 up
    for (int i=0; i<n; ++i) {
      Z b[4][8], u(1.0);
      for (int j=0; j<4; ++j) {
        for (int k=0; k<4; ++k) {
          b[j][k] = ((j == k) ? z : Z(0.0)) - o.di[i].a[j][k];
          for (int m=0; i > 0 && m<4; ++m) b[j][k] -= o.lo[i].a[j][m]*x[m][k];
          b[j][4+k] = o.up[i].a[j][k];
        }
      }
      for (int k=0; k<4; ++k) {
        int p = k;
        for (int j=k+1; j<4; ++j) if (std::abs(b[j][k]) > std::abs(b[p][k])) p = j;
        if (p != k) {
          std::swap(b[k], b[p]);
          u = -u;
        }
        u *= b[k][k]/std::abs(b[k][k]);
        for (int j=0; j<4; ++j) {
          if (j == k) continue;
          const Z f = b[j][k]/b[k][k];
          for (int m=k; m<8; ++m) b[j][m] -= f*b[k][m];
        }
      }
      for (int j=0; j<4; ++j) {
        for (int k=0; k<4; ++k) x[j][k] = b[j][4+k]/b[j][j];
      }
      d[i] = u;
    }
    return d;
  };
  // (steps halved until no pivot turns by more than half a radian over a half)
  std::vector<std::pair<Real, std::vector<Z>>> st;
  for (int q=32; q>0; --q) st.emplace_back(M_PI*q/32.0, det(M_PI*q/32.0));
  Real ta = 0.0, turn = 0.0;
  std::vector<Z> ua = det(0.0);
  while (!st.empty()) {
    const Real tb = st.back().first, tm = 0.5*(ta + tb);
    const std::vector<Z> &ub = st.back().second, um = det(tm);
    Real t = 0.0, big = 0.0;
    for (int i=0; i<n; ++i) {
      const Real d1 = std::arg(um[i]/ua[i]), d2 = std::arg(ub[i]/um[i]);
      t += d1 + d2;
      big = std::max(big, std::max(fabs(d1), fabs(d2)));
    }
    if (big > 0.5 && tb - ta > 1.0e-9) {
      st.emplace_back(tm, um);
      continue;
    }
    turn += t;
    ta = tb;
    ua = ub;
    st.pop_back();
  }
  return static_cast<int>(std::lround(turn/M_PI));
}

//! the growth rate of the side wave k^2 = ll that grows fastest, its shape in o.y (0 =
//! none grows): inverse iteration of (s - M)^-1, s from above downwards (buoyancy grows
//! at sigma_max at most) after the rate found so far.  s can pass the fastest wave and
//! end on a slower one: Count tells, and s is then lowered only while no eigenvalue lies
//! above it.  more: the eigenvalues above the rate returned (0 = proven the fastest)
Real Grow(const LinCol &c, const Real ll, const Real smax, Mode &o, int &more) {
  const int n = c.n;
  const Real none = 1.0e-6*smax, top = 10.0*smax;   // (slower than none: does not grow)
  ModeMatrix(c, ll, o);
  std::vector<Real> z(4*n), sc(4*n);
  for (int i=0; i<n; ++i) {
    const Real cs = sqrt((c.pr[i] + c.tpt[i])/c.d[i]);
    sc[4*i] = sc[4*i+1] = 1.0;
    sc[4*i+2] = sc[4*i+3] = 1.0/cs;
  }
  auto search = [&](Real s, const bool lower) {
    for (int i=0; i<n; ++i) {
      o.y[4*i] = o.y[4*i+2] = o.y[4*i+3] = 0.0;
      o.y[4*i+1] = 1.0;
    }
    Factor(o, s, 1.0);
    Real sg = 0.0;
    for (int q=1; q<=4000; ++q) {
      z = o.y;
      Solve(o, 1.0, z);
      Real yz = 0.0, yy = 0.0, zz = 0.0;
      for (int i=0; i<4*n; ++i) {
        yz += o.y[i]*z[i]*SQR(sc[i]);
        yy += SQR(o.y[i]*sc[i]);
        zz += SQR(z[i]*sc[i]);
      }
      const Real sn = s - yy/yz, a = 1.0/sqrt(zz);
      for (int i=0; i<4*n; ++i) o.y[i] = a*z[i];
      const bool still = fabs(sn - sg) < 1.0e-8*fabs(sn);
      sg = sn;
      if (still && q > 10) break;
      if (lower && q % 40 == 0) {   // (halved at most)
        if (s < none) break;
        if (1.1*sg < s) {
          s = std::max(1.1*sg, 0.5*s);
          Factor(o, s, 1.0);
        }
      }
    }
    if (sg < none) sg = 0.0;
    more = Count(o, std::max(1.01*sg, none), top);
    return sg;
  };
  Real sg = search(3.0*smax, true);
  if (more != 0) {
    Real a = none, b = 3.0*smax;
    while (b > 1.1*a) {
      const Real m = sqrt(a*b);
      ((Count(o, m, top) == 0) ? b : a) = m;
    }
    sg = search(b, false);
  }
  return sg;
}

//! the side waves of the seed that the mesh holds: (k^2 = l(l+1), share of the seed's
//! mean square).  Cubed sphere: the seed's own l, every m alike.  A periodic wedge holds
//! only its own waves k = 2 pi (a/L_2, b/L_3), up to 8 cells long: a random field of
//! wavenumber l gives each the window's sinc^2 (k - q) per direction, q of any direction.
//! star_seed_band = old lays down waves of the wedge: k2, k3 in [kmin, kmax] alike.
std::vector<std::pair<Real, Real>> SideWaves(ParameterInput *pin, Mesh *pm,
                                             const StarSeed &sd,
                                             const StarSeedBand &bd) {
  std::vector<std::pair<Real, Real>> w;
  const auto &ms = pm->mesh_size;
  const bool cs = pm->use_cubed_sphere;
  Real sl = 0.0;
  for (int l=bd.lmin; l<=bd.lmax; ++l) sl += 2.0*l + 1.0;
  if (cs && sd.n2) {
    for (int l=bd.lmin; l<=bd.lmax; ++l) w.emplace_back(l*(l + 1.0), (2.0*l + 1.0)/sl);
    return w;
  }
  const Real l2 = cs ? 0.5*M_PI : ms.x2max - ms.x2min;
  const Real l3 = cs ? 0.5*M_PI : (ms.x3max - ms.x3min)*sin(0.5*(ms.x2min + ms.x2max));
  std::map<int, std::pair<Real, Real>> g;   // (waves of one length, to 1 %, together)
  auto add = [&](const int a, const int b, const Real p) {
    const Real k2 = SQR(2.0*M_PI*a/l2) + SQR(2.0*M_PI*b/l3);
    if (!(k2 > 0.0)) return;   // (the shell's mean does not turn over)
    auto &e = g[static_cast<int>(std::lround(50.0*log(k2)))];
    e.first += p*k2;
    e.second += p;
  };
  if (!sd.n2) {
    const int k0 = pin->GetOrAddInteger("problem","star_seed_kmin",1);
    const int k1 = pin->GetOrAddInteger("problem","star_seed_kmax",2);
    for (int a=k0; a<=k1; ++a) {
      for (int b=k0; b<=k1; ++b) add(a, b, 1.0/SQR(k1 - k0 + 1.0));
    }
  } else {
    auto sinc2 = [](const Real x) {return (x == 0.0) ? 1.0 : SQR(sin(x)/x);};
    const int na = std::max(1, pm->mesh_indcs.nx2/8), nb = std::max(1,
              pm->mesh_indcs.nx3/8), nph = 256;
    for (int a=-na; a<=na; ++a) {
      for (int b=-nb; b<=nb; ++b) {
        Real p = 0.0;
        for (int l=bd.lmin; l<=bd.lmax; ++l) {
          for (int f=0; f<nph; ++f) {
            const Real h = 2.0*M_PI*(f + 0.5)/nph, q = l + 0.5;
            p += (2.0*l + 1.0)*sinc2(0.5*q*cos(h)*l2 - M_PI*a)*
                 sinc2(0.5*q*sin(h)*l3 - M_PI*b);
          }
        }
        add(a, b, p/(sl*nph));
      }
    }
  }
  for (auto &e : g) {
    if (e.second.second > 0.0) {
      w.emplace_back(e.second.first/e.second.second, e.second.second);
    }
  }
  return w;
}

}  // namespace

//----------------------------------------------------------------------------------------
//! \fn std::vector<StarSeedBand> StarSeedLayers
//! \brief the layers and the side waves of the star_seed_band = n2 seed.  Every separate
//! unstable layer of the initial column has a seed of its own, laid down with the waves
//! that grow fastest in it: the linear equations of the whole column, the diffusion of
//! light included, with the other unstable layers held neutral (N^2 alone would name side
//! waves that light evens out before they rise).  Side waves l = 1 .. l_grid, 1/8 octave
//! apart, l_grid = 2 pi/(ppw dang): ppw cells a wave, dang the smallest angle between
//! neighbouring cell centres.  Seeded cells: those about the peak of the fastest wave's
//! heat flux in which it goes outwards; rlo, rhi: the centres of the cells just outside
//! (the sin envelope vanishes there).  l range: the waves that grow at 3/4 of the layer's
//! fastest rate or more.  Every rank computes the same.  Empty: nothing grows.
std::vector<StarSeedBand> StarSeedLayers(Mesh *pm, const StarColumn &col,
                                         const Real ppw) {
  MeshBlockPack *pmbp = pm->pmb_pack;
  const bool hcs = pm->use_cubed_sphere, root = (global_variable::my_rank == 0);
  StarN2Compute(pmbp, col.eos, pmbp->pradvet->arad);
  const StarN2Col &c2 = star_n2_;
  Real dang = 1.0e30;
  if (hcs) {
    const int nn = pm->mesh_indcs.nx2;
    const Real dxi = 0.5*M_PI/nn;
    auto uv = [&](const int a, const int b, Real *u) {
      const Real x = tan(-0.25*M_PI + (a + 0.5)*dxi), y = tan(-0.25*M_PI + (b + 0.5)*dxi);
      const Real n = sqrt(1.0 + x*x + y*y);
      u[0] = 1.0/n; u[1] = x/n; u[2] = y/n;
    };
    for (int a = 0; a < nn; ++a) {
      for (int b = 0; b + 1 < nn; ++b) {
        Real u[3], v[3], w[3];
        uv(a, b, u);
        uv(a, b + 1, v);
        uv(b, a, w);
        const Real c1 = u[0]*v[0] + u[1]*v[1] + u[2]*v[2];
        dang = std::min(dang, acos(fmin(c1, 1.0)));
        uv(b + 1, a, v);
        const Real c2 = w[0]*v[0] + w[1]*v[1] + w[2]*v[2];
        dang = std::min(dang, acos(fmin(c2, 1.0)));
      }
    }
  } else {
    const int n2 = pm->mesh_indcs.nx2;
    const Real dth = (pm->mesh_size.x2max - pm->mesh_size.x2min)/n2;
    const Real dph = (pm->mesh_size.x3max - pm->mesh_size.x3min)/pm->mesh_indcs.nx3;
    dang = dth;
    for (int j = 0; j < n2; ++j) {
      const Real th = pm->mesh_size.x2min + (j + 0.5)*dth;
      dang = std::min(dang, sin(th)*dph);
    }
  }
  const Real l8 = 2.0*M_PI/(ppw*dang);
  std::vector<StarSeedBand> lay;
  const LinCol c0 = LinColumn(pmbp, col);
  const int n = c0.n;
  if (root) {
    std::cout << "star_vet: star_seed_band = n2: the unstable layers of the column, each "
              << "with its own fastest wave (light diffusion included; the mesh holds l "
              << l8 << ", " << ppw << " cells a wave; largest sigma of N^2 " << c2.smax
              << " /s at r " << c2.r[c2.ipk] << "):" << std::endl;
  }
  for (int a=0, e=0; c2.smax > 0.0 && a < n-1; a = e + 1) {
    e = a;
    if (!(c0.ds[a] < 0.0)) continue;
    while (e < n-1 && c0.ds[e] < 0.0) ++e;   // (unstable between cells a .. e)
    LinCol c = c0;
    for (int f=0; f<n-1; ++f) if (f < a || f >= e) c.ds[f] = std::max(c.ds[f], 0.0);
    Mode o, b;
    Real gb = 0.0;
    int lb = 0, bad = 0;
    std::vector<std::pair<int, Real>> w;
    for (int q=0, lo=0; ; ++q) {
      const int l = static_cast<int>(std::lround(pow(2.0, 0.125*q)));
      if (l > l8 && l > 1) break;
      if (l == lo) continue;
      lo = l;
      int more = 0;
      const Real g = Grow(c, l*(l + 1.0), c2.smax, o, more);
      if (more != 0 && bad == 0) bad = l;
      w.emplace_back(l, g);
      if (g > gb) {
        gb = g;
        lb = l;
        std::swap(b, o);
      }
    }
    if (root) {
      std::cout << "star_vet:   unstable r " << c.r[a] << " .. " << c.r[e] << " (T "
                << c.t[a]*col.star_tk << " .. " << c.t[e]*col.star_tk << " K, " << e - a
                << " faces): ";
      if (!(gb > 0.0)) std::cout << "no wave grows" << std::endl;
    }
    if (gb > 0.0) {
      std::vector<Real> f(n);
      for (int i=0; i<n; ++i) {
        const Real v = 0.5*(b.y[4*i+3] + (i > 0 ? b.y[4*i-1] : 0.0));
        f[i] = v*(c.ut[i]*c.t[i]*b.y[4*i+1] - c.tpt[i]*b.y[4*i])*SQR(c.r[i]);
      }
      const int m = static_cast<int>(std::max_element(f.begin(), f.end()) - f.begin());
      int i0 = m, i1 = m;
      while (i0 > 0 && f[i0-1] > 0.0) --i0;
      while (i1 < n-1 && f[i1+1] > 0.0) ++i1;
      StarSeedBand s;
      s.rlo = c2.r[c2.is+i0-1];
      s.rhi = c2.r[c2.is+i1+1];
      s.lmin = s.lmax = lb;
      for (const auto &x : w) {
        if (x.second >= 0.75*gb) {
          s.lmin = std::min(s.lmin, x.first);
          s.lmax = std::max(s.lmax, x.first);
        }
      }
      lay.push_back(s);
      // the same wave with cells twice as wide (the pairs' two ways, the faster one): a
      // layer that the grid does not resolve is named, never dropped
      Real gh = 0.0;
      for (int p=0; root && p<2; ++p) {
        LinCol h = Halved(c0, p);
        for (int f=0; f<h.n-1; ++f) {   // (f: between cells p + 2f .. p + 2f + 3)
          if (p + 2*f + 3 <= a || p + 2*f >= e) h.ds[f] = std::max(h.ds[f], 0.0);
        }
        int more = 0;
        gh = std::max(gh, Grow(h, lb*(lb + 1.0), c2.smax, o, more));
      }
      if (root) {
        std::cout << "l " << lb << ", growth " << gb << " /s, 1/growth "
                  << 1.0/gb/86400.0 << " d (growth with cells twice as wide " << gh
                  << " /s), heat flux largest at r " << c.r[m] << " (T "
                  << c.t[m]*col.star_tk << " K); seeded r " << s.rlo << " .. " << s.rhi
                  << ", " << i1 - i0 + 1 << " cells, l " << s.lmin << " .. " << s.lmax
                  << std::endl << "star_vet:     rates by l:";
        for (const auto &x : w) std::cout << " " << x.first << ":" << x.second;
        std::cout << std::endl;
        if (gh < 0.5*gb || gh > 2.0*gb) {
          std::cout << "### star_vet: the grid does not resolve this layer's growth "
                    << "(more than a factor of 2 between the two cell widths)"
                    << std::endl;
        }
      }
    }
    if (root && bad > 0) {
      std::cout << "### star_vet: this layer's fastest wave is not proven: at l " << bad
                << " others grow faster than the one found" << std::endl;
    }
  }
  if (root && lay.empty()) {
    std::cout << "star_vet: star_seed_band = n2: no wave grows below r_int = "
              << star_rint_ << ": NO SEED" << std::endl;
  }
  return lay;
}

//----------------------------------------------------------------------------------------
//! \fn bool StarOnset
//! \brief the time at which convection that grows from the seed carries the column's
//! F_MLT, and the growth rate of its flux then.
//! The linear equations about the initial column below r_int, for the side waves of the
//! seed (SideWaves): gas and radiation of one temperature (P = p_g + a T^4/3), gravity
//! unperturbed, F_MLT unperturbed, radiative diffusion with the column's own conductivity
//! K = F_r/|dT/dr|: d F_r = F_r (3 dT/T - d rho/rho) - K d(dT)/dr (the opacity's own
//! change is left out), side flux K l(l+1)/r^2 dT.  v = 0 at both ends; at the top
//! dF/F = 4 dT/T.  Start: the seed as laid down, its energy shared between gas and
//! radiation (star_seed_rad: dT/T = seed at once).  March: sdirk2, 20 steps per
//! 1/sigma_max, until the largest r^2 <rho T ds v> of the shells is that of F_MLT.
//! Light diffuses sideways out of a seed of short wavelength before it rises: the motions
//! begin at far less than the buoyancy of the seed as laid down would give.
//! False: no seed, or nothing grows.
bool StarOnset(ParameterInput *pin, Mesh *pm, const StarColumn &col, Real &tsat,
               Real &rate) {
  MeshBlockPack *pmbp = pm->pmb_pack;
  const auto &eos = col.eos;
  const Real ar = pmbp->pradvet->arad;
  StarN2Compute(pmbp, eos, ar);
  const StarN2Col &c2 = star_n2_;
  const StarSeed &sd = StarSeedKeys(pin, pm, col);
  if (!(c2.smax > 0.0) || sd.amp == 0.0) return false;
  const int ia = c2.is, n = c2.iex - c2.is + 1;
  auto hfm = Kokkos::create_mirror_view_and_copy(HostMemSpace(), star_fm_);
  const LinCol lc = LinColumn(pmbp, col);
  const auto &r = lc.r, &t = lc.t, &ut = lc.ut, &tpt = lc.tpt;
  Real fpk = 0.0;
  for (int i=0; i<n; ++i) {
    if (hfm(ia+i) > 0.0) fpk = std::max(fpk, hfm(ia+i)*lc.af[i]);
  }
  if (!(fpk > 0.0)) return false;
  std::vector<std::pair<Real, Real>> wv;   // (the waves of every seeded layer)
  std::vector<StarSeedBand> wl;
  for (const auto &bd : sd.lay) {
    for (const auto &e : SideWaves(pin, pm, sd, bd)) {
      wv.push_back(e);
      wl.push_back(bd);
    }
  }
  const int nl = static_cast<int>(wv.size());
  const Real dt = 0.05/c2.smax, gm = imex_sdirk2::Gamma();
  std::vector<Mode> md(nl);
  for (int q=0; q<nl; ++q) {
    Mode &o = md[q];
    const Real ll = wv[q].first;
    o.wt = 0.5*wv[q].second;   // (the seed's rms: amplitude/sqrt 2)
    ModeMatrix(lc, ll, o);
    for (int i=0; i<n; ++i) {
      if (r[i] > wl[q].rlo && r[i] < wl[q].rhi) {
        o.y[4*i+1] = sd.amp*(sd.rad ? 1.0 : lc.eg[i]/(ut[i]*t[i]))*
                     sin(M_PI*(r[i] - wl[q].rlo)/(wl[q].rhi - wl[q].rlo));
      }
    }
    Factor(o, 1.0, gm*dt);
  }
  // k = (1 - g dt M)^-1 M x
  std::vector<Real> x(4*n), k1(4*n), k2(4*n), flx(n);
  auto slope = [&](const Mode &o, const std::vector<Real> &z, std::vector<Real> &k) {
    std::fill(k.begin(), k.end(), 0.0);
    for (int i=0; i<n; ++i) {
      if (i > 0) AddMul(o.lo[i], &z[4*(i-1)], 1.0, &k[4*i]);
      AddMul(o.di[i], &z[4*i], 1.0, &k[4*i]);
      if (i < n-1) AddMul(o.up[i], &z[4*(i+1)], 1.0, &k[4*i]);
    }
    Solve(o, gm*dt, k);
  };
  Real fo = 0.0, vrms = 0.0, fmn = 0.0;
  const int nmax = static_cast<int>(400.0/(dt*c2.smax));
  for (int s=1; s<=nmax; ++s) {
    std::fill(flx.begin(), flx.end(), 0.0);
    for (auto &o : md) {
      slope(o, o.y, k1);
      for (int i=0; i<4*n; ++i) x[i] = o.y[i] + (1.0 - gm)*dt*k1[i];
      slope(o, x, k2);
      for (int i=0; i<4*n; ++i) o.y[i] += dt*((1.0 - gm)*k1[i] + gm*k2[i]);
      for (int i=0; i<n; ++i) {
        const Real v = 0.5*(o.y[4*i+3] + (i > 0 ? o.y[4*i-1] : 0.0));
        flx[i] += o.wt*v*(ut[i]*t[i]*o.y[4*i+1] - tpt[i]*o.y[4*i])*SQR(r[i]);
      }
    }
    const int m = static_cast<int>(std::max_element(flx.begin(), flx.end()) -
                                   flx.begin());
    const Real f = flx[m];
    if (!std::isfinite(f)) break;
    if (f >= fpk && fo > 0.0) {
      rate = log(f/fo)/dt;
      tsat = s*dt - log(f/fpk)/rate;
      for (auto &o : md) vrms += o.wt*SQR(0.5*(o.y[4*m+3] + (m > 0 ? o.y[4*m-1] : 0.0)));
      if (global_variable::my_rank == 0) {
        Real b = 0.0, lb = 0.0;
        for (int q=0; q<nl; ++q) {
          const Real e = md[q].wt*SQR(md[q].y[4*m+3]);
          if (e > b) {
            b = e;
            lb = sqrt(wv[q].first);
          }
        }
        std::cout << "star_vet: onset of convection from the seed " << sd.amp
                  << (sd.rad ? " (T)" : " (eint)") << ", " << nl << " side waves l "
                  << sqrt(wv.front().first) << ".." << sqrt(wv.back().first)
                  << " (linear equations of the column, light diffusion included): the "
                  << "gas carries the peak F_MLT at t " << tsat
                  << " s, its flux grows at "
                  << rate << " /s = 2 x " << 0.5*rate/c2.smax << " sigma_max, mostly l "
                  << lb << ", v_rms " << sqrt(vrms) << " at r " << r[m] << " ("
                  << s << " steps)" << std::endl;
      }
      return rate > 0.0;
    }
    // (nothing grows: its flux at the end of a tenth of the march under the one before)
    if (s % (nmax/10) == 0) {
      if (!(f > fmn)) break;
      fmn = f;
    }
    fo = f;
  }
  return false;
}

}  // namespace star
