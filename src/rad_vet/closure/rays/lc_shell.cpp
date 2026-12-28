//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file lc_shell.cpp
//! \brief ray_lc: the light of the shell-mean star, told exactly.
//!
//! The rows of a shell see different sets of lines, so on a star that is the same in
//! every column the tallied light is not: a steady force along theta.  That star's light
//! is taken apart: the same lines, one lane, walk the star of the shells' mean opacity
//! and emission (LcWalk, LcBook: the same crossings, the same sums).  With r a tally of
//! it and m the cell's own,
//!   m' = m - b (r - <r>),  b = min(1, J/j),
//! <> the shell's mean over the rows (cells by the volume that the lines fill, faces by
//! area), with what holds for any light of r alone: theta and phi alike, no shear.  A
//! shell's lines fill it exactly, a cell's to some %, and their lengths are scaled to the
//! cell's volume: by that volume, a row with few level lines counted its star's light,
//! which these do not hold, too much (J up to 3 % high in some shells far out).  A face
//! the same, by the normal momentum flux in place of J.  So a round star's rows get one
//! value of every moment and face sum, whatever their lines, and an uneven star's cell
//! keeps the lines' error of its unevenness alone.  In light, not by the ratios to J: r -
//! <r> balances as the lines' own light does (its opacity is the shell's), so the told
//! light still does where b is even. b is the part of the mean star's light that the cell
//! has too: what is not there cannot carry its error (J' > 0, and a shadow gets nothing
//! of its shell's light).  Uniform light stays exact, as without this.
//!
//! Where the lines hold old light the mean star has its own, one lane more in every row
//! of it (LcData::nh): the same step, the same mix of old light.
//!
//! Sums over the slots in a fixed order, the lines' in the leaves' tree (lc_data.hpp):
//! the same bits on any number of ranks.
//!
//!  called from: rays/lc_pass.cpp, rays/lc_source.cpp (LcShellLanes),
//!  rays/lc_stretch.cpp (LcShellStar), rays/lc_tables.cpp (LcOneLane, LcShellSet)
//!  calls into: rays/lc_ranks.cpp (LcSumRanks), rays/lc_shared.cpp, rays/lc_source.cpp

#include <climits>
#include <algorithm>
#include <memory>
#include <string>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "rad_vet/closure/rays/lc_data.hpp"
#include "rad_vet/closure/rays/lc_ranks.hpp"

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn std::shared_ptr<LcData> LcOneLane
//! \brief D's lines and tables with one lane of light, for a light that every lane has
//! alike: its own cells, and tallies that lie slot after slot (kd = 0)

std::shared_ptr<LcData> LcOneLane(const LcData &D) {
  auto P = std::make_shared<LcData>(D);
  LcData &M = *P;
  const int nc = D.nc;
  M.mn.reset();
  M.n3 = 1;
  M.kd = 0;
  M.ow.clear();
  M.gs = DvceArray1D<float>();
  M.eg = DvceArray1D<Real>();
  M.rt = DvceArray1D<LcRate>();
  // (never D's memory: LcNodes)
  M.dp = M.nw = M.rm = M.nww = M.dpw = DvceArray1D<float>();
  M.cs = DvceArray1D<LcCell>("lc_mcs", nc);
  M.gd = DvceArray1D<LcSlope>("lc_mgd", nc);
  M.be = DvceArray1D<LcVec>("lc_mbe", nc);
  M.co = DvceArray1D<LcOne>("lc_mco", nc);
  M.b0 = DvceArray1D<LcCell>("lc_mb0", D.bent.size());
  M.it = INT_MAX;
  M.win = false;
  M.rgc = -1;
  for (size_t q = 0; q < M.us.size(); ++q) {
    M.us[q] = DvceArray1D<Real>("lc_mu", static_cast<size_t>(LC_N)*nc);
    M.bus[q] = DvceArray2D<Real>("lc_mbu", 5, D.nbu);
  }
  return P;
}

//----------------------------------------------------------------------------------------
//! \fn void LcShellSet
//! \brief the shell-mean star's lines: D's own tables, one lane of light and tallies

void LcShellSet(LcData &D) {
  D.mn.reset();
  auto P = LcOneLane(D);
  LcData &M = *P;
  const int nc = D.nc;
  M.ah = D.n3;   // (its lane of the held lag)
  if (D.rt.size() > 0) {M.rt = DvceArray1D<LcRate>("lc_mrt", nc);}
  M.st = DvceArray1D<LcCell>("lc_mst", 2*static_cast<size_t>(D.nl));
  M.sr = DvceArray1D<float>("lc_msr", 4*static_cast<size_t>(D.nl));
  M.se = DvceArray1D<float>("lc_mse", 10*static_cast<size_t>(D.nl));
  M.sl = DvceArray1D<float>("lc_msl", 6*static_cast<size_t>(D.nl));
  if (D.Turns()) {   // (the same exits feed the same ends; no lanes to turn)
    M.eo = DvceArray2D<LcReal>("lc_meo", D.eo.extent(0), 5);
    M.ei = DvceArray2D<LcReal>("lc_mei", D.ei.extent(0), 4);
    M.en = DvceArray2D<LcReal>("lc_men", D.ei.extent(0), 4);
    M.md = DvceArray2D<int>("lc_mmd", D.md.extent(0), 3);
  }
  D.kt = DvceArray2D<Real>("lc_kt", LC_N, nc);
  M.us[0] = DvceArray1D<Real>(D.kt.data(), D.kt.size());
  D.kb = M.bus[0];
  // (LcShellStar: 39)
  D.ks = DvceArray2D<Real>("lc_ks", std::max<int>(LC_F + 2, 39), nc);
  D.kf = DvceArray2D<Real>("lc_kf", 4, D.n1 + 1);
  // the baths' inflow through each end, one value (LcHin)
  const LcCells ce = D.ce;
  auto ar = D.ar;
  auto bis = D.biso;
  for (int e = 0; e < 2; ++e) {
    const int i = e ? D.n1 - 1 : 0;
    Real a = 0.0;
    Kokkos::parallel_reduce("lc_sh_hin", Kokkos::RangePolicy<DevExeSpace>(0, 1),
    KOKKOS_LAMBDA(const int, Real &x) {
      Real y = 0.0, w = 0.0;
      for (int c = ce.sh(i).c0; c < ce.sh(i+1).c0; ++c) {
        const LcArea A = ar(ce.sl(c).r);
        y += bis(1,e ? ce.sh(i).hr + c - ce.sh(i).c0 : c);
        w += e ? A.r1 : A.r0;
      }
      x += y/w;
    }, Kokkos::Sum<Real>(a));
    D.hin[e] = a;
  }
  D.mn = P;
}

//----------------------------------------------------------------------------------------
//! \fn void LcShellLanes
//! \brief a slot's sums over its lanes, for LcShellStar: chi, chi S, v, what the past
//! states' are below them (before LcPack: S at the cells' centres); chi E and chi dS/dE

void LcShellLanes(LcData &D, const bool dop) {
  const int n3 = D.n3;
  auto cs = D.cs;
  auto be = D.be;
  auto t = D.ks;   // (free until LcShellTell)
  auto rt = D.rt;
  auto eg = D.eg;
  const bool td = (rt.size() > 0), wtd = td && D.wall, lc = D.loc;
  const int64_t ne = D.nge;
  auto gs = D.gs;
  Kokkos::parallel_for(
      "lc_sh_lane", Kokkos::RangePolicy<DevExeSpace>(0, D.nc),
      KOKKOS_LAMBDA(const int c) {
        Real x = 0.0, y = 0.0, z = 0.0, f = 0.0, g = 0.0, f1 = 0.0, g1 = 0.0, u = 0.0,
             u1 = 0.0;
        Real e0 = 0.0, e1 = 0.0, d[4] = {};   // (d: the depth's two, or the pasts')
        for (int a = 0; a < n3; ++a) {
          const LcCell q = cs(static_cast<int64_t>(c)*n3 + a);
          const int64_t l0 = ne*(static_cast<int64_t>(c)*n3 + a);
          e0 += q.chi*eg(l0);
          e1 += q.chi*eg(l0+1);
          if (ne > 2) {
            d[0] += q.chi*(eg(l0+2) - log(static_cast<Real>(q.chi)));
            d[1] += q.chi*eg(l0+3);
          }
          x += q.chi;
          y += q.chi*q.s;
          if (dop) {z += be(static_cast<int64_t>(c)*n3 + a).a;}
          if (td) {   // (chi and chi S less their pasts)
            LcRate r = rt(static_cast<int64_t>(c)*n3 + a);
            if (dop) {   // (comoving again: LcWalkRate's way back)
              const LcVec b = be(static_cast<int64_t>(c)*n3 + a);
              for (int e = 0; e < 2; ++e) {
                LcWas &o = e ? r.b : r.a;
                const Real A = LcGamWas(b, o), G = 1.0 - A, h = A/(1.0 + sqrt(G));
                o.c = static_cast<float>((o.c - h)/(1.0 - h));
                o.s = static_cast<float>(o.s*(G*G) + A*(2.0 - A));
              }
              u += r.a.b[0];
              u1 += r.b.b[0];
            }
            const Real s0 = r.a.s, c0 = r.a.c, s1 = r.b.s,
                       c1 = lc ? LcOfLoc(r.b.c) : r.b.c;
            for (int e = 0; e < 2 && wtd; ++e) {   // (chi E, chi dS/dE less their pasts)
              const LcWas &o = e ? r.b : r.a;
              const int64_t l = 2*(static_cast<int64_t>(c)*n3 + a);
              const Real g0 = o.g[0], g1_ = o.g[1], g2 = o.g[2];
              d[2*e] += q.chi*eg(l)*(g0 + g2 - g0*g2);
              d[2*e+1] += q.chi*(g2*eg(l+1) + g1_ - g2*g1_);
            }
            f += q.chi*c0;
            g += q.chi*q.s*(s0 + c0 - s0*c0);
            f1 += q.chi*c1;
            g1 += q.chi*q.s*(s1 + c1 - s1*c1);
          }
        }
        t(0,c) = x;
        t(1,c) = y;
        t(2,c) = z;
        t(6,c) = f;
        t(7,c) = g;
        t(10,c) = f1;
        t(11,c) = g1;
        t(14,c) = u;
        t(15,c) = u1;
        t(18,c) = e0;
        t(19,c) = e1;
        for (int e = 0; e < 4; ++e) {t(22+e,c) = d[e];}
        for (int w = 0; w < 3 && wtd; ++w) {   // (chi ln(rho/chi), chi 4 ln T)
          Real b[2] = {0.0, 0.0};
          for (int a = 0; a < n3; ++a) {
            const int64_t l = static_cast<int64_t>(c)*n3 + a;
            const Real x_ =
                cs(l).chi*
                (1.0 - ((w == 0) ? 0.0f : ((w == 1) ? rt(l).a : rt(l).b).g[2]));
            b[0] += x_*(log(static_cast<Real>(gs(6*l+2*w))) - log(x_));
            b[1] += x_*4.0*log(static_cast<Real>(gs(6*l+2*w+1)));
          }
          for (int e = 0; e < 2; ++e) {t(30+2*w+e,c) = b[e];}
        }
      });
}

//----------------------------------------------------------------------------------------
//! \fn void LcShellStar
//! \brief the shells' mean opacity, source (of the mean emission) and velocity along r;
//! E and dS/dE, weighted as S, so that the mean star's S takes its shape by the
//! cells' own law (what the cells subtract of it is theirs to the last digits in a round
//! star). Its opacity a gram is the shell's mean one (of ln, weighted by chi), its rho
//! its own chi over that.  (By the mean of ln rho a shell part opaque, part clear
//! would have the clear gas's chi and the opaque gas's rho, and VetKirch would take their
//! quotient for kappa(T), though kappa may be one number.)

void LcShellStar(LcData &D, const bool dop) {
  LcData &M = *D.mn;
  M.ic = D.ic;
  M.qr = D.qr;
  M.wv = D.wv;
  M.one = D.one;
  M.rbe = D.rbe;
  M.wall = D.wall;
  M.kap = D.kap;
  const int n3 = D.n3, n1 = D.n1;
  const LcCells ce = D.ce;
  auto cs = D.cs, mc = M.cs;
  auto be = D.be, mb = M.be;
  auto iv = D.iv;
  auto hr = D.hr;
  auto gd = M.gd;
  auto t = D.ks;   // (LcShellLanes')
  auto rt = D.rt, mr = M.rt;
  const bool td = (rt.size() > 0), wtd = td && D.wall;
  if (static_cast<int>(M.eg.size()) != D.nge*D.nc) {
    M.eg = DvceArray1D<Real>("lc_meg", D.nge*static_cast<size_t>(D.nc));
  }
  if (wtd && M.gs.size() != 6*static_cast<size_t>(D.nc)) {
    M.gs = DvceArray1D<float>("lc_mgs", 6*static_cast<size_t>(D.nc));
  }
  auto mg = M.gs;
  auto me = M.eg;
  const int ne = D.nge;
  const LcPlace pl = D.pl;
  Kokkos::parallel_for("lc_sh_mean", Kokkos::RangePolicy<DevExeSpace>(0, n1),
  KOKKOS_LAMBDA(const int i) {
    Real x = 0.0, y = 0.0, z = 0.0, w = 0.0, f = 0.0, g = 0.0, f1 = 0.0, g1 = 0.0;
    Real u = 0.0, u1 = 0.0, e0 = 0.0, e1 = 0.0, d[4] = {};
    const int c0 = ce.sh(i).c0, c1 = ce.sh(i+1).c0;
    for (int c = c0; c < c1; ++c) {
      const Real v = 1.0/iv(c);
      x += v*t(0,c); y += v*t(1,c); z += v*t(2,c);
      f += v*t(6,c); g += v*t(7,c);
      f1 += v*t(10,c); g1 += v*t(11,c);
      u += v*t(14,c); u1 += v*t(15,c);
      e0 += v*t(18,c); e1 += v*t(19,c);
      for (int e = 0; e < 4; ++e) {d[e] += v*t(22+e,c);}
      w += v;
    }
    for (int q = 0; q < 3 && wtd; ++q) {   // (as LcNodesOf takes them: rho, T)
      Real b[2] = {0.0, 0.0};
      for (int c = c0; c < c1; ++c) {
        for (int e = 0; e < 2; ++e) {b[e] += t(30+2*q+e,c)/iv(c);}
      }
      const Real o = (q == 0) ? 0.0 : ((q == 1) ? f : f1)/x;
      const Real y_ = x*(1.0 - o);   // (sum of chi then)
      t(30+2*q,c0) = exp(b[0]/y_);   // (rho/chi yet)
      t(31+2*q,c0) = exp(0.25*b[1]/y_);
    }
    t(3,c0) = x/(w*n3);
    t(4,c0) = y/x;
    t(5,c0) = z/(w*n3);
    t(16,c0) = u/(w*n3);
    t(17,c0) = u1/(w*n3);
    t(20,c0) = e0/x;
    t(21,c0) = e1/x;
    t(24,c0) = d[0]/x + ((ne > 2) ? log(t(3,c0)) : 0.0);
    t(25,c0) = d[1]/x;
    // (1 - S_V/S of the mean emission over the mean opacity)
    t(8,c0) = f/x;
    t(9,c0) = (y > 0.0) ? (g/y - f/x)/(1.0 - f/x) : 0.0;
    t(12,c0) = f1/x;
    t(13,c0) = (y > 0.0) ? (g1/y - f1/x)/(1.0 - f1/x) : 0.0;
    for (int q = 0; q < 3 && wtd; ++q) {
      t(30+2*q,c0) *= t(3,c0)*(1.0 - ((q == 0) ? 0.0 : t((q == 1) ? 8 : 12,c0)));
    }
    for (int e = 0; e < 2 && ne == 2; ++e) {   // (1 - E_V/E, dS/dE less its past one)
      const Real h = (e ? f1 : f)/x;
      t(26+2*e,c0) = (e0 > 0.0) ? (d[2*e]/e0 - h)/(1.0 - h) : 0.0;
      t(27+2*e,c0) = (d[2*e+1] - e1*h)/(x*(1.0 - h));
    }
  });
  Kokkos::parallel_for("lc_sh_star", Kokkos::RangePolicy<DevExeSpace>(0, D.nc),
  KOKKOS_LAMBDA(const int c) {
    const int i = ce.sl(c).i;
    auto at = [&](const int ii) {
      const int e = ce.sh(ii).c0;
      return LcCell{t(3,e), t(4,e)};
    };
    const LcCell x = at(i);
    const int im = (i > 0) ? i - 1 : 0, ip = (i < n1 - 1) ? i + 1 : i;
    // (as lc_grad; w: the shells as they are, as they were)
    auto rise = [&](const int w) {
      auto was = [&](const int ii) {
        LcCell y = at(ii);
        if (w > 0) {
          const int e = ce.sh(ii).c0;
          y.chi *= 1 - static_cast<LcReal>(static_cast<float>(t(w == 1 ? 8 : 12,e)));
          y.s *= 1 - static_cast<LcReal>(static_cast<float>(t(w == 1 ? 9 : 13,e)));
        }
        return y;
      };
      const LcCell y = was(i), z = {0.0, y.s};
      const LcReal b = LcRise(y, i > 0 ? was(im) : z, hr(im), hr(i),
                              i < n1 - 1 ? was(ip) : z, hr(ip));
      const int e = ce.sh(i).c0;
      const Real u = dop ? t(5,e) - ((w == 0) ? 0.0 : static_cast<float>(t(15+w,e)))
                         : 0.0;
      const Real v[3] = {u, 0.0, 0.0};
      Real X[3];
      pl(c, v, X);
      const LcReal f = LcReal(1 - 1e-6)*y.s/(Kokkos::fabs(b)*(1 + Kokkos::fabs(X[0])) +
                                             LcReal(1e-35));
      return (f < 1) ? b*f : b;
    };
    const LcReal a = rise(0);
    mc(c) = x;
    me(ne*c) = t(20,ce.sh(i).c0);
    me(ne*c+1) = t(21,ce.sh(i).c0);
    for (int l = 2; l < ne; ++l) {me(ne*c+l) = t(22+l,ce.sh(i).c0);}
    gd(c) = LcSlope{a, 0.0, 0.0};
    for (int l = 0; l < 6 && wtd; ++l) {
      mg(6*static_cast<int64_t>(c)+l) = static_cast<float>(t(30+l,ce.sh(i).c0));
    }
    if (td) {
      const int e = ce.sh(i).c0;
      const Real u = dop ? t(5,e) : 0.0, y = (1.0 - u*u)*(1.0 - u*u);
      const LcVec b = {u, 0.0, 0.0, 1.0};
      LcRate r;
      for (int w = 0; w < 2; ++w) {
        LcWas &o = w ? r.b : r.a;
        o.c = static_cast<float>(t(w ? 12 : 8,e));
        o.s = static_cast<float>(t(w ? 13 : 9,e));
        o.b[0] = dop ? static_cast<float>(t(16+w,e)) : 0.0f;
        if (wtd) {
          o.g[0] = static_cast<float>(t(26+2*w,e));
          o.g[1] = static_cast<float>(t(27+2*w,e));
          o.g[2] = o.c;
          continue;
        }
        const Real A = LcGamWas(b, o), g = rise(1 + w);
        o.g[0] = static_cast<float>(y*(a - g) - y*A*(2.0 - A)/((1.0 - A)*(1.0 - A))*g);
      }
      mr(c) = r;
    }
    if (dop) {
      const Real u = t(5,ce.sh(i).c0);
      mb(c) = LcVec{u, 0.0, 0.0, 1.0/sqrt(1.0 - u*u)};
    }
  });
  if (td && dop) {LcWalkRate(M);}
  if (D.wall && !td) {LcNodes(M, dop);}
  LcPack(M, dop);
  if (wtd) {   // (its cells are few: all at once)
    if (M.nw.size() != static_cast<size_t>(M.nc)*LC_NTD) {
      M.nw = DvceArray1D<float>("lc_mnw", static_cast<size_t>(M.nc)*LC_NTD);
    }
    M.nw0 = 0;
    LcNodesOf(M, dop, 0, n1);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void LcShellTell
//! \brief from the mean star's tallies what the cells and faces subtract; top: LcBook's

void LcShellTell(LcData &D, const Real top) {
  {
    std::vector<DvceArray2D<Real>> t, b;   // (the own sums'; the first are kt, kb)
    for (const int y : D.at) {
      t.push_back(DvceArray2D<Real>(D.mn->us[y].data(), D.kt.extent(0), D.kt.extent(1)));
      b.push_back(D.mn->bus[y]);
    }
    LcSumRanks(D, t);
    LcSumRanks(D, b);
  }
  const int n1 = D.n1, ic = D.ic, nc = D.nc;
  const LcCells ce = D.ce;
  auto u = D.kt, ks = D.ks, kf = D.kf, iso = D.iso;
  auto fv = D.fv;
  auto ar = D.ar;
  auto cs = D.mn->cs;
  // a cell's moment s a unit J, uniform light's error off (LcUniform)
  auto of = [=] KOKKOS_FUNCTION(const int s, const int c, const Real j) {
    if (s == LC_C1) {return u(s,c)/j;}
    if (s == LC_X) {return u(s,c)/(j*cs(c).chi);}
    const Real b = LcUniform([&](const int r) {return u(r,c);},
                             [&](const int r) {return iso(r,c);}, j)/j;
    return u(s,c)/j + b*(LcEven(s) - iso(s,c));
  };
  DvceArray2D<Real> m("lc_sh_m", LC_F, n1);
  par_for("lc_sh_cell", DevExeSpace(), ic, n1 - 1, 0, LC_F - 1,
  KOKKOS_LAMBDA(const int i, const int s) {
    Real a = 0.0, w = 0.0, v = 0.0;
    for (int c = ce.sh(i).c0; c < ce.sh(i+1).c0; ++c) {
      const Real j = u(LC_J,c)/iso(LC_J,c), y = fv(c);
      v += y;
      if (!(j > 0.0)) {continue;}
      if (s != LC_J) {a += y*j*of(s, c, j);}
      w += y*j;
    }
    m(s,i) = (s == LC_J) ? w/v : ((w > 0.0) ? a/w : 0.0);
  });
  Kokkos::parallel_for("lc_sh_told", Kokkos::RangePolicy<DevExeSpace>(D.hs[ic].c0, nc),
  KOKKOS_LAMBDA(const int c) {
    const int i = ce.sl(c).i, k = LC_KP;
    const Real j = u(LC_J,c)/iso(LC_J,c);
    // (above the shell's: <r> = <J> x its moment a unit light; a slot no line has seen:
    // 0)
    const bool on = (j > 0.0);
    auto put = [&](const int s, const Real x) {
      ks(s,c) = on ? j*of(s, c, j) - m(LC_J,i)*x : 0.0;
    };
    // (theta and phi alike, no shear)
    auto two = [&](const int a, const int b) {return 0.5*(m(a,i) + m(b,i));};
    for (int s = 1; s < LC_F; ++s) {
      const bool own = (s == LC_KM || s == k || s == LC_HP || s == LC_HM ||
                        s == LC_C1 || s == LC_X);
      put(s, own ? m(s,i) : 0.0);
    }
    ks(LC_J,c) = on ? j - m(LC_J,i) : 0.0;
    const Real h = 0.5*(two(LC_HP+1, LC_HP+2) - two(LC_HM+1, LC_HM+2));
    for (int a = 1; a < 3; ++a) {
      put(LC_K+a-1, two(LC_K, LC_K+1));
      put(k+3*a, two(k+3, k+6));
      put(k+4*a, two(k+4, k+8));
      put(LC_HP+a, h);
      put(LC_HM+a, -h);
    }
  });
  // the shells' faces: low along r, theta, phi of every cell, those of a finer layer
  // below a coarser one and the mesh's last ones also high along r
  const LcEdges eg = {ce, ar, n1, D.nct, D.mir[0], D.mir[1]};
  const LcSide si = {eg, iso, D.biso}, sm = {eg, u, D.kb};
  const Real w4 = D.w/(4.0*M_PI);
  if (D.shf.extent_int(2) != nc) {
    D.shf = DvceArray3D<Real>();
    D.shf = DvceArray3D<Real>(Kokkos::view_alloc("lc_sh_f", Kokkos::WithoutInitializing),
                              4, 3, nc);
  }
  auto fs = D.shf;   // (way, sum)
  par_for("lc_sh_face", DevExeSpace(), 0, 3, D.hs[ic].c0, nc - 1,
  KOKKOS_LAMBDA(const int d, const int c) {
    const LcSlt p = ce.sl(c);
    const int dir = (d < 3) ? d : 0, n2 = ce.sh(p.i).n2;
    for (int q = 0; q < 3; ++q) {fs(d,q,c) = 0.0;}
    if (d == 0 && p.i > 0 && ce.sh(p.i-1).n2 > n2) {return;}
    if (d == 3 && p.i < n1 - 1 && ce.sh(p.i+1).n2 >= n2) {return;}
    const int f = (d < 3) ? 2*d : 1;
    const Real A = eg.Area(f, c);
    if (!(A > 0.0)) {return;}
    Real o[5], g[5], y[5];
    const int64_t t = static_cast<int64_t>(c)*ce.n;
    si.Sum(f, t, 1.0, si, o);
    sm.Sum(f, t, top, si, g);
    LcFace(g, o, w4/A, dir, y);
    fs(d,0,c) = A;
    fs(d,1,c) = A*y[0];
    fs(d,2,c) = A*y[2+dir];
  });
  par_for("lc_sh_faces", DevExeSpace(), 0, 1, ic, n1,
  KOKKOS_LAMBDA(const int l, const int e) {
    Real s[3] = {0.0, 0.0, 0.0};
    auto add = [&](const int d, const int i) {
      for (int c = ce.sh(i).c0; c < ce.sh(i+1).c0; ++c) {
        for (int q = 0; q < 3; ++q) {s[q] += fs(d,q,c);}
      }
    };
    if (l == 0) {
      if (e < n1) {add(0, e);}
      if (e > ic) {add(3, e - 1);}
    } else if (e < n1) {
      add(1, e);
      add(2, e);
    }
    kf(2*l,e) = (l == 0 && s[0] > 0.0) ? s[1]/s[0] : 0.0;   // (none across a round star)
    kf(2*l+1,e) = (s[0] > 0.0) ? s[2]/s[0] : 0.0;
  });
  // the light out through the mesh's ends (LcClosure)
  Kokkos::View<Real[4], DevExeSpace> en("lc_sh_en");
  auto kh = D.kb, bis = D.biso;
  Kokkos::parallel_for("lc_sh_end", Kokkos::RangePolicy<DevExeSpace>(0, 2),
  KOKKOS_LAMBDA(const int e) {
    const int i = e ? n1 - 1 : 0, s = LC_F + 1;
    Real x = 0.0, y = 0.0, w = 0.0;
    for (int c = ce.sh(i).c0; c < ce.sh(i+1).c0; ++c) {
      const LcArea a = ar(ce.sl(c).r);
      const Real A = e ? a.r1 : a.r0;
      const int r = ce.sh(i).hr + c - ce.sh(i).c0;
      x += e ? kh(1,r) : u(s,c);
      y += A*(e ? kh(2,r)/bis(2,r) : u(s+1,c)/iso(s+1,c));
      w += A;
    }
    en(e) = x/w;
    en(2+e) = y/w;
  });
  auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), en);
  for (int q = 0; q < 4; ++q) {D.end[q] = h(q);}
}

}  // namespace radvet
