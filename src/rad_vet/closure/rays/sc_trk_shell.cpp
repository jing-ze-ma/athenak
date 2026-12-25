//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_trk_shell.cpp
//! \brief ray_trk: the light of the shell-mean star, told exactly.
//!
//! The rows of a shell see different sets of lines, so on a star that is the same in every
//! column the tallied light is not: a steady force along theta.  That star's light is taken
//! apart: the same lines, one lane, walk the star of the shells' mean opacity and emission
//! (TrkWalk, TrkBook: the same crossings, the same sums).  With r a tally of it and m the
//! cell's own,
//!   m' = m - b (r - <r>),  b = min(1, J/j),
//! <> the shell's mean over the rows (cells by volume, faces by area), with what holds for
//! any light of r alone: theta and phi alike, no shear.  A face the same, by the normal
//! momentum flux in place of J.  So a round star's rows get one value of every moment and
//! face sum, whatever their lines, and an uneven star's cell keeps the lines' error of its
//! unevenness alone.  In light, not by the ratios to J: r - <r> balances as the lines' own
//! light does (its opacity is the shell's), so the told light still does where b is even.
//! b is the part of the mean star's light that the cell has too: what is not there cannot
//! carry its error (J' > 0, and a shadow gets nothing of its shell's light).  Uniform
//! light stays exact, as without this.
//!
//! Where the lines hold old light the mean star has its own, one lane more in every row of
//! it (TrkData::nh): the same step, the same mix of old light.
//!
//! Sums over the slots in a fixed order, the lines' in the leaves' tree (sc_trk.hpp): the
//! same bits on any number of ranks.
//!
//!  called from: rays/sc_trk.cpp

#include <algorithm>
#include <cstdlib>
#include <memory>
#include <string>

#include "athena.hpp"
#include "globals.hpp"
#include "rad_vet/closure/rays/sc_trk.hpp"

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void TrkShellSet
//! \brief the shell-mean star's lines: D's own tables, one lane of light and tallies

void TrkShellSet(TrkData &D) {
  D.mn.reset();
  auto P = std::make_shared<TrkData>(D);
  TrkData &M = *P;
  const int nc = D.nc, nbu = D.nbu;
  M.n3 = 1;
  M.kd = 0;
  M.ah = D.n3;   // (its lane of the held lag)
  M.ow.clear();
  M.dp = DvceArray1D<float>();
  M.gs = DvceArray1D<float>();   // (TrkShellStar)
  M.nwt = D.nwt;
  M.nw = DvceArray1D<float>();   // (its own, TrkNodes; no E of its own)
  M.eg = DvceArray1D<Real>();
  M.cs = DvceArray1D<TrkCell>("trk_mcs", nc);
  M.gd = DvceArray1D<TrkSlope>("trk_mgd", nc);
  M.be = DvceArray1D<TrkVec>("trk_mbe", nc);
  M.co = DvceArray1D<TrkOne>("trk_mco", nc);
  if (D.rt.size() > 0) {
    M.rt = DvceArray1D<TrkRate>("trk_mrt", nc);
  }
  M.eg = DvceArray1D<Real>();   // (its own, TrkShellStar)
  M.nw = DvceArray1D<float>();
  M.win = false;
  M.b0 = DvceArray1D<TrkCell>("trk_mb0", D.bent.size());
  M.st = DvceArray1D<TrkCell>("trk_mst", 2*static_cast<size_t>(D.nl));
  M.sr = DvceArray1D<float>("trk_msr", 4*static_cast<size_t>(D.nl));
  M.se = DvceArray1D<float>("trk_mse", 6*static_cast<size_t>(D.nl));
  M.rgc = -1;
  if (D.mir[0] || D.mir[1]) {   // (the same exits feed the same ends; no lanes to turn)
    M.eo = DvceArray2D<TrkReal>("trk_meo", D.eo.extent(0), 4);
    M.ei = DvceArray2D<TrkReal>("trk_mei", D.ei.extent(0), 4);
    M.md = DvceArray2D<int>("trk_mmd", D.md.extent(0), 3);
  }
  D.kt = DvceArray2D<Real>("trk_kt", TRK_N, nc);
  for (size_t q = 0; q < M.us.size(); ++q) {
    M.us[q] = (q == 0) ? DvceArray1D<Real>(D.kt.data(), D.kt.size()) :
                         DvceArray1D<Real>("trk_mu", D.kt.size());
    M.bus[q] = DvceArray2D<Real>("trk_mbu", 5, nbu);
  }
  D.kb = M.bus[0];
  D.ks = DvceArray2D<Real>("trk_ks", std::max<int>(TRK_F + 2, 39), nc);   // (TrkShellStar: 39)
  D.kf = DvceArray2D<Real>("trk_kf", 4, D.n1 + 1);
  // the baths' inflow through each end, one value (TrkHin)
  const TrkCells ce = D.ce;
  auto ar = D.ar;
  auto bis = D.biso;
  for (int e = 0; e < 2; ++e) {
    const int i = e ? D.n1 - 1 : 0;
    Real a = 0.0;
    Kokkos::parallel_reduce("trk_sh_hin", Kokkos::RangePolicy<DevExeSpace>(0, 1),
    KOKKOS_LAMBDA(const int, Real &x) {
      Real y = 0.0, w = 0.0;
      for (int c = ce.sh(i).c0; c < ce.sh(i+1).c0; ++c) {
        const TrkArea A = ar(ce.sl(c).r);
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
//! \fn void TrkShellLanes
//! \brief a slot's sums over its lanes, for TrkShellStar: chi, chi S, v, what the past
//! states' are below them (before TrkPack: S at the cells' centres); ray_trk_sf: chi E and
//! chi dS/dE

void TrkShellLanes(TrkData &D, const bool dop) {
  const int n3 = D.n3;
  auto cs = D.cs;
  auto be = D.be;
  auto t = D.ks;   // (free until TrkShellTell)
  auto rt = D.rt;
  auto eg = D.eg;
  const bool td = (rt.size() > 0), sfe = (eg.size() > 0), wtd = td && D.wall;
  const int64_t ne = D.nge;
  const bool ldt = wtd && D.ld;
  auto gs = D.gs;
  Kokkos::parallel_for("trk_sh_lane", Kokkos::RangePolicy<DevExeSpace>(0, D.nc),
  KOKKOS_LAMBDA(const int c) {
    Real x = 0.0, y = 0.0, z = 0.0, f = 0.0, g = 0.0, f1 = 0.0, g1 = 0.0, u = 0.0, u1 = 0.0;
    Real e0 = 0.0, e1 = 0.0, d[4] = {};   // (d: the depth's two, or the pasts')
    for (int a = 0; a < n3; ++a) {
      const TrkCell q = cs(static_cast<int64_t>(c)*n3 + a);
      if (sfe) {
        const int64_t e = ne*(static_cast<int64_t>(c)*n3 + a);
        e0 += q.chi*eg(e);
        e1 += q.chi*eg(e+1);
        if (ne > 2) {
          d[0] += q.chi*(eg(e+2) - log(static_cast<Real>(q.chi)));
          d[1] += q.chi*eg(e+3);
        }
      }
      x += q.chi;
      y += q.chi*q.s;
      if (dop) {z += be(static_cast<int64_t>(c)*n3 + a).a;}
      if (td) {   // (chi and chi S less their pasts)
        TrkRate r = rt(static_cast<int64_t>(c)*n3 + a);
        if (dop) {   // (comoving again: TrkWalkRate's way back)
          const TrkVec b = be(static_cast<int64_t>(c)*n3 + a);
          for (int e = 0; e < 2; ++e) {
            TrkWas &o = e ? r.b : r.a;
            const Real A = TrkGamWas(b, o), G = 1.0 - A, h = A/(1.0 + sqrt(G));
            o.c = static_cast<float>((o.c - h)/(1.0 - h));
            o.s = static_cast<float>(o.s*(G*G) + A*(2.0 - A));
          }
          u += r.a.b[0];
          u1 += r.b.b[0];
        }
        const Real s0 = r.a.s, c0 = r.a.c, s1 = r.b.s, c1 = r.b.c;
        for (int e = 0; e < 2 && wtd; ++e) {   // (chi E, chi dS/dE less their pasts)
          const TrkWas &o = e ? r.b : r.a;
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
    Real hm[3] = {};   // (1/chi now and at the two pasts: TrkShellStar)
    for (int a = 0; a < n3; ++a) {
      const int64_t l = static_cast<int64_t>(c)*n3 + a;
      const Real x_ = Kokkos::fmax(static_cast<Real>(cs(l).chi), 1.0e-200);
      hm[0] += 1.0/x_;
      if (td) {
        hm[1] += 1.0/(x_*(1.0 - rt(l).a.c));
        hm[2] += 1.0/(x_*(1.0 - rt(l).b.c));
      }
    }
    for (int e = 0; e < 3; ++e) {t(36+e,c) = hm[e];}
    t(0,c) = x; t(1,c) = y; t(2,c) = z; t(6,c) = f; t(7,c) = g;
    t(10,c) = f1; t(11,c) = g1; t(14,c) = u; t(15,c) = u1;
    t(18,c) = e0; t(19,c) = e1;
    for (int e = 0; e < 4; ++e) {t(22+e,c) = d[e];}
    for (int w = 0; w < 3 && ldt; ++w) {   // (chi ln(rho/chi), chi 4 ln T)
      Real b[2] = {0.0, 0.0};
      for (int a = 0; a < n3; ++a) {
        const int64_t l = static_cast<int64_t>(c)*n3 + a;
        const Real x_ = cs(l).chi*(1.0 - ((w == 0) ? 0.0f : ((w == 1) ? rt(l).a : rt(l).b).g[2]));
        b[0] += x_*(log(static_cast<Real>(gs(6*l+2*w))) - log(x_));
        b[1] += x_*4.0*log(static_cast<Real>(gs(6*l+2*w+1)));
      }
      for (int e = 0; e < 2; ++e) {t(30+2*w+e,c) = b[e];}
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn void TrkShellStar
//! \brief the shells' mean opacity, source (of the mean emission) and velocity along r;
//! ray_trk_sf: E and dS/dE, weighted as S, so that the mean star's S takes its shape by the
//! cells' own law (what the cells subtract of it is theirs to the last digits in a round star).
//! Its opacity a gram is the shell's mean one (of ln, weighted by chi), its rho its own chi over
//! that.  By the mean of ln rho a shell part opaque, part clear had the clear gas's chi and the
//! opaque gas's rho: the depth between two shells' centres (VetKirch) took their quotient for
//! kappa(T), though kappa may be one number

void TrkShellStar(TrkData &D, const bool dop) {
  TrkData &M = *D.mn;
  M.ic = D.ic;
  M.qr = D.qr;
  M.wv = D.wv;
  M.rbe = D.rbe;
  M.wall = D.wall;
  M.kap = D.kap;
  const int n3 = D.n3, n1 = D.n1;
  const TrkCells ce = D.ce;
  auto cs = D.cs, mc = M.cs;
  auto be = D.be, mb = M.be;
  auto iv = D.iv;
  auto hr = D.hr;
  auto gd = M.gd;
  auto t = D.ks;   // (TrkShellLanes')
  auto rt = D.rt, mr = M.rt;
  const bool td = (rt.size() > 0), sfe = (D.eg.size() > 0);
  if (sfe && static_cast<int>(M.eg.size()) != D.nge*D.nc) {
    M.eg = DvceArray1D<Real>("trk_meg", D.nge*static_cast<size_t>(D.nc));
  }
  const bool wtd = td && D.wall, ldt = wtd && D.ld;
  if (ldt && M.gs.size() != 6*static_cast<size_t>(D.nc)) {
    M.gs = DvceArray1D<float>("trk_mgs", 6*static_cast<size_t>(D.nc));
  }
  auto mg = M.gs;
  auto me = M.eg;
  const int ne = D.nge;
  const TrkPlace pl = D.pl;
  // The mean star lets through what the shells do: light goes where there is little gas, so
  // the shell's 1/chi is the mean (the flux mean of thick gas; the mean chi of an uneven shell
  // is its clumps').  TEST TRK_HM=0: the mean chi
  const bool har = (std::getenv("TRK_HM") == nullptr || atoi(std::getenv("TRK_HM")) != 0);
  Kokkos::parallel_for("trk_sh_mean", Kokkos::RangePolicy<DevExeSpace>(0, n1),
  KOKKOS_LAMBDA(const int i) {
    Real x = 0.0, y = 0.0, z = 0.0, w = 0.0, f = 0.0, g = 0.0, f1 = 0.0, g1 = 0.0;
    Real u = 0.0, u1 = 0.0, e0 = 0.0, e1 = 0.0, d[4] = {};
    Real hm[3] = {};
    const int c0 = ce.sh(i).c0, c1 = ce.sh(i+1).c0;
    for (int c = c0; c < c1; ++c) {
      const Real v = 1.0/iv(c);
      x += v*t(0,c); y += v*t(1,c); z += v*t(2,c);
      f += v*t(6,c); g += v*t(7,c);
      f1 += v*t(10,c); g1 += v*t(11,c);
      u += v*t(14,c); u1 += v*t(15,c);
      e0 += v*t(18,c); e1 += v*t(19,c);
      for (int e = 0; e < 4; ++e) {d[e] += v*t(22+e,c);}
      for (int e = 0; e < 3; ++e) {hm[e] += v*t(36+e,c);}
      w += v;
    }
    for (int q = 0; q < 3 && ldt; ++q) {   // (as TrkNodesOf takes them: rho, T)
      Real b[2] = {0.0, 0.0};
      for (int c = c0; c < c1; ++c) {
        for (int e = 0; e < 2; ++e) {b[e] += t(30+2*q+e,c)/iv(c);}
      }
      const Real o = (q == 0) ? 0.0 : ((q == 1) ? f : f1)/x;
      const Real y_ = x*(1.0 - o);   // (sum of chi then)
      t(30+2*q,c0) = exp(b[0]/y_);   // (rho/chi yet)
      t(31+2*q,c0) = exp(0.25*b[1]/y_);
    }
    t(3,c0) = har ? w*n3/hm[0] : x/(w*n3);
    t(4,c0) = y/x;
    t(5,c0) = z/(w*n3);
    t(16,c0) = u/(w*n3);
    t(17,c0) = u1/(w*n3);
    t(20,c0) = e0/x;
    t(21,c0) = e1/x;
    t(24,c0) = d[0]/x + ((ne > 2) ? log(t(3,c0)) : 0.0);
    t(25,c0) = d[1]/x;
    // (1 - S_V/S of the mean emission over the mean opacity)
    t(8,c0) = (har && td) ? 1.0 - hm[0]/hm[1] : f/x;
    t(9,c0) = (y > 0.0) ? (g/y - f/x)/(1.0 - f/x) : 0.0;
    t(12,c0) = (har && td) ? 1.0 - hm[0]/hm[2] : f1/x;
    t(13,c0) = (y > 0.0) ? (g1/y - f1/x)/(1.0 - f1/x) : 0.0;
    for (int q = 0; q < 3 && ldt; ++q) {
      t(30+2*q,c0) *= t(3,c0)*(1.0 - ((q == 0) ? 0.0 : t((q == 1) ? 8 : 12,c0)));
    }
    for (int e = 0; e < 2 && ne == 2; ++e) {   // (1 - E_V/E, dS/dE less its past one)
      const Real h = (e ? f1 : f)/x;
      t(26+2*e,c0) = (e0 > 0.0) ? (d[2*e]/e0 - h)/(1.0 - h) : 0.0;
      t(27+2*e,c0) = (d[2*e+1] - e1*h)/(x*(1.0 - h));
    }
  });
  Kokkos::parallel_for("trk_sh_star", Kokkos::RangePolicy<DevExeSpace>(0, D.nc),
  KOKKOS_LAMBDA(const int c) {
    const int i = ce.sl(c).i;
    auto at = [&](const int ii) {
      const int e = ce.sh(ii).c0;
      return TrkCell{t(3,e), t(4,e)};
    };
    const TrkCell x = at(i);
    const int im = (i > 0) ? i - 1 : 0, ip = (i < n1 - 1) ? i + 1 : i;
    // (as trk_grad; w: the shells as they are, as they were)
    auto rise = [&](const int w) {
      auto was = [&](const int ii) {
        TrkCell y = at(ii);
        if (w > 0) {
          const int e = ce.sh(ii).c0;
          y.chi *= 1 - static_cast<TrkReal>(static_cast<float>(t(w == 1 ? 8 : 12,e)));
          y.s *= 1 - static_cast<TrkReal>(static_cast<float>(t(w == 1 ? 9 : 13,e)));
        }
        return y;
      };
      const TrkCell y = was(i), z = {0.0, y.s};
      const TrkReal b = TrkRise(y, i > 0 ? was(im) : z, hr(im), hr(i),
                                i < n1 - 1 ? was(ip) : z, hr(ip));
      const int e = ce.sh(i).c0;
      const Real u = dop ? t(5,e) - ((w == 0) ? 0.0 : static_cast<float>(t(15+w,e))) : 0.0;
      const Real v[3] = {u, 0.0, 0.0};
      Real X[3];
      pl(c, v, X);
      const TrkReal f = TrkReal(1 - 1e-6)*y.s/(Kokkos::fabs(b)*(1 + Kokkos::fabs(X[0])) +
                                               TrkReal(1e-35));
      return (f < 1) ? b*f : b;
    };
    const TrkReal a = rise(0);
    mc(c) = x;
    if (sfe) {
      me(ne*c) = t(20,ce.sh(i).c0);
      me(ne*c+1) = t(21,ce.sh(i).c0);
      for (int l = 2; l < ne; ++l) {me(ne*c+l) = t(22+l,ce.sh(i).c0);}
    }
    gd(c) = TrkSlope{a, 0.0, 0.0};
    for (int l = 0; l < 6 && ldt; ++l) {
      mg(6*static_cast<int64_t>(c)+l) = static_cast<float>(t(30+l,ce.sh(i).c0));
    }
    if (td) {
      const int e = ce.sh(i).c0;
      const Real u = dop ? t(5,e) : 0.0, y = (1.0 - u*u)*(1.0 - u*u);
      const TrkVec b = {u, 0.0, 0.0, 1.0};
      TrkRate r;
      for (int w = 0; w < 2; ++w) {
        TrkWas &o = w ? r.b : r.a;
        o.c = static_cast<float>(t(w ? 12 : 8,e));
        o.s = static_cast<float>(t(w ? 13 : 9,e));
        o.b[0] = dop ? static_cast<float>(t(16+w,e)) : 0.0f;
        if (wtd) {
          o.g[0] = static_cast<float>(t(26+2*w,e));
          o.g[1] = static_cast<float>(t(27+2*w,e));
          o.g[2] = o.c;
          continue;
        }
        const Real A = TrkGamWas(b, o), g = rise(1 + w);
        o.g[0] = static_cast<float>(y*(a - g) - y*A*(2.0 - A)/((1.0 - A)*(1.0 - A))*g);
      }
      mr(c) = r;
    }
    if (dop) {
      const Real u = t(5,ce.sh(i).c0);
      mb(c) = TrkVec{u, 0.0, 0.0, 1.0/sqrt(1.0 - u*u)};
    }
  });
  if (td && dop) {TrkWalkRate(M);}
  if (D.wall && !td) {TrkNodes(M, dop);}
  TrkPack(M, dop);
  if (wtd) {   // (its cells are few: all at once)
    if (M.nw.size() != static_cast<size_t>(M.nc)*M.nwt) {
      M.nw = DvceArray1D<float>("trk_mnw", static_cast<size_t>(M.nc)*M.nwt);
    }
    M.nw0 = 0;
    TrkNodesOf(M, dop, 0, n1);
  }
  if (D.mr != nullptr) {   // (the same gas on its own lines)
    TrkData &R = *D.mr;
    R.ic = M.ic; R.qr = M.qr; R.wv = M.wv; R.rbe = M.rbe; R.kap = M.kap;
    R.wall = M.wall; R.ld = M.ld; R.nge = M.nge; R.nws = M.nws; R.nw0 = M.nw0;
    R.cs = M.cs; R.gd = M.gd; R.be = M.be; R.rt = M.rt; R.eg = M.eg; R.gs = M.gs;
    R.nw = M.nw; R.dp = M.dp;
    TrkPack(R, dop);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void TrkShellTell
//! \brief from the mean star's tallies what the cells and faces subtract; top: TrkBook's

void TrkShellTell(TrkData &D, const Real top) {
  {
    std::vector<DvceArray2D<Real>> t, b;   // (the own sums'; the first are kt, kb)
    for (const int y : D.at) {
      t.push_back(DvceArray2D<Real>(D.mn->us[y].data(), D.kt.extent(0), D.kt.extent(1)));
      b.push_back(D.mn->bus[y]);
    }
    TrkSumRanks(D, t);
    TrkSumRanks(D, b);
    if (D.mr != nullptr) {
      t.clear();
      b.clear();
      for (const int y : D.mr->at) {
        t.push_back(DvceArray2D<Real>(D.mr->us[y].data(), D.kt.extent(0), D.kt.extent(1)));
        b.push_back(D.mr->bus[y]);
      }
      TrkSumRanks(D, t);
      TrkSumRanks(D, b);
    }
  }
  const int n1 = D.n1, ic = D.ic, nc = D.nc;
  const TrkCells ce = D.ce;
  auto u = D.kt, ks = D.ks, kf = D.kf, iso = D.iso;
  auto iv = D.iv;
  auto ar = D.ar;
  auto cs = D.mn->cs;
  // a cell's moment s a unit J, uniform light's error off (TrkUniform)
  auto of = [=] KOKKOS_FUNCTION(const int s, const int c, const Real j) {
    if (s == TRK_C1) {return u(s,c)/j;}
    if (s == TRK_X) {return u(s,c)/(j*cs(c).chi);}
    const Real b = TrkUniform([&](const int r) {return u(r,c);},
                              [&](const int r) {return iso(r,c);}, j)/j;
    return u(s,c)/j + b*(TrkEven(s) - iso(s,c));
  };
  DvceArray2D<Real> m("trk_sh_m", TRK_F, n1);
  par_for("trk_sh_cell", DevExeSpace(), ic, n1 - 1, 0, TRK_F - 1,
  KOKKOS_LAMBDA(const int i, const int s) {
    Real a = 0.0, w = 0.0, v = 0.0;
    for (int c = ce.sh(i).c0; c < ce.sh(i+1).c0; ++c) {
      const Real j = u(TRK_J,c)/iso(TRK_J,c), y = 1.0/iv(c);
      v += y;
      if (!(j > 0.0)) {continue;}
      if (s != TRK_J) {a += y*j*of(s, c, j);}
      w += y*j;
    }
    m(s,i) = (s == TRK_J) ? w/v : ((w > 0.0) ? a/w : 0.0);
  });
  // (TrkData::mr: a shell's sums as one cell's; g: its unit of a line's weight in the lines')
  const bool own = (D.mr != nullptr);
  const TrkData &R = own ? *D.mr : D;
  const DvceArray2D<Real> ur = own ? DvceArray2D<Real>(R.us[0].data(), D.kt.extent(0), nc) : u;
  const DvceArray2D<Real> ir = R.iso, br = own ? R.bus[0] : D.kb, jr = R.biso;
  if (own) {
    par_for("trk_sh_ref", DevExeSpace(), ic, n1 - 1, 0, TRK_F - 1,
    KOKKOS_LAMBDA(const int i, const int s) {
      const int c0 = ce.sh(i).c0, c1 = ce.sh(i+1).c0;
      auto sum = [&](const DvceArray2D<Real> &x, const int r) {
        Real a = 0.0, v = 0.0;
        for (int c = c0; c < c1; ++c) {a += x(r,c)/iv(c); v += 1.0/iv(c);}
        return a/v;
      };
      const Real i1 = sum(ir, TRK_J), j = sum(ur, TRK_J)/i1, g = iso(TRK_J,c0)/i1;
      if (s == TRK_J) {m(s,i) = j; return;}
      const Real x = g*sum(ur, s)/j;
      if (s == TRK_C1) {m(s,i) = x; return;}
      if (s == TRK_X) {m(s,i) = x/cs(c0).chi; return;}
      const Real b = TrkUniform([&](const int r) {return g*sum(ur, r);},
                                [&](const int r) {return g*sum(ir, r);}, j)/j;
      m(s,i) = x + b*(TrkEven(s) - g*sum(ir, s));
    });
  }
  Kokkos::parallel_for("trk_sh_told", Kokkos::RangePolicy<DevExeSpace>(D.hs[ic].c0, nc),
  KOKKOS_LAMBDA(const int c) {
    const int i = ce.sl(c).i, k = TRK_KP;
    const Real j = u(TRK_J,c)/iso(TRK_J,c);
    // (above the shell's: <r> = <J> x its moment a unit light; a slot no line has seen: 0)
    const bool on = (j > 0.0);
    auto put = [&](const int s, const Real x) {
      ks(s,c) = on ? j*of(s, c, j) - m(TRK_J,i)*x : 0.0;
    };
    // (theta and phi alike, no shear)
    auto two = [&](const int a, const int b) {return 0.5*(m(a,i) + m(b,i));};
    for (int s = 1; s < TRK_F; ++s) {
      const bool own = (s == TRK_KM || s == k || s == TRK_HP || s == TRK_HM ||
                        s == TRK_C1 || s == TRK_X);
      put(s, own ? m(s,i) : 0.0);
    }
    ks(TRK_J,c) = on ? j - m(TRK_J,i) : 0.0;
    const Real h = 0.5*(two(TRK_HP+1, TRK_HP+2) - two(TRK_HM+1, TRK_HM+2));
    for (int a = 1; a < 3; ++a) {
      put(TRK_K+a-1, two(TRK_K, TRK_K+1));
      put(k+3*a, two(k+3, k+6));
      put(k+4*a, two(k+4, k+8));
      put(TRK_HP+a, h);
      put(TRK_HM+a, -h);
    }
  });
  // the shells' faces: low along r, theta, phi of every cell, those of a finer layer below a
  // coarser one and the mesh's last ones also high along r
  const TrkEdges eg = {ce, ar, n1, D.nct, D.mir[0], D.mir[1]};
  const TrkSide si = {eg, iso, D.biso}, sm = {eg, u, D.kb};
  const Real w4 = D.w/(4.0*M_PI);
  DvceArray3D<Real> fs("trk_sh_f", 4, 3, nc);   // (way, sum)
  par_for("trk_sh_face", DevExeSpace(), 0, 3, D.hs[ic].c0, nc - 1,
  KOKKOS_LAMBDA(const int d, const int c) {
    const TrkSlt p = ce.sl(c);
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
    TrkFace(g, o, w4/A, dir, y);
    fs(d,0,c) = A;
    fs(d,1,c) = A*y[0];
    fs(d,2,c) = A*y[2+dir];
  });
  par_for("trk_sh_faces", DevExeSpace(), 0, 1, ic, n1,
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
  if (own) {   // (the faces' sums first, then as one face)
    const TrkEdges er = {ce, ar, n1, D.nct, D.mir[0], D.mir[1]};
    const TrkSide sr = {er, ir, jr}, sn = {er, ur, br};
    const Real wr = R.w/(4.0*M_PI);
    DvceArray3D<Real> fr("trk_sh_fr", 4, 11, nc);   // (way, sum)
    par_for("trk_sh_rface", DevExeSpace(), 0, 3, D.hs[ic].c0, nc - 1,
    KOKKOS_LAMBDA(const int d, const int c) {
      const Real A = fs(d,0,c);
      if (!(A > 0.0)) {return;}
      Real o[5], g[5];
      const int64_t t = static_cast<int64_t>(c)*ce.n;
      const int f = (d < 3) ? 2*d : 1;
      sr.Sum(f, t, 1.0, sr, o);
      sn.Sum(f, t, top, sr, g);
      fr(d,0,c) = A;
      for (int q = 0; q < 5; ++q) {fr(d,1+q,c) = g[q]; fr(d,6+q,c) = o[q];}
    });
    par_for("trk_sh_rfaces", DevExeSpace(), 0, 1, ic, n1,
    KOKKOS_LAMBDA(const int l, const int e) {
      Real A = 0.0, net = 0.0, p = 0.0;
      auto add = [&](const int d, const int i, Real *s) {
        for (int c = ce.sh(i).c0; c < ce.sh(i+1).c0; ++c) {
          for (int q = 0; q < 11; ++q) {s[q] += fr(d,q,c);}
        }
      };
      auto face = [&](const Real *s, const int dir) {
        if (!(s[0] > 0.0)) {return;}
        Real y[5];
        TrkFace(s + 1, s + 6, wr/s[0], dir, y);
        A += s[0];
        net += s[0]*y[0];
        p += s[0]*y[2+dir];
      };
      if (l == 0) {
        Real s[11] = {};
        if (e < n1) {add(0, e, s);}
        if (e > ic) {add(3, e - 1, s);}
        face(s, 0);
      } else if (e < n1) {
        for (int d = 1; d < 3; ++d) {
          Real s[11] = {};
          add(d, e, s);
          face(s, d);
        }
      }
      kf(2*l,e) = (l == 0 && A > 0.0) ? net/A : 0.0;
      kf(2*l+1,e) = (A > 0.0) ? p/A : 0.0;
    });
  }
  // the light out through the mesh's ends (TrkClosure)
  Kokkos::View<Real[4], DevExeSpace> en("trk_sh_en");
  const Real wu = R.w/D.w;
  auto kh = D.kb, bis = D.biso;
  Kokkos::parallel_for("trk_sh_end", Kokkos::RangePolicy<DevExeSpace>(0, 2),
  KOKKOS_LAMBDA(const int e) {
    const int i = e ? n1 - 1 : 0, s = TRK_F + 1;
    Real x = 0.0, y = 0.0, w = 0.0;
    for (int c = ce.sh(i).c0; c < ce.sh(i+1).c0; ++c) {
      const TrkArea a = ar(ce.sl(c).r);
      const Real A = e ? a.r1 : a.r0;
      const int r = ce.sh(i).hr + c - ce.sh(i).c0;
      x += e ? kh(1,r) : u(s,c);
      y += A*(e ? kh(2,r)/bis(2,r) : u(s+1,c)/iso(s+1,c));
      w += A;
    }
    en(e) = x/w;
    en(2+e) = y/w;
    if (own) {
      Real a = 0.0, b = 0.0;
      x = 0.0;
      for (int c = ce.sh(i).c0; c < ce.sh(i+1).c0; ++c) {
        const int r = ce.sh(i).hr + c - ce.sh(i).c0;
        x += e ? br(1,r) : ur(s,c);
        a += e ? br(2,r) : ur(s+1,c);
        b += e ? jr(2,r) : ir(s+1,c);
      }
      en(e) = x*wu/w;
      en(2+e) = a/b;
    }
  });
  auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), en);
  for (int q = 0; q < 4; ++q) {D.end[q] = h(q);}
}

}  // namespace radvet
