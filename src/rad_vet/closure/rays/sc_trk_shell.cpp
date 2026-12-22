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
//! (TrkWalk, TrkBook: the same crossings, the same sums).  With r a tally of it, j its J,
//! and m, J the cell's own,
//!   m' = <j>/j [m - J (r/j - <r>/<j>)],
//! <> the shell's mean over the rows (cells by volume, faces by area), with what holds for
//! any light of r alone: theta and phi alike, no shear.  A face the same, by its own light.
//! So a round star's rows get one value of every moment and face sum, whatever their lines,
//! and it is the lines' own energy balance, summed over the shell.  An uneven star's cell
//! has the lines' error of its unevenness alone; the cell's own light is the scale, so a
//! shadow does not get the shell's light.  Uniform light stays exact, as without this.
//!
//! Where the lines hold old light the mean star has its own, one lane more in every row of
//! it (TrkData::nh): the same step, the same mix of old light.
//!
//! Sums over the slots in a fixed order, the lines' in the leaves' tree (sc_trk.hpp): the
//! same bits on any number of ranks.
//!
//!  called from: rays/sc_trk.cpp

#include <algorithm>
#include <memory>
#include <string>

#include "athena.hpp"
#include "globals.hpp"
#include "rad_vet/closure/rays/sc_trk.hpp"

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

namespace radvet {

namespace {
// uniform light's moment of tally slot s, a unit J
KOKKOS_INLINE_FUNCTION
Real Even(const int s) {
  if (s >= TRK_K && s < TRK_K + 3) {return 1.0/3.0;}
  if (s >= TRK_HP && s < TRK_KM) {return (s < TRK_HM) ? 0.25 : -0.25;}
  return (s == TRK_KM || s == TRK_KP || s == TRK_KP + 4 || s == TRK_KP + 8) ? 1.0/6.0 : 0.0;
}
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void TrkSumRanks
//! \brief all ranks' parts of a, summed as the leaves are, on every rank

void TrkSumRanks(TrkData &D, const DvceArray2D<Real> &a) {
#if MPI_PARALLEL_ENABLED
  if (D.nr == 1) {return;}
  const int nr = D.nr, n = a.size(), n0 = a.extent(0);
  if (D.hv.size() < static_cast<size_t>(n)*nr) {
    D.hv = DvceArray1D<Real>();
    D.hv = DvceArray1D<Real>("trk_hv", static_cast<size_t>(n)*nr);
  }
  auto v = D.hv;
  const int o = D.me*n;
  Kokkos::parallel_for("trk_ts0", Kokkos::RangePolicy<DevExeSpace>(0, n),
  KOKKOS_LAMBDA(const int q) {v(o + q) = a(q % n0, q/n0);});
  Kokkos::fence();
  MPI_Allgather(MPI_IN_PLACE, 0, MPI_DATATYPE_NULL, v.data(), n, MPI_ATHENA_REAL,
                MPI_COMM_WORLD);
  Kokkos::parallel_for("trk_ts1", Kokkos::RangePolicy<DevExeSpace>(0, n),
  KOKKOS_LAMBDA(const int q) {
    Real x[kTrkRanks];
    for (int r = 0; r < nr; ++r) {x[r] = v(static_cast<int64_t>(r)*n + q);}
    a(q % n0, q/n0) = TrkTree(x, nr);
  });
#endif
}

//----------------------------------------------------------------------------------------
//! \fn void TrkShellSet
//! \brief the shell-mean star's lines: D's own tables, one lane of light and tallies

void TrkShellSet(TrkData &D, const size_t mxs) {
  D.mn.reset();
  auto P = std::make_shared<TrkData>(D);
  TrkData &M = *P;
  const int nc = D.nc, nbu = D.nct + D.nld;
  M.n3 = 1;
  M.kd = 0;
  D.nh = D.n3 + 1;
  M.nh = D.nh;
  M.ah = D.n3;
  M.cs = DvceArray1D<TrkCell>("trk_mcs", nc);
  M.gd = DvceArray1D<TrkSlope>("trk_mgd", nc);
  M.be = DvceArray1D<TrkVec>("trk_mbe", nc);
  M.b0 = DvceArray1D<TrkCell>("trk_mb0", D.nl);
  M.q = DvceArray1D<TrkReal>("trk_mq", 6*mxs);
  D.kt = DvceArray2D<Real>("trk_kt", TRK_N, nc);
  for (size_t q = 0; q < M.us.size(); ++q) {
    M.us[q] = (q == 0) ? DvceArray1D<Real>(D.kt.data(), D.kt.size()) :
                         DvceArray1D<Real>("trk_mu", D.kt.size());
    M.bus[q] = DvceArray2D<Real>("trk_mbu", 5, nbu);
  }
  D.kb = M.bus[0];
  D.ks = DvceArray2D<Real>("trk_ks", TRK_F, nc);
  D.kf = DvceArray2D<Real>("trk_kf", 6, D.n1 + 1);
  // the baths' inflow through each end, one value (TrkHin)
  const TrkCells ce = D.ce;
  auto ar = D.ar;
  auto iso = D.iso, bis = D.biso;
  for (int e = 0; e < 2; ++e) {
    const int i = e ? D.n1 - 1 : 0;
    Real a = 0.0;
    Kokkos::parallel_reduce("trk_sh_hin", Kokkos::RangePolicy<DevExeSpace>(0, 1),
    KOKKOS_LAMBDA(const int, Real &x) {
      Real y = 0.0, w = 0.0;
      for (int c = ce.sh(i).c0; c < ce.sh(i+1).c0; ++c) {
        const TrkArea A = ar(ce.sl(c).r);
        y += e ? iso(TRK_F+6,c) : bis(1,c);
        w += e ? A.r1 : A.r0;
      }
      x += y/w;
    }, Kokkos::Sum<Real>(a));
    D.hin[e] = a;
  }
  D.mn = P;
}

//----------------------------------------------------------------------------------------
//! \fn void TrkShellStar
//! \brief the shells' mean opacity, source (of the mean emission) and velocity along r

void TrkShellStar(TrkData &D, const bool dop) {
  TrkData &M = *D.mn;
  M.ic = D.ic;
  const int n3 = D.n3, n1 = D.n1;
  const TrkCells ce = D.ce;
  auto cs = D.cs, mc = M.cs;
  auto be = D.be, mb = M.be;
  auto iv = D.iv;
  auto hr = D.hr;
  auto gd = M.gd;
  auto t = D.ks;   // (free until TrkShellTell)
  Kokkos::parallel_for("trk_sh_lane", Kokkos::RangePolicy<DevExeSpace>(0, D.nc),
  KOKKOS_LAMBDA(const int c) {
    Real x = 0.0, y = 0.0, z = 0.0;
    for (int a = 0; a < n3; ++a) {
      const TrkCell q = cs(static_cast<int64_t>(c)*n3 + a);
      x += q.chi;
      y += q.chi*q.s;
      if (dop) {z += be(static_cast<int64_t>(c)*n3 + a).a;}
    }
    t(0,c) = x; t(1,c) = y; t(2,c) = z;
  });
  Kokkos::parallel_for("trk_sh_mean", Kokkos::RangePolicy<DevExeSpace>(0, n1),
  KOKKOS_LAMBDA(const int i) {
    Real x = 0.0, y = 0.0, z = 0.0, w = 0.0;
    const int c0 = ce.sh(i).c0, c1 = ce.sh(i+1).c0;
    for (int c = c0; c < c1; ++c) {
      const Real v = 1.0/iv(c);
      x += v*t(0,c); y += v*t(1,c); z += v*t(2,c);
      w += v;
    }
    t(3,c0) = x/(w*n3);
    t(4,c0) = y/x;
    t(5,c0) = z/(w*n3);
  });
  Kokkos::parallel_for("trk_sh_star", Kokkos::RangePolicy<DevExeSpace>(0, D.nc),
  KOKKOS_LAMBDA(const int c) {
    const int i = ce.sl(c).i;
    auto at = [&](const int ii) {
      const int e = ce.sh(ii).c0;
      return TrkCell{t(3,e), t(4,e)};
    };
    const TrkCell x = at(i), z = {0.0, x.s};
    const int im = (i > 0) ? i - 1 : 0, ip = (i < n1 - 1) ? i + 1 : i;
    TrkReal a = TrkRise(x, i > 0 ? at(im) : z, hr(im), hr(i), i < n1 - 1 ? at(ip) : z, hr(ip));
    const TrkReal f = TrkReal(1 - 1e-6)*x.s/(Kokkos::fabs(a) + TrkReal(1e-35));
    if (f < 1) {a *= f;}   // (as trk_grad)
    mc(c) = x;
    gd(c) = TrkSlope{a, 0.0, 0.0};
    if (dop) {
      const Real u = t(5,ce.sh(i).c0);
      mb(c) = TrkVec{u, 0.0, 0.0, 1.0/sqrt(1.0 - u*u)};
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn void TrkShellTell
//! \brief from the mean star's tallies what the cells and faces subtract; top: TrkBook's

void TrkShellTell(TrkData &D, const Real top) {
  TrkSumRanks(D, D.kt);
  TrkSumRanks(D, D.kb);
  const int n1 = D.n1, ic = D.ic, nc = D.nc;
  const TrkCells ce = D.ce;
  auto u = D.kt, ks = D.ks, kf = D.kf, iso = D.iso;
  auto iv = D.iv;
  auto ar = D.ar;
  auto cs = D.mn->cs;
  // a cell's moment s a unit J, uniform light's error off
  auto of = [=] KOKKOS_FUNCTION(const int s, const int c, const Real j) {
    if (s == TRK_C1) {return u(s,c)/j;}
    if (s == TRK_X) {return u(s,c)/(j*cs(c).chi);}
    return u(s,c)/j - iso(s,c) + Even(s);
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
  Kokkos::parallel_for("trk_sh_told", Kokkos::RangePolicy<DevExeSpace>(D.hs[ic].c0, nc),
  KOKKOS_LAMBDA(const int c) {
    const int i = ce.sl(c).i, k = TRK_KP;
    const Real j = u(TRK_J,c)/iso(TRK_J,c);
    const bool on = (j > 0.0);   // (no light: as uniform light)
    for (int s = 1; s < TRK_F; ++s) {
      ks(s,c) = (on ? of(s, c, j) : Even(s)) - Even(s) + ((s < TRK_C1) ? iso(s,c) : 0.0);
    }
    ks(TRK_J,c) = on ? m(TRK_J,i)/j : 1.0;
    // (the target; without light uniform light's)
    auto sub = [&](const int s, const Real x) {ks(s,c) -= on ? x : Even(s);};
    // (theta and phi alike, no shear)
    auto two = [&](const int a, const int b) {return 0.5*(m(a,i) + m(b,i));};
    sub(TRK_K, m(TRK_K,i));
    sub(TRK_KM, m(TRK_KM,i));
    sub(k, m(k,i));
    sub(TRK_HP, m(TRK_HP,i));
    sub(TRK_HM, m(TRK_HM,i));
    const Real h = 0.5*(two(TRK_HP+1, TRK_HP+2) - two(TRK_HM+1, TRK_HM+2));
    for (int a = 1; a < 3; ++a) {
      sub(TRK_K+a, two(TRK_K+1, TRK_K+2));
      sub(k+3*a, two(k+3, k+6));
      sub(k+4*a, two(k+4, k+8));
      sub(TRK_HP+a, h);
      sub(TRK_HM+a, -h);
    }
    if (on) {
      ks(TRK_C1,c) -= m(TRK_C1,i);
      ks(TRK_X,c) -= m(TRK_X,i);
    }
  });
  // the shells' faces: low along r, theta, phi of every cell, those of a finer layer below a
  // coarser one and the mesh's last ones also high along r
  const TrkSide si = {ce, iso, D.biso, ar, n1, D.nct, D.wt[0], D.wt[1], false, false};
  const TrkSide sm = {ce, u, D.kb, ar, n1, D.nct, D.wt[0], D.wt[1], false, false};
  const Real w4 = D.w/(4.0*M_PI);
  DvceArray3D<Real> fs("trk_sh_f", 4, 4, nc);   // (way, sum)
  par_for("trk_sh_face", DevExeSpace(), 0, 3, D.hs[ic].c0, nc - 1,
  KOKKOS_LAMBDA(const int d, const int c) {
    const TrkSlt p = ce.sl(c);
    const int dir = (d < 3) ? d : 0, gi = p.i + (d == 3), n2 = ce.sh(p.i).n2;
    for (int q = 0; q < 4; ++q) {fs(d,q,c) = 0.0;}
    if (d == 0 && p.i > 0 && ce.sh(p.i-1).n2 > n2) {return;}
    if (d == 3 && p.i < n1 - 1 && ce.sh(p.i+1).n2 >= n2) {return;}
    const Real A = si.Area(dir, gi, p.j, p.i);
    if (!(A > 0.0)) {return;}
    Real o[5], g[5], y[5];
    si.Sum(dir, gi, p.j, p.k, p.i, 1.0, si, o);
    sm.Sum(dir, gi, p.j, p.k, p.i, top, si, g);
    TrkFace(g, o, w4/A, dir, y);
    fs(d,0,c) = A;
    fs(d,1,c) = A*y[1];
    fs(d,2,c) = A*y[0];
    fs(d,3,c) = A*y[2+dir];
  });
  par_for("trk_sh_faces", DevExeSpace(), 0, 1, ic, n1,
  KOKKOS_LAMBDA(const int l, const int e) {
    Real s[4] = {0.0, 0.0, 0.0, 0.0};
    auto add = [&](const int d, const int i) {
      for (int c = ce.sh(i).c0; c < ce.sh(i+1).c0; ++c) {
        for (int q = 0; q < 4; ++q) {s[q] += fs(d,q,c);}
      }
    };
    if (l == 0) {
      if (e < n1) {add(0, e);}
      if (e > ic) {add(3, e - 1);}
    } else if (e < n1) {
      add(1, e);
      add(2, e);
    }
    kf(3*l,e) = (s[0] > 0.0) ? s[1]/s[0] : 0.0;
    kf(3*l+1,e) = (l == 0 && s[1] > 0.0) ? s[2]/s[1] : 0.0;   // (none across a round star)
    kf(3*l+2,e) = (s[1] > 0.0) ? s[3]/s[1] : 0.0;
  });
  // the light out through the mesh's ends (TrkClosure)
  Kokkos::View<Real[4], DevExeSpace> en("trk_sh_en");
  Kokkos::parallel_for("trk_sh_end", Kokkos::RangePolicy<DevExeSpace>(0, 2),
  KOKKOS_LAMBDA(const int e) {
    const int i = e ? n1 - 1 : 0, s = TRK_F + (e ? 6 : 1);
    Real x = 0.0, y = 0.0, w = 0.0;
    for (int c = ce.sh(i).c0; c < ce.sh(i+1).c0; ++c) {
      const TrkArea a = ar(ce.sl(c).r);
      const Real A = e ? a.r1 : a.r0;
      x += u(s,c);
      y += A*(u(s+1,c)/iso(s+1,c));
      w += A;
    }
    en(e) = x/w;
    en(2+e) = y/w;
  });
  auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), en);
  for (int q = 0; q < 4; ++q) {D.end[q] = h(q);}
}

}  // namespace radvet
