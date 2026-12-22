//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_trk_shell.cpp
//! \brief ray_trk: the pressure and the push of the shell-mean light, told exactly.
//!
//! The rows of a shell see the lines of one p (a ring) at places and in directions that
//! differ from row to row, so on a star that is the same in every column the tallied
//! pressure is not: a steady force along theta.  The light behind it is known: I0(p, r,
//! way), the mean of a ring's light over the shell, with its own slope along r (from the
//! means in the shells beside; none for the chords about the ring's lowest point, which
//! go neither in nor out).  The lines tally I0 as they do I, and
//!   K/J = (K/J)[I] - (K/J)[I0] + <(K/J)[I0]>,
//! <> the mean over the rows, with what holds for any I0: K_tt = K_pp, no shear.  The light
//! itself too: what the pressure is made of is the lines' times <J[I0]>/J[I0] (the cell's J
//! that goes with E is not).  The cell's own light is the scale: a shadow gets the shape's
//! error off, not the shell's light.  I0 = 1 is the plain correction for uniform light.
//! What pushes a thin cell's gas, the cell's half ranges h+-/J, no part of the energy row:
//! along theta and phi alike (<> one value, both axes and ways); along r the net flux, whose shell mean is that of the shell's two faces, all lines' light
//! through them: L is the same there, the lines' mean over a cell's volume is not.
//! J and the face fluxes and stresses are left alone.
//!
//! Sums in a fixed order: lanes, chunks of a batch, a leaf's chunks, the leaves' tree
//! (sc_trk.hpp), so the same bits on any number of ranks.
//!
//!  called from: rays/sc_trk.cpp

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "rad_vet/closure/rays/sc_trk.hpp"
#include "rad_vet/closure/rays/sc_trk_geo.hpp"

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

namespace radvet {

namespace {
constexpr int kBlk = 8;       // a crossing's lanes summed in so many parts
constexpr unsigned kChunk = 64;   // crossings summed in one run

template <class V>
void Put(V &d, const char *nm, const std::vector<typename V::non_const_value_type> &h) {
  d = V(std::string(nm), std::max<size_t>(h.size(), 1));
  auto m = Kokkos::create_mirror_view(d);
  for (size_t q = 0; q < h.size(); ++q) {m(q) = h[q];}
  Kokkos::deep_copy(d, m);
}

// all ranks' parts of a, summed as the leaves are, on every rank
void TreeSum(TrkData &D, const DvceArray2D<Real> &a) {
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

// a crossing's mean place in r about the cell's volume centre (light linear in r: exact)
KOKKOS_INLINE_FUNCTION
double Place(const double ra, const double rb, const float *xi) {
  return 0.25*(rb - ra)*(static_cast<double>(xi[0]) + xi[3]);
}

// a crossing's way: 0 in, 1 out; 2: its middle is nearer the line's lowest point than its
// ends are (len*len/2 against r^2's change = 2 len times the middle's distance).  Such a
// chord goes neither way: in or out would be the rounding of a zero, and differ in mirror
// images
KOKKOS_INLINE_FUNCTION
int Way(const double ra, const double rb, const float *xi, const double len, const int d) {
  const double h = 0.5*(rb - ra), m = 0.5*(ra + rb), z = h*h/(3.0*m*m);
  const double rv = m*(1.0 + 2.0*z)/(1.0 + z);
  const double x0 = xi[0], x1 = xi[3], a = h*(x1 - x0)*(2.0*rv + h*(x0 + x1));
  return (fabs(a) < 0.5*len*len) ? 2 : ((a > 0.0) != (d == 1));
}
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void TrkShellSet
//! \brief the rings' crossings; x: a slot's true over sampled volume

void TrkShellSet(TrkData &D, const trk::Set &S, const std::vector<double> &x,
                 const size_t mxs) {
  const int n1 = D.n1;
  D.ntg = 9*S.nring*n1;
  const int nt = D.ntg, la = D.lr[D.me];
  auto cid = [&](const trk::Seg &g) {
    return D.hs[g.i].c0 + g.j*D.hs[g.i].u + g.dk % D.hs[g.i].u;
  };
  auto tgt = [&](const int ring, const int s, const int d) {
    const trk::Seg &g = S.sg[s];
    const int x1 = d ? g.xb : g.xf;
    return 9*(ring*n1 + g.i) + ((x1 < 2) ? x1 + 1 : 0) +
           3*Way(D.rf[g.i], D.rf[g.i+1], g.xi, S.wl[s]*x[cid(g)], d);
  };
  D.tw = DvceArray2D<double>("trk_tw", 2, nt/3);
  Put(D.rr, "trk_rr", D.rf);
  auto tw = Kokkos::create_mirror_view(D.tw);
  Kokkos::deep_copy(tw, 0.0);
  for (auto &l : S.ln) {
    const double a = l.wd/D.w;
    for (int s = l.s0; s < l.s0 + l.ns; ++s) {
      const trk::Seg &g = S.sg[s];
      const double w = a*S.wl[s]*x[cid(g)];
      for (int d = 0; d < 2; ++d) {
        const int t = tgt(l.ring, s, d)/3;
        tw(0,t) += w; tw(1,t) += w*Place(D.rf[g.i], D.rf[g.i+1], g.xi);
      }
    }
  }
  Kokkos::deep_copy(D.tw, tw);
  std::vector<int> rg(D.nl), tg;
  std::vector<unsigned> co, ci;
  for (int l = 0; l < D.nl; ++l) {rg[l] = S.ln[la+l].ring;}
  int nlf = 0;
  std::vector<int> lf;   // a chunk's leaf and target
  for (int b = 0; b < D.nb; ++b) {
    D.cb.push_back(tg.size());
    const size_t n = D.bs[b+1] - D.bs[b];
    std::vector<unsigned> at(nt + 1, 0), id(2*n);
    std::vector<int> t(2*n);
    for (int l = D.bl[b]; l < D.bl[b+1]; ++l) {
      const trk::Line &q = S.ln[la+l];
      for (int s = q.s0; s < q.s0 + q.ns; ++s) {
        const size_t e = 2*(s - D.sa - D.bs[b]);
        for (int d = 0; d < 2; ++d) {
          t[e+d] = tgt(q.ring, s, d);
          ++at[t[e+d]+1];
        }
      }
    }
    for (int q = 0; q < nt; ++q) {
      for (unsigned c = 0; c < at[q+1]; c += kChunk) {
        co.push_back(ci.size() + at[q] + c);
        tg.push_back(q);
        lf.push_back(nlf);
      }
      at[q+1] += at[q];
    }
    for (size_t e = 0; e < 2*n; ++e) {id[at[t[e]]++] = e;}
    ci.insert(ci.end(), id.begin(), id.end());
    if (D.b1lf[b] >= 0) {++nlf;}
  }
  D.cb.push_back(tg.size());
  co.push_back(ci.size());
  std::vector<int> to(nlf*nt + 1, 0), ti(tg.size());
  for (size_t c = 0; c < tg.size(); ++c) {++to[lf[c]*nt+tg[c]+1];}
  for (size_t q = 1; q < to.size(); ++q) {to[q] += to[q-1];}
  std::vector<int> at(to.begin(), to.end());
  for (size_t c = 0; c < tg.size(); ++c) {ti[at[lf[c]*nt+tg[c]]++] = c;}
  Put(D.rg, "trk_rg", rg); Put(D.co, "trk_co", co); Put(D.ci, "trk_ci", ci);
  Put(D.to, "trk_to", to); Put(D.ti, "trk_ti", ti);
  D.cs1 = DvceArray2D<Real>("trk_cs1", 2, tg.size());
  D.ss = DvceArray2D<Real>("trk_ss", 2, 2*mxs);
  D.ps = DvceArray2D<Real>("trk_ps", 2*kBlk, 2*mxs);
  D.rs = DvceArray2D<Real>("trk_rs", 2, nt);
  D.kl = DvceArray2D<Real>("trk_kl", 2, nt/3);
  D.gr = DvceArray1D<Real>("trk_gr", n1);
  D.sm = DvceArray2D<Real>("trk_sm", TKS_N, n1);
  D.kt = DvceArray2D<Real>("trk_kt", TKS_N, D.nc);
  for (int q = nlf; q > 0; q /= 2) {
    D.hk.push_back(DvceArray2D<Real>("trk_hk", TRK_F, D.nc));
  }
}

//----------------------------------------------------------------------------------------
//! \fn void TrkShellLight
//! \brief batch ib's mean light and what it takes out through the radial faces (less S, as
//! TrkBook), summed over the lanes and over chunks of a target; top: TrkShellTell

void TrkShellLight(TrkData &D, const int ib, const Real top) {
  if (!D.kt.is_allocated()) {return;}
  const int n1 = D.n1, n3 = D.n3, n = 2*(D.bs[ib+1] - D.bs[ib]);
  const TrkCells ce = D.ce;
  const TrkReal tp = top;
  auto q = D.q;
  auto sg = D.sg;
  auto lw = D.lw;
  auto s0 = D.s0;
  auto ps = D.ps, ss = D.ss, cs = D.cs1;
  auto co = D.co, ci = D.ci;
  const size_t sb = D.bs[ib];
  const int c0 = D.hs[D.ic].c0;
  Kokkos::parallel_for("trk_sh_lane", Kokkos::RangePolicy<DevExeSpace>(0, n*kBlk),
  KOKKOS_LAMBDA(const int t) {
    const int e = t/kBlk, b = t % kBlk;
    const TrkSeg g = sg(sb + e/2);
    if (g.c < c0) {return;}
    // (the line's end at the top)
    const bool out = ce.sl(g.c).i == n1 - 1 &&
                     static_cast<int64_t>(sb) + e/2 == ((e & 1) ? s0(g.l) : s0(g.l+1) - 1);
    Real x = 0.0, y = 0.0;
    for (int a = b; a < n3; a += kBlk) {
      const TrkLight v = q(static_cast<size_t>(e)*n3 + a);
      x += v.i;
      y += out ? v.d + (v.s - tp) : v.d;
    }
    ps(2*b,e) = x; ps(2*b+1,e) = y;
  });
  Kokkos::parallel_for("trk_sh_seg", Kokkos::RangePolicy<DevExeSpace>(0, n),
  KOKKOS_LAMBDA(const int e) {
    const TrkSeg g = sg(sb + e/2);
    Real x = 0.0, y = 0.0;
    for (int b = 0; b < kBlk && g.c >= c0; ++b) {x += ps(2*b,e); y += ps(2*b+1,e);}
    ss(0,e) = x*lw(g.l)*g.len/n3;
    ss(1,e) = y*lw(g.l)/n3;
  });
  Kokkos::parallel_for("trk_sh_chunk",
                       Kokkos::RangePolicy<DevExeSpace>(D.cb[ib], D.cb[ib+1]),
  KOKKOS_LAMBDA(const int c) {
    Real x = 0.0, y = 0.0;
    for (unsigned a = co(c); a < co(c+1); ++a) {x += ss(0,ci(a)); y += ss(1,ci(a));}
    cs(0,c) = x; cs(1,c) = y;
  });
}

//----------------------------------------------------------------------------------------
//! \fn void TrkShellTell
//! \brief I0 of all rings, the lines' tallies of it, and the tables kt that TrkClosure
//! subtracts

void TrkShellTell(TrkData &D) {
  if (!D.kt.is_allocated()) {return;}
  const int n1 = D.n1, ic = D.ic, nt = D.ntg, nlf = D.ng/D.nr, nc = D.nc;
  auto cs1 = D.cs1, rs = D.rs, kl = D.kl, kt = D.kt;
  auto to = D.to, ti = D.ti;
  auto tw = D.tw;
  Kokkos::parallel_for("trk_sh_ring", Kokkos::RangePolicy<DevExeSpace>(0, nt),
  KOKKOS_LAMBDA(const int t) {
    for (int r = 0; r < 2; ++r) {
      Real x[kTrkRanks];
      for (int f = 0; f < nlf; ++f) {
        x[f] = 0.0;
        for (int c = to(f*nt+t); c < to(f*nt+t+1); ++c) {x[f] += cs1(r,ti(c));}
      }
      rs(r,t) = TrkTree(x, nlf);
    }
  });
  TreeSum(D, rs);
  auto rf = D.rr;
  // a ring's light at a shell's volume centre and its slope
  Kokkos::parallel_for("trk_sh_light", Kokkos::RangePolicy<DevExeSpace>(0, nt/3),
  KOKKOS_LAMBDA(const int t) {
    const int i = (t/3) % n1;
    Real r[3], v[3];
    bool h[3];
    for (int e = 0; e < 3; ++e) {
      const int j = i + e - 1, y = t + 3*(e - 1);
      h[e] = (j >= ic && j < n1 && (e == 1 || t % 3 < 2));
      h[e] = h[e] && tw(0,y) > 0.0;
      if (!h[e]) {continue;}
      const Real b = rf(j+1) - rf(j), m = 0.5*(rf(j) + rf(j+1)), z = b*b/(12.0*m*m);
      r[e] = m*(1.0 + 2.0*z)/(1.0 + z) + tw(1,y)/tw(0,y);
      v[e] = (rs(0,3*y) + rs(0,3*y+1) + rs(0,3*y+2))/tw(0,y);
    }
    kl(0,t) = kl(1,t) = 0.0;
    if (!h[1]) {return;}
    const int lo = h[0] ? 0 : 1, hi = h[2] ? 2 : 1;
    const Real g = (lo < hi) ? (v[hi] - v[lo])/(r[hi] - r[lo]) : 0.0;
    kl(0,t) = v[1] - g*tw(1,t)/tw(0,t);
    kl(1,t) = g;
  });
  // the lines' tallies of it, leaf by leaf (TrkBook, TrkLeaves: one lane)
  const TrkCells ce = D.ce;
  auto sg = D.sg;
  auto lw = D.lw;
  auto iv = D.iv;
  auto rg = D.rg;
  auto en = D.en, off = D.off;
  const Real w0 = D.w;
  std::vector<int> up;
  for (int b0 = 0, b1; b0 < D.nb; b0 = b1) {
    b1 = b0;
    while (D.b1lf[b1++] < 0) {}
    auto u = D.hk[up.size()];
    Kokkos::deep_copy(u, 0.0);
    for (int b = b0; b < b1; ++b) {
      const size_t sb = D.bs[b], ob = 6*static_cast<size_t>(nc)*b;
      Kokkos::parallel_for("trk_sh_book",
                           Kokkos::RangePolicy<DevExeSpace>(D.hs[ic].c0, nc),
      KOKKOS_LAMBDA(const int c) {
        const int i = ce.sl(c).i;
        const Real wv = w0*iv(c);
        Real m[TRK_F] = {0.0};
        for (unsigned e = off(ob + 6*c); e < off(ob + 6*c + 6); ++e) {
          const int id = en(e), d = id & 1;
          const TrkSeg g = sg(sb + id/2);
          const TrkReal sn = d ? -1.0 : 1.0, n[3] = {sn*g.n[0], sn*g.n[1], sn*g.n[2]};
          const int t = 3*(rg(g.l)*n1 + i) + Way(rf(i), rf(i+1), g.xi, g.len, d);
          const Real x = kl(0,t) + kl(1,t)*Place(rf(i), rf(i+1), g.xi);
          TrkMoments(m, lw(g.l)*g.len*wv*x, n);
        }
        for (int r = 0; r < TRK_F; ++r) {u(r,c) += m[r];}
      });
    }
    int h = 0;
    for (; !up.empty() && up.back() == h; ++h) {
      up.pop_back();
      auto x = D.hk[up.size()], y = D.hk[up.size()+1];
      par_for("trk_sh_leaf", DevExeSpace(), 0, nc - 1, 0, TRK_F - 1,
      KOKKOS_LAMBDA(const int c, const int r) {x(r,c) += y(r,c);});
    }
    up.push_back(h);
  }
  auto u = D.hk[0];
  TreeSum(D, u);
  // the tables: each cell's shape of I0, as uniform light corrects it
  auto iso = D.iso;
  auto ar = D.ar;
  const Real w4 = D.w/(4.0*M_PI);
  auto ex = [=] KOKKOS_FUNCTION(const int q) {   // (uniform light's)
    if (q < TKS_KM) {return (q < 3) ? 1.0/3.0 : 0.0;}
    if (q >= TKS_H) {return (q < TKS_HR) ? ((q < TKS_H + 2) ? 0.25 : -0.25) : 0.0;}
    return (q == TKS_KM || (q >= TKS_KM + 3 && (q - TKS_KM - 3) % 4 == 0)) ? 1.0/6.0 : 0.0;
  };
  auto of = [=] KOKKOS_FUNCTION(const DvceArray2D<Real> &a, const int q, const int c) {
    if (q < TKS_KM) {return a(TRK_K+q,c);}
    if (q < TKS_H) {return a(TRK_KM+q-TKS_KM,c);}
    if (q == TKS_HR) {return a(TRK_HP,c) + a(TRK_HM,c);}
    return a(((q < TKS_H + 2) ? TRK_HP : TRK_HM) + 1 + ((q - TKS_H) & 1),c);
  };
  // the means over the rows; sm(TKS_HR): the two faces' net light over the mean of J
  auto sm = D.sm;
  par_for("trk_sh_mean", DevExeSpace(), ic, n1 - 1, 0, TKS_N - 1,
  KOKKOS_LAMBDA(const int i, const int q) {
    Real a = 0.0, w = 0.0;
    for (int c = ce.sh(i).c0; c < ce.sh(i+1).c0; ++c) {
      const Real j = u(TRK_J,c)/iso(TRK_J,c);
      if (!(j > 0.0)) {continue;}   // (no light of I0: as uniform light, not in the means)
      const Real g = ar(ce.sl(c).r).r0;
      a += g*((q == TKS_R || q == TKS_HR) ? j : of(u, q, c)/j + ex(q) - of(iso, q, c));
      w += g;
    }
    sm(q,i) = (w > 0.0) ? a/w : 0.0;
  });
  auto gr = D.gr;
  Kokkos::parallel_for("trk_sh_flux", Kokkos::RangePolicy<DevExeSpace>(ic, n1),
  KOKKOS_LAMBDA(const int i) {
    Real f = 0.0, s = 0.0;
    for (int hi = 0; hi < 2; ++hi) {   // (out of shell o over the face, less into it)
      const int o = i - 1 + hi;
      for (int e = 0; e < nt/(3*n1); ++e) {
        if (o >= ic) {f += rs(1,3*(3*(e/3*n1 + o) + e % 3) + 2);}
        if (o + 1 < n1) {f -= rs(1,3*(3*(e/3*n1 + o + 1) + e % 3) + 1);}
      }
    }
    for (int c = ce.sh(i).c0; c < ce.sh(i+1).c0; ++c) {
      const TrkArea A = ar(ce.sl(c).r);
      s += A.r0 + A.r1;
    }
    gr(i) = (i > ic && sm(TKS_HR,i) > 0.0) ? w4*f/(s*sm(TKS_HR,i)) : 0.0;
  });
  Kokkos::parallel_for("trk_sh_told", Kokkos::RangePolicy<DevExeSpace>(D.hs[ic].c0, nc),
  KOKKOS_LAMBDA(const int c) {
    const int i = ce.sl(c).i, k = TKS_KM + 3;
    const Real j = u(TRK_J,c)/iso(TRK_J,c);
    if (!(j > 0.0)) {
      for (int q = 0; q < TKS_N; ++q) {kt(q,c) = of(iso, q, c) - ex(q);}
      kt(TKS_R,c) = 1.0;
      return;
    }
    for (int q = 0; q < TKS_N; ++q) {kt(q,c) = of(u, q, c)/j;}
    // (theta and phi alike, no shear)
    auto two = [&](const int a, const int b) {return 0.5*(sm(a,i) + sm(b,i));};
    kt(TKS_K,c) -= sm(TKS_K,i);
    kt(TKS_KM,c) -= sm(TKS_KM,i);
    kt(k,c) -= sm(k,i);
    for (int a = 1; a < 3; ++a) {
      kt(TKS_K+a,c) -= two(TKS_K+1, TKS_K+2);
      kt(k+3*a,c) -= two(k+3, k+6);
      kt(k+4*a,c) -= two(k+4, k+8);
    }
    const Real hm = 0.5*(two(TKS_H, TKS_H+1) - two(TKS_H+2, TKS_H+3));
    for (int q = 0; q < 4; ++q) {kt(TKS_H+q,c) -= (q < 2) ? hm : -hm;}
    kt(TKS_R,c) = sm(TKS_R,i)/j;
    // (the innermost told shell: its lower face is not walked, and it is opaque)
    kt(TKS_HR,c) = (i > ic) ? kt(TKS_HR,c) - gr(i) : of(iso, TKS_HR, c);
  });
}

}  // namespace radvet
