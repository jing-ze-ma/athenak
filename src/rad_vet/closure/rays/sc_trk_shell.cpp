//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_trk_shell.cpp
//! \brief ray_trk: the pressure tensor of the shell-mean light, told exactly.
//!
//! The rows of a shell see the lines of one p (a ring) at places and in directions that
//! differ from row to row, so on a star that is the same in every column the tallied
//! pressure is not: a steady force along theta.  The light behind it is known: I0(p, r,
//! way), the mean of a ring's light over the shell, with its own slope along r (from the
//! means in the shells beside; none for the chords about the ring's lowest point, which go
//! neither in nor out).  The lines tally I0 as they do I, and
//!   K/J = (K/J)[I] - (K/J)[I0] + <(K/J)[I0]>,
//! <> the mean over the rows, with what holds for any I0: K_tt = K_pp, no shear.  A face's
//! stress likewise per its mean light.  The light itself too: what the pressure is made of
//! is the lines' times <m[I0]>/m[I0] (the cell's J that goes with E is not).  The cell's (the
//! face's) own light is the scale: a shadow gets the shape's error off, not the shell's
//! light.  I0 = 1 is the plain correction for uniform light.  The cell's half-range fluxes
//! h+-/J along theta and phi alike (<> one value, both axes and ways): what a thin cell's gas
//! is pushed by (cln_fray), no part of the energy row.  Energy: J and the face fluxes are
//! left alone.  Not told: the first walked shell's inner face (opaque).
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

// a crossing's mean place and its exit's in r, about the cell's volume centre and about the
// middle of its lateral faces (light linear in r: exact for these)
KOKKOS_INLINE_FUNCTION
void Places(const double ra, const double rb, const float *xi, const int d, double &xm,
            double &xx) {
  const double h = rb - ra, m = 0.5*(ra + rb);
  const double rv = m*(1.0 + h*h/(6.0*m*m))/(1.0 + h*h/(12.0*m*m));
  xm = 0.25*h*(static_cast<double>(xi[0]) + xi[3]);
  xx = rv + 0.5*h*xi[d ? 0 : 3] - 2.0*(rb*rb + rb*ra + ra*ra)/(3.0*(rb + ra));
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
  D.ntg = 6*S.nring*n1;
  const int nt = D.ntg, la = D.lr[D.me];
  auto cid = [&](const trk::Seg &g) {
    return D.hs[g.i].c0 + g.j*D.hs[g.i].u + g.dk % D.hs[g.i].u;
  };
  auto tgt = [&](const int ring, const int s, const int d) {
    const trk::Seg &g = S.sg[s];
    return 6*(ring*n1 + g.i) + ((d ? g.xb : g.xf) < 2) +
           2*Way(D.rf[g.i], D.rf[g.i+1], g.xi, S.wl[s]*x[cid(g)], d);
  };
  D.tw = DvceArray2D<double>("trk_tw", 5, nt/2);
  Put(D.rr, "trk_rr", D.rf);
  auto tw = Kokkos::create_mirror_view(D.tw);
  Kokkos::deep_copy(tw, 0.0);
  for (auto &l : S.ln) {
    const double a = l.wd/D.w;
    for (int s = l.s0; s < l.s0 + l.ns; ++s) {
      const trk::Seg &g = S.sg[s];
      const double w = a*S.wl[s]*x[cid(g)];
      for (int d = 0; d < 2; ++d) {
        const int t = tgt(l.ring, s, d);
        double xm, xx;
        Places(D.rf[g.i], D.rf[g.i+1], g.xi, d, xm, xx);
        tw(0,t/2) += w; tw(1,t/2) += w*xm;
        if (t & 1) {
          tw(4,t/2) += a;
        } else {
          tw(2,t/2) += a; tw(3,t/2) += a*xx;
        }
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
  D.kl = DvceArray2D<Real>("trk_kl", 4, nt/2);
  D.sm = DvceArray2D<Real>("trk_sm", TKS_N, n1);
  D.kt = DvceArray2D<Real>("trk_kt", TKS_N, D.nc);
  for (int q = nlf; q > 0; q /= 2) {
    D.hk.push_back(DvceArray2D<Real>("trk_hk", TRK_N, D.nc + D.nld));
  }
}

//----------------------------------------------------------------------------------------
//! \fn void TrkShellLight
//! \brief batch ib's light (TrkData::q), summed over the lanes and over chunks of a target

void TrkShellLight(TrkData &D, const int ib) {
  if (!D.kt.is_allocated()) {return;}
  const int n3 = D.n3, n = 2*(D.bs[ib+1] - D.bs[ib]);
  auto q = D.q;
  auto sg = D.sg;
  auto lw = D.lw;
  auto ps = D.ps, ss = D.ss, cs = D.cs1;
  auto co = D.co, ci = D.ci;
  const size_t sb = D.bs[ib];
  const int c0 = D.hs[D.ic].c0;
  Kokkos::parallel_for("trk_sh_lane", Kokkos::RangePolicy<DevExeSpace>(0, n*kBlk),
  KOKKOS_LAMBDA(const int t) {
    const int e = t/kBlk, b = t % kBlk;
    if (sg(sb + e/2).c < c0) {return;}
    Real x = 0.0, y = 0.0;
    for (int a = b; a < n3; a += kBlk) {
      const TrkLight v = q(static_cast<size_t>(e)*n3 + a);
      x += v.i;
      y += static_cast<Real>(v.d) + v.s;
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
//! \brief I0 of all rings, the lines' tallies of it, and the tables kt that TrkPass and
//! TrkClosure subtract; top: the light entering through the outer face

void TrkShellTell(TrkData &D, const Real top) {
  if (!D.kt.is_allocated()) {return;}
  const int n1 = D.n1, ic = D.ic, nt = D.ntg, nlf = D.ng/D.nr, nc = D.nc, nld = D.nld;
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
  // a ring's light at a shell's volume centre and its slope; the same at the middle of the
  // lateral faces from the exits there; the exits' through the radial faces
  Kokkos::parallel_for("trk_sh_light", Kokkos::RangePolicy<DevExeSpace>(0, nt/2),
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
      v[e] = (rs(0,2*y) + rs(0,2*y+1))/tw(0,y);
    }
    for (int q = 0; q < 4; ++q) {kl(q,t) = 0.0;}
    if (!h[1]) {return;}
    const int lo = h[0] ? 0 : 1, hi = h[2] ? 2 : 1;
    const Real g = (lo < hi) ? (v[hi] - v[lo])/(r[hi] - r[lo]) : 0.0;
    kl(0,t) = v[1] - g*tw(1,t)/tw(0,t);
    kl(1,t) = g;
    if (tw(2,t) > 0.0) {kl(2,t) = (rs(1,2*t) - g*tw(3,t))/tw(2,t);}
    if (tw(4,t) > 0.0) {kl(3,t) = rs(1,2*t+1)/tw(4,t);}
  });
  // the lines' tallies of it, leaf by leaf (TrkBook, TrkLeaves: one lane)
  const TrkCells ce = D.ce;
  auto sg = D.sg;
  auto lw = D.lw;
  auto iv = D.iv;
  auto ro = D.ro;
  auto rg = D.rg;
  auto en = D.en, off = D.off, lof = D.lof, le = D.le;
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
        const TrkSlt pl = ce.sl(c);
        if (off(ob + 6*c) == off(ob + 6*c + 6)) {return;}
        const Real wv = w0*iv(c);
        Real m[TRK_F] = {0.0};
        for (int f = 0; f < 6; ++f) {
          Real I = 0.0, H[3] = {0.0};
          for (unsigned e = off(ob + 6*c + f); e < off(ob + 6*c + f + 1); ++e) {
            const int id = en(e), d = id & 1;
            const TrkSeg g = sg(sb + id/2);
            const TrkReal sn = d ? -1.0 : 1.0, n[3] = {sn*g.n[0], sn*g.n[1], sn*g.n[2]};
            double xm, xx;
            Places(rf(pl.i), rf(pl.i+1), g.xi, d, xm, xx);
            const int t = 3*(rg(g.l)*n1 + pl.i) + Way(rf(pl.i), rf(pl.i+1), g.xi, g.len, d);
            TrkMoments(m, lw(g.l)*g.len*wv*(kl(0,t) + kl(1,t)*xm), n);
            const Real w = lw(g.l)*((f < 2) ? kl(3,t) : kl(2,t) + kl(1,t)*xx);
            I += w;
            for (int r = 0; r < 3; ++r) {H[r] += w*n[r];}
          }
          u(TRK_F+5*f+1,c) += I;
          for (int r = 0; r < 3; ++r) {
            const int y = 9*(f - 2) + 3*r;
            u(TRK_F+5*f+2+r,c) += (f < 2) ? H[r] :
                ro(y,pl.o)*H[0] + ro(y+1,pl.o)*H[1] + ro(y+2,pl.o)*H[2];
          }
        }
        for (int r = 0; r < TRK_F; ++r) {u(r,c) += m[r];}
      });
      if (nld == 0) {continue;}
      const size_t ol = static_cast<size_t>(nld)*b;
      Kokkos::parallel_for("trk_sh_land", Kokkos::RangePolicy<DevExeSpace>(0, nld),
      KOKKOS_LAMBDA(const int z) {
        for (unsigned e = lof(ol+z); e < lof(ol+z+1); ++e) {
          const int id = le(e), d = id & 1;
          const TrkSeg g = sg(d ? sb + id/2 - 1 : sb + id/2 + 1), o = sg(sb + id/2);
          const int i = ce.sl(o.c).i;
          if (i < ic) {continue;}
          const int t = 3*(rg(o.l)*n1 + i) + Way(rf(i), rf(i+1), o.xi, o.len, d);
          const Real w = lw(g.l)*kl(3,t);
          u(TRK_F+1,nc+z) += w;
          for (int r = 0; r < 3; ++r) {u(TRK_F+2+r,nc+z) += w*(d ? -g.n[r] : g.n[r]);}
        }
      });
    }
    int h = 0;
    for (; !up.empty() && up.back() == h; ++h) {
      up.pop_back();
      auto x = D.hk[up.size()], y = D.hk[up.size()+1];
      par_for("trk_sh_leaf", DevExeSpace(), 0, nc + nld - 1, 0, TRK_N - 1,
      KOKKOS_LAMBDA(const int c, const int r) {x(r,c) += y(r,c);});
    }
    up.push_back(h);
  }
  auto u = D.hk[0];
  TreeSum(D, u);
  // the tables: each cell's shape of I0, and each face's, as uniform light corrects them
  auto iso = D.iso, bis = D.biso;
  auto ar = D.ar;
  const int wt0 = D.wt[0], wt1 = D.wt[1], nct = D.nct, n = D.n3;
  const bool x1 = D.mir[1];
  const Real w4 = D.w/(4.0*M_PI);
  auto ex = [=] KOKKOS_FUNCTION(const int q) {   // (uniform light's)
    if (q < TKS_KM) {return (q < 3) ? 1.0/3.0 : 0.0;}
    return (q == TKS_KM || (q >= TKS_KM + 3 && (q - TKS_KM - 3) % 4 == 0)) ? 1.0/6.0 : 0.0;
  };
  auto hs = [=] KOKKOS_FUNCTION(const int q) {   // (h+-'s tallies)
    return ((q < 2) ? TRK_HP : TRK_HM) + 1 + (q & 1);
  };
  Kokkos::parallel_for("trk_sh_shape", Kokkos::RangePolicy<DevExeSpace>(0, nc),
  KOKKOS_LAMBDA(const int c) {
    for (int q = 0; q < TKS_N; ++q) {kt(q,c) = 0.0;}
    const TrkSlt s = ce.sl(c);
    if (s.i < ic) {return;}
    // (no light of I0 in the cell, at the face: as uniform light, and not in the means)
    const bool lit = u(TRK_J,c) > 0.0;
    for (int q = 0; q < TKS_F; ++q) {
      const int v = (q < TKS_KM) ? TRK_K + q : TRK_KM + q - TKS_KM;
      kt(q,c) = lit ? u(v,c)*(iso(TRK_J,c)/u(TRK_J,c)) : iso(v,c) - ex(q);
    }
    kt(TKS_R,c) = lit ? u(TRK_J,c)/iso(TRK_J,c) : 0.0;
    for (int q = 0; q < 4; ++q) {
      const int v = hs(q);
      kt(TKS_H+q,c) = lit ? u(v,c)*(iso(TRK_J,c)/u(TRK_J,c)) :
                            iso(v,c) - ((q < 2) ? 0.25 : -0.25);
    }
    const TrkShell sh = ce.sh(s.i);
    const TrkArea A = ar(s.r);
    for (int f = 0; f < 5; ++f) {
      const int dir = f/2, hi = f % 2, ii = s.i + ((dir == 0) ? 2*hi - 1 : 0);
      if (ii < ic) {continue;}
      int o = -1;   // the slot across; none: the mesh's outer face
      if (dir == 0 && ii < n1) {
        const int no = ce.sh(ii).n2;
        if (no > sh.n2) {continue;}   // (the coarser side: LayerBV::FixFlux)
        o = (no < sh.n2) ? nc + sh.ld[hi] + c - sh.c0 : ce.At(ii, s.j, s.k)/n;
      } else if (dir > 0) {
        const TrkCol q = TrkAcross(s.j + (dir == 1)*(2*hi - 1), s.k - (dir == 2), sh.n2,
                                   sh.n3, wt0, wt1);
        o = ce.At(s.i, q.j, q.k)/n;
      }
      // (a mirror: the cell's own light back, turned)
      const bool mr = (dir == 1 && ((s.j == 0 && !hi && wt0 == 1) ||
                                    (s.j == sh.n2 - 1 && hi && wt1 == 1))) ||
                      (dir == 0 && s.i == n1 - 1 && hi && x1);
      Real y[2][5];
      for (int k = 0; k < 2; ++k) {
        for (int r = 1; r < 5; ++r) {
          auto at = [&](const int g, const int z) {
            if (z >= nc) {return k ? u(TRK_F+r,z) : bis(r,nct+z-nc);}
            return k ? u(TRK_F+5*g+r,z) : iso(TRK_F+5*g+r,z);
          };
          const Real own = at(f, c), t = (r == 1) ? 1.0 : -1.0;
          const Real ac = mr ? ((r == 2 + dir) ? -own : own) :
                          ((o >= 0) ? at(f ^ 1, o) :
                                      ((k ? top : 1.0)*t*iso(TRK_F+5*f+r,c)));
          // (the outer face: the entering light mirrors the exits, t t = 1)
          y[k][r] = hi ? own + t*ac : ac + t*own;
        }
      }
      const Real sf = (dir == 0) ? (hi ? A.r1 : A.r0) :
                      ((dir == 1) ? (hi ? A.t1 : A.t0) : static_cast<Real>(A.p));
      // (the axis; a face no line leaves through)
      if (!(sf > 1.0e-12*A.r0 && y[0][1] > 0.0)) {continue;}
      if (!(y[1][1] > 0.0)) {
        for (int r = 0; r < 3; ++r) {
          kt(TKS_F+4*f+r,c) = w4/sf*y[0][2+r] - ((r == dir) ? 1.0/3.0 : 0.0);
        }
        continue;
      }
      const Real m = y[1][1]/y[0][1];
      for (int r = 0; r < 3; ++r) {kt(TKS_F+4*f+r,c) = w4/sf*y[1][2+r]/m;}
      kt(TKS_F+4*f+3,c) = m;
      for (int r = 0; r < 3; ++r) {
        kt(TKS_P+3*f+r,c) = w4/sf*(y[1][2+r]/m - y[0][2+r]) + ((r == dir) ? 1.0/3.0 : 0.0);
      }
    }
  });
  // the means over the rows
  auto sm = D.sm;
  par_for("trk_sh_mean", DevExeSpace(), 0, n1 - 1, 0, TKS_N - 1,
  KOKKOS_LAMBDA(const int i, const int q) {
    Real a = 0.0, w = 0.0;
    for (int c = ce.sh(i).c0; c < ce.sh(i+1).c0; ++c) {
      const TrkArea A = ar(ce.sl(c).r);
      Real v = kt(q,c), g = A.r0;
      if (q < TKS_F) {
        const int s = (q < TKS_KM) ? TRK_K + q : TRK_KM + q - TKS_KM;
        v += ex(q) - iso(s,c);
        if (!(u(TRK_J,c) > 0.0)) {g = 0.0;}
      } else if (q == TKS_R) {
        if (!(v > 0.0)) {g = 0.0;}
      } else if (q >= TKS_H) {
        v += ((q < TKS_H + 2) ? 0.25 : -0.25) - iso(hs(q-TKS_H),c);
        if (!(u(TRK_J,c) > 0.0)) {g = 0.0;}
      } else {
        const int f = (q < TKS_P) ? (q - TKS_F)/4 : (q - TKS_P)/3;
        if (f > 1) {g = (f == 2) ? A.t0 : ((f == 3) ? A.t1 : A.p);}
        if (!(kt(TKS_F+4*f+3,c) > 0.0)) {g = 0.0;}
      }
      a += g*v;
      w += g;
    }
    sm(q,i) = (w > 0.0) ? a/w : 0.0;
  });
  // theta and phi alike, no shear: what the lines add to I0, and the share of a face's light
  Kokkos::parallel_for("trk_sh_told", Kokkos::RangePolicy<DevExeSpace>(D.hs[ic].c0, nc),
  KOKKOS_LAMBDA(const int c) {
    const int i = ce.sl(c).i, k = TKS_KM + 3;
    auto two = [&](const int a, const int b) {return 0.5*(sm(a,i) + sm(b,i));};
    const bool lit = u(TRK_J,c) > 0.0;
    if (lit) {
      kt(TKS_K,c) -= sm(TKS_K,i);
      kt(TKS_KM,c) -= sm(TKS_KM,i);
      kt(k,c) -= sm(k,i);
    }
    kt(TKS_R,c) = lit ? sm(TKS_R,i)/kt(TKS_R,c) : 1.0;
    const Real hm = 0.25*((sm(TKS_H,i) + sm(TKS_H+1,i)) - (sm(TKS_H+2,i) + sm(TKS_H+3,i)));
    for (int q = 0; q < 4 && lit; ++q) {kt(TKS_H+q,c) -= (q < 2) ? hm : -hm;}
    for (int a = 1; a < 3 && lit; ++a) {
      kt(TKS_K+a,c) -= two(TKS_K+1, TKS_K+2);
      kt(k+3*a,c) -= two(k+3, k+6);
      kt(k+4*a,c) -= two(k+4, k+8);
    }
    for (int f = 0; f < 5; ++f) {
      const int q = TKS_F + 4*f;
      if (!(kt(q+3,c) > 0.0)) {
        kt(q+3,c) = 1.0;
        continue;
      }
      kt(q+f/2,c) -= (f < 2) ? sm(TKS_P+3*f,i) : two(TKS_P+3*2+1, TKS_P+3*4+2);
      kt(q+3,c) = sm(q+3,i)/kt(q+3,c);
    }
  });
}

}  // namespace radvet
