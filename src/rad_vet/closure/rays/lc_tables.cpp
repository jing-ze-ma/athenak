//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file lc_tables.cpp
//! \brief the tables of the own lines on the device (LcSetup's second half): volumes
//! and places of the cells, frames of their faces, crossings and exits, the store's
//! sizes, and uniform light by the same lines.  Where the geometry enters:
//! LcSetVolumes, LcSetFrames
//!
//!  called from: rays/lc_setup.cpp
//!  calls into: rays/lc_ranks.cpp (LcTreeHost), rays/lc_batches.cpp (LcRanges),
//!  rays/lc_memory.cpp, rays/lc_pass.cpp (LcLeaves) and others

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <memory>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/lc_data.hpp"
#include "rad_vet/closure/rays/lc_made.hpp"
#include "rad_vet/closure/rays/lc_ranks.hpp"

namespace radvet {

namespace {

// the beams (ImplBeamInit) on the lines of their directions: the light a line starts
// with, from the share of its own strip of the bottom face inside the beam's x2 patch.
// Layers: a line starts in each of the finest layer's columns, f of them in a cell of the
// bottom, and its strip is one such column wide (one of the cell's width made a beam f
// columns wider)
void LcBeams(LcData &D, const std::vector<lc::Line> &ln, const Mesh *pm,
             const std::vector<std::array<Real, 5>> &bt,
             const int m2, const int m3) {   // (m2 m3: lines a direction)
  if (bt.empty()) {return;}
  const int nl = D.lr[D.me+1] - D.lr[D.me], n3 = D.n3, la = D.lr[D.me];
  const int f = pm->LayF(0), per = m2*m3;
  D.bm = DvceArray2D<LcReal>("lc_bm", nl, n3);
  auto bm = D.bm;
  auto s0 = D.s0;
  auto sg = D.sg;
  const LcCells ce = D.ce;
  const LcStep<LC_CART> st = LcLaneStep<LC_CART>(D);
  const int n2 = pm->mesh_indcs.nx2;
  const Real xa = pm->mesh_size.x2min, dx = (pm->mesh_size.x2max - xa)/n2;
  const bool wr = (pm->mesh_bcs[BoundaryFace::inner_x2] == BoundaryFlag::periodic);
  std::vector<int> cs(nl);   // (its column in the cell)
  for (int l = 0; l < nl; ++l) {cs[l] = ((ln[la+l].id % per)/m3) % f;}
  DvceArray1D<int> c;
  Put(c, "lc_bmc", cs);
  for (const auto &b : bt) {
    std::vector<int> on(nl);
    for (int l = 0; l < nl; ++l) {on[l] = (ln[la+l].id/per == static_cast<int>(b[0]));}
    DvceArray1D<int> o;
    Put(o, "lc_bmo", on);
    const Real in = b[1], y0 = b[2] - xa, y1 = b[3] - xa, p = b[4];
    par_for("lc_beam", DevExeSpace(), 0, nl - 1, 0, n3 - 1,
    KOKKOS_LAMBDA(const int l, const int a) {
      if (!o(l)) {return;}
      const LcSeg g = sg(s0(l));
      const int64_t t = static_cast<int64_t>(g.c)*n3 + st.To(a, g.dk);
      if (ce.Off(ce.Pos(t))) {return;}
      bm(l,a) += in*lc::BeamShare(ce.Mesh(t).j*f + c(l), n2, dx, wr, p, y0, y1);
    });
  }
}

}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcSetVolumes
//! \brief the volume, areas and places of the cells, and what of them the lines sample

void RadiationVet::LcSetVolumes(LcMade &H) {
  LcData &D = *lcs;
  const int nc = D.nc;
  const bool cub = H.cub, box = H.box;
  const int n1 = H.n1, nrw = H.nrw, lf0 = H.lf0, nlf = H.nlf, la = H.la;
  auto &M = H.M;
  auto &sl = H.sl;
  auto &S = H.S;
  // the volume the lines sample, line by line in one order on any number of ranks: rank
  // after rank adds its own
  // LcPlace's sums, leaf by leaf (each on its rank), then the leaves' in their order.  A
  // thread takes the cells of its own: every sum in the lines' order
  const size_t np = 4*LC_PN*static_cast<size_t>(nc);
  std::vector<std::vector<double>> pf(nlf, std::vector<double>(np, 0.0));
  const int nth = H.nth;
  lc::Team(nth, [&](const int t) {
    for (int f = 0; f < nlf; ++f) {
      for (int l = H.lf[lf0+f] - la; l < H.lf[lf0+f+1] - la; ++l) {
        for (int64_t s = S.ln[l].s0; s < S.ln[l].s0 + S.ln[l].ns; ++s) {
          const lc::Seg &g = S.sg[s];
          if (Cid(D, g) % nth != t) {continue;}
          const double w = 2.0*S.ln[l].wd*S.wl[s];
          double x[3];   // (the middle, by the digits of the tallies' record)
          for (int a = 0; a < 3; ++a) {
            x[a] = 0.5*(static_cast<float>(g.xi[a]) + static_cast<float>(g.xi[3+a]));
          }
          double *q = &pf[f][4*LC_PN*static_cast<size_t>(Cid(D, g))];
          LcProducts(g.n, LC_PM, [&](const int e, const Real y, int, int, int) {
            const double z = w*y;
            q[4*e] += z;
            for (int a = 0; a < 3; ++a) {q[4*e+1+a] += z*x[a];}
          });
        }
      }
    }
  });
  auto &vs = H.vs;   // (the volumes, then those)
  vs.assign(nc + np, 0.0);
#if MPI_PARALLEL_ENABLED
  if (D.me > 0) {
    MPI_Recv(vs.data(), vs.size(), MPI_DOUBLE, D.me - 1, 0, MPI_COMM_WORLD,
             MPI_STATUS_IGNORE);
  }
#endif
  for (auto &l : S.ln) {
    for (int64_t s = l.s0; s < l.s0 + l.ns; ++s) {
      vs[Cid(D, S.sg[s])] += 2.0*l.wd*S.wl[s];
    }
  }
  for (auto &p : pf) {
    for (size_t i = 0; i < np; ++i) {vs[nc+i] += p[i];}
  }
#if MPI_PARALLEL_ENABLED
  if (D.me + 1 < D.nr) {
    MPI_Send(vs.data(), vs.size(), MPI_DOUBLE, D.me + 1, 0, MPI_COMM_WORLD);
  }
  if (D.nr > 1) {MPI_Bcast(vs.data(), vs.size(), MPI_DOUBLE, D.nr - 1, MPI_COMM_WORLD);}
#endif
  std::vector<LcReal> hr(D.n1);
  std::vector<LcReal> iv(nc);
  auto &vt = H.vt;
  vt.assign(nc, 0.0);
  std::vector<LcArea> ar(nrw);
  double &r0 = H.r0, &r1 = H.r1;
  // (cs: the arc of a cell's face t between its edges a and b)
  auto arc = [](const double t, const double a, const double b) {
    const double q = 1.0/sqrt(1.0 + t*t);
    return atan(b*q) - atan(a*q);
  };
  for (int i = 0; i < n1; ++i) {
    const double ra = D.rf[i], rb = D.rf[i+1], h = 0.5*(rb - ra)*(rb + ra);
    const int F = M.F(i);
    hr[i] = rb - ra;
    for (int c = D.hs[i].c0; c < D.hs[i+1].c0; ++c) {
      const int j0 = sl[c].j*F, j1 = j0 + F;
      double dc, dp;   // (their product: the solid angle)
      if (cub) {
        const int k0 = sl[c].k*F, k1 = k0 + F;
        const double *x = H.Mc.tn.data();
        dc = H.Mc.Solid(j0, sl[c].k*F, F);
        dp = 1.0;
        ar[sl[c].r] = {SQR(ra)*dc,
                       SQR(rb)*dc,
                       h*arc(x[j0], x[k0], x[k1]),
                       h*arc(x[j1], x[k0], x[k1]),
                       h*arc(x[k0], x[j0], x[j1]),
                       h*arc(x[k1], x[j0], x[j1])};
      } else if (box) {
        dc = M.dt*F;
        dp = M.dp*H.F3(F);
        const double w = rb - ra;
        ar[sl[c].r] = {dc*dp, dc*dp, w*dp, w*dp, w*dc, w*dc};
      } else {
        dc = M.cf[j0] - M.cf[j1];
        dp = M.dp*F;
        ar[sl[c].r] = {SQR(D.rf[i])*dc*dp, SQR(D.rf[i+1])*dc*dp, h*sin(D.tf[j0])*dp,
                       h*sin(D.tf[j1])*dp, h*(M.dt*F), h*(M.dt*F)};
      }
      vt[c] = box ? 4.0*M_PI*dc*dp*(rb - ra) :
                    4.0*M_PI*dc*dp*(rb - ra)*(rb*rb + rb*ra + ra*ra)/3.0;
      if (!(vs[c] > 0.0)) {LcFatal("a cell without a line: a finer set (ray_lc_n)");}
      iv[c] = 1.0/vt[c];   // (the crossings' lengths are scaled to it, below)
      r0 = std::min(r0, vs[c]/vt[c]);
      r1 = std::max(r1, vs[c]/vt[c]);
    }
  }
  Put(D.ar, "lc_ar", ar);
  Put(D.iv, "lc_iv", iv); Put(D.hr, "lc_hr", hr);
  Put(D.fv, "lc_fv", std::vector<Real>(vs.begin(), vs.begin() + nc));
  {
    D.pl.t = DvceArray2D<Real>("lc_pl", 4*LC_PN, nc);
    auto h = Kokkos::create_mirror_view(D.pl.t);
    const double one[3] = {1.0, 1.0, 1.0};
    LcProducts(one, LC_PM, [&](const int e, const Real, int i, int j, int k) {
      const Real q = LcFactor(i, j, k);
      for (int c = 0; c < nc; ++c) {
        for (int a = 0; a < 4; ++a) {
          h(4*e+a,c) = q*(vs[nc + 4*(LC_PN*static_cast<size_t>(c) + e) + a]/vs[c]);
        }
      }
    });
    Kokkos::deep_copy(D.pl.t, h);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcSetFrames
//! \brief a direction's components in the frames of a cell's faces

void RadiationVet::LcSetFrames(LcMade &H) {
  LcData &D = *lcs;
  const bool cub = H.cub, box = H.box;
  const int n1 = H.n1, n2 = H.n2, nro = H.nro;
  auto &M = H.M;
  auto &Mc = H.Mc;
  auto &sl = H.sl;
  auto &fr = H.fr;
  // a direction's components in the frame at the middle of a lateral face, from those at
  // the cell's centre
  D.ro = DvceArray2D<LcReal>("lc_ro", 36, nro);
  auto ro = Kokkos::create_mirror_view(D.ro);
  if (cub) {
    D.fr = DvceArray2D<Real>("lc_fr", 45, nro);
    D.ne = DvceArray2D<LcReal>("lc_nu", 2, nro);
  }
  auto frh = Kokkos::create_mirror_view(D.fr);
  // (LcAtPlace: what r turns by, along the frame's two level axes, a half cell either
  // way)
  D.tn = DvceArray2D<LcReal>("lc_tn", 4, nro);
  auto tnh = Kokkos::create_mirror_view(D.tn);
  Kokkos::deep_copy(tnh, 0.0);
  auto nuh = Kokkos::create_mirror_view(D.ne);
  for (int i = 0; i < n1 && cub; ++i) {
    const int F = M.F(i);
    if (i > 0 && F == M.F(i-1)) {continue;}
    for (int c = D.hs[i].c0; c < D.hs[i+1].c0; ++c) {
      const int o = sl[c].o;
      double e[6][3][3];   // (the cell's, -, faces 2 .. 5)
      for (int f : {0, 2, 3, 4, 5}) {
        Mc.Frame(f, sl[c].j, sl[c].k, F, e[f]);
        for (int a = 0; a < 9; ++a) {frh(9*(f ? f - 1 : 0) + a,o) = e[f][a/3][a%3];}
        for (int a = 0; a < 9 && f > 0; ++a) {
          const double *x = e[f][a/3], *y = e[0][a%3];
          ro(9*(f-2)+a,o) = x[0]*y[0] + x[1]*y[1] + x[2]*y[2];
        }
      }
      const double *z = e[0][0], at[2] = {atan2(z[0], z[2]), atan2(z[1], z[2])};
      for (int d = 0; d < 2; ++d) {
        double v[3] = {0.0, 0.0, 0.0};   // (d r/d xi, d r/d eta there)
        for (int y = -1; y < 2; y += 2) {
          const double t0 = tan(at[0] + (d == 0 ? y*1.0e-4 : 0.0));
          const double t1 = tan(at[1] + (d == 1 ? y*1.0e-4 : 0.0));
          const double w = y/(2.0e-4*sqrt(1.0 + t0*t0 + t1*t1));
          v[0] += w*t0; v[1] += w*t1; v[2] += w;
        }
        for (int a = 0; a < 2; ++a) {
          const double *y = e[0][1+a];
          tnh(2*d+a,o) = 0.5*Mc.h*F*(v[0]*y[0] + v[1]*y[1] + v[2]*y[2]);
        }
      }
      const double q = Mc.h*F*(sl[c].k + 0.5), n[3] = {0.0, cos(q), -sin(q)};
      for (int a = 0; a < 2; ++a) {
        const double *y = e[0][1+a];
        nuh(a,o) = y[1]*n[1] + y[2]*n[2];
      }
    }
  }
  if (cub) {Kokkos::deep_copy(D.fr, frh); Kokkos::deep_copy(D.ne, nuh);}
  for (int o = 0; o < nro && box; ++o) {   // (one frame)
    for (int q = 0; q < 36; ++q) {ro(q,o) = (q % 9 % 4 == 0) ? 1.0 : 0.0;}
  }
  for (int o = 0; o < nro && !cub && !box; ++o) {
    auto frame = [](const double t, const double p, double (&e)[3][3]) {
      const double st = sin(t), ct = cos(t), sp = sin(p), cp = cos(p);
      const double x[3][3] = {{st*cp, st*sp, ct}, {ct*cp, ct*sp, -st}, {-sp, cp, 0.0}};
      for (int a = 0; a < 9; ++a) {e[a/3][a%3] = x[a/3][a%3];}
    };
    int F = 1;
    for (int q : H.lof) {if (o >= fr[q] && o < fr[q] + n2/q) {F = q;}}
    const double t0 = D.tf[(o - fr[F])*F], t1 = D.tf[(o - fr[F])*F + F], hp = 0.5*M.dp*F;
    const double tv = lc::ThetaV(t0, t1);
    const double at[4][2] = {{t0, 0.0}, {t1, 0.0}, {tv, -hp}, {tv, hp}};
    double e0[3][3], e1[3][3];
    frame(tv, 0.0, e0);
    tnh(0,o) = 0.5*(t1 - t0);
    tnh(3,o) = sin(tv)*hp;
    for (int f = 0; f < 4; ++f) {
      frame(at[f][0], at[f][1], e1);
      for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
          ro(9*f+3*a+b,o) = e1[a][0]*e0[b][0] + e1[a][1]*e0[b][1] + e1[a][2]*e0[b][2];
        }
      }
    }
  }
  Kokkos::deep_copy(D.ro, ro);
  Kokkos::deep_copy(D.tn, tnh);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcSetCrossings
//! \brief the ends' mirrors; this rank's crossings and where each one's light goes

void RadiationVet::LcSetCrossings(LcMade &H) {
  LcData &D = *lcs;
  const int nc = D.nc;
  const bool cub = H.cub, box = H.box;
  const int n1 = H.n1, lf0 = H.lf0, nlf = H.nlf, la = H.la, nl = H.nl, no = H.no;
  const size_t nw = H.nw, ns = H.ns;
  auto &S = H.S;
  for (int f = 0; f <= nlf; ++f) {D.lf.push_back(H.lf[lf0 + f] - la);}
  D.mir[0] = (ibc_x1min == VET_IBC_REFLECT);
  D.mir[1] = (ibc_x1max == VET_IBC_REFLECT);
  D.fb = (ibc_x1min == VET_IBC_FLUX && D.i0 == 0);   // (above it they start in opaque gas)
  D.fl = iflux_x1min/c_light;
  if (box && vet_x1per) {
    D.per = D.mir[0] = D.mir[1] = true;
    if (H.M.F(0) != H.M.F(n1-1)) {LcFatal("a periodic x1: both ends of one layer");}
  }
  LcMirrors(D, H.all, H.Mb);
  // the lines' deepest shells, and the places of their crossings (LcSeg)
  auto &tu = H.tu, &tv = H.tv;
  tu.resize(nl);
  tv.resize(nl);
  for (int l = 0; l < nl; ++l) {
    const int a = S.ln[l].s0 + no, b = a + S.ln[l].ns;
    auto sh = [&](const int s) {return S.sg[s-no].i;};
    int u = a, v = a;
    if (!S.ln[l].core) {
      for (int s = a; s < b; ++s) {u = (sh(s) < sh(u)) ? s : u;}
      for (v = u; v < b && sh(v) == sh(u); ) {++v;}
    }
    tu[l] = u; tv[l] = v;
    for (int s = a; s + 1 < b; ++s) {
      if ((s + 1 < v && s + 1 <= u) ? sh(s+1) > sh(s) : (s + 1 >= v && sh(s+1) < sh(s))) {
        LcFatal("a line that turns twice");
      }
    }
  }
  Put(D.tu, "lc_tu", tu); Put(D.tv, "lc_tv", tv);
  auto &sg = H.sg;
  auto &off = H.off;
  sg = Room(D.sg, "lc_sg", ns);
  for (int s = 0; s < no; ++s) {sg(s) = LcSeg{};}
  off.assign(12*static_cast<size_t>(nc)*nlf + 1, 0);
  // (a way's part and exit face)
  auto key = [&](const int f, const int l, const size_t s, const int d) {
    const lc::Seg &g = S.sg[s-no];
    const int go = d ? static_cast<int>(s) < tv[l] : static_cast<int>(s) >= tu[l];
    const int x = d ? g.xb : g.xf;
    if (x == (go ? 0 : 1)) {
      LcFatal(
          "light inwards through an r+ face, or outwards through "
          "an r- face");
    }
    return (static_cast<size_t>(nc)*(2*f + go) + Cid(D, g))*6 + x;
  };
  // (each thread some lines; then every way's place, each thread some of the keys, by
  // blocks of them, in the lines' order)
  const int nth = H.nth;
  auto lines = [&](const auto &g) {   // g(leaf, line, its crossings from a to b)
    lc::Team(nth, [&](const int t) {
      for (int f = 0; f < nlf; ++f) {
        for (int l = D.lf[f]; l < D.lf[f+1]; ++l) {
          if (l % nth == t) {g(f, l, S.ln[l].s0 + no, S.ln[l].s0 + no + S.ln[l].ns);}
        }
      }
    });
  };
  std::unique_ptr<size_t[]> ks(new size_t[2*nw]);
  auto keys = [&](const auto &g) {   // g(crossing and way, its key)
    lc::Team(nth, [&](const int t) {
      for (size_t q = 0; q < 2*nw; ++q) {
        if ((ks[q] >> 10) % nth == static_cast<size_t>(t)) {g(q, ks[q]);}
      }
    });
  };
  lines([&](const int f, const int l, const size_t a, const size_t b) {
    for (size_t s = a; s < b; ++s) {
      const lc::Seg &g = S.sg[s-no];
      LcSeg &o = sg(s);
      for (int d = 0; d < 2; ++d) {ks[2*(s-no)+d] = key(f, l, s, d);}
      o.l = l;
      // (one scale per cell, so that its crossings sample its true volume)
      o.c = Cid(D, g); o.len = S.wl[s-no]*(H.vt[Cid(D, g)]/H.vs[Cid(D, g)]);
      o.dk = g.dk;
      for (int c = 0; c < 3; ++c) {o.n[c] = g.n[c];}
      for (int c = 0; c < 6; ++c) {o.xi[c] = g.xi[c];}
    }
  });
  keys([&](const size_t, const size_t k) {++off[k+1];});
  for (size_t q = 1; q < off.size(); ++q) {off[q] += off[q-1];}
  const bool tab = cub ? LcStep<LC_CS>::rec : LcStep<LC_SP>::rec;   // (box: as sp)
  {
    std::vector<unsigned> at(off.begin(), off.end() - 1);
    auto rc = Room(D.rc, "lc_rc", tab ? 2*nw : 0);
    auto rw = Room(D.rw, "lc_rw", tab ? 2*nw : 0);
    auto sx = Room(D.sx, "lc_sx", tab ? 0 : 2*nw);
    auto fm = Room(D.fm, "lc_fm", H.box ? 0 : 2*nw);
    const auto &rf = cub ? H.Mc.rf : H.M.rf;
    keys([&](const size_t q, const size_t k) {
      const unsigned e = at[k]++;
      (q % 2 ? sg(no + q/2).e1 : sg(no + q/2).e0) = e;
    });
    lines([&](const int, const int l, const size_t a, const size_t b) {
      for (size_t s = a; s < b; ++s) {
        const LcSeg &g = sg(s);
        for (int d = 0; d < 2; ++d) {
          const unsigned e = d ? g.e1 : g.e0;
          const lc::Seg &h = S.sg[s-no];
          const int x = d ? h.xb : h.xf;
          if (!H.box) {
            fm(e) = (x > 1) ? 0.0 : (x ? 1 : -1)*lc::FaceCosine(S.ln[l], rf[h.i+x]);
          }
          if (!tab) {sx(e) = 2*s + d; continue;}
          LcRec &r = rc(e);
          const float z = d ? -1.0f : 1.0f;
          rw(e) = static_cast<LcReal>(S.ln[l].wd/D.w);
          r.wl = rw(e)*g.len;
          for (int c = 0; c < 3; ++c) {r.n[c] = z*g.n[c]; r.x[c] = g.xi[c] + g.xi[c+3];}
        }
      }
    });
    Kokkos::deep_copy(D.rc, rc); Kokkos::deep_copy(D.rw, rw); Kokkos::deep_copy(D.sx, sx);
    Kokkos::deep_copy(D.fm, fm);
  }
  // (places in two neighbour shells: the smallest store, LcRanges)
  size_t &mxs = H.mxs;
  for (int f = 0; f < 2*nlf; ++f) {
    for (int i = 0; i <= n1; ++i) {
      D.pe.push_back(
          off[6*static_cast<size_t>(nc)*f + 6*static_cast<size_t>(D.hs[i].c0)]);
      if (i > 0) {
        const size_t q = D.pe.size() - 1;
        mxs = std::max(mxs, static_cast<size_t>(D.pe[q] - D.pe[i > 1 ? q - 2 : q - 1]));
      }
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcSetLayers
//! \brief the exits that enter a finer cell, by the slot they land in

void RadiationVet::LcSetLayers(LcMade &H) {
  LcData &D = *lcs;
  const int n1 = H.n1, nlf = H.nlf, no = H.no;
  auto &S = H.S;
  if (D.nld > 0) {   // the exits that enter a finer cell, by the slot they land in
    std::vector<int> ldi(D.nld);
    for (int i = 0; i < n1; ++i) {
      for (int f = 0; f < 2; ++f) {
        for (int z = 0; z < D.hs[i+1].c0 - D.hs[i].c0 && D.hs[i].ld[f] >= 0; ++z) {
          ldi[D.hs[i].ld[f]+z] = 2*i + f;
        }
      }
    }
    std::vector<unsigned> lo(static_cast<size_t>(D.nld)*nlf + 1, 0);
    std::vector<std::array<size_t, 3>> x;   // (leaf and slot, exit, where it enters)
    for (int f = 0; f < nlf; ++f) {
      for (int l = D.lf[f]; l < D.lf[f+1]; ++l) {
        const size_t a = S.ln[l].s0 + no, b = a + S.ln[l].ns;
        for (size_t s = a; s < b; ++s) {
          for (int d = 0; d < 2; ++d) {
            if (d ? s == a : s + 1 == b) {continue;}
            const lc::Seg &g = S.sg[s-no], &h = S.sg[s-no+1-2*d];
            if (H.M.F(h.i) >= H.M.F(g.i)) {continue;}
            const int z = D.hs[h.i].ld[h.i < g.i] + Cid(D, h) - D.hs[h.i].c0;
            x.push_back({static_cast<size_t>(D.nld)*f + z, d ? H.sg(s).e1 : H.sg(s).e0,
                         2*(s + 1 - 2*d) + d});
          }
        }
      }
    }
    std::stable_sort(x.begin(), x.end(), [](const std::array<size_t, 3> &a,
                     const std::array<size_t, 3> &b) {return a[0] < b[0];});
    D.le = DvceArray2D<unsigned>("lc_le", std::max<size_t>(x.size(), 1), 2);
    auto le = Kokkos::create_mirror_view(D.le);
    for (size_t q = 0; q < x.size(); ++q) {
      ++lo[x[q][0]+1];
      le(q,0) = x[q][1];
      le(q,1) = x[q][2];
    }
    Kokkos::deep_copy(D.le, le);
    for (size_t q = 1; q < lo.size(); ++q) {lo[q] += lo[q-1];}
    Put(D.lof, "lc_lof", lo); Put(D.ldi, "lc_ldi", ldi);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcSetBottom
//! \brief the lines that start at the base, cell by cell; the crossings' tables to the
//! device

void RadiationVet::LcSetBottom(LcMade &H) {
  LcData &D = *lcs;
  const int lf0 = H.lf0, nlf = H.nlf, la = H.la, nl = H.nl, no = H.no;
  const size_t ns = H.ns;
  auto &S = H.S;
  auto &sg = H.sg;
  const int nct = D.nct;
  std::vector<int> s0(nl + 1), bdk;
  std::vector<int> core(nl);   // (1 + its place in bent; 0: a tangent)
  std::vector<LcReal> lw(nl);
  std::vector<unsigned> bo(nlf*nct + 1, 0), bent;
  std::vector<LcReal> bwq;
  std::vector<std::vector<int>> bj(nlf*nct);
  for (int l = 0, f = 0; l < nl; ++l) {
    const lc::Line &q = S.ln[l];
    while (la + l >= H.lf[lf0 + f + 1]) {++f;}
    s0[l] = q.s0 + no; core[l] = (q.core == 1);
    lw[l] = q.wd/D.w;
    if (core[l]) {bj[f*nct + sg(s0[l]).c].push_back(l);}
  }
  s0[nl] = ns;
  for (int j = 0; j < nlf*nct; ++j) {
    for (int l : bj[j]) {
      bent.push_back(l);
      core[l] = bent.size();
      bdk.push_back(sg(s0[l]).dk);
      bwq.push_back(S.ln[l].wd/D.w);
    }
    bo[j+1] = bent.size();
  }
  D.bf = DvceArray2D<LcReal>("lc_bf", std::max<size_t>(bent.size(), 1), 3);
  auto bfh = Kokkos::create_mirror_view(D.bf);
  for (size_t e = 0; e < bent.size(); ++e) {
    for (int a = 0; a < 3; ++a) {bfh(e,a) = S.sg[s0[bent[e]]-no].fe[a];}
  }
  Kokkos::deep_copy(D.bf, bfh);
  if (D.ce.g == LC_CART) {   // (its flattest line: LcEmpty)
    D.mu = 1.0;
    for (size_t s = 0; s < ns; ++s) {
      D.mu = std::min(D.mu, std::fabs(static_cast<Real>(sg(s).n[0])));
    }
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, &D.mu, 1, MPI_ATHENA_REAL, MPI_MIN, MPI_COMM_WORLD);
#endif
  }
  Kokkos::deep_copy(D.sg, sg);
  Put(D.off, "lc_off", H.off);
  Put(D.lw, "lc_lw", lw);
  Put(D.s0, "lc_s0", s0);
  Put(D.core, "lc_core", core); Put(D.boff, "lc_boff", bo);
  Put(D.bent, "lc_bent", bent); Put(D.bdk, "lc_bdk", bdk); Put(D.bwq, "lc_bwq", bwq);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcSetStore
//! \brief the sizes of the light's store, the open sums and what crosses between the
//! ranks

void RadiationVet::LcSetStore(LcMade &H) {
  Mesh *pm = pmy_pack->pmesh;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack;
  LcData &D = *lcs;
  const int nc = D.nc;
  const int nbu = D.nbu;
  const bool cub = H.cub;
  const int n1 = H.n1, n3 = H.n3, lf0 = H.lf0, nlf = H.nlf, nop = H.nop;
  const size_t nw = H.nw, mxs = H.mxs;
  const size_t nt = static_cast<size_t>(nc)*n3;
  D.nq = (std::max(std::min(static_cast<int64_t>(lc_store*1.0e9),
                            2*static_cast<int64_t>(nw)*n3*
                                static_cast<int64_t>(sizeof(LcLight))),
                   static_cast<int64_t>(mxs*n3*sizeof(LcLight))) +
          sizeof(Real) - 1)/
         sizeof(Real);
  D.win = (lc_old != 0);
  // (room for a batch of the fewest shells with the shared values of its cells)
  if (D.win) {
    int64_t c4 = 0;
    for (int i = 0; i < n1; ++i) {
      c4 = std::max<int64_t>(c4, D.hs[std::min(i + 4, n1)].c0 - D.hs[i].c0);
    }
    D.nq = std::max(D.nq, static_cast<int64_t>(
                              (mxs*sizeof(LcLight) + c4*LC_NTD*sizeof(float))*
                                  n3/ sizeof(Real) +
                              3));
  }
  // a length's units: a power of two, twice the longest line below 2^30 of them
  D.xu = std::pow(2.0, 30 - std::ceil(std::log2(4.1*D.rf[n1])));
  D.hor = lc_holdr;
  D.kp = lc_past;
  if (lc_old != 0) {LcHold(D, LcHoldNow());}
  // (leaf after leaf the sums of a tree's open branches)
  for (int q = nop; q > 0; --q) {
    D.us.push_back(DvceArray1D<Real>());
    D.bus.push_back(DvceArray2D<Real>("lc_bu", 5, nbu*n3));
  }
  for (int s = D.so[D.me], f = 0; s < D.so[D.me+1]; ++s) {   // (the own sums' places)
    D.at.push_back(s - D.so[D.me]);
    int w = 1;
    while ((lf0 + f) % (2*w) == 0 && f + 2*w <= nlf) {w *= 2;}
    f += w;
  }
  if (D.at.size() > static_cast<size_t>(kLcOpen)) {LcFatal("too many open sums");}
  D.nu = LC_N*nt;
  if (D.nr > 1) {
    const int nf = std::max(id.nx2*id.nx3, id.nx1*std::max(id.nx2, id.nx3));
    // (LcReduce: the parts of the node's ranks, then of the nodes, by runs that fit into
    // what is free then: the second tally or a batch's light; whole messages of LcWire)
    const int64_t w = 1 << 21, nn = (D.nr + D.np - 1)/D.np;
    int64_t sp = (D.us.size() > 1 && D.at.size() == 1) ? std::max(D.nq, D.nu) : D.nq;
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, &sp, 1, MPI_INT64_T, MPI_MIN, MPI_COMM_WORLD);
#endif
    // (the most parts that come in)
    int64_t in = std::max<int64_t>((D.np - 1)*nn, nn - 1);
    if (D.np == D.nr) {
      in = 0;
      for (int r = 0; r < D.nr; ++r) {
        in = std::max<int64_t>(in, D.ts.n - (D.so[r+1] - D.so[r]));
      }
    }
    D.rp = std::max(sp/in/w*w, w);
    auto num = [&](const int r) {return std::min(LC_N*(D.rb[r+1] - D.rb[r]), D.rp);};
    int64_t nv = 0;
    for (int r = D.me % D.np; r < D.nr; r += D.np) {nv += (D.np - 1)*num(r);}
    nv = std::max(nv, (D.nr/D.np - 1)*num(D.me));
    if (D.np == D.nr) {nv = (D.ts.n - (D.so[D.me+1] - D.so[D.me]))*num(D.me);}
    // (what else crosses lies there too, a thing at a time: LcData::rv)
    D.nsd = cub ? 5 : 3;
    D.nfb = static_cast<int64_t>(pm->nmb_total)*5*D.nsd*nf;
    const int64_t nbb = static_cast<int64_t>(D.ts.n)*5*nbu*n3;
    const int64_t nhv = static_cast<int64_t>(D.ts.n)*std::max(LC_N*nc, 5*nbu);
    D.nv = std::max({nv, D.nfb + nbb, nhv});
  }
  LcScratch();
  LcRanges(D);
  RV_REALLOC(fvc_dsb, nmb, id.nx3, id.nx2, id.nx1);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcSetTell
//! \brief what was made, to the log

void RadiationVet::LcSetTell(LcMade &H) {
  LcData &D = *lcs;
  const int nlg = H.all.size();
  const bool box = H.box;
  const int n3 = H.n3;
  const size_t nsg = H.nsg, ns = H.ns;
  const double r0 = H.r0, r1 = H.r1;
  auto &rg = H.rg;
  D.ev = std::max(1.0 - r0, r1 - 1.0);
  if (D.me == 0 && lc_old == 0) {
    std::printf(
        "<rad_vet> ray_lc: STATIC lines (ray_lc_old = 0): light crosses the grid "
        "at once in the closure, the moments keep dE/dt and dF/dt; no rate "
        "of change; for light fronts (shock breakout) take ray_lc_old = 3\n");
  }
  if (D.me == 0) {
    int nfm = box ? 0 : lc::Bands(D.rf, 0, rg.wm);
    for (int i : rg.edge) {nfm += lc::Bands(D.rf, i, rg.wm);}
    std::printf(
        "<rad_vet> ray_lc: %d x %d lines from the base, %d azimuths a family of "
        "tangents (%d families), from shell %d up, "
        "%d lines, %zu segments x %d lanes, %d leaves on %d ranks (%d a node); rank 0: "
        "%zu "
        "segments, %d batches (%.2f GB light), %zu open tallies of %.2f GB, "
        "sampled/true volume %.4f .. %.4f; shell-mean light %s\n",
        lc_set[0], lc_set[1], lc_set[2], nfm, D.i0, nlg, nsg, n3, D.ng, D.nr, D.np, ns,
        D.nb, D.nq*sizeof(Real)/1.0e9, D.us.size(), D.nu*sizeof(Real)/1.0e9, r0,
        r1, (lc_shell && !box) ? "told" : "not told");
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcSetUniform
//! \brief uniform light walked once: the moments the lines give it, which later ones are
//! held against

void RadiationVet::LcSetUniform(LcMade &H) {
  Mesh *pm = pmy_pack->pmesh;
  LcData &D = *lcs;
  const int nc = D.nc;
  const int nbu = D.nbu;
  const bool box = H.box;
  size_t own = 0;
  auto add = [&](const auto &... v) {((own += v.span()*sizeof(*v.data())), ...);};
  add(D.hc, D.sg, D.rc, D.rw, D.fm, D.sx, D.off, D.lw, D.s0, D.tu, D.tv, D.core, D.boff,
      D.bent, D.bdk, D.bwq);
  for (auto &v : D.bus) {add(v);}
  if (box) {LcBeams(D, H.all, pm, ibm_t, H.Mb.Coarse(0), H.Mb.Coarse(1));}
  // the tallies of I = 1, the same for every lane: one of them, of all lines on every rank
  std::vector<DvceArray2D<Real>> isos, bisos, aims;   // (the own sums')
  {
    auto P = LcOneLane(D);
    LcData &O = *P;
    LcRanges(O);
    const LcStore q = {O.q, 1};
    // (all rows a batch may have, whole ones: a row's exits lie behind its light, those of
    // a part of one beyond the store's end)
    Kokkos::parallel_for("lc_q1", Kokkos::RangePolicy<DevExeSpace,
                         Kokkos::IndexType<int64_t>>(0, O.rgq),
    KOKKOS_LAMBDA(const int64_t t) {q.Put(t, 0, LcLight{1.0, 0.0, 1.0});});
    Kokkos::deep_copy(O.b0, LcCell{0.0, 1.0});
    LcPack(O, false);
    // sums a .. a + n - 1 of every slot into rows b on of t
    auto rows = [&](const int y, const int a, const int n, const DvceArray2D<Real> &t,
                    const int b) {
      auto u = O.us[y];
      par_for("lc_iso", DevExeSpace(), 0, nc - 1, 0, n - 1,
      KOKKOS_LAMBDA(const int c, const int v) {
        t(b+v,c) = u(static_cast<int64_t>(a + v)*nc + c);
      });
    };
    LcLeaves(O, 0.0, [](const int) {});
    for (const int y : O.at) {
      isos.emplace_back("lc_iso", LC_N, nc);
      rows(y, 0, LC_N, isos.back(), 0);
      bisos.emplace_back("lc_biso", 5, nbu);
      Kokkos::deep_copy(bisos.back(), O.bus[y]);
      aims.emplace_back("lc_aim", 18, nc);
    }
    // the half ranges' sums for the light n_b, b = 0 .. 2 (LcLevelFlux)
    for (int b = 0; b < 3; ++b) {
      LcLeaves(O, 0.0, [&](const int ib) {
        LcWithKind(O.ce.g, [&](auto g) {LcAim<decltype(g)::value>(O, ib, b);});
      }, false);
      for (size_t y = 0; y < O.at.size(); ++y) {rows(O.at[y], LC_HP, 6, aims[y], 6*b);}
    }
  }
  LcTreeHost(D, isos);
  LcTreeHost(D, bisos);
  LcTreeHost(D, aims);
  D.iso = isos[0];
  D.biso = bisos[0];
  D.aim = aims[0];
  // (a box's cells are sampled alike: no such error there)
  if (lc_shell && !box) {
    LcShellSet(D);
    const LcData &M = *D.mn;
    add(M.cs, M.gd, M.be, M.rt, M.co, M.sr, M.se, M.sl, M.b0, M.st, D.kt, D.ks, D.kf);
    for (size_t q = 0; q < M.us.size(); ++q) {add(M.us[q], M.bus[q]);}
  }
  D.own = 1.0e-9*own;
  if (D.me == 0 && cln_verbose > 0) {
    std::printf("<rad_vet> ray_lc tables, cycle %d: %.2f GB on rank 0\n", pm->ncycle,
                D.own);
  }
  // (the shared scratch is made next: not both at once)
  if (!lc_inb) {LcScratchDrop();}
}

}  // namespace radvet
