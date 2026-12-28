//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file lc_stretch.cpp
//! \brief the stretches of the lines that hold the light in flight: how long they are,
//! and the held light taken from old stretches to new ones
//!
//!  called from: rays/lc_pass.cpp, rays/lc_tables.cpp, rad_vet_closure_td.cpp (LcThin),
//!  rays/lc_lag.cpp (LcWalkRest) and others
//!  calls into: rays/lc_batches.cpp, rays/lc_ends.cpp, rays/lc_lag.cpp (LcLagMem),
//!  rays/lc_pass.cpp (LcWalkOn) and others

#include <cmath>
#include <cstdio>
#include <algorithm>
#include <string>
#include <utility>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/lc_data.hpp"
#include "utils/scratch_view.hpp"

namespace radvet {

namespace {

//----------------------------------------------------------------------------------------
//! \fn void LcHold
//! \brief the crossings that hold the lag (LcPts) for the interval m, both stars'

// f(s, x, e) of a line's stretches (LcPts): as many crossings each as fit into the
// length h (twice, in the lines' units; 1: every crossing its own) and into the largest
// one, mr, of their slots
template <class S, class R, class F>
KOKKOS_INLINE_FUNCTION
void LcHoldLine(const S &sg, const R &mr, const int a, const int e, const LcReal xu,
                const int h, const F &f) {
  int l = 0, b = a, x0 = 0;
  for (int s = a; s < e; ++s) {
    const auto g = sg(s);
    const int n = 2*LcLen(g.len, xu), o = mr(g.c), k = (o < h) ? o : h;
    if (s > a && (k <= 1 || l + n > k)) {
      f(b, x0, 2*x0 + l);
      b = s;
      x0 += l;
      l = 0;
    }
    l += n;
  }
  if (e > a) {f(b, x0, 2*x0 + l);}
}

}  // namespace

void LcHold(LcData &D, const int m) {
  LcPts P;
  P.m = m;
  P.k = (D.kp > 0 && m == 0) ? 1 : D.kp;   // (every crossing its own)
  const int hm = static_cast<int>(std::floor(std::pow(2.0, 0.25*m)));
  const LcReal xu = D.xu;
  auto sg = D.sg;
  auto s0 = D.s0;
  // (a line turns against the radius within r, and the lag with it, however long c dt is;
  // in a box it does not turn)
  DvceArray1D<int> mr("lc_pr", D.nc);
  {
    auto h = Kokkos::create_mirror_view(mr);
    for (int i = 0; i < D.n1; ++i) {
      const Real y = D.hor * (D.rf[i] + D.rf[i+1])*xu;   // (2 hr_ r)
      const int k = (D.ce.g == LC_CART) ? 1000000000 :
                    static_cast<int>(std::min(std::max(y, Real(1.0)), Real(1.0e9)));
      for (int c = D.hs[i].c0; c < D.hs[i+1].c0; ++c) {h(c) = k;}
    }
    Kokkos::deep_copy(mr, h);
  }
  P.p0 = DvceArray1D<int>("lc_p0", D.nl + 1);
  auto p0 = P.p0;
  Kokkos::parallel_scan("lc_hold0", Kokkos::RangePolicy<DevExeSpace>(0, D.nl + 1),
  KOKKOS_LAMBDA(const int l, int &k, const bool last) {
    if (last) {p0(l) = k;}
    if (l == p0.extent_int(0) - 1) {return;}
    int c = 0;
    LcHoldLine(sg, mr, s0(l), s0(l+1), xu, hm,
               [&](const int, const int, const int) {++c;});
    k += c;
  });
  int e = 0;
  Kokkos::deep_copy(e, Kokkos::subview(P.p0, D.nl));
  P.n = e;
  P.s = DvceArray1D<int>("lc_ps", e);
  P.x = DvceArray1D<int>("lc_px", e);
  P.e = DvceArray1D<int>("lc_pe", e);
  P.v = DvceArray1D<float>("lc_pv", e);
  P.w = DvceArray1D<float>("lc_pw", e);
  P.q = DvceArray1D<LcSpan>("lc_pq", e);
  auto s_ = P.s, x_ = P.x, e_ = P.e;
  auto v_ = P.v, w_ = P.w;
  auto q_ = P.q;
  const int kp = P.k;
  Kokkos::parallel_for("lc_hold", Kokkos::RangePolicy<DevExeSpace>(0, D.nl),
  KOKKOS_LAMBDA(const int l) {
    int k = p0(l);
    LcHoldLine(sg, mr, s0(l), s0(l+1), xu, hm,
               [&](const int s, const int x, const int y) {
                  s_(k) = s;
                  x_(k) = x;
                  e_(k++) = y;
                });
    for (int j = p0(l); j < k; ++j) {
      const int b = (j + 1 < k) ? s_(j+1) : s0(l+1);
      Real v = 0.0, w = 0.0;
      int X = x_(j);
      for (int i = s_(j); i < b; ++i) {
        const int n = LcLen(sg(i).len, xu);
        const Real z = 2*(X + n) - e_(j);
        X += 2*n;
        v += n;
        w += n*z*z;
      }
      // (0: a stretch of no length, where a line passes from cell to cell through an
      // edge, as a box's lines at 45 degrees do: it holds no lag)
      v_(j) = (v > 0.0) ? static_cast<float>(1.0/v) : 0.0f;
      w_(j) = (b - s_(j) > 1 && w > 0.0) ? static_cast<float>(1.0/w) : 0.0f;
      const int ca = sg(s_(j)).c, cb = sg(b-1).c;
      q_(j) = {s_(j), b - 1, e_(j), (ca > cb) ? ca : cb, v_(j), w_(j), 0, 0.0f};
      // (X: twice its length on by now)
      q_(j).u = (X > x_(j)) ? 0.5f*kp/static_cast<float>(X - x_(j)) : 0.0f;
    }
  });
  {   // (the rows)
    auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), P.q);
    std::vector<int> sh(D.nc);
    for (int i = 0; i < D.n1; ++i) {
      for (int c = D.hs[i].c0; c < D.hs[i+1].c0; ++c) {sh[c] = i;}
    }
    P.up.assign(D.n1 + 1, 0);
    for (int j = 0; j < P.n; ++j) {++P.up[sh[h(j).c]];}
    for (int i = D.n1; i > 0; --i) {P.up[i-1] += P.up[i];}
    std::vector<int> at(P.up.begin() + 1, P.up.end());
    for (int j = 0; j < P.n; ++j) {h(j).p = at[sh[h(j).c]]++;}
    Kokkos::deep_copy(P.q, h);
  }
  int64_t n = P.n;
  P.na = n;
#if MPI_PARALLEL_ENABLED
  if (D.nr > 1) {
    MPI_Allreduce(&n, &P.na, 1, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
    MPI_Exscan(&n, &P.a0, 1, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
    if (D.me == 0) {P.a0 = 0;}
  }
#endif
  D.pt = P;
  D.nh = D.n3 + 1;
  D.ah = 0;
  D.rgc = -1;   // (the pieces know their places)
  if (D.mn != nullptr) {
    D.mn->pt = P;
    D.mn->nh = D.nh;
    D.mn->ah = D.n3;
    D.mn->rgc = -1;
  }
}

// LcPts::m for this step: stretches of ray_lc_hold c dt, down to the next power of
// 2^(1/4). (0: every crossing).  Before the first step's dt is known a settled start
// holds 0, on the longest ones, a local start every crossing
int RadiationVet::LcHoldNow() const {
  // (in a retry's episode: of the step the state itself would allow, at most the one the
  // episode began with (DtRetry).  They are as short as they were, for a lag no larger,
  // and finer ones for a few steps would hold 1/dt as much.  A run that is back at the
  // CFL step has the stretches of one that never had an episode)
  const Mesh *pm = pmy_pack->pmesh;
  const Real dt = std::max(pm->dt, std::min(dtretry::g_dt_ep, pm->dt_cfl));
  const Real x = 2.0*lc_hold*c_light*dt*lcs->xu;
  if (!(lc_hold > 0.0)) {return 0;}
  if (!(dt > 0.0) || !(x < 1.0e9)) {return vgd_tdloc ? 0 : 4*29;}
  return std::max(static_cast<int>(std::floor(4.0*std::log2(std::max(x, 1.0)))), 0);
}

// the stretches of x's lag, or of all the past states', that hold the light itself (all
// ranks')
Real RadiationVet::LcLights(const RayArr5D &x) {
  const LcData &D = *lcs;
  const LcPts &P = D.pt;
  Real nl = 0.0;
  for (auto &p : lc_lags) {
    if (x.is_allocated() && !SameLight(p.first, x)) {continue;}
    auto u = p.second;
    const int64_t w = P.Row()*D.nh, h = D.nh;
    Real y = 0.0;
    Kokkos::parallel_reduce("lc_lights", Kokkos::RangePolicy<DevExeSpace,
                            Kokkos::IndexType<int64_t>>(0, (p.m == P.m) ? u.size() : 0),
    KOKKOS_LAMBDA(const int64_t t, Real &n) {
      const int64_t r = (t % w)/h;
      n += (r == 1 || r == 3) && LcIsLight(u(t));
    }, y);
    nl += y;
  }
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, &nl, 1, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
  return nl;
}

// the walk of the past states' cells alone, as LcLoad has them: the lag that rests, or
// the steady light itself (steady), on the present stretches
void RadiationVet::LcWalkRest(const DvceArray1D<float> &lag,
                              const DvceArray1D<float> &to, const bool steady) {
  LcData &D = *lcs;
  const bool dop = RayDop();
  if (D.mn != nullptr) {LcShellStar(D, dop);}
  for (LcData *p : {&D, D.mn.get()}) {
    if (p == nullptr) {continue;}
    p->la0 = p->la1 = lag;
    p->lac = to;
    p->loc = false;
    p->rest = true;
    p->dim = steady;
    if (p != &D) {p->xa = D.xa; p->xb = D.xb; p->xc = D.xc;}
    LcTurns(*p, dop, true, -1.0);
    LcRanges(*p);
    for (int q = 0; q < p->nb; ++q) {LcWalkOn(*p, dop, true, q, false);}
    p->rest = p->dim = false;
    p->la0 = p->la1 = p->lac = DvceArray1D<float>();
  }
  for (LcData *p : {&D, D.mn.get()}) {
    if (p != nullptr) {p->xa = p->xb = p->xc = DvceArray1D<Real>();}
  }
}

// the held lags on other stretches: what the walk would read at every crossing, held
// anew. No light is lost, and nothing is added to the sum of len e^2.  A stretch over old
// ones that all hold the light itself holds it again.  Over some that do and some that do
// not it takes the smaller of the two, as the walk: each is the other with the steady
// light of its state's own cells between them, walked here once more (within a build,
// before its LcLoad)
void RadiationVet::LcHoldTo(const int m) {
  LcData &D = *lcs;
  if (m == D.pt.m) {return;}
  const LcPts P = D.pt;
  // (first the memory of the lags no build reads any more: an old and a new one lie side
  // by side below.  Those of I^n and I^{n-1} stay, the next step's one build reads both)
  for (LcData *p : {&D, D.mn.get()}) {
    if (p != nullptr) {p->la0 = p->la1 = p->lac = DvceArray1D<float>();}
  }
  std::vector<LcLagOf> in;
  for (auto &p : lc_lags) {
    if (SameLight(p.first, vgd_tds) || SameLight(p.first, vgd_tdp) ||
        SameLight(p.first, vgd_tdo)) {
      in.push_back(p);
    }
  }
  lc_lags = in;
  std::vector<DvceArray1D<float>> st(in.size());   // (the steady lights)
  for (size_t i = 0; lc_dim && i < in.size(); ++i) {
    if (in[i].m != P.m || !(LcLights(in[i].first) > 0.0)) {continue;}
    LcAllLight([&]() {
      LcCut(D, vray_icut - D.i0);
      st[i] = LcLagMem(P.Row()*static_cast<size_t>(P.Up(D.ic))*D.nh);
      const LcPast p = {in[i].first, in[i].first, 0.0};
      LcLoad(&p);
      D.xa = D.xb = LcEnds(in[i].first, false);   // (its own light at the ends)
      LcWalkRest(DvceArray1D<float>(), st[i], true);
    });
  }
  in.clear();
  LcHold(D, m);
  if (D.me == 0 && cln_verbose > 0) {
    std::printf(
        "<rad_vet> ray_lc cycle %d: the light's lag held at %lld of %zu crossings (was "
        "%lld), %.3f GB a GPU and state\n",
        pmy_pack->pmesh->ncycle, static_cast<long long>(D.pt.na), D.nsg,
        static_cast<long long>(P.na), 4.0e-9*D.pt.Row()*D.pt.Up(D.ic)*D.nh);
  }
  const int nh = D.nh;
  auto aq = P.q, bq = D.pt.q;
  auto a0 = P.p0, as = P.s, ae = P.e, b0 = D.pt.p0, bs = D.pt.s, bx = D.pt.x, be = D.pt.e;
  auto bv = D.pt.v, bw = D.pt.w;
  auto sg = D.sg;
  auto s0 = D.s0;
  const LcReal xu = D.xu;
  for (size_t g = 0; g < lc_lags.size(); ++g) {
    auto &p = lc_lags[g];
    if (p.m != P.m) {continue;}
    auto u = p.second, sl = st[g];
    const int ka = P.k, kb = D.pt.k;
    const int64_t wa = P.Row()*nh, wb = D.pt.Row()*nh;
    const int nu = u.size()/wa, ns = sl.size()/wa;
    // (the rows: up to the last new stretch over an old one that is held.  By the ray cut
    // of the light, a stretch below it lost what an old one across it had held there, and
    // a lower cut then found none: not so after a restart, which has all rows)
    int nv = 0;
    Kokkos::parallel_reduce("lc_holdn", Kokkos::RangePolicy<DevExeSpace>(0, D.pt.n),
    KOKKOS_LAMBDA(const int k, int &n) {
      const int s = bs(k), l = sg(s).l, up = a0(l+1);
      const int se = (k + 1 < b0(l+1)) ? bs(k+1) : s0(l+1);
      int a = a0(l), b = up;
      while (b - a > 1) {
        const int j = (a + b)/2;
        if (as(j) <= s) {a = j;} else {b = j;}
      }
      for (int j = a; j < up && (j == a || as(j) < se); ++j) {
        if (aq(j).p < nu) {n = Kokkos::max(n, bq(k).p + 1); return;}
      }
    }, Kokkos::Max<int>(nv));
    DvceArray1D<float> v = LcLagMem(wb*nv);
    Kokkos::parallel_for(
        "lc_holdto", Kokkos::TeamPolicy<DevExeSpace>(D.pt.n, Kokkos::AUTO),
        KOKKOS_LAMBDA(const Kokkos::TeamPolicy<DevExeSpace>::member_type &t) {
          const int k = t.league_rank(), s = bs(k), l = sg(s).l;
          if (bq(k).p >= nv) {return;}
          int a = a0(l), b = a0(l+1);
          while (b - a > 1) {
            const int j = (a + b)/2;
            if (as(j) <= s) {
              a = j;
            } else {
              b = j;
            }
          }
          const int up = a0(l+1), se = (k + 1 < b0(l+1)) ? bs(k+1) : s0(l+1);
          Kokkos::parallel_for(Kokkos::TeamThreadRange(t, 2*nh), [&](const int q) {
            const int o = 2*(q/nh)*nh + q % nh;   // (the mean's; the slope's nh on)
            int j = a, X = bx(k);
            float e0 = 0.0f, e1 = 0.0f, i0 = 0.0f,
                  i1 = 0.0f;   // (of the lag, of the light)
            bool lag = false, lit = false;
            for (int i = s; i < se; ++i) {
              if (j + 1 < up && as(j+1) == i) {++j;}
              const int n = LcLen(sg(i).len, xu);
              const int64_t r = wa*aq(j).p + o;
              const float x = static_cast<float>(2*(X + n) - ae(j)),
                          z = static_cast<float>(2*(X + n) - be(k));
              float y = (aq(j).p < nu)
                            ? static_cast<float>(n)*Kokkos::fma(u(r + nh), x, u(r))
                            : 0.0f;
              if (ns > 0) {
                const float l = (aq(j).p < ns) ? static_cast<float>(n)*
                                                     Kokkos::fma(sl(r + nh), x, sl(r))
                                               : 0.0f;
                const bool h = aq(j).p < nu && LcIsLight(u(r + nh));
                const float w = h ? y : y + l;
                if (h) {
                  y = (l > 0.0f) ? y - l : 0.0f;
                }   // (below the ray cut: settled)
                (h ? lit : lag) = true;
                i0 += w;
                i1 = Kokkos::fma(w, z, i1);
              }
              e0 += y;
              e1 = Kokkos::fma(y, z, e1);
              X += 2*n;
            }
            const bool h = lit && (!lag || i0 < -e0);
            v(wb*bq(k).p + o) = (h ? i0 : e0)*bv(k);
            v(wb*bq(k).p + o + nh) = LcMark((h ? i1 : e1)*bw(k), h);
          });
          if (kb == 0) {return;}
          // (the parts, by length)
          Kokkos::parallel_for(Kokkos::TeamThreadRange(t, 2*nh), [&](const int q) {
            float y[LC_PART] = {0.0f}, z[LC_PART] = {0.0f};
            int j = a, X = bx(k);
            for (int i = s; i < se; ++i) {
              if (j + 1 < up && as(j+1) == i) {++j;}
              const float f = sg(i).len;
              const int n = LcLen(f, xu);
              X += n;
              const int ja = LcPart(2*X - ae(j), aq(j).u, ka),
                        jb = LcPart(2*X - be(k), bq(k).u, kb);
              if (aq(j).p < nu) {
                y[jb] += f*u(wa*aq(j).p + (4 + (q/nh)*ka + ja)*nh + q % nh);
              }
              z[jb] += f;
              X += n;
            }
            for (int i = 0; i < kb; ++i) {
              v(wb*bq(k).p + (4 + (q/nh)*kb + i)*nh + q % nh) =
                  (z[i] > 0.0f) ? y[i]/z[i] : 0.0f;
            }
          });
        });
    p.second = v;
    p.m = m;
  }
}

void RadiationVet::LcThin() {
  if (lcs == nullptr || lc_old == 0 || lcs->pt.m >= LcHoldNow() - 1) {return;}
  if (lc_dim && LcLights() > 0.0) {return;}   // (the next step's build: LcPass)
  LcHoldTo(LcHoldNow());
}

}  // namespace radvet
