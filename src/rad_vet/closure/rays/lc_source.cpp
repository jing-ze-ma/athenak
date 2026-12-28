//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file lc_source.cpp
//! \brief the source of the rays on the lines' cells: from the MeshBlocks (LcLoad), of
//! all ranks, its slopes, what it was at the step's past states, and the cells as the
//! walk reads them (LcPack)
//!
//!  called from: rays/lc_pass.cpp (LcLoad), rays/lc_shell.cpp, rays/lc_lag.cpp
//!  (LcLoad), rays/lc_stretch.cpp (LcLoad) and others
//!  calls into: rays/lc_shared.cpp, rays/lc_memory.cpp, rays/lc_shell.cpp
//!  (LcShellLanes)

#include <algorithm>
#include <climits>
#include <cmath>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_opacity.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "rad_vet/closure/rays/lc_data.hpp"
#include "rad_vet/closure/rays/lc_ranks.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcLoad
//! \brief the rays' source (VetRaySource's, unchanged) on the global cells, S's slopes
//! and the rates of S and chi: q (x - V), V the step's old value from the two past states
//! as the moments' (x that falls more than 4 x in a step goes over to backward Euler: V
//! >= 0), 0 for a state that stands still, to the last bit.  A build that keeps its state
//! writes its cells into lc_cur, all of the mesh: the lines may move

void RadiationVet::LcLoad(const LcPast *o) {
  LcPhase("ph:lc_fill");
  LcData &D = *lcs;
  LcScratch();
  // (cln_nbon, RaysNoBath: what an end cell sends per its own J, S level or on its own
  // slope. The shared values follow E, in which the bath's light is: that is not the
  // cells' own)
  D.wall = !cln_nbon;
  D.it = D.iz = INT_MAX;
  if (D.mn != nullptr) {
    D.mn->wall = D.wall;
    D.mn->nge = D.nge;
  }
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int n1 = D.n1, n3 = D.n3;
  const LcCells ce = D.ce;
  auto cs = D.cs;
  auto be = D.be;
  auto gd = D.gd;
  auto hr = D.hr;
  auto org = D.org;
  auto v = vray_cs;
  auto x2v = pmy_pack->pcoord->x2v, x3v = pmy_pack->pcoord->x3v;
  auto la = D.la, fr = D.fr;
  const bool dop = RayDop(), cub = (ce.g == LC_CS), box = (ce.g == LC_CART);
  // (q < 0, the light at t^n itself: the rates of the step that ended there)
  const bool td = (lc_old != 0), was = (o != nullptr), put = td && lc_put && !was;
  Real q = 0.0, v0 = 0.0;
  RayArr5D h0, h1;   // (I^n's cells; x's)
  if (was) {
    q = o->q;
    h0 = h1 = o->y;
  } else if (td && !vgd_tdf && !cln_insteady) {
    if (vgd_tdq > 0.0) {
      q = vgd_tdq;
      h0 = lc_s2 ? vgd_tdp : vgd_tds;
      h1 = vgd_tds;
      if (lc_s2) {v0 = lc_b[0];}
    } else if (vgd_tdq < 0.0 && vgd_tdook && vgd_tdo.is_allocated() &&
               vgd_tdot < pmy_pack->pmesh->time) {
      q = 1.0/(c_light*(pmy_pack->pmesh->time - vgd_tdot));
      h0 = h1 = vgd_tdo;
    }
  }
  if (q != 0.0 && !h0.is_allocated()) {LcFatal("no past state of the cells");}
  D.qr = q;
  D.wv = v0;
  // (x is the state before I^n: its light is held beside I^n's)
  D.one = D.pt.k > 0 && !was && v0 != 0.0 && SameLight(vgd_tds, vgd_tdo) &&
          vgd_tdp.data() != lc_np;
  if (D.one) {h1 = h0;}
  D.rbe = (v0 != 0.0) ? 1.0/(c_light*pmy_pack->pmesh->dt*q) : 1.0;
  auto cur = was ? o->x : lc_cur;   // (written, or a state held before: read)
  auto rt = D.rt;
  D.wi[0] = D.wi[1] = -1;
  const bool wtd = D.wall && td;   // (with the pasts' shared values)
  LcFaceRise(D);
  // (a start with the cells' E for light: to the walk in the place of a past chi's,
  // LcToLoc)
  const bool loc = td && !was && vgd_tdloc && vgd_tdf && !cln_insteady;
  auto iw_ = iw;
  auto gs = D.gs;   // (td: rho and T beside chi, S, v/c, E and dS/dE)
  D.kap = VetKapLaw(this, FluidRef::Get(pmy_pack).eos);
  auto eg = D.eg;
  if (ce.op[0] || ce.op[1]) {   // the black cells beyond an open end
    Kokkos::parallel_for("lc_off", Kokkos::RangePolicy<DevExeSpace>(0, D.nc*n3),
    KOKKOS_LAMBDA(const int t) {
      if (!ce.Off(ce.Pos(t))) {return;}
      cs(t) = LcCell{1.0e30, 0.0};
      gd(t) = LcSlope{0.0, 0.0, 0.0};
      be(t) = LcVec{0.0, 0.0, 0.0, 1.0};
      if (td) {rt(t) = LcRate();}
      for (int e = 0; td && e < 6; ++e) {gs(6*static_cast<int64_t>(t)+e) = 1.0f;}
    });
  }
  par_for("lc_load", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke, id.js,
          id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    if (put) {
      for (int c = 0; c < 2; ++c) {   // (and what its stored digits leave out)
        const Real x = exp(v(m,c,k,j,i)), a = static_cast<RayReal>(x);
        cur(m,i-id.is,j-id.js,k-id.ks,c) = static_cast<RayReal>(x);
        cur(m,i-id.is,j-id.js,k-id.ks,5+c) = static_cast<RayReal>(x - a);
      }
      for (int c = 2; c < 5; ++c) {   // (v/c, as vray_cs has it)
        cur(m,i-id.is,j-id.js,k-id.ks,c) = dop ? static_cast<RayReal>(v(m,c,k,j,i)) :
                                                 static_cast<RayReal>(0.0);
      }
      const Real x = exp(v(m,5,k,j,i)), a = static_cast<RayReal>(x);
      cur(m,i-id.is,j-id.js,k-id.ks,7) = static_cast<RayReal>(x);
      cur(m,i-id.is,j-id.js,k-id.ks,8) = static_cast<RayReal>(x - a);
      cur(m,i-id.is,j-id.js,k-id.ks,9) = static_cast<RayReal>(v(m,6,k,j,i));
      cur(m,i-id.is,j-id.js,k-id.ks,10) = static_cast<RayReal>(exp(v(m,7,k,j,i)));
      cur(m,i-id.is,j-id.js,k-id.ks,11) = static_cast<RayReal>(exp(0.25*v(m,8,k,j,i)));
    }
    if (org(m,0) + i < id.is) {return;}   // (below the lines)
    const int64_t t = ce.Num(org(m,0) + i - id.is, org(m,1) + j - id.js,
                             org(m,2) + k - id.ks);
    // chi or S of a held state: its error, the same for all lines through the cell, is
    // divided by c dt
    auto two = [&](const RayArr5D &y, const int c) {   // (c: 0 chi, 1 S, 7 E)
      return static_cast<Real>(y(m,i-id.is,j-id.js,k-id.ks,c)) +
             static_cast<Real>(y(m,i-id.is,j-id.js,k-id.ks,(c < 2) ? 5+c : c+1));
    };
    auto now = [&](const int c) {return was ? two(cur, c) : exp(v(m,c,k,j,i));};
    cs(t).chi = now(0);
    cs(t).s = now(1);
    if (td) {
      LcRate y;
      for (int c = 0; c < 2 && q != 0.0; ++c) {
        const Real z = now(c), z0 = static_cast<RayReal>(z);
        // (as the past)
        const Real x = z0 + static_cast<Real>(static_cast<RayReal>(z - z0));
        const Real a = two(h0, c), b = two(h1, c);
        ((c == 0) ? y.a.c : y.a.s) = static_cast<float>((x - a)/x);
        ((c == 0) ? y.b.c : y.b.s) = static_cast<float>((x - b)/x);
      }
      if (loc && cs(t).s > 0.0) {
        y.b.c = LcToLoc(iw_(m,VET_IW_EN,k,j,i)/cs(t).s);
      }
      if (was) {
        eg(2*t) = two(cur, 7);
        eg(2*t+1) = cur(m,i-id.is,j-id.js,k-id.ks,9);
      }
      if (wtd && q != 0.0) {
        const Real z = eg(2*t), z0 = static_cast<RayReal>(z);
        const Real x = z0 + static_cast<Real>(static_cast<RayReal>(z - z0));
        const float s = static_cast<float>(eg(2*t+1));
        y.a.g[0] = static_cast<float>((x - two(h0, 7))/x);
        y.b.g[0] = static_cast<float>((x - two(h1, 7))/x);
        y.a.g[1] = s - static_cast<float>(h0(m,i-id.is,j-id.js,k-id.ks,9));
        y.b.g[1] = s - static_cast<float>(h1(m,i-id.is,j-id.js,k-id.ks,9));
      }
      rt(t) = y;
      for (int e = 0; e < 3; ++e) {   // (now, at I^n, at x)
        float d, tg;
        if (e == 0 || q == 0.0) {
          d = static_cast<float>(
              was ? static_cast<Real>(cur(m,i-id.is,j-id.js,k-id.ks,10))
                  : exp(v(m,7,k,j,i)));
          tg = static_cast<float>(
              was ? static_cast<Real>(cur(m,i-id.is,j-id.js,k-id.ks,11))
                  : exp(0.25*v(m,8,k,j,i)));
        } else {
          d = static_cast<float>((e == 1 ? h0 : h1)(m,i-id.is,j-id.js,k-id.ks,10));
          tg = static_cast<float>((e == 1 ? h0 : h1)(m,i-id.is,j-id.js,k-id.ks,11));
        }
        gs(6*t+2*e) = d;
        gs(6*t+2*e+1) = tg;
      }
    }
    if (dop) {
      Real u[3], z[3];
      for (int c = 0; c < 3; ++c) {
        u[c] = was ? static_cast<Real>(cur(m,i-id.is,j-id.js,k-id.ks,2+c))
                   : v(m,2+c,k,j,i);
      }
      // (from the mesh's axes into the cell's frame; cs: by the lane's axes; a Cartesian
      // mesh's axes are the cell's)
      auto turn = [&](const Real bx, const Real by, const Real bz) {
        if (box) {
          z[0] = bx; z[1] = by; z[2] = bz;
          return;
        }
        if (cub) {
          const int g = t % ce.n, o = ce.sl(t/ce.n).o;
          Real w[3];
          for (int c = 0; c < 3; ++c) {w[c] = la(g,c)*bx + la(g,3+c)*by + la(g,6+c)*bz;}
          for (int a = 0; a < 3; ++a) {
            z[a] = fr(3*a,o)*w[0] + fr(3*a+1,o)*w[1] + fr(3*a+2,o)*w[2];
          }
          return;
        }
        const Real st = sin(x2v(m,j)), ct = cos(x2v(m,j));
        const Real sp = sin(x3v(m,k)), cp = cos(x3v(m,k));
        z[0] = st*(cp*bx + sp*by) + ct*bz;
        z[1] = ct*(cp*bx + sp*by) - st*bz;
        z[2] = cp*by - sp*bx;
      };
      be(t).d = 1.0/sqrt(1.0 - (u[0]*u[0] + u[1]*u[1] + u[2]*u[2]));
      turn(u[0], u[1], u[2]);
      be(t).a = z[0]; be(t).b = z[1]; be(t).c = z[2];
      if (td && q != 0.0) {
        for (int e = 0; e < 2; ++e) {
          Real d[3];
          for (int c = 0; c < 3; ++c) {
            const Real o = e ? h1(m,i-id.is,j-id.js,k-id.ks,2+c) :
                               h0(m,i-id.is,j-id.js,k-id.ks,2+c);
            d[c] = static_cast<Real>(static_cast<RayReal>(u[c])) - o;
          }
          turn(d[0], d[1], d[2]);
          LcWas &r = e ? rt(t).b : rt(t).a;
          for (int c = 0; c < 3; ++c) {r.b[c] = static_cast<float>(z[c]);}
        }
      }
    }
  });
  if (D.nr > 1) {   // the other ranks' cells
    LcPhase("ph:lc_gather");
    const int nl = (dop ? 5 : 2) + (wtd ? 2 : 0);   // (a past state's)
    const int np = (dop ? 6 : 2) + (td ? nl : 0);
    const int nc = dop ? 6 : 2, ng = D.nge,
              nv = np + ng + (td ? 3 : 0);
    // (in the first tally, behind the slopes and the velocity: LcScratch)
    static_assert(LC_N >= 11 + 22, "no room for the cells of all ranks");
    const DvceArray1D<Real> gb(D.us[0].data() + (7 + D.nge)*static_cast<size_t>(D.nc)*n3,
                               nv*D.rb[D.nr]);
    if (gb.data() + gb.size() > D.us[0].data() + D.us[0].size()) {
      LcFatal("no room for the cells of all ranks");
    }
    const LcMap mp = D.mp;
    auto copy = [&](const bool out) {
      Kokkos::parallel_for("lc_gather", Kokkos::RangePolicy<DevExeSpace>(0, D.nc*n3),
      KOKKOS_LAMBDA(const int t) {
        const LcPos p = ce.Mesh(t);
        if (ce.Off(p)) {return;}
        const int i = p.i, j = p.j, k = p.k;
        const int g = mp.Gid(i, j, k);
        if ((g >= mp.g0 && g < mp.g1) != out) {return;}
        const int64_t a = mp.At(nv, g, i, j, k), n = mp.Num(g);
        // (the past states' floats, two to a Real)
        auto fl = [&](const int l) -> float & {
          return reinterpret_cast<float *>(&gb(a + (nc + l/2)*n))[l % 2];
        };
        if (out) {
          gb(a) = cs(t).chi;
          gb(a+n) = cs(t).s;
          if (td) {
            const LcRate y = rt(t);
            for (int e = 0; e < 2; ++e) {   // (S, chi and beta: 2 or 5; E and dS/dE)
              const LcWas w = e ? y.b : y.a;
              const int l = e*nl;
              for (int d = 0; wtd && d < 2; ++d) {fl(l+nl-2+d) = w.g[d];}
              fl(l) = w.s; fl(l+1) = w.c;
              for (int d = 0; nc > 2 && d < 3; ++d) {fl(l+2+d) = w.b[d];}
            }
          }
          for (int l = 0; l < ng; ++l) {
            gb(a + (np + l)*n) = eg(ng*static_cast<int64_t>(t) + l);
          }
          for (int l = 0; td && l < 6; ++l) {
            fl(2*(np + ng - nc) + l) = gs(6*static_cast<int64_t>(t) + l);
          }
          if (nc > 2) {
            gb(a+2*n) = be(t).a; gb(a+3*n) = be(t).b;
            gb(a+4*n) = be(t).c; gb(a+5*n) = be(t).d;
          }
        } else {
          for (int l = 0; l < ng; ++l) {
            eg(ng*static_cast<int64_t>(t) + l) = gb(a + (np + l)*n);
          }
          for (int l = 0; td && l < 6; ++l) {
            gs(6*static_cast<int64_t>(t) + l) = fl(2*(np + ng - nc) + l);
          }
          cs(t).chi = gb(a);
          cs(t).s = gb(a+n);
          if (td) {
            LcRate y;
            for (int e = 0; e < 2; ++e) {
              LcWas &w = e ? y.b : y.a;
              const int l = e*nl;
              for (int d = 0; wtd && d < 2; ++d) {w.g[d] = fl(l+nl-2+d);}
              w.s = fl(l); w.c = fl(l+1);
              for (int d = 0; nc > 2 && d < 3; ++d) {w.b[d] = fl(l+2+d);}
            }
            rt(t) = y;
          }
          if (nc > 2) {
            be(t).a = gb(a+2*n); be(t).b = gb(a+3*n);
            be(t).c = gb(a+4*n); be(t).d = gb(a+5*n);
          }
        }
      });
    };
    copy(true);
    std::vector<int64_t> o;
    for (int64_t r : D.rb) {o.push_back(nv*r);}
    LcAll(gb, o, D);
    copy(false);
    LcSpent(gb);
  }
  LcPhase("ph:lc_grad");
  // S's change over half a cell along r, theta, phi: the two one-sided slopes per optical
  // depth, each weighted by its neighbour's optical depth (exact for S linear in optical
  // depth; an opaque body beside a vacuum keeps its own S)
  // Neighbours together thinner than the cell do not resolve its slope: they count over
  // the cell's own depth.  S >= 0 at every place of the cell if the three changes add up
  // to <= S: the slope is scaled to that where it exceeds it, elsewhere it stays the
  // linear one An x1 end: a mirror's cell has itself beyond, a periodic one the other
  // end's, an open one nothing (its cell's slope is that to the inner one; what the
  // solver takes of it at that face: EndSlope) (w: the cells as they are; as they were at
  // the step's I^n; at x)
  auto iv = D.iv;
  const LcPlace pl = D.pl;
  const bool per = D.per, m0 = D.mir[0], m1 = D.mir[1];
  auto grad = [&](const int w) {
  Kokkos::parallel_for("lc_grad", Kokkos::RangePolicy<DevExeSpace>(0, D.nc*n3),
  KOKKOS_LAMBDA(const int t) {
    auto cell = [&](const int64_t e) {
      LcCell x = cs(e);
      if (w > 0) {
        x.chi *= 1 - static_cast<LcReal>((w == 1) ? rt(e).a.c : rt(e).b.c);
        x.s *= 1 - static_cast<LcReal>((w == 1) ? rt(e).a.s : rt(e).b.s);
      }
      return x;
    };
    const LcPos p = ce.Pos(t);
    if (ce.Off(p)) {return;}
    const int i = p.i, j = p.j, k = p.k;
    const LcShell h = ce.sh(i);
    const LcCell c = cell(t), z = {0.0, c.s};
    auto sl = [&](const LcCell l, const LcReal hl, const LcReal h, const LcCell u,
                  const LcReal hu) {return LcRise(c, l, hl, h, u, hu);};
    auto next = [&](const LcPos &o, const int f) {
      const LcPos a = ce.Next(o, f);
      return ce.Off(a) ? LcCell{0.0, 0.0} : cell(ce.Cell(a));
    };
    // the cell below or above: across layers the finer cells' volume mean, or the coarser
    // cell's own lateral slope taken to this column
    auto nb = [&](const int ii) {
      const int n2 = ce.sh(ii).n2;
      LcPos a = p;
      a.i = ii;
      if (n2 == h.n2) {return cell(ce.Cell(a));}
      LcCell o = {0.0, 0.0};
      if (n2 > h.n2) {
        const int q = n2/h.n2, q3 = ce.flat ? 1 : q;
        LcReal v = 0.0;
        for (int b = 0; b < q*q3; ++b) {
          a.j = j*q + b/q3;
          a.k = k*q3 + b % q3;
          const int64_t e = ce.Cell(a);
          const LcCell x = cell(e);
          const LcReal y = 1/iv(e/n3);
          v += y;
          o.chi += y*x.chi;
          o.s += y*x.s;
        }
        o.chi /= v;
        o.s /= v;
        return o;
      }
      const int q = h.n2/n2;
      a.j = j/q;
      a.k = ce.flat ? k : k/q;
      o = cell(ce.Cell(a));
      const LcReal b = LcRise(o, next(a, 2), 1.0, 1.0, next(a, 3), 1.0);
      const LcReal d = LcRise(o, next(a, 4), 1.0, 1.0, next(a, 5), 1.0);
      const LcReal y = LcReal(2*(j - a.j*q) + 1)/q - 1,
                    x = LcReal(2*(k - a.k*q) + 1)/q - 1;
      const LcReal f = o.s/(Kokkos::fabs(b) + Kokkos::fabs(d) + LcReal(1e-35));
      o.s += Kokkos::fmin(f, LcReal(1.0))*(y*b + x*d);
      return o;
    };
    LcSlope g;
    const bool lo = (i == 0), hi = (i == n1 - 1);
    const int im = lo ? (per ? n1 - 1 : 0) : i - 1, ip = hi ? (per ? 0 : i) : i + 1;
    g.a = sl((!lo || per) ? nb(im) : (m0 ? c : z), hr(im), hr(i),
             (!hi || per) ? nb(ip) : (m1 ? c : z), hr(ip));
    g.b = sl(next(p, 2), 1.0, 1.0, next(p, 3), 1.0);
    g.c = sl(next(p, 4), 1.0, 1.0, next(p, 5), 1.0);
    // (from the crossings' mean place on, LcPlace)
    float v[3] = {0.0f, 0.0f, 0.0f};
    if (dop) {
      const LcVec b = be(t);
      const LcWas r = (w == 0) ? LcWas() : ((w == 1) ? rt(t).a : rt(t).b);
      v[0] = static_cast<float>(b.a) - r.b[0];
      v[1] = static_cast<float>(b.b) - r.b[1];
      v[2] = static_cast<float>(b.c) - r.b[2];
    }
    Real X[3];
    pl(t/n3, v, X);
    const LcReal f = LcReal(1 - 1e-6)*c.s/(Kokkos::fabs(g.a)*(1 + Kokkos::fabs(X[0])) +
                                           Kokkos::fabs(g.b)*(1 + Kokkos::fabs(X[1])) +
                                           Kokkos::fabs(g.c)*(1 + Kokkos::fabs(X[2])) +
                                           LcReal(1e-35));
    if (f < 1) {g.a *= f; g.b *= f; g.c *= f;}
    if (w == 0) {
      gd(t) = g;
      return;
    }
    const LcSlope n = gd(t);
    // (S/gamma^4 as the walk has it, LcPack; y1: what the past state's 1/gamma^4 is
    // above)
    Real y = 1.0, y1 = 0.0;
    LcWas &r = (w == 1) ? rt(t).a : rt(t).b;
    if (dop) {
      const LcVec b = be(t);
      const Real u = 1.0/(static_cast<Real>(b.d)*b.d), a = LcGamWas(b, r);
      y = u*u;
      y1 = y*a*(2.0 - a)/((1.0 - a)*(1.0 - a));
    }
    r.g[0] = static_cast<float>(y*(n.a - g.a) - y1*g.a);
    r.g[1] = static_cast<float>(y*(n.b - g.b) - y1*g.b);
    r.g[2] = static_cast<float>(y*(n.c - g.c) - y1*g.c);
  });
  };
  grad(0);
  if (q != 0.0) {
    if (wtd) {   // (comoving, before LcWalkRate)
      Kokkos::parallel_for("lc_ratec", Kokkos::RangePolicy<DevExeSpace>(0, D.nc*n3),
      KOKKOS_LAMBDA(const int t) {rt(t).a.g[2] = rt(t).a.c; rt(t).b.g[2] = rt(t).b.c;});
    } else {
      grad(1);
      if (v0 != 0.0 && !D.one) {grad(2);}
    }
    if (dop) {LcWalkRate(D);}
  }
  if (D.mn != nullptr) {LcShellLanes(D, dop);}   // (S about the cells' centres)
  if (D.wall) {
    if (!D.told && D.me == 0 && cln_verbose > 0) {LcNodesCount(D);}
    LcEmpty(D, dop, cln_rcut_err, cln_verbose);
    D.told = true;
    if (!td) {LcNodes(D, dop);}   // (td: batch by batch, LcWindow)
  }
  LcPack(D, dop);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcFaceRise
//! \brief E and dS/dE of the own cells (D.eg) of the state in vray_cs, for LcNodes

void RadiationVet::LcFaceRise(LcData &D) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const LcCells ce = D.ce;
  auto org = D.org;
  auto eg = D.eg;
  const int64_t ne = D.nge;
  auto v = vray_cs;
  par_for("lc_rise", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke, id.js,
          id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    if (org(m,0) + i < id.is) {return;}   // (below the lines)
    const int64_t t = ce.Num(org(m,0) + i - id.is, org(m,1) + j - id.js,
                             org(m,2) + k - id.ks);
    eg(ne*t) = exp(v(m,5,k,j,i));
    for (int l = 1; l < ne; ++l) {eg(ne*t+l) = v(m,5+l,k,j,i);}
  });
}

//----------------------------------------------------------------------------------------
//! \fn void LcWalkRate
//! \brief the past states' S and chi (LcWas) as LcOne has them: S/gamma^4 and chi gamma

void LcWalkRate(LcData &D) {
  auto be = D.be;
  auto rt = D.rt;
  Kokkos::parallel_for("lc_rate", Kokkos::RangePolicy<DevExeSpace,
                       Kokkos::IndexType<int64_t>>(0, static_cast<int64_t>(D.nc)*D.n3),
  KOKKOS_LAMBDA(const int64_t t) {
    const LcVec b = be(t);
    LcRate y = rt(t);
    for (int e = 0; e < 2; ++e) {
      LcWas &r = e ? y.b : y.a;
      // (1 - gamma_V/gamma)
      const Real a = LcGamWas(b, r), g = 1.0 - a, h = a/(1.0 + sqrt(g));
      r.c = static_cast<float>(r.c + (1.0 - r.c)*h);
      r.s = static_cast<float>(r.s - (1.0 - r.s)*(a*(2.0 - a)/(g*g)));
    }
    rt(t) = y;
  });
}

//----------------------------------------------------------------------------------------
//! \fn void LcPack
//! \brief the cells as the walk and the tallies read them (LcOne), S about their
//! crossings' mean place (LcPlace), and with it the past states' S (LcWas): (S - S_V
//! less the change of what the place takes off)/(the new S)

void LcPack(LcData &D, const bool dop) {
  const int64_t nt = static_cast<int64_t>(D.nc)*D.n3;
  auto cs = D.cs;
  auto gd = D.gd;
  auto be = D.be;
  auto co = D.co;
  const LcPlace pl = D.pl;
  auto rt = D.rt;
  const bool wall = D.wall;
  const bool old = (D.qr != 0.0 && rt.size() > 0) && !wall;   // (wall: S_c is the cell's)
  const int n3 = D.n3;
  Kokkos::parallel_for("lc_pack", Kokkos::RangePolicy<DevExeSpace,
                       Kokkos::IndexType<int64_t>>(0, nt),
  KOKKOS_LAMBDA(const int64_t t) {
    const LcCell c = cs(t);
    const LcSlope g = gd(t);
    LcOne o = {c.chi, c.s, {0.0f, 0.0f, 0.0f}, {0.0f, 0.0f, 0.0f}};
    Real f = 1.0;
    if (dop) {
      const LcVec b = be(t);
      const Real w = 1.0/(static_cast<Real>(b.d)*b.d);
      f = w*w;
      o.chi = c.chi*b.d;
      o.s = c.s*f;
      o.b[0] = static_cast<float>(b.a);
      o.b[1] = static_cast<float>(b.b);
      o.b[2] = static_cast<float>(b.c);
    }
    o.g[0] = static_cast<float>(f*g.a);
    o.g[1] = static_cast<float>(f*g.b);
    o.g[2] = static_cast<float>(f*g.c);
    const int s = t/n3;
    const Real s0 = o.s;
    Real X[3];
    pl(s, o.b, X);
    o.o = wall ? 0.0 : o.g[0]*X[0] + o.g[1]*X[1] + o.g[2]*X[2];
    o.s = s0 - o.o;
    if (old) {
      LcRate y = rt(t);
      const Real i = (o.s > 0.0) ? 1.0/o.s : 0.0;
      y.a.s = static_cast<float>((s0*y.a.s - LcShift(pl, s, o, X, y.a))*i);
      y.b.s = static_cast<float>((s0*y.b.s - LcShift(pl, s, o, X, y.b))*i);
      rt(t) = y;
    }
    co(t) = o;
  });
}

}  // namespace radvet
