//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file lc_ends.cpp
//! \brief light that comes back in at an x1 end: mirrors and a periodic x1
//!
//!  called from: rays/lc_pass.cpp, rays/lc_restart.cpp (LcEnds), rays/lc_lag.cpp
//!  (LcEnds), rays/lc_stretch.cpp and others
//!  calls into: rays/lc_pass.cpp, rays/lc_batches.cpp (LcRanges)

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/lc_data.hpp"
#include "rad_vet/closure/rays/lc_ranks.hpp"
#include "rad_vet/closure/rays/lc_geo.hpp"
#include "rad_vet/closure/rays/lc_box.hpp"

namespace radvet {

// x1 mirrors: a line enters with the light that left the same surface cell towards the
// mirrored direction ((mu, -t) beside its own (mu, t) outwards), here the mean of the
// three nearest exits.  Inner face: the line of the same p, psi + pi, exactly.  A
// periodic x1: with the light that left the other end in its own direction, as far across
// the box as that has come: the lines of a direction are a finest cell apart and it comes
// between them, so each feeds the (up to three) lines beside it by its place among them.
// The light of a direction is kept and does not drift; to the nearest line alone it would
// run in rings that close after a few rounds and never meet a body beside them.  A base
// with an imposed net flux F: as a mirror, and 6 mu F/c more (D.fw), the light S + 3 mu
// F/c of diffusion where the gas at the base is opaque, F with nothing to absorb it where
// it is clear
void LcMirrors(LcData &D, const std::vector<lc::Line> &ln,
               const lc::MeshBox &Mb) {   // (all ranks' lines)
  if (!D.Turns()) {return;}
  const int nl = ln.size(), n3 = D.n3;
  D.eo = DvceArray2D<LcReal>("lc_eo", 2*nl, 5*n3);
  D.ei = DvceArray2D<LcReal>("lc_ei", 2*nl, 4*n3);
  D.en = DvceArray2D<LcReal>("lc_en", 2*nl, 4*n3);
  D.mw = DvceArray2D<LcReal>("lc_mw", 2*nl, 3);
  D.ms = DvceArray2D<int>("lc_ms", 2*nl, 3);
  D.md = DvceArray2D<int>("lc_md", 2*nl, 3);
  D.fw = DvceArray1D<LcReal>("lc_fw", 2*nl);
  if (D.fb) {
    auto fw = Kokkos::create_mirror_view(D.fw);
    for (int e = 0; e < 2*nl; ++e) {
      fw(e) = (e % 2 == 0 && ln[e/2].core) ? 6.0*fabs(ln[e/2].ue[0][0])*D.fl : 0.0;
    }
    Kokkos::deep_copy(D.fw, fw);
  }
  auto mw = Kokkos::create_mirror_view(D.mw);
  auto ms = Kokkos::create_mirror_view(D.ms), md = Kokkos::create_mirror_view(D.md);
  for (int e = 0; e < 2*nl && D.per; ++e) {
    // (a line's id: its direction, then its finest cell in the lane's.  The box's length
    // is no whole number c of cells across: it comes from c and c + 1 cells away, the
    // split the same for a direction and its mirror images)
    const int m[2] = {Mb.Coarse(0), Mb.Coarse(1)}, l = ln[e/2].id, per = m[0]*m[1];
    const int s[2] = {(l % per)/m[1], l % m[1]}, ring[2] = {Mb.Lanes(0), Mb.Lanes(1)};
    const double *u = ln[e/2].ue[1];
    int c[2], g[2];
    double f[2];
    for (int d = 0; d < 2; ++d) {
      const double z = (Mb.n[d] == 1) ? 0.0 :
                       (Mb.rf[Mb.n1] - Mb.rf[0])*u[1+d]/(u[0]*Mb.h[d]);
      c[d] = static_cast<int>(fabs(z)); f[d] = fabs(z) - c[d];
      g[d] = ((z < 0.0) == (e % 2 == 0)) ? 1 : -1;
    }
    const int b = (f[1] > f[0]);   // (the direction with the larger rest)
    const double w[3] = {1.0 - f[b], f[b] - f[1-b], f[1-b]};
    for (int a = 0; a < 3; ++a) {
      int q[2], t[2];
      for (int d = 0; d < 2; ++d) {
        const int x = s[d] + g[d]*(c[d] + ((a == 2 || (a == 1 && d == b)) ? 1 : 0));
        q[d] = ((x % m[d]) + m[d]) % m[d];
        t[d] = ((((x - q[d])/m[d]) % ring[d]) + ring[d]) % ring[d];
      }
      // (lanes: an upper end's are counted from its line's at the lower one)
      const int o = l - l % per + q[0]*m[1] + q[1], up = (e % 2 == 0) ? 1 : 0;
      mw(e,a) = w[a]; ms(e,a) = 2*o + up;
      md(e,a) = (t[0] << lc::kBoxBits) | t[1];
    }
  }
  std::vector<std::vector<int>> at(D.per ? 0 : D.nct + D.nc);   // (a surface cell's ends)
  for (int e = 0; e < 2*nl && !D.per; ++e) {
    const bool in = (e % 2 == 0 && ln[e/2].core);
    const int *c = ln[e/2].e[e % 2];
    at[(in ? 0 : D.nct) + D.hs[c[0]].c0 + c[1]].push_back(e);
  }
  for (size_t x = 0; x < at.size(); ++x) {
    // (the cells whose exits feed cell x's ends; way: the exit's lateral direction,
    // turned)
    const auto &v = at[x];
    for (int e : v) {
      const double *u = ln[e/2].ue[e % 2];
      int b[3] = {e, e, e};
      double d[3] = {1.0e300, 1.0e300, 1.0e300};
      for (int o : v) {
        const double *w = ln[o/2].ue[o % 2];
        double q = SQR(w[0] - u[0]) + SQR(w[1] + u[1]) + SQR(w[2] + u[2]);
        int c = o;
        for (int a = 0; a < 3; ++a) {
          if (q < d[a]) {std::swap(q, d[a]); std::swap(c, b[a]);}
        }
      }
      double sw = 0.0, g[3];
      for (int a = 0; a < 3; ++a) {
        g[a] = (d[a] < 1.0e299) ? ln[b[a]/2].wd/(d[a] + 1.0e-14) : 0.0;
        sw += g[a];
      }
      for (int a = 0; a < 3; ++a) {
        mw(e,a) = g[a]/sw;
        ms(e,a) = b[a];
        const int x = ln[e/2].e[e % 2][2], y = ln[b[a]/2].e[b[a] % 2][2];
        if (D.ce.g == LC_CART) {
          const int l3 = D.ce.l3, l2 = n3/l3, m = (1 << lc::kBoxBits) - 1;
          md(e,a) = ((((x >> lc::kBoxBits) - (y >> lc::kBoxBits) + l2) % l2)
                     << lc::kBoxBits) |
                     (((x & m) - (y & m) + l3) % l3);
          continue;
        }
        md(e,a) = (D.ce.g == LC_CS) ? lc::MeshCs::Lanes().div[x][y]
                                      : ((x - y) % n3 + n3) % n3;
      }
    }
  }
  Kokkos::deep_copy(D.mw, mw); Kokkos::deep_copy(D.ms, ms); Kokkos::deep_copy(D.md, md);
}

namespace {

constexpr int kLcRounds = 4096;   // (LcTurn)

// The light x that enters at the x1 ends from the last pass's exits y; its largest change
// over the largest light.  A way lets out y + t (x' - x) for another entering light x',
// its share t known from a pass with p more light at every end (how 1: that pass): with
// it the rounds that light makes from end to end are summed here, without the lines,
// until they add nothing.  how 0: t not known, one round; 2: known.  tm: no more than
// this can come through (kLcRounds of them do not end in a periodic box with next to
// nothing on the way: the light of a direction is then the same at all its ends but for
// what a round changes, d, and loses the share g of itself a round, so all the rounds
// that are left add d/g.  Taken only if the next round then changes the light less than
// it does without: not where light still swings from end to end.  g = 0: nothing decides
// that light, it stays what it is)
Real LcTurn(LcData &D, const bool td, const int how, const LcReal tm, Real &p) {
  auto eo = D.eo, x = D.ei, en = D.en, mw = D.mw;
  auto fw = D.fw;
  const bool fb = D.fb;
  auto ms = D.ms, md = D.md;
  const LcCells ce = D.ce;
  const int n3 = D.n3, ne = D.eo.extent(0);
  const bool per = D.per;
  if (D.nr > 1) {   // (the ends of all lines)
    std::vector<int64_t> o;
    for (int l : D.lr) {o.push_back(static_cast<int64_t>(10*l)*n3);}
    LcAll(DvceArray1D<LcReal>(eo.data(), eo.size()), o, D);
  }
  // en: by the end a way enters at, its x and y, t, the next x
  const Kokkos::RangePolicy<DevExeSpace> all(0, ne*n3);
  const LcReal pi = (how == 1) ? 1.0/p : 0.0;
  Real vm = 0.0;
  Kokkos::parallel_reduce("lc_share", all, KOKKOS_LAMBDA(const int q, Real &v) {
    const int e = q/n3, a = q % n3;
    // (I, summed where it is known)
    const LcReal y = td ? eo(e^1,4*n3 + a) : eo(e^1,a);
    if (how == 1) {
      en(e,2*n3 + a) = fmin(fmax((y - en(e,n3 + a))*pi, LcReal(-1.0)), tm);
      x(e,a) = en(e,a);
    } else {
      en(e,a) = x(e,a);
      en(e,n3 + a) = y;
      if (how == 0) {en(e,2*n3 + a) = 0.0;}
    }
    // (the light is known to the round-off of its steady part, though it may be far below
    // that)
    v = fmax(v, fmax(fabs(en(e,n3 + a)), fabs(eo(e^1,a))));
  }, Kokkos::Max<Real>(vm));
  const Real s = (vm > 0.0) ? 1.0/vm : 0.0;
  Real d0 = 0.0;
  int k = 0;
  for (; k < kLcRounds; ++k) {
    Real dm = 0.0;
    Kokkos::parallel_for("lc_round", all, KOKKOS_LAMBDA(const int q) {
      const int e = q/n3, a = q % n3;
      LcReal z = 0.0, z0 = 0.0;
      for (int b = 0; b < 3; ++b) {
        const int f = ms(e,b)^1, l = ce.Lane(a, md(e,b));
        const LcReal y = en(f,n3 + l) + en(f,2*n3 + l)*(x(f,l) - en(f,l));
        // (as a change of the first: uniform light stays it)
        if (per && b == 0) {z0 = y;}
        z += mw(e,b)*(y - z0);
      }
      z += z0;
      en(e,3*n3 + a) = fb ? fmax(z + fw(e), LcReal(0.0)) : z;
    });
    Kokkos::parallel_reduce("lc_roundx", all, KOKKOS_LAMBDA(const int q, Real &d) {
      const int e = q/n3, a = q % n3;
      d = fmax(d, fabs(en(e,3*n3 + a) - x(e,a)));
      x(e,a) = en(e,3*n3 + a);
    }, Kokkos::Max<Real>(dm));
    if (how == 0 || dm == 0.0 || (k > 1 && dm >= d0)) {break;}
    d0 = dm;
  }
  if (k == kLcRounds && per) {
    // (the largest change of a round, before and after the sum)
    Real dm = 0.0, dn = 0.0;
    Kokkos::parallel_reduce("lc_roundz", all, KOKKOS_LAMBDA(const int q, Real &v) {
      const int e = q/n3, a = q % n3;
      LcReal d = 0.0;
      for (int b = 0; b < 3; ++b) {
        const int f = ms(e,b)^1, l = ce.Lane(a, md(e,b));
        d += mw(e,b)*(en(f,n3 + l) + en(f,2*n3 + l)*(x(f,l) - en(f,l)) - x(e,a));
      }
      en(e,3*n3 + a) = d;
      v = fmax(v, fabs(d));
    }, Kokkos::Max<Real>(dm));
    // g: what the rounds make of the share 1 - t that each way keeps, over what is left
    // of 1
    DvceArray2D<Real> g("lc_loss", ne, 3*n3);
    for (k = 0; k <= kLcRounds; ++k) {
      const bool first = (k == 0);
      Kokkos::parallel_for("lc_loss", all, KOKKOS_LAMBDA(const int q) {
        const int e = q/n3, a = q % n3;
        Real z = 0.0;
        for (int b = 0; b < 3; ++b) {
          const int f = ms(e,b)^1, l = ce.Lane(a, md(e,b));
          z += mw(e,b)*(first ? 1.0 - en(f,2*n3 + l) : en(f,2*n3 + l)*g(f,l));
        }
        g(e,n3 + a) = z;
      });
      Kokkos::parallel_for("lc_lossx", all, KOKKOS_LAMBDA(const int q) {
        const int e = q/n3, a = q % n3;
        g(e,2*n3 + a) += g(e,a);
        g(e,a) = g(e,n3 + a);
      });
    }
    Kokkos::parallel_for("lc_sum", all, KOKKOS_LAMBDA(const int q) {
      const int e = q/n3, a = q % n3;
      const Real w = g(e,a)/(1.0 - g(e,2*n3 + a));
      g(e,n3 + a) = (w > std::numeric_limits<Real>::epsilon()) ? en(e,3*n3 + a)/w : 0.0;
    });
    Kokkos::parallel_reduce("lc_sumz", all, KOKKOS_LAMBDA(const int q, Real &v) {
      const int e = q/n3, a = q % n3;
      Real d = en(e,3*n3 + a);
      for (int b = 0; b < 3; ++b) {
        const int f = ms(e,b)^1, l = ce.Lane(a, md(e,b));
        d += mw(e,b)*(en(f,2*n3 + l)*g(f,n3 + l) - g(e,n3 + a));
      }
      v = fmax(v, fabs(d));
    }, Kokkos::Max<Real>(dn));
    if (dn < dm) {
      Kokkos::parallel_for("lc_sumx", all, KOKKOS_LAMBDA(const int q) {
        x(q/n3,q % n3) += g(q/n3,n3 + q % n3);
      });
    }
  }
  Real c = 0.0;
  Kokkos::parallel_reduce("lc_turn", all, KOKKOS_LAMBDA(const int q, Real &d) {
    d = fmax(d, fabs(x(q/n3,q % n3) - en(q/n3,q % n3)));
  }, Kokkos::Max<Real>(c));
  p = vm;
  return c*s;
}

}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcTurns
//! \brief x1 mirrors and periodic x1 ends: passes until the light that enters there is
//! the one that leaves.  Only I = L + e has to be the same at both ends, so L enters with
//! all of it, x, and e with none; x is held with the cells' states (LcEnds), and a
//! past's L_V enters with its own.  Settled light then has no lag, uniform gas its own
//! light to the last bit, and a round of the box takes exp(-(depth + q length)) of an
//! error of x, also where the box is empty and the steady light alone would go round
//! until it meets matter.  Where two passes do not end it, one with more light at every
//! end tells the share of it that comes through, exact as the walk is linear in x but
//! where it keeps light from falling below 0, and the next has the answer.  From I^n's x
//! each time, so that a step tried again and a restart repeat the passes.  The light, the
//! lag and x are those of the last pass, whose x no round changes by more than the
//! tolerance.  top >= 0: a pass that may be the last (the build before took as many) is
//! booked as it is walked (LcLeaves); true: the sums are there

bool RadiationVet::LcTurns(LcData &D, const bool dop, const bool td, const Real top) {
  if (!D.Turns()) {return false;}
  D.wi[0] = D.wi[1] = -1;
  LcRanges(D);
  auto x = D.ei;
  auto xa = D.xa, xb = D.xb;
  const int n3 = D.n3, nh = n3 + D.ah + ((D.ah == 0) ? 1 : 0), ah = D.ah,
            ne = x.extent(0);
  const int e0 = 2*D.lr[D.me], e1 = e0 + 2*D.nl;
  const bool in = (xa.size() > 0);
  if (in) {
    Kokkos::parallel_for(
        "lc_ends", Kokkos::RangePolicy<DevExeSpace>(0, ne*n3),
        KOKKOS_LAMBDA(const int q) {
          x(q/n3,q % n3) = xa(static_cast<int64_t>(q/n3)*nh + ah + q % n3);
        });
  }
  // (what the past states' L_V lack of it; none is known: they entered with the same)
  auto was = [&]() {
    Kokkos::parallel_for("lc_endw", Kokkos::RangePolicy<DevExeSpace>(e0*n3, e1*n3),
    KOKKOS_LAMBDA(const int q) {
      const int e = q/n3, a = q % n3;
      const int64_t t = static_cast<int64_t>(e)*nh + ah + a;
      x(e,n3 + a) = in ? x(e,a) - xa(t) : 0.0;
      x(e,2*n3 + a) = in ? x(e,a) - xb(t) : 0.0;
      x(e,3*n3 + a) = 0.0;
    });
  };
  was();
  // tol, the passes: as far as a line's light is known, or until they gain no more.  A
  // limit above that leaves the light at the ends behind by its change at every step: a
  // wave of 1e-6 of the light had 1 to 7 % of it missing, the more the more steps and the
  // more often light crosses the box.  rnd, the warning: the lag's crossings are floats
  const Real tol =
      std::max(cln_tol, static_cast<Real>(std::numeric_limits<LcReal>::epsilon()));
  const Real rnd =
      std::max(tol, static_cast<Real>(td ? std::numeric_limits<float>::epsilon() : 0.0));
  // wd: of light put wrong at an end only what goes there within the step counts, against
  // what the end's cell holds (a step much below a cell's crossing time: next to
  // nothing).  tm: a way through a periodic x1 is as long as the box
  const auto &ms = pmy_pack->pmesh->mesh_size;
  const Real qc = td ? static_cast<Real>(D.qr) : 0.0;
  const Real hx = ms.x1max - ms.x1min, wd = 1.0/std::max(1.0, qc*hx/D.n1);
  const LcReal tm = D.per ? std::exp(-qc*hx) : 1.0;
  // np1: the pass before the one with more light.  The second where light may be spent on
  // its way through the box: in the step, or in the gas (each shell's most transparent
  // cell)
  int np1 = 2;
  if (D.per && tm > tol) {
    DvceArray1D<Real> c("lc_endc", D.n1);
    auto cs = D.cs;
    auto sl = D.ce.sl;
    Kokkos::deep_copy(c, std::numeric_limits<Real>::max());
    Kokkos::parallel_for(
        "lc_endc",
        Kokkos::RangePolicy<DevExeSpace, Kokkos::IndexType<int64_t>>(
            0, static_cast<int64_t>(D.nc)*n3),
        KOKKOS_LAMBDA(const int64_t t) {
          Kokkos::atomic_min(&c(sl(t/n3).i), static_cast<Real>(cs(t).chi));
        });
    auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), c);
    Real tau = qc*hx;
    for (int i = 0; i < D.n1; ++i) {tau += h(i)*(D.rf[i+1] - D.rf[i]);}
    if (std::exp(-tau) > tol) {np1 = 1;}
  }
  auto en = D.en;
  const Kokkos::RangePolicy<DevExeSpace> all(0, ne*n3);
  Real d = 0.0, d0 = 0.0, p = 0.0;
  int np = 0, how = 0;
  bool put = false;
  std::string txt;
  // (the moments of I^n itself, a past state's steady light: nothing to find)
  for (bool on = !(td && in && (D.rest ? D.dim : vgd_tdq < 0.0)); on;) {
    // (the first pass of all: with S; no light to keep)
    const bool s = (np == 0 && !in);
    put = (top >= 0.0 && !s && how != 1 && np + 1 >= D.npl);
    Kokkos::deep_copy(DevExeSpace(), D.cnt, 0.0);
    if (put) {
      LcLeaves(D, top, [&](const int b) {LcWalkOn(D, dop, td, b, false);});
    } else {
      for (int b = 0; b < D.nb; ++b) {LcWalkOn(D, dop, td, b, s);}
    }
    d = wd*LcTurn(D, td, how, tm, p);
    ++np;
    if (cln_verbose > 0) {
      char c[16];
      std::snprintf(c, sizeof(c), " %.1e", d);
      txt += c;
    }
    if (how == 1) {   // (the shares are known: x is the answer, but for round-off)
      how = 2;
      d0 = std::numeric_limits<Real>::max();
    } else {
      // (a second pass has the answer to more digits where the light is spent on its way)
      on = s ? !D.loc
             : (d > ((np == 1 && np1 == 2) ? cln_tol : tol) && !(how == 2 && d >= d0));
      d0 = d;
      if (!on && !s) {   // (the light walked last is that of the x before)
        Kokkos::parallel_for("lc_endx", all, KOKKOS_LAMBDA(const int q) {
          x(q/n3,q % n3) = en(q/n3,q % n3);
        });
      } else if (on && how == 0 && !s &&
                 np >= np1) {   // (light goes round: the shares, by p more)
        how = 1;
        Kokkos::parallel_for("lc_endp", all, KOKKOS_LAMBDA(const int q) {
          x(q/n3,q % n3) = en(q/n3,q % n3) + p;
        });
      }
    }
    was();
  }
  if (np > 0) {D.npl = np;}
  if (cln_verbose > 0 && D.me == 0 && np > 0) {
    std::printf("RAYLC cycle %d: x1 ends, %d passes, changes%s\n",
                pmy_pack->pmesh->ncycle, np, txt.c_str());
  }
  // (what the round-off of a line's crossings can add up to is no fault)
  if (D.me == 0 && !D.loc &&
      d > rnd*std::max(1.0, static_cast<Real>(D.nsg)/D.lr.back())) {
    std::printf(
        "CLEAN WARNING cycle %d: rays: the light that enters at the x1 ends is not the "
        "one "
        "that leaves, by %.1e of the largest, after %d passes\n",
        pmy_pack->pmesh->ncycle, d, np);
  }
  if (D.xc.size() > 0) {
    auto xc = D.xc;
    Kokkos::parallel_for(
        "lc_endk", Kokkos::RangePolicy<DevExeSpace>(0, ne*n3),
        KOKKOS_LAMBDA(const int q) {
          xc(static_cast<int64_t>(q/n3)*nh + ah + q % n3) = x(q/n3,q % n3);
        });
  }
  if (!put) {Kokkos::deep_copy(DevExeSpace(), D.cnt, 0.0);}
  return put;
}

// the light that entered at the x1 ends with the state x of the cells, (end, lane) of all
// lines (none: not known); make: x's own, to be written
DvceArray1D<Real> RadiationVet::LcEnds(const RayArr5D &x, const bool make) {
  DvceArray1D<Real> o;
  if (!x.is_allocated() || !lcs->Turns() || lc_old == 0) {return o;}
  decltype(lc_ends) k;
  for (auto &p : lc_ends) {
    const bool own = SameLight(p.first, x);
    if (own) {o = p.second;}
    if (own ? !make : (SameLight(p.first, vgd_tds) || SameLight(p.first, vgd_tdp) ||
                       SameLight(p.first, vgd_tdo))) {k.push_back(p);}
  }
  if (!make) {return o;}
  if (o.size() == 0) {
    o = DvceArray1D<Real>("lc_ends", lcs->ei.extent(0)*static_cast<size_t>(lcs->n3 + 1));
  }
  k.push_back({x, o});
  lc_ends = k;
  return o;
}

}  // namespace radvet
