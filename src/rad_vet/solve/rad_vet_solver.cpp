//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_solver.cpp
//! \brief the linear solve for E: the operator A E = E (1 + h c kE (1-r)) + h div
//! F_lin(E) and right-preconditioned BiCGStab on it.
//!
//!  called from: rad_vet_passes.cpp (SolveBiCGStab)
//!  calls into: rad_vet_bvals.cpp, rad_vet_newton.cpp, rad_vet_layers.cpp
//!  (LayerOperatorMatch), rad_vet_precond.cpp (Precondition)

#include <algorithm>
#include <cstdio>
#include <array>
#include <cmath>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <type_traits>
#include <utility>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "bvals/bvals.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "eos/eos.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_kirch.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/matter/rad_vet_opacity.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "rad_vet/grid/rad_vet_reduce.hpp"
#include "rad_vet/solve/rad_vet_flux.hpp"
#include "rad_vet/rad_vet_phase.hpp"
#include "utils/scratch_view.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ApplyOperator
//! \brief w(dst) = A w(src) over the active cells; src's exchange overlaps the inner
//! cells; the cross flux by its donor form, after a solve's first pass whole
//! (CrossOperator); div >= 0: over w(div)

void RadiationVet::ApplyOperator(const int src, const int dst, const int div) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int is = indcs.is, js = indcs.js, ks = indcs.ks;
  auto wa = (src < cln_w.ns) ? cln_w.s : cln_w.o;   // (src's array, CLW_NS)
  const int ws = (src < cln_w.ns) ? src : src - cln_w.ns;
  // (the 19-point stencil reads the first ghost layer only: an exchange of depth 1)
  GhostFill(wa, ws, 1, true, 1, 1);
  const std::function<void()> fin = [&]() {GhostFill(wa, ws, 1, true, 2);};
  // (the operator from its rows, PreconditionerSetup)
  auto w = cln_w;
  auto st = cln_st;
  const bool md = pmy_pack->pmesh->multi_d, td = pmy_pack->pmesh->three_d;
  const bool cub = pmy_pack->pmesh->use_cubed_sphere;
  // (the division in the rows' own pass, but where a match or a mean follows the rows)
  const bool dv = div >= 0 && !pmy_pack->pmesh->layered && !MlatSolve();
  const bool s7 = cln_st7;   // (7-point rows: the slots past 6 are zero, not read)
  auto f = KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    Real a = 0.0;
#pragma unroll
    for (int s = 0; s < (s7 ? 7 : CLN_ST); ++s) {
      int dk, dj, di;
      StOff(s, dk, dj, di);
      if (!StUsed(dk, dj, di, md, td, cub)) continue;
      a += st(m,s,k-ks,j-js,i-is)*w(m,src,k+dk,j+dj,i+di);
    }
    w(m,dst,k,j,i) = dv ? a/w(m,div,k,j,i) : a;
  };
  OverlapFor("cln_apply_st", pmy_pack, true, f, fin);
  LayerOperatorMatch(src, dst);
  if (cln_xop) CrossOperator(src, dst, dv ? div : -1);
  MlatMean(dst);
  if (div < 0 || dv) return;
  par_for("cln_scale", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, ks, indcs.ke, js,
          indcs.je, is, indcs.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    w(m,dst,k,j,i) = w(m,dst,k,j,i)/w(m,div,k,j,i);
  });
}

//----------------------------------------------------------------------------------------
//! \fn int RadiationVet::SolveBiCGStab
//! \brief right-preconditioned BiCGStab for A X = B from the given X (cln_w); returns
//! the iteration count, negative if not converged

int RadiationVet::SolveBiCGStab() {
  const radvet::PhaseMark ph_mark("ph:mom_krylov");
  // the line solves' factorization: made anew in each linear solve, dropped at its end
  // (its memory is the arena's solver region, ray scratch outside the solve)
  struct PcrfScope {
    RadiationVet *p;
    explicit PcrfScope(RadiationVet *q) : p(q) {
      p->cln_pcrf_on = true;
      std::fill(p->cln_pcrf_ok.begin(), p->cln_pcrf_ok.end(), 0);
    }
    ~PcrfScope() {
      p->cln_pcrf_on = false;
      std::fill(p->cln_pcrf_ok.begin(), p->cln_pcrf_ok.end(), 0);
    }
  } pcrf_scope(this);
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  WorkVec w = cln_w;
  // the budget, in the Newton passes (a single solve keeps solver_tol in its
  // own norm): the rows over their gross terms S (RightHandSide), W A X = W B with
  // W = 1/S, right-preconditioned by M^-1 W^-1, so that every norm below is the budget's
  // (cln_ewr -3: the closure pass, in that norm to 0.1 newton_conv_max)
  const bool bud = cln_bon && (cln_ewr > -1.5 || cln_ewr < -2.5);
  const int sx = CLW_X, sb = bud ? CLW_BW : CLW_B;
  const int sr = CLW_R, sr0 = CLW_R0;
  const int sp = CLW_P, sv = CLW_V;
  const int ss = CLW_S, sq = CLW_Q;
  const int sy = CLW_Y, sz = CLW_Z;

  // w(dst) = sa w(a) + sb w(b)
  auto axpby = [&](const int dst, const int a, const Real sa, const int b,
                   const Real sb_) {
    par_for("cln_axpby", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      w(m,dst,k,j,i) = sa*w(m,a,k,j,i) + sb_*w(m,b,k,j,i);
    });
  };
  // (W^-1 and W in the passes that form their vectors: W A in the operator's, W^-1 p and
  // W^-1 s (CLW_PW, M's argument) where p and s are updated)
  auto apply = [&](const int src, const int dst) {
    ApplyOperator(src, dst, bud ? CLW_SE : -1);
  };
  auto precondition = [&](const int src, const int dst) {
    Precondition(bud ? CLW_PW : src, dst);
  };
  MlatMean(CLW_X);
  if (bud) {
    par_for("cln_scale", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      w(m,CLW_BW,k,j,i) = w(m,CLW_B,k,j,i)/w(m,CLW_SE,k,j,i);
    });
  }
  auto dots = [&](const int n, const std::array<int, 4> ab) {
    return GlobalDots(w, n, ab);
  };

  // (re)start from the true residual with r0 = r.  A breakdown (r0.r at rounding level,
  // r0.v or omega zero) restarts; a second one right after a restart fails.  Updates and
  // their dots share a pass (GlobalSums); four reductions per iteration.  Convergence of
  // the recursive residual is confirmed on the true one (<= 10 tol), else restart
  Real rho = 1.0, alpha = 1.0, omega = 1.0, rr = 0.0, r0r0 = 0.0, rho_new = 0.0, bb = 0.0;
  int it0 = 0;
  // max_i |r_i| of the vector a sum pass just formed, in the same
  // reduction (GlobalSumsMax); rmx of r, smx of s
  const bool mn = bud;
  Real rmx = 0.0, smx = 0.0;
  auto gr = KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    return fabs(w(m,sr,k,j,i));
  };
  auto gs = KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    return fabs(w(m,ss,k,j,i));
  };
  Real rcm = -1.0, scm = -1.0;   // (GlobalSumsMax's h: none formed)
  // (g, h: device lambdas made above; none may be defined inside this generic lambda)
  auto sums = [&](const char *nm, const int n, const auto &f, const auto &g,
                  const auto &h) {
    if (!mn) {
      const auto d = GlobalSums(pmy_pack, nm, n, f);
      return std::array<Real, 4>{d[0], d[1], 0.0, -1.0};
    }
    return GlobalSumsMax(pmy_pack, nm, n, f, g, h, false);
  };
  auto restart = [&](const int it, const bool force = false) {
    if (it == it0 + 1 && !force) return false;
    apply(sx, sr);
    const int n = (it < 0) ? 2 : 1;
    const auto d = sums("cln_dot_rst", n,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &s0,
                  Real &s1) {
      // (r = b - A x, r0 = r, p = v = 0)
      w(m,sr,k,j,i) = w(m,sb,k,j,i) - w(m,sr,k,j,i);
      w(m,sr0,k,j,i) = w(m,sr,k,j,i);
      w(m,sp,k,j,i) = 0.0;
      w(m,sv,k,j,i) = 0.0;
      s0 += w(m,sr,k,j,i)*w(m,sr,k,j,i);
      if (n > 1) s1 += w(m,sb,k,j,i)*w(m,sb,k,j,i);
    }, gr, gr);
    rmx = d[2];
    rcm = d[3];
    rho = alpha = omega = 1.0;
    rr = r0r0 = rho_new = d[0];
    if (it < 0) bb = d[1];
    it0 = it;
    return true;
  };
  restart(-1);
  cln_swp2 = false;
  const Real rr0 = rr;
  Real tol = cln_tol*fmax(std::sqrt(bb), 1.0e-300);
  const Real eps = std::numeric_limits<Real>::epsilon();
  // no residual is known below the round-off of the row's own terms, |b| + |A||X| (2 a_i X_i
  // where E is smooth).  With next to no loss, in thin gas and at a large step, |b| lies far
  // below it: the fluxes through a cell are large and cancel (a steady start in a periodic box)
  bool shut = false;
  if (!bud) {
    const Real g = sums("cln_dot_row", 1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &s0, Real &) {
      s0 += SQR(fabs(w(m,sb,k,j,i)) + 2.0*fabs(w(m,CLW_A0,k,j,i)*w(m,sx,k,j,i)));
    }, gr, gr)[0];
    if (eps*std::sqrt(g) > tol) {
      tol = eps*std::sqrt(g);
      shut = true;
      for (const int b : {ibc_x1min, ibc_x1max, ibc_x2min, ibc_x2max, ibc_x3min, ibc_x3max}) {
        shut = shut && (b == VET_IBC_PERIODIC || b == VET_IBC_REFLECT);
      }
    }
  }
  // the total of E is lost in that round-off where no light leaves the mesh.  E of the cells
  // that only fluxes hold, by the share z = 1 - a/A0 of the row that is flux (a = 1 + h c kE +
  // work; an opaque cell: 0, its gas holds it), is one more unknown, X + d z X, and its row the
  // others' sum with z: d sum z A (z X) = sum z r.  Sums of all rows have no fluxes: sum r =
  // sum (b - a X), sum A y = sum a y, and only (1 - z) r is left of the residual's round-off
  auto total = [&](const int it) {
    if (!shut) return it;
    const SolveArgs x = MakeArgs();
    const SolveArgs *px = DevArgs(x, 0);
    auto own = KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const Real q = px->feedback ? w(m,CLW_RY,k,j,i) : 1.0;   // (StencilRow's c[0])
      return 1.0 + px->h*px->c*px->op(m,VET_OP_E,k,j,i)*q + w(m,CLW_PD,k,j,i);
    };
    const auto t = sums("cln_dot_tot", 2,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &s0, Real &s1) {
      const Real v = CellVolume(*px, m, k, j, i), a = own(m, k, j, i);
      const Real u = fmin(a/w(m,CLW_A0,k,j,i), 1.0), b = w(m,sb,k,j,i), l = a*w(m,sx,k,j,i);
      s0 += v*((b - l) - u*w(m,sr,k,j,i));
      s1 += v*(1.0 - u)*(fabs(b) + fabs(l));
      w(m,sp,k,j,i) = (1.0 - u)*w(m,sx,k,j,i);
    }, gr, gr);
    if (!(fabs(t[0]) > cln_tol*t[1])) return it;   // (solved, as the others)
    apply(sp, sv);
    const Real z = sums("cln_dot_shr", 1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &s0, Real &) {
      const Real a = own(m, k, j, i);
      s0 += CellVolume(*px, m, k, j, i)*(a*w(m,sp,k,j,i) -
                                         fmin(a/w(m,CLW_A0,k,j,i), 1.0)*w(m,sv,k,j,i));
    }, gr, gr)[0];
    const Real d = (z > 0.0) ? t[0]/z : -1.0;
    if (!(d > -1.0)) return -std::max(it, 1);   // (the total is not known: a failed solve)
    axpby(sx, sx, 1.0, sp, d);
    return it;
  };
  // the budget's tests on max_i |r_i|, the norm of the pass's own test
  // (an L2 norm above sqrt(N) t has its max above t: not reduced)
  const Real sqn = std::sqrt(static_cast<Real>(pmy_pack->pmesh->nmb_total)*
                             (ie - is + 1)*(je - js + 1)*(ke - ks + 1));

  // Eisenstat-Walker forcing (choice 2, safeguarded) on |r0|, the Newton residual of the
  // pass in the budget's norm
  if (bud && cln_ewr < -2.5) {
    tol = 0.1*((cln_acc > 0.0) ? cln_acc : cln_bmax);
    // at least a factor 10 below the start, which a quiet surface leaves below 0.1
    // newton_conv_max (0 iterations, and a time error of 0)
    tol = fmin(tol, 0.1*fmax(rmx, cln_tol_nl));
  } else if (bud) {
    const Real r0 = mn ? rmx : std::sqrt(rr);
    Real eta = 0.1;
    if (cln_ewr > 0.0) {
      eta = 0.9*SQR(r0/cln_ewr);
      if (0.9*SQR(cln_eta) > 0.1) eta = fmax(eta, 0.9*SQR(cln_eta));
      eta = fmin(eta, 0.1);
    }
    cln_ewr = r0;
    cln_eta = eta;
    // (newton_acc: a pass that may be the last one to the accuracy itself.  The new state
    // takes the fluxes of X, so what is left of a row's residual goes into the cell's E)
    tol = (cln_acc > 0.0 && cln_last) ? 0.5*cln_acc : fmax(eta*r0, 0.1*cln_tolb);
  }
  // not with the budget: also
  // require max_i |r_i|/(a_i E_i) <= cnorm, a_i the diagonal, E_i the max of E^k and |X|
  // over the stencil (an M-matrix row's round-off bound, Oettli-Prager), since the |b|
  // test alone leaves faint regions unconverged.  If this stalls with the global test
  // met, it is at round-off: converged
  constexpr Real cnt = 1.0e-10;
  const Real efl = e_floor;
  auto conv = [&](const int s, const Real r2, const Real vm, const Real t,
                  const Real hm) {
    if (!(std::sqrt(r2) <= t) && !(mn && std::sqrt(r2) <= sqn*t && vm <= t)) {
      return false;
    }
    if (bud) return true;
    if (!bud) GhostFill(w, sx, 1, 0, 1);   // (X's ghosts: those of the last apply of X)
    Real a = 0.0;
    const int dj = pmy_pack->pmesh->multi_d, dk = pmy_pack->pmesh->three_d;
    // (a flat range; a max is order-independent)
    const int ni = ie - is + 1, nji = (je - js + 1)*ni, nkji = (ke - ks + 1)*nji;
    Kokkos::parallel_reduce("cln_cnorm", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            (nmb1 + 1)*nkji),
    KOKKOS_LAMBDA(const int idx, Real &mx) {
      const int m = idx/nkji, k = ks + (idx - m*nkji)/nji;
      const int j = js + (idx - m*nkji - (k - ks)*nji)/ni, i = is + idx%ni;
      Real e = fmax(w(m,CLW_EK,k,j,i), efl);
      for (int o = -1; o <= 1; o += 2) {
        e = fmax(e, fmax(fabs(w(m,sx,k,j,i+o)), fabs(w(m,sx,k,j+o*dj,i))));
        e = fmax(e, fmax(fabs(w(m,sx,k+o*dk,j,i)), fabs(w(m,sx,k,j,i))));
      }
      mx = fmax(mx, fabs(w(m,s,k,j,i))/fmax(cnt*fabs(w(m,CLW_A0,k,j,i))*e, 1.0e-300));
    }, Kokkos::Max<Real>(a));
    return GlobalReduce(a, true) <= 1.0;
  };
  cln_rlin = rmx;
  if (conv(sr, rr, rmx, tol, rcm)) return total(0);
  auto done = [&](const int it) {
    if (!restart(it, true)) return false;
    cln_rlin = rmx;
    return conv(sr, rr, rmx, ((cln_acc > 0.0 && cln_last) ? 2.0 : 10.0)*tol, rcm);
  };

  for (int it = 1; it <= cln_maxit; ++it) {
    if (!(fabs(rho_new) > eps*std::sqrt(r0r0*rr))) {
      if (restart(it)) continue;
      return -it;
    }
    const Real beta = (rho_new/rho)*(alpha/omega);
    rho = rho_new;
    par_for("cln_pupdate", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      w(m,sp,k,j,i) = w(m,sr,k,j,i) + beta*(w(m,sp,k,j,i) - omega*w(m,sv,k,j,i));
      if (bud) w(m,CLW_PW,k,j,i) = w(m,sp,k,j,i)*w(m,CLW_SE,k,j,i);
    });
    precondition(sp, sy);
    apply(sy, sv);
    const Real r0v = dots(1, {sr0, sv, 0, 0})[0];
    if (!std::isfinite(r0v) || r0v == 0.0) {
      if (restart(it)) continue;
      return -it;
    }
    alpha = rho/r0v;
    const Real ma = -alpha;
    const auto ds = sums("cln_dot_s", 1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &s0, Real &) {
      // (s = r - alpha v)
      w(m,ss,k,j,i) = w(m,sr,k,j,i) + ma*w(m,sv,k,j,i);
      s0 += w(m,ss,k,j,i)*w(m,ss,k,j,i);
      if (bud) w(m,CLW_PW,k,j,i) = w(m,ss,k,j,i)*w(m,CLW_SE,k,j,i);
    }, gs, gs);
    const Real s2 = ds[0];
    smx = ds[2];
    scm = ds[3];
    if (conv(ss, s2, smx, tol, scm)) {
      axpby(sx, sx, 1.0, sy, alpha);
      if (done(it)) return total(it);
      continue;
    }
    precondition(ss, sz);
    apply(sz, sq);
    const auto d = dots(2, {sq, sq, sq, ss});
    omega = (d[0] > 0.0) ? d[1]/d[0] : 0.0;
    const Real al_ = alpha, om = omega;
    const auto e = sums("cln_dot_x", 2,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &s0,
                  Real &s1) {
      w(m,sx,k,j,i) += al_*w(m,sy,k,j,i) + om*w(m,sz,k,j,i);
      w(m,sr,k,j,i) = w(m,ss,k,j,i) - om*w(m,sq,k,j,i);
      s0 += w(m,sr,k,j,i)*w(m,sr,k,j,i);
      s1 += w(m,sr0,k,j,i)*w(m,sr,k,j,i);
    }, gr, gr);
    rr = e[0];
    rho_new = e[1];
    rmx = e[2];
    rcm = e[3];
    if (conv(sr, rr, rmx, tol, rcm) && done(it)) return total(it);
    if (omega == 0.0 && !restart(it)) return -it;
    // the cycle's second sweeps pay where wide modes are left (clear gas between walls: they
    // leave the mesh after many crossings), and cost a solve of few iterations some time:
    // taken where, at its mean rate so far, a solve has more iterations ahead than behind it
    // (looked at every 8th: every solve has more ahead than behind at its start.  8 sets the
    // cost only: the solve ends on the same residual test.  The sums are over all ranks)
    if (!cln_swp2 && it % 8 == 0 && rr/rr0 > SQR(tol)/rr) {
      cln_swp2 = true;
      restart(it, true);   // (another M: the Krylov space begins anew)
    }
  }
  cln_capr = {std::sqrt(rr), tol};   // (for the cap warning of PassSolve)
  return -cln_maxit;
}

}  // namespace radvet
