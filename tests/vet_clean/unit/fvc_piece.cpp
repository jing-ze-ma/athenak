//========================================================================================
// AthenaK astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
// fvc_piece.cpp: host unit test of rays/sc_fvc_piece.hpp (ray_fvc's piece update).
//   - balance A (I_out - I_in) = chi V (S - Ibar) + q V (X^n - Ibar) to round-off for
//     T = (chi + q) L from 0 and 1e-300 to 1e4, steady (q = 0) and time-dependent;
//   - limits: T -> 0: I_out, Ibar -> I_in (first order: Ibar - I_in = (S* - I_in) T/2);
//     T -> oo: I_out -> S*, Ibar -> S* + (I_in - S*)/T;
//   - against a fine forward integration of dI/ds = k (S* - I) (I_out and the mean);
//   - positivity (I_in, S, X^n >= 0: I_out, Ibar >= 0, between I_in and S*);
//   - the boundary helpers' values.
// Header only, no Kokkos:
//   g++ -std=c++17 -O2 -ffp-contract=off -I src -o fvc_piece
//     tests/vet_clean/unit/fvc_piece.cpp; ./fvc_piece
#include <cmath>
#include <cstdio>

#define FVC_PIECE_STANDALONE
#include "rad_vet/closure/rays/sc_fvc_piece.hpp"

using radvet::FvcPiece;
using radvet::FvcPieceResidual;
using radvet::FvcPieceLin;

static int nfail = 0;
static void chk(const bool ok, const char *what, const double a, const double b) {
  if (!ok) {
    ++nfail;
    std::printf("FAIL %s: %.17g vs %.17g\n", what, a, b);
  }
}

int main() {
  const double eps = 2.220446049250313e-16;
  double wres = 0.0, wfine = 0.0, wlim0 = 0.0, wlimi = 0.0;
  int ncase = 0;
  const double ts[] = {0.0, 1e-300, 1e-200, 1e-30, 1e-16, 1e-12, 1e-8, 1e-5, 1e-3, 0.01,
                       0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 40.0, 80.0, 300.0, 1e4};
  const double iins[] = {0.0, 1e-12, 0.3, 1.0, 7.0};
  const double ssv[] = {0.0, 1e-9, 0.5, 1.0, 3.0};
  const double qfr[] = {0.0, 0.1, 0.5, 0.9, 1.0};   // q / (chi + q)
  for (const double t : ts) {
    for (const double iin : iins) {
      for (const double s : ssv) {
        for (const double qf : qfr) {
          const double l = 0.37;
          const double k = t/l, q = qf*k, chi = k - q, xn = 0.8*s + 0.2*iin + 0.05;
          double io, ib;
          FvcPiece(iin, chi, s, q, xn, l, io, ib);
          ++ncase;
          // balance per unit tube area, relative to its gross terms: emission chi S l,
          // absorption chi Ibar l, memory q X^n l, q Ibar l (each ~ T x light at large T;
          // a stored Ibar holds them to its own round-off), at least the light scale
          const double sc = std::fmax(std::fmax(iin, s), std::fmax(xn, 1e-300));
          const double bs = sc + l*(chi*(s + ib) + q*(xn + ib));
          const double r = std::fabs(FvcPieceResidual(iin, io, ib, chi, s, q, xn, l))/bs;
          if (r > wres) wres = r;
          chk(r < 8.0*eps, "balance", r, 8.0*eps);
          const double ss = (t > 0.0) ? (chi*s + q*xn)/k : iin;
          // positivity, bounds between I_in and S*
          const double lo = std::fmin(iin, ss), hi = std::fmax(iin, ss);
          chk(io >= lo*(1.0 - 4*eps) && io <= hi*(1.0 + 4*eps), "I_out bounds", io, hi);
          chk(ib >= lo*(1.0 - 4*eps) && ib <= hi*(1.0 + 4*eps), "Ibar bounds", ib, hi);
          // small T: Ibar = I_in + (S* - I_in) T/2 + O(T^2), I_out = I_in + (S* - I_in) T
          if (t > 0.0 && t <= 1e-5) {
            const double e1 = std::fabs(ib - (iin + (ss - iin)*0.5*t))/sc;
            const double e2 = std::fabs(io - (iin + (ss - iin)*t))/sc;
            const double e = std::fmax(e1, e2)/(t*t + 8.0*eps);
            if (e > wlim0) wlim0 = e;
            chk(e < 1.0, "T->0 limit", e, 1.0);
          }
          if (t == 0.0) {chk(io == iin && ib == iin, "T=0 passes", io, iin);}
          // large T
          if (t >= 40.0) {
            const double e = std::fabs(ib - (ss + (iin - ss)/t))/sc +
                             std::fabs(io - ss)/sc;
            if (e > wlimi) wlimi = e;
            chk(e < 1e-15, "T->oo limit", e, 1e-15);
          }
          // fine forward integration (RK4 on dI/ds = k (S* - I)) for T <= 20
          if (t > 1e-8 && t <= 20.0) {
            const int ns = 20000;
            const double h = l/ns;
            double y = iin, sum = 0.0;   // (RK4 on the pair (I, int I ds))
            auto f = [&](const double v) {return k*(ss - v);};
            for (int n = 0; n < ns; ++n) {
              const double k1 = f(y), k2 = f(y + 0.5*h*k1), k3 = f(y + 0.5*h*k2),
                           k4 = f(y + h*k3);
              const double m1 = y, m2 = y + 0.5*h*k1, m3 = y + 0.5*h*k2, m4 = y + h*k3;
              sum += h*(m1 + 2*m2 + 2*m3 + m4)/6.0;
              y += h*(k1 + 2*k2 + 2*k3 + k4)/6.0;
            }
            const double e = std::fmax(std::fabs(io - y), std::fabs(ib - sum/l))/sc;
            if (e > wfine) wfine = e;
            chk(e < 1e-8, "fine integration", e, 1e-8);
          }
        }
      }
    }
  }
  // linear S (FvcPieceLin), exit-anchored: S(exit) = s_out, dS/dtau = sl
  double lres = 0.0, lfine = 0.0, l0 = 0.0, linf = 0.0, lsl0 = 0.0;
  int nlin = 0;
  const double sls[] = {0.0, 1e-6, 0.05, 0.3, -0.2};
  for (const double t : ts) {
    for (const double iin : iins) {
      for (const double so : ssv) {
        for (const double sl : sls) {
          for (const double qf : qfr) {
            const double l = 0.37, k = t/l, q = qf*k, chi = k - q;
            const double xn = 0.8*so + 0.2*iin + 0.05;
            double io, ib, sb;
            FvcPieceLin(iin, chi, so, sl, q, xn, l, io, ib, sb);
            ++nlin;
            const double sin_ = so - sl*chi*l;   // (S at the entry)
            const double sc = std::fmax(std::fmax(std::fmax(iin, std::fabs(so)),
                                                  std::fabs(sin_)), std::fmax(xn, 1e-300));
            // (gross terms: the exit and entry S, Ibar, the memory; sbar = s_out - sl chi l/2
            // is itself a difference of them)
            const double bs = sc + l*(chi*(std::fabs(so) + std::fabs(sin_) + std::fabs(ib)) +
                                      q*(xn + std::fabs(ib)));
            const double r = std::fabs(FvcPieceResidual(iin, io, ib, chi, sb, q, xn, l))/bs;
            if (r > lres) lres = r;
            chk(r < 8.0*eps, "lin balance", r, 8.0*eps);
            chk(std::fabs(sb - 0.5*(so + sin_)) <= 4*eps*sc, "lin sbar", sb, 0.5*(so + sin_));
            if (t == 0.0) {chk(io == iin && ib == iin, "lin T=0 passes", io, iin);}
            if (sl == 0.0) {   // (FvcPiece's numbers)
              double io0, ib0;
              FvcPiece(iin, chi, so, q, xn, l, io0, ib0);
              const double e = std::fmax(std::fabs(io - io0), std::fabs(ib - ib0))/sc;
              if (e > lsl0) lsl0 = e;
              chk(e < 4*eps, "lin sl=0 = FvcPiece", e, 4*eps);
            }
            if (!(t > 0.0)) continue;
            const double ss0 = (chi*sin_ + q*xn)/k;   // (Sigma at the entry)
            if (t <= 1e-5) {   // first order: I_out = I_in + (Sigma_0 - I_in) T
              const double e = std::fmax(std::fabs(io - (iin + (ss0 - iin)*t)),
                                         std::fabs(ib - (iin + (ss0 - iin)*0.5*t)))/sc/
                               (t*t*(1.0 + std::fabs(sl)) + 8.0*eps);
              if (e > l0) l0 = e;
              // (the T^2 coefficients: I_out (Sigma_0 - I_in)/2 + beta/2 in size, at most
              // 2 (1 + |sl|) of the light scale; Ibar a third of that)
              chk(e < 4.0, "lin T->0 limit", e, 4.0);
            }
            if (t >= 40.0) {   // I_out -> Sigma_out - beta, Ibar -> mean Sigma - beta + u/T
              const double beta = sl*(chi/k)*(chi/k), sgo = (chi*so + q*xn)/k;
              const double u = iin - (sgo - beta*t) + beta;
              const double e = (std::fabs(io - (sgo - beta)) +
                                std::fabs(ib - (sgo - 0.5*beta*t - beta + u/t)))/bs;
              if (e > linf) linf = e;
              chk(e < 1e-14, "lin T->oo limit", e, 1e-14);
            }
            if (t > 1e-8 && t <= 20.0) {   // RK4 on dI/ds = chi (S(s) - I) + q (X^n - I)
              const int ns = 20000;
              const double h = l/ns;
              auto f = [&](const double s, const double v) {
                const double sv = sin_ + sl*chi*s;
                return chi*(sv - v) + q*(xn - v);
              };
              double y = iin, sum = 0.0, s = 0.0;
              for (int n = 0; n < ns; ++n) {
                const double k1 = f(s, y), k2 = f(s + 0.5*h, y + 0.5*h*k1),
                             k3 = f(s + 0.5*h, y + 0.5*h*k2), k4 = f(s + h, y + h*k3);
                const double m1 = y, m2 = y + 0.5*h*k1, m3 = y + 0.5*h*k2, m4 = y + h*k3;
                sum += h*(m1 + 2*m2 + 2*m3 + m4)/6.0;
                y += h*(k1 + 2*k2 + 2*k3 + k4)/6.0;
                s += h;
              }
              const double e = std::fmax(std::fabs(io - y), std::fabs(ib - sum/l))/sc;
              if (e > lfine) lfine = e;
              chk(e < 1e-8, "lin fine integration", e, 1e-8);
            }
          }
        }
      }
    }
  }
  std::printf("fvc_piece lin: %d cases; worst balance %.3g eps, sl=0 vs FvcPiece %.3g, "
              "T->0 %.3g, T->oo %.3g, fine %.3g\n", nlin, lres/eps, lsl0, l0, linf, lfine);
  // boundary helpers
  chk(radvet::FvcInnerEmit(0.25, 0.5) == 0.75, "inner emit", radvet::FvcInnerEmit(0.25, 0.5),
      0.75);
  chk(radvet::FvcTopInflow(false, 3.0) == 0.0, "top vacuum", 0.0, 0.0);
  chk(radvet::FvcTopInflow(true, 3.0) == 3.0, "top bath", 3.0, 3.0);
  chk(radvet::FvcMirror(2.0, 0.5) == 1.0, "mirror", radvet::FvcMirror(2.0, 0.5), 1.0);
  chk(radvet::FvcVacuum<double>() == 0.0, "vacuum", 0.0, 0.0);
  {   // diffusion: S linear in tau along r, chi 4 in [1, 1.1], 8 in [1.1, 1.3] (the face
      // S in optical depth): S = 1 + 0.5 tau_r from the inner face, tau_r = chi (r - 1)
    const double chia = 4.0, chib = 8.0, mu = 0.6;
    const double ta = chia*0.1, tb = chib*0.2;
    const double sa = 1.0 + 0.5*(0.5*ta), sb = 1.0 + 0.5*(ta + 0.5*tb);
    const double v = radvet::FvcInnerDiffusion(sa, sb, ta, tb, 1.0, 1.0, mu);
    const double ex = 1.0 - mu*0.5;
    chk(std::fabs(v - ex) < 1e-14, "inner diffusion", v, ex);
    // the lab frame: S gs, dS/dtau gs/Gamma
    const double g = 1.25, gs = 1.0/(g*g*g*g);
    const double vg = radvet::FvcInnerDiffusion(sa, sb, ta, tb, gs, 1.0/g, mu);
    const double exg = gs*(1.0 - mu*0.5/g);
    chk(std::fabs(vg - exg) < 1e-14, "inner diffusion lab", vg, exg);
    // a thin gas: |mu dS/dtau| capped at S_f, >= 0
    const double vt = radvet::FvcInnerDiffusion(1.0, 3.0, 1e-10, 1e-10, 1.0, 1.0, mu);
    chk(vt == 0.0, "inner diffusion cap", vt, 0.0);
  }
  {   // FvcPieceLinMem: = FvcPieceLin with xn, xsl to round-off of the gross terms over
      // every T of ts (T = 1e-300: finite, no l^2/T^2 overflow); the memory parts >= 0
    double wm = 0.0;
    const double chis[] = {0.0, 0.3, 1.0, 50.0}, qs[] = {0.0, 0.7, 3.0};
    for (const double t : ts) {
      for (const double chi : chis) {
        for (const double q : qs) {
          const double k = chi + q;
          if (k == 0.0) {continue;}
          const double l = t/k, iin = 0.8, so = 0.6, sl = 0.2, xn = 0.5, xsl = -0.1;
          double io, ib, sb, a, b, c, d, e, f, s2;
          radvet::FvcPieceLin(iin, chi, so, sl, q, xn, l, io, ib, sb, xsl);
          radvet::FvcPieceLinMem(iin, chi, so, sl, q, l, a, b, c, d, e, f, s2);
          const double io2 = a + xn*c + xsl*e, ib2 = b + xn*d + xsl*f;
          const bool fin = std::isfinite(io2) && std::isfinite(ib2);
          const double r = std::fmax(std::fabs(io - io2), std::fabs(ib - ib2))/
                           (iin + so + std::fabs(sl) + xn + std::fabs(xsl) + std::fabs(io) + std::fabs(ib));
          wm = std::fmax(wm, r);
          chk(fin && r < 64*eps && c >= 0.0 && d >= 0.0 && s2 == sb, "piece lin mem", io,
              io2);
          ++ncase;
        }
      }
    }
    std::printf("fvc_piece: FvcPieceLinMem worst %.3g eps\n", wm/eps);
  }
  std::printf("fvc_piece: %d cases; worst balance %.3g eps, T->0 %.3g (/T^2), T->oo %.3g, "
              "fine %.3g; %s\n", ncase, wres/eps, wlim0, wlimi, wfine,
              nfail ? "FAIL" : "PASS");
  return nfail ? 1 : 0;
}
