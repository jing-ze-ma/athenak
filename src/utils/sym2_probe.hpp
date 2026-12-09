#ifndef UTILS_SYM2_PROBE_HPP_
#define UTILS_SYM2_PROBE_HPP_
// STUDY ONLY (SYM2, not for commit): phi-mirror probe of a cell array u(m,n,k,j,i) (block 0,
// rank 0). env SYM2=N: the first N calls print, per variable n < 5 (n = 3 odd), the largest
// relative mirror difference (k <-> n3-1-k) on shell SYM2I (interior index, default 193)
// and over all shells >= SYM2I0 (default 100).
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include "athena.hpp"
#include "globals.hpp"
inline void Sym2Probe(const char *tag, const DvceArray5D<Real> &u, const int stage,
                      const int ng = 3, const int odd = 3) {
  static int nmax = std::getenv("SYM2") ? std::atoi(std::getenv("SYM2")) : 0;
  static int ncall = 0;
  if (nmax <= 0 || ncall >= nmax || global_variable::my_rank != 0) return;
  ++ncall;
  static int is0 = std::getenv("SYM2I") ? std::atoi(std::getenv("SYM2I")) : 193;
  static int i00 = std::getenv("SYM2I0") ? std::atoi(std::getenv("SYM2I0")) : 100;
  Kokkos::fence();
  auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), u);
  const int nv = h.extent_int(1) < 5 ? h.extent_int(1) : 5;
  const int n3 = h.extent_int(2) - 2*ng, n2 = h.extent_int(3) - 2*ng, n1 = h.extent_int(4) - 2*ng;
  std::printf("SYM2 %-14s st %d:", tag, stage);
  for (int n = 0; n < nv; ++n) {
    const double s = (n == odd) ? -1.0 : 1.0;
    double ms = 0.0, mg = 0.0; int gk = -1, gj = -1, gi = -1, sk = -1, sj = -1;
    for (int i = i00; i < n1; ++i) {
    double sc = 1.0e-300;   // |a - b| relative to the shell's largest |u_n| (and of u_0..)
    for (int k = 0; k < n3; ++k) for (int j = 0; j < n2; ++j) {
      sc = std::fmax(sc, std::fabs(h(0,n,k+ng,j+ng,i+ng)));
    }
    for (int k = 0; k < n3; ++k) for (int j = 0; j < n2; ++j) {
      const double a = h(0,n,k+ng,j+ng,i+ng), b = s*h(0,n,n3-1-k+ng,j+ng,i+ng);
      const double r = std::fabs(a - b)/sc;
      if (r > mg) {mg = r; gk = k; gj = j; gi = i;}
      if (i == is0 && r > ms) {ms = r; sk = k; sj = j;}
    }
    }
    std::printf(" n%d %.2e(k%d j%d) all %.2e(i%d j%d k%d) |", n, ms, sk, sj, mg, gi, gj, gk);
  }
  std::printf("\n");
  std::fflush(stdout);
}
//! the raw values a(m=0, n, k, j, i) of row (j, i) (interior indices), k = 0..n3-1
inline void Sym2Row(const char *tag, const DvceArray5D<Real> &a, const int n, const int j,
                    const int i, const int ng = 3) {
  static int nmax = std::getenv("SYM2") ? std::atoi(std::getenv("SYM2")) : 0;
  static int ncall = 0;
  if (nmax <= 0 || ncall >= nmax || global_variable::my_rank != 0) return;
  ++ncall;
  Kokkos::fence();
  auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), a);
  const int n3 = h.extent_int(2) - 2*ng;
  std::printf("SYM2ROW %-10s n%d j%d i%d:", tag, n, j, i);
  for (int k = 0; k < n3; ++k) std::printf(" %.17e", h(0,n,k+ng,j+ng,i+ng));
  std::printf("\n");
  std::fflush(stdout);
}
inline void Sym2Row4(const char *tag, const DvceArray4D<Real> &a, const int j,
                     const int i, const int ng = 3) {
  static int nmax = std::getenv("SYM2") ? std::atoi(std::getenv("SYM2")) : 0;
  static int ncall = 0;
  if (nmax <= 0 || ncall >= nmax || global_variable::my_rank != 0) return;
  ++ncall;
  Kokkos::fence();
  auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), a);
  const int n3 = 8;
  std::printf("SYM2ROW %-10s n0 j%d i%d:", tag, j, i);
  for (int k = 0; k < n3 + 1; ++k) std::printf(" %.17e", h(0,k+ng,j+ng,i+ng));
  std::printf("\n");
  std::fflush(stdout);
}
#endif  // UTILS_SYM2_PROBE_HPP_
