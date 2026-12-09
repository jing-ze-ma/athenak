#ifndef RAD_VET_CLOSURE_RAYS_FVSYM_PROBE_HPP_
#define RAD_VET_CLOSURE_RAYS_FVSYM_PROBE_HPP_
// STUDY ONLY (FVSYM, not for commit): phi-mirror pair probe of the sp FV rays. env FVSYM=N:
// report the first N builds' sweeps. g(q, d, k, j, i) (block 0, swept shells), dm the
// mirror direction of d, kind[q] 0 value, 1 code (compared for equality)
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"

namespace radvet {

inline int FvSymN() {
  static int n = std::getenv("FVSYM") ? std::atoi(std::getenv("FVSYM")) : 0;
  return n;
}

inline void FvSymReport(const char *tag, const int build, const int sw,
                        const DvceArray5D<Real> &g, const std::vector<std::string> &nm,
                        const std::vector<int> &kind, const std::vector<int> &dm,
                        const int i0, std::vector<int> pq = {}) {
  if (global_variable::my_rank != 0) return;
  auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), g);
  const int nq = h.extent_int(0), n = h.extent_int(1), n3 = h.extent_int(2);
  const int n2 = h.extent_int(3), n1 = h.extent_int(4);
  std::printf("FVSYM %s build %d sweep %d (shells >= %d)\n", tag, build, sw, i0);
  if (pq.empty()) for (int q = 0; q < nq; ++q) pq.push_back(q);
  for (int q = 0; q < nq; ++q) {
    double mx = 0.0, sd = 0.0, sa = 0.0, tr = 0.0;
    long nbad = 0, ntot = 0;
    int am[4] = {-1, -1, -1, -1};
    for (int d = 0; d < n; ++d) for (int k = 0; k < n3; ++k) for (int j = 0; j < n2; ++j)
    for (int i = i0; i < n1; ++i) {
      const double a = h(q,d,k,j,i), b = h(pq[q],dm[d],n3 - 1 - k,j,i);
      ++ntot;
      if (kind[q] == 1) {
        if (a != b) {++nbad; if (am[0] < 0) {am[0] = d; am[1] = k; am[2] = j; am[3] = i;}}
        continue;
      }
      const double r = std::fabs(a - b)/(std::fabs(a) + std::fabs(b) + 1.0e-300);
      const double c = h(q,d,0,j,i);
      tr = std::fmax(tr, std::fabs(a - c)/(std::fabs(a) + std::fabs(c) + 1.0e-300));
      if (a != b) ++nbad;
      sd += std::fabs(a - b);
      sa += std::fabs(a);
      if (r > mx) {mx = r; am[0] = d; am[1] = k; am[2] = j; am[3] = i;}
    }
    std::printf("FVSYM   %-8s maxrel %.3e  L1rel %.3e  unequal %ld/%ld  at d %d k %d j %d "
                "i %d  trans %.3e\n", nm[q].c_str(), mx, sd/(sa + 1.0e-300), nbad, ntot, am[0],
                am[1], am[2], am[3], tr);
  }
  std::fflush(stdout);
}

}  // namespace radvet
#endif  // RAD_VET_CLOSURE_RAYS_FVSYM_PROBE_HPP_
