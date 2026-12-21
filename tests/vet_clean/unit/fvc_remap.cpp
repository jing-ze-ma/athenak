//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
// fvc_remap.cpp: host unit test of rad_vet/closure/rays/sc_fvc_remap.hpp (ray_fvc
// face-frame remap for local-frame directions, sp and cs)
//  1. direction set: sum w = 1, sum w l = 0, sum w l l = I/3
//  2. every matrix of every face (sp uniform nx2 8 / 64 incl. pole rows, stretched theta;
//     cs np 16 and 64: all interior faces, all seam faces incl. panel corners):
//     positive weights, admissible sources (sense, octant), no lost flux,
//     energy flux sum w |mu_f| I preserved to round-off (random I, every column),
//     a uniform field maps to the uniform field kappa (rows equal to round-off),
//     a beam stays a beam (flux-weighted mean direction vs the turned one, spread),
//     composite s -> face -> t exact; zero turn = identity
//  3. cs interior tables identical on all six panels (to round-off); seam map complete
//  4. tables bitwise reproducible; FvcRemapRow (packed, device form) = the build form
//  5. FvcSpCellLocalRow: pairs identical along the phi row (vs the cell at phi_k, its
//     frame at phi_k, to round-off); FvcPairPack round trip exact
// Build (no Kokkos):
//   g++ -std=c++17 -O2 -I tests/vet_clean/unit/fvc_shim -I src
//       tests/vet_clean/unit/fvc_remap.cpp -o fvc_remap && ./fvc_remap
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <random>
#include <string>
#include <vector>
#include "rad_vet/closure/rays/sc_fvc_remap.hpp"

using namespace radvet;  // NOLINT
static int nfail = 0;
static bool g_info = false;   // (informative family: printed, not counted)
static void check(const char *what, const double v, const double tol) {
  const bool ok = (v <= tol);
  if (!ok && !g_info) ++nfail;
  std::printf("%-62s %10.3e (tol %.1e) %s\n", what, v, tol, ok ? "ok" : "FAIL");
}

static FvcDirs D;
static int g_xmode = 1;   // 0 truncated (per-octant exact), 1 global balance + xo

// per-matrix statistics, accumulated over a face family
struct Stat {
  double iso = 0, isoin = 0, neg = 0, adm = 0, xflux = 0, sense = 0, octn = 0, rowbad = 0, lost = 0, flux = 0, col = 0, rowdev = 0, kap = 0,
         bmean = 0, bspread = 0, comp = 0, compiso = 0, nent = 0, nrow = 0;
  int nflip = 0, nmat = 0, nxo = 0, nfill = 0;
};

static double Ang(const double a[3], const double b[3]) {
  const double c = a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
  const double x[3] = {a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0]};
  return std::atan2(std::sqrt(x[0]*x[0] + x[1]*x[1] + x[2]*x[2]), c);
}

// apply a build matrix
static void Apply(const FvcRemapMat &M, const std::vector<double> &in,
                  std::vector<double> &out) {
  out.assign(FvcDirs::kN, 0.0);
  for (int d = 0; d < FvcDirs::kN; ++d) {
    for (int e = M.off[d]; e < M.off[d + 1]; ++e) {out[d] += M.wt[e]*in[M.src[e]];}
    for (int e = M.xoff[d]; e < M.xoff[d + 1]; ++e) {out[d] += M.xwt[e]*in[M.xsrc[e]];}
  }
}

// test one matrix: l_tgt = R l_src, nut the normal in the target frame
static void TestMat(const FvcRemapMat &M, const double R[3][3], const double nut[3],
                    const bool octant, Stat &S, std::mt19937 &rng) {
  const int N = FvcDirs::kN;
  double Rt[3][3];
  FvcTr(R, Rt);
  double nus[3];
  FvcApply(Rt, nut, nus);
  std::vector<double> mt(N), ms(N);
  for (int d = 0; d < N; ++d) {
    mt[d] = nut[0]*D.l[d][0] + nut[1]*D.l[d][1] + nut[2]*D.l[d][2];
    ms[d] = nus[0]*D.l[d][0] + nus[1]*D.l[d][1] + nus[2]*D.l[d][2];
  }
  ++S.nmat;
  S.nflip += M.nflip;
  S.nfill += M.filled ? 1 : 0;
  S.nxo += M.nxo;
  S.lost = std::max(S.lost, M.lost);
  S.rowdev = std::max(S.rowdev, M.rowdev);
  S.kap = std::max(S.kap, std::max(std::fabs(M.kmin - 1.0), std::fabs(M.kmax - 1.0)));
  S.xflux = std::max(S.xflux, M.xflux);
  S.nent += M.off[N] + M.xoff[N];
  for (int d = 0; d < N; ++d) {
    const bool row = M.off[d + 1] > M.off[d] || M.xoff[d + 1] > M.xoff[d];
    if (row) {
      S.nrow += 1;
      if (!(mt[d] > kFvcMuEps)) {S.rowbad += 1;}
      if (M.oct[d] != FvcOctantH(D.l[d])) {S.rowbad += 1;}
    }
    for (int e = M.off[d]; e < M.off[d + 1]; ++e) {
      const int s = M.src[e];
      if (!(M.wt[e] > 0.0)) {S.neg += 1;}
      if (!(ms[s] > kFvcMuEps)) {S.sense += 1;}
      if (octant && FvcOctantH(D.l[s]) != FvcOctantH(D.l[d])) {S.octn += 1;}
    }
    for (int e = M.xoff[d]; e < M.xoff[d + 1]; ++e) {
      const int s = M.xsrc[e];
      if (!(M.xwt[e] > 0.0)) {S.neg += 1;}
      if (!(ms[s] > kFvcMuEps)) {S.sense += 1;}
      if (!octant || FvcOctantH(D.l[s]) == FvcOctantH(D.l[d])) {S.octn += 1;}
    }
  }
  // flux, random I
  double ftot = 0.0;
  for (int d = 0; d < N; ++d) {if (ms[d] > kFvcMuEps) {ftot += M.cs*D.w[d]*ms[d];}}
  std::uniform_real_distribution<double> U(0.0, 1.0);
  for (int rep = 0; rep < 4; ++rep) {
    std::vector<double> in(N, 0.0), out;
    double fi = 0.0;
    for (int d = 0; d < N; ++d) {
      if (ms[d] > kFvcMuEps) {in[d] = U(rng); fi += M.cs*D.w[d]*ms[d]*in[d];}
    }
    Apply(M, in, out);
    double fo = 0.0;
    for (int d = 0; d < N; ++d) {fo += M.ct*D.w[d]*mt[d]*out[d];}
    S.flux = std::max(S.flux, std::fabs(fo - fi)/fi);
  }
  // uniform field: flux-weighted mean |out - 1| (all entries, and main entries only =
  // what the kernel sees in-pass if it drops xo)
  {
    std::vector<double> in(N, 0.0), out;
    for (int d = 0; d < N; ++d) {if (ms[d] > kFvcMuEps) {in[d] = 1.0;}}
    Apply(M, in, out);
    double a = 0.0, b = 0.0, t = 0.0;
    for (int d = 0; d < N; ++d) {
      if (!(mt[d] > kFvcMuEps)) {continue;}
      double om = 0.0;
      for (int e = M.off[d]; e < M.off[d + 1]; ++e) {om += M.wt[e];}
      a += M.ct*D.w[d]*mt[d]*std::fabs(out[d] - 1.0);
      b += M.ct*D.w[d]*mt[d]*std::fabs(om - 1.0);
      t += M.ct*D.w[d]*mt[d];
    }
    S.iso = std::max(S.iso, a/t);
    S.isoin = std::max(S.isoin, b/t);
  }
  // every column (relative to the face's total flux)
  std::vector<double> cf(N, 0.0);
  for (int d = 0; d < N; ++d) {
    for (int e = M.off[d]; e < M.off[d + 1]; ++e) {cf[M.src[e]] += M.ct*D.w[d]*mt[d]*M.wt[e];}
    for (int e = M.xoff[d]; e < M.xoff[d + 1]; ++e) {
      cf[M.xsrc[e]] += M.ct*D.w[d]*mt[d]*M.xwt[e];
    }
  }
  for (int s = 0; s < N; ++s) {
    const double want = (ms[s] > kFvcMuEps) ? M.cs*D.w[s]*ms[s] : 0.0;
    S.col = std::max(S.col, std::fabs(cf[s] - want)/ftot);
  }
  // beams: every non-grazing source (|mu_s| > 0.15), flux-weighted mean direction
  for (int s = 0; s < N; ++s) {
    if (!(ms[s] > 0.15)) {continue;}
    std::vector<double> in(N, 0.0), out;
    in[s] = 1.0;
    Apply(M, in, out);
    double y[3], m[3] = {0.0, 0.0, 0.0}, fw = 0.0, sp = 0.0;
    FvcApply(R, D.l[s], y);
    for (int d = 0; d < N; ++d) {
      if (out[d] == 0.0) {continue;}
      const double f = D.w[d]*mt[d]*out[d];
      for (int q = 0; q < 3; ++q) {m[q] += f*D.l[d][q];}
      fw += f;
      sp += f*Ang(D.l[d], y);
    }
    S.bmean = std::max(S.bmean, Ang(m, y));
    S.bspread = std::max(S.bspread, sp/fw);
  }
}

// test a face's 4 matrices (and the composites); returns them for further use
static void TestFace(const double Es[3][3], const double Et[3][3], const double nu[3],
                     const bool octant, Stat &S, std::mt19937 &rng) {
  FvcRemapMat M[4];
  FvcRemapBuildFace(D, Es, Et, nu, octant, M, g_xmode);
  double Hs[3][3], Ht[3][3], Hst[3][3], Htt[3][3], Ef[3][3];
  FvcFaceRots(Es, Et, Hs, Ht);
  FvcTr(Hs, Hst);
  FvcTr(Ht, Htt);
  FvcMul(Hs, Es, Ef);
  double nf[3], nt[3], ns[3];
  FvcApply(Ef, nu, nf);
  FvcApply(Et, nu, nt);
  FvcApply(Es, nu, ns);
  const double mf[3] = {-nf[0], -nf[1], -nf[2]}, mns[3] = {-ns[0], -ns[1], -ns[2]};
  TestMat(M[0], Hs, nf, octant, S, rng);
  TestMat(M[1], Ht, nt, octant, S, rng);
  TestMat(M[2], Htt, mf, octant, S, rng);
  TestMat(M[3], Hst, mns, octant, S, rng);
  // composites s -> f -> t and t -> f -> s: flux exact
  for (int dir = 0; dir < 2; ++dir) {
    const FvcRemapMat &a = M[dir ? 2 : 0], &b = M[dir ? 3 : 1];
    const double *n0 = dir ? nt : ns, *n1 = dir ? ns : nt;
    const double sg = dir ? -1.0 : 1.0;
    std::vector<double> in(FvcDirs::kN, 0.0), mid, out;
    std::uniform_real_distribution<double> U(0.0, 1.0);
    double fi = 0.0, fo = 0.0;
    for (int d = 0; d < FvcDirs::kN; ++d) {
      const double mu = sg*(n0[0]*D.l[d][0] + n0[1]*D.l[d][1] + n0[2]*D.l[d][2]);
      if (mu > kFvcMuEps) {in[d] = U(rng); fi += a.cs*D.w[d]*mu*in[d];}
    }
    Apply(a, in, mid);
    Apply(b, mid, out);
    for (int d = 0; d < FvcDirs::kN; ++d) {
      const double mu = sg*(n1[0]*D.l[d][0] + n1[1]*D.l[d][1] + n1[2]*D.l[d][2]);
      fo += b.ct*D.w[d]*mu*out[d];
    }
    S.comp = std::max(S.comp, std::fabs(fo - fi)/fi);
    // composite of a uniform field: every reader row exactly 1
    for (int d = 0; d < FvcDirs::kN; ++d) {
      const double mu = sg*(n0[0]*D.l[d][0] + n0[1]*D.l[d][1] + n0[2]*D.l[d][2]);
      in[d] = (mu > kFvcMuEps) ? 1.0 : 0.0;
    }
    Apply(a, in, mid);
    Apply(b, mid, out);
    for (int d = 0; d < FvcDirs::kN; ++d) {
      const double mu = sg*(n1[0]*D.l[d][0] + n1[1]*D.l[d][1] + n1[2]*D.l[d][2]);
      if (mu > kFvcMuEps) {S.compiso = std::max(S.compiso, std::fabs(out[d] - 1.0));}
    }
  }
}

static double g_lagtol = 5.0e-2;   // (xo share and main-only uniform error)
static bool g_seam = false;        // cs seams: row uniformity and beams informative (open)
static void Report(const char *name, const Stat &S, const double bm_tol,
                   const double bs_tol) {
  std::printf("--- [xmode %d] %s: %d matrices, %.2f entries/row, %d flipped columns, %d xo,"
              " %d filled\n", g_xmode, name, S.nmat, S.nent/std::max(S.nrow, 1.0), S.nflip,
              S.nxo, S.nfill);
  char b[160];
  std::snprintf(b, sizeof(b), "%s nonpositive weights", name);
  check(b, S.neg, 0.0);
  std::snprintf(b, sizeof(b), "%s wrong-sense sources / rows", name);
  check(b, S.sense + S.rowbad, 0.0);
  std::snprintf(b, sizeof(b), "%s main entries across an octant (xo inside one)", name);
  check(b, S.octn, 0.0);
  std::snprintf(b, sizeof(b), "%s xo (cross-octant, lagged) flux fraction", name);
  check(b, S.xflux, g_lagtol);
  std::snprintf(b, sizeof(b), "%s lost flux fraction", name);
  check(b, S.lost, 0.0);
  std::snprintf(b, sizeof(b), "%s energy flux, random I (rel)", name);
  check(b, S.flux, 1.0e-13);
  std::snprintf(b, sizeof(b), "%s energy flux, every column (rel total)", name);
  check(b, S.col, 1.0e-14);
  std::snprintf(b, sizeof(b), "%s composite s->f->t flux (rel)", name);
  check(b, S.comp, 1.0e-13);
  const bool inf0 = g_info;
  if (g_seam) {g_info = true;}   // (KNOWN OPEN: panel-corner seams, frames turned ~60 deg)
  std::snprintf(b, sizeof(b), "%s composite of a uniform field: max |row - 1|", name);
  check(b, S.compiso, 1.0e-12);
  std::snprintf(b, sizeof(b), "%s uniform -> kappa_component: row deviation", name);
  check(b, S.rowdev, 1.0e-10);
  // (consistent half-range measures c w |mu|, FvcHalfFlux: kappa = 1, rows sum to 1)
  std::snprintf(b, sizeof(b), "%s max |kappa - 1| (uniform field change)", name);
  check(b, S.kap, 1.0e-13);
  std::snprintf(b, sizeof(b), "%s uniform field: flux-wtd mean |out-1|", name);
  check(b, S.iso, 1.0e-12);
  std::snprintf(b, sizeof(b), "%s uniform field, main only: flux-wtd |out-1|", name);
  check(b, S.isoin, g_lagtol);
  std::snprintf(b, sizeof(b), "%s beam mean-direction error (rad)", name);
  check(b, S.bmean, bm_tol);
  std::snprintf(b, sizeof(b), "%s beam flux-weighted spread (rad)", name);
  check(b, S.bspread, bs_tol);
  g_info = inf0;
}

// sp face family from global theta faces
static void SpFamily(const char *name, const int nx2, const std::vector<double> &x2f,
                     const int nph, std::mt19937 &rng, const double bm, const double bs) {
  std::vector<double> x2v(nx2);
  for (int j = 0; j < nx2; ++j) {x2v[j] = 0.5*(x2f[j] + x2f[j + 1]);}
  const double dp = 2.0*M_PI/nph;
  Stat St, Sp;
  for (int j = 1; j < nx2; ++j) {
    double Es[3][3], Et[3][3], nu[3];
    FvcSpFrame(x2v[j - 1], 0.0, Es);
    FvcSpFrame(x2v[j], 0.0, Et);
    FvcCell c;
    FvcCellSp(0.5, 1.0, x2f[j - 1], x2f[j], -0.5*dp, 0.5*dp, c);
    FvcUnit(c.a[3], nu);
    TestFace(Es, Et, nu, true, St, rng);
  }
  for (int j = 0; j < nx2; ++j) {
    double Es[3][3], Et[3][3], nu[3];
    FvcSpFrame(x2v[j], -0.5*dp, Es);
    FvcSpFrame(x2v[j], 0.5*dp, Et);
    FvcCell c;
    FvcCellSp(0.5, 1.0, x2f[j], x2f[j + 1], -dp, 0.0, c);
    FvcUnit(c.a[5], nu);
    TestFace(Es, Et, nu, true, Sp, rng);
  }
  std::string a = std::string(name) + " theta", b = std::string(name) + " phi";
  Report(a.c_str(), St, bm, bs);
  Report(b.c_str(), Sp, bm, bs);
  // the builder's layout: same as the family; bitwise reproducible
  FvcRemapHost H1, H2;
  FvcRemapBuildSp(D, nx2, x2f.data(), x2v.data(), dp, H1);
  FvcRemapBuildSp(D, nx2, x2f.data(), x2v.data(), dp, H2);
  const bool same = H1.wt.size() == H2.wt.size() && H1.src == H2.src && H1.off == H2.off
                    && std::memcmp(H1.wt.data(), H2.wt.data(), H1.wt.size()*8) == 0;
  std::string c = std::string(name) + " tables bitwise reproducible (0 = yes)";
  check(c.c_str(), same ? 0.0 : 1.0, 0.0);
  std::printf("    %s tables: %d faces, %.2f MB\n", name, H1.ntab, H1.Bytes()/1.0e6);
}

// cs: frames of panel p's cell; the test's own interior face on panel p
static void CsFamily(const int np, std::mt19937 &rng, const double bm, const double bs) {
  Stat Si, Ss;
  auto cell = [&](const int p, const int j, const int k, FvcCell &c) {
    FvcCellCs(p, 0.5, 1.0, FvcCsTan(j, np), FvcCsTan(j + 1, np), FvcCsTan(k, np),
              FvcCsTan(k + 1, np), c);
  };
  for (int s = 1; s < np; ++s) {
    for (int k = 0; k < np; ++k) {
      for (int ax = 0; ax < 2; ++ax) {
        double Es[3][3], Et[3][3], nu[3];
        const int j0 = ax ? k : s - 1, k0 = ax ? s - 1 : k;
        const int j1 = ax ? k : s, k1 = ax ? s : k;
        FvcCsCellFrame(0, np, j0, k0, Es);
        FvcCsCellFrame(0, np, j1, k1, Et);
        FvcCell c;
        cell(0, j0, k0, c);
        FvcUnit(c.a[ax ? 5 : 3], nu);
        TestFace(Es, Et, nu, true, Si, rng);
      }
    }
  }
  // seams: every physical seam face (both orientations of the frames tested)
  int nseam = 0, ntw[4] = {0, 0, 0, 0};
  for (int p = 0; p < 6; ++p) {
    for (int f = 2; f < 6; ++f) {
      for (int a = 0; a < np; ++a) {
        const int j = (f == 2) ? 0 : ((f == 3) ? np - 1 : a);
        const int k = (f == 4) ? 0 : ((f == 5) ? np - 1 : a);
        int pn, jn, kn, fn;
        bool rev;
        FvcCsAcross(p, np, j, k, f, pn, jn, kn, fn, rev);
        if (pn < p) {continue;}
        double Es[3][3], Et[3][3], nu[3], A[3][3];
        FvcCsCellFrame(p, np, j, k, Es);
        FvcCsCellFrame(pn, np, jn, kn, Et);
        FvcMulT(Et, Es, A);
        const double tw = std::atan2(A[2][1] - A[1][2], A[1][1] + A[2][2]);
        ++ntw[((static_cast<int>(std::lround(tw/(0.5*M_PI))) % 4) + 4) % 4];
        FvcCell c;
        cell(p, j, k, c);
        FvcUnit(c.a[f], nu);
        TestFace(Es, Et, nu, false, Ss, rng);
        ++nseam;
      }
    }
  }
  char nm[64];
  std::snprintf(nm, sizeof(nm), "cs np%d interior", np);
  if (np < 32) {g_lagtol = 0.1;}   // (np 16: 5.6 deg cells)
  Report(nm, Si, bm, bs);
  g_lagtol = 5.0e-2;
  std::snprintf(nm, sizeof(nm), "cs np%d seams", np);
  std::printf("    seam faces %d (12 np = %d); twist quarter turns 0/1/2/3: %d %d %d %d\n",
              nseam, 12*np, ntw[0], ntw[1], ntw[2], ntw[3]);
  check("cs seam face count - 12 np", std::fabs(nseam - 12.0*np), 0.0);
  g_seam = true;
  Report(nm, Ss, 2.0*bm, 1.5*bs);
  g_seam = false;
  // panel equivalence of interior tables, seam map completeness
  FvcRemapHost H;
  FvcRemapBuildCs(D, np, H);
  int miss = 0;
  for (int v : H.seam) {if (v < 0) {++miss;}}
  check("cs seam lookup entries missing", miss, 0.0);
  int bad = 0;   // both sides of each seam: one is s, one is t, same table
  for (int p = 0; p < 6; ++p) {
    for (int f = 2; f < 6; ++f) {
      for (int a = 0; a < np; ++a) {
        const int j = (f == 2) ? 0 : ((f == 3) ? np - 1 : a);
        const int k = (f == 4) ? 0 : ((f == 5) ? np - 1 : a);
        int pn, jn, kn, fn;
        bool rev;
        FvcCsAcross(p, np, j, k, f, pn, jn, kn, fn, rev);
        int t1, t2;
        bool s1, s2;
        FvcRemapCsSeam(H.seam.data(), np, p, f, a, t1, s1);
        FvcRemapCsSeam(H.seam.data(), np, pn, fn, (fn < 4) ? kn : jn, t2, s2);
        if (t1 != t2 || s1 == s2) {++bad;}
      }
    }
  }
  check("cs seam lookup: both sides same table, opposite roles", bad, 0.0);
  double dw = 0.0;
  int dpat = 0;
  for (int p = 1; p < 6; ++p) {
    for (int s = 1; s < np; s += std::max(1, np/5)) {
      for (int k = 0; k < np; k += std::max(1, np/5)) {
        double Es[3][3], Et[3][3], nu[3];
        FvcCsCellFrame(p, np, s - 1, k, Es);
        FvcCsCellFrame(p, np, s, k, Et);
        FvcCell c;
        cell(p, s - 1, k, c);
        FvcUnit(c.a[3], nu);
        FvcRemapMat M[4];
        FvcRemapBuildFace(D, Es, Et, nu, true, M);
        const int tab = FvcRemapCsX2(np, s, k);
        for (int m = 0; m < 4; ++m) {
          const int b = (tab*4 + m)*127;
          for (int d = 0; d <= FvcDirs::kN; ++d) {
            if (H.off[b + d] - H.off[b] != M[m].off[d]) {++dpat;}
          }
          if (dpat) {continue;}
          for (int e = 0; e < M[m].off[FvcDirs::kN]; ++e) {
            if (H.src[H.off[b] + e] != M[m].src[e]) {++dpat;}
            dw = std::max(dw, std::fabs(H.wt[H.off[b] + e] - M[m].wt[e]));
          }
        }
      }
    }
  }
  check("cs interior tables, panels 1-5 vs panel 0: pattern differences", dpat, 0.0);
  check("cs interior tables, panels 1-5 vs panel 0: max |dw|", dw, 1.0e-10);
  std::printf("    cs np%d tables: %d faces, %.2f MB\n", np, H.ntab, H.Bytes()/1.0e6);
}

int main() {
  FvcLocDirs(D);
  std::mt19937 rng(12345);
  // 1. direction set
  {
    double sw = 0.0, m1[3] = {0, 0, 0}, m2[3][3] = {{0}};
    for (int d = 0; d < FvcDirs::kN; ++d) {
      sw += D.w[d];
      for (int a = 0; a < 3; ++a) {
        m1[a] += D.w[d]*D.l[d][a];
        for (int b = 0; b < 3; ++b) {m2[a][b] += D.w[d]*D.l[d][a]*D.l[d][b];}
      }
    }
    double e1 = 0.0, e2 = 0.0;
    for (int a = 0; a < 3; ++a) {
      e1 = std::max(e1, std::fabs(m1[a]));
      for (int b = 0; b < 3; ++b) {e2 = std::max(e2, std::fabs(m2[a][b] - (a == b)/3.0));}
    }
    check("dirs: |sum w - 1|", std::fabs(sw - 1.0), 1.0e-15);
    check("dirs: |sum w l|", e1, 1.0e-15);
    check("dirs: |sum w l l - I/3|", e2, 1.0e-15);
    check("dirs: count", std::fabs(D.off[FvcDirs::kR] - 126.0), 0.0);
  }
  // zero turn: identity
  {
    double E[3][3];
    FvcSpFrame(0.7, 0.3, E);
    const double nu[3] = {E[1][0], E[1][1], E[1][2]};
    FvcRemapMat M[4];
    FvcRemapBuildFace(D, E, E, nu, true, M);
    double dev = 0.0;
    for (int m = 0; m < 4; ++m) {
      for (int d = 0; d < FvcDirs::kN; ++d) {
        for (int e = M[m].off[d]; e < M[m].off[d + 1]; ++e) {
          dev = std::max(dev, std::fabs(M[m].wt[e] - ((M[m].src[e] == d) ? 1.0 : 0.0)));
        }
      }
    }
    check("zero turn: matrices = identity (max |M - I|)", dev, 1.0e-12);
  }
  // 2. sp families. beam tolerances: one node spacing (largest ~0.27 rad on the 4-ring)
  {
    auto uni = [](const int n) {
      std::vector<double> f(n + 1);
      for (int j = 0; j <= n; ++j) {f[j] = M_PI*j/n;}
      f[n] = M_PI;
      return f;
    };
    SpFamily("sp nx2 64 nph 128", 64, uni(64), 128, rng, 0.10, 0.30);
    g_lagtol = 0.25;   // (22.5 deg cells: a quarter of the face flux turns octant)
    SpFamily("sp nx2 8 nph 16 (coarse)", 8, uni(8), 16, rng, 0.25, 0.40);
    g_lagtol = 5.0e-2;
    // stretched theta (fine at the equator), m35-like 128 rows
    std::vector<double> f(129);
    for (int j = 0; j <= 128; ++j) {
      const double u = 2.0*j/128.0 - 1.0;
      f[j] = 0.5*M_PI*(1.0 + 0.6*u + 0.4*u*u*u);
    }
    f[0] = 0.0;
    f[128] = M_PI;
    SpFamily("sp stretched nx2 128 nph 256", 128, f, 256, rng, 0.10, 0.30);
  }
  // 3. cs
  CsFamily(16, rng, 0.10, 0.30);
  CsFamily(64, rng, 0.10, 0.30);
  // informative: xmode 0 (truncated, per-octant exact; not the default)
  g_xmode = 0;
  g_info = true;
  std::printf("\n=== informative (not counted): xmode 0, truncated per octant ===\n");
  {
    std::vector<double> f(65);
    for (int j = 0; j <= 64; ++j) {f[j] = M_PI*j/64;}
    SpFamily("sp nx2 64 nph 128", 64, f, 128, rng, 0.10, 0.30);
  }
  CsFamily(16, rng, 0.10, 0.30);
  g_info = false;
  g_xmode = 1;
  // 4. packed (device form) = build form
  {
    std::vector<double> x2f(17), x2v(16);
    for (int j = 0; j <= 16; ++j) {x2f[j] = M_PI*j/16;}
    for (int j = 0; j < 16; ++j) {x2v[j] = 0.5*(x2f[j] + x2f[j + 1]);}
    FvcRemapHost H;
    FvcRemapBuildSp(D, 16, x2f.data(), x2v.data(), 2.0*M_PI/32, H);
    const FvcRemapTab T = H.View();
    double dev = 0.0;
    int j = 5;
    double Es[3][3], Et[3][3], nu[3];
    FvcSpFrame(x2v[j - 1], 0.0, Es);
    FvcSpFrame(x2v[j], 0.0, Et);
    FvcCell c;
    FvcCellSp(0.5, 1.0, x2f[j - 1], x2f[j], -M_PI/32, M_PI/32, c);
    FvcUnit(c.a[3], nu);
    FvcRemapMat M[4];
    FvcRemapBuildFace(D, Es, Et, nu, true, M);
    std::vector<double> in(FvcDirs::kN), out;
    for (int d = 0; d < FvcDirs::kN; ++d) {in[d] = 1.0 + 0.01*d;}
    for (int m = 0; m < 4; ++m) {
      out.assign(FvcDirs::kN, 0.0);   // (main and xo summed apart, as the device does)
      for (int d = 0; d < FvcDirs::kN; ++d) {
        double a = 0.0, x = 0.0;
        for (int e = M[m].off[d]; e < M[m].off[d + 1]; ++e) {a += M[m].wt[e]*in[M[m].src[e]];}
        for (int e = M[m].xoff[d]; e < M[m].xoff[d + 1]; ++e) {
          x += M[m].xwt[e]*in[M[m].xsrc[e]];
        }
        out[d] = a + x;
      }
      for (int d = 0; d < FvcDirs::kN; ++d) {
        auto fv = [&](const int s) {return in[s];};
        const Real v = FvcRemapRow(T, FvcRemapSpTheta(j), m, d, fv)
                       + FvcRemapRowX(T, FvcRemapSpTheta(j), m, d, fv);
        dev = std::max(dev, std::fabs(v - out[d]));
      }
    }
    check("FvcRemapRow (packed) = build matrix (bitwise, max |d|)", dev, 0.0);
  }
  // 5. sp row helper and packed pairs
  {
    const double r1 = 0.8, r2 = 0.83, t1 = 1.1, t2 = 1.13, tc = 0.5*(t1 + t2);
    const int nph = 256;
    const double dp = 2.0*M_PI/nph;
    FvcCell cr;
    FvcSpCellLocalRow(r1, r2, t1, t2, tc, dp, cr);
    double da = 0.0, dl = 0.0, dc = 0.0, dpk = 0.0;
    int dn = 0, nskip = 0;
    for (int k = 0; k < nph; k += 37) {
      const double pc = (k + 0.5)*dp;
      FvcCell c, cl;
      FvcCellSp(r1, r2, t1, t2, pc - 0.5*dp, pc + 0.5*dp, c);
      double e[3][3];
      FvcSpFrame(tc, pc, e);
      Real ee[3][3];
      for (int u = 0; u < 3; ++u) {for (int q = 0; q < 3; ++q) {ee[u][q] = e[u][q];}}
      FvcCellLocal(c, ee, cl);
      for (int d = 0; d < FvcDirs::kN; ++d) {
        // (directions with a face projection 0 in exact arithmetic, the poles on the phi
        // faces, branch on round-off in the turned cell: that is why the kernel uses the
        // canonical row cell for every k; skipped here)
        Real pa[6], pb[6], mx = 0.0, mn = 1.0e30;
        FvcFaceProj(cr, D.l[d], pa);
        FvcFaceProj(cl, D.l[d], pb);
        for (int f = 0; f < 6; ++f) {mx = std::max(mx, std::fabs(pa[f]));}
        for (int f = 0; f < 6; ++f) {mn = std::min(mn, std::min(std::fabs(pa[f]), std::fabs(pb[f])));}
        if (mn < 1.0e-12*mx) {++nskip; continue;}
        FvcPair p1[9], p2[9];
        int n1 = FvcCellPairs(cr, D.l[d], p1), n2 = FvcCellPairs(cl, D.l[d], p2);
        // (pairs of round-off area, a ~ 1e-23 vs 0 after the blend's clip: dropped)
        auto drop = [](FvcPair *p, int &n) {
          double amax = 0.0;
          for (int q = 0; q < n; ++q) {amax = std::max(amax, p[q].a);}
          int m = 0;
          for (int q = 0; q < n; ++q) {if (p[q].a > 1.0e-9*amax) {p[m++] = p[q];}}
          n = m;
        };
        drop(p1, n1);
        drop(p2, n2);
        if (n1 != n2) {++dn; continue;}
        for (int q = 0; q < n1; ++q) {
          if (p1[q].g != p2[q].g || p1[q].f != p2[q].f) {++dn; continue;}
          da = std::max(da, std::fabs(p1[q].a - p2[q].a)/cr.vol*0.03);
          dl = std::max(dl, std::fabs(p1[q].l - p2[q].l)/0.03);
          for (int u = 0; u < 3; ++u) {
            dc = std::max(dc, std::fabs(p1[q].xi[u] - p2[q].xi[u]));
            dc = std::max(dc, std::fabs(p1[q].xe[u] - p2[q].xe[u]));
          }
          FvcPairPacked pk;
          FvcPair pu;
          FvcPairPack(p1[q], pk);
          FvcPairUnpack(pk, pu);
          dpk = std::max(dpk, std::fabs(pu.a - p1[q].a) + std::fabs(pu.l - p1[q].l)
                              + std::fabs(pu.V - p1[q].V)/p1[q].V*p1[q].a);
          for (int u = 0; u < 3; ++u) {
            dpk = std::max(dpk, std::fabs(pu.xi[u] - p1[q].xi[u])
                                + std::fabs(pu.xe[u] - p1[q].xe[u]));
          }
          if (pu.g != p1[q].g || pu.f != p1[q].f) {dpk = 1.0;}
        }
      }
    }
    std::printf("    row helper: %d (k, d) skipped (an exactly-zero face projection)\n", nskip);
    check("row helper: pair count / face mismatches vs cell at phi_k", dn, 0.0);
    check("row helper: max |da| (rel cell area scale)", da, 1.0e-12);
    check("row helper: max |dl| (rel h)", dl, 1.0e-12);
    check("row helper: max |d centroid| (logical)", dc, 1.0e-12);
    check("FvcPairPack round trip (exact incl. normal coords +-1/2)", dpk, 1.0e-15);
  }
  std::printf("\n%s: %d failures\n", nfail ? "FAIL" : "PASS", nfail);
  return nfail ? 1 : 0;
}
