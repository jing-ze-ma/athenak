// diag GRID LAY NC NPSI NT: theta-face flux of a line set in VACUUM (light 1 from the cut, exact F2 = 0), host only.
#include "trk_geo.hpp"
#include <cstring>
using namespace trk;
int main(int argc, char **argv) {
  const int lay = atoi(argv[2]), nc = atoi(argv[3]), np = atoi(argv[4]), nt = atoi(argv[5]);
  Mesh M; M.n2 = M.n3 = 256; M.ta = 1.39626340159546358; M.dt = (1.74532925199432953 - M.ta)/256; M.dp = 0.34906585039886590/256;
  { std::FILE *f = std::fopen(argv[1], "r"); char b[256]; while (std::fgets(b, 256, f)) { int i; double x; if (sscanf(b, "%d %lf", &i, &x) == 2 && i >= 241 && i <= 339) M.rf.push_back(x); } std::fclose(f); }
  M.n1 = M.rf.size() - 1; for (int j = 0; j <= M.n2; ++j) { M.tf.push_back(M.ta + j*M.dt); M.cf.push_back(cos(M.tf[j])); }
  Set S = Build(M, lay, 4.0*nc*np, nc, np, nt, 1, 32); const int n1 = M.n1, n2 = M.n2; const size_t N = (size_t)(n1 + 1)*n2;
  // theta face j = upper face (t+) of row j, periodic. A[cls][side]: sampled one-way area; cls 0 core lines, 1 tangent; side 0 toward +theta
  std::vector<double> A[2][2], g(N, 0.0), F1(N, 0.0), gp(N, 0.0); for (auto &a : A) for (auto &b : a) b.assign(N, 0.0);
  auto id = [&](int i, int j) { return (size_t)i*n2 + (j + n2)%n2; };
  for (auto &l : S.ln) for (int s = l.s0; s < l.s0 + l.ns; ++s) { const Seg &q = S.sg[s]; const int c = l.core ? 0 : 1;
    if (q.xf == 3) A[c][0][id(q.i, q.j)] += l.wd; if (q.xf == 2) A[c][1][id(q.i, q.j-1)] += l.wd;
    if (c == 0) { auto put = [&](int fi, double o) { F1[id(fi, q.j)] += l.wd; if (o > 0) g[id(fi, q.j)] += o*l.wd; else g[id(fi, q.j-1)] += o*l.wd; };   // g: light carried over the theta edge by a bundle one cell wide
      if (s == l.s0) put(0, 0.5*q.xi[1]); if (q.xf == 1) put(q.i + 1, 0.5*q.xi[4]); } }
  printf("set %d %d %d %d SHIFT %d TOFF %d: %zu segments\n", lay, nc, np, nt, getenv("SHIFT") != nullptr, getenv("TOFF") != nullptr, S.sg.size());
  printf("shell | true one-way core area | core: rms(A+/true-1) rms(A-/true-1) rms((A+-A-)/F1) |lat|<2 deg / >7 deg | tangent rms((A+-A-)/(A++A-)) | same after bundle: F2/F1, F1 rms before / after | corr(F2, -dg)\n");
  double sm[5] = {0, 0, 0, 0, 0}; int cnt = 0;
  for (int i = 0; i < n1; ++i) { double a = 0, b = 0, d = 0, dl = 0, dh = 0, t = 0, e = 0, f0 = 0, f1 = 0, cx = 0, cy = 0; int nl = 0, nh = 0; double tr = 0;
    for (int j = 0; j < n2; ++j) tr += 0.5*(A[0][0][id(i,j)] + A[0][1][id(i,j)])/n2;
    for (int j = 0; j < n2; ++j) { const double at = M.dp*sin(M.tf[j+1])*0.5*(M.rf[i+1]*M.rf[i+1] - M.rf[i]*M.rf[i]), ar = M.rf[i+1]*M.rf[i+1]*(M.cf[j] - M.cf[j+1])*M.dp, H = M_PI*M.rf[0]*M.rf[0]/(M.rf[i+1]*M.rf[i+1]);
      const double x = A[0][0][id(i,j)] , y = A[0][1][id(i,j)], F2 = (x - y)/at/H, dg = (g[id(i+1,j)] - g[id(i,j)])/at/H, tt = A[1][0][id(i,j)] , tu = A[1][1][id(i,j)];
      a += pow(x/tr - 1, 2); b += pow(y/tr - 1, 2); d += F2*F2; e += (F2 + dg)*(F2 + dg); cx += -F2*dg; cy += dg*dg; if (tt + tu > 0) t += pow((tt - tu)/(tt + tu), 2);
      const double lat = fabs(M.tf[j+1] - M_PI/2)*180/M_PI; if (lat < 2) { dl += F2*F2; ++nl; } if (lat > 7) { dh += F2*F2; ++nh; }
      f0 += pow(F1[id(i+1,j)]/ar/H - 1, 2); f1 += pow((F1[id(i+1,j)] - g[id(i+1,j)] + g[id(i+1,j-1)])/ar/H - 1, 2); }
    auto R = [&](double z) { return 100*sqrt(z/n2); }; sm[0] += d/n2; sm[1] += dl/nl; sm[2] += dh/nh; sm[3] += e/n2; sm[4] += f0/n2; ++cnt;
    if (i%12 == 0 || i == n1 - 1) printf("%3d | %.3e | %.2f %.2f  %.2f %% (%.2f / %.2f) | %.2f | %.3f  %.2f %.2f | %.5f\n", i, tr, R(a), R(b), R(d), 100*sqrt(dl/nl), 100*sqrt(dh/nh), R(t), R(e), R(f0), R(f1), cx/sqrt(d*cy)); }
  printf("ALL shells rms: F2/F1 %.2f %% (|lat|<2 %.2f, >7 %.2f) bundle %.3f  F1 %.2f\n", 100*sqrt(sm[0]/cnt), 100*sqrt(sm[1]/cnt), 100*sqrt(sm[2]/cnt), 100*sqrt(sm[3]/cnt), 100*sqrt(sm[4]/cnt));
}
