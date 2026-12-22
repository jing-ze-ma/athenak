// ray_trk accuracy: the track kernel on any sp wedge or full sphere, chi, S, beta and boundary light from a file.
// trk_test LIST: lines "IN OUT NC NPSI NT FLAGS DEG" (strict set, one line set per surface cell; FLAGS: 1 linear S, 2 Doppler, 9 mean S; DEG: length factor 0 none, 7 volume, 1 two classes)
// IN: int n1 n2 n3 0; double ta dt dp top; rf[n1+1]; then [k][j][i] chi, S, beta_r, beta_t, beta_p; [k][j] cut light E, F1..3 (c = 1)
// OUT: int n1 n2 n3 0; [12][k][j][i] J, K11 K22 K12 K13 K23, face sums r- r+ t- t+ p- p+ leaving (flat S: light; linear S: light - S, the top net) (over 4 pi: E = J units); [k][j] in
#include "trk_ker.hpp"
int main(int argc, char **argv) { Kokkos::ScopeGuard sg_(argc, argv); std::FILE *l = std::fopen(argv[1], "r"); char fi[512], fo[512]; int nc_, np_, nt_, fl, dg;
  while (std::fscanf(l, "%511s %511s %d %d %d %d %d", fi, fo, &nc_, &np_, &nt_, &fl, &dg) == 7) {
    std::FILE *f = std::fopen(fi, "rb"); int h[4]; double g[4]; if (!f || fread(h, 4, 4, f) != 4 || fread(g, 8, 4, f) != 4) { printf("bad %s\n", fi); return 1; }
    Mesh M; M.n1 = h[0]; M.n2 = h[1]; M.n3 = h[2]; M.ta = g[0]; M.dt = g[1]; M.dp = g[2]; M.rf.resize(M.n1 + 1); const size_t n = (size_t)M.n1*M.n2*M.n3, s2 = (size_t)M.n2*M.n3; std::vector<double> v(5*n), b(4*s2);
    if (fread(M.rf.data(), 8, M.n1 + 1, f) != (size_t)M.n1 + 1 || fread(v.data(), 8, 5*n, f) != 5*n || fread(b.data(), 8, 4*s2, f) != 4*s2) { printf("short %s\n", fi); return 1; } std::fclose(f);
    for (int j = 0; j <= M.n2; ++j) { M.tf.push_back(M.ta + j*M.dt); M.cf.push_back(cos(M.tf[j])); }
    const int lay = std::getenv("LAY0") ? 0 : 4; Set S = Build(M, lay, 4.0*nc_*np_, nc_, np_, nt_, 1, 32); Dat D = Tables(M, S, 1, dg, 20.0); D.top = g[3];
    auto H = Kokkos::create_mirror_view(D.cs); auto Hb = Kokkos::create_mirror_view(D.be); auto Hc = Kokkos::create_mirror_view(D.bc);
    for (int i = 0; i < M.n1; ++i) for (int j = 0; j < M.n2; ++j) for (int k = 0; k < M.n3; ++k) { const size_t c = ((size_t)i*M.n2 + j)*M.n3 + k, q = ((size_t)k*M.n2 + j)*M.n1 + i;
      const double x = v[2*n+q], y = v[3*n+q], z = v[4*n+q]; H(c) = R2{(RF)v[q], (RF)v[n+q]}; Hb(c) = R4{(RF)x, (RF)y, (RF)z, (RF)(1/sqrt(1 - x*x - y*y - z*z))}; }
    for (int j = 0; j < M.n2; ++j) for (int k = 0; k < M.n3; ++k) { const size_t c = (size_t)j*M.n3 + k, q = (size_t)k*M.n2 + j; Hc(c) = R4{(RF)b[q], (RF)b[s2+q], (RF)b[2*s2+q], (RF)b[3*s2+q]}; }
    Kokkos::deep_copy(D.cs, H); Kokkos::deep_copy(D.be, Hb); Kokkos::deep_copy(D.bc, Hc);
    if (const char *sh = std::getenv("SHELLS")) {   // core lines through a cell and its low r face, and those from hot surface cells (cut light > 1)
      for (const char *p = sh; p && *p; p = std::strchr(p, ',') ? std::strchr(p, ',') + 1 : nullptr) { const int I = atoi(p); std::vector<int> n(s2, 0), fc(s2, 0), h1(s2, 0), h2(s2, 0);
        for (auto &l : S.ln) if (l.core) { int seen = -1; for (int s = l.s0; s < l.s0 + l.ns; ++s) { const Seg &g = S.sg[s]; if (g.i != I) continue; (void)seen; for (int k = 0; k < M.n3; ++k) { const size_t q = (size_t)((g.dk + k)%M.n3)*M.n2 + g.j; const bool hot = b[(size_t)((l.k0 + k)%M.n3)*M.n2 + l.j0] > 1; ++n[q]; h1[q] += hot; if (g.xb == 0) { ++fc[q]; h2[q] += hot; } } } }
        double a[3] = {0, 0, 0}; int mx = 0, mn = 1 << 30, vis = 0; for (size_t q = 0; q < s2; ++q) { a[0] += n[q]; a[1] += fc[q]; if (h1[q]) { a[2] += h1[q]; ++vis; } mx = std::max(mx, h1[q]); mn = std::min(mn, n[q]); }
        printf("LINES shell %d r %.3f: core lines per cell mean %.1f min %d, through its low r face mean %.1f; from the spot: max in a cell %d, mean over cells it reaches %.1f, cells reached %d\n", I, 0.5*(M.rf[I] + M.rf[I+1]), a[0]/s2, mn, a[1]/s2, mx, vis ? a[2]/vis : 0.0, vis); } }
    if (fl == 0) Pass<0>(D); else if (fl == 1) Pass<1>(D); else if (fl == 2) Pass<2>(D); else if (fl == 3) Pass<3>(D); else Pass<9>(D);
    auto U = Kokkos::create_mirror_view_and_copy(HS(), D.U); auto B = Kokkos::create_mirror_view_and_copy(HS(), D.bin); std::vector<double> o(12*n), ob(s2); const double q4 = 0.25/M_PI; long bad = 0;
    for (int a = 0; a < 12; ++a) for (int i = 0; i < M.n1; ++i) for (int j = 0; j < M.n2; ++j) for (int k = 0; k < M.n3; ++k) { const double x = U(a, ((size_t)i*M.n2 + j)*M.n3 + k); bad += !std::isfinite(x); o[a*n + ((size_t)k*M.n2 + j)*M.n1 + i] = a < 6 ? x : x*q4; }
    for (int j = 0; j < M.n2; ++j) for (int k = 0; k < M.n3; ++k) ob[(size_t)k*M.n2 + j] = B((size_t)j*M.n3 + k)*q4;
    f = std::fopen(fo, "wb"); fwrite(h, 4, 4, f); fwrite(o.data(), 8, 12*n, f); fwrite(ob.data(), 8, s2, f);
    std::fill(ob.begin(), ob.end(), 0.0); if (!(fl & 1)) for (auto &l : S.ln) for (int e = 0; e < 2; ++e) { const Seg &g = S.sg[e ? l.s0 + l.ns - 1 : l.s0]; if ((e ? g.xf : g.xb) == 1 && g.i == M.n1 - 1) for (int k = 0; k < M.n3; ++k) ob[(size_t)((g.dk + k)%M.n3)*M.n2 + g.j] += l.wd*q4*D.top; }
    fwrite(ob.data(), 8, s2, f); std::fclose(f);   // flat S: light entering through the top
    printf("%s -> %s set %d %d %d flags %d real %zu: segments %zu, least crossings per cell %d, not finite %ld\n", fi, fo, nc_, np_, nt_, fl, sizeof(RF), S.sg.size(), *std::min_element(D.cnt.begin(), D.cnt.end()), bad); fflush(stdout); }
  return 0; }
