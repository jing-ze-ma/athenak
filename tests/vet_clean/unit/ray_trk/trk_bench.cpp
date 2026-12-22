// ray_trk speed test: shared straight tracks (long characteristics) on the m35 sp wedge, real chi, S, beta, E, F of a dump.
// pass 1 "trk_walk": every line x lane both ways, stores (segment mean, exit light) per crossing; pass 2 "trk_book": every cell
// sums its own crossings in a fixed order (no atomics: the same bits every time).
#include <Kokkos_Core.hpp>
#include <algorithm>
#include <array>
#include <cstring>
#include <memory>
#include <string>
#include "trk_geo.hpp"
#ifndef RR
#define RR float
#endif
using Real = double; using RF = RR; using Ex = Kokkos::DefaultExecutionSpace; using Kokkos::View; using HS = Kokkos::HostSpace;
using namespace trk;
struct alignas(2*sizeof(RF)) R2 { RF a, b; };
struct alignas(16) R4 { RF a, b, c, d; };
struct GSeg { int cell; short dl; short core0; RF len, n[3]; };           // cell = (i*n2 + j)*m + k%m, dl = lane shift
struct Ent { unsigned id; unsigned char dl, f; signed char o[2]; RF wl, k[5]; };   // id = 2*seg + dir; f: face left; o: (theta, phi)
                                                                              // offset there in 1/254 cell; weights of J and K11 K22 K12 K13 K23
struct Row { unsigned e0, tg; };                                       // the entries of one direction bin; tg = 2*bin row + (first batch)
static_assert(sizeof(RF) == 8 || sizeof(Ent) == 32, "");
enum { LIN = 1, DOP = 2, TD = 4, TB = 8, TM = 16 };   // time term: TD old light per crossing, TB per direction bin, TM as J + 3 n.H
enum { BIN = 1, BUN = 2 };              // Book: store the bins; bundle = a line carries its light one cell wide
struct Dat { int nl, nL, m, n1, n2; size_t ns, nc; View<GSeg*> sg; View<int*> s0; View<char*> core; View<RF*> wr; View<unsigned*> off, boff, bent; View<short*> bdl;
  View<Ent*> en; View<R2*> cs, q, qo; View<R4*> be, bc; View<RF*> b0; View<RF*[3]> n0; View<int*> c0; View<Real**> U; View<Real*> bin; Real w; RF tq; int nb; std::vector<int> bl; std::vector<size_t> bs; View<RF*> qm; View<unsigned*> bx; View<RF*> bo_, bn, wi, mo; View<Row*> row; View<unsigned*> ro; View<float*[8]> g; size_t nrow; };

template <int FL> void Walk(const Dat &D, int ib) {
  const int sb = D.bs[ib]; auto qm = D.qm;
  auto sg = D.sg; auto s0 = D.s0; auto core = D.core; auto wr = D.wr; auto cs = D.cs, q = D.q; auto be = D.be, bc = D.bc; auto b0 = D.b0; auto n0 = D.n0; auto c0 = D.c0;
  const int nL = D.nL; const RF tq = D.tq; auto bx = D.bx; auto bo = D.bo_, mo = D.mo;
  Kokkos::parallel_for("trk_walk", Kokkos::RangePolicy<Ex, Kokkos::IndexType<int>>(D.bl[ib]*nL, D.bl[ib+1]*nL), KOKKOS_LAMBDA(const int t) {
    (void)be; (void)bx; (void)bo; (void)mo; (void)qm; (void)sb; (void)tq; (void)q; const int l = t/nL, a = t%nL, sa = s0(l), se = s0(l+1); const bool co = core(l); const RF wq = wr(l);
    for (int dir = 0; dir < 2; ++dir) {
      RF I = 0;
      if (dir == 0) { if (co) { int c = c0(l); int la = a + c%nL; if (la >= nL) la -= nL; const R4 b = bc((c/nL)*nL + la);
          I = b.a + 3*(n0(l,0)*b.b + n0(l,1)*b.c + n0(l,2)*b.d); if (I < 0) I = 0; } b0(t) = I*wq; }
      const int st = dir ? -1 : 1, e0 = dir ? se - 1 : sa, e1 = dir ? sa - 1 : se;
      auto get = [&](const int s, RF &d, RF &S, RF &ld) {
        const GSeg g = sg(s); int la = a + g.dl; if (la >= nL) la -= nL; const R2 c = cs((size_t)g.cell*nL + la); RF chi = c.a; S = c.b;
        if constexpr ((FL & DOP) != 0) { const R4 b = be((size_t)g.cell*nL + la); const RF sg1 = dir ? -1 : 1; const RF G = b.d*(1 - sg1*(g.n[0]*b.a + g.n[1]*b.b + g.n[2]*b.c)); chi *= G; const RF iG = 1/G, i2 = iG*iG; S *= i2*i2; }
        if constexpr ((FL & TD) != 0) { const RF Io = qm((size_t)(2*s + dir)*nL + a); const RF ch = chi + tq; S = (chi*S + tq*Io)/ch; chi = ch; }
        if constexpr ((FL & TB) != 0) { const RF Io = bo((size_t)bx(2*s + dir)*nL + la); const RF ch = chi + tq; S = (chi*S + tq*Io)/ch; chi = ch; }
        if constexpr ((FL & TM) != 0) { const size_t c4 = 4*((size_t)g.cell*nL + la); const RF sg1 = dir ? -3 : 3; const RF Io = mo(c4) + sg1*(g.n[0]*mo(c4+1) + g.n[1]*mo(c4+2) + g.n[2]*mo(c4+3)); const RF ch = chi + tq; S = (chi*S + tq*Io)/ch; chi = ch; }
        ld = g.len; d = chi*g.len; };
      const RF thr = sizeof(RF) == 4 ? 0.1 : 0.01;
      RF d, S, ld; get(e0, d, S, ld); RF dp = 0, Sp = S;
      for (int s = e0; s != e1; s += st) {
        const RF e = -Kokkos::expm1(-d); RF h, g;
        if (d < thr) { h = RF(0.5) - d*(RF(1./6) - d*(RF(1./24) - d*(RF(1./120) - d*(RF(1./720) - d*RF(1./5040))))); g = d*h; } else { const RF id = 1/d; g = 1 - e*id; h = g*id; }
        R2 o;
        if constexpr ((FL & LIN) != 0) {
          RF dn = 0, Sn = S, ln = 0; if (s + st != e1) get(s + st, dn, Sn, ln);
          const RF Sa = (dp*Sp + d*S)/(dp + d), Sb = (dn*Sn + d*S)/(dn + d);
          o.b = I*(1 - e) + Sa*(e - g) + Sb*g; o.a = S + I*(1 - g) - Sa*(1 - g - h) - Sb*h; I = o.b; o.b *= wq; if constexpr ((FL & TD) != 0) { qm((size_t)(2*s + dir)*nL + a) = o.a; } q((size_t)(2*(s - sb) + dir)*nL + a) = o; dp = d; Sp = S; d = dn; S = Sn;
        } else { const RF D1 = S - I; o.a = I + D1*g; I += D1*e; o.b = I*wq; if constexpr ((FL & TD) != 0) { qm((size_t)(2*s + dir)*nL + a) = o.a; } q((size_t)(2*(s - sb) + dir)*nL + a) = o; if (s + st != e1) get(s + st, d, S, ld); }
      }
    }
  });
}
// light carried by the bundles over the edges of the x1 faces: g(edge) is added to the side face above and taken from the one below, and
// moved between the two x1 faces, so out - in of every cell is untouched (g = 0 on the cut)
void Bundle(const Dat &D) {
  auto U = D.U; auto G = D.g; const int n1 = D.n1, n2 = D.n2, nL = D.nL; const size_t sh = (size_t)n2*nL;
  Kokkos::parallel_for("trk_bundle", Kokkos::RangePolicy<Ex, Kokkos::IndexType<int>>(0, (int)D.nc*nL), KOKKOS_LAMBDA(const int t) {
    const int i = t/sh, j = (t/nL)%n2, k = t%nL; const size_t b0 = (size_t)i*sh;
    const size_t cj = b0 + (size_t)(j+1 < n2 ? j+1 : 0)*nL + k, dj = b0 + (size_t)(j ? j-1 : n2-1)*nL + k, r = t - k, ck = r + (k+1 < nL ? k+1 : 0), dk = r + (k ? k-1 : nL-1);
    // edge between cells a and b (b on the + side) on the top (tp) or bottom face of this shell, axis x (0 theta, 1 phi)
    auto e = [&](const size_t a, const size_t b, const int x, const bool tp) { Real v = 0; const int p = 2*x;
      if (tp) { v = (Real)G(a,p) - (Real)G(b,p+1); if (i + 1 < n1) v -= (Real)G(a+sh,4+p) - (Real)G(b+sh,5+p); }
      else if (i > 0) { v = (Real)G(a-sh,p) - (Real)G(b-sh,p+1); v -= (Real)G(a,4+p) - (Real)G(b,5+p); } return v; };
    const Real t1 = e(t, cj, 0, true), p1 = e(t, ck, 1, true);
    U(7,t) -= (t1 - e(dj, t, 0, true)) + (p1 - e(dk, t, 1, true)); U(9,t) += t1 - e(t, cj, 0, false); U(11,t) += p1 - e(t, ck, 1, false);
  });
}
template <int BK> void Book(const Dat &D, int ib) {
  auto en = D.en; auto ro = D.ro; auto row = D.row; auto wi = D.wi, bn = D.bn; auto G = D.g; auto q = D.q; auto U = D.U; const int nL = D.nL; const Real w = D.w; const size_t ob = D.nc*ib; const bool add = ib > 0;
  Kokkos::parallel_for("trk_book", Kokkos::RangePolicy<Ex, Kokkos::IndexType<int>>(0, (int)D.nc*nL), KOKKOS_LAMBDA(const int t) {
    (void)wi; (void)bn; (void)G; const int c = t/nL, L = t%nL; Real J = 0, k0 = 0, k1 = 0, k2 = 0, k3 = 0, k4 = 0, f0 = 0, f1 = 0, f2 = 0, f3 = 0, f4 = 0, f5 = 0; float g[8] = {0, 0, 0, 0, 0, 0, 0, 0};
    const unsigned r1 = ro(ob + c + 1);
    for (unsigned r = ro(ob + c); r < r1; ++r) { Real B = 0; const Row R = row(r); const unsigned e1 = row(r+1).e0;
      for (unsigned e = R.e0; e < e1; ++e) { const Ent E = en(e); int a = L - E.dl; if (a < 0) a += nL; const R2 v = q((size_t)E.id*nL + a); const Real x = v.a, y = v.b; const Real z = E.wl*x;
        J += z; if constexpr ((BK & BIN) != 0) B += z; k0 += E.k[0]*x; k1 += E.k[1]*x; k2 += E.k[2]*x; k3 += E.k[3]*x; k4 += E.k[4]*x;
        const int f = E.f; f0 += f == 0 ? y : 0.0; f1 += f == 1 ? y : 0.0; f2 += f == 2 ? y : 0.0; f3 += f == 3 ? y : 0.0; f4 += f == 4 ? y : 0.0; f5 += f == 5 ? y : 0.0;
        if constexpr ((BK & BUN) != 0) { if (f < 2) { const float vt = v.b*(float)E.o[0], vp = v.b*(float)E.o[1]; const int d = f ? 0 : 4; if (vt > 0) g[d] += vt; else g[d+1] -= vt; if (vp > 0) g[d+2] += vp; else g[d+3] -= vp; } } }
      if constexpr ((BK & BIN) != 0) { const size_t tg = R.tg >> 1; const RF x = B*wi(tg); if (R.tg & 1) bn(tg*nL + L) = x; else bn(tg*nL + L) += x; } }
    const Real x[12] = {J, k0, k1, k2, k3, k4, w*f0, w*f1, w*f2, w*f3, w*f4, w*f5}; for (int v = 0; v < 12; ++v) { if (add) U(v,t) += x[v]; else U(v,t) = x[v]; }
    if constexpr ((BK & BUN) != 0) { for (int v = 0; v < 8; ++v) { const float y = g[v]*(float)(w/254); if (add) G(t,v) += y; else G(t,v) = y; } }
  });
  if (ib + 1 < D.nb) return;
  auto bo = D.boff, bent = D.bent; auto bdl = D.bdl; auto b0 = D.b0; auto bin = D.bin;   // light entering through the cut
  Kokkos::parallel_for("trk_cut", Kokkos::RangePolicy<Ex>(0, D.n2*D.m*nL), KOKKOS_LAMBDA(const int t) { const int c = t/nL, L = t%nL; Real F = 0;
    for (unsigned e = bo(c); e < bo(c+1); ++e) { int a = L - bdl(e); if (a < 0) a += nL; F += b0((size_t)bent(e)*nL + a); } bin(t) = w*F; });
  if constexpr ((BK & BUN) != 0) Bundle(D);
}
double Balance(const Dat &D, View<Real*> vt, const char *nm, View<Real*> Jo = View<Real*>(), double tq = 0) {   // out - in = chi V 4 pi (S - J), against the light leaving
    const bool tm = tq > 0; auto U = D.U; auto bin = D.bin; auto cs = D.cs; const int n1 = D.n1, n2 = D.n2, m = D.m, nL = D.nL; const size_t row = (size_t)m*nL, sh = n2*row; double mx = 0, mg = 0; long bad = 0;
    Kokkos::parallel_reduce("bal", Kokkos::RangePolicy<Ex>(0, (int)(D.nc*nL)), KOKKOS_LAMBDA(const int t, double &x, double &y, long &z) { const int i = t/sh, j = (t/row)%n2, r = (t/nL)%m, L = t%nL; const size_t b = t - ((size_t)r*nL + L);
      const int k = L*m + r, kp = (k+1)%(nL*m), km = (k+nL*m-1)%(nL*m); auto at = [&](size_t bb, int kk) { return bb + (size_t)(kk%m)*nL + kk/m; };
      const size_t jm = (size_t)i*sh + (size_t)((j+n2-1)%n2)*row, jp = (size_t)i*sh + (size_t)((j+1)%n2)*row;
      double out = 0; for (int f = 0; f < 6; ++f) out += U(6+f,t);
      const double in = (i ? U(7,t-sh) : bin(t)) + (i < n1-1 ? U(6,t+sh) : 0.0) + U(9,at(jm,k)) + U(8,at(jp,k)) + U(11,at(b,km)) + U(10,at(b,kp));
      const double em = vt(t/nL)*((double)cs(t).a*(cs(t).b - U(0,t)) + (tm ? tq*(Jo(t) - U(0,t)) : 0.0)); const double e = fabs(out - in - em)/(out + in + 1e-300); if (e > x) x = e; const double g = fabs(out - in)/(out + in + 1e-300); if (g > y) y = g; if (!Kokkos::isfinite(e)) ++z; for (int v = 0; v < 12; ++v) if (!Kokkos::isfinite(U(v,t))) ++z;
    }, Kokkos::Max<double>(mx), Kokkos::Max<double>(mg), bad);
    printf("  %s: balance max |out - in - chi V 4pi (S - J)|/(out + in) %.2e (max |out - in|/(out + in) %.2e), not finite %ld\n", nm, mx, mg, bad); return mx; }
template <int FL, int BK = 0> void Pass(const Dat &D) { for (int b = 0; b < D.nb; ++b) { Walk<FL>(D, b); Book<BK>(D, b); } }
void Moments(const Dat &D, View<RF*> mn, int ib) {   // J, H of a cell from the stored light (accuracy test of the moment form only)
  auto en = D.en; auto ro = D.ro; auto row = D.row; auto q = D.q; auto sg = D.sg; const int nL = D.nL; const size_t ob = D.nc*ib; const unsigned sb = D.bs[ib]; const bool add = ib > 0;
  Kokkos::parallel_for("trk_mom", Kokkos::RangePolicy<Ex, Kokkos::IndexType<int>>(0, (int)D.nc*nL), KOKKOS_LAMBDA(const int t) { const int c = t/nL, L = t%nL; Real m[4] = {0, 0, 0, 0};
    for (unsigned e = row(ro(ob+c)).e0; e < row(ro(ob+c+1)).e0; ++e) { const Ent E = en(e); int a = L - E.dl; if (a < 0) a += nL; const Real x = E.wl*(Real)q((size_t)E.id*nL + a).a; const GSeg s = sg(sb + E.id/2); const Real d = (E.id & 1) ? -1 : 1; m[0] += x; for (int v = 0; v < 3; ++v) m[v+1] += d*x*s.n[v]; }
    for (int v = 0; v < 4; ++v) { if (add) mn(4*(size_t)t+v) += m[v]; else mn(4*(size_t)t+v) = m[v]; } });
}
double Med(std::vector<double> v) { std::sort(v.begin(), v.end()); return v[v.size()/2]; }
struct Chk { double bal, fin; };
int main(int argc, char **argv) { Kokkos::ScopeGuard sg_(argc, argv); {
  // trk_bench GRID DUMP SHELL0 LAY NC NPSI NT M DEG NPASS [out]   (LAY 0: NC = directions nd)
  const int i0 = atoi(argv[3]), lay = atoi(argv[4]), ncs = atoi(argv[5]), nps = atoi(argv[6]), ntt = atoi(argv[7]), m = atoi(argv[8]), deg = atoi(argv[9]), np = atoi(argv[10]); const char *outf = argc > 11 ? argv[11] : nullptr; const double nd = lay ? 4.0*ncs*nps : ncs;
  Mesh M; M.n2 = M.n3 = 256; M.ta = 1.39626340159546358; M.dt = (1.74532925199432953 - M.ta)/256; M.dp = 0.34906585039886590/256;
  { std::FILE *f = std::fopen(argv[1], "r"); char b[256]; while (std::fgets(b, 256, f)) { int i; double x; if (sscanf(b, "%d %lf", &i, &x) == 2 && i >= i0 + 3 && i <= 339) M.rf.push_back(x); } std::fclose(f); }
  M.n1 = M.rf.size() - 1; for (int j = 0; j <= M.n2; ++j) { M.tf.push_back(M.ta + j*M.dt); M.cf.push_back(cos(M.tf[j])); }
  Kokkos::Timer tm; Set S = Build(M, lay, nd, ncs, nps, ntt, m, 32); const int nL = M.n3/m, nl = S.ln.size(); const size_t ns = S.sg.size(), nc = (size_t)M.n1*M.n2*m, ncl = nc*nL;
  const double w = S.ln[0].wd; auto cid = [&](const Seg &g) { return ((size_t)g.i*M.n2 + g.j)*m + g.dk%m; };
  std::vector<double> V(nc, 0.0), Vt(nc); std::vector<int> cnt(nc, 0);
  std::vector<double> sw(ns); for (auto &l : S.ln) for (int s = l.s0; s < l.s0 + l.ns; ++s) sw[s] = l.wd;
  for (size_t s = 0; s < ns; ++s) { V[cid(S.sg[s])] += 2*sw[s]*S.wl[s]; cnt[cid(S.sg[s])] += 2; }
  for (size_t c = 0; c < nc; ++c) { const int i = c/m/M.n2, j = c/m%M.n2; Vt[c] = 4*M_PI*(M.cf[j] - M.cf[j+1])*M.dp*(pow(M.rf[i+1], 3) - pow(M.rf[i], 3))/3; }
  Dat D; D.nl = nl; D.nL = nL; D.m = m; D.n1 = M.n1; D.n2 = M.n2; D.ns = ns; D.nc = nc; D.w = w;
  D.sg = View<GSeg*>("sg", ns); D.s0 = View<int*>("s0", nl+1); D.core = View<char*>("core", nl); D.wr = View<RF*>("wr", nl); D.n0 = View<RF*[3]>("n0", nl); D.c0 = View<int*>("c0", nl); D.en = View<Ent*>("en", 2*ns);
  auto hs = Kokkos::create_mirror_view(D.sg); auto h0 = Kokkos::create_mirror_view(D.s0); auto hc = Kokkos::create_mirror_view(D.core); auto hn = Kokkos::create_mirror_view(D.n0); auto hw = Kokkos::create_mirror_view(D.wr); auto hc0 = Kokkos::create_mirror_view(D.c0); auto he = Kokkos::create_mirror_view(D.en);
  for (size_t s = 0; s < ns; ++s) { const Seg &g = S.sg[s]; const size_t c = cid(g); hs(s).cell = c; hs(s).dl = g.dk/m; hs(s).len = S.wl[s]*Vt[c]/V[c]; for (int a = 0; a < 3; ++a) hs(s).n[a] = g.n[a]; }
  // length factor per crossing f(n) = sum_b a_b B_b(n) (B: monomials of degree 2 or 4), a per cell so that the crossings of every
  // cell integrate all of them exactly (true volume, isotropic K = J/3); f sits in the length, so the balance stays exact
  std::vector<double> fl(ns); { const bool cls = deg == 1; const int nB = cls ? 7 : (deg == 4 ? 15 : 6), dg = cls ? 2 : deg; std::vector<std::array<int,3>> ex; for (int a = dg; a >= 0; --a) for (int c = dg - a; c >= 0; --c) ex.push_back({a, c, dg - a - c});
    auto df = [](int k) { double r = 1; for (; k > 1; k -= 2) r *= k; return r; }; std::vector<double> tg; for (auto &e : ex) tg.push_back((e[0]%2 || e[1]%2 || e[2]%2) ? 0.0 : df(e[0]-1)*df(e[1]-1)*df(e[2]-1)/df(dg+1));
    std::vector<char> sc(ns); for (auto &l : S.ln) for (int s = l.s0; s < l.s0 + l.ns; ++s) sc[s] = l.core; std::vector<long> nfb(32, 0);
    std::vector<std::vector<unsigned>> cs_(nc); for (size_t s = 0; s < ns; ++s) cs_[cid(S.sg[s])].push_back(s); std::vector<double> fm(32, 1e9), f2(32, 0.0); std::vector<std::thread> T;
    for (int t = 0; t < 32; ++t) T.emplace_back([&, t]() { std::vector<double> A(nB*(nB+1)), z(nB); for (size_t c = t; c < nc; c += 32) { std::fill(A.begin(), A.end(), 0.0);
      int one = 0; double Cf = 0; if (cls) { const int i = c/m/M.n2; const double a = M.rf[i], b1 = M.rf[i+1], rc = M.rf[0]; auto P = [&](double r) { return (r*r*r - pow(std::max(r*r - rc*rc, 0.0), 1.5))/3; }; Cf = (P(b1) - P(a))/((b1*b1*b1 - a*a*a)/3); double vt = 0; int nt1 = 0; for (unsigned s : cs_[c]) if (!sc[s]) { vt += 2*sw[s]*S.wl[s]/Vt[c]; ++nt1; } one = (vt < 0.3*(1 - Cf) || nt1 < 6); nfb[t] += one; }
      auto B = [&](unsigned s) { const float *n = S.sg[s].n; if (cls) { z[0] = one ? 1 : sc[s]; z[1] = one ? 0 : !sc[s]; z[2] = n[0]*n[0]; z[3] = n[1]*n[1]; z[4] = n[0]*n[1]; z[5] = n[0]*n[2]; z[6] = n[1]*n[2]; } else for (int b = 0; b < nB; ++b) z[b] = pow((double)n[0], ex[b][0])*pow((double)n[1], ex[b][1])*pow((double)n[2], ex[b][2]); };
      for (unsigned s : cs_[c]) { B(s); const double f = 2*sw[s]*S.wl[s]/Vt[c]; for (int p = 0; p < nB; ++p) for (int r = 0; r < nB; ++r) A[p*(nB+1)+r] += f*z[p]*z[r]; } if (cls) { const double tc[7] = {one ? 1 : Cf, one ? 0 : 1 - Cf, 1./3, 1./3, 0, 0, 0}; for (int p = 0; p < 7; ++p) A[p*8+7] = tc[p]; if (one) A[1*8+1] = 1; } else for (int p = 0; p < nB; ++p) A[p*(nB+1)+nB] = tg[p];
      const int W = nB + 1; for (int p = 0; p < nB; ++p) { int q = p; for (int r = p+1; r < nB; ++r) if (fabs(A[r*W+p]) > fabs(A[q*W+p])) q = r; if (q != p) for (int b = 0; b < W; ++b) std::swap(A[p*W+b], A[q*W+b]); for (int r = 0; r < nB; ++r) if (r != p) { const double f = A[r*W+p]/A[p*W+p]; for (int b = p; b < W; ++b) A[r*W+b] -= f*A[p*W+b]; } }
      for (unsigned s : cs_[c]) { B(s); double f = 0; for (int p = 0; p < nB; ++p) f += A[p*W+nB]/A[p*W+p]*z[p]; fl[s] = f; fm[t] = std::min(fm[t], f); f2[t] += (f-1)*(f-1); } } });
    for (auto &t : T) t.join(); double mn = 1e9, s2 = 0; for (int t = 0; t < 32; ++t) { mn = std::min(mn, fm[t]); s2 += f2[t]; } long nf = 0; for (long x : nfb) nf += x; if (cls) printf("two classes (core cone, the rest); cells with too few tangent lines (one class) %ld of %zu\n", nf, nc); size_t neg = 0; for (double f : fl) neg += f <= 0; printf("length factor (degree %d): min %.3f rms-1 %.3f, <= 0: %zu\n", deg, mn, sqrt(s2/ns), neg); }
  for (size_t s = 0; s < ns; ++s) hs(s).len = S.wl[s]*fl[s];
  { const double cap = argc > 12 ? atof(argv[12]) : 1e9; D.bl = {0}; D.bs = {0}; size_t mxs = 0; for (int l = 0; l < nl; ++l) { const size_t e = S.ln[l].s0 + S.ln[l].ns; if ((e - D.bs.back())*2.0*nL*sizeof(R2) > cap*1e9) { D.bl.push_back(l); D.bs.push_back(S.ln[l].s0); } } D.bl.push_back(nl); D.bs.push_back(ns); D.nb = D.bl.size() - 1; for (int b = 0; b < D.nb; ++b) mxs = std::max(mxs, D.bs[b+1] - D.bs[b]);
    printf("batches %d, light store %.2f GB\n", D.nb, mxs*2.0*nL*sizeof(R2)/1e9); D.q = View<R2*>(Kokkos::view_alloc("q", Kokkos::WithoutInitializing), 2*mxs*nL); }
  std::vector<unsigned char> sbt(ns); for (int b = 0; b < D.nb; ++b) for (size_t s = D.bs[b]; s < D.bs[b+1]; ++s) sbt[s] = b;
  // direction bins: p strata joined to BC core and BT tangent groups x sense along r x BQ (1 or 4) quadrants of the local lateral direction
  const int BC = getenv("BC") ? atoi(getenv("BC")) : 4, BT = getenv("BT") ? atoi(getenv("BT")) : 6, BQ = getenv("BQ") ? atoi(getenv("BQ")) : 1, nbt = (BC + BT)*2*BQ; if (m != 1 || lay != 4) { printf("strict sets only\n"); return 1; }
  std::vector<unsigned char> grp(ns); for (int l = 0; l < nl; ++l) { const bool co = S.ln[l].core; const int q = co ? (l/(nps*M.n2))*BC/ncs : BC + ((l - S.nc)/(S.npt*M.n2))*BT/S.nfam; for (int s = S.ln[l].s0; s < S.ln[l].s0 + S.ln[l].ns; ++s) grp[s] = q; }
  std::vector<unsigned> hbx(2*ns); D.bx = View<unsigned*>("bx", 2*ns); auto hx = Kokkos::create_mirror_view(D.bx);
  { auto bof = [&](size_t s, int d) { const Seg &g = S.sg[s]; int Q = 0; if (BQ == 4) Q = ((g.n[1] > 0) != (d == 1)) + 2*((g.n[2] > 0) != (d == 1)); return (grp[s]*2 + d)*BQ + Q; };   // d = 0 goes outward on core lines; on tangent lines by the sign of n1
    auto bin_of = [&](size_t s, int d) { const bool out = (S.sg[s].n[0] > 0) != (d == 1); const int b = bof(s, d); return b - d*BQ + (out ? 0 : BQ); };
    std::vector<std::vector<unsigned>> cl(nc*D.nb); for (size_t s = 0; s < ns; ++s) { const size_t c = cid(S.sg[s]) + nc*sbt[s]; cl[c].push_back(2*s); cl[c].push_back(2*s+1); }
    std::vector<int> tgt(nc*nbt, -1); std::vector<double> W; std::vector<Row> rows; std::vector<unsigned> hro(nc*D.nb + 1, 0); size_t ne = 0;
    std::vector<unsigned> fc(6*nc, 0);
    for (size_t cb = 0; cb < nc*D.nb; ++cb) { hro[cb] = rows.size(); const size_t c = cb%nc; auto &v = cl[cb]; std::vector<std::pair<int,unsigned>> o; for (unsigned e : v) o.push_back({bin_of(e/2, e&1), e}); std::sort(o.begin(), o.end()); int last = -1;
      for (auto &pr : o) { const unsigned e = pr.second; const size_t s = e/2; const int d = e&1; const Seg &g = S.sg[s];
        if (pr.first != last) { last = pr.first; int &t = tgt[c*nbt + last]; const bool first = t < 0; if (first) { t = W.size(); W.push_back(0); } rows.push_back({(unsigned)ne, 2u*t + first}); }
        Ent &E = he(ne++); const int t = tgt[c*nbt + last]; hx(e) = t; E.id = 2*(s - D.bs[sbt[s]]) + d; E.dl = g.dk/m; E.f = d ? g.xb : g.xf; ++fc[6*c + E.f]; for (int a = 0; a < 2; ++a) E.o[a] = lround(254*(d ? g.ob[a] : g.of[a]));
        const double z[5] = {(double)g.n[0]*g.n[0], (double)g.n[1]*g.n[1], (double)g.n[0]*g.n[1], (double)g.n[0]*g.n[2], (double)g.n[1]*g.n[2]}; const double wl = sw[s]*S.wl[s]*fl[s]/Vt[c]; E.wl = wl; W[t] += E.wl; for (int a = 0; a < 5; ++a) E.k[a] = wl*z[a]; } }
    hro[nc*D.nb] = rows.size(); rows.push_back({(unsigned)ne, 0}); printf("least crossings of a face one way %u\n", *std::min_element(fc.begin(), fc.end()));
    D.ro = View<unsigned*>("ro", hro.size()); auto h1 = Kokkos::create_mirror_view(D.ro); for (size_t a = 0; a < hro.size(); ++a) h1(a) = hro[a]; Kokkos::deep_copy(D.ro, h1);
    D.row = View<Row*>("row", rows.size()); auto h2 = Kokkos::create_mirror_view(D.row); for (size_t a = 0; a < rows.size(); ++a) h2(a) = rows[a]; Kokkos::deep_copy(D.row, h2);
    D.nrow = W.size(); D.wi = View<RF*>("wi", D.nrow); auto h3 = Kokkos::create_mirror_view(D.wi); for (size_t a = 0; a < D.nrow; ++a) h3(a) = 1/W[a]; Kokkos::deep_copy(D.wi, h3); Kokkos::deep_copy(D.bx, hx);
    printf("direction bins: %d core + %d tangent groups x 2 x %d = %d; mean %.1f used per cell, %.3f GB for one copy; bin tables %.3f GB\n", BC, BT, BQ, nbt, (double)D.nrow/nc, D.nrow*(double)nL*sizeof(RF)/1e9, (hx.span()*4 + rows.size()*8 + D.nrow*sizeof(RF))/1e9); }
  std::vector<unsigned> nb(M.n2*m + 1, 0); for (int l = 0; l < nl; ++l) { h0(l) = S.ln[l].s0; hc(l) = S.ln[l].core; hw(l) = S.ln[l].wd/w; for (int a = 0; a < 3; ++a) hn(l,a) = S.ln[l].n0[a]; const int c = S.ln[l].j0*m + S.ln[l].k0%m; hc0(l) = c*nL + S.ln[l].k0/m; if (hc(l)) ++nb[c+1]; } h0(nl) = ns;
  for (int c = 0; c < M.n2*m; ++c) nb[c+1] += nb[c];
  D.boff = View<unsigned*>("boff", nb.size()); D.bent = View<unsigned*>("bent", nb.back()); D.bdl = View<short*>("bdl", nb.back()); auto hbo = Kokkos::create_mirror_view(D.boff); auto hbe = Kokkos::create_mirror_view(D.bent); auto hbd = Kokkos::create_mirror_view(D.bdl);
  for (size_t c = 0; c < nb.size(); ++c) hbo(c) = nb[c]; for (int l = 0; l < nl; ++l) if (hc(l)) { const unsigned e = nb[hc0(l)/nL]++; hbe(e) = l; hbd(e) = hc0(l)%nL; }
  Kokkos::deep_copy(D.sg, hs); Kokkos::deep_copy(D.s0, h0); Kokkos::deep_copy(D.core, hc); Kokkos::deep_copy(D.n0, hn); Kokkos::deep_copy(D.wr, hw); Kokkos::deep_copy(D.c0, hc0); Kokkos::deep_copy(D.en, he); Kokkos::deep_copy(D.boff, hbo); Kokkos::deep_copy(D.bent, hbe); Kokkos::deep_copy(D.bdl, hbd);
  D.cs = View<R2*>("cs", ncl); D.be = View<R4*>("be", ncl); D.bc = View<R4*>("bc", (size_t)M.n2*m*nL); D.b0 = View<RF*>("b0", (size_t)nl*nL); D.U = View<Real**>("U", 12, ncl); D.bin = View<Real*>("bin", (size_t)M.n2*m*nL); D.tq = 0;
  // data (blocks of the dump -> [i][j][k%m][k/m])
  auto H = Kokkos::create_mirror_view(D.cs); auto Hb = Kokkos::create_mirror_view(D.be); auto Hc = Kokkos::create_mirror_view(D.bc); size_t nset = 0;
  { std::FILE *f = std::fopen(argv[2], "rb"); int hd[8]; if (fread(hd, 4, 8, f) != 8) exit(1); const int bk = hd[1], bj = hd[2], bi = hd[3], s0 = hd[4], nv = hd[5]; printf("dump: %d blocks %d x %d x %d from shell %d, %d fields, build %d\n", hd[0], bk, bj, bi, s0, nv, hd[6]); std::vector<double> b((size_t)nv*bk*bj*bi); const double ic = 1/2.99792458e10; if (nv != 9 || i0 - 1 < s0) { printf("dump too short\n"); exit(1); }
    for (int mb = 0; mb < hd[0]; ++mb) { double x[2]; if (fread(x, 8, 2, f) != 2 || fread(b.data(), 8, b.size(), f) != b.size()) exit(1); const int J0 = lround((x[0] - M.ta)/M.dt), K0 = lround(x[1]/M.dp); auto G = [&](int n, int k, int j, int i) { return b[(((size_t)n*bk + k)*bj + j)*bi + i]; };
      for (int k = 0; k < bk; ++k) for (int j = 0; j < bj; ++j) { const int kk = K0 + k, jj = J0 + j; const double th = M.ta + (jj + .5)*M.dt, ph = (kk + .5)*M.dp, st = sin(th), ct = cos(th), sp = sin(ph), cp = cos(ph);
        for (int i = i0; i < 336; ++i) { const size_t c = ((((size_t)(i - i0)*M.n2 + jj)*m) + kk%m)*nL + kk/m; H(c).a = exp(G(0,k,j,i-s0)); H(c).b = exp(G(1,k,j,i-s0)); const double bx = G(2,k,j,i-s0), by = G(3,k,j,i-s0), bz = G(4,k,j,i-s0); Hb(c).a = st*(cp*bx + sp*by) + ct*bz; Hb(c).b = ct*(cp*bx + sp*by) - st*bz; Hb(c).c = cp*by - sp*bx; Hb(c).d = 1/sqrt(1 - bx*bx - by*by - bz*bz); ++nset; }
        const size_t c = ((size_t)jj*m + kk%m)*nL + kk/m; const int i = i0 - 1 - s0; Hc(c).a = G(5,k,j,i); Hc(c).b = ic*G(6,k,j,i); Hc(c).c = ic*G(7,k,j,i); Hc(c).d = ic*G(8,k,j,i); } } std::fclose(f); }
  if (nset != ncl) { printf("cells set %zu of %zu\n", nset, ncl); return 1; }
  const double X = 2.0*ns*nL; auto sorted = cnt; std::sort(sorted.begin(), sorted.end());
  printf("layout %d nc %d npsi %d nt %d nd %.0f m %d: shells %d lines %d x %d lanes, segments %zu, crossings/pass %.4e, per cell min %d p1 %d median %d max %d; tables %.2f GB, all light %.2f GB, setup %.1f s, real %zu B\n", lay, ncs, nps, S.nfam, nd, m, M.n1, nl, nL, ns, X, sorted[0], sorted[nc/100], sorted[nc/2], sorted[nc-1], (ns*sizeof(GSeg) + 2.0*ns*sizeof(Ent) + 24.0*nc)/1e9, X*sizeof(R2)/1e9, tm.seconds(), sizeof(RF));
  auto up = [&](auto fcs, auto fbc) { auto a = Kokkos::create_mirror_view(D.cs); auto b = Kokkos::create_mirror_view(D.bc); for (size_t c = 0; c < ncl; ++c) a(c) = fcs(c); for (size_t c = 0; c < b.extent(0); ++c) b(c) = fbc(c); Kokkos::deep_copy(D.cs, a); Kokkos::deep_copy(D.bc, b); };
  View<Real*> vt("vt", nc); { auto h = Kokkos::create_mirror_view(vt); for (size_t c = 0; c < nc; ++c) h(c) = Vt[c]; Kokkos::deep_copy(vt, h); }
  auto balance = [&](const char *nm) { Balance(D, vt, nm); };
  auto host = [&]() { return Kokkos::create_mirror_view_and_copy(HS(), D.U); };
  // uniform isotropic closed field: S = 1 everywhere, light 1 from the cut; the top is open, so compare with S = 1 only at large depth -> here every cell chi dr = 30
  auto unif = [&](double chi) { up([&](size_t) { return R2{(RF)chi, (RF)1}; }, [&](size_t) { return R4{1, 0, 0, 0}; }); };
  const double dr = M.rf[1] - M.rf[0];
  // rms of a shell field over the shell mean: of the theta-row means, along phi inside a row, and the edge rows (0, n2-1) apart
  auto split = [&](const char *nm, auto f, int i) { const size_t sh = (size_t)M.n2*m*nL; double mean = 0, vr = 0, vp = 0, ed = 0; for (size_t c = 0; c < sh; ++c) mean += f(i*sh + c); mean /= sh; for (int j = 0; j < M.n2; ++j) { double r = 0; for (int k = 0; k < m*nL; ++k) r += f(i*sh + (size_t)j*m*nL + k); r /= m*nL; if (j == 0 || j == M.n2 - 1) ed = std::max(ed, fabs(r/mean - 1)); vr += (r - mean)*(r - mean); for (int k = 0; k < m*nL; ++k) { const double x = f(i*sh + (size_t)j*m*nL + k) - r; vp += x*x; } } printf(" %s[%d] theta %.1e phi %.1e edge %.1e", nm, i, sqrt(vr/M.n2)/fabs(mean), sqrt(vp/sh)/fabs(mean), ed); };
  auto splits = [&](const char *t, auto &h) { const size_t sh = (size_t)M.n2*m*nL; printf("  split %s:", t); for (int i : {10, 50, 90}) { split("J", [&](size_t c) { return h(0,c); }, i); split("F1", [&](size_t c) { return (h(7,c) - h(6,c+sh))/((M.cf[c/(m*nL)%M.n2] - M.cf[c/(m*nL)%M.n2+1])); }, i); } printf("\n"); };
  // (1) uniform isotropic: top inflow 0, so judge cells >= 20 shells below the top at chi dr = 5 (e^-100)
  unif(5/dr); Pass<0>(D); { auto h = host(); double eJ = 0, eK = 0, eF = 0; for (size_t c = 0; c < ncl; ++c) if ((int)(c/((size_t)M.n2*m*nL)) < M.n1 - 20) { eJ = std::max(eJ, fabs(h(0,c) - 1)); for (int v = 1; v < 3; ++v) eK = std::max(eK, fabs(h(v,c) - 1./3)); for (int v = 3; v < 6; ++v) eK = std::max(eK, fabs(h(v,c))); if (c/((size_t)M.n2*m*nL) + 21 < (size_t)M.n1) eF = std::max(eF, fabs(h(7,c) - h(6,c + (size_t)M.n2*m*nL))/h(7,c)); } printf("(1) uniform isotropic, chi dr 5, >= 20 shells below the open top: max |J-1| %.2e |K - I/3| %.2e net x1 face flux/one-way %.2e\n", eJ, eK, eF); { double s2[2] = {0, 0}, sm[2] = {0, 0}; const size_t sh = (size_t)M.n2*m*nL; for (int q = 0; q < 2; ++q) { const int i = q ? 70 : 10; for (size_t c = i*sh; c < (i+1)*sh; ++c) { const int j = (c/(m*nL))%M.n2; const double x = h(7,c)/(M_PI*M.rf[i+1]*M.rf[i+1]*(M.cf[j]-M.cf[j+1])*M.dp); sm[q] += x/sh; s2[q] += x*x/sh; } } printf("  sampled/true one-way x1 face area: shell 10 mean %.4f rms %.1e, shell 70 mean %.4f rms %.1e\n", sm[0], sqrt(std::max(0.0, s2[0]-sm[0]*sm[0])), sm[1], sqrt(std::max(0.0, s2[1]-sm[1]*sm[1]))); } balance("uniform"); }
  // (2) vacuum: light 1 from the cut only: J = (1 - sqrt(1 - (rc/r)^2))/2, r^2 F constant
  unif(1e-12/dr); Pass<0>(D); { auto h = host(); const size_t sh = (size_t)M.n2*m*nL; double e = 0, ec = 0, f0 = 0, ef = 0, e8 = 0; for (int i = 0; i < M.n1; ++i) { double J = 0, F = 0, v = 0, dev = 0; const double a = M.rf[i], b = M.rf[i+1], rc = M.rf[0]; auto P = [&](double r) { return (r*r*r - pow(std::max(r*r - rc*rc, 0.0), 1.5))/3; }; const double Je = 0.5*(P(b) - P(a))/((b*b*b - a*a*a)/3); for (size_t c = 0; c < sh; ++c) { const double x = Vt[(i*sh + c)/nL]; J += x*h(0,i*sh+c); v += x; F += h(7,i*sh+c); dev += x*pow(h(0,i*sh+c)/Je - 1, 2); } e = std::max(e, fabs(J/v/Je - 1)); if (i >= 8) e8 = std::max(e8, fabs(J/v/Je - 1)); ec = std::max(ec, sqrt(dev/v)); if (i == 0) f0 = F; ef = std::max(ef, fabs(F/f0 - 1)); } printf("(2) vacuum: shell J vs exact max %.2e (from shell 8 up %.2e), cell-to-cell rms max %.2e, shell luminosity constant to %.2e (exact pi rc^2: %.2e)\n", e, e8, ec, ef, f0/(M_PI*M.rf[0]*M.rf[0]*(M.cf[0]-M.cf[M.n2])*M.dp*M.n3) - 1); splits("vacuum", h); balance("vacuum"); }
  // (3) the real state; BLOB=1: the shell-mean state with random blobs, radius 2-4 cells (diameter 4-8): chi up to x10, S up to x1.3
  if (getenv("BLOB")) { std::vector<float> g(ncl, 0.f); unsigned long long z = 12345; auto rnd = [&]() { z = z*6364136223846793005ULL + 1442695040888963407ULL; return (double)(z >> 11)/9007199254740992.0; };
    for (int q = 0; q < 6000; ++q) { const double ci = rnd()*M.n1, cj = rnd()*M.n2, ck = rnd()*M.n3, rad = 2 + 2*rnd(); for (int i = std::max(0, (int)(ci-rad)); i <= std::min(M.n1-1, (int)(ci+rad)); ++i) for (int j = (int)floor(cj-rad); j <= cj+rad; ++j) for (int k = (int)floor(ck-rad); k <= ck+rad; ++k) { const double d2 = (pow(i+.5-ci, 2) + pow(j+.5-cj, 2) + pow(k+.5-ck, 2))/(rad*rad); if (d2 >= 1) continue; const int jj = (j+M.n2)%M.n2, kk = (k+M.n3)%M.n3; float &x = g[(((size_t)i*M.n2 + jj)*m + kk%m)*nL + kk/m]; x = std::max(x, (float)std::min(1.0, 3*(1 - d2))); } }
    const size_t sh = (size_t)M.n2*m*nL; size_t nb1 = 0; for (int i = 0; i < M.n1; ++i) { double a = 0, b = 0; for (size_t c = i*sh; c < (i+1)*sh; ++c) { a += log(H(c).a); b += log(H(c).b); } a = exp(a/sh); b = exp(b/sh); for (size_t c = i*sh; c < (i+1)*sh; ++c) { H(c).a = a*pow(10.0, g[c]); H(c).b = b*(1 + 0.3*g[c]); nb1 += g[c] > 0; } } printf("BLOB state: %.3f of the cells in blobs\n", (double)nb1/ncl); }
  Kokkos::deep_copy(D.cs, H); Kokkos::deep_copy(D.be, Hb); Kokkos::deep_copy(D.bc, Hc);
  Pass<0>(D); balance("m35 state"); auto r0 = host(); Kokkos::deep_copy(D.q, R2{0, 0}); Pass<0>(D); { auto r1 = host(); printf("(3) repeat run bitwise: %s\n", std::memcmp(r0.data(), r1.data(), r0.span()*8) ? "DIFFERENT" : "identical"); }
  { double mn = 1e300, mx = 0; const size_t sh = (size_t)M.n2*m*nL; for (size_t c = 0; c < ncl; ++c) { mn = std::min(mn, r0(0,c)); mx = std::max(mx, r0(0,c)); } printf("  J min %.4e max %.4e; shell: J/S 3Krr/J rms(J)/J rms(F1)/F1 rms(F2)/F1", mn, mx); for (int i : {0, 10, 30, 50, 70, 97}) if (i < M.n1) { double J = 0, K = 0, S1 = 0, d = 0, F = 0, F2 = 0, T2 = 0; for (size_t c = i*sh; c < (i+1)*sh; ++c) { J += r0(0,c); K += r0(1,c); S1 += H(c).b; d += r0(0,c)*r0(0,c); const double x = r0(7,c) - (i + 1 < M.n1 ? r0(6,c+sh) : 0.0); F += x; F2 += x*x; const size_t rw = (size_t)m*nL, jj = (c/rw)%M.n2; if (jj + 1 < (size_t)M.n2) { const double y = r0(9,c) - r0(8,c+rw); T2 += y*y; } } F /= sh; J /= sh; printf(" | [%d] %.4f %.4f %.1e %.1e %.1e", i, J*sh/S1, 3*K/sh/J, sqrt(std::max(0.0, d/sh/J/J - 1)), sqrt(std::max(0.0, F2/sh/F/F - 1)), sqrt(T2/sh)/fabs(F)); } printf("\n"); }
  splits("state", r0);
  if (outf && outf[0] != '-') { std::FILE *f = std::fopen(outf, "wb"); int hd[4] = {M.n1, M.n2, m, nL}; fwrite(hd, 4, 4, f); for (int v = 0; v < 12; ++v) { std::vector<float> x(ncl); for (size_t c = 0; c < ncl; ++c) x[c] = r0(v,c); fwrite(x.data(), 4, ncl, f); } fclose(f); }
  // (4) inputs matter: S x2 in one cell (deep in the thin part) -> only cells on its tracks change
  { auto h = Kokkos::create_mirror_view(D.cs); Kokkos::deep_copy(h, H); const size_t c0 = ((((size_t)(M.n1/2)*M.n2 + 100)*m) + 1)*nL + 7; h(c0).b *= 2; h(c0).a *= 2; Kokkos::deep_copy(D.cs, h); Pass<0>(D); auto r1 = host(); size_t ch = 0; for (size_t c = 0; c < ncl; ++c) ch += r1(0,c) != r0(0,c); printf("(4) one cell (shell %d) chi, S x2: its chi dr %.2e, S/J %.3f, J of it - 1 = %.2e, cells changed %zu of %zu\n", M.n1/2, H(c0).a*(M.rf[M.n1/2+1] - M.rf[M.n1/2]), H(c0).b/r0(0,c0), r1(0,c0)/r0(0,c0) - 1, ch, ncl); Kokkos::deep_copy(D.cs, H); }
  if (getenv("BUNDLE") || np > 0) D.g = View<float*[8]>("g", ncl);
  if (getenv("BUNDLE")) { unif(5/dr); Pass<0,BUN>(D); { auto h = host(); double e = 0; const size_t sh = (size_t)M.n2*nL; for (size_t c = 0; c + sh < ncl; ++c) { const int i = c/sh; if (i >= M.n1 - 21) break; const size_t cj = (c/nL)%M.n2 + 1 < (size_t)M.n2 ? c + nL : c - (M.n2-1)*(size_t)nL, ck = c%nL + 1 < (size_t)nL ? c + 1 : c - (nL-1); e = std::max(e, std::max(fabs(h(7,c) - h(6,c+sh)), std::max(fabs(h(9,c) - h(8,cj)), fabs(h(11,c) - h(10,ck))))/h(6,c)); } printf("BUNDLE uniform light: max |net face flux|/one-way %.2e\n", e); }
    unif(1e-12/dr); Pass<0,BUN>(D); { auto h = host(); splits("vacuum+bundle", h); } Kokkos::deep_copy(D.cs, H); Kokkos::deep_copy(D.bc, Hc); Pass<0,BUN>(D); balance("state + bundle");
    if (outf && outf[0] != '-') { auto h = host(); std::FILE *f = std::fopen((std::string(outf) + "b").c_str(), "wb"); int hd[4] = {M.n1, M.n2, m, nL}; fwrite(hd, 4, 4, f); for (int v = 0; v < 12; ++v) { std::vector<float> x(ncl); for (size_t c = 0; c < ncl; ++c) x[c] = h(v,c); fwrite(x.data(), 4, ncl, f); } fclose(f); } }
  if (np == 0) return 0;
  D.bn = View<RF*>("bn", D.nrow*nL); D.bo_ = View<RF*>("bo", D.nrow*nL); const double cl_ = 2.99792458e10;
  auto time1 = [&](const char *nm, auto walk, auto book) { for (int k = 0; k < D.nb; ++k) { walk(k); book(k); } Ex().fence(); std::vector<double> a; for (int p = 0; p < np; ++p) { Kokkos::Timer t; for (int k = 0; k < D.nb; ++k) { walk(k); book(k); } Ex().fence(); a.push_back(t.seconds()); }
    double tw = 0; for (int k = 0; k < D.nb; ++k) { Kokkos::Timer t; walk(k); Ex().fence(); tw += t.seconds(); book(k); Ex().fence(); }
    const double A = Med(a); printf("TIME %-28s total %.5f s/pass (min %.5f max %.5f; walk %.5f) %d batches, %.3e crossings/s\n", nm, A, *std::min_element(a.begin(), a.end()), *std::max_element(a.begin(), a.end()), tw, D.nb, X/A); };
  time1("const S", [&](int k) { Walk<0>(D, k); }, [&](int k) { Book<0>(D, k); });
  time1("const S +bundle", [&](int k) { Walk<0>(D, k); }, [&](int k) { Book<BUN>(D, k); });
  time1("+lin+Dop", [&](int k) { Walk<LIN|DOP>(D, k); }, [&](int k) { Book<0>(D, k); });
  Pass<0,BIN>(D); Kokkos::deep_copy(D.bo_, D.bn); D.tq = 1/(cl_*12.0);
  time1("+lin+Dop+time bins", [&](int k) { Walk<LIN|DOP|TB>(D, k); }, [&](int k) { Book<BIN>(D, k); });
  time1("+lin+Dop+time bins+bundle", [&](int k) { Walk<LIN|DOP|TB>(D, k); }, [&](int k) { Book<BIN|BUN>(D, k); });
  if (getenv("TERR")) {   // several steps: old light per crossing (reference), per bin, J + 3 n.H, isotropic; linear S, no Doppler (the balance is then exact)
    const bool blob = getenv("BLOB") != nullptr; const size_t sh = (size_t)M.n2*nL; const int nst = 6;
    auto H0 = Kokkos::create_mirror_view(D.cs); auto Hc0 = Kokkos::create_mirror_view(D.bc); Kokkos::deep_copy(H0, H); Kokkos::deep_copy(Hc0, Hc);   // start: steady light of the smooth shell means (blob) or of half the source
    if (blob) { for (int i = 0; i < M.n1; ++i) { std::vector<std::pair<float,float>> z(sh); for (size_t c = 0; c < sh; ++c) z[c] = {H(i*sh+c).a, H(i*sh+c).b}; std::nth_element(z.begin(), z.begin() + sh/2, z.end()); for (size_t c = 0; c < sh; ++c) { H0(i*sh+c).a = z[sh/2].first; H0(i*sh+c).b = z[sh/2].second; } } }
    else { for (size_t c = 0; c < ncl; ++c) H0(c).b *= 0.5; for (size_t c = 0; c < sh; ++c) { Hc0(c).a *= 0.5; Hc0(c).b *= 0.5; Hc0(c).c *= 0.5; Hc0(c).d *= 0.5; } }
    D.qm = View<RF*>("qm", 2*ns*nL); D.mo = View<RF*>("mo", 4*ncl); View<RF*> mn("mn", 4*ncl); View<Real*> Jo("Jo", ncl); using HU = decltype(host());
    const int nf = 4; const char *nm[5] = {"per crossing", "bins", "J+3nH", "isotropic", "no time term"}; const char *dts = getenv("TERR"); std::vector<double> dt; for (const char *p = dts; *p;) { char *e; dt.push_back(strtod(p, &e)); p = *e ? e + 1 : e; }
    for (double DT : dt) { std::vector<std::vector<HU>> R(nf + 1); std::vector<double> wb(nf + 1, 0.0); const double tq = 1/(cl_*DT); printf("STEPS dt %.3g s: c dt/dr %.1f (shell 0) %.1f (top), blob %d\n", DT, cl_*DT/dr, cl_*DT/(M.rf[M.n1] - M.rf[M.n1-1]), blob);
      for (int fo = 0; fo <= nf; ++fo) { Kokkos::deep_copy(D.cs, H0); Kokkos::deep_copy(D.bc, Hc0); D.tq = 0; Kokkos::deep_copy(D.qm, RF(0));
        if (fo == 0) Pass<LIN|TD>(D); else for (int b = 0; b < D.nb; ++b) { Walk<LIN>(D, b); Book<BIN>(D, b); Moments(D, mn, b); }
        for (int st = 1; st <= nst; ++st) { { auto U = D.U; auto J = Jo; Kokkos::parallel_for("jo", Kokkos::RangePolicy<Ex>(0, ncl), KOKKOS_LAMBDA(const int c) { J(c) = U(0,c); }); }
          std::swap(D.bo_, D.bn); std::swap(D.mo, mn); if (fo == 3) { auto mo = D.mo; Kokkos::parallel_for("iso", Kokkos::RangePolicy<Ex>(0, ncl), KOKKOS_LAMBDA(const int c) { for (int v = 1; v < 4; ++v) mo(4*(size_t)c+v) = 0; }); }
          { auto a = Kokkos::create_mirror_view(D.cs); for (size_t c = 0; c < ncl; ++c) { const size_t k = c%nL, k1 = blob ? (k + nL - st)%nL : k; a(c) = H(c - k + k1); } Kokkos::deep_copy(D.cs, a); Kokkos::deep_copy(D.bc, Hc); }   // blobs drift one cell per step in phi
          D.tq = tq; for (int b = 0; b < D.nb; ++b) { if (fo == 0) Walk<LIN|TD>(D, b); else if (fo == 1) Walk<LIN|TB>(D, b); else if (fo == 4) Walk<LIN>(D, b); else Walk<LIN|TM>(D, b); Book<BIN>(D, b); if (fo == 2 || fo == 3) Moments(D, mn, b); }
          if (fo < 4) { std::string z = std::string("dt ") + nm[fo]; wb[fo] = std::max(wb[fo], Balance(D, vt, z.c_str(), Jo, tq)); }
          if (st == 1 || st == 2 || st == nst) R[fo].push_back(host()); } }
      for (int fo = 1; fo <= nf; ++fo) for (int q = 0; q < 3; ++q) { auto &x = R[fo][q]; auto &y = R[0][q]; printf("TERR dt %.3g %-13s step %d: rms J / F1 / F2 / F3 error over shell mean (F1) [%%], worst |J|:", DT, nm[fo], q == 0 ? 1 : q == 1 ? 2 : nst);
        for (auto ab : {std::pair<int,int>{0,20}, {20,40}, {40,70}, {70,97}}) { double e[4] = {0, 0, 0, 0}, wj = 0; for (int i = ab.first; i < ab.second; ++i) { double Jm = 0, Fm = 0, z[4] = {0, 0, 0, 0};
            for (size_t c = i*sh; c < (i+1)*sh; ++c) { const size_t j = (c/nL)%M.n2, k = c%nL, cj = j + 1 < (size_t)M.n2 ? c + nL : c - j*nL, ck = k + 1 < (size_t)nL ? c + 1 : c - k; auto F = [&](const HU &h, int a) { return a == 0 ? h(0,c) : a == 1 ? h(7,c) - h(6,c+sh) : a == 2 ? h(9,c) - h(8,cj) : h(11,c) - h(10,ck); };
              Jm += y(0,c); Fm += F(y,1); for (int a = 0; a < 4; ++a) { const double d = F(x,a) - F(y,a); z[a] += d*d; if (a == 0) wj = std::max(wj, fabs(d)/y(0,c)); } }
            Jm /= sh; Fm /= sh; const double ra = 1.0*M.rf[i+1]*M.rf[i+1]*M.dt/(0.5*(M.rf[i+1]*M.rf[i+1] - M.rf[i]*M.rf[i])); for (int a = 0; a < 4; ++a) e[a] += z[a]/sh/pow(a ? Fm/(a > 1 ? ra : 1) : Jm, 2)/(ab.second - ab.first); }
          printf(" [%d,%d) %.3f / %.3f / %.3f / %.3f, %.2f |", ab.first, ab.second, 100*sqrt(e[0]), 100*sqrt(e[1]), 100*sqrt(e[2]), 100*sqrt(e[3]), 100*wj); } printf("\n"); }
      for (int fo = 0; fo < nf; ++fo) printf("TBAL dt %.3g %-13s worst cell balance over %d steps %.2e\n", DT, nm[fo], nst, wb[fo]); } }
} return 0; }
