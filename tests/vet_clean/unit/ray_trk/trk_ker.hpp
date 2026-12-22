// ray_trk: tables and the two kernels of the shared straight tracks; used by trk_bench (speed) and trk_test (accuracy)
#pragma once
#include <Kokkos_Core.hpp>
#include <algorithm>
#include <array>
#include <cstring>
#include <memory>
#include <string>
#include "trk_geo.hpp"
#include "trk_old.hpp"
#ifndef RR
#define RR float
#endif
using Real = double; using RF = RR; using Ex = Kokkos::DefaultExecutionSpace; using Kokkos::View; using HS = Kokkos::HostSpace;
using namespace trk;
struct alignas(2*sizeof(RF)) R2 { RF a, b; };
struct alignas(16) R4 { RF a, b, c, d; };
struct GSeg { int cell; short dl; short core0; RF len, n[3], xi[6]; };           // cell = (i*n2 + j)*m + k%m, dl = lane shift
struct Ent { unsigned id; unsigned char dl, f; short pad; RF wl, k[5]; };   // id = 2*seg + dir; f: face left; weights of J and K11 K22 K12 K13 K23
static_assert(sizeof(RF) == 8 || sizeof(Ent) == 32, "");
enum { LIN = 1, DOP = 2, TD = 4, SMEAN = 8, TB = 16 };   // TD, TB: time term, old light per crossing / per direction bin
enum { BIN = 1 };   // Book: store the bins
//   // SMEAN: book the segments' mean S in place of the mean light (check)
struct Dat { int nl, nL, m, n1, n2; size_t ns, nc; View<GSeg*> sg; View<int*> s0; View<char*> core; View<RF*> wr; View<unsigned*> boff, bent, bx, ro; View<Row*> row; View<RF*> bo_, bn, wi; View<R4*> xb; size_t nrow; int nbt; View<short*> bdl;
  View<Ent*> en; View<R2*> cs, q, qo; View<R4*> be, bc; View<RF*> b0; View<RF*[3]> n0; View<int*> c0; View<Real**> U; View<Real*> bin; Real w; RF tq; int nb; std::vector<int> bl; std::vector<size_t> bs; View<RF*> qm; View<R4*> gd; View<RF*> hr; RF top = 0; std::vector<double> Vt, Vb; std::vector<int> cnt; };

// the light's place inside its bin: slope of S over half a cell x the part a cell of that optical depth imprints on the light (G.d) x (middle of
// the crossing - its mean over the bin). It sums to zero over the bin, so the energy does not see it; without it F of a thick cell is off by ~.3 dr/(c dt)
KOKKOS_INLINE_FUNCTION RF OldSlope(const R4 &G, const RF *xi, const R4 &m) { return G.d*(G.a*(RF(0.5)*(xi[0] + xi[3]) - m.a) + G.b*(RF(0.5)*(xi[1] + xi[4]) - m.b) + G.c*(RF(0.5)*(xi[2] + xi[5]) - m.c)); }
template <int FL> void Walk(const Dat &D, int ib) {
  const int sb = D.bs[ib]; auto qm = D.qm; auto bx = D.bx; auto bo = D.bo_; auto xbar = D.xb;
  auto sg = D.sg; auto s0 = D.s0; auto core = D.core; auto wr = D.wr; auto cs = D.cs, q = D.q; auto be = D.be, bc = D.bc; auto b0 = D.b0; auto n0 = D.n0; auto c0 = D.c0; auto gd = D.gd;
  const int nL = D.nL; const RF tq = D.tq, top = D.top;
  Kokkos::parallel_for("trk_walk", Kokkos::RangePolicy<Ex, Kokkos::IndexType<int>>(D.bl[ib]*nL, D.bl[ib+1]*nL), KOKKOS_LAMBDA(const int t) {
    (void)be; (void)bx; (void)bo; (void)xbar; (void)qm; (void)sb; (void)tq; (void)top; (void)gd; (void)q; const int l = t/nL, a = t%nL, sa = s0(l), se = s0(l+1); const bool co = core(l); const RF wq = wr(l); RF Dt = 0; (void)Dt;
    for (int dir = 0; dir < 2; ++dir) {
      RF I = top;   // isotropic light entering through the top
      if (dir == 0) { if (co) { int c = c0(l); int la = a + c%nL; if (la >= nL) la -= nL; const R4 b = bc((c/nL)*nL + la);
          I = b.a + 3*(n0(l,0)*b.b + n0(l,1)*b.c + n0(l,2)*b.d); if (I < 0) I = 0; } b0(t) = I*wq; }
      const int st = dir ? -1 : 1, e0 = dir ? se - 1 : sa, e1 = dir ? sa - 1 : se;
      // optical depth d (Doppler, 1/(c dt) included) and cell source S. The time and Doppler sources depend on the direction, so for linear S
      // they come as x = (a, b): total source - S = a S + b, and S itself (one value per crossing for both ways) stays the light's zero point
      auto get = [&](const int s, RF &d, RF &S, RF &xa, RF &xb) {
        const GSeg g = sg(s); int la = a + g.dl; if (la >= nL) la -= nL; const R2 c = cs((size_t)g.cell*nL + la); RF chi = c.a, i4 = 1; S = c.b; xa = 0; xb = 0;
        if constexpr ((FL & DOP) != 0) { const R4 b = be((size_t)g.cell*nL + la); const RF sg1 = dir ? -1 : 1; const RF G = b.d*(1 - sg1*(g.n[0]*b.a + g.n[1]*b.b + g.n[2]*b.c)); chi *= G; const RF iG = 1/G, i2 = iG*iG; i4 = i2*i2; xa = i4 - 1; }
        if constexpr ((FL & (TD|TB)) != 0) { RF Io; if constexpr ((FL & TB) != 0) { const unsigned b = bx(2*s + dir); Io = bo((size_t)b*nL + la);
            if constexpr ((FL & LIN) != 0) Io += OldSlope(gd((size_t)g.cell*nL + la), g.xi, xbar(b)); } else Io = qm((size_t)(2*s + dir)*nL + a);
          const RF ich = 1/(chi + tq); xa = (chi*xa - tq)*ich; xb = tq*Io*ich; chi += tq; }
        d = chi*g.len; if constexpr ((FL & LIN) == 0) S = S + xa*S + xb; };
      const RF thr = sizeof(RF) == 4 ? 0.1 : 0.01;
      RF d, S, xa, xb; get(e0, d, S, xa, xb);
      auto side = [&](const int s, const RF S0, const int z) { const GSeg g = sg(s); int la = a + g.dl; if (la >= nL) la -= nL; const R4 G = gd((size_t)g.cell*nL + la); return S0 + g.xi[z]*G.a + g.xi[z+1]*G.b + g.xi[z+2]*G.c; };
      auto chi = [&](const int s) { const GSeg g = sg(s); int la = a + g.dl; if (la >= nL) la -= nL; return cs((size_t)g.cell*nL + la).a; };
      auto face = [&](const int s, const RF S1, const int t2, const RF S2, const int dr) { const RF c1 = chi(s), c2 = chi(t2); return (c1*side(s, S1, dr ? 0 : 3) + c2*side(t2, S2, dr ? 3 : 0))/(c1 + c2); };
      RF Sa = S; if constexpr ((FL & LIN) != 0) { Sa = side(e0, S, dir ? 3 : 0); I -= Sa; if (dir == 0 && co) b0(t) = I*wq;
        if (dir == 0 && !co) Dt = I; if (dir == 1) q((size_t)(2*(se - 1 - sb))*nL + a).b -= I*wq; }
      for (int s = e0; s != e1; s += st) {
        const RF e = -Kokkos::expm1(-d); RF h, g;
        if (d < thr) { h = RF(0.5) - d*(RF(1./6) - d*(RF(1./24) - d*(RF(1./120) - d*(RF(1./720) - d*RF(1./5040))))); g = d*h; } else { const RF id = 1/d; g = 1 - e*id; h = g*id; }
        R2 o;
        if constexpr ((FL & LIN) != 0) {
          // the departure I - S along the line (I on entry: I - S there), S linear between the two crossings and one value per crossing
          // for both cells and both ways: I - S -> -dS/dtau, its two ways' difference the diffusion flux at any optical depth, in float
          RF dn = 0, Sn = S, xc = 0, xd = 0; if (s + st != e1) get(s + st, dn, Sn, xc, xd);
          const RF Sb = (s + st != e1) ? face(s, S, s + st, Sn, dir) : side(s, S, dir ? 0 : 3), dS = Sb - Sa, p = 1 - g, Sm = RF(0.5)*(Sa + Sb);
          o.b = I*(1 - e) - dS*p; o.a = Sm; if constexpr ((FL & SMEAN) == 0) o.a += I*p - dS*h;
          if constexpr ((FL & (DOP|TD|TB)) != 0) { const RF X = xa*Sm + xb; o.b += X*e; if constexpr ((FL & SMEAN) == 0) o.a += X*g; } I = o.b; o.b *= wq; if constexpr ((FL & TD) != 0) { qm((size_t)(2*s + dir)*nL + a) = o.a; } q((size_t)(2*(s - sb) + dir)*nL + a) = o; Sa = Sb; d = dn; S = Sn; xa = xc; xb = xd;
        } else { const RF D1 = S - I; o.a = I + D1*g; I += D1*e; o.b = I*wq; if constexpr ((FL & TD) != 0) { qm((size_t)(2*s + dir)*nL + a) = o.a; } q((size_t)(2*(s - sb) + dir)*nL + a) = o; if (s + st != e1) get(s + st, d, S, xa, xb); }
      }
      if constexpr ((FL & LIN) != 0) { if (dir == 1 && !co) q((size_t)(2*(sa - sb) + 1)*nL + a).b -= Dt*wq; }   // (top faces hold the net light)
    }
  });
}
// linear S: its change over half a cell along r, theta, phi: the two one-sided slopes per optical depth, weighted by the
// neighbour's optical depth (exact for S linear in optical depth; an opaque body beside a vacuum keeps its own S)
void Grad(const Dat &D) {
  auto cs = D.cs; auto gd = D.gd; auto hr = D.hr; const int n1 = D.n1, n2 = D.n2, m = D.m, nL = D.nL; const size_t row = (size_t)m*nL, sh = n2*row;
  Kokkos::parallel_for("trk_grad", Kokkos::RangePolicy<Ex, Kokkos::IndexType<int>>(0, (int)D.nc*nL), KOKKOS_LAMBDA(const int t) {
    const int i = t/sh, j = (t/row)%n2, r = (t/nL)%m, L = t%nL, k = L*m + r, nk = nL*m; auto at = [&](int i_, int j_, int k_) { return i_*sh + (size_t)j_*row + (size_t)(k_%m)*nL + k_/m; };
    const R2 c = cs(t); auto sl = [&](const R2 l, const RF hl, const RF h, const R2 u, const RF hu) { const RF tl = l.a*hl, tc = c.a*h, tu = u.a*hu; return tc*(tl*(c.b - l.b)/(tl + tc) + tu*(u.b - c.b)/(tu + tc))/(tl + tu); };
    const R2 z = {0, c.b}; R4 G; G.a = sl(i ? cs(at(i-1,j,k)) : z, hr(i ? i-1 : 0), hr(i), i < n1-1 ? cs(at(i+1,j,k)) : z, hr(i < n1-1 ? i+1 : i));
    G.b = sl(cs(at(i,(j+n2-1)%n2,k)), 1, 1, cs(at(i,(j+1)%n2,k)), 1); G.c = sl(cs(at(i,j,(k+nk-1)%nk)), 1, 1, cs(at(i,j,(k+1)%nk)), 1); const RF tc = c.a*hr(i); G.d = tc > RF(1e-2) ? 1 + Kokkos::expm1(-tc)/tc : tc*(RF(0.5) - tc*(RF(1./6) - tc/24)); gd(t) = G; });
}
template <int BK> void Book(const Dat &D, int ib) {
  auto en = D.en; auto ro = D.ro; auto row = D.row; auto wi = D.wi, bn = D.bn; auto q = D.q; auto U = D.U; const int nL = D.nL; const Real w = D.w; const size_t ob = D.nc*ib; const bool add = ib > 0;
  Kokkos::parallel_for("trk_book", Kokkos::RangePolicy<Ex, Kokkos::IndexType<int>>(0, (int)D.nc*nL), KOKKOS_LAMBDA(const int t) {
    (void)wi; (void)bn; const int c = t/nL, L = t%nL; Real J = 0, k0 = 0, k1 = 0, k2 = 0, k3 = 0, k4 = 0, f0 = 0, f1 = 0, f2 = 0, f3 = 0, f4 = 0, f5 = 0;
    const unsigned r1 = ro(ob + c + 1);
    for (unsigned r = ro(ob + c); r < r1; ++r) { Real B = 0; const Row R = row(r); const unsigned e1 = row(r+1).e0;
      for (unsigned e = R.e0; e < e1; ++e) { const Ent E = en(e); int a = L - E.dl; if (a < 0) a += nL; const R2 v = q((size_t)E.id*nL + a); const Real x = v.a, y = v.b; const Real z = E.wl*x;
        J += z; if constexpr ((BK & BIN) != 0) B += z; k0 += E.k[0]*x; k1 += E.k[1]*x; k2 += E.k[2]*x; k3 += E.k[3]*x; k4 += E.k[4]*x;
        const int f = E.f; f0 += f == 0 ? y : 0.0; f1 += f == 1 ? y : 0.0; f2 += f == 2 ? y : 0.0; f3 += f == 3 ? y : 0.0; f4 += f == 4 ? y : 0.0; f5 += f == 5 ? y : 0.0;
      }
      if constexpr ((BK & BIN) != 0) { const size_t tg = R.tg >> 1; const RF x = B*wi(tg); if (R.tg & 1) bn(tg*nL + L) = x; else bn(tg*nL + L) += x; } }
    const Real x[12] = {J, k0, k1, k2, k3, k4, w*f0, w*f1, w*f2, w*f3, w*f4, w*f5}; for (int v = 0; v < 12; ++v) { if (add) U(v,t) += x[v]; else U(v,t) = x[v]; }
  });
  if (ib + 1 < D.nb) return;
  auto bo = D.boff, bent = D.bent; auto bdl = D.bdl; auto b0 = D.b0; auto bin = D.bin;   // light entering through the cut
  Kokkos::parallel_for("trk_cut", Kokkos::RangePolicy<Ex>(0, D.n2*D.m*nL), KOKKOS_LAMBDA(const int t) { const int c = t/nL, L = t%nL; Real F = 0;
    for (unsigned e = bo(c); e < bo(c+1); ++e) { int a = L - bdl(e); if (a < 0) a += nL; F += b0((size_t)bent(e)*nL + a); } bin(t) = w*F; });
}
// out - in = 4 pi V [chi (Sm - J) + (Jo - J)/(c dt)]; V: the volume the lines give the cell, Sm: the mean S the crossings used (flat S: S),
// Jo: mean old light; measured against 6 pi J x the area of an x1 face
double Balance(const Dat &D, View<Real*> vb, View<Real*> ar, const char *nm, View<Real*> Sm = View<Real*>(), View<Real*> Jo = View<Real*>(), double tq = 0) {
    const bool lin = Sm.extent(0) > 0, tm = tq > 0; auto U = D.U; auto bin = D.bin; auto cs = D.cs; const int n1 = D.n1, n2 = D.n2, nL = D.nL; const size_t sh = (size_t)n2*nL; double mx = 0; long bad = 0;
    Kokkos::parallel_reduce("bal", Kokkos::RangePolicy<Ex>(0, (int)(D.nc*nL)), KOKKOS_LAMBDA(const int t, double &x, long &z) { const int i = t/sh, j = (t/nL)%n2, k = t%nL; const size_t b = t - k;
      const size_t jm = (size_t)i*sh + (size_t)((j+n2-1)%n2)*nL + k, jp = (size_t)i*sh + (size_t)((j+1)%n2)*nL + k;
      double out = 0; for (int f = 0; f < 6; ++f) out += U(6+f,t);
      const double in = (i ? U(7,t-sh) : bin(t)) + (i < n1-1 ? U(6,t+sh) : 0.0) + U(9,jm) + U(8,jp) + U(11,b+(k+nL-1)%nL) + U(10,b+(k+1)%nL);
      const double J = U(0,t), em = 4*M_PI*vb(t/nL)*((double)cs(t).a*((lin ? Sm(t) : (double)cs(t).b) - J) + (tm ? tq*(Jo(t) - J) : 0.0)); const double e = fabs(out - in - em)/(6*M_PI*J*ar(t/nL) + 1e-300); if (e > x) x = e; if (!Kokkos::isfinite(e)) ++z; for (int v = 0; v < 12; ++v) if (!Kokkos::isfinite(U(v,t))) ++z;
    }, Kokkos::Max<double>(mx), bad);
    printf("  %s: balance max |out - in - 4 pi V [chi (S - J) + (Jold - J)/(c dt)]|/(6 pi J A1) %.2e, not finite %ld\n", nm, mx, bad); return mx; }
template <int FL, int BK = 0> void Pass(const Dat &D) { if (FL & LIN) Grad(D); for (int b = 0; b < D.nb; ++b) { Walk<FL>(D, b); Book<BK>(D, b); } }
inline Dat Tables(const Mesh &M, const Set &S, const int m, const int deg, const double cap) {   // cap: light store of one batch, GB
  const int nL = M.n3/m, nl = S.ln.size(); const size_t ns = S.sg.size(), nc = (size_t)M.n1*M.n2*m, ncl = nc*nL;
  const double w = S.ln[0].wd; auto cid = [&](const Seg &g) { return ((size_t)g.i*M.n2 + g.j)*m + g.dk%m; };
  Dat D; std::vector<double> V(nc, 0.0); auto &Vt = D.Vt; auto &cnt = D.cnt; Vt.resize(nc); cnt.assign(nc, 0);
  std::vector<double> sw(ns); for (auto &l : S.ln) for (int s = l.s0; s < l.s0 + l.ns; ++s) sw[s] = l.wd;
  for (size_t s = 0; s < ns; ++s) { V[cid(S.sg[s])] += 2*sw[s]*S.wl[s]; cnt[cid(S.sg[s])] += 2; }
  for (size_t c = 0; c < nc; ++c) { const int i = c/m/M.n2, j = c/m%M.n2; Vt[c] = 4*M_PI*(M.cf[j] - M.cf[j+1])*M.dp*(pow(M.rf[i+1], 3) - pow(M.rf[i], 3))/3; }
  D.nl = nl; D.nL = nL; D.m = m; D.n1 = M.n1; D.n2 = M.n2; D.ns = ns; D.nc = nc; D.w = w;
  D.sg = View<GSeg*>("sg", ns); D.s0 = View<int*>("s0", nl+1); D.core = View<char*>("core", nl); D.wr = View<RF*>("wr", nl); D.n0 = View<RF*[3]>("n0", nl); D.c0 = View<int*>("c0", nl); D.en = View<Ent*>("en", 2*ns);
  auto hs = Kokkos::create_mirror_view(D.sg); auto h0 = Kokkos::create_mirror_view(D.s0); auto hc = Kokkos::create_mirror_view(D.core); auto hn = Kokkos::create_mirror_view(D.n0); auto hw = Kokkos::create_mirror_view(D.wr); auto hc0 = Kokkos::create_mirror_view(D.c0); auto he = Kokkos::create_mirror_view(D.en);
  for (size_t s = 0; s < ns; ++s) { const Seg &g = S.sg[s]; const size_t c = cid(g); hs(s).cell = c; hs(s).dl = g.dk/m; hs(s).len = S.wl[s]*Vt[c]/V[c]; for (int a = 0; a < 3; ++a) hs(s).n[a] = g.n[a]; for (int a = 0; a < 6; ++a) hs(s).xi[a] = g.xi[a]; }
  // length factor per crossing f(n) = sum_b a_b B_b(n) (B: monomials of degree 2 or 4), a per cell so that the crossings of every
  // cell integrate all of them exactly (true volume, isotropic K = J/3); f sits in the length, so the balance stays exact
  // deg 0: true lengths, J over the sampled volume; deg 7: one volume factor per cell (true volume, positive); else as said above
  std::vector<double> fl(ns, 1.0), vj(ns, 1.0); if (deg == 0 || deg == 7) { double mn = 1e9, mx = 0, s2 = 0; for (size_t c = 0; c < nc; ++c) { const double r = Vt[c]/V[c]; mn = std::min(mn, r); mx = std::max(mx, r); s2 += (r-1)*(r-1)/nc; }
    for (size_t s = 0; s < ns; ++s) (deg ? fl : vj)[s] = Vt[cid(S.sg[s])]/V[cid(S.sg[s])]; printf("%s: true/sampled cell volume min %.3f max %.3f rms-1 %.3f\n", deg ? "one volume factor per cell in the lengths" : "true lengths", mn, mx, sqrt(s2)); }
  else { const bool cls = deg == 1; const int nB = cls ? 7 : (deg == 4 ? 15 : 6), dg = cls ? 2 : deg; std::vector<std::array<int,3>> ex; for (int a = dg; a >= 0; --a) for (int c = dg - a; c >= 0; --c) ex.push_back({a, c, dg - a - c});
    auto df = [](int k) { double r = 1; for (; k > 1; k -= 2) r *= k; return r; }; std::vector<double> tg; for (auto &e : ex) tg.push_back((e[0]%2 || e[1]%2 || e[2]%2) ? 0.0 : df(e[0]-1)*df(e[1]-1)*df(e[2]-1)/df(dg+1));
    std::vector<char> sc(ns); for (auto &l : S.ln) for (int s = l.s0; s < l.s0 + l.ns; ++s) sc[s] = l.core; std::vector<long> nfb(32, 0);
    std::vector<std::vector<unsigned>> cs_(nc); for (size_t s = 0; s < ns; ++s) cs_[cid(S.sg[s])].push_back(s); std::vector<double> fm(32, 1e9), f2(32, 0.0); std::vector<std::thread> T;
    for (int t = 0; t < 32; ++t) T.emplace_back([&, t]() { std::vector<double> A(nB*(nB+1)), z(nB); for (size_t c = t; c < nc; c += 32) { std::fill(A.begin(), A.end(), 0.0);
      int one = 0; double Cf = 0; if (cls) { const int i = c/m/M.n2; const double a = M.rf[i], b1 = M.rf[i+1], rc = M.rf[0]; auto P = [&](double r) { return (r*r*r - pow(std::max(r*r - rc*rc, 0.0), 1.5))/3; }; Cf = (P(b1) - P(a))/((b1*b1*b1 - a*a*a)/3); double vt = 0; int nt1 = 0; for (unsigned s : cs_[c]) if (!sc[s]) { vt += 2*sw[s]*S.wl[s]/Vt[c]; ++nt1; } one = (vt < 0.3*(1 - Cf) || nt1 < 6); nfb[t] += one; }
      auto B = [&](unsigned s) { const float *n = S.sg[s].n; if (cls) { z[0] = one ? 1 : sc[s]; z[1] = one ? 0 : !sc[s]; z[2] = n[0]*n[0]; z[3] = n[1]*n[1]; z[4] = n[0]*n[1]; z[5] = n[0]*n[2]; z[6] = n[1]*n[2]; } else for (int b = 0; b < nB; ++b) z[b] = pow((double)n[0], ex[b][0])*pow((double)n[1], ex[b][1])*pow((double)n[2], ex[b][2]); };
      for (unsigned s : cs_[c]) { B(s); const double f = 2*sw[s]*S.wl[s]/Vt[c]; for (int p = 0; p < nB; ++p) for (int r = 0; r < nB; ++r) A[p*(nB+1)+r] += f*z[p]*z[r]; } if (cls) { const double tc[7] = {one ? 1 : Cf, one ? 0 : 1 - Cf, 1./3, 1./3, 0, 0, 0}; for (int p = 0; p < 7; ++p) A[p*8+7] = tc[p]; if (one) A[1*8+1] = 1; } else for (int p = 0; p < nB; ++p) A[p*(nB+1)+nB] = tg[p];
      const int W = nB + 1; for (int p = 0; p < nB; ++p) { int q = p; for (int r = p+1; r < nB; ++r) if (fabs(A[r*W+p]) > fabs(A[q*W+p])) q = r; if (q != p) for (int b = 0; b < W; ++b) std::swap(A[p*W+b], A[q*W+b]); for (int r = 0; r < nB; ++r) if (r != p) { const double f = A[r*W+p]/A[p*W+p]; for (int b = p; b < W; ++b) A[r*W+b] -= f*A[p*W+b]; } }
      for (unsigned s : cs_[c]) { B(s); double f = 0; for (int p = 0; p < nB; ++p) f += A[p*W+nB]/A[p*W+p]*z[p]; fl[s] = f; fm[t] = std::min(fm[t], f); f2[t] += (f-1)*(f-1); } } });
    for (auto &t : T) t.join(); double mn = 1e9, s2 = 0; for (int t = 0; t < 32; ++t) { mn = std::min(mn, fm[t]); s2 += f2[t]; } long nf = 0; for (long x : nfb) nf += x; if (cls) printf("two classes (core cone, the rest); cells with too few tangent lines (one class) %ld of %zu\n", nf, nc); size_t neg = 0; for (double f : fl) neg += f <= 0; std::vector<char> nb_(nc, 0); for (size_t s = 0; s < ns; ++s) if (fl[s] <= 0) nb_[cid(S.sg[s])] = 1; size_t nn = 0; for (char x : nb_) nn += x; printf("length factor (degree %d): min %.3f rms-1 %.3f, <= 0: %zu of %zu segments, in %zu of %zu cells\n", deg, mn, sqrt(s2/ns), neg, ns, nn, nc); }
  for (size_t s = 0; s < ns; ++s) hs(s).len = S.wl[s]*fl[s];
  { D.bl = {0}; D.bs = {0}; size_t mxs = 0; for (int l = 0; l < nl; ++l) { const size_t e = S.ln[l].s0 + S.ln[l].ns; if ((e - D.bs.back())*2.0*nL*sizeof(R2) > cap*1e9) { D.bl.push_back(l); D.bs.push_back(S.ln[l].s0); } } D.bl.push_back(nl); D.bs.push_back(ns); D.nb = D.bl.size() - 1; for (int b = 0; b < D.nb; ++b) mxs = std::max(mxs, D.bs[b+1] - D.bs[b]);
    printf("batches %d, light store %.2f GB\n", D.nb, mxs*2.0*nL*sizeof(R2)/1e9); D.q = View<R2*>(Kokkos::view_alloc("q", Kokkos::WithoutInitializing), 2*mxs*nL); }
  std::vector<unsigned char> sbt(ns); for (int b = 0; b < D.nb; ++b) for (size_t s = D.bs[b]; s < D.bs[b+1]; ++s) sbt[s] = b;
  D.Vb.assign(nc, 0.0); for (size_t s = 0; s < ns; ++s) D.Vb[cid(S.sg[s])] += 2*sw[s]*S.wl[s]*fl[s]/(4*M_PI);
  { if (m != 1) { printf("m = 1 only\n"); std::exit(1); } const int BC = getenv("BC") ? atoi(getenv("BC")) : 4, BT = getenv("BT") ? atoi(getenv("BT")) : 6;
    std::vector<unsigned> cel(ns), fc(6*nc, 0); for (size_t s = 0; s < ns; ++s) cel[s] = cid(S.sg[s]); const OldBins B = MakeOldBins(S, nc, D.nb, cel, sbt, BC, BT); D.nbt = B.nbt; D.nrow = B.nrow; std::vector<double> W(B.nrow, 0.0); std::vector<std::array<double,3>> X(B.nrow, {0, 0, 0});
    for (size_t k = 0; k < 2*ns; ++k) { const unsigned e = B.ent[k]; const size_t s = e/2, c = cel[s]; const int d = e&1; const Seg &g = S.sg[s]; Ent &E = he(k); E.id = 2*(s - D.bs[sbt[s]]) + d; E.dl = g.dk/m; E.f = d ? g.xb : g.xf; E.pad = 0; ++fc[6*c + E.f];
      const double z[5] = {(double)g.n[0]*g.n[0], (double)g.n[1]*g.n[1], (double)g.n[0]*g.n[1], (double)g.n[0]*g.n[2], (double)g.n[1]*g.n[2]}, wl = sw[s]*S.wl[s]*fl[s]*vj[s]/Vt[c]; E.wl = wl; W[B.bx[e]] += E.wl; for (int a = 0; a < 3; ++a) X[B.bx[e]][a] += E.wl*0.5*((double)g.xi[a] + g.xi[a+3]); for (int a = 0; a < 5; ++a) E.k[a] = wl*z[a]; }
    printf("least crossings of a face one way %u\n", *std::min_element(fc.begin(), fc.end()));
    auto put = [&](auto &v, const char *nm, const auto &x) { using V = std::decay_t<decltype(v)>; v = V(std::string(nm), x.size()); auto h = Kokkos::create_mirror_view(v); for (size_t a = 0; a < x.size(); ++a) h(a) = x[a]; Kokkos::deep_copy(v, h); };
    D.xb = View<R4*>("xb", B.nrow); { auto h = Kokkos::create_mirror_view(D.xb); for (size_t a = 0; a < B.nrow; ++a) h(a) = R4{(RF)(X[a][0]/W[a]), (RF)(X[a][1]/W[a]), (RF)(X[a][2]/W[a]), 0}; Kokkos::deep_copy(D.xb, h); }
    for (double &x : W) x = 1/x; put(D.ro, "ro", B.ro); put(D.row, "row", B.row); put(D.bx, "bx", B.bx); put(D.wi, "wi", W);
    printf("old light: %d + %d p groups x 2 senses; mean %.1f bins used per cell, %.3f GB a copy; tables %.3f GB\n", BC, BT, (double)D.nrow/nc, D.nrow*(double)nL*sizeof(RF)/1e9, (B.bx.size()*4. + B.row.size()*8. + D.nrow*5.*sizeof(RF))/1e9); }
  std::vector<unsigned> nb(M.n2*m + 1, 0); for (int l = 0; l < nl; ++l) { h0(l) = S.ln[l].s0; hc(l) = S.ln[l].core; hw(l) = S.ln[l].wd/w; for (int a = 0; a < 3; ++a) hn(l,a) = S.ln[l].n0[a]; const int c = S.ln[l].j0*m + S.ln[l].k0%m; hc0(l) = c*nL + S.ln[l].k0/m; if (hc(l)) ++nb[c+1]; } h0(nl) = ns;
  for (int c = 0; c < M.n2*m; ++c) nb[c+1] += nb[c];
  D.boff = View<unsigned*>("boff", nb.size()); D.bent = View<unsigned*>("bent", nb.back()); D.bdl = View<short*>("bdl", nb.back()); auto hbo = Kokkos::create_mirror_view(D.boff); auto hbe = Kokkos::create_mirror_view(D.bent); auto hbd = Kokkos::create_mirror_view(D.bdl);
  for (size_t c = 0; c < nb.size(); ++c) hbo(c) = nb[c]; for (int l = 0; l < nl; ++l) if (hc(l)) { const unsigned e = nb[hc0(l)/nL]++; hbe(e) = l; hbd(e) = hc0(l)%nL; }
  Kokkos::deep_copy(D.sg, hs); Kokkos::deep_copy(D.s0, h0); Kokkos::deep_copy(D.core, hc); Kokkos::deep_copy(D.n0, hn); Kokkos::deep_copy(D.wr, hw); Kokkos::deep_copy(D.c0, hc0); Kokkos::deep_copy(D.en, he); Kokkos::deep_copy(D.boff, hbo); Kokkos::deep_copy(D.bent, hbe); Kokkos::deep_copy(D.bdl, hbd);
  D.gd = View<R4*>("gd", ncl); D.hr = View<RF*>("hr", M.n1); { auto h = Kokkos::create_mirror_view(D.hr); for (int i = 0; i < M.n1; ++i) h(i) = M.rf[i+1] - M.rf[i]; Kokkos::deep_copy(D.hr, h); }
  D.cs = View<R2*>("cs", ncl); D.be = View<R4*>("be", ncl); D.bc = View<R4*>("bc", (size_t)M.n2*m*nL); D.b0 = View<RF*>("b0", (size_t)nl*nL); D.U = View<Real**>("U", 12, ncl); D.bin = View<Real*>("bin", (size_t)M.n2*m*nL); D.tq = 0;
  return D; }
