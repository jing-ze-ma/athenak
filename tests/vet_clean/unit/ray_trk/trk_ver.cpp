// trk_ver: independent check of trk_ker.hpp (tester's file): time term, Doppler, chi and S jumps, hot and cold surfaces.
// Reference: the same lines on the host in double, each crossing cut in NS parts, chi and S of the continuous problem
// (or of the staircase of cells, NS = 1), flat S per part.  So no angular-set error in the differences.
// trk_ver GROUP (dop | time | front | wall | all) [nc npsi nt]
#include <functional>
#include "trk_ker.hpp"
struct Case { Mesh M; Set S; Dat D; std::vector<double> V; };
struct Mom { std::vector<double> J, net[6], esc; };   // per cell (i,j,k): J, net light leaving each face (raw sums); per line lane: light out of the top, dir 0
static int NC = 8, NP = 12, NT = 12;
struct Pt { double r, mu, nt, np; int i, j, k; double x; };   // place on a line, direction of travel; x: radial place in the cell, 0..1
using Fun = std::function<void(const Pt &, double &, double &)>;   // lab chi, S
Case Make(int n1, int n2, int n3, double r0) {   // cubic cells of size 1 at the cut
  Case C; Mesh &M = C.M; M.n1 = n1; M.n2 = n2; M.n3 = n3; M.dt = M.dp = 1/r0; M.ta = 0.5*M_PI - 0.5*n2*M.dt;
  for (int i = 0; i <= n1; ++i) M.rf.push_back(r0 + i); for (int j = 0; j <= n2; ++j) { M.tf.push_back(M.ta + j*M.dt); M.cf.push_back(cos(M.tf[j])); }
  C.S = Build(M, 4, 4.0*NC*NP, NC, NP, NT, 1, 32); C.D = Tables(M, C.S, 1, 0, 60.0); if (C.D.nb != 1) { printf("batches\n"); exit(1); }
  C.D.qm = View<RF*>("qm", 2*C.S.sg.size()*n3); return C; }
void Load(Case &C, std::function<void(int, int, int, double *)> f, const double top, const double cut) {   // f: chi, S, beta r t p
  const Mesh &M = C.M; Dat &D = C.D; auto H = Kokkos::create_mirror_view(D.cs); auto Hb = Kokkos::create_mirror_view(D.be); auto Hc = Kokkos::create_mirror_view(D.bc);
  for (int i = 0; i < M.n1; ++i) for (int j = 0; j < M.n2; ++j) for (int k = 0; k < M.n3; ++k) { double v[5] = {0, 0, 0, 0, 0}; f(i, j, k, v); const size_t c = ((size_t)i*M.n2 + j)*M.n3 + k;
    H(c) = R2{(RF)v[0], (RF)v[1]}; Hb(c) = R4{(RF)v[2], (RF)v[3], (RF)v[4], (RF)(1/sqrt(1 - v[2]*v[2] - v[3]*v[3] - v[4]*v[4]))}; }
  for (size_t c = 0; c < Hc.extent(0); ++c) Hc(c) = R4{(RF)cut, 0, 0, 0}; Kokkos::deep_copy(D.cs, H); Kokkos::deep_copy(D.be, Hb); Kokkos::deep_copy(D.bc, Hc); D.top = top; }
void Run(const Dat &D, int fl) { switch (fl) { case 0: Pass<0>(D); break; case 1: Pass<1>(D); break; case 2: Pass<2>(D); break; case 3: Pass<3>(D); break; case 4: Pass<4>(D); break;
  case 5: Pass<5>(D); break; case 6: Pass<6>(D); break; case 7: Pass<7>(D); break; case 9: Pass<9>(D); break; default: printf("flag\n"); exit(1); } Ex().fence(); }
Mom Get(const Case &C, int fl) {
  const Dat &D = C.D; const Mesh &M = C.M; auto U = Kokkos::create_mirror_view_and_copy(HS(), D.U); auto B = Kokkos::create_mirror_view_and_copy(HS(), D.bin); const size_t nc = D.nc*D.nL; Mom m; m.J.resize(nc); for (auto &x : m.net) x.resize(nc);
  std::vector<double> tin((size_t)M.n2, 0.0); if (!(fl & 1)) for (auto &l : C.S.ln) for (int e = 0; e < 2; ++e) { const Seg &g = C.S.sg[e ? l.s0 + l.ns - 1 : l.s0]; if ((e ? g.xf : g.xb) == 1 && g.i == M.n1 - 1) tin[g.j] += l.wd*D.top; }
  auto at = [&](int i, int j, int k) { return ((size_t)i*M.n2 + (j + M.n2)%M.n2)*M.n3 + (k + M.n3)%M.n3; };
  for (int i = 0; i < M.n1; ++i) for (int j = 0; j < M.n2; ++j) for (int k = 0; k < M.n3; ++k) { const size_t c = at(i,j,k); m.J[c] = U(0,c);
    m.net[0][c] = U(6,c) - (i ? U(7,at(i-1,j,k)) : B((size_t)j*M.n3 + k)); m.net[1][c] = U(7,c) - (i < M.n1-1 ? U(6,at(i+1,j,k)) : tin[j]);
    m.net[2][c] = U(8,c) - U(9,at(i,j-1,k)); m.net[3][c] = U(9,c) - U(8,at(i,j+1,k)); m.net[4][c] = U(10,c) - U(11,at(i,j,k-1)); m.net[5][c] = U(11,c) - U(10,at(i,j,k+1)); }
  return m; }
// the reference: phi lanes 0..na-1 (na = 1: a state without phi structure, copied to all k).  old, now: light of the parts (time term), q = 1/(c dt)
struct Old { int ns; double q; std::vector<double> v; };
Mom Ref(const Case &C, const Fun &F, const int ns, const bool sym, const double top, const double cut, Old *td = nullptr, std::vector<double> *segI = nullptr, long *neg = nullptr) {
  (void)neg; const Mesh &M = C.M; const auto &S = C.S; const int na = sym ? 1 : M.n3, nt = 32; const size_t nc = (size_t)M.n1*M.n2*M.n3, nsg = S.sg.size(); std::vector<Mom> T(nt); if (segI) segI->assign(2*nsg*na, 0.0);
  Mom R; R.esc.assign(S.ln.size()*na, 0.0); std::vector<std::thread> th; if (td && td->v.empty()) td->v.assign(2*nsg*na*ns, 0.0);
  for (int t = 0; t < nt; ++t) T[t].J.assign(nc, 0.0), std::for_each(T[t].net, T[t].net + 6, [&](auto &x) { x.assign(nc, 0.0); });
  for (int t = 0; t < nt; ++t) th.emplace_back([&, t]() { Mom &m = T[t]; std::vector<double> hv; for (size_t l = t; l < S.ln.size(); l += nt) { const Line &ln = S.ln[l]; const double rs = ln.core ? M.rf[0] : 0;
    double p2; std::vector<double> z(ln.ns + 1);   // z: along the line from its closest point
    if (ln.core) { const double mu = ln.n0[0]; p2 = rs*rs*(1 - mu*mu); z[0] = rs*mu; for (int s = 0; s < ln.ns; ++s) z[s+1] = z[s] + S.wl[ln.s0+s]; }
    else { double L = 0; for (int s = 0; s < ln.ns; ++s) L += S.wl[ln.s0+s]; const double R0 = M.rf[M.n1]; p2 = R0*R0 - 0.25*L*L; z[0] = -0.5*L; for (int s = 0; s < ln.ns; ++s) z[s+1] = z[s] + S.wl[ln.s0+s]; }
    for (int a = 0; a < na; ++a) for (int d = 0; d < 2; ++d) { double I = (d == 0 && ln.core) ? cut : top; const int sg = d ? -1 : 1;
      for (int u = 0; u < ln.ns; ++u) { const int s = d ? ln.ns - 1 - u : u, q = ln.s0 + s; const Seg &g = S.sg[q]; const size_t c = ((size_t)g.i*M.n2 + g.j)*M.n3 + (g.dk + a)%M.n3; const double len = S.wl[q], h = len/ns; const double Iin = I; double sum = 0;
        for (int b = 0; b < ns; ++b) { const double zz = d ? z[s+1] - (b + .5)*h : z[s] + (b + .5)*h; Pt P; P.r = sqrt(p2 + zz*zz); P.mu = sg*zz/P.r; P.nt = sg*g.n[1]; P.np = sg*g.n[2]; P.i = g.i; P.j = g.j; P.k = (g.dk + a)%M.n3; P.x = P.r - M.rf[g.i];
          double ch, So; F(P, ch, So); double qq = 0; if (td) { qq = td->q; const double o = td->v[(2*(size_t)q + d)*na*ns + a*ns + b]; So = (ch*So + qq*o)/(ch + qq); ch += qq; }
          const double t0 = ch*h, e = -expm1(-t0), gg = t0 < 1e-4 ? t0*(.5 - t0*(1./6 - t0/24)) : 1 - e/t0, mean = I + (So - I)*gg; I += (So - I)*e; sum += mean*h; if (td) td->v[(2*(size_t)q + d)*na*ns + a*ns + b] = mean; }
        if (segI) (*segI)[(2*(size_t)q + d)*na + a] = sum/len;
        m.J[c] += ln.wd*sum; m.net[d ? g.xb : g.xf][c] += ln.wd*I; m.net[d ? g.xf : g.xb][c] -= ln.wd*Iin; }
      if (d == 0) R.esc[l*na + a] = I; } } });
  for (auto &x : th) x.join(); R.J.assign(nc, 0.0); for (auto &x : R.net) x.assign(nc, 0.0);
  for (auto &m : T) for (size_t c = 0; c < nc; ++c) { R.J[c] += m.J[c]; for (int f = 0; f < 6; ++f) R.net[f][c] += m.net[f][c]; }
  std::vector<double> V(nc, 0.0); for (auto &l : S.ln) for (int s = l.s0; s < l.s0 + l.ns; ++s) V[((size_t)S.sg[s].i*M.n2 + S.sg[s].j)*M.n3] += 2*l.wd*S.wl[s];   // (the sampled volume, as deg 0)
  for (size_t b = 0; b < nc; b += M.n3) for (int k = M.n3 - 1; k >= 0; --k) V[b+k] = V[b];
  if (sym) for (size_t b = 0; b < nc; b += M.n3) { auto fold = [&](std::vector<double> &x) { double s = 0; for (int k = 0; k < M.n3; ++k) s += x[b+k]; for (int k = 0; k < M.n3; ++k) x[b+k] = s; }; fold(R.J); for (auto &x : R.net) fold(x); }
  for (size_t c = 0; c < nc; ++c) R.J[c] /= V[c]; return R; }
struct Err { double j, f, jm; size_t cj, cf; };
Err Cmp(const Case &C, const Mom &a, const Mom &b, int i0, int i1, std::function<bool(int,int,int)> sel = nullptr) {   // max |dJ|/J, max net flux error over faces / (largest flux of that kind of face), mean |dJ|/J
  const Mesh &M = C.M; Err e{0, 0, 0, 0, 0}; double mx = 0, n = 0; for (int p = 0; p < 2; ++p) for (int i = i0; i < i1; ++i) for (int j = 0; j < M.n2; ++j) for (int k = 0; k < M.n3; ++k) { if (sel && !sel(i,j,k)) continue; const size_t c = ((size_t)i*M.n2 + j)*M.n3 + k;
    for (int f = 0; f < 6; ++f) { if (!p) mx = std::max(mx, fabs(b.net[f][c])); else { const double x = fabs(a.net[f][c] - b.net[f][c])/(mx + 1e-300); if (x > e.f) { e.f = x; e.cf = c; } } }
    if (p) { const double x = fabs(a.J[c] - b.J[c])/(fabs(b.J[c]) + 1e-300); e.jm += x; ++n; if (x > e.j) { e.j = x; e.cj = c; } } } e.jm /= n; return e; }
const char *OK(bool x) { return x ? "pass" : "FAIL"; }
void Neg(const Case &C, const std::function<void(int,int,int,double*)> &f, const char *nm) {   // S at the crossings by the kernel's rule (its own gd), on the host
  const Dat &D = C.D; const Mesh &M = C.M; auto cs = Kokkos::create_mirror_view_and_copy(HS(), D.cs); auto gd = Kokkos::create_mirror_view_and_copy(HS(), D.gd); (void)f; long n = 0, ncell = 0, tot = 0; double mn = 0; std::vector<char> hit(cs.extent(0), 0);
  double Smx = 0; for (size_t c = 0; c < cs.extent(0); ++c) Smx = std::max(Smx, (double)cs(c).b);
  auto side = [&](const Seg &g, size_t c, int z) { return (double)cs(c).b + g.xi[z]*(double)gd(c).a + g.xi[z+1]*(double)gd(c).b + g.xi[z+2]*(double)gd(c).c; };
  for (auto &l : C.S.ln) for (int a = 0; a < M.n3; ++a) for (int s = l.s0; s < l.s0 + l.ns; ++s) { auto id = [&](const Seg &g) { return ((size_t)g.i*M.n2 + g.j)*M.n3 + (g.dk + a)%M.n3; }; const Seg &g = C.S.sg[s]; const size_t c = id(g); double S1 = side(g, c, 3);
    if (s + 1 < l.s0 + l.ns) { const Seg &h = C.S.sg[s+1]; const size_t c2 = id(h); S1 = (cs(c).a*S1 + cs(c2).a*side(h, c2, 0))/(cs(c).a + cs(c2).a); } ++tot; if (S1 < 0) { ++n; hit[c] = 1; mn = std::min(mn, S1/Smx); } }
  for (char x : hit) ncell += x; printf("    NEG %s: S < 0 at %ld of %ld crossings, in %ld of %zu cells, least S / largest S %.3g  %s\n", nm, n, tot, ncell, hit.size(), mn, OK(n == 0)); }

void Doppler() {
  const int n1 = 32; const double r0 = 200; Case C = Make(n1, 16, 4, r0); printf("== 1a Doppler (cells 32 x 16 x 4, r0/dr 200)\n");
  for (int dir = 0; dir < 4; ++dir) for (double b : {1e-3, 1e-2, 0.1}) for (double t : {0.01, 1.0, 30.0}) {   // dir 3: v_r from 0 to b (gradient)
    auto beta = [=](double r, double *v) { v[0] = v[1] = v[2] = 0; if (dir < 3) v[dir] = b; else v[0] = b*(r - r0)/n1; };
    auto f = [&](int i, int, int, double *v) { v[0] = t; v[1] = 1; beta(r0 + i + .5, v + 2); };
    Fun F = [&](const Pt &P, double &ch, double &S) { double v[3]; beta(P.r, v); const double G = (1 - P.mu*v[0] - P.nt*v[1] - P.np*v[2])/sqrt(1 - v[0]*v[0] - v[1]*v[1] - v[2]*v[2]); ch = t*G; S = 1/(G*G*G*G); };
    Load(C, f, 0, 0); Mom R = Ref(C, F, 32, true, 0, 0); const int lo = t > 1 ? 4 : 0, hi = t > 1 ? n1 - 4 : n1;
    // flux error in units of (4/3) beta J A, face by face (dir 3: of the largest flux)
    for (int fl : {2, 3}) { Run(C.D, fl); Mom K = Get(C, fl); double ej = 0, ef = 0, adv = 0, mx = 0, fr = 0, rr = 0; for (int p = 0; p < 2; ++p) for (int i = lo; i < hi; ++i) for (int j = 0; j < 16; ++j) { const size_t c = ((size_t)i*16 + j)*4; const double A = 4*M_PI; ej = std::max(ej, fabs(K.J[c]/R.J[c] - 1));
          for (int q = 0; q < 6; ++q) { if (!p) mx = std::max(mx, fabs(R.net[q][c])); const double x = fabs(K.net[q][c] - R.net[q][c]); const double nrm = dir < 3 ? 4./3*b*R.J[c]*A*pow(C.M.rf[i]/r0, 2) : mx; if (p) ef = std::max(ef, x/nrm); } if (i == n1/2 && !p) { const int q = dir < 3 ? 2*dir + 1 : 1; fr += R.net[q][c]/16; adv += K.net[q][c]/16; rr += R.J[c]/16; } }
      printf("  %s beta %-5g chi dr %-5g %-6s: max dJ/J %.2e  flux error %.2e%s | mid-shell mean net flux ref %.5e kernel %.5e, J ref %.7f  %s\n", dir == 0 ? "uniform v_r " : dir == 1 ? "uniform v_th" : dir == 2 ? "uniform v_ph" : "gradient v_r", b, t, fl == 2 ? "flat" : "linear", ej, ef, dir < 3 ? " of 4/3 beta J" : " of max flux", fr, adv, rr, OK(ej <= (dir < 3 ? 1e-4 : 1e-3) && ef <= (dir < 3 ? 1e-3 : 1e-2))); } fflush(stdout); } }

void Time() {
  const int n1 = 48; Case C = Make(n1, 8, 2, 200); const Mesh &M = C.M; Dat &D = C.D; const auto &S = C.S; const double g = 1 - 1/sqrt(2.), ff = (1 - g)/g; const size_t nq = 2*S.sg.size()*M.n3; const double tol = sizeof(RF) == 4 ? 1e-5 : 1e-12;
  printf("== 1b time term (cells 48 x 8 x 2, r0/dr 200; front from the cut at t = 0; c = 1)\n");
  for (double chi : {1e-12, 0.05}) for (double cdt : {0.25, 1.0, 4.0}) for (int sd = 0; sd < 2; ++sd) for (int fl : {4, 5}) { const int nstep = (int)(24/cdt); const double q = 1/(cdt*(sd ? g : 1.0));
    Load(C, [&](int, int, int, double *v) { v[0] = chi; v[1] = 0; }, 0, 1); Kokkos::deep_copy(D.qm, RF(0)); D.tq = q; Fun F = [&](const Pt &, double &ch, double &So) { ch = chi; So = 0; }; Old tc{1, q, {}}, tf{32, q, {}}; std::vector<double> sc, sf; Mom R, R1; Mom K; long clip = 0; double bal = 0, amt = 0, Jo_tot = 0, led = 0, ledmax = 0; auto qm = D.qm; View<RF*> In("In", nq); std::vector<double> Jold(D.nc*D.nL, 0.0), ledc(D.nc*D.nL, 0.0);
    auto combine = [&](Old &x, const std::vector<double> &o) { for (size_t a = 0; a < x.v.size(); ++a) x.v[a] = std::max(0.0, o[a] + ff*(x.v[a] - o[a])); };
    const std::vector<double> &Vt = D.Vt; auto V = std::vector<double>(D.nc*D.nL); { std::vector<double> W(D.nc, 0.0); for (auto &l : S.ln) for (int s = l.s0; s < l.s0 + l.ns; ++s) W[(size_t)S.sg[s].i*M.n2 + S.sg[s].j] += 2*l.wd*S.wl[s]; for (size_t c = 0; c < V.size(); ++c) V[c] = W[c/D.nL]; } (void)Vt;
    for (int n = 0; n < nstep; ++n) { std::vector<double> o1 = tc.v, o2 = tf.v; if (o1.empty()) { o1.assign(2*S.sg.size(), 0.0); o2.assign(2*S.sg.size()*32, 0.0); } Kokkos::deep_copy(In, qm); std::vector<double> J0 = Jold; std::vector<double> net0(V.size(), 0.0), J1;
      for (int st = 0; st <= sd; ++st) { std::vector<double> Jq(V.size()); // J of the vector the stage starts from
        if (st) { long c1 = 0; Kokkos::parallel_reduce("st", nq, KOKKOS_LAMBDA(const size_t a, long &z) { RF v = In(a) + RF(ff)*(qm(a) - In(a)); if (v < 0) { v = 0; ++z; } qm(a) = v; }, c1); clip += c1; combine(tc, o1); combine(tf, o2); }
        { auto h = Kokkos::create_mirror_view_and_copy(HS(), qm); std::fill(Jq.begin(), Jq.end(), 0.0); for (auto &l : S.ln) for (int s = l.s0; s < l.s0 + l.ns; ++s) for (int d = 0; d < 2; ++d) for (int a = 0; a < M.n3; ++a) { const Seg &x = S.sg[s]; Jq[((size_t)x.i*M.n2 + x.j)*M.n3 + (x.dk + a)%M.n3] += l.wd*S.wl[s]*h((size_t)(2*s + d)*M.n3 + a); } }
        Run(D, fl); K = Get(C, fl); R1 = Ref(C, F, 1, true, 0, 1, &tc, &sc); R = Ref(C, F, 32, true, 0, 1, &tf, &sf);
        for (size_t c = 0; c < V.size(); ++c) { double out = 0, big = 0; for (int f = 0; f < 6; ++f) out += K.net[f][c]; big = V[c]*(q + chi)*(K.J[c]) + fabs(q*Jq[c]) + 1e-6; const double r = out + chi*V[c]*K.J[c] + q*(V[c]*K.J[c] - Jq[c]); bal = std::max(bal, fabs(r)/big);
          const double w = sd ? (st ? g : 1 - g) : 1.0; ledc[c] += cdt*w*(out + chi*V[c]*K.J[c]); } Jold = K.J; } }
    double tot = 0; for (size_t c = 0; c < V.size(); ++c) { led += ledc[c] + V[c]*K.J[c]; tot += V[c]*K.J[c]; } (void)amt; (void)Jo_tot; (void)ledmax;
    // along core line lanes: position X = sum I l, width; kernel (qm), its own discrete solution, exact in space
    auto h = Kokkos::create_mirror_view_and_copy(HS(), qm); double dk = 0, X[3] = {0, 0, 0}, W[3] = {0, 0, 0}, mq = 0; int nl = 0; double mxI = 0, mnI = 0;
    for (auto &l : S.ln) { double s0 = 0, m0[3] = {0, 0, 0}, m1[3] = {0, 0, 0}; for (int s = l.s0; s < l.s0 + l.ns; ++s) { const double e = S.wl[s]; for (int d = 0; d < 2; ++d) dk = std::max(dk, fabs(h((size_t)(2*s + d)*M.n3) - sc[2*(size_t)s + d])); mxI = std::max(mxI, (double)h((size_t)2*s*M.n3)); mnI = std::min(mnI, (double)h((size_t)2*s*M.n3)); const double v[3] = {(double)h((size_t)2*s*M.n3), sc[2*(size_t)s], sf[2*(size_t)s]}; for (int a = 0; a < 3; ++a) { m0[a] += v[a]*e; m1[a] += 2*v[a]*e*(s0 + .5*e); } if (chi < 1e-6 && l.core) { double x = q*(s0 + .5*e), t = exp(-x), su = 0; if (!sd) { for (int k = 0; k < nstep; ++k) { su += t; t *= x/(k + 1); } if (e < .3) mq = std::max(mq, fabs(sf[2*(size_t)s] - su)); } } s0 += e; }
      if (l.core && s0 > 60) { ++nl; for (int a = 0; a < 3; ++a) { X[a] += m0[a]; W[a] += sqrt(std::max(0.0, m1[a] - m0[a]*m0[a])); } } }
    for (int a = 0; a < 3; ++a) { X[a] /= std::max(nl, 1); W[a] /= std::max(nl, 1); } Err e = Cmp(C, K, R1, 0, n1), ex = Cmp(C, K, R, 0, 24);
    printf("  front chi %-5g c dt %-4g %-6s %-6s: |I - own discrete| max %.2e%s | ct 24: position kernel %.4f own %.4f exact-in-space %.4f; width %.3f %.3f %.3f (%d lines) | min %.1e max I %.4f | balance %.2e ledger %.2e of the stored light, clipped %ld | against exact-in-space r < ct: J max %.2e mean %.2e flux %.2e | own flux %.2e%s%s\n", chi, cdt, sd ? "sdirk2" : "BE", fl == 4 ? "flat" : "linear",
      dk, fl == 4 ? (dk < tol ? " pass" : " FAIL") : "", X[0], X[1], X[2], W[0], W[1], W[2], nl, mnI, mxI, bal, fabs(led)/tot, clip, ex.j, ex.jm, ex.f, e.f, bal < tol ? " balance pass" : " balance FAIL", mq > 0 ? (" (Q(n,x) check " + std::to_string(mq) + ")").c_str() : ""); fflush(stdout); }
  // approach to the steady state, structured: chi and S vary with r and theta
  for (double t : {0.1, 1.0, 10.0}) for (double cdt : {1.0, 100.0}) for (int fl : {4, 5}) { auto f = [&](int i, int j, int, double *v) { v[0] = t*exp(-0.1*(i - 24))*(1 + .5*sin(2*M_PI*(j + .5)/M.n2)); v[1] = exp(-0.05*i)*(1 + .3*cos(2*M_PI*(j + .5)/M.n2)); };
    Load(C, f, 0, 1); D.tq = 0; Run(D, fl & 1); Mom s0 = Get(C, fl & 1); Kokkos::deep_copy(D.qm, RF(0)); D.tq = 1/cdt; const int ns = cdt > 10 ? 400 : 4000; Mom p; for (int n = 0; n < ns; ++n) { if (n == ns - 1) p = Get(C, fl); Run(D, fl); } Mom s1 = Get(C, fl); Err a = Cmp(C, s1, s0, 0, n1), b = Cmp(C, s1, p, 0, n1);
    printf("  settled, chi dr ~ %-4g c dt %-4g %-6s: against the static answer J max %.2e mean %.2e flux %.2e (last step's change %.1e)  %s\n", t, cdt, fl == 4 ? "flat" : "linear", a.j, a.jm, a.f, b.j, OK(a.j < 1e-3 && a.f < 1e-3)); fflush(stdout); } }

void Front() {   // chi falls by X over a width of w cells at shell 16, S = T^4 falls by Q with it
  printf("== 1c chi and S front (32 radial cells x 8 x 2)\n"); for (int ref : {1, 2, 4}) { const int n1 = 32*ref; const double r0 = 200*ref; Case C = Make(n1, 8, 2, r0);
    for (double X : {10., 100., 1000.}) for (double Q : {2., 10., 100.}) for (double w : {0.2, 2.0}) for (double t : {0.1, 10., 1000.}) { if (ref > 1 && (w < 1 || Q > 10)) continue;   // t: chi dr below the front (coarse cells)
      auto h = [=](double x) { return 0.5*(1 + tanh((x/ref - 16)/w)); }; auto ch = [=](double x) { return t/ref*pow(X, -h(x)); }; auto So = [=](double x) { return pow(Q, -h(x))*(1 - .01*x/ref); };
      auto f = [&](int i, int, int, double *v) { double a = 0, b = 0; for (int q = 0; q < 64; ++q) { a += ch(i + (q + .5)/64)/64; b += So(i + (q + .5)/64)/64; } v[0] = a; v[1] = b; }; Fun F = [&](const Pt &P, double &c, double &s) { c = ch(P.r - r0); s = So(P.r - r0); };
      Load(C, f, 0, 1); Mom R = Ref(C, F, 128, true, 0, 1); char nm[128];
      for (int fl : {0, 1}) { Run(C.D, fl); Mom K = Get(C, fl); Err e = Cmp(C, K, R, 0, n1); const size_t a = (size_t)(n1 - 1)*8*2; double fk = 0, fr = 0, jn = 0; for (int j = 0; j < 16; ++j) { fk += K.net[1][a+j]; fr += R.net[1][a+j]; } for (double x : K.J) jn = std::min(jn, x);
        snprintf(nm, 128, "x%d chi/%g S/%g w %g chi dr %g", ref, X, Q, w, t); printf("  %-38s %-6s: J max %.2e (shell %zu) mean %.2e, flux max %.2e (shell %zu), light out of the top %.4f%s  %s\n", nm, fl ? "linear" : "flat", e.j, e.cj/16, e.jm, e.f, e.cf/16, fk/fr, jn < 0 ? " J<0" : "", OK(e.j < .05 && e.f < .05)); if (fl) Neg(C, f, nm); } fflush(stdout); } } }

void Wall() {   // a body of opaque cells in thin gas; reference: the staircase of cells itself, exact on every line
  printf("== 1c opaque body beside thin gas (24 x 24 x 2 cells)\n"); Case C = Make(24, 24, 2, 100); const Mesh &M = C.M;
  const char *G[] = {"half space r", "one cell thick r", "one cell thick theta", "half space oblique", "two cells oblique", "one cell r, gas/10 above"};
  for (int hot = 1; hot >= 0; --hot) for (int g = 0; g < 6; ++g) for (double t : {.3, 3., 30., 1000.}) for (double X : {1e2, 1e4, 1e8}) {
    auto in = [=](int i, int j) { switch (g) { case 0: return i < 12; case 1: case 5: return i == 12; case 2: return j == 12; case 3: return i + abs(j - 12) < 14; default: { const int d = i + abs(j - 12); return d == 16 || d == 17; } } };
    auto f = [&](int i, int j, int, double *v) { const bool b = in(i, j); v[0] = b ? t : t/X*(g == 5 && i > 12 ? .1 : 1); v[1] = (b == (hot == 1)) ? 1 : 1e-6; };
    Fun F = [&](const Pt &P, double &c, double &s) { double v[5]; f(P.i, P.j, P.k, v); c = v[0]; s = v[1]; };
    Load(C, f, 0, 0); Mom R = Ref(C, F, 1, true, 0, 0); Run(C.D, 0); Mom K0 = Get(C, 0); Err e0 = Cmp(C, K0, R, 0, 24); Run(C.D, 1); Mom K = Get(C, 1);
    // emergent light of every line that meets the body: q (light - S at the top) + the kernel's S there
    auto q = Kokkos::create_mirror_view_and_copy(HS(), C.D.q); auto gd = Kokkos::create_mirror_view_and_copy(HS(), C.D.gd); auto cs = Kokkos::create_mirror_view_and_copy(HS(), C.D.cs); double w = 0, dm = 0, mx = 0, sr = 0, sk = 0;
    for (size_t l = 0; l < C.S.ln.size(); ++l) { const Line &L = C.S.ln[l]; bool m = false; for (int s = L.s0; s < L.s0 + L.ns; ++s) m = m || in(C.S.sg[s].i, C.S.sg[s].j); if (!m) continue; const int s = L.s0 + L.ns - 1; const Seg &x = C.S.sg[s]; const size_t c = ((size_t)x.i*M.n2 + x.j)*M.n3 + x.dk%M.n3; const double wq = L.wd/C.D.w;
      (void)c; (void)gd; (void)cs; const double I = q((size_t)2*s*M.n3).b/wq, Ie = R.esc[l];   // the top's q holds light out - light in (0): trk_ker Walk, dir 1
      if (!L.core) continue; w += L.wd; dm += L.wd*fabs(I - Ie); sr += L.wd*Ie; sk += L.wd*I; mx = std::max(mx, fabs(I - Ie)); }
    auto body = [&](int i, int j, int) { return in(i, j); }; auto gas = [&](int i, int j, int) { return !in(i, j); }; Err eb = Cmp(C, K, R, 0, 24, body), eg = Cmp(C, K, R, 0, 24, gas); double fs = 0, fr = 0, fa = 0, jb = 0, jr = 0, ga = 0, gr = 0;   // net light over the body's surface
    for (int i = 0; i < 24; ++i) for (int j = 0; j < 24; ++j) { const size_t c = ((size_t)i*24 + j)*2; if (!in(i, j)) { ga += fabs(K.J[c] - R.J[c]); gr += R.J[c]; continue; } jb += fabs(K.J[c] - R.J[c]); jr += R.J[c]; auto fc = [&](int fq, bool nb) { if (nb) return; fs += K.net[fq][c]; fr += R.net[fq][c]; fa = std::max(fa, fabs(K.net[fq][c]/R.net[fq][c] - 1)); }; if (i) fc(0, in(i-1, j)); if (i < 23) fc(1, in(i+1, j)); fc(2, in(i, (j+23)%24)); fc(3, in(i, (j+1)%24)); }
    double ajb = 0, ajg = 0, aef = 0, mJ = 0; for (int i = 0; i < 24; ++i) for (int j = 0; j < 24; ++j) { const size_t c = ((size_t)i*24 + j)*2; double &y = in(i, j) ? ajb : ajg; y = std::max(y, fabs(K.J[c] - R.J[c])); mJ = std::min(mJ, K.J[c]); for (int f = 0; f < 6; ++f) aef = std::max(aef, fabs(K.net[f][c] - R.net[f][c])/(M_PI*pow(M.rf[i]/M.rf[0], 2))); }
    char nm[128]; snprintf(nm, 128, "%s %s chi dr %g ratio %g", hot ? "hot body" : "cold body", G[g], t, X); printf("  %-58s: emergent sum %.4f mean |dI|/I %.2e max dI %.3f | body J mean err %.2e max %.2e | gas J mean err %.2e max %.2e | body net flux %.4f worst face %.2e | of the hot S: body dJ %.1e gas dJ %.1e flux/pi %.1e least J %.1e | flat J %.1e flux %.1e  %s\n", nm, sk/sr, dm/sr, mx, jb/jr, eb.j, ga/gr, eg.j, fs/fr, fa, ajb, ajg, aef, mJ, e0.j, e0.f, OK(dm/sr < .02 && jb/jr < .05 && ga/gr < .05 && fabs(fs/fr - 1) < .05));
    Neg(C, f, nm); fflush(stdout); } }
int main(int argc, char **argv) { Kokkos::ScopeGuard sg_(argc, argv); { std::string w = argc > 1 ? argv[1] : "all"; if (argc > 4) { NC = atoi(argv[2]); NP = atoi(argv[3]); NT = atoi(argv[4]); } printf("trk_ver %s set %d %d %d real %zu\n", w.c_str(), NC, NP, NT, sizeof(RF));
  if (w == "dop" || w == "all") Doppler(); if (w == "time" || w == "all") Time(); if (w == "front" || w == "all") Front(); if (w == "wall" || w == "all") Wall(); printf("END\n"); } return 0; }
