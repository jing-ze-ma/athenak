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
  case 5: Pass<5>(D); break; case 6: Pass<6>(D); break; case 7: Pass<7>(D); break; case 9: Pass<9>(D); break; case 16: Pass<16, BIN>(D); break; case 17: Pass<17, BIN>(D); break; case 18: Pass<18, BIN>(D); break; case 19: Pass<19, BIN>(D); break; default: printf("flag\n"); exit(1); } Ex().fence(); }
Mom Get(const Case &C, int fl) {
  const Dat &D = C.D; const Mesh &M = C.M; auto U = Kokkos::create_mirror_view_and_copy(HS(), D.U); auto B = Kokkos::create_mirror_view_and_copy(HS(), D.bin); const size_t nc = D.nc*D.nL; Mom m; m.J.resize(nc); for (auto &x : m.net) x.resize(nc);
  std::vector<double> tin((size_t)M.n2, 0.0); if (!(fl & 1)) for (auto &l : C.S.ln) for (int e = 0; e < 2; ++e) { const Seg &g = C.S.sg[e ? l.s0 + l.ns - 1 : l.s0]; if ((e ? g.xf : g.xb) == 1 && g.i == M.n1 - 1) tin[g.j] += l.wd*D.top; }
  auto at = [&](int i, int j, int k) { return ((size_t)i*M.n2 + (j + M.n2)%M.n2)*M.n3 + (k + M.n3)%M.n3; };
  for (int i = 0; i < M.n1; ++i) for (int j = 0; j < M.n2; ++j) for (int k = 0; k < M.n3; ++k) { const size_t c = at(i,j,k); m.J[c] = U(0,c);
    m.net[0][c] = U(6,c) - (i ? U(7,at(i-1,j,k)) : B((size_t)j*M.n3 + k)); m.net[1][c] = U(7,c) - (i < M.n1-1 ? U(6,at(i+1,j,k)) : tin[j]);
    m.net[2][c] = U(8,c) - U(9,at(i,j-1,k)); m.net[3][c] = U(9,c) - U(8,at(i,j+1,k)); m.net[4][c] = U(10,c) - U(11,at(i,j,k-1)); m.net[5][c] = U(11,c) - U(10,at(i,j,k+1)); }
  return m; }
// the reference: phi lanes 0..na-1 (na = 1: a state without phi structure, copied to all k).  old, now: light of the parts (time term), q = 1/(c dt)
bool LREF = false;   // reference with S linear in each part (static cases): converged also where a part is thick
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
          if (LREF && !td) { auto pt = [&](double y, double &ch, double &So) { Pt W = P; W.r = sqrt(p2 + y*y); W.mu = sg*y/W.r; W.x = W.r - M.rf[g.i]; F(W, ch, So); }; double ca, Sa, cb, Sb; pt(zz - sg*.5*h, ca, Sa); pt(zz + sg*.5*h, cb, Sb);
            const double t0 = .5*(ca + cb)*h, e = -expm1(-t0), gg = t0 < 1e-3 ? t0*(.5 - t0*(1./6 - t0/24)) : 1 - e/t0, hh = t0 < 1e-3 ? .5 - t0/6 + t0*t0/24 : gg/t0, D0 = I - Sa, dS = Sb - Sa;   // I - S: decays, less dS/dtau
            const double mean = .5*(Sa + Sb) + D0*(1 - gg) - dS*hh; I = Sb + D0*(1 - e) - dS*(1 - gg); sum += mean*h; continue; }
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

void DopGrad() {
  const int n1 = 32; const double r0 = 200; Case C = Make(n1, 16, 4, r0); printf("== 1a moving gas with a gradient of S (S = exp(-.03 x) along r; limit as uniform velocity: 1e-3 of 4/3 beta J)\n");
  for (int lat = 0; lat < 2; ++lat) for (double b : {0.0, 1e-3, 1e-2, 0.1}) for (double t : {1.0, 30.0, 1000.0}) { auto So = [=](double r) { return exp(-.03*(r - r0)); };
    auto f = [&](int i, int, int, double *v) { v[0] = t; v[1] = So(r0 + i + .5); v[2] = lat ? 0 : b; v[3] = lat ? b : 0; v[4] = 0; };
    Fun F = [&](const Pt &P, double &ch, double &S) { const double G = (1 - b*(lat ? P.nt : P.mu))/sqrt(1 - b*b); ch = t*G; S = So(P.r)/(G*G*G*G); };
    Load(C, f, 0, 0); LREF = true; Mom R = Ref(C, F, 32, true, 0, 0), Rc = Ref(C, F, 16, true, 0, 0); LREF = false; { double x = 0; for (int i = 4; i < n1 - 4; ++i) for (int j = 0; j < 16; ++j) { const size_t c = ((size_t)i*16 + j)*4; for (int q : {1, 3}) x = std::max(x, fabs(R.net[q][c] - Rc.net[q][c])/(4*M_PI*R.J[c]*pow(C.M.rf[i]/r0, 2))); } printf("  reference 16 -> 32 parts: flux/J changes %.1e\n", x); }
    for (int fl : {2, 3}) { Run(C.D, fl); Mom K = Get(C, fl); double ej = 0, ef[2] = {0, 0}, kd = 0, rd = 0; for (int i = 4; i < n1 - 4; ++i) for (int j = 0; j < 16; ++j) { const size_t c = ((size_t)i*16 + j)*4; ej = std::max(ej, fabs(K.J[c]/R.J[c] - 1)); const double A = 4*M_PI*R.J[c]*pow(C.M.rf[i]/r0, 2); ef[0] = std::max(ef[0], fabs(K.net[1][c] - R.net[1][c])/A); ef[1] = std::max(ef[1], fabs(K.net[3][c] - R.net[3][c])/A); if (i == n1/2) { kd += K.net[1][c]/A/16; rd += R.net[1][c]/A/16; } }
      const double dif = .01/t, lim = b > 0 ? 1e-3*4/3*b : .05*dif;
      printf("  v_%s beta %-5g chi dr %-5g %-6s: max dJ/J %.2e  flux error / J: r %.2e theta %.2e (diffusion flux %.1e) | mean r flux/J ref %.6e kernel %.6e  %s\n", lat ? "th" : "r ", b, t, fl == 2 ? "flat" : "linear", ej, ef[0], ef[1], dif, rd, kd, fl == 2 ? "(flat: no limit)" : OK(ej <= 1e-4 + (b == 0) && std::max(ef[0], ef[1]) <= std::max(lim, .05*dif))); } fflush(stdout); } }
void Time() {   // old light per crossing (TD) or in the author's direction bins (TB); the reference keeps it per crossing
  const int n1 = 48; Case C = Make(n1, 8, 2, 200); const Mesh &M = C.M; Dat &D = C.D; const auto &S = C.S; const double g = 1 - 1/sqrt(2.), ff = (1 - g)/g; const size_t nq = 2*S.sg.size()*M.n3, nbn = D.nrow*D.nL, nc = D.nc*D.nL; const double tol = sizeof(RF) == 4 ? 1e-5 : 1e-12;
  D.bo_ = View<RF*>("bo", nbn); D.bn = View<RF*>("bn", nbn); std::vector<double> V(nc); { std::vector<double> W(D.nc, 0.0); for (auto &l : S.ln) for (int s = l.s0; s < l.s0 + l.ns; ++s) W[(size_t)S.sg[s].i*M.n2 + S.sg[s].j] += 2*l.wd*S.wl[s]; for (size_t c = 0; c < nc; ++c) V[c] = W[c/D.nL]; }
  auto ro = Kokkos::create_mirror_view_and_copy(HS(), D.ro); auto row = Kokkos::create_mirror_view_and_copy(HS(), D.row); auto wi = Kokkos::create_mirror_view_and_copy(HS(), D.wi);
  auto oldJ = [&](bool tb) { std::vector<double> J(nc, 0.0); if (tb) { auto h = Kokkos::create_mirror_view_and_copy(HS(), D.bo_); for (size_t c = 0; c < D.nc; ++c) for (unsigned r = ro(c); r < ro(c+1); ++r) for (int L = 0; L < D.nL; ++L) J[c*D.nL + L] += V[c*D.nL]*h((size_t)(row(r).tg >> 1)*D.nL + L)/wi(row(r).tg >> 1); }
    else { auto h = Kokkos::create_mirror_view_and_copy(HS(), D.qm); for (auto &l : S.ln) for (int s = l.s0; s < l.s0 + l.ns; ++s) for (int d = 0; d < 2; ++d) for (int a = 0; a < M.n3; ++a) { const Seg &x = S.sg[s]; J[((size_t)x.i*M.n2 + x.j)*M.n3 + (x.dk + a)%M.n3] += l.wd*S.wl[s]*h((size_t)(2*s + d)*M.n3 + a); } } return J; };   // V x mean old light
  printf("== 1b time term (cells 48 x 8 x 2, r0/dr 200; light from the cut switched on (off) at t = 0; c = 1)\n");
  for (int off = 0; off < 2; ++off) for (double chi : {1e-12, 0.05}) for (double cdt : {0.25, 1.0, 4.0}) for (int sd = 0; sd < 2; ++sd) for (int fl : {4, 5, 16, 17}) { if (off && (cdt == 1.0 || chi > 1e-6)) continue; const bool tb = fl & TB; const int nstep = (int)(24/cdt); const double q = 1/(cdt*(sd ? g : 1.0)), cut = off ? 0 : 1;
    auto f = [&](int, int, int, double *v) { v[0] = chi; v[1] = 0; }; Fun F = [&](const Pt &, double &ch, double &So) { ch = chi; So = 0; }; Old tc{1, q, {}}, tf{32, q, {}};
    Load(C, f, 0, 1); D.tq = 0; std::vector<double> sc; Kokkos::deep_copy(D.qm, RF(0)); Kokkos::deep_copy(D.bo_, RF(0)); std::vector<double> J0(nc, 0.0);
    if (off) { if (tb) { Run(D, 17); std::swap(D.bo_, D.bn); } else Run(D, 4); J0 = Get(C, 5).J; Old z1{1, 0, {}}, z2{32, 0, {}}; tc.q = tf.q = 0; Ref(C, F, 1, true, 0, 1, &tc); Ref(C, F, 32, true, 0, 1, &tf); tc.q = tf.q = q; }
    else { tc.v.assign(2*S.sg.size(), 0.0); tf.v.assign(2*S.sg.size()*32, 0.0); }
    Load(C, f, 0, cut); D.tq = q; Mom R, R1, K; double bal = 0, mn = 0; std::vector<double> led(nc, 0.0);
    auto comb = [&](Old &x, const std::vector<double> &o) { for (size_t a = 0; a < x.v.size(); ++a) x.v[a] = o[a] + ff*(x.v[a] - o[a]); };   // (no clip, as the kernel's OldStage2)
    for (int n = 0; n < nstep; ++n) { const auto o1 = tc.v, o2 = tf.v; View<RF*> In("In", nq); Kokkos::deep_copy(In, D.qm);
      for (int st = 0; st <= sd; ++st) { if (st) { auto qm = D.qm; if (tb) { OldStage2(D.bo_, D.bn); } else Kokkos::parallel_for("st", nq, KOKKOS_LAMBDA(const size_t a) { qm(a) = In(a) + RF(ff)*(qm(a) - In(a)); }); comb(tc, o1); comb(tf, o2); }
        const auto Jq = oldJ(tb); Run(D, fl); K = Get(C, fl); if (tb) std::swap(D.bo_, D.bn);   // bo_: the newest light, bn: the one before
        R1 = Ref(C, F, 1, true, 0, cut, &tc, &sc); R = Ref(C, F, 32, true, 0, cut, &tf);
        for (size_t c = 0; c < nc; ++c) { double out = 0; for (int e = 0; e < 6; ++e) out += K.net[e][c]; const double r = out + chi*V[c]*K.J[c] + q*(V[c]*K.J[c] - Jq[c]), big = V[c]*(q + chi)*fabs(K.J[c]) + fabs(q*Jq[c]) + 1e-6; bal = std::max(bal, fabs(r)/big); led[c] += cdt*(sd ? (st ? g : 1 - g) : 1.0)*(out + chi*V[c]*K.J[c]); mn = std::min(mn, K.J[c]); } } }
    double Q = 0, tot = 0, tr = 0, t1 = 0, l1 = 0, l2 = 0, l12 = 0; for (size_t c = 0; c < nc; ++c) { Q += led[c] + V[c]*(K.J[c] - J0[c]); tot += V[c]*K.J[c]; tr += V[c]*R.J[c]; t1 += V[c]*R1.J[c]; l1 += V[c]*fabs(K.J[c] - R.J[c]); l2 += V[c]*fabs(R1.J[c] - R.J[c]); l12 += V[c]*fabs(K.J[c] - R1.J[c]); }
    double dk = 0; if (fl == 4) { auto h = Kokkos::create_mirror_view_and_copy(HS(), D.qm); for (size_t a = 0; a < sc.size(); ++a) dk = std::max(dk, fabs(h(a*M.n3) - sc[a])); } Err e = Cmp(C, K, R1, 0, n1), ex = Cmp(C, K, R, 0, n1), e1 = Cmp(C, R1, R, 0, n1);
    // the front: radius where the shell's J is half of the settled one is where the light has got; here the shell means of J / J settled
    printf("  %s chi %-5g c dt %-4g %-6s %-14s: stored light / exact %.6f | L1(J - exact in space) %.2e (flat, per crossing: %.2e) | flux max err %.2e (that: %.2e) | against that: J L1 %.2e flux %.2e%s | balance %.2e ledger %.2e least J %.1e  %s\n", off ? "off" : "on ", chi, cdt, sd ? "sdirk2" : "BE", fl == 4 ? "flat crossing" : fl == 5 ? "linear crossing" : fl == 16 ? "flat bins" : "linear bins", tot/tr, l1/tr, l2/tr, ex.f, e1.f, l12/t1, e.f, fl == 4 ? (" |I - own| " + std::to_string(dk*1e6) + "e-6").c_str() : "", bal, fabs(Q)/(tot + 1e-300), mn, OK(bal < tol && fabs(tot/tr - 1) < (sizeof(RF) == 4 ? 1e-5 : 1e-5) && (fl != 4 || dk < tol))); fflush(stdout); }
  for (double b : {0.0, 0.01}) for (double t : {0.1, 1.0, 10.0}) for (double cdt : {1.0, 10., 100.0}) for (int f0 : {4, 5, 16, 17}) { const int fl = b > 0 ? f0 + 2 : f0; const bool tb = fl & TB; auto f = [&](int i, int j, int, double *v) { v[0] = t*exp(-0.1*(i - 24))*(1 + .5*sin(2*M_PI*(j + .5)/M.n2)); v[1] = exp(-0.05*i)*(1 + .3*cos(2*M_PI*(j + .5)/M.n2)); v[2] = b; v[3] = b*.5; };
    Load(C, f, 0, 1); D.tq = 0; Run(D, fl & 3); Mom s0 = Get(C, fl & 1); Kokkos::deep_copy(D.qm, RF(0)); Kokkos::deep_copy(D.bo_, RF(0)); D.tq = 1/cdt; const int ns = cdt > 5 ? 400 : 3000; Mom p; for (int n = 0; n < ns; ++n) { if (n == ns - 1) p = Get(C, fl); Run(D, fl); if (tb) std::swap(D.bo_, D.bn); } Mom s1 = Get(C, fl); Err a = Cmp(C, s1, s0, 0, n1), c = Cmp(C, s1, p, 0, n1);
    printf("  settled, beta %-4g chi dr ~ %-4g c dt %-4g %-15s: against the static answer J max %.2e mean %.2e flux %.2e (last step's change %.1e)  %s\n", b, t, cdt, f0 == 4 ? "flat crossing" : f0 == 5 ? "linear crossing" : f0 == 16 ? "flat bins" : "linear bins", a.j, a.jm, a.f, c.j, OK(a.j < 1e-3 && a.f < 1e-3)); fflush(stdout); } }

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
  if (w == "dop" || w == "all") { Doppler(); } if (w == "dopg" || w == "all") DopGrad(); if (w == "time" || w == "all") Time(); if (w == "front" || w == "all") Front(); if (w == "wall" || w == "all") Wall(); printf("END\n"); } return 0; }
