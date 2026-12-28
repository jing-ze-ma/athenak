// breakout_ref.cpp: the solver behind ref/flux_breakout.npz (make_breakout_ref.py), written for
// it alone: nothing of the code under test.
// 1-D radiation hydrodynamics, c = 1.  Gas on its own mass shells (Lagrangian),
// lab-frame light: E in shells, f = F/c at their faces, P/E from time-dependent light on
// tangent rays (p = const) that moves exactly one point a step (c dt = ds).
// Everything implicit: SDIRK2 in time, full Newton with a block-tridiagonal solve.
// Each shell books gas energy (heat + its share of its faces' kinetic energy) and light with
// the same exchange, so their sum closes to rounding.
// ver, the exchange with moving gas: 12 the code's (SCHEME.md, Moving media),
// exact for the lab density, 8 without the drag's 2 (v/c)^2, 3 = 12 with relativistic gas,
// 0 the code's before 12-26 (a = v + Dv), 2 none; the others single terms.
// prob, checks of the solver: breakout, pulse, front, ball, atm, edge (flux_edge_short); planar:
// sapir, expo, shock; apulse: advect_pulse's pulse at rest (make_pulse_ref.py).
// usage: breakout_ref ver=12 n=2000 out=NAME [prob=..]; build: make_breakout_ref.py's FLAGS
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <string>
#include <vector>
#include <omp.h>
using std::vector; using std::string;
typedef vector<double> V;
std::map<string,string> kv;
double num(const char *k, double d) {return kv.count(k) ? atof(kv[k].c_str()) : d;}
string str(const char *k, const char *d) {return kv.count(k) ? kv[k] : string(d);}

int N, sph = 1, rays = 1, ver = 0, holdv = 0, holdt = 0, bcout = 0;
double kp, ks, kt, arad, cv = 1.5, c2 = 2.0, r0, rcut, wcut, gam = 5.0/3.0;
V m, rf, vf, ff, E, T, D;              // shells: m E T D; faces 0..N: rf vf ff
double efl = 1e-12;
double hout = 1, gout = 1;             // f(face N)/E(N-1), E(face N)/E(N-1)

inline double area(double r) {return sph ? r*r : 1.0;}
inline double vol(double a, double b) {return sph ? (b - a)*(b*b + a*b + a*a)/3.0 : b - a;}
// gas beyond rcut has left: no light meets it
inline double seen(double r) {return r <= rcut ? 1.0 : std::max(0.0, 1.0 - (r - rcut)/wcut);}
// exchange per unit mass and opacity: energy at rest q0 (light the gas sees less a T^4),
// momentum (ver: above; 3: the gas's own pressure left out of its inertia)
struct Ex {double heat, mom;};     // (heat: gas energy at rest; momentum given to the gas)
inline double rest_e(double e, double p, double f, double b) {
  if (ver == 1 || ver == 3 || ver >= 8) return (e - 2*b*f + b*b*p)/(1 - b*b);
  if (ver == 2) return e;          // no v/c terms (diffusion tests)
  return e*(1 + b*b) + b*b*p - 2*b*f;
}
inline double mom(double e, double p, double f, double b, double bb) {   // bb = a T^4
  if (ver == 1 || ver == 3 || ver == 12) {
    const double g2 = 1/(1 - b*b), g = ver != 1 ? 1.0 : sqrt(g2);   // (3, 12: density at rest rho/g)
    return g*(kt*g2*((1 + b*b)*f - b*(e + p)) + b*kp*(rest_e(e, p, f, b) - bb));
  }
  if (ver >= 8) {                  // the code's final form: a of light at rest, heat by the comoving E; 9: with the factor of F - a E
    const double g2 = 1/(1 - b*b), d = f - b*(e - b*b*p)/(1 + b*b) - b*p;
    return kt*(ver == 9 ? g2*(1 + b*b) : ver == 10 ? g2*sqrt(g2)*(1 + b*b) : 1.0)*d + b*kp*(rest_e(e, p, f, b) - bb)*sqrt(1 - b*b);
  }
  if (ver == 7) return kt*(f - b*(e + p)*(1 - b*b)) + b*kp*(e - bb);   // (A, a of light at rest in the gas)
  if (ver > 3)                     // A with more orders: 4 + b^2 f, 5 + the factor, 6 both
    return kt*(ver == 4 ? 1 : 1 + 1.5*b*b)*((ver == 5 ? 1 : 1 + b*b)*f - b*(e + p)) + b*kp*(e - bb);
  return kt*(f - b*(e + p)) + b*kp*(e - bb);
}
inline double heat(double e, double p, double f, double b, double bb) {
  if (ver == 1 || ver == 3 || ver >= 8) return kp*(rest_e(e, p, f, b) - bb)*(ver == 3 || ver == 12 ? 1 - b*b : sqrt(1 - b*b));
  if (ver == 2) return kp*(e - bb);
  return kp*(e*(1 + 0.5*b*b) + b*b*p - 2*b*f - (1 - 0.5*b*b)*bb);
}

// momentum and kinetic energy of the gas: ver 3 those of relativity
inline double lor(double v) {return ver == 3 ? 1/sqrt(1 - v*v) : 1.0;}
inline double kin(double v) {const double g = lor(v); return v*v*g*g/(1 + g);}

// state of a stage: u[4 i + 0..3] = E_i, T_i, v_{i+1}, f_{i+1}
struct Con {V ev, eg, mv, f, r; double lost;};
struct Work {V r, vo, ar, p, pr, b4, gf, fl, dfl;} W;

// M(u) - g K(u) in c when g > 0 (K the rates), and M(u) with g = 0
void rates(const V &u, const V &rk, const double g, const V &Ds, Con &M, Con &K) {
  Work &w = W;
  w.r[0] = r0; w.ar[0] = area(r0);
  for (int i = 0; i < N; ++i) {w.r[i+1] = rk[i+1] + g*u[4*i+2]; w.ar[i+1] = area(w.r[i+1]);}
  for (int i = 0; i < N; ++i) {
    w.vo[i] = vol(w.r[i], w.r[i+1]);
    const double t = u[4*i+1], rho = m[i]/w.vo[i];
    const double dv = u[4*i+2] - (i ? u[4*i-2] : 0.0);
    w.p[i] = rho*((gam - 1)*cv*t + (dv < 0 && c2 > 0 ? c2*dv*dv : 0.0));
    w.pr[i] = Ds[i]*u[4*i];
    w.b4[i] = arad*t*t*t*std::fabs(t)*seen(0.5*(w.r[i] + w.r[i+1]));
  }
  w.fl[0] = 0; w.gf[0] = 0; w.dfl[0] = 0;
  M.r[0] = r0; K.r[0] = 0; M.mv[0] = K.mv[0] = M.f[0] = K.f[0] = 0;
  for (int i = 0; i < N; ++i) {            // face i + 1
    const int n = i + 1; const bool e = (n == N);
    const double v = u[4*i+2], f = u[4*i+3], mf = e ? 0.5*m[i] : 0.5*(m[i] + m[n]);
    const double vv = e ? 0.5*w.vo[i] : 0.5*(w.vo[i] + w.vo[n]);
    const double ef = e ? gout*u[4*i] : 0.5*(u[4*i] + u[4*n]);
    const double pf = e ? gout*w.pr[i] : 0.5*(w.pr[i] + w.pr[n]);
    const double bf = e ? w.b4[i] : 0.5*(w.b4[i] + w.b4[n]);
    w.gf[n] = seen(w.r[n])*mf*mom(ef, pf, f, v, bf);
    w.fl[n] = w.ar[n]*(f - v*ef);
    w.dfl[n] = e ? 0.0 : w.ar[n]*(w.p[n] - w.p[i]);
    M.r[n] = w.r[n]; K.r[n] = v; M.mv[n] = mf*v*lor(v); K.mv[n] = w.gf[n] - w.dfl[n];
    M.f[n] = f;
    if (e) {K.f[n] = 0; continue;}
    const double fb = i ? u[4*i-1] : 0.0;
    K.f[n] = -w.ar[n]*(w.pr[n] - w.pr[i])/vv - (sph ? (3*pf - ef)/w.r[n] : 0.0) - w.gf[n]/vv
             + v*(u[4*n+3] - fb)/(w.r[n+1] - w.r[i]);
  }
  for (int i = 0; i < N; ++i) {
    const double va = i ? u[4*i-2] : 0.0, vb = u[4*i+2], fa = i ? u[4*i-1] : 0.0;
    const bool e = (i == N - 1);
    const double ma = i ? 0.5*(m[i-1] + m[i]) : 0.0, mb = e ? 0.5*m[i] : 0.5*(m[i] + m[i+1]);
    const double sb = e ? 1.0 : 0.5, b = 0.5*(va + vb);
    const double q = seen(0.5*(w.r[i] + w.r[i+1]))*m[i]*
                     heat(u[4*i], w.pr[i], 0.5*(fa + u[4*i+3]), b, w.b4[i]);
    const double wk = 0.5*va*w.gf[i] + sb*vb*w.gf[i+1];
    M.ev[i] = u[4*i]*w.vo[i];
    K.ev[i] = w.fl[i] - w.fl[i+1] - q - wk;
    M.eg[i] = m[i]*cv*u[4*i+1] + 0.5*ma*kin(va) + sb*mb*kin(vb);
    K.eg[i] = q + wk - w.p[i]*(w.ar[i+1]*vb - w.ar[i]*va) - 0.5*va*w.dfl[i] - sb*vb*w.dfl[i+1];
  }
  M.lost = 0;
  K.lost = w.fl[N] + w.ar[N]*u[4*N-2]*w.p[N-1];
}

void alloc(Con &c) {c.ev.assign(N, 0); c.eg.assign(N, 0); c.mv.assign(N+1, 0);
                    c.f.assign(N+1, 0); c.r.assign(N+1, 0); c.lost = 0;}

// residual: rows E, gas energy, momentum, f of block i
void resid(const V &u, const Con &old, const double g, const V &Ds, const V &v0, const V &t0,
           Con &M, Con &K, V &R) {
  rates(u, old.r, g, Ds, M, K);
  for (int i = 0; i < N; ++i) {
    R[4*i]   = M.ev[i] - old.ev[i] - g*K.ev[i];
    R[4*i+1] = holdt ? u[4*i+1] - t0[i] : M.eg[i] - old.eg[i] - g*K.eg[i];
    R[4*i+2] = holdv ? u[4*i+2] - v0[i+1] : M.mv[i+1] - old.mv[i+1] - g*K.mv[i+1];
    R[4*i+3] = M.f[i+1] - old.f[i+1] - g*K.f[i+1];
  }
  const double b = u[4*N-4], f = u[4*N-1];
  if (bcout == 4) {R[4*N-2] = u[4*N-2]; R[4*N-1] = f; return;}   // (a mirror)
  R[4*N-1] = bcout == 0 ? f - hout*b :          // (light leaves freely: the rays' F/E)
             bcout == 2 ? f - Ds[N-1]*b/(kt*0.5*m[N-1]/W.ar[N]) :   // (E = 0 at the face)
                          f - u[4*N-2]*(1 + Ds[N-1])*b;             // (carried by the gas)
}

// solves A x = -R in place, A block tridiagonal (L, C, U each 16 a row)
bool blocktri(vector<double> &L, V &C, V &U, V &R) {
  for (int i = 0; i < N; ++i) {
    double a[4][9];
    for (int r = 0; r < 4; ++r) {
      for (int c = 0; c < 4; ++c) {a[r][c] = C[16*i+4*r+c]; a[r][4+c] = U[16*i+4*r+c];}
      a[r][8] = -R[4*i+r];
      if (i) for (int c = 0; c < 4; ++c) {
        const double l = L[16*i+4*r+c];
        if (l == 0) continue;
        for (int d = 0; d < 4; ++d) a[r][d] -= l*U[16*(i-1)+4*c+d];
        a[r][8] -= l*R[4*(i-1)+c];
      }
      double s = 0;
      for (int c = 0; c < 4; ++c) s = std::max(s, std::fabs(a[r][c]));
      if (!(s > 0)) return false;
      for (int c = 0; c < 9; ++c) a[r][c] /= s;
    }
    for (int c = 0; c < 4; ++c) {
      int p = c;
      for (int r = c + 1; r < 4; ++r) if (std::fabs(a[r][c]) > std::fabs(a[p][c])) p = r;
      if (p != c) for (int d = 0; d < 9; ++d) std::swap(a[p][d], a[c][d]);
      const double q = 1/a[c][c];
      for (int d = c; d < 9; ++d) a[c][d] *= q;
      for (int r = 0; r < 4; ++r) if (r != c && a[r][c] != 0) {
        const double z = a[r][c];
        for (int d = c; d < 9; ++d) a[r][d] -= z*a[c][d];
      }
    }
    for (int r = 0; r < 4; ++r) {
      for (int c = 0; c < 4; ++c) U[16*i+4*r+c] = a[r][4+c];
      R[4*i+r] = a[r][8];
    }
  }
  for (int i = N - 2; i >= 0; --i)
    for (int r = 0; r < 4; ++r)
      for (int c = 0; c < 4; ++c) R[4*i+r] -= U[16*i+4*r+c]*R[4*(i+1)+c];
  return true;
}

long nnewt = 0; double lastres = 0; int lastat = 0, nweak = 0;
// one implicit stage: M(u) = old + g K(u)
bool stage(V &u, const Con &old, const double g, const V &Ds, const V &v0, const V &t0,
           Con &M, Con &K) {
  static V R, R1, up, L, C, U, h; static Con M1, K1;
  if ((int)R.size() != 4*N) {R.resize(4*N); R1.resize(4*N); h.resize(4*N); L.resize(16*N);
    C.resize(16*N); U.resize(16*N); alloc(M1); alloc(K1);}
  double prev = 1e300;
  for (int it = 0; it < 40; ++it) {
    resid(u, old, g, Ds, v0, t0, M, K, R);
    ++nnewt;
    for (int i = 0; i < N; ++i) {
      h[4*i] = 1e-7*(std::fabs(u[4*i]) + 1e-14); h[4*i+1] = 1e-7*(std::fabs(u[4*i+1]) + 1e-12);
      h[4*i+2] = 1e-7*(std::fabs(u[4*i+2]) + 1e-4);
      h[4*i+3] = 1e-7*(std::fabs(u[4*i+3]) + std::fabs(u[4*i]) + 1e-14);
    }
    for (int k = 0; k < 4; ++k) for (int c = 0; c < 3; ++c) {
      up = u;
      for (int i = c; i < N; i += 3) up[4*i+k] += h[4*i+k];
      resid(up, old, g, Ds, v0, t0, M1, K1, R1);
      for (int i = 0; i < N; ++i) {       // the moved block of row i: j = i-1, i or i+1
        int j = i - 1; while (((j % 3) + 3) % 3 != c) ++j;
        V &B = (j < i) ? L : (j == i ? C : U);
        const bool in = (j >= 0 && j < N);
        for (int r = 0; r < 4; ++r)
          B[16*i+4*r+k] = in ? (R1[4*i+r] - R[4*i+r])/(up[4*j+k] - u[4*j+k]) : 0.0;
      }
    }
    if (!blocktri(L, C, U, R)) {lastat = -1; return false;}
    double big = 0, sc = 1;
    double eb = 0; for (int i = 0; i < N; ++i) eb = std::max(eb, std::fabs(u[4*i]));
    for (int i = 0; i < N; ++i) {       // no shell may lose more than half its width at once
      const double dv = R[4*i+2] - (i ? R[4*i-2] : 0.0), dx = W.r[i+1] - W.r[i];
      (void)dx;
      if (-g*dv > 0.5*(old.r[i+1] - old.r[i])) sc = std::min(sc, 0.5*(old.r[i+1] - old.r[i])/(-g*dv));
      if (R[4*i] < -0.9*u[4*i] && u[4*i] > efl*eb) sc = std::min(sc, 0.9*u[4*i]/(-R[4*i]));
    }
    for (int i = 0; i < N; ++i) {
      const double e = std::fabs(u[4*i]) + efl*eb;
      const double b0 = big;
      big = std::max(big, std::fabs(R[4*i])/e);
      big = std::max(big, std::fabs(R[4*i+1])/(std::fabs(u[4*i+1]) + 1e-10));
      big = std::max(big, std::fabs(R[4*i+2])/(std::fabs(u[4*i+2]) + 1e-3));
      big = std::max(big, std::fabs(R[4*i+3])/(std::fabs(u[4*i+3]) + e));
      if (big > b0) lastat = i;
      // (T from far below: at most to the light's own)
      const double tn = u[4*i+1] + sc*R[4*i+1];
      if (!holdt && tn > 3*std::fabs(u[4*i+1]) && arad*tn*tn*tn*tn > 2*(u[4*i] + sc*R[4*i])) {
        const double t = std::max(3*std::fabs(u[4*i+1]), pow(std::fabs(u[4*i] + sc*R[4*i])/arad, 0.25));
        R[4*i+1] = std::min(R[4*i+1], (t - u[4*i+1])/sc); big = std::max(big, 1.0);
      }
      for (int k = 0; k < 4; ++k) u[4*i+k] += sc*R[4*i+k];
    }
    if (!(big < 1e200)) return false;
    lastres = big;
    if (big < 1e-9 || (it > 6 && big < 1e-7 && big > 0.3*prev)) {
      resid(u, old, g, Ds, v0, t0, M, K, R); return true;}
    prev = big;
  }
  ++nweak; return lastres < 1e-3;
}

// ---- light on tangent rays -----------------------------------------------------------
int np, nt; double ds, Rm, dtab;
struct Ray {double p, sin; int M; V Ip, Ia, Na, Np;   // (I outward, I inward)
            vector<int> k; vector<float> w; V mu;};
vector<Ray> ray;
V tc, ts, tb;            // tables on the uniform grid r0 + k dtab: chi, S, beta
int cubic = 1;

void ray_setup(int nc, int nout, double pw) {
  ray.clear();
  V p;
  for (int i = 0; i < nc; ++i) p.push_back(r0*(double)i/nc);
  for (int i = 0; i < nout; ++i) p.push_back(r0 + (Rm - r0)*std::pow((double)i/nout, pw));
  nt = (int)std::ceil((Rm - r0)/(0.25*ds)) + 2; dtab = (Rm + ds - r0)/(nt - 1);
  tc.resize(nt); ts.resize(nt); tb.resize(nt);
  for (double q : p) {
    Ray a; a.p = q; a.sin = q < r0 ? sqrt(r0*r0 - q*q) : 0.0;
    a.M = (int)std::ceil((sqrt(Rm*Rm - q*q) - a.sin)/ds) + 1;
    a.k.resize(a.M+1); a.w.resize(a.M+1); a.mu.resize(a.M+1);
    for (int j = 0; j <= a.M; ++j) {
      const double s = a.sin + j*ds, r = sqrt(q*q + s*s);
      a.mu[j] = s/r;
      double x = (r - r0)/dtab; int k = std::min(std::max((int)x, 0), nt - 2);
      a.k[j] = k; a.w[j] = (float)std::min(std::max(x - k, 0.0), 1.0);
    }
    for (V *z : {&a.Ip, &a.Ia, &a.Np, &a.Na}) z->assign(a.M+1, 0.0);
    ray.push_back(a);
  }
  np = ray.size();
}

void tables() {
  // primary quantities linear in r between shell centres | faces
  V rc(N); for (int i = 0; i < N; ++i) rc[i] = 0.5*(rf[i] + rf[i+1]);
  int i = 0, n = 0;
  for (int k = 0; k < nt; ++k) {
    const double r = r0 + k*dtab;
    if (r > rf[N]) {tc[k] = 0; ts[k] = 0; tb[k] = 0; continue;}
    while (i < N - 2 && rc[i+1] < r) ++i;
    while (n < N - 1 && rf[n+1] < r) ++n;
    const double w = std::min(std::max((r - rc[i])/(rc[i+1] - rc[i]), 0.0), 1.0);
    const double z = std::min(std::max((r - rf[n])/(rf[n+1] - rf[n]), 0.0), 1.0);
    const double rho = (1-w)*m[i]/vol(rf[i], rf[i+1]) + w*m[i+1]/vol(rf[i+1], rf[i+2]);
    const double e = (1-w)*E[i] + w*E[i+1], pr = (1-w)*D[i]*E[i] + w*D[i+1]*E[i+1];
    const double t4 = (1-w)*pow(std::fabs(T[i]),4)*seen(rc[i]) + w*pow(std::fabs(T[i+1]),4)*seen(rc[i+1]);
    const double b = (1-z)*vf[n] + z*vf[n+1], f = (1-z)*ff[n] + z*ff[n+1];
    tc[k] = kt*rho*seen(r)/lor(b); tb[k] = b;
    ts[k] = kt > 0 ? (kp*arad*t4 + ks*rest_e(e, pr, f, b))/kt : 0.0;
  }
}

inline double seg(double ia, double xa, double xb, double sa, double sb) {
  const double t = 0.5*(xa + xb)*ds;
  double e, w;                          // e = exp(-t), w = (1 - e)/t
  if (t < 1e-3) {e = 1 - t + 0.5*t*t - t*t*t/6; w = 1 - 0.5*t + t*t/6;}
  else {e = exp(-t); w = (1 - e)/t;}
  return ia*e + sa*(w - e) + sb*(1 - w);
}

// (per point: Doppler-shifted chi and S outward and inward, old: xo, so)
struct Pt {V xo, so, xi, si, xo1, so1, xi1, si1;}; vector<Pt> pt;

void ray_eval(bool store_old) {
  tables();
  if ((int)pt.size() != np) {pt.resize(np);
    for (int q = 0; q < np; ++q) for (V *z : {&pt[q].xo,&pt[q].so,&pt[q].xi,&pt[q].si,&pt[q].xo1,
      &pt[q].so1,&pt[q].xi1,&pt[q].si1}) z->assign(ray[q].M+1, 0.0);}
  #pragma omp parallel for schedule(dynamic, 4)
  for (int q = 0; q < np; ++q) {
    Ray &a = ray[q]; Pt &z = pt[q];
    V &xo = store_old ? z.xo : z.xo1, &so = store_old ? z.so : z.so1;
    V &xi = store_old ? z.xi : z.xi1, &si = store_old ? z.si : z.si1;
    #pragma omp simd
    for (int j = 0; j <= a.M; ++j) {
      const int k = a.k[j]; const double w = a.w[j];
      const double c = (1-w)*tc[k] + w*tc[k+1], s = (1-w)*ts[k] + w*ts[k+1];
      const double b = (1-w)*tb[k] + w*tb[k+1];
      const double g = ver == 2 ? 1.0 : 1/sqrt(1 - b*b), bm = ver == 2 ? 0.0 : b*a.mu[j];
      const double go = g*(1 - bm), gi = g*(1 + bm);
      xo[j] = c*go; so[j] = s/(go*go*go*go); xi[j] = c*gi; si[j] = s/(gi*gi*gi*gi);
    }
  }
}

void ray_sweep() {       // from I (old) and the sources old | new to N
  ray_eval(false);
  #pragma omp parallel for schedule(dynamic, 4)
  for (int q = 0; q < np; ++q) {
    Ray &a = ray[q]; Pt &z = pt[q]; const int M = a.M;
    a.Na[M] = 0;                                         // no light from outside
    #pragma omp simd
    for (int j = 0; j < M; ++j) a.Na[j] = seg(a.Ia[j+1], z.xi[j+1], z.xi1[j], z.si[j+1], z.si1[j]);
    a.Np[0] = a.Na[0];                                   // (tangent point | mirror)
    #pragma omp simd
    for (int j = 1; j <= M; ++j) a.Np[j] = seg(a.Ip[j-1], z.xo[j-1], z.xo1[j], z.so[j-1], z.so1[j]);
    if (a.p < r0) a.Np[0] = a.Na[0];
  }
}

void ray_accept() {
  for (int q = 0; q < np; ++q) {
    Ray &a = ray[q]; Pt &z = pt[q];
    a.Ip.swap(a.Np); a.Ia.swap(a.Na);
    z.xo.swap(z.xo1); z.so.swap(z.so1); z.xi.swap(z.xi1); z.si.swap(z.si1);
  }
}

// J, H, K at radius r of the light Np, Na (nw) or Ip, Ia: I(mu) through all rays that meet
// r, both ways, a cubic between two rays (slopes of the parabola through three)
void moments(double r, bool nw, double &J, double &H, double &K) {
  static thread_local V mu, I, d;
  mu.resize(2*np); I.resize(2*np); d.resize(2*np);
  int n = 0; while (n < np && ray[n].p < r) ++n;
  for (int q = 0; q < n; ++q) {
    const Ray &a = ray[q];
    const double s = sqrt(r*r - a.p*a.p), x = std::max((s - a.sin)/ds, 0.0);
    const int j = std::min((int)x, a.M - 1); const double w = x - j;
    const V &P = nw ? a.Np : a.Ip, &A = nw ? a.Na : a.Ia;
    double ip, ia;
    if (j + 2 <= a.M) {
      // (the inward light goes on as the outward one through j = 0)
      const double c0 = -w*(w-1)*(w-2)/6, c1 = (w+1)*(w-1)*(w-2)/2, c22 = -(w+1)*w*(w-2)/2,
                   c3 = (w+1)*w*(w-1)/6;
      ip = c0*(j ? P[j-1] : A[1]) + c1*P[j] + c22*P[j+1] + c3*P[j+2];
      ia = c0*(j ? A[j-1] : P[1]) + c1*A[j] + c22*A[j+1] + c3*A[j+2];
    } else {
      ip = (1-w)*P[j] + w*P[j+1]; ia = (1-w)*A[j] + w*A[j+1];
    }
    mu[q] = s/r; I[q] = ip; mu[2*n-1-q] = -s/r; I[2*n-1-q] = ia;
  }
  n *= 2;                                                // (mu falls from 1 to -1)
  for (int k = 0; k < n; ++k) {
    if (!cubic || n < 3) {d[k] = 0; continue;}
    const int a = std::min(std::max(k - 1, 0), n - 3);
    const double h0 = mu[a+1] - mu[a], h1 = mu[a+2] - mu[a+1];
    const double s0 = (I[a+1] - I[a])/h0, s1 = (I[a+2] - I[a+1])/h1, c = (s1 - s0)/(h0 + h1);
    d[k] = s0 + c*((mu[k] - mu[a]) + (mu[k] - mu[a+1]));
  }
  J = H = K = 0;
  const double g = sqrt(0.6), xg[3] = {0.5*(1 - g), 0.5, 0.5*(1 + g)}, wg[3] = {5/18., 8/18., 5/18.};
  for (int k = 0; k + 1 < n; ++k) {
    const double h = mu[k+1] - mu[k];
    for (int q = 0; q < 3; ++q) {
      const double t = xg[q], m1 = mu[k] + t*h;
      double y = (1-t)*I[k] + t*I[k+1];
      if (cubic) y += t*(1-t)*((1-t)*(h*d[k] - (I[k+1] - I[k])) - t*(h*d[k+1] - (I[k+1] - I[k])));
      const double w = -wg[q]*h*y;
      J += w; H += w*m1; K += w*m1*m1;
    }
  }
  J *= 0.5; H *= 0.5; K *= 0.5;
}

void closure(bool nw, V &Dn, double &h, double &g) {
  #pragma omp parallel for schedule(static)
  for (int i = 0; i < N; ++i) {
    double J, H, K; moments(0.5*(rf[i] + rf[i+1]), nw, J, H, K);
    Dn[i] = J > 0 ? std::min(std::max(K/J, 0.0), 1.0) : 1.0/3;
  }
  double J, H, K, J1; moments(0.5*(rf[N-1] + rf[N]), nw, J1, H, K);
  moments(rf[N], nw, J, H, K);
  h = J1 > 0 ? H/J1 : 1.0; g = J1 > 0 ? J/J1 : 1.0;
}

// planar problems in the diffusion limit (P = E/3, no rays): defined by shells of mass
string prob;
void setup_planar(double &tend, double &dt) {
  sph = 0; rays = 0; r0 = 0; rcut = 1e30; wcut = 1; kt = 1; kp = num("fa", 0.1); ks = 1 - kp; arad = 1e30; ver = 2;
  const double b0 = num("b0", 0.02);
  vf.assign(N+1, 0.0); ff.assign(N+1, 0.0); m.resize(N); E.resize(N); T.assign(N, 0.0); rf.resize(N+1);
  if (prob == "shock") {          // gas runs into a wall at x = 0
    const double t0 = num("T0", 1e-4), u = num("u", 0.05), L = num("L", 1.0);
    arad = num("Pr", 1e-3)*t0/pow(t0, 4); kp = num("kp", 50); ks = num("ks", 50); kt = kp + ks;
    ver = (int)num("ver", 0); bcout = 3;
    for (int i = 0; i <= N; ++i) {rf[i] = L*i/N; if (i) vf[i] = -u;}
    for (int i = 0; i < N; ++i) {m[i] = L/N; T[i] = t0; E[i] = arad*pow(t0, 4);}
    for (int i = 1; i <= N; ++i) ff[i] = -u*4.0/3.0*E[0];
    tend = num("tend", 12.0); dt = tend/num("steps", 4000);
    return;
  }
  if (prob == "apulse") {         // advect_pulse at rest (cm, c = 1): half of it, x = 0 and L mirrors
    const double c = 2.99792458e10, t0 = 3.5426608899723244e14/(c*c), w = num("w", 24.0), L = num("L", 256.0);
    const double am = num("amp", 1.0), rho0 = 1.2; arad = 4.8032223745536764e-45*pow(c, 6);
    kp = kt = num("kap", 100.0); ks = 0; ver = (int)num("ver", 8); bcout = 4; c2 = 0;
    const double pt = rho0*t0 + arad*pow(t0, 4)/3;
    V te(N+1);
    for (int i = 0; i <= N; ++i) rf[i] = L*i/N;
    for (int i = 0; i < N; ++i) {
      const double x = L*(i + 0.5)/N; T[i] = t0*(1 + am*exp(-0.5*x*x/(w*w)));
      E[i] = arad*pow(T[i], 4); m[i] = (pt - E[i]/3)/T[i]*L/N; te[i] = T[i];
    }
    for (int i = 1; i < N; ++i) ff[i] = -(E[i] - E[i-1])/(1.5*kt*(m[i] + m[i-1]));
    tend = num("tend", 1.2e-6)*c; dt = tend/num("steps", 1000);
    return;
  }
  gam = 4.0/3.0; cv = 3.0;
  bcout = 2;
  // depth tau from tmax to 0, shells in geometric steps down to tmin, then even ones
  const double tmax = num("tmax", 3000)/b0, tmin = num("tmin", 0.02)/b0, nn = num("nn", 3);
  const int ne = (int)num("ne", 10), ng = N - ne;
  V ta(N+1); for (int i = 0; i <= ng; ++i) ta[i] = tmax*pow(tmin/tmax, (double)i/ng);
  for (int i = 1; i <= ne; ++i) ta[ng+i] = tmin*(1.0 - (double)i/ne);
  // rho = (b0 tau)^(n/(n+1)) (rho0 = 1): x = -int dtau/rho; exponential: rho = b0 tau (H = 1/b0)
  const bool ex = prob == "expo"; const double q = ex ? 1.0 : nn/(nn + 1);
  auto X = [&](double t) {return ex ? -log(b0*std::max(t, 0.1*tmin/ne))/b0
                                    : -(nn + 1)*pow(b0*t, 1 - q)/b0;};
  r0 = 0; const double x0 = X(ta[0]); rf[0] = 0;
  for (int i = 0; i < N; ++i) {m[i] = ta[i] - ta[i+1]; rf[i+1] = X(ta[i+1]) - x0;}
  // a hot bottom: energy so that the shock comes near the surface with v ~ b0
  const double mb = num("mb", 0.02);
  const double vs = b0*pow(num("tmax", 3000), -(ex ? 0.187 : 0.1426))*num("push", 1.0);
  for (int i = 0; i < N; ++i) {const bool hot = ta[0] - ta[i] < mb*ta[0];
    const double rho = m[i]/(rf[i+1] - rf[i]);
    E[i] = (hot ? vs*vs*rho*num("eb", 20.0)*1.0 : 1e-12*b0*b0*rho); T[i] = pow(E[i]/arad, 0.25);}
  tend = num("tend", 200.0)/(b0*b0); dt = num("dt", 0.02)/(b0*b0);
}

// the start states, and what is written
double e_out = 1e-6, vgas = 0, sp0 = 0, sp1 = 0, sp2 = 0;
double einit(double r) {
  if (prob == "edge") return 1.0;
  if (prob == "breakout") return e_out + exp(-(r - 1)*(r - 1)/0.01);
  if (prob == "pulse") return 1e-4*0 + sp2 + exp(-(r - 1.4)*(r - 1.4)/0.01);
  if (prob == "front") return exp(-(r - sp0)*(r - sp0)/(sp1*sp1));
  return sp2;
}
template <class F> double cellmean(double a, double b, F f) {   // over the volume, Simpson x 8
  double s = 0, w = 0; const int n = 16;
  for (int i = 0; i <= n; ++i) {const double r = a + (b - a)*i/n;
    const double q = (i == 0 || i == n ? 1 : (i % 2 ? 4 : 2))*area(r); s += q*f(r); w += q;}
  return s/w;
}
void setup(double &tend, double &dt) {
  prob = str("prob", "breakout");
  ver = (int)num("ver", 0); N = (int)num("n", 1000); rays = (int)num("rays", 1);
  cubic = (int)num("cubic", 1); c2 = num("c2", 2.0);
  double r1 = 3.0; r0 = 1.0; tend = num("tend", 14.0);
  double H = 0.2, rho0 = 30.0, kap = 5000.0/30.0; arad = 1e20; kp = 0.01*kap; ks = 0.99*kap;
  Rm = 3.2; rcut = 3.0;
  if (prob == "pulse") {       // gas with its profile moves at vgas, light almost only scattered
    kap = 1e-4; rho0 = 2217.0/kap; kp = 1e-4*kap; ks = kap - kp; arad = 1.0;
    vgas = num("v", 0.05); holdv = holdt = 1; tend = num("tend", 12.0); Rm = 3.7;
  } else if (prob == "front") {
    rho0 = 1; kp = ks = 0; arad = 1; holdv = holdt = 1; efl = 1e-8; sp0 = num("rc", 2.0); sp1 = num("w", 0.1);
    Rm = 3.1; tend = num("tend", 3.0);
  } else if (prob == "ball" || prob == "atm") {
    // still gas, S given (ball: chi const, absorbing) | scattering share 1 - eps
    kap = 1; rho0 = num("chi", 2.0); H = prob == "ball" ? 1e30 : num("H", 0.2);
    sp2 = 1e-3; const double eps = num("eps", 1.0); kp = eps*kap; ks = kap - kp; arad = 1; holdv = holdt = 1;
    r1 = num("r1", 3.0); Rm = r1 + 0.1; rcut = 1e30; tend = num("tend", 20.0);
  } else if (prob == "edge") {
    // flux_edge: gas at v = 1/300 with a sharp edge of density at 3.5, heat 10 E, LTE
    r0 = num("r0", 2.5); r1 = num("r1", 5.0); Rm = 5.2; rcut = 5.0; vgas = 1.0/300;
    rho0 = 6700.0*9e6; kap = num("tau", 1000)*16/rho0; kp = kap*num("fa", 1.0); ks = kap - kp;
    arad = 1e12*pow(9e6, 4); tend = 12.6/16/10*3000; holdv = (int)num("holdv", 0);
  } else if (prob == "sapir" || prob == "expo" || prob == "shock" || prob == "apulse") {
    setup_planar(tend, dt); return;
  }
  rf.resize(N+1); m.resize(N); E.resize(N); T.resize(N); vf.assign(N+1, 0.0); ff.assign(N+1, 0.0);
  const double dr = (r1 - r0)/N; kt = kp + ks; wcut = dr;
  for (int i = 0; i <= N; ++i) rf[i] = r0 + dr*i;
  for (int i = 0; i < N; ++i) {
    m[i] = vol(rf[i], rf[i+1])*cellmean(rf[i], rf[i+1], [&](double r) {return rho0*exp(-(r - 1)/H);});
    E[i] = cellmean(rf[i], rf[i+1], einit);
    T[i] = pow(E[i]/arad, 0.25);
    if (prob == "pulse") T[i] = 1e-9;
    if (prob == "ball" || prob == "atm") {const double x = rf[i] + 0.5*dr;
      T[i] = prob == "ball" ? 1.0 : pow(1e-3 + exp(-(x - 1)*(x - 1)/0.0625), 0.25);}
  }
  if (prob == "pulse") for (int i = 0; i <= N; ++i) vf[i] = vgas;
  if (prob == "edge") {     // nt shells below the edge, thinner towards it down to dmin, the rest beyond
    const int nb = (int)num("nt", N*2/3); const double w = 3.5 - r0, dm = num("dmin", 1e-4), ef = 0.03/num("tau", 1000);
    double a = 1e-3, b = 60;     // sum dm (e^(q i) ) = w
    for (int it = 0; it < 200; ++it) {const double q = 0.5*(a + b)/nb; double z = 0;
      for (int i = 0; i < nb; ++i) z += dm*exp(q*i); (z > w ? b : a) = 0.5*(a + b);}
    const double q = 0.5*(a + b)/nb; rf[nb] = 3.5;
    for (int i = 0; i < nb; ++i) rf[nb-1-i] = rf[nb-i] - dm*exp(q*i);
    rf[0] = r0;
    for (int i = nb; i <= N; ++i) rf[i] = 3.5 + (r1 - 3.5)*(i - nb)/(N - nb);
    for (int i = 0; i < N; ++i) {m[i] = vol(rf[i], rf[i+1])*rho0*(i < nb ? 1.0 : ef); E[i] = 1; T[i] = pow(1/arad, 0.25);}
    for (int i = 1; i <= N; ++i) {vf[i] = vgas; ff[i] = 4.0/3*vgas;}
    wcut = (r1 - 3.5)/(N - nb);
  }
  if (prob == "breakout") rcut = num("rcut", 3.0); 
  if (prob == "pulse") {vf[0] = 0; efl = 1e-8;}
  dt = dr*num("cells", 1.0); if (prob == "edge") dt = num("dt", 0.01);
}

double lum3(double rq, double &e) {          // r^2 f and E at the radius rq
  int n = N; while (n > 1 && rf[n-1] >= rq) --n;
  const double w = (rq - rf[n-1])/(rf[n] - rf[n-1]);
  e = n < N ? 0.5*(E[n-1] + E[n]) : gout*E[N-1];
  return (1-w)*area(rf[n-1])*ff[n-1] + w*area(rf[n])*ff[n];
}
void history(FILE *f, double t, double etot, const Con &U, double e0) {
  double el = 0, eg = 0, vm = 0, e3, jr = 0, hr = 0, kr = 0, d3 = 0;
  for (int i = 0; i < N; ++i) {el += U.ev[i]; eg += U.eg[i]; vm = std::max(vm, vf[i+1]);}
  int n = N; while (n > 1 && vf[n] <= 0.5*vm) --n;
  double xs = rf[n];
  if (n < N) xs = rf[n] + (rf[n+1] - rf[n])*(vf[n] - 0.5*vm)/(vf[n] - vf[n+1]);
  const double rq = sph ? 3.0 : rf[N], l = lum3(std::min(rq, rf[N]), e3);
  if (rays) moments(std::min(rq, rf[N]), false, jr, hr, kr);
  if (!sph) {double a = 0; for (int i = n; i < N; ++i) a += kt*m[i];     // depth of the front
    hr = (a - (n < N ? kt*m[n]*(xs - rf[n])/(rf[n+1] - rf[n]) : 0))/(rq*rq);}
  // the largest difference between E of the moments and J of the rays, over all shells
  if (rays && std::fabs(t*2 - std::lround(t*2)) < ds) for (int i = 0; i < N; i += 7) {
    double J, H, K; moments(0.5*(rf[i] + rf[i+1]), false, J, H, K);
    d3 = std::max(d3, std::fabs(J/E[i] - 1));}
  fprintf(f, "%.8f %.10e %.10e %.10e %.10e %.10f %.8e %.12e %.3e %.8e\n", t, el, eg, l,
          rq*rq*hr, xs, vm, etot/e0, d3, U.lost);
}
void profile(double t, int k) {
  FILE *f = fopen((str("out", "run") + "_p" + std::to_string(k) + ".txt").c_str(), "w");
  fprintf(f, "# t %.8f : r rho v(right) E f(right) P/E T J H K r_right m\n", t);
  for (int i = 0; i < N; ++i) {
    const double r = 0.5*(rf[i] + rf[i+1]); double J = 0, H = 0, K = 0;
    if (rays) moments(r, false, J, H, K);
    fprintf(f, "%.10e %.10e %.10e %.10e %.10e %.8f %.8e %.10e %.10e %.10e %.10e %.10e\n", r,
      m[i]/vol(rf[i], rf[i+1]), vf[i+1], E[i], ff[i+1], D[i], T[i], J, H, K, rf[i+1], m[i]);
  }
  fclose(f);
}


int main(int argc, char **argv) {
  for (int i = 1; i < argc; ++i) {string a = argv[i]; size_t e = a.find('=');
    kv[a.substr(0, e)] = a.substr(e + 1);}
  double tend, dt; V v0;
  setup(tend, dt);
  const int steps = (int)std::lround(tend/dt), npass = (int)num("pass", 2);
  dt = tend/steps; ds = dt;
  W.r.resize(N+1); W.vo.resize(N); W.ar.resize(N+1); W.p.resize(N); W.pr.resize(N);
  W.b4.resize(N); W.gf.resize(N+1); W.fl.resize(N+1); W.dfl.resize(N+1);
  D.assign(N, 1.0/3); V D0(N, 1.0/3), Dm(N, 1.0/3), D1(N), Ds(N); double h0 = 0, h1 = 0, hm = 0, g0 = 1, g1 = 1, gm = 1;
  if (rays) {
    ray_setup((int)num("nc", 24), (int)num("np", 200), num("pw", 1.0));
    // isotropic light E at the start
    for (Ray &a : ray) for (int j = 0; j <= a.M; ++j) {
      const double s = a.sin + j*ds, r = sqrt(a.p*a.p + s*s);
      a.Ip[j] = a.Ia[j] = r <= rf[N] ? einit(r) : 0.0;
    }
    ray_eval(true);
    closure(false, D0, h0, g0); hm = h0; gm = g0; Dm = D0; D = D0;
  } else if (bcout == 2) {g0 = g1 = gm = gout = 0;}
  V u(4*N), us(4*N), un(4*N);
  for (int i = 0; i < N; ++i) {un[4*i] = E[i]; un[4*i+1] = T[i]; un[4*i+2] = vf[i+1]; un[4*i+3] = ff[i+1];}
  Con Un, M, K, S; alloc(Un); alloc(M); alloc(K); alloc(S);
  rates(un, rf, 0.0, D, Un, K); Un.lost = 0; Un.r = rf;
  double e0 = 0; for (int i = 0; i < N; ++i) e0 += Un.ev[i] + Un.eg[i];
  FILE *fh = fopen((str("out", "run") + ".txt").c_str(), "w");
  history(fh, 0.0, e0, Un, e0);
  const double al = 1 - sqrt(0.5);
  double tm = omp_get_wtime(), worst = 0;
  V tdump; {string s = str("dump", ""); size_t p = 0; while (p < s.size()) {
    tdump.push_back(atof(s.c_str() + p)); p = s.find(',', p); if (p == string::npos) break; ++p;}}
  size_t nd = 0;
  const int N0 = N; FILE *fg = num("gas", 0) > 0 ? fopen((str("out", "run") + ".gas").c_str(), "wb") : nullptr;
  if (fg) {const double h[2] = {(double)N, (double)steps}; fwrite(h, 8, 2, fg); fwrite(m.data(), 8, N, fg);}
  const int every = std::max((int)num("every", 1), 1);
  for (int n = 0; n < steps; ++n) {
    const V rn = rf, vn = vf, tn = T;
    for (int ps = 0; ps < (rays ? npass : 1); ++ps) {
      if (rays && ps == 0) {
        for (int i = 0; i < N; ++i) D1[i] = std::min(std::max(2*D0[i] - Dm[i], 0.0), 1.0);
        h1 = 2*h0 - hm; g1 = 2*g0 - gm;
      } else if (!rays) D1 = D0;
      // stage 1 at t + al dt
      for (int i = 0; i < N; ++i) Ds[i] = (1-al)*D0[i] + al*D1[i];
      hout = (1-al)*h0 + al*h1; gout = (1-al)*g0 + al*g1;
      us = un;
      if (!stage(us, Un, al*dt, Ds, vn, tn, M, K)) {printf("FAIL stage 1 step %d res %g at %d\n", n, lastres, lastat); profile(n*dt, 98); fclose(fh); return 1;}
      const double c = (1 - al)/al;     // U_n + (1 - al) dt K1 = U_n + c (U_1 - U_n)
      for (int i = 0; i < N; ++i) {S.ev[i] = Un.ev[i] + (1-al)*dt*K.ev[i]; S.eg[i] = Un.eg[i] + (1-al)*dt*K.eg[i];}
      for (int i = 0; i <= N; ++i) {S.mv[i] = Un.mv[i] + (1-al)*dt*K.mv[i]; S.f[i] = Un.f[i] + (1-al)*dt*K.f[i];
                                    S.r[i] = Un.r[i] + (1-al)*dt*K.r[i];}
      S.lost = Un.lost + (1-al)*dt*K.lost; (void)c;
      hout = h1; gout = g1; u = us;
      if (!stage(u, S, al*dt, D1, vn, tn, M, K)) {printf("FAIL stage 2 step %d res %g at %d\n", n, lastres, lastat); profile(n*dt, 98); fclose(fh); return 1;}
      M.lost = S.lost + al*dt*K.lost;
      for (int i = 0; i < N; ++i) {E[i] = u[4*i]; T[i] = u[4*i+1]; vf[i+1] = u[4*i+2]; ff[i+1] = u[4*i+3]; rf[i+1] = M.r[i+1];}
      D = D1;
      if (rays) {ray_sweep(); closure(true, D1, h1, g1);}
    }
    if (rays) {ray_accept(); Dm = D0; D0 = D1; D = D1; hm = h0; h0 = h1; gm = g0; g0 = g1;}
    un = u; Un = M;
    double e1 = Un.lost; for (int i = 0; i < N; ++i) e1 += Un.ev[i] + Un.eg[i];
    if (!holdv && !holdt) worst = std::max(worst, std::fabs(e1/e0 - 1));
    const double t = (n + 1)*dt;
    if (fg) {                          // the gas of this step for the photon packets (mc.cpp)
      V b(4*N0 + 2, 0.0);
      for (int i = 0; i <= N; ++i) {b[i] = 0.5*(rn[i] + rf[i]); b[N0+1+i] = 0.5*(vn[i] + vf[i]);}
      for (int i = 0; i < N; ++i) {    // (heat the gas took from the light over the shell's light)
        const double va = vol(rn[i], rn[i+1]), vb = vol(rf[i], rf[i+1]), dv = b[N0+2+i] - b[N0+1+i];
        const double q = dv < 0 ? c2*dv*dv*m[i]/(0.5*(va + vb)) : 0.0;
        const double p = m[i]/(0.5*(va + vb))*(gam - 1)*cv*0.5*(tn[i] + T[i]) + q;
        b[2*N0+2+i] = (m[i]*cv*(T[i] - tn[i]) + p*(vb - va))/(E[i]*vb);
        b[3*N0+2+i] = b[2*N0+2+i]*E[i]*vb;
      }
      fwrite(b.data(), 8, b.size(), fg);
    }
    // a shell wholly outside rcut leaves the problem, with its energy
    while (rf[N-1] > rcut + 1.5*wcut) {
      --N; rf.resize(N+1); vf.resize(N+1); ff.resize(N+1); m.resize(N); E.resize(N); T.resize(N);
      un.resize(4*N); u.resize(4*N); us.resize(4*N); D.resize(N); D0.resize(N); Dm.resize(N);
      D1.resize(N); Ds.resize(N);
      for (Con *z : {&Un, &M, &K, &S}) {z->ev.resize(N); z->eg.resize(N); z->mv.resize(N+1); z->f.resize(N+1); z->r.resize(N+1);}
      closure(false, D0, h0, g0); D = D0; hm = h0; gm = g0; gout = g0; hout = h0;
      rates(un, rf, 0.0, D, Un, K); Un.r = rf;
      Un.lost = e1; for (int i = 0; i < N; ++i) Un.lost -= Un.ev[i] + Un.eg[i];
    }
    if ((n + 1) % every == 0 || n + 1 == steps) history(fh, t, e1, Un, e0);
    while (nd < tdump.size() && t >= tdump[nd] - 0.5*dt) profile(t, nd++);
    if ((n + 1) % std::max(steps/10, 1) == 0) {printf("t %.4f newton/step %.1f energy %.1e  %.0f s\n",
      t, (double)nnewt/(n + 1), worst, omp_get_wtime() - tm); fflush(stdout);}
  }
  if (fg) fclose(fg);
  fclose(fh); profile(tend, 99);
  printf("weak stages %d energy error %.2e steps %d rays %d N %d time %.0f s\n", nweak, worst, steps, np, N, omp_get_wtime() - tm);
}
