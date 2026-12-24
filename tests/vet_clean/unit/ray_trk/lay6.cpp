// lay6: rad_vet/ray_trk on a layered mesh (lateral cells 2:1 from one shell to the next), host only, on the solver's own
// line geometry (src/rad_vet/closure/rays/sc_trk_geo.hpp).  g++ -O2 -std=c++17 -pthread -I<repo>/src lay6.cpp
//
// Tables.  One lane is one phi step of the COARSEST layer (m fine cells), so shell i has u = m/F(i) phi cells a lane and a
// crossing's cell on lane a is k = dk + a u.  Every table is per (i, j, k mod u).
// Faces.  At an interface the face is the FINE one: light leaving a fine cell is booked in that cell's own face, light
// leaving a coarse cell in the face of the fine cell it lands in (the line's next crossing).  The coarse cell's face is the
// sum of the fine ones, so both sides' balance uses the same numbers.
// Volume.  A crossing's length is scaled by (true / sampled volume) of its cell, per (i, j, k mod u).
#include <array>
#include <cstring>
#include "rad_vet/closure/rays/sc_trk_geo.hpp"
using namespace radvet::trk;
using VD = std::vector<double>;

struct Grid {
  const Mesh &M;
  int m = 1;                       // the coarsest layer's factor
  std::vector<size_t> b, t;        // first cell, first table slot of a shell
  explicit Grid(const Mesh &M_) : M(M_), b(M_.n1 + 1, 0), t(M_.n1 + 1, 0) {
    for (int i = 0; i < M.n1; ++i) {m = std::max(m, M.F(i));}
    for (int i = 0; i < M.n1; ++i) {
      b[i+1] = b[i] + static_cast<size_t>(N2(i))*N3(i);
      t[i+1] = t[i] + static_cast<size_t>(N2(i))*U(i);
    }
  }
  int N2(int i) const {return M.n2/M.F(i);}
  int N3(int i) const {return M.n3/M.F(i);}
  int U(int i) const {return m/M.F(i);}
  size_t C(int i, int j, int k) const {
    const int a = N2(i), c = N3(i);
    return b[i] + static_cast<size_t>((j + a) % a)*c + (k + c) % c;
  }
  size_t T(int i, int j, int k) const {
    return t[i] + static_cast<size_t>(j)*U(i) + k % U(i);
  }
  double Om(int i, int j) const {
    const int F = M.F(i);
    return (M.cf[j*F] - M.cf[(j+1)*F])*M.dp*F;
  }
  double Area(int f, int i, int j) const {return M.rf[f]*M.rf[f]*Om(i, j);}
  double Vol(int i, int j) const {
    return Om(i, j)*(pow(M.rf[i+1], 3) - pow(M.rf[i], 3))/3.0;
  }
};

// sampled / true volume of each table slot (4 pi V: both ways)
static VD Volume(const Grid &G, const Set &Z) {
  VD v(G.t.back(), 0.0);
  for (auto &l : Z.ln) {
    for (int s = l.s0; s < l.s0 + l.ns; ++s) {
      const Seg &g = Z.sg[s];
      v[G.T(g.i, g.j, g.dk)] += 2.0*l.wd*Z.wl[s];
    }
  }
  for (int i = 0; i < G.M.n1; ++i) {
    for (int j = 0; j < G.N2(i); ++j) {
      for (int k = 0; k < G.U(i); ++k) {v[G.T(i,j,k)] /= 4.0*M_PI*G.Vol(i,j);}
    }
  }
  return v;
}

// limited (van Leer, optical-depth weighted) half-cell slopes, as the solver's.  Across an interface: a coarse cell sees
// the volume mean of the fine cells on it, a fine cell the coarse one's value moved to its own column
static double Lim(double cl, double sl, double hl, double c, double s, double h, double cu, double su,
                  double hu) {
  const double tl = cl*hl, tc = c*h, tu = cu*hu;
  if (tl + tc <= 0.0 || tu + tc <= 0.0 || tl + tu <= 0.0) {return 0.0;}
  return tc*(tl*(s - sl)/(tl + tc) + tu*(su - s)/(tu + tc))/(tl + tu);
}
static std::vector<std::array<double,3>> Slopes(const Grid &G, const VD &x, const VD &S) {
  const Mesh &M = G.M;
  std::vector<std::array<double,3>> g(S.size(), {0.0, 0.0, 0.0});
  for (int i = 0; i < M.n1; ++i) {
    for (int j = 0; j < G.N2(i); ++j) {
      for (int k = 0; k < G.N3(i); ++k) {
        const size_t c = G.C(i,j,k), l = G.C(i,j-1,k), u = G.C(i,j+1,k), p = G.C(i,j,k-1), r = G.C(i,j,k+1);
        g[c][1] = Lim(x[l], S[l], 1, x[c], S[c], 1, x[u], S[u], 1);
        g[c][2] = Lim(x[p], S[p], 1, x[c], S[c], 1, x[r], S[r], 1);
      }
    }
  }
  for (int i = 0; i < M.n1; ++i) {
    const int F = M.F(i);
    for (int j = 0; j < G.N2(i); ++j) {
      for (int k = 0; k < G.N3(i); ++k) {
        const size_t c = G.C(i,j,k);
        const double h = M.rf[i+1] - M.rf[i];
        double cc[2] = {0, 0}, ss[2] = {S[c], S[c]}, hh[2] = {h, h};
        for (int d = 0; d < 2; ++d) {
          const int n = d ? i + 1 : i - 1;
          if (n < 0 || n == M.n1) {continue;}
          const int E = M.F(n);
          hh[d] = M.rf[n+1] - M.rf[n];
          if (E <= F) {
            const int z = F/E;
            double v = 0;
            ss[d] = 0;
            for (int q = 0; q < z*z; ++q) {
              const int jj = j*z + q/z;
              const size_t t = G.C(n, jj, k*z + q % z);
              cc[d] += G.Vol(n,jj)*x[t];
              ss[d] += G.Vol(n,jj)*S[t];
              v += G.Vol(n,jj);
            }
            cc[d] /= v;
            ss[d] /= v;
          } else {
            const int z = E/F;
            const size_t t = G.C(n, j/z, k/z);
            cc[d] = x[t];
            ss[d] = S[t] + g[t][1]*(2*(j % z + 0.5)/z - 1) + g[t][2]*(2*(k % z + 0.5)/z - 1);
          }
        }
        g[c][0] = Lim(cc[0], ss[0], hh[0], x[c], S[c], h, cc[1], ss[1], hh[1]);
      }
    }
  }
  return g;
}

struct Out {
  VD J, Sm;                       // the cells' sum of w L I, w L S over their 4 pi V
  std::array<VD,6> E;             // light out through a cell's face f less the light in there: E[f](c), per own face
  std::array<VD,2> C;             // the same of a coarse cell's interface faces, booked by the COARSE cell itself (check)
  double bal[3] = {0, 0, 0};      // worst cell balance: plain cells, coarse and fine cells at an interface
  double twin = 0;                // worst |coarse cell's own sum - sum of the fine faces|
};

// the transport: intensity I along every line, both ways, each cell its own linear source at every depth.  A crossing
// leaving a cell is booked + in that cell's face and the same number - as the light coming in at the other side of the
// face; at an interface both sides use the fine face
static Out Walk(const Grid &G, const Set &Z, const VD &x, const VD &S, double core, double top, bool scale,
                bool own_face = true) {
  const Mesh &M = G.M;
  Out O;
  const size_t n = S.size();
  O.J.assign(n, 0.0);
  O.Sm = O.J;
  for (auto &e : O.E) {e.assign(n, 0.0);}
  for (auto &e : O.C) {e.assign(n, 0.0);}
  const VD vr = Volume(G, Z);
  const auto g = Slopes(G, x, S);
  VD tot(n, 0.0);                 // out - in of a cell over all its crossings (the balance's truth)
  std::vector<size_t> q;
  for (auto &l : Z.ln) {
    for (int a = 0; a < M.n3/G.m; ++a) {
      q.resize(l.ns);
      for (int s = 0; s < l.ns; ++s) {
        const Seg &e = Z.sg[l.s0 + s];
        q[s] = G.C(e.i, e.j, e.dk + a*G.U(e.i));
      }
      for (int d = 0; d < 2; ++d) {
        double I = (d == 0 && l.core) ? core : top;
        for (int y = 0; y < l.ns; ++y) {
          const int s = d ? l.ns - 1 - y : y;
          const Seg &e = Z.sg[l.s0 + s];
          const size_t c = q[s];
          const double L = Z.wl[l.s0 + s]/(scale ? vr[G.T(e.i, e.j, e.dk)] : 1.0), t = x[c]*L;
          auto Se = [&](int z) {return S[c] + e.xi[z]*g[c][0] + e.xi[z+1]*g[c][1] + e.xi[z+2]*g[c][2];};
          const double Sa = Se(d ? 3 : 0), Sb = Se(d ? 0 : 3);
          const double p = -expm1(-t);                       // 1 - e^-t
          const double r = (t < 1e-3) ? 1 - 0.5*t + t*t/6 : p/t;   // (1 - e^-t)/t
          const double In = Sb + (I - Sa)*(1 - p) - (Sb - Sa)*r;
          // mean of I from the balance itself: I_out - I_in = t (<S> - <I>); its series where t is small
          const double Jm = (t > 1e-3) ? 0.5*(Sa + Sb) - (In - I)/t
                            : I*(1 - 0.5*t) + t*(Sa/3 + Sb/6);
          O.J[c] += l.wd*L*Jm;
          O.Sm[c] += l.wd*L*0.5*(Sa + Sb);
          tot[c] += l.wd*(In - I);
          // the two faces: in through fi, out through fo
          const int fi = d ? e.xf : e.xb, fo = d ? e.xb : e.xf;
          for (int io = 0; io < 2; ++io) {
            const int f = io ? fo : fi, nb = io ? (d ? s - 1 : s + 1) : (d ? s + 1 : s - 1);
            const double w = l.wd*(io ? In : -I);
            const int ii = e.i + (f == 1 ? 1 : (f == 0 ? -1 : 0));
            const bool lay = f < 2 && ii >= 0 && ii < M.n1 && M.F(ii) < M.F(e.i);   // this side is the coarse one
            if (lay && own_face) {
              O.E[1-f][q[nb]] -= w;                          // the fine face: the same light with the other sign
              O.C[f][c] += w;
            } else if (!(f < 2 && ii >= 0 && ii < M.n1 && M.F(ii) > M.F(e.i))) {
              O.E[f][c] += w;                                // plain face: each side its own (they agree crossing by crossing)
            }
          }
          I = In;
        }
      }
    }
  }
  // the balance of every cell from the faces, coarse interface faces as the sum of the fine ones
  for (int i = 0; i < M.n1; ++i) {
    for (int j = 0; j < G.N2(i); ++j) {
      for (int k = 0; k < G.N3(i); ++k) {
        const size_t c = G.C(i,j,k);
        double s = 0;
        int kind = 0;
        for (int f = 0; f < 6; ++f) {
          const int n1 = i + (f == 1 ? 1 : -1);
          if (f < 2 && n1 >= 0 && n1 < M.n1 && M.F(n1) < M.F(i)) {
            const int z = M.F(i)/M.F(n1);
            double e = 0, ab = 0;
            for (int y = 0; y < z*z; ++y) {
              const double v = O.E[1-f][G.C(n1, j*z + y/z, k*z + y % z)];
              e -= v;
              ab += fabs(v);
            }
            const double ref = 6*M_PI*G.Area(i+1, i, j)*(fabs(O.J[c])/(4*M_PI*G.Vol(i,j)) + 1e-300);
            O.twin = std::max(O.twin, fabs(e - O.C[f][c])/(ref + ab));
            s += e;
            kind = 1;
          } else {
            s += O.E[f][c];
            if (f < 2 && n1 >= 0 && n1 < M.n1 && M.F(n1) > M.F(i)) {kind = 2;}
          }
        }
        // out - in = chi (<S> - <I>) summed over the crossings
        const double ref = 6*M_PI*G.Area(i+1, i, j)*fabs(O.J[c])/(4*M_PI*G.Vol(i,j)) + x[c]*O.Sm[c];
        O.bal[kind] = std::max(O.bal[kind], fabs(s - x[c]*(O.Sm[c] - O.J[c]))/ref);
      }
    }
  }
  for (int i = 0; i < M.n1; ++i) {
    for (int j = 0; j < G.N2(i); ++j) {
      for (int k = 0; k < G.N3(i); ++k) {
        const size_t c = G.C(i,j,k);
        const double v = 4*M_PI*G.Vol(i,j)*(scale ? 1.0 : vr[G.T(i,j,k)]);
        O.J[c] /= v;
        O.Sm[c] /= v;
      }
    }
  }
  return O;
}

static double Rnd(unsigned long long x) {
  x += 0x9e3779b97f4a7c15ULL;
  x = (x ^ (x >> 30))*0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27))*0x94d049bb133111ebULL;
  x ^= x >> 31;
  return (x >> 11)/9007199254740992.0;
}

struct Lines {int nc, np, nta, lock;};
static void Test(const Mesh &M, const char *nm, const Lines &L) {
  const Grid G(M);
  const Set Z = Build(M, 4, 0.0, L.nc, L.np, 0, G.m, 16, L.nta, L.lock);
  const size_t n = G.b.back();
  printf("%s: %zu lines x %d lanes, %.0f crossings a cell\n", nm, Z.ln.size(), M.n3/G.m,
         2.0*Z.sg.size()*(M.n3/G.m)/n);
  // sampled / true volume, and the light's one-way area of the r+ faces, by layer and at the interfaces
  const VD v = Volume(G, Z);
  VD a[2];                        // one-way area of the FINE faces, up and down through a cell's r- / r+ side
  for (auto &z : a) {z.assign(G.t.back(), 0.0);}
  for (auto &l : Z.ln) {
    for (int s = l.s0; s < l.s0 + l.ns; ++s) {
      const Seg &g = Z.sg[s];
      if (g.xb < 2) {a[g.xb][G.T(g.i, g.j, g.dk)] += l.wd;}
      if (g.xf < 2) {a[g.xf][G.T(g.i, g.j, g.dk)] += l.wd;}
    }
  }
  for (int i = 0; i < M.n1; ++i) {
    const bool lo = i && M.F(i-1) != M.F(i), hi = i + 1 < M.n1 && M.F(i+1) != M.F(i);
    if (!lo && !hi && i != 2 && i != M.n1 - 3) {continue;}
    double v0 = 1e9, v1 = 0, r2 = 0, ar = 0, amx = 0, vm = 0;
    int c = 0;
    const int f = lo ? 0 : 1;
    for (size_t t = G.t[i]; t < G.t[i+1]; ++t) {
      const int j = (t - G.t[i])/G.U(i);
      v0 = std::min(v0, v[t]); v1 = std::max(v1, v[t]); vm += v[t];
      r2 += (v[t] - 1)*(v[t] - 1);
      const double e = a[f][t]/(M_PI*G.Area(i + f, i, j)) - 1;
      ar += e*e; amx = std::max(amx, fabs(e)); ++c;
    }
    printf("  shell %2d (cells of %d)%s: sampled/true volume mean %.4f rms %.1e, %.3f .. %.3f; one-way area of its r%c "
           "face rms %.1e worst %.1e\n", i, M.F(i), lo ? " above an interface" : hi ? " below an interface" : "", vm/c,
           sqrt(r2/c), v0, v1, f ? '+' : '-', sqrt(ar/c), amx);
  }
  const double dr = M.rf[1] - M.rf[0];
  VD x(n), S(n, 1.0);
  for (size_t c = 0; c < n; ++c) {x[c] = pow(10.0, -3 + 6*Rnd(c))/dr;}
  for (int sc = 0; sc < 2; ++sc) {
    const Out u = Walk(G, Z, x, S, 1, 1, sc);
    double ej = 0, ef = 0;
    for (double y : u.J) {ej = std::max(ej, fabs(y - 1));}
    for (int i = 0; i < M.n1; ++i) {
      for (size_t c = G.b[i]; c < G.b[i+1]; ++c) {
        for (auto &e : u.E) {ef = std::max(ef, fabs(e[c])/(M_PI*G.Area(i, i, (c - G.b[i])/G.N3(i))));}
      }
    }
    printf("  uniform light, %s lengths: worst |J - 1| %.1e, net flux of a face / one-way %.1e\n",
           sc ? "scaled" : "sampled", ej, ef);
  }
  VD R(n);
  for (size_t c = 0; c < n; ++c) {R[c] = pow(10.0, -1 + 2*Rnd(c + 1234567));}
  const Out b = Walk(G, Z, x, R, 1, 0, true);
  printf("  random opacity (6 decades) and source, scaled: worst cell balance plain %.1e, coarse side %.1e, FINE side %.1e;"
         " coarse cell's own exits - sum of the fine faces %.1e\n", b.bal[0], b.bal[1], b.bal[2], b.twin);
  // thin: emission alone, no light coming in, and light passing through
  VD th(n, 1e-4/dr);
  // thick: S linear in r with a lateral wave; the net flux through the r faces against diffusion
  const double s1 = 1/(M.rf[M.n1] - M.rf[0]);
  for (double tau : {0.5, 5.0, 50.0}) {
    VD X(n, tau/dr), Q(n);
    for (int i = 0; i < M.n1; ++i) {
      const double r = 0.75*(pow(M.rf[i+1], 4) - pow(M.rf[i], 4))/(pow(M.rf[i+1], 3) - pow(M.rf[i], 3));
      for (int j = 0; j < G.N2(i); ++j) {
        for (int k = 0; k < G.N3(i); ++k) {Q[G.C(i,j,k)] = 3 - s1*(r - M.rf[0]);}
      }
    }
    for (int sc = 0; sc < 2; ++sc) {
      const Out t = Walk(G, Z, X, Q, Q[0] + 0.5*dr*s1, Q[n-1] - 0.5*dr*s1, sc);
      printf("  linear S, %.1f a cell, %s: flux/diffusion - 1, mean (rms over the finer side's faces):", tau,
             sc ? "scaled " : "sampled");
      for (int i = 5; i < M.n1 - 6; ++i) {
        const bool itf = M.F(i+1) != M.F(i);
        if (!itf && i % 6 != 5) {continue;}
        const int fs = (M.F(i+1) < M.F(i)) ? i + 1 : i, f = (fs == i) ? 1 : 0;   // the finer side's own face
        double m = 0, r = 0, w = 0;
        for (int j = 0; j < G.N2(fs); ++j) {
          for (int k = 0; k < G.N3(fs); ++k) {
            const double A = G.Area(i+1, fs, j);
            const double e = (f ? 1 : -1)*t.E[f][G.C(fs,j,k)]/(A*4*M_PI/3*s1*dr/tau) - 1;
            m += A*e; r += A*e*e; w += A;
          }
        }
        m /= w; r = sqrt(std::max(0.0, r/w - m*m));
        printf(" %s%d: %+.1e (%.1e)%s", itf ? "[INTERFACE " : "", i, m, r, itf ? "]" : "");
      }
      printf("\n");
    }
  }
  fflush(stdout);
}

int main(int c, char **v) {
  Mesh M;
  const Lines L{c > 1 ? atoi(v[1]) : 16, c > 2 ? atoi(v[2]) : 24, c > 3 ? atoi(v[3]) : 24, c > 4 ? atoi(v[4]) : 1};
  const int N = c > 5 ? atoi(v[5]) : 32, n1 = 24;
  const double q = c > 6 ? atof(v[6]) : 1.012;
  for (int i = 0; i <= n1; ++i) {M.rf.push_back(pow(q, i));}
  M.n1 = n1; M.n2 = M.n3 = N;
  M.ta = 1.39626340159546358;
  M.dt = (1.74532925199432953 - M.ta)/N;
  M.dp = 0.34906585039886590/N;
  for (int j = 0; j <= N; ++j) {
    M.tf.push_back(M.ta + j*M.dt);
    M.cf.push_back(cos(M.tf[j]));
  }
  auto lay = [&](std::vector<int> f, int lf) {
    M.f.assign(n1, 1);
    for (int i = 0; i < n1; ++i) {M.f[i] = f[i*f.size()/n1];}
    M.lf = lf;
  };
  printf("lines %d %d nta %d lock %d, mesh %d x %d x %d, dr/r %.3f\n", L.nc, L.np, L.nta, L.lock, n1, N, N, q - 1);
  Test(M, "uniform", L);
  lay({2, 1}, 0); Test(M, "coarse | fine, each line at the finest layer it meets", L);
  lay({2, 1}, 2); Test(M, "coarse | fine, every line at the coarse layer's density", L);
  lay({1, 2}, 0); Test(M, "fine | coarse, each line at the finest layer it meets", L);
  lay({4, 2, 1}, 0); Test(M, "4 | 2 | 1, finest met", L);
  lay({1, 2, 4}, 0); Test(M, "1 | 2 | 4, finest met", L);
  return 0;
}
