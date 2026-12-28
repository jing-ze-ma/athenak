// moving_drag_mc.cpp: photon packets of moving_drag's shells (ref/moving_drag_mc.txt), all
// orders in v/c, c = 1.  A shell r 1 .. 3 of gas that keeps its velocity v = b1 rhat +
// om z x r, of one density at the start, so chi ((r - b1 t)/r)^2 later (chi per lab
// density); it scatters isotropically in its own frame.
// Start: E = exp(-((r - 1.7)/.1)^2), isotropic in the lab.  Out, per shell of 64 at t: the
// sums of e, e n_r, e n_phi over the light at the start.
// The lab's opacity along a ray, chi (1 - n.v), is taken linear along steps of <= .3 / chi.
#include <omp.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

struct V3 {double x, y, z;};
static double Dot(const V3 &a, const V3 &b) {return a.x*b.x + a.y*b.y + a.z*b.z;}

int main(int ac, char **av) {
  if (ac < 6) {
    printf("chi b1 om t packets\n");
    return 1;
  }
  const double chi = atof(av[1]), b1 = atof(av[2]), om = atof(av[3]), tend = atof(av[4]);
  const long np = atol(av[5]);
  const int nb = 64, mt = 100000;
  std::vector<double> cum(mt + 1, 0.0), sum(3*nb, 0.0);
  for (int i = 0; i < mt; i++) {
    const double r = 1 + 2*(i + .5)/mt, x = (r - 1.7)/.1;
    cum[i+1] = cum[i] + r*r*std::exp(-x*x);
  }
  #pragma omp parallel
  {
    std::vector<double> L(3*nb, 0.0);
    std::mt19937_64 g(977 + omp_get_thread_num()*7919);
    std::uniform_real_distribution<double> U(0, 1);
    auto dir = [&]() {
      const double m = 2*U(g) - 1, p = 2*M_PI*U(g), s = std::sqrt(1 - m*m);
      return V3{s*std::cos(p), s*std::sin(p), m};
    };
    auto vel = [&](const V3 &x) {
      const double r = std::sqrt(Dot(x, x));
      return V3{b1*x.x/r - om*x.y, b1*x.y/r + om*x.x, b1*x.z/r};
    };
    #pragma omp for schedule(dynamic, 2000)
    for (long n = 0; n < np; n++) {
      const double u = (n + U(g))/np*cum[mt];
      const int a = std::min((int)(std::upper_bound(cum.begin(), cum.end(), u) -
                                   cum.begin()) - 1, mt - 1);
      const double r0 = 1 + 2*(a + (u - cum[a])/(cum[a+1] - cum[a]))/mt;
      V3 x = dir(), d = dir();
      x = {r0*x.x, r0*x.y, r0*x.z};
      double t = 0, e = 1, tau = -std::log(U(g));
      bool in = true;
      while (in && t < tend) {
        double ds = std::min(.3/chi, tend - t);
        const V3 xe{x.x + ds*d.x, x.y + ds*d.y, x.z + ds*d.z};
        auto dens = [&](const V3 &y, double s) {
          const double q = 1 - b1*s/std::sqrt(Dot(y, y));
          return chi*q*q;
        };
        const double k0 = dens(x, t)*(1 - Dot(d, vel(x)));
        const double k1 = dens(xe, t + ds)*(1 - Dot(d, vel(xe)));
        const double q = .5*(k1 - k0)/ds;
        const bool sc = .5*(k0 + k1)*ds >= tau;
        if (sc) {
          ds = 2*tau/(k0 + std::sqrt(k0*k0 + 4*q*tau));
        } else {
          tau -= .5*(k0 + k1)*ds;
        }
        x = {x.x + ds*d.x, x.y + ds*d.y, x.z + ds*d.z};
        t += ds;
        const double r = std::sqrt(Dot(x, x));
        in = r > 1 && r < 3;   // (the pulse stays 5 widths inside)
        if (sc && in) {
          const V3 v = vel(x), m = dir();
          const double v2 = Dot(v, v), gm = 1/std::sqrt(1 - v2), mv = Dot(m, v);
          const double e0 = e*gm*(1 - Dot(d, v)), f = gm + (gm - 1)*mv/v2;
          e = e0*gm*(1 + mv);
          d = {(m.x + f*v.x)*e0/e, (m.y + f*v.y)*e0/e, (m.z + f*v.z)*e0/e};
          tau = -std::log(U(g));
        }
      }
      if (!in) continue;
      const double r = std::sqrt(Dot(x, x)), s = std::sqrt(x.x*x.x + x.y*x.y);
      double *l = &L[3*std::min(nb - 1, (int)((r - 1)/2*nb))];
      l[0] += e;
      l[1] += e*Dot(d, x)/r;
      l[2] += e*(d.y*x.x - d.x*x.y)/s;
    }
    #pragma omp critical
    for (int i = 0; i < 3*nb; i++) sum[i] += L[i];
  }
  printf("# chi %s b1 %s om %s t %s packets %s: per shell e, F_r, F_phi over the start's E\n",
         av[1], av[2], av[3], av[4], av[5]);
  for (int b = 0; b < nb; b++) {
    for (int q = 0; q < 3; q++) printf("%.6e ", sum[3*b+q]/np);
    printf("\n");
  }
}
