// spots_ref.cpp: the exact steady light of star_spots, by plain marching of straight rays
// (nothing shared with the code's rays).  Reads n1 n2 n3, the faces of r, theta, phi, the
// atmosphere (chi at tau 1, its radius, H), the number of spots, per spot (x, y, z, width,
// ln of the factors on chi and S), then the cells' chi and S (phi, theta, r; r fastest).
// Writes E = mean of chi I over that of chi (what a cell absorbs is chi E: the E of the
// code's cells; where chi varies inside a cell the volume mean of I is another number) and
// F/c = mean of I n (r, theta, phi components).
//   spots_ref in out rays step seed rule [tau]
//   rays: per cell, in pairs of opposite directions, each pair from its own point of the
//   cell in its own direction (an even 5-D sequence, shifted at random per cell); step: in
//   shell heights; rule: 0 chi and S constant in a cell, 1 ln chi and ln S linear between
//   the cells' centres, 2 the analytic atmosphere and spots, no cells; tau: steps also no
//   deeper than this (down to 1/16 of step), by the chi of the step before.
// Side walls periodic (the direction kept in r, theta, phi); dark beyond both r faces.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>
int main(int argc, char **argv) {
  FILE *f = argc < 7 ? nullptr : std::fopen(argv[1], "rb");
  int n[3];
  if (!f || std::fread(n, 4, 3, f) != 3) return 1;
  const int n1 = n[0], n2 = n[1], n3 = n[2], nc = n1*n2*n3;
  std::vector<double> x[3], at(4), chi(nc), s(nc), out(4L*nc);
  size_t got = 0;
  for (int d = 0; d < 3; ++d) {
    x[d].resize(n[d] + 1);
    got += std::fread(x[d].data(), 8, n[d] + 1, f);
  }
  got += std::fread(at.data(), 8, 4, f);
  const int ns = static_cast<int>(at[3]);
  std::vector<double> sp0(6*ns);
  got += std::fread(sp0.data(), 8, 6*ns, f);
  got += std::fread(chi.data(), 8, nc, f);
  got += std::fread(s.data(), 8, nc, f);
  std::fclose(f);
  if (got != size_t(n1 + n2 + n3 + 7 + 6*ns + 2L*nc)) return 1;
  const long nr = std::atol(argv[3]);
  const int seed = std::atoi(argv[5]), rule = std::atoi(argv[6]);
  const double tl = argc > 7 ? std::atof(argv[7]) : 1e30;
  const double h1 = (x[0][n1]-x[0][0])/n1, h2 = (x[1][n2]-x[1][0])/n2;
  const double h3 = (x[2][n3]-x[2][0])/n3, dm = std::atof(argv[4])*h1;
  const double r0 = x[0][0], r1 = x[0][n1], t0 = x[1][0], t1 = x[1][n2], p0 = x[2][0];
  const double wt = t1 - t0, wp = x[2][n3] - p0;
  std::vector<double> lc(nc), ls(nc);
  for (int c = 0; c < nc; ++c) {
    lc[c] = std::log(chi[c]);
    ls[c] = std::log(s[c]);
  }
  double al[5], g = 1.0;                       // (the root of g^6 = g + 1)
  for (int q = 0; q < 60; ++q) g = std::pow(1.0 + g, 1.0/6.0);
  for (int d = 0; d < 5; ++d) al[d] = std::pow(g, -(d + 1.0));
  // the rule's chi and S at a place inside the walls
  auto gas = [&](double r, double th, double ph, const double *p, double &X, double &S) {
    const double y1 = (r - r0)/h1, y2 = (th - t0)/h2, y3 = (ph - p0)/h3;
    if (rule == 0) {
      const int e = (std::min(int(y3), n3-1)*n2 + std::min(int(y2), n2-1))*n1
                    + std::min(int(y1), n1-1);
      X = chi[e];
      S = s[e];
    } else if (rule == 1) {
      const double z1 = std::min(std::max(y1 - 0.5, 0.0), n1 - 1.000001);
      const double z2 = y2 - 0.5 + n2, z3 = y3 - 0.5 + n3;
      const int a1 = int(z1), a2 = int(z2), a3 = int(z3);
      const double b1 = z1 - a1, b2 = z2 - a2, b3 = z3 - a3;
      double lx = 0, ly = 0;
      for (int q3 = 0; q3 < 2; ++q3) {
        for (int q2 = 0; q2 < 2; ++q2) {
          const int e = (((a3 + q3) % n3)*n2 + (a2 + q2) % n2)*n1 + a1;
          const double v = (q3 ? b3 : 1 - b3)*(q2 ? b2 : 1 - b2);
          lx += v*((1 - b1)*lc[e] + b1*lc[e+1]);
          ly += v*((1 - b1)*ls[e] + b1*ls[e+1]);
        }
      }
      X = std::exp(lx);
      S = std::exp(ly);
    } else {
      const double tau = std::exp(-(r - at[1])/at[2]);
      double lx = 0, ly = 0;
      for (int q0 = 0; q0 < ns; ++q0) {
        const double *z = &sp0[6*q0];
        const double d2 = ((p[0]-z[0])*(p[0]-z[0]) + (p[1]-z[1])*(p[1]-z[1]) +
                           (p[2]-z[2])*(p[2]-z[2]))/(z[3]*z[3]);
        if (d2 > 30) continue;
        const double v = std::exp(-d2);
        lx += v*z[4];
        ly += v*z[5];
      }
      X = at[0]*tau*std::exp(lx);
      S = 0.75*(tau + 2.0/3.0)*std::exp(ly);
    }
  };
#pragma omp parallel for schedule(dynamic, 16)
  for (int c = 0; c < nc; ++c) {
    const int i = c % n1, j = (c/n1) % n2, k = c/(n1*n2);
    std::mt19937_64 rng(1000003L*seed + c);
    double sh[5], a[4] = {0, 0, 0, 0}, wx = 0.0;
    for (double &v : sh) v = std::uniform_real_distribution<double>()(rng);
    for (long q = 0; q < nr; ++q) {
      double u[5];
      for (int d = 0; d < 5; ++d) {
        u[d] = sh[d] + (q/2 + 1)*al[d];
        u[d] -= std::floor(u[d]);
      }
      const double ra = x[0][i], rb = x[0][i+1];
      double r = std::cbrt(ra*ra*ra + u[0]*(rb*rb*rb - ra*ra*ra));
      double ct = std::cos(x[1][j]) + u[1]*(std::cos(x[1][j+1]) - std::cos(x[1][j]));
      double st = std::sqrt(1 - ct*ct), ph = x[2][k] + u[2]*h3;
      double cp = std::cos(ph), sp = std::sin(ph);
      const double sg = (q & 1) ? -1.0 : 1.0;      // (both ways: F free of J's noise)
      const double mu = sg*(2*u[3] - 1), sm = sg*std::sqrt(1 - mu*mu), az = 2*M_PI*u[4];
      const double nl[3] = {mu, sm*std::cos(az), sm*std::sin(az)};   // the light's way
      double p[3] = {r*st*cp, r*st*sp, r*ct};
      auto cart = [&](const double *v, double *w) {
        w[0] = v[0]*st*cp + v[1]*ct*cp - v[2]*sp;
        w[1] = v[0]*st*sp + v[1]*ct*sp + v[2]*cp;
        w[2] = v[0]*ct - v[1]*st;
      };
      double w[3], tr = 1.0, I = 0.0, x0, s0;
      gas(r, std::acos(ct), ph, p, x0, s0);
      cart(nl, w);
      for (double &v : w) v = -v;
      double ds = std::min(dm, std::max(tl/chi[c], dm/16));
      for (int d = 0; d < 3; ++d) p[d] += 0.5*ds*w[d];
      while (tr > 1e-6) {
        r = std::sqrt(p[0]*p[0] + p[1]*p[1] + p[2]*p[2]);
        if (r < r0 || r >= r1) break;
        double th = std::acos(p[2]/r);
        ph = std::atan2(p[1], p[0]);
        if (th < t0 || th >= t1 || ph < p0 || ph >= p0 + wp) {        // the walls' images
          ct = std::cos(th); st = std::sin(th); cp = std::cos(ph); sp = std::sin(ph);
          const double v[3] = {w[0]*st*cp + w[1]*st*sp + w[2]*ct,
                               w[0]*ct*cp + w[1]*ct*sp - w[2]*st, -w[0]*sp + w[1]*cp};
          th += th < t0 ? wt : (th >= t1 ? -wt : 0.0);
          ph += ph < p0 ? wp : (ph >= p0 + wp ? -wp : 0.0);
          ct = std::cos(th); st = std::sin(th); cp = std::cos(ph); sp = std::sin(ph);
          cart(v, w);
          p[0] = r*st*cp; p[1] = r*st*sp; p[2] = r*ct;
        }
        double X, S;
        gas(r, th, ph, p, X, S);
        const double e = std::exp(-X*ds);
        I += tr*(1 - e)*S;
        tr *= e;
        const double dn = std::min(dm, std::max(tl/X, dm/16));
        for (int d = 0; d < 3; ++d) p[d] += 0.5*(ds + dn)*w[d];
        ds = dn;
      }
      a[0] += x0*I;
      wx += x0;
      for (int d = 0; d < 3; ++d) a[d+1] += I*nl[d];
    }
    for (int d = 0; d < 4; ++d) out[4L*c + d] = a[d]/(d ? nr : wx);
  }
  f = std::fopen(argv[2], "wb");
  std::fwrite(out.data(), 8, out.size(), f);
  std::fclose(f);
  return 0;
}
