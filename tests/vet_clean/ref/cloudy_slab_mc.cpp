// cloudy_slab_mc.cpp: the steady light of cloudy_slab by Monte Carlo (nothing shared with
// the code's rays or spots_ref.cpp: no angles, no steps).
// Reads n1 n2 n3, the faces of r, theta, phi, the cells' chi (all of it) and B (phi, theta,
// r; r fastest).  Gas at rest, constant in a cell; isotropic scattering (1 - eps) chi,
// absorption and emission eps chi (B); dark beyond both r faces (the lower one lies many
// thermal depths down).  Side walls periodic, the direction kept in (r, theta, phi).
// Packets start in the gas, about as many a shell at every depth; exact distances to the
// cells' faces; every stretch of path counts in its cell.
//   cloudy_slab_mc in out m packets seed threads eps
// out: the means over m x m x m cells of E (mean of I over angle), F_r, F_theta, F_phi
// (mean of I n), chi F_r and chi E / chi; B = E of a black body, c = 1; last the light
// through the top over its area.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <thread>
#include <vector>
using Vec = std::vector<double>;

int main(int argc, char **argv) {
  FILE *f = argc < 8 ? nullptr : std::fopen(argv[1], "rb");
  int n[3];
  if (!f || std::fread(n, 4, 3, f) != 3) return 1;
  const int n1 = n[0], n2 = n[1], n3 = n[2];
  const int64_t nc = int64_t(n1)*n2*n3;
  Vec x[3], chi(nc), B(nc);
  size_t got = 0;
  for (int d = 0; d < 3; ++d) {
    x[d].resize(n[d] + 1);
    got += std::fread(x[d].data(), 8, n[d] + 1, f);
  }
  got += std::fread(chi.data(), 8, nc, f);
  got += std::fread(B.data(), 8, nc, f);
  std::fclose(f);
  if (got != size_t(n1 + n2 + n3 + 3 + 2*nc)) return 1;
  const int m = std::atoi(argv[3]), nt = std::atoi(argv[6]);
  const double np = std::atof(argv[4]), eps = std::atof(argv[7]);
  const int64_t seed = std::atoll(argv[5]);
  const int c1 = n1/m, c2 = n2/m, c3 = n3/m;
  const int64_t cc = int64_t(c1)*c2*c3;
  const double wt = x[1][n2] - x[1][0], wp = x[2][n3] - x[2][0];
  const double ca = std::cos(wt), sa = std::sin(wt), cb = std::cos(wp), sb = std::sin(wp);
  Vec cth(n2 + 1), sph(n3 + 1), cph(n3 + 1), vol(nc), cdf(nc + 1, 0.0), wgt(nc);
  for (int j = 0; j <= n2; ++j) {
    cth[j] = std::fabs(x[1][j] - M_PI/2) < 1e-13 ? 0.0 : std::cos(x[1][j]);
  }
  for (int k = 0; k <= n3; ++k) {
    sph[k] = std::sin(x[2][k]);
    cph[k] = std::cos(x[2][k]);
  }
  // where packets start: the emission eps chi B dV, thinned by B^2 and by the escape from
  // the deep, their weight made up for it
  for (int64_t e = 0; e < nc; ++e) {
    const int i = e % n1, j = (e/n1) % n2, k = e/(int64_t(n1)*n2);
    vol[e] = (std::pow(x[0][i+1], 3) - std::pow(x[0][i], 3))/3*(cth[j] - cth[j+1])
             *(x[2][k+1] - x[2][k]);
    const double q = eps*chi[e]*B[e]*vol[e], b = std::max(B[e]/0.75, 1.0);
    const double p = q/(b*b)*(b > 250 ? 1e-3 : 1.0);
    cdf[e+1] = cdf[e] + p;
    wgt[e] = q/p;
  }
  const double P = cdf[nc];
  for (double &w : wgt) w *= P/np;

  std::vector<Vec> sum(nt, Vec(6*cc, 0.0));
  Vec top(nt, 0.0);
  auto work = [&](int t) {
    std::mt19937_64 rng(1000003L*seed + t);
    auto u = [&]() { return ((rng() >> 11) + 0.5)*0x1.0p-53; };
    Vec &A = sum[t];
    const int64_t mine = int64_t(np/nt) + (t < int64_t(np) % nt);
    for (int64_t q0 = 0; q0 < mine; ++q0) {
      int64_t e = std::upper_bound(cdf.begin(), cdf.end(), u()*P) - cdf.begin() - 1;
      e = std::min(e, nc - 1);
      int i = e % n1, j = (e/n1) % n2, k = e/(int64_t(n1)*n2);
      double w = wgt[e];
      const double w0 = w, ra = std::pow(x[0][i], 3), rb = std::pow(x[0][i+1], 3);
      const double r = std::cbrt(ra + u()*(rb - ra));
      const double ct = cth[j] + u()*(cth[j+1] - cth[j]), st = std::sqrt(1 - ct*ct);
      const double ph = x[2][k] + u()*(x[2][k+1] - x[2][k]);
      double p[3] = {r*st*std::cos(ph), r*st*std::sin(ph), r*ct}, v[3];
      // the face just crossed: 1, 2 theta low, high; 3, 4 phi; 5, 6 r; 0 none
      int last = 0;
      auto turn = [&]() {
        const double a = 2*u() - 1, b = 2*M_PI*u(), s = std::sqrt(1 - a*a);
        v[0] = s*std::cos(b);
        v[1] = s*std::sin(b);
        v[2] = a;
        last = 0;
      };
      turn();
      double tau = -std::log(u());
      while (true) {
        e = (int64_t(k)*n2 + j)*n1 + i;
        // the nearest of the cell's faces
        const double b = p[0]*v[0] + p[1]*v[1] + p[2]*v[2];
        const double r2 = p[0]*p[0] + p[1]*p[1] + p[2]*p[2];
        const double D1 = b*b - r2 + x[0][i+1]*x[0][i+1], D0 = b*b - r2 + x[0][i]*x[0][i];
        double s = last == 6 && b >= 0 ? 0.0 : std::max(std::sqrt(std::max(D1, 0.0)) - b,
                                                        0.0);
        int hit = 6;
        if (b < 0 && D0 > 0 && -b - std::sqrt(D0) < s) {
          s = std::max(-b - std::sqrt(D0), 0.0);
          hit = 5;
        }
        for (int q = 0; q < 2; ++q) {     // (cones of constant theta)
          const double c = cth[j+q], a = v[2]*v[2] - c*c, h = p[2]*v[2] - c*c*b;
          const double g = p[2]*p[2] - c*c*r2;
          double y[2] = {-1, -1};
          if (c == 0) {
            if (last != 1 + q && v[2] != 0) y[0] = -p[2]/v[2];
          } else if (last == 1 + q) {      // (on it: the other root)
            y[0] = -2*h/a;
          } else if (h*h - a*g >= 0) {
            const double z = -(h + std::copysign(std::sqrt(h*h - a*g), h));
            y[0] = z/a;
            y[1] = z != 0 ? g/z : -1;
          }
          for (double yy : y) {
            if (yy > 1e-15 && yy < s && (p[2] + v[2]*yy)*c >= 0) {
              s = yy;
              hit = 1 + q;
            }
          }
        }
        for (int q = 0; q < 2; ++q) {     // (planes of constant phi)
          const double a = v[0]*sph[k+q] - v[1]*cph[k+q];
          if (last == 3 + q || (q ? a >= 0 : a <= 0)) continue;
          const double yy = -(p[0]*sph[k+q] - p[1]*cph[k+q])/a;
          if (yy < s) {
            s = std::max(yy, 0.0);
            hit = 3 + q;
          }
        }
        const double X = chi[e], dep = X*s;
        const bool stops = tau < dep;
        if (stops) s = tau/X;
        {                                 // (n in r, theta, phi: at the stretch's middle)
          const double a0 = p[0] + 0.5*s*v[0], a1 = p[1] + 0.5*s*v[1];
          const double a2 = p[2] + 0.5*s*v[2], R = std::hypot(a0, a1);
          const double rm = std::hypot(R, a2), ws = w*s, h = a0*v[0] + a1*v[1];
          double *o = &A[6*((int64_t(k/m)*c2 + j/m)*c1 + i/m)];
          o[0] += ws;
          o[1] += ws*(h + a2*v[2])/rm;
          o[2] += ws*(a2*h/R - R*v[2])/rm;
          o[3] += ws*(a0*v[1] - a1*v[0])/R;
          o[4] += ws*(h + a2*v[2])/rm*X;
          o[5] += ws*X;
        }
        for (int d = 0; d < 3; ++d) p[d] += s*v[d];
        if (stops) {
          w *= 1 - eps;
          if (w < 0.25*w0) {
            if (u() < 0.5) break;
            w *= 2;
          }
          turn();
          tau = -std::log(u());
          continue;
        }
        tau -= dep;
        const bool high = hit % 2 == 0;
        last = high ? hit - 1 : hit + 1;
        if (hit >= 5) {
          i += high ? 1 : -1;
          if (i == n1) top[t] += w;
          if (i < 0 || i == n1) break;
        } else if (hit <= 2) {
          j += high ? 1 : -1;
          if (j < 0 || j == n2) {         // (turn about phi's axis by the wedge's angle)
            const double S = j < 0 ? sa : -sa, R = std::hypot(p[0], p[1]);
            const double c = p[0]/R, y = p[1]/R, vr = v[0]*c + v[1]*y;
            const double vp = -v[0]*y + v[1]*c, vs = vr*ca + v[2]*S, Rn = R*ca + p[2]*S;
            j = j < 0 ? n2 - 1 : 0;
            v[2] = -vr*S + v[2]*ca;
            v[0] = vs*c - vp*y;
            v[1] = vs*y + vp*c;
            p[2] = -R*S + p[2]*ca;
            p[0] = Rn*c;
            p[1] = Rn*y;
          }
        } else {
          k += high ? 1 : -1;
          if (k < 0 || k == n3) {
            const double S = k < 0 ? sb : -sb, a = p[0]*cb - p[1]*S, c = v[0]*cb - v[1]*S;
            k = k < 0 ? n3 - 1 : 0;
            p[1] = p[0]*S + p[1]*cb;
            p[0] = a;
            v[1] = v[0]*S + v[1]*cb;
            v[0] = c;
          }
        }
      }
    }
  };
  std::vector<std::thread> th;
  for (int t = 0; t < nt; ++t) th.emplace_back(work, t);
  for (auto &t : th) t.join();
  Vec out(6*cc, 0.0), cv(cc, 0.0), cx(cc, 0.0);
  double L = 0;
  for (int t = 0; t < nt; ++t) {
    for (int64_t q = 0; q < 6*cc; ++q) out[q] += sum[t][q];
    L += top[t];
  }
  for (int64_t e = 0; e < nc; ++e) {
    const int i = e % n1, j = (e/n1) % n2, k = e/(int64_t(n1)*n2);
    cv[(int64_t(k/m)*c2 + j/m)*c1 + i/m] += vol[e];
    cx[(int64_t(k/m)*c2 + j/m)*c1 + i/m] += chi[e]*vol[e];
  }
  for (int64_t q = 0; q < 6*cc; ++q) out[q] /= (q%6 == 5) ? cx[q/6] : cv[q/6];
  L /= (cth[0] - cth[n2])*wp*x[0][n1]*x[0][n1];
  f = std::fopen(argv[2], "wb");
  std::fwrite(out.data(), 8, out.size(), f);
  std::fwrite(&L, 8, 1, f);
  std::fclose(f);
  return 0;
}
