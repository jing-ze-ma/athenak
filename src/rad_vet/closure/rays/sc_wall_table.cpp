//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_wall_table.cpp
//! \brief curved-mesh rays: the weights of a wall whose image turns the directions, so
//! that uniform light stays uniform and the light that leaves by one wall comes back by
//! the other.
//!
//! Readers q (directions of the ghost) and donors r (of the image cell) with the flux
//! f through the wall, f0(q) = d_q.n, f1(r) = d_r.Mn (M: the turn), set weights W.  The
//! sweep does the inward directions first, so a reader takes donors of its own radial
//! branch: four classes (inward or outward, f > 0 or < 0).  In each class the amounts
//! P(q,r) >= 0 of light hold
//!   Sum_r P = W |f0|(q)           (each row of weights sums to 1: uniform light),
//!   Sum_q P = W |f1|(r) c(r)      (every donor's light comes back c times).
//! c = 1 for all donors is impossible: the set's light differs between the two sides of
//! a class.  c = exp(lambda (1 - b^2)/(b^2 + W)), b the donor's radial cosine (b^2 + W:
//! averaged over its own patch of the sky), lambda from Sum P: the misfit goes to the
//! directions tangential to the shell, light along the radius comes back exactly.
//!
//!  called from: rays/sc_tables.cpp

#include <math.h>

#include <algorithm>
#include <cmath>
#include <vector>

#include "rad_vet/closure/rays/sc_wall_table.hpp"

namespace radvet {

namespace {

//! scale the columns of P to co and the rows to wi in turn, rows last; the worst
//! column's misfit over Sum wi
double Balance(std::vector<double> &P, const std::vector<double> &wi,
               const std::vector<double> &co, const double tot) {
  const int ni = wi.size(), no = co.size();
  std::vector<double> s(no);
  double e = 0.0;
  for (int it = 0; it < 3000; ++it) {
    std::fill(s.begin(), s.end(), 0.0);
    for (int i = 0; i < ni; ++i) {
      for (int o = 0; o < no; ++o) {s[o] += P[i*no + o];}
    }
    e = 0.0;
    for (int o = 0; o < no; ++o) {
      e = std::max(e, std::fabs(s[o] - co[o])/tot);
      s[o] = (s[o] > 0.0) ? co[o]/s[o] : 0.0;
    }
    if (it > 0 && e < 1.0e-12) {break;}
    for (int i = 0; i < ni; ++i) {
      double t = 0.0;
      for (int o = 0; o < no; ++o) {t += (P[i*no + o] *= s[o]);}
      for (int o = 0; o < no; ++o) {P[i*no + o] *= wi[i]/t;}
    }
  }
  return e;
}

//! drop the smallest entries (equal ones together) of the rows with more than nt, where
//! the donor keeps another reader, and balance again, until all rows hold nt: false if
//! the sums cannot be kept
bool Prune(std::vector<double> &P, const std::vector<double> &wi,
           const std::vector<double> &co, const double tot, const int nt, double &e) {
  const int ni = wi.size(), no = co.size();
  while (true) {
    std::vector<int> rd(no, 0);
    for (int q = 0; q < ni*no; ++q) {rd[q % no] += (P[q] > 0.0);}
    std::vector<double> Q = P;
    bool over = false, cut = false;
    for (int i = 0; i < ni; ++i) {
      int c = 0;
      double x = 1.0e300;
      for (int o = 0; o < no; ++o) {
        const double p = P[i*no + o];
        c += (p > 0.0);
        if (p > 0.0 && rd[o] > 1) {x = std::min(x, p);}
      }
      if (c <= nt) {continue;}
      over = true;
      for (int o = 0; o < no; ++o) {
        const double p = P[i*no + o];
        if (!(p > 0.0) || p > x*(1.0 + 1.0e-6)) {continue;}
        int left = 0;
        for (int k = 0; k < ni; ++k) {left += (Q[k*no + o] > 0.0);}
        if (left > 1) {Q[i*no + o] = 0.0; cut = true;}
      }
    }
    if (!over) {return true;}
    const double e2 = cut ? Balance(Q, wi, co, tot) : 1.0;
    if (!(e2 < 1.0e-11)) {return false;}
    P.swap(Q);
    e = e2;
  }
}

}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void ScWallWeights
//! \brief the table of one wall point, at most nt donors per reader.  Start: 1/angle^2
//! for the K nearest donors of each reader and the K nearest readers of each donor (ties
//! included: the same at both walls of a wedge symmetric about its middle), K from 3 up
//! until the sums hold with nt donors.

void ScWallWeights(const std::vector<double> &d, const int n, const int nt,
                   ScWallJob &a) {
  a.r.assign(static_cast<size_t>(n)*nt, 0);
  a.w.assign(static_cast<size_t>(n)*nt, 0.0);
  a.on.assign(n, 0);
  a.err = 0.0;
  double B[2][3][3];   // (e_r, e_theta, e_phi) at the wall point and at its image
  for (int s = 0; s < 2; ++s) {
    const double t = a.th + s*a.dt, p = a.ph + s*a.dp;
    const double z = (s == 1 && a.flip) ? -1.0 : 1.0;
    const double st = std::sin(t), ct = std::cos(t), sp = std::sin(p), cp = std::cos(p);
    const double b[3][3] = {{st*cp, st*sp, ct}, {z*ct*cp, z*ct*sp, -z*st},
                            {-sp, cp, 0.0}};
    for (int c = 0; c < 9; ++c) {B[s][c/3][c%3] = b[c/3][c%3];}
  }
  std::vector<double> x[2];   // (n, 3): each direction in the frame of its own side
  for (int s = 0; s < 2; ++s) {
    x[s].resize(3*n);
    for (int q = 0; q < n; ++q) {
      for (int c = 0; c < 3; ++c) {
        x[s][3*q+c] = d[4*q]*B[s][c][0] + d[4*q+1]*B[s][c][1] + d[4*q+2]*B[s][c][2];
      }
    }
  }
  const int cf = a.phi ? 2 : 1;
  for (int cl = 0; cl < 4; ++cl) {
    const char in = cl & 1;
    const double sg = (cl & 2) ? -1.0 : 1.0;
    std::vector<int> I, O;
    std::vector<double> wi, wo;
    double tot = 0.0, sum = 0.0;
    for (int q = 0; q < n; ++q) {
      const double f0 = sg*x[0][3*q+cf], f1 = sg*x[1][3*q+cf];
      if (a.br[q] == in && f0 > 1.0e-12) {
        I.push_back(q);
        wi.push_back(d[4*q+3]*f0);
        tot += wi.back();
      }
      if (a.br[n+q] == in && f1 > 1.0e-12) {
        O.push_back(q);
        wo.push_back(d[4*q+3]*f1);
        sum += wo.back();
      }
    }
    const int ni = I.size(), no = O.size();
    if (ni == 0 || no == 0) {continue;}
    // lambda by bisection: Sum W |f1| c rises with it
    auto c = [&](const double l, const int o) {
      const double b2 = x[1][3*O[o]]*x[1][3*O[o]];
      return std::exp(std::min(l*(1.0 - b2)/(b2 + d[4*O[o]+3]), 600.0));
    };
    auto total = [&](const double l) {
      double s = 0.0;
      for (int o = 0; o < no; ++o) {s += wo[o]*c(l, o);}
      return s;
    };
    double lo = -1.0, hi = 1.0;
    while (total(lo) > tot && lo > -1.0e6) {lo *= 2.0;}
    while (total(hi) < tot && hi < 1.0e6) {hi *= 2.0;}
    for (int it = 0; it < 100; ++it) {
      const double m = 0.5*(lo + hi);
      if (total(m) < tot) {lo = m;} else {hi = m;}
    }
    std::vector<double> co(no), an(static_cast<size_t>(ni)*no), P;
    sum = total(0.5*(lo + hi));
    for (int o = 0; o < no; ++o) {co[o] = wo[o]*c(0.5*(lo + hi), o)*(tot/sum);}
    for (int i = 0; i < ni; ++i) {
      for (int o = 0; o < no; ++o) {
        const double *u = &x[0][3*I[i]], *v = &x[1][3*O[o]];
        const double m = u[0]*v[0] + u[1]*v[1] + u[2]*v[2];
        an[i*no + o] = std::acos(std::max(std::min(m, 1.0), -1.0));
      }
    }
    double e = 1.0;
    for (int K = 3; K <= std::max(ni, no); ++K) {
      std::vector<double> ri(ni), ro(no), t;
      for (int i = 0; i < ni; ++i) {
        t.assign(an.begin() + i*no, an.begin() + (i + 1)*no);
        std::sort(t.begin(), t.end());
        ri[i] = t[std::min(K, no) - 1] + 1.0e-10;
      }
      for (int o = 0; o < no; ++o) {
        t.resize(ni);
        for (int i = 0; i < ni; ++i) {t[i] = an[i*no + o];}
        std::sort(t.begin(), t.end());
        ro[o] = t[std::min(K, ni) - 1] + 1.0e-10;
      }
      P.assign(static_cast<size_t>(ni)*no, 0.0);
      for (int q = 0; q < ni*no; ++q) {
        if (an[q] <= ri[q/no] || an[q] <= ro[q%no]) {
          const double g = std::max(an[q], 1.0e-6);
          P[q] = wi[q/no]/(g*g);
        }
      }
      e = Balance(P, wi, co, tot);
      if (e < 1.0e-11 && Prune(P, wi, co, tot, nt, e)) {break;}
    }
    // rows: the nt largest, their sum 1 (uniform light whatever the sums above)
    for (int i = 0; i < ni; ++i) {
      std::vector<int> l;
      for (int o = 0; o < no; ++o) {
        if (P[i*no + o] > 0.0) {l.push_back(o);}
      }
      std::sort(l.begin(), l.end(), [&](const int p, const int q) {
        return P[i*no + p] > P[i*no + q];
      });
      if (static_cast<int>(l.size()) > nt) {
        double s = 0.0;
        for (size_t t = nt; t < l.size(); ++t) {s += P[i*no + l[t]];}
        e = std::max(e, s/tot);
        l.resize(nt);
      }
      double s = 0.0;
      for (const int o : l) {s += P[i*no + o];}
      if (!(s > 0.0)) {continue;}
      a.on[I[i]] = 1;
      for (int t = 0; t < nt; ++t) {
        const bool has = t < static_cast<int>(l.size());
        a.r[I[i]*nt + t] = O[l[has ? t : 0]];
        a.w[I[i]*nt + t] = has ? P[i*no + l[t]]/s : 0.0;
      }
    }
    a.err = std::max(a.err, e);
  }
}

}  // namespace radvet
