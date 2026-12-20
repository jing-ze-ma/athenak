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
//! A reader that grazes the wall, one of its 3 nearest donors not leaving by it, keeps
//! these 3: the balance knows donors that leave alone, for it the far ones (a narrow
//! wedge: a whole ring of the set enters by both walls).  What such readers take of a
//! donor is counted in its column; ScWallFac's factor makes good the rest.
//!
//! A pair (q,r) may hold light where r is among the K nearest of q or q of r.  Whether
//! amounts on these pairs can hold both sums is a question of flow (Short), asked before
//! they are balanced: else the balance runs its 3000 rounds for nothing at every K.
//!
//!  called from: rays/sc_tables.cpp

#include <math.h>

#include <algorithm>
#include <cmath>
#include <vector>

#include "rad_vet/closure/rays/sc_wall_table.hpp"

namespace radvet {

namespace {

constexpr double kHeld = 1.0e-11;   // the sums hold: the misfit over the class's light
constexpr int kNear = 24;           // the largest K (a larger one until one is balanced)

//! the amounts P(i, o) > 0 of one class, row by row
struct Cls {
  std::vector<int> i, o;
  std::vector<double> p;
};

//! the share of tot that P's pairs cannot carry from the donors' sums co to the readers'
//! wi: the rest of the largest flow (Dinic).  Over `no` donors the balance's misfit is at
//! least Short/no
double Short(const Cls &P, const std::vector<double> &wi, const std::vector<double> &co,
             const double tot) {
  // nodes: the donors, then the readers; ed: the pairs of each node
  const int ni = wi.size(), no = co.size(), ne = P.p.size(), nv = no + ni;
  const double eps = 1.0e-16*tot;
  std::vector<double> wr(wi), cr(co), f(ne, 0.0);   // (left to fill, left to send, sent)
  std::vector<int> h(nv + 1, 0), ed(2*ne), lv(nv), it(nv), l, path;
  for (int q = 0; q < ne; ++q) {
    ++h[P.o[q] + 1];
    ++h[no + P.i[q] + 1];
  }
  for (int v = 0; v < nv; ++v) {h[v+1] += h[v];}
  it.assign(h.begin(), h.end() - 1);
  for (int q = 0; q < ne; ++q) {
    ed[it[P.o[q]]++] = q;
    ed[it[no + P.i[q]]++] = q;
  }
  auto far = [&](const int v, const int q) {return (v < no) ? no + P.i[q] : P.o[q];};
  while (true) {
    // levels from the donors with light left; a reader gives light back along its pairs
    std::fill(lv.begin(), lv.end(), -1);
    l.clear();
    for (int o = 0; o < no; ++o) {
      if (cr[o] > eps) {
        lv[o] = 0;
        l.push_back(o);
      }
    }
    bool hit = false;
    for (size_t a = 0; a < l.size(); ++a) {
      const int v = l[a];
      hit = hit || (v >= no && wr[v-no] > eps);
      for (int c = h[v]; c < h[v+1]; ++c) {
        const int u = far(v, ed[c]);
        if (lv[u] >= 0 || (v >= no && !(f[ed[c]] > eps))) {continue;}
        lv[u] = lv[v] + 1;
        l.push_back(u);
      }
    }
    if (!hit) {break;}
    std::copy(h.begin(), h.end() - 1, it.begin());
    for (int o = 0; o < no; ++o) {
      int v = o;
      path.clear();
      while (cr[o] > eps) {
        if (v >= no && wr[v-no] > eps) {   // a path: send what it carries, start again
          double x = std::min(cr[o], wr[v-no]);
          for (size_t t = 1; t < path.size(); t += 2) {x = std::min(x, f[path[t]]);}
          for (size_t t = 0; t < path.size(); ++t) {f[path[t]] += (t & 1) ? -x : x;}
          cr[o] -= x;
          wr[v-no] -= x;
          v = o;
          path.clear();
          continue;
        }
        for (; it[v] < h[v+1]; ++it[v]) {
          const int q = ed[it[v]];
          if (lv[far(v, q)] == lv[v] + 1 && (v < no || f[q] > eps)) {break;}
        }
        if (it[v] < h[v+1]) {
          path.push_back(ed[it[v]]);
          v = far(v, path.back());
        } else if (path.empty()) {
          break;
        } else {
          v = far(v, path.back());
          path.pop_back();
          ++it[v];
        }
      }
    }
  }
  double s = 0.0;
  for (int o = 0; o < no; ++o) {s += cr[o];}
  return s/tot;
}

//! scale the columns of P to co and the rows to wi in turn, rows last; the worst
//! column's misfit over tot = Sum wi.  (The rows' scale wi/t once per row, and applied in
//! the next round's column pass: the same products and sums in the same order, bit for
//! bit, at two passes over the pairs a round, not three, and no division per pair)
double Balance(Cls &P, const std::vector<double> &wi, const std::vector<double> &co,
               const double tot) {
  const size_t ne = P.p.size(), no = co.size(), ni = wi.size();
  std::vector<double> s(no), t(ni), sc(ni);
  double *p = P.p.data(), *ps = s.data(), *pt = t.data(), *pc = sc.data();
  const int *pi = P.i.data(), *po = P.o.data();
  bool row = false;   // the rows' scale sc waits for the next pass
  double e = 0.0;
  for (int it = 0; it < 3000; ++it) {
    std::fill(s.begin(), s.end(), 0.0);
    if (row) {
      for (size_t q = 0; q < ne; ++q) {ps[po[q]] += (p[q] *= pc[pi[q]]);}
      row = false;
    } else {
      for (size_t q = 0; q < ne; ++q) {ps[po[q]] += p[q];}
    }
    e = 0.0;
    for (size_t o = 0; o < no; ++o) {
      e = std::max(e, std::fabs(ps[o] - co[o])/tot);
      ps[o] = (ps[o] > 0.0) ? co[o]/ps[o] : 0.0;
    }
    if (it > 0 && e < 1.0e-12) {break;}
    std::fill(t.begin(), t.end(), 0.0);
    for (size_t q = 0; q < ne; ++q) {pt[pi[q]] += (p[q] *= ps[po[q]]);}
    if (!(*std::min_element(t.begin(), t.end()) > 0.0)) {return 1.0;}   // (no donor)
    for (size_t i = 0; i < ni; ++i) {pc[i] = wi[i]/pt[i];}
    row = true;
  }
  if (row) {
    for (size_t q = 0; q < ne; ++q) {p[q] *= pc[pi[q]];}
  }
  return e;
}

//! drop the smallest entries (equal ones together) of the rows with more than nt, where
//! the donor keeps another reader, and balance again, until all rows hold nt: false if
//! the sums cannot be kept
bool Prune(Cls &P, const std::vector<double> &wi, const std::vector<double> &co,
           const double tot, const int nt, double &e) {
  while (true) {
    std::vector<int> rd(co.size(), 0), c(wi.size(), 0);
    std::vector<double> x(wi.size(), 1.0e300);
    const size_t ne = P.p.size();
    for (size_t q = 0; q < ne; ++q) {
      ++rd[P.o[q]];
      ++c[P.i[q]];
    }
    if (*std::max_element(c.begin(), c.end()) <= nt) {return true;}
    for (size_t q = 0; q < ne; ++q) {
      if (rd[P.o[q]] > 1) {x[P.i[q]] = std::min(x[P.i[q]], P.p[q]);}
    }
    Cls Q;
    for (size_t q = 0; q < ne; ++q) {
      const int i = P.i[q];
      if (c[i] > nt && P.p[q] <= x[i]*(1.0 + 1.0e-6) && rd[P.o[q]] > 1) {
        --rd[P.o[q]];
        continue;
      }
      Q.i.push_back(i);
      Q.o.push_back(P.o[q]);
      Q.p.push_back(P.p[q]);
    }
    if (Q.p.size() == ne) {return false;}
    if (Short(Q, wi, co, tot) > kHeld*2.0*co.size()) {return false;}
    const double e2 = Balance(Q, wi, co, tot);
    if (!(e2 < kHeld)) {return false;}
    P = Q;
    e = e2;
  }
}

}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void ScWallWeights
//! \brief the table of one wall point, at most nt donors per reader.  Start: 1/angle^2
//! for the K nearest donors of each reader and the K nearest readers of each donor (ties
//! included: the same at both walls of a wedge symmetric about its middle), K from 3 up
//! until the sums hold with nt donors, at most kNear: the launch stars' walls take K = 3
//! to 5 (bsg's up to 11), the suite's decks of 126 directions up to 19; what is not held
//! at 12 misses as much at any larger K.  Where none holds (few readers, more donors than
//! nt each can serve) the K whose nt largest amounts per reader miss the donors' sums
//! least: by 1e-12 to 7e-2 of the class's light, where the 3 nearest donors miss them by
//! 0.1 to 0.9; a.err says by how much.  The 3 nearest where no K can be balanced at all.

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
    std::vector<double> wi, wo, tk(n, 0.0);
    double tot = 0.0;
    for (int q = 0; q < n; ++q) {
      const double f0 = sg*x[0][3*q+cf], f1 = sg*x[1][3*q+cf];
      if (a.br[q] == in && f0 > 1.0e-12) {
        bool graze = false;
        for (int t = 0; t < 3; ++t) {
          graze = graze || (a.w3[3*q+t] > 0.0 && !(sg*x[1][3*a.r3[3*q+t]+cf] > 1.0e-12));
        }
        if (graze) {
          a.on[q] = 1;
          for (int t = 0; t < nt; ++t) {
            a.r[q*nt + t] = a.r3[3*q + ((t < 3) ? t : 0)];
            a.w[q*nt + t] = (t < 3) ? a.w3[3*q+t] : 0.0;
            tk[a.r[q*nt + t]] += d[4*q+3]*f0*a.w[q*nt + t];
          }
        } else {
          I.push_back(q);
          wi.push_back(d[4*q+3]*f0);
          tot += wi.back();
        }
      }
      if (a.br[n+q] == in && f1 > 1.0e-12) {
        O.push_back(q);
        wo.push_back(d[4*q+3]*f1);
      }
    }
    const int ni = I.size(), no = O.size();
    if (ni == 0 || no == 0) {continue;}
    // lambda by bisection: Sum W |f1| c less the grazing readers' share rises with it
    auto c = [&](const double l, const int o) {
      const double b2 = x[1][3*O[o]]*x[1][3*O[o]];
      const double g = std::exp(std::min(l*(1.0 - b2)/(b2 + d[4*O[o]+3]), 600.0));
      return std::max(wo[o]*g - tk[O[o]], 0.0);
    };
    auto total = [&](const double l) {
      double s = 0.0;
      for (int o = 0; o < no; ++o) {s += c(l, o);}
      return s;
    };
    double lo = -1.0, hi = 1.0;
    while (total(lo) > tot && lo > -1.0e6) {lo *= 2.0;}
    while (total(hi) < tot && hi < 1.0e6) {hi *= 2.0;}
    for (int it = 0; it < 100; ++it) {
      const double m = 0.5*(lo + hi);
      if (total(m) < tot) {lo = m;} else {hi = m;}
    }
    std::vector<double> co(no), an(static_cast<size_t>(ni)*no);
    Cls P;
    const double sum = total(0.5*(lo + hi));
    for (int o = 0; o < no; ++o) {co[o] = c(0.5*(lo + hi), o)*(tot/sum);}
    for (int i = 0; i < ni; ++i) {
      for (int o = 0; o < no; ++o) {
        const double *u = &x[0][3*I[i]], *v = &x[1][3*O[o]];
        const double m = u[0]*v[0] + u[1]*v[1] + u[2]*v[2];
        an[i*no + o] = std::acos(std::max(std::min(m, 1.0), -1.0));
      }
    }
    // the nt largest amounts of each row, and the donor sums' misfit with the rows' sums
    // made up again
    auto rows = [&](const Cls &A, std::vector<std::vector<int>> &row) {
      std::vector<double> sum(no, 0.0);
      row.assign(ni, std::vector<int>());
      for (size_t q = 0; q < A.p.size(); ++q) {
        if (A.p[q] > 0.0) {row[A.i[q]].push_back(q);}
      }
      for (int i = 0; i < ni; ++i) {
        std::vector<int> &l = row[i];
        std::sort(l.begin(), l.end(), [&](const int p, const int q) {
          return (A.p[p] != A.p[q]) ? (A.p[p] > A.p[q]) : (p < q);
        });
        if (static_cast<int>(l.size()) > nt) {l.resize(nt);}
        double s = 0.0;
        for (const int q : l) {s += A.p[q];}
        for (const int q : l) {sum[A.o[q]] += A.p[q]*(wi[i]/s);}
      }
      double x = 0.0;
      for (int o = 0; o < no; ++o) {x = std::max(x, std::fabs(sum[o] - co[o])/tot);}
      return x;
    };
    std::vector<std::vector<int>> row;
    double e = 1.0, eb = 1.0;
    bool held = false;
    Cls B;   // the best so far, where none holds
    size_t last = 0;
    for (int K = 3; last < static_cast<size_t>(ni)*no &&
                    (K <= kNear || B.p.empty()); ++K) {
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
      P = Cls();
      for (int q = 0; q < ni*no; ++q) {
        if (an[q] <= ri[q/no] || an[q] <= ro[q%no]) {
          const double g = std::max(an[q], 1.0e-6);
          P.i.push_back(q/no);
          P.o.push_back(q%no);
          P.p.push_back(wi[q/no]/(g*g));
        }
      }
      if (P.p.size() == last) {continue;}   // (no new pair: as the K before)
      last = P.p.size();
      if (Short(P, wi, co, tot) > kHeld*2.0*no) {continue;}
      e = Balance(P, wi, co, tot);
      if (!(e < kHeld)) {continue;}
      held = Prune(P, wi, co, tot, nt, e);
      if (held) {break;}
      // (by a margin: the two walls of a symmetric wedge differ by round-off)
      const double x = rows(P, row);
      if (x < 0.9*eb) {
        eb = x;
        B = P;
      }
    }
    if (!held) {
      e = eb;
      P = B;
      for (int i = 0; i < ni && B.p.empty(); ++i) {   // (none could be balanced)
        const int q = I[i];
        a.on[q] = 1;
        for (int t = 0; t < nt; ++t) {
          a.r[q*nt + t] = a.r3[3*q + ((t < 3) ? t : 0)];
          a.w[q*nt + t] = (t < 3) ? a.w3[3*q+t] : 0.0;
        }
      }
    }
    rows(P, row);
    // rows: their sum 1 (uniform light whatever the sums above)
    for (int i = 0; i < ni; ++i) {
      const std::vector<int> &l = row[i];
      double s = 0.0;
      for (const int q : l) {s += P.p[q];}
      if (!(s > 0.0)) {continue;}
      a.on[I[i]] = 1;
      for (int t = 0; t < nt; ++t) {
        const bool has = t < static_cast<int>(l.size());
        a.r[I[i]*nt + t] = O[P.o[l[has ? t : 0]]];
        a.w[I[i]*nt + t] = has ? P.p[l[t]]/s : 0.0;
      }
    }
    a.err = std::max(a.err, e);
  }
}

}  // namespace radvet
