#ifndef RAD_VET_CLOSURE_RAYS_LC_TALLY_HPP_
#define RAD_VET_CLOSURE_RAYS_LC_TALLY_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file lc_tally.hpp
//! \brief the sums of the lines' light: the slots of a cell (LcSlot), the part of
//! uniform light in them, a face's light from the sums on either side (LcEdges), and the
//! order in which the sums of several ranks are added (LcSums)

#include "athena.hpp"
#include "rad_vet/closure/rays/lc_cells.hpp"
#include "rad_vet/closure/rays/lc_state.hpp"

namespace radvet {

// tally slots (per cell): moments (of K theta theta, phi phi, theta phi: the r row is the
// two half ranges' sum, LcKat), then of each low face (r, theta, phi) 5: sum D, sum I,
// sum f_c I, what the cell below sends up less what the cell sends down (of I: both
// together)
enum LcSlot {LC_J = 0, LC_K = 1, LC_HP = 4, LC_HM = 7, LC_KM = 10, LC_KP = 13,
             LC_C1 = 22, LC_X = 23, LC_F = 24, LC_N = 39};

// K's component a (rr, tt, pp, rt, rp, tp) from the slots g(s)
template <class G> KOKKOS_INLINE_FUNCTION
Real LcKat(const G &g, const int a) {
  if (a == 0) {return g(LC_KM) + g(LC_KP);}
  if (a == 3 || a == 4) {return g(LC_KM+a-2) + g(LC_KP+a-2);}
  return g((a == 5) ? LC_K+2 : LC_K+a-1);
}

// a direction n (the frame at the cell's centre) as the light's own r sees it where it
// is: turned by the rotation that takes r at the crossing's middle to r at the centre, so
// that the light of a round star has the same moments wherever in the cell its few lines
// run.  By the centre's r a line's mu was wrong by the way between the two, and which
// lines cross a cell changes from shell to shell: H and K jumped by 1e-3 on any mesh.  x:
// the middle's place, twice (LcRec); t: r's turn along the two level axes a half cell
// either way (LcData::tn)
KOKKOS_INLINE_FUNCTION
void LcAtPlace(const Real t0, const Real t1, const Real t2, const Real t3,
               const float *x, Real (&n)[3]) {
  const Real a = 0.5*Kokkos::fma(static_cast<Real>(x[1]), t0, x[2]*t2);
  const Real b = 0.5*Kokkos::fma(static_cast<Real>(x[1]), t1, x[2]*t3);
  const Real c = sqrt(1.0 - a*a - b*b), h = a*n[1] + b*n[2], y = n[0] + h/(1.0 + c);
  n[0] = Kokkos::fma(c, n[0], h);
  n[1] -= a*y;
  n[2] -= b*y;
}

// uniform light's moment of tally slot s, a unit J
KOKKOS_INLINE_FUNCTION
Real LcEven(const int s) {
  if (s == LC_K || s == LC_K + 1) {return 1.0/3.0;}
  if (s >= LC_HP && s < LC_KM) {return (s < LC_HM) ? 0.25 : -0.25;}
  return (s == LC_KM || s == LC_KP || s == LC_KP + 4 || s == LC_KP + 8) ? 1.0/6.0
                                                                            : 0.0;
}

// J + 3 n.H has the flux H, but a cell's few lines give it 3 K_1 H, K_1 uniform light's K
// by the same lines, 1/3 to some %: the light of moving gas, 4 beta.n J, had that error
// of its flux.  d: what the half ranges p and m (their sum the flux) of the share e of
// the light (LcUniform's: a beam's flux has no such error) miss, H by (1 - e) H + 3 e
// K_1 H = p + m.  K_1 as sum v n, what the lines do: they emit by their direction n in
// the cell's axes, the flux is summed along v, n as the light's own r has it
// (LcAtPlace); by sum v v the flux was 2e-3 off in cells of 11 degrees.  g(s,b): half
// range s's (0-2 up, 3-5 down) sum of v n_b (LcData::aim); n: the third half range's
// normal (0, n0, n1)
template <class G>
KOKKOS_INLINE_FUNCTION void LcLevelFlux(const G &g, const Real e, const Real n0,
                                        const Real n1, const Real (&p)[3],
                                        const Real (&m)[3], Real (&dp)[3],
                                        Real (&dm)[3]) {
  const Real n[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, n0, n1}};
  const Real t = 3.0*e, u = 1.0 - e;
  Real a[3][3], c[3][3], h[3] = {0.0, 0.0, 0.0}, det = 0.0;
  for (int q = 0; q < 3; ++q) {
    for (int b = 0; b < 3; ++b) {a[q][b] = u*n[q][b] + t*(g(q,b) + g(q+3,b));}
  }
  for (int q = 0; q < 3; ++q) {   // (the rows' cross products: a^-1's columns times det)
    const Real *y = a[(q+1)%3], *z = a[(q+2)%3];
    for (int b = 0; b < 3; ++b) {c[q][b] = y[(b+1)%3]*z[(b+2)%3] - y[(b+2)%3]*z[(b+1)%3];}
  }
  for (int b = 0; b < 3; ++b) {det += a[0][b]*c[0][b];}
  for (int q = 0; q < 3; ++q) {
    for (int b = 0; b < 3; ++b) {h[b] += (p[q] + m[q])*c[q][b]/det;}
  }
  for (int q = 0; q < 3; ++q) {
    Real f = 0.0, x = 0.0, y = 0.0;
    for (int b = 0; b < 3; ++b) {f += n[q][b]*h[b]; x += g(q,b)*h[b]; y += g(q+3,b)*h[b];}
    dp[q] = t*(f/6.0 - x);
    dm[q] = t*(f/6.0 - y);
  }
}

// the uniform light that a cell's light holds: a cell's few lines miss uniform light's
// half ranges and K by some %, and only this part of its light may be mended by that
// (from all of J the half ranges of a beam, and the dark sides of a cell above the star,
// went below 0). m(s): the raw moment, g(s) uniform light's by the same lines, a unit J;
// j: J.  Each pair of opposite half ranges (of H and of K, along the three axes) holds
// 2/(1/p + 1/q), p and q their brightness: J less the square of what a gradient puts
// between them; the least of the six.
template <class F, class G> KOKKOS_INLINE_FUNCTION
Real LcUniform(const F &m, const G &g, const Real j) {
  Real b = j;
  auto pair = [&](const Real mp, const Real gp, const Real mq, const Real gq) {
    const Real x = (gp == 0.0) ? 0.0 : gp/mp, y = (gq == 0.0) ? 0.0 : gq/mq;   // 1/p, 1/q
    if (!(x >= 0.0 && y >= 0.0)) {
      b = 0.0;
    } else if (x + y > 0.0) {
      b = fmin(b, 2.0/(x + y));
    }
  };
  for (int a = 0; a < 3; ++a) {
    const int k = LC_KP + 4*a;
    pair(m(LC_HP+a), g(LC_HP+a), m(LC_HM+a), g(LC_HM+a));
    if (a == 0) {
      pair(m(k), g(k), m(LC_KM), g(LC_KM));
    } else {
      pair(m(k), g(k), m(LC_K+a-1) - m(k), g(LC_K+a-1) - g(k));
    }
  }
  return b;
}

// the share of the shell-mean star's light that is in a cell's (or through a face): all
// of it where the light is at least as bright (lc_shell.cpp)
KOKKOS_INLINE_FUNCTION
Real LcCommon(const Real full, const Real mean) {
  return (mean > 0.0) ? fmin(1.0, full/mean) : 0.0;
}

// a cell's faces: r, theta, phi (low, high)
struct LcArea {Real r0, r1, t0, t1, p0, p1;};

// the light through face f of cell t, along the axis f/2, in the layer of its shell (the
// finer one beside the face): net light, light, its momentum along r, theta, phi, from
// the tallies u(r, dir, t) of the cells' low faces and the rows b(r, row, t) of
// LcData::bus (t: a cell of the lane).  h(r, row): what enters at the top
struct LcEdges {
  LcCells ce;
  DvceArray1D<LcArea> ar;
  int n1, nct;
  bool x0, x1;
  KOKKOS_INLINE_FUNCTION
  Real Area(const int f, const int c) const {
    const LcArea A = ar(ce.sl(c).r);
    const Real s = (f < 2)
                       ? (f ? A.r1 : A.r0)
                       : ((f < 4) ? ((f & 1) ? A.t1 : A.t0) : ((f & 1) ? A.p1 : A.p0));
    return (s > 1.0e-12*A.r0) ? s : 0.0;   // (0: the axis)
  }
  // (a high row's, else -1: LcShell::ht)
  KOKKOS_INLINE_FUNCTION
  int Row(const int f, const int64_t t, const LcSlt &p, const LcShell &e) const {
    if (ce.g == LC_CART) {
      const LcPos o = ce.Pos(t);
      const int u = ce.U3(p.i);
      if (f == 3 && ce.op[0] && o.j == e.n2 - 1) {return e.ht + p.k;}
      return (f == 5 && ce.op[1] && o.k == e.n3 - 1) ? e.ht + (ce.op[0] ? u : 0) + p.j
                                                     : -1;
    }
    if (ce.g == LC_CS) {
      const int h = e.n2/2;
      return (f == 3 && p.j == h - 1) ? e.ht + p.k
                                      : ((f == 5 && p.k == h - 1) ? e.ht + h + p.j : -1);
    }
    return (f == 3 && p.j == e.n2 - 1 && ce.w[1] != 0) ? e.ht + p.k : -1;
  }
  template <class U, class B, class H>
  KOKKOS_INLINE_FUNCTION void Sum(const int f, const int64_t t, const U &u, const B &b,
                                  const H &h, Real *o) const {
    const int c = static_cast<int>(t/ce.n), dir = f/2;
    const LcSlt p = ce.sl(c);
    const LcShell e = ce.sh(p.i);
    const bool hi = (f & 1);
    const int q = c - e.c0, gi = p.i + (f == 1);
    const bool top = (dir == 0 && gi == n1);
    const int no = (dir == 0 && gi > 0 && !top) ? ce.sh(hi ? gi : gi - 1).n2 : e.n2;
    const int y = Row(f, t, p, e);
    // (the cell whose low face it is)
    int64_t z = t;
    if (hi && !top && no == e.n2 && y < 0) {
      z = (dir == 0) ? t + static_cast<int64_t>(ce.sh(gi).c0 - e.c0)*ce.n :
                       ce.Cell(ce.Next(ce.Pos(t), f));
    }
    for (int r = 0; r < 5; ++r) {
      const Real s = (r == 1) ? 1.0 : -1.0;
      if (top) {
        const Real x = b(r, e.hr + q, t);
        o[r] = x + s*(x1 ? ((r == 2) ? -x : x) : h(r, e.hr + q));   // (x1: a mirror)
      } else if (no < e.n2 &&
                 hi) {   // (a coarser cell above, its light by where it lands)
        o[r] = b(r, e.hr + q, t) + s*b(r, nct + e.ld[1] + q, t);
      } else if (y >= 0) {
        const Real x = b(r, y, t);
        o[r] = (ce.w[1] == 1) ? x + s*((r == 3) ? -x : x) : x;
      } else {
        const Real v = u(r, dir, z), m = s*v;
        o[r] = v;
        if (dir == 0 && gi == 0) {o[r] += x0 ? ((r == 2) ? -m : m) : b(r, q, t);}
        if (no < e.n2) {o[r] += b(r, nct + e.ld[0] + q, t);}
        if (f == 2 && p.j == 0 && ce.w[0] == 1) {o[r] += (r == 3) ? -m : m;}
      }
    }
  }
};

// the same from one lane's tallies: u (tally slot, slot), b (sum, row)
struct LcSide {
  LcEdges g;
  DvceArray2D<Real> u, b;
  KOKKOS_INLINE_FUNCTION
  void Sum(const int f, const int64_t t, const Real top, const LcSide &w,
           Real *o) const {
    g.Sum(f, t,
          [&](const int r, const int dir, const int64_t z) {
            return u(LC_F + 5*dir + r, z/g.ce.n);
          },
          [&](const int r, const int y, const int64_t) {return b(r, y);},
          [&](const int r, const int y) {return (r == 0) ? 0.0 : top*w.b(r, y);}, o);
  }
};

// a MeshBlock's face along dir (hi: 1 the high end's) as the tables have it: a cell
// beside it (its global place), the face f_ of that cell in the mesh's axes and lf in the
// lane's frame
struct LcFaceAt {
  int64_t tc;
  int io, cj, ck, f_, lf;
  bool in, edge;
  KOKKOS_INLINE_FUNCTION
  LcFaceAt(const LcCells &ce, const int n1, const int n2, const bool per, const int dir,
           const int hi, const int gi, const int gj, const int gk) {
    const bool cub = (ce.g == LC_CS);
    // (a periodic x1's last face: its first one)
    const bool wrap = (per && dir == 0 && gi == n1);
    io = wrap ? 0 : ((dir == 0 && hi) ? gi - 1 : gi);
    in = (dir == 0 && gi > 0 && gi < n1);
    // cs: a panel's high face lies in its last cells' slots, any other high one is the
    // low one of the cell beside it, from the same numbers
    edge = cub && dir > 0 && hi && ((dir == 1) ? gj : gk % n2) % n2 == 0;
    const int back = (cub && !edge) ? 0 : 1;
    f_ = 2*dir + (((dir == 0 || back) && !wrap) ? hi : 0);
    cj = gj - (dir == 1 && hi && back);
    ck = gk - (dir == 2 && hi && back);
  }
  KOKKOS_INLINE_FUNCTION
  void Frame(const LcCells &ce) {
    tc = ce.Num(io, cj, ck);
    lf = ce.OfMesh(f_, (ce.g == LC_CS) ? tc % ce.n : 0);
  }
};

// a face's light (sums f, uniform light's o) as the rows take it: the net flux, the light
// in units of uniform light, the momentum flux with uniform light's exact
KOKKOS_INLINE_FUNCTION
void LcFace(const Real *f, const Real *o, const Real wa, const int dir, Real *y) {
  const Real mi = (o[1] > 0.0) ? f[1]/o[1] : 0.0;
  y[0] = wa*f[0];
  y[1] = mi;
  for (int c = 0; c < 3; ++c) {
    y[2+c] = wa*(f[2+c] - mi*o[2+c]) + ((c == dir) ? mi/3.0 : 0.0);
  }
}

constexpr int kLcRanks = 64;
constexpr int kLcOpen = 16;    // (more than 2 log2 of the leaves: a rank's sums)

// x[0 .. n-1] summed as the leaves are: pairs, pairs of pairs, ..
KOKKOS_INLINE_FUNCTION
Real LcTree(Real *x, const int n) {
  for (int m = 1; m < n; m *= 2) {
    for (int r = 0; r + m < n; r += 2*m) {x[r] += x[r+m];}
  }
  return x[0];
}

// the ranks' sums, in the leaves' order, added as the tree goes on (LcShare)
struct LcSums {
  int n = 1;
  unsigned char a[kLcRanks] = {}, b[kLcRanks] = {};   // (n - 1 steps: x[a] += x[b])
  KOKKOS_INLINE_FUNCTION Real operator()(Real *x) const {
    for (int q = 0; q + 1 < n; ++q) {x[a[q]] += x[b[q]];}
    return x[0];
  }
};

}  // namespace radvet
#endif  // RAD_VET_CLOSURE_RAYS_LC_TALLY_HPP_
