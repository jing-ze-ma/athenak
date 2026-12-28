#ifndef RAD_VET_CLOSURE_RAYS_LC_STATE_HPP_
#define RAD_VET_CLOSURE_RAYS_LC_STATE_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file lc_state.hpp
//! \brief a cell as the walk along the lines reads it: opacity, source, velocity, its
//! slopes, what they were at the step's two past states, the mean place of its crossings,
//! and the values of the source that it shares with the cells around it
//!
//! Along a line: Sx(x) = the comoving source, linear between two crossings, ONE value per
//! crossing for both cells and both ways; the source a way sees is T = xa Sx + xb, with
//!   xa = chi_l Gamma^-4/(chi_l + q'), xb = q' I_old/(chi_l + q'), chi_l = chi Gamma,
//! q' = q, the time term's 1/(c dt).  Transported is D = I - Sx, so a face's net light is
//! the sum of the exits' D.

#include <cmath>

#include "athena.hpp"

namespace radvet {



// the lines' own arithmetic and storage: double (float, with -D VET_LC_FLOAT, leaves
// 6e-8 in uniform light)
#ifdef VET_LC_FLOAT
using LcReal = float;
#else
using LcReal = double;
#endif

struct LcCell {LcReal chi, s;};            // comoving
struct LcVec {LcReal a, b, c, d;};         // beta and gamma
struct LcSlope {LcReal a, b, c;};          // slopes of S (half a cell)

// a cell as it was at one of the step's two past states, V, beside what it is now: 1 -
// S_V/S and 1 - chi_V/chi, the slopes of S less those of S_V (by the same rule) and beta
// - beta_V.  As the walk reads it S, chi and the slopes are LcOne's, with their own
// gammas (LcWalkRate); all are 0 for a cell that has not changed.  Where the walk reads
// shared values (LcData::wall) g is 1 - E_V/E, dS/dE less its past one, 1 - chi_V/chi
// comoving
struct LcWas {
  float s = 0.0f, c = 0.0f, g[3] = {0.0f, 0.0f, 0.0f}, b[3] = {0.0f, 0.0f, 0.0f};
};

struct alignas(16) LcRate {LcWas a, b;};   // the step's I^n; x (LcLoad)

// 1 - (gamma_V/gamma)^2 of a cell with beta b
template <class V>
KOKKOS_INLINE_FUNCTION Real LcGamWas(const V &b, const LcWas &r) {
  const Real u[3] = {b.a, b.b, b.c};
  Real d = 0.0, w = 1.0;
  for (int a = 0; a < 3; ++a) {
    const Real y = u[a] - r.b[a];
    d += r.b[a]*(u[a] + y);
    w -= y*y;
  }
  return d/w;
}

// what the walk reads of a cell, 48 bytes: chi gamma and S/gamma^4, so that a crossing
// needs no gamma (depth chi (1 - b.n) len, T = S/(1 - b.n)^4), the slopes of this S, beta
// S is the one at the cell's centre as its crossings' mean place counts it: o less than
// the cell's (LcPlace), so that the lines emit chi S_c V whatever the slopes
struct alignas(16) LcOne {double chi, s; float g[3], b[3]; double o = 0.0;};

// The mean place X of a slot's crossings, by weight and length, each way by what it emits
// of a unit chi S, (1 - b.n)^-3: a slope g of S adds g.X to the cell's mean S, and with
// it to the light the solver is told, whatever chi is.  Both ways run through the same
// places: together they count sum_m (m + 1)(2m + 1) u^2m, u = b.n, so the means of n's
// products of degree 2m, alone and times the place, made with the lines, serve any b.  Up
// to u^6: the rest is 45 b^8 of X (b .01: none in a double; .1: 5e-7; .3: 3e-3), and what
// it leaves of g.X is told as such (LC_X), so that the light's balance does not see it
constexpr int LC_PM = 3, LC_PN = 50;   // the highest m; products of degree 0, 2, .. 2m

// f(which, the product b0^i b1^j b2^k, i, j, k) of every one up to degree 2 m
template <class V, class F>
KOKKOS_INLINE_FUNCTION void LcProducts(const V &b, const int m, const F &f) {
  Real p[3][2*LC_PM+1];   // (powers)
  for (int a = 0; a < 3; ++a) {
    p[a][0] = 1.0;
    for (int i = 1; i <= 2*m; ++i) {p[a][i] = p[a][i-1]*b[a];}
  }
  int e = 0;
  for (int d = 0; d <= 2*m; d += 2) {
    for (int i = 0; i <= d; ++i) {
      for (int j = 0; j <= d - i; ++j) {
        f(e++, p[0][i]*p[1][j]*p[2][d-i-j], i, j, d - i - j);
      }
    }
  }
}

// a product's factor in the sum
inline Real LcFactor(const int i, const int j, const int k) {
  auto q = [](const int n) {return std::tgamma(n + 1.0);};
  const int m = (i + j + k)/2;
  return (m + 1)*(2*m + 1)*std::round(q(2*m)/(q(i)*q(j)*q(k)));
}

struct LcPlace {
  // (4 product + (0: its mean; 1 + a: times x_a), slot), with the product's factor
  DvceArray2D<Real> t;
  template <class V>
  KOKKOS_INLINE_FUNCTION void operator()(const int c, const V &b, Real (&X)[3]) const {
    for (int a = 0; a < 3; ++a) {X[a] = t(1+a,c);}
    const Real u = static_cast<Real>(b[0])*b[0] + static_cast<Real>(b[1])*b[1] +
                   static_cast<Real>(b[2])*b[2];
    if (u == 0) {return;}
    // (as far as the next degree is above 1e-12 of it)
    const int m = (15*u*u < 1.0e-12) ? 1 : ((28*u*u*u < 1.0e-12) ? 2 : LC_PM);
    Real s[4] = {0.0, 0.0, 0.0, 0.0};
    LcProducts(b, m, [&](const int e, const Real y, const int, const int, const int) {
      for (int a = 0; a < 4; ++a) {s[a] = Kokkos::fma(y, t(4*e+a,c), s[a]);}
    });
    for (int a = 0; a < 3; ++a) {X[a] = s[1+a]/s[0];}
  }
};

// what the mean place takes off S less what it took off a past state's: 0 to the last bit
// where nothing has changed (X: the place now)
KOKKOS_INLINE_FUNCTION
Real LcShift(const LcPlace &pl, const int c, const LcOne &o, const Real (&X)[3],
             const LcWas &r) {
  Real y = 0.0;
  for (int a = 0; a < 3; ++a) {y += static_cast<Real>(r.g[a])*X[a];}
  if (r.b[0] != 0 || r.b[1] != 0 || r.b[2] != 0) {
    const float v[3] = {o.b[0] - r.b[0], o.b[1] - r.b[1], o.b[2] - r.b[2]};
    Real Y[3];
    pl(c, v, Y);
    for (int a = 0; a < 3; ++a) {y += (static_cast<Real>(o.g[a]) - r.g[a])*(X[a] - Y[a]);}
  }
  return y;
}

// LcData::kt (rays/lc_shell.cpp), a cell's: K and half-range K, its share of light, the
// half-range fluxes along theta, phi: h+ (2), h- (2)


// S's change over half a cell between the neighbours l and u (LcLoad)
KOKKOS_INLINE_FUNCTION
LcReal LcRise(const LcCell c, const LcCell l, const LcReal hl, const LcReal h,
              const LcCell u, const LcReal hu) {
  const LcReal tl = l.chi*hl, tc = c.chi*h, tu = u.chi*hu;
  return tc*(tl*((c.s - l.s)/(tl + tc)) + tu*((u.s - c.s)/(tu + tc)))/
         Kokkos::fmax(tl + tu, tc);
}

// a start with the cells' E for light: what LcWas::c holds in a past chi's place, E/S -
// 1, or where S is more than twice E, -S/E: E/S keeps its digits.  The two as they are
// asked for
KOKKOS_FORCEINLINE_FUNCTION float LcToLoc(const Real y) {
  return static_cast<float>((y >= 0.5) ? y - 1.0 : -1.0/Kokkos::fmax(y, 1.0e-37));
}

KOKKOS_FORCEINLINE_FUNCTION float LcOfLoc(const float x) {
  return (x < -1.0f) ? -1.0f/x - 1.0f : x;
}

KOKKOS_FORCEINLINE_FUNCTION LcReal LcLocLight(const float x) {
  return (x < -1.0f) ? LcReal(-1.0)/x : LcReal(1.0) + x;
}

// S in a cell from 27 values (LcNodes): its own at the centre, at its faces,
// edges and corners sum(S/delta)/sum(1/delta) over the cells that touch there, trilinear
// in each octant.  As what they are above the cell's S (held: LcNodeTerm), places 9 a + 3 b + c, a, b,
// c = 0, 1, 2 the low side, the middle, the high side along r, theta, phi. The weight of
// a cell (chi, half its width h along r; in one shell the widths are alike): 1/delta,
// delta what light sees of the cell from the shared place
KOKKOS_INLINE_FUNCTION Real LcNodeW(const Real chi, const Real h) {
  return 1.0/fmax(chi*h, 1.0e-100);
}

constexpr int LC_NW = 27;
// with old light a place's numbers lie side by side, asked for at once: S's term now,
// what it is above those of the two past states, 0; behind the 27 places the six depth
// factors in the same way, with the first three of them LcNodeSlope along each axis
constexpr int LC_NTD = 4*(LC_NW + 6);
struct alignas(16) LcFour {float x[4];};

// where value e of cell t = slot*n3 + lane lies: a slot's lanes side by side, as the
// lanes of a crossing read the same values
KOKKOS_INLINE_FUNCTION int64_t LcNodeNum(const int64_t t, const int e, const int n3) {
  return (t/n3*LC_NW + e)*n3 + t % n3;
}

// a quarter of S's rise across the cell along axis a, by the values in the middle of its
// faces: times (the places where a crossing enters + leaves) the slope's part of the
// crossing's mean S - S_c
KOKKOS_INLINE_FUNCTION LcReal LcNodeSlope(const float *w, const int n, const int a) {
  const int d = (a == 0) ? 9 : ((a == 1) ? 3 : 1);
  return 0.25*(static_cast<LcReal>(w[(13+d)*n]) - w[(13-d)*n]);
}
KOKKOS_INLINE_FUNCTION LcReal LcNodeSlope(const float *w, const int n, const int a,
                                          const bool four) {   // (LC_NTD)
  return four ? static_cast<LcReal>(w[(LC_NW+a)*n+3]) : LcNodeSlope(w, n, a);
}

// how the 27 values are held, so that a crossing sums and does not subtract: at a face's
// middle the value v itself (the centre's is 0), at an edge half of what it has above the
// sum of its two faces', at a corner a third of what it has above its three faces' and
// three edges' parts: the terms of the trilinear S of an octant, those of two axes and of
// three already in their axes' equal shares
KOKKOS_INLINE_FUNCTION Real LcNodeTerm(const Real *v, const int e) {
  const int a = e/9, b = (e/3) % 3, c = e % 3;
  const Real A = v[9*a+4], B = v[10+3*b], C = v[12+c];
  switch ((a != 1) + (b != 1) + (c != 1)) {
    case 0: return 0.0;
    case 1: return v[e];
    case 2: return 0.5*(v[e] - A - B - C);   // (the middle one of them is 0)
    default: return (v[e] - v[9*a+3*b+1] - v[9*a+3+c] - v[9+3*b+c] + A + B + C)/3.0;
  }
}

// S - S_c at the place x, -1 .. 1 along each axis, of the cell whose values (LcNodeTerm)
// begin at w, the places n apart.  By axis r_a is the part that the way from the cell's
// centre straight to the place gains along axis a (trilinear S: of a product of two axes
// half each, of three a third): R their sum, Q sum r_a/phi_a, by the face that the place
// lies towards (g: 1/phi of the six, LcHalves).  NS > 1: R[q], Q[q] of the past states q,
// what R and Q are above theirs, by the changes themselves (g[f][q]: 1/phi's)
template <int NS>
KOKKOS_INLINE_FUNCTION
void LcNodeBy(const float *w, const int n, const float (&x)[3], const float (&g)[6][3],
              float (&R)[3], float (&Q)[3]) {
  using Kokkos::fma;
  const bool i = (x[0] >= 0), j = (x[1] >= 0), k = (x[2] >= 0);
  const float u = Kokkos::fmin(Kokkos::fabs(x[0]), 1.0f),
              v = Kokkos::fmin(Kokkos::fabs(x[1]), 1.0f),
              t = Kokkos::fmin(Kokkos::fabs(x[2]), 1.0f);
  auto at = [&](const float *m) {
    if constexpr (NS > 1) {
      return *reinterpret_cast<const LcFour *>(m);
    } else {
      return LcFour{{*m, 0.0f, 0.0f, 0.0f}};
    }
  };
  const float *m = w + 13*n, *ma = m + (i ? 9*n : -9*n);
  const int b = j ? 3*n : -3*n, c = k ? n : -n;
  const float *mb = m + b, *mab = ma + b;
  const LcFour A = at(ma), B = at(mb), C = at(m + c), AB = at(mab), AC = at(ma + c),
               BC = at(mb + c), ABC = at(mab + c);
  const float uv = u*v, ut = u*t, vt = v*t, uvt = u*vt;
  float r0 = 0.0f, r1 = 0.0f, r2 = 0.0f, g0 = 0.0f, g1 = 0.0f, g2 = 0.0f;
  for (int q = 0; q < NS; ++q) {
    const float ab = uv*AB.x[q], ac = ut*AC.x[q], bc = vt*BC.x[q], z = uvt*ABC.x[q];
    const float a_ = fma(u, A.x[q], ab + ac + z), b_ = fma(v, B.x[q], ab + bc + z),
                c_ = fma(t, C.x[q], ac + bc + z);
    const float h0 = i ? g[1][q] : g[0][q], h1 = j ? g[3][q] : g[2][q],
                h2 = k ? g[5][q] : g[4][q];
    R[q] = a_ + (b_ + c_);   // (axes 2 and 3 alike to the bit: a float sum knows its order)
    if (q == 0) {
      r0 = a_; r1 = b_; r2 = c_; g0 = h0; g1 = h1; g2 = h2;
      Q[0] = fma(a_, h0, b_*h1 + c_*h2);
    } else {
      Q[q] = fma(a_, g0, b_*g1 + c_*g2) +
             fma(r0 - a_, h0, (r1 - b_)*h1 + (r2 - c_)*h2);
    }
  }
}

}  // namespace radvet
#endif  // RAD_VET_CLOSURE_RAYS_LC_STATE_HPP_
