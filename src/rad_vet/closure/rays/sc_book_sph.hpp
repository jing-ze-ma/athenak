#ifndef RAD_VET_CLOSURE_RAYS_SC_BOOK_SPH_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_BOOK_SPH_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_book_sph.hpp
//! \brief <rad_vet>/ray_book on spherical polar: the stems of a ray (docs/vet_clean/
//! RAY_BOOK.md) and the sweep's arrays (sc_book_sph.cpp)

#include <vector>

#include "athena.hpp"
#include "mesh/meshblock.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"

namespace radvet {

//! the books of the shells in work: 64-bit integers, so that the sums do not depend on the
//! order of the rays, the threads, the blocks or the ranks.  (slot s: shell i at i % kP;
//! np band cells each), 0 the standing light x its length, 1 .. 6 the light that leaves
//! the cell through its low, high x1 | x2 | x3 face
constexpr int BKS_J = 0, BKS_X1 = 1, BKS_X2 = 3, BKS_X3 = 5;
// light of the cell's rays that readers took by a wall that turns the directions, and by
// other ways (near such walls)
constexpr int BKS_W = 7, BKS_O = 8, BKS_N = 9;
struct ScBkAdd {
  DvceArray2D<int64_t> b;
  Real sc;     // units per light
  bool on;     // false: a sweep whose moments nobody reads
  KOKKOS_INLINE_FUNCTION
  void operator()(const int c, const int v, const Real a) const {
    if (on) {Kokkos::atomic_add(&b(c,v), static_cast<int64_t>(a*sc));}
  }
};

//! the half of a ray in one shell: from the cell's centre to the face it goes to (sg 1) or
//! came from (sg -1), h2, h3 whole moves away from the centre
struct ScBkStem {
  int h2, h3;
  Real s2, s3;   // the whole shift of the segment (cells)
  Real len;      // length over the cell's radius
  Real ds;       // of the whole segment
  Real top;      // how far toward the face it gets (a turned ray: less than 1)
  bool turned;
};

struct ScBkGeo {
  DvceArray2D<Real> x1v, x1f, dir;
  decltype(MeshBlock::mb_size) sz;
  ScLG lg;
  int wb, N2, N3, is, ie, lcut;
  bool w2, w3;   // the theta | phi walls turn the directions

  //! the angles of band cell (k, j) of block m; beyond a wall: its image's
  KOKKOS_INLINE_FUNCTION
  void Angles(const int m, const int k, const int j, Real &th, Real &ph) const {
    int J = lg.o(m,0) + j - wb, K = lg.o(m,1) + k - wb;
    J = (J % N2 + N2) % N2;
    K = (K % N3 + N3) % N3;
    th = lg.x2a + (J + 0.5)*lg.dx2;
    ph = lg.x3a + (K + 0.5)*lg.dx3;
  }
  //! is band cell (k, j) of block m the image of a cell beyond such a wall?
  KOKKOS_INLINE_FUNCTION
  bool Beyond(const int m, const int k, const int j) const {
    const int J = lg.o(m,0) + j - wb, K = lg.o(m,1) + k - wb;
    return (w2 && (J < 0 || J >= N2)) || (w3 && (K < 0 || K >= N3));
  }
  //! is global cell (J, K) within d cells of a wall that turns the directions?
  KOKKOS_INLINE_FUNCTION
  bool NearWall(const int J, const int K, const int d) const {
    return (w2 && (J < d || J >= N2 - d)) || (w3 && (K < d || K >= N3 - d));
  }
  //! does a ray from cell (J, K) to (J + a2, K + a3) come near a wall that turns the
  //! directions?  (two cells more than it needs: every donor with a reader beyond it)
  KOKKOS_INLINE_FUNCTION
  bool Near(const Real J, const Real a2, const int n, const bool on) const {
    return on && (J + fmin(a2, 0.0) < 2.0 || J + fmax(a2, 0.0) > n - 3.0);
  }
  //! n . r_hat at (th, ph)
  KOKKOS_INLINE_FUNCTION
  Real Mu(const int d, const Real th, const Real ph) const {
    return (dir(d,0)*cos(ph) + dir(d,1)*sin(ph))*sin(th) + dir(d,2)*cos(th);
  }
  KOKKOS_INLINE_FUNCTION
  ScBkStem operator()(const int d, const int m, const Real th, const Real ph, const int i,
                      const Real sg) const {
    const Real st = sin(th), ct = cos(th), sp = sin(ph), cp = cos(ph);
    const Real e[3] = {st*cp, st*sp, ct};
    const Real mu = dir(d,0)*e[0] + dir(d,1)*e[1] + dir(d,2)*e[2];
    const bool down = (ScInward(mu) == (sg > 0.0));
    const Real z = fabs(mu), p2 = fmax(1.0 - z*z, 0.0), r = x1v(m,i);
    const bool last = down ? (i <= is + lcut) : (i >= ie);
    ScBkStem q;
    Real D;
    q.turned = false;
    q.top = 1.0;
    if (down) {
      const Real rf = x1f(m,i)/r, rn = last ? rf : x1v(m,i-1)/r;
      if (p2 > rn*rn*(1.0 + 1.0e-13)) {
        q.turned = true;
        q.len = z;
        D = 2.0*z;
        q.top = fmin((1.0 - sqrt(p2))/(1.0 - rf), 1.0);
      } else {
        // (a ray that misses the face's sphere but not the next centre's: can't be)
        q.len = z - sqrt(fmax(rf*rf - p2, 0.0));
        D = last ? q.len : (z - sqrt(fmax(rn*rn - p2, 0.0)));
      }
    } else {
      const Real rf = x1f(m,i+1)/r, rn = last ? rf : x1v(m,i+1)/r;
      q.len = sqrt(rf*rf - p2) - z;
      D = last ? q.len : (sqrt(rn*rn - p2) - z);
    }
    q.ds = D;
    const Real t = sg*D;
    const Real x = e[0] + t*dir(d,0), y = e[1] + t*dir(d,1), w = e[2] + t*dir(d,2);
    Real dp = atan2(y, x) - ph;
    dp -= 2.0*M_PI*floor((dp + M_PI)/(2.0*M_PI));
    q.s2 = (acos(fmin(fmax(w/sqrt(x*x + y*y + w*w), -1.0), 1.0)) - th)/lg.dx2;
    q.s3 = dp/lg.dx3;
    // a donor's ray through a wall that turns the directions: the half chord all in its
    // own cell, so that the light that the wall's map gives to other directions leaves
    // the same cell (ScBkWall).  Near the tangent point: some readers of the cell lie twice as far
    const bool tan = down && !q.turned && !last && (p2 > SQR(x1v(m,i-1)/r - 3.0*lg.dx2));
    const Real yt = tan ? 2.0*z/fmax(D, 1.0e-30) : 1.0;
    // (only the donor's half: the reader's own stem may walk)
    if (sg > 0.0 && (Near((th - lg.x2a)/lg.dx2 - 0.5, yt*q.s2, N2, w2) ||
        Near((ph - lg.x3a)/lg.dx3 - 0.5, yt*q.s3, N3, w3))) {
      q.h2 = q.h3 = 0;
      return q;
    }
    const Real f = (last && !q.turned) ? 1.0 : 0.5;
    q.h2 = static_cast<int>(floor(f*fabs(q.s2) + 0.5))*((q.s2 < 0.0) ? -1 : 1);
    q.h3 = static_cast<int>(floor(f*fabs(q.s3) + 0.5))*((q.s3 < 0.0) ? -1 : 1);
    return q;
  }
};

//! the gas of two shells: chi, S, S at the low and high face, beta, sqrt(1 - beta^2)
struct ScBkGas {
  DvceArray2D<Real> g;
  DvceArray2D<Real> dir;
  bool dop;
  //! f: 2 the low, 3 the high face
  KOKKOS_INLINE_FUNCTION
  void operator()(const int q, const int d, const int f, Real &chi, Real &s,
                  Real &sf) const {
    chi = g(q,0), s = g(q,1), sf = g(q,f);
    if (dop) {
      const Real l = (1.0 - (dir(d,0)*g(q,4) + dir(d,1)*g(q,5) + dir(d,2)*g(q,6)))/g(q,7);
      const Real l4 = 1.0/SQR(SQR(l));
      chi *= l;
      s *= l4;
      sf *= l4;
    }
  }
};

//! light a through depth x with S linear from sa to sb; me: the mean of I - S on the way
KOKKOS_INLINE_FUNCTION
void ScBkCell(const Real x, const Real sa, const Real sb, Real &a, Real &me, Real &ex) {
  Real w0, wu;
  VetSegW(x, ex, w0, wu);
  const Real o = a*ex + wu*sa + w0*sb, sm = 0.5*(sa + sb);
  me = (x < 1.0e-3) ? a*(1.0 - x*(0.5 - x/6.0)) + x*(sa/3.0 + sb/6.0) - sm : (a - o)/x;
  a = o;
}

//! a stem of cell (k, j) of a band plane (q0: its first cell of the gas and of the books;
//! c2 its row).  back: from the face to the centre.  a: the light; ap its area and weight,
//! dr the shell's width over the radius of len; tr: the factor that dims it.  Every cell
//! holds its own S plus the mean of I - S, so that the sum over the rays keeps S
template <class AD>
KOKKOS_INLINE_FUNCTION
void ScBkWalk(const AD &add, const ScBkGas &gas, const int g0, const int b0, const int c2,
              const int k0, const int j0, const int d, const ScBkStem &q, const int face,
              const bool back, const Real ap, const Real dr, Real &a, Real &tr) {
  const int n2 = abs(q.h2), n3 = abs(q.h3), N = n2 + n3;
  const int g2 = (q.h2 > 0) ? 1 : -1, g3 = (q.h3 > 0) ? 1 : -1;
  const Real t2 = fabs(q.s2), t3 = fabs(q.s3), l1 = 1.0/(N + 0.5);
  int k = k0, j = j0, e2 = 0, e3 = 0;
  // the crossings in order from the centre (the straight line's)
  uint64_t mv = 0;
  for (int c = 0; c < N; ++c) {
    const bool x3 = (e2 == n2) || (e3 < n3 && (e2 + 0.5)*t3 > (e3 + 0.5)*t2);
    if (x3) {mv |= (static_cast<uint64_t>(1) << c), ++e3;} else {++e2;}
  }
  if (back) {k += q.h3, j += q.h2;}
  tr = 1.0;
  for (int c = 0; c <= N; ++c) {
    const int e = back ? N - c : c;   // (cells from the centre)
    const Real f0 = (e == 0) ? 0.0 : (e - 0.5)*l1, f1 = (N == 0) ? 1.0 : (e + 0.5)*l1;
    Real chi, s, sf, me, ex;
    gas(g0 + k*c2 + j, d, face, chi, s, sf);
    const Real sa = s + (sf - s)*q.top*(back ? f1 : f0);
    const Real sb = s + (sf - s)*q.top*(back ? f0 : f1);
    const Real len = (f1 - f0)*q.len;
    ScBkCell(chi*len, sa, sb, a, me, ex);
    tr *= ex;
    add(b0 + k*c2 + j, BKS_J, ap*(len/dr)*(s + me));
    if (c == N) {break;}
    if ((mv >> (back ? N - 1 - c : c)) & 1) {
      const int g = back ? -g3 : g3;
      add(b0 + k*c2 + j, BKS_X3 + (g > 0), ap*a);
      k += g;
    } else {
      const int g = back ? -g2 : g2;
      add(b0 + k*c2 + j, BKS_X2 + (g > 0), ap*a);
      j += g;
    }
  }
}

//! the rest of the way of a reader's shares (sc_book_sph.cpp ScBkRead): from cells (ke,
//! je) to the reader's (kb, jb), half along either axis first where both differ.  All
//! shares end in the same cell, so their ways are summed before they are booked: along a
//! row (column) the light that passes a face is that of all shares that started beyond it
//! on that side, one book per face and side instead of one per share
template <int NE> struct ScBkRest {
  int k[NE], j[NE], n = 0;
  Real y[NE];
  KOKKOS_INLINE_FUNCTION void Put(const int ke, const int je, const Real a) {
    k[n] = ke, j[n] = je, y[n] = a, ++n;
  }
  //! the faces of one line (row r of x2 faces if x2, else column r of x3 faces) toward
  //! the end e, the shares q with weight wt(q) starting at s(q) on this line
  template <class AD, class ON, class ST, class WT>
  KOKKOS_INLINE_FUNCTION
  void Line(const AD &add, const int z, const int c2, const bool x2, const int r,
            const int e, const ON &on, const ST &st, const WT &wt) const {
    for (int sd = -1; sd < 2; sd += 2) {   // (shares that start below | above the end)
      int far = e;
      for (int q = 0; q < n; ++q) {
        if (on(q) && (st(q) - e)*sd > 0 && (st(q) - far)*sd > 0) {far = st(q);}
      }
      Real a = 0.0;
      for (int p = far; p != e; p -= sd) {
        for (int q = 0; q < n; ++q) {
          if (on(q) && st(q) == p) {a += wt(q);}
        }
        // (leaving cell p toward e: its face on e's side)
        add(z + (x2 ? (r*c2 + p) : (p*c2 + r)), (x2 ? BKS_X2 : BKS_X3) + (sd < 0), a);
      }
    }
  }
  template <class AD>
  KOKKOS_INLINE_FUNCTION
  void Book(const AD &add, const int z, const int c2, const int kb, const int jb) {
    // (weight of a share in either order: half if it moves along both axes)
    auto w0 = [&](const int q) {
      return (k[q] != kb && j[q] != jb) ? 0.5*y[q] : y[q];
    };
    auto w1 = [&](const int q) {
      return (k[q] != kb && j[q] != jb) ? 0.5*y[q] : 0.0;
    };
    // order 0: along x2 on its own row, then along x3 on the reader's column; order 1:
    // along x3 on its own column, then along x2 on the reader's row
    bool done[NE];
    for (int q = 0; q < n; ++q) {done[q] = false;}
    for (int q = 0; q < n; ++q) {   // (rows of order 0)
      if (done[q] || j[q] == jb) {continue;}
      const int r = k[q];
      Line(add, z, c2, true, r, jb, [&](const int p) {return k[p] == r && j[p] != jb;},
           [&](const int p) {return j[p];}, w0);
      for (int p = q; p < n; ++p) {if (k[p] == r) {done[p] = true;}}
    }
    Line(add, z, c2, false, jb, kb, [&](const int p) {return k[p] != kb;},
         [&](const int p) {return k[p];}, w0);
    for (int q = 0; q < n; ++q) {done[q] = false;}
    for (int q = 0; q < n; ++q) {   // (columns of order 1)
      if (done[q] || k[q] == kb || j[q] == jb) {continue;}
      const int c = j[q];
      Line(add, z, c2, false, c, kb, [&](const int p) {
             return j[p] == c && k[p] != kb && j[p] != jb;}, [&](const int p) {return k[p];},
           w1);
      for (int p = q; p < n; ++p) {if (j[p] == c) {done[p] = true;}}
    }
    Line(add, z, c2, true, kb, jb, [&](const int p) {return k[p] != kb && j[p] != jb;},
         [&](const int p) {return j[p];}, w1);
    n = 0;
  }
};

//! the spherical sweep's books (made and kept by sc_book_sph.cpp)
struct ScBkSph {
  double alpha = -9.0;        // the set and cut of the volume factors
  int cut = -1;
  ScBkAdd add;
  DvceArray2D<Real> gas;      // (two shells x band cells, 0..7)
  DvceArray1D<Real> ip, tr;   // (ray's code) the light at the end of its stem, its factor
  DvceArray1D<int> hs;        // its moves, packed
  DvceArray1D<int> hq;        // (donor of the table) the same
  DvceArray1D<int> dg[2];     // (pass, donor) its global cell, packed (ScBkPack)
  DvceArray1D<int> wx[2];     // (pass, donor) its place among those beyond a wall | -1
  DvceArray2D<int> wh;        // (place, t) the moves of the wall map's directions
  DvceArray2D<Real> wp;       // their shares of its light
  DvceArray3D<Real> vf;       // (shell kind, block, band cell) volume factor
  DvceArray1D<int> vk;        // (shell) its kind
  int nt = 1;
  // several ranks: the band cells whose owner is elsewhere (li: their place | -1; addresses
  // of all blocks x band cells, by the partners pr with offsets so, ro)
  DvceArray1D<int> li, ls, lr;
  std::vector<int> pr, so, ro;
  DvceArray1D<int64_t> sb, rb;
  // walls that turn the directions: (block x cell, shell) the light that the cell's rays
  // gave less what was taken; (block x band cell) the factor of what they give outward
  // through such a wall, so that a cell's light is taken whole (ScBkWall)
  bool wall = false;
  DvceArray2D<int64_t> ac;
  DvceArray1D<Real> fw;
  DvceArray1D<Real> sf, rf;
  Kokkos::View<int, DevMemSpace> bad;
  double tmpi = 0.0;          // the books' messages, s (rank 0's wait included)
  int nsw = 0;   // books beyond the lists (must stay 0)
};

KOKKOS_INLINE_FUNCTION int ScBkPack(const int h2, const int h3) {
  return (h2 + 8192) + ((h3 + 8192) << 14);
}
KOKKOS_INLINE_FUNCTION int ScBkH2(const int p) {return (p & 16383) - 8192;}
KOKKOS_INLINE_FUNCTION int ScBkH3(const int p) {return (p >> 14) - 8192;}

}  // namespace radvet

#endif  // RAD_VET_CLOSURE_RAYS_SC_BOOK_SPH_HPP_
