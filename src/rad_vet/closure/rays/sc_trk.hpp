#ifndef RAD_VET_CLOSURE_RAYS_SC_TRK_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_TRK_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_trk.hpp
//! \brief rad_vet/ray_trk: the device tables of the shared straight tracks (sc_trk.cpp).
//!
//! Cells are global, t = c*n3 + lane (TrkCells; c the slot, without layers i*n2 + j), i from
//! the first shell held (TrkData::i0).  A line's segment list serves the n3 lanes (the phi
//! rotation is a symmetry of the mesh): lane a of segment s lies in cell
//! (sg(s).c, (a + sg(s).dk) mod n3).
//! Layers (2:1 in theta and phi between shells): a line starts once a cell of the finest
//! layer it meets.  A face between layers is the finer cells': their own exits and the
//! light that lands in them (the coarser cells' exits, sorted by the cell they enter: the
//! line's next segment); the coarser face is its sub-faces' sum (LayerBV::FixFlux).
//! Along a line: Sx(x) = the comoving source, linear between two crossings, ONE value per
//! crossing for both cells and both ways; the source a way sees is T = xa Sx + xb, with
//!   xa = chi_l Gamma^-4/(chi_l + q'), xb = q' I_old/(chi_l + q'), chi_l = chi Gamma,
//! q' = q, the time term's 1/(c dt).  Transported is D = I - Sx, so a face's net light is the sum of the exits' D.
//!
//! Several ranks: every rank holds the source of the whole mesh and walks its own lines
//! (their tables and old light are here alone).  The lines are cut into ng fixed runs
//! (leaves, ray_trk_leaves), each tallied alone; leaves are added two by two, then four by
//! four .., on a rank and on over the ranks, so the sums are the same bits on any number
//! of ranks (up to ng) and in any MeshBlock layout.  A rank has leaves in a row, r ng/nr on; where
//! they are no whole branch of the tree (nr no power of two) it hands on several sums (TrkShare).

#include <array>
#include <memory>
#include <vector>
#include "athena.hpp"
#include "rad_vet/params/rad_vet_defs.hpp"
#include "rad_vet/matter/rad_vet_opacity.hpp"

typedef array_sum::array_type<Real, 8> TrkSum8;   // (8 sums of one loop: TrkLagTell)

namespace Kokkos {
template<>
struct reduction_identity<TrkSum8> {
  KOKKOS_FORCEINLINE_FUNCTION static TrkSum8 sum() {return TrkSum8();}
};
}  // namespace Kokkos

namespace radvet {

// the lines' own arithmetic and storage: double (float, with -D VET_TRK_FLOAT, leaves
// 6e-8 in uniform light)
#ifdef VET_TRK_FLOAT
using TrkReal = float;
#else
using TrkReal = double;
#endif

// a crossing, 64 bytes: its length (scaled to the cell's true volume), cell c and line l,
// its lane shift dk, its two ways' places in the cells' order (e0: way 0, e1), the direction
// n of the line's way 0 in the cell's frame, and where the line enters and leaves the cell
// (r, theta, phi: -1 .. 1; way 0).  Directions and places in the cell are as the host lines
// hold them (float); lengths and weights are double
//
// Places.  A line runs inwards to its deepest shell, then outwards; its crossings of that
// shell are of the outward part (a core line: way 0 all outwards, way 1 all inwards).  So
// inward light never leaves through an r+ face, outward light never through an r- face.
// The crossings and ways of the own lines are counted by leaf, part (go: 0 inwards, 1
// outwards), shell, slot, exit face, line: that is their place e, whose n3 lanes are the
// CELL's.  A cell's light of one part is a run of places, and so is a run of shells'
struct TrkSeg {
  TrkReal len;
  int c, l;
  int dk;
  unsigned e0, e1;
  float n[3], xi[6];
};
// a place's crossing as the tallies take it, 32 bytes, one sector of the GPU's memory: the
// line's weight times the length, the way's own direction n, xi of both ends added; the
// weight alone, for the faces, beside it (TrkData::rw).  (Where a line has few lanes, cs, they
// read it off the segment, TrkData::sx: a table of these would outweigh the light)
struct alignas(32) TrkRec {
  TrkReal wl;
  float n[3], x[3];
};
// a batch: the shells [i0, i1) of own leaf f in part go, places from e0 on, pieces of lines
// [p0, p1).  Inward ones come from the top down, then outward ones from the bottom up; the
// first of these starts a shell below the ray cut, whose exits enter the first shell walked.
// With merged lines (TrkRungs) all own leaves go layer by layer, y: the rungs below it; op:
// the rung whose light is passed on before this batch (-1: none); last: of its leaf.  Two
// leaves of one branch go shell range by shell range together, with rungs all of a layer,
// and both ways have the same ranges: w0, w1, the shells of their shared values (TrkWindow)
struct TrkRange {
  int f, go, i0, i1;
  unsigned e0;
  int p0, p1;
  int y, op;
  bool last;
  int w0, w1;
};
// a piece of a line inside a batch: n crossings from segment s on in way f & 1; f >> 1: 0
// goes on with TrkData::st, 1 the way's start, 2 the first cell above the ray cut, 3 the way's
// start at a rung
// x: twice the middle of s along the line, h its stretch (TrkPts)
struct TrkPiece {int l, s, n, f, x, h;};
// The stretches of the lines whose lag is held between builds as a straight line, its mean and
// its slope (TrkWalk): along each line,
// as many crossings as fit into the length 2^(m/4)/2 in units 1/xu, and into a share of the
// radius there (TrkHold).  The units are whole numbers: a place does not depend on where a sum
// along the line begins
// (as the walk reads one: its first and last segment, four times its middle, the highest of the
// two's cells, v, w of TrkPts, its row p among those that hold a lag: the ones that reach the
// highest shells first, so that a light's lag is the first up[ic] rows, ic the ray cut it was
// made with, and those of another cut are the same rows)
// (u: TrkPart's)
struct alignas(32) TrkSpan {int s, t, e, c; float v, w; int p; float u;};
// the part, of k equally long ones, of a stretch that a crossing's middle lies in (x: TrkPts::v's
// z, u: k over four times the stretch's length)
constexpr int TRK_PART = 8;   // (the most)
KOKKOS_FORCEINLINE_FUNCTION int TrkPart(const int x, const float u, const int k) {
  const int j = static_cast<int>(Kokkos::fma(static_cast<float>(x), u, 0.5f*k));
  return (j < 0) ? 0 : (j < k) ? j : k - 1;
}
struct TrkPts {
  int m = -1;                   // 0: every crossing
  int n = 0;                    // own ones
  int64_t a0 = 0, na = 0;       // this rank's first one of all, how many
  DvceArray1D<int> p0, s;       // line: its first; its first segment
  DvceArray1D<int> x, e;        // twice where it begins; four times its middle
  DvceArray1D<float> v, w;      // 1/sum(n), 1/sum(n z^2) of its crossings (0: only one), n
                                // TrkLen, z four times the way from its middle to the
                                // crossing's in the same units: sum(n z) = 0
  DvceArray1D<TrkSpan> q;
  std::vector<int> up;          // shell: how many reach it or a higher one (n1 + 1)
  int Up(const int ic) const {return up[std::min<size_t>(ic, up.size() - 1)];}
  int k = 0;                    // ray_trk_past: the parts of a stretch, behind its lag the
                                // light before less this one, a mean for each (0: not held)
  int64_t Row() const {return 4 + 2*k;}   // a stretch's numbers a lane
};
// the lags of the step's two past states
struct TrkTwo {float a, b;};
KOKKOS_FORCEINLINE_FUNCTION TrkTwo operator+(const TrkTwo x, const TrkTwo y) {
  return {x.a + y.a, x.b + y.b};
}
KOKKOS_FORCEINLINE_FUNCTION TrkTwo operator*(const TrkTwo x, const float f) {
  return {x.a*f, x.b*f};
}
// of a length in the lines' units
KOKKOS_FORCEINLINE_FUNCTION int TrkLen(const float len, const TrkReal xu) {
  return static_cast<int>(len*xu + TrkReal(0.5));
}
struct TrkCell {TrkReal chi, s;};            // comoving
// a cell as it was at one of the step's two past states, V, beside what it is now: 1 - S_V/S and
// 1 - chi_V/chi, the slopes of S less those of S_V (by the same rule) and beta - beta_V.  As the
// walk reads it S, chi and the slopes are TrkOne's, with their own gammas (TrkWalkRate); all are
// 0 for a cell that has not changed.  Where the walk reads shared values (TrkData::wall) g is 1 -
// E_V/E, dS/dE less its past one, 1 - chi_V/chi comoving
struct TrkWas {
  float s = 0.0f, c = 0.0f, g[3] = {0.0f, 0.0f, 0.0f}, b[3] = {0.0f, 0.0f, 0.0f};
};
struct alignas(16) TrkRate {TrkWas a, b;};   // the step's I^n; x (TrkLoad)
// 1 - (gamma_V/gamma)^2 of a cell with beta b
template <class V>
KOKKOS_INLINE_FUNCTION Real TrkGamWas(const V &b, const TrkWas &r) {
  const Real u[3] = {b.a, b.b, b.c};
  Real d = 0.0, w = 1.0;
  for (int a = 0; a < 3; ++a) {
    const Real y = u[a] - r.b[a];
    d += r.b[a]*(u[a] + y);
    w -= y*y;
  }
  return d/w;
}
// what the walk reads of a cell, 48 bytes: chi gamma and S/gamma^4, so that a crossing needs no
// gamma (depth chi (1 - b.n) len, T = S/(1 - b.n)^4), the slopes of this S, beta
// S is the one at the cell's centre as its crossings' mean place counts it: o less than the
// cell's (TrkPlace), so that the lines emit chi S_c V whatever the slopes
struct alignas(16) TrkOne {double chi, s; float g[3], b[3]; double o = 0.0;};

// The mean place X of a slot's crossings, by weight and length, each way by what it emits of a
// unit chi S, (1 - b.n)^-3: a slope g of S adds g.X to the cell's mean S, and with it to the
// light the solver is told, whatever chi is.  Both ways run through the same places: together
// they count sum_m (m + 1)(2m + 1) u^2m, u = b.n, so the means of n's products of degree 2m,
// alone and times the place, made with the lines, serve any b.  Up to u^6: the rest is 45 b^8
// of X (b .01: none in a double; .1: 5e-7; .3: 3e-3), and what it leaves of g.X is told as
// such (TRK_X), so that the light's balance does not see it
constexpr int TRK_PM = 3, TRK_PN = 50;   // the highest m; products of degree 0, 2, .. 2m
// f(which, the product b0^i b1^j b2^k, i, j, k) of every one up to degree 2 m
template <class V, class F>
KOKKOS_INLINE_FUNCTION void TrkProducts(const V &b, const int m, const F &f) {
  Real p[3][2*TRK_PM+1];   // (powers)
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
inline Real TrkFactor(const int i, const int j, const int k) {
  auto q = [](const int n) {return std::tgamma(n + 1.0);};
  const int m = (i + j + k)/2;
  return (m + 1)*(2*m + 1)*std::round(q(2*m)/(q(i)*q(j)*q(k)));
}
struct TrkPlace {
  // (4 product + (0: its mean; 1 + a: times x_a), slot), with the product's factor
  DvceArray2D<Real> t;
  template <class V>
  KOKKOS_INLINE_FUNCTION void operator()(const int c, const V &b, Real (&X)[3]) const {
    for (int a = 0; a < 3; ++a) {X[a] = t(1+a,c);}
    const Real u = static_cast<Real>(b[0])*b[0] + static_cast<Real>(b[1])*b[1] +
                   static_cast<Real>(b[2])*b[2];
    if (u == 0) {return;}
    // (as far as the next degree is above 1e-12 of it)
    const int m = (15*u*u < 1.0e-12) ? 1 : ((28*u*u*u < 1.0e-12) ? 2 : TRK_PM);
    Real s[4] = {0.0, 0.0, 0.0, 0.0};
    TrkProducts(b, m, [&](const int e, const Real y, const int, const int, const int) {
      for (int a = 0; a < 4; ++a) {s[a] = Kokkos::fma(y, t(4*e+a,c), s[a]);}
    });
    for (int a = 0; a < 3; ++a) {X[a] = s[1+a]/s[0];}
  }
};
// what the mean place takes off S less what it took off a past state's: 0 to the last bit
// where nothing has changed (X: the place now)
KOKKOS_INLINE_FUNCTION
Real TrkShift(const TrkPlace &pl, const int c, const TrkOne &o, const Real (&X)[3],
              const TrkWas &r) {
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
struct TrkArea {Real r0, r1, t0, t1, p0, p1;};   // a cell's faces: r, theta, phi (low, high)

// The mesh maps onto itself by its lanes: phi steps (sp), the cube's 24 rotations (cs),
// shifts along x2 and x3 (Cartesian).  A line is held once, with its n images; a cell is a
// slot, one of each orbit of cells, and the lane that takes the slot's first cell to it
enum TrkKind {TRK_SP = 0, TRK_CS = 1, TRK_CART = 2};
constexpr int TRK_WALL = 8;   // (added to it: the kernels of the shared values, TrkData::wall)

// lane a of a crossing whose own shift is dk lies in lane To(a, dk); From is its inverse.
// kd = 0 (the shell-mean star's one lane): no shifts
// Lines merged on their way out (trk::Merge; ray_trk_merge).  A port is a merged line's start
// on a rung, numbered rung by rung and there leaf by leaf, as the lines; its lanes are the
// merged line's.  A line's end: the port that takes its light, its lanes' step to the port's,
// its row among the ends (rung by rung, own leaf by leaf, port by port); port -1: none
struct TrkEnd {int g, dk, w;};
// the light at a rung, a row a port or a line's end: D of the n lanes, then (td) W of the two
// past states and the lag, floats as in the walk
struct TrkPort {
  Real *x;
  int64_t l;
  int n;
  static int64_t Row(const int n, const bool td) {return n + (td ? (3*n + 1)/2 : 0);}
  TrkPort(Real *x_, const int n_, const bool td) : x(x_), l(Row(n_, td)), n(n_) {}
  KOKKOS_INLINE_FUNCTION Real &D(const int64_t r, const int a) const {return x[r*l + a];}
  KOKKOS_INLINE_FUNCTION float &F(const int64_t r, const int c, const int a) const {
    return reinterpret_cast<float *>(x + r*l + n)[c*n + a];
  }
};
struct TrkRungs {
  int n = 0;                       // the active rungs
  std::vector<int> k;              // their faces (shells of TrkData)
  std::vector<int> p, m;           // first port, first row of a rung (n + 1)
  std::vector<int64_t> o;          // a rung's: ranks' first ports, less the rung's (nr + 1 each)
  std::vector<int> f;              // a rung's: all leaves' first ports, as o (ng + 1 each)
  int mp = 0, mo = 0, mr = 0;      // the most ports, own ports, rows of a rung
  DvceArray1D<int> c;              // a port's slot in the shell above
  DvceArray1D<TrkReal> w;          // its weight over TrkData::w
  DvceArray1D<TrkEnd> e;           // 2*line + (0 start, 1 end)
  // a rung's (n + 1) own ends, as 2*line + end, of tangents that turn in their first cell: it is
  // walked outwards, when the light down to the rung is gone, so that is put into TrkData::st
  std::vector<int> t;
  DvceArray1D<int> tl;
  DvceArray1D<int> r, dk;          // (leaf, port) -> first row; a row's step
  DvceArray1D<TrkReal> lw;         // a row's weight
  DvceArray1D<Real> x;             // light on its way, each I - Sx of the port: Dn, .. (below;
                                   // l: a row, TrkPort::Row)
  // light down to a rung's ports (all ranks'), of two rungs in turn.  Then, the way out: the
  // ends' own light up, its means at the own ports, the leaves' sums, those of all ranks
  int64_t Dn(const int q, const int l) const {return static_cast<int64_t>(q & 1)*mp*l;}
  int64_t Up(const int l) const {return static_cast<int64_t>(mr)*l;}
  int64_t Sum(const int l) const {return Up(l) + static_cast<int64_t>(mo)*l;}
  int64_t All(const int nf, const int l) const {return Sum(l) + static_cast<int64_t>(mp)*nf*l;}
  int64_t Num(const int nf, const int ng, const int l) const {
    return std::max(static_cast<int64_t>(2*mp)*l, All(nf, l) + static_cast<int64_t>(mo)*ng*l);
  }
};

template <int G> struct TrkStep;
template <> struct TrkStep<TRK_SP> {
  static constexpr bool rec = true;   // (the tallies' own records, TrkRec)
  int n, kd;
  KOKKOS_FORCEINLINE_FUNCTION int To(const int a, const int dk) const {
    int k = a + (dk & kd);
    if (k >= n) {k -= n;}
    return k;
  }
  KOKKOS_FORCEINLINE_FUNCTION int From(const int k, const int dk) const {
    int a = k - (dk & kd);
    if (a < 0) {a += n;}
    return a;
  }
};

// shifts along x2 and x3 (Cartesian): lane a = a2 l3 + a3, dk = d2 << 12 | d3
KOKKOS_FORCEINLINE_FUNCTION int TrkLaneShift(const int a, const int dk, const int l2, const int l3,
                                         const int s) {
  const int a2 = a/l3;
  int y = a2 + s*(dk >> 12), z = a - a2*l3 + s*(dk & 4095);
  if (y >= l2) {y -= l2;}
  if (z >= l3) {z -= l3;}
  if (y < 0) {y += l2;}
  if (z < 0) {z += l3;}
  return y*l3 + z;
}
template <> struct TrkStep<TRK_CART> {
  static constexpr bool rec = true;
  int l2, l3, kd;
  KOKKOS_FORCEINLINE_FUNCTION int To(const int a, const int dk) const {
    return TrkLaneShift(a, dk & kd, l2, l3, 1);
  }
  KOKKOS_FORCEINLINE_FUNCTION int From(const int k, const int dk) const {
    return TrkLaneShift(k, dk & kd, l2, l3, -1);
  }
};

template <> struct TrkStep<TRK_CS> {   // (products and quotients in the cube's group)
  static constexpr bool rec = false;
  const unsigned char *t;
  int kd;
  KOKKOS_FORCEINLINE_FUNCTION int To(const int a, const int dk) const {
    return t[24*a + (dk & kd)];
  }
  KOKKOS_FORCEINLINE_FUNCTION int From(const int k, const int dk) const {
    return t[576 + 24*k + (dk & kd)];
  }
};

// The cells held.  Without layers a slot is a shell's row j (sp).  In a shell of cells u
// times finer than the coarsest layer's (u = 1: no layers) lane a of a crossing lies u a
// cells on.  So the cells are counted slot by slot, a slot the n cells of one shell, one
// row j and one k mod u: t = slot*n + lane, and a crossing keeps its slot in every lane
struct TrkShell {
  int c0, r0, u, n2, n3;   // first slot, first row (TrkSlt::r), u, the shell's rows, phi cells
  int ld[2];               // its r-, r+ face on a coarser shell: first landing slot, or -1
  // the light out through high faces that no cell above keeps, as rows of TrkData::bus: its
  // r+ face at the mesh's end or below a coarser shell (by slot), its last theta face at a
  // mirror or pole (by k mod u), its xi+ and eta+ faces at a panel's edge (cs: both cells
  // have such a row), its last x2 and x3 faces at an open end (Cartesian); or -1
  int hr, ht;
};
struct TrkSlt {int i, j, k, r, o;};   // a slot's shell, row j, k mod u, its areas', TrkData::ro's row

// a cell's place in its lanes' frame: the mesh's own j, k (sp); on the cubed sphere lane a
// = 4 p + q is a quarter q of panel p, j and k from the panel's middle to its edges
// (trk::CsLanes)
struct TrkPos {int i, j, k, a;};

struct TrkCells {
  int n;                      // lanes
  int g;                      // TrkKind
  int w[2];                   // the theta ends (sp): 0 periodic, 1 mirror, 2 pole
  DvceArray1D<TrkShell> sh;   // (one more: the ends)
  DvceArray1D<TrkSlt> sl;
  DvceArray1D<unsigned char> gr;   // (cs: TrkStep's)
  int ov[4];                       // (cs: trk::CsLanes::over)
  // Cartesian: a shell has u slots along x2 and u along x3 (one where x3 is one cell: flat);
  // l3 lanes along x3.  An open end: the lanes' ring has two cells of the coarsest layer more
  // there, black (the first beyond the high end, the second before the low one); j, k count on
  int l3;
  bool flat = false, op[2] = {false, false};
  KOKKOS_INLINE_FUNCTION int U3(const int i) const {return flat ? 1 : sh(i).u;}
  // whether p is such a cell, not one of the mesh
  KOKKOS_INLINE_FUNCTION bool Off(const TrkPos &p) const {
    return g == TRK_CART && (p.j >= sh(p.i).n2 || p.k >= sh(p.i).n3);
  }
  KOKKOS_INLINE_FUNCTION int64_t Cell(const TrkPos &p) const {
    const TrkShell s = sh(p.i);
    if (g == TRK_CS) {return static_cast<int64_t>(s.c0 + p.j*(s.n2/2) + p.k)*n + p.a;}
    if (g == TRK_CART) {
      const int u = U3(p.i);
      return static_cast<int64_t>(s.c0 + (p.j % s.u)*u + p.k % u)*n + (p.j/s.u)*l3 + p.k/u;
    }
    if (s.u == 1) {return static_cast<int64_t>(s.c0 + p.j)*n + p.k;}
    return static_cast<int64_t>(s.c0 + p.j*s.u + p.k % s.u)*n + p.k/s.u;
  }
  KOKKOS_INLINE_FUNCTION TrkPos Pos(const int64_t t) const {
    const TrkSlt s = sl(t/n);
    const int a = static_cast<int>(t % n);
    if (g == TRK_CS) {return {s.i, s.j, s.k, a};}
    if (g == TRK_CART) {return {s.i, s.j + sh(s.i).u*(a/l3), s.k + U3(s.i)*(a % l3), 0};}
    return {s.i, s.j, s.k + sh(s.i).u*a, 0};
  }
  // whether the cell through face f lies in another quarter (cs): it touches p's face f with
  // its own face f ^ 6 then, not f ^ 1
  KOKKOS_INLINE_FUNCTION bool Over(const TrkPos &p, const int f) const {
    return g == TRK_CS && f > 1 && ((f < 4) ? p.j : p.k) == ((f & 1) ? sh(p.i).n2/2 - 1 : 0);
  }
  // the face of the cell beyond p's face f with which it touches p (at a mirror p's own; at a
  // pole both cells' theta faces are the same end's)
  KOKKOS_INLINE_FUNCTION int Back(const TrkPos &p, const int f) const {
    if (Over(p, f)) {return f ^ 6;}
    if (g == TRK_SP && f < 4 && w[f & 1] != 0 && p.j == ((f & 1) ? sh(p.i).n2 - 1 : 0)) {return f;}
    return f ^ 1;
  }
  // the cell beside p, in its shell, through its face f (2 ..: theta-, theta+, phi-, phi+)
  KOKKOS_INLINE_FUNCTION TrkPos Next(const TrkPos &p, const int f) const {
    const TrkShell s = sh(p.i);
    int j = p.j, k = p.k;
    const int d = (f & 1) ? 1 : -1;
    if (g == TRK_CS) {
      if (!Over(p, f)) {return {p.i, j + ((f < 4) ? d : 0), k + ((f < 4) ? 0 : d), p.a};}
      const int e = (f & 1) ? s.n2/2 - 1 : 0, a = gr(24*p.a + ov[f-2]);
      if (f < 4) {return {p.i, k, e, a};}
      return {p.i, e, j, a};
    }
    if (g == TRK_CART) {
      const int m2 = s.n2 + (op[0] ? 2*s.u : 0), m3 = s.n3 + (op[1] ? 2*s.u : 0);
      return (f > 3) ? TrkPos{p.i, j, (k + d + m3) % m3, 0} : TrkPos{p.i, (j + d + m2) % m2, k, 0};
    }
    if (f > 3) {return {p.i, j, (k + d + s.n3) % s.n3, 0};}
    j += d;
    if (j < 0 || j >= s.n2) {
      const int e = w[j < 0 ? 0 : 1];
      if (e == 0) {
        j = (j + s.n2) % s.n2;
      } else {
        j = (j < 0) ? 0 : s.n2 - 1;
        if (e == 2) {k = (k + s.n3/2) % s.n3;}
      }
    }
    return {p.i, j, k, 0};
  }
  // from and to the mesh's own j, k (all MeshBlocks', in the shell's layer)
  KOKKOS_INLINE_FUNCTION TrkPos At(const int i, const int j, const int k) const {
    if (g == TRK_CS) {   // (k: the panels one after the other)
      const int nf = sh(i).n2, h = nf/2, p = k/nf, x = j - h, y = k % nf - h;
      if (y >= 0) {
        return (x >= 0) ? TrkPos{i, x, y, 4*p} : TrkPos{i, y, -1 - x, 4*p + 1};
      }
      return (x < 0) ? TrkPos{i, -1 - x, -1 - y, 4*p + 2} : TrkPos{i, -1 - y, x, 4*p + 3};
    }
    return {i, j, k, 0};
  }
  KOKKOS_INLINE_FUNCTION int64_t Num(const int i, const int j, const int k) const {
    return Cell(At(i, j, k));
  }
  KOKKOS_INLINE_FUNCTION TrkPos Mesh(const int64_t t) const {
    const TrkPos o = Pos(t);
    if (g != TRK_CS) {return o;}
    const int nf = sh(o.i).n2, h = nf/2, q = o.a % 4;
    const int x = (q == 0) ? o.j : ((q == 1) ? -1 - o.k : ((q == 2) ? -1 - o.j : o.k));
    const int y = (q == 0) ? o.k : ((q == 1) ? o.j : ((q == 2) ? -1 - o.k : -1 - o.j));
    return {o.i, x + h, (o.a/4)*nf + y + h, 0};
  }
  KOKKOS_INLINE_FUNCTION int Lane(const int a, const int dk) const {
    if (g == TRK_CART) {return TrkLaneShift(a, dk, n/l3, l3, 1);}
    return (g == TRK_CS) ? gr(24*a + dk) : (a + dk) % n;
  }
  // face f of the mesh's cells as a face of lane a's, in the lane's frame, and back
  KOKKOS_INLINE_FUNCTION int Turn(const int f, const int q) const {
    if (g != TRK_CS || f < 2) {return f;}
    const int at = ((f < 4) ? 0 : 1) + ((f & 1) ? 0 : 2), z = (at + q) & 3;   // (3, 5, 2, 4)
    return ((z & 1) ? 4 : 2) + ((z < 2) ? 1 : 0);
  }
  KOKKOS_INLINE_FUNCTION int OfMesh(const int f, const int a) const {return Turn(f, 4 - a % 4);}
  KOKKOS_INLINE_FUNCTION int ToMesh(const int f, const int a) const {return Turn(f, a % 4);}
};

// a face's momentum from the frame of the cell beside it to that of the one whose face f it
// is, where a quarter turn lies between them (TrkCells::Over)
KOKKOS_INLINE_FUNCTION
void TrkOver(const int f, Real *h) {
  const Real a = h[1];
  h[1] = (f < 4) ? -h[2] : h[2];
  h[2] = (f < 4) ? a : -a;
}
struct TrkVec {TrkReal a, b, c, d;};         // beta and gamma

// S in a cell from 27 values (TrkNodes): its own at the centre, at its faces,
// edges and corners sum(S/delta)/sum(1/delta) over the cells that touch there, trilinear in
// each octant.  Held as what they are above the cell's S, places 9 a + 3 b + c, a, b, c = 0,
// 1, 2 the low side, the middle, the high side along r, theta, phi.
// The weight of a cell (chi, half its width h along r; in one shell the widths are alike):
// 1/delta, delta what light sees of the cell from the shared place
KOKKOS_INLINE_FUNCTION Real TrkNodeW(const Real chi, const Real h) {
  return 1.0/fmax(chi*h, 1.0e-100);
}
constexpr int TRK_NW = 27, TRK_NT = 3*TRK_NW;
constexpr int TRK_NTD = TRK_NT + 18;   // (+ the depth factors, now and then)
// where value e of cell t = slot*n3 + lane lies: a slot's lanes side by side, as the lanes of
// a crossing read the same values
KOKKOS_INLINE_FUNCTION int64_t TrkNodeNum(const int64_t t, const int e, const int n3) {
  return (t/n3*TRK_NW + e)*n3 + t % n3;
}
// a quarter of S's rise across the cell along axis a, by the values in the middle of its faces: times
// (the places where a crossing enters + leaves) the slope's part of the crossing's mean S - S_c
KOKKOS_INLINE_FUNCTION TrkReal TrkNodeSlope(const float *w, const int n, const int a) {
  const int d = (a == 0) ? 9 : ((a == 1) ? 3 : 1);
  return 0.25*(static_cast<TrkReal>(w[(13+d)*n]) - w[(13-d)*n]);
}
// S - S_c at the place (x, y, z), -1 .. 1 along each axis, of the cell whose values begin at w, n
// apart, by axis: r[a] the part that the way from the cell's centre straight to the place gains
// along axis a (trilinear S: of a product of two axes half each, of three a third); S - S_c is
// their sum
template <class T>
KOKKOS_INLINE_FUNCTION
void TrkNodeBy(const float *w, const int n, const float x, const float y, const float z,
               T *r) {
  const int a = (x < 0) ? -9*n : 9*n, b = (y < 0) ? -3*n : 3*n, c = (z < 0) ? -n : n;
  const T u = Kokkos::fmin(Kokkos::fabs(x), 1.0f), v = Kokkos::fmin(Kokkos::fabs(y), 1.0f),
                t = Kokkos::fmin(Kokkos::fabs(z), 1.0f);
  const float *m = w + 13*n;
  const T o = m[0], ea = m[a] - o, eb = m[b] - o, ec = m[c] - o;
  const T ab = m[a+b] - o - ea - eb, ac = m[a+c] - o - ea - ec, bc = m[b+c] - o - eb - ec;
  const T q = u*v*t*(m[a+b+c] - o - ea - eb - ec - ab - ac - bc)*T(1.0/3.0);
  const T fab = T(0.5)*u*v*ab, fac = T(0.5)*u*t*ac, fbc = T(0.5)*v*t*bc;
  r[0] = u*ea + fab + fac + q;
  r[1] = v*eb + fab + fbc + q;
  r[2] = t*ec + fac + fbc + q;
}

struct TrkSlope {TrkReal a, b, c;};          // slopes of S (half a cell)
struct TrkLight {TrkReal i, d, s;};          // mean light, exit's D, exit's Sx
struct TrkExit {TrkReal d, s;};

// a batch's light, a row per place (less the batch's first): the n lanes' mean light, then
// their exits (the moments read the one, the faces the other)
struct TrkStore {
  DvceArray1D<TrkReal> v;
  int n;
  KOKKOS_INLINE_FUNCTION TrkReal &I(const size_t r, const int a) const {return v(3*r*n + a);}
  KOKKOS_INLINE_FUNCTION TrkExit &X(const size_t r, const int a) const {
    return *reinterpret_cast<TrkExit *>(&v((3*r + 1)*n + 2*a));
  }
  KOKKOS_INLINE_FUNCTION void Put(const size_t r, const int a, const TrkLight &o) const {
    I(r,a) = o.i;
    X(r,a) = TrkExit{o.d, o.s};
  }
};

// tally slots (per cell): moments (of K theta theta, phi phi, theta phi: the r row is the two
// half ranges' sum, TrkKat), then of each low face (r, theta, phi) 5: sum D, sum I, sum f_c I,
// what the cell below sends up less what the cell sends down (of I: both together)
enum TrkSlot {TRK_J = 0, TRK_K = 1, TRK_HP = 4, TRK_HM = 7, TRK_KM = 10, TRK_KP = 13,
              TRK_C1 = 22, TRK_X = 23, TRK_F = 24, TRK_N = 39};

// K's component a (rr, tt, pp, rt, rp, tp) from the slots g(s)
template <class G> KOKKOS_INLINE_FUNCTION
Real TrkKat(const G &g, const int a) {
  if (a == 0) {return g(TRK_KM) + g(TRK_KP);}
  if (a == 3 || a == 4) {return g(TRK_KM+a-2) + g(TRK_KP+a-2);}
  return g((a == 5) ? TRK_K+2 : TRK_K+a-1);
}

// a direction n (the frame at the cell's centre) as the light's own r sees it where it is: turned
// by the rotation that takes r at the crossing's middle to r at the centre, so that the light of
// a round star has the same moments wherever in the cell its few lines run.  By the centre's r a
// line's mu was wrong by the way between the two, and which lines cross a cell changes from
// shell to shell: H and K jumped by 1e-3 on any mesh.  x: the middle's place, twice (TrkRec);
// t: r's turn along the two level axes a half cell either way (TrkData::tn)
KOKKOS_INLINE_FUNCTION
void TrkAtPlace(const Real t0, const Real t1, const Real t2, const Real t3, const float *x,
                Real (&n)[3]) {
  const Real a = 0.5*Kokkos::fma(static_cast<Real>(x[1]), t0, x[2]*t2);
  const Real b = 0.5*Kokkos::fma(static_cast<Real>(x[1]), t1, x[2]*t3);
  const Real c = sqrt(1.0 - a*a - b*b), h = a*n[1] + b*n[2], y = n[0] + h/(1.0 + c);
  n[0] = Kokkos::fma(c, n[0], h);
  n[1] -= a*y;
  n[2] -= b*y;
}

// uniform light's moment of tally slot s, a unit J
KOKKOS_INLINE_FUNCTION
Real TrkEven(const int s) {
  if (s == TRK_K || s == TRK_K + 1) {return 1.0/3.0;}
  if (s >= TRK_HP && s < TRK_KM) {return (s < TRK_HM) ? 0.25 : -0.25;}
  return (s == TRK_KM || s == TRK_KP || s == TRK_KP + 4 || s == TRK_KP + 8) ? 1.0/6.0 : 0.0;
}

// J + 3 n.H has the flux H, but a cell's few lines give it 3 K_1 H, K_1 uniform light's K by the
// same lines, 1/3 to some %: the light of moving gas, 4 beta.n J, had that error of its flux.  d:
// what the half ranges p and m (their sum the flux) of the share e of the light (TrkUniform's:
// a beam's flux has no such error) miss, H by (1 - e) H + 3 e K_1 H = p + m.  K_1 as sum v n,
// what the lines do: they emit by their direction n in the cell's axes, the flux is summed along
// v, n as the light's own r has it (TrkAtPlace); by sum v v the flux was 2e-3 off in cells of 11
// degrees.  g(s,b): half range s's (0-2 up, 3-5 down) sum of v n_b (TrkData::aim); n: the third
// half range's normal (0, n0, n1)
template <class G> KOKKOS_INLINE_FUNCTION
void TrkLevelFlux(const G &g, const Real e, const Real n0, const Real n1, const Real (&p)[3],
                  const Real (&m)[3], Real (&dp)[3], Real (&dm)[3]) {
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

// the uniform light that a cell's light holds: a cell's few lines miss uniform light's half
// ranges and K by some %, and only this part of its light may be mended by that (from all of J
// the half ranges of a beam, and the dark sides of a cell above the star, went below 0).
// m(s): the raw moment, g(s) uniform light's by the same lines, a unit J; j: J.  Each pair of
// opposite half ranges (of H and of K, along the three axes) holds 2/(1/p + 1/q), p and q their
// brightness: J less the square of what a gradient puts between them; the least of the six.
template <class F, class G> KOKKOS_INLINE_FUNCTION
Real TrkUniform(const F &m, const G &g, const Real j) {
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
    const int k = TRK_KP + 4*a;
    pair(m(TRK_HP+a), g(TRK_HP+a), m(TRK_HM+a), g(TRK_HM+a));
    if (a == 0) {
      pair(m(k), g(k), m(TRK_KM), g(TRK_KM));
    } else {
      pair(m(k), g(k), m(TRK_K+a-1) - m(k), g(TRK_K+a-1) - g(k));
    }
  }
  return b;
}

// the share of the shell-mean star's light that is in a cell's (or through a face): all of
// it where the light is at least as bright (sc_trk_shell.cpp)
KOKKOS_INLINE_FUNCTION
Real TrkCommon(const Real full, const Real mean) {
  return (mean > 0.0) ? fmin(1.0, full/mean) : 0.0;
}

// where a cell's tallies are: MeshBlock by MeshBlock (a rank's are one run), in one the
// slots one after the other
struct TrkMap {
  int nx1, nx2, nx3, i0, g0, g1;   // (own MeshBlocks: g0 .. g1 - 1)
  DvceArray2D<int> dv;         // (i + i0)/nx1, j/nx2, k/nx3: the quotients, looked up
  DvceArray1D<int> gid;        // of a place in the lattice of MeshBlocks, x1 row by row
  DvceArray2D<int> row;        // an x1 row's first place, its MeshBlocks along x2
  DvceArray2D<int> org;        // a MeshBlock's first cell held (i, j, k), its shells held
  DvceArray1D<int64_t> base;   // cells held before it
  KOKKOS_INLINE_FUNCTION int Gid(const int i, const int j, const int k) const {
    const int r = dv(0,i);
    return gid(row(r,0) + dv(2,k)*row(r,1) + dv(1,j));
  }
  KOKKOS_INLINE_FUNCTION int64_t Num(const int g) const {   // (slot v is v Num further)
    return static_cast<int64_t>(org(g,3))*nx2*nx3;
  }
  KOKKOS_INLINE_FUNCTION
  int64_t At(const int nv, const int g, const int i, const int j, const int k) const {
    return nv*base(g) +
           (static_cast<int64_t>(i - org(g,0))*nx2 + j - org(g,1))*nx3 + k - org(g,2);
  }
};

// x[0 .. n-1] summed as the leaves are: pairs, pairs of pairs, ..
KOKKOS_INLINE_FUNCTION
Real TrkTree(Real *x, const int n) {
  for (int m = 1; m < n; m *= 2) {
    for (int r = 0; r + m < n; r += 2*m) {x[r] += x[r+m];}
  }
  return x[0];
}

constexpr int kTrkRanks = 64;

constexpr int kTrkOpen = 16;    // (more than 2 log2 of the leaves: a rank's sums)

// the ranks' sums, in the leaves' order, added as the tree goes on (TrkShare)
struct TrkSums {
  int n = 1;
  unsigned char a[kTrkRanks] = {}, b[kTrkRanks] = {};   // (n - 1 steps: x[a] += x[b])
  KOKKOS_INLINE_FUNCTION Real operator()(Real *x) const {
    for (int q = 0; q + 1 < n; ++q) {x[a[q]] += x[b[q]];}
    return x[0];
  }
};

// TrkData::kt (rays/sc_trk_shell.cpp), a cell's: K and half-range K, its share of light, the
// half-range fluxes along theta, phi: h+ (2), h- (2)


// S's change over half a cell between the neighbours l and u (TrkLoad)
KOKKOS_INLINE_FUNCTION
TrkReal TrkRise(const TrkCell c, const TrkCell l, const TrkReal hl, const TrkReal h,
                const TrkCell u, const TrkReal hu) {
  const TrkReal tl = l.chi*hl, tc = c.chi*h, tu = u.chi*hu;
  return tc*(tl*((c.s - l.s)/(tl + tc)) + tu*((u.s - c.s)/(tu + tc)))/
         Kokkos::fmax(tl + tu, tc);
}

// the light through face f of cell t, along the axis f/2, in the layer of its shell (the
// finer one beside the face): net light, light, its momentum along r, theta, phi, from the
// tallies u(r, dir, t) of the cells' low faces and the rows b(r, row, t) of TrkData::bus (t:
// a cell of the lane).  h(r, row): what enters at the top
struct TrkEdges {
  TrkCells ce;
  DvceArray1D<TrkArea> ar;
  int n1, nct;
  bool x0, x1;
  KOKKOS_INLINE_FUNCTION
  Real Area(const int f, const int c) const {
    const TrkArea A = ar(ce.sl(c).r);
    const Real s = (f < 2) ? (f ? A.r1 : A.r0) :
                             ((f < 4) ? ((f & 1) ? A.t1 : A.t0) : ((f & 1) ? A.p1 : A.p0));
    return (s > 1.0e-12*A.r0) ? s : 0.0;   // (0: the axis)
  }
  // (a high row's, else -1: TrkShell::ht)
  KOKKOS_INLINE_FUNCTION
  int Row(const int f, const int64_t t, const TrkSlt &p, const TrkShell &e) const {
    if (ce.g == TRK_CART) {
      const TrkPos o = ce.Pos(t);
      const int u = ce.U3(p.i);
      if (f == 3 && ce.op[0] && o.j == e.n2 - 1) {return e.ht + p.k;}
      return (f == 5 && ce.op[1] && o.k == e.n3 - 1) ? e.ht + (ce.op[0] ? u : 0) + p.j : -1;
    }
    if (ce.g == TRK_CS) {
      const int h = e.n2/2;
      return (f == 3 && p.j == h - 1) ? e.ht + p.k : ((f == 5 && p.k == h - 1) ? e.ht + h + p.j : -1);
    }
    return (f == 3 && p.j == e.n2 - 1 && ce.w[1] != 0) ? e.ht + p.k : -1;
  }
  template <class U, class B, class H> KOKKOS_INLINE_FUNCTION
  void Sum(const int f, const int64_t t, const U &u, const B &b, const H &h, Real *o) const {
    const int c = static_cast<int>(t/ce.n), dir = f/2;
    const TrkSlt p = ce.sl(c);
    const TrkShell e = ce.sh(p.i);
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
      } else if (no < e.n2 && hi) {   // (a coarser cell above, its light by where it lands)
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
struct TrkSide {
  TrkEdges g;
  DvceArray2D<Real> u, b;
  KOKKOS_INLINE_FUNCTION
  void Sum(const int f, const int64_t t, const Real top, const TrkSide &w, Real *o) const {
    g.Sum(f, t,
          [&](const int r, const int dir, const int64_t z) {
            return u(TRK_F + 5*dir + r, z/g.ce.n);
          },
          [&](const int r, const int y, const int64_t) {return b(r, y);},
          [&](const int r, const int y) {return (r == 0) ? 0.0 : top*w.b(r, y);}, o);
  }
};

// a MeshBlock's face along dir (hi: 1 the high end's) as the tables have it: a cell beside it
// (its global place), the face f_ of that cell in the mesh's axes and lf in the lane's frame
struct TrkFaceAt {
  int64_t tc;
  int io, cj, ck, f_, lf;
  bool in, edge;
  KOKKOS_INLINE_FUNCTION
  TrkFaceAt(const TrkCells &ce, const int n1, const int n2, const bool per, const int dir,
            const int hi, const int gi, const int gj, const int gk) {
    const bool cub = (ce.g == TRK_CS);
    // (a periodic x1's last face: its first one)
    const bool wrap = (per && dir == 0 && gi == n1);
    io = wrap ? 0 : ((dir == 0 && hi) ? gi - 1 : gi);
    in = (dir == 0 && gi > 0 && gi < n1);
    // cs: a panel's high face lies in its last cells' slots, any other high one is the low
    // one of the cell beside it, from the same numbers
    edge = cub && dir > 0 && hi && ((dir == 1) ? gj : gk % n2) % n2 == 0;
    const int back = (cub && !edge) ? 0 : 1;
    f_ = 2*dir + (((dir == 0 || back) && !wrap) ? hi : 0);
    cj = gj - (dir == 1 && hi && back);
    ck = gk - (dir == 2 && hi && back);
  }
  KOKKOS_INLINE_FUNCTION
  void Frame(const TrkCells &ce) {
    tc = ce.Num(io, cj, ck);
    lf = ce.OfMesh(f_, (ce.g == TRK_CS) ? tc % ce.n : 0);
  }
};

// a face's light (sums f, uniform light's o) as the rows take it: the net flux, the light
// in units of uniform light, the momentum flux with uniform light's exact
KOKKOS_INLINE_FUNCTION
void TrkFace(const Real *f, const Real *o, const Real wa, const int dir, Real *y) {
  const Real mi = (o[1] > 0.0) ? f[1]/o[1] : 0.0;
  y[0] = wa*f[0];
  y[1] = mi;
  for (int c = 0; c < 3; ++c) {
    y[2+c] = wa*(f[2+c] - mi*o[2+c]) + ((c == dir) ? mi/3.0 : 0.0);
  }
}

struct TrkData {
  int n1 = 0, n3 = 0, nl = 0, nc = 0, nb = 0;   // shells, lanes, own lines, slots, batches
  int nct = 0, nld = 0;       // slots of the first shell; landing slots (layers)
  int nbu = 0;                // rows of bus: these two, then the high faces' (TrkShell::hr, ht)
  TrkCells ce;
  std::vector<TrkShell> hs;   // (ce.sh on the host)
  int i0 = 0;                 // the mesh's shell that is shell 0 here: the lines' base
  size_t ns = 0, nsg = 0;     // segments: own (and the no before them), of all ranks
  int no = 0;                 // dbg_trk_edge: segments of no line before the own ones
  Real own = 0.0;             // GB of the tables here
  int64_t nru = 0;            // runs the lines are dealt in
  int64_t nu = 0, nq = 0, nv = 0;   // Reals of a tally us[], of q, of rv
  int64_t rp = 0;             // TrkReduce sums a rank's part by runs of so many Reals
  int nsd = 3;                      // sides of a MeshBlock whose low faces' light crosses ranks
  int64_t nfb = 0;                  // of the faces in rv, the light no cell keeps behind them
  int ng = 1, nr = 1, me = 0;
  int np = 1;                 // ranks a node (TrkNode)
  // rank r's leaves [lo[r], lo[r+1]), its sums [so[r], so[r+1]) of ts.n (whole branches, the
  // widest its leaves have); where the own ones lie in us, bus
  std::vector<int> lo, so, at;
  TrkSums ts;
  std::vector<int> lr;        // rank r's lines [lr[r], lr[r+1])
  size_t sa = 0;              // own segments: from this one of all on
  std::vector<int> lf;        // own leaf f's lines [lf[f], lf[f+1])
  TrkMap mp;
  std::vector<int64_t> rb;    // rank r's cells held [rb[r], rb[r+1])
  // tallies that cross while the lines above are walked (TrkReduceShells): rank r's MeshBlocks
  // from rg0[r] on; a MeshBlock's first shell, its shells held, the cells held before it; the
  // stream; shells at once; the first shell not yet summed (-1: all at the end)
  std::vector<int> rg0;
  std::vector<std::array<int64_t, 3>> mbh;
  DevExeSpace ex2;
  int rst = 0, rdo = -1;
  std::vector<DvceArray1D<Real>> us;   // tallies of open sums, us[0] the pass's
  std::vector<DvceArray1D<Real>> ow;   // memory of us, q outside the arena (TrkScratch)
  std::vector<DvceArray2D<Real>> bus;
  DvceArray1D<Real> rv;                // from the other ranks, one at a time: parts
                                       // of the own tallies, the mean star's, the faces
  Real w = 0.0;
  int ic = 0;                 // the ray cut: first shell walked (TrkCut)
  double ev = 0.0;            // the lines' worst volume error of a cell row
  std::vector<TrkRange> rg;   // the nb batches, for ray cut rgc and rgq rows of light
  int rgc = -1;
  int64_t rgq = 0, rgl = 0, rgb = -1;   // (for the store as it was)
  bool rgw = false;          // (all cells' shared values in the store too: nt)
  std::vector<unsigned> pe;   // (2*leaf + go)*(n1 + 1) + shell: its first place
  std::vector<int> hz;        // a shell's first row of hc
  std::vector<double> rf, tf;
  DvceArray1D<TrkSeg> sg;
  DvceArray1D<int> s0;               // line: first segment
  DvceArray1D<int> core;
  DvceArray1D<int> tu, tv;           // line: its deepest shell's first segment, and one past it
  DvceArray1D<TrkPiece> pc;
  TrkPts pt;
  TrkReal xu = 1.0;                  // units of TrkPts in a length
  Real hor = 0.25;                   // the points' largest distance over the radius there
  // the lag held at the points, rows (2*point + way) of nh numbers: the lanes from ah on (the
  // mean star's: the last).  la0, la1: of the step's two past states, I^n and x;
  // lac: where this build writes (none: a build that is not kept)
  int nh = 0, ah = 0;
  DvceArray1D<float> la0, la1, lac;
  Real qr = 0.0, wv = 0.0;           // the time formula: qr (I - (1 - wv) I^n - wv x)
  int kp = 0;                        // (ray_trk_past)
  bool one = false;                  // x = I^n + what is held beside its lag (TrkPts::k)
  Real rbe = 1.0;                    // backward Euler's q over qr
  DvceArray1D<TrkReal> rw;           // by place: its line's lw
  DvceArray1D<TrkRec> rc;            // by place, or sx: 2*segment + way (TrkStep::rec)
  DvceArray1D<unsigned> sx;
  DvceArray1D<TrkReal> lw;           // a line's weight over D.w
  DvceArray1D<TrkReal> iv;           // 1/V of a slot's cells
  TrkPlace pl;                       // its crossings' mean place
  // cs: a lane's axes (24, 9), a column's frames in them (TrkSlt::o; the cell's, its faces'
  // 2 .. 5: trk::MeshCs::Frame) and the cos, sin between its xi and eta normals
  DvceArray2D<Real> la, fr;
  DvceArray2D<TrkReal> ne;
  DvceArray2D<TrkReal> tn;           // (4, layer and j) TrkAtPlace
  DvceArray2D<TrkReal> ro;           // (9*(face - 2) + 3*a + b, layer and j): cell frame to a face's
  DvceArray1D<unsigned> off;         // ((2*leaf + go)*nc + c)*6 + exit face -> its first place
  DvceArray1D<unsigned> boff, bent;  // per leaf and first shell's slot: the core lines there
  // layers: leaf*nld + landing slot -> le, the coarser cells' exits that enter there (their
  // places, and 2*(segment they enter) + way)
  DvceArray1D<unsigned> lof;
  DvceArray2D<unsigned> le;
  DvceArray1D<int> ldi;              // a landing slot's 2*shell + face (0: r-, 1: r+)
  DvceArray1D<int> hc;               // a high face's slot, and nc more along theta
  DvceArray1D<TrkReal> bwq;          // (bent's order) face share
  DvceArray2D<TrkReal> bf;           // (bent's order) direction in the face's frame
  DvceArray1D<int> bdk;
  DvceArray1D<TrkReal> hr;           // shell widths
  DvceArray1D<TrkArea> ar;           // (TrkSlt::r)
  DvceArray2D<int> org;              // an own MeshBlock's first cell (i < 0: below i0), its
                                     // layer's cells in theta and phi
  // state
  DvceArray1D<TrkCell> cs;
  DvceArray1D<TrkSlope> gd;
  DvceArray1D<TrkVec> be;
  DvceArray1D<TrkRate> rt;
  DvceArray1D<TrkOne> co;            // the four as the walk and the tallies read them (TrkPack)
  DvceArray1D<TrkReal> q;            // one batch (TrkStore)
  bool wall = false;                 // the walk reads the shared values: from the first source
                                     // on (TrkLoad; the tallies of I = 1 are made without
                                     // them), but not in RaysNoBath's closures
  bool told = false;                 // (TrkNodesCount)
  // with it a cell's TRK_NW values; with old light TRK_NTD: three times as many, the second and
  // third what they are above those of the step's two past states, and the depth factors, made
  // (win) for the shells of a batch and one more each side alone (TrkWindow), behind its light
  // in q; nw0: the first cell there is, wi: the shells
  DvceArray1D<float> nw;
  DvceArray1D<float> ri;             // TrkRises, where the light's store has no room
  bool win = false;
  int64_t nw0 = 0;
  int nws = TRK_NW;                  // (or TRK_NTD)
  int wi[2] = {-1, -1};
  // the store: nqb Reals from q on, the light, from nqs (TrkReals) on the mean S; or with all
  // cells' values from shell nti on (nt, made once a pass) at its end (TrkRanges)
  int64_t nqb = 0, nqs = 0;
  DvceArray1D<float> nt;
  int nti = 0;
  int whole = -1;                    // (what was said of it)
  DvceArray1D<Real> eg;              // a cell's E and dS/dE (until TrkNodes; win:
                                     // until the last TrkWindow), nge
  int nge = 2;                       // numbers (static light, 4: + ln rho, 4 ln T)
  DvceArray1D<float> dp;             // one over the six depth factors of a cell (TrkHalf), a
                                     // slot's lanes side by side as nw's
  DvceArray1D<float> gs;             // with old light instead, for TrkWindow: a cell's rho and T
                                     // now and at the step's two past states
  VetKapLaw kap;                     // what dp asks of the opacity (VetKirch)
  DvceArray1D<TrkReal> qs;           // with it, as q: a crossing's mean S less the cell's
  DvceArray1D<TrkCell> st;           // (2*line + way, lane): D, Sx where a piece ended
  bool loc = false;                  // I^0 = the cells' E (rays_td_init = local)
  bool rest = false;                 // the lag that no longer changes (TrkLagNew)
  DvceArray1D<float> sr, se;         // there: the steady light less its two pasts, the lag
  DvceArray1D<TrkCell> b0;           // (line, lane): the entering D, Sx at the cut
  TrkRungs rn;
  int rung = -1;                     // (RadiationVet::trk_rung they were made for)
  std::vector<int> rim;              // (RadiationVet::trk_rim, likewise)
  DvceArray2D<Real> iso;             // (slot, c): the tallies of I = 1
  DvceArray2D<Real> aim;             // (6*b + half range, c): those of I = n_b (TrkLevelFlux)
  DvceArray2D<Real> biso;            // (5, slot) of bus: (5, slot*n3 + lane), the light entering
                                     // through the inner face, then the landing slots'
  // x1 mirrors (mir: inner, outer): the light out of (eo) and into (ei) the line ends
  // 2*line + (0 start, 1 end); end e takes the mean of the exits ms(e,.) with the weights
  // mw(e,.), md(e,.) lanes on.  Behind the n3 lanes of I what it is above its two pasts, then the lag
  // (per: a periodic x1, Cartesian: the ends as mirrors, each fed by the other's exits)
  bool mir[2] = {false, false}, per = false;
  DvceArray2D<TrkReal> eo, ei, mw;
  DvceArray2D<TrkReal> bm;    // (own line, lane): the beams' light at its start (none: empty)
  DvceArray2D<int> ms, md;
  // the shell-mean star (rays/sc_trk_shell.cpp): the same lines and one lane, kd = 0 (all
  // lanes: -1); its exits and moments kt (as iso) and entering light kb (as biso), of them
  // what the cells have above their shell's ks, the shells' faces kf (r-, r+ of the last;
  // 2 on: lateral): net light, normal stress; the ends' means
  int kd = -1;
  std::shared_ptr<TrkData> mn;
  DvceArray2D<Real> kt, kb, ks, kf;
  Real hin[2] = {0.0, 0.0}, end[4] = {0.0, 0.0, 0.0, 0.0};
  // crossings with mean light < 0, with Sx < 0, not of second order in time (TrkOldMix), whose
  // light at a past state is < 0 as it is held
  // (TrkWalk's counts, on the device, in many places: millions of threads that add to one
  // number wait for each other)
  static constexpr int NCNT = 16384;
  Kokkos::View<Real *[4], Kokkos::LayoutLeft, DevMemSpace> cnt{"trk_cnt", NCNT};
  Real nneg[4] = {0.0, 0.0, 0.0, 0.0};
};

template <int G> TrkStep<G> TrkLaneStep(const TrkData &D);
template <> inline TrkStep<TRK_SP> TrkLaneStep<TRK_SP>(const TrkData &D) {return {D.n3, D.kd};}
template <> inline TrkStep<TRK_CART> TrkLaneStep<TRK_CART>(const TrkData &D) {
  return {D.n3/D.ce.l3, D.ce.l3, D.kd};
}
template <> inline TrkStep<TRK_CS> TrkLaneStep<TRK_CS>(const TrkData &D) {
  return {D.ce.gr.data(), D.kd};
}

void TrkCut(TrkData &D, const int ic);   // (the lines' parts below shell ic)
void TrkRanges(TrkData &D);              // (the batches of the present cut and store)
void TrkHold(TrkData &D, const int m);   // (TrkPts for the interval m, both stars')
void TrkSumRanks(TrkData &D, const std::vector<DvceArray2D<Real>> &a);
void TrkWalkRate(TrkData &D);
void TrkPack(TrkData &D, const bool dop);   // (cs, gd, be -> co)
void TrkNodes(TrkData &D, const bool dop);  // (cs, eg -> nw, dp)
void TrkNodesOf(TrkData &D, const bool dop, const int i0, const int i1);   // (td: co, rt, eg)
void TrkWindow(TrkData &D, const bool dop, const int ib);
void TrkNodesCount(const TrkData &D);
void TrkShellSet(TrkData &D);
void TrkShellLanes(TrkData &D, const bool dop);
void TrkShellStar(TrkData &D, const bool dop);
void TrkShellTell(TrkData &D, const Real top);

}  // namespace radvet
#endif  // RAD_VET_CLOSURE_RAYS_SC_TRK_HPP_
