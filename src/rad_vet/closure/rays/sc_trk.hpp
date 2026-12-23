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
//! of ranks (a power of two up to ng) and in any MeshBlock layout.

#include <memory>
#include <vector>
#include "athena.hpp"
#include "rad_vet/params/rad_vet_defs.hpp"

namespace radvet {

// the lines' own arithmetic and storage: double (float, with -D VET_TRK_FLOAT, leaves
// 6e-8 in uniform light)
#ifdef VET_TRK_FLOAT
using TrkReal = float;
#else
using TrkReal = double;
#endif

// a crossing, 56 bytes: its length (scaled to the cell's true volume), cell c and line l,
// its lane shift dk, the direction n of the line's way 0 in the cell's frame, and where the
// line enters and leaves the cell (r, theta, phi: -1 .. 1; way 0).  Directions and places
// are as the host lines hold them (float); lengths and weights are double
struct TrkSeg {
  TrkReal len;
  int c, l;
  int dk;
  float n[3], xi[6];
};
struct TrkCell {TrkReal chi, s;};            // comoving
struct TrkArea {Real r0, r1, t0, t1, p;};    // a cell's faces: r, theta (low, high), phi

// The cells held.  A lane is one phi step of the coarsest layer of the mesh (n of them); in
// a shell of cells u times finer in phi (u = 1: no layers) lane a of a crossing lies u a
// cells on.  So the cells are counted slot by slot, a slot the n cells of one shell, one
// row j and one k mod u: t = slot*n + lane, and a crossing keeps its slot in every lane
struct TrkShell {
  int c0, r0, u, n2, n3;   // first slot, first row (i, j), u, the shell's rows and phi cells
  int ld[2];               // its r-, r+ face on a coarser shell: first landing slot, or -1
  // the light out through high faces that no cell above keeps, as rows of TrkData::bus: its
  // r+ face at the mesh's end or below a coarser shell (by slot), its last theta face at a
  // mirror or pole (by k mod u); or -1
  int hr, ht;
};
struct TrkSlt {int i, j, k, r, o;};   // a slot's shell, row j, k mod u, row (i, j), TrkData::ro's
struct TrkCells {
  int n;
  DvceArray1D<TrkShell> sh;   // (one more: the ends)
  DvceArray1D<TrkSlt> sl;
  KOKKOS_INLINE_FUNCTION int64_t At(const int i, const int j, const int k) const {
    const TrkShell s = sh(i);
    if (s.u == 1) {return static_cast<int64_t>(s.c0 + j)*n + k;}
    return static_cast<int64_t>(s.c0 + j*s.u + k % s.u)*n + k/s.u;
  }
  KOKKOS_INLINE_FUNCTION void Of(const int64_t t, int &i, int &j, int &k) const {
    const TrkSlt s = sl(t/n);
    i = s.i; j = s.j; k = s.k + sh(s.i).u*static_cast<int>(t % n);
  }
};
struct TrkVec {TrkReal a, b, c, d;};         // beta and gamma
struct TrkSlope {TrkReal a, b, c;};          // slopes of S (half a cell)
struct TrkLight {TrkReal i, d, s;};          // mean light, exit's D, exit's Sx
struct TrkExit {TrkReal d, s;};

// a batch's light, a record per crossing and way: the n lanes' mean light, then their exits
// (the moments read the one, the faces the other)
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

// the light held between builds (vgd_tds, vgd_tdp, vgd_tdo, trk_cur), a row of n lanes per
// crossing and way.  Not by the View's own operator(): one of three or more dimensions has
// 32-bit extents and reckons a place in its indices' type, and a rank holds more than 2^32
// numbers (evolved m35: 6.4e9)
struct TrkKept {   // (behind the lanes the shell-mean star's one)
  RayReal *p;
  int n;
  KOKKOS_FORCEINLINE_FUNCTION RayReal &operator()(const int64_t r, const int a) const {
    return p[r*n + a];
  }
};
inline TrkKept TrkKeep(const RayArr5D &x) {return {x.data(), x.extent_int(4)};}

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

// uniform light's moment of tally slot s, a unit J
KOKKOS_INLINE_FUNCTION
Real TrkEven(const int s) {
  if (s == TRK_K || s == TRK_K + 1) {return 1.0/3.0;}
  if (s >= TRK_HP && s < TRK_KM) {return (s < TRK_HM) ? 0.25 : -0.25;}
  return (s == TRK_KM || s == TRK_KP || s == TRK_KP + 4 || s == TRK_KP + 8) ? 1.0/6.0 : 0.0;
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

// TrkData::kt (rays/sc_trk_shell.cpp), a cell's: K and half-range K, its share of light, the
// half-range fluxes along theta, phi: h+ (2), h- (2)


// the cell in place of (j, k) past a theta end (w0, w1: TrkData::wt) or a phi end
struct TrkCol {int j, k;};
KOKKOS_INLINE_FUNCTION
TrkCol TrkAcross(int j, int k, const int n2, const int n3, const int w0, const int w1) {
  if (j < 0 || j >= n2) {
    const int w = (j < 0) ? w0 : w1;
    if (w == 0) {
      j = (j + n2) % n2;
    } else {
      j = (j < 0) ? 0 : n2 - 1;
      if (w == 2) {k += n3/2;}
    }
  }
  return {j, (k + n3) % n3};
}


// S's change over half a cell between the neighbours l and u (TrkLoad)
KOKKOS_INLINE_FUNCTION
TrkReal TrkRise(const TrkCell c, const TrkCell l, const TrkReal hl, const TrkReal h,
                const TrkCell u, const TrkReal hu) {
  const TrkReal tl = l.chi*hl, tc = c.chi*h, tu = u.chi*hu;
  return tc*(tl*((c.s - l.s)/(tl + tc)) + tu*((u.s - c.s)/(tu + tc)))/
         Kokkos::fmax(tl + tu, tc);
}

// the light through the low face of cell (gi, gj, gk) along dir, in the layer of the shell io
// beside it (the finer one): net light, light, its momentum along r, theta, phi, from the
// tallies u(r, i, j, k) of dir's low faces and the rows b(r, row, t) of TrkData::bus (t: a
// cell of the lane).  h(r, row): what enters at the top
struct TrkEdges {
  TrkCells ce;
  DvceArray1D<TrkArea> ar;
  int n1, nct, w0, w1;
  bool x0, x1;
  KOKKOS_INLINE_FUNCTION
  Real Area(const int dir, const int gi, const int gj, const int io) const {
    const TrkShell h = ce.sh(io);
    const bool e = (dir == 1 && gj == h.n2);
    const TrkArea A = ar(h.r0 + (e ? h.n2 - 1 : gj));
    const Real s = (dir == 0) ? (io == gi ? A.r0 : A.r1) :
                                ((dir == 1) ? (e ? A.t1 : A.t0) : A.p);
    return (s > 1.0e-12*A.r0) ? s : 0.0;   // (0: the axis)
  }
  template <class U, class B, class H> KOKKOS_INLINE_FUNCTION
  void Sum(const int dir, const int gi, const int gj, const int gk, const int io, const U &u,
           const B &b, const H &h, Real *o) const {
    const TrkShell e = ce.sh(io);
    const TrkCol c = TrkAcross(gj, gk, e.n2, e.n3, w0, w1);   // (the cell above the face)
    const int64_t t = ce.At(io, c.j, c.k);
    const int q = static_cast<int>(t/ce.n) - e.c0;
    const bool top = (dir == 0 && gi == n1);
    const int no = (dir == 0 && gi > 0 && !top) ? ce.sh(io == gi ? gi - 1 : gi).n2 : e.n2;
    for (int r = 0; r < 5; ++r) {
      const Real s = (r == 1) ? 1.0 : -1.0;
      if (top) {
        const Real x = b(r, e.hr + q, t);
        o[r] = x + s*(x1 ? ((r == 2) ? -x : x) : h(r, e.hr + q));   // (x1: a mirror)
      } else if (no < e.n2 && io != gi) {   // (a coarser cell above, its light by where it
        o[r] = b(r, e.hr + q, t) + s*b(r, nct + e.ld[1] + q, t);   // lands)
      } else if (dir == 1 && gj == e.n2 && w1 != 0) {
        const int y = e.ht + ce.sl(e.c0 + q).k;
        const Real x = b(r, y, t);
        o[r] = (w1 == 1) ? x + s*((r == 3) ? -x : x) : x;
      } else {
        const Real f = u(r, gi, c.j, c.k), y = s*f;
        o[r] = f;
        if (dir == 0 && gi == 0) {o[r] += x0 ? ((r == 2) ? -y : y) : b(r, q, t);}
        if (no < e.n2) {o[r] += b(r, nct + e.ld[0] + q, t);}
        if (dir == 1 && gj == 0 && w0 == 1) {o[r] += (r == 3) ? -y : y;}
      }
    }
  }
};

// the same from one lane's tallies: u (tally slot, slot), b (sum, row)
struct TrkSide {
  TrkEdges g;
  DvceArray2D<Real> u, b;
  KOKKOS_INLINE_FUNCTION
  void Sum(const int dir, const int gi, const int gj, const int gk, const int io,
           const Real top, const TrkSide &w, Real *o) const {
    g.Sum(dir, gi, gj, gk, io,
          [&](const int r, const int i, const int j, const int k) {
            return u(TRK_F + 5*dir + r, g.ce.At(i, j, k)/g.ce.n);
          },
          [&](const int r, const int y, const int64_t) {return b(r, y);},
          [&](const int r, const int y) {return (r == 0) ? 0.0 : top*w.b(r, y);}, o);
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
  bool whole = false;         // the own lines walked at once, their light all in q (TrkPass)
  int nbu = 0;                // rows of bus: these two, then the high faces' (TrkShell::hr, ht)
  TrkCells ce;
  std::vector<TrkShell> hs;   // (ce.sh on the host)
  int i0 = 0;                 // the mesh's shell that is shell 0 here: the lines' base
  size_t ns = 0, nsg = 0;     // segments: own (and the no before them), of all ranks
  int no = 0;                 // dbg_trk_edge: segments of no line before the own ones
  Real own = 0.0;             // GB of the tables here (TrkRoom)
  int64_t nru = 0;            // runs the lines are dealt in
  int64_t nu = 0, nq = 0, nv = 0;   // Reals of a tally us[], of q, of rv
  int64_t nfb = 0;                  // of the faces in rv, the light no cell keeps behind them
  int ng = 1, nr = 1, me = 0;
  int np = 1;                 // ranks a node (TrkNode)
  std::vector<int> lr;        // rank r's lines [lr[r], lr[r+1])
  size_t sa = 0;              // own segments: from this one of all on
  std::vector<char> b0lf;     // batch b starts a leaf
  std::vector<int> b1lf;      // the (own) leaf it ends, or -1
  TrkMap mp;
  std::vector<int64_t> rb;    // rank r's cells held [rb[r], rb[r+1])
  std::vector<DvceArray1D<Real>> us;   // tallies of open sums, us[0] the pass's
  std::vector<DvceArray1D<Real>> ow;   // memory of us, q outside the arena (TrkScratch)
  std::vector<DvceArray2D<Real>> bus;
  DvceArray1D<Real> rv;                // from the other ranks, one at a time: the source, parts
                                       // of the own tallies, the mean star's, the faces
  Real w = 0.0;
  int ic = 0;                 // the ray cut: first shell walked (TrkCut)
  DvceArray1D<int> lo, hi;    // a line's segments [lo, hi) below it
  bool iso_done = false;
  bool wr = false;            // the walk writes the crossings' new light
  double ev = 0.0;            // the lines' worst volume error of a cell row
  int w0 = 0, w1 = 2147483647;   // of cells w0 to w1 - 1 alone (static walk)
  std::vector<int> bl;        // batches of lines
  std::vector<size_t> bs;
  std::vector<double> rf, tf;
  int wt[2] = {0, 0};         // the theta ends: 0 periodic, 1 mirror, 2 pole
  DvceArray1D<TrkSeg> sg;
  DvceArray1D<int> s0;               // line: first segment
  DvceArray1D<char> core;
  DvceArray1D<unsigned> en;          // exits by cell and face: 2*(segment in its batch) + way
  DvceArray1D<unsigned> ce_s;        // segments by cell (in their batch), a cell's from off/2 on
  DvceArray1D<TrkReal> lw;           // a line's weight over D.w
  DvceArray1D<TrkReal> iv;           // 1/V of a slot's cells
  DvceArray2D<TrkReal> ro;           // (9*(face - 2) + 3*a + b, layer and j): cell frame to a face's
  DvceArray1D<unsigned> off;         // (batch*nc + c)*6 + face -> en
  DvceArray1D<unsigned> boff, bent;  // per leaf and first shell's slot: the core lines there
  // layers: batch*nld + landing slot -> le, the coarser cells' exits that enter there (as en)
  DvceArray1D<unsigned> lof, le;
  DvceArray1D<int> ldi;              // a landing slot's shell
  DvceArray1D<int> hc;               // a high face's slot, and nc more along theta
  DvceArray1D<TrkReal> bwq;          // (bent's order) face share
  DvceArray2D<TrkReal> bf;           // (bent's order) direction in the face's frame
  DvceArray1D<int> bdk;
  DvceArray1D<TrkReal> hr;           // shell widths
  DvceArray1D<TrkArea> ar;           // (row (i, j))
  DvceArray2D<int> org;              // an own MeshBlock's first cell (i < 0: below i0), its
                                     // layer's cells in theta and phi
  // state
  DvceArray1D<TrkCell> cs;
  DvceArray1D<TrkSlope> gd;
  DvceArray1D<TrkVec> be;
  DvceArray1D<TrkReal> q;            // one batch (TrkStore)
  DvceArray1D<TrkCell> b0;           // (line, lane): the entering D, Sx at the cut
  DvceArray2D<Real> iso;             // (slot, c): the tallies of I = 1
  DvceArray2D<Real> biso;            // (5, slot) of bus: (5, slot*n3 + lane), the light entering
                                     // through the inner face, then the landing slots'
  // x1 mirrors (mir: inner, outer): the light out of (eo) and into (ei) the line ends
  // 2*line + (0 start, 1 end); end e takes the mean of the exits ms(e,.) with the weights
  // mw(e,.), md(e,.) lanes on
  bool mir[2] = {false, false};
  DvceArray2D<TrkReal> eo, ei, mw;
  DvceArray2D<int> ms, md;
  // the shell-mean star (rays/sc_trk_shell.cpp): the same lines and one lane, kd = 0 (all
  // lanes: -1); its exits and moments kt (as iso) and entering light kb (as biso), of them
  // what the cells have above their shell's ks, the shells' faces kf (r-, r+ of the last;
  // 2 on: lateral): net light, normal stress; the ends' means
  int kd = -1;
  int nh = 0, ah = 0;   // lanes of a row of held light (TrkKept), where the own ones start
  std::shared_ptr<TrkData> mn;
  DvceArray2D<Real> kt, kb, ks, kf;
  Real hin[2] = {0.0, 0.0}, end[4] = {0.0, 0.0, 0.0, 0.0};
  // crossings with mean light < 0, with Sx < 0, not second order in time
  Real nneg[4] = {0.0, 0.0, 0.0, 0.0};   // (the last: stored light < 0)
};

void TrkCut(TrkData &D, const int ic);   // (the lines' parts below shell ic)
void TrkSumRanks(TrkData &D, const DvceArray2D<Real> &a);
void TrkShellSet(TrkData &D, const size_t mxs);
void TrkShellStar(TrkData &D, const bool dop);
void TrkShellTell(TrkData &D, const Real top);

}  // namespace radvet
#endif  // RAD_VET_CLOSURE_RAYS_SC_TRK_HPP_
