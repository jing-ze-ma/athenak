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
struct TrkKept {
  RayReal *p;
  int n;
  KOKKOS_FORCEINLINE_FUNCTION RayReal &operator()(const int64_t r, const int a) const {
    return p[r*n + a];
  }
};
inline TrkKept TrkKeep(const RayArr5D &x) {return {x.data(), x.extent_int(4)};}

// tally slots (per cell): moments, then per face 5: sum D, sum I, sum f_c I
enum TrkSlot {TRK_J = 0, TRK_K = 1, TRK_HP = 7, TRK_HM = 10, TRK_KM = 13, TRK_KP = 16,
              TRK_C1 = 25, TRK_X = 26, TRK_F = 27, TRK_N = 57};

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

// a crossing's light wi along n into a cell's moments
KOKKOS_INLINE_FUNCTION
void TrkMoments(Real *m, const Real wi, const TrkReal *n) {
  m[TRK_J] += wi;
  for (int r = 0; r < 3; ++r) {
    const Real wn = wi*n[r];
    m[TRK_K+r] += wn*n[r];
    const bool up = n[r] > 0;
    m[(up ? TRK_HP : TRK_HM) + r] += wn;
    for (int s = 0; s < 3 && up; ++s) {m[TRK_KP+3*r+s] += wn*n[s];}
    if (r == 0 && !up) {
      for (int s = 0; s < 3; ++s) {m[TRK_KM+s] += wn*n[s];}
    }
  }
  m[TRK_K+3] += wi*n[0]*n[1];
  m[TRK_K+4] += wi*n[0]*n[2];
  m[TRK_K+5] += wi*n[1]*n[2];
}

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
enum TrkShellSlot {TKS_K = 0, TKS_KM = 6, TKS_R = 18, TKS_H = 19, TKS_N = 23};

namespace trk {struct Set;}

struct TrkData {
  int n1 = 0, n3 = 0, nl = 0, nc = 0, nb = 0;   // shells, lanes, own lines, slots, batches
  int nct = 0, nld = 0;       // slots of the first shell; landing slots (layers)
  TrkCells ce;
  std::vector<TrkShell> hs;   // (ce.sh on the host)
  int i0 = 0;                 // the mesh's shell that is shell 0 here: the lines' base
  size_t ns = 0, nsg = 0;     // segments: own (and the no before them), of all ranks
  int no = 0;                 // dbg_trk_edge: segments of no line before the own ones
  Real own = 0.0;             // GB of the tables here (TrkRoom)
  int64_t nru = 0;            // runs the lines are dealt in
  int64_t nu = 0, nq = 0, nv = 0;   // Reals of a tally us[], of q, of rv
  int ng = 1, nr = 1, me = 0;
  int np = 1;                 // ranks a node (TrkNode)
  std::vector<int> lr;        // rank r's lines [lr[r], lr[r+1])
  size_t sa = 0;              // own segments: from this one of all on
  std::vector<char> b0lf;     // batch b starts a leaf
  std::vector<int> b1lf;      // the (own) leaf it ends, or -1
  TrkMap mp;
  std::vector<int64_t> rb;    // rank r's cells held [rb[r], rb[r+1])
  std::vector<DvceArray1D<Real>> us;   // tallies of open sums, us[0] the pass's
  std::vector<DvceArray2D<Real>> bus;
  DvceArray1D<Real> gb, fb, bb;        // other ranks' source, faces, cut light
  DvceArray1D<Real> rv;                // and parts of the own tallies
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
  // the shell-mean light (rays/sc_trk_shell.cpp).  A ring: the lines of one p; a target:
  // ring, shell, way (in, out, neither)
  int ntg = 0;
  DvceArray1D<int> rg;               // an own line's ring
  std::vector<int> cb;               // batch b's chunks of crossings of one target
  DvceArray1D<unsigned> co, ci;      // chunk -> ci: 2*(segment in its batch) + way
  DvceArray1D<int> to, ti;           // leaf*ntg + target -> ti: its chunks
  DvceArray1D<double> rr;            // the shells' faces
  DvceArray2D<double> tw;            // (2, target): sums of the weights and places
  DvceArray2D<Real> cs1, ss, ps;     // sums of a chunk, a crossing, some of its lanes
  DvceArray2D<Real> rs, kl, sm, kt;  // targets' sums, their light, shell means, the tables
  std::vector<DvceArray2D<Real>> hk; // the lines' tallies of it
  DvceArray1D<Real> hv;              // (ranks' parts)
  // crossings with mean light < 0, with Sx < 0, not second order in time
  Real nneg[4] = {0.0, 0.0, 0.0, 0.0};   // (the last: stored light < 0)
};

void TrkCut(TrkData &D, const int ic);   // (the lines' parts below shell ic)
void TrkShellSet(TrkData &D, const trk::Set &S, const std::vector<double> &x,
                 const size_t mxs);
void TrkShellLight(TrkData &D, const int ib);
void TrkShellTell(TrkData &D);

}  // namespace radvet
#endif  // RAD_VET_CLOSURE_RAYS_SC_TRK_HPP_
