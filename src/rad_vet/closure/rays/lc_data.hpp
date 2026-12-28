#ifndef RAD_VET_CLOSURE_RAYS_LC_DATA_HPP_
#define RAD_VET_CLOSURE_RAYS_LC_DATA_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file lc_data.hpp
//! \brief the lines of the rays on the device: crossings (LcSeg), batches (LcRange),
//! the stretches that hold the light in flight (LcPts), and all tables of a run
//! (LcData)
//!
//! Layers (2:1 in theta and phi between shells): a line starts once a cell of the finest
//! layer it meets.  A face between layers is the finer cells': their own exits and the
//! light that lands in them (the coarser cells' exits, sorted by the cell they enter: the
//! line's next segment); the coarser face is its sub-faces' sum (LayerBV::FixFlux).
//!
//! Several ranks: every rank holds the source of the whole mesh and walks its own lines
//! (their tables and old light are here alone).  The lines are cut into ng runs (leaves),
//! each tallied alone: one a rank (ray_lc_leaves = 0; another number of ranks then
//! differs by round-off), or a fixed power of two of them (ray_lc_leaves), added two by
//! two, then four by four .., on a rank and on over the ranks, so that the sums are the
//! same bits on any number of ranks up to ng.  In any MeshBlock layout the same bits.  A
//! rank has leaves in a row, r ng/nr on; where they are no whole branch of the tree (nr
//! no power of two) it hands on several sums (LcShare).

#include <algorithm>
#include <climits>
#include <memory>
#include <string>
#include <vector>

#include "athena.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/params/rad_vet_defs.hpp"
#include "rad_vet/matter/rad_vet_opacity.hpp"
#include "rad_vet/closure/rays/ray_segment.hpp"
#include "rad_vet/closure/rays/lc_cells.hpp"
#include "rad_vet/closure/rays/lc_state.hpp"
#include "rad_vet/closure/rays/lc_tally.hpp"

namespace radvet {

// a crossing, 64 bytes: its length (scaled to the cell's true volume), cell c and line l,
// its lane shift dk, its two ways' places in the cells' order (e0: way 0, e1), the
// direction n of the line's way 0 in the cell's frame, and where the line enters and
// leaves the cell (r, theta, phi: -1 .. 1; way 0).  Directions and places in the cell are
// as the host lines hold them (float); lengths and weights are double
//
// Places.  A line runs inwards to its deepest shell, then outwards; its crossings of that
// shell are of the outward part (a core line: way 0 all outwards, way 1 all inwards).  So
// inward light never leaves through an r+ face, outward light never through an r- face.
// The crossings and ways of the own lines are counted by leaf, part (go: 0 inwards, 1
// outwards), shell, slot, exit face, line: that is their place e, whose n3 lanes are the
// CELL's.  A cell's light of one part is a run of places, and so is a run of shells'
struct LcSeg {
  LcReal len;
  int c, l;
  int dk;
  unsigned e0, e1;
  float n[3], xi[6];
};

// a place's crossing as the tallies take it, 32 bytes, one sector of the GPU's memory:
// the line's weight times the length, the way's own direction n, xi of both ends added;
// the weight alone, for the faces, beside it (LcData::rw).  (Where a line has few lanes,
// cs, they read it off the segment, LcData::sx: a table of these would outweigh the
// light)
struct alignas(32) LcRec {
  LcReal wl;
  float n[3], x[3];
};

// a batch: the shells [i0, i1) of own leaf f in part go, places from e0 on, pieces of
// lines [p0, p1).  Inward ones come from the top down, then outward ones from the bottom
// up; the first of these starts a shell below the ray cut, whose exits enter the first
// shell walked. last: of its leaf.  Two leaves of one branch go shell range by shell
// range together, and both ways have the same ranges: w0, w1, the shells of their shared
// values (LcWindow); thin: of shells whose light does not feel those (LcEmpty)
struct LcRange {
  int f, go, i0, i1;
  unsigned e0;
  int p0, p1;
  bool last;
  int w0, w1;
  bool thin;
};

// a piece of a line inside a batch: n crossings from segment s on in way f & 1; f >> 1: 0
// goes on with LcData::st, 1 the way's start, 2 the first cell above the ray cut
// x: twice the middle of s along the line, h its stretch (LcPts)
struct LcPiece {int l, s, n, f, x, h;};

// The stretches of the lines whose lag is held between builds as a straight line, its
// mean and its slope (LcWalk): along each line, as many crossings as fit into the length
// 2^(m/4)/2 in units 1/xu, and into a share of the radius there (LcHold).  The units are
// whole numbers: a place does not depend on where a sum along the line begins (as the
// walk reads one: its first and last segment, four times its middle, the highest of the
// two's cells, v, w of LcPts, its row p among those that hold a lag: the ones that reach
// the highest shells first, so that a light's lag is the first up[ic] rows, ic the ray
// cut it was made with, and those of another cut are the same rows) (u: LcPart's)
struct alignas(32) LcSpan {int s, t, e, c; float v, w; int p; float u;};

// the part, of k equally long ones, of a stretch that a crossing's middle lies in (x:
// LcPts::v's z, u: k over four times the stretch's length)
constexpr int LC_PART = 8;   // (the most)

KOKKOS_FORCEINLINE_FUNCTION int LcPart(const int x, const float u, const int k) {
  const int j = static_cast<int>(Kokkos::fma(static_cast<float>(x), u, 0.5f*k));
  return (j < 0) ? 0 : (j < k) ? j : k - 1;
}

struct LcPts {
  int m = -1;                   // 0: every crossing
  int n = 0;                    // own ones
  int64_t a0 = 0, na = 0;       // this rank's first one of all, how many
  DvceArray1D<int> p0, s;       // line: its first; its first segment
  DvceArray1D<int> x, e;        // twice where it begins; four times its middle
  // 1/sum(n), 1/sum(n z^2) of its crossings (0: only one), n
  // LcLen, z four times the way from its middle to the
  // crossing's in the same units: sum(n z) = 0
  DvceArray1D<float> v, w;
  DvceArray1D<LcSpan> q;
  std::vector<int> up;          // shell: how many reach it or a higher one (n1 + 1)
  int Up(const int ic) const {return up[std::min<size_t>(ic, up.size() - 1)];}
  // ray_lc_past: the parts of a stretch, behind its lag the
  // light before less this one, a mean for each (0: not held)
  int k = 0;
  int64_t Row() const {return 4 + 2*k;}   // a stretch's numbers a lane
};

// the lags of the step's two past states
struct LcTwo {float a, b;};

KOKKOS_FORCEINLINE_FUNCTION LcTwo operator+(const LcTwo x, const LcTwo y) {
  return {x.a + y.a, x.b + y.b};
}

KOKKOS_FORCEINLINE_FUNCTION LcTwo operator*(const LcTwo x, const float f) {
  return {x.a*f, x.b*f};
}

// the held numbers of a stretch: its light's lag, or where that is the larger of the two
// the light itself (LcWalk), told by the last bit of the slope: set for the light
KOKKOS_FORCEINLINE_FUNCTION bool LcIsLight(const float v) {
  return (Kokkos::bit_cast<unsigned>(v) & 1u) != 0u;
}

KOKKOS_FORCEINLINE_FUNCTION float LcMark(const float v, const bool light) {
  unsigned b = Kokkos::bit_cast<unsigned>(v);
  if (light) {return Kokkos::bit_cast<float>(b | 1u);}
  if (b & 1u) {b += (b & 2u) ? 1u : ~0u;}   // (to the nearest: up as often as down)
  return Kokkos::bit_cast<float>(b);
}

// of a length in the lines' units
KOKKOS_FORCEINLINE_FUNCTION int LcLen(const float len, const LcReal xu) {
  return static_cast<int>(len*xu + LcReal(0.5));
}

struct LcLight {LcReal i, d, s;};          // mean light, exit's D, exit's Sx
struct LcExit {LcReal d, s;};

// a batch's light, a row per place (less the batch's first): the n lanes' mean light,
// then their exits (the moments read the one, the faces the other)
struct LcStore {
  DvceArray1D<LcReal> v;
  int n;
  KOKKOS_INLINE_FUNCTION LcReal &I(const size_t r, const int a) const {
    return v(3*r*n + a);
  }
  KOKKOS_INLINE_FUNCTION LcExit &X(const size_t r, const int a) const {
    return *reinterpret_cast<LcExit *>(&v((3*r + 1)*n + 2*a));
  }
  KOKKOS_INLINE_FUNCTION void Put(const size_t r, const int a, const LcLight &o) const {
    I(r,a) = o.i;
    X(r,a) = LcExit{o.d, o.s};
  }
};

struct LcData {
  // shells, lanes, own lines, slots, batches
  int n1 = 0, n3 = 0, nl = 0, nc = 0, nb = 0;
  int nct = 0, nld = 0;       // slots of the first shell; landing slots (layers)
  // rows of bus: these two, then the high faces' (LcShell::hr, ht)
  int nbu = 0;
  LcCells ce;
  std::vector<LcShell> hs;   // (ce.sh on the host)
  int i0 = 0;                 // the mesh's shell that is shell 0 here: the lines' base
  size_t ns = 0, nsg = 0;     // segments: own (and the no before them), of all ranks
  int no = 0;                 // dbg_lc_edge: segments of no line before the own ones
  Real own = 0.0;             // GB of the tables here
  int64_t nru = 0;            // runs the lines are dealt in
  int64_t nu = 0, nq = 0, nv = 0;   // Reals of a tally us[], of q, of rv
  int64_t rp = 0;             // LcReduce sums a rank's part by runs of so many Reals
  // sides of a MeshBlock whose low faces' light crosses ranks
  int nsd = 3;
  // of the faces in rv, the light no cell keeps behind them
  int64_t nfb = 0;
  int ng = 1, nr = 1, me = 0;
  int np = 1;                 // ranks a node (LcNode)
  // rank r's leaves [lo[r], lo[r+1]), its sums [so[r], so[r+1]) of ts.n (whole branches,
  // the widest its leaves have); where the own ones lie in us, bus
  std::vector<int> lo, so, at;
  LcSums ts;
  std::vector<int> lr;        // rank r's lines [lr[r], lr[r+1])
  // all lines' segments, before they are dealt (LcDeal); the own
  // lines' places there
  std::vector<int> lns, lid;
  size_t sa = 0;              // own segments: from this one of all on
  std::vector<int> lf;        // own leaf f's lines [lf[f], lf[f+1])
  LcMap mp;
  std::vector<int64_t> rb;    // rank r's cells held [rb[r], rb[r+1])
  std::vector<DvceArray1D<Real>> us;   // tallies of open sums, us[0] the pass's
  std::vector<DvceArray1D<Real>> ow;   // memory of us, q outside the arena (LcScratch)
  std::vector<DvceArray2D<Real>> bus;
  DvceArray1D<Real> rv;                // from the other ranks, one at a time: parts
                                       // of the own tallies, the mean star's, the faces
  Real w = 0.0;
  int ic = 0;                 // the ray cut: first shell walked (LcCut)
  Real mu = 1.0;              // (a box: its flattest line's |mu|)
  // in shells [it, iz) the light does not feel the shared
  // values (LcEmpty)
  // (the end of the shells that need them)
  int it = INT_MAX, iz = INT_MAX;
  int Nodes() const {return (it < n1 && iz >= n1) ? it + 1 : n1;}
  // (with old light: [.., Below) and [Above, n1), one shell more than need them on either
  // side)
  int Above() const {return (it < n1 && iz < n1 && iz - it > 2) ? iz - 1 : n1;}
  int Below() const {return (Above() < n1) ? it + 1 : Nodes();}
  bool Wall(const int ib) const {return wall && !rg[ib].thin;}   // (batch ib reads them)
  double ev = 0.0;            // the lines' worst volume error of a cell row
  std::vector<LcRange> rg;   // the nb batches, for ray cut rgc and rgq rows of light
  int rgc = -1, rgt = -1, rgz = -1;   // (and thin shells [rgt, rgz))
  int64_t rgq = 0, rgl = 0, rgb = -1;   // (for the store as it was)
  bool rgw = false;          // (all cells' shared values in the store too: nt)
  std::vector<unsigned> pe;   // (2*leaf + go)*(n1 + 1) + shell: its first place
  std::vector<int> hz;        // a shell's first row of hc
  std::vector<double> rf, tf;
  DvceArray1D<LcSeg> sg;
  DvceArray1D<int> s0;               // line: first segment
  DvceArray1D<int> core;
  // line: its deepest shell's first segment, and one past it
  DvceArray1D<int> tu, tv;
  DvceArray1D<LcPiece> pc;
  LcPts pt;
  LcReal xu = 1.0;                  // units of LcPts in a length
  Real hor = 0.25;                   // the points' largest distance over the radius there
  // the lag held at the points, rows (2*point + way) of nh numbers: the lanes from ah on
  // (the mean star's: the last).  la0, la1: of the step's two past states, I^n and x;
  // lac: where this build writes (none: a build that is not kept)
  int nh = 0, ah = 0;
  DvceArray1D<float> la0, la1, lac;
  Real qr = 0.0, wv = 0.0;           // the time formula: qr (I - (1 - wv) I^n - wv x)
  int kp = 0;                        // (ray_lc_past)
  bool one = false;                  // x = I^n + what is held beside its lag (LcPts::k)
  Real rbe = 1.0;                    // backward Euler's q over qr
  DvceArray1D<LcReal> rw;           // by place: its line's lw
  DvceArray1D<LcRec> rc;            // by place, or sx: 2*segment + way (LcStep::rec)
  DvceArray1D<unsigned> sx;
  DvceArray1D<float> fm;            // by place, a sphere's or cube's: the cosine that the
                                    // line's momentum passes an r face with (FaceCosine)
  DvceArray1D<LcReal> lw;           // a line's weight over D.w
  DvceArray1D<LcReal> iv;           // 1/V of a slot's cells
  DvceArray1D<Real> fv;              // what the lines fill of V, before the scaling to it
  LcPlace pl;                       // its crossings' mean place
  // cs: a lane's axes (24, 9), a column's frames in them (LcSlt::o; the cell's, its
  // faces' 2 .. 5: lc::MeshCs::Frame) and the cos, sin between its xi and eta normals
  DvceArray2D<Real> la, fr;
  DvceArray2D<LcReal> ne;
  DvceArray2D<LcReal> tn;           // (4, layer and j) LcAtPlace
  // (9*(face - 2) + 3*a + b, layer and j): cell frame to a face's
  DvceArray2D<LcReal> ro;
  // ((2*leaf + go)*nc + c)*6 + exit face -> its first place
  DvceArray1D<unsigned> off;
  // per leaf and first shell's slot: the core lines there
  // layers: leaf*nld + landing slot -> le, the coarser cells' exits that enter there
  // (their places, and 2*(segment they enter) + way)
  DvceArray1D<unsigned> boff, bent;
  DvceArray1D<unsigned> lof;
  DvceArray2D<unsigned> le;
  DvceArray1D<int> ldi;              // a landing slot's 2*shell + face (0: r-, 1: r+)
  DvceArray1D<int> hc;               // a high face's slot, and nc more along theta
  DvceArray1D<LcReal> bwq;          // (bent's order) face share
  DvceArray2D<LcReal> bf;           // (bent's order) direction in the face's frame
  DvceArray1D<int> bdk;
  DvceArray1D<LcReal> hr;           // shell widths
  DvceArray1D<LcArea> ar;           // (LcSlt::r)
  // an own MeshBlock's first cell (i < 0: below i0), its
  // layer's cells in theta and phi
  // state
  DvceArray2D<int> org;
  DvceArray1D<LcCell> cs;
  DvceArray1D<LcSlope> gd;
  DvceArray1D<LcVec> be;
  DvceArray1D<LcRate> rt;
  // the four as the walk and the tallies read them (LcPack)
  DvceArray1D<LcOne> co;
  DvceArray1D<LcReal> q;            // one batch (LcStore)
  // the walk reads the shared values: from the first source
  // on (LcLoad; the tallies of I = 1 are made without
  // them), but not in RaysNoBath's closures
  bool wall = false;
  bool told = false;                 // (LcNodesCount)
  // with it a cell's LC_NW values; with old light LC_NTD: with each what it is above
  // those of the step's two past states, and the depth factors, made (win) for the shells of a batch and one more each side alone
  // (LcWindow), behind its light in q; nw0: the first cell there is, wi: the shells
  DvceArray1D<float> nw;
  // room for static light's nw, dp; their own (LcNodes)
  DvceArray1D<float> rm, nww, dpw;
  DvceArray1D<float> ri;             // LcRises, where the light's store has no room
  bool win = false;
  int64_t nw0 = 0;
  int nws = LC_NW;                  // (or LC_NTD)
  int wi[2] = {-1, -1};
  bool join = false;                 // (all ranks make them together in this pass)
  // the store: nqb Reals from q on, the light, from nqs (LcReals) on the mean S; or with
  // all cells' values from shell nti on (nt, made once a pass) at its end (LcRanges)
  int64_t nqb = 0, nqs = 0;
  DvceArray1D<float> nt;
  int nti = 0;
  int whole = -1;                    // (what was said of it)
  DvceArray1D<Real> eg;              // a cell's E and dS/dE (until LcNodes; win:
                                     // until the last LcWindow), nge
  int nge = 2;                       // numbers (static light, 4: + ln rho, 4 ln T)
  // one over the six depth factors of a cell (LcHalf), a
  // slot's lanes side by side as nw's
  DvceArray1D<float> dp;
  // with old light instead, for LcWindow: a cell's rho and T
  // now and at the step's two past states
  DvceArray1D<float> gs;
  VetKapLaw kap;                     // what dp asks of the opacity (VetKirch)
  DvceArray1D<LcReal> qs;           // with it, as q: a crossing's mean S less the cell's
  DvceArray1D<LcCell> st;           // (2*line + way, lane): D, Sx where a piece ended
  bool dim = false;                  // (RadiationVet::lc_dim, or loc: LcWalk's DIM)
  bool loc = false;                  // I^0 = the cells' E (rays_td_init = local)
  bool rest = false;                 // the lag that no longer changes (LcLagNew)
  // there: the steady light less its two pasts, the lag
  DvceArray1D<float> sr, se;
  DvceArray1D<float> sl;             // there: the light itself (< 0: none), its sums
  DvceArray1D<LcCell> b0;           // (line, lane): the entering D, Sx at the cut
  std::vector<int> rim;              // (RadiationVet::lc_rim they were made for)
  DvceArray2D<Real> iso;             // (slot, c): the tallies of I = 1
  // (6*b + half range, c): those of I = n_b (LcLevelFlux)
  DvceArray2D<Real> aim;
  // (5, slot) of bus: (5, slot*n3 + lane), the light entering
  // through the inner face, then the landing slots'
  // x1 mirrors (mir: inner, outer): the light out of (eo) and into (ei) the line ends
  // 2*line + (0 start, 1 end); end e takes the mean of the exits ms(e,.) with the weights
  // mw(e,.), md(e,.) lanes on.  Behind the n3 lanes of I what it is above its two pasts,
  // then the lag (0 at an end: x has all of it); of eo then the light itself; en:
  // LcTurn's.  xa, xb, xc: the light that entered at I^n, at x and now (LcEnds). npl:
  // the passes of the build before (per: a periodic x1, Cartesian: the ends as mirrors,
  // each fed by the other's exits; fb: a base with an imposed net flux, met by the lines:
  // what comes down to it goes back up, and the flux, fl = F/c, with it.  mir alone: the
  // cells beyond an end are its own)
  DvceArray2D<Real> biso;
  bool mir[2] = {false, false}, per = false, fb = false;
  Real fl = 0.0;
  bool Turns() const {return mir[0] || mir[1] || fb;}
  int npl = 0;
  DvceArray2D<LcReal> eo, ei, en, mw;
  DvceArray1D<Real> xa, xb, xc;
  DvceArray1D<LcReal> fw;            // (fb: 6 mu F/c of a line that starts at the base)
  // (own line, lane): the beams' light at its start (none: empty)
  DvceArray2D<LcReal> bm;
  DvceArray2D<int> ms, md;
  // the shell-mean star (rays/lc_shell.cpp): the same lines and one lane, kd = 0 (all
  // lanes: -1); its exits and moments kt (as iso) and entering light kb (as biso), of
  // them what the cells have above their shell's ks, the shells' faces kf (r-, r+ of the
  // last; 2 on: lateral): net light, normal stress; the ends' means
  int kd = -1;
  std::shared_ptr<LcData> mn;
  DvceArray2D<Real> kt, kb, ks, kf;
  Real hin[2] = {0.0, 0.0}, end[4] = {0.0, 0.0, 0.0, 0.0};
  // room kept from step to step: the shells' faces (LcShellTell), the slots looked at and
  // what LcEmpty finds there
  DvceArray3D<Real> shf;
  DvceArray1D<int> tso;
  Kokkos::View<Real *[2], DevMemSpace> top;
  // crossings with mean light < 0, with Sx < 0, not of second order in time (LcOldMix),
  // whose light at a past state is < 0 as it is held; where it is below half the steady
  // light (LcWalk's counts, on the device, in many places: millions of threads that add
  // to one number wait for each other)
  static constexpr int NCNT = 16384;
  Kokkos::View<Real *[5], Kokkos::LayoutLeft, DevMemSpace> cnt{"lc_cnt", NCNT};
  Real nneg[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
};

template <int G> LcStep<G> LcLaneStep(const LcData &D);
template <> inline LcStep<LC_SP> LcLaneStep<LC_SP>(const LcData &D) {
  return {D.n3, D.kd};
}

template <> inline LcStep<LC_CART> LcLaneStep<LC_CART>(const LcData &D) {
  return {D.n3/D.ce.l3, D.ce.l3, D.kd};
}

template <> inline LcStep<LC_CS> LcLaneStep<LC_CS>(const LcData &D) {
  return {D.ce.gr.data(), D.kd};
}

[[noreturn]] inline void LcFatal(const std::string &msg) {
  RayFatalAt(__FILE__, "<rad_vet>/ray_lc: ", msg);
}

inline bool SameLight(const RayArr5D &a, const RayArr5D &b) {
  return a.is_allocated() && b.is_allocated() && a.data() == b.data();
}

template <class V>
void Put(V &d, const char *nm, const std::vector<typename V::non_const_value_type> &h) {
  d = V(std::string(nm), std::max<size_t>(h.size(), 1));
  auto m = Kokkos::create_mirror_view(d);
  for (size_t q = 0; q < h.size(); ++q) {m(q) = h[q];}
  Kokkos::deep_copy(d, m);
}

// a table of n on the device and its host side, neither of them filled yet
template <class V>
typename V::HostMirror Room(V &d, const char *nm, const size_t n) {
  d = V(Kokkos::view_alloc(std::string(nm), Kokkos::WithoutInitializing),
        std::max<size_t>(n, 1));
  return Kokkos::create_mirror_view(Kokkos::WithoutInitializing, d);
}

inline int64_t LcAlign(const int64_t n) {return n + (64 - n % 64) % 64;}
void LcCut(LcData &D, const int ic);   // (the lines' parts below shell ic)
void LcRanges(LcData &D);              // (the batches of the present cut and store)
void LcHold(LcData &D, const int m);   // (LcPts for the interval m, both stars')
void LcWalkRate(LcData &D);
void LcPack(LcData &D, const bool dop);   // (cs, gd, be -> co)
// (cs, gd, eg, rt -> it)
void LcEmpty(LcData &D, const bool dop, const Real err, const int verbose);
void LcNodes(LcData &D, const bool dop);  // (cs, eg -> nw, dp)

void LcNodesOf(LcData &D, const bool dop, const int i0, const int i1,
               const bool all = false);   // (td: co, rt, eg)

void LcWindow(LcData &D, const bool dop, const int ib);
void LcNodesCount(const LcData &D);
std::shared_ptr<LcData> LcOneLane(const LcData &D);
void LcShellSet(LcData &D);
void LcShellLanes(LcData &D, const bool dop);
void LcShellStar(LcData &D, const bool dop);
void LcShellTell(LcData &D, const Real top);
void LcPhase(const char *s);

// the last n floats of a store of nq Reals, begun where an LcFour may
inline DvceArray1D<float> LcAtEnd(LcReal *q, const int64_t nq, const int64_t n) {
  float *a = reinterpret_cast<float *>(reinterpret_cast<Real *>(q) + nq) - n;
  a -= (reinterpret_cast<uintptr_t>(a) % 16)/sizeof(float);
  return DvceArray1D<float>(a, n);
}
namespace lc {
struct Line;      // (lc_geo.hpp)
struct MeshBox;   // (lc_box.hpp)
}
void LcMirrors(LcData &D, const std::vector<lc::Line> &ln, const lc::MeshBox &Mb);

// f with all the light, also in a build without the bath's (RaysNoBath)
template <class F> void RadiationVet::LcAllLight(const F &f) {
  const Real e0 = iebath_x1min, e1 = iebath_x1max;
  const bool nb = cln_nbon;
  if (nb) {
    cln_nbon = false;
    iebath_x1min = cln_nbe[0];
    iebath_x1max = cln_nbe[1];
  }
  f();
  cln_nbon = nb;
  iebath_x1min = e0;
  iebath_x1max = e1;
}

}  // namespace radvet
#endif  // RAD_VET_CLOSURE_RAYS_LC_DATA_HPP_
