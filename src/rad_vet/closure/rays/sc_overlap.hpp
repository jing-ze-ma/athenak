#ifndef RAD_VET_CLOSURE_RAYS_SC_OVERLAP_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_OVERLAP_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_overlap.hpp
//! \brief <rad_vet>/ray_foot = overlap: the table of sc_overlap.cpp

#include <string>
#include <vector>

#include "athena.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"

namespace radvet {
//! where a donor's cell or neighbour (kk, jj) of block m is read: at (b, k, j).  ScOvFoot
//! reads and ScOvMark asks for the same cells because both take them from here
struct ScOvAt {
  int b, k, j;
  bool sent;   // in m's band, from another rank
  bool wall;   // through the wedge walls' map of directions
};

struct ScOvBand {
  DvceArray4D<int> own;
  DvceArray1D<int> hl;
  DvceArray3D<int> wl;
  bool raw;
  int wb, nx2, nx3;
  // axisymmetric (nx3 = 1): a phi band column is the own column with the direction
  // rotated by its phi offset (as the corner sweep's rd0)
  template <class MP>
  KOKKOS_INLINE_FUNCTION
  void Axi(const int m, int &kk, int &d, const MP &mp) const {
    if (!raw && nx3 == 1 && kk != wb) {
      d = mp(m,kk,wb,d);
      kk = wb;
    }
  }
  KOKKOS_INLINE_FUNCTION
  ScOvAt operator()(const int m, const int kk, const int jj) const {
    const int ek = (kk < wb) ? -1 : ((kk >= wb + nx3) ? 1 : 0);
    const int ej = (jj < wb) ? -1 : ((jj >= wb + nx2) ? 1 : 0);
    if (ek == 0 && ej == 0) {return {m, kk, jj, false, false};}
    const int oo = 3*(ek + 1) + (ej + 1);
    const int ow = raw ? own(m,kk,jj,0) : hl(8*m + ((oo < 4) ? oo : (oo - 1)));
    if (ow < 0) {return {m, kk, jj, true, raw && wl(m,kk,jj) != 0};}
    return {ow, raw ? own(m,kk,jj,1) : (kk - ek*nx3),
            raw ? own(m,kk,jj,2) : (jj - ej*nx2), false, wl(m,kk,jj) != 0};
  }
};

//! the intensity of direction d at band cell (kk, jj) of block m's shell s as the sweep's
//! rd0 reads it (the band copy holds the wall map already, the raw one does not); a
//! theta ghost beyond a physical theta wall as the corners' rdq: vacuum (flag 3) none,
//! mirror (2) the mirror row (ScMirRow)
struct ScOvRd {
  ScOvBand bd;
  RadiationVet::ScIView vi;
  decltype(RadiationVet::vgd_map) mp;
  decltype(RadiationVet::vgd_m3) m3;
  decltype(RadiationVet::vgd_w3) w3;
  bool wint;
  //! f(at, direction, weight) for every band value that the read takes
  template <class F> KOKKOS_INLINE_FUNCTION
  void Reads(const int m, int d, int kk, const int jj, const F &f) const {
    bd.Axi(m, kk, d, mp);
    const int w = bd.wl(m,kk,jj), wb = bd.wb, nx2 = bd.nx2;
    const bool hi = (jj >= wb + nx2), th = (jj < wb || hi) && w >= 2;
    if (th && w == 3) {return;}
    if (th && w == 2) {
      const int jm = ScMirRow(hi ? (jj - wb - nx2) : (wb - 1 - jj), hi, wb, nx2);
      for (int t = 0; t < (wint ? 3 : 1); ++t) {   // (the ghost's specular map)
        One(m, wint ? m3(m,kk,jj,d,t) : mp(m,kk,jj,d), kk, jm,
            wint ? w3(m,kk,jj,d,t) : 1.0, f);
      }
      return;
    }
    One(m, d, kk, jj, 1.0, f);
  }
  template <class F> KOKKOS_INLINE_FUNCTION
  void One(const int m, const int d, const int kk, const int jj, const Real x,
           const F &f) const {
    const ScOvAt a = bd(m, kk, jj);
    for (int z = 0; z < ((a.wall && wint) ? 3 : 1); ++z) {
      f(a, !a.wall ? d : (wint ? m3(m,kk,jj,d,z) : mp(m,kk,jj,d)),
        (a.wall && wint) ? x*w3(m,kk,jj,d,z) : x);
    }
  }
  KOKKOS_INLINE_FUNCTION
  Real operator()(const int m, const int d, const int kk, const int jj,
                  const int s) const {
    Real v = 0.0;
    Reads(m, d, kk, jj, [&](const ScOvAt &a, const int q, const Real x) {
      v += x*vi(a.b,q,a.k,a.j,s);
    });
    return v;
  }
};

//! cell e (0 the donor, 1..4 its neighbours k -+ 1, j -+ 1) of a donor across a 2:1
//! interface in the x1 ghost cell (k, j): returns the child (0..3) of ghost cell (kk, jj)
//! that it is; z = 4, a coarser donor: the neighbours 2 ghost cells away, returns 4
KOKKOS_INLINE_FUNCTION
int ScOvNb(const int z, const int k, const int j, const int e, int &kk, int &jj) {
  const int dk = (e == 1) ? -1 : (e == 2), dj = (e == 3) ? -1 : (e == 4);
  if (z == 4) {
    kk = k + 2*dk;
    jj = j + 2*dj;
    return 4;
  }
  const int K = 2*k + z/2 + dk, J = 2*j + z % 2 + dj;   // (>= 0)
  kk = K/2;
  jj = J/2;
  return 2*(K % 2) + J % 2;
}

//! the sphere moments: a donor's neighbours f = 1..4 (k -+ 1, j -+ 1) off its branch
//! (bit f - 1 of b clear: not swept yet, or not in the band) taken as the reflection of
//! the other side through the cell (a one-sided slope; not below 0, so the limited slopes
//! keep the cell's values >= 0), as the cell itself if both sides are off
KOKKOS_INLINE_FUNCTION
void ScOvOneSide(Real v[5], const int b) {
  for (int a = 1; a < 5; a += 2) {
    const bool lo = (b >> (a - 1)) & 1, hi = (b >> a) & 1;
    if (lo && hi) {continue;}
    v[a] = lo ? v[a] : (hi ? fmax(2.0*v[0] - v[a+1], 0.0) : v[0]);
    v[a+1] = hi ? v[a+1] : fmax(2.0*v[0] - v[a], 0.0);
  }
}

//! limited slopes along j, k of v: the cell, k -+ 1, j -+ 1 (on: all on its branch); gj:
//! the row's width over its neighbours' centres' distance (stretched theta; else 1/2)
KOKKOS_INLINE_FUNCTION
void ScOvSlope(const Real v[5], const bool on, Real &sj, Real &sk, const Real gj = 0.5) {
  sj = sk = 0.0;
  if (!on) {return;}
  const Real u = v[0];
  sk = 0.5*(v[2] - v[1]);
  sj = gj*(v[4] - v[3]);
  const Real hi = fmax(u, fmax(fmax(v[1], v[2]), fmax(v[3], v[4]))) - u;
  const Real lo = u - fmin(u, fmin(fmin(v[1], v[2]), fmin(v[3], v[4])));
  // (2^-50 below the bound: no round-off below zero)
  const Real h = 0.5*(fabs(sj) + fabs(sk)), b = fmin(hi, lo)*(1.0 - 8.9e-16);
  if (h > b) {
    const Real f = b/h;
    sj *= f;
    sk *= f;
  }
}

//! the table of one pass as the sweep reads it: entries st(c) .. st(c+1) of the reader
//! with the code c, for every ratio of the two shells' radii that has a table; shell i of
//! block m: the rows at the shell list's code + na(m,i,0..1), times cf(m,i,0..1)
struct ScOvK {
  DvceArray1D<int> st, of;   // of: the entry's donor
  DvceArray2D<Real> w, q;    // (entry, 0..2): area, moments (3..6: FootSurf); (donor,
                             // 0..2): I, slopes
  DvceArray3D<int> na;
  DvceArray3D<Real> cf;
  int n0 = 0;                // donors below n0: the shell before's; the rest turned light
  // (CUDA: the table is read once per sweep and is larger than L2, so its loads are
  // streaming, evict-first: they leave the band, donors and planes in L2; same values)
  template <typename T>
  KOKKOS_INLINE_FUNCTION
  static T Ld(const T &v) {
#if defined(__CUDA_ARCH__)
    return __ldcs(&v);
#else
    return v;
#endif
  }
  KOKKOS_INLINE_FUNCTION
  Real Sum(const int c) const {
    Real x = 0.0;
    const int e1 = Ld(st(c+1));
    for (int e = Ld(st(c)); e < e1; ++e) {
      const int o = Ld(of(e));
      x += Ld(w(e,0))*q(o,0);
      x += Ld(w(e,1))*q(o,1) + Ld(w(e,2))*q(o,2);
    }
    return x;
  }
  KOKKOS_INLINE_FUNCTION
  Real Foot(const int c0, const int m, const int i) const {
    Real x = cf(m,i,0)*Sum(c0 + na(m,i,0));
    if (cf(m,i,1) != 0.0) {x += cf(m,i,1)*Sum(c0 + na(m,i,1));}
    return ScPos(x);   // (a sum of terms >= 0 up to the last bit)
  }
  //! ray_strip: the row's strips, f(donor, weight, y, z) per entry: the light weight
  //! times its donor's value at its mean point (y, z) of the donor's index square
  //! [0, 1]^2 (along j, k), clipped into it: an entry at round-off keeps its light
  template <class F> KOKKOS_INLINE_FUNCTION
  void Each(const int c0, const int m, const int i, const F &f) const {
    for (int t = 0; t < 2; ++t) {
      if (cf(m,i,t) == 0.0) {continue;}
      const int c = c0 + na(m,i,t);
      for (int e = st(c); e < st(c+1); ++e) {
        const Real a = w(e,0), h = (a > 0.0) ? 1.0/a : 0.0;
        f(of(e), cf(m,i,t)*a, fmin(fmax(0.5 + w(e,1)*h, 0.0), 1.0),
          fmin(fmax(0.5 + w(e,2)*h, 0.0), 1.0));
      }
    }
  }
  //! has row r of a table turned light?
  KOKKOS_INLINE_FUNCTION
  bool Turns(const int r) const {
    bool t = false;
    for (int e = st(r); e < st(r+1) && !t; ++e) {t = (of(e) >= n0);}
    return t;
  }
  // the row's turned light share
  KOKKOS_INLINE_FUNCTION
  Real TurnedW(const int c0, const int m, const int i) const {
    Real x = 0.0;
    for (int t = 0; t < 2; ++t) {
      if (t == 1 && cf(m,i,1) == 0.0) {break;}
      const int c = c0 + na(m,i,t);
      for (int e = st(c); e < st(c+1); ++e) {
        if (of(e) >= n0) {x += cf(m,i,t)*w(e,0);}
      }
    }
    return x;
  }
  // a mixed row (direct and turned donors: the grazing readers, mu ~ sqrt(h)): any mean
  // over the reader's perp area puts it at the perp centroid, h^2/mu ~ h^1.5 off its node
  // (order <= 1.5).  Each entry instead with its reader-surface moments (w(e,3) share,
  // w(e,4..5) mean index offsets by its donor facets' exact maps, w(e,6) mean sphere
  // chord in units of the lower radius rl): its donor's value carried over its own chord
  // less the node's ds, in the reader cell's chi and S; the row by its surface.  Others:
  // Foot
  KOKKOS_INLINE_FUNCTION
  Real FootSurf(const int c0, const int m, const int i, const Real chs, const Real ss,
                const Real rl, const Real dsn) const {
    const Real wt = TurnedW(c0, m, i);
    if (!(wt > 1.0e-9 && wt < 1.0 - 1.0e-9)) {return Foot(c0, m, i);}
    Real x = 0.0, sw = 0.0;
    for (int t = 0; t < 2; ++t) {
      if (t == 1 && cf(m,i,1) == 0.0) {break;}
      const int c = c0 + na(m,i,t);
      for (int e = st(c); e < st(c+1); ++e) {
        const int o = of(e);
        const Real a = w(e,3), v = q(o,0) + w(e,4)*q(o,1) + w(e,5)*q(o,2);
        const Real f = 1.0 - exp(-fmax(chs*(rl*w(e,6) - dsn), -1.0));
        x += cf(m,i,t)*a*fmax(v + f*(ss - v), 0.0);
        sw += cf(m,i,t)*a;
      }
    }
    return ScPos((sw > 0.0) ? x/sw : 0.0);
  }
};

//! one call of ScOvFoot | ScCsOvFoot for shell i from slot iu: its donors c0 .. c1 - 1,
//! the slot of the turned ones, the index (into the radii) of the donors' and of the
//! readers' sphere, the shell ig whose light the check adds it to; id: the donors' shell.
//! ray_strip (face): the turned light in a call of its own (turn), from the slot it is in
struct ScOvStep {
  bool face, turn;
  int c0, c1, it, qu, qr, ig;
  ScOvStep(const bool face_, const bool inw, const bool turn_, const int i, const int iu,
           const int id, const int n0, const int nt)
      : face(face_), turn(turn_), c0(turn ? n0 : 0), c1((face && !turn) ? n0 : nt),
        it(face ? iu : i), qu(!face ? id : (inw ? (i + 1) : i)),
        qr(!face ? i : (inw ? i : (i + 1))), ig(face ? i : iu) {}
  // an entry of the other call (t: turned)
  KOKKOS_INLINE_FUNCTION
  bool Other(const bool t) const {return face && t != turn;}
};

//! the checks' maximum: a NaN stays
inline double ScOvMax(const double a, const double b) {
  return (a != a || b <= a) ? a : b;
}

//! are a table's donors read in full?  (The readers' cover can't show a lost donor:
//! turned light fills its place.)  Add takes the donors in any portions, End prints and
//! stops.  cell: the area of the largest cell of the donors' shell
struct ScOvFull {
  double cell;
  int64_t nd = 0, full = 0, far = 0, lost = 0;
  double worst = 0.0, worstc = 0.0;   // (of the donor's own area | of cell)
  explicit ScOvFull(const double c) : cell(c) {}
  void Add(std::vector<double> &got, std::vector<double> &area,
           const std::vector<char> &in, std::vector<char> &ok);
  int64_t End(const std::string &what) const;
};

//! ray_strip: is direction x (any length) in a block or at most a margin beside it?  In
//! angles: theta, phi | a panel's xi, eta (cs)
struct ScOvNear {
  bool cs = false;
  Real a[3], b[3], c[3];        // the panel's frame
  Real lo[2], hi[2];            // the block's angles (with the margin, but phi)
  Real mt = 0.0, mp = 0.0;      // the margin in theta, phi
  KOKKOS_INLINE_FUNCTION
  bool operator()(const Real *x) const {
    if (cs) {
      const Real z = x[0]*c[0] + x[1]*c[1] + x[2]*c[2];
      if (!(z > 0.0)) {return false;}
      const Real xi = atan((x[0]*a[0] + x[1]*a[1] + x[2]*a[2])/z);
      const Real et = atan((x[0]*b[0] + x[1]*b[1] + x[2]*b[2])/z);
      return xi > lo[0] && xi < hi[0] && et > lo[1] && et < hi[1];
    }
    const Real s = sqrt(x[0]*x[0] + x[1]*x[1]), t = atan2(s, x[2]);
    if (!(t > lo[0] && t < hi[0])) {return false;}
    const Real st = fmax(sin(t), 1.0e-30);   // (near a pole: every phi)
    Real f = atan2(x[1], x[0]) - 0.5*(lo[1] + hi[1]);
    f -= 2.0*M_PI*Kokkos::round(f/(2.0*M_PI));
    return fabs(f) < 0.5*(hi[1] - lo[1]) + fmax(mp, mt/st);
  }
};

//! ray_strip: does the light along v to the cell at u (unit vectors), through a shell of
//! radius ratio lam, pass b?  On the pass that the cell reads in, on both next to mu = 0;
//! h: a cell's width (the path is looked at every h/2)
KOKKOS_INLINE_FUNCTION
bool ScOvPasses(const ScOvNear &b, const Real *u, const Real *v, const Real lam,
                const Real h) {
  const Real mu = u[0]*v[0] + u[1]*v[1] + u[2]*v[2];
  for (int up = 0; up < 2; ++up) {
    if (up ? (mu < -h) : (mu > h)) {continue;}
    // the far face's radius and the way back to the near face, or (turned light) to the
    // upper one (the cell's width across the ray: h mu)
    const Real r = up ? lam : 1.0, p2 = lam*lam*(1.0 - mu*mu);
    const Real s = !up ? (mu + sqrt(mu*mu + lam*lam - 1.0)) :
                   fmax((p2 < 1.0 - 2.0*h*fabs(mu)) ? (lam*mu - sqrt(1.0 - p2)) :
                                                      2.0*lam*mu, 0.0);
    const int n = 1 + static_cast<int>(2.0*s/h);
    for (int q = 0; q <= n; ++q) {
      const Real t = s*q/n, x[3] = {r*u[0] - t*v[0], r*u[1] - t*v[1], r*u[2] - t*v[2]};
      if (b(x)) {return true;}
    }
  }
  return false;
}

//! the sweep's plain shells (sc_overlap_sweep.cpp)
struct ScOvRays {
  static constexpr int kPl = 8;           // shells per plane launch
  bool made = false;                      // sizes set, every ray's stencil in the band
  // shell i at i % (2 kPl) times the plane's cells: (band cell, 0..1) ln chi, ln S
  // (2..4: beta, a moving gas, ScLab; 5: its ScBetaS);
  // (cell, 0..5) chi, S, beta, sqrt(1 - beta^2)
  DvceArray2D<Real> p, o;
  int held[2];                            // the halves' shells over kPl, with the level
  DvceArray1D<int> mb;                    // the blocks by level along x1
  std::vector<int> mbl;                   // (level): its first block in mb
  HostArray2D<int> edge;                  // (block, i): the shell has a material edge
};

extern Real g_vgd_tab_alpha;   // the angle of the set in vgd_dir (rays/sc_tables.cpp)

//! the table of this rank's readers, made once per set (ScOvTable); index p: the pass,
//! 0 inward
struct ScOverlap {
  bool check = false;                     // the light balance's line (verbose >= 2)
  double alpha = -9.0;                    // the set's angle (g_vgd_tab_alpha)
  std::vector<double> lam;                // the tables' ratios, upper over lower radius
  double lmx = 1.0;                       // the shells' largest ratio
  bool lat = false;                       // the ratios: a lattice, not the shells' own
  double hsf = 1.0;                       // the lattice's step times this
  // ray_strip: the tables between the two FACES of a shell, r the mesh's x1 faces (one
  // more than shells).  Pass p's readers of shell i: its far face (0 the lower, 1 the
  // upper one); donors: its near face, turned light its upper face's inward light.  A 2:1
  // interface is one radius: its table has the ratio 1 and is a step of its own between
  // the two shells (rows at T.sh + (nt + q) nc), no shell's na
  // During pass p the sweep's slot s holds the light on shell s's far face, so shell i
  // reads the slot i + 1 (inward) or i - 1 (outward).  Its turned light is read with the
  // inward rows, from the same slot i + 1 (ScOvFoot's turn): tc lists the outward rows
  // that have some, by level lv and the lower one a of the shell's two tables (as, -1:
  // none, by the mesh's shell), in tc from to[lv nk + a], increasing codes (less na)
  bool face = false;
  std::vector<int> as, to;
  DvceArray1D<int> tc;
  std::string Turned(const std::vector<int> &lf, const int n1, const int nc,
                     const int per, const int n);
  // the cells beside a block that the light reaches through it: readers too, so that the
  // block walks every strip that crosses one of its cells.  Their rows come after the own
  // ones: the one of cell rim(l,d,t) = k c2 + j of column l's band (-1: no more), t <
  // nrim, has the code (rb(m,1) + t) n + d on block m, l = rb(m,0)
  int nrim = 0;
  DvceArray3D<int> rim;
  DvceArray2D<int> rb;
  void Rims(const DvceArray2D<int> &cl, const DvceArray3D<Real> &uv,
            const std::vector<ScOvNear> &at, const DvceArray2D<Real> &dir, const int n,
            const double lmax, const double h, const int c2);
  void RimRows(const std::vector<int> &col, const std::vector<int> &sh, const int nkj,
               const int n);
  // the strips' paths' scale (cell's volume over its strips' area x length): by ratio of
  // radii zn[shell of the mesh] x blocks; zd: made, per ratio and level along x1
  std::vector<int> zn;
  std::vector<bool> zd;
  DvceArray4D<Real> zs;             // (ratio x block, direction, k, j)
  DvceArray4D<Real> zi;             // the inward pass's share of area x length
  double wface = 0.0;                     // how far a shell's two tables miss its ratio
  bool sw = false;                        // the mixed rows' surface moments (FootSurf)
  int sq = 0;                             // their true-sphere quadrature (ScOvBuild::sq)
  std::vector<char> use;                  // (level along x1, table): read by a shell
  DvceArray3D<int> na[2];                 // ScOvK's
  DvceArray3D<Real> cf[2];
  DvceArray1D<int> sh;                    // (block): from its codes to its column's
  DvceArray2D<int> mc;                    // (level along x1, column): block | -1 (cs: a
                                          // column per block)
  DvceArray1D<int> st[2], of[2];   // row starts; donor per entry
  DvceArray1D<int64_t> dl[2];      // donors (codes below nx n)
  // (donor): d, k, j, column from bits 0, 10, 24, 38; 60 its neighbours have its branch
  // (slopes), 61 what the slopes' pass reads is active; none across an interface
  Kokkos::View<int64_t *, DevMemSpace> dp[2];
  DvceArray2D<int> ad[2];                 // cubed sphere: (donor, 0..4) itself, the cells
                                          // beside it (m, k, j in the band); 5: direction
  DvceArray2D<char> br;                   // cubed sphere: (cell, d) branch, + 2: slopes
  int nsw = 0;                            // its rays on another branch than n.r_hat's
  int nd[2][2] = {{0, 0}, {0, 0}};        // donors of the shell before | turned light
  DvceArray2D<Real> w[2], q;              // ScOvK's
  DvceArray1D<Real> ar, cv;               // check: facet area per code; donors in full
  std::vector<double> H;                  // check: sums (class, shell, what, d)
  double mn = 0.0;                        // check: the lowest foot before the guard
  ScOvRays ry;
  // (pass, level along x1) the level's donors (ScOvFoot), and how many
  // (-1: not made yet)
  // (2: ray_strip's turned ones, 1 then the direct ones alone)
  std::vector<DvceArray1D<int>> dlv[3];
  std::vector<int> dln[3];
  // a layered mesh's 2:1 interfaces (sc_overlap_layer.cpp): tables nt ..; their donors:
  // the last nl of the shell before's
  int nt = 0, nl[2] = {0, 0};             // tables at the shells' ratios; donors
  std::vector<int> fl;                    // (interface): the level below it
  DvceArray1D<int> lz[2];                 // (donor): 2 ScOvNb's z + (has slopes)
  DvceArray2D<Real> v5;                   // (donor, 0..4): it and its neighbours
  DvceArray1D<Real> gj;                   // stretched theta: ScOvSlope's gj by global
                                          // row + gj0 (empty: uniform)
  int gj0 = 0;
  void Layers(const std::vector<double> &r, const std::vector<int> &lev, const int n1,
              const int is, const std::vector<int> &sh, const int nc);
  double Lattice(const std::vector<double> &r, const int n1, const double dth,
                 const std::vector<int> &lf, const int lo = 0);
  void Ratios(const std::vector<double> &r, const std::vector<int> &lev, const int n1,
              const int is, const int n1t, const double dth, const std::vector<int> &lf,
              const std::vector<int> &sh, const int nc, const int lo = 0);
  ScOvK Get(const int p) const {return {st[p], of[p], w[p], q, na[p], cf[p], nd[p][0]};}
};
}  // namespace radvet
#endif  // RAD_VET_CLOSURE_RAYS_SC_OVERLAP_HPP_
