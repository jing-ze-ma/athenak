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

namespace radvet {
//! the table of one pass as the sweep reads it: entries st(c) .. st(c+1) of the reader
//! with the code c, for every ratio of the two shells' radii that has a table; shell i of
//! block m: the rows at the shell list's code + na(m,i,0..1), times cf(m,i,0..1)
struct ScOvK {
  DvceArray1D<int> st, of;   // of: the entry's donor
  DvceArray2D<Real> w, q;    // (entry, 0..2): area, moments; (donor, 0..2): I, slopes
  DvceArray3D<int> na;
  DvceArray3D<Real> cf;
  KOKKOS_INLINE_FUNCTION
  Real Sum(const int c) const {
    Real x = 0.0;
    const int e1 = st(c+1);
    for (int e = st(c); e < e1; ++e) {
      const int o = of(e);
      x += w(e,0)*q(o,0);
      x += w(e,1)*q(o,1) + w(e,2)*q(o,2);
    }
    return x;
  }
  KOKKOS_INLINE_FUNCTION
  Real Foot(const int c0, const int m, const int i) const {
    Real x = cf(m,i,0)*Sum(c0 + na(m,i,0));
    if (cf(m,i,1) != 0.0) {x += cf(m,i,1)*Sum(c0 + na(m,i,1));}
    return fmax(x, 0.0);   // (a sum of terms >= 0 up to the last bit)
  }
};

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

//! the intensity there in direction d, shell s, as the sweep's rd0 reads it (the band
//! copy holds the wall map already, the raw one does not): the same on every layout
struct ScOvRd {
  ScOvBand bd;
  bool wint;
  decltype(RadiationVet::vgd_map) mp;
  decltype(RadiationVet::vgd_m3) m3;
  decltype(RadiationVet::vgd_w3) w3;
  RadiationVet::ScIView vi;
  KOKKOS_INLINE_FUNCTION
  Real operator()(const int m, const int d, const int kk, const int jj,
                  const int s) const {
    const ScOvAt a = bd(m, kk, jj);
    if (a.wall && wint) {
      Real v = 0.0;
      for (int z = 0; z < 3; ++z) {
        v += w3(m,kk,jj,d,z)*vi(a.b,m3(m,kk,jj,d,z),a.k,a.j,s);
      }
      return v;
    }
    return vi(a.b,a.wall ? mp(m,kk,jj,d) : d,a.k,a.j,s);
  }
};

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

//! the sweep's plain shells (sc_overlap_sweep.cpp)
struct ScOvRays {
  static constexpr int kPl = 8;           // shells per plane launch
  bool made = false;                      // sizes set, every ray's stencil in the band
  // shell i at i % (2 kPl) times the plane's cells: (band cell, 0..1) ln chi, ln S;
  // (cell, 0..5) chi, S, beta, sqrt(1 - beta^2)
  DvceArray2D<Real> p, o;
  int held[2];                            // the halves' shells over kPl, with the level
  DvceArray1D<int> mb;                    // the blocks by level along x1
  std::vector<int> mbl;                   // (level): its first block in mb
  HostArray2D<int> edge;                  // (block, i): the shell has a material edge
};

//! the table of this rank's readers, made once (ScOvTable); index p: the pass, 0 inward
struct ScOverlap {
  bool check = false;                     // the light balance's line (verbose >= 2)
  std::vector<double> lam;                // the tables' ratios, upper over lower radius
  double lmx = 1.0;                       // the shells' largest ratio
  bool lat = false;                       // the ratios: a lattice, not the shells' own
  std::vector<char> use;                  // (level along x1, table): read by a shell
  DvceArray3D<int> na[2];                 // ScOvK's
  DvceArray3D<Real> cf[2];
  DvceArray1D<int> sh;                    // (block): from its codes to its column's
  DvceArray2D<int> mc;                    // (level along x1, column): block | -1
  DvceArray1D<int> st[2], of[2], dl[2];   // row starts; donor per entry; donors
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
  void Ratios(const std::vector<double> &r, const std::vector<int> &lev, const int n1,
              const int is, const int n1t, const double dth, const std::vector<int> &sh,
              const int nc);
  static ScOvRd Rd(const RadiationVet *r, const int nx2, const int nx3) {
    return {{r->vgd_own, r->vgd_hloc, r->vgd_wall, r->vgd_raw, r->vgd_w, nx2, nx3},
            r->vgd_wint, r->vgd_map, r->vgd_m3, r->vgd_w3, r->vgd_i};
  }
  ScOvK Get(const int p) const {return {st[p], of[p], w[p], q, na[p], cf[p]};}
};
}  // namespace radvet
#endif  // RAD_VET_CLOSURE_RAYS_SC_OVERLAP_HPP_
