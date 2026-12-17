//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_overlap.cpp
//! \brief <rad_vet>/ray_foot = overlap: the spherical-polar ray foot as the exact overlap
//! of two shells' cells in the plane perpendicular to the ray, with limited slopes, from
//! a few tables for all shells, at any increasing radii (ScOverlap::Ratios).  verbose
//! >= 2 prints the light balance per (shell, direction) over the whole wedge.  The first
//! outward shell keeps the corners.
//!
//! A shell's cells are the facets of the polyhedron circumscribed to its sphere; along n
//! their projections tile the silhouette, so I_c A_c = sum_u int_{c ^ u} I_u dA keeps
//! each donor's light.  The outward readers beyond the donor shell's silhouette are
//! filled by their own shell's inward cells (turned light, entry flag t = 1).  Slopes are
//! in units of the donor's index square, scaled so that the facet lies inside it.

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"
#include "rad_vet/closure/rays/sc_halo.hpp"
#include "rad_vet/closure/rays/sc_ov_build.hpp"
#include "rad_vet/closure/rays/sc_overlap.hpp"

namespace radvet {

//! global lateral cell K N2 + J of a band cell, beyond the mesh over the poles and in phi
//! (a wedge's cells beyond its walls: not used)
KOKKOS_INLINE_FUNCTION
static int ScOvCell(int K, int J, const int N2, const int N3) {
  if (J < 0 || J >= N2) {
    J = (J < 0) ? (-1 - J) : (2*N2 - 1 - J);
    K += N3/2;
  }
  return ((K + 2*N3) % N3)*N2 + J;
}

//! a donor's global cell on its own grid from the one of its place in the readers' band;
//! z: ScOvNb's for a donor across a 2:1 interface, else -1
KOKKOS_INLINE_FUNCTION
static void ScOvPlace(const int z, int &K, int &J) {
  if (z < 0) {return;}
  K = (z == 4) ? (K/2) : (2*K + z/2);
  J = (z == 4) ? (J/2) : (2*J + z % 2);
}

//----------------------------------------------------------------------------------------
//! \fn double ScOverlap::Lattice
//! \brief the tables' ratios lam from the radii r of all the mesh's shells, n1 per level;
//! dth: the finest cells' width, lf: the levels' widths in it (layers).  Returns the
//! lattice's step in 1/lam, 0 without one: a shell reads tables up to a step (times its
//! lf) beyond its own ratio.  lo: the first shell that can be swept (ScHeadCut)

double ScOverlap::Lattice(const std::vector<double> &r, const int n1, const double dth,
                          const std::vector<int> &lf, const int lo) {
  // the tables' ratios s of two shells' radii, for any radii: the mesh's own ones if
  // it has few (logarithmic shells: one), else 1 - s = 0, h, 2h, .. with h = .15 lateral
  // cells, .25 if no step is below .45 cells (offline: the error with slopes <= 1.05x the
  // one of a table per pair; .25 at steps of .05 cells: 1.09x).  A pair of shells between
  // two ratios takes the straight line in s^2 (areas at fixed upper radius): the readers'
  // and the donors' sums, the turned light's too, are linear in s^2, so both stay exact,
  // and the weights >= 0
  const int ie = static_cast<int>(r.size()) - 1;
  auto rt = [&](const int i) {return r[i+1]/r[i];};
  auto same = [](const double u, const double v) {return fabs(u/v - 1.0) <= 1.0e-13;};
  std::vector<double> own;
  lmx = 1.0;
  double smn = 1.0e300;   // (the smallest step in the level's own cells)
  for (int i = lo, i1; i < ie; i = i1) {
    for (i1 = i; i1 < ie && same(rt(i1), rt(i)); ++i1) {}
    const double l = pow(r[i1]/r[i], 1.0/(i1 - i));   // (a run of equal ratios)
    if (!(l > 1.0)) {ScFatal("ray_foot: the shells' radii don't increase");}
    lmx = fmax(lmx, l);
    for (int q = i; q < i1; ++q) {
      if (!face && lf[q/n1] != lf[(q + 1)/n1]) {continue;}
      smn = fmin(smn, (1.0 - 1.0/l)/(dth*lf[q/n1]));
    }
    bool old = false;
    for (const double v : own) {old = old || same(v, l);}
    if (!old) {own.push_back(l);}
  }
  // (a coarser layer takes every lf-th ratio: its own cells' h)
  const double hs = ((smn >= 0.45) ? 0.25 : 0.15)*dth*hsf;
  const int fm = *std::max_element(lf.begin(), lf.end());
  const int nl = 1 + fm*(1 + static_cast<int>((1.0 - 1.0/lmx)/(fm*hs)));
  if (nl*hs - hs >= 1.0) {ScFatal("ray_foot: the innermost shells are too far apart");}
  lat = (static_cast<int>(own.size()) > nl);
  for (int a = 0; lat && a < nl; ++a) {lam.push_back(1.0/(1.0 - a*hs));}
  if (!lat) {lam = own;}
  return lat ? hs : 0.0;
}

//----------------------------------------------------------------------------------------
//! \fn void ScOverlap::Ratios
//! \brief Lattice's ratios and every shell pair's tables and factors; lev: the blocks'
//! levels along x1; is, n1t: a block's first shell, its size with ghosts; sh: the blocks'
//! shifts from their codes to their rows', nc: codes per table; lo: the first shell that
//! can be swept (ScHeadCut), no ratio below it

void ScOverlap::Ratios(const std::vector<double> &r, const std::vector<int> &lev,
                       const int n1, const int is, const int n1t, const double dth,
                       const std::vector<int> &lf, const std::vector<int> &sh,
                       const int nc, const int lo) {
  const double hs = Lattice(r, n1, dth, lf, lo);
  const int nmb = static_cast<int>(lev.size()), ie = static_cast<int>(r.size()) - 1;
  const int nk = static_cast<int>(lam.size()), nl = nk;
  use.assign((r.size()/n1)*nk, 0);
  as.assign(ie + 1, -1);
  for (int p = 0; p < 2; ++p) {
    Kokkos::realloc(na[p], nmb, n1t, 2);
    Kokkos::realloc(cf[p], nmb, n1t, 2);
    auto nh = Kokkos::create_mirror_view(na[p]);
    auto fh = Kokkos::create_mirror_view(cf[p]);
    for (int g = 0; g <= ie; ++g) {   // (all levels: the same choice on every rank)
      const int lv = g/n1, i = is + g % n1, u = (p && !face) ? (g - 1) : g;
      if (u < lo || u >= ie) {continue;}   // (a pass's first shell)
      // (an interface: Layers)
      if (!face && lf[u/n1] != lf[(u + 1)/n1]) {continue;}
      const double l = r[u+1]/r[u], s = 1.0/l;
      const int f = lf[lv];
      int a = lat ? f*std::min(static_cast<int>((1.0 - s)/(f*hs)), (nl - 1)/f - 1) : 0;
      while (!lat && a < nk && !(fabs(lam[a]/l - 1.0) <= 1.0e-13)) {++a;}
      if (a == nk) {ScFatal("ray_foot: a pair of shells without a table");}
      const double sa = 1.0/lam[a], sb = lat ? 1.0/lam[a+f] : 0.0;
      const double b = lat ? (sa*sa - s*s)/(sa*sa - sb*sb) : 0.0;
      use[lv*nk + a] = use[lv*nk + (lat ? (a + f) : a)] = 1;
      as[g] = a;
      // (every donor is read in full in each table: the shell's light is kept in every
      // direction as far as its two tables' weights give its own s^2)
      wface = fmax(wface, fabs(((1.0 - b)*sa*sa + b*sb*sb)/(s*s) - 1.0));
      for (int m = 0; m < nmb; ++m) {
        if (lev[m] != lv) {continue;}
        nh(m,i,0) = sh[m] + a*nc;
        nh(m,i,1) = sh[m] + (lat ? (a + f) : a)*nc;
        // (an inward reader's area is s^2 times the one at the upper radius)
        fh(m,i,0) = lat ? (1.0 - b)*(p ? 1.0 : sa*sa/(s*s)) : 1.0;
        fh(m,i,1) = lat ? b*(p ? 1.0 : sb*sb/(s*s)) : 0.0;
      }
    }
    Kokkos::deep_copy(na[p], nh);
    Kokkos::deep_copy(cf[p], fh);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void ScOverlap::Rims
//! \brief ray_strip: the readers beside the columns of blocks (rim), per direction (dir)
//! those that the light reaches through the column's cells at.  cl: a band cell's number
//! on the grid, -1 if it is no reader (an own cell, none of the mesh's shell, a second
//! image of one); uv: its direction; lmax: the shells' largest ratio; h: a cell's width

void ScOverlap::Rims(const DvceArray2D<int> &cl, const DvceArray3D<Real> &uv,
                     const std::vector<ScOvNear> &at, const DvceArray2D<Real> &dir,
                     const int n, const double lmax, const double h, const int c2) {
  const int nl = static_cast<int>(at.size()), nb = cl.extent_int(1), c3 = nb/c2;
  nrim = 0;
  for (int go = 0; go < 2; ++go) {   // (count, then write)
    auto rim_ = rim;
    for (int x = 0; x < nl*n; ++x) {
      const int l = x/n, d = x % n;
      const ScOvNear b = at[l];
      int cnt = 0, edge = 0;
      Kokkos::parallel_scan("vet_foot_rim", Kokkos::RangePolicy<>(DevExeSpace(), 0, nb),
      KOKKOS_LAMBDA(const int c, int &s, const bool fin) {
        if (cl(l,c) < 0) {return;}
        const Real u[3] = {uv(l,c,0), uv(l,c,1), uv(l,c,2)};
        const Real v[3] = {dir(d,0), dir(d,1), dir(d,2)};
        if (!ScOvPasses(b, u, v, lmax, h)) {return;}
        if (fin && go) {rim_(l,d,s) = c;}
        s += 1;
      }, cnt);
      nrim = std::max(nrim, cnt);
      if (go) {continue;}
      // (a reader at the band's edge: there may be more beyond it)
      Kokkos::parallel_reduce("vet_foot_edge", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                                                                     nb),
      KOKKOS_LAMBDA(const int c, int &s) {
        const int k = c/c2, j = c % c2;
        if (cl(l,c) < 0 || (k > 1 && k < c3 - 2 && j > 1 && j < c2 - 2)) {return;}
        const Real u[3] = {uv(l,c,0), uv(l,c,1), uv(l,c,2)};
        const Real v[3] = {dir(d,0), dir(d,1), dir(d,2)};
        s += ScOvPasses(b, u, v, lmax, h);
      }, edge);
      if (edge > 0) {
        ScFatal("ray_strip: light through a block's cells ends beyond its band: a larger "
                "vet_gd_band_width");
      }
    }
    if (!go) {
      rim = DvceArray3D<int>("vet_foot_rim", nl, n, std::max(nrim, 1));
      Kokkos::deep_copy(rim, -1);
    }
  }
}

//! the rims' rows as the blocks (m: column col, shift sh) ask for them
void ScOverlap::RimRows(const std::vector<int> &col, const std::vector<int> &sh,
                        const int nkj, const int n) {
  const int nmb = static_cast<int>(col.size()), nl = rim.extent_int(0);
  RV_REALLOC(rb, nmb, 2);
  auto h = Kokkos::create_mirror_view(rb);
  for (int m = 0; m < nmb; ++m) {
    h(m,0) = col[m];
    h(m,1) = nl*nkj + col[m]*nrim - sh[m]/n;
  }
  Kokkos::deep_copy(rb, h);
}

//----------------------------------------------------------------------------------------
//! \fn std::string ScOverlap::Turned
//! \brief ray_strip: the outward rows with turned light (tc, to), from the tables of pass
//! 1; lf: the levels' widths; n1: shells per level; nc: codes per table, per of them per
//! block (or column of blocks, mc).  Returns the line that says how many (row, shell)
//! there are

std::string ScOverlap::Turned(const std::vector<int> &lf, const int n1, const int nc,
                              const int per, const int n) {
  const int nlv = static_cast<int>(lf.size()), nk = static_cast<int>(lam.size());
  to.assign(nlv*nk + 1, 0);
  const ScOvK ov_ = Get(1);
  auto on = mc;
  const int own = mc.extent_int(1)*per, pr = std::max(nrim*n, 1);   // (the rims' after)
  for (int go = 0; go < 2; ++go) {   // (count, then write)
    auto tc_ = tc;
    for (int x = 0; x < nlv*nk; ++x) {
      const int lv = x/nk, a = x % nk, b = lat ? (a + lf[lv]) : a, o = to[x];
      bool u = false;
      for (int g = lv*n1; g < (lv + 1)*n1; ++g) {u = u || as[g] == a;}
      int cnt = 0;
      Kokkos::parallel_scan("vet_foot_turned", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                                                                     u ? nc : 0),
      KOKKOS_LAMBDA(const int c, int &s, const bool fin) {
        const int l = (c < own) ? (c/per) : ((c - own)/pr);
        if (on(lv,l) < 0 || !(ov_.Turns(c + a*nc) || ov_.Turns(c + b*nc))) {return;}
        if (fin && go) {tc_(o + s) = c;}
        s += 1;
      }, cnt);
      if (!go) {to[x+1] = to[x] + cnt;}
    }
    if (!go) {Kokkos::realloc(tc, to[nlv*nk]);}
  }
  double s[2] = {0.0, 0.0};   // (over the shells; the most on a rank)
  for (int g = 0; g < nlv*n1; ++g) {
    const int x = (g/n1)*nk + as[g];
    if (as[g] >= 0) {s[0] += to[x+1] - to[x];}
  }
  s[1] = s[0];
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, &s[0], 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, &s[1], 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
#endif
  return "<rad_vet> ray_strip: outward rows with turned light, over all shells: " +
         std::to_string(static_cast<int64_t>(s[0])) + " (at most " +
         std::to_string(static_cast<int64_t>(s[1])) + " on a rank, " +
         std::to_string(s[1]*8.0/1048576.0) + " MiB at 8 B), distinct lists " +
         std::to_string(to[nlv*nk]) + " codes on this rank\n";
}

//----------------------------------------------------------------------------------------
//! \fn void ScOvFull::Add
//! \brief some donors, the same ones on every rank.  got: per donor the area that this
//! rank's readers take, then, if given, the two moments of its slopes, which must cancel;
//! area: the donor's own, 0 on a rank that doesn't know it and where there is no donor;
//! in: the donors whose readers are all in got (empty: every one).  In full: to
//! 1e-12 of the donor's own area or 1e-14 of cell (a grazing donor, area at round-off of
//! the cell: no light to lose), the moments to 1e-13 of cell; ok is cleared for the
//! others

void ScOvFull::Add(std::vector<double> &got, std::vector<double> &area,
                   const std::vector<char> &in, std::vector<char> &ok) {
  const size_t n = area.size();
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, got.data(), static_cast<int>(got.size()), MPI_DOUBLE,
                MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, area.data(), static_cast<int>(n), MPI_DOUBLE, MPI_MAX,
                MPI_COMM_WORLD);
#endif
  for (size_t g = 0; g < n; ++g) {
    const double e = fabs(got[g] - area[g]);
    double s = 0.0;
    for (size_t q = n + g; q < got.size(); q += n) {s = ScOvMax(s, fabs(got[q]));}
    const bool don = !(area[g] <= 0.0);   // (NaN: a donor, not in full)
    const bool all = (don && (e < 1.0e-12*area[g] || e <= 1.0e-14*cell) &&
                      s <= 1.0e-13*cell);
    nd += don;
    full += all;
    ok[g] = ok[g] && all;
    if (!don || !(in.empty() || in[g])) {continue;}
    ++far;
    lost += !all;
    worst = fmax(worst, e/area[g]);
    worstc = fmax(worstc, fmax(e, s)/cell);
  }
}

//----------------------------------------------------------------------------------------
//! \fn int64_t ScOvFull::End
//! \brief the sums' line; a donor not in full though all its readers are counted stops
//! the run, and so does a check without donors.  Returns the number of donors checked

int64_t ScOvFull::End(const std::string &what) const {
  if (global_variable::my_rank == 0) {
    std::cout << "<rad_vet> ray_foot " << what << ": donors read in full " << full
              << " of " << nd << "; checked " << far << ", of them not in full "
              << lost << ", worst " << worst
              << " of its area, " << worstc << " of a cell" << std::endl;
  }
  if (lost > 0) {ScFatal("ray_foot: " + what + " loses light of donors on the mesh");}
  if (far == 0) {ScFatal("ray_foot: " + what + ": no donor could be checked");}
  return far;
}

//----------------------------------------------------------------------------------------
//! the lateral mesh by global index, on a wedge with w cells more on every side: sines
//! and cosines of the corners (scaled to the facets') and of the centres.  fc: the theta
//! faces of rows 0 .. c2 (stretched theta; empty: uniform from x2, dt), dt then the
//! widest row: every corner on the face's direction, all on the one ellipsoid of the
//! uniform grid's (a convex polyhedron, each facet outside the sphere).  s > 1: the
//! corners on the lattice s times finer (ff its faces, dtf its widest row), a cell s x s
//! of its facets: the shell of the finest layer's polyhedron, so that the shells of
//! every layer nest (ray_foot_layers = finest)

struct ScOvSph {
  int c2, c3, kc;        // cells along theta, phi; corners along phi (a sphere closes)
  int s, f2, fk;         // facets per cell side; corner rows - 1, corner columns
  Real cell;
  DvceArray2D<Real> t, p;   // (corner row | column, 0..3): two corner factors, what
                            // doubles leave out
  DvceArray2D<Real> tu;     // (corner row, 0..1): its sine and cosine, unscaled (the
                            // corners on the sphere: ScOvShell::pu)
  DvceArray2D<Real> tc, pc; // (row | column, 0..2): the centre's; 2: 1, or 0 for no cell
                            // of the sphere's
  Real far;                 // (s > 1: the cosine of two cell diagonals)
  DvceArray1D<int> own, np; // (s > 1: a facet's cell, -1 none; a cell's facets)
  ScOvSph(const double x2, const double x3, const double dt, const double dp,
          const int n2, const int n3, const int w, const bool pol,
          const std::vector<double> &fc = {}, const int s_ = 1,
          const std::vector<double> &ff = {}, const double dtf = 0.0)
      : c2(n2 + 2*w), c3(n3 + 2*w), kc(c3 + (pol ? 0 : 1)), s(s_), f2(s_*c2),
        fk(s_*c3 + (pol ? 0 : 1)), cell(dt*dp), t("vet_foot_th", s_*c2 + 1, 4),
        tu("vet_foot_tu", s_*c2 + 1, 2),
        p("vet_foot_ph", s_*c3 + 1, 4), tc("vet_foot_tc", c2 + 1, 3),
        pc("vet_foot_pc", c3 + 1, 3), far(1.0 - 2.0*(dt*dt + dp*dp)) {
    if (s > 1) {
      own = DvceArray1D<int>("vet_foot_own", c3*c2*s*s);
      np = DvceArray1D<int>("vet_foot_np", c3*c2);
    }
    using Ldb = long double;
    const Ldb pi = std::acos(-1.0L), ht = 0.5L*((s > 1) ? dtf : dt), hp = 0.5L*dp/s;
    auto put = [](const DvceArray2D<Real>::HostMirror &h, const int i, const Ldb a,
                  const Ldb b) {
      h(i,0) = a;
      h(i,1) = b;
      h(i,2) = a - static_cast<Ldb>(h(i,0));
      h(i,3) = b - static_cast<Ldb>(h(i,1));
    };
    auto th = Kokkos::create_mirror_view(t);
    auto tuh = Kokkos::create_mirror_view(tu);
    auto ph = Kokkos::create_mirror_view(p);
    auto tch = Kokkos::create_mirror_view(tc);
    auto pch = Kokkos::create_mirror_view(pc);
    const bool st = !fc.empty();
    const std::vector<double> &fq = (s > 1) ? ff : fc;
    for (int j = 0; j <= f2; ++j) {
      const Ldb y = st ? fq[j] : (x2 + (j - s*w)*(static_cast<Ldb>(dt)/s));
      const Ldb sn = std::sin(y);   // (at a pole: one point)
      put(th, j, ((std::fabs(sn) < 1.0e-15L) ? 0.0L : sn)/(std::cos(ht)*std::cos(hp)),
          std::cos(y)/std::cos(ht));
      tuh(j,0) = (std::fabs(sn) < 1.0e-15L) ? 0.0L : sn;
      tuh(j,1) = std::cos(y);
    }
    for (int j = 0; j <= c2; ++j) {
      const Ldb y = st ? fc[j] : (x2 + (j - w)*static_cast<Ldb>(dt));
      const Ldb y1 = st ? fc[std::min(j + 1, c2)] : (y + dt), yc = st ? (0.5L*(y + y1))
                                                                      : (y + 0.5L*dt);
      tch(j,0) = std::sin(yc);
      tch(j,1) = std::cos(yc);
      tch(j,2) = y > -1.0e-12L && y1 < pi + 1.0e-12L;
    }
    for (int k = 0; k <= s*c3; ++k) {
      const Ldb y = x3 + (k - s*w)*(static_cast<Ldb>(dp)/s);
      put(ph, k, std::cos(y), std::sin(y));
    }
    for (int k = 0; k <= c3; ++k) {
      const Ldb y = x3 + (k - w)*static_cast<Ldb>(dp);
      pch(k,0) = std::cos(y + 0.5L*dp);
      pch(k,1) = std::sin(y + 0.5L*dp);
      pch(k,2) = std::fabs((k + 0.5L - 0.5L*c3)*dp) < pi;   // (once around at most)
    }
    Kokkos::deep_copy(t, th);
    Kokkos::deep_copy(tu, tuh);
    Kokkos::deep_copy(p, ph);
    Kokkos::deep_copy(tc, tch);
    Kokkos::deep_copy(pc, pch);
  }
  void Along(const Real *n, ScOvShell &g) const;
  void Share(const ScOvShell &g) const;
  // facet u (s*s per cell): its corners i, around it; its area seen, < 0 facing in
  KOKKOS_INLINE_FUNCTION
  Real Facet(const ScOvShell &q, const int u, int *i) const {
    const int c = u/(s*s), kk = (c/c2)*s + (u % (s*s))/s, jj = (c % c2)*s + u % s;
    i[0] = kk*(f2 + 1) + jj;
    i[3] = ((kk + 1) % fk)*(f2 + 1) + jj;
    i[1] = i[0] + 1;
    i[2] = i[3] + 1;
    ScDd x[4], y[4];
    for (int e = 0; e < 4; ++e) {
      x[e] = ScDd(q.P(i[e],0), q.P(i[e],2));
      y[e] = ScDd(q.P(i[e],1), q.P(i[e],3));
    }
    return ((x[2] - x[0])*(y[3] - y[1]) - (x[3] - x[1])*(y[2] - y[0])).h;
  }
  KOKKOS_INLINE_FUNCTION
  Real Mu(const int k, const int j, const Real x, const Real y, const Real z) const {
    return tc(j,0)*(x*pc(k,0) + y*pc(k,1)) + z*tc(j,1);
  }
};

//----------------------------------------------------------------------------------------
//! \fn void ScOvSph::Along
//! \brief the facets seen along n, in g; cell k c2 + j, its s x s facets its pieces

void ScOvSph::Along(const Real *n, ScOvShell &g) const {
  const ScOvSph h = *this;
  g.nc = c3*c2;
  g.cell = cell;
  const Kokkos::Array<Real, 6> a = ScOvAxes(n);
  const Kokkos::Array<Real, 3> v = {n[0], n[1], n[2]};
  ScOvFit(g.P, fk*(f2 + 1), 4);
  ScOvFit(g.ps, g.nc + 1);
  ScOvFit(g.pc, g.nc*s*s, 4);
  ScOvFit(g.br, g.nc);
  ScOvFit(g.fr, g.nc, 4);
  ScOvFit(g.qd, g.nc, 4);
  ScOvFit(g.pu, fk*(f2 + 1), 3);
  const ScOvShell q = g;
  par_for("vet_foot_corner", DevExeSpace(), 0, fk - 1, 0, f2,
  KOKKOS_LAMBDA(const int k, const int j) {
    const ScDd sn(h.t(j,0), h.t(j,2));
    const ScDd X[3] = {sn*ScDd(h.p(k,0), h.p(k,2)), sn*ScDd(h.p(k,1), h.p(k,3)),
                       ScDd(h.t(j,1), h.t(j,3))};
    const int i = k*(h.f2 + 1) + j;
    ScOvAcross(q, i, a, X);
    // (the sphere moments: the corner on the sphere)
    const Real U[3] = {h.tu(j,0)*h.p(k,0), h.tu(j,0)*h.p(k,1), h.tu(j,1)};
    q.pu(i,0) = a[0]*U[0] + a[1]*U[1] + a[2]*U[2];
    q.pu(i,1) = a[3]*U[0] + a[4]*U[1] + a[5]*U[2];
    q.pu(i,2) = v[0]*U[0] + v[1]*U[1] + v[2]*U[2];
  });
  par_for("vet_foot_facet", DevExeSpace(), 0, c3 - 1, 0, c2 - 1,
  KOKKOS_LAMBDA(const int k, const int j) {
    const int c = k*h.c2 + j, s = h.s;
    auto at = [&](const int kk, const int jj, ScDd &x, ScDd &y) {   // (a corner)
      const int i = (kk % h.fk)*(h.f2 + 1) + jj;
      x = ScDd(q.P(i,0), q.P(i,2));
      y = ScDd(q.P(i,1), q.P(i,3));
    };
    const Real mu = h.Mu(k, j, v[0], v[1], v[2]);
    q.ps(c) = c*s*s;
    if (c == q.nc - 1) {q.ps(q.nc) = q.nc*s*s;}
    q.br(c) = (h.tc(j,2)*h.pc(k,2) == 0.0) ? -1 : (ScInward(mu) ? 0 : 1);
    for (int u = c*s*s; u < (c + 1)*s*s; ++u) {
      int i[4];
      const Real A = h.Facet(q, u, i);
      for (int e = 0; e < 4; ++e) {q.pc(u,e) = i[(A < 0.0) ? (3 - e) : e];}
    }
    ScDd x[4], y[4];
    // (the cell's own corners)
    at(k*s, j*s, x[0], y[0]);
    at(k*s, (j + 1)*s, x[1], y[1]);
    at((k + 1)*s, (j + 1)*s, x[2], y[2]);
    at((k + 1)*s, j*s, x[3], y[3]);
    // (the sphere moments: the grid corners by label 2 (I + 1/2) + (J + 1/2), I along
    // theta, J along phi, as fr below)
    for (int l = 0; l < 4; ++l) {
      q.qd(c,l) = (((k + l % 2)*s) % h.fk)*(h.f2 + 1) + (j + l/2)*s;
    }
    q.fr(c,0) = 0.5*((x[1] - x[0]) + (x[2] - x[3])).h;   // (along theta, phi)
    q.fr(c,1) = 0.5*((y[1] - y[0]) + (y[2] - y[3])).h;
    q.fr(c,2) = 0.5*((x[3] - x[0]) + (x[2] - x[1])).h;
    q.fr(c,3) = 0.5*((y[3] - y[0]) + (y[2] - y[1])).h;
  });
  if (s > 1) {Share(g);}
  g.Finish();
}

//----------------------------------------------------------------------------------------
//! \fn void ScOvSph::Share
//! \brief s > 1: the silhouette runs between a cell's facets.  Those that face the other
//! way go to the nearest cell of their kind (as the cubed sphere's triangles), so the
//! facets of either kind still tile the shell's outline and each cell's light goes on
//! whole; by facet: the same order on every layout

void ScOvSph::Share(const ScOvShell &g) const {
  const ScOvSph h = *this;
  const ScOvShell q = g;
  const int ss = s*s, nf = g.nc*ss;
  Kokkos::deep_copy(np, 0);
  par_for("vet_foot_own", DevExeSpace(), 0, nf - 1, KOKKOS_LAMBDA(const int u) {
    const int c = u/ss, k = c/h.c2, j = c % h.c2;
    int i[4];
    const Real A = h.Facet(q, u, i);
    const int w = (A < 0.0) ? 0 : 1;
    int o = c;
    if (q.br(c) >= 0 && q.br(c) != w && fabs(A) > 1.0e-14*q.cell) {
      const int kk = k*h.s + (u % ss)/h.s, jj = j*h.s + u % h.s, k1 = (kk + 1) % h.fk;
      const Real t0 = h.t(jj,0) + h.t(jj+1,0), x = t0*(h.p(kk,0) + h.p(k1,0));
      const Real y = t0*(h.p(kk,1) + h.p(k1,1)), z = 2.0*(h.t(jj,1) + h.t(jj+1,1));
      const Real r = sqrt(x*x + y*y + z*z);
      Real best = h.far;
      o = -1;
      // (next to it; at a pole all around it.  Ties, to round-off: along phi first)
      for (int a = 0; a < 2 && o < 0; ++a) {
        const int R = a ? (h.c3/2) : 1;
        for (int e = 0; e < 3; ++e) {
          const int l = j + ((e == 2) ? -1 : e);
          for (int b = k - R; l >= 0 && l < h.c2 && b <= k + R; ++b) {
            const int v = (h.kc == h.c3) ? ((b + h.c3) % h.c3) : b;
            if (v < 0 || v >= h.c3 || q.br(v*h.c2 + l) != w) {continue;}
            const Real m = h.Mu(v, l, x, y, z)/r;
            if (m > best + 1.0e-13) {
              best = m;
              o = v*h.c2 + l;
            }
          }
        }
      }
    }
    h.own(u) = o;
    if (o >= 0) {Kokkos::atomic_inc(&h.np(o));}
  });
  const int nc = g.nc;
  Kokkos::parallel_scan("vet_foot_cells", Kokkos::RangePolicy<>(DevExeSpace(), 0, nc + 1),
  KOKKOS_LAMBDA(const int c, int &v, const bool fin) {
    if (fin) {q.ps(c) = v;}
    v += (c < nc) ? h.np(c) : 0;
  });
  Kokkos::deep_copy(np, 0);
  par_for("vet_foot_give", DevExeSpace(), 0, nf - 1, KOKKOS_LAMBDA(const int u) {
    const int o = h.own(u);
    if (o >= 0) {q.pc(q.ps(o) + Kokkos::atomic_fetch_add(&h.np(o), 1),0) = u;}
  });
  par_for("vet_foot_order", DevExeSpace(), 0, nc - 1, KOKKOS_LAMBDA(const int c) {
    for (int a = q.ps(c) + 1; a < q.ps(c+1); ++a) {
      const int u = q.pc(a,0);
      int b = a;
      for (; b > q.ps(c) && q.pc(b-1,0) > u; --b) {q.pc(b,0) = q.pc(b-1,0);}
      q.pc(b,0) = u;
    }
    for (int a = q.ps(c); a < q.ps(c+1); ++a) {
      int i[4];
      const Real A = h.Facet(q, q.pc(a,0), i);
      for (int e = 0; e < 4; ++e) {q.pc(a,e) = i[(A < 0.0) ? (3 - e) : e];}
    }
  });
}

//! stretched theta: face q of the grid of lateral factor f (ScThetaFace), beyond the
//! mesh's edges their periodic or mirror images (the rows a theta-periodic | walled
//! wedge's band holds; over a pole the mirror rows)
static double ScOvFace(const Mesh *pm, const int f, const int q) {
  const int nr = pm->mesh_indcs.nx2/f;
  if (q >= 0 && q <= nr) {return ScThetaFace(pm, f*q);}
  if (pm->mesh_bcs[BoundaryFace::inner_x2] == BoundaryFlag::periodic) {
    const double p = ScOvFace(pm, f, nr) - ScOvFace(pm, f, 0);
    return (q < 0) ? (ScOvFace(pm, f, q + nr) - p) : (ScOvFace(pm, f, q - nr) + p);
  }
  return (q < 0) ? (2.0*ScOvFace(pm, f, 0) - ScOvFace(pm, f, -q))
                 : (2.0*ScOvFace(pm, f, nr) - ScOvFace(pm, f, 2*nr - q));
}

//! the lateral grid of factor f (n2 x n3 cells) with w cells more on every side, its
//! cells of facets of factor fm (the finest layer's, ray_foot_layers = finest; else f)
static ScOvSph ScOvGrid(const Mesh *pm, const ScLG &G, const int f, const int n2,
                        const int n3, const int w, const bool pol, const int fm) {
  const int s = f/fm;
  if (!pm->use_grid_stretch_theta) {
    return ScOvSph(G.x2a, G.x3a, G.dx2*f, G.dx3*f, n2, n3, w, pol, {}, s, {},
                   G.dx2*fm);
  }
  std::vector<double> fc(n2 + 2*w + 1), ff(s*(n2 + 2*w) + 1);
  double dt = 0.0, dtf = 0.0;
  for (int j = 0; j <= n2 + 2*w; ++j) {
    fc[j] = ScOvFace(pm, f, j - w);
    if (j > 0) {dt = std::max(dt, fc[j] - fc[j-1]);}
  }
  for (int j = 0; s > 1 && j <= s*(n2 + 2*w); ++j) {
    ff[j] = ScOvFace(pm, fm, j - s*w);
    if (j > 0) {dtf = std::max(dtf, ff[j] - ff[j-1]);}
  }
  return ScOvSph(G.x2a, G.x3a, dt, G.dx3*f, n2, n3, w, pol, fc, s, ff, dtf);
}

//! \fn void ScOvBeyond
//! \brief for the check alone: what pass p's readers up to x2, x3 cells beyond a wedge of
//! N2 x N3 cells (f finest cells wide) would take from its donors, as if the mesh went
//! on: into gx (the shell before, cells fu wide) and gt (turned), the areas and two
//! moments nx, nt apart; a rank's share of the n directions dh

template <class V>
void ScOvBeyond(const Mesh *pm, const ScLG &G, const double dtx, const V &dh, const int n,
                const int wb, const int N2, const int N3, const int f, const int fu,
                const int p, const int x2, const int x3, const double lam, double *gx,
                const int64_t nx, double *gt, const int64_t nt, const int fm) {
  const int w = (wb + std::max(x2, x3) + 1)/2*2, wu = w*f/fu;   // (bands of equal width)
  const int M2 = N2*f/fu, M3 = N3*f/fu, C2 = N2 + 2*w, U2 = M2 + 2*wu;
  const ScOvSph H = ScOvGrid(pm, G, f, N2, N3, w, false, (fm > 0) ? fm : f);
  const ScOvSph U = ScOvGrid(pm, G, fu, M2, M3, wu, false, (fm > 0) ? fm : fu);
  const int nc = C2*(N3 + 2*w), na = std::max(nc, U2*(M3 + 2*wu)), mu = M3*M2;
  DvceArray1D<int> rd("vet_foot_rd", nc), mp("vet_foot_mp", na);
  par_for("vet_foot_ring", DevExeSpace(), 0, na - 1, KOKKOS_LAMBDA(const int c) {
    mp(c) = c;   // (a row that is cut off here makes a donor come out wrong)
    if (c >= nc) {return;}
    const int k = c/C2 - w, j = c % C2 - w;
    const bool on = (k >= 0 && k < N3 && j >= 0 && j < N2);
    rd(c) = (on || k < -x3 || k >= N3 + x3 || j < -x2 || j >= N2 + x2) ? -1 : c;
  });
  ScOvShell gs, us;
  ScOvBuild b(1, nc, 1, na);
  // (donors over a pole or past the band's end are missing.  The outline of the shell
  // before: facets with their centre at the edge, so corners and chords this far inside)
  b.rim = 1.0 - 0.5*fu*fu*(dtx*dtx + G.dx3*G.dx3);
  b.Tables({0}, {lam});
  const Real l2 = p ? lam*lam : 1.0/(lam*lam);
  for (int d = global_variable::my_rank; d < n; d += global_variable::nranks) {
    const Real v[3] = {dh(d,0), dh(d,1), dh(d,2)};
    H.Along(v, gs);
    if (fu != f) {U.Along(v, us);}
    const ScOvShell g = gs;
    b.Clear();
    b.Add(g, (fu != f) ? us : g, rd, p, 0, 0, mp, mp);
    // (added up on the host in the readers' order: the same sums on every run)
    const auto st_ = Kokkos::create_mirror_view_and_copy(HostMemSpace(), b.st0);
    const auto ps_ = Kokkos::create_mirror_view_and_copy(HostMemSpace(), b.pos);
    const auto of_ = Kokkos::create_mirror_view_and_copy(HostMemSpace(), b.of0);
    const auto w_ = Kokkos::create_mirror_view_and_copy(HostMemSpace(), b.w0);
    const auto S_ = Kokkos::create_mirror_view_and_copy(HostMemSpace(), g.S);
    const int64_t hn = mu + N3*N2;
    std::vector<double> h(3*hn, 0.0);   // (the shell before's, turned)
    for (int c = 0; c < nc; ++c) {
      for (int e = ps_(c); e < ps_(c) + st_(c); ++e) {
        const bool t = (of_(e) >= na);
        const int q = of_(e) % na, c2 = t ? C2 : U2, k = q/c2 - (t ? w : wu);
        const int j = q % c2 - (t ? w : wu), m2 = t ? N2 : M2;
        if (k < 0 || k >= (t ? N3 : M3) || j < 0 || j >= m2) {continue;}
        for (int z = 0; z < 3; ++z) {
          h[z*hn + (t ? mu : 0) + k*m2 + j] += w_(e,z)*S_(c,0)*(t ? 1.0 : l2);
        }
      }
    }
    for (int z = 0; z < 3; ++z) {
      for (int64_t c = 0; c < mu; ++c) {gx[z*nx + c*n + d] += h[z*hn + c];}
      for (int64_t c = 0; c < N3*N2; ++c) {gt[z*nt + c*n + d] += h[z*hn + mu + c];}
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::ScOvKept
//! \brief is the table of the set in vgd_dir (its angle) at hand: current or kept? The
//! ring sweeps up to three sets per build (the build's own, the live b, b + 1), so the
//! last three angles' tables are kept; false: vgd_ov is free for a new one

bool RadiationVet::ScOvKept() {
  if (vgd_ov != nullptr && vgd_ov->alpha == g_vgd_tab_alpha) {return true;}
  if (vgd_ov != nullptr) {vgd_ovc.push_back(vgd_ov);}
  vgd_ov = nullptr;
  for (auto t = vgd_ovc.begin(); t != vgd_ovc.end(); ++t) {
    if ((*t)->alpha == g_vgd_tab_alpha) {
      vgd_ov = *t;
      vgd_ovc.erase(t);
      return true;
    }
  }
  if (vgd_ovc.size() >= 3) {   // (the oldest goes: two kept + the new one)
    delete vgd_ovc.front();
    vgd_ovc.erase(vgd_ovc.begin());
  }
  return false;
}

//----------------------------------------------------------------------------------------
//! \fn std::vector<double> RadiationVet::ScOvRadii
//! \brief the radii that the overlap tables join, over all levels along x1, the same on
//! every rank: the shells' centres, or (ray_strip) their faces, one more

std::vector<double> RadiationVet::ScOvRadii() const {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int n1 = indcs.nx1;
  auto xh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), cln_strip ?
                                                pmy_pack->pcoord->xx1f :
                                                pmy_pack->pcoord->x1v);
  std::vector<double> r(vgd_nb1*n1 + (cln_strip ? 1 : 0), 0.0);
  for (int m = 0; m < pmy_pack->nmb_thispack; ++m) {
    for (int i = 0; i < n1; ++i) {r[vgd_x1lv[m]*n1 + i] = xh(m,indcs.is+i);}
    if (cln_strip && vgd_x1lv[m] == vgd_nb1 - 1) {r.back() = xh(m,indcs.ie+1);}
  }
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, r.data(), static_cast<int>(r.size()), MPI_DOUBLE, MPI_MAX,
                MPI_COMM_WORLD);
#endif
  return r;
}

//----------------------------------------------------------------------------------------
//! \fn int RadiationVet::ScStripBand
//! \brief ray_strip: the band's depth in cells (dmin: the narrowest; dth: their width as
//! Lattice takes it).  Light turned in the thickest shell joins two cells of its upper
//! face 2 acos(r/r') apart; a reader that far beside the block and a margin (Rims), its
//! donor's half cell and the slopes' neighbour must be in the band.  an: that angle

int RadiationVet::ScStripBand(const double dth, const double dmin, double *an) const {
  std::vector<int> lf(vgd_nb1);
  for (int lv = 0; lv < vgd_nb1; ++lv) {lf[lv] = pmy_pack->pmesh->LayF(lv);}
  ScOverlap T;
  T.face = true;
  T.Lattice(ScOvRadii(), pmy_pack->pmesh->mb_indcs.nx1, dth, lf,
            cln_rcut_lo);
  const double l = *std::max_element(T.lam.begin(), T.lam.end());
  const double a = 2.0*std::acos(1.0/l);
  if (an != nullptr) {*an = a;}
  return static_cast<int>(std::ceil(a/dmin)) + 4 + vgd_xr;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScOvTable
//! \brief the table of this rank's readers, once per set (before the exact halo lists):
//! a rotating set's new angle makes its own (the last angles' tables kept, ScOvKept)

void RadiationVet::ScOvTable() {
  if (ScOvKept()) {return;}
  vgd_ov = new ScOverlap;
  ScOverlap &T = *vgd_ov;
  T.alpha = g_vgd_tab_alpha;
  const bool say = (global_variable::my_rank == 0) && (vgd_ov_n++ == 0);
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, n = vgd_n, wb = vgd_w;
  const int nmb = pmy_pack->nmb_thispack, nkj = nx2*nx3, nj = nx2;
  const int c2 = nx2 + 2*wb, c3 = nx3 + 2*wb;
  Kokkos::Timer tbuild;
  T.check = (cln_verbose > 1);
  // (no surface moments on sp: the cubed sphere's mixed rows only, ScCsOvTable)
  T.sw = false;
  T.hsf = 1.0;
  T.sq = 0;
  const int N2 = pmy_pack->pmesh->mesh_indcs.nx2, N3 = pmy_pack->pmesh->mesh_indcs.nx3;
  const bool pol = vgd_gband;
  if ((vgd_pol && !pol) || !vgd_lg.on ||
      (vgd_hmpi && pmy_pack->pmesh->three_d &&
       (vgd_hcomp <= 0 || !(vgd_raw || vgd_hx_on)))) {
    ScFatal("ray_foot = overlap: 3-D wedges or the whole sphere or 2-D axisymmetric, "
            "layout_invariant, exact halo lists (3-D)");
  }
  const int is = indcs.is, n1 = indcs.nx1;
  const ScLG &G = vgd_lg;
  T.face = cln_strip;
  std::vector<double> r = ScOvRadii();
  // (the blocks above each other along x1 share their rows: one set per column of blocks,
  // made for its first block m1; sh: from a block's codes to its column's)
  std::vector<int> lev(nmb), col(nmb), sh(nmb), m1;
  for (int m = 0; m < nmb; ++m) {
    lev[m] = vgd_x1lv[m];
    auto same = [&](const int b) {
      return G.oh(b,0) == G.oh(m,0) && G.oh(b,1) == G.oh(m,1) && G.oh(b,2) == G.oh(m,2) &&
             G.oh(b,3) == G.oh(m,3);
    };
    col[m] = std::find_if(m1.begin(), m1.end(), same) - m1.begin();
    if (col[m] == static_cast<int>(m1.size())) {m1.push_back(m);}
    sh[m] = (col[m] - m)*nkj*n;
  }
  const int ncl = static_cast<int>(m1.size());
  // (the whole sphere: the column of blocks at a lateral place of grid f on this rank)
  auto ck = [&](const int f, const int K, const int J) {
    return (int64_t{f}*N3 + K/nx3)*N2 + J/nx2;
  };
  std::map<int64_t, int> cown;
  for (int l = 0; pol && l < ncl; ++l) {
    cown[ck(G.oh(m1[l],2), G.oh(m1[l],1), G.oh(m1[l],0))] = l;
  }
  Mesh *pm = pmy_pack->pmesh;
  std::vector<int> lf(vgd_nb1);
  for (int lv = 0; lv < vgd_nb1; ++lv) {lf[lv] = pm->LayF(lv);}
  // the rows' narrowest, widest width and the mesh's theta edges (stretched: the faces)
  double dtn = G.dx2, dtx = G.dx2, te[2] = {G.x2a, G.x2a + N2*G.dx2};
  if (pm->use_grid_stretch_theta) {
    dtn = 1.0e300;
    dtx = 0.0;
    for (int j = 0; j < N2; ++j) {
      const double d = ScThetaFace(pm, j + 1) - ScThetaFace(pm, j);
      dtn = std::min(dtn, d);
      dtx = std::max(dtx, d);
    }
    te[0] = ScThetaFace(pm, 0);
    te[1] = ScThetaFace(pm, N2);
    // the slopes' row factors (ScOvSlope) over the band's rows and their neighbours
    T.gj0 = wb + 1;
    RV_REALLOC(T.gj, N2 + 2*T.gj0);
    auto gh = Kokkos::create_mirror_view(T.gj);
    auto cn = [&](const int J) {
      return 0.5*(ScOvFace(pm, 1, J) + ScOvFace(pm, 1, J + 1));
    };
    for (int J = 1 - T.gj0; J < N2 + T.gj0 - 1; ++J) {
      gh(J + T.gj0) = (ScOvFace(pm, 1, J + 1) - ScOvFace(pm, 1, J))/
                      (cn(J + 1) - cn(J - 1));
    }
    Kokkos::deep_copy(T.gj, gh);
  }
  // one grid H per lateral factor gf, with bands of equal width
  std::vector<int> gf = lf;
  std::sort(gf.begin(), gf.end());
  gf.erase(std::unique(gf.begin(), gf.end()), gf.end());
  auto gi = [&](const int f) {return std::find(gf.begin(), gf.end(), f) - gf.begin();};
  std::vector<ScOvSph> H;
  std::vector<int> wf;
  for (const int f : gf) {
    wf.push_back(pol ? 0 : wb*gf.back()/f);
    H.push_back(ScOvGrid(pm, G, f, N2/f, N3/f, wf.back(), pol,
                         gf.front()));
  }
  // ray_strip: the readers beside each column (Rims), their cells on its grid H
  DvceArray2D<int> rcl("vet_foot_rcl", ncl, T.face ? c3*c2 : 0);
  if (T.face) {
    DvceArray3D<Real> ruv("vet_foot_ruv", ncl, c3*c2, 3);
    auto rh = Kokkos::create_mirror_view(rcl);
    auto uh = Kokkos::create_mirror_view(ruv);
    std::vector<ScOvNear> at(ncl);
    double hm = 0.0;
    for (int l = 0; l < ncl; ++l) {
      const int m = m1[l], f = G.oh(m,2), i = gi(f), w = wf[i], C2 = H[i].c2;
      const int M2 = N2/f, M3 = N3/f, J0 = G.oh(m,0), K0 = G.oh(m,1);
      auto th = Kokkos::create_mirror_view_and_copy(HostMemSpace(), H[i].tc);
      auto ph = Kokkos::create_mirror_view_and_copy(HostMemSpace(), H[i].pc);
      std::vector<char> got(H[i].c3*C2, 0);   // (the whole sphere: each cell once, the
      for (int q = 0; q <= wb; ++q) {         // image next to the block)
        for (int c = 0; c < c3*c2; ++c) {
          int k = c/c2 - wb, j = c % c2 - wb;
          const int a = std::max(std::max(-k, k - nx3 + 1), std::max(-j, j - nx2 + 1));
          if (std::max(a, 0) != q) {continue;}
          int K = K0 + k, J = J0 + j;
          if (pol && (J < 0 || J >= M2)) {
            J = (J < 0) ? (-1 - J) : (2*M2 - 1 - J);
            K += M3/2;
          }
          if (pol) {K = (K % M3 + M3) % M3;}
          const int g = (K + w)*C2 + J + w;
          rh(l,c) = -1;
          if (J + w < 0 || J + w >= C2 || th(J + w,2)*ph(K + w,2) == 0.0 || got[g]) {
            continue;
          }
          got[g] = 1;
          if (q == 0) {continue;}
          rh(l,c) = g;
          uh(l,c,0) = th(J + w,0)*ph(K + w,0);
          uh(l,c,1) = th(J + w,0)*ph(K + w,1);
          uh(l,c,2) = th(J + w,1);
        }
      }
      const bool st = pm->use_grid_stretch_theta;
      at[l].mt = 1.5*f*dtx;
      at[l].mp = 1.5*f*G.dx3;
      at[l].lo[0] = (st ? ScOvFace(pm, f, J0) : (G.x2a + J0*f*G.dx2)) - at[l].mt;
      at[l].hi[0] = (st ? ScOvFace(pm, f, J0 + nx2) : (G.x2a + (J0 + nx2)*f*G.dx2)) +
                    at[l].mt;
      at[l].lo[1] = G.x3a + K0*f*G.dx3;
      at[l].hi[1] = at[l].lo[1] + nx3*f*G.dx3;
      hm = std::max(hm, f*std::min(dtn, static_cast<double>(G.dx3)));
    }
    Kokkos::deep_copy(rcl, rh);
    Kokkos::deep_copy(ruv, uh);
    double lmax = 1.0;
    for (size_t q = cln_rcut_lo + 1; q < r.size(); ++q) {
      if (r[q-1] > 0.0) {lmax = std::max(lmax, r[q]/r[q-1]);}
    }
    T.Rims(rcl, ruv, at, vgd_dir, n, lmax, hm, c2);
    T.RimRows(col, sh, nkj, n);
  }
  const int nc1 = ncl*(nkj + T.nrim)*n;
  T.Ratios(r, lev, n1, is, pmy_pack->pcoord->x1v.extent_int(1), dtn, lf, sh, nc1,
           cln_rcut_lo);
  const int nt = T.nt = static_cast<int>(T.lam.size());
  for (int lv = 0; lv < vgd_nb1 - 1; ++lv) {
    if (lf[lv] != lf[lv+1]) {T.fl.push_back(lv);}
  }
  T.Layers(r, lev, n1, is, sh, nc1);
  const int nk = static_cast<int>(T.lam.size()), nq = nk - nt;
  std::vector<char> use(ncl*nk, 0);   // (column, table)
  RV_REALLOC(T.sh, nmb);
  RV_REALLOC(T.mc, vgd_nb1, ncl);
  auto hh = Kokkos::create_mirror_view(T.sh);
  auto mch = Kokkos::create_mirror_view(T.mc);
  Kokkos::deep_copy(mch, -1);
  for (int m = 0; m < nmb; ++m) {
    hh(m) = sh[m];
    mch(lev[m],col[m]) = m;
    for (int a = 0; a < nk; ++a) {use[col[m]*nk + a] |= T.use[lev[m]*nk + a];}
  }
  Kokkos::deep_copy(T.sh, hh);
  Kokkos::deep_copy(T.mc, mch);
  auto dh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_dir);
  RV_REALLOC(T.ar, nc1);
  const ScLG lg_ = vgd_lg;
  auto ar_ = T.ar;
  auto mr_ = vgd_mrt.c;
  // a cell of the shell as a donor of column l's readers: its place (column, k, j) in the
  // band, on the whole sphere at its owner's if that is on this rank at every level
  std::vector<DvceArray1D<int>> mp;
  for (int l = 0; l < ncl; ++l) {
    const int i = gi(G.oh(m1[l],2)), w = wf[i], C2 = H[i].c2, C3 = H[i].c3;
    const int kf = G.oh(m1[l],1) - wb + w, jf = G.oh(m1[l],0) - wb + w;
    const int M2 = N2/gf[i], M3 = N3/gf[i];
    mp.emplace_back("vet_foot_mp", C3*C2);
    auto ph = Kokkos::create_mirror_view(mp[l]);
    for (int c = 0; c < C3*C2; ++c) {
      const int K = c/C2, J = c % C2;
      const auto ow = cown.find(ck(gf[i], K, J));
      int le = (ow == cown.end()) ? -1 : ow->second, k = K - kf, j = J - jf;
      for (int lv = 0; le >= 0 && lv < vgd_nb1; ++lv) {
        if (mch(lv,l) >= 0 && mch(lv,le) < 0) {le = -1;}
      }
      auto in = [&]() {return k >= 1 && k <= c3 - 2 && j >= 1 && j <= c2 - 2;};
      if (le >= 0) {
        k = wb + K % nx3;
        j = wb + J % nx2;
      } else {
        le = l;
        if (pol) {k = (k + M3 - 1) % M3 + 1;}   // (1 .. M3: room for a neighbour)
        if (pol && !in()) {   // (over a pole)
          k = (k + M3/2 - 1) % M3 + 1;
          j = ((2*J < M2) ? (-1 - J) : (2*M2 - 1 - J)) - jf;
        }
      }
      ph(c) = in() ? ((le*c3 + k)*c2 + j) : -1;
    }
    Kokkos::deep_copy(mp[l], ph);
  }
  // a donor across an interface, cells half or (cu) twice as wide: its ghost cell in the
  // band sb, for half as wide sb + ScOvNb's z; the bands follow the columns' own
  // (cu: its first finer ghost cell, the 2x2 and the neighbours' in the band)
  const int nb = ncl*c3*c2;
  int nsb = ncl;
  std::vector<int> sb(2*ncl);
  std::vector<DvceArray1D<int>> mi(2*ncl);
  for (int x = 0; x < 2*ncl && nq > 0; ++x) {
    const int l = x/2, cu = x % 2, f = G.oh(m1[l],2);
    const int i = gi(cu ? (2*f) : (f/2)), s = cu ? 2 : 1;
    if (i == static_cast<int>(gf.size())) {continue;}
    const int C2 = H[i].c2, w = wf[i], M2 = N2/gf[i], M3 = N3/gf[i];
    sb[x] = nsb;
    nsb += cu ? 1 : 4;
    mi[x] = DvceArray1D<int>("vet_foot_mi", H[i].c3*C2);
    auto ph = Kokkos::create_mirror_view(mi[x]);
    // (the whole sphere: the cell, else its image over the nearer pole; phi wraps.
    // Floor divisions: the band runs on past a pole)
    auto fl = [](const int a, const int b) {return (a - ((a % b + b) % b))/b;};
    for (int c = 0; c < H[i].c3*C2; ++c) {
      ph(c) = -1;
      for (int y = 0; y < (pol ? 2 : 1) && ph(c) < 0; ++y) {
        int K = c/C2 - w, J = c % C2 - w;
        if (y == 1) {
          K += M3/2;
          J = (2*J < M2) ? (-1 - J) : (2*M2 - 1 - J);
        }
        int k = (cu ? 2*K : fl(K, 2)) - G.oh(m1[l],1) + wb;
        const int j = (cu ? 2*J : fl(J, 2)) - G.oh(m1[l],0) + wb;
        const int z = cu ? 0 : (2*(K - 2*fl(K, 2)) + J - 2*fl(J, 2));
        const int N3r = cu ? 2*M3 : M3/2;   // (the readers' phi cells)
        if (pol) {k = ((k - s) % N3r + N3r) % N3r + s;}
        if (!(k < s || k > c3 - 1 - s - cu || j < s || j > c2 - 1 - s - cu)) {
          ph(c) = ((sb[x] + z)*c3 + k)*c2 + j;
        }
      }
    }
    Kokkos::deep_copy(mi[x], ph);
  }
  if (1.0*nsb*c3*c2*n >= 2147483647.0 || 1.0*nk*nc1 >= 2147483647.0) {
    ScFatal("ray_foot: too many donors on a rank");
  }
  if (vgd_hmpi && 1.0*nmb*c3*c2*n >= 2147483647.0) {   // (the marks of what is read)
    ScFatal("ray_foot: blocks x band x directions on a rank >= 2^31: use more ranks or "
            "fewer, larger MeshBlocks");
  }
  const int nx = nsb*c3*c2;
  ScOvBuild tab[2] = {{nk, nc1, n, nx}, {nk, nc1, n, nx} };
  for (int p = 0; p < 2; ++p) {
    tab[p].sw = T.sw;
    tab[p].sq = T.sq;
  }
  for (int p = 0; p < 2; ++p) {   // (the tables that a column reads)
    auto k = std::count(use.begin(), use.end(), 1);
    for (int x = 0; x < nq*ncl; ++x) {k += (mch(T.fl[x/ncl]+p,x % ncl) >= 0);}
    tab[p].fill = k/(1.0*ncl*nk);
  }
  DvceArray1D<int> rd("vet_foot_rd", nkj), rr("vet_foot_rr", T.nrim);
  std::vector<ScOvShell> gs(gf.size());
  double nfk[2] = {0.0, 0.0};   // (facets x directions: slopes dropped, narrowed)
  double wl[2] = {0.0, 0.0};    // (the readers' cover: all, at the 2:1 interfaces)
  for (int d = 0; d < n; ++d) {
    const Real v[3] = {dh(d,0), dh(d,1), dh(d,2)};
    for (size_t i = 0; i < gf.size(); ++i) {
      H[i].Along(v, gs[i]);
      nfk[0] += gs[i].nflat;
      nfk[1] += gs[i].nkap;
    }
    for (int l = 0; l < ncl; ++l) {
      const int m = m1[l], f = G.oh(m,2), i = gi(f), w = wf[i], C2 = H[i].c2;
      const int r0 = (G.oh(m,1) + w)*C2 + G.oh(m,0) + w;
      const ScOvShell g = gs[i];
      int bad = 0;
      Kokkos::parallel_reduce("vet_foot_rd", Kokkos::RangePolicy<>(DevExeSpace(), 0, nkj),
      KOKKOS_LAMBDA(const int t, int &x) {
        rd(t) = r0 + (t/nj)*C2 + t % nj;
        ar_((l*nkj + t)*n + d) = g.S(rd(t),0);
        x += ((mr_(m,wb + t/nj,wb + t % nj,d) == 0) != (g.br(rd(t)) == 0));
      }, bad);
      if (bad > 0) {ScFatal("ray_foot: a reader's branch differs from the sweep's");}
      auto rim_ = T.rim;
      const int nrm = T.nrim;
      par_for("vet_foot_rr", DevExeSpace(), 0, T.nrim - 1, KOKKOS_LAMBDA(const int t) {
        rr(t) = (rim_(l,d,t) < 0) ? -1 : rcl(l,rim_(l,d,t));
        ar_((ncl*nkj + l*nrm + t)*n + d) = (rr(t) < 0) ? 0.0 : g.S(rr(t),0);
      });
      std::vector<int> ka;
      std::vector<double> la;
      for (int a = 0; a < nk; ++a) {
        if (!use[l*nk + a]) {continue;}
        ka.push_back(a);
        la.push_back(T.lam[a]);
      }
      for (int p = 0; p < 2; ++p) {
        tab[p].Tables(ka, la);
        tab[p].Add(g, g, rd, p, d, l*nkj, mp[l], mp[l]);
        if (T.nrim > 0) {tab[p].Add(g, g, rr, p, d, ncl*nkj + l*T.nrim, mp[l], mp[l]);}
      }
      for (int x = 0; x < 2*nq; ++x) {
        const int q = x/2, p = x % 2, fu = lf[T.fl[q]+1-p];
        if (mch(T.fl[q]+p,l) < 0) {continue;}
        tab[p].Tables({nt + q}, {T.lam[nt+q]});
        const double w0 = tab[p].worst;
        tab[p].worst = 0.0;
        tab[p].Add(g, gs[gi(fu)], rd, p, d, l*nkj, mi[2*l + (fu > f)], mp[l]);
        wl[1] = fmax(wl[1], tab[p].worst);
        tab[p].worst = fmax(w0, tab[p].worst);
      }
    }
  }
  wl[0] = fmax(tab[0].worst, tab[1].worst);
  const double &worst = wl[0];   // (reduced over the ranks below)
  double mib = 0.0;
  for (int p = 0; p < 2; ++p) {
    try {
      tab[p].End(T.st[p], T.of[p], T.w[p], T.dl[p], T.nd[p]);
    } catch (const std::exception &) {
      ScFatal("ray_foot: no memory for the overlap tables, " + std::to_string(nk)
              + " shell ratios, " + std::to_string((tab[0].ne + tab[1].ne)*28/1048576)
              + " MiB");
    }
    auto st_ = T.st[p];
    auto of_ = T.of[p];
    auto w_ = T.w[p];
    auto D_ = T.dl[p];
    DvceArray1D<int> b1("vet_foot_m1", ncl);
    auto bh = Kokkos::create_mirror_view(b1);
    for (int l = 0; l < ncl; ++l) {bh(l) = m1[l];}
    Kokkos::deep_copy(b1, bh);
    // the interfaces' donors: the last nl of the shell before's
    const int n0 = T.nd[p][0];
    Kokkos::parallel_reduce("vet_foot_nl", Kokkos::RangePolicy<>(DevExeSpace(), 0, n0),
    KOKKOS_LAMBDA(const int o, int &x) {x += (D_(o) >= nb*n);}, T.nl[p]);
    const int na = n0 - T.nl[p];
    if (n > 1024 || std::max(c2, c3) > 16384 || ncl > 65536) {
      ScFatal("ray_foot: directions, cells or columns beyond the donors' packed words");
    }
    Kokkos::realloc(T.dp[p], n0 + T.nd[p][1]);
    auto dp_ = T.dp[p];
    par_for("vet_foot_pack", DevExeSpace(), 0, n0 + T.nd[p][1] - 1,
    KOKKOS_LAMBDA(const int c) {
      if (c >= na && c < n0) {return;}
      int d, l, k, j;
      ScShCode(D_(c), n, c3*c2, c2, 0, 0, d, l, k, j);
      const int m = b1(l), br = mr_(m,k,j,d);
      // (the neighbours on its branch: bits 54..57, ScOvOneSide)
      const int64_t nb = (mr_(m,k-1,j,d) == br) | ((mr_(m,k+1,j,d) == br) << 1) |
                         ((mr_(m,k,j-1,d) == br) << 2) | ((mr_(m,k,j+1,d) == br) << 3);
      const int64_t s = (nb == 15);
      const int64_t a = (k >= wb + s && k < wb + nx3 - s && j >= wb + s &&
                         j < wb + nx2 - s);
      dp_(c) = d | (static_cast<int64_t>(k) << 10) | (static_cast<int64_t>(j) << 24) |
               (static_cast<int64_t>(l) << 38) | (nb << 54) | (s << 60) | (a << 61);
    });
    Kokkos::realloc(T.lz[p], T.nl[p]);
    auto z_ = T.lz[p];
    auto di_ = vgd_dir;
    for (int x = 0; x < 2*ncl; ++x) {
      if (mi[x].extent_int(0) == 0) {continue;}
      const int cu = x % 2, m = m1[x/2], i = gi(cu ? (2*G.oh(m,2)) : (G.oh(m,2)/2));
      const int s0 = sb[x];
      const ScOvSph U = H[i];
      const int wu = wf[i], M2 = N2/gf[i], M3 = N3/gf[i];
      par_for("vet_foot_on", DevExeSpace(), na, n0 - 1, KOKKOS_LAMBDA(const int o) {
        int d, l, K, J;
        ScShCode(D_(o), n, c3*c2, c2, 0, 0, d, l, K, J);
        if (l < s0 || l >= s0 + (cu ? 1 : 4)) {return;}
        const int z = cu ? 4 : (l - s0);
        D_(o) -= (l - x/2)*c3*c2*n;
        K += lg_.o(m,1) - wb;
        J += lg_.o(m,0) - wb;
        ScOvPlace(z, K, J);
        // slopes: all on the pass's branch.  (Inward light is read by the donors' own
        // shell too, whose wall mixes other directions than the ghost cells': none
        // across a wall; the whole sphere has none)
        bool on = (p == 1 || pol || (K != 0 && K != M3 - 1 && J != 0 && J != M2 - 1));
        for (int f = 0; f < 4; ++f) {
          int Kf = K + ((f == 0) ? -1 : (f == 1)), Jf = J + ((f == 2) ? -1 : (f == 3));
          if (pol && (Jf < 0 || Jf >= M2)) {   // (over a pole)
            Jf = (Jf < 0) ? (-1 - Jf) : (2*M2 - 1 - Jf);
            Kf += M3/2;
          }
          if (pol) {Kf = (Kf % M3 + M3) % M3;}
          const Real mu = U.Mu(Kf + wu, Jf + wu, di_(d,0), di_(d,1), di_(d,2));
          on = on && (ScInward(mu) == (p == 0));
        }
        z_(o-na) = 2*z + on;
      });
    }
    if (pol) {   // (after the interfaces' donors are coded by their columns)
      par_for("vet_foot_back", DevExeSpace(), 0, static_cast<int>(tab[p].ne) - 1,
      KOKKOS_LAMBDA(const int e) {
        int d, l, k, j;
        ScShCode(D_(of_(e)), n, c3*c2, c2, 0, 0, d, l, k, j);
        const int J = lg_.o(b1(l),0) + j - wb;
        if (J < 0 || J >= N2/lg_.o(b1(l),2)) {w_(e,1) = -w_(e,1);}   // (theta runs back)
      });
    }
    DevExeSpace().fence();
    const double mb = (tab[p].ne*28.0 + T.st[p].size()*4.0)/1048576.0;
    mib += mb;
    if (say) {
      std::cout << "<rad_vet> ray_foot pass " << p << ": rows " << tab[p].rows << " in "
                << ncl << " columns of blocks, donors "
                << static_cast<double>(tab[p].ne)/tab[p].rows << " per row (at most "
                << tab[p].longest << "), made with two doubles " << tab[p].fine << ", "
                << mb << " MiB; donor cells " << na << " + turned "
                << T.nd[p][1] << " + across interfaces "
                << T.nl[p] << std::endl;
    }
  }
  const int ndm = std::max(T.nd[0][0] + T.nd[0][1], T.nd[1][0] + T.nd[1][1]);
  RV_REALLOC(T.q, ndm, 3);
  RV_REALLOC(T.v5, std::max(T.nl[0], T.nl[1]), 5);
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, wl, 2, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, nfk, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
#endif
  if (T.face) {
    const std::string t = T.Turned(lf, n1, nc1, nkj*n, n);
    if (say) {std::cout << t;}
  }
  if (say) {
    std::cout << "<rad_vet> ray_foot = overlap: " << nk
              << " tables (" << (T.lat ? "lattice of" : "the shells' own")
              << (T.face ? " faces'" : "")
              << " ratios; largest ratio - 1 " << T.lmx - 1.0 << "), " << mib
              << " MiB; cover before scaling " << worst
              << ", facet slopes dropped " << nfk[0] << " | narrowed " << nfk[1]
              << " (ranks' shells x directions)"
              << ", work arrays "
              << T.q.size()*8.0/1048576.0 << " MiB, built once in "
              << tbuild.seconds() << " s (inside the first sweep)";
    if (T.face) {
      std::cout << "; light per (shell, direction) kept to " << T.wface
                << ", readers beside a block: at most " << T.nrim << " per direction";
    }
    std::cout << std::endl;
  }
  // (the facets lie 1/(cos cos) of a half cell out at their corners: a coarser shell's
  // reach beyond a finer one a smaller radial step above it, near its outline)
  if (!(wl[1] < 1.0e-12)) {
    ScFatal("ray_foot: a reader at a 2:1 layer interface is not covered: the coarser "
            "shell's facets cross the finer shell next to it (their corners lie further "
            "out than the radial step); the overlap needs the two shells nested: a "
            "larger radial step there or finer lateral cells");
  }
  if (!(worst < 1.0e-12)) {ScFatal("ray_foot: a reader is not covered");}
  // how much of each donor (class 0 inward, 1 outward) the stored rows take, without the
  // reads across the wedge's walls (other directions); ok: all of it.  With the readers
  // beyond the walls, which the mesh doesn't have, every donor must be taken in full
  const int nh = N3*N2*n, ng = 2*nh;
  const double smin = std::min(std::sin(te[0]), std::sin(te[1]));
  RV_REALLOC(T.cv, ng);
  auto cv_ = T.cv;
  auto wl_ = vgd_wall;
  auto sh_ = T.sh;
  auto mc_ = T.mc;
  DvceArray1D<Real> ag("vet_foot_ag", ng);
  // ok, per level (that of the lowest on its grid) and interface: a donor counts if it is
  // read in full at every ratio in use
  std::vector<std::vector<char>> ok(vgd_nb1 + nq, std::vector<char>(ng, 1));
  std::vector<char> any(ng, 1);
  const std::vector<char> none(ng, 0);
  std::vector<double> got(3*static_cast<size_t>(ng));   // (area, the slopes' moments)
  auto low = [&](const int l) {
    return std::find(lf.begin(), lf.end(), lf[l]) - lf.begin();
  };
  // each table on the lowest level that uses it, of every grid; then the interfaces
  for (int x = 0; x < nt*vgd_nb1 + nq; ++x) {
    const int q = x - nt*vgd_nb1, a = (q < 0) ? (x/vgd_nb1) : (nt + q), lu = x % vgd_nb1;
    bool first = (q >= 0 || T.use[lu*nk + a]);
    for (int l = 0; l < lu && q < 0; ++l) {
      first = first && !(T.use[l*nk + a] && lf[l] == lf[lu]);
    }
    if (!first) {continue;}
    // pass p's readers on level lr[p], the shell before on ld[p], its class p; turned
    // light: class 0 on lr[1] = ld[0]
    const int lr[2] = {(q < 0) ? lu : T.fl[q], (q < 0) ? lu : (T.fl[q] + 1)};
    const int ld[2] = {lr[1], lr[0]};
    Kokkos::deep_copy(ag, 0.0);
    for (int p = 0; p < 2; ++p) {
      auto L_ = vgd_shl[p];
      const int lp = ld[p], M2 = N2/lf[lp];
      par_for("vet_foot_area", DevExeSpace(), vgd_shlv[p][lp], vgd_shlv[p][lp+1] - 1,
      KOKKOS_LAMBDA(const int c) {
        int d, m, k, j;
        ScShCode(L_(c), n, nkj, nj, 0, 0, d, m, k, j);
        if ((mr_(m,wb+k,wb+j,d) == 0) != (p == 0)) {return;}
        ag(p*nh + ((lg_.o(m,1) + k)*M2 + lg_.o(m,0) + j)*n + d) = ar_(L_(c) + sh_(m));
      });
    }
    for (int y = 0; y < 3; ++y) {
      Kokkos::deep_copy(cv_, 0.0);
      for (int p = 0; p < 2; ++p) {
        auto L_ = vgd_shl[p];
        auto st_ = T.st[p];
        auto of_ = T.of[p];
        auto D_ = T.dl[p];
        auto wt_ = T.w[p];
        auto z_ = T.lz[p];
        const int n0 = T.nd[p][0], na = n0 - T.nl[p], lp = lr[p];
        const int fr = lf[lp], fd = lf[ld[p]];
        const Real l2 = p ? T.lam[a]*T.lam[a] : 1.0/(T.lam[a]*T.lam[a]);
        Kokkos::parallel_for("vet_foot_cover", Kokkos::RangePolicy<>(DevExeSpace(),
                             vgd_shlv[p][lp], vgd_shlv[p][lp+1]),
        KOKKOS_LAMBDA(const int c) {
          const int r = L_(c) + sh_(L_(c)/(n*nkj));
          for (int e = st_(r + a*nc1); e < st_(r + a*nc1 + 1); ++e) {
            const int o = of_(e);
            int d, l, k, j;
            ScShCode(D_(o), n, c3*c2, c2, 0, 0, d, l, k, j);
            const int m = mc_(lp,l);
            if (wl_(m,k,j) != 0) {continue;}
            const bool t = (o >= n0);
            int K = lg_.o(m,1) + k - wb, J = lg_.o(m,0) + j - wb;
            // (theta runs back, as above)
            const Real sg = (y == 1 && pol && (J < 0 || J >= N2/fr)) ? -1.0 : 1.0;
            ScOvPlace((o >= na && !t) ? (z_(o-na)/2) : -1, K, J);
            const int f = t ? fr : fd, g = ScOvCell(K, J, N2/f, N3/f)*n + d;
            Kokkos::atomic_add(&cv_(((p == 1 && !t) ? nh : 0) + g),
                               sg*wt_(e,y)*ar_(r)*(t ? 1.0 : l2));
          }
        });
      }
      DevExeSpace().fence();
      auto ch = Kokkos::create_mirror_view_and_copy(HostMemSpace(), cv_);
      std::copy(ch.data(), ch.data() + ng, got.begin() + y*static_cast<size_t>(ng));
    }
    auto ah = Kokkos::create_mirror_view_and_copy(HostMemSpace(), ag);
    std::vector<double> area(ah.data(), ah.data() + ng);
    const double cell = dtx*G.dx3*SQR(std::min(lf[lr[0]], lf[lr[1]]));
    ScOvFull(cell).Add(got, area, none, ok[(q < 0) ? low(lu) : (vgd_nb1 + q)]);
    if (global_variable::my_rank != 0) {std::fill(got.begin(), got.end(), 0.0);}
    for (int p = 0; p < 2 && (T.lam[a] > 1.0 || q >= 0) && !pol; ++p) {
      // a ray joins no cells further apart than acos(1/lam), turned light twice that;
      // phi: at the donors' latitudes; + 2: half a reader, half a donor (2 readers wide);
      // fl: how far the flat cells' corners, a reader's and a donor's, lie in the sphere
      const int f = lf[lr[p]], fm = std::max(f, lf[ld[p]]);
      const double fl = 0.25*fm*fm*(dtx*dtx + G.dx3*G.dx3);
      const double an = (1 + p)*std::acos((1.0 - fl)/T.lam[a]), sa = std::sin(an)/smin;
      const double a3 = (an < 0.5*M_PI && sa < 1.0) ? std::asin(sa) : M_PI;
      ScOvBeyond(pm, G, dtx, dh, n, wb, N2/f, N3/f, f, lf[ld[p]], p,
                 static_cast<int>(std::ceil(an/(f*dtn))) + 2,
                 static_cast<int>(std::ceil(a3/(f*G.dx3))) + 2, T.lam[a],
                 got.data() + p*nh, ng, got.data(), ng,
                 *std::min_element(lf.begin(), lf.end()));
    }
    ScOvFull full(cell);
    full.Add(got, area, {}, any);
    const int64_t nf = full.End((q < 0) ? ("table " + std::to_string(a) +
                                           ((lf[lu] > 1) ? ", coarser layer" : "")) :
                                          ("interface " + std::to_string(q)));
    if (q < 0 && nf != nh/SQR(lf[lu])) {   // (one class each)
      ScFatal("ray_foot: not every donor could be checked");
    }
  }
  if (T.check) {
    RV_REALLOC(T.cv, static_cast<size_t>(vgd_nb1 + nq)*ng);
    auto ch = Kokkos::create_mirror_view(T.cv);
    for (int l = 0; l < vgd_nb1 + nq; ++l) {
      const std::vector<char> &f = ok[(l < vgd_nb1) ? low(l) : l];
      for (int g = 0; g < ng; ++g) {ch(static_cast<size_t>(l)*ng + g) = f[g] ? 1.0 : 0.0;}
    }
    Kokkos::deep_copy(T.cv, ch);
    T.H.assign(2*n1*vgd_nb1*4*n, 0.0);
  } else {
    if (!T.face) {T.ar = DvceArray1D<Real>();}
    T.cv = DvceArray1D<Real>();
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScOvMark
//! \brief the remote band cells that the readers of pass p on shell ir take from the
//! tables (t 0: the shell before, 1: their own) in the exact halo lists' marks, none on a
//! block's first outward shell (corners); oc counts reads beyond the depth ws.  The
//! raw global band (so < 0): the swept level's reads, in the directions that a wall map
//! reads

void RadiationVet::ScOvMark(const int p, const int t, const int ir, const int stamp,
                            const int ws, const int so) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, n = vgd_n, wb = vgd_w;
  const int c2 = nx2 + 2*wb, c3 = nx3 + 2*wb, nkj = nx2*nx3;
  const ScOverlap &T = *vgd_ov;
  const ScOvK ov_ = T.Get(p);
  auto L_ = vgd_shl[p];
  auto D_ = T.dl[p];
  auto mc_ = T.mc;
  auto mk_ = vgd_hx_mk;
  auto oc_ = vgd_hxb_oc;
  auto lcv_ = vgd_lcv;
  auto lz_ = T.lz[p];
  const bool rw = (so < 0), face = T.face;
  ScOvRd rd = ScOvReader();
  rd.bd.raw = rw;
  const int lr = ir - indcs.is, d0 = t ? T.nd[p][0] : 0, nd = T.nd[p][t];
  const int na = T.nd[p][0] - T.nl[p];
  DvceArray1D<int> us("vet_foot_us", nd);   // (the donors that the shell's rows read)
  for (int lv = rw ? vgd_hlv : 0; lv < (rw ? (vgd_hlv + 1) : vgd_nb1); ++lv) {
    Kokkos::deep_copy(vgd_cur, us, 0);
    Kokkos::parallel_for("vet_foot_used", Kokkos::RangePolicy<>(vgd_cur,
                         vgd_shlv[p][lv], vgd_shlv[p][lv+1]),
    KOKKOS_LAMBDA(const int c) {
      const int m = L_(c)/(n*nkj);
      if (p == 1 && lr <= lcv_(m) && !face) {return;}
      for (int z = 0; z < 2; ++z) {
        if (ov_.cf(m,ir,z) == 0.0) {continue;}   // (also a pass's first shell)
        const int r = L_(c) + ov_.na(m,ir,z);
        for (int e = ov_.st(r); e < ov_.st(r+1); ++e) {
          const int o = ov_.of(e) - d0;
          if (o >= 0 && o < nd) {us(o) = 1;}
        }
      }
    });
    if (T.nrim > 0) {   // (ray_strip: those beside the blocks too)
      auto rim_ = T.rim;
      auto rb_ = T.rb;
      auto xf_ = vgd_x1f;
      par_for("vet_foot_usedr", vgd_cur, 0, pmy_pack->nmb_thispack - 1, 0, n - 1, 0,
              T.nrim - 1, KOKKOS_LAMBDA(const int m, const int d, const int q) {
        if ((xf_(m) >> 3) != lv || rim_(rb_(m,0),d,q) < 0) {return;}
        for (int z = 0; z < 2; ++z) {
          if (ov_.cf(m,ir,z) == 0.0) {continue;}
          const int r = (rb_(m,1) + q)*n + d + ov_.na(m,ir,z);
          for (int e = ov_.st(r); e < ov_.st(r+1); ++e) {
            const int o = ov_.of(e) - d0;
            if (o >= 0 && o < nd) {us(o) = 1;}
          }
        }
      });
    }
    Kokkos::parallel_for("vet_foot_mark", Kokkos::RangePolicy<>(vgd_cur, 0, nd),
    KOKKOS_LAMBDA(const int o) {
      if (us(o) == 0) {return;}
      int d, l, k, j;
      ScShCode(D_(d0 + o), n, c3*c2, c2, 0, 0, d, l, k, j);
      const int m = mc_(lv,l);
      for (int f = 0; f < 5; ++f) {
        int kk = k + ((f == 1) ? -1 : (f == 2)), jj = j + ((f == 3) ? -1 : (f == 4));
        int nh = 1;
        if (o >= na && t == 0) {nh = (ScOvNb(lz_(o-na)/2, k, j, f, kk, jj) == 4) ? 4 : 1;}
        for (int h = 0; h < nh; ++h) {   // (a coarser donor: its 2x2 finer ghost cells)
          rd.Reads(m, d, kk + h/2, jj + h % 2,
                   [&](const ScOvAt &a, const int dq, const Real) {
            if (!a.sent) {return;}
            mk_(((m*n + dq)*c3 + a.k)*c2 + a.j) = stamp;
            if (!rw && (a.j < wb - ws || a.j >= wb + nx2 + ws || a.k < wb - ws ||
                        a.k >= wb + nx3 + ws)) {
              Kokkos::atomic_add(&oc_(so), 1);
            }
          });
        }
      }
    });
  }
}

//----------------------------------------------------------------------------------------
//! \fn ScOvRd RadiationVet::ScOvReader
//! \brief the device read of one intensity of the current band arrays

ScOvRd RadiationVet::ScOvReader() const {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  return {{vgd_own, vgd_hloc, vgd_wall, vgd_raw, vgd_w, indcs.nx2, indcs.nx3}, vgd_i,
          vgd_map, vgd_m3, vgd_w3, vgd_wint};
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScOvFoot
//! \brief the donors' intensities and slopes of this pass's readers on shell i from shell
//! iu (summed in the sweep, ScOvK::Foot): the swept level, its first shell from the x1
//! ghost shell (ScX1Hand).  ray_strip: the direct donors; turn (inw false, iu = i + 1):
//! the turned light's of the outward rows, to be read before q is made again

void RadiationVet::ScOvFoot(const bool inw, const int i, const int iu,
                            const bool turn) {
  ScOverlap &T = *vgd_ov;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, n = vgd_n, wb = vgd_w;
  const int nkj = nx2*nx3, nj = nx2, c2 = nx2 + 2*wb, c3 = nx3 + 2*wb;
  const ScOvRd rd = ScOvReader();
  auto wl_ = vgd_wall;
  auto vi_ = vgd_i;
  const int p = inw ? 0 : 1, n0 = T.nd[p][0], na = n0 - T.nl[p];
  auto q_ = T.q;
  auto dp_ = T.dp[p];
  auto mc_ = T.mc;
  const int lv = vgd_hlv;
  // the donors' level lu; xi: turned light at a 2:1 interface, no slopes across a wall
  // (ScOvTable)
  // (ray_strip: the donors are always slot iu's, at an interface on this level's own
  // cells, the interface's table being a step of its own)
  const bool face = T.face, gh = (i == (inw ? indcs.ie : indcs.is)) && !face;
  const int lu = gh ? (inw ? (lv + 1) : (lv - 1)) : lv;
  // (id: the donors' own shell on level lu)
  const int id = gh ? (inw ? indcs.is : indcs.ie) : iu;
  const ScOvStep S(face, inw, turn, i, iu, id, n0, n0 + T.nd[p][1]);
  const bool xi = (!inw && pmy_pack->pmesh->LayF(lu) != pmy_pack->pmesh->LayF(lv));
  // the donors' intensities and limited slopes: the same values on every layout
  auto gj_ = T.gj;
  const int gj0 = T.gj0;
  const bool sth = (gj_.size() > 0);
  const ScLG lgs = vgd_lg;
  // this level's donors as a compact list, made once per set (the
  // donors and their columns' blocks do not depend on the state); the same work per
  // donor (bitwise), without a launch over every level's donors
  const int ndt = n0 + T.nd[p][1], pl = turn ? 2 : p;
  if (static_cast<int>(T.dln[pl].size()) != vgd_nb1) {
    T.dln[pl].assign(vgd_nb1, -1);
    T.dlv[pl].assign(vgd_nb1, DvceArray1D<int>());
  }
  if (T.dln[pl][lv] < 0) {
    auto mk = DvceArray1D<int>("vet_foot_dlv", std::max(ndt, 1));
    int cnt = 0;
    Kokkos::parallel_scan("vet_foot_dlv", Kokkos::RangePolicy<>(vgd_cur, S.c0, S.c1),
    KOKKOS_LAMBDA(const int c, int &u, const bool fin) {
      const bool on = !(c >= na && c < n0) && mc_(lv,(dp_(c) >> 38) & 0xffff) >= 0;
      if (on && fin) {mk(u) = c;}
      if (on) {u += 1;}
    }, cnt);
    T.dln[pl][lv] = cnt;
    T.dlv[pl][lv] = mk;
  }
  auto slope = KOKKOS_LAMBDA(const int c) {
    if (c >= na && c < n0) {return;}   // (across an interface: ScOvHand)
    const int64_t x = dp_(c);
    const int d = x & 0x3ff, k = (x >> 10) & 0x3fff, j = (x >> 24) & 0x3fff;
    const int m = mc_(lv,(x >> 38) & 0xffff);   // (the column's block on this level)
    if (m < 0) {return;}
    const int s = (c < n0) ? iu : S.it;
    const bool sl = ((x >> 60) & 1) &&
                    !(xi && c >= n0 && (wl_(m,k-1,j) != 0 || wl_(m,k+1,j) != 0 ||
                                        wl_(m,k,j-1) != 0 || wl_(m,k,j+1) != 0));
    Real v[5];   // the cell, k -+ 1, j -+ 1
    if ((x >> 61) & 1) {
      int c3s;
      const int64_t b = vi_.Base(m, s, c3s) + d, sk = n, sj = sk*c3s;
      const Real *a = &vi_.d(b + sk*k + sj*j);
      v[0] = a[0];
      if (sl) {v[1] = a[-sk]; v[2] = a[sk]; v[3] = a[-sj]; v[4] = a[sj];}
    } else {
      for (int f = 0; f < (sl ? 5 : 1); ++f) {
        v[f] = rd(m, d, k + ((f == 1) ? -1 : (f == 2)),
                  j + ((f == 3) ? -1 : (f == 4)), s);
      }
    }
    if (sl) {ScOvOneSide(v, (x >> 54) & 0xf);}
    q_(c,0) = v[0];
    ScOvSlope(v, sl, q_(c,1), q_(c,2), sth ? gj_(lgs.o(m,0) + j - wb + gj0) : 0.5);
  };
  {
    auto dl_ = T.dlv[pl][lv];
    Kokkos::parallel_for("vet_foot_slope", ScLight(vgd_cur, 0, T.dln[pl][lv]),
    KOKKOS_LAMBDA(const int u) {slope(dl_(u));});
  }
  if (!T.check) {return;}
  auto mr_ = vgd_mrt;
  auto D_ = T.dl[p];
  auto L_ = vgd_shl[p];
  auto st_ = T.st[p];
  auto of_ = T.of[p];
  auto wt_ = T.w[p];
  // the check.  Sums per direction: 0 given, 1 received, over the donors whose light
  // stays in the wedge; 2, 3 the same over all donors and reads (walls too).  Class 0
  // inward light of a shell (read by the shell below and by its own turned rays), 1
  // outward
  const int N2 = pmy_pack->pmesh->mesh_indcs.nx2, N3 = pmy_pack->pmesh->mesh_indcs.nx3;
  const int is = indcs.is - vgd_hlv*indcs.nx1, n1 = indcs.nx1*vgd_nb1;
  // fu, fr: the donors' and the readers'
  // lateral factors; io: the donors' flags
  const int fu = pmy_pack->pmesh->LayF(lu), fr = pmy_pack->pmesh->LayF(lv), Nu = N2/fu;
  const size_t ng = static_cast<size_t>(N3)*N2*n;
  size_t io = lv*2*ng;
  for (size_t q = 0; q < T.fl.size(); ++q) {
    if (gh && T.fl[q] == std::min(lu, lv)) {io = (vgd_nb1 + q)*2*ng;}
  }
  auto z_ = T.lz[p];
  const ScLG lg_ = vgd_lg;
  auto cv_ = T.cv;
  auto ar_ = T.ar;
  auto sh_ = T.sh;
  // (per cell, each written by one thread, added up on the host in a fixed order: the
  // same bits on every run, no atomics)
  DvceArray4D<Real> B("vet_foot_b", 6, n, N3, N2);
  auto xu = face ? pmy_pack->pcoord->xx1f : pmy_pack->pcoord->x1v;
  Real mn = 0.0;
  const ScOvK ov_ = T.Get(p);
  Kokkos::parallel_for("vet_foot_given", Kokkos::RangePolicy<>(vgd_cur, vgd_shlv[p][lu],
                                                               vgd_shlv[p][lu+1]),
  KOKKOS_LAMBDA(const int c) {
    int d, m, k, j;
    ScShCode(L_(c), n, nkj, nj, wb, wb, d, m, k, j);
    if (ScInward(mr_.a(m,k-wb,j-wb,d)) != inw || turn) {return;}
    const Real ru = xu(m,S.qu);
    const Real g = ru*ru*ar_(L_(c) + sh_(m))*vi_(m,d,k,j,id);
    const int K = lg_.o(m,1) + k - wb, J = lg_.o(m,0) + j - wb;
    B(2,d,K,J) = g;
    if (cv_(io + p*ng + ((lg_.o(m,1) + k - wb)*Nu + lg_.o(m,0) + j - wb)*n + d) > 0.5) {
      B(0,d,K,J) = g;
    }
  });
  Kokkos::parallel_reduce("vet_foot_ck", Kokkos::RangePolicy<>(vgd_cur,
                          vgd_shlv[p][vgd_hlv], vgd_shlv[p][vgd_hlv+1]),
  KOKKOS_LAMBDA(const int c, Real &v) {
    int d, m, k, j;
    ScShCode(L_(c), n, nkj, nj, wb, wb, d, m, k, j);
    const int r0 = L_(c) + ov_.na(m,i,0);
    if (st_(r0+1) == st_(r0)) {return;}
    const Real r = xu(m,S.qr), A = ar_(L_(c) + sh_(m));
    const int K = lg_.o(m,1) + k - wb, J = lg_.o(m,0) + j - wb;
    Real x = 0.0;
    for (int z = 0; z < ((ov_.cf(m,i,1) != 0.0) ? 2 : 1); ++z) {
    const int rz = L_(c) + ov_.na(m,i,z);
    for (int e = st_(rz); e < st_(rz+1); ++e) {
      const int o = of_(e), t = (o >= n0);
      if (S.Other(t)) {continue;}
      Real y = wt_(e,0)*q_(o,0);
      y += wt_(e,1)*q_(o,1) + wt_(e,2)*q_(o,2);
      y *= ov_.cf(m,i,z);
      x += y;
      y *= r*r*A;
      int dd, l, kk, jj;
      ScShCode(D_(o), n, c3*c2, c2, 0, 0, dd, l, kk, jj);
      B(3+2*t,d,K,J) += y;
      const int mm = mc_(lv,l), f = t ? fr : fu;
      if (wl_(mm,kk,jj) != 0) {continue;}
      kk += lg_.o(mm,1) - wb;
      jj += lg_.o(mm,0) - wb;
      ScOvPlace((o >= na && !t) ? (z_(o-na)/2) : -1, kk, jj);
      const int gc = ScOvCell(kk, jj, N2/f, N3/f)*n + d;
      if (cv_(io + ((p == 1 && !t) ? ng : 0) + gc) > 0.5) {
        B(1+3*t,d,K,J) += y;
      }
    }
    }
    v = fmin(v, x);
  }, Kokkos::Min<Real>(mn));
  auto Br = Kokkos::create_mirror_view_and_copy(HostMemSpace(), B);
  HostArray2D<Real> Bh("vet_foot_bh", 6, n);
  for (int c = 0; c < 6*n*N3*N2; ++c) {
    const int a = c/(n*N3*N2), d = (c/(N3*N2)) % n;
    Bh(a,d) += Br(a,d,(c/N2) % N3,c % N2);
  }
  auto at = [&](const int cl, const int sh, const int a, const int d) -> double & {
    return T.H[((cl*n1 + sh - is)*4 + a)*n + d];
  };
  T.mn = fmin(T.mn, mn);
  for (int d = 0; d < n; ++d) {
    // (turned light: below; ray_strip: both classes by the shell that they cross)
    for (int a = 0; a < 4 && !turn; ++a) {at(p,S.ig,a,d) = Bh(a,d);}
    if (p == 1) {
      at(0,i,1,d) += Bh(4,d);
      at(0,i,3,d) += Bh(5,d);
    }
  }
  if (p == 0 || turn || i - is != n1 - 1) {return;}
  std::vector<double> Hs = T.H;
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(T.H.data(), Hs.data(), static_cast<int>(Hs.size()), MPI_DOUBLE, MPI_SUM,
                MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, &T.mn, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
#endif
  if (global_variable::my_rank != 0) {return;}
  auto dh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_dir);
  double wd[2] = {0.0, 0.0}, ws[2] = {0.0, 0.0}, wl = 0.0, sh[2] = {0.0, 0.0};
  double wi = 0.0, si[2] = {0.0, 0.0};   // (at 2:1 interfaces)
  int np = 0, ni = 0;
  for (int l = vray_icut + 1; l < n1 - 1; ++l) {
    double dl = 0.0, lt = 0.0;
    for (int cl = 0; cl < 2; ++cl) {
      double s[4] = {0.0, 0.0, 0.0, 0.0};
      const bool x = (l + cl) % indcs.nx1 == 0 &&
                     std::count(T.fl.begin(), T.fl.end(), (l + cl)/indcs.nx1 - 1) > 0;
      for (int d = 0; d < n; ++d) {
        const double *b = &Hs[((cl*n1 + l)*4)*n + d];
        for (int a = 0; a < 4; ++a) {s[a] += dh(d,3)*b[a*n];}
        if (b[0] <= 0.0) {continue;}
        const double e = fabs(b[n]/b[0] - 1.0);
        wd[cl] = ScOvMax(wd[cl], e);
        ++np;
        if (x) {
          wi = ScOvMax(wi, e);
          ++ni;
        }
      }
      for (int a = 0; a < (x ? 2 : 0); ++a) {si[a] += s[2*a];}
      ws[cl] = ScOvMax(ws[cl], fabs(s[3]/s[2] - 1.0));
      sh[cl] += s[0]/s[2]/(n1 - 2 - vray_icut);
      dl += (cl ? 1.0 : -1.0)*(s[3] - s[2]);
      lt += (cl ? 1.0 : -1.0)*s[2];
    }
    wl = ScOvMax(wl, fabs(dl/lt));
  }
  std::cout << "CLEAN FOOT light per (shell, direction) in | out " << wd[0] << " | "
            << wd[1] << " (" << np << " pairs, " << sh[0] << " | " << sh[1]
            << " of the light; the rest crosses a wedge wall); all directions with the "
            << "walls " << ws[0] << " | " << ws[1] << ", net L " << wl
            << "; at 2:1 interfaces " << wi << " (" << ni << " pairs, "
            << ((ni > 0) ? si[0]/si[1] : 0.0) << " of the light)"
            << "; min I before the guard (all sweeps) " << T.mn
            << " (of this set's table; "
            << vgd_ov_n << " tables made)" << std::endl;
}

}  // namespace radvet
