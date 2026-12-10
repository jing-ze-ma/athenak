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
#include <atomic>
#include <climits>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <mutex>
#include <string>
#include <thread>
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
#include "rad_vet/closure/rays/sc_overlap_geo.hpp"
#include "rad_vet/closure/rays/sc_overlap.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void ScOverlap::Ratios
//! \brief the tables' ratios and every shell pair's tables and factors, from the radii r
//! of all the mesh's shells alone; lev: the blocks' levels along x1, of n1 shells each;
//! is, n1t: a block's first shell, its size with ghosts; dth: the cells' width; sh: the
//! blocks' shifts from their codes to their rows', nc: codes per table

void ScOverlap::Ratios(const std::vector<double> &r, const std::vector<int> &lev,
                       const int n1, const int is, const int n1t, const double dth,
                       const std::vector<int> &sh, const int nc) {
  // the tables' ratios s of two shells' radii, for any increasing radii: the mesh's own if
  // it has few (logarithmic shells: one), else 1 - s = 0, h, 2h, .. with h = .15 lateral
  // cells, .25 if no step is below .45 cells (offline: the error with slopes <= 1.05x the
  // one of a table per pair; .25 at steps of .05 cells: 1.09x).  A pair of shells between
  // two ratios takes the straight line in s^2 (areas at fixed upper radius): the readers'
  // and the donors' sums, the turned light's too, are linear in s^2, so both stay exact,
  // and the weights >= 0
  const int nmb = static_cast<int>(lev.size()), ie = static_cast<int>(r.size()) - 1;
  auto rt = [&](const int i) {return r[i+1]/r[i];};
  auto same = [](const double u, const double v) {return fabs(u/v - 1.0) <= 1.0e-13;};
  std::vector<double> own;
  lmx = 1.0;
  double lmn = 1.0e300;
  for (int i = 0, i1; i < ie; i = i1) {
    for (i1 = i; i1 < ie && same(rt(i1), rt(i)); ++i1) {}
    const double l = pow(r[i1]/r[i], 1.0/(i1 - i));   // (a run of equal ratios)
    if (!(l > 1.0)) {ScFatal("ray_foot: the shells' radii don't increase");}
    lmx = fmax(lmx, l);
    lmn = fmin(lmn, l);
    bool old = false;
    for (const double v : own) {old = old || same(v, l);}
    if (!old) {own.push_back(l);}
  }
  const double hs = ((1.0 - 1.0/lmn >= 0.45*dth) ? 0.25 : 0.15)*dth;
  const int nl = 2 + static_cast<int>((1.0 - 1.0/lmx)/hs);
  if (nl*hs - hs >= 1.0) {ScFatal("ray_foot: the innermost shells are too far apart");}
  lat = (static_cast<int>(own.size()) > nl);
  for (int a = 0; lat && a < nl; ++a) {lam.push_back(1.0/(1.0 - a*hs));}
  if (!lat) {lam = own;}
  const int nk = static_cast<int>(lam.size());
  use.assign((r.size()/n1)*nk, 0);
  for (int p = 0; p < 2; ++p) {
    Kokkos::realloc(na[p], nmb, n1t, 2);
    Kokkos::realloc(cf[p], nmb, n1t, 2);
    auto nh = Kokkos::create_mirror_view(na[p]);
    auto fh = Kokkos::create_mirror_view(cf[p]);
    for (int g = 0; g <= ie; ++g) {   // (all levels: the same choice on every rank)
      const int lv = g/n1, i = is + g % n1, u = p ? (g - 1) : g;
      if (u < 0 || u >= ie) {continue;}   // (a pass's first shell)
      const double l = rt(u), s = 1.0/l;
      int a = lat ? std::min(static_cast<int>((1.0 - s)/hs), nl - 2) : 0;
      while (!lat && a < nk && !same(lam[a], l)) {++a;}
      if (a == nk) {ScFatal("ray_foot: a pair of shells without a table");}
      const double sa = 1.0/lam[a], sb = lat ? 1.0/lam[a+1] : 0.0;
      const double b = lat ? (sa*sa - s*s)/(sa*sa - sb*sb) : 0.0;
      use[lv*nk + a] = use[lv*nk + (lat ? (a + 1) : a)] = 1;
      for (int m = 0; m < nmb; ++m) {
        if (lev[m] != lv) {continue;}
        nh(m,i,0) = sh[m] + a*nc;
        nh(m,i,1) = sh[m] + (lat ? (a + 1) : a)*nc;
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
//! \fn void ScOvFull::Add
//! \brief some donors, the same ones on every rank.  got: per donor the area that this
//! rank's readers take, then, if given, the two moments of its slopes, which must cancel;
//! area: the donor's own, 0 on a rank that doesn't know it and where there is no donor;
//! in: the donors whose readers are all in got (empty: every one).  In full: to
//! 1e-12 of the donor's own area, the moments to 1e-13 of cell; ok is cleared for the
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
    for (size_t q = n + g; q < got.size(); q += n) {s = fmax(s, fabs(got[q]));}
    const bool all = (area[g] > 0.0 && e < 1.0e-12*area[g] && s <= 1.0e-13*cell);
    nd += (area[g] > 0.0);
    full += all;
    ok[g] = ok[g] && all;
    if (!(area[g] > 0.0) || !(in.empty() || in[g])) {continue;}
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
//! \fn void ScOvBeyond
//! \brief for the check alone: what the readers up to x2, x3 cells beyond a wedge of
//! N2 x N3 cells would take from its donors (ScOvFull's got), as if the mesh went on in
//! blocks of nx2 x nx3; a rank's share of the n directions dh, on host threads

template <class V>
void ScOvBeyond(const ScLG &G, const V &dh, const int n, const int nx2, const int nx3,
                const int wb, const int N2, const int N3, const int x2, const int x3,
                const Ldb lam, std::vector<double> &got) {
  const int64_t ng = got.size()/3;
  std::atomic<int> next(0);
  auto work = [&]() {
    std::vector<OvEnt> E;
    int nw = 0;
    for (int d = next++; d < n; d = next++) {
      if (d % global_variable::nranks != global_variable::my_rank) {continue;}
      for (int kb = -((x3 + nx3 - 1)/nx3)*nx3; kb < N3 + x3; kb += nx3) {
        for (int jb = -((x2 + nx2 - 1)/nx2)*nx2; jb < N2 + x2; jb += nx2) {
          if (kb >= 0 && kb < N3 && jb >= 0 && jb < N2) {continue;}
          Facets g(wb, nx2, nx3, G.x2a, G.x3a, G.dx2, G.dx3, jb, kb);
          g.Dir(dh(d,0), dh(d,1), dh(d,2));
          for (int t = 0; t < nx3*nx2; ++t) {
            const int k = kb + t/nx2, j = jb + t % nx2;
            const double th = G.x2a + (j + 0.5)*G.dx2;
            if (k < -x3 || k >= N3 + x3 || j < -x2 || j >= N2 + x2 || th <= 0.0 ||
                th >= M_PI) {continue;}
            const int p = ScInward(static_cast<Real>(g.Mu(wb + k - kb,wb + j - jb)))
                          ? 0 : 1;
            const Ldb rc = p ? lam : 1.0, ru = p ? 1.0 : lam;
            Ldb A;
            Row(g, g, wb + k - kb, wb + j - jb, p, rc, ru, E, A, nw);
            for (const OvEnt &e : E) {
              const int kd = kb + e.k - wb, jd = jb + e.j - wb;
              if (kd < 0 || kd >= N3 || jd < 0 || jd >= N2) {continue;}
              const int64_t c = ((p == 1 && !e.t) ? ng/2 : 0)
                                + (static_cast<int64_t>(kd)*N2 + jd)*n + d;
              const double a = A/(e.t ? rc*rc : ru*ru);
              got[c] += e.a*a;
              got[ng + c] += e.mj*a;
              got[2*ng + c] += e.mk*a;
            }
          }
        }
      }
    }
  };
  std::vector<std::thread> th(std::min(16U, std::max(1U,
                                       std::thread::hardware_concurrency())));
  for (std::thread &t : th) {t = std::thread(work);}
  for (std::thread &t : th) {t.join();}
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScOvTable
//! \brief the table of this rank's readers, once (before the exact halo lists)

void RadiationVet::ScOvTable() {
  if (vgd_ov != nullptr) {return;}
  vgd_ov = new ScOverlap;
  ScOverlap &T = *vgd_ov;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, n = vgd_n, wb = vgd_w;
  const int nmb = pmy_pack->nmb_thispack, nkj = nx2*nx3, nj = nx2;
  const int c2 = nx2 + 2*wb, c3 = nx3 + 2*wb;
  Kokkos::Timer tbuild;
  T.check = (cln_verbose > 1);
  if (vgd_sth || vgd_pol || vgd_thmir || vgd_thvac > 0 || vgd_x1lay || nx3 == 1 ||
      ScRotOn() || !vgd_lg.on ||
      (vgd_hmpi && (vgd_hcomp <= 0 || !(vgd_raw ? vgd_gbx : vgd_hx_on)))) {
    ScFatal("ray_foot = overlap: plain 3-D wedges without poles, fixed "
            "directions, no x1 layers, layout_invariant, exact halo lists only");
  }
  auto x1h = Kokkos::create_mirror_view_and_copy(HostMemSpace(),
                                                 pmy_pack->pcoord->x1v);
  const int is = indcs.is, ie = indcs.ie, n1 = indcs.nx1;
  const ScLG &G = vgd_lg;
  std::vector<double> r(vgd_nb1*n1, 0.0);
  // (the blocks above each other along x1 share their rows: one set per column of blocks,
  // made for its first block m1; sh: from a block's codes to its column's)
  std::vector<int> lev(nmb), col(nmb), sh(nmb), m1;
  for (int m = 0; m < nmb; ++m) {
    lev[m] = vgd_x1lv[m];
    for (int i = 0; i < n1; ++i) {r[lev[m]*n1 + i] = x1h(m,is+i);}
    auto same = [&](const int b) {
      return G.oh(b,0) == G.oh(m,0) && G.oh(b,1) == G.oh(m,1) && G.oh(b,2) == G.oh(m,2) &&
             G.oh(b,3) == G.oh(m,3);
    };
    col[m] = std::find_if(m1.begin(), m1.end(), same) - m1.begin();
    if (col[m] == static_cast<int>(m1.size())) {m1.push_back(m);}
    sh[m] = (col[m] - m)*nkj*n;
  }
  const int ncl = static_cast<int>(m1.size()), nc1 = ncl*nkj*n;
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, r.data(), vgd_nb1*n1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
#endif
  T.Ratios(r, lev, n1, is, x1h.extent_int(1), vgd_lg.dx2, sh, nc1);
  const int nk = static_cast<int>(T.lam.size());
  std::vector<char> use(ncl*nk, 0);   // (column, table)
  Kokkos::realloc(T.sh, nmb);
  Kokkos::realloc(T.mc, vgd_nb1, ncl);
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
  auto mh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_mrt.c);
  auto dh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_dir);
  Kokkos::realloc(T.ar, nc1);
  auto arh = Kokkos::create_mirror_view(T.ar);
  double worst = 0.0, mib = 0.0;
  int nwide = 0;
  int reach[2] = {0, 0};   // (the largest along theta, phi)
  for (int p = 0; p < 2; ++p) {
    auto Lh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_shl[p]);
    std::vector<int> L;   // (the first blocks' readers, by their columns' codes)
    for (int c = 0; c < vgd_shn[p]; ++c) {
      const int m = Lh(c)/(n*nkj);
      if (m1[col[m]] == m) {L.push_back(Lh(c) + sh[m]);}
    }
    const int nc = static_cast<int>(L.size());
    std::vector<int> st(nk*nc1 + 1, 0), of;   // (st: by table and code)
    std::vector<double> wv;
    std::vector<std::vector<int>> by(ncl*n);
    for (int c = 0; c < nc; ++c) {by[(L[c]/(n*nkj))*n + L[c] % n].push_back(c);}
    std::vector<std::vector<double>> row(nk*nc);   // (offset, w, mj, mk) per entry
    // (host threads: each takes the next (block, direction); a row is one thread's)
    std::atomic<int> next(0);
    std::mutex mtx;
    auto work = [&]() {
      std::vector<OvEnt> E;
      double wst = 0.0;
      int nwd = 0;
      int rch[2] = {0, 0};
      for (int b = next++; b < ncl*n; b = next++) {
        const int l = b/n, m = m1[l], d = b % n;
        Facets g(wb, nx2, nx3, G.x2a, G.x3a, G.dx2*G.oh(m,2), G.dx3*G.oh(m,3), G.oh(m,0),
                 G.oh(m,1));
        g.Dir(dh(d,0), dh(d,1), dh(d,2));
        for (const int c : by[b]) {
          const int t = (L[c]/n) % nkj, k = wb + t/nj, j = wb + t % nj;
          if ((mh(m,k,j,d) == 0) != (p == 0)) {continue;}   // (the list's widening)
          if (ScInward(static_cast<Real>(g.Mu(k,j))) != (p == 0)) {
            ScFatal("ray_foot: a reader's branch differs from the sweep's");
          }
          for (int a = 0; a < nk; ++a) {
            if (!use[l*nk + a]) {continue;}
            const Ldb rc = p ? T.lam[a] : 1.0, ru = p ? 1.0 : T.lam[a];
            Ldb A;
            Ldb sum = 1.0;
            if (T.lam[a] > 1.0) {
              sum = Row(g, g, k, j, p, rc, ru, E, A, nwd);
            } else {   // (the same shell: every cell from itself)
              Ldb ox, oy, ax, ay;
              g.Cen(k, j, rc, ox, oy);
              Mom(g.Tile(k, j, rc, ox, oy), A, ax, ay);
              E.assign(1, {0, k, j, 1.0, 0.0, 0.0});
            }
            arh(L[c]) = A/(rc*rc);
            wst = std::max(wst, static_cast<double>(std::fabs(sum - 1.0)));
            if (!(std::fabs(sum - 1.0) < 1.0e-12)) {
              std::cout << "ray_foot: reader of pass " << p << " d " << d
                        << " k " << k - wb
                        << " j " << j - wb << " mu " << g.Mu(k,j) << " cover " << sum
                        << std::endl;
              ScFatal("ray_foot: a reader is not covered (band too narrow?)");
            }
            std::vector<double> &R = row[a*nc + c];
            for (const OvEnt &e : E) {
              if (e.k < 1 || e.k > c3 - 2 || e.j < 1 || e.j > c2 - 2) {
                ScFatal("ray_foot: a donor's neighbour is beyond the band");
              }
              rch[0] = std::max(rch[0], std::abs(e.j - j));
              rch[1] = std::max(rch[1], std::abs(e.k - k));
              R.push_back((((static_cast<double>(e.t)*ncl + l)*c3 + e.k)*c2 + e.j)*n + d);
              R.insert(R.end(), {e.a, e.mj, e.mk});
            }
          }
        }
      }
      const std::lock_guard<std::mutex> lock(mtx);
      worst = std::max(worst, wst);
      nwide += nwd;
      for (int z = 0; z < 2; ++z) {reach[z] = std::max(reach[z], rch[z]);}
    };
    std::vector<std::thread> th(std::min(16U, std::max(1U,
                                         std::thread::hardware_concurrency())));
    for (std::thread &t : th) {t = std::thread(work);}
    for (std::thread &t : th) {t.join();}
    // the donors read, band cells as the reader's block sees them: (t, column, k, j, d)
    // order
    const size_t ntot = static_cast<size_t>(ncl)*c3*c2*n;
    std::vector<int> id(2*ntot, -1), dv;
    for (const auto &R : row) {
      for (size_t e = 0; e < R.size(); e += 4) {id[static_cast<size_t>(R[e])] = 0;}
    }
    for (int t = 0; t < 2; ++t) {
      for (size_t c = 0; c < ntot; ++c) {
        if (id[t*ntot + c] < 0) {continue;}
        id[t*ntot + c] = static_cast<int>(dv.size());
        dv.push_back(static_cast<int>(c));
        ++T.nd[p][t];
      }
    }
    for (int a = 0; a < nk*nc; ++a) {st[(a/nc)*nc1 + L[a % nc] + 1] = row[a].size()/4;}
    // (the one donor list against the largest that a single table would need)
    size_t big = 1;
    for (int a = 0; nk > 1 && a < nk; ++a) {
      std::vector<char> in(dv.size(), 0);
      for (int c = 0; c < nc; ++c) {
        const std::vector<double> &R = row[a*nc + c];
        for (size_t e = 0; e < R.size(); e += 4) {in[id[static_cast<size_t>(R[e])]] = 1;}
      }
      big = std::max(big, static_cast<size_t>(std::count(in.begin(), in.end(), 1)));
    }
    int64_t nall = 0;
    for (const int c : st) {nall += c;}
    if (nall > INT_MAX) {ScFatal("ray_foot: too many table entries for one rank");}
    for (size_t c = 1; c < st.size(); ++c) {st[c] += st[c-1];}
    const int ne = st.back();
    mib += (ne*28.0 + st.size()*4.0)/1048576.0;
    of.resize(ne);
    wv.resize(3*static_cast<size_t>(ne));
    for (int a = 0; a < nk*nc; ++a) {
      int o = st[(a/nc)*nc1 + L[a % nc]];
      for (size_t e = 0; e < row[a].size(); e += 4, ++o) {
        of[o] = id[static_cast<size_t>(row[a][e])];
        for (int z = 1; z < 4; ++z) {wv[3*static_cast<size_t>(o) + z - 1] = row[a][e+z];}
      }
      std::vector<double>().swap(row[a]);
    }
    try {
      Kokkos::realloc(T.st[p], st.size());
      Kokkos::realloc(T.of[p], ne);
      Kokkos::realloc(T.w[p], ne, 3);
    } catch (const std::exception &) {
      ScFatal("ray_foot: no memory for the overlap tables, " + std::to_string(nk)
              + " shell ratios, so far " + std::to_string(static_cast<int>(mib))
              + " MiB");
    }
    auto sh = Kokkos::create_mirror_view(T.st[p]);
    auto oh = Kokkos::create_mirror_view(T.of[p]);
    auto wh = Kokkos::create_mirror_view(T.w[p]);
    for (size_t c = 0; c < st.size(); ++c) {sh(c) = st[c];}
    for (int e = 0; e < ne; ++e) {
      oh(e) = of[e];
      for (int z = 0; z < 3; ++z) {wh(e,z) = wv[3*static_cast<size_t>(e)+z];}
    }
    Kokkos::deep_copy(T.st[p], sh);
    Kokkos::deep_copy(T.of[p], oh);
    Kokkos::deep_copy(T.w[p], wh);
    Kokkos::realloc(T.dl[p], dv.size());
    auto vh = Kokkos::create_mirror_view(T.dl[p]);
    for (size_t c = 0; c < dv.size(); ++c) {vh(c) = dv[c];}
    Kokkos::deep_copy(T.dl[p], vh);
    if (global_variable::my_rank == 0) {
      std::cout << "<rad_vet> ray_foot pass " << p << ": readers " << nc << " in "
                << ncl << " columns of blocks, donors "
                << static_cast<double>(ne)/nc/nk << " per reader and table, "
                << (ne*28.0 + st.size()*4.0)/1048576.0 << " MiB; donor cells "
                << T.nd[p][0] << " + turned " << T.nd[p][1] << " ("
                << ((nk > 1) ? static_cast<double>(dv.size())/big : 1.0)
                << " x the largest table's)" << std::endl;
    }
  }
  Kokkos::deep_copy(T.ar, arh);
  const int ndm = std::max(T.nd[0][0] + T.nd[0][1], T.nd[1][0] + T.nd[1][1]);
  Kokkos::realloc(T.q, ndm, 3);
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, &worst, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, &nwide, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, reach, 2, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
#endif
  if (global_variable::my_rank == 0) {
    std::cout << "<rad_vet> ray_foot = overlap: " << nk
              << " tables (" << (T.lat ? "lattice of" : "the shells' own")
              << " ratios; largest ratio - 1 " << T.lmx - 1.0 << "), " << mib
              << " MiB; cover before scaling " << worst
              << ", wide searches " << nwide << ", work arrays "
              << T.q.size()*8.0/1048576.0 << " MiB, built once in "
              << tbuild.seconds() << " s (inside the first sweep)" << std::endl;
  }
  // how much of each donor (class 0 inward, 1 outward) the stored rows take, without the
  // reads across the wedge's walls (other directions); ok: all of it.  With the readers
  // beyond the walls, which the mesh doesn't have, every donor must be taken in full
  const int N2 = pmy_pack->pmesh->mesh_indcs.nx2, N3 = pmy_pack->pmesh->mesh_indcs.nx3;
  const int ng = 2*N3*N2*n;
  Kokkos::realloc(T.cv, ng);
  const ScLG lg_ = vgd_lg;
  auto cv_ = T.cv;
  auto ar_ = T.ar;
  auto wl_ = vgd_wall;
  DvceArray1D<Real> ag("vet_foot_ag", ng);
  for (int p = 0; p < 2; ++p) {
    auto L_ = vgd_shl[p];
    auto st_ = T.st[p];
    auto na_ = T.na[p];
    auto sh_ = T.sh;
    const int i1 = p ? ie : is;   // (a shell with readers; the areas from level 0)
    par_for("vet_foot_area", DevExeSpace(), 0, vgd_shlv[p][1] - 1,
    KOKKOS_LAMBDA(const int c) {
      int d, m, k, j;
      ScShCode(L_(c), n, nkj, nj, 0, 0, d, m, k, j);
      const int r = L_(c) + na_(m,i1,0);
      if (st_(r+1) == st_(r)) {return;}
      ag(p*N3*N2*n + ((lg_.o(m,1) + k)*N2 + lg_.o(m,0) + j)*n + d) = ar_(L_(c) + sh_(m));
    });
  }
  DevExeSpace().fence();
  auto ah = Kokkos::create_mirror_view_and_copy(HostMemSpace(), ag);
  std::vector<double> area(ah.data(), ah.data() + ng);
  // (a donor counts if it is read in full at every ratio in use)
  std::vector<char> ok(ng, 1), any(ng, 1);
  const std::vector<char> none(ng, 0);
  std::vector<double> got(3*static_cast<size_t>(ng));   // (area, the slopes' moments)
  for (int a = 0; a < nk; ++a) {
    int lu = 0;   // (the lowest level along x1 that uses the table)
    while (lu < vgd_nb1 && !T.use[lu*nk + a]) {++lu;}
    if (lu == vgd_nb1) {continue;}
    for (int q = 0; q < 3; ++q) {
      Kokkos::deep_copy(cv_, 0.0);
      for (int p = 0; p < 2; ++p) {
        auto L_ = vgd_shl[p];
        auto st_ = T.st[p];
        auto of_ = T.of[p];
        auto D_ = T.dl[p];
        auto wt_ = T.w[p];
        auto sh_ = T.sh;
        const int n0 = T.nd[p][0];
        const Real l2 = p ? T.lam[a]*T.lam[a] : 1.0/(T.lam[a]*T.lam[a]);
        par_for("vet_foot_cover", DevExeSpace(), vgd_shlv[p][lu], vgd_shlv[p][lu+1] - 1,
        KOKKOS_LAMBDA(const int c) {
          const int m = L_(c)/(n*nkj), r = L_(c) + sh_(m);
          for (int e = st_(r + a*nc1); e < st_(r + a*nc1 + 1); ++e) {
            int d, l, k, j;
            ScShCode(D_(of_(e)), n, c3*c2, c2, 0, 0, d, l, k, j);
            if (wl_(m,k,j) != 0) {continue;}
            const bool t = (of_(e) >= n0);
            const int g = ((lg_.o(m,1) + k - wb)*N2 + lg_.o(m,0) + j - wb)*n + d;
            Kokkos::atomic_add(&cv_(((p == 1 && !t) ? N3*N2*n : 0) + g),
                               wt_(e,q)*ar_(r)*(t ? 1.0 : l2));
          }
        });
      }
      DevExeSpace().fence();
      auto ch = Kokkos::create_mirror_view_and_copy(HostMemSpace(), cv_);
      std::copy(ch.data(), ch.data() + ng, got.begin() + q*static_cast<size_t>(ng));
    }
    ScOvFull(G.dx2*G.dx3).Add(got, area, none, ok);
    if (global_variable::my_rank != 0) {std::fill(got.begin(), got.end(), 0.0);}
    if (T.lam[a] > 1.0) {
      ScOvBeyond(G, dh, n, nx2, nx3, wb, N2, N3, reach[0] + 1, reach[1] + 1, T.lam[a],
                 got);
    }
    ScOvFull full(G.dx2*G.dx3);
    full.Add(got, area, {}, any);
    full.End("table " + std::to_string(a));
  }
  auto ch = Kokkos::create_mirror_view(cv_);
  for (int g = 0; g < ng; ++g) {ch(g) = ok[g] ? 1.0 : 0.0;}
  if (T.check) {
    Kokkos::deep_copy(cv_, ch);
    T.H.assign(2*n1*vgd_nb1*4*n, 0.0);
  } else {
    T.ar = DvceArray1D<Real>();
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
  auto hl_ = vgd_hloc;
  auto mk_ = vgd_hx_mk;
  auto oc_ = vgd_hxb_oc;
  auto own_ = vgd_own;
  auto wl_ = vgd_wall;
  auto mp_ = vgd_map;
  auto m3_ = vgd_m3;
  auto lcv_ = vgd_lcv;
  const bool rw = (so < 0), wint = vgd_wint;
  const int lr = ir - indcs.is;
  const int n0 = T.nd[p][0];
  Kokkos::parallel_for("vet_foot_mark", Kokkos::RangePolicy<>(vgd_cur,
                       rw ? vgd_shlv[p][vgd_hlv] : 0,
                       rw ? vgd_shlv[p][vgd_hlv+1] : vgd_shn[p]),
  KOKKOS_LAMBDA(const int c) {
    const int m = L_(c)/(n*nkj);
    if (p == 1 && lr <= lcv_(m)) {return;}
    for (int z = 0; z < 2; ++z) {
    if (ov_.cf(m,ir,z) == 0.0) {continue;}   // (also a pass's first shell)
    const int r = L_(c) + ov_.na(m,ir,z);
    for (int e = ov_.st(r); e < ov_.st(r+1); ++e) {
    if ((ov_.of(e) >= n0) != (t == 1)) {continue;}
    int d, l, k, j;
    ScShCode(D_(ov_.of(e)), n, c3*c2, c2, 0, 0, d, l, k, j);
    for (int f = 0; f < 5; ++f) {
      const int kk = k + ((f == 1) ? -1 : (f == 2)), jj = j + ((f == 3) ? -1 : (f == 4));
      const int ek = (kk < wb) ? -1 : ((kk >= wb + nx3) ? 1 : 0);
      const int ej = (jj < wb) ? -1 : ((jj >= wb + nx2) ? 1 : 0);
      const int oo = 3*(ek + 1) + (ej + 1);
      if (rw) {
        if (oo == 4 || own_(m,kk,jj,0) >= 0) {continue;}
        const bool wf = (wl_(m,kk,jj) != 0);
        for (int y = 0; y < ((wf && wint) ? 3 : 1); ++y) {
          const int dq = !wf ? d : (wint ? m3_(m,kk,jj,d,y) : mp_(m,kk,jj,d));
          mk_(((m*n + dq)*c3 + kk)*c2 + jj) = stamp;
        }
        continue;
      }
      if (oo == 4 || hl_(8*m + ((oo < 4) ? oo : (oo - 1))) >= 0) {continue;}
      mk_(((m*n + d)*c3 + kk)*c2 + jj) = stamp;
      if (jj < wb - ws || jj >= wb + nx2 + ws || kk < wb - ws || kk >= wb + nx3 + ws) {
        Kokkos::atomic_add(&oc_(so), 1);
      }
    }
    }
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScOvFoot
//! \brief the donors' intensities and slopes of this pass's readers on shell i from shell
//! iu (summed in the sweep, ScOvK::Foot): the swept level, its first shell from the x1
//! ghost shell (ScX1Hand)

void RadiationVet::ScOvFoot(const bool inw, const int i, const int iu) {
  if (vgd_xff_now) {ScFatal("ray_foot = overlap: no fused two-set sweep");}
  ScOverlap &T = *vgd_ov;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, n = vgd_n, wb = vgd_w;
  const int nkj = nx2*nx3, nj = nx2, c2 = nx2 + 2*wb, c3 = nx3 + 2*wb;
  const bool raw_ = vgd_raw, wint = vgd_wint;
  auto own_ = vgd_own;
  auto hl_ = vgd_hloc;
  auto wl_ = vgd_wall;
  auto mp_ = vgd_map;
  auto m3_ = vgd_m3;
  auto w3_ = vgd_w3;
  auto mr_ = vgd_mrt;
  auto vi_ = vgd_i;
  const int p = inw ? 0 : 1, n0 = T.nd[p][0];
  auto q_ = T.q;
  auto D_ = T.dl[p];
  auto mc_ = T.mc;
  const int lv = vgd_hlv;
  // the donors' intensities and limited slopes; a band cell as the sweep's rd0 reads it
  // (the band copy holds the wall map already, the raw one does not): the same values on
  // every layout
  Kokkos::parallel_for("vet_foot_slope",
  Kokkos::RangePolicy<>(vgd_cur, 0, n0 + T.nd[p][1]),
  KOKKOS_LAMBDA(const int c) {
    int d, l, k, j;
    ScShCode(D_(c), n, c3*c2, c2, 0, 0, d, l, k, j);
    const int m = mc_(lv,l);   // (the column's block on this level)
    if (m < 0) {return;}
    const int s = (c < n0) ? iu : i;
    auto rd = [&](const int kk, const int jj) -> Real {
      const int ek = (kk < wb) ? -1 : ((kk >= wb + nx3) ? 1 : 0);
      const int ej = (jj < wb) ? -1 : ((jj >= wb + nx2) ? 1 : 0);
      if (ek == 0 && ej == 0) {return vi_(m,d,kk,jj,s);}
      const int oo = 3*(ek + 1) + (ej + 1);
      int ow = raw_ ? own_(m,kk,jj,0) : hl_(8*m + ((oo < 4) ? oo : (oo - 1)));
      if (ow < 0 && !raw_) {return vi_(m,d,kk,jj,s);}
      const bool rem = (ow < 0);
      const int kn = rem ? kk : (raw_ ? own_(m,kk,jj,1) : (kk - ek*nx3));
      const int jn = rem ? jj : (raw_ ? own_(m,kk,jj,2) : (jj - ej*nx2));
      if (rem) {ow = m;}
      if (wint && wl_(m,kk,jj) != 0) {
        Real v = 0.0;
        for (int z = 0; z < 3; ++z) {
          v += w3_(m,kk,jj,d,z)*vi_(ow,m3_(m,kk,jj,d,z),kn,jn,s);
        }
        return v;
      }
      return vi_(ow,(wl_(m,kk,jj) != 0) ? mp_(m,kk,jj,d) : d,kn,jn,s);
    };
    Real v[5];   // the cell, k -+ 1, j -+ 1
    if (k > wb && k < wb + nx3 - 1 && j > wb && j < wb + nx2 - 1) {
      int c3s;
      const int64_t b = vi_.Base(m, s, c3s) + d, sk = n, sj = sk*c3s;
      const Real *a = &vi_.d(b + sk*k + sj*j);
      v[0] = a[0]; v[1] = a[-sk]; v[2] = a[sk]; v[3] = a[-sj]; v[4] = a[sj];
    } else {
      for (int f = 0; f < 5; ++f) {
        v[f] = rd(k + ((f == 1) ? -1 : (f == 2)), j + ((f == 3) ? -1 : (f == 4)));
      }
    }
    const Real u = v[0];
    q_(c,0) = u;
    const int br = mr_.c(m,k,j,d);
    Real sj = 0.0, sk = 0.0;
    if (mr_.c(m,k-1,j,d) == br && mr_.c(m,k+1,j,d) == br && mr_.c(m,k,j-1,d) == br &&
        mr_.c(m,k,j+1,d) == br) {
      sk = 0.5*(v[2] - v[1]);
      sj = 0.5*(v[4] - v[3]);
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
    q_(c,1) = sj;
    q_(c,2) = sk;
  });
  if (!T.check) {return;}
  auto L_ = vgd_shl[p];
  auto st_ = T.st[p];
  auto of_ = T.of[p];
  auto wt_ = T.w[p];
  // the check.  Sums per direction: 0 given, 1 received, over the donors whose light
  // stays in the wedge; 2, 3 the same over all donors and reads (walls too).  Class 0
  // inward light of a shell (read by the shell below and by its own turned rays), 1
  // outward
  const int N2 = pmy_pack->pmesh->mesh_indcs.nx2, N3 = pmy_pack->pmesh->mesh_indcs.nx3;
  const int is = indcs.is - vgd_hlv*indcs.nx1, n1 = indcs.nx1*vgd_nb1, ng = N3*N2*n;
  const ScLG lg_ = vgd_lg;
  auto cv_ = T.cv;
  auto ar_ = T.ar;
  auto sh_ = T.sh;
  DvceArray2D<Real> B("vet_foot_b", 6, n);
  auto x1v = pmy_pack->pcoord->x1v;
  Real mn = 0.0;
  const ScOvK ov_ = T.Get(p);
  Kokkos::parallel_reduce("vet_foot_ck", Kokkos::RangePolicy<>(vgd_cur,
                          vgd_shlv[p][vgd_hlv], vgd_shlv[p][vgd_hlv+1]),
  KOKKOS_LAMBDA(const int c, Real &v) {
    int d, m, k, j;
    ScShCode(L_(c), n, nkj, nj, wb, wb, d, m, k, j);
    const int r0 = L_(c) + ov_.na(m,i,0);
    if (st_(r0+1) == st_(r0)) {return;}
    const Real ru = x1v(m,iu), r = x1v(m,i), A = ar_(L_(c) + sh_(m));
    const Real g = ru*ru*A*vi_(m,d,k,j,iu);
    Kokkos::atomic_add(&B(2,d), g);
    if (cv_(p*ng + ((lg_.o(m,1) + k - wb)*N2 + lg_.o(m,0) + j - wb)*n + d) > 0.5) {
      Kokkos::atomic_add(&B(0,d), g);
    }
    Real x = 0.0;
    for (int z = 0; z < ((ov_.cf(m,i,1) != 0.0) ? 2 : 1); ++z) {
    const int rz = L_(c) + ov_.na(m,i,z);
    for (int e = st_(rz); e < st_(rz+1); ++e) {
      const int o = of_(e), t = (o >= n0);
      Real y = wt_(e,0)*q_(o,0);
      y += wt_(e,1)*q_(o,1) + wt_(e,2)*q_(o,2);
      y *= ov_.cf(m,i,z);
      x += y;
      y *= r*r*A;
      int dd, l, kk, jj;
      ScShCode(D_(o), n, c3*c2, c2, 0, 0, dd, l, kk, jj);
      Kokkos::atomic_add(&B(3 + 2*t,d), y);
      const int gc = ((lg_.o(m,1) + kk - wb)*N2 + lg_.o(m,0) + jj - wb)*n + d;
      if (wl_(m,kk,jj) == 0 && cv_(((p == 1 && !t) ? ng : 0) + gc) > 0.5) {
        Kokkos::atomic_add(&B(1 + 3*t,d), y);
      }
    }
    }
    v = fmin(v, x);
  }, Kokkos::Min<Real>(mn));
  auto Bh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), B);
  auto at = [&](const int cl, const int sh, const int a, const int d) -> double & {
    return T.H[((cl*n1 + sh - is)*4 + a)*n + d];
  };
  T.mn = fmin(T.mn, mn);
  for (int d = 0; d < n; ++d) {
    for (int a = 0; a < 4; ++a) {at(p,iu,a,d) = Bh(a,d);}   // (turned light: below)
    if (p == 1) {
      at(0,i,1,d) += Bh(4,d);
      at(0,i,3,d) += Bh(5,d);
    }
  }
  if (p == 0 || i - is != n1 - 1) {return;}
  std::vector<double> S = T.H;
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(T.H.data(), S.data(), static_cast<int>(S.size()), MPI_DOUBLE, MPI_SUM,
                MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, &T.mn, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
#endif
  if (global_variable::my_rank != 0) {return;}
  auto dh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_dir);
  double wd[2] = {0.0, 0.0}, ws[2] = {0.0, 0.0}, wl = 0.0, sh[2] = {0.0, 0.0};
  int np = 0;
  for (int l = vray_icut + 1; l < n1 - 1; ++l) {
    double dl = 0.0, lt = 0.0;
    for (int cl = 0; cl < 2; ++cl) {
      double s[4] = {0.0, 0.0, 0.0, 0.0};
      for (int d = 0; d < n; ++d) {
        const double *b = &S[((cl*n1 + l)*4)*n + d];
        for (int a = 0; a < 4; ++a) {s[a] += dh(d,3)*b[a*n];}
        if (b[0] > 0.0) {wd[cl] = fmax(wd[cl], fabs(b[n]/b[0] - 1.0)); ++np;}
      }
      ws[cl] = fmax(ws[cl], fabs(s[3]/s[2] - 1.0));
      sh[cl] += s[0]/s[2]/(n1 - 2 - vray_icut);
      dl += (cl ? 1.0 : -1.0)*(s[3] - s[2]);
      lt += (cl ? 1.0 : -1.0)*s[2];
    }
    wl = fmax(wl, fabs(dl/lt));
  }
  std::cout << "CLEAN FOOT light per (shell, direction) in | out " << wd[0] << " | "
            << wd[1] << " (" << np << " pairs, " << sh[0] << " | " << sh[1]
            << " of the light; the rest crosses a wedge wall); all directions with the "
            << "walls " << ws[0] << " | " << ws[1] << ", net L " << wl
            << "; min I before the guard (all sweeps) " << T.mn << std::endl;
}

}  // namespace radvet
