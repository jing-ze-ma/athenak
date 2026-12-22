//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_tables.cpp
//! \brief curved-mesh rays: wall maps and branch tables of a (rotated) direction set.
//!
//!  called from: rad_vet_restart.cpp, rays/sc_build.cpp,
//!    rays/sc_setup.cpp, rays/sc_sph_sweep.cpp
//!  calls into: rays/sc_cs_setup.cpp, rays/sc_directions.cpp

#include <math.h>

#include <algorithm>
#include <array>
#include <chrono>  // NOLINT(build/c++11)
#include <cmath>
#include <iostream>
#include <map>
#include <string>
#include <thread>  // NOLINT(build/c++11)
#include <utility>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "bvals/bvals.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"
#include "rad_vet/closure/rays/sc_halo.hpp"
#include "rad_vet/closure/rays/sc_overlap.hpp"
#include "rad_vet/closure/rays/sc_wall_table.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void ScTop3
//! \brief keep the three largest dd (b3, descending) and their directions r3 of the set
//! d.  Equal dd (to round-off: two set directions equally near) go by the larger n_x,
//! then n_y, not by the index: the same choice at both theta walls of a wedge symmetric
//! about the equator, whose mirror keeps n_x and n_y (the index order does not)

static void ScTop3(const std::vector<double> &d, const double dd, const int r,
                   double b3[3], int r3[3]) {
  auto ahead = [&](const int t) {
    if (std::fabs(dd - b3[t]) > 1.0e-14) {return dd > b3[t];}
    const int q = r3[t];
    return (d[4*r] != d[4*q]) ? (d[4*r] > d[4*q]) : (d[4*r+1] > d[4*q+1]);
  };
  if (ahead(0)) {
    b3[2] = b3[1]; r3[2] = r3[1]; b3[1] = b3[0]; r3[1] = r3[0];
    b3[0] = dd; r3[0] = r;
  } else if (ahead(1)) {
    b3[2] = b3[1]; r3[2] = r3[1]; b3[1] = dd; r3[1] = r;
  } else if (ahead(2)) {
    b3[2] = dd; r3[2] = r;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void ScBary3
//! \brief weights w3 of m = (mx, my, mz) on the directions r3: barycentric (Cramer)
//! when all >= 0, else inverse-angle from their cosines b3

static void ScBary3(const std::vector<double> &d, const double mx, const double my,
                    const double mz, const int r3[3], const double b3[3], double w3[3]) {
  const double *u = &d[4*r3[0]], *v = &d[4*r3[1]], *x = &d[4*r3[2]];
  auto det3 = [](const double *a, const double *b, const double *c) {
    return a[0]*(b[1]*c[2] - b[2]*c[1]) - a[1]*(b[0]*c[2] - b[2]*c[0])
           + a[2]*(b[0]*c[1] - b[1]*c[0]);
  };
  const double mv[3] = {mx, my, mz};
  const double dt0 = det3(u, v, x);
  bool ok = std::fabs(dt0) > 1.0e-12;
  double ww[3] = {0.0, 0.0, 0.0};
  if (ok) {
    ww[0] = det3(mv, v, x)/dt0;
    ww[1] = det3(u, mv, x)/dt0;
    ww[2] = det3(u, v, mv)/dt0;
    ok = (ww[0] >= -1.0e-12) && (ww[1] >= -1.0e-12) && (ww[2] >= -1.0e-12);
  }
  if (!ok) {
    for (int t = 0; t < 3; ++t) {
      ww[t] = 1.0/std::max(std::acos(std::min(b3[t], 1.0)), 1.0e-9);
    }
  }
  const double ws = std::max(ww[0], 0.0) + std::max(ww[1], 0.0) + std::max(ww[2], 0.0);
  for (int t = 0; t < 3; ++t) {w3[t] = std::max(ww[t], 0.0)/ws;}
}

//----------------------------------------------------------------------------------------
//! \fn static void ScMirPick
//! \brief vet_gd_theta_wall = mirror: set directions standing in for direction m at a
//! cell with radial unit vector (rx, ry, rz): an exact match, else the nearest of m's
//! branch (sign of m . r_hat); with wint the 3 nearest, barycentric weights when all
//! >= 0, else inverse-angle (vet_gd_wall_interp's rule)

static void ScMirPick(const std::vector<double> &d, const int n, const double mx,
                      const double my, const double mz, const double rx,
                      const double ry, const double rz, const bool wint, int r3[3],
                      double w3[3], const bool ronly = false,
                      const char *don = nullptr, const bool tin = false) {
  // (don: the donors' branches given, tin the target's)
  const bool in = (don != nullptr) ? tin : ScInward(mx*rx + my*ry + mz*rz);
  auto dn = [&](const int r) {
    return (don != nullptr) ? (don[r] != 0)
                            : ScInward(d[4*r]*rx + d[4*r+1]*ry + d[4*r+2]*rz);
  };
  double b3[3] = {-2.0, -2.0, -2.0};
  int best = 0;
  double bd = -2.0;
  r3[0] = r3[1] = r3[2] = 0;
  for (int r = 0; r < n; ++r) {
    const double dd = mx*d[4*r] + my*d[4*r+1] + mz*d[4*r+2];
    if (dd > bd) {bd = dd; best = r;}
    if (dn(r) != in) {continue;}
    ScTop3(d, dd, r, b3, r3);
  }
  w3[0] = 1.0;
  w3[1] = w3[2] = 0.0;
  if (bd > 1.0 - 1.0e-12) {r3[0] = r3[1] = r3[2] = best; return;}
  if (b3[0] <= -2.0) {r3[0] = r3[1] = r3[2] = best; return;}
  if (!wint || b3[2] <= -2.0) {r3[1] = r3[2] = r3[0]; return;}
  // m on a ring of the set (same n_z): linear in azimuth between the two bracketing
  // ring directions (n_z kept exactly)
  {
    int ra = -1, rb = -1;
    double da = -2.0, db = -2.0;
    for (int r = 0; r < n; ++r) {
      if (std::fabs(d[4*r+2] - mz) > 1.0e-10) {continue;}
      if (dn(r) != in) {continue;}
      const double dd = mx*d[4*r] + my*d[4*r+1] + mz*d[4*r+2];
      if (dd > da) {
        rb = ra; db = da; ra = r; da = dd;
      } else if (dd > db) {
        rb = r; db = dd;
      }
    }
    if (ra >= 0 && rb >= 0) {
      const double pt = std::atan2(my, mx);
      auto dang = [pt](const double x, const double y) {
        double a = std::atan2(y, x) - pt;
        a -= 2.0*M_PI*std::floor((a + M_PI)/(2.0*M_PI));
        return a;
      };
      const double aa = dang(d[4*ra], d[4*ra+1]), ab = dang(d[4*rb], d[4*rb+1]);
      if (aa*ab <= 0.0 && std::fabs(aa - ab) > 1.0e-12) {   // bracketing pair
        r3[0] = ra; r3[1] = rb; r3[2] = ra;
        w3[0] = std::fabs(ab)/std::fabs(aa - ab);
        w3[1] = 1.0 - w3[0];
        w3[2] = 0.0;
        return;
      }
    }
    // ronly (vet_gd_wall_sym): no bracketing pair -> the nearest same-branch ring
    // direction alone (paired under both mirrors)
    if (ronly && ra >= 0) {r3[0] = r3[1] = r3[2] = ra; return;}
  }
  ScBary3(d, mx, my, mz, r3, b3, w3);
}

//----------------------------------------------------------------------------------------
//! \fn static void ScWallPick
//! \brief vet_gd_wall_interp: direction m = (mx, my, mz) at the image cell (radial unit
//! vector r) from its 3 nearest set directions of the branch in (barycentric when all >=
//! 0, else inverse-angle, sum 1); an exact match keeps the single direction.  ring: a phi
//! wall, linear in azimuth on m's ring (ScMirPick: positive, mirror-paired).  don: the
//! donors' branches given (a wall point shared by many cells), else from r

static void ScWallPick(const std::vector<double> &d, const int n, const double mx,
                       const double my, const double mz, const double rx, const double ry,
                       const double rz, const bool in, const bool ring, int r3[3],
                       double w3[3], const char *don = nullptr) {
  if (ring) {
    ScMirPick(d, n, mx, my, mz, rx, ry, rz, true, r3, w3, true, don, in);
    return;
  }
  int best = 0;
  double bd = -2.0, b3[3] = {-2.0, -2.0, -2.0};
  for (int r = 0; r < n; ++r) {
    const double dd = mx*d[4*r] + my*d[4*r+1] + mz*d[4*r+2];
    if (dd > bd) {bd = dd; best = r;}
  }
  r3[0] = r3[1] = r3[2] = best;
  w3[0] = 1.0;
  w3[1] = w3[2] = 0.0;
  if (bd > 1.0 - 1.0e-12) {return;}
  for (int r = 0; r < n; ++r) {
    const bool dn = (don != nullptr) ? (don[r] != 0)
                                     : ScInward(d[4*r]*rx + d[4*r+1]*ry + d[4*r+2]*rz);
    if (dn != in) {continue;}
    ScTop3(d, mx*d[4*r] + my*d[4*r+1] + mz*d[4*r+2], r, b3, r3);
  }
  if (b3[2] > -2.0) {
    ScBary3(d, mx, my, mz, r3, b3, w3);
  } else {
    r3[0] = r3[1] = r3[2] = best;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScTabCompute
//! \brief host part of ScTables for angle alpha (rotated set, wall maps, branch
//! tables) into the pinned host buffers vgd_tabh; touches nothing else (safe on the
//! prefetch thread). nthr: host threads over (m, k) columns (result independent).

void RadiationVet::ScTabCompute(const Real alpha, const int nthr) {
  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack;
  const int c2 = indcs.nx2 + 2*vgd_w;
  const int c3 = indcs.nx3 + 2*vgd_w;
  const int n = vgd_n;
  ScTabHost &H = vgd_tabh;
  std::vector<double> d = ScRotate(alpha);
  auto &d_h = H.dir;
  for (int q = 0; q < n; ++q) {
    for (int c = 0; c < 4; ++c) {d_h(q,c) = d[4*q+c];}
  }
  if (vgd_csg) {   // no walls; the branch of every band cell
    ScCsTab(d);
    H.alpha = alpha;
    return;
  }
  if (vgd_slab == 1) {
    // Cartesian slab: a periodic image is a translation (no wall, identity map) and the
    // branch n . r_hat is n_1 everywhere; band cells beyond a vacuum x2 (x3) face of the
    // mesh: flag 8 + 1 (x2) + 2 (x3)
    for (int m = 0; m < nmb; ++m) {
      const LogicalLocation &ll = pm->lloc_eachmb[pmy_pack->gids + m];
      const int f = pm->LayF(ll.lx1);   // (a layered mesh: the row's own cell counts)
      const int n3 = pm->mesh_indcs.nx3/(pm->three_d ? f : 1), n2 = pm->mesh_indcs.nx2/f;
      for (int k = 0; k < c3; ++k) {
        const int gk = ll.lx3*indcs.nx3 + k - vgd_w;
        const int o3 = (vet_x3open && (gk < 0 || gk >= n3)) ? 2 : 0;
        for (int j = 0; j < c2; ++j) {
          const int gj = ll.lx2*indcs.nx2 + j - vgd_w;
          const int o2 = (vet_x2open && (gj < 0 || gj >= n2)) ? 1 : 0;
          H.w(m,k,j) = (o2 + o3 > 0) ? 8 + o2 + o3 : 0;
          for (int q = 0; q < n; ++q) {
            H.mp(m,k,j,q) = q;
            H.mr(m,k,j,q) = d[4*q];
          }
        }
      }
    }
    H.alpha = alpha;
    H.nwall = H.nexact = H.nmap = H.nphx = H.nthx = 0;
    return;
  }
  // wall maps: lateral ghost cells outside the mesh in theta or phi hold the other
  // side's intensities; new(d) = old(map(d)), map = nearest set direction to M n_d
  auto &w_h = H.w;
  auto &mp_h = H.mp;
  const bool wint = vgd_wint;
  auto &m3_h = H.m3;
  auto &w3_h = H.w3;
  std::vector<double> &mt_v = H.mt;
  mt_v.assign(wint ? static_cast<size_t>(nmb)*c3*c2*n : 0, 0.0);
  auto mt_h = [&](int m, int k, int j, int q) -> double & {
    return mt_v[((static_cast<size_t>(m)*c3 + k)*c2 + j)*n + q];
  };
  // positions of the wall maps and branch tables: the face MIDPOINTS (x2v is the
  // volume centroid on sp; the periodic image of a midpoint is exact)
  auto &mbs = pmy_pack->pmb->mb_size;
  const int jsg = vgd_w, ksg = vgd_w;   // the band-index origin of the active cells
  auto x2_h = [&](const int m, const int j) {
    // stretched theta / full sphere: the node table (sph2.inc)
    if (vgd_sth) {return static_cast<Real>(vgd_thn_h[static_cast<size_t>(m)*c2 + j]);}
    return vgd_lg.ThH(mbs, m, j, jsg);
  };
  // full sphere: rows beyond a pole are the same points (extended chart), not a
  // periodic image: no theta wall
  const bool thwrap = !vgd_pol;
  auto x3_h = [&](const int m, const int k) {
    // vet_gd_band_global: the band column's phi from the global index
    if (vgd_gband) {return static_cast<Real>(vgd_phc_h[static_cast<size_t>(m)*c3 + k]);}
    return vgd_lg.PhH(mbs, m, k, ksg);
  };
  const double t0 = pm->mesh_size.x2min, t1 = pm->mesh_size.x2max;
  // (the overlap foot, nx3 = 1: the cell's own column of the rays' phi lattice, ScInit)
  const bool ax = !pm->three_d && vgd_lg.on && vgd_slab != 1;
  const double p0 = ax ? vgd_lg.x3a : pm->mesh_size.x3min;
  const double p1 = ax ? (vgd_lg.x3a + vgd_lg.dx3) : pm->mesh_size.x3max;
  int nwall = 0, nexact = 0, nmap = 0, nphx = 0, nthx = 0;
  // the cells whose map turns directions off the set (ScWallFlux), and the old rows'
  // places past the third
  std::vector<char> inx(wint ? static_cast<size_t>(nmb)*c3*c2 : 0, 0);
  const int nt3 = wint ? vgd_m3.nt : 3;
  auto rest = [&](const int m, const int k, const int j, const int q) {
    for (int t = 3; t < nt3; ++t) {
      m3_h(m,k,j,q,t) = m3_h(m,k,j,q,0);
      w3_h(m,k,j,q,t) = 0.0;
    }
  };
  // the (m, k) columns are independent: host threads over them (bitwise identical to
  // the serial loop; each thread keeps its own counters)
  auto column = [&](const int m, const int k, int &nwall, int &nexact, int &nmap,
                    int &nphx, int &nthx) {
    {
      for (int j = 0; j < c2; ++j) {
        const double th = x2_h(m,j), ph = x3_h(m,k);
        double thw = th, phw = ph;
        while (thwrap && thw < t0) {thw += t1 - t0;}
        while (thwrap && thw > t1) {thw -= t1 - t0;}
        while (phw < p0) {phw += p1 - p0;}
        while (phw > p1) {phw -= p1 - p0;}
        // (the overlap foot on a full sphere: phi closes, no image)
        const bool wall = (thw != th) || (phw != ph && !vgd_pol);
        w_h(m,k,j) = wall ? 1 : 0;
        for (int q = 0; q < n; ++q) {mp_h(m,k,j,q) = q;}
        if (!wall) {continue;}
        ++nwall;
        const double st = std::sin(th), ct = std::cos(th);
        const double sp = std::sin(ph), cp = std::cos(ph);
        const double sw = std::sin(thw), cw = std::cos(thw);
        const double spw = std::sin(phw), cpw = std::cos(phw);
        for (int q = 0; q < n; ++q) {
          const double nx = d[4*q], ny = d[4*q+1], nz = d[4*q+2];
          const double a = nx*st*cp + ny*st*sp + nz*ct;
          const double b = nx*ct*cp + ny*ct*sp - nz*st;
          const double c = -nx*sp + ny*cp;
          const double mx = a*sw*cpw + b*cw*cpw - c*spw;
          const double my = a*sw*spw + b*cw*spw + c*cpw;
          const double mz = a*cw - b*sw;
          int best = 0;
          double bd = -2.0;
          for (int r = 0; r < n; ++r) {
            const double dd = mx*d[4*r] + my*d[4*r+1] + mz*d[4*r+2];
            if (dd > bd) {bd = dd; best = r;}
          }
          mp_h(m,k,j,q) = best;
          ++nmap;
          // vet_gd_band_global copies without re-indexing: exact = identity
          if (bd > 1.0 - 1.0e-12 && (!vgd_gband || best == q)) {
            ++nexact;
          } else if (thw == th) {
            ++nphx;   // a phi-only image the set does not map onto itself
          } else if (phw == ph) {
            ++nthx;   // a theta-only image (a turn about phi_hat: never exact)
          }
          if (wint) {
            // (vet_gd_wall_sym, phi wall: linear in azimuth on n_q's ring)
            const double mt = nx*st*cp + ny*st*sp + nz*ct;   // target branch n.r_hat
            int r3[3];
            double w3[3];
            ScWallPick(d, n, mx, my, mz, sw*cpw, sw*spw, cw, ScInward(mt),
                       vgd_wsym && thw == th, r3, w3);
            for (int t = 0; t < 3; ++t) {
              m3_h(m,k,j,q,t) = r3[t];
              w3_h(m,k,j,q,t) = w3[t];
            }
            rest(m, k, j, q);
            if (!(bd > 1.0 - 1.0e-12)) {inx[(static_cast<size_t>(m)*c3 + k)*c2 + j] = 1;}
            mt_h(m,k,j,q) = mt;
          }
        }
      }
    }
  };
  {
    const int ncol = nmb*c3;
    const int hwc = static_cast<int>(std::thread::hardware_concurrency());
    const int nth = std::max(1, std::min(hwc, std::min(nthr, ncol)));
    std::vector<std::array<int, 5>> cnt(nth, {0, 0, 0, 0, 0});
    std::vector<std::thread> pool;
    for (int t = 0; t < nth; ++t) {
      pool.emplace_back([&, t]() {
        for (int c = t; c < ncol; c += nth) {
          column(c/c3, c % c3, cnt[t][0], cnt[t][1], cnt[t][2], cnt[t][3],
                 cnt[t][4]);
        }
      });
    }
    for (auto &th : pool) {th.join();}
    for (int t = 0; t < nth; ++t) {
      nwall += cnt[t][0];
      nexact += cnt[t][1];
      nmap += cnt[t][2];
      nphx += cnt[t][3];
      nthx += cnt[t][4];
    }
  }
  // branch of every stored value: n . r_hat of the direction stored at a lateral cell
  // (for a wall ghost the mapped one, at the source position)
  auto &mr_h = H.mr;
  for (int m = 0; m < nmb; ++m) {
    for (int k = 0; k < c3; ++k) {
      for (int j = 0; j < c2; ++j) {
        double th = x2_h(m,j), ph = x3_h(m,k);
        if (thwrap && th < t0) {th += (t1 - t0);}
        if (thwrap && th > t1) {th -= (t1 - t0);}
        while (ph < p0) {ph += p1 - p0;}
        while (ph > p1) {ph -= p1 - p0;}
        const double st = std::sin(th), ct = std::cos(th);
        const double sp = std::sin(ph), cp = std::cos(ph);
        for (int q = 0; q < n; ++q) {
          const int r = mp_h(m,k,j,q);
          mr_h(m,k,j,q) = d[4*r]*st*cp + d[4*r+1]*st*sp + d[4*r+2]*ct;
          // interpolated wall ghost: the branch of the target direction (sources were
          // chosen on it)
          if (wint && w_h(m,k,j) != 0) {mr_h(m,k,j,q) = mt_h(m,k,j,q);}
        }
      }
    }
  }
  if (vgd_thmir) {
    // vet_gd_theta_wall = mirror: theta ghost rows (every k, phi unwrapped) read the
    // mirror row; their direction tables and branch (the target's: the local
    // reflection keeps n . r_hat)
    const int wb = vgd_w, nx2 = indcs.nx2;
    for (int m = 0; m < nmb; ++m) {
      for (int k = 0; k < c3; ++k) {
        const double ph = x3_h(m,k);
        const double sp = std::sin(ph), cp = std::cos(ph);
        for (int sd = 0; sd < 2; ++sd) {
          for (int g = 0; g < wb; ++g) {
            const int j = (sd == 1) ? (wb + nx2 + g) : (wb - 1 - g);
            const int jm = ScMirRow(g, sd == 1, wb, nx2);
            const double sb = ((g/nx2) % 2 == 0) ? -1.0 : 1.0;   // even: no flip
            const double th = x2_h(m,j), thm = x2_h(m,jm);
            const double st = std::sin(th), ct = std::cos(th);
            const double sw = std::sin(thm), cw = std::cos(thm);
            const double rx = sw*cp, ry = sw*sp, rz = cw;
            w_h(m,k,j) = 2;
            for (int q = 0; q < n; ++q) {
              const double nx = d[4*q], ny = d[4*q+1], nz = d[4*q+2];
              const double a = nx*st*cp + ny*st*sp + nz*ct;
              const double b = nx*ct*cp + ny*ct*sp - nz*st;
              const double c = -nx*sp + ny*cp;
              // (a, -b, c) in the mirror cell's frame
              const double mx = a*sw*cp + sb*b*cw*cp - c*sp;
              const double my = a*sw*sp + sb*b*cw*sp + c*cp;
              const double mz = a*cw - sb*b*sw;
              int r3[3];
              double w3[3];
              ScMirPick(d, n, mx, my, mz, rx, ry, rz, wint, r3, w3);
              // the theta ghost's own wall tables (flag 2 = mirror): one direction, or 3
              // with weights (wint)
              mp_h(m,k,j,q) = r3[0];
              if (wint) {
                for (int t = 0; t < 3; ++t) {
                  m3_h(m,k,j,q,t) = r3[t];
                  w3_h(m,k,j,q,t) = w3[t];
                }
                rest(m, k, j, q);
                if (w3[0] < 1.0) {inx[(static_cast<size_t>(m)*c3 + k)*c2 + j] = 2;}
              }
              // without wint the branch of the value read (r3[0] in the mirror row),
              // else a band corner would read that pass's other, unswept branch
              mr_h(m,k,j,q) = wint ? a : mr_h(m,k,jm,r3[0]);
            }
          }
        }
      }
    }
  }
  if (vgd_thvac) {
    // vet_gd_theta_wall = vacuum (flag 3): theta ghost rows beyond a physical wall; only
    // the flag changes. The periodic maps stay for the twin (which
    // continues the uniform shell state beyond the wall) and its periodic halo reads
    const int wb = vgd_w, nx2 = indcs.nx2;
    for (int m = 0; m < nmb; ++m) {
      for (int k = 0; k < c3; ++k) {
        for (int sd = 0; sd < 2; ++sd) {
          for (int g = 0; g < wb; ++g) {
            const int j = (sd == 1) ? (wb + nx2 + g) : (wb - 1 - g);
            const double th = x2_h(m,j);
            if (th < t0 || th > t1) {w_h(m,k,j) = 3;}   // not an interior boundary
          }
        }
      }
    }
  }
  if (wint && vgd_wfx) {ScWallFlux(d, inx, nthr);}
  if (vgd_jlx) {
    // ray_jiang_lean: local-frame components; a periodic seam joins two cells whose own
    // frames carry the same light (identity map) and the branch is the local mu itself
    // (the wall flags w stay: which band columns are wall ghosts)
    // the full sphere: a row beyond a pole (extended chart, theta < 0 or > pi) holds the
    // partner cell (pi - ... , phi + pi), whose e_theta, e_phi are minus the chart's: the
    // chart's index q is the partner's pq(q), (mu, mu_t, mu_p) -> (mu, -mu_t, -mu_p) (a
    // turn by pi about e_r; an exact permutation of a set symmetric under it, else FATAL).
    // Flag 1 there: every reader applies the map at a wall cell (rd0, ScOvRd)
    std::vector<int> pq;
    if (vgd_pol) {
      pq.assign(n, -1);
      for (int q = 0; q < n; ++q) {
        for (int r = 0; r < n && pq[q] < 0; ++r) {
          if (std::fabs(d[4*r] - d[4*q]) < 1.0e-12 &&
              std::fabs(d[4*r+1] + d[4*q+1]) < 1.0e-12 &&
              std::fabs(d[4*r+2] + d[4*q+2]) < 1.0e-12 &&
              std::fabs(d[4*r+3] - d[4*q+3]) <= 1.0e-12*d[4*q+3]) {pq[q] = r;}
        }
        if (pq[q] < 0) {
          ScFatal("ray_jiang_lean on the full sphere: the direction set is not symmetric"
                  " under the pole's turn (mu_t, mu_p) -> (-mu_t, -mu_p)");
        }
      }
    }
    for (int m = 0; m < nmb; ++m) {
      for (int k = 0; k < c3; ++k) {
        for (int j = 0; j < c2; ++j) {
          const double th = x2_h(m,j);
          const bool beyond = vgd_pol && (th < t0 || th > t1);
          if (beyond) {w_h(m,k,j) = 1;}
          for (int q = 0; q < n; ++q) {
            mp_h(m,k,j,q) = static_cast<int16_t>(beyond ? pq[q] : q);
            mr_h(m,k,j,q) = d[4*q];
          }
        }
      }
    }
    nexact = nmap;
    nphx = nthx = 0;
  }
  H.alpha = alpha;
  H.nwall = nwall;
  H.nexact = nexact;
  H.nmap = nmap;
  H.nphx = nphx;
  H.nthx = nthx;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScWallFlux
//! \brief the wall cells whose map turns directions off the set (inx: 1 periodic, 2 a
//! mirror theta wall): the rows of ScWallWeights in place of the 3 nearest.  The weights
//! depend on the wall point, the turn and the radial branches alone, so a wall's ghost
//! rows share them; a corner takes its theta wall's.

void RadiationVet::ScWallFlux(const std::vector<double> &d, const std::vector<char> &inx,
                              const int nthr) {
  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  auto &mbs = pmy_pack->pmb->mb_size;
  ScTabHost &H = vgd_tabh;
  const int nmb = pmy_pack->nmb_thispack, n = vgd_n, nt = vgd_m3.nt;
  const int wb = vgd_w, nx2 = indcs.nx2, c2 = nx2 + 2*wb, c3 = indcs.nx3 + 2*wb;
  const bool ax = !pm->three_d && vgd_lg.on && vgd_slab != 1;
  const double t0 = pm->mesh_size.x2min, t1 = pm->mesh_size.x2max;
  const double p0 = ax ? vgd_lg.x3a : pm->mesh_size.x3min;
  const double p1 = ax ? (vgd_lg.x3a + vgd_lg.dx3) : pm->mesh_size.x3max;
  auto thp = [&](const int m, const int j) -> double {
    return vgd_sth ? vgd_thn_h[static_cast<size_t>(m)*c2 + j] : vgd_lg.ThH(mbs, m, j, wb);
  };
  std::vector<ScWallJob> job;
  std::map<std::string, int> key;
  std::vector<int> id(inx.size(), -1);
  // the job of a ghost at (th, ph) whose image cell is at theta thi (flip: a mirror)
  auto add = [&](const double th, const double ph, const double thi, const bool flip,
                 const double dt, const double dp) -> int {
    ScWallJob u;
    u.flip = flip;
    u.dt = dt;
    u.dp = dp;
    u.phi = !flip && dt == 0.0;
    u.th = u.phi ? th : ((th < 0.5*(t0 + t1)) ? t0 : t1);
    u.ph = u.phi ? ((ph < p0) ? p0 : p1) : ph;
    u.br.resize(2*n);
    for (int s = 0; s < 2; ++s) {
      const double t = s ? thi : th, p = s ? (ph + dp) : ph;
      const double x = std::sin(t)*std::cos(p), y = std::sin(t)*std::sin(p);
      for (int q = 0; q < n; ++q) {
        u.br[s*n + q] = ScInward(d[4*q]*x + d[4*q+1]*y + d[4*q+2]*std::cos(t)) ? 1 : 0;
      }
    }
    const double g[4] = {u.th, u.ph, u.dt, u.dp};
    std::string ky(reinterpret_cast<const char *>(g), sizeof(g));
    ky += static_cast<char>(u.flip + 2*u.phi);
    ky += u.br;
    const auto it = key.emplace(ky, static_cast<int>(job.size()));
    if (it.second) {
      // and the rows of the 3 nearest, for the readers that graze: at the wall point, not
      // at this cell, the first of many that share the job (which one depends on the
      // blocks of this rank)
      u.r3.resize(3*n);
      u.w3.resize(3*n);
      const double st = std::sin(u.th), ct = std::cos(u.th), sp = std::sin(u.ph);
      const double cp = std::cos(u.ph), tw = u.th + dt;
      const double sw = std::sin(tw), cw = std::cos(tw);
      const double spw = std::sin(u.ph + dp), cpw = std::cos(u.ph + dp);
      const double z = flip ? -1.0 : 1.0;
      for (int q = 0; q < n; ++q) {
        const double *e = &d[4*q];
        const double a = e[0]*st*cp + e[1]*st*sp + e[2]*ct;
        const double b = z*(e[0]*ct*cp + e[1]*ct*sp - e[2]*st), c = e[1]*cp - e[0]*sp;
        ScWallPick(d, n, a*sw*cpw + b*cw*cpw - c*spw, a*sw*spw + b*cw*spw + c*cpw,
                   a*cw - b*sw, sw*cpw, sw*spw, cw, u.br[q] != 0, vgd_wsym && u.phi,
                   &u.r3[3*q], &u.w3[3*q], &u.br[n]);
      }
      job.push_back(u);
    }
    return it.first->second;
  };
  auto php = [&](const int m, const int k) -> double {
    return vgd_gband ? vgd_phc_h[static_cast<size_t>(m)*c3 + k]
                     : vgd_lg.PhH(mbs, m, k, wb);
  };
  for (size_t a = 0; a < inx.size(); ++a) {
    if (inx[a] == 0) {continue;}
    const int m = a/(static_cast<size_t>(c3)*c2), k = (a/c2) % c3, j = a % c2;
    const double th = thp(m, j), ph = php(m, k);
    // the image: whole widths away (or across a mirror, every second one unflipped)
    bool flip = false;
    double dt = 0.0, dp = 0.0, thi = th;
    if (inx[a] == 2) {
      const int g = (j < wb) ? (wb - 1 - j) : (j - wb - nx2);
      thi = thp(m, ScMirRow(g, j >= wb, wb, nx2));
      flip = ((g/nx2) % 2 == 0);
      if (!flip) {dt = (t1 - t0)*std::round((thi - th)/(t1 - t0));}
      // (more than one width beyond the mirror, as more than one width beyond a periodic
      // wall below: the 3 nearest.  No table holds the donor sums there (hst_ranks' band
      // of 53 over 16 rows: 10880 wall points, misfit 5e-2, an hour of one core; its 5440
      // within one width hold them to 1e-11), and the wall factor reads none of these rows)
      if (g >= nx2) {continue;}
    } else {
      if (!vgd_pol && (th < t0 || th > t1)) {
        dt = (t1 - t0)*((th < t0) ? std::ceil((t0 - th)/(t1 - t0))
                                  : -std::ceil((th - t1)/(t1 - t0)));
        thi = th + dt;
      }
      if (ph < p0 || ph > p1) {
        dp = (p1 - p0)*((ph < p0) ? std::ceil((p0 - ph)/(p1 - p0))
                                  : -std::ceil((ph - p1)/(p1 - p0)));
      }
    }
    // (more than one width away, a narrow wedge's rays that graze the shell alone: the 3
    // nearest, as uniform light needs; most of the band's cells there)
    if (std::fabs(dt) > 1.5*(t1 - t0) || std::fabs(dp) > 1.5*(p1 - p0)) {continue;}
    id[a] = add(th, ph, thi, flip, dt, dp);
  }
  // the cells whose light leaves by such a wall (ScWallFac): own cells within the band's
  // depth of it, side 0 (1) the low (high) theta wall, 2 (3) phi's; their ghosts lie
  // beyond the other wall.  The side a ghost reads: gs; none (-1) beyond two walls that
  // both turn the set, more than one width away, or beyond a mirror (its row is read as a
  // plain phi ghost as well: one value sent cannot carry the factor for one reader alone)
  const double Dt = t1 - t0, Dp = p1 - p0;
  auto onset = [&](const double a) {   // the turn by a about z maps the set on itself
    for (int q = 0; q < n; ++q) {
      const double x = std::cos(a)*d[4*q] - std::sin(a)*d[4*q+1];
      const double y = std::sin(a)*d[4*q] + std::cos(a)*d[4*q+1];
      double b = -2.0;
      for (int r = 0; r < n; ++r) {
        b = std::max(b, x*d[4*r] + y*d[4*r+1] + d[4*q+2]*d[4*r+2]);
      }
      if (b <= 1.0 - 1.0e-12) {return false;}
    }
    return true;
  };
  const bool pin = !vgd_pol && !onset(Dp);   // phi walls that turn the set off itself
  H.gs.assign(inx.size(), -1);
  const bool tw = !vgd_pol && !vgd_thvac && !vgd_thmir, pw = pin;   // (every rank alike)
  for (size_t a = 0; a < inx.size(); ++a) {
    if (inx[a] == 0) {continue;}
    const int m = a/(static_cast<size_t>(c3)*c2), k = (a/c2) % c3, j = a % c2;
    const double th = thp(m, j), ph = php(m, k);
    const bool to = (inx[a] == 2) || (!vgd_pol && (th < t0 || th > t1));
    const bool po = (ph < p0 || ph > p1);
    if (to && po && pin) {continue;}
    if (to) {
      if (th < t0 - Dt || th > t1 + Dt) {continue;}
      H.gs[a] = (!tw) ? -1 : ((th < t0) ? 1 : 0);
    } else if (pin && !(ph < p0 - Dp || ph > p1 + Dp)) {
      H.gs[a] = (ph < p0) ? 3 : 2;
    }
  }
  H.fon = tw || pw;
  H.fph = pw;
  H.fc.clear();
  std::vector<int> fj;
  for (int m = 0; m < nmb && (tw || pw); ++m) {
    double dth = 0.0;
    for (int j = 1; j < c2; ++j) {dth = std::max(dth, thp(m, j) - thp(m, j - 1));}
    const double dph = php(m, wb + 1) - php(m, wb);
    for (int k = wb; k < c3 - wb; ++k) {
      for (int j = wb; j < c2 - wb; ++j) {
        const double th = thp(m, j), ph = php(m, k);
        for (int s = 0; s < 4; ++s) {
          double x = 0.0;   // the distance to the wall by which the light leaves
          int u = -1;
          if (s < 2 && tw) {
            x = (s == 0) ? (th - t0) : (t1 - th);
            if (!(x < wb*dth)) {continue;}
            const double dt = (s == 1) ? Dt : -Dt;
            u = add(th - dt, ph, th, false, dt, 0.0);
          } else if (s > 1 && pw) {
            x = (s == 3) ? (p1 - ph) : (ph - p0);
            if (!(x < wb*dph)) {continue;}
            u = add(th, (s == 3) ? (ph - Dp) : (ph + Dp), th, false, 0.0,
                    (s == 3) ? Dp : -Dp);
          } else {
            continue;
          }
          for (const int v : {m, k - wb, j - wb, s}) {H.fc.push_back(v);}
          fj.push_back(u);
        }
      }
    }
  }
  const int nj = job.size();
  const int hwc = static_cast<int>(std::thread::hardware_concurrency());
  const int nth = std::max(1, std::min(hwc, std::min(nthr, nj)));
  std::vector<int> todo;
  if (g_vgd_wkept.d == d) {
    for (const auto &x : key) {
      const auto it = g_vgd_wkept.key.find(x.first);
      if (it == g_vgd_wkept.key.end()) {
        todo.push_back(x.second);
        continue;
      }
      const ScWallJob &v = g_vgd_wkept.job[it->second];
      ScWallJob &u = job[x.second];
      u.r = v.r;
      u.w = v.w;
      u.on = v.on;
      u.err = v.err;
    }
  } else {
    for (int c = 0; c < nj; ++c) {todo.push_back(c);}
  }
  std::vector<std::thread> pool;
  for (int t = 0; t < nth; ++t) {
    pool.emplace_back([&, t]() {
      for (size_t c = t; c < todo.size(); c += nth) {
        ScWallWeights(d, n, nt, job[todo[c]]);
      }
    });
  }
  for (auto &th : pool) {th.join();}
  // the factor's sums: a1 the light that leaves by the wall less what the inward readers
  // take, a2 what the outward readers take (per donor, of readers that enter the mesh)
  H.fa.assign(fj.size()*2*n, 0.0);
  for (size_t c = 0; c < fj.size(); ++c) {
    const ScWallJob &u = job[fj[c]];
    // (the ghost's wall: the low one, its readers enter the mesh with f > 0)
    const double sg = (H.fc[4*c+3] % 2 == 1) ? 1.0 : -1.0;
    double nw[2][3];   // the wall's normal at the ghost and at the image
    for (int s = 0; s < 2; ++s) {
      const double t = u.th + s*u.dt, p = u.ph + s*u.dp, ct = std::cos(t);
      const double v[3] = {ct*std::cos(p), ct*std::sin(p), -std::sin(t)};
      const double w[3] = {-std::sin(p), std::cos(p), 0.0};
      for (int b = 0; b < 3; ++b) {nw[s][b] = sg*(u.phi ? w[b] : v[b]);}
    }
    double *a1 = &H.fa[c*2*n], *a2 = a1 + n;
    for (int r = 0; r < n; ++r) {
      const double f = d[4*r]*nw[1][0] + d[4*r+1]*nw[1][1] + d[4*r+2]*nw[1][2];
      a1[r] = (f > 1.0e-12) ? d[4*r+3]*f : 0.0;
    }
    for (int q = 0; q < n; ++q) {
      const double f = d[4*q]*nw[0][0] + d[4*q+1]*nw[0][1] + d[4*q+2]*nw[0][2];
      if (!(f > 1.0e-12) || !u.on[q]) {continue;}
      for (int t = 0; t < nt; ++t) {
        const double x = d[4*q+3]*f*u.w[q*nt + t];
        if (u.br[q] != 0) {a1[u.r[q*nt + t]] -= x;} else {a2[u.r[q*nt + t]] += x;}
      }
    }
  }
  H.njob = nj;
  H.werr = 0.0;
  for (const auto &u : job) {H.werr = std::max(H.werr, u.err);}
  for (size_t a = 0; a < inx.size(); ++a) {
    if (id[a] < 0) {continue;}
    const ScWallJob &u = job[id[a]];
    for (int q = 0; q < n; ++q) {
      if (!u.on[q]) {continue;}
      for (int t = 0; t < nt; ++t) {
        H.m3.data()[(a*n + q)*nt + t] = u.r[q*nt + t];
        H.w3.data()[(a*n + q)*nt + t] = u.w[q*nt + t];
      }
    }
  }
  g_vgd_wkept = ScWallKept();
  if (pm->ncycle == 0 && cln_redo_n >= 0) {   // (a redo may come)
    for (auto &u : job) {
      u.r3 = std::vector<int>();
      u.w3 = std::vector<double>();
      u.br = std::string();
    }
    g_vgd_wkept.d = d;
    g_vgd_wkept.key.swap(key);
    g_vgd_wkept.job.swap(job);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScTabAlloc
//! \brief pinned host buffers of the tables (once, zero-filled)

void RadiationVet::ScTabAlloc() {
  ScTabHost &H = vgd_tabh;
  if (H.dir.extent(0) != vgd_dir.extent(0)) {
    using PS = Kokkos::SharedHostPinnedSpace;
    H.dir = Kokkos::View<Real **, LayoutWrapper, PS>("vet_vgd_tab_dir", vgd_dir.extent(0),
                                                     vgd_dir.extent(1));
    H.w = Kokkos::View<int ***, LayoutWrapper, PS>("vet_vgd_tab_w", vgd_wall.extent(0),
                                                   vgd_wall.extent(1),
                                                   vgd_wall.extent(2));
    H.mp = Kokkos::View<int16_t ****, LayoutWrapper, PS>("vet_vgd_tab_mp",
             vgd_map.extent(0), vgd_map.extent(1), vgd_map.extent(2), vgd_map.extent(3));
    H.mr = Kokkos::View<Real ****, LayoutWrapper, PS>("vet_vgd_tab_mr",
             vgd_map.extent(0), vgd_map.extent(1), vgd_map.extent(2), vgd_map.extent(3));
    if (vgd_wint) {
      vgd_m3.nt = vgd_w3.nt = (vgd_wfx && vgd_slab != 1) ? 6 : 3;
      H.m3 = Kokkos::View<int16_t *****, LayoutWrapper, PS>("vet_vgd_tab_m3",
               vgd_map.extent(0), vgd_map.extent(1), vgd_map.extent(2), vgd_map.extent(3),
               vgd_m3.nt);
      H.w3 = Kokkos::View<Real *****, LayoutWrapper, PS>("vet_vgd_tab_w3",
               vgd_map.extent(0), vgd_map.extent(1), vgd_map.extent(2), vgd_map.extent(3),
               vgd_m3.nt);
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScWallUp
//! \brief the host tables H.m3, H.w3 of the wall band cells (H.w != 0) into the compact
//! device pair (m3, w3) on ex; the wall cells' slots are fixed by the first call (the
//! walls are geometry, the same at every angle)

void RadiationVet::ScWallUp(ScWallTab<int16_t> &m3, ScWallTab<Real> &w3,
                            const DevExeSpace &ex, const bool sync) {
  ScTabHost &H = vgd_tabh;
  const int nt = m3.nt, n3 = nt*vgd_n;
  std::vector<int> l;
  for (size_t q = 0; q < H.w.span(); ++q) {
    if (H.w.data()[q] != 0) {l.push_back(static_cast<int>(q));}
  }
  const int nw = static_cast<int>(l.size());
  if (vgd_wsl.data() == nullptr) {
    HostArray3D<int> sl_h("vet_vgd_wsl", H.w.extent(0), H.w.extent(1), H.w.extent(2));
    for (int s = 0; s < nw; ++s) {sl_h.data()[l[s]] = s + 1;}
    vgd_wsl = Kokkos::create_mirror_view_and_copy(DevMemSpace(), sl_h);
    vgd_wsl_l = DvceArray1D<int>("vet_vgd_wsl_l", std::max(nw, 1));
    Kokkos::View<int *, HostMemSpace, Kokkos::MemoryUnmanaged> lh(l.data(), nw);
    Kokkos::deep_copy(Kokkos::subview(vgd_wsl_l, std::make_pair(0, nw)), lh);
  } else if (nw != vgd_wsl_l.extent_int(0) && nw > 0) {
    ScFatal("vet_gd_wall_interp: the wall band cells changed (compact wall tables)");
  }
  // fixed rays: a wall cell whose every row of weights is (1, 0, ..) (exact maps) reads
  // w3's row 0, which holds that row for every direction: the same values, its own
  // row not stored (rotating sets: one row per wall cell)
  std::vector<int> ws(nw + 1, 0);
  int nr = 0;
  for (int s = 0; s < nw; ++s) {
    bool ex = !ScRotOn();
    for (int q = 0; q < n3 && ex; ++q) {
      const Real x = H.w3.data()[static_cast<size_t>(l[s])*n3 + q];
      ex = (q % nt == 0) ? (x == 1.0) : (x == 0.0 && !std::signbit(x));
    }
    ws[s + 1] = ex ? 0 : ++nr;
  }
  {
    HostArray3D<int> sw_h("vet_vgd_wslw", H.w.extent(0), H.w.extent(1), H.w.extent(2));
    for (int s = 0; s < nw; ++s) {sw_h.data()[l[s]] = ws[s + 1];}
    vgd_wslw = Kokkos::create_mirror_view_and_copy(DevMemSpace(), sw_h);
  }
  m3.sl = vgd_wsl;
  w3.sl = vgd_wslw;
  if (m3.v.extent_int(0) != nw + 1) {RV_REALLOC(m3.v, nw + 1, n3);}
  if (w3.v.extent_int(0) != nr + 1) {RV_REALLOC(w3.v, nr + 1, n3);}
  auto ld = vgd_wsl_l;
  auto hm_ = H.m3;
  auto hw_ = H.w3;
  auto m_ = m3.v;
  auto w_ = w3.v;
  Kokkos::View<int *, HostMemSpace, Kokkos::MemoryUnmanaged> wh(ws.data(), nw + 1);
  auto wr_ = Kokkos::create_mirror_view_and_copy(DevMemSpace(), wh);
  // (H is pinned host memory the device reads; same values as the dense copy)
  par_for("vet_vgd_wallup", ex, 0, nw - 1, 0, n3 - 1,
  KOKKOS_LAMBDA(const int s, const int q) {
    m_(s + 1,q) = hm_.data()[static_cast<size_t>(ld(s))*n3 + q];
    const int r = wr_(s + 1);
    if (r > 0) {w_(r,q) = hw_.data()[static_cast<size_t>(ld(s))*n3 + q];}
    if (s == 0) {w_(0,q) = (q % nt == 0) ? 1.0 : 0.0;}
  });
  // the factor's (ScWallFac)
  const int nc = H.fc.size()/4, nd = vgd_n;
  vgd_wf.n = nd;
  if (nc > 0) {
    auto &id = pmy_pack->pmesh->mb_indcs;
    const int nmb = pmy_pack->nmb_thispack;
    HostArray4D<int> sh("vet_vgd_wf_sl", nmb, id.nx3, id.nx2, 4);
    HostArray3D<int> gh("vet_vgd_wf_gs", H.w.extent(0), H.w.extent(1), H.w.extent(2));
    HostArray3D<Real> ah("vet_vgd_wf_a", nc + 1, 2, nd);
    for (int c = 0; c < nc; ++c) {
      sh(H.fc[4*c],H.fc[4*c+1],H.fc[4*c+2],H.fc[4*c+3]) = c + 1;
      for (int q = 0; q < 2*nd; ++q) {
        ah(c+1,q/nd,q%nd) = H.fa[static_cast<size_t>(c)*2*nd + q];
      }
    }
    for (size_t q = 0; q < gh.span(); ++q) {gh.data()[q] = H.gs[q];}
    vgd_wf.sl = Kokkos::create_mirror_view_and_copy(DevMemSpace(), sh);
    vgd_wf.gs = Kokkos::create_mirror_view_and_copy(DevMemSpace(), gh);
    vgd_wf.a = Kokkos::create_mirror_view_and_copy(DevMemSpace(), ah);
    HostArray2D<int> ch("vet_vgd_wsc", nc + 1, 3);
    for (int c = 0; c < nc; ++c) {
      ch(c+1,0) = H.fc[4*c];
      ch(c+1,1) = H.fc[4*c+1] + vgd_w;
      ch(c+1,2) = H.fc[4*c+2] + vgd_w;
    }
    vgd_wsc = Kokkos::create_mirror_view_and_copy(DevMemSpace(), ch);
    vgd_wss = DvceArray1D<Real>("vet_vgd_wss", nc + 1);
    Kokkos::deep_copy(vgd_wss, 1.0);
  }
  vgd_wf.on = H.fon;
  vgd_wf.ph = H.fph;
  if (sync) {ex.fence();}
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScMrUp
//! \brief the host branch table H.mr into the sph ScMrTab t on ex (H is pinned host
//! memory the device reads)

void RadiationVet::ScMrUp(ScMrTab &t, const DevExeSpace &ex) {
  if (t.c.data() == nullptr) {return;}
  auto hr_ = vgd_tabh.mr;
  auto c_ = t.c;
  auto a_ = t.a;
  const int w = t.w, n3 = t.a.extent_int(1), n2 = t.a.extent_int(2);
  par_for("vet_vgd_mrup", ex, 0, c_.extent_int(0) - 1, 0, c_.extent_int(1) - 1, 0,
          c_.extent_int(2) - 1, 0, c_.extent_int(3) - 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int d) {
    const Real v = hr_(m,k,j,d);
    c_(m,k,j,d) = ScInward(v) ? 0 : 1;
    if (k >= w && k < w + n3 && j >= w && j < w + n2) {a_(m,k-w,j-w,d) = v;}
  });
}

ScWallKept g_vgd_wkept;

// angle of the tables now in vgd_dir/wall/map/mr/m3/w3 (not a class member: the
// dt-retry checkpoint restores vgd_alpha but not these Views)
Real g_vgd_tab_alpha = -9.0;

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScTables
//! \brief the set rotated by alpha -> vgd_dir, wall maps and branch tables (computed
//! now and copied)

void RadiationVet::ScTables(const Real alpha) {
  ScTabHost &H = vgd_tabh;
  if (vgd_trk) {   // (the lines cross the walls themselves: no maps, only the set)
    const std::vector<double> b = ScRotate(alpha);
    auto h = Kokkos::create_mirror_view(vgd_dir);
    for (int q = 0; q < 4*vgd_n; ++q) {h(q/4,q%4) = b[q];}
    Kokkos::deep_copy(vgd_dir, h);
    vgd_alpha = alpha;
    g_vgd_tab_alpha = alpha;
    return;
  }
  ScTabAlloc();
  if (H.alpha != alpha) {ScTabCompute(alpha, 16);}
  Kokkos::deep_copy(vgd_dir, H.dir);
  if (vgd_csg) {Kokkos::deep_copy(vgd_mr, H.mr);}
  // (ScInit may run again; another set's table: its own at the sweep, ScCsOvTable)
  if (vgd_csg && vgd_ov != nullptr && vgd_ov->alpha == alpha) {ScCsOvBranch();}
  ScMrUp(vgd_mrt, DevExeSpace());
  if (vgd_wint) {ScWallUp(vgd_m3, vgd_w3, DevExeSpace(), true);}
  Kokkos::deep_copy(vgd_wall, H.w);
  vgd_nowall = !vgd_wint;   // (a periodic seam's identity map reads as no wall)
  for (int m = 0; m < static_cast<int>(H.w.extent(0)); ++m) {
    for (int k = 0; k < static_cast<int>(H.w.extent(1)); ++k) {
      for (int j = 0; j < static_cast<int>(H.w.extent(2)); ++j) {
        const int w = H.w(m,k,j);
        vgd_nowall = vgd_nowall && w != 2 && w != 3;
        for (int q = 0; w != 0 && vgd_nowall && q < vgd_n; ++q) {
          vgd_nowall = (H.mp(m,k,j,q) == q);
        }
      }
    }
  }
  Kokkos::deep_copy(vgd_map, H.mp);
  const int n = vgd_n;
  if (vgd_jlx) {
    // ray_jiang_lean: ScTabCompute made the identity maps and the local-mu branch
    vgd_alpha = alpha;
    g_vgd_tab_alpha = alpha;
    if (global_variable::my_rank == 0 && !vgd_loc_said) {
      vgd_loc_said = true;
      std::cout << "<rad_vet> ray_jiang_lean: " << n << " directions fixed in each "
                << "cell's local frame (GLL rings in mu) on today's sweep; identity wall "
                << "maps; face sums cln_gd_fs_lj" << std::endl;
    }
    return;
  }
  if (vgd_loc) {
    // ray_local: a periodic seam joins two cells whose own frames carry the same light
    // (the wedge's translation): every wall map is the identity
    auto mp_ = vgd_map;
    par_for("vet_loc_map", DevExeSpace(), 0, mp_.extent_int(0) - 1, 0,
            mp_.extent_int(1) - 1, 0, mp_.extent_int(2) - 1, 0, n - 1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int d) {
      mp_(m,k,j,d) = static_cast<int16_t>(d);
    });
    vgd_alpha = alpha;
    g_vgd_tab_alpha = alpha;
    if (global_variable::my_rank == 0 && !vgd_loc_said) {
      vgd_loc_said = true;
      std::cout << "<rad_vet> ray_local: " << n << " directions fixed in each cell's "
                << "local frame (GLL rings in mu), angular advection limited "
                << "quadratic; identity wall maps, dense per-shell halo" << std::endl;
    }
    return;
  }
  const int nwall = H.nwall, nexact = H.nexact, nmap = H.nmap;
  if (vgd_gband && nexact != nmap) {
    ScFatal("vet_gd_band_global: a wall direction map is not the identity (the global "
            "band copies do not re-index directions)");
  }
  if (H.nphx > 0 && !vgd_wsym) {
    // any set: an interpolated / nearest phi-wall map breaks the set's phi mirror
    // symmetry (a net F_phi), unless the wall interpolation pairs the maps (wall_sym)
    ScFatal("phi-periodic wedge width W must be a multiple of the ray set's azimuthal "
            "period for exact wall maps (" + std::to_string(H.nphx) + " of " +
            std::to_string(nmap) + " phi-wall direction maps inexact), or "
            "rad_vet/vet_gd_wall_interp = true for mirror-paired phi walls");
  }
  if (H.nthx > 0 && !vgd_wst &&
      pmy_pack->pmesh->mesh_bcs[BoundaryFace::inner_x2] == BoundaryFlag::periodic) {
    // a theta-periodic mesh: its theta seam face is one-frame (a net F_theta); a
    // reflecting theta wall has no seam face
    ScFatal("theta-periodic wedge: the theta wall maps are inexact (" +
            std::to_string(H.nthx) + " of " + std::to_string(nmap) + " direction maps); "
            "rad_vet/vet_gd_wall_interp = true takes the seam from both sides "
            "(mirror-paired theta seams)");
  }
  const bool first = (vgd_alpha < 0.0);
  // the compact global band's kept lists belong to a set: a new set remakes them
  if (alpha != vgd_alpha) {
    vgd_gbcf.clear();
    vgd_gbcb.clear();
    vgd_gbrec.clear();
  }
  vgd_alpha = alpha;
  g_vgd_tab_alpha = alpha;
  static bool told = false;   // (every rank alike)
  if (vgd_wint && vgd_wfx && !vgd_csg && vgd_slab != 1 && !told) {
    const Real we = GlobalReduce(H.werr, true);
    told = (we > 1.0e-10);
    if (told && global_variable::my_rank == 0) {
      std::cout << "CLEAN WARNING vet_gd_wall_flux: the donor sums do not hold at every "
                << "wall point: up to " << we << " of the light through a wall (inward "
                << "or outward directions) comes back in a neighbouring direction"
                << std::endl;
    }
  }
  if (first && global_variable::my_rank == 0) {
    std::cout << "<rad_vet> vet_gd: global-direction SC closure on the "
              << (vgd_csg ? "cubed sphere"
                          : ((vgd_slab == 1) ? "Cartesian slab" : "sp wedge")) << ", "
              << ((vgd_gl_nmu > 0) ? ("product GL" + std::to_string(vgd_gl_nmu) + "x"
                                      + std::to_string(vgd_gl_nphi)
                                      + (vgd_gl_stag ? " staggered" : ""))
                  : ((vgd_ls < 0) ? ("geodesic level " + std::to_string(-vgd_ls))
                                  : ("HEALPix nside " + std::to_string(vgd_nside))))
              << " (" << n << " directions); "
              << (vgd_rot3 ? "3-D rotation (quasi-random axis; angle = block key)"
                           : "z-rotation") << " every "
              << std::to_string(vgd_rot_dt) << " in time"
              << " (0 = fixed), first angle " << alpha << ";"
              << " rank 0 wall ghost columns " << nwall << ", direction maps exact "
              << nexact << " of " << nmap << " (the rest: nearest direction)"
              << std::endl;
    if (vgd_wint && vgd_wfx && nexact != nmap) {
      std::cout << "<rad_vet> vet_gd_wall_flux: the light through the walls comes back, "
                << "donor sums held to " << H.werr << " (" << H.njob << " wall points)"
                << std::endl;
    }
  }
}

}  // namespace radvet
