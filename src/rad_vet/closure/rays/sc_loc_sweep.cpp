//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_loc_sweep.cpp
//! \brief rad_vet/ray_local = true (prototype, default off): the spherical-polar shell
//! sweep with directions fixed in each cell's own frame (rays/sc_local.hpp).
//!
//! A ray of local direction d at cell (k, j, i) is the straight line through the cell
//! centre along n = the local d in Cartesian components; its foot on the upwind shell,
//! chord and own-cell part are today's (ScRayChord, ScOvRay's foot).  The upwind
//! intensity is that of the line itself: at each of the foot's four lateral cells the
//! cell's own light interpolated in angle at the line's direction there, in the foot's
//! frame (angular advection over the segment, semi-Lagrangian: the mu and psi turns of
//! the line, both senses, are exact; only the interpolation smears), then bilinear in
//! space as today.  Inward rays and turned rays (own shell) read inward directions only:
//! every value read is final when read (inward pass, then outward), no iteration.
//! The segment (source rule, corner rule at material edges, ray_slope, ray_walk, the
//! time-dependent step, a moving gas's Gamma along the line) is today's
//! (ScSegFinish).  One thread per (block, cell, direction of the pass); the halo: dense,
//! every direction, per shell.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <type_traits>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"
#include "rad_vet/closure/rays/sc_halo.hpp"
#include "rad_vet/closure/rays/sc_overlap.hpp"
#include "rad_vet/closure/rays/sc_local.hpp"
#include "rad_vet/closure/rays/sc_cs.hpp"
#include "rad_vet/closure/rays/sc_loc_frame.hpp"
#include "rad_vet/rad_vet_realloc.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"

namespace radvet {

namespace {

constexpr int kLocCnt[8] = {1, 4, 6, 8, 10, 10, 12, 12};   // ring counts, pole to equator

// Gauss-Lobatto-Legendre nodes x (ascending, -1 .. 1) and weights w of np points
void ScGll(const int np, std::vector<double> &x, std::vector<double> &w) {
  const int nd = np - 1;
  auto leg = [&](const double t, double &p, double &dp) {
    double p0 = 1.0, p1 = t;
    for (int k = 2; k <= nd; ++k) {
      const double p2 = ((2.0*k - 1.0)*t*p1 - (k - 1.0)*p0)/k;
      p0 = p1;
      p1 = p2;
    }
    p = p1;
    dp = nd*(t*p1 - p0)/(t*t - 1.0);   // (interior t only)
  };
  x.assign(np, 0.0);
  w.assign(np, 0.0);
  x[0] = -1.0;
  x[nd] = 1.0;
  for (int q = 1; q < nd; ++q) {
    double t = -std::cos(M_PI*q/nd);
    for (int it = 0; it < 100; ++it) {
      double p, dp;
      leg(t, p, dp);
      const double d2 = (2.0*t*dp - nd*(nd + 1.0)*p)/(1.0 - t*t);
      const double dt = dp/d2;
      t -= dt;
      if (std::fabs(dt) < 1.0e-16) {break;}
    }
    x[q] = t;
  }
  for (int q = 1; q < nd; ++q) {   // (exact mirror pairs)
    if (q < nd - q) {
      const double a = 0.5*(x[nd - q] - x[q]);
      x[q] = -a;
      x[nd - q] = a;
    }
  }
  if (nd % 2 == 0) {x[nd/2] = 0.0;}
  for (int q = 0; q <= nd; ++q) {
    double p0 = 1.0, p1 = x[q];
    for (int k = 2; k <= nd; ++k) {
      const double p2 = ((2.0*k - 1.0)*x[q]*p1 - (k - 1.0)*p0)/k;
      p0 = p1;
      p1 = p2;
    }
    w[q] = 2.0/(nd*(nd + 1.0)*p1*p1);
  }
  for (int q = 0; q < np/2; ++q) {   // (exact mirror pairs)
    const double a = 0.5*(w[q] + w[nd - q]);
    w[q] = w[nd - q] = a;
  }
}

}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScLocSet
//! \brief ray_local's 126 directions (mu_r, mu_theta, mu_phi, w), local components,
//! ring by ring from mu = +1 (sc_local.hpp)

void RadiationVet::ScLocSet(std::vector<double> &d) const {
  std::vector<double> x, w;
  ScGll(ScLocGrid::kR, x, w);   // (x[15] = 1: the outward radial direction)
  d.clear();
  for (int r = 0; r < ScLocGrid::kR; ++r) {
    const int h = (r < ScLocGrid::kIn) ? r : (ScLocGrid::kR - 1 - r);
    const double mu = (r < ScLocGrid::kIn) ? x[ScLocGrid::kR - 1 - h]
                                            : -x[ScLocGrid::kR - 1 - h];
    const double wr = w[ScLocGrid::kR - 1 - h];
    const int nn = kLocCnt[h];
    const double s = (h == 0) ? 0.0 : std::sqrt(std::max(1.0 - mu*mu, 0.0));
    for (int k = 0; k < nn; ++k) {
      const double p = (k + 0.5)*2.0*M_PI/nn;
      d.push_back(mu);
      d.push_back(s*std::cos(p));
      d.push_back(s*std::sin(p));
      d.push_back(0.5*wr/nn);
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScLocMuTable
//! \brief ray_local_mu 1: per shell i and ring r, the weights of the foot's rings q.  Ring
//! r's mu cell [e_(r+1), e_r] (edges at the rings' cumulative weights from mu = 1) maps
//! along the straight lines to the foot's shell (r_i^2 (1 - mu^2) = r_u^2 (1 - mu'^2), the
//! same sign), where it overlaps the foot's cells; each overlap weighs by its measure
//! |mu'| dmu', over the whole image's.  The flux through the sphere, r^2 |mu| dmu, is the
//! same on both ends, so r^2 F is kept in vacuum; the weights add up to 1 (uniform light
//! stays uniform).  Lines that turn before the foot (outward rays below
//! mu_t = sqrt(1 - r_u^2/r_i^2)) are not in a typ 1 ray's image: it is clipped there.
//! ray_local_mu 2: the foot's light linear in mu within each cell about its |mu|-weighted
//! centre c_q (its mean there, so the cell's flux is kept), the slope limited (minmod of
//! the neighbours' differences, the pass's hemisphere only); m1 the slopes' weights

void RadiationVet::ScLocMuTable() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int ni = indcs.nx1 + 2*indcs.ng, kR = ScLocGrid::kR;
  // (several MeshBlocks along x1, the cubed sphere: one table per x1 level lv, rows
  // lv ni + i, from the radii of a local block of that level; one level: rows i)
  const int nlv = std::max(vgd_nb1, 1), nr = nlv*ni;
  if (vgd_loc_mt.extent_int(0) == nr) {return;}
  vgd_loc_mt = DvceArray3D<Real>("vet_loc_mt", nr, kR, kR);
  vgd_loc_m1 = DvceArray3D<Real>("vet_loc_m1", nr, kR, kR);
  vgd_loc_mtt = DvceArray3D<Real>("vet_loc_mtt", nr, kR, kR);
  vgd_loc_mfv = DvceArray2D<Real>("vet_loc_mfv", nr, 2*kR);
  auto h = Kokkos::create_mirror_view(vgd_loc_mt);
  auto h1 = Kokkos::create_mirror_view(vgd_loc_m1);
  auto ht = Kokkos::create_mirror_view(vgd_loc_mtt);
  auto hf = Kokkos::create_mirror_view(vgd_loc_mfv);
  std::vector<double> x, w;
  ScGll(kR, x, w);
  // edges, ring r from mu = 1 down: ring r's weight is w[kR - 1 - r] (x ascending)
  std::vector<double> e(kR + 1, 1.0);
  for (int r = 0; r < kR; ++r) {e[r+1] = e[r] - w[kR - 1 - r];}
  e[kR] = -1.0;
  vgd_loc_e = e;
  auto x1v = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pmy_pack->pcoord->x1v);
  auto xfh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_x1f);
  std::vector<int> mlv(nlv, -1);   // (a local block of each level; -1: none, rows unread)
  for (int m = pmy_pack->nmb_thispack - 1; m >= 0; --m) {
    const int lv = (nlv > 1) ? (xfh(m) >> 3) : 0;
    if (lv >= 0 && lv < nlv) {mlv[lv] = m;}
  }
  auto F = [](const double a) {return 0.5*a*std::fabs(a);};   // (int |mu| dmu)
  auto G = [](const double a) {return a*a*std::fabs(a)/3.0;};   // (int |mu| mu dmu)
  // (ray_local_mu 2: each cell's |mu|-weighted centre, where its linear light is its mean)
  for (int q = 0; q < kR; ++q) {
    const double d1 = F(e[q]) - F(e[q+1]);
    vgd_loc_c[q] = (d1 != 0.0) ? (G(e[q]) - G(e[q+1]))/d1 : 0.5*(e[q] + e[q+1]);
  }
  for (int lv = 0; lv < nlv; ++lv) {
  const int mb = (mlv[lv] >= 0) ? mlv[lv] : 0;   // (radii of the level's block)
  for (int i = 0; i < ni; ++i) {
    const int ir = lv*ni + i;
    for (int r = 0; r < kR; ++r) {
      for (int q = 0; q < kR; ++q) {h(ir,r,q) = 0.0; h1(ir,r,q) = 0.0; ht(ir,r,q) = 0.0;}
      hf(ir,r) = 1.0;
      hf(ir,kR + r) = 0.0;
      const bool out = (r < ScLocGrid::kIn);
      const int iu = out ? i - 1 : i + 1;
      if (iu < 0 || iu >= ni || mlv[lv] < 0) {continue;}
      const double q2 = std::pow(x1v(mb,i)/x1v(mb,iu), 2);
      auto mp = [&](const double mu) {   // (the image; NaN: the line turns)
        const double a = 1.0 - q2*(1.0 - mu*mu);
        return (a < 0.0) ? std::nan("") : std::copysign(std::sqrt(a), mu);
      };
      double a = e[r+1], b = e[r];
      if (out) {   // (outward: mu' real for mu >= mu_t)
        const double mt = (q2 > 1.0) ? std::sqrt(1.0 - 1.0/q2) : 0.0;
        // (a cell that straddles the turning mu: part of it turns in its own shell, no
        // image in the foot's.  mu 1, 2: such a ring keeps the semi-Lagrangian read; 3:
        // the part above mu_t by the foot's rings, the part below by the own shell's
        // inward rings (the turned line comes back at -mu), each by its share of the
        // cell's |mu| dmu)
        if (mt > a) {
          if (vgd_loc_mu != 3 || !(b > mt)) {continue;}
          const double ft = (F(mt) - F(a))/(F(b) - F(a));
          hf(ir,r) = 1.0 - ft;
          hf(ir,kR + r) = (G(mt) - G(a))/(F(mt) - F(a));
          for (int q = 0; q < kR; ++q) {   // (image [-mt, -a] on the inward rings)
            const double lo = std::max(-mt, e[q+1]), hi = std::min(-a, e[q]);
            if (hi > lo) {ht(ir,r,q) = (F(hi) - F(lo))/(F(-a) - F(-mt));}
          }
          a = mt;
        }
      } else {   // (inward: q2 < 1, always real; the same for any mu)
        if (q2 > 1.0) {
          const double mt = -std::sqrt(1.0 - 1.0/q2);
          b = std::min(b, mt);
          if (!(b > a)) {continue;}
        }
      }
      const double A = mp(a), B = mp(b), tot = F(B) - F(A);
      if (!(std::fabs(tot) > 0.0)) {continue;}
      for (int q = 0; q < kR; ++q) {
        const double lo = std::max(A, e[q+1]), hi = std::min(B, e[q]);
        if (hi > lo) {
          h(ir,r,q) = (F(hi) - F(lo))/tot;
          // (the slope's weight: int |mu'| (mu' - c_q) dmu' over the overlap)
          h1(ir,r,q) = ((G(hi) - G(lo)) - vgd_loc_c[q]*(F(hi) - F(lo)))/tot;
        }
      }
    }
  }
  }
  Kokkos::deep_copy(vgd_loc_mt, h);
  Kokkos::deep_copy(vgd_loc_m1, h1);
  Kokkos::deep_copy(vgd_loc_mtt, ht);
  Kokkos::deep_copy(vgd_loc_mfv, hf);
  ScJlxLimbRows();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScJlxLimbRows
//! \brief the lean ray's limb and turn profile, in ScLocMuTable's rows vgd_loc_m1.  The
//! core's limb is an edge in the light only where rays start at the mesh's inner face
//! (vray_icut == 0, as the face's emission enters the sweep: emi).  Above a ray cut the gas
//! hides that face: no ray carries its light, the rings keep their means and r^2 H is kept.
//! Made anew when the cut goes to or from 0 (ScJlxMake)

void RadiationVet::ScJlxLimbRows() {
  vgd_jlx_seen = (vray_icut == 0);
  if (!(vgd_jlx && (vgd_jlx_mu & 24))) {return;}
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int ni = indcs.nx1 + 2*indcs.ng, nlv = std::max(vgd_nb1, 1);
  const auto &e = vgd_loc_e;
  auto x1v = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pmy_pack->pcoord->x1v);
  auto xfh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_x1f);
  std::vector<int> mlv(nlv, -1);   // (a local block of each level, ScLocMuTable)
  for (int m = pmy_pack->nmb_thispack - 1; m >= 0; --m) {
    const int lv = (nlv > 1) ? (xfh(m) >> 3) : 0;
    if (lv >= 0 && lv < nlv) {mlv[lv] = m;}
  }
  auto F = [](const double a) {return 0.5*a*std::fabs(a);};   // (int |mu| dmu)
  auto h1 = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_loc_m1);
  // ray_jiang_lean_limb (rays/sc_jlx.hpp, ScJlx::G): ray_local's slope weights are not
  // read by the lean ray, so their rows hold its built-once limb profile per (row, outward
  // ring r): [0] ft, the share of r's cell below the turning mu (it turns in its own
  // shell); [1] wo, the own part's weight of a two-level ring r straddling the core's limb
  // mu_c at the foot (own = id + (ik - id) wo); [2] f1, the lit share of ring r+1 when it
  // straddles mu_c; [3] pl, the lit weight of r's image slice in ring r+1 (low = pl il +
  // (1 - pl) id).  wo, f1 < 0: none (wo = 0 is a ring whose own part is all dark)
  const bool lbk = (vgd_jlx_mu & 8) != 0 && vgd_jlx_seen, tuk = (vgd_jlx_mu & 16) != 0;
  const double rcore = pmy_pack->pmesh->mesh_size.x1min;
  for (int lv = 0; lv < nlv; ++lv) {
    if (mlv[lv] < 0) {continue;}
    const int mb = mlv[lv];
    for (int i = 1; i < ni; ++i) {
      const int ir = lv*ni + i;
      const double r = x1v(mb,i), ru = x1v(mb,i-1);
      const double mt = (r > ru) ? std::sqrt(1.0 - (ru*ru)/(r*r)) : 0.0;
      const double mc = std::sqrt(std::max(1.0 - (rcore*rcore)/(ru*ru), 0.0));
      const double s2 = (r/ru)*(r/ru);
      auto back = [&](const double x) {return std::sqrt(std::max(1.0 - s2*(1.0 - x*x), 0.0));};
      for (int r0 = 0; r0 < ScLocGrid::kIn; ++r0) {
        h1(ir,r0,0) = 0.0;
        h1(ir,r0,1) = -1.0;
        h1(ir,r0,2) = -1.0;
        h1(ir,r0,3) = 0.0;
        h1(ir,r0,4) = 0.0;
        const double b = e[r0], a = e[r0+1], a1 = (r0 + 1 < ScLocGrid::kIn) ? e[r0+2] : a;
        if (tuk && a < mt && mt < b) {h1(ir,r0,0) = (F(mt) - F(a))/(F(b) - F(a));}
        if (lbk && a < mc && mc < b) {
          const double fl = (F(b) - F(mc))/(F(b) - F(a));
          const double hi = std::min(std::max(back(b), a), b);
          const double ml = std::max(F(hi) - F(std::max(a, mc)), 0.0);
          const double md = std::max(F(std::min(hi, mc)) - F(a), 0.0);
          h1(ir,r0,1) = ((ml + md > 0.0) ? ml/(ml + md) : 1.0)/fl;
        }
        if (lbk && r0 + 1 < ScLocGrid::kIn && a1 < mc && mc < a) {
          h1(ir,r0,2) = (F(a) - F(mc))/(F(a) - F(a1));
          const double ap = back(a);
          if (ap >= a1) {
            const double ml = std::max(F(a) - F(std::max(ap, mc)), 0.0);
            const double md = std::max(F(std::min(a, mc)) - F(ap), 0.0);
            h1(ir,r0,3) = (ml + md > 0.0) ? ml/(ml + md) : 1.0;
          } else {   // (the image reaches below ring r+1: that part at the dark level)
            const double mi = F(a) - F(a1), mo = F(a1) - F(ap);
            h1(ir,r0,3) = (F(a) - F(mc))/(mi + mo);
          }
        }
        // ([4] the reader's flag: any profile at all, one load in the kernel)
        h1(ir,r0,4) = (h1(ir,r0,0) > 0.0 || h1(ir,r0,1) >= 0.0 || h1(ir,r0,2) >= 0.0)
                      ? 1.0 : 0.0;
      }
    }
  }
  Kokkos::deep_copy(vgd_loc_m1, h1);
}

}  // namespace radvet
