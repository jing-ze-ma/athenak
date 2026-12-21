//========================================================================================
// AthenaK astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_jlx.cpp
//! \brief rad_vet/ray_jiang_lean: the device helper ScJlx (rays/sc_jlx.hpp) and the
//! angular tables it reads (ScJlxTables, made once).  The 126 local directions are held
//! at their local (mu, psi) index (frame e_r, e_theta, e_phi); per ring (1 - e_lo^2)/W_r
//! (amu), by the sign of cot theta the gain sin(zeta)|sin psi_f|/dpsi (g) and the
//! upwind psi node (up), per direction the next ring toward mu = -1's overlapping psi
//! cells (oi, ow), each direction's ring (rg) and mirror (mi).

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <utility>
#include <vector>

#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/sc_halo.hpp"
#include "rad_vet/closure/rays/sc_local.hpp"
#include "rad_vet/closure/rays/sc_jlx_rec.hpp"
#include "rad_vet/closure/rays/sc_jlx.hpp"

namespace radvet {

namespace {
constexpr int kJaCnt[8] = {1, 4, 6, 8, 10, 10, 12, 12};   // (the rings' direction counts)
}  // namespace

//! \fn ScJlx ScJlxMake
//! \brief ray_jiang_lean's device helper (rays/sc_jlx.hpp)

ScJlx ScJlxMake(RadiationVet *pr, const Real ta, const Real tb) {
  ScJlx x;
  if (!pr->vgd_jlx) {return x;}
  pr->ScJlxTables();
  x.on = true;
  x.wb = pr->vgd_w;
  x.rec = ScJlxRec{1, pr->vgd_jlx_amu, pr->vgd_jlx_g, pr->vgd_jlx_ow, pr->vgd_jlx_up,
                  pr->vgd_jlx_oi};
  x.rg = pr->vgd_jlx_rg;
  x.mi = pr->vgd_jlx_mi;
  x.dir = pr->vgd_dir;
  x.tg = pr->vgd_trig;
  // (ray_jiang_lean_wrap, bit 256 of vgd_jlx_mu: the chords across the periodic theta
  // wedge's walls, ScJlx::Wrap)
  x.ta = ta;
  x.tb = tb;
  // (the full sphere: no theta wall, the chart continues behind the axis: off)
  x.tw = (pr->vgd_jlx_mu & 256) != 0 && !pr->vgd_pol;
  if (pr->vgd_jlx_mu & 1) {   // (the exact map's shares, once)
    if (pr->vgd_jlx_cm.extent_int(0) == 0) {
      // (ray_jiang_lean_limb: a reader ring cut by the turning mu keeps the map for its
      // part above mu_t (ScLocMuTable's mu 3 rows) instead of an empty row, Jiang's rate;
      // its turned part is ScJlxTurn's)
      const int lmu = pr->vgd_loc_mu;
      if (pr->vgd_jlx_mu & 16) {pr->vgd_loc_mu = 3;}
      pr->ScLocMuTable();
      pr->vgd_loc_mu = lmu;
      auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pr->vgd_loc_mt);
      const int nr = h.extent_int(0), kR = h.extent_int(1);
      pr->vgd_jlx_cm = DvceArray2D<Real>("vet_jlx_cm", nr, kR);
      auto c = Kokkos::create_mirror_view(pr->vgd_jlx_cm);
      for (int i = 0; i < nr; ++i) {
        for (int r = 0; r < kR; ++r) {
          Real ws = 0.0;
          for (int q = 0; q < kR; ++q) {ws += h(i,r,q);}
          c(i,r) = (ws > 0.0) ? (1.0 - h(i,r,r)/ws) : -1.0;
        }
      }
      Kokkos::deep_copy(pr->vgd_jlx_cm, c);
    }
    if (pr->vgd_jlx_hk.extent_int(0) == 0) {
      auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pr->vgd_loc_mt);
      const int nr = h.extent_int(0), kR = h.extent_int(1);
      pr->vgd_jlx_hk = DvceArray3D<Real>("vet_jlx_hk", nr, kR, ScJlx::kK);
      auto c = Kokkos::create_mirror_view(pr->vgd_jlx_hk);
      for (int i = 0; i < nr; ++i) {
        for (int r = 0; r < kR; ++r) {
          for (int k = 0; k < ScJlx::kK; ++k) {c(i,r,k) = 0.0;}
          // (the image rings below r, the furthest folded into r + kK; above r (round-off
          // only) into r + 1, as the one-ring map took every share below)
          for (int q = 0; q < kR; ++q) {
            if (q == r) {continue;}
            const int k = std::min(std::max(q - r, 1), ScJlx::kK) - 1;
            c(i,r,k) += h(i,r,q);
          }
        }
      }
      Kokkos::deep_copy(pr->vgd_jlx_hk, c);
    }
    x.mr = true;
    x.cm = pr->vgd_jlx_cm;
    x.hk = pr->vgd_jlx_hk;
    x.oq = pr->vgd_jlx_oq;
    x.wq = pr->vgd_jlx_wq;
    x.nl = std::max(pr->vgd_nb1, 1);
    x.ni = pr->vgd_jlx_cm.extent_int(0)/x.nl;   // (ScLocMuTable: nl levels of ni rows)
    x.xf = pr->vgd_x1f;
  }
  if ((pr->vgd_jlx_mu & 24) && (pr->vgd_jlx_mu & 1)) {   // (ray_jiang_lean_limb | _turn)
    // the rings' mu cell edges from the set's weights (a ring's cell width 2 sum w), the
    // cell radii, the core radius
    // (made once per set: the two copies to the host fence the device, and this helper is
    // made for every shell's vet_foot_shell launch)
    static std::map<const void *, std::pair<std::array<const void *, 2>,
                                            Kokkos::Array<Real, 17>>> egc;
    auto &ec = egc[pr];
    const std::array<const void *, 2> key{pr->vgd_dir.data(), pr->vgd_jlx_rg.data()};
    if (ec.first != key) {
      auto dh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pr->vgd_dir);
      auto rh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pr->vgd_jlx_rg);
      double wr[17] = {0.0};
      for (int d = 0; d < dh.extent_int(0); ++d) {wr[rh(d)] += dh(d,3);}
      double e = 1.0;
      for (int q = 0; q < 17; ++q) {
        ec.second[q] = static_cast<Real>(e);
        if (q < 16) {e -= 2.0*wr[q];}
      }
      ec.second[16] = -1.0;
      ec.first = key;
    }
    x.eg = ec.second;
    x.lb = (pr->vgd_jlx_mu & 8) != 0;
    x.tu = (pr->vgd_jlx_mu & 16) != 0;
    x.lk = true;
    x.to = x.tu && (pr->vgd_jlx_mu & 16384) != 0;   // (ray_jiang_lean_turn_own)
    x.tj = x.tu && (pr->vgd_jlx_mu & 32768) != 0;   // (ray_jiang_lean_turn_jr)
    x.lt = pr->vgd_loc_m1;   // (ScLocMuTable's limb rows, made with the table)
  }
  return x;
}

//! \fn void RadiationVet::ScJlxTables
//! \brief ray_jiang_lean's angular tables (once)

void RadiationVet::ScJlxTables() {
  if (vgd_jlx_amu.extent_int(0) == 16) {return;}
  const int n = vgd_n;
  if (n != 126) {ScFatal("ray_jiang_lean: the set is not the 126 local directions");}
  const std::vector<double> &B = vgd_base;
  int off[17], nr[16];
  double W[16], e[17];
  {
    int o = 0;
    for (int r = 0; r < 16; ++r) {
      off[r] = o;
      nr[r] = kJaCnt[(r < 8) ? r : (15 - r)];
      o += nr[r];
    }
    off[16] = o;
  }
  e[0] = 1.0;
  for (int r = 0; r < 16; ++r) {
    W[r] = 2.0*nr[r]*B[4*off[r] + 3];   // (the ring's GLL weight)
    e[r+1] = e[r] - W[r];
  }
  e[8] = 0.0;
  e[16] = -1.0;
  vgd_jlx_amu = DvceArray1D<Real>("vet_jlx_amu", 16);
  vgd_jlx_g = DvceArray2D<Real>("vet_jlx_g", 2, n);
  vgd_jlx_up = DvceArray2D<int>("vet_jlx_up", 2, n);
  vgd_jlx_oi = DvceArray2D<int>("vet_jlx_oi", n, 4);
  vgd_jlx_ow = DvceArray2D<Real>("vet_jlx_ow", n, 4);
  auto ah = Kokkos::create_mirror_view(vgd_jlx_amu);
  auto gh = Kokkos::create_mirror_view(vgd_jlx_g);
  auto uh = Kokkos::create_mirror_view(vgd_jlx_up);
  auto oih = Kokkos::create_mirror_view(vgd_jlx_oi);
  auto owh = Kokkos::create_mirror_view(vgd_jlx_ow);
  for (int r = 0; r < 16; ++r) {
    ah(r) = (r == 15) ? 0.0 : (1.0 - e[r+1]*e[r+1])/W[r];
    const int N = nr[r];
    const double dp = 2.0*M_PI/N;
    for (int q = 0; q < N; ++q) {
      const int d = off[r] + q;
      const double mu = B[4*d];
      const double sz = std::sqrt(std::max(1.0 - mu*mu, 0.0));
      for (int s = 0; s < 2; ++s) {
        int u = -1;
        double pf = 0.0;
        if (N > 1) {
          // cot > 0 (s 0): flow pi -> 0; cot < 0 (s 1): flow 0 -> pi
          const bool lo = (q < N/2);
          if (s == 0) {
            u = lo ? ((q + 1 == N/2) ? -1 : (q + 1)) : ((q == N/2) ? -1 : (q - 1));
            pf = lo ? (q + 1)*dp : q*dp;
          } else {
            u = lo ? ((q == 0) ? -1 : (q - 1)) : ((q == N - 1) ? -1 : (q + 1));
            pf = lo ? q*dp : (q + 1)*dp;
          }
        }
        uh(s,d) = (u < 0) ? -1 : (off[r] + u);
        gh(s,d) = (u < 0) ? 0.0 : sz*std::fabs(std::sin(pf))/dp;
      }
      // the next ring toward mu = -1: its psi cells over this one's
      for (int x = 0; x < 4; ++x) {oih(d,x) = -1; owh(d,x) = 0.0;}
      if (r < 15) {
        const int M = nr[r+1];
        const double a0 = q*dp, a1 = (q + 1)*dp, dq = 2.0*M_PI/M;
        int x = 0;
        for (int p = 0; p < M; ++p) {
          const double ov = std::min(a1, (p + 1)*dq) - std::max(a0, p*dq);
          if (ov > 1.0e-12*dp) {
            if (x == 4) {ScFatal("ray_jiang_lean: more than 4 overlapping psi cells");}
            oih(d,x) = off[r+1] + p;
            owh(d,x) = ov/dp;
            ++x;
          }
        }
      }
    }
  }
  // the image rings r+1 .. r+kK: each one's psi cells over this direction's
  {
    constexpr int K = ScJlx::kK, X = ScJlx::kX;
    vgd_jlx_oq = DvceArray3D<int>("vet_jlx_oq", n, K, X);
    vgd_jlx_wq = DvceArray3D<Real>("vet_jlx_wq", n, K, X);
    auto oq = Kokkos::create_mirror_view(vgd_jlx_oq);
    auto wq = Kokkos::create_mirror_view(vgd_jlx_wq);
    for (int r = 0; r < 16; ++r) {
      const int N = nr[r];
      const double dp = 2.0*M_PI/N;
      for (int q = 0; q < N; ++q) {
        const int d = off[r] + q;
        for (int k = 0; k < K; ++k) {
          for (int x = 0; x < X; ++x) {oq(d,k,x) = -1; wq(d,k,x) = 0.0;}
          const int rq = r + 1 + k;
          if (rq > 15) {continue;}
          const int M = nr[rq];
          const double a0 = q*dp, a1 = (q + 1)*dp, dq = 2.0*M_PI/M;
          int x = 0;
          for (int p = 0; p < M; ++p) {
            const double ov = std::min(a1, (p + 1)*dq) - std::max(a0, p*dq);
            if (ov > 1.0e-12*dp) {
              if (x == X) {ScFatal("ray_jiang_lean: more than 8 overlapping psi cells");}
              oq(d,k,x) = off[rq] + p;
              wq(d,k,x) = ov/dp;
              ++x;
            }
          }
        }
      }
    }
    Kokkos::deep_copy(vgd_jlx_oq, oq);
    Kokkos::deep_copy(vgd_jlx_wq, wq);
  }
  vgd_jlx_rg = DvceArray1D<int>("vet_jlx_rg", n);
  vgd_jlx_mi = DvceArray1D<int>("vet_jlx_mi", n);
  {
    auto rh = Kokkos::create_mirror_view(vgd_jlx_rg);
    auto mh = Kokkos::create_mirror_view(vgd_jlx_mi);
    for (int r = 0; r < 16; ++r) {
      for (int q = 0; q < nr[r]; ++q) {
        rh(off[r] + q) = r;
        mh(off[r] + q) = off[15 - r] + q;
      }
    }
    Kokkos::deep_copy(vgd_jlx_rg, rh);
    Kokkos::deep_copy(vgd_jlx_mi, mh);
  }
  Kokkos::deep_copy(vgd_jlx_amu, ah);
  Kokkos::deep_copy(vgd_jlx_g, gh);
  Kokkos::deep_copy(vgd_jlx_up, uh);
  Kokkos::deep_copy(vgd_jlx_oi, oih);
  Kokkos::deep_copy(vgd_jlx_ow, owh);
}

}  // namespace radvet
