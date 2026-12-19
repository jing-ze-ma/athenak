//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_jang.cpp
//! \brief rad_vet/ray_jiang, pass B: the angular term of the fixed-local direction field
//! (afv_1219/DISCRETIZATION.txt 2, 3, 5).  Pass A (ScJaShell) left in vgd_i the light P_d
//! of each of the pass's 63 directions of shell i, from its spatial foot with the loss
//! chi + A_d, and in vgd_ja_x per lane (cell, d) R_d = (1 - exp(-(chi + A) ds))/(chi + A),
//! the time step's tl_d and s0_d.  Here, one thread per cell: I_d = P_d + R_d Q_d with the
//! gain Q_d = a_mu Ibar_up + a_psi I_psiup (first-order upwind in mu and psi, both inputs
//! final when read: rings in increasing mu, inward 15 -> 8, outward 7 -> 0, ring 7's mu
//! inflow from inward ring 8 of the same cell; in a ring the two half-chains from the
//! repelling psi face to the attracting one), then the time step (ScTdK::StepTl).  The
//! stored value is the stepped one, which the later directions of the cell read.

#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_local.hpp"

namespace radvet {
namespace {

struct ScJaB {
  bool inw, lev;
  int i, nx2, nx3, wb, d0, mo0;
  RadiationVet::ScIView vi;
  RadiationVet::ScTdK tdk;
  DvceArray2D<Real> x;          // (R, tl, s0) x lane, lane = cell*63 + dd
  DvceArray1D<Real> amu;        // (1 - e_lo^2)/W_r per ring
  DvceArray2D<Real> g;          // (sign of cot, d): sin z |sin psi_f| / dpsi_r
  DvceArray2D<int> up;          // (sign of cot, d): the psi-upwind node (-1: chain start)
  DvceArray2D<int> oi;          // (d, e): ring r + 1's overlapping nodes (-1 unused)
  DvceArray2D<Real> ow;         // (d, e): their psi-arc fractions
  DvceArray2D<Real> x1v;
  decltype(RadiationVet::vgd_trig) tg;
  DvceArray1D<int> mo;
  Kokkos::Array<int, ScLocGrid::kR + 1> off;   // (ring r's first direction)

  KOKKOS_INLINE_FUNCTION
  void operator()(const int c) const {
    const int jq = c % nx2, kq = (c/nx2) % nx3, mq = c/(nx2*nx3);
    const int m = lev ? mo(mo0 + mq) : mq, j = wb + jq, k = wb + kq;
    const Real r = x1v(m,i);
    const Real st = tg(m,0,jq,0), ct = tg(m,0,jq,1);
    const Real cot = ct/st;
    const int s = (cot > 0.0) ? 0 : 1;
    const Real ac = fabs(cot)/r, ri = 1.0/r;
    int c3s;
    const int64_t b0 = vi.Base(m, i, c3s);
    const int n = vi.n;
    const int64_t be = vi.kf ? (b0 + k + static_cast<int64_t>(c3s)*n*j)
                             : (b0 + static_cast<int64_t>(n)*(k + static_cast<int64_t>(c3s)*j));
    const int64_t sv = vi.kf ? static_cast<int64_t>(c3s) : 1;
    const int lane0 = c*63;
    const bool tq = (tdk.q != 0.0);
    // (one direction: its gain from the final values, the step, stored)
    auto one = [&](const int d, const int rr) {
      const int dd = d - d0;
      Real ib = 0.0;
      for (int e = 0; e < 4; ++e) {
        const int q = oi(d,e);
        if (q >= 0) {ib += ow(d,e)*vi.d(be + sv*q);}
      }
      const int u = up(s,d);
      const Real ip = (u >= 0) ? vi.d(be + sv*u) : 0.0;
      const Real qd = amu(rr)*ri*ib + g(s,d)*ac*ip;
      Real iv = vi.d(be + sv*d) + x(0,lane0 + dd)*qd;
      if (tq) {iv = tdk.StepTl(iv, x(1,lane0 + dd), x(2,lane0 + dd), m, d, k, j, i);}
      vi.d(be + sv*d) = iv;
    };
    const int r0 = inw ? (ScLocGrid::kR - 1) : (ScLocGrid::kIn - 1);
    const int r1 = inw ? ScLocGrid::kIn : 0;
#pragma unroll 1
    for (int rr = r0; rr >= r1; --rr) {
      const int o = off[rr], nn = off[rr + 1] - o, h = nn/2;
      if (nn == 1) {one(o, rr); continue;}
      // (cot > 0: flow pi -> 0 on both halves; cot <= 0: 0 -> pi; cot = 0: a_psi = 0,
      // any order)
#pragma unroll 1
      for (int t = 0; t < h; ++t) {
        one(o + ((s == 0) ? (h - 1 - t) : t), rr);          // (psi in (0, pi))
        one(o + ((s == 0) ? (h + t) : (nn - 1 - t)), rr);   // (psi in (pi, 2 pi))
      }
    }
  }
};

}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScJaAng
//! \brief ray_jiang's pass B on shell i (level lv's blocks): the angular term and the
//! time step of the pass's 63 directions, in place in vgd_i

void RadiationVet::ScJaAng(const bool inw, const int i, const int lv) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, nmb = pmy_pack->nmb_thispack;
  ScJaB B;
  B.inw = inw;
  B.i = i;
  B.nx2 = nx2;
  B.nx3 = nx3;
  B.wb = vgd_w;
  B.d0 = inw ? 63 : 0;
  B.lev = (lv >= 0 && vgd_nb1 > 1);
  B.mo0 = B.lev ? vgd_loc_lvo[lv] : 0;
  B.mo = vgd_loc_lvm;
  const int nml = B.lev ? (vgd_loc_lvo[lv + 1] - vgd_loc_lvo[lv]) : nmb;
  B.vi = vgd_i;
  B.tdk = ScTd();
  B.x = vgd_ja_x;
  B.amu = vgd_ja_amu;
  B.g = vgd_ja_g;
  B.up = vgd_ja_up;
  B.oi = vgd_ja_oi;
  B.ow = vgd_ja_ow;
  B.x1v = pmy_pack->pcoord->x1v;
  B.tg = vgd_trig;
  // (ScLocGrid's rings: 1, 4, 6, 8, 10, 10, 12, 12 directions from mu = +1 to the
  // equator and the mirror below, sc_local.hpp)
  static const int cnt[ScLocGrid::kIn] = {1, 4, 6, 8, 10, 10, 12, 12};
  B.off[0] = 0;
  for (int r = 0; r < ScLocGrid::kR; ++r) {
    B.off[r + 1] = B.off[r] + cnt[(r < ScLocGrid::kIn) ? r : (ScLocGrid::kR - 1 - r)];
  }
  Kokkos::parallel_for("vet_ja_ang", ScLight(vgd_cur, 0, nml*nx3*nx2), B);
}

}  // namespace radvet
