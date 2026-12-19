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
#include "rad_vet/closure/rays/sc_jang.hpp"

namespace radvet {
namespace {

struct ScJaB {
  bool inw, lev;
  int i, nx2, nx3, wb, d0, mo0;
  RadiationVet::ScIView vi;
  RadiationVet::ScTdK tdk;
  DvceArray2D<Real> x;          // (R, tl, s0, path factor) x lane, lane = cell*63 + dd
  ScJaRec rec;                  // (the angular reconstruction, pass A's: sc_jang.hpp)
  DvceArray2D<Real> x1v;
  decltype(RadiationVet::vgd_trig) tg;
  DvceArray1D<int> mo;
  Kokkos::Array<int, ScLocGrid::kR + 1> off;   // (ring r's first direction)

  KOKKOS_INLINE_FUNCTION
  void operator()(const int c) const {
    const int jq = c % nx2, kq = (c/nx2) % nx3, mq = c/(nx2*nx3);
    const int m = lev ? mo(mo0 + mq) : mq, j = wb + jq, k = wb + kq;
    const Real st = tg(m,0,jq,0), ct = tg(m,0,jq,1);
    const Real cot = ct/st;
    const int s = (cot > 0.0) ? 0 : 1;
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
      // (pass A's path factor: Lr/ds of the reader's chord, < 0 a turned ray: no mu term)
      const Real pf = x(3,lane0 + dd);
      const Real qd = rec.Gain(d, rr, fabs(pf), cot, [&](const int q) -> Real {
        return vi.d(be + sv*q);
      }, pf > 0.0);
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

// the same per cell, one team of 64 per cell (GPU): each lane one of the pass's 63
// directions, the cell's 126 values in team scratch, the chain as 32 steps (rings in
// increasing mu, in a ring the two half-chains side by side; st(s, d) a direction's step)
// with a barrier after each: the same arithmetic per direction as ScJaB (the same sums,
// the same step), the cell's directions in parallel instead of one thread per cell
struct ScJaBT {
  ScJaB b;
  DvceArray1D<int> rg;
  DvceArray2D<int> st;
  int nst = 32;
  using Mem = Kokkos::TeamPolicy<>::member_type;
  KOKKOS_INLINE_FUNCTION
  void operator()(const Mem &tm) const {
    const int c = tm.league_rank(), dd = tm.team_rank();
    const int jq = c % b.nx2, kq = (c/b.nx2) % b.nx3, mq = c/(b.nx2*b.nx3);
    const int m = b.lev ? b.mo(b.mo0 + mq) : mq, j = b.wb + jq, k = b.wb + kq, i = b.i;
    const Real cot = b.tg(m,0,jq,1)/b.tg(m,0,jq,0);
    const int s = (cot > 0.0) ? 0 : 1;
    int c3s;
    const int64_t b0 = b.vi.Base(m, i, c3s);
    const int n = b.vi.n;
    const int64_t be = b.vi.kf ? (b0 + k + static_cast<int64_t>(c3s)*n*j)
                               : (b0 + static_cast<int64_t>(n)*(k + static_cast<int64_t>(c3s)*j));
    const int64_t sv = b.vi.kf ? static_cast<int64_t>(c3s) : 1;
    Real *I = static_cast<Real *>(tm.team_shmem().get_shmem(sizeof(Real)*126));
    for (int q = dd; q < 126; q += tm.team_size()) {I[q] = b.vi.d(be + sv*q);}
    const bool on = (dd < 63);
    const int d = b.d0 + (on ? dd : 0), lane = c*63 + (on ? dd : 0);
    Real R = 0.0, tl = 0.0, s0 = 0.0, pf = 0.0;
    int my = -1, rr = 0;
    if (on) {
      R = b.x(0,lane);
      tl = b.x(1,lane);
      s0 = b.x(2,lane);
      pf = b.x(3,lane);
      my = st(s,d);
      rr = rg(d);
    }
    tm.team_barrier();
    const bool tq = (b.tdk.q != 0.0);
    for (int t = 0; t < nst; ++t) {
      if (my == t) {
        const Real qd = b.rec.Gain(d, rr, fabs(pf), cot, [&](const int q) -> Real {
          return I[q];
        }, pf > 0.0);
        Real iv = I[d] + R*qd;
        if (tq) {iv = b.tdk.StepTl(iv, tl, s0, m, d, k, j, i);}
        I[d] = iv;
      }
      tm.team_barrier();
    }
    if (on) {b.vi.d(be + sv*d) = I[d];}
  }
};

}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScJaAng
//! \brief ray_jiang's pass B on shell i (level lv's blocks): the angular term and the
//! time step of the pass's 63 directions, in place in vgd_i

void RadiationVet::ScJaAng(const bool inw, const int i, const int lv) {
  if (vgd_ja_ang == 1 && vgd_ja_foot != 2) {return;}   // (ray_jiang_ang = exp: pass A took the step)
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
  B.rec = ScJaRec{1, vgd_ja_amu, vgd_ja_g, vgd_ja_ow, vgd_ja_up, vgd_ja_oi};
  B.x1v = pmy_pack->pcoord->x1v;
  B.tg = vgd_trig;
  // (ScLocGrid's rings: 1, 4, 6, 8, 10, 10, 12, 12 directions from mu = +1 to the
  // equator and the mirror below, sc_local.hpp)
  static const int cnt[ScLocGrid::kIn] = {1, 4, 6, 8, 10, 10, 12, 12};
  B.off[0] = 0;
  for (int r = 0; r < ScLocGrid::kR; ++r) {
    B.off[r + 1] = B.off[r] + cnt[(r < ScLocGrid::kIn) ? r : (ScLocGrid::kR - 1 - r)];
  }
#if defined(KOKKOS_ENABLE_CUDA) || defined(KOKKOS_ENABLE_HIP)
  // (a team per cell: the chain's 32 steps with the cell's directions in parallel)
  ScJaBT T{B, vgd_ja_rg, vgd_ja_st, 32};
  Kokkos::parallel_for("vet_ja_ang", Kokkos::TeamPolicy<>(vgd_cur, nml*nx3*nx2, 64)
      .set_scratch_size(0, Kokkos::PerTeam(sizeof(Real)*126)), T);
#else
  Kokkos::parallel_for("vet_ja_ang", ScLight(vgd_cur, 0, nml*nx3*nx2), B);
#endif
}

}  // namespace radvet
