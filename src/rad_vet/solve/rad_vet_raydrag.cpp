//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_raydrag.cpp
//! \brief <rad_vet>/ray_drag: the gas's radiation force from the lab-frame FV rays'
//! own drag above a band of x1 shells, from the cell F rows below it.
//!
//! The radiation momentum of a cell is (1 - W) F/c^2 + W H/c, its x1 face flux
//! Pi + W_f (P - Pi) (Pi HrPi, P the rays' face sum; W_f 0 below, 1 above the band, linear
//! over rd_n faces; W the mean of the cell's two), so with the rows' and the rays' own
//! balances the gas takes
//!   (1 - W) dm_rows + W dm_rays - h/V sum_f +-A_f l_f (W_f - W) (P_f - Pi_f),
//! l_f HrLever's lever: the momentum telescopes, the mismatch falls on the band's opaque
//! gas.  dm_rays is the impulse of the rays' accepted step, (1 - g) dt of the stage-1 and
//! g dt of the accept sweep; the latter follows the solves, which use the latest sweep's
//! drag, so what the gas is still owed (rd_p) is given over the next step, through
//! CellMomentumChange: E pays its work as any force's.
//! In the rays' cells |F| = c |H| <= c J by construction (flux_cone leaves them alone).
//!
//!  called from: rad_vet_update.cpp, closure/rad_vet_closure_td.cpp

#include <cmath>
#include <cstdio>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/grid/rad_vet_reduce.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/solve/rad_vet_flux.hpp"
#include "utils/imex_sdirk2.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RayDragKeep
//! \brief at WriteBack: the solve's force on the gas without the owed part, and its x1
//! faces' stress (slot 0 a stage-1 solve, else 1)

void RadiationVet::RayDragKeep() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack;
  if (rd_m.extent_int(0) != nmb) {
    Kokkos::realloc(rd_m, nmb, 12, u0.extent_int(2), u0.extent_int(3), u0.extent_int(4));
  }
  SolveArgs x = MakeArgs();
  auto r = rd_m;
  const int s = (t2_solve == VET_T2S_STAGE1) ? 0 : 6;
  par_for("cln_rdkeep", DevExeSpace(), 0, nmb - 1, id.ks, id.ke, id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    Real dm[3], mg[3];
    CellMomentumChange(x, CLW_X, m, k, j, i, dm, mg);
    for (int c = 0; c < 3; ++c) {
      r(m,s+c,k,j,i) = dm[c]/x.h - ((x.rdi > 0.0) ? x.rdi*x.rdp(m,c,k,j,i) : 0.0);
      r(m,s+3+c,k,j,i) = HrPi(x, CLW_X, 0, c, m, k, j, i, 0);
      if (i == x.ie) r(m,s+3+c,k,j,i+1) = HrPi(x, CLW_X, 0, c, m, k, j, i, 1);
    }
  });
  if (pmy_pack->pmesh->layered) pmy_pack->pmesh->play->FixFlux(rd_m, s + 3, 3, 0);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RayDragAlloc, RayDragRst
//! \brief the state a step hands to the next; its restart slabs: the owed impulse, the
//! accept sweep's drag (the next step's first passes), then rd_i1 and rd_x at i = 0, 1.
//! c H of the rays' cells is the stored F

void RadiationVet::RayDragAlloc() {
  const int nmb = pmy_pack->nmb_thispack;
  const int n3 = u0.extent_int(2), n2 = u0.extent_int(3), n1 = u0.extent_int(4);
  if (rd_r.extent_int(0) != nmb) Kokkos::realloc(rd_r, nmb, 2*RD_NR, n3, n2, n1);
  Kokkos::realloc(rd_p, nmb, 3, n3, n2, n1);
  Kokkos::realloc(rd_h, nmb, 3, n3, n2, n1);
  Kokkos::realloc(rd_i0, nmb);
  auto h = Kokkos::create_mirror_view(rd_i0);
  for (int m = 0; m < nmb; ++m) {
    h(m) = pmy_pack->pmesh->lloc_eachmb[pmy_pack->gids + m].lx1*
           pmy_pack->pmesh->mb_indcs.nx1;
  }
  Kokkos::deep_copy(rd_i0, h);
}

void RadiationVet::RayDragRst(const DvceArray5D<Real> &a, const int nmb,
                              const bool load) {
  if (load) RayDragAlloc();
  auto r = rd_r;
  auto p = rd_p;
  auto hn = rd_h;
  auto u0_ = u0;
  const Real i1 = rd_i1, rx = rd_x;
  par_for("cln_rdrst", DevExeSpace(), 0, nmb - 1, 0, a.extent_int(2) - 1, 0,
          a.extent_int(3) - 1, 0, a.extent_int(4) - 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    for (int c = 0; c < 3 && !load; ++c) {
      a(m,c,k,j,i) = p(m,c,k,j,i);
      a(m,3+c,k,j,i) = r(m,RD_NR+RD_D+c,k,j,i);
    }
    if (!load) a(m,6,k,j,i) = (i == 0) ? i1 : ((i == 1) ? rx : 0.0);
    for (int c = 0; c < 3 && load; ++c) {
      p(m,c,k,j,i) = a(m,c,k,j,i);
      r(m,RD_NR+RD_D+c,k,j,i) = a(m,3+c,k,j,i);
      r(m,RD_NR+RD_H+c,k,j,i) = hn(m,c,k,j,i) = u0_(m,VET_F1+c,k,j,i);
    }
  });
  if (!load) return;
  auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(),
               Kokkos::subview(a, 0, 6, 0, 0, std::make_pair(0, 2)));
  rd_i1 = static_cast<int>(std::lround(h(0)));
  rd_x = h(1);
  rd_on = true;
  rd_s = 1;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RayDragAccept
//! \brief after an accepted step's sweep: the impulse the gas is owed, the band's place for
//! the next step (a move's change of the cells' radiation momentum goes to the gas) and the
//! rays' cells' F = c H.  sd, s2: the gas's, the rays' step was sdirk2.  A run without this
//! state (fresh: after its cycle 1; a restart file without it: after its first step) ends
//! that step with the rows' force, nothing owed, and takes c H for the rows' F in the rays'
//! cells: the radiation momentum changes once, printed

void RadiationVet::RayDragAccept(const bool sd, const bool s2) {
  Mesh *pm = pmy_pack->pmesh;
  if (!cln_feedback || cln_vzero || pm->ncycle < 1 || rd_r.extent(0) == 0) return;
  auto &id = pm->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, is = id.is, ie = id.ie;
  const Real g = imex_sdirk2::Gamma(), dt = pm->dt, ic = 1.0/c_light;
  const Real r0 = s2 ? (1.0 - g)*dt : 0.0, r1 = dt - r0;
  const Real m0 = sd ? (1.0 - g)*dt : 0.0, m1 = dt - m0;
  const bool on = rd_on;
  if (!on) RayDragAlloc();
  // the band starts rd_off shells above the cut; it moves when the cut comes within 2
  // shells of it or lies rd_off + 8 below
  const int want = vray_icut + rd_off, old = rd_i1;
  if (!on || rd_i1 < vray_icut + 2 || rd_i1 > want + 8) rd_i1 = want;
  if (rd_i1 + rd_n >= pm->mesh_indcs.nx1) RadVetFatal("<rad_vet>/ray_drag: no shells above the band");
  rd_on = true;
  SolveArgs x = MakeArgs(), y = x;   // (y: the step's band)
  y.rd1 = on ? old : rd_i1;
  auto r = rd_r;
  auto mm = rd_m;
  auto p = rd_p;
  auto hn = rd_h;
  auto u0_ = u0;
  const int R1 = RD_NR;
  par_for("cln_rdacc", DevExeSpace(), 0, nmb - 1, id.ks, id.ke, id.js, id.je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real w = RdCell(y, m, i), wn = RdCell(x, m, i);
    for (int c = 0; c < 3; ++c) {
      Real o = 0.0;
      p(m,c,k,j,i) = 0.0;
      if (c >= x.rdc) continue;
      if (on && w > 0.0) {
        const Real dr = r0*r(m,RD_D+c,k,j,i) + r1*r(m,R1+RD_D+c,k,j,i);
        o = w*(dr - m0*mm(m,c,k,j,i) - m1*mm(m,6+c,k,j,i));
        for (int s = 0; s < 2 && w < 1.0; ++s) {
          const int f = i + s;
          const Real dp = r0*r(m,RD_P+c,k,j,f) + r1*r(m,R1+RD_P+c,k,j,f) -
                          m0*mm(m,3+c,k,j,f) - m1*mm(m,9+c,k,j,f);
          o -= (s ? 1.0 : -1.0)*DivW(x, 0, m, k, j, i, s)*HrLever(x, 0, c, m, j, i, s)*
               (RdFace(y, m, f) - w)*dp;
        }
      }
      const Real h1 = r(m,R1+RD_H+c,k,j,i);
      if (on) o -= (wn - w)*ic*ic*(h1 - u0_(m,VET_F1+c,k,j,i));
      p(m,c,k,j,i) = o;
      if (!on) hn(m,c,k,j,i) = u0_(m,VET_F1+c,k,j,i);
      if (wn == 1.0) u0_(m,VET_F1+c,k,j,i) = h1;
    }
  });
  if (!on) {   // (the start: what it changes)
    const auto t = GlobalSums(pmy_pack, "cln_rdst", 2,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &a, Real &b) {
      const Real v = RdCell(x, m, i)*CellVolume(x, m, k, j, i)*ic*ic;
      a += v*(r(m,R1+RD_H,k,j,i) - hn(m,0,k,j,i));
      b += v*fabs(hn(m,0,k,j,i));
    });
    if (global_variable::my_rank == 0) {
      std::cout << "<rad_vet> NOTE ray_drag starts after cycle " << pm->ncycle
                << " (no state in the restart file, or a fresh run): band at x1 faces "
                << rd_i1 << " .. " << rd_i1 + rd_n << ", ray cut " << vray_icut
                << "; nothing owed; the cells' radial radiation momentum above it goes from "
                << "the rows' F to the rays' c H: " << t[0] << " of " << t[1] << std::endl;
    }
  }
  // the L_z of the rays' levers, the gas's as lz_spin
  const auto sl = GlobalSums(pmy_pack, "cln_rdlz", 2,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &a, Real &b) {
    if (!on) return;
    a -= RdCell(y, m, i)*(r0*r(m,RD_L,k,j,i) + r1*r(m,R1+RD_L,k,j,i));
    b += RdCell(y, m, i)*CellVolume(x, m, k, j, i)*LzArm(x, m, k, j, i)*
         (r0*r(m,RD_D+2,k,j,i) + r1*r(m,R1+RD_D+2,k,j,i));
  });
  rd_x = rd_lat ? sl[0] : 0.0;
  if (cln_verbose > 0) {   // (L_z: gas, radiation, owed; out of the top, inner, seams)
    auto uh = FluidRef::Get(pmy_pack).u0;
    Real q[6];
    for (int n = 0; n < 6; n += 2) {
      const auto t = GlobalSums(pmy_pack, "cln_rdlb", 2,
      KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &a, Real &b) {
        const Real v = CellVolume(x, m, k, j, i)*LzArm(x, m, k, j, i), w = RdCell(x, m, i);
        if (n == 0) {
          a += v*uh(m,IM3,k,j,i);
          b += v*ic*((1.0 - w)*ic*u0_(m,VET_F3,k,j,i) + ic*w*r(m,R1+RD_H+2,k,j,i));
        } else if (n == 2) {
          a += v*p(m,2,k,j,i);
          b += r0*r(m,RD_T,k,j,i) + r1*r(m,R1+RD_T,k,j,i);
        } else {
          a += (i == is) ? -v*DivW(x, 0, m, k, j, i, 0)*HrLever(x, 0, 2, m, j, i, 0)*
                           (m0*mm(m,5,k,j,i) + m1*mm(m,11,k,j,i)) : 0.0;
          b += RdCell(y, m, i)*(r0*r(m,RD_S,k,j,i) + r1*r(m,R1+RD_S,k,j,i));
        }
      });
      q[n] = t[0];
      q[n+1] = t[1];
    }
    const Real lt[3] = {q[0], q[1], q[2] + rd_x};
    if (on && rd_book && global_variable::my_rank == 0) {
      std::printf("RAYDRAG L_z cycle %d gas %.15e d(gas) %.4e d(rad) %.4e d(owed) %.4e out top "
                  "%.4e inner %.4e seams %.4e sum %.4e\n", pm->ncycle, q[0], q[0] - rd_l[0],
                  q[1] - rd_l[1], lt[2] - rd_l[2], q[3], q[4], q[5], (q[0] - rd_l[0]) +
                  (q[1] - rd_l[1]) + (lt[2] - rd_l[2]) + q[3] + q[4] + q[5]);
    }
    for (int n = 0; n < 3; ++n) rd_l[n] = lt[n];
    rd_book = true;   // (the next step has this one's)
  }
  if (cln_verbose > 0) {   // (the rays' cells' balance, the owed part, the flux factors)
    Real q[4] = {0.0}, z[2] = {0.0, 0.0};
    const int n1 = id.nx1, n2 = id.nx2, n3 = id.nx3, js = id.js, ks = id.ks;
    Kokkos::parallel_reduce("cln_rdprt", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            nmb*n3*n2*n1),
    KOKKOS_LAMBDA(const int t, Real &a0, Real &a1, Real &a2, Real &a3, Real &b0, Real &b1) {
      const int i = is + t % n1, j = js + (t/n1) % n2, k = ks + (t/(n1*n2)) % n3;
      const int m = t/(n1*n2*n3);
      const Real w = RdCell(y, m, i), v = CellVolume(x, m, k, j, i);
      if (!on || !(w > 0.0)) return;
      Real f2 = 0.0;
      for (int c = 0; c < 3; ++c) f2 += SQR(u0_(m,VET_F1+c,k,j,i)*ic);
      if (w == 1.0) b0 = fmax(b0, sqrt(f2)/u0_(m,VET_E,k,j,i));
      const Real dr = v*(r0*r(m,RD_D,k,j,i) + r1*r(m,R1+RD_D,k,j,i));
      const Real fs = r0*r(m,RD_F,k,j,i) + r1*r(m,R1+RD_F,k,j,i);
      const Real dh = v*ic*ic*(r(m,R1+RD_H,k,j,i) - hn(m,0,k,j,i));
      a0 += dr + fs + dh;
      a1 += fabs(dr) + fabs(dh);
      a2 += v*fabs(p(m,0,k,j,i));
      a3 += v*p(m,0,k,j,i);
      b1 = fmax(b1, fabs(dr + fs + dh)/(fabs(dr) + fabs(fs) + fabs(dh)));
    }, q[0], q[1], q[2], q[3], Kokkos::Max<Real>(z[0]), Kokkos::Max<Real>(z[1]));
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, q, 4, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, z, 2, MPI_ATHENA_REAL, MPI_MAX, MPI_COMM_WORLD);
#endif
    if (on && global_variable::my_rank == 0) {
      std::printf("RAYDRAG cycle %d band %d..%d cut %d%s rays' radial balance %.2e (cell max "
                  "%.2e) owed/impulse |.| %.2e signed %.2e L_z levers %.3e torque %.3e max "
                  "|F|/cE %.3f\n", pm->ncycle, old, old + rd_n, vray_icut,
                  (on && old != rd_i1) ? " MOVED" : "", q[0]/fmax(q[1], 1.0e-300), z[1],
                  q[2]/fmax(q[1], 1.0e-300), q[3]/fmax(q[1], 1.0e-300), sl[0], sl[1], z[0]);
    }
  }
  par_for("cln_rdhn", DevExeSpace(), 0, nmb - 1, 0, 2, id.ks, id.ke, id.js, id.je, is, ie,
  KOKKOS_LAMBDA(const int m, const int c, const int k, const int j, const int i) {
    hn(m,c,k,j,i) = r(m,R1+RD_H+c,k,j,i);
  });
}

}  // namespace radvet
