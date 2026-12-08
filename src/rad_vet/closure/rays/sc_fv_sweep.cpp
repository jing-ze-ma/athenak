//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_fv_sweep.cpp
//! \brief <rad_vet>/ray_fv: the Cartesian slab's rays as upwind finite-volume discrete
//! ordinates (FV-DO) in place of the short characteristics.
//!
//! Per direction n the cell average I solves
//!   (q + chi) I + sum_a (|n_a|/dx_a) (Phi_out,a - Phi_in,a) = chi S + q I^n,
//! q = 1/(c h) (ScTdK; 0 steady), one face value Phi per face, U, D its upwind and
//! downwind cells:
//!   Phi = (1 + w)/2 (I_U + sigma/2) + (1 - w)/2 I_U (E_D/E_U) (1 + theta_D),
//! w = 1/(1 + alpha min(chi_U, chi_D) dx) the thick-face weight (IDORT closure_weight;
//! alpha = 0: upwind): the face blends U's reconstruction with D's, the downwind cell's
//! value taken as U's intensity times the moments' ratio E_D/E_U, theta_D the MC-limited
//! relative slope of E in D toward the face (|theta| <= 1).  U's slope is the
//! direction's own, sigma = minmod(I_U - I_UU, 2 m) >= -I_U, m the larger of the upwind
//! difference I_UU - I_UUU (this sweep) and the moments' downwind one I_U (E_D/E_U - 1)
//! in its direction: no shape comes from an earlier ray build, so Phi >= I_U (1 + w)/4
//! and I >= 0 by construction; the cell equation is piecewise linear and rising in I
//! (solved exactly between its branch points).  The photon
//! balance of every direction telescopes.  At a ray cut the inflow is the diffusion-limit
//! intensity E + 3 n . F/c (ThickI) of the cell below, the face's one value.  The sweep
//! runs the diagonal planes of the upwind order; the closure's face sums (CLN_FX, F2,
//! F3) are the same face values (ScFvFaceSums).
//!
//!  called from: rays/sc_sph_sweep.cpp (ScSweep), rad_vet_closure.cpp (TraceRays)

#include <math.h>

#include <algorithm>
#include <string>
#include <type_traits>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/closure/rays/sc_fv.hpp"

namespace radvet {


//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvMake
//! \brief the FV-DO rules of this pack (scope checks)

void RadiationVet::ScFvMake(ScFv &f) {
  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  std::string lack;
  auto need = [&](const bool ok, const char *what) {if (!ok) {lack += what;}};
  need(pm->nmb_total == 1 && global_variable::nranks == 1, " one MeshBlock;");
  need(!cln_ring, " ring = off;");
  need(ibc_x1min != VET_IBC_REFLECT && ibc_x1max != VET_IBC_REFLECT,
       " open or periodic x1 faces;");
  if (!lack.empty()) RadVetFatal("<rad_vet>/ray_fv (study) needs:" + lack);
  f.vi = vgd_i;
  f.td = ScTd();
  f.cs = vgd_cs;
  f.iw = iw;
  f.bv = vray_bf;
  f.dop = cln_feedback && vray_bf.extent_int(0) > 0;
  f.dir = vgd_dir;
  f.bmi = ibm_i;
  f.bmn = ibm_nr;
  for (int q = 0; q < 4; ++q) f.bmr[q] = ibm_ray[q];
  auto &sz = pmy_pack->pmb->mb_size.h_view(0);
  f.dx = {sz.dx1, sz.dx2, sz.dx3};
  f.nx = {indcs.nx1, indcs.nx2, indcs.nx3};
  f.per = {vet_x1per, !vet_x2open, !vet_x3open};
  f.is = indcs.is;
  f.js = indcs.js;
  f.ks = indcs.ks;
  f.i0 = vgd_scut;
  f.wb = vgd_w;
  f.nax = (indcs.nx3 > 1) ? 3 : 2;
  f.emi = VetBcEmit();
  f.bfc = vet_bc_face;
  f.iemit = VetBathLo();
  f.ihi = (ibc_x1max == VET_IBC_MARSHAK) ? iebath_x1max : 0.0;
  f.alpha = vgd_fv_alpha;
  f.slp = vgd_fv_slopes;
  f.ic = 1.0/c_light;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScSweepFv
//! \brief one FV-DO sweep of every direction in its upwind order, one launch per sweep

void RadiationVet::ScSweepFv() {
  if (vgd_xff_prep) return;
  vgd_hsweep += 1;
  ScFv f;
  ScFvMake(f);
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  // (above the ray cut only: below it the moments carry the diffusion form)
  const int n = vgd_n, n2 = indcs.nx2, n3 = indcs.nx3, m1 = indcs.nx1 - f.i0;
  // one launch per sweep, the directions independent: on a host one thread per direction
  // in its upwind order; on a device one team per direction runs the diagonal planes in
  // turn, a team barrier between planes
  if (std::is_same<DevExeSpace, Kokkos::DefaultHostExecutionSpace>::value) {
    Kokkos::parallel_for("vet_fv_sweep", Kokkos::RangePolicy<>(vgd_cur, 0, n),
    KOKKOS_LAMBDA(const int d) {
      for (int a3 = 0; a3 < n3; ++a3) {
        for (int a2 = 0; a2 < n2; ++a2) {
          for (int a1 = 0; a1 < m1; ++a1) f.Cell(d, a1, a2, a3);
        }
      }
    });
    return;
  }
  using TP = Kokkos::TeamPolicy<>;
  Kokkos::parallel_for("vet_fv_sweep", TP(vgd_cur, n, Kokkos::AUTO),
  KOKKOS_LAMBDA(const TP::member_type &tm) {
    const int d = tm.league_rank();
    for (int lv = 0; lv < m1 + n2 + n3 - 2; ++lv) {
      const int k0 = std::max(0, lv - m1 - n2 + 2), k1 = std::min(n3 - 1, lv);
      const int j0 = std::max(0, lv - k1 - m1 + 1);
      const int nj = std::min(n2 - 1, lv - k0) - j0 + 1;
      Kokkos::parallel_for(Kokkos::TeamThreadRange(tm, (k1 - k0 + 1)*nj),
      [&](const int t) {
        const int a3 = k0 + t/nj, a2 = j0 + t % nj;
        f.Cell(d, lv - a2 - a3, a2, a3);
      });
      tm.team_barrier();
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvFaceSums
//! \brief the closure's face sums from the sweep's own face values: per unit area
//! sum_d w_d n_a Phi (1, n) through each cell's low face of axis a (CLN_FX, F2, F3)

void RadiationVet::ScFvFaceSums() {
  ScFv f;
  ScFvMake(f);
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int n = vgd_n, is = indcs.is, js = indcs.js, ks = indcs.ks;
  const int n1 = indcs.nx1 - f.i0, n2 = indcs.nx2, nc = n1*n2*indcs.nx3;
  auto cs = cln_s;
  // one team per (cell, axis), lanes along the directions; the directions' fluxes in
  // team scratch, then the four sums
  using TP = Kokkos::TeamPolicy<>;
  using Scr = Kokkos::View<Real*, DevExeSpace::scratch_memory_space,
                           Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
  const int vl = std::min(32, TP::vector_length_max());
  Kokkos::parallel_for("vet_fv_faces", TP(DevExeSpace(), 3*nc, 1, vl).set_scratch_size(
                       0, Kokkos::PerTeam(Scr::shmem_size(n))),
  KOKKOS_LAMBDA(const TP::member_type &tm) {
    const int t = tm.league_rank(), a = t % 3, ci = t/3;
    const int i = f.i0 + ci % n1, j = (ci/n1) % n2, k = ci/(n1*n2);
    const int b[3] = {i, j, k};
    int l[3] = {i, j, k};
    const bool in = (a < f.nax) && f.Nb(a, 0, l);
    Scr fl(tm.team_scratch(0), n);
    Kokkos::parallel_for(Kokkos::ThreadVectorRange(tm, n), [&](const int d) {
      const Real nv = (a < f.nax) ? f.dir(d,a) : 0.0;
      const Real sg = (nv > 0.0) ? 1.0 : -1.0;
      Real phi = 0.0;
      if (nv > 0.0) {
        phi = in ? ScFv::V(f.Ff(d, l, a, sg), f.I(d, l)) : f.Bc(d, a, 0, b);
      } else if (nv < 0.0) {
        phi = ScFv::V(f.Ff(d, b, a, sg), f.I(d, b));
      }
      fl(d) = f.dir(d,3)*nv*phi;
    });
    tm.team_barrier();
    const int sl = (a == 0) ? CLN_FX : ((a == 1) ? CLN_F2 : CLN_F3);
    for (int c = 0; c < 4; ++c) {
      Real q = 0.0;
      Kokkos::parallel_reduce(Kokkos::ThreadVectorRange(tm, n),
      [&](const int d, Real &u) {u += fl(d)*((c == 0) ? 1.0 : f.dir(d,c-1));}, q);
      Kokkos::single(Kokkos::PerTeam(tm), [&]() {cs(0,sl+c,k + ks,j + js,i + is) = q;});
    }
  });
  GhostFill(cln_s, CLN_F2, 4);
  GhostFill(cln_s, CLN_F3, 4);
}

}  // namespace radvet
