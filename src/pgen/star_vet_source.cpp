//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file star_vet_source.cpp
//! \brief star_vet (piece): the source terms of a stage: gravity with the walls' mass
//! flux, the top sponge, the damping layer.
//!
//!  called from: star_vet.cpp (user_srcs_func), rad_vet's gas (StarGravMom)

#include <algorithm>
#include <cstdio>
#include <iostream>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "pgen/star_vet.hpp"

namespace star {

//----------------------------------------------------------------------------------------
//! \fn void StarGravity()
//! \brief the point-mass source with the x1 well-balanced pressure form (etotgrav), the
//! reference work of the WB kick (force_reference_work = split), the wall/top mass-flux
//! correction and the optional top sponge.

void StarGravity(Mesh *pm, const Real bdt) {
  MeshBlockPack *pmbp = pm->pmb_pack;
  auto &indcs = pm->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke;
  const int nmb1 = pmbp->nmb_thispack - 1;
  radvet::FluidRef fl = radvet::FluidRef::Get(pmbp);
  auto *ph = &fl;
  auto u0 = ph->u0;
  auto w0 = ph->w0;
  auto eos = ph->peos->eos_data;
  auto wbq0 = ph->wbq0;
  auto &area1 = pmbp->pcoord->area.x1f;
  auto &volume = pmbp->pcoord->volume;
  // the adaptive closure: F_sub once per cycle, at its first stage (before any VET solve
  // of the cycle), esrc every stage (StarMltC)
  const Real tc = StarMltC(pm, bdt)*pm->dt;
  const Real wc = StarMltW(pm->time + tc);
  const bool ad = star_ad_ && (pm->ncycle != star_ad_cyc_);
  // the closure is skipped once the ramp has ended (w(t) = 0 AND w = 0 already applied
  // to esrc): F_sub then enters nothing (esrc = w F_sub deposit, history slot 21 =
  // w L_sub), so F_sub and its clock stay FROZEN at their last values (also in the
  // restart files)
  if (ad) {
    star_ad_cyc_ = pm->ncycle;
    if (!(star_mrs_ >= 0.0 && wc == 0.0 && star_mw_ == 0.0)) StarAdaptiveUpdate(pm);
  }
  if (star_mlt_ && (wc != star_mw_ || (star_ad_ && wc > 0.0 && (ad || star_mtc_)))) {
    StarApplyMltW(pm, wc, tc);
  }
  auto htsum = [&]() {   // (repro::HistSums: layout- and rank-invariant)
    const int nx1 = ie - is + 1, nx2 = je - js + 1, nx3 = ke - ks + 1;
    array_sum::GlobalSum hs;
    repro::HistSums("star_htally", nmb1 + 1, nx3*nx2*nx1, nx1,
    KOKKOS_LAMBDA(const int &n, array_sum::GlobalSum &acc) {
      const int m = n/(nx3*nx2*nx1);
      const int k = (n/(nx2*nx1))%nx3 + ks, j = (n/nx1)%nx2 + js, i = n%nx1 + is;
      array_sum::GlobalSum h;
      for (int q = 0; q < NREDUCTION_VARIABLES; ++q) {h.the_array[q] = 0.0;}
      h.the_array[0] = u0(m,IEN,k,j,i)*volume(m,k,j,i);
      acc += h;
    }, hs);
    Real s = hs.the_array[0];
    stardrive::DetSum(&s, 1);
    return s;
  };
  StarGravMom(pmbp, bdt, u0, is, ie, js, je, ks, ke);
  // <rad_vet>/force_reference_work = split: the work of the rho a_ref part of the WB kick
  // at the stage-start velocity; the radiation pays it in its solve
  auto *pvet = pmbp->pradvet;
  if (pvet != nullptr && pvet->fref_wsplit) {
    auto aref = pvet->arad_ref;
    if (pvet->FrefWaccOn()) {
      // (time_scheme = be): the same increment also goes to the
      // accumulator the be solve makes E pay (acc = gam0 acc + increment)
      auto wacc = pvet->FrefWacc();
      const Real g0 = pvet->FrefWaccGam0(bdt, pm->dt);
      // force_reference_work_stiff: where the gas-radiation exchange is stiff they are
      // one reservoir, and paying through E (the implicit variable) is first order in
      // time;
      // the gas eint funds sigma w (explicit, Heun), E pays (1 - sigma) w, sigma = 1 -
      // exp(-dt c kP rho (1 + 4 E/eint)); eint funds at most eint/2 (the rest from E,
      // counted: CLEAN STIFFWORK)
      const bool stw = pvet->fref_wstiff, stv = stw && pvet->cln_verbose > 0;
      auto opc = pvet->opac;
      auto ur = pvet->u0;
      const Real cl = pvet->c_light, dtm = pm->dt;
      // (the counts in a reduction: one atomic per cell on one address would
      // serialise the kernel; integers, exact in any order)
      const int ni = ie - is + 1, nji = (je - js + 1)*ni, nkji = (ke - ks + 1)*nji;
      Real c3[3] = {0.0, 0.0, 0.0};
      Kokkos::parallel_reduce("star_grav_fws_x", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                              (nmb1 + 1)*nkji),
      KOKKOS_LAMBDA(const int idx, Real &n0, Real &n1, Real &n2) {
        const int m = idx/nkji, k = ks + (idx - m*nkji)/nji;
        const int j = js + (idx - m*nkji - (k - ks)*nji)/ni, i = is + idx%ni;
        const Real w = bdt*w0(m,IDN,k,j,i)*aref(m,k,j,i)*w0(m,IVX,k,j,i);
        Real sg = 0.0;
        if (stw) {
          const Real ei = fmax(w0(m,IEN,k,j,i), 1.0e-300);
          sg = 1.0 - exp(-dtm*cl*opc(m,radvet::VET_OP_P,k,j,i)*
                         (1.0 + 4.0*fmax(ur(m,radvet::VET_E,k,j,i), 0.0)/ei));
          if (w > 0.0 && sg*w > 0.5*ei) {
            sg = 0.5*ei/w;
            n0 += 1.0;
          }
          if (stv && w != 0.0) {
            n1 += 1.0;
            if (sg < 0.99) n2 += 1.0;
          }
        }
        u0(m,IEN,k,j,i) += (1.0 - sg)*w;
        wacc(m,k,j,i) = OldPart(g0, wacc(m,k,j,i)) + (1.0 - sg)*w;
      }, Kokkos::Sum<Real>(c3[0]), Kokkos::Sum<Real>(c3[1]), Kokkos::Sum<Real>(c3[2]));
      if (stw) {
#if MPI_PARALLEL_ENABLED
        MPI_Allreduce(MPI_IN_PLACE, c3, 3, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
        if (global_variable::my_rank == 0 && (c3[0] > 0.0 || stv)) {
          std::printf("CLEAN STIFFWORK cycle %d bdt %.6e capped at eint/2 %.0f | work "
                      "cells %.0f, sigma < 0.99 %.0f\n", pm->ncycle, bdt, c3[0], c3[1],
                      c3[2]);
        }
      }
    } else {
      par_for("star_grav_fws", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
      KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
        u0(m,IEN,k,j,i) += bdt*w0(m,IDN,k,j,i)*aref(m,k,j,i)*w0(m,IVX,k,j,i);
      });
    }
  }
  if (p_ledger::on) {
    // (p_ledger: the pressure form's face term at a physical x1 face, A (p - pl) inner,
    // A (pr - p) outer, the gas's momentum through it: hflx, as the WB perturbation's)
    const Real wrm = fl.mhd ? fl.pm->wb_rmax : fl.ph->wb_rmax;
    const Real wpm = fl.mhd ? fl.pm->wb_phimax : fl.ph->wb_phimax;
    auto &x1vb = pmbp->pcoord->x1v;
    auto pwcb = ph->phicc_wb, pwfb = ph->phi_wb_x1f;
    auto bcs = pmbp->pmb->mb_bcs;
    const int nj = je - js + 1, nkj = (ke - ks + 1)*nj;
    repro::ReproVal<1> v;
    Kokkos::parallel_reduce("star_grav_bf", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            (nmb1 + 1)*2*nkj),
    KOKKOS_LAMBDA(const int idx, repro::ReproVal<1> &acc) {
      const int m = idx/(2*nkj), s = (idx/nkj) % 2, k = ks + (idx % nkj)/nj;
      const int j = js + idx % nj, i = s ? ie : is;
      const BoundaryFlag f = bcs.d_view(m, s ? BoundaryFace::outer_x1
                                             : BoundaryFace::inner_x1);
      if (f == BoundaryFlag::block || f == BoundaryFlag::periodic) return;
      const Real d = w0(m,IDN,k,j,i);
      Real pl, pr, d1, d2, d3;
      WBReadCache(wbq0, WBVar::wb_pres, m, k, j, i, d1, pl, d2, pr, d3);
      const Real e_ = w0(m,IEN,k,j,i);
      const Real p = (e_ > 0.0) ? eos.Pressure(d, e_) : 0.5*(pl + pr);
      if ((wrm > 0.0 && x1vb(m,i) > wrm) || pwcb(m,k,j,i) > wpm) {
        pl = p + d*(pwcb(m,k,j,i) - pwfb(m,k,j,i));
        pr = p - d*(pwfb(m,k,j,i+1) - pwcb(m,k,j,i));
      }
      acc.s[0].Add(bdt*(s ? area1(m,k,j,i+1)*(pr - p) : area1(m,k,j,i)*(p - pl)));
    }, repro::ReproRed<1, Kokkos::HostSpace>(v));
    repro::AllMerge(v.s, 1);
    const Real a[3] = {v.s[0].Value(), 0.0, 0.0};
    p_ledger::SrcFlux(a);
  }
  p_ledger::Mark(pm, "usrc_grav");   // (gravity, the WB pressure form, fref's work)
  // the RK-exact boundary/sponge ledgers of this stage (star_drive.cpp)
  const bool hdrv = stardrive::On();
  Real de = 0.0;
  if (star_sp_rate_ > 0.0) {
    const Real e0 = hdrv ? htsum() : 0.0;
    StarSponge(pm, bdt);
    if (hdrv) de = htsum() - e0;
  }
  if (star_dmp_) {
    const Real e0 = hdrv ? htsum() : 0.0;
    StarDamp(pm, bdt);
    if (hdrv) de += htsum() - e0;
  }
  if (hdrv) {stardrive::StageLedger(pm, bdt, de);}
}

//----------------------------------------------------------------------------------------
//! \fn void StarSponge()
//! \brief the top sponge: the velocity relaxes to zero at the rate star_sponge_rate*w,
//! w = ((r - r0)/(r_top - r0))^2 above r0; the kinetic energy removed leaves the total
//! energy (the heat is not kept, so that the sponge adds no buoyancy).
//! star_sponge_mode = radial: only v_r (the transverse momenta are untouched)

void StarSponge(Mesh *pm, const Real bdt) {
  MeshBlockPack *pmbp = pm->pmb_pack;
  auto *pvet = pmbp->pradvet;
  auto &indcs = pm->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke, nmb1 = pmbp->nmb_thispack - 1;
  radvet::FluidRef fl = radvet::FluidRef::Get(pmbp);
  auto u0 = fl.u0, u1 = fl.u1;
  auto &x1v = pmbp->pcoord->x1v;
  const Real rate = star_sp_rate_, r0 = star_sp_r0_, rt = star_rtop_, spd = star_sp_dmax_;
  // the integrating-factor (Lawson) form: this stage's abscissa c (c_s = gam0_s c_{s-1} +
  // beta_s) from the integrator's weights (found by beta_s dt = bdt): u0 = fa (u0 - g1
  // u^n) + fb g1 u^n, fa = exp(-ca rate w), fb = exp(-cb rate w)
  Real c = 0.0, cp = 0.0;
  int s = -1;
  for (int q = 0; q < pvet->fref_hnst && s < 0; ++q) {
    cp = c;
    c = pvet->fref_hgam0[q]*c + pvet->fref_hbeta[q];
    if (std::abs(bdt - pvet->fref_hbeta[q]*pm->dt) <= 1.0e-12*bdt) s = q;
  }
  if (s < 0) StarFatal("the top sponge: no rk1/rk2/rk3 stage has this beta dt",
                       __FILE__, __LINE__);
  const Real ca = (c - cp)*pm->dt, cb = c*pm->dt, g1 = 1.0 - pvet->fref_hgam0[s];
  // (p_ledger: two passes, the low-density branch, a velocity clamp, its own: flr_sp)
  const int nsp = p_ledger::on ? 2 : 1;
  if (star_sp_rad_) {
    for (int sp = 0; sp < nsp; ++sp) {
    par_for("star_sponge_r", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const Real r = x1v(m,i);
      const bool low = (u1(m,IDN,k,j,i) < spd);
      if ((r <= r0 && !low) || (nsp == 2 && low != (sp == 1))) return;
      const Real w = low ? 1.0 : SQR((r - r0)/(rt - r0));
      const Real f = exp(-ca*rate*w);
      const Real ke1 = 0.5*SQR(u0(m,IM1,k,j,i))/u0(m,IDN,k,j,i);
      u0(m,IM1,k,j,i) = f*u0(m,IM1,k,j,i) + (exp(-cb*rate*w) - f)*g1*u1(m,IM1,k,j,i);
      u0(m,IEN,k,j,i) -= ke1 - 0.5*SQR(u0(m,IM1,k,j,i))/u0(m,IDN,k,j,i);
    });
    p_ledger::Mark(pm, sp ? "sponge_low" : "sponge");
    }
    return;
  }
  const bool hcsg = pm->use_cubed_sphere;   // metric KE (StarKeCs)
  auto hccl = pmbp->pcoord->cos_cell;
  for (int sp = 0; sp < nsp; ++sp) {
  par_for("star_sponge", DevExeSpace(), 0, nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real r = x1v(m,i);
    const bool low = (u1(m,IDN,k,j,i) < spd);
    if ((r <= r0 && !low) || (nsp == 2 && low != (sp == 1))) return;
    const Real w = low ? 1.0 : SQR((r - r0)/(rt - r0));
    const Real f = exp(-ca*rate*w);
    const Real d = u0(m,IDN,k,j,i);
    const Real ke0 = hcsg ? StarKeCs(u0(m,IM1,k,j,i), u0(m,IM2,k,j,i), u0(m,IM3,k,j,i), d,
                                     hccl(m,k,j))
                          : 0.5*(SQR(u0(m,IM1,k,j,i)) + SQR(u0(m,IM2,k,j,i))
                          + SQR(u0(m,IM3,k,j,i)))/d;
    const Real fu = (exp(-cb*rate*w) - f)*g1;
    const Real m1 = f*u0(m,IM1,k,j,i) + fu*u1(m,IM1,k,j,i);
    const Real m2 = f*u0(m,IM2,k,j,i) + fu*u1(m,IM2,k,j,i);
    const Real m3 = f*u0(m,IM3,k,j,i) + fu*u1(m,IM3,k,j,i);
    u0(m,IM1,k,j,i) = m1;
    u0(m,IM2,k,j,i) = m2;
    u0(m,IM3,k,j,i) = m3;
    u0(m,IEN,k,j,i) -= ke0 - (hcsg ? StarKeCs(m1, m2, m3, d, hccl(m,k,j))
                                   : 0.5*(SQR(m1) + SQR(m2) + SQR(m3))/d);
  });
  p_ledger::Mark(pm, sp ? "sponge_low" : "sponge");
  }
}

//----------------------------------------------------------------------------------------
//! \fn void StarDampSetup()
//! \brief the damping layer's keys (problem/star_damp_n > 0 turns it on; nothing is
//! recorded otherwise): star_damp_n = N at r_in [1/time], star_damp_gmax = the peak rate
//! in N (3), star_damp_d = the depth in g-wave radial wavelengths lambda_g =
//! 2 pi r_in/(sqrt(l(l+1)) sqrt(3)) of degree star_damp_l (16) at omega = N/2 (1.5);
//! star_damp_head = true: the layer is the geometric head below x1min (mesh/x1_head_*)
//! instead.

void StarDampSetup(ParameterInput *pin, Mesh *pm) {
  star_dmp_ = pin->DoesParameterExist("problem", "star_damp_n") &&
              pin->GetReal("problem", "star_damp_n") > 0.0;
  if (!star_dmp_) return;
  MeshBlockPack *pmbp = pm->pmb_pack;
  const Real bn = pin->GetReal("problem", "star_damp_n");
  const Real gm = bn*pin->GetOrAddReal("problem", "star_damp_gmax", 3.0);
  const Real dl = pin->GetOrAddReal("problem", "star_damp_d", 1.5);
  const Real ld = pin->GetOrAddReal("problem", "star_damp_l", 16.0);
  // star_damp_head = true: the layer is the mesh's geometric head (mesh/x1_head_*)
  const bool dhd = pin->GetOrAddBoolean("problem", "star_damp_head", false);
  const Real rin = pm->x1min_phys;
  const Real dd = dhd ? pm->x1min_grid - rin
                      : dl*2.0*M_PI*rin/(std::sqrt(ld*(ld + 1.0))*std::sqrt(3.0));
  if (!(gm > 0.0) || !(dd > 0.0)) {
    StarFatal("problem/star_damp_gmax and star_damp_d must be > 0", __FILE__, __LINE__);
  }
  // the radius of every global x1 index (each rank's rows, merged)
  auto &indcs = pm->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, nx1b = indcs.nx1;
  const int c1 = x1rows::Ie(pm) + 2;
  auto hx = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pmbp->pcoord->x1v);
  auto hr = Kokkos::create_mirror_view_and_copy(HostMemSpace(), star_x1r_);
  std::vector<Real> rg(c1, -1.0e300);
  for (int m=0; m<pmbp->nmb_thispack; ++m) {
    for (int i=is; i<=ie; ++i) {
      const int g = i + nx1b*hr(m);
      rg[g] = std::max(rg[g], hx(m,i));
    }
  }
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, rg.data(), c1, MPI_ATHENA_REAL, MPI_MAX, MPI_COMM_WORLD);
#endif
  star_dmp_rth_.assign(c1, 0.0);
  star_dmp_g1_ = -1;
  for (int g=is; g<c1; ++g) {
    const Real r = rg[g];
    if (r > -1.0e299 && r < rin + dd) {
      star_dmp_rth_[g] = gm*SQR(std::sin(0.5*M_PI*(rin + dd - r)/dd));
      star_dmp_g1_ = std::max(star_dmp_g1_, g);
    }
  }
  if (star_dmp_g1_ < is) {
    StarFatal("problem/star_damp_d: the layer holds no cell", __FILE__, __LINE__);
  }
  Kokkos::realloc(star_dmp_rt_, c1);
  auto hrt = Kokkos::create_mirror_view(HostMemSpace(), star_dmp_rt_);
  for (int g=0; g<c1; ++g) hrt(g) = star_dmp_rth_[g];
  Kokkos::deep_copy(star_dmp_rt_, hrt);
  if (global_variable::my_rank == 0) {
    std::cout << "star_damp: layer r_in .. r_in + " << dd << " (" << star_dmp_g1_ - is + 1
              << " cells), gmax " << gm << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn Real StarETot()
//! \brief the conserved energy of w0: eint + KE + rho Phi (etotgrav), under <mhd> without
//! |B|^2/2 (the layer does not touch the field); v2, v3 on the cubed sphere's unit
//! tangents, whose angle has the cosine c (else 0)

KOKKOS_INLINE_FUNCTION
Real StarETot(const DvceArray5D<Real> &w0, const DvceArray4D<Real> &phi, const Real c,
              const int m, const int k, const int j, const int i) {
  const Real v1 = w0(m,IVX,k,j,i), v2 = w0(m,IVY,k,j,i), v3 = w0(m,IVZ,k,j,i);
  return w0(m,IEN,k,j,i) + w0(m,IDN,k,j,i)*(phi(m,k,j,i) +
         0.5*(v1*v1 + v2*v2 + v3*v3 + 2.0*c*v2*v3));
}

//----------------------------------------------------------------------------------------
//! \fn void StarDamp()
//! \brief the damping layer (StarDampSetup), a source of the stage, evaluated like the
//! fluxes on the stage's state w0: du/dt = -a(r) (u - <u>) for the LATERAL deviations of
//! rho and E from their shell means, -a(r) m for the momenta.  So it has the Heun weights
//! and second order with the radiation's stage solves (a factor on u0 alone would miss
//! what the stage-1 solve adds later).  Explicit: a is cut at 0.5/dt.  The shell
//! means are not touched: every shell keeps its mass and energy (the kinetic energy
//! removed stays in E: heat); <q> are exact shell sums.

void StarDamp(Mesh *pm, const Real bdt) {
  MeshBlockPack *pmbp = pm->pmb_pack;
  auto &indcs = pm->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke, nmb = pmbp->nmb_thispack, nx1b = indcs.nx1;
  radvet::FluidRef fl = radvet::FluidRef::Get(pmbp);
  auto u0 = fl.u0, w0 = fl.w0;
  auto phc = fl.phicc0;
  auto &volume = pmbp->pcoord->volume;
  const bool cs = pm->use_cubed_sphere;
  auto ccl = pmbp->pcoord->cos_cell;
  auto x1r = star_x1r_;
  auto rt = star_dmp_rt_;
  const int g1 = star_dmp_g1_, c1 = rt.extent_int(0);
  const Real amax = 0.5/pm->dt;   // (explicit: stable; the stars have a dt < 0.02)
  if (star_dmp_rth_[is] > amax && global_variable::my_rank == 0) {
    std::printf("CLEAN WARNING cycle %d: the damping layer's rate is cut at 0.5/dt\n",
                pm->ncycle);
  }
  std::vector<Real> rs;
  repro::ShellSums("star_dmp_shell", 3, c1, nmb, ks, ke, js, je, is, g1,
                   KOKKOS_LAMBDA(const int q, const int m, const int k, const int j,
                                 const int g) {
    const int i = g - nx1b*x1r(m);
    if (i < is || i > ie) {return static_cast<Real>(0.0);}
    const Real v = volume(m,k,j,i);
    if (q == 0) {return v;}
    return v*((q == 1) ? w0(m,IDN,k,j,i) :
                         StarETot(w0, phc, cs ? ccl(m,k,j) : 0.0, m, k, j, i));
  }, rs);
  DvceArray2D<Real> qm("star_dmp_mean", 2, c1);
  auto hq = Kokkos::create_mirror_view(qm);
  Kokkos::deep_copy(hq, 0.0);
  for (int q=0; q<2; ++q) {
    for (int g=is; g<=g1; ++g) {
      if (rs[g] > 0.0) hq(q,g) = rs[static_cast<size_t>(q + 1)*c1 + g]/rs[g];
    }
  }
  Kokkos::deep_copy(qm, hq);
  par_for("star_damp", DevExeSpace(), 0, nmb - 1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const int g = i + nx1b*x1r(m);
    if (g > g1) return;
    const Real b = bdt*fmin(rt(g), amax), d = w0(m,IDN,k,j,i);
    if (!(b > 0.0)) return;
    const Real v2 = w0(m,IVY,k,j,i), v3 = w0(m,IVZ,k,j,i), c = cs ? ccl(m,k,j) : 0.0;
    const Real e = StarETot(w0, phc, c, m, k, j, i);
    u0(m,IDN,k,j,i) -= b*(d - qm(0,g));
    u0(m,IM1,k,j,i) -= b*d*w0(m,IVX,k,j,i);
    u0(m,IM2,k,j,i) -= b*d*(v2 + c*v3);
    u0(m,IM3,k,j,i) -= b*d*(v3 + c*v2);
    u0(m,IEN,k,j,i) -= b*(e - qm(1,g));
  });
  p_ledger::Mark(pm, "damp");
}

//----------------------------------------------------------------------------------------
//! \fn void StarGravMom()
//! \brief StarGravity's momentum source (the x1 WB pressure form) on
//! u over the cells [il, iu] x [jl, ju] x [kl, ku], from w0 and this stage's WB cache;
//! also Hydro::fofc_trial_src (the FOFC trial state, ghosts included)

void StarGravMom(MeshBlockPack *pmbp, const Real bdt, DvceArray5D<Real> &u,
                 const int il, const int iu, const int jl, const int ju, const int kl,
                 const int ku) {
  const int nmb1 = pmbp->nmb_thispack - 1;
  radvet::FluidRef fl = radvet::FluidRef::Get(pmbp);
  auto *ph = &fl;
  auto w0 = ph->w0;
  auto eos = ph->peos->eos_data;
  auto wbq0 = ph->wbq0;
  auto &area1 = pmbp->pcoord->area.x1f;
  auto &volume = pmbp->pcoord->volume;
  // outside the fluid's WB window (x1v > wb_rmax > 0 or phicc_wb >
  // wb_phimax, the cells whose x1 reconstruction is plain) the cached hydrostatic walk
  // describes no supported atmosphere (H << dr above a star): its face pressures fall by
  // orders of magnitude across the cell and the pressure form over-pulls the gas.  There,
  // and wherever wb_guard flattened the walk (WBFlat), the face pressures are walked at
  // the CELL density, pl = p + d (Phi_c - Phi_l), pr = p - d (Phi_r - Phi_c): the plain
  // -rho dPhi_wb/dr in the same face form and on the same effective potential (the a_ref
  // split and the energy flux are untouched)
  const Real wrmax = fl.mhd ? fl.pm->wb_rmax : fl.ph->wb_rmax;
  const Real wphmax = fl.mhd ? fl.pm->wb_phimax : fl.ph->wb_phimax;
  auto &x1v = pmbp->pcoord->x1v;
  auto pwc = ph->phicc_wb, pwf = ph->phi_wb_x1f;
  par_for("star_grav", DevExeSpace(), 0, nmb1, kl, ku, jl, ju, il, iu,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real d = w0(m,IDN,k,j,i);
    Real pl, pr, d1, d2, d3;
    WBReadCache(wbq0, WBVar::wb_pres, m, k, j, i, d1, pl, d2, pr, d3);
    const Real e_ = w0(m,IEN,k,j,i);
    const Real p = (e_ > 0.0) ? eos.Pressure(d, e_) : 0.5*(pl + pr);
    if ((wrmax > 0.0 && x1v(m,i) > wrmax) || pwc(m,k,j,i) > wphmax ||
        WBFlat(d1, pl, d2, pr, d3)) {
      pl = p + d*(pwc(m,k,j,i) - pwf(m,k,j,i));
      pr = p - d*(pwf(m,k,j,i+1) - pwc(m,k,j,i));
    }
    u(m,IM1,k,j,i) += bdt*(area1(m,k,j,i+1)*(pr - p) + area1(m,k,j,i)*(p - pl))
                       /volume(m,k,j,i);
  });
}

}  // namespace star
