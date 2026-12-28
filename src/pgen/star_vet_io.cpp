//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file star_vet_io.cpp
//! \brief star_vet (piece): the history (StarHist), the restart payload
//! (StarAdaptiveRstWrite) and StarFinal.

#include <vector>

#include "driver/dt_retry.hpp"
#include "pgen/star_vet.hpp"
#include "diffusion/resistivity.hpp"
#include "rad_vet/solve/rad_vet_faces.hpp"
#include "utils/x1_rows.hpp"

namespace star {

//----------------------------------------------------------------------------------------
//! \fn void StarHist()
//! \brief history columns, all plain sums (star_vet.cpp's file header).  Etot = gas
//! total energy (conserved IEN incl. kinetic and the static potential) + radiation
//! energy: with closed walls its rate is L_in - L_top(lab) (the comoving L_top differs
//! from it by O(v/c)).
//! L_in, L_top: the energy the step put through the x1 boundary faces over its dt, a step
//! mean in the row of t^{n+1}: second order as the value at t^{n+1} - dt/2; against the
//! row's own time they lag by dt/2 dL/dt.  Sum L dt is the energy that left.
//! Mdot_top is the mass really leaving through the top (the inflow part is removed by
//! StarWallFlux), Min_top the inflow that was removed.
//! M_hflx, E_hflx, Lz_hflx: the hydro's mass, energy (IEN) and L_z leaving through the
//! physical x1 faces over the step, as rates (am_bflx, hydro_am.hpp: the RK-weighted
//! fluxes); Lz_rflx: the radiation's torque through them over the step (its stress
//! torque at the x3 faces, LzBook's rbt); Lz_tot: the L_z of gas + radiation (LzTotal,
//! incl. the L_z ledger), so that d M_tot/dt = -M_hflx and d Lz_tot/dt = -(Lz_hflx +
//! Lz_rflx) close in the history.  M_hflx_in .. Lz_hflx_out: the same of the inner and
//! the outer x1 face alone (their sum: M_hflx ..), Lz_rflx_in / _out the radiation's
//! (its energy: L_in, L_top); Lz_ledger: the ledger's part of Lz_tot, so gas + radiation
//! alone hold Lz_tot - Lz_ledger; dt_retry: the run's retried steps; dt_capped: its
//! cycles under the dt_retry cap.

void StarHist(HistoryData *pdata, Mesh *pm) {
  MeshBlockPack *pmbp = pm->pmb_pack;
  // w_mlt, L_MLT (= w max_faces F_MLT r^2 Omega) only with mlt_flux_frozen
  // F4: + P_esrc (power the explicit source puts into E, (chat/c) sum esrc V: the step's
  // mean, as L_in and L_top) and P_sponge (kinetic-energy loss rate of the top sponge at
  // this state), the two non-flux terms of d Etot/dt = L_in - L_top + P_esrc - P_sponge
  const int nb = star_mlt_ ? 22 : 20;
  // The luminosities are the step's: the energy its solves moved through a shell over dt
  // (RadiationVet::StepLum).  L_midLab = L_midE, L_intLab = L_intE: the lab-frame flux,
  // with the radiation the gas carries: not a star's luminosity.  L_bot (face is+1),
  // L_midC, L_intC, L_r0: the comoving part, less (4/3) v E of the same solves (v, E the
  // face means; thick D = 1/3).  Before the run's first step (no step yet): the state's
  // face flux
  pdata->nhist = nb + 22;
  const char *lab[44] = {"L_bot", "L_midLab", "L_intLab", "L_top", "L_in", "E_rad",
                         "e_gas", "M_int", "KE_int", "KEr_int", "Mr_int", "PV_int",
                         "V_int", "M_tot", "Mdot_top", "Mdot_bot", "Etot", "Min_top",
                         "v1sq_wall", "Picard", "w_mlt", "L_MLT", "P_esrc", "P_sponge",
                         "M_hflx", "E_hflx", "Lz_hflx", "Lz_rflx", "Lz_tot", "L_midE",
                         "L_intE", "L_midC", "L_intC", "dt_retry", "M_hflx_in",
                         "E_hflx_in", "Lz_hflx_in", "M_hflx_out", "E_hflx_out",
                         "Lz_hflx_out", "Lz_ledger", "Lz_rflx_in", "Lz_rflx_out",
                         "dt_capped"};
  for (int n=0; n<nb; ++n) pdata->label[n] = lab[n];
  for (int n=0; n<22; ++n) pdata->label[nb+n] = lab[22+n];
  auto &indcs = pm->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, nx1 = indcs.nx1;
  const int js = indcs.js, nx2 = indcs.nx2, ks = indcs.ks, nx3 = indcs.nx3;
  // the face picks by global x1 index g = i + nx1 lx1 (each face counted once): L_mid
  // at the mesh's middle face, the x1min / x1max picks in the inner / outer row only
  const int imid = is + pm->mesh_indcs.nx1/2, gie = x1rows::Ie(pm);
  auto x1r = star_x1r_;
  const int nkji = nx3*nx2*nx1, nji = nx2*nx1;
  radvet::FluidRef fl = radvet::FluidRef::Get(pmbp);
  auto *ph = &fl;
  auto w0 = ph->w0;
  auto u0 = ph->u0;
  auto fl1 = ph->uflx->x1f;
  auto mn = star_min_;
  auto eos = ph->peos->eos_data;
  auto *pvet = pmbp->pradvet;
  auto ur = pvet->u0;
  auto ff0 = pvet->f0x1;
  const bool haveff = (ff0.extent_int(0) > 0);
  auto &x1v = pmbp->pcoord->x1v;
  auto &x1f = pmbp->pcoord->xx1f;
  auto &area1 = pmbp->pcoord->area.x1f;
  auto &volume = pmbp->pcoord->volume;
  const Real rint = star_rint_, fin = star_fin_;   // hg262-drive
  // clean staggered: L_in / L_top = the energy the step's solves put through the x1
  // faces over dt (BoundaryEnergyAcc), the flux that moved E
  const bool lac = pvet->cln_ldt > 0.0 && pvet->cln_lacc.extent_int(0) > 0;
  const bool hpf = pvet->t2pf1_ok && pvet->t2pf1.extent_int(0) > 0;
  auto pf1 = pvet->t2pf1;
  const Real icc = pvet->c_light/pvet->chat;
  const bool hsl = pvet->cln_slip.size() > 0;   // (advect_face = hydro: its velocity)
  auto sl_ = pvet->cln_slip;
  const radvet::SolveArgs xa = pvet->MakeArgs();   // (CarriedE)
  const bool x1w = pm->X1Uneven();
  auto lacc = pvet->cln_lacc;
  const Real ildt = lac ? 1.0/pvet->cln_ldt : 0.0;
  // v1sq_wall: mean v_r^2 over the wall (first active) cells of the whole mesh (a
  // layered mesh: the cells of its first x1 row)
  const int fw = pm->LayF(0), fw3 = pm->three_d ? fw : 1;
  const Real inwall = 1.0/(static_cast<Real>(pm->mesh_indcs.nx2/fw)*
                           (pm->mesh_indcs.nx3/fw3));
  const bool eso = pvet->esrc_on;
  auto es_ = pvet->esrc;
  const Real chc = pvet->chat/pvet->c_light;
  const Real sprate = star_sp_rate_, spr0 = star_sp_r0_;
  const Real sprt = star_rtop_, spd = star_sp_dmax_;
  const bool sprad = star_sp_rad_;
  const bool hcsh = pm->use_cubed_sphere;   // metric KE
  auto hccl_ = pmbp->pcoord->cos_cell;
  array_sum::GlobalSum sum_this;
  repro::HistSums("star_hist", pmbp->nmb_thispack, nkji, nx1,
  KOKKOS_LAMBDA(const int &idx, array_sum::GlobalSum &msum) {
    const int m = idx/nkji;
    int k = (idx - m*nkji)/nji;
    int j = (idx - m*nkji - k*nji)/nx1;
    const int i = (idx - m*nkji - k*nji - j*nx1) + is;
    k += ks;
    j += js;
    const int g = i + nx1*x1r(m);
    const bool ib = (g == is), it = (g == gie);   // (the wall / top cell)
    array_sum::GlobalSum h;
    for (int n=0; n<NREDUCTION_VARIABLES; ++n) h.the_array[n] = 0.0;
    const Real vol = volume(m,k,j,i);
    if (haveff) {
      if (ib && !hpf) h.the_array[0] = ff0(m,k,j,i+1)*area1(m,k,j,i+1);
      if (g == imid) h.the_array[1] = ff0(m,k,j,i)*area1(m,k,j,i);
      if (x1f(m,i) <= rint && x1f(m,i+1) > rint) {
        h.the_array[2] = ff0(m,k,j,i)*area1(m,k,j,i);
      }
      if (it) h.the_array[3] = ff0(m,k,j,i+1)*area1(m,k,j,i+1);
    }
    const Real gl = radvet::FaceMeanL(x1f, x1w, m, i), gr = 1.0 - gl;
    const Real vf = gl*w0(m,IVX,k,j,i-1) + gr*w0(m,IVX,k,j,i) +
                    (hsl ? sl_(m,0,k,j,i) : 0.0);
    const Real ef = gl*ur(m,radvet::VET_E,k,j,i-1) + gr*ur(m,radvet::VET_E,k,j,i);
    Real cof = 4.0*vf*ef*area1(m,k,j,i)/3.0;
    // (the E that moves with the gas is CarriedE)
    if (g > is) {
      auto e = [&](const int o) {return ur(m,radvet::VET_E,k,j,i+o);};
      cof += vf*(radvet::CarriedE(xa, 0, m, k, j, i, vf, ef, e) - ef)*area1(m,k,j,i);
    }
    if (hpf && g == imid) h.the_array[24] = icc*pf1(m,0,k,j,i)*area1(m,k,j,i);
    if (hpf && g == imid) h.the_array[26] = h.the_array[24] - cof;
    if (hpf && g == is + 1) h.the_array[0] = icc*pf1(m,0,k,j,i)*area1(m,k,j,i) - cof;
    if (hpf && x1f(m,i) <= rint && x1f(m,i+1) > rint) {
      h.the_array[25] = icc*pf1(m,0,k,j,i)*area1(m,k,j,i);
      h.the_array[27] = h.the_array[25] - cof;
    }
    if (it && lac) h.the_array[3] = lacc(m,1,k,j)*ildt;
    if (ib) h.the_array[4] = lac ? lacc(m,0,k,j)*ildt : fin*area1(m,k,j,i);
    h.the_array[5] = ur(m,radvet::VET_E,k,j,i)*vol;
    h.the_array[6] = w0(m,IEN,k,j,i)*vol;
    h.the_array[13] = w0(m,IDN,k,j,i)*vol;
    if (it) {
      const Real fm = fl1(m,IDN,k,j,i+1)*area1(m,k,j,i+1);
      h.the_array[14] = (fm > 0.0) ? fm : 0.0;
      h.the_array[17] = mn(m,k,j)*area1(m,k,j,i+1);
    }
    if (ib) {
      h.the_array[15] = fl1(m,IDN,k,j,i)*area1(m,k,j,i);
      h.the_array[18] = SQR(w0(m,IVX,k,j,i))*inwall;
    }
    h.the_array[16] = (u0(m,IEN,k,j,i) + ur(m,radvet::VET_E,k,j,i))*vol;
    if (eso) h.the_array[22] = chc*es_(m,k,j,i)*vol;
    if (sprate > 0.0) {
      const Real r = x1v(m,i);
      const Real d = u0(m,IDN,k,j,i);
      const bool low = (d < spd);
      if (r > spr0 || low) {
        const Real wsp = low ? 1.0 : SQR((r - spr0)/(sprt - spr0));
        const Real kes = sprad ? 0.5*SQR(u0(m,IM1,k,j,i))/d
                               : (hcsh ? StarKeCs(u0(m,IM1,k,j,i), u0(m,IM2,k,j,i),
                                                  u0(m,IM3,k,j,i), d, hccl_(m,k,j))
                               : 0.5*(SQR(u0(m,IM1,k,j,i)) + SQR(u0(m,IM2,k,j,i))
                                      + SQR(u0(m,IM3,k,j,i)))/d);
        h.the_array[23] = 2.0*sprate*wsp*kes*vol;
      }
    }
    if (x1v(m,i) <= rint) {
      const Real d = w0(m,IDN,k,j,i);
      const Real v1 = w0(m,IVX,k,j,i), v2 = w0(m,IVY,k,j,i), v3 = w0(m,IVZ,k,j,i);
      h.the_array[7] = d*vol;
      // w0 holds the CONTRAVARIANT v^a on the cubed sphere
      h.the_array[8] = hcsh ? 0.5*d*(v1*v1 + v2*v2 + v3*v3
                                     + 2.0*hccl_(m,k,j)*v2*v3)*vol
                            : 0.5*d*(v1*v1 + v2*v2 + v3*v3)*vol;
      h.the_array[9] = 0.5*d*v1*v1*vol;
      h.the_array[10] = d*v1*vol;
      h.the_array[11] = eos.Pressure(d, w0(m,IEN,k,j,i))*vol;
      h.the_array[12] = vol;
    }
    msum += h;
  }, sum_this);
  for (int n=0; n<20; ++n) pdata->hdata[n] = sum_this.the_array[n];
  pdata->hdata[nb] = sum_this.the_array[22];
  pdata->hdata[nb+1] = sum_this.the_array[23];
  const bool stl = pvet->StepLumOk(), rk1 = (global_variable::my_rank == 0);
  if (stl) {   // (sums over all ranks: rank 0 contributes)
    std::vector<Real> xf, xv;
    x1rows::Grid(pmbp, &xf, &xv);
    int gint = -1;
    for (int g = is; g <= gie; ++g) {
      if (xf[g] <= rint && xf[g+1] > rint) gint = g;
    }
    auto lum = [&](const int g, const bool com) {
      return (rk1 && g >= 0) ? pvet->StepLum(g, com) : 0.0;
    };
    pdata->hdata[0] = lum(is + 1, true);
    pdata->hdata[nb] = rk1 ? pvet->cln_lsrc/pvet->cln_lsdt : 0.0;
    pdata->hdata[1] = sum_this.the_array[24] = lum(imid, false);
    pdata->hdata[2] = sum_this.the_array[25] = lum(gint, false);
    sum_this.the_array[26] = lum(imid, true);
    sum_this.the_array[27] = lum(gint, true);
  }
  // M_hflx, E_hflx, Lz_hflx: the step's am_bflx over its dt (0 without the module)
  pdata->hdata[nb+7] = sum_this.the_array[24];
  pdata->hdata[nb+8] = sum_this.the_array[25];
  pdata->hdata[nb+9] = sum_this.the_array[26];
  pdata->hdata[nb+10] = sum_this.the_array[27];
  for (int n=0; n<3; ++n) pdata->hdata[nb+2+n] = 0.0;
  for (int n=0; n<6; ++n) pdata->hdata[nb+12+n] = 0.0;
  hydro::AmModule *pam = hydro::AmModuleOf(pmbp);
  if (pam != nullptr && pam->am_bflx.extent_int(0) > 0 && pam->am_bdt > 0.0) {
    auto bf = pam->am_bflx;
    const int nkj = nx3*nx2;
    // under RKG super-steps the diffusion's Poynting flux is not in the RK stages'
    // fluxes: its mean over the step's two halves (Resistivity::rkg_bflx, slots 4|5)
    Resistivity *prs = (pmbp->pmhd != nullptr) ? pmbp->pmhd->presist : nullptr;
    const bool rkb = (prs != nullptr) && prs->track_x1_bflx &&
                     prs->rkg_bflx.extent_int(0) == pmbp->nmb_thispack;
    auto rb = rkb ? prs->rkg_bflx : DvceArray4D<Real>();
    auto ar1 = pmbp->pcoord->area.x1f;
    auto &bcs = pmbp->pmb->mb_bcs;
    const Real bdt = pam->am_bdt;
    array_sum::GlobalSum fsum;
    repro::HistSums("star_hflx", pmbp->nmb_thispack, nkj, 1,
    KOKKOS_LAMBDA(const int &idx, array_sum::GlobalSum &msum) {
      const int m = idx/nkj, k = (idx - m*nkj)/nx2 + ks, j = idx%nx2 + js;
      array_sum::GlobalSum h;
      for (int n=0; n<NREDUCTION_VARIABLES; ++n) h.the_array[n] = 0.0;
      for (int n=0; n<3; ++n) h.the_array[n] = bf(m,n,0,k,j) + bf(m,n,1,k,j);
      for (int n=0; n<6; ++n) h.the_array[3+n] = bf(m,n%3,n/3,k,j);   // (in, out)
      for (int s=0; rkb && s<2; ++s) {
        const BoundaryFlag f = bcs.d_view(m, s ? BoundaryFace::outer_x1
                                               : BoundaryFace::inner_x1);
        if (f == BoundaryFlag::block || f == BoundaryFlag::periodic) continue;
        const Real q = (s ? bdt : -bdt)*rb(m,4+s,k,j)*ar1(m,k,j,s ? ie+1 : is);
        h.the_array[1] += q;
        h.the_array[4+3*s] += q;
      }
      msum += h;
    }, fsum);
    for (int n=0; n<3; ++n) pdata->hdata[nb+2+n] = fsum.the_array[n]/pam->am_bdt;
    for (int n=0; n<6; ++n) pdata->hdata[nb+12+n] = fsum.the_array[3+n]/pam->am_bdt;
  }
  // (a global value: rank 0 contributes)
  const Real lzt = pvet->LzTotal();
  pdata->hdata[nb+5] = (global_variable::my_rank == 0) ? pvet->cln_lzrf : 0.0;
  pdata->hdata[nb+6] = (global_variable::my_rank == 0) ? lzt : 0.0;
  const bool rk0 = (global_variable::my_rank == 0);
  pdata->hdata[nb+18] = (rk0 && pvet->cln_lzbook) ? pvet->cln_lzl + pvet->cln_lzp : 0.0;
  pdata->hdata[nb+19] = rk0 ? pvet->cln_lzif : 0.0;
  pdata->hdata[nb+20] = rk0 ? pvet->cln_lzrf - pvet->cln_lzif : 0.0;
  if (star_mlt_) {
    // host values, summed over ranks by the history output: rank 0 contributes
    const bool r0 = (global_variable::my_rank == 0);
    pdata->hdata[20] = r0 ? star_mw_ : 0.0;
    pdata->hdata[21] = r0 ? star_mw_*(star_ad_ ? star_lsub_ : star_lmx_) : 0.0;
  }
  // Picard: mean passes per implicit solve since the previous history output (the
  // counters are MPI_MAX-reduced, identical on every rank: rank 0 contributes)
  pdata->hdata[19] = 0.0;
  if (global_variable::my_rank == 0) {
    const Real dn = pvet->impl_nstep - star_pic_n0_, ds = pvet->impl_itsum - star_pic_s0_;
    pdata->hdata[19] = (dn > 0.0) ? ds/dn : 0.0;
    star_pic_n0_ = pvet->impl_nstep;
    star_pic_s0_ = pvet->impl_itsum;
  }
  // dt_retry: the run's retried steps so far (a global count: rank 0 contributes)
  pdata->hdata[nb+11] = (global_variable::my_rank == 0) ?
                        static_cast<Real>(dtretry::g_nretry) : 0.0;
  pdata->hdata[nb+21] = (global_variable::my_rank == 0) ?
                        static_cast<Real>(dtretry::g_ncap) : 0.0;
  if (pm->use_x1_head) {
    // mesh/x1_head_*: at the old inner face x1min (global face is + x1_head_n) the
    // COMOVING radiative L (as L_bot: the face flux less (4/3) v E; the lab-frame flux
    // follows every radial motion of the opaque gas) and <v_r^2> of the cell above it
    const int g0 = is + static_cast<int>(pm->fStretchRPoly[NSTRETCH_R_XHEAD_OFF]);
    const int nmbh = pmbp->nmb_thispack;
    Real sl = 0.0, sv = 0.0;
    Kokkos::parallel_reduce("star_r0_l", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            nmbh*nkji),
    KOKKOS_LAMBDA(const int n, Real &a) {
      const int m = n/nkji, k = ks + (n/nji) % nx3, j = js + (n/nx1) % nx2;
      const int i = is + n % nx1;
      if (i + nx1*x1r(m) != g0) return;
      // (before the first step only)
      if (haveff || hpf) {
        const Real gl = radvet::FaceMeanL(x1f, x1w, m, i), gr = 1.0 - gl;
        const Real vf = gl*w0(m,IVX,k,j,i-1) + gr*w0(m,IVX,k,j,i) +
                        (hsl ? sl_(m,0,k,j,i) : 0.0);
        const Real ef = gl*ur(m,radvet::VET_E,k,j,i-1) + gr*ur(m,radvet::VET_E,k,j,i);
        const Real f0 = haveff ? ff0(m,k,j,i) : icc*pf1(m,0,k,j,i);
        auto e = [&](const int o) {return ur(m,radvet::VET_E,k,j,i+o);};
        const Real de = (g0 > is) ?
                        radvet::CarriedE(xa, 0, m, k, j, i, vf, ef, e) - ef : 0.0;
        a += (f0 - 4.0*vf*ef/3.0 - vf*de)*area1(m,k,j,i);
      }
    }, sl);
    Kokkos::parallel_reduce("star_r0_v", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            nmbh*nkji),
    KOKKOS_LAMBDA(const int n, Real &a) {
      const int m = n/nkji, k = ks + (n/nji) % nx3, j = js + (n/nx1) % nx2;
      const int i = is + n % nx1;
      if (i + nx1*x1r(m) != g0) return;
      a += SQR(w0(m,IVX,k,j,i))*inwall;
    }, sv);
    int n = pdata->nhist++;
    pdata->label[n] = "L_r0";
    pdata->hdata[n] = stl ? (rk1 ? pvet->StepLum(g0, true) : 0.0) : sl;
    n = pdata->nhist++;
    pdata->label[n] = "v1sq_r0";
    pdata->hdata[n] = sv;
  }
  p_ledger::Hist(pdata, pm);   // <hydro>/p_ledger: the momentum ledger's columns
}

//----------------------------------------------------------------------------------------
//! \fn std::vector<char> StarAdaptiveRstWrite()
//! \brief the adaptive closure's restart state: int32 nface, int32 0 or 2, Real t_last
//! (the update clock), nface Reals F_sub.

std::vector<char> StarAdaptiveRstWrite() {
  std::vector<char> out;
  // the open Picard window (solves, passes since the last history
  // output) as a tagged trailer behind the adaptive state (if any)
  auto pic = [&out]() {
    Real w[2] = {0.0, 0.0};
    const radvet::RadiationVet *pvet =
        (star_mesh_ != nullptr) ? star_mesh_->pmb_pack->pradvet : nullptr;
    if (pvet != nullptr) {
      w[0] = pvet->impl_nstep - star_pic_n0_;
      w[1] = pvet->impl_itsum - star_pic_s0_;
    }
    const std::size_t o = out.size();
    out.resize(o + sizeof(kStarPicTag) + sizeof(w));
    std::memcpy(out.data() + o, &(kStarPicTag[0]), sizeof(kStarPicTag));
    std::memcpy(out.data() + o + sizeof(kStarPicTag), &(w[0]), sizeof(w));
  };
  // the star_ic_equil a_ref as the last trailer (only when it ran / was restored)
  auto dic = [&out]() {
    if (star_eq_a_.empty()) return;
    const std::size_t na = star_eq_a_.size();
    const Real rn = static_cast<Real>(na);
    const std::size_t o = out.size();
    out.resize(o + (na + 1)*sizeof(Real) + sizeof(kStarDicTag));
    std::memcpy(out.data() + o, star_eq_a_.data(), na*sizeof(Real));
    std::memcpy(out.data() + o + na*sizeof(Real), &rn, sizeof(Real));
    std::memcpy(out.data() + o + (na + 1)*sizeof(Real), &(kStarDicTag[0]),
                sizeof(kStarDicTag));
  };
  // the auto relax time (in front of the ramp's trailer) and the auto ramp's two numbers
  // as the very last trailer
  auto rmp = [&out]() {
    if (star_mrg_ > 0.0) {
      const std::size_t o = out.size();
      out.resize(o + sizeof(Real) + sizeof(kStarRgrTag));
      std::memcpy(out.data() + o, &star_mrg_, sizeof(Real));
      std::memcpy(out.data() + o + sizeof(Real), &(kStarRgrTag[0]), sizeof(kStarRgrTag));
    }
    if (star_rlx_store_) {
      const std::size_t o = out.size();
      out.resize(o + sizeof(Real) + sizeof(kStarRlxTag));
      std::memcpy(out.data() + o, &star_rlx_auto_, sizeof(Real));
      std::memcpy(out.data() + o + sizeof(Real), &(kStarRlxTag[0]), sizeof(kStarRlxTag));
    }
    if (!star_mr_store_) return;
    const Real w[2] = {star_mrs_, star_mrt_};
    const std::size_t o = out.size();
    out.resize(o + sizeof(w) + sizeof(kStarRmpTag));
    std::memcpy(out.data() + o, &(w[0]), sizeof(w));
    std::memcpy(out.data() + o + sizeof(w), &(kStarRmpTag[0]), sizeof(kStarRmpTag));
  };
  if (!star_ad_ || star_fsub_.extent_int(0) <= 0) {
    pic(); dic(); rmp();
    stardrive::RstAppend(&out);   // the very last trailer (if on)
    return out;
  }
  const int nfc = star_fsub_.extent_int(0);
  auto hf = Kokkos::create_mirror_view_and_copy(HostMemSpace(), star_fsub_);
  // hdr[1] = 2: L_conv,res at the last update and the last step's L_rad follow F_sub
  const auto *pv = star_mesh_->pmb_pack->pradvet;
  const bool step = pv->StepLumOk() || !star_lrd_.empty();
  const std::int32_t hdr[2] = {static_cast<std::int32_t>(nfc), step ? 2 : 0};
  std::vector<Real> tmp(nfc + 1 + (step ? 2*nfc : 0), 0.0);
  tmp[0] = star_ad_tl_;
  for (int i=0; i<nfc; ++i) tmp[i+1] = hf(i);
  if (step) {
    auto hc = Kokkos::create_mirror_view_and_copy(HostMemSpace(), star_lcp_);
    const int i0 = star_mesh_->mb_indcs.is, i1 = x1rows::Ie(star_mesh_) + 1;
    for (int i=0; i<nfc; ++i) {
      tmp[nfc+1+i] = hc(i);
      if (i < i0 || i > i1) continue;
      tmp[2*nfc+1+i] = pv->StepLumOk() ? pv->StepLum(i, true) : star_lrd_[i];
    }
  }
  out.resize(sizeof(hdr) + tmp.size()*sizeof(Real));
  std::memcpy(out.data(), &(hdr[0]), sizeof(hdr));
  std::memcpy(out.data() + sizeof(hdr), tmp.data(), tmp.size()*sizeof(Real));
  pic();
  dic();
  rmp();
  stardrive::RstAppend(&out);   // the very last trailer (if on)
  return out;
}

//----------------------------------------------------------------------------------------
//! \fn void StarFinal()
//! \brief release the namespace-scope Views before Kokkos::finalize.

void StarFinal(ParameterInput *pin, Mesh *pm) {
  (void) pin; (void) pm;
  star_rho_ = DvceArray1D<Real>();
  star_eint_ = DvceArray1D<Real>();
  star_bd_ = DvceArray1D<Real>();
  star_x1r_ = DvceArray1D<int>();
  star_fm_ = DvceArray1D<Real>();
  star_fsub_ = DvceArray1D<Real>();
  star_tgp_ = DvceArray1D<Real>();
  star_lcp_ = DvceArray1D<Real>();
  star_shs_ = DvceArray2D<Real>();
  star_dmp_rt_ = DvceArray1D<Real>();
  star_be_ = DvceArray1D<Real>();
  star_phig_ = DvceArray1D<Real>();
  star_gmr_ = DvceArray1D<Real>();
  star_min_ = DvceArray3D<Real>();
  star_sfac_ = DvceArray4D<Real>();
  stardrive::Final();
}
}  // namespace star
