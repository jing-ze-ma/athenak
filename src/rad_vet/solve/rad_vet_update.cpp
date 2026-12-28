//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_update.cpp
//! \brief the write-back of a stage: E, cell and face fluxes, gas, stage slopes, L_z.
//!
//!  called from: rad_vet_tasks.cpp (UpdateState)
//!  calls into: rad_vet_init.cpp (DevArgs), rad_vet_newton.cpp, rad_vet_reference.cpp,
//!  rad_vet_layers.cpp and others

#include <cmath>
#include <cstdio>
#include <array>
#include <type_traits>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "coordinates/coordinates.hpp"
#include "eos/eos.hpp"
#include "hydro/hydro.hpp"
#include "hydro/hydro_mergelat.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_ekinpay.hpp"
#include "rad_vet/grid/rad_vet_reduce.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/solve/rad_vet_flux.hpp"
#include "rad_vet/solve/rad_vet_update_cell.hpp"
#include "rad_vet/rad_vet_phase.hpp"
#include "utils/imex_sdirk2.hpp"
#include "utils/p_ledger.hpp"
#include "utils/repro_sum.hpp"
#include "utils/scratch_view.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::UpdateState
//! \brief the new state (WriteBack)

void RadiationVet::UpdateState(const SolvePass &p) {
  const radvet::PhaseMark ph_mark("ph:mom_writeback");
  // a failed solve or a probe does not change the energy flux's memory
  cln_dok = (p.nit >= 0);
  WriteBack();
  SlipOwnTime();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::WriteBack
//! \brief stores the solution: face fluxes, E, cell fluxes, gas momentum and energy, and
//! the stage slopes K = (U - U_old)/h.  The gas takes exactly the momentum and energy the
//! radiation gives up (less the reference force with force_reference), so both totals
//! change only by face fluxes; with wb_arad (force_reference_work = split) E pays the
//! reference work h d arad_ref.v; esrc is the radiation's alone.  Cubed sphere: the gas
//! takes CellMomentumChange's vector in the hydro's components, the output cell flux is
//! the face momenta's vector (frame of y): energy and L_z conserved to round-off.

void RadiationVet::WriteBack() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  const bool multi_d = pmy_pack->pmesh->multi_d;
  const bool three_d = pmy_pack->pmesh->three_d;
  const bool slopes = (t2_solve != VET_T2S_NONE);
  const bool feedback = cln_feedback;
  const Real h = dt_sub;
  GhostFill(cln_w, CLW_X, 1);
  CsLateralStress(CLW_X);
  SolveArgs x = MakeArgs(), xh = x;
  xh.hi = true;   // the faces' momentum state F^H
  auto kk = (t2_solve == VET_T2S_STAGE1) ? t2k2 : t2k1;
  marena_k2live = marena_k2 && t2_solve == VET_T2S_STAGE1;   // (to stage 2's)
  if (marena_k2live) {   // (as its own allocation: 0 elsewhere)
    Kokkos::deep_copy(DevExeSpace(), t2k2, 0.0);
    Kokkos::deep_copy(DevExeSpace(), t2pf2, 0.0);
  }
  auto u0_ = u0;
  // face tie: each shared face's CLF_PT the lower gid's (CsFaceTie), so energy
  // telescopes across MeshBlock faces and the periodic wraps
  CsFaceTie(1, CLF_PT);
  LayerMatch(cln_fc1, CLF_PT);
  // the cell flux (radiation momentum) of the central cross flux and face sources, as the
  // gas momentum's stress: Phi's donor form equals it only at the exact fixed point of q
  SolveArgs xc = x;
  xc.xq = -1;
  const SolveArgs *px = DevArgs(x, 0), *pxh = DevArgs(xh, 1);
  const SolveArgs *pxc = DevArgs(xc, 2);
  // time2_face_fct: the energy flux Phi of every face, which moved E, with its slope
  const bool pfo = slopes && t2pf1.extent_int(0) > nmb1;
  auto pf = (t2_solve == VET_T2S_STAGE1) ? t2pf2 : t2pf1;
  // xdonor: each face's central cross flux once, for both its cells, in cln_xf's scratch
  // (its users write it before they read it)
  // the cell flux of the faces' Phi (output vet_phi): not a stage 1's, whose step goes on
  // with stage 2 or its backward-Euler redo
  const bool pho = cln_phion && t2_solve != VET_T2S_STAGE1;
  const bool phr = cln_phir;   // (phi_rows: the physical faces' in CLF_PT too)
  auto phq = cln_phic;
  DvceArray5D<Real> xcv;
  if (pho && x.xq >= 0) {
    xcv = ScratchView<DvceArray5D<Real>>("cln_xf", nmb1 + 1, 3, cln_w.s.extent_int(2),
                                         cln_w.s.extent_int(3), cln_w.s.extent_int(4));
    const FaceGrid g{nmb1, ks, ke, js, je, is, ie};
    WithCase(x, [&](auto c) {   // (V = 2: x without the donor split, as xc)
      const auto *pi = c.template As<2, true>(pxc);
      const auto *pe = c.template As<2>(pxc);
      WbCrossFaces<0>(pi, pe, xcv, g);
      if (x.nf > 1) WbCrossFaces<1>(pi, pe, xcv, g);
      if (x.nf > 2) WbCrossFaces<2>(pi, pe, xcv, g);
    });
    // (a coarser cell's face at a layer's edge: its sub-faces' mean, as the flux that moves E)
    if (pmy_pack->pmesh->layered) pmy_pack->pmesh->play->FixFlux(xcv, 0, 1);
  }
  // clean_wb_fct: each face's Phi for WbFct, components 0..2 of cln_wbfp
  const bool stw = StageWorkOn();   // (CLW_EI less it: the gas's own old eint)
  auto stq = cln_stw;
  const bool wf = feedback && !x.vzero;
  const DvceArray5D<Real> wfp = !wf ? DvceArray5D<Real>() :
      ScratchView<DvceArray5D<Real>>("cln_wbfp", nmb1 + 1, 4, u0.extent_int(2),
                                     u0.extent_int(3), u0.extent_int(4));
  // h div Phi of the solution (CLW_Q; before HrCellFlux and HrFaceF, so E takes the
  // residual of the operator it was solved with) and the cell flux of Phi
  SolveFor("cln_wbdiv", nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SolveArgs &x = *px;   // device memory: no copy
    // h div Phi with the faces' Phi of CountUnrealizable (CLF_PT), FaceFlux on
    // physical faces
    Real dv = 0.0, pc[6];   // (pc: each face's, CellVector)
    for (int n = 0; n < 3; ++n) {
      const int dk = (n == 2), dj = (n == 1), di = (n == 0);
      if (n >= x.nf) {
        if (pho) phq(m,n,k,j,i) = 0.0;
        continue;
      }
      const Real fl = (!phr && IsBoundaryFace(x, n, m, k, j, i)) ?
          FaceFlux(x, CLW_X, n, m, k, j, i, true) : x.fc[n](m,CLF_PT,k,j,i);
      const bool bh = !phr && IsBoundaryFace(x, n, m, k+dk, j+dj, i+di);
      const Real fu = bh ? FaceFlux(x, CLW_X, n, m, k+dk, j+dj, i+di, true) :
                           x.fc[n](m,CLF_PT,k+dk,j+dj,i+di);
      dv += DivF(x, n, m, k, j, i, fl, fu);
      if (pho) {
        pc[2*n] = (x.xq >= 0) ? xcv(m,n,k,j,i) : fl;
        pc[2*n+1] = (x.xq >= 0) ? xcv(m,n,k+dk,j+dj,i+di) : fu;
        phq(m,n,k,j,i) = 0.5*(pc[2*n] + pc[2*n+1]);
      }
      // (hf: the MeshBlock's high face, the Phi that moved E, one flux on both sides)
      const bool hf = (n == 0) ? i == x.ie : ((n == 1) ? j == x.je : k == x.ke);
      if (wf) wfp(m,n,k,j,i) = fl;
      if (wf && hf) wfp(m,n,k+dk,j+dj,i+di) = fu;
      if (pfo) pf(m,n,k,j,i) = fl;
      if (pfo && hf) pf(m,n,k+dk,j+dj,i+di) = fu;
    }
    if (pho && x.cub) {   // cubed sphere: the faces' Phi's vector, frame of y
      Real fv[3];
      CellVector(x, m, k, j, i, pc, fv);
      ToHydroFrame(x, m, k, j, i, fv);
      for (int d = 0; d < 3; ++d) phq(m,d,k,j,i) = fv[d];
    }
    x.w(m,CLW_Q,k,j,i) = x.h*dv;
    if (wf) wfp(m,3,k,j,i) = x.h*dv;   // (the probe: the cell's own, WbCell)
  });
  MlatMean(CLW_Q);   // (one cell: a group's fluxes summed)
  if (pfo) {
    if (t2_solve == VET_T2S_STAGE1) {t2pf2_ok = true;} else {t2pf1_ok = true;}
  }
  // the history's boundary energy: + h A Phi of the physical x1 faces (BoundaryEnergyAcc)
  if (cln_lacc.extent_int(0) > nmb1) {
    auto la = cln_lacc;
    auto ar = pmy_pack->pcoord->area.x1f;   // x1 face area of the clean fluxes
    const bool stg = (t2_solve == VET_T2S_STAGE1 || t2_solve == VET_T2S_STAGE2);
    par_for("cln_wbbnd", DevExeSpace(), 0, nmb1, 0, 1, ks, ke, js, je,
    KOKKOS_LAMBDA(const int m, const int s, const int k, const int j) {
      const int i = s ? ie + 1 : is;
      la(m,s,k,j) = !IsBoundaryFace(x, 0, m, k, j, i)
                           ? 0.0
                           : la(m,stg ? 2+s : s,k,j) +
                                 h*ar(m,k,j,i)*
                                     (phr ? x.fc[0](m,CLF_PT,k,j,i)
                                          : FaceFlux(x, CLW_X, 0, m, k, j, i, true));
    });
  }
  // the cell F rows and the face energy flux (lateral sums of X: above)
  HrCellFlux(CLW_X);
  HrFaceF();
  xh.fs = true;
  // (p_ledger on a layered mesh: the faces' momentum terms in CLF_PT, LayerShare)
  xh.fa = pmy_pack->pmesh->layered && p_ledger::on;
  if (xh.fa) LayerShare(xh);

  // face fluxes of the solution (layered mesh: a coarse interface face takes the mean of
  // its fine sub-faces, so energy telescopes)
  LayerMatch(cln_fc1, CLF_N);
  if (cln_laydbg) {LayerRowBook(cln_fc1);}
  for (int dir = 0; dir < 3; ++dir) {
    if (dir == 1 && !multi_d) continue;
    if (dir == 2 && !three_d) continue;
    auto f0 = (dir == 0) ? f0x1 : ((dir == 1) ? f0x2 : f0x3);
    auto fc = (dir == 0) ? cln_fc1 : ((dir == 1) ? cln_fc2 : cln_fc3);
    const int di = (dir == 0), dj = (dir == 1), dk = (dir == 2);
    SolveFor("cln_wbface", nmb1, ks, ke+dk, js, je+dj, is, ie+di,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      f0(m,k,j,i) = fc(m,CLF_N,k,j,i);   // (the slopes: the cells' F rows)
    });
  }

  // E, cell fluxes, gas
  FluidRef fl = FluidRef::Get(pmy_pack);
  auto uh = fl.u0;
  auto eos = fl.eos;
  const int fref = FrefKind();
  const bool wsp = (fref == VET_FREF_WB_ARAD || fref == VET_FREF_VEC);
  auto fr = cln_fref;
  auto aref = arad_ref;
  const bool lvl = fref_lvl && feedback && !cln_vzero;   // (wb_level: fr 1, FrefLevel)
  fref_lvl_meas = fref_lvl_meas || lvl;
  const bool lph = fref_lvl_phi;   // (lvs: SteadyStart's first wb_level reference)
  // (every wb_level run: fr 1 for a measure)
  const bool lvs = (lph || fref_lvl) && cln_insteady;
  auto lf = fref_lvl_f;
  const bool wpa = wsp && FrefWaccOn() && !FrefWaccNow();   // fref_wacc: RightHandSide
  const bool wpn = wsp && FrefWaccNow();   // (what stage 2 pays of stage 1's: FrefWacc)
  auto wc = (wpa || wpn) ? FrefWacc() : DvceArray4D<Real>();
  const Real fra = FrefWaccShare();
  const bool fm = icr_fmeas && cln_vzero;   // SteadyStart: icr_dm
  auto fmd = icr_dm;
  const bool eso = esrc_on;
  auto es = esrc;
  const Real arad_ = arad;
  const Real tgf = eos.tfloor;
  if (feedback && !(tgf > 0.0)) {
    RadVetFatal("<rad_vet>/update_exchange_local needs a tfloor > 0");
  }
  const Real pgf = 1.0e-3, efl = e_floor;
  auto pc_ = pos_cnt_d;
  auto psl = SlotScratch("cln_posl", VET_POS_N);   // (its energies: SlotSum below)
  // what the cell could not cover of the raises of E (pfd) and gas (pgd): the column's
  for (auto *a : {&pfc_def, &pgc_def}) {
    if (a->extent_int(0) != nmb1 + 1) {
      RV_REALLOC(*a, nmb1 + 1, indcs.nx3 + 2*indcs.ng, indcs.nx2 + 2*indcs.ng,
                      indcs.nx1 + 2*indcs.ng);
    }
    Kokkos::deep_copy(DevExeSpace(), *a, 0.0);
  }
  auto pfd = pfc_def, pgd = pgc_def;
  // the gas raise's funding chain (FloorPay below): E down to max(e_floor, |F|/c), the
  // cell's kinetic energy (floor_from_ekin: PDIVV (A)), the radial column where the
  // deck's floor_pay = rad_column; the rest goes to the inversion's tfloor raise
  // (created, the EOS floor ledger, as the hydro does for the same cell) and is not a
  // failed solve, unless floor_pay_retry (hnd: the cells handed on)
  const fluid::DualEnergy *du = (pmy_pack->phydro != nullptr) ? &pmy_pack->phydro->dual :
      ((pmy_pack->pmhd != nullptr) ? &pmy_pack->pmhd->dual : nullptr);
  const bool gcol = (du == nullptr) || du->pcol, hret = (du != nullptr) && du->pretry;
  auto hnd = ScratchView<DvceArray4D<Real>>("cln_hnd", nmb1 + 1, u0.extent_int(2),
                                            u0.extent_int(3), u0.extent_int(4));
  Kokkos::deep_copy(DevExeSpace(), hnd, 0.0);
  // PDIVV (A), floor_from_ekin: the kinetic energy pays the gas raise after E
  // (EkinFloorPay, as the inversion); its momentum change ekd to the FLOORMOM ledger
  const bool ekp = eos.ekin_heat && feedback && !x.vzero;
  auto ekd = ekp ? ScratchView<DvceArray5D<Real>>("cln_ekdp", nmb1 + 1, 3,
                   u0.extent_int(2), u0.extent_int(3), u0.extent_int(4))
                 : DvceArray5D<Real>();
  if (ekp) Kokkos::deep_copy(DevExeSpace(), ekd, 0.0);
  const bool esph = pmy_pack->pmesh->use_spherical_polar, ecub = x.cub;
  const int en1 = indcs.nx1, en2 = indcs.nx2, en3 = indcs.nx3;
  auto epnl = pmy_pack->pmb->mb_panel.d_view;
  auto embs = pmy_pack->pmb->mb_size;
  auto ecos = ecub ? pmy_pack->pcoord->cos_cell : DvceArray3D<Real>();
  px = DevArgs(x, 0);   // (HrCellFlux and HrFaceF took the slots; xh changed)
  pxh = DevArgs(xh, 1);
  const bool lzb = cln_lzbook && feedback;
  DvceArray4D<Real> lzw, lzq;
  if (lzb) lzw = ScratchView<DvceArray4D<Real>>("cln_lzw", nmb1 + 1, u0.extent_int(2),
                                                 u0.extent_int(3), u0.extent_int(4));
  const bool lzr = lzb && cln_lzro;   // (the x1-face torque out of lzw, cln_lzr)
  if (lzr) lzq = ScratchView<DvceArray4D<Real>>("cln_lzq", nmb1 + 1, u0.extent_int(2),
                                                 u0.extent_int(3), u0.extent_int(4));
  // merged lateral groups (merge_lat_one): the books of one cell, as the solve's rows:
  // the group's momentum change (CLW_DM) and the means of its work, reference work,
  // kinetic gain, flux level |F|/c and external source (mlb 0..4); mlb 5 less its mean 6:
  // what makes the new eint one value in the group (its sum unchanged)
  const bool ml = feedback && !x.vzero && MlatSolve();
  auto mfi = ml ? pmy_pack->phydro->pmlat->fi : DvceArray2D<int>();
  DvceArray5D<Real> mlb;
  if (ml) {
    mlb = ScratchView<DvceArray5D<Real>>("cln_mlb", nmb1 + 1, 7, u0.extent_int(2),
                                         u0.extent_int(3), u0.extent_int(4));
    const int iu = pmy_pack->phydro->pmlat->imax_loc;
    SolveFor("cln_mlb0", nmb1, ks, ke, js, je, is, iu,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      Real dm[3], mg[3], rf[3];
      CellMomentumChange(*pxh, CLW_X, m, k, j, i, dm, mg);
      RefForce(*px, fref, fr, aref, uh(m,IDN,k,j,i), m, k, j, i, rf);
      for (int n = 0; n < 3; ++n) {
        if (fref != VET_FREF_NONE) dm[n] -= h*rf[n];
        px->w(m,CLW_DM+n,k,j,i) = dm[n];
        mlb(m,n,k,j,i) = 0.0;
      }
    });
    MlatMomentum(mlb);
    px = DevArgs(x, 0);
    SolveFor("cln_mlb1", nmb1, ks, ke, js, je, is, iu,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const SolveArgs &x = *px;
      const Real d = uh(m,IDN,k,j,i);
      Real p[3], pg[3], rf[3], wk = 0.0, wr = 0.0, kg = 0.0;
      GasMomentum(x, uh, m, k, j, i, p);
      const Real ke = 0.5*(SQR(p[0]) + SQR(p[1]) + SQR(p[2]))/d;
      FaceFrameGasMomentum(x, uh, m, k, j, i, pg);
      RefForce(x, fref, fr, aref, d, m, k, j, i, rf);
      for (int n = 0; n < 3; ++n) {
        const Real dm = x.w(m,CLW_DM+n,k,j,i);
        wk += (pg[n] + dm)*dm/d;
        kg += (pg[n] + 0.5*dm)*dm/d;
        if (wsp) wr += h*rf[n]*(pg[n] + dm)/d;
      }
      mlb(m,0,k,j,i) = wk;
      mlb(m,1,k,j,i) = wpa ? fra*wc(m,k,j,i) : wr;
      mlb(m,2,k,j,i) = kg;
      mlb(m,3,k,j,i) = sqrt(SQR(x.fcell(m,0,k,j,i)) + SQR(x.fcell(m,1,k,j,i)) +
                            SQR(x.fcell(m,2,k,j,i)))/x.c;
      mlb(m,4,k,j,i) = eso ? es(m,k,j,i) : 0.0;
      mlb(m,5,k,j,i) = mlb(m,6,k,j,i) = kg - GasEint(x, uh, ke, m, k, j, i);
    });
    for (int n = 0; n < 7; ++n) {
      if (n != 5) MlatMean(mlb, n);
    }
  }
  // (prb, clean_wb_fct's probe: no side effects, each cell's E without its face
  // transport, e + qf, into cln_wbfp 3 for WbFct, before the cells' write-back)
  // (dbg_inf: once, in the first stage-1 write-back of that cycle)
  const bool dinf = (cln_dbginf == pmy_pack->pmesh->ncycle) &&
                    t2_solve == VET_T2S_STAGE1 && global_variable::my_rank == 0;
  if (dinf) cln_dbginf = -1;
  auto inc_ = t2inc;
  const bool stg_ = (t2_solve == VET_T2S_STAGE1 || t2_solve == VET_T2S_STAGE2);
  cln_wbrej = 0;
  auto cells = [&](const auto *p, const auto *ph, auto pr) {
    using SA = std::decay_t<decltype(*p)>;
    using SH = std::decay_t<decltype(*ph)>;
    WbCell<SA, SH, decltype(pr)::value> f;
    f.px = p;
    f.pxh = ph;
    f.uh = uh;
    f.fr = fr;
    f.lf = lf;
    f.u0_ = u0_;
    f.inc_ = inc_;
    f.kk = kk;
    f.wfp = wfp;
    f.mlb = mlb;
    f.ekd = ekd;
    f.aref = aref;
    f.fmd = fmd;
    f.wc = wc;
    f.es = es;
    f.pfd = pfd;
    f.pgd = pgd;
    f.hnd = hnd;
    f.lzw = lzw;
    f.lzq = lzq;
    f.mfi = mfi;
    f.ecos = ecos;
    f.pc_ = pc_;
    f.epnl = epnl;
    f.embs = embs;
    f.psl = psl;
    f.eos = eos;
    f.h = h;
    f.fra = fra;
    f.arad_ = arad_;
    f.tgf = tgf;
    f.pgf = pgf;
    f.efl = efl;
    f.fref = fref;
    f.is = is;
    f.js = js;
    f.ks = ks;
    f.en1 = en1;
    f.en2 = en2;
    f.en3 = en3;
    f.lvs = lvs;
    f.lph = lph;
    f.lvl = lvl;
    f.feedback = feedback;
    f.stw = stw;
    f.stq = stq;
    f.lzb = lzb;
    f.lzr = lzr;
    f.stg_ = stg_;
    f.wsp = wsp;
    f.wpa = wpa;
    f.wpn = wpn;
    f.fm = fm;
    f.ml = ml;
    f.eso = eso;
    f.ekp = ekp;
    f.esph = esph;
    f.ecub = ecub;
    f.gcol = gcol;
    f.hret = hret;
    f.dinf = dinf;
    f.slopes = slopes;
    WbCellRun(f, nmb1, ke, je, ie);
  };
  auto wbc = [&](auto pr) {
    WithCase(x, [&](auto c) {cells(c.As(px), c.template As<1>(pxh), pr);});
  };
  if (wf) {
    wbc(std::true_type());
    WbFct(x, px, wfp, pfo, pf);
    MlatMean(CLW_Q);   // (a group: its limited fluxes summed)
  }
  px = DevArgs(x, 0);   // (WbFct took a slot)
  pxh = DevArgs(xh, 1);
  wbc(std::false_type());
  if (ekp) FloorEkinBook(ekd);
  // (the history's energy through every shell: this solve's weight in the step)
  if (pfo) {
    ShellEnergyAcc((t2_solve != VET_T2S_STAGE1) ? h :
                   (t2_w0*imex_sdirk2::Gamma() + t2_c32)*pmy_pack->pmesh->dt);
  }
  if (p_ledger::on && feedback && !x.vzero && fref != VET_FREF_NONE) {
    // (p_ledger: the reference force the gas does not take, h sum V rf; P components)
    const int n1 = ie - is + 1, nji = (je - js + 1)*n1, nkji = (ke - ks + 1)*nji;
    repro::ReproVal<3> v;
    Kokkos::parallel_reduce("cln_pfref", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            (nmb1 + 1)*nkji),
    KOKKOS_LAMBDA(const int idx, repro::ReproVal<3> &a) {
      const int m = idx/nkji, k = ks + (idx%nkji)/nji, j = js + (idx%nji)/n1;
      const int i = is + idx%n1;
      Real rf[3], q[3][3] = {{1.0, 0.0, 0.0} };
      RefForce(x, fref, fr, aref, uh(m,IDN,k,j,i), m, k, j, i, rf);
      if (x.cub) CsFrame(x, m, k, j, i, q);
      const Real w = h*CellVolume(x, m, k, j, i);
      a.s[0].Add(w*(q[0][0]*rf[0] + q[0][1]*rf[1] + q[0][2]*rf[2]));
      a.s[1].Add(w*rf[1]);
      a.s[2].Add(w*rf[2]);
    }, repro::ReproRed<3, Kokkos::HostSpace>(v));
    repro::AllMerge(v.s, 3);
    const Real a[3] = {v.s[0].Value(), v.s[1].Value(), v.s[2].Value()};
    p_ledger::Withheld(2, a, PSlope(t2_solve), h, true);
  }
  if (p_ledger::on && feedback && !x.vzero) {
    // (p_ledger: the gas momentum of the physical faces' branch, rad_bnd, and of the
    // interior faces' stress terms h (div(D E) - N1) (V_L + V_R)/2, rad_geo: the
    // spherical geometry and the boundary cells' stress (each face once: its low faces,
    // a finer side's interface face), less the cut and fwb's s, which N1 holds and cut
    // and fwb book; out of rad; P components; the cubed sphere below)
    const int n1 = ie - is + 1, nji = (je - js + 1)*n1, nkji = (ke - ks + 1)*nji;
    const int nc = (x.sph || x.cub) ? 1 : x.nf;
    Mesh *pm = pmy_pack->pmesh;
    const bool lay = pm->layered;
    auto ro = lay ? pm->play->Roles() : DvceArray2D<int>("cln_pnr", 1, 1);
    const bool crw = xh.sph && !lay;   // (the cell rows' rad_bnd / rad_geo)
    repro::ReproVal<6> v;
    Kokkos::parallel_reduce("cln_prad", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            (nmb1 + 1)*nkji),
    KOKKOS_LAMBDA(const int idx, repro::ReproVal<6> &a) {
      const int m = idx/nkji, k = ks + (idx%nkji)/nji, j = js + (idx%nji)/n1;
      const int i = is + idx%n1;
      const Real vc = CellVolume(xh, m, k, j, i);
      if (xh.cub) {   // (cubed sphere: the faces mix by CsVector, linear in their terms:
        // p_r = r_hat . u of the boundary terms, and of the others less their x1 faces'
        // telescoping part; the x1 faces' halves of V (F - G)/c^2 as below)
        Real cf[6], wf[6], cb[6], ua[3], ub[3], tl = 0.0, bf = 0.0;
        const Real hw[6] = {0.5, 0.5, 0.5, 0.5, 0.5, 0.5};
        for (int n = 0; n < 6; ++n) cf[n] = 0.0;
        for (int d = 0; d < xh.nf; ++d) {
          FaceMomentumChange(xh, CLW_X, d, m, k, j, i, nullptr, &cf[2*d], &wf[2*d]);
        }
        for (int n = 0; n < 6; ++n) {
          const int d = n/2, sd = n % 2;
          const int kf = k + sd*(d == 2), jf = j + sd*(d == 1), iff = i + sd*(d == 0);
          const bool bd = IsBoundaryFace(xh, d, m, kf, jf, iff);
          cb[n] = bd ? cf[n] : 0.0;
          if (d > 0) continue;
          const Real fg = 0.5*(xh.fc[0](m,CLF_N,kf,jf,iff) -
                               xh.fc[0](m,CLF_G,kf,jf,iff))/(xh.c*xh.c);
          (bd ? bf : tl) += fg;
        }
        CsVector(xh, m, k, j, i, cf, hw, ua);
        CsVector(xh, m, k, j, i, cb, hw, ub);
        Real ra = 0.0, rb = 0.0;
        for (int c = 0; c < 3; ++c) {
          ra += xh.g.At<CLG_R>(m,c,k,j,i)*ua[c];
          rb += xh.g.At<CLG_R>(m,c,k,j,i)*ub[c];
        }
        a.s[0].Add(vc*(rb + bf));
        a.s[3].Add(vc*(ra - rb + tl));
        return;
      }
      if (crw) {   // (sph, unlayered: the cell rows' books, HrBooks's: the gas's
        // CellMomentumChange plus the F rows' momentum change telescope to the physical
        // faces' h V DivW HrPi HrLever (rad_bnd) and h V HrCurv (rad_geo), so rad holds
        // only what neither books: the thin share's momentum (HRFLUX) and round-off)
        a.s[3].Add(xh.h*vc*HrCurv(xh, CLW_X, 0, m, k, j, i));
        for (int d = 0; d < xh.nf; ++d) {
          for (int sd = 0; sd < 2; ++sd) {
            const int kf = k + sd*(d == 2), jf = j + sd*(d == 1), iff = i + sd*(d == 0);
            if (!IsBoundaryFace(xh, d, m, kf, jf, iff)) continue;
            a.s[0].Add(-(sd ? 1.0 : -1.0)*xh.h*vc*DivW(xh, d, m, k, j, i, sd)*
                       HrPi(xh, CLW_X, d, 0, m, k, j, i, sd)*
                       HrLever(xh, d, 0, m, j, i, sd));
          }
        }
        return;
      }
      for (int d = 0; d < nc; ++d) {
        Real cf[2], wf[2];
        FaceMomentumChange(xh, CLW_X, d, m, k, j, i, nullptr, cf, wf);
        for (int sd = 0; sd < 2; ++sd) {
          const int kf = k + sd*(d == 2), jf = j + sd*(d == 1), iff = i + sd*(d == 0);
          // (and the face's own 0.5 V (F - G)/c^2, which the radiation momentum counts)
          if (IsBoundaryFace(xh, d, m, kf, jf, iff)) {
            a.s[d].Add(vc*(cf[sd] + 0.5*(xh.fc[d](m,CLF_N,kf,jf,iff) -
                                         xh.fc[d](m,CLF_G,kf,jf,iff))/(xh.c*xh.c)));
          }
        }
      }
      for (int q = 0; q < 2*nc; ++q) {
        const int d = q/2, sd = q % 2, dk = (d == 2), dj = (d == 1), di = (d == 0);
        const int kf = k + sd*dk, jf = j + sd*dj, iff = i + sd*di;
        const bool lo = IsBoundaryFace(xh, d, m, k, j, i) ||
                        (lay && d == 0 && i == is && ro(2*m,0) == 2);
        if (sd ? !(lay && d == 0 && i == ie && ro(2*m + 1,0) == 1) : lo) continue;
        a.s[3+d].Add(-0.5*xh.h*(FaceStress(xh, CLW_X, d, m, kf, jf, iff, true) -
                                xh.fc[d](m,CLF_N+1,kf,jf,iff))*
                     (CellVolume(xh, m, kf, jf, iff) +
                      CellVolume(xh, m, kf-dk, jf-dj, iff-di)));
      }
    }, repro::ReproRed<6, Kokkos::HostSpace>(v));
    repro::AllMerge(v.s, 6);
    const Real ab[3] = {-v.s[0].Value(), -v.s[1].Value(), -v.s[2].Value()};
    const Real ag[3] = {-v.s[3].Value(), -v.s[4].Value(), -v.s[5].Value()};
    p_ledger::Withheld(4, ab, PSlope(t2_solve), h, true);
    p_ledger::Withheld(5, ag, PSlope(t2_solve), h, true);
  }
  if (lzb) {   // (the L_z ledger: the stage's L_z as its slope, then booked)
    // (the radiation's torque through the physical x1 faces sr a flux: Lz_rflx)
    std::array<Real, 2> sq = {0.0, 0.0};   // (both x1 ends', the inner's)
    if (lzr) {
      sq = GlobalSums(pmy_pack, "cln_sumq", 2,
      KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &s0,
                    Real &s1) {
        s0 += lzq(m,k,j,i);
        if (i == is) s1 += lzq(m,k,j,i);
      });
    }
    const Real sr = sq[0], s = SumCells(lzw) - sr;
    if (slopes) (t2_solve == VET_T2S_STAGE1 ? cln_lzs2 : cln_lzs1) = s/h;
    if (slopes) cln_lzr[(t2_solve == VET_T2S_STAGE1) ? 2 : 1] = sr/h;
    if (slopes) cln_lzi[(t2_solve == VET_T2S_STAGE1) ? 2 : 1] = sq[1]/h;
    LzBook(s, t2_solve == VET_T2S_STAGE2, sr, sq[1]);
  }
  // xt_exact: the stage's closure |dE + de + dK + h div Phi| over E + E_old + eint, max
  // over the cells
  if (wf) {
    auto w = cln_w;
    const int n1 = ie - is + 1, nji = (je - js + 1)*n1, nkji = (ke - ks + 1)*nji;
    Real cm = 0.0;
    Kokkos::parallel_reduce("cln_wbclose", SolveRp256(DevExeSpace(), 0, (nmb1 + 1)*nkji),
    KOKKOS_LAMBDA(const int idx, Real &c) {
      const int m = idx/nkji, k = ks + (idx%nkji)/nji, j = js + (idx%nji)/n1;
      const Real v = w(m,CLW_PW,k,j,is + idx%n1);
      c = fmax(c, Kokkos::isfinite(v) ? v : INFINITY);   // Max drops a NaN
    }, Kokkos::Max<Real>(cm));
    cm = GlobalReduce(cm, true);
    if (global_variable::my_rank == 0 && (cln_verbose > 0 || !std::isfinite(cm))) {
      std::printf("CLEAN %sXT cycle %d t2s %d write-back closure %.3e\n",
                  std::isfinite(cm) ? "" : "WARNING ",
                  pmy_pack->pmesh->ncycle, t2_solve, cm);
    }
    if (DbgReject(20)) cm = 1.0e7;
    // (catches garbage only, no accuracy test: healthy runs < 1, clumpy stars to ~1e3)
    if (!(cm <= 1.0e6) && cln_wbrej == 0) {
      cln_wbrej = 12;
      cln_wbres = cm;
      if (global_variable::my_rank == 0) {
        std::printf("CLEAN WARNING cycle %d t2s %d: write-back closure %.3e (at most "
                    "1e6): rejected\n", pmy_pack->pmesh->ncycle, t2_solve, cm);
      }
    }
  }
  // implicit_pos_floor_cons: the uncovered raise of a cell from the radiation above
  // e_floor of the nearest cells of its radial column, i -+ d, split by their energy
  // above the floor, with their stage slopes.  The column: the cell's layout_tile_x1
  // segment (else the MeshBlock's), so every split into whole segments takes the same
  // cells
  const int tn1 = repro::tile_n1;
  par_for("cln_pos_flr_cons", DevExeSpace(), 0, nmb1, ks, ke, js, je,
  KOKKOS_LAMBDA(const int m, const int k, const int j) {
    CLEAN_HIPX(const SolveArgs &x = *px;)
    auto vol = [&](const int q) {return CellVolume(x, m, k, j, q);};
    // (what a column cell can give: E above e_floor and above its beam |F|/c)
    auto eb = [&](const int q) {
      return fmax(efl, sqrt(SQR(u0_(m,VET_F1,k,j,q)) + SQR(u0_(m,VET_F2,k,j,q)) +
                            SQR(u0_(m,VET_F3,k,j,q)))/x.c);
    };
    // the raise def of cell i from its column (gas: into the cell's gas), mv += the
    // energy moved; returns what the column cannot give
    auto column = [&](const int i, Real def, const bool gas, Real &mv) {
      const int il = (tn1 > 0) ? is + (i - is)/tn1*tn1 : is;
      const int ih = (tn1 > 0) ? il + tn1 - 1 : ie;
      for (int d = 1; d <= ie - is && def > 0.0; ++d) {
        const int q[2] = {i - d, i + d};
        const Real a[2] = {
            (q[0] >= il) ? fmax(u0_(m,VET_E,k,j,q[0]) - eb(q[0]), 0.0)*vol(q[0]) : 0.0,
            (q[1] <= ih) ? fmax(u0_(m,VET_E,k,j,q[1]) - eb(q[1]), 0.0)*vol(q[1]) : 0.0};
        const Real at = a[0] + a[1];
        if (!(at > 0.0)) continue;
        const Real tk = fmin(def, at);
        for (int sd = 0; sd < 2; ++sd) {
          if (!(a[sd] > 0.0)) continue;
          const Real de = (tk*a[sd]/at)/vol(q[sd]);
          u0_(m,VET_E,k,j,q[sd]) = fmax(u0_(m,VET_E,k,j,q[sd]) - de, eb(q[sd]));
          if (slopes) kk(m,VET_T2_E,k,j,q[sd]) -= de/h;
        }
        if (gas) {
          const Real dg = tk/vol(i);
          uh(m,IEN,k,j,i) += dg;
          x.w(m,CLW_JV,k,j,i) += dg;
          if (slopes) kk(m,VET_T2_EN,k,j,i) += dg/h;
        }
        def -= tk;
        mv += tk;
      }
      return def;
    };
    // the last payer of a raise of E, where the whole column is at its beam |F|/c or at
    // e_floor: the cell's own gas above e_min (as the gas raise's chain); du: the energy
    // the column could not give; returns what is created
    auto own_gas = [&](const int i, const Real du) {
      if (!(du > 0.0) || !feedback || x.vzero) return fmax(du, 0.0);
      Real ef = 0.0, pr, chi_rho, chi_t, cv;
      if (eos.tfloor > 0.0) {
        eos.ThermoAt(uh(m,IDN,k,j,i), eos.tfloor, ef, pr, chi_rho, chi_t, cv);
      }
      const Real ei = x.w(m,CLW_EI,k,j,i) - (stw ? stq(m,k,j,i) : 0.0);
      const Real ex = ei + x.w(m,CLW_JV,k,j,i) - fmax(ef, pgf*fmax(ei, 0.0));
      const Real dg = fmin(du/vol(i), fmax(ex, 0.0));
      uh(m,IEN,k,j,i) -= dg;
      x.w(m,CLW_JV,k,j,i) -= dg;
      if (slopes) kk(m,VET_T2_EN,k,j,i) -= dg/h;
      SlotAdd(psl, VET_POS_FLR_DE, m, k, j, i, dg*vol(i));
      return fmax(du - dg*vol(i), 0.0);
    };
    Real mv = 0.0, un = 0.0, gm = 0.0;
    for (int i = is; i <= ie; ++i) {
      un += own_gas(i, column(i, pfd(m,k,j,i), false, mv));
    }
    if (mv > 0.0) SlotAdd(psl, VET_POS_FLR_MV, m, k, j, 0, mv);
    if (un > 0.0) SlotAdd(psl, VET_POS_FLR_UN, m, k, j, 0, un);
    // implicit_pos_gas_cons: the gas raise E could not cover; what the column cannot give
    // stays below e_min (the EOS floor ledger)
    for (int i = is; i <= ie; ++i) {
      if (column(i, pgd(m,k,j,i), true, gm) > 0.0 && !hret) hnd(m,k,j,i) = 1.0;
    }
    if (gm > 0.0) SlotAdd(psl, VET_POS_GAS_DE, m, k, j, 0, gm);
  });
  // (this write-back's own exact sums, pd; the created energy is pd's, not a difference
  // of the run total: a restart's total starts at 0, and the difference would round
  // differently)
  auto pd = ScratchView<DvceArray1D<Real>>("cln_posd", VET_POS_N);
  Kokkos::deep_copy(pd, 0.0);
  SlotSum(psl, pd, VET_POS_N);
  par_for("cln_posd_add", DevExeSpace(), 0, VET_POS_N - 1, KOKKOS_LAMBDA(const int n) {
    pc_(n) += pd(n);
  });
  // the E floor's raise that neither gas nor column covered: created
  Real un = 0.0;
  Kokkos::deep_copy(un, Kokkos::subview(pd, VET_POS_FLR_UN));
  un = GlobalReduce(un, false);   // (rank 0 holds it, the others 0)
  cln_flrun = un;
  cln_flrid = 4*pmy_pack->pmesh->ncycle + t2_solve;
  if (un > 0.0 && global_variable::my_rank == 0) {
    std::printf("CLEAN WARNING cycle %d t2s %d: implicit_pos_floor created %.6e of E "
                "(neither the gas nor the column covered the raise)\n",
                pmy_pack->pmesh->ncycle, t2_solve, un);
  }
  if (slopes && feedback) MlatSlopes(kk);   // (one cell: one slope per group)
  // cells the write-back left with gas eint < 0 or below the EOS floor (the solve is then
  // not accepted; an eint the hydro left there is not the solve's)
  cln_neint = 0;
  if (!feedback) return;
  const int nx1 = indcs.nx1, nji = indcs.nx2*nx1, nkji = indcs.nx3*nji;
  Real nb = 0.0;
  Kokkos::parallel_reduce("cln_neint", SolveRp256(DevExeSpace(), 0, (nmb1 + 1)*nkji),
  KOKKOS_LAMBDA(const int idx, Real &n) {
    const int m = idx/nkji, k = (idx - m*nkji)/nji + ks;
    const int j = (idx%nji)/nx1 + js, i = idx%nx1 + is;
    Real p[3];
    GasMomentum(x, uh, m, k, j, i, p);
    const Real ke = 0.5*(SQR(p[0]) + SQR(p[1]) + SQR(p[2]))/uh(m,IDN,k,j,i);
    // and below the eint of the EOS temperature floor (the hydro floor would add energy
    // the radiation's budget does not see)
    Real ef = 0.0;
    if (eos.tfloor > 0.0) {
      Real pr, chi_rho, chi_t, cv;
      eos.ThermoAt(uh(m,IDN,k,j,i), eos.tfloor, ef, pr, chi_rho, chi_t, cv);
    }
    const Real tz = 1.0e-12*(fabs(uh(m,IEN,k,j,i)) + ke + ef);   // eint's round-off
    // and any non-finite E, F or gas state, also at the floor: rejected and retried,
    // never accepted
    const bool fin = Kokkos::isfinite(u0_(m,VET_E,k,j,i) + u0_(m,VET_F1,k,j,i) +
                                      u0_(m,VET_F1+1,k,j,i) + u0_(m,VET_F1+2,k,j,i) +
                                      uh(m,IDN,k,j,i) + uh(m,IEN,k,j,i) + ke);
    const bool low = !(GasEint(x, uh, ke, m, k, j, i) > ef - tz);
    // (a raise the chain handed to the inversion: not the solve's failure, counted)
    const bool hd = low && hnd(m,k,j,i) > 0.0;
    if (hd) Kokkos::atomic_add(&pc_(VET_POS_EOS), 1.0);
    const Real ei = x.w(m,CLW_EI,k,j,i) - (stw ? stq(m,k,j,i) : 0.0);
    if ((low && !hd && !(x.w(m,CLW_JV,k,j,i) >= 0.0) && ei > ef + tz) ||
        (low && !hd && ei < 0.0) ||
        u0_(m,VET_E,k,j,i) < 0.0 || !fin) n += 1.0;
  }, Kokkos::Sum<Real>(nb));
  SumOverRanks(&nb, 1);
  cln_neint = static_cast<int>(nb);
}

}  // namespace radvet
