//========================================================================================
// AthenaK astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file dual_energy.cpp
//! \brief see hydro/dual_energy.hpp.

#include <cmath>
#include <cstdio>
#include <iostream>
#include <sstream>
#include <string>

#include "athena.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"
#include "mesh/mesh.hpp"
#include "mesh/meshblock_pack.hpp"
#include "coordinates/cell_locations.hpp"
#include "coordinates/coordinates.hpp"
#include "coordinates/gnomonic_raisevel.hpp"
#include "eos/eos.hpp"
#include "eos/general_c2p_hyd.hpp"
#include "hydro/dual_energy.hpp"
#include "utils/repro_sum.hpp"

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

namespace fluid {

namespace {
bool Named(ParameterInput *pin, const std::string &b, const std::string &k) {
  return pin->DoesParameterExist(b, k);
}
void Fatal(const std::string &msg) {
  std::cout << "### FATAL ERROR in " << __FILE__ << std::endl << msg << std::endl;
  std::exit(EXIT_FAILURE);
}
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void DualEnergy::Read

void DualEnergy::Read(ParameterInput *pin, const std::string &block, const EOS_Data &eos,
                      int nfluid, int du_off) {
  blk = block;
  on = Named(pin, blk, "dual_energy") && pin->GetBoolean(blk, "dual_energy");
  // floor_pay: default rad_column with eos = general and <rad_vet> (recorded), else none
  const bool rad = eos.IsGeneral() && pin->DoesBlockExist("rad_vet");
  if (rad || Named(pin, blk, "floor_pay")) {
    const std::string s = pin->GetOrAddString(blk, "floor_pay", "rad_column");
    if (s == "rad" || s == "rad_column") {
      pay = true;
      pcol = (s == "rad_column");
    } else if (s != "none") {
      Fatal("<" + blk + ">/floor_pay = " + s + ": use rad, rad_column or none");
    }
  }
  // floor_pay_retry (read only when named; default false): energy the radiation cannot
  // pay is not created, the cycle is taken again with a smaller dt (time/dt_retry)
  if (Named(pin, blk, "floor_pay_retry")) {
    pretry = pin->GetBoolean(blk, "floor_pay_retry");
    if (pretry && !pay) Fatal("<" + blk + ">/floor_pay_retry needs floor_pay = rad*");
  }
  // floor_pay_skip (recorded with floor_pay; default with a general EOS and <rad_vet>):
  // the dfloor / vceil cells too
  if (pay || Named(pin, blk, "floor_pay_skip")) {
    pskip = pin->GetOrAddBoolean(blk, "floor_pay_skip", rad);
    if (pskip && !pay) Fatal("<" + blk + ">/floor_pay_skip needs floor_pay = rad*");
  }
  if (pay || Named(pin, blk, "fofc_retest")) {
    retest = pin->GetOrAddBoolean(blk, "fofc_retest", rad && blk == "hydro");
  }
  // floor_audit (recorded; default 1 with a general EOS and <rad_vet>, the production
  // choice: the per-cycle floor ledger lines; else 0, read only when named)
  if (rad || Named(pin, blk, "floor_audit")) {
    report = pin->GetOrAddInteger(blk, "floor_audit", rad ? 1 : 0);
  }
  worst = Named(pin, blk, "floor_audit_worst") &&
          pin->GetBoolean(blk, "floor_audit_worst");
  if (worst && report <= 0) Fatal("<" + blk + ">/floor_audit_worst needs floor_audit");
  if (Named(pin, blk, "dual_energy_eta")) eta = pin->GetReal(blk, "dual_energy_eta");
  any = on || pay || retest || (report > 0) || eos.ekin_heat;
  led = any && (eos.ekin_heat || eos.vceil > 0.0);
  if (!any) return;
  if (!eos.IsGeneral()) {
    Fatal("<" + blk + ">/dual_energy, floor_pay, fofc_retest, floor_audit need eos = "
          "general (the gamma-law mode of the general EOS reproduces the ideal gas)");
  }
  if (on && (eos.efloor_from_ekin || eos.ekin_heat)) {
    Fatal("<" + blk + ">/dual_energy with efloor_from_ekin / floor_from_ekin is not "
          "supported");
  }
  if (on && !(eta > 0.0 && eta < 1.0)) {
    Fatal("<" + blk + ">/dual_energy_eta must be in (0, 1)");
  }
  if (on) {
    if (du_off < 0) Fatal("dual_energy: no slots in the tracer layout");
    iden = nfluid + du_off;
    ivol = iden + 1;
  }
  if (global_variable::my_rank == 0) {
    std::cout << "<" << blk << "> dual_energy " << on << " (eta " << eta
              << ", slots " << iden << "," << ivol << ") floor_pay "
              << (pay ? (pcol ? "rad_column" : "rad") : "none")
              << " fofc_retest " << retest << " floor_audit " << report
              << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void DualEnergy::Allocate

void DualEnergy::Allocate(MeshBlockPack *pp, const DvceArray5D<Real> &u0) {
  const int nmb = u0.extent_int(0);
  const int n3 = u0.extent_int(2), n2 = u0.extent_int(3), n1 = u0.extent_int(4);
  if (init && pre.extent_int(0) == nmb && pre.extent_int(1) == 5 &&
      pre.extent_int(2) == n3 &&
      pre.extent_int(3) == n2 && pre.extent_int(4) == n1) return;
  if (pay && pp->pradvet == nullptr) {
    Fatal("<" + blk + ">/floor_pay = rad needs <rad_vet>");
  }
  Kokkos::realloc(pre, nmb, 5, n3, n2, n1);
  Kokkos::realloc(pst, nmb, n3, n2, n1);
  if (pay) {
    Kokkos::realloc(payv, nmb, n3, n2, n1);
    Kokkos::deep_copy(payv, 0.0);
  }
  init = true;
}

//----------------------------------------------------------------------------------------
//! \fn void DualEnergy::Pre

void DualEnergy::Pre(MeshBlockPack *pp, const DvceArray5D<Real> &u0) {
  if (!any) return;
  Allocate(pp, u0);
  const int nmb = u0.extent_int(0);
  const int n3m1 = u0.extent_int(2) - 1, n2m1 = u0.extent_int(3) - 1;
  const int n1m1 = u0.extent_int(4) - 1;
  auto pre_ = pre;
  par_for("duale_pre", DevExeSpace(), 0, nmb-1, 0, n3m1, 0, n2m1, 0, n1m1,
  KOKKOS_LAMBDA(int m, int k, int j, int i) {
    pre_(m,0,k,j,i) = u0(m,IEN,k,j,i);
    pre_(m,1,k,j,i) = u0(m,IDN,k,j,i);
    // the momentum components themselves: a recomputed |m|^2 can differ in the last bit
    // between two kernels (FMA contraction) and would mark untouched cells as changed
    pre_(m,2,k,j,i) = u0(m,IM1,k,j,i);
    pre_(m,3,k,j,i) = u0(m,IM2,k,j,i);
    pre_(m,4,k,j,i) = u0(m,IM3,k,j,i);
  });
}

//----------------------------------------------------------------------------------------
//! \fn void DualEnergy::Retest
//! \brief <blk>/fofc_retest (and dual_energy): RE-TEST every flagged trial cell of FOFC
//! with the metric-correct internal energy (0.5 m_i v^i on the cubed sphere; the
//! ConsToPrim test before used the orthonormal m^2/2rho there) and, under dual_energy,
//! the dual selection of Post; a cell no floor and no ceiling would touch is unflagged.
//! Density-floor and non-finite trial cells stay flagged.

void DualEnergy::Retest(MeshBlockPack *pp, const DvceArray5D<Real> &utest_,
                        const DvceArray5D<Real> &bcc, DvceArray4D<bool> &fofc,
                        const DvceArray4D<Real> &wtemp, const EOS_Data &eos,
                        const int il, const int iu, const int jl, const int ju,
                        const int kl, const int ku) {
  if (!(retest || on)) return;
  auto eos_ = eos;
  auto fofcr_ = fofc;
  const bool cs_ = pp->pmesh->use_cubed_sphere;
  const int nmb = pp->nmb_thispack;
  const bool fld_ = bcc.extent_int(0) > 0;   // (MHD: the field's energy is not the gas's)
  auto wtempr_ = wtemp;
  auto pstr_ = pst;
  const bool sel_ = on && valid;
  const Real eta_ = eta;
  const int iden_ = iden, ivol_ = ivol;
  const Real vceil_ = eos_.vceil;
  auto coscr_ = cs_ ? pp->pcoord->cos_cell : DvceArray3D<Real>("dr_c",1,1,1);
  const int ni   = (iu - il + 1);
  const int nji  = (ju - jl + 1)*ni;
  const int nkji = (ku - kl + 1)*nji;
  Real nret_ = 0.0, nunf_ = 0.0;
  Kokkos::parallel_reduce("FOFC-retest",
  Kokkos::RangePolicy<>(DevExeSpace(), 0, nmb*nkji),
  KOKKOS_LAMBDA(const int &idx, Real &sr, Real &su) {
    const int m = idx/nkji;
    const int k = (idx - m*nkji)/nji + kl;
    const int j = (idx - m*nkji - (k - kl)*nji)/ni + jl;
    const int i = (idx - m*nkji - (k - kl)*nji - (j - jl)*ni) + il;
    if (!fofcr_(m,k,j,i)) return;
    sr += 1.0;
    const Real d = utest_(m,IDN,k,j,i);
    const Real m1 = utest_(m,IM1,k,j,i), m2 = utest_(m,IM2,k,j,i);
    const Real m3 = utest_(m,IM3,k,j,i), et = utest_(m,IEN,k,j,i);
    if (!Kokkos::isfinite(d) || !Kokkos::isfinite(m1) || !Kokkos::isfinite(m2) ||
        !Kokkos::isfinite(m3) || !Kokkos::isfinite(et)) return;
    if (!(d >= eos_.dfloor) || !(d > 0.0)) return;
    Real ekin;
    if (cs_) {
      const Real c = coscr_(m,k,j), det = 1.0 - c*c;
      ekin = 0.5*(m1*m1/d + m2*(m2 - c*m3)/(d*det) + m3*(m3 - c*m2)/(d*det));
    } else {
      ekin = 0.5*(m1*m1 + m2*m2 + m3*m3)/d;
    }
    if (vceil_ > 0.0 && 2.0*ekin/d > vceil_*vceil_) return;
    const Real econs = et - ekin - (fld_ ? 0.5*(SQR(bcc(m,IBX,k,j,i)) +
                       SQR(bcc(m,IBY,k,j,i)) + SQR(bcc(m,IBZ,k,j,i))) : 0.0);
    Real esel = econs;
    if (sel_ && (!(econs > 0.0) || econs < eta_*et)) {
      const Real se = utest_(m,iden_,k,j,i), sv = utest_(m,ivol_,k,j,i);
      if (se > 0.0 && sv > 0.0) {
        const Real ed = se*exp(pstr_(m,k,j,i)*(sv - 1.0)/se);
        if (ed > 0.0 && Kokkos::isfinite(ed)) esel = ed;
      }
    }
    if (!(esel > 0.0)) return;
    Real t, p, g1;
    bool tcl = false;
    eos_.TemperaturePressureGamma1(d, esel, wtempr_(m,k,j,i), t, p, g1, tcl);
    if (!(p >= eos_.pfloor) || !(t >= eos_.tfloor)) return;
    if (eos_.efloor_as_tfloor && tcl) return;
    Real etry = esel;
    if (eos_.ApplyEntropyFloor(d, 1.0/d, etry)) return;
    fofcr_(m,k,j,i) = false;
    su += 1.0;
  }, Kokkos::Sum<Real>(nret_), Kokkos::Sum<Real>(nunf_));
  pp->pmesh->ecounter.nfofc -= static_cast<int>(nunf_);
  hc[DC_RETEST] += nret_;
  hc[DC_UNFLAG] += nunf_;
}

//----------------------------------------------------------------------------------------
//! \fn void DualEnergy::Post
//! \brief per cell: the internal energy the ConToPrim started from, e_c = E_pre - (E - e)
//! (E - e = KE (+ EB) exactly as the inversion formed it, metric-correct on the cubed
//! sphere); the dual selection; the audit; the payment record; the slot resync.

void DualEnergy::Post(MeshBlockPack *pp, DvceArray5D<Real> &u0, DvceArray5D<Real> &w0,
                      DvceArray5D<Real> &wder, DvceArray4D<Real> &wtemp,
                      const EOS_Data &eos) {
  if (!any) return;
  const int nmb = u0.extent_int(0);
  const int n3 = u0.extent_int(2), n2 = u0.extent_int(3), n1 = u0.extent_int(4);
  auto &indcs = pp->pmesh->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke;
  const bool curv = pp->pmesh->use_cubed_sphere || pp->pmesh->use_spherical_polar ||
                    pp->pmesh->cart_str1;   // (V)
  auto vol_ = curv ? pp->pcoord->volume : DvceArray4D<Real>("duale_v", 1, 1, 1, 1);
  auto &size = pp->pmb->mb_size;
  const bool sel_ = on && armed && valid;
  const bool rs_ = on, pay_ = pay, psk_ = pay && pskip, edg_ = (report > 0);
  const bool upd_ = armed && !psk_;   // (a refresh's skip cells: other momentum sources)
  const bool drv_ = drv;
  auto dsl = drv ? repro::SlotScratch("duale_drv", 2) : repro::SlotView();
  const Real eta_ = eta;
  const Real wst_ = wst;   // energies are counted and paid with their end-of-step weight
  const int iden_ = iden, ivol_ = ivol;
  auto pre_ = pre;
  auto pst_ = pst;
  auto payv_ = payv;
  const bool grv_ = (phi.extent_int(0) > 0);
  auto phi_ = phi;
  auto eos_ = eos;
  const Real tfl_ = eos.tfloor;
  const Real tmin_ = eos.TableTempMin();
  const Real tmax_ = eos.TableTempMax();
  const int nji = n2*n1, nkji = n3*nji;
  Real s[16] = {};
  auto x1v_ = pp->pcoord->x1v;
  Kokkos::parallel_reduce("duale_post", Kokkos::RangePolicy<>(DevExeSpace(), 0, nmb*nkji),
  KOKKOS_LAMBDA(const int &idx, Real &s0, Real &s1, Real &s2, Real &s3, Real &s4,
                Real &s5, Real &s6, Real &s7, Real &s8, Real &s9, Real &s10,
                Real &s11, Real &s12, Real &s13, Real &s14, Real &s15) {
    const int m = idx/nkji;
    const int k = (idx - m*nkji)/nji;
    const int j = (idx - m*nkji - k*nji)/n1;
    const int i = idx - m*nkji - k*nji - j*n1;
    const Real d = u0(m,IDN,k,j,i);
    if (!(d > 0.0)) return;
    const bool act = (i >= is && i <= ie && j >= js && j <= je && k >= ks && k <= ke);
    const bool same = (d == pre_(m,1,k,j,i)) && (u0(m,IM1,k,j,i) == pre_(m,2,k,j,i)) &&
                      (u0(m,IM2,k,j,i) == pre_(m,3,k,j,i)) &&
                      (u0(m,IM3,k,j,i) == pre_(m,4,k,j,i));
    const Real epost = w0(m,IEN,k,j,i);
    const Real etpost = u0(m,IEN,k,j,i);
    const Real etpre = pre_(m,0,k,j,i);
    const Real mech = etpost - epost;
    const Real econs = (etpost == etpre) ? epost : (etpre - mech);
    Real efin = epost, esel = econs;
    bool dsel = false;
    if (same) {
      const bool kedom = !(econs > 0.0) || (econs < eta_*etpre);
      if (sel_ && kedom) {
        const Real se = u0(m,iden_,k,j,i), sv = u0(m,ivol_,k,j,i);
        if (se > 0.0 && sv > 0.0) {
          const Real ed = se*exp(pst_(m,k,j,i)*(sv - 1.0)/se);
          if (ed > 0.0 && Kokkos::isfinite(ed)) {
            dsel = true;
            esel = ed;
          }
        }
      }
      if (dsel) {
        // the floors of the inversion, on the selected energy (own: E rebuilt below)
        Real eint = esel, ekin = mech, etot = esel + mech, fvk = 1.0;
        Real temp = -1.0, pg = 0.0, g1 = 0.0, dde = 0.0;
        bool efl = false, tfl = false, tcl = false, tset = false, msc = false;
        bool ffd = false, stale = false;
        GeneralHydFloorsPost(eos_, d, 1.0/d, wtemp(m,k,j,i), true, false, eint, ekin,
                             etot, fvk, temp, pg, g1, efl, tfl, tcl, tset, msc, ffd,
                             stale, dde);
        w0(m,IEN,k,j,i) = eint;
        u0(m,IEN,k,j,i) = eint + mech;
        wder(m,IDPR,k,j,i) = pg;
        wder(m,IDG1,k,j,i) = g1;
        wtemp(m,k,j,i) = temp;
        efin = eint;
      }
      if (act) {
        const Real vol = curv ? vol_(m,k,j,i)
                              : size.d_view(m).dx1*size.d_view(m).dx2*size.d_view(m).dx3;
        if (kedom) s0 += 1.0;
        if (!(econs > 0.0)) s1 += 1.0;
        if (dsel) {
          s2 += 1.0;
          s3 += wst_*(esel - econs)*vol;
        }
        if (efin != esel) {
          s4 += 1.0;
          s5 += wst_*(efin - esel)*vol;
          if (kedom) s10 += 1.0;
          s12 += x1v_(m,i);   // (where: the floored cells' mean r, and energy weighted)
          s13 += wst_*(efin - esel)*vol*x1v_(m,i);
        }
        if (edg_) {
          if (tfl_ > 0.0 && econs < eos_.EnergyFromTemperature(d, tfl_)) s6 += 1.0;
          if (tmin_ > 0.0 && econs < eos_.EnergyFromTemperature(d, tmin_)) s7 += 1.0;
          if (tmax_ > 0.0 && efin > eos_.EnergyFromTemperature(d, tmax_)) s11 += 1.0;
          if (dsel && tfl_ > 0.0 && esel < eos_.EnergyFromTemperature(d, tfl_)) s9 += 1.0;
        }
      }
      // every cell, ghosts included: a ghost holds its neighbour's state and makes the
      // same selection and floors, so its payment mirrors the neighbour's (the radiation
      // ghosts then stay consistent without another exchange)
      if (pay_) payv_(m,k,j,i) += wst_*(efin - econs);
    } else {
      // a density floor / velocity ceiling cell: its total energy (with the floor mass's
      // potential energy under etotgrav) and mass change
      const Real dd = d - pre_(m,1,k,j,i);
      const Real de = etpost - etpre + (grv_ ? dd*phi_(m,k,j,i) : 0.0);
      if (act) {
        const Real vol = curv ? vol_(m,k,j,i)
                              : size.d_view(m).dx1*size.d_view(m).dx2*size.d_view(m).dx3;
        s8 += 1.0;
        s14 += wst_*de*vol;
        s15 += wst_*dd*vol;
        if (drv_) {   // (exact sums: the drive log is layout- and rank-invariant)
          repro::SlotAdd(dsl, 0, m, k, j, i, wst_*dd*vol);
          repro::SlotAdd(dsl, 1, m, k, j, i, wst_*((grv_ ? dd*phi_(m,k,j,i) : 0.0) +
                                                   (upd_ ? etpost - etpre : 0.0))*vol);
        }
      }
      // (the floor mass's Phi is counted, not paid: it depends on the potential's zero)
      if (psk_) payv_(m,k,j,i) += wst_*(etpost - etpre);
    }
    if (rs_) {
      u0(m,iden_,k,j,i) = efin;
      u0(m,ivol_,k,j,i) = 1.0;
      w0(m,iden_,k,j,i) = efin/d;
      w0(m,ivol_,k,j,i) = 1.0/d;
      pst_(m,k,j,i) = wder(m,IDPR,k,j,i);
    }
  }, Kokkos::Sum<Real>(s[0]), Kokkos::Sum<Real>(s[1]), Kokkos::Sum<Real>(s[2]),
     Kokkos::Sum<Real>(s[3]), Kokkos::Sum<Real>(s[4]), Kokkos::Sum<Real>(s[5]),
     Kokkos::Sum<Real>(s[6]), Kokkos::Sum<Real>(s[7]), Kokkos::Sum<Real>(s[8]),
     Kokkos::Sum<Real>(s[9]), Kokkos::Sum<Real>(s[10]), Kokkos::Sum<Real>(s[11]),
     Kokkos::Sum<Real>(s[12]), Kokkos::Sum<Real>(s[13]), Kokkos::Sum<Real>(s[14]),
     Kokkos::Sum<Real>(s[15]));
  if (drv) {   // (rank 0 holds the sums, the others 0)
    DvceArray1D<Real> t("duale_drvt", 2);
    repro::SlotSum(dsl, t, 2);
    auto ht = Kokkos::create_mirror_view_and_copy(HostMemSpace(), t);
    pp->pmesh->ecounter.drv_dm += ht(0);
    pp->pmesh->ecounter.drv_de += ht(1);
  }
  const int b = armed ? 0 : DC_REFRESH;
  hc[b + DC_N] += static_cast<Real>(pp->nmb_thispack)*indcs.nx1*indcs.nx2*indcs.nx3;
  hc[b + DC_KEDOM] += s[0];
  hc[b + DC_LE0] += s[1];
  hc[b + DC_SEL] += s[2];
  hc[b + DC_SEL_DE] += s[3];
  hc[b + DC_FLR] += s[4];
  hc[b + DC_FLR_DE] += s[5];
  hc[b + DC_SUBT] += s[6];
  hc[b + DC_SUBEDGE] += s[7];
  hc[b + DC_SKIP] += s[8];
  hc[b + DC_SUBT_SEL] += s[9];
  hc[b + DC_FLR_KED] += s[10];
  hc[armed ? DC_TOPE_U : DC_TOPE_R] += s[11];
  hc[b + DC_FLR_R] += s[12];
  hc[b + DC_FLR_RDE] += s[13];
  hc[b + DC_SKIP_DE] += s[14];
  hc[b + DC_SKIP_DM] += s[15];
  if (worst && (pp->pmesh->ncycle % report) == 0) Worst(pp, u0, w0);
  if (led && book && s[8] > 0.0) Book(pp, u0, eos);   // (s[8]: cells changed)
  armed = false;
  if (on) valid = true;
}

//----------------------------------------------------------------------------------------
//! \fn void DualEnergy::Book
//! \brief the momentum ledger (dual_energy.hpp): what this conversion took from the
//! active cells' momentum, by cause, with the weight wst

namespace {
struct MomCause {   // 0 floor_from_ekin, 1 ceiling, 2 other, -1 momentum unchanged
  DvceArray5D<Real> u, p;
  DvceArray3D<Real> cosc;
  Real vc;
  bool cs;
  KOKKOS_INLINE_FUNCTION
  int operator()(const int m, const int k, const int j, const int i) const {
    const Real d = p(m,1,k,j,i), p1 = p(m,2,k,j,i), p2 = p(m,3,k,j,i), p3 = p(m,4,k,j,i);
    if (u(m,IM1,k,j,i) == p1 && u(m,IM2,k,j,i) == p2 && u(m,IM3,k,j,i) == p3) return -1;
    if (u(m,IDN,k,j,i) != d) return 2;
    const Real c = cs ? cosc(m,k,j) : 0.0, di = 1.0/d;
    const Real vsq = SQR(di*p1) + (SQR(di*p2) + SQR(di*p3) - 2.0*c*SQR(di)*p2*p3)/
                     (1.0 - c*c);
    if (vc > 0.0 && vsq > SQR(vc)) return 1;
    return (u(m,IEN,k,j,i) == p(m,0,k,j,i)) ? 0 : 2;
  }
};
}  // namespace

void DualEnergy::Book(MeshBlockPack *pp, const DvceArray5D<Real> &u0,
                      const EOS_Data &eos, const DvceArray5D<Real> &dpx) {
  auto &indcs = pp->pmesh->mb_indcs;
  const int is = indcs.is, js = indcs.js, ks = indcs.ks;
  const int nx1 = indcs.nx1, nx2 = indcs.nx2, nx3 = indcs.nx3;
  const int nji = nx2*nx1, nkji = nx3*nji, nt = u0.extent_int(0)*nkji;
  const bool cs = pp->pmesh->use_cubed_sphere;
  const bool curv = cs || pp->pmesh->use_spherical_polar || pp->pmesh->cart_str1;
  auto vol_ = curv ? pp->pcoord->volume : DvceArray4D<Real>("duale_v", 1, 1, 1, 1);
  auto &size = pp->pmb->mb_size;
  auto pnl = pp->pmb->mb_panel.d_view;
  auto pre_ = pre;
  const Real wst_ = wst;
  const MomCause cause{u0, pre_, pp->pcoord->cos_cell, eos.vceil, cs};
  const bool ext = dpx.extent_int(0) > 0;
  auto dpx_ = dpx;
  auto cz = [=] KOKKOS_FUNCTION (const int m, const int k, const int j, const int i) {
    if (!ext) return cause(m, k, j, i);
    return (dpx_(m,0,k,j,i) != 0.0 || dpx_(m,1,k,j,i) != 0.0 || dpx_(m,2,k,j,i) != 0.0) ?
           0 : -1;
  };
  Real n[3] = {};
  Kokkos::parallel_reduce("duale_ledn", Kokkos::RangePolicy<>(DevExeSpace(), 0, nt),
  KOKKOS_LAMBDA(const int &idx, Real &n0, Real &n1, Real &n2) {
    const int m = idx/nkji, k = (idx - m*nkji)/nji + ks;
    const int j = (idx - m*nkji - (k - ks)*nji)/nx1 + js, i = idx%nx1 + is;
    const int c = cz(m, k, j, i);
    if (c == 0) n0 += 1.0;
    if (c == 1) n1 += 1.0;
    if (c == 2) n2 += 1.0;
  }, Kokkos::Sum<Real>(n[0]), Kokkos::Sum<Real>(n[1]), Kokkos::Sum<Real>(n[2]));
  for (int q = 0; q < 3; ++q) {
    if (!(n[q] > 0.0)) continue;
    repro::ReproVal<6> r;
    Kokkos::parallel_reduce("duale_led", Kokkos::RangePolicy<>(DevExeSpace(), 0, nt),
    KOKKOS_LAMBDA(const int &idx, repro::ReproVal<6> &a) {
      const int m = idx/nkji, k = (idx - m*nkji)/nji + ks;
      const int j = (idx - m*nkji - (k - ks)*nji)/nx1 + js, i = idx%nx1 + is;
      if (cz(m, k, j, i) != q) return;
      const Real v = wst_*(curv ? vol_(m,k,j,i) : size.d_view(m).dx1*size.d_view(m).dx2*
                                                  size.d_view(m).dx3);
      Real dp[3];
      for (int b = 0; b < 3; ++b) {
        dp[b] = ext ? dpx_(m,b,k,j,i) : u0(m,IM1+b,k,j,i) - pre_(m,2+b,k,j,i);
      }
      if (cs) {   // the covariant (2, 3) on theta_hat = phi_hat x r_hat and phi_hat
        const auto &sz = size.d_view(m);
        Real f2, f3;
        GnomonicPhiHat(pnl(m), 0.25*M_PI*CellCenterX(j - js, nx2, sz.x2min, sz.x2max),
                       0.25*M_PI*CellCenterX(k - ks, nx3, sz.x3min, sz.x3max), f2, f3);
        const Real c = cause.cosc(m,k,j), det = 1.0 - c*c, sn = sqrt(det);
        if (f2 == 0.0 && f3 == 0.0) {f2 = c; f3 = 1.0;}   // (the axis)
        const Real t2 = (f3 - c*f2)/sn, t3 = (c*f3 - f2)/sn, d2 = dp[1], d3 = dp[2];
        dp[1] = (d2*(t2 - c*t3) + d3*(t3 - c*t2))/det;
        dp[2] = (d2*(f2 - c*f3) + d3*(f3 - c*f2))/det;
      }
      for (int b = 0; b < 3; ++b) {
        a.s[b].Add(v*dp[b]);
        a.s[3+b].Add(v*fabs(dp[b]));
      }
    }, repro::ReproRed<6, Kokkos::HostSpace>(r));
    lsum[q*nlq].Add(n[q]);
    for (int b = 0; b < 6; ++b) lsum[q*nlq+1+b].Join(r.s[b]);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void DualEnergy::LedgerLine
//! \brief the ledger of the accepted step (when: "cycle N" or "initial") over all ranks;
//! nothing printed where no cell's momentum changed

static void LedgerText(const char *pre, const std::string &when, const Real *t) {
  const char *nm[3] = {"ekin", "vceil", "other"};
  std::string s;
  for (int c = 0; c < 3; ++c) {
    const Real *v = t + 7*c;
    if (v[0] == 0.0) continue;
    char b[220];
    std::snprintf(b, sizeof(b), " %s %.0f dp %.15e %.15e %.15e |dp| %.6e %.6e %.6e",
                  nm[c], v[0], v[1], v[2], v[3], v[4], v[5], v[6]);
    s += b;
  }
  if (!s.empty()) std::printf("%s%s:%s\n", pre, when.c_str(), s.c_str());
}

void DualEnergy::LedgerLine(const std::string &when) {
  if (!led) return;
  repro::AllMerge(lsum, 3*nlq);
  Real v[3*nlq];  // NOLINT(runtime/arrays): nlq is static constexpr
  for (int q = 0; q < 3*nlq; ++q) {
    v[q] = lsum[q].Value();
    ltot[q] += v[q];
    lsum[q].Init();
  }
  if (global_variable::my_rank == 0) LedgerText("CLEAN FLOORMOM ", when, v);
}

void DualEnergy::LedgerTotal() {
  if (!led || global_variable::my_rank != 0) return;
  LedgerText("<hydro> floor momentum ledger, accepted steps, RK-weighted", "", ltot);
}

//----------------------------------------------------------------------------------------
//! \fn void DualEnergy::Worst
//! \brief floor_audit_worst: this rank's active cell of the largest energy the inversion
//! (floors, ceiling, selection) gave, (E_after - E_before) x vol, with its state before
//! and after: density, total and internal energy, the kinetic energy by component

void DualEnergy::Worst(MeshBlockPack *pp, const DvceArray5D<Real> &u0,
                       const DvceArray5D<Real> &w0) {
  auto &indcs = pp->pmesh->mb_indcs;
  const int is = indcs.is, js = indcs.js, ks = indcs.ks;
  const int nx1 = indcs.nx1, nx2 = indcs.nx2, nx3 = indcs.nx3;
  const int nmb = u0.extent_int(0), nji = nx2*nx1, nkji = nx3*nji;
  const bool curv = pp->pmesh->use_cubed_sphere || pp->pmesh->use_spherical_polar ||
                    pp->pmesh->cart_str1;   // (V)
  auto vol_ = curv ? pp->pcoord->volume : DvceArray4D<Real>("duale_v", 1, 1, 1, 1);
  auto &size = pp->pmb->mb_size;
  auto pre_ = pre;
  using ML = Kokkos::MaxLoc<Real, int>;
  ML::value_type mx;
  Kokkos::parallel_reduce("duale_worst", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          nmb*nkji),
  KOKKOS_LAMBDA(const int &idx, ML::value_type &v) {
    const int m = idx/nkji, k = (idx - m*nkji)/nji + ks;
    const int j = (idx - m*nkji - (k - ks)*nji)/nx1 + js, i = idx%nx1 + is;
    const Real vol = curv ? vol_(m,k,j,i)
                          : size.d_view(m).dx1*size.d_view(m).dx2*size.d_view(m).dx3;
    const Real de = (u0(m,IEN,k,j,i) - pre_(m,0,k,j,i))*vol;
    if (de > v.val) {v.val = de; v.loc = idx;}
  }, ML(mx));
  if (!(mx.val > 0.0)) return;
  const int m = mx.loc/nkji, k = (mx.loc - m*nkji)/nji + ks;
  const int j = (mx.loc - m*nkji - (k - ks)*nji)/nx1 + js, i = mx.loc%nx1 + is;
  // the cell's values gathered on the device into one contiguous view, then copied:
  // 0-4 u0, 5-9 the state before (E, d, m1-3), 10 w0 eint, 11 Phi, 12-14 x1v x2v x3v
  // (0 on the cubed sphere, which has no x1v / x2v / x3v)
  DvceArray1D<Real> cv("duale_wc", 15);
  auto x1v_ = pp->pcoord->x1v, x2v_ = pp->pcoord->x2v, x3v_ = pp->pcoord->x3v;
  const bool grv = (phi.extent_int(0) > 0);
  const bool cs = pp->pmesh->use_cubed_sphere;
  auto phi_ = phi;
  par_for("duale_wcell", DevExeSpace(), 0, 0, KOKKOS_LAMBDA(const int) {
    for (int n = 0; n < 5; ++n) {
      cv(n) = u0(m,n,k,j,i);
      cv(5+n) = pre_(m,n,k,j,i);
    }
    cv(10) = w0(m,IEN,k,j,i);
    cv(11) = grv ? phi_(m,k,j,i) : 0.0;
    cv(12) = cs ? 0.0 : x1v_(m,i);
    cv(13) = cs ? 0.0 : x2v_(m,j);
    cv(14) = cs ? 0.0 : x3v_(m,k);
  });
  auto hv = Kokkos::create_mirror_view_and_copy(HostMemSpace(), cv);
  auto hu = [&](const int n) {return hv(n);};
  auto hp = [&](const int n) {return hv(5+n);};
  const Real ph = hv(11);
  const Real d0 = hp(1), d1 = hu(IDN);
  Real k0[3], k1[3];
  for (int n = 0; n < 3; ++n) {
    k0[n] = 0.5*SQR(hp(2+n))/d0;
    k1[n] = 0.5*SQR(hu(IM1+n))/d1;
  }
  std::printf("<%s> floor_audit_worst cycle %d %s rank %d gid %d kji %d %d %d r %.6e "
              "th %.6e ph %.6e dE %.4e rho %.4e -> %.4e E %.4e -> %.4e eint_pre %.4e "
              "eint %.4e KE123 %.4e %.4e %.4e -> %.4e %.4e %.4e Phi %.4e\n", blk.c_str(),
              pp->pmesh->ncycle, armed ? "[update]" : "[refresh]",
              global_variable::my_rank, pp->pmb->mb_gid.h_view(m), k, j, i, hv(12),
              hv(13), hv(14), mx.val, d0, d1, hp(0), hu(IEN),
              hp(0) - k0[0] - k0[1] - k0[2], hv(10), k0[0], k0[1], k0[2], k1[0], k1[1],
              k1[2], ph);
  std::fflush(stdout);
}

//----------------------------------------------------------------------------------------
//! \fn void DualEnergy::Report

void DualEnergy::Report(MeshBlockPack *pp) {
  if (report <= 0) return;
  const int cyc = pp->pmesh->ncycle;
  if ((cyc % report) != 0 || cyc == last_report) return;
  last_report = cyc;
  Real c[DC_NCNT];
  for (int n = 0; n < DC_NCNT; ++n) c[n] = hc[n];
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, c, DC_NCNT, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
  if (global_variable::my_rank != 0) return;
  std::ostringstream os;   // (its own precision: std::cout's is set elsewhere)
  os.precision(10);
  for (int h = 0; h < 2; ++h) {
    const int b = h ? DC_REFRESH : 0;
    os << "<" << blk << "> floor_audit cycle " << cyc << (h ? " [refresh]" :
              " [update]") << " cell-c2p " << c[b+DC_N] << " e_c<=0 " << c[b+DC_LE0]
              << " kedom " << c[b+DC_KEDOM] << " sub_tfloor " << c[b+DC_SUBT]
              << " sub_edge " << c[b+DC_SUBEDGE] << " dual " << c[b+DC_SEL]
              << " dual_de " << c[b+DC_SEL_DE] << " dual_sub_tfloor " << c[b+DC_SUBT_SEL]
              << " floored " << c[b+DC_FLR] << " (kedom " << c[b+DC_FLR_KED]
              << ") floor_de " << c[b+DC_FLR_DE] << " <r> " << c[b+DC_FLR_R]/
                 fmax(c[b+DC_FLR], 1.0) << " <r>_de " << c[b+DC_FLR_RDE]/
                 (c[b+DC_FLR_DE] != 0.0 ? c[b+DC_FLR_DE] : 1.0) << " skip(dfloor/vceil) "
              << c[b+DC_SKIP] << " skip_de " << c[b+DC_SKIP_DE] << " skip_dm "
              << c[b+DC_SKIP_DM] << " above_table_top " << c[h ? DC_TOPE_R : DC_TOPE_U]
              << std::endl;
  }
  os << "<" << blk << "> floor_audit cycle " << cyc << " pay: paid " << c[DC_PAID]
            << " unpaid " << c[DC_UNPAID] << " given_to_rad " << c[DC_GIVEN]
            << " cells " << c[DC_NPAY] << " | fofc_retest: retested " << c[DC_RETEST]
            << " unflagged " << c[DC_UNFLAG] << std::endl;
  std::cout << os.str() << std::flush;
}

//----------------------------------------------------------------------------------------
//! \fn void DualPayFromRad

Real DualPayFromRad(MeshBlockPack *pp, DualEnergy &de, DvceArray5D<Real> &urad,
                    const int ie, const Real ch_cl, const Real efl, const Real cl) {
  if (!de.pay || !de.init) return 0.0;
  auto &indcs = pp->pmesh->mb_indcs;
  const int is = indcs.is, ie_ = indcs.ie, js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke;
  const int ni = de.payv.extent_int(3), nj = de.payv.extent_int(2);
  const int nk = de.payv.extent_int(1);
  const int nmb = pp->nmb_thispack;
  const bool curv = pp->pmesh->use_cubed_sphere || pp->pmesh->use_spherical_polar ||
                    pp->pmesh->cart_str1;   // (V)
  auto vol_ = curv ? pp->pcoord->volume : DvceArray4D<Real>("duale_v", 1, 1, 1, 1);
  auto &size = pp->pmb->mb_size;
  auto payv_ = de.payv;
  const int nji = nj*ni, nkji = nk*nji;
  const bool col = de.pcol;
  Real paid = 0.0, unpaid = 0.0, npay = 0.0, given = 0.0;
  // (what a cell's E_rad can give: E above e_floor and above its beam |F|/c, urad's F at
  // ie + 1 .. 3; the write-back's cone of the floors)
  auto eb = [=] KOKKOS_FUNCTION (const int m, const int k, const int j, const int i) {
    return fmax(efl, sqrt(SQR(urad(m,ie+1,k,j,i)) + SQR(urad(m,ie+2,k,j,i)) +
                          SQR(urad(m,ie+3,k,j,i)))/cl);
  };
  Kokkos::parallel_reduce("duale_pay", Kokkos::RangePolicy<>(DevExeSpace(), 0, nmb*nkji),
  KOKKOS_LAMBDA(const int &idx, Real &sp, Real &su, Real &sn, Real &sg) {
    const int m = idx/nkji;
    const int k = (idx - m*nkji)/nji;
    const int j = (idx - m*nkji - k*nji)/ni;
    const int i = idx - m*nkji - k*nji - j*ni;
    const Real need = payv_(m,k,j,i);
    if (need == 0.0) return;
    payv_(m,k,j,i) = 0.0;
    const bool act = (i >= is && i <= ie_ && j >= js && j <= je && k >= ks && k <= ke);
    const Real vol = curv ? vol_(m,k,j,i)
                          : size.d_view(m).dx1*size.d_view(m).dx2*size.d_view(m).dx3;
    const Real er = urad(m,ie,k,j,i);
    const Real fa = act ? 1.0 : 0.0;
    if (act) sn += 1.0;
    if (need > 0.0) {
      const Real want = ch_cl*need;                   // radiation units
      const Real take = fmin(want, fmax(er - eb(m,k,j,i), 0.0));
      urad(m,ie,k,j,i) = er - take;
      sp += fa*(take/ch_cl)*vol;
      if (col && act) {   // (rad_column: the rest from the column, below)
        payv_(m,k,j,i) = (want - take)*vol;
      } else {
        su += fa*((want - take)/ch_cl)*vol;
      }
    } else {
      urad(m,ie,k,j,i) = er - ch_cl*need;
      sg += fa*(-need)*vol;
    }
  }, Kokkos::Sum<Real>(paid), Kokkos::Sum<Real>(unpaid), Kokkos::Sum<Real>(npay),
     Kokkos::Sum<Real>(given));
  // floor_pay = rad_column: what the cell's E_rad could not cover is taken from the E_rad
  // above e_floor of the nearest cells of its radial column, i -+ d, the pair split by
  // their energy above the floor (implicit_pos_gas_cons's column pass, WriteBack)
  if (col) {
    Real cp = 0.0, cu = 0.0;
    Kokkos::parallel_reduce("duale_pay_col", Kokkos::MDRangePolicy<Kokkos::Rank<3>>(
                            DevExeSpace(), {0, ks, js}, {nmb, ke + 1, je + 1}),
    KOKKOS_LAMBDA(const int m, const int k, const int j, Real &sp, Real &su) {
      auto vol = [&](const int q) {
        return curv ? vol_(m,k,j,q)
                    : size.d_view(m).dx1*size.d_view(m).dx2*size.d_view(m).dx3;
      };
      for (int i = is; i <= ie_; ++i) {
        Real def = payv_(m,k,j,i);
        if (!(def > 0.0)) continue;
        payv_(m,k,j,i) = 0.0;
        for (int d = 1; d <= ie_ - is && def > 0.0; ++d) {
          const int qa = i - d, qb = i + d;
          const Real aa = (qa >= is) ? fmax(urad(m,ie,k,j,qa) - eb(m,k,j,qa), 0.0)*vol(qa)
                                     : 0.0;
          const Real ab = (qb <= ie_) ?
                              fmax(urad(m,ie,k,j,qb) - eb(m,k,j,qb), 0.0)*vol(qb)
                                      : 0.0;
          const Real at = aa + ab;
          if (!(at > 0.0)) continue;
          const Real tk = fmin(def, at);
          if (aa > 0.0) {
            urad(m,ie,k,j,qa) = fmax(urad(m,ie,k,j,qa) - (tk*aa/at)/vol(qa),
                                     eb(m,k,j,qa));
          }
          if (ab > 0.0) {
            urad(m,ie,k,j,qb) = fmax(urad(m,ie,k,j,qb) - (tk*ab/at)/vol(qb),
                                     eb(m,k,j,qb));
          }
          def -= tk;
          sp += tk/ch_cl;
        }
        su += def/ch_cl;
      }
    }, Kokkos::Sum<Real>(cp), Kokkos::Sum<Real>(cu));
    paid += cp;
    unpaid += cu;
  }
  // (no silent fallback: energy the column could not give is created, reported; with
  // floor_pay_retry the Driver takes the cycle again instead)
  Real ug = 0.0;
  if (col || de.pretry) {
    ug = unpaid;
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, &ug, 1, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
    if (ug > 0.0 && global_variable::my_rank == 0) {
      std::printf("CLEAN WARNING cycle %d: floor_pay = rad_column left %.6e of the fluid "
                  "floors' energy unpaid (%s)\n", pp->pmesh->ncycle, ug,
                  de.pretry ? "the cycle is taken again" : "created");
    }
  }
  de.hc[DC_PAID] += paid;
  de.hc[DC_UNPAID] += unpaid;
  de.hc[DC_NPAY] += npay;
  de.hc[DC_GIVEN] += given;
  return ug;
}

}  // namespace fluid
