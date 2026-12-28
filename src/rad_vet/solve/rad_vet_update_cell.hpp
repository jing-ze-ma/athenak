#ifndef RAD_VET_SOLVE_RAD_VET_UPDATE_CELL_HPP_
#define RAD_VET_SOLVE_RAD_VET_UPDATE_CELL_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_update_cell.hpp
//! \brief the write-back's largest kernels: the cell (WbCell) and the central cross flux
//! of the faces (WbCrossFaces).  They compile in files of their own beside each other
//! (nvcc takes one thread a file): rad_vet_update_cell.cpp, rad_vet_update_faces_any.cpp,
//! _star.cpp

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

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void WbCrossFaces
//! \brief WriteBack's central cross flux of the faces normal to n into v: the inner faces
//! (args pi, inr) and the blocks' two end planes (args pe), as RhsFacesDir, RhsFacesEnd

template <int n, typename SI, typename SE>
void WbCrossFaces(const SI *pi, const SE *pe, const DvceArray5D<Real> &v,
                  const FaceGrid &g);

//! \brief the radial component of a vector v in the components of
//! FaceFrameGasMomentum (spherical polar: v[0]; the cubed sphere: r_hat . v)

KOKKOS_INLINE_FUNCTION
static Real RadialPart(const SolveArgs &x, const int m, const int k, const int j,
                       const int i, const Real v[3]) {
  if (!x.cub) return v[0];
  return x.g(m,CLG_R,k,j,i)*v[0] + x.g(m,CLG_R+1,k,j,i)*v[1] + x.g(m,CLG_R+2,k,j,i)*v[2];
}

//----------------------------------------------------------------------------------------
//! \struct WbCell
//! \brief WriteBack's cell (k,j,i): the new E, cell flux and gas, and what the floors
//! pay. prb, WbFct's probe: no side effects, the cell's E without its face transport, e +
//! qf, into wfp 3.  SA, SH: the args and those of the momentum state F^H, SolveArgs or
//! CaseArgs' one case (on the general args each thread needs a large stack)

template <typename SA, typename SH, bool prb>
struct WbCell {
  const SA *px;
  const SH *pxh;
  DvceArray5D<Real> uh, fr, lf, u0_, inc_, kk, wfp, mlb, ekd;
  DvceArray4D<Real> aref, fmd, wc, es, stq, pfd, pgd, hnd, lzw, lzq;
  DvceArray2D<int> mfi;
  DvceArray3D<Real> ecos;
  DvceArray1D<Real> pc_;
  DualArray1D<int>::t_dev epnl;
  DualArray1D<RegionSize> embs;
  SlotView psl;
  EOS_Data eos;
  Real h, fra, arad_, tgf, pgf, efl;
  int fref, is, js, ks, en1, en2, en3;
  bool lvs, lph, lvl, feedback, lzb, lzr, stg_, wsp, wpa, wpn, fm, ml, eso, stw, ekp,
      esph, ecub, gcol, hret, dinf, slopes;

  KOKKOS_INLINE_FUNCTION
  void operator()(const int m, const int k, const int j, const int i) const {
    const SA &x = *px;   // (in device memory: no per-thread copy)
    const SH &xh = *pxh;
    Real e = x.w(m,CLW_X,k,j,i);
    auto rad = [&](const Real v[3]) {   // a cell vector's x1 part (cs: along r_hat)
      Real q[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0} };
      if (x.cub) CsFrame(x, m, k, j, i, q);
      return q[0][0]*v[0] + q[0][1]*v[1] + q[0][2]*v[2];
    };
    if (lvs) {
      Real dr[3], mg[3];
      CellMomentumChange(xh, CLW_X, m, k, j, i, dr, mg);
      if (lph) {
        for (int n = 0; n < 3; ++n) lf(m,n,k,j,i) = dr[n]/h;
      } else {   // (x1 shells: the radial force density, as the feedback write-back's)
        fr(m,1,k,j,i) = rad(dr)/h;
      }
    }
    Real dm[3] = {0.0, 0.0, 0.0}, dh[3] = {0.0, 0.0, 0.0};
    Real den = 0.0, wsl = 0.0;
    if (feedback) {
      Real mg[3], pg[3], rf[3], dlz = 0.0;
      CellMomentumChange(xh, CLW_X, m, k, j, i, dm, mg);
      if (lzb && (x.cub || x.sph)) {   // (dlz = -V R (dF/c^2 + dp)_phi)
        Real q[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0} };
        Real fp = 0.0, dp = 0.0;
        const Real rc = x.cub ? CsFrame(x, m, k, j, i, q) : x.x1v(m,i)*x.tg(m,2,j);
        for (int c = 0; c < 3; ++c) {
          fp += q[2][c]*xh.fcell(m,c,k,j,i);
          dp += q[2][c]*dm[c];
        }
        const Real fo = u0_(m,VET_F3,k,j,i) + (stg_ ? inc_(m,VET_T2_F1+2,k,j,i) : 0.0);
        dlz = -x.vol(m,k,j,i)*rc*((fp - fo)/(x.c*x.c) + dp);
      }
      // (wb_level: the radiation force density the gas gets this solve, along RefForce's
      // x1 direction; a further radiation force on dm, e.g. FPM's pools, goes above this
      // line; the L_z bookkeeping below does not enter)
      if (lvl && lph) {   // (wb_level_bins = phi: the vector)
        for (int n = 0; n < 3; ++n) lf(m,n,k,j,i) = dm[n]/h;
      } else if (lvl) {
        fr(m,1,k,j,i) = rad(dm)/h;
      }
      FaceFrameGasMomentum(x, uh, m, k, j, i, pg);
      RefForce(x, fref, fr, aref, uh(m,IDN,k,j,i), m, k, j, i, rf);
      for (int n = 0; n < 3; ++n) {   // force_reference
        if (fref != VET_FREF_NONE) dm[n] -= h*rf[n];
      }
      if (lzb && fref == VET_FREF_CLEAN) {   // the reference torque withheld: booked
        Real q[3][3];
        const Real r = x.cub ? CsFrame(x, m, k, j, i, q) : x.x1v(m,i)*x.tg(m,2,j);
        dlz += h*x.vol(m,k,j,i)*r*(x.cub ? q[2][0]*rf[0] + q[2][1]*rf[1] + q[2][2]*rf[2]
                                         : rf[2]);
      }
      if (fm) fmd(m,k,j,i) = RadialPart(x, m, k, j, i, dm);
      if (x.vzero) dm[0] = dm[1] = dm[2] = dlz = 0.0;   // frozen gas momentum
      const bool mg1 = ml && mfi(m,i) > 1;   // (a merged group: its books, mlb)
      for (int n = 0; mg1 && n < 3; ++n) dm[n] = x.w(m,CLW_DM+n,k,j,i);
      if (lzb) lzw(m,k,j,i) = dlz;   // (LzBook)
      if (lzr) {   // (the torque of its rows' physical x1 faces, HrPi's phi flux with
        // HrLever's lever, as HrBooks: Lz_rflx)
        Real rb = 0.0;
        for (int s = 0; s < 2 && !x.vzero && !x.cub; ++s) {
          if (!IsBoundaryFace(xh, 0, m, k, j, i+s)) continue;
          rb += (s ? 1.0 : -1.0)*DivW(xh, 0, m, k, j, i, s)*HrLever(xh, 0, 2, m, j, i, s)*
                HrPi(xh, CLW_X, 0, 2, m, k, j, i, s);
        }
        if (x.cub) {   // (the cubed sphere: each physical x1 face's whole torque
          // (M_f x Pi_f)_z, the rows' lever A_f X_c x Pi_f plus CsTorque's difference
          // (HrCellFlux), CsTorque about X_c = 0; Pi_f the rows' own, HrPi3)
          const Real v = CellVolume(x, m, k, j, i);
          Real tq = 0.0;
          for (int s = 0; s < 2 && !x.vzero; ++s) {
            if (!IsBoundaryFace(xh, 0, m, k, j, i+s)) continue;
            Real p[3];
            HrPi3(xh, CLW_X, 0, m, k, j, i, s, p);
            tq += (s ? 1.0 : -1.0)*CsTorque(xh, 0, m, k, j, i, s, v, 0.0, 0.0, p[0], p[1],
                                            nullptr);
          }
          lzq(m,k,j,i) = h*tq;
        } else {
          lzq(m,k,j,i) = h*x.vol(m,k,j,i)*x.x1v(m,i)*x.tg(m,2,j)*rb;
        }
      }
      // the force work at the stage velocity (the E row's W at convergence); wb_arad: wr,
      // the reference work at the velocity after the kick, which E pays
      // kg: the kinetic energy the gas gains, (v_old + dm/(2 rho)).dm; den - kg its eint
      Real wk = 0.0, wr = 0.0, kg = 0.0;
      for (int n = 0; n < 3; ++n) {
        wk += (pg[n] + dm[n])*dm[n]/uh(m,IDN,k,j,i);
        kg += (pg[n] + 0.5*dm[n])*dm[n]/uh(m,IDN,k,j,i);
        if (wsp && !x.vzero) wr += h*rf[n]*(pg[n] + dm[n])/uh(m,IDN,k,j,i);
        dh[n] = dm[n];
      }
      if (mg1) {
        wk = mlb(m,0,k,j,i);
        wr = mlb(m,1,k,j,i);
        kg = mlb(m,2,k,j,i);
      }
      if (x.cub) {   // the hydro's components of dm, from the frame of y
        Real dy[3] = {dm[0], dm[1], dm[2]};
        ToHydroFrame(x, m, k, j, i, dy);
        GasChange(x, m, k, j, i, dy, dh);
      }
      if (mg1 && !prb) uh(m,IEN,k,j,i) += mlb(m,5,k,j,i) - mlb(m,6,k,j,i);
      for (int n = 0; n < 3 && !prb; ++n) uh(m,IM1+n,k,j,i) += dh[n];
      // gas energy: exactly what the radiation gives up besides its flux divergence, so
      // total energy changes only by the face fluxes
      // (CLW_Q, the energy flux's; esrc, an external source of E, is not the gas's)
      den = -(e - x.w(m,CLW_EO,k,j,i)) - x.w(m,CLW_Q,k,j,i) +
            (eso ? h*(mg1 ? mlb(m,4,k,j,i) : es(m,k,j,i)) : 0.0);
      // steady start: the eint of the iterate's T, not the residual of a step h -> inf
      if (x.vzero) {
        Real ei, p, chi_rho, chi_t, cv;
        eos.ThermoAt(uh(m,IDN,k,j,i), x.w(m,CLW_T,k,j,i), ei, p, chi_rho, chi_t, cv);
        den = ei - x.w(m,CLW_EI,k,j,i);
      } else {
        // the gas takes the exchange of the solution at the iterate's T, the beta terms
        // and W; E the rest (its fluxes): the linear solve's residual goes to E, not eint
        const Real t = x.w(m,CLW_T,k,j,i);
        const Real ex = h*x.c*(x.op(m,VET_OP_P,k,j,i)*x.w(m,CLW_GM,k,j,i)*arad_*
                               SQR(SQR(t)) -
                               x.op(m,VET_OP_E,k,j,i)*fmax(e, 0.0));
        // the residual over the row's local diagonal (all of it in a scattering cell,
        // little where the exchange is stiff).  wpa: E pays fref_wacc; the slope keeps no
        // payment
        const Real wp = (wpa && !mg1) ? fra*wc(m,k,j,i) : wr;
        // the gas eint changes by that of its T root (>= tfloor),
        // e(rho, T) - eint, not by the exchange (two terms ~E >> eint where r ~ 1):
        // positive by construction; E takes all the rest.  The floor only here (inside
        // the Newton passes it caused 2-cycles); a root below it raises the gas to
        // e(rho, tfloor) with E's energy, counted as implicit_pos_gas
        Real eg = x.w(m,CLW_EP,k,j,i) - ex;
        // update_exchange_local: the cell's exchange solved exactly from the transported
        // E* = X + den - wk - wp at the solve's opacities, G and s = EP: the root
        // T >= tfloor of (1 + b)(e(rho, T) - eint) + c4 T^4 - b E* - s (b = h c kE,
        // c4 = h c kP G a), increasing in T, so unique; E = (E* - s + c4 T^4)/(1 + b) > 0
        // for E* - s > 0 and the gas takes E* - E; the face FCT's probe keeps the
        // iterate's T
        const Real es = x.w(m,CLW_X,k,j,i) + den - wk - wp;
        const Real sp = x.w(m,CLW_EP,k,j,i);
        const Real lb = x.h*x.c*x.op(m,VET_OP_E,k,j,i);
        if (!prb) {
          // (the gas starts from eint + the kick's heat wk - kg = dm.dm/(2 rho), which
          // the books below give it: eint ends at e(rho, T) of this root)
          const Real d = uh(m,IDN,k,j,i), e0 = x.w(m,CLW_EI,k,j,i) + wk - kg;
          const Real c4 = x.h*x.c*x.op(m,VET_OP_P,k,j,i)*x.w(m,CLW_GM,k,j,i)*arad_;
          auto fx = [&](const Real tt, Real &df) {
            Real ee, p, chi_rho, chi_t, cv;
            eos.ThermoAt(d, tt, ee, p, chi_rho, chi_t, cv);
            df = (1.0 + lb)*d*cv + 4.0*c4*tt*tt*tt;
            return (1.0 + lb)*(ee - e0) + c4*SQR(SQR(tt)) - lb*es - sp;
          };
          Real df, tl = tgf, th = fmax(t, tgf), tr = tgf;
          const bool flo = !(fx(tl, df) < 0.0);
          if (!flo) {
            for (int n = 0; n < 2100 && fx(th, df) < 0.0; ++n) {tl = th; th *= 2.0;}
            tr = th;
            Real fr = fx(tr, df);
            for (int n = 0; n < 200 && fr != 0.0 && th - tl > 4.0e-16*th; ++n) {
              if (fr > 0.0) {th = tr;} else {tl = tr;}
              const Real tn = tr - fr/df;
              tr = (tn > tl && tn < th) ? tn : 0.5*(tl + th);
              fr = fx(tr, df);
            }
          }
          // a root at tfloor: the exchange at T = tfloor; the gas's rest to e(rho,
          // tfloor) is implicit_pos_gas's raise, below
          Real ei, p, chi_rho, chi_t, cv;
          eos.ThermoAt(d, tr, ei, p, chi_rho, chi_t, cv);
          eg = flo ? (lb*es + sp - c4*SQR(SQR(tgf)))/(1.0 + lb) : ei - e0;
        } else {
          Real ei, p, chi_rho, chi_t, cv;
          eos.ThermoAt(uh(m,IDN,k,j,i), fmax(t, tgf), ei, p, chi_rho, chi_t, cv);
          // (the probe as the root: heat kept)
          eg = ei - x.w(m,CLW_EI,k,j,i) - (wk - kg);
        }
        // the work the row took (and q X) but the gas's kinetic energy did not receive
        // goes to E whole, eint the heating only
        const Real dw = x.w(m,CLW_XW,k,j,i) - wk - wp +
                        x.w(m,CLW_PD,k,j,i)*x.w(m,CLW_X,k,j,i);
        const Real rd = den - eg - wk - wp - dw + dw;
        // (the closure, reduced below)
        x.w(m,CLW_PW,k,j,i) = fabs(den - eg - wk - wp)/fmax(fabs(e) +
            fabs(x.w(m,CLW_EO,k,j,i)) + fabs(x.w(m,CLW_EI,k,j,i)), 1.0e-300);
        // the cone of the floors: E gives the gas the energy beyond the solve's exchange
        // (rd < 0: a root at tfloor, or the linear solve's E-row residual) only down to
        // max(e_floor, |F|/c); what it keeps, rdl - rd, is taken from the radiation of
        // the cell's radial column (pfd, as implicit_pos_floor_cons), not from the gas
        // (which pays only what a column of beams cannot):
        // the gas still gets its root eg (the residual, ~1e-5 E, put on a floor-density
        // gas of eint ~1e-7 E would wipe it to tfloor in a free-streaming halo).  E keeps
        // the beam it carries, F untouched, no momentum
        const Real fcn = mg1 ? mlb(m,3,k,j,i) :
                         sqrt(SQR(x.fcell(m,0,k,j,i)) + SQR(x.fcell(m,1,k,j,i)) +
                              SQR(x.fcell(m,2,k,j,i)))/x.c;
        const Real rdl = (rd < 0.0) ?
                         fmin(fmax(rd, fmax(efl, fcn) - e), 0.0) : rd;
        e += rdl;
        // (a remainder at the round-off of the cell's books, gas eint included, stays
        // with the gas: on a cold E, arad 1e-12, the column cannot cover it;
        // rdl - rd >= 0)
        const bool cpy = (rdl - rd) > 1.0e-12*(fabs(den) + fabs(eg) + fabs(wk) +
            fabs(wp) + fabs(x.w(m,CLW_EI,k,j,i)) + fabs(e) + fabs(x.w(m,CLW_EO,k,j,i)));
        if (!prb && cpy) {
          Kokkos::atomic_add(&pc_(VET_POS_CONE), 1.0);
          SlotAdd(psl, VET_POS_CONE_DE, m, k, j, i, (rdl - rd)*CellVolume(x, m, k, j, i));
          pfd(m,k,j,i) += (rdl - rd)*CellVolume(x, m, k, j, i);
        }
        if (prb) {   // less E's round-off and e_floor: a limited cell stays above it
          // (in a merged group the member's own h div Phi: WbFct sums the member's own
          // faces, whose light differs from the group's mean by many E at large c h/dx;
          // with the mean, a group's E > 0 looked as if it could not pay them)
          const Real q = wfp(m,3,k,j,i);
          wfp(m,3,k,j,i) = e + q - efl -
              1.0e-12*(fabs(e) + fabs(q) + fabs(eg) + fabs(wk) +
              fabs(wp) + fabs(x.w(m,CLW_X,k,j,i)) + fabs(x.w(m,CLW_EO,k,j,i)));
          return;
        }
        den -= (cpy ? rd : rdl) + wp;   // (cpy: column)
        wsl = wp;
        if (wpn) wc(m,k,j,i) = 0.5*(wc(m,k,j,i) - wp);
        // a gas eint below e_min = max(e(rho, tfloor), 1e-3 x its old eint) is raised to
        // it with energy from the cell's E above e_floor (gas + E kept; counted)
        Real ef = 0.0, pr, chi_rho, chi_t, cv;
        if (eos.tfloor > 0.0) {
          eos.ThermoAt(uh(m,IDN,k,j,i), eos.tfloor, ef, pr, chi_rho, chi_t, cv);
        }
        // from the gas's true eint, the stage start's deficit below 0 included
        const Real ei = x.w(m,CLW_EI,k,j,i) - (stw ? stq(m,k,j,i) : 0.0);
        const Real emin = fmax(ef, pgf*fmax(ei, 0.0));
        const Real need = emin - ei - (den - kg);
        const Real vol = CellVolume(x, m, k, j, i);
        // the chain: the kinetic energy first under
        // floor_from_ekin, as the inversion pays its tfloor raise; then E down to
        // max(e_floor, |F|/c); then the column / the hand-on, below
        Real un = need;
        if (ekp && un > 1.0e-12*emin) {   // (PDIVV (A): the kinetic energy, E fixed)
          Real q[3] = {uh(m,IM1,k,j,i), uh(m,IM2,k,j,i), uh(m,IM3,k,j,i)}, dq[3];
          const Real pay = EkinFloorPay(esph, ecub, epnl(m), embs.d_view(m),
                                        ecub ? ecos(m,k,j) : 0.0, i - is, j - js, k - ks,
                                        en1, en2, en3, uh(m,IDN,k,j,i), un, q, dq);
          if (pay > 0.0) {
            for (int b = 0; b < 3; ++b) {   // (a state change, as the inversion's: not
              uh(m,IM1+b,k,j,i) = q[b];     // in the slopes; FLOORMOM's stage weight)
              ekd(m,b,k,j,i) = dq[b];
            }
            kg -= pay;
            un -= pay;
            Kokkos::atomic_add(&pc_(VET_POS_EKIN), 1.0);
            SlotAdd(psl, VET_POS_EKIN_DE, m, k, j, i, pay*vol);
          }
        }
        const Real take = fmin(un, e - fmax(efl, fcn));   // (E's beam kept)
        const bool tk = take > 1.0e-12*emin;   // beyond eint's round-off at e_min
        if (tk) {
          den += take;
          e -= take;
          un -= take;
          Kokkos::atomic_add(&pc_(VET_POS_GAS), 1.0);
          SlotAdd(psl, VET_POS_GAS_DE, m, k, j, i, take*vol);
        }
        // implicit_pos_gas_cons: what E (and floor_from_ekin's kinetic energy) could not
        // cover, from the column (floor_pay = rad_column), below; else handed to the
        // inversion's tfloor raise
        if (un > 1.0e-12*emin && gcol) pgd(m,k,j,i) = un*vol;
        if (un > 1.0e-12*emin && !gcol && !hret) hnd(m,k,j,i) = 1.0;
      }
      uh(m,IEN,k,j,i) += den;
      x.w(m,CLW_JV,k,j,i) = den - kg;   // its change of the gas eint (cln_neint)
    }
    // implicit_pos_floor: an E at or below e_floor is raised to it with the energy of
    // the cell's gas above e_min; what the gas cannot cover is taken from the radiation
    // of the cell's column (implicit_pos_floor_cons, below), else counted as created.  A
    // non-finite E (a diverged iterate) is never raised: the check below rejects it
    if (dinf && !prb && m == 0 && k == ks && j == js && i == is) e = -INFINITY;
    if (e <= efl && Kokkos::isfinite(e)) {
      const Real vol = CellVolume(x, m, k, j, i);
      const bool gas = feedback && !x.vzero;
      Real take = 0.0;
      if (gas) {
        Real ef = 0.0, pr, chi_rho, chi_t, cv;
        if (eos.tfloor > 0.0) {
          eos.ThermoAt(uh(m,IDN,k,j,i), eos.tfloor, ef, pr, chi_rho, chi_t, cv);
        }
        const Real ei = x.w(m,CLW_EI,k,j,i) - (stw ? stq(m,k,j,i) : 0.0);
        const Real en = ei + x.w(m,CLW_JV,k,j,i);
        // (the gas keeps its eint: the raise is the column's)
        const Real emin = fmax(fmax(ef, pgf*fmax(ei, 0.0)), fmax(en, 0.0));
        take = fmin(efl - e, fmax(en - emin, 0.0));
        den -= take;
        uh(m,IEN,k,j,i) -= take;
        x.w(m,CLW_JV,k,j,i) -= take;
        SlotAdd(psl, VET_POS_FLR_DE, m, k, j, i, take*vol);
      }
      pfd(m,k,j,i) += (efl - e - take)*vol;
      e = efl;
      Kokkos::atomic_add(&pc_(VET_POS_FLR), 1.0);
    }
    if (slopes) {
      kk(m,VET_T2_E,k,j,i) = (e + wsl - x.w(m,CLW_EO,k,j,i))/h;
      for (int n = 0; n < 3; ++n) kk(m,VET_T2_M1+n,k,j,i) = dh[n]/h;
      kk(m,VET_T2_EN,k,j,i) = den/h;
    }
    u0_(m,VET_E,k,j,i) = e;
    Real hv[3];   // the cell flux: the cell F rows' (frame of y on the cubed sphere)
    for (int d = 0; d < 3; ++d) hv[d] = x.fcell(m,d,k,j,i);
    ToHydroFrame(x, m, k, j, i, hv);
    for (int d = 0; d < 3; ++d) u0_(m,VET_F1+d,k,j,i) = hv[d];
  }
};

//! \brief WbCell's launch over the cells (the kernels compile in part 1)
template <typename SA, typename SH, bool prb>
void WbCellRun(const WbCell<SA, SH, prb> &f, const int nmb1, const int ke, const int je,
               const int ie);

}  // namespace radvet
#endif  // RAD_VET_SOLVE_RAD_VET_UPDATE_CELL_HPP_
