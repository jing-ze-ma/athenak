//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_update.cpp
//! \brief the write-back of a stage: E, cell and face fluxes, gas, stage slopes, L_z.
//!
//!  called from: rad_vet_tasks.cpp
//!  calls into: rad_vet.cpp, rad_vet_bvals.cpp, rad_vet_fct.cpp, rad_vet_flux.cpp,
//!    rad_vet_seam.cpp, rad_vet_init.cpp, rad_vet_ledger.cpp

#include <cmath>
#include <cstdio>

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
#include "rad_vet/rad_vet_phase.hpp"
#include "utils/imex_sdirk2.hpp"
#include "utils/p_ledger.hpp"
#include "utils/repro_sum.hpp"
#include "utils/scratch_view.hpp"

namespace radvet {

//! \brief the radial component of a vector v in the components of
//! FaceFrameGasMomentum (spherical polar: v[0]; the cubed sphere: r_hat . v)

KOKKOS_INLINE_FUNCTION
static Real RadialPart(const SolveArgs &x, const int m, const int k, const int j,
                       const int i, const Real v[3]) {
  if (!x.cub) return v[0];
  return x.g(m,CLG_R,k,j,i)*v[0] + x.g(m,CLG_R+1,k,j,i)*v[1] + x.g(m,CLG_R+2,k,j,i)*v[2];
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::UpdateState
//! \brief the new state (WriteBack)

void RadiationVet::UpdateState(const SolvePass &p) {
  const radvet::PhaseMark ph_mark("ph:mom_writeback");
  // a failed solve or a probe does not change the energy flux's memory
  cln_dok = (p.nit >= 0);
  WriteBack();
}

//----------------------------------------------------------------------------------------
//! \fn void WbCrossFaces
//! \brief WriteBack's central cross flux of the faces normal to n into v: the inner faces
//! (args pi, inr) and the blocks' two end planes (args pe), as RhsFacesDir, RhsFacesEnd

struct WbFaceGrid {int nmb1, ks, ke, js, je, is, ie;};

template <int n, typename SI, typename SE>
static void WbCrossFaces(const SI *pi, const SE *pe, const DvceArray5D<Real> &v,
                         const WbFaceGrid &g) {
  static_assert(SI::inr, "inner faces' args");
  auto v_ = v;
  SolveFor("cln_wbxc", g.nmb1, g.ks+(n == 2), g.ke, g.js+(n == 1), g.je, g.is+(n == 0),
           g.ie, KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    FacePre pre;
    FacePreFill(*pi, n, m, k, j, i, pre);
    v_(m,n,k,j,i) = FaceFluxBody<n>(*pi, CLW_X, n, m, k, j, i, true, &pre);
  });
  const int lo = (n == 0) ? g.is : ((n == 1) ? g.js : g.ks);
  const int hi = (n == 0) ? g.ie + 1 : ((n == 1) ? g.je + 1 : g.ke + 1);
  SolveFor("cln_wbxce", g.nmb1, (n == 2) ? 0 : g.ks, (n == 2) ? 1 : g.ke,
           (n == 1) ? 0 : g.js, (n == 1) ? 1 : g.je, (n == 0) ? 0 : g.is,
           (n == 0) ? 1 : g.ie,
  KOKKOS_LAMBDA(const int m, const int k0, const int j0, const int i0) {
    const int f = ((n == 0) ? i0 : ((n == 1) ? j0 : k0)) ? hi : lo;
    const int k = (n == 2) ? f : k0, j = (n == 1) ? f : j0, i = (n == 0) ? f : i0;
    v_(m,n,k,j,i) = FaceFluxBody<n>(*pe, CLW_X, n, m, k, j, i, true);
  });
}

//----------------------------------------------------------------------------------------
//! \struct WbCell
//! \brief WriteBack's cell (k,j,i): the new E, cell flux and gas, and what the floors pay.
//! prb, WbFct's probe: no side effects, the cell's E without its face transport, e + qf,
//! into wfp 3.  SA, SH: the args and those of the momentum state F^H, SolveArgs or
//! CaseArgs' one case (on the general args each thread's stack held 1.8 KB)

template <typename SA, typename SH, bool prb>
struct WbCell {
  const SA *px;
  const SH *pxh;
  DvceArray5D<Real> uh, fr, lf, u0_, inc_, kk, wfp, mlb, ekd, tjo;
  DvceArray4D<Real> aref, fmd, wc, es, pdq, pfd, pgd, hnd, lzw, lzq;
  DvceArray2D<Real> tjx;
  DvceArray2D<int> mfi;
  DvceArray3D<Real> ecos;
  DvceArray1D<Real> pc_;
  DualArray1D<int>::t_dev epnl;
  DualArray1D<RegionSize> embs;
  SlotView psl;
  EOS_Data eos;
  Real h, fra, arad_, tgf, pgf, efl, tejt;
  int fref, tjm, is, js, ks, en1, en2, en3;
  bool lvs, lph, lvl, feedback, lzb, lzr, stg_, wsp, wpa, wpn, fm, ml, eso, pdv, ekp,
      esph, ecub, gcol, hret, dinf, tej, slopes;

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
            (eso ? h*(mg1 ? mlb(m,4,k,j,i) : es(m,k,j,i)) : 0.0) +
            BookSource(x, m, k, j, i)*e;   // (the books' source: E's, not the gas's)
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
        // the cell's radial column (pfd, as implicit_pos_floor_cons), not from the gas:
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
        den -= (cpy ? rd : rdl) + wp - (pdv ? pdq(m,k,j,i) : 0.0);   // (cpy: column)
        wsl = wp;
        if (wpn) wc(m,k,j,i) = 0.5*(wc(m,k,j,i) - wp);
        // a gas eint below e_min = max(e(rho, tfloor), 1e-3 x its old eint) is raised to
        // it with energy from the cell's E above e_floor (gas + E kept; counted)
        Real ef = 0.0, pr, chi_rho, chi_t, cv;
        if (eos.tfloor > 0.0) {
          eos.ThermoAt(uh(m,IDN,k,j,i), eos.tfloor, ef, pr, chi_rho, chi_t, cv);
        }
        // from the gas's true eint, the stage start's deficit below 0 included
        const Real ei = x.w(m,CLW_EI,k,j,i) - (pdv ? pdq(m,k,j,i) : 0.0);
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
        const Real ei = x.w(m,CLW_EI,k,j,i) - (pdv ? pdq(m,k,j,i) : 0.0);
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
    if (tej && (tjm == 0 || tjm == 2) && !prb) {
      const Real jr = x.cs(m,CLN_JR,k,j,i);
      if (jr > 0.0 && Kokkos::isfinite(jr) && Kokkos::isfinite(e)) {
        const Real dxm = x.geo ? tjx(m,i+1) - tjx(m,i) : 1.0/InvDx(x, 0, m);
        const Real q = exp(-tjo(m,VET_OP_T,k,j,i)*dxm/tejt);
        Real de = fmax(e + q*(jr - e), efl) - e;
        if (tjm == 2) {   // (gas: the cell's gas pays or takes dE, total energy kept)
          if (!(feedback && !x.vzero)) {
            de = 0.0;     // (no gas to trade with)
          } else {
            const Real ei = x.w(m,CLW_EI,k,j,i) - (pdv ? pdq(m,k,j,i) : 0.0);
            const Real en = ei + x.w(m,CLW_JV,k,j,i);
            if (de > 0.0) de = fmin(de, fmax(en - pgf*fmax(ei, 0.0), 0.0));
            den -= de;
            uh(m,IEN,k,j,i) -= de;
            x.w(m,CLW_JV,k,j,i) -= de;
          }
        }
        e += de;
        const Real vol = CellVolume(x, m, k, j, i);
        SlotAdd(psl, VET_POS_TEJ, m, k, j, i, de*vol);
        SlotAdd(psl, VET_POS_TEJA, m, k, j, i, fabs(de)*vol);
      }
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
    const WbFaceGrid g{nmb1, ks, ke, js, je, is, ie};
    WithCase(x, [&](auto c) {   // (V = 2: x without the donor split, as xc)
      const auto *pi = c.template As<2, true>(pxc);
      const auto *pe = c.template As<2>(pxc);
      WbCrossFaces<0>(pi, pe, xcv, g);
      if (x.nf > 1) WbCrossFaces<1>(pi, pe, xcv, g);
      if (x.nf > 2) WbCrossFaces<2>(pi, pe, xcv, g);
    });
  }
  // clean_wb_fct: each face's Phi for WbFct, components 0..2 of cln_wbfp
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
      la(m,s,k,j) = !IsBoundaryFace(x, 0, m, k, j, i) ? 0.0 :
                    la(m,stg ? 2+s : s,k,j) + h*ar(m,k,j,i)*(phr ? x.fc[0](m,CLF_PT,k,j,i) :
                                                   FaceFlux(x, CLW_X, 0, m, k, j, i, true));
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
  // thin_ej: E toward the rays' J in thin cells (after the floors; E only, booked)
  const bool tej = cln_tej;
  const int tjm = cln_tejm;   // (thin_ej_mode: 0 reset, 1 faces, 2 gas)
  const Real tejt = cln_tejt;
  auto tjo = opac;
  auto tjx = pmy_pack->pcoord->xx1f;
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
  // implicit pdv: the gas also takes the pressure work of its row, -h div P (CLW_EI
  // holds the old eint + it)
  const bool pdv = cln_pdv && feedback && !x.vzero;
  auto pdq = cln_pdq;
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
    f.tjo = tjo;
    f.aref = aref;
    f.fmd = fmd;
    f.wc = wc;
    f.es = es;
    f.pdq = pdq;
    f.pfd = pfd;
    f.pgd = pgd;
    f.hnd = hnd;
    f.lzw = lzw;
    f.lzq = lzq;
    f.tjx = tjx;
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
    f.tejt = tejt;
    f.fref = fref;
    f.tjm = tjm;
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
    f.lzb = lzb;
    f.lzr = lzr;
    f.stg_ = stg_;
    f.wsp = wsp;
    f.wpa = wpa;
    f.wpn = wpn;
    f.fm = fm;
    f.ml = ml;
    f.eso = eso;
    f.pdv = pdv;
    f.ekp = ekp;
    f.esph = esph;
    f.ecub = ecub;
    f.gcol = gcol;
    f.hret = hret;
    f.dinf = dinf;
    f.tej = tej;
    f.slopes = slopes;
    SolveFor(decltype(pr)::value ? "cln_wbprb" : "cln_wbcell", nmb1, ks, ke, js, je, is,
             ie, f);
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
  // thin_ej_mode 1 (faces): a thin cell's E above the rays' J, q (E - J) V, leaves through
  // its out-going interior faces (stream share A g of each) into the neighbours, gathered
  // by the receivers (layout-invariant; sum zero but for block faces' round-off); physical
  // faces carry none.  Mode 3 also draws a deficit, q (J - E) V, through the in-going
  // interior faces from the donors (shared by A g of each), each donor giving at most
  // half its E V (its requests scaled down together); gathered by the receivers.  An open
  // physical face (mode 4) carries its share of an excess out of the mesh (booked)
  if (tej && (tjm == 1 || tjm == 3 || tjm == 4)) {   // (4: 3 + open faces)
    constexpr int TS = 5;   // (ex, wout, d, win, donor factor f)
    if (cln_fbs.extent_int(0) != nmb1 + 1 || cln_fbs.extent_int(4) != cln_s.extent_int(4) ||
        cln_fbs.extent_int(1) < TS) {
      RV_REALLOC(cln_fbs, nmb1 + 1, TS, cln_s.extent_int(2), cln_s.extent_int(3),
                 cln_s.extent_int(4));
    }
    Kokkos::deep_copy(DevExeSpace(), cln_fbs, 0.0);
    auto ex = cln_fbs;
    const bool dft = (tjm == 3 || tjm == 4), opn = (tjm == 4);
    const Real dcap = 0.5;
    // (face n, side sd of cell (k,j,i): its area and the stream share out of the cell, in)
#define TJ_AREA(n, kf, jf, iff) \
    (x.geo ? x.area[n](m,kf,jf,iff) : CellVolume(x, m, k, j, i)*InvDx(x, n, m))
#define TJ_GOUT(n, sd, kf, jf, iff) \
    fmax((sd) ? x.fc[n](m,CLF_HP,kf,jf,iff) : -x.fc[n](m,CLF_HM,kf,jf,iff), 0.0)
#define TJ_GIN(n, sd, kf, jf, iff) \
    fmax((sd) ? -x.fc[n](m,CLF_HM,kf,jf,iff) : x.fc[n](m,CLF_HP,kf,jf,iff), 0.0)
    SolveFor("cln_tej_x", nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const Real jr = x.cs(m,CLN_JR,k,j,i), e = u0_(m,VET_E,k,j,i);
      if (!(jr > 0.0 && Kokkos::isfinite(jr) && Kokkos::isfinite(e))) return;
      if (!(e > jr) && !dft) return;
      Real wo = 0.0, wi = 0.0;
      for (int n = 0; n < x.nf; ++n) {
        const int dk = (n == 2), dj = (n == 1), di = (n == 0);
        for (int sd = 0; sd < 2; ++sd) {
          const int kf = k + sd*dk, jf = j + sd*dj, iff = i + sd*di;
          if (IsBoundaryFace(x, n, m, kf, jf, iff)) {
            // (an open physical face takes its out-going share out of the mesh: the
            // cell's half range there, as FaceWeights' open end; booked as a loss)
            if (opn && IsOpenFace(x, m, 2*n + sd)) {
              const Real gb = sd ? x.cs(m,CLN_HP+n,k,j,i) : -x.cs(m,CLN_HM+n,k,j,i);
              wo += TJ_AREA(n, kf, jf, iff)*fmax(gb, 0.0);
            }
            continue;
          }
          const Real a = TJ_AREA(n, kf, jf, iff);
          wo += a*TJ_GOUT(n, sd, kf, jf, iff);
          wi += a*TJ_GIN(n, sd, kf, jf, iff);
        }
      }
      const Real dxm = x.geo ? tjx(m,i+1) - tjx(m,i) : 1.0/InvDx(x, 0, m);
      const Real q = exp(-tjo(m,VET_OP_T,k,j,i)*dxm/tejt);
      const Real vol = CellVolume(x, m, k, j, i);
      if (e > jr && wo > 0.0) {
        ex(m,0,k,j,i) = q*(e - jr)*vol;
        ex(m,1,k,j,i) = wo;
      }
      if (dft && e < jr && wi > 0.0) {
        ex(m,2,k,j,i) = q*(jr - e)*vol;
        ex(m,3,k,j,i) = wi;
      }
    });
    GhostFill(cln_fbs, 0, 4);
    // a donor's requests, R = sum over its out-going faces of the receivers' d A g / win;
    // its factor f = min(1, dcap E V / R)
    auto req = KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      Real r = 0.0;
      for (int n = 0; n < x.nf; ++n) {
        const int dk = (n == 2), dj = (n == 1), di = (n == 0);
        for (int sd = 0; sd < 2; ++sd) {
          const int kf = k + sd*dk, jf = j + sd*dj, iff = i + sd*di;
          if (IsBoundaryFace(x, n, m, kf, jf, iff)) continue;
          const int kn = k + (2*sd - 1)*dk, jn = j + (2*sd - 1)*dj, in = i + (2*sd - 1)*di;
          const Real wn = ex(m,3,kn,jn,in);
          if (!(wn > 0.0)) continue;
          r += ex(m,2,kn,jn,in)*TJ_AREA(n, kf, jf, iff)*TJ_GOUT(n, sd, kf, jf, iff)/wn;
        }
      }
      return r;
    };
    if (dft) {
      SolveFor("cln_tej_f", nmb1, ks, ke, js, je, is, ie,
      KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
        const Real r = req(m, k, j, i);
        const Real ev = fmax(u0_(m,VET_E,k,j,i), 0.0)*CellVolume(x, m, k, j, i);
        ex(m,4,k,j,i) = (r > 0.0) ? fmin(1.0, dcap*ev/r) : 0.0;
      });
      GhostFill(cln_fbs, 4, 1);
    }
    SolveFor("cln_tej_g", nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      Real dv = -ex(m,0,k,j,i);
      const Real wi = ex(m,3,k,j,i);
      for (int n = 0; n < x.nf; ++n) {
        const int dk = (n == 2), dj = (n == 1), di = (n == 0);
        for (int sd = 0; sd < 2; ++sd) {
          const int kf = k + sd*dk, jf = j + sd*dj, iff = i + sd*di;
          if (IsBoundaryFace(x, n, m, kf, jf, iff)) continue;
          // (the neighbour across: its excess through this face, its in-going share for us)
          const int kn = k + (2*sd - 1)*dk, jn = j + (2*sd - 1)*dj, in = i + (2*sd - 1)*di;
          const Real a = TJ_AREA(n, kf, jf, iff), gi = TJ_GIN(n, sd, kf, jf, iff);
          const Real wn = ex(m,1,kn,jn,in);
          if (wn > 0.0) dv += ex(m,0,kn,jn,in)*a*gi/wn;
          if (dft && wi > 0.0) dv += ex(m,2,k,j,i)*a*gi/wi*ex(m,4,kn,jn,in);
        }
      }
      if (dft) dv -= req(m, k, j, i)*ex(m,4,k,j,i);   // (as a donor)
      if (dv == 0.0) return;
      const Real vol = CellVolume(x, m, k, j, i);
      u0_(m,VET_E,k,j,i) += dv/vol;
      if (slopes) kk(m,VET_T2_E,k,j,i) += dv/(vol*h);
      SlotAdd(psl, VET_POS_TEJ, m, k, j, i, dv);
      SlotAdd(psl, VET_POS_TEJA, m, k, j, i, fabs(dv));
    });
#undef TJ_AREA
#undef TJ_GOUT
#undef TJ_GIN
  }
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
    Real mv = 0.0, un = 0.0, gm = 0.0;
    for (int i = is; i <= ie; ++i) un += fmax(column(i, pfd(m,k,j,i), false, mv), 0.0);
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
    const Real ei = x.w(m,CLW_EI,k,j,i) - (pdv ? pdq(m,k,j,i) : 0.0);
    if ((low && !hd && !(x.w(m,CLW_JV,k,j,i) >= 0.0) && ei > ef + tz) ||
        (low && !hd && ei < 0.0) ||
        u0_(m,VET_E,k,j,i) < 0.0 || !fin) n += 1.0;
  }, Kokkos::Sum<Real>(nb));
  SumOverRanks(&nb, 1);
  cln_neint = static_cast<int>(nb);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LayerMatch
//! \brief layered mesh: slot n of the x1 faces at a coarse layer interface := the mean
//! of the fine sub-faces' (spherical polar: area-weighted; mesh_layers.cpp); no-op
//! otherwise

void RadiationVet::LayerMatch(const FaceVars &f, const int n) {
  Mesh *pm = pmy_pack->pmesh;
  if (!pm->layered) return;
  if (n < CLF_NS) {
    pm->play->FixFlux(f.s, n, 1);
  } else {
    pm->play->FixFlux(f.o, n - CLF_NS, 1);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LayerBook
//! \brief dbg_lay_book: own(m,0,k,j,i) at i = is, ie + 1 the rays' energy flux through
//! the MeshBlock's end faces from its own side's sums; prints the largest difference
//! between a coarse interface face's and the area mean of its fine sub-faces', over the
//! largest flux.  A coarse face without an own sum (NaN: below the ray cut) is left out;
//! nothing printed if none has one

void RadiationVet::LayerBook(const DvceArray5D<Real> &own) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, ie = id.ie, js = id.js, ks = id.ks, n2 = id.nx2, n3 = id.nx3;
  const int nmb = pmy_pack->nmb_thispack;
  auto ro = pmy_pack->pmesh->play->Roles();
  DvceArray5D<Real> mean("lay_book", own.extent(0), 1, own.extent(2), own.extent(3),
                         own.extent(4));
  Kokkos::deep_copy(mean, own);
  pmy_pack->pmesh->play->FixFlux(mean, 0, 1);
  Real d = 0.0, f = 0.0, n = 0.0;
  Kokkos::parallel_reduce("lay_book_max", Kokkos::RangePolicy<DevExeSpace>(0,
                          2*nmb*n3*n2),
  KOKKOS_LAMBDA(const int t, Real &a, Real &b, Real &c) {
    const int s = t/(n3*n2), j = js + t % n2, k = ks + (t/n2) % n3, m = s/2;
    if (ro(s,0) != 2) {return;}
    const int i = (s % 2) ? ie + 1 : is;
    const Real u = own(m,0,k,j,i), v = mean(m,0,k,j,i);
    if (Kokkos::isnan(u)) {return;}
    a = fmax(a, Kokkos::isfinite(u - v) ? fabs(u - v) : INFINITY);
    b = fmax(b, fabs(v));
    c += 1.0;
  }, Kokkos::Max<Real>(d), Kokkos::Max<Real>(f), Kokkos::Sum<Real>(n));
  d = GlobalReduce(d, true);
  f = GlobalReduce(f, true);
  n = GlobalReduce(n, false);
  if (global_variable::my_rank == 0 && n > 0.0) {
    std::printf("LAYBOOK cycle %d coarse face's own sum vs fine mean, %.0f faces: max "
                "change %.6e max |FX| %.6e rel %.6e\n", pmy_pack->pmesh->ncycle, n, d, f,
                (f > 0.0) ? d/f : 0.0);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LayerRowBook
//! \brief dbg_lay_book: the solution's energy flux through the layer interfaces summed on
//! the coarse sides against the fine sides, each with its own face areas

void RadiationVet::LayerRowBook(const FaceVars &fc) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, ie = id.ie, js = id.js, ks = id.ks, n2 = id.nx2, n3 = id.nx3;
  const int nmb = pmy_pack->nmb_thispack;
  auto ro = pmy_pack->pmesh->play->Roles();
  auto a1 = pmy_pack->pcoord->area.x1f;
  auto s_ = fc.s;
  Real v[3] = {0.0, 0.0, 0.0};
  Kokkos::parallel_reduce("lay_rowbook", Kokkos::RangePolicy<DevExeSpace>(0, 2*nmb*n3*n2),
  KOKKOS_LAMBDA(const int t, Real &a, Real &b, Real &c) {
    const int s = t/(n3*n2), j = js + t % n2, k = ks + (t/n2) % n3, m = s/2;
    const int i = (s % 2) ? ie + 1 : is, r = ro(s,0);
    if (r == 0) {return;}
    const Real q = a1(m,k,j,i)*s_(m,CLF_N,k,j,i);
    if (r == 2) {a += q;} else {b += q;}
    c += fabs(q);
  }, Kokkos::Sum<Real>(v[0]), Kokkos::Sum<Real>(v[1]), Kokkos::Sum<Real>(v[2]));
  for (Real &q : v) {q = GlobalReduce(q, false);}
  if (global_variable::my_rank == 0 && v[2] > 0.0) {
    std::printf("LAYROW cycle %d the rows' energy flux, coarse sides %.12e fine sides "
                "%.12e rel %.3e\n", pmy_pack->pmesh->ncycle, v[0], v[1],
                fabs(v[0] - v[1])/(0.5*v[2]));
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LayerShare
//! \brief layered mesh, after the F solve: a coarse interface face's momentum term
//! (CLF_PT) such that the coarse cell takes what its fine sub-faces leave: each
//! sub-face's T (V_f + V_g)/2 less the fine cell's share (FaceShare; V_g its ghost, the
//! coarse cell's part over it), summed by LayerBV::FixFlux as sum R/V_g (its weights are
//! the ghosts' volume fractions), so the radial momentum telescopes as p_ledger books it

void RadiationVet::LayerShare(const SolveArgs &x) {
  Mesh *pm = pmy_pack->pmesh;
  auto &id = pm->mb_indcs;
  const int is = id.is, ie = id.ie, js = id.js, je = id.je, ks = id.ks, ke = id.ke;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  auto ro = pm->play->Roles();
  auto &f = cln_fc1.s;
  auto r = ScratchView<DvceArray5D<Real>>("cln_lsh", nmb1 + 1, 1, f.extent_int(2),
                                          f.extent_int(3), f.extent_int(4));
  // every face's T = (F - G)/c^2 + h (div(D E) - N1) of the solution over its Phi, which
  // the write-back is done with (FaceMomentumChange's x.fa)
  for (int d = 0; d < x.nf; ++d) {
    const int dk = (d == 2), dj = (d == 1), di = (d == 0);
    auto ft = x.fc[d];
    par_for("cln_lsht", DevExeSpace(), 0, nmb1, ks, ke+dk, js, je+dj, is, ie+di,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      if (IsBoundaryFace(x, d, m, k, j, i)) return;
      ft(m,CLF_PT,k,j,i) = (ft(m,CLF_N,k,j,i) - ft(m,CLF_G,k,j,i))/(x.c*x.c) +
                           x.h*FaceStressCall(x, CLW_X, d, m, k, j, i, true) -
                           x.h*ft(m,CLF_N+1,k,j,i);
    });
  }
  auto fc = x.fc[0];
  for (int c = 1; c <= 2; ++c) {   // (1: the finer sides' remainders, 2: the coarser)
    par_for("cln_lsh", DevExeSpace(), 0, nmb1, 0, 1, ks, ke, js, je,
    KOKKOS_LAMBDA(const int m, const int s, const int k, const int j) {
      if (ro(2*m + s,0) != c) return;
      const int i = s ? ie + 1 : is, ic = s ? ie : is, ig = s ? ie + 1 : is - 1;
      const Real w = FaceShare(x, 0, m, k, j, ic, s), t = fc(m,CLF_PT,k,j,i);
      const Real v = CellVolume(x, m, k, j, ic), vg = CellVolume(x, m, k, j, ig);
      if (c == 1) {
        r(m,0,k,j,i) = t*(0.5*(v + vg) - w*v)/vg;
      } else {
        fc(m,CLF_PT,k,j,i) = (w > 0.0) ? r(m,0,k,j,i)/w : 0.0;
      }
    });
    if (c == 1) pm->play->FixFlux(r, 0, 1);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::VerdictState
//! \brief what the new state means: gas eint below its floor (a failed stage, dt_retry or
//! a warning); K1 and the reference force of an accepted solve

void RadiationVet::VerdictState(const SolvePass &p) {
  // a write-back that leaves gas eint < 0 is rejected like a failed solve (stage redone
  // by backward Euler, a backward-Euler step by dt_retry)
  if (cln_feedback && cln_neint > 0 && !p.t2stage && dtr_on) {
    if (!dtr_fail) {
      dtr_why = 4;   // reason eint<=0
      dtr_resid = cln_neint;
    }
    dtr_fail = true;
  }
  if (cln_feedback && cln_neint > 0 && !p.t2stage && !dtr_on &&
      global_variable::my_rank == 0) {
    std::printf("CLEAN WARNING cycle %d t2s %d: backward-Euler step accepted with %d "
                "cells of gas eint below 0 / its floor, E < 0 or not finite (no "
                "dt_retry)\n", pmy_pack->pmesh->ncycle, t2_solve, cln_neint);
  }
  if (cln_wbrej > 0 && !p.t2stage) RejectStep();   // (a stage: t2_fail)
  if (t2_solve == VET_T2S_STAGE1 || t2_solve == VET_T2S_STAGE2) {
    // (an E < 0 that the write-back's floor raised does not fail the stage: counted)
    t2_fail = (p.nit < 0) || (cln_feedback && cln_neint > 0) || cln_wbrej > 0;
    if (cln_lzbook && cln_feedback && t2_solve == VET_T2S_STAGE2 && !t2_fail) {
      LzBook(0.0, false);   // the accepted stage 2's L_z, pending until here
    }
  }
  // K1 = f(U^n) for the next predictor and time error: from an accepted backward-Euler
  // or stage-2 solve; a failed one leaves none (BE redo and auto-BE steps keep the last)
  if (t2_solve == VET_T2S_BESTORE || t2_solve == VET_T2S_STAGE2) {
    cln_k1ok = (p.nit >= 0) && !dtr_fail && !(t2_solve == VET_T2S_STAGE2 && t2_fail);
  }
  // force_reference = clean: the reference is the force of the converged, accepted first
  // coupled solve (each iterate recaptures it; a failed one is redone)
  if (force_ref == VET_FREF_CLEAN && cln_feedback && !cln_vzero && p.nit >= 0 &&
      p.nneg == 0 && !(p.t2stage && t2_fail) && !dtr_fail) {
    cln_fref_set = true;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RejectStep
//! \brief a rejected state (cln_wbrej) fails the cycle: dt_retry takes it again

void RadiationVet::RejectStep() {
  if (!dtr_on) {
    RadVetFatal("a rejected step (CLEAN WARNING ... rejected) needs <time>/dt_retry; "
                "mesh refinement has none: restart with a smaller dt there");
  }
  if (!dtr_fail) {
    dtr_why = cln_wbrej;
    dtr_resid = cln_wbres;
  }
  dtr_fail = true;
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::DbgReject
//! \brief dbg_reject (test): true once, in its cycle, at the check `at` of its solve

bool RadiationVet::DbgReject(const int at) {
  const bool r = cln_dbgrej == pmy_pack->pmesh->ncycle && at + t2_solve == 2;
  if (r) cln_dbgrej = -1;
  return r;
}

}  // namespace radvet
