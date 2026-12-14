#ifndef HYDRO_RSOLVERS_HLLC_HYD_HPP_
#define HYDRO_RSOLVERS_HLLC_HYD_HPP_
//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file hllc_hyd.hpp
//! \brief The HLLC Riemann solver for hydrodynamics, an extension of the HLLE fluxes to
//! include the contact wave.  Only works for ideal gas EOS in hydrodynamics.
//!
//! REFERENCES:
//! - E.F. Toro, "Riemann Solvers and numerical methods for fluid dynamics", 2nd ed.,
//!   Springer-Verlag, Berlin, (1999) chpt. 10.
//!
//! - P. Batten, N. Clarke, C. Lambert, and D. M. Causon, "On the Choice of Wavespeeds
//!   for the HLLC Riemann Solver", SIAM J. Sci. & Stat. Comp. 18, 6, 1553-1570, (1997).

#include <algorithm>  // max(), min()
#include <cmath>      // sqrt()

namespace hydro {
//----------------------------------------------------------------------------------------
//! \fn void HLLC
//! \brief The HLLC Riemann solver for ideal gas hydrodynamics (use HLLE for isothermal)

KOKKOS_INLINE_FUNCTION
void HLLC(TeamMember_t const &member, const EOS_Data &eos,
     const RegionIndcs &indcs,const DualArray1D<RegionSize> &size,const CoordData &coord,
     const int m, const int k, const int j, const int il, const int iu, const int ivx,
     const ScrArray2D<Real> &wl, const ScrArray2D<Real> &wr,
     const ScrArray2D<Real> &dl, const ScrArray2D<Real> &dr, DvceArray5D<Real> flx,
     const bool nanrep, const DvceArray1D<int> nrcnt, const DvceArray1D<Real> nrrec) {
  int ivy = IVX + ((ivx-IVX)+1)%3;
  int ivz = IVX + ((ivx-IVX)+2)%3;

  Real gm1 = eos.gamma - 1.0;
  Real igm1 = 1.0/gm1;
  Real alpha = ((eos.gamma) + 1.0)/(2.0*(eos.gamma));

  par_for_inner(member, il, iu, [&](const int i) {
    //--- Step 1.  Create local references for L/R states (helps compiler vectorize)

    Real &wl_idn = wl(IDN,i);
    Real &wl_ivx = wl(ivx,i);
    Real &wl_ivy = wl(ivy,i);
    Real &wl_ivz = wl(ivz,i);

    Real &wr_idn = wr(IDN,i);
    Real &wr_ivx = wr(ivx,i);
    Real &wr_ivy = wr(ivy,i);
    Real &wr_ivz = wr(ivz,i);

    // For a general EOS the pressure and Gamma_1 were evaluated once per cell in
    // ConsToPrim and reconstructed to this interface. Gamma_1 replaces the constant gamma
    // in the wave-structure algebra below, evaluated separately on each side since it
    // varies with the local state (strongly so inside an ionization zone).
    Real wl_ipr, wr_ipr, g1l, g1r, alpl, alpr;
    if (eos.IsGeneral()) {
      wl_ipr = dl(IDPR,i);
      wr_ipr = dr(IDPR,i);
      g1l = dl(IDG1,i);
      g1r = dr(IDG1,i);
      alpl = (g1l + 1.0)/(2.0*g1l);
      alpr = (g1r + 1.0)/(2.0*g1r);
    } else {
      wl_ipr = eos.IdealGasPressure(wl(IEN,i));
      wr_ipr = eos.IdealGasPressure(wr(IEN,i));
      g1l = eos.gamma;
      g1r = eos.gamma;
      alpl = alpha;
      alpr = alpha;
    }

    //--- Step 2.  Compute middle state estimates with PVRS (Toro 10.5.2)

    // define 6 registers used below
    Real qa,qb,qc,qd,qe,qf;
    qa = eos.SoundSpeedFromP(wl_idn, wl_ipr, g1l);
    qb = eos.SoundSpeedFromP(wr_idn, wr_ipr, g1r);
    Real el, er;
    if (eos.IsGeneral()) {
      // internal energy density is a reconstructed primitive; e(p) would be a root find.
      // It is the ONLY channel with no floor: the reconstructed pressure is floored by
      // the caller, so when a deviation reconstruction against an overflowed background
      // gives inf - inf the NaN survives only here, and it reaches flx(IEN) even on the
      // side whose weight is zero (0*NaN = NaN) while the momentum flux, which never
      // reads w(IEN), stays finite.  Fall back to the floored pressure's energy, one
      // ternary per side, in the spirit of the `cp = cp > 0.0 ? cp : 0.0;` clamp below.
      Real eil = (wl(IEN,i) > 0.0 && isfinite(wl(IEN,i))) ? wl(IEN,i) : wl_ipr/(g1l-1.0);
      Real eir = (wr(IEN,i) > 0.0 && isfinite(wr(IEN,i))) ? wr(IEN,i) : wr_ipr/(g1r-1.0);
      el = eil + 0.5*wl_idn*(SQR(wl_ivx) + SQR(wl_ivy) + SQR(wl_ivz));
      er = eir + 0.5*wr_idn*(SQR(wr_ivx) + SQR(wr_ivy) + SQR(wr_ivz));
    } else {
      el = wl_ipr*igm1 + 0.5*wl_idn*(SQR(wl_ivx) + SQR(wl_ivy) + SQR(wl_ivz));
      er = wr_ipr*igm1 + 0.5*wr_idn*(SQR(wr_ivx) + SQR(wr_ivy) + SQR(wr_ivz));
    }
    qc = 0.25*(wl_idn + wr_idn)*(qa + qb);  // average density * average sound speed
    qd = 0.5 * (wl_ipr + wr_ipr + (wl_ivx - wr_ivx) * qc);  // P_mid

    //--- Step 3.  Compute sound speed in L,R

    qe = (qd <= wl_ipr) ? 1.0 : sqrt(1.0 + alpl * ((qd / wl_ipr) - 1.0));  // ql
    qf = (qd <= wr_ipr) ? 1.0 : sqrt(1.0 + alpr * ((qd / wr_ipr) - 1.0));  // qr

    //--- Step 4.  Compute the max/min wave speeds based on L/R

    qc = wl_ivx - qa*qe;  // al
    qd = wr_ivx + qb*qf;  // ar

    // the outer speeds bound the fan by at least s, a fraction of the face's own speeds
    // (converging supersonic flow; a fixed 1e-20 let the flux jump between L and R with
    // the sign of a round-off contact speed, e.g. at a pressure floor)
    const Real s = fmax(1.0e-8*(fabs(wl_ivx) + fabs(wl_ivy) + fabs(wl_ivz) +
                                fabs(wr_ivx) + fabs(wr_ivy) + fabs(wr_ivz) + qa + qb),
                        1.0e-20);
    qa = fmax(qd, s);    // bp
    qb = fmin(qc, -s);   // bm

    //--- Step 5. Compute the contact wave speed and pressure

    qe = wl_ivx - qc; // vxl
    qf = wr_ivx - qd; // vxr

    qc = wl_ipr + qe*wl_idn*wl_ivx;  // tl
    qd = wr_ipr + qf*wr_idn*wr_ivx;  // tr

    Real ml =   wl_idn*qe;
    Real mr = -(wr_idn*qf);

    // Determine the contact wave speed...
    Real am = (qc - qd)/(ml + mr);
    // ...and the pressure at the contact surface
    Real cp = (ml*qd + mr*qc)/(ml + mr);
    // (a cold gas whose sound speed is below the round-off of its velocity: v - (v -+ c)
    // is 0 on both sides, ml + mr = 0 and the two above 0/0; their limit c -> 0 is the
    // density-weighted mean velocity and pressure)
    if (!(ml + mr > 0.0)) {
      am = (wl_idn*wl_ivx + wr_idn*wr_ivx)/(wl_idn + wr_idn);
      cp = (wl_idn*wr_ipr + wr_idn*wl_ipr)/(wl_idn + wr_idn);
    }
    cp = cp > 0.0 ? cp : 0.0;

    //--- Step 6. Compute L/R fluxes along the line bm (qb), bp (qa)

    qe = wl_idn*(wl_ivx - qb);
    qf = wr_idn*(wr_ivx - qa);

    HydCons1D fl, fr;
    fl.d  = qe;
    fr.d  = qf;

    fl.mx = qe*wl_ivx + wl_ipr;
    fr.mx = qf*wr_ivx + wr_ipr;

    fl.my = qe*wl_ivy;
    fr.my = qf*wr_ivy;

    fl.mz = qe*wl_ivz;
    fr.mz = qf*wr_ivz;

    fl.e  = el*(wl_ivx - qb) + wl_ipr*wl_ivx;
    fr.e  = er*(wr_ivx - qa) + wr_ipr*wr_ivx;

    //--- Step 8. Compute flux weights or scales

    if (am >= 0.0) {
      qc =  am/(am - qb);
      qd = 0.0;
      qe = -qb/(am - qb);
    } else {
      qc =  0.0;
      qd = -am/(qa - am);
      qe =  qa/(qa - am);
    }

    //--- Step 9. Compute the HLLC flux at interface, including weighted contribution
    // of the flux along the contact

    flx(m,IDN,k,j,i) = qc*fl.d  + qd*fr.d;
    flx(m,ivx,k,j,i) = qc*fl.mx + qd*fr.mx + qe*cp;
    flx(m,ivy,k,j,i) = qc*fl.my + qd*fr.my;
    flx(m,ivz,k,j,i) = qc*fl.mz + qd*fr.mz;
    flx(m,IEN,k,j,i) = qc*fl.e  + qd*fr.e  + qe*cp*am;

    // --- <problem>/nan_report: capture the first face whose ENERGY flux is not finite,
    // with every intermediate the solver formed.  The momentum flux is printed beside it
    // so the factor that differs (am, and the reconstructed IEN through el/er) is
    // visible.  Nothing here runs when the switch is off.
    if (nanrep) {
      if (!isfinite(flx(m,IEN,k,j,i))) {
        if (Kokkos::atomic_fetch_add(&nrcnt(0), 1) == 0) {
          nrrec(0)  = static_cast<Real>(m);
          nrrec(1)  = static_cast<Real>(k);
          nrrec(2)  = static_cast<Real>(j);
          nrrec(3)  = static_cast<Real>(i);
          nrrec(4)  = wl_idn;
          nrrec(5)  = wl_ivx;
          nrrec(6)  = wl_ivy;
          nrrec(7)  = wl_ivz;
          nrrec(8)  = wl(IEN,i);
          nrrec(9)  = wl_ipr;
          nrrec(10) = g1l;
          nrrec(11) = wr_idn;
          nrrec(12) = wr_ivx;
          nrrec(13) = wr_ivy;
          nrrec(14) = wr_ivz;
          nrrec(15) = wr(IEN,i);
          nrrec(16) = wr_ipr;
          nrrec(17) = g1r;
          nrrec(18) = eos.SoundSpeedFromP(wl_idn, wl_ipr, g1l);
          nrrec(19) = eos.SoundSpeedFromP(wr_idn, wr_ipr, g1r);
          nrrec(20) = qb;          // bm  = S_L
          nrrec(21) = qa;          // bp  = S_R
          nrrec(22) = am;          // S_M, the contact speed
          nrrec(23) = cp;          // p*, the contact pressure
          nrrec(24) = ml;
          nrrec(25) = mr;
          nrrec(26) = el;
          nrrec(27) = er;
          nrrec(28) = fl.e;
          nrrec(29) = fr.e;
          nrrec(30) = qc;          // weight on the L flux
          nrrec(31) = qd;          // weight on the R flux
          nrrec(32) = qe;          // weight on the contact term
          nrrec(33) = flx(m,ivx,k,j,i);
          nrrec(34) = flx(m,IDN,k,j,i);
          nrrec(35) = flx(m,IEN,k,j,i);
        }
      }
    }
  });
  return;
}
} // namespace hydro
#endif // HYDRO_RSOLVERS_HLLC_HYD_HPP_
