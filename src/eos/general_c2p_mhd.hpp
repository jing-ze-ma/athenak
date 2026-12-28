#ifndef EOS_GENERAL_C2P_MHD_HPP_
#define EOS_GENERAL_C2P_MHD_HPP_
//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file general_c2p_mhd.hpp
//! \brief Inline conserved->primitive conversion for non-relativistic MHD with a general
//! EOS (see general_c2p_hyd.hpp); the magnetic energy is also subtracted from E.

#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "mesh/meshblock_pack.hpp"
#include "coordinates/coordinates.hpp"
#include "coordinates/cell_locations.hpp"
#include "eos/eos.hpp"

//----------------------------------------------------------------------------------------
//! \fn void GeneralMHDFloorsPost()
//! \brief energy floors of the general-EOS MHD inversion on e = E - KE - ME with final
//! kinetic and magnetic energies: the temperature solve, the pressure, temperature and
//! entropy (sflr) floors and the p, Gamma_1 re-evaluation.  Used by SingleC2P_GeneralMHD
//! (own = !defer_cons_floors, sflr = true) and on the cubed sphere by
//! GnomonicRaiseVelMHDFloors (own = true, sflr = false).  With own, etot is rebuilt as
//! e + e_k + e_m at each floor; stale: e moved and p, Gamma_1 were re-evaluated.

KOKKOS_INLINE_FUNCTION
void GeneralMHDFloorsPost(const EOS_Data &eos, const Real d, const Real di,
                          const Real tguess, const bool own, const bool sflr,
                          const Real e_k, const Real e_m, Real &eint, Real &etot,
                          Real &temp, Real &pgas, Real &g1, bool &efloor_used,
                          bool &tfloor_used, bool &tclamp_used, bool &stale) {
  bool e_positive = (eint > 0.0);
  temp = -1.0;

  stale = !e_positive;
  if (e_positive) {
    eos.TemperaturePressureGamma1(d, eint, tguess, temp, pgas, g1, tclamp_used);
  }

  if (!e_positive || pgas < eos.pfloor) {
    eint = eos.EnergyFromPressure(d, eos.pfloor, temp);
    if (own) etot = eint + e_k + e_m;
    efloor_used = true;
    stale = true;
  }

  if (temp < eos.tfloor) {
    eint = eos.EnergyFromTemperature(d, eos.tfloor);
    if (own) etot = eint + e_k + e_m;
    temp = eos.tfloor;
    tfloor_used = true;
    stale = true;
  }

  if (sflr && eos.ApplyEntropyFloor(d, di, eint)) {
    temp = eos.Temperature(d, eint, temp);
    efloor_used = true;
    stale = true;
  }

  if (stale) {
    eos.PressureAndGamma1(d, eint, temp, pgas, g1);
  }
}

//----------------------------------------------------------------------------------------
//! \struct CellField
//! \brief the cell-centered field of the inversions of GeneralMHD: the face averages on
//! every mesh (the given bcc in FOFC's floor test), and the Alfven-speed density floor

struct CellField {
  static constexpr bool on = true;
  DvceFaceFld4D<Real> b;
  DvceArray5D<Real> bcc;
  bool test, sp, cs;
  DualArray2D<BoundaryFlag> bcs;
  DvceArray3D<Real> cc;
  DvceArray2D<Real> x1v, x1f, x2v, x2f, x3v, x3f;
  int is, ie;

  CellField(MeshBlockPack *pp, const DvceFaceFld4D<Real> &bf, const DvceArray5D<Real> &bc,
            const bool testfloors)
      : b(bf), bcc(bc), test(testfloors), sp(pp->pmesh->use_spherical_polar),
        cs(pp->pmesh->use_cubed_sphere), bcs(pp->pmb->mb_bcs), cc(pp->pcoord->cos_cell),
        x1v(pp->pcoord->x1v), x1f(pp->pcoord->xx1f), x2v(pp->pcoord->x2v),
        x2f(pp->pcoord->xx2f), x3v(pp->pcoord->x3v), x3f(pp->pcoord->xx3f),
        is(pp->pmesh->mb_indcs.is), ie(pp->pmesh->mb_indcs.ie) {}

  KOKKOS_INLINE_FUNCTION
  void Get(const int m, const int k, const int j, const int i, Real &bx, Real &by,
           Real &bz) const {
    if (test) {
      bx = bcc(m,IBX,k,j,i);
      by = bcc(m,IBY,k,j,i);
      bz = bcc(m,IBZ,k,j,i);
      return;
    }
    const bool rin = bcs.d_view(m,BoundaryFace::inner_x1) == BoundaryFlag::reflect;
    const bool rout = bcs.d_view(m,BoundaryFace::outer_x1) == BoundaryFlag::reflect;
    if (sp) {
      SphCellCenteredB(b, x1f, x1v, x2f, x2v, x3f, x3v, m, k, j, i, is, ie, rin, rout,
                       bx, by, bz);
    } else {
      // cubed sphere: the stretched radial centre is not the face midpoint
      // (CellCenteredRadialFld), as in GnomonicEquiangleRaiseVelMHD
      bx = cs ? CellCenteredRadialFldWall(b.x1f, x1f, x1v, m, k, j, i, is, ie, rin, rout)
              : 0.5*(b.x1f(m,k,j,i) + b.x1f(m,k,j,i+1));
      by = 0.5*(b.x2f(m,k,j,i) + b.x2f(m,k,j+1,i));
      bz = 0.5*(b.x3f(m,k,j,i) + b.x3f(m,k+1,j,i));
    }
  }

  //! <mhd>/valfven_max_cgs: Alfven-speed density floor (EOS_Data::va2max_inv), applied
  //! like dfloor; true where it raised u.d.  noin: <mhd>/valfven_noinfall_fac took the
  //! inward momentum
  template <class U>
  KOKKOS_INLINE_FUNCTION
  bool AlfvenFloor(U &u, const EOS_Data &eos, const int m, const int k, const int j,
                   const Real bx, const Real by, const Real bz, bool &noin) const {
    if (!(eos.va2max_inv > 0.0)) return false;
    // (cubed sphere: by, bz are the face-normal B.nhat_xi, B.nhat_eta, so |B|^2 takes
    // the metric, (b2^2 + 2 c b2 b3 + b3^2)/s^2; FOFC's bcc is orthonormal)
    const Real c = cs ? cc(m,k,j) : 0.0;
    const Real dva = ((cs && !test) ? SQR(bx) + (SQR(by) + 2.0*c*by*bz + SQR(bz))/
                      (1.0 - c*c) : SQR(bx) + SQR(by) + SQR(bz))*eos.va2max_inv;
    const bool used = u.d < dva;
    if (used) u.d = dva;
    // EOS_Data::va_noinfall_fac: no inward radial momentum in floor-dominated cells, its
    // kinetic energy removed with it
    if (eos.va_noinfall_fac > 0.0 && u.mx < 0.0 && u.d <= eos.va_noinfall_fac*dva) {
      u.e -= 0.5*SQR(u.mx)/u.d;
      u.mx = 0.0;
      noin = true;
    }
    return used;
  }
};

//----------------------------------------------------------------------------------------
//! \fn void SingleC2P_GeneralMHD()
//! \brief Converts a single state of conserved variables into primitive variables for
//! non-relativistic MHD with a general EOS, and evaluates the derived quantities.  The
//! conserved state contains cell-centered fields, the returned primitive state does not.
//! tguess warm-starts the single temperature solve and temp returns it.

KOKKOS_INLINE_FUNCTION
void SingleC2P_GeneralMHD(MHDCons1D &u, const EOS_Data &eos, HydPrim1D &w,
                          const Real tguess, Real &temp, Real &pgas, Real &g1,
                          bool &dfloor_used, bool &efloor_used, bool &tfloor_used,
                          bool &vceil_used, bool &vceil_test, bool &tclamp_used) {
  // apply density floor, without changing momentum or energy
  if (u.d < eos.dfloor) {
    u.d = eos.dfloor;
    dfloor_used = true;
  }
  w.d = u.d;

  // compute velocities
  Real di = 1.0/u.d;
  w.vx = di*u.mx;
  w.vy = di*u.my;
  w.vz = di*u.mz;

  // set internal energy, apply floor, correcting total energy
  Real e_k = 0.5*di*(SQR(u.mx) + SQR(u.my) + SQR(u.mz));
  Real e_m = 0.5*(SQR(u.bx) + SQR(u.by) + SQR(u.bz));
  // velocity ceiling (EOS_Data::vceil), as in ideal_c2p_mhd.hpp
  if (eos.vceil > 0.0) {
    const Real vsq = SQR(w.vx) + SQR(w.vy) + SQR(w.vz);
    if (vsq > SQR(eos.vceil)) {
      vceil_test = true;
      if (!eos.defer_cons_floors) {
        const Real fs = eos.vceil/sqrt(vsq);
        u.mx *= fs; u.my *= fs; u.mz *= fs;
        w.vx *= fs; w.vy *= fs; w.vz *= fs;
        u.e -= (1.0 - fs*fs)*e_k;
        e_k *= fs*fs;
        vceil_used = true;
      }
    }
  }
  w.e = (u.e - e_k - e_m);

  // the floors on the final kinetic and magnetic energies (shared with the cubed
  // sphere's GnomonicRaiseVelMHDFloors)
  bool stale;
  GeneralMHDFloorsPost(eos, w.d, di, tguess, !eos.defer_cons_floors, true, e_k, e_m, w.e,
                       u.e, temp, pgas, g1, efloor_used, tfloor_used, tclamp_used, stale);
  return;
}

#endif // EOS_GENERAL_C2P_MHD_HPP_
