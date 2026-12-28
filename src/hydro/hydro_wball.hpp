#ifndef HYDRO_HYDRO_WBALL_HPP_
#define HYDRO_HYDRO_WBALL_HPP_
//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file hydro_wball.hpp
//! \brief the dynamic (Kappeli & Mishra) well-balanced scheme in x2 and x3,
//! <hydro>/wb_dirs = all, with a per-cell, per-direction VALIDITY WEIGHT w in [0, 1].
//!
//! Each cell carries, per direction d = x2, x3, its own local hydrostatic background
//! walked from its own state with the same WBBackgroundStencil / closed forms the x1
//! cache uses (Hydro::wbq2 / wbq3, 15 channels: 5 points {d-1, d-1/2, d, d+1/2, d+1} x
//! (d, e, p)), and a weight w_d (Hydro::wbw) from the stencil:
//! r_d = |dp + rho dPhi| / (rho |dPhi| + |dp| + eta p), d over the cells d-1, d+1
//! w_d = ramp(r_d; r0 -> r1) x ramp(Mach; m0 -> m1) (ramp: 1 below, 0 above)
//! A face takes w_f = min(w of its two cells); the reconstruction AND the gravity source
//! are blended with that same w_f:
//! face state q_f = w_f q_f(WB deviation PLM) + (1 - w_f) q_f(plain PLM)
//! source S_d = (1/dx) sum_{f = d+-1/2} sgn_f [w_f (p_bg,f - p_c)
//! + (1 - w_f)(-rho_c (Phi_f - Phi_c))]
//! The second source term is the linearisation of the first (dp = -rho dPhi), the
//! central -rho dPhi/dx in the same face-sum form, so w = 1 is the exact well-balanced
//! pair, w = 0 the plain scheme with the analytic force, and any w in between a convex
//! combination of two O(h^2)-consistent discretisations (no w-gradient term).
//! x1 keeps the existing global scheme (wbq0, w = 1); under wb_dirs = all its
//! reconstruction is this same routine (dir = 1), whose only fallback is a negative face:
//! the x1 routine's extremum fallback (sL sR <= 0 -> plain PLM) would break the balance
//! wherever the STATE has an extremum along a grid line with a zero deviation -- generic
//! for a potential with an extremum off the grid axes (point mass, tide).

#include "athena.hpp"
#include "reconstruct/plm.hpp"
#include "utils/wb_background.hpp"
#include "hydro/hydro.hpp"

namespace hydro {

//! the validity ramp: 1 for q <= a, 0 for q >= b, linear between
KOKKOS_INLINE_FUNCTION
Real WbRamp(const Real q, const Real a, const Real b) {
  return (q <= a) ? 1.0 : ((q >= b) ? 0.0 : (b - q)/(b - a));
}

//! <rad_vet>/force_reference = wb_level: the potentials of the walk along dir (1..3)
//! from cell (k,j,i) to its -1, -1/2, +1/2, +1 points less those of the reference
//! radiation force, rr = RadiationVet::cln_fref 1 + 2 dir + side (WbRadRef): the line
//! integral P of the acceleration over each half cell (side 0 face to centre, 1 centre
//! to face), so that the background balances gravity and that force together; the
//! neighbours' halves on the same faces (none: rr empty)
KOKKOS_INLINE_FUNCTION
void WbRadPhi(const DvceArray5D<Real> &rr, const int dir, const int m, const int k,
              const int j, const int i, Real &fm, Real &fmh, Real &fph, Real &fp) {
  if (rr.extent_int(0) == 0) return;
  const int dk = (dir == 3), dj = (dir == 2), di = (dir == 1), c = 1 + 2*dir;
  const Real p0 = rr(m,c,k,j,i), p1 = rr(m,c+1,k,j,i);
  fmh += p0;
  fm += p0 + rr(m,c+1,k-dk,j-dj,i-di);
  fph -= p1;
  fp -= p1 + rr(m,c,k+dk,j+dj,i+di);
}

DvceArray5D<Real> WbRadRef(MeshBlockPack *pp);   // (empty unless wb_level is set)
bool WbRadRefLevels(MeshBlockPack *pp);   // (it follows Phi's level sets in the cells)

//! \struct WbPush
//! \brief the push of the gas along x1 that the x1 potentials hold as one mean a cell:
//! the true potential phi0 less the walk's phi and rr (WbRadPhi).  Slope: what
//! WBWidths::s takes, limited, from the three cells; Step: the plain one between i and
//! i + 1 (of a ghost whose far neighbour does not exist).  0 without a push, and where rr follows
//! the level sets of Phi inside the cells itself.
struct WbPush {
  bool on = false, cv = false;
  DvceArray4D<Real> phi0, phi;
  DvceArray5D<Real> rr;
  DvceArray2D<Real> xv, xf;
  KOKKOS_INLINE_FUNCTION
  Real At(const int m, const int k, const int j, const int i) const {
    Real a = (phi0(m,k,j,i+1) - phi0(m,k,j,i)) - (phi(m,k,j,i+1) - phi(m,k,j,i));
    if (rr.extent_int(0) > 0) a += rr(m,3,k,j,i) + rr(m,4,k,j,i);
    return cv ? a/(xf(m,i+1) - xf(m,i)) : a;
  }
  KOKKOS_INLINE_FUNCTION
  Real Step(const int m, const int k, const int j, const int i) const {
    if (!on) return 0.0;
    const Real d = At(m, k, j, i+1) - At(m, k, j, i);
    return cv ? d/(xv(m,i+1) - xv(m,i)) : d;
  }
  KOKKOS_INLINE_FUNCTION
  Real Slope(const int m, const int k, const int j, const int i) const {
    if (!on) return 0.0;
    return WBLimited(WBCellWidths(cv, xv, xf, m, i), Step(m, k, j, i-1),
                     Step(m, k, j, i));
  }
};

template <typename FLUID>
WbPush MakeWbPush(const FLUID &h, MeshBlockPack *pp) {
  WbPush w;
  w.rr = WbRadRef(pp);
  w.on = (h.use_phi_wb || w.rr.extent_int(0) > 0) && !WbRadRefLevels(pp);
  if (w.on) {
    w.phi0 = h.phi0.x1f; w.phi = h.phi_wb_x1f;
    w.xv = pp->pcoord->x1v; w.xf = pp->pcoord->xx1f;
    w.cv = (w.xv.extent_int(1) > 1);
  }
  return w;
}

//! the blended x2 (dir = 2) or x3 (dir = 3) reconstruction of one pencil: ql_p1(n,i) =
//! the left state at the face +1/2 of cell (k,j,i), qr(n,i) = the right state at its face
//! -1/2. wbq = Hydro::wbq2 / wbq3, wbw = Hydro::wbw (index dir-1).
//! face (x1 only): EOS_Data::wb_face_dev.  cm: EOS_Data::wb_cellmean.
KOKKOS_INLINE_FUNCTION
void WbAllPLM(TeamMember_t const &member, const bool use_wb_rho, const int dir,
              const int m, const int k, const int j, const int il, const int iu,
              const DvceArray5D<Real> &q, const DvceArray5D<Real> &wbq,
              const DvceArray5D<Real> &wbw, const bool cm, ScrArray2D<Real> &ql_p1,
              ScrArray2D<Real> &qr, const bool face = false) {
  const int dk = (dir == 3) ? 1 : 0, dj = (dir == 2) ? 1 : 0, di = (dir == 1) ? 1 : 0;
  const int nvar = q.extent_int(1);
  const int n2 = wbw.extent_int(3), n3 = wbw.extent_int(2);
  for (int n=0; n<nvar; ++n) {
    const bool wbv = (n == IEN) || (n == IDN && use_wb_rho);
    par_for_inner(member, il, iu, [&](const int i) {
      const Real qm = q(m,n,k-dk,j-dj,i-di), qc = q(m,n,k,j,i);
      const Real qp = q(m,n,k+dk,j+dj,i+di);
      Real lp, rp;
      PLM(qm, qc, qp, lp, rp);
      if (!wbv) {
        ql_p1(n,i+di) = lp; qr(n,i) = rp;
        return;
      }
      const int var = (n == IEN) ? WBVar::wb_eint : WBVar::wb_dens;
      Real b_m, b_mh, b_c, b_ph, b_p;
      WBReadCache(wbq, var, m, k, j, i, b_m, b_mh, b_c, b_ph, b_p);
      Real lw, rw;
      Real qdm, qdc, qdp;
      WBFaceDev(wbq, face && di, var, m, k, j, i, qm, qc, qp,
                b_m, b_mh, b_c, b_ph, b_p, qdm, qdc, qdp);
      PLM(qdm, qdc, qdp, lw, rw);
      lw += b_ph; rw += b_mh;
      if (cm) {   // (wb_cellmean.hpp: the states themselves)
        lw = b_p;
        rw = b_m;
      } else if (lw < 0.0 || rw < 0.0) {
        lw = lp;
        rw = rp;
      }
      // face weights: min over the two cells of each face (clamped to the built range)
      if (di) {   // x1: the global scheme (w = 1)
        ql_p1(n,i+1) = lw; qr(n,i) = rw;
        return;
      }
      const int km = (k - dk < 0) ? 0 : k - dk, kp = (k + dk > n3 - 1) ? n3 - 1 : k + dk;
      const int jm = (j - dj < 0) ? 0 : j - dj, jp = (j + dj > n2 - 1) ? n2 - 1 : j + dj;
      const Real wc = wbw(m,dir-1,k,j,i);
      const Real wp = fmin(wc, wbw(m,dir-1,kp,jp,i));
      const Real wm = fmin(wc, wbw(m,dir-1,km,jm,i));
      ql_p1(n,i) = (wp >= 1.0) ? lw : wp*lw + (1.0 - wp)*lp;
      qr(n,i) = (wm >= 1.0) ? rw : wm*rw + (1.0 - wm)*rp;
    });
  }
}

//! the same for the derived thermodynamic variables of a general EOS: the pressure
//! channel against the background pressure, Gamma_1 plain (as WbPiecewiseLinearDerX1)
KOKKOS_INLINE_FUNCTION
void WbAllPLMDer(TeamMember_t const &member, const int dir, const int m, const int k,
                 const int j, const int il, const int iu, const DvceArray5D<Real> &qd,
                 const DvceArray5D<Real> &wbq, const DvceArray5D<Real> &wbw,
                 const bool cm, ScrArray2D<Real> &dl_p1, ScrArray2D<Real> &dr,
                 const bool face = false) {
  const int dk = (dir == 3) ? 1 : 0, dj = (dir == 2) ? 1 : 0, di = (dir == 1) ? 1 : 0;
  const int nvar = qd.extent_int(1);
  const int n2 = wbw.extent_int(3), n3 = wbw.extent_int(2);
  for (int n=0; n<nvar; ++n) {
    par_for_inner(member, il, iu, [&](const int i) {
      const Real qm = qd(m,n,k-dk,j-dj,i-di), qc = qd(m,n,k,j,i);
      const Real qp = qd(m,n,k+dk,j+dj,i+di);
      Real lp, rp;
      PLM(qm, qc, qp, lp, rp);
      if (n != IDPR) {
        dl_p1(n,i+di) = lp; dr(n,i) = rp;
        return;
      }
      Real b_m, b_mh, b_c, b_ph, b_p;
      WBReadCache(wbq, WBVar::wb_pres, m, k, j, i, b_m, b_mh, b_c, b_ph, b_p);
      Real lw, rw;
      Real qdm, qdc, qdp;
      WBFaceDev(wbq, face && di, WBVar::wb_pres, m, k, j, i, qm, qc, qp,
                b_m, b_mh, b_c, b_ph, b_p, qdm, qdc, qdp);
      PLM(qdm, qdc, qdp, lw, rw);
      lw += b_ph; rw += b_mh;
      if (cm) {   // (wb_cellmean.hpp: the states themselves)
        lw = b_p;
        rw = b_m;
      } else if (lw < 0.0 || rw < 0.0) {
        lw = lp;
        rw = rp;
      }
      if (di) {
        dl_p1(n,i+1) = lw; dr(n,i) = rw;
        return;
      }
      const int km = (k - dk < 0) ? 0 : k - dk, kp = (k + dk > n3 - 1) ? n3 - 1 : k + dk;
      const int jm = (j - dj < 0) ? 0 : j - dj, jp = (j + dj > n2 - 1) ? n2 - 1 : j + dj;
      const Real wc = wbw(m,dir-1,k,j,i);
      const Real wp = fmin(wc, wbw(m,dir-1,kp,jp,i));
      const Real wm = fmin(wc, wbw(m,dir-1,km,jm,i));
      dl_p1(n,i) = (wp >= 1.0) ? lw : wp*lw + (1.0 - wp)*lp;
      dr(n,i) = (wm >= 1.0) ? rw : wm*rw + (1.0 - wm)*rp;
    });
  }
}

//! the cs shared-seam face state of an edge cell (Hydro::CsSeamFaceStates under
//! wb_dirs = all): the WB deviation face value (lo: the -1/2 face, else +1/2) blended
//! with the plain one by the face weight w, as WbAllPLM forms it in the sweep
KOKKOS_INLINE_FUNCTION
Real WbSeamBlend(const Real qm, const Real qc, const Real qp, const DvceArray5D<Real> &c,
                 const int var, const int m, const int k, const int j, const int i,
                 const bool lo, const Real w, const Real plain, const bool cm) {
  Real b_m, b_mh, b_c, b_ph, b_p;
  WBReadCache(c, var, m, k, j, i, b_m, b_mh, b_c, b_ph, b_p);
  Real lw, rw;
  PLM(qm - b_m, qc - b_c, qp - b_p, lw, rw);
  lw += b_ph; rw += b_mh;
  Real qw = lo ? rw : lw;
  if (cm) {
    qw = lo ? b_m : b_p;
  } else if (lw < 0.0 || rw < 0.0) {
    qw = plain;
  }
  return (w >= 1.0) ? qw : w*qw + (1.0 - w)*plain;
}

//! uniform grids (Cartesian, cs panel coordinates): as WbAllBlendGrid with the uniform
//! PLM (the plain faces of any reconstruction already in ql_p1 / qr)
KOKKOS_INLINE_FUNCTION
void WbAllBlendUni(TeamMember_t const &member, const bool use_wb_rho, const int dir,
                   const bool der, const int m, const int k, const int j, const int il,
                   const int iu, const DvceArray5D<Real> &q, const DvceArray5D<Real> &wbq,
                   const DvceArray5D<Real> &wbw, const bool cm, ScrArray2D<Real> &ql_p1,
                   ScrArray2D<Real> &qr) {
  const int dk = (dir == 3) ? 1 : 0, dj = (dir == 2) ? 1 : 0;
  const int nvar = q.extent_int(1);
  const int n2 = wbw.extent_int(3), n3 = wbw.extent_int(2);
  member.team_barrier();
  for (int n=0; n<nvar; ++n) {
    const bool wbv = der ? (n == IDPR) : ((n == IEN) || (n == IDN && use_wb_rho));
    if (!wbv) continue;
    const int var = der ? WBVar::wb_pres : ((n == IEN) ? WBVar::wb_eint : WBVar::wb_dens);
    par_for_inner(member, il, iu, [&](const int i) {
      const Real qm = q(m,n,k-dk,j-dj,i), qc = q(m,n,k,j,i), qp = q(m,n,k+dk,j+dj,i);
      Real b_m, b_mh, b_c, b_ph, b_p;
      WBReadCache(wbq, var, m, k, j, i, b_m, b_mh, b_c, b_ph, b_p);
      Real lw, rw;
      PLM(qm - b_m, qc - b_c, qp - b_p, lw, rw);
      lw += b_ph; rw += b_mh;
      const Real lp = ql_p1(n,i), rp = qr(n,i);
      if (cm) {   // (wb_cellmean.hpp: the states themselves)
        lw = b_p;
        rw = b_m;
      } else if (lw < 0.0 || rw < 0.0) {
        lw = lp;
        rw = rp;
      }
      const int km = (k - dk < 0) ? 0 : k - dk, kp = (k + dk > n3 - 1) ? n3 - 1 : k + dk;
      const int jm = (j - dj < 0) ? 0 : j - dj, jp = (j + dj > n2 - 1) ? n2 - 1 : j + dj;
      const Real wc = wbw(m,dir-1,k,j,i);
      const Real wp = fmin(wc, wbw(m,dir-1,kp,jp,i));
      const Real wm = fmin(wc, wbw(m,dir-1,km,jm,i));
      ql_p1(n,i) = (wp >= 1.0) ? lw : wp*lw + (1.0 - wp)*lp;
      qr(n,i) = (wm >= 1.0) ? rw : wm*rw + (1.0 - wm)*rp;
    });
  }
  member.team_barrier();
}

//! spherical polar (x2 = theta, x3 = phi): the plain faces are ALREADY in ql_p1 / qr
//! (GridPiecewiseLinearX2/X3); this forms the WB
//! deviation on the non-uniform grid (PLM_nonuniform at the reconstruction coordinates
//! xv, xf: x2v_rec / xx2f, or x3v / xx3f) and blends it in with the face weights. nd > 0:
//! the derived channel IDPR of qd (general EOS) against the background pressure.
KOKKOS_INLINE_FUNCTION
void WbAllBlendGrid(TeamMember_t const &member, const bool use_wb_rho, const int dir,
                    const bool der, const int m, const int k, const int j, const int il,
                    const int iu, const DvceArray5D<Real> &q,
                    const DvceArray2D<Real> &xv, const DvceArray2D<Real> &xf,
                    const DvceArray5D<Real> &wbq, const DvceArray5D<Real> &wbw,
                    const bool cm, ScrArray2D<Real> &ql_p1, ScrArray2D<Real> &qr) {
  const int dk = (dir == 3) ? 1 : 0, dj = (dir == 2) ? 1 : 0;
  const int c = (dir == 3) ? k : j;
  const Real x_m = xv(m,c-1), x_mh = xf(m,c), x_c = xv(m,c), x_ph = xf(m,c+1),
             x_p = xv(m,c+1);
  const Real dxLh = x_c - x_mh, dxRh = x_ph - x_c, dxL = x_c - x_m, dxR = x_p - x_c;
  const int nvar = q.extent_int(1);
  const int n2 = wbw.extent_int(3), n3 = wbw.extent_int(2);
  member.team_barrier();
  for (int n=0; n<nvar; ++n) {
    const bool wbv = der ? (n == IDPR) : ((n == IEN) || (n == IDN && use_wb_rho));
    if (!wbv) continue;
    const int var = der ? WBVar::wb_pres : ((n == IEN) ? WBVar::wb_eint : WBVar::wb_dens);
    par_for_inner(member, il, iu, [&](const int i) {
      const Real qm = q(m,n,k-dk,j-dj,i), qc = q(m,n,k,j,i), qp = q(m,n,k+dk,j+dj,i);
      Real b_m, b_mh, b_c, b_ph, b_p;
      WBReadCache(wbq, var, m, k, j, i, b_m, b_mh, b_c, b_ph, b_p);
      Real lw, rw;
      Hydro::PLM_nonuniform(qm - b_m, qc - b_c, qp - b_p, dxL, dxR, dxLh, dxRh, lw, rw);
      lw += b_ph; rw += b_mh;
      const Real lp = ql_p1(n,i), rp = qr(n,i);
      if (cm) {   // (wb_cellmean.hpp: the states themselves)
        lw = b_p;
        rw = b_m;
      } else if (lw < 0.0 || rw < 0.0) {
        lw = lp;
        rw = rp;
      }
      const int km = (k - dk < 0) ? 0 : k - dk, kp = (k + dk > n3 - 1) ? n3 - 1 : k + dk;
      const int jm = (j - dj < 0) ? 0 : j - dj, jp = (j + dj > n2 - 1) ? n2 - 1 : j + dj;
      const Real wc = wbw(m,dir-1,k,j,i);
      const Real wp = fmin(wc, wbw(m,dir-1,kp,jp,i));
      const Real wm = fmin(wc, wbw(m,dir-1,km,jm,i));
      ql_p1(n,i) = (wp >= 1.0) ? lw : wp*lw + (1.0 - wp)*lp;
      qr(n,i) = (wm >= 1.0) ? rw : wm*rw + (1.0 - wm)*rp;
    });
  }
  member.team_barrier();
}

//! the fluid-independent view of a Hydro or MHD for the wb_dirs = all routines (shared
//! code: Hydro:: and MHD:: members fill it and call the WbAll* functions below)
struct WbAllCtx {
  MeshBlockPack *pmbp = nullptr;
  EOS_Data eos;
  WBOption wbo;
  bool wbgi = false, wbs = false;
  Real phimax = 1.0e300;   // wb_phimax (w = 0 above it)
  bool lat = true;   // the x2/x3 caches exist (wb_dirs = all); else x1 only
  DvceArray5D<Real> w0, u0, wder, wbq0, wbq2, wbq3, wbw;
  DvceArray1D<Real> wbg;   // the fluid's wb_guard count (wbg_cnt)
  DvceArray4D<Real> phicc, phiwb, wtemp, pwb;   // phiwb: the x1 WB potential (wb_phimax)
  DvceArray4D<Real> phi1f, phi2f, phi3f;   // the face potentials (phi0.x1f/x2f/x3f)
  DvceArray5D<Real> rr;   // wb_level: the reference radiation potentials (WbRadPhi)
  class AmModule *pam = nullptr;
  DvceArray5D<Real> *wbam_u = nullptr, *wbam_w = nullptr;
  DvceFaceFld5D<Real> **wbam_f = nullptr;
};

//----------------------------------------------------------------------------------------
//! \struct WBFirst
//! \brief the first-order fallback's two states at a face from the cells' hydrostatic
//! profiles (WBCellFirst), for <hydro> and <mhd>, along x1 and (wb_dirs = all) x2, x3.
//! At a closed x1 wall both sides take the wall cell's own profile, mirrored (the
//! high-order face does the same).  A cell keeps its own state where the reconstruction
//! treats it plain (wb_rmax, wb_phimax), at any other physical x1 boundary (whose ghosts
//! hold the boundary condition, not a column) and where the profile fails (or is zero at
//! the face).  x2, x3: the share w of the profiles is the face weight (wbw) with which
//! the reconstruction and WbAllGravity take them, the rest is the cells' own states.
struct WBFirst {
  bool on = false, lat = false, iso = false, win = false, closed = false, sp = false;
  int is = 0, ie = 0;
  Real rmax = 0.0, phimax = 1.0e300;
  DvceArray4D<Real> phic, phic0, phif[3];   // (phic: the x1 one; phic0: x2, x3)
  DvceArray2D<Real> xv[3], xf[3];
  DvceArray5D<Real> rr, wbw;
  WbPush push;
  DualArray2D<BoundaryFlag> bcs;

  //! the profile of cell (k,j,i) along dir, its e/p (re) and p
  KOKKOS_INLINE_FUNCTION
  bool Cell(const EOS_Data &eos, const DvceArray5D<Real> &w0,
            const DvceArray5D<Real> &wder, const int dir, const int m, const int k,
            const int j, const int i, WBProfile &q, Real &re, Real &p, Real &dl,
            Real &du) const {
    const int di = (dir == 1), dj = (dir == 2), dk = (dir == 3);
    Real t[3];
    for (int n = 0; n < 3; ++n) {
      const int kn = k + (n-1)*dk, jn = j + (n-1)*dj, in = i + (n-1)*di;
      const Real pn = eos.IsGeneral() ? wder(m,IDPR,kn,jn,in)
                                      : (eos.gamma - 1.0)*w0(m,IEN,kn,jn,in);
      t[n] = pn/w0(m,IDN,kn,jn,in);
    }
    const Real fc = di ? phic(m,k,j,i) : phic0(m,k,j,i);
    const auto &pf = phif[dir-1];
    Real fm = 0.0, fmh = pf(m,k,j,i), fph = pf(m,k+dk,j+dj,i+di), fp = 0.0;
    WbRadPhi(rr, dir, m, k, j, i, fm, fmh, fph, fp);
    const auto &x = xv[dir-1];
    WBWidths g = WBCellWidths(di ? (x.extent_int(1) > 1) : sp, x, xf[dir-1], m,
                              di ? i : (dj ? j : k));
    if (di) g.s = push.Slope(m, k, j, i);
    p = t[1]*w0(m,IDN,k,j,i);
    re = w0(m,IEN,k,j,i)/p;
    dl = fc - fmh; du = fph - fc;
    return WBCellProfile(g, iso, t[0], t[1], t[2], w0(m,IDN,k,j,i), dl, du, q);
  }

  //! density, energy, pressure of the lower (l) and the upper (r) cell at the lower face
  //! of cell (k,j,i) along dir; returns an addition to the momentum flux
  template <typename PRIM>
  KOKKOS_INLINE_FUNCTION
  Real States(const EOS_Data &eos, const DvceArray5D<Real> &w0,
              const DvceArray5D<Real> &wder, const int dir, const int m, const int k,
              const int j, const int i, PRIM &l, Real &pl, PRIM &r, Real &pr) const {
    if (!on || (dir > 1 && !lat)) return 0.0;
    const int di = (dir == 1), dj = (dir == 2), dk = (dir == 3);
    int s0 = 0, s1 = 1;   // the sides whose profile is taken (a wall: the active one)
    Real w = 1.0;
    if (di) {
      if (i < is || i > ie + 1) return 0.0;
      if (i == is || i == ie + 1) {
        const BoundaryFlag b = bcs.d_view(m, (i == is) ? BoundaryFace::inner_x1
                                                       : BoundaryFace::outer_x1);
        if (b == BoundaryFlag::reflect ||
            (closed && i == is && b == BoundaryFlag::user)) {
          s0 = s1 = (i == is) ? 1 : 0;
        } else if (b != BoundaryFlag::block && b != BoundaryFlag::periodic) {
          return 0.0;
        }
      }
      for (int q = i - 1 + s0; q <= i - 1 + s1; ++q) {
        if (win && ((rmax > 0.0 && xv[0](m,q) > rmax) || phic(m,k,j,q) > phimax)) {
          return 0.0;
        }
      }
    } else {
      w = fmin(wbw(m,dir-1,k,j,i), wbw(m,dir-1,k-dk,j-dj,i));
      if (!(w > 0.0)) return 0.0;
    }
    WBProfile q[2];
    Real re[2], pc[2], dl[2], du[2];
    for (int s = s0; s <= s1; ++s) {
      const int o = 1 - s;
      if (!Cell(eos, w0, wder, dir, m, k - o*dk, j - o*dj, i - o*di, q[s], re[s], pc[s],
                dl[s], du[s])) return 0.0;
    }
    if (s0 == s1) {
      pl = pr = (s0 == 1) ? q[1].pl : q[0].pr;
      l.d = r.d = pl/((s0 == 1) ? q[1].tl : q[0].tr);
      l.e = r.e = pl*re[s0];
      if (s0 == 1) {l.vx = -r.vx;} else {r.vx = -l.vx;}
      return 0.0;
    }
    Real a[3], b[3];
    const Real dp = WBCellFirst(q[0], q[1], du[0], dl[1], re[0], re[1], a[0], a[1], a[2],
                                b[0], b[1], b[2]);
    // (so cold that its profile ends below the smallest number at the face: no state)
    if (!(a[0] > 0.0 && a[2] > 0.0 && b[0] > 0.0 && b[2] > 0.0)) return 0.0;
    if (w < 1.0) {
      const Real v = 1.0 - w;
      a[0] = w*a[0] + v*l.d; a[1] = w*a[1] + v*l.e; a[2] = w*a[2] + v*pc[0];
      b[0] = w*b[0] + v*r.d; b[1] = w*b[1] + v*r.e; b[2] = w*b[2] + v*pc[1];
    }
    l.d = a[0]; l.e = a[1]; pl = a[2];
    r.d = b[0]; r.e = b[1]; pr = b[2];
    return w*dp;
  }
};

template <typename FLUID>
WBFirst MakeWBFirst(const FLUID &h, MeshBlockPack *pp) {
  WBFirst w;
  const auto &indcs = pp->pmesh->mb_indcs;
  w.on = h.use_wellbalance_dynamic && h.use_wb_x1 && h.peos->eos_data.wb_cellmean;
  w.iso = (h.wb_option == WBOption::isothermal);
  w.sp = pp->pmesh->use_spherical_polar;
  w.win = w.sp || pp->pmesh->use_cubed_sphere || pp->pmesh->cart_str1;
  w.closed = h.wall_closed_ix1;
  w.is = indcs.is; w.ie = indcs.ie;
  w.rmax = h.wb_rmax; w.phimax = h.wb_phimax;
  if (w.on) {
    w.phic = h.phicc_wb; w.phif[0] = h.phi_wb_x1f;
    w.xv[0] = pp->pcoord->x1v; w.xf[0] = pp->pcoord->xx1f;
    w.rr = WbRadRef(pp); w.push = MakeWbPush(h, pp); w.bcs = pp->pmb->mb_bcs;
    w.lat = h.wb_all;
  }
  if (w.lat) {
    w.phic0 = h.phicc0; w.wbw = h.wbw;
    w.phif[1] = h.phi0.x2f; w.phif[2] = h.phi0.x3f;
    w.xv[1] = pp->pcoord->x2v_rec; w.xf[1] = pp->pcoord->xx2f;
    w.xv[2] = pp->pcoord->x3v; w.xf[2] = pp->pcoord->xx3f;
  }
  return w;
}

void WbAllBuild(WbAllCtx &c);
void WbAllGravity(WbAllCtx &c, const Real bdt, const bool with_x1);
void WbAllAmBackground(WbAllCtx &c);
void WbAllSeamFaces(WbAllCtx &c, DvceFaceFld5D<Real> &fs, const int nvh, const int nder,
                    const bool wrho, const int ia, const int ib);

}  // namespace hydro
#endif  // HYDRO_HYDRO_WBALL_HPP_
