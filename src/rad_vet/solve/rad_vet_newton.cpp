//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_newton.cpp
//! \brief the gas in a pass: its temperature from the new E (NewtonUpdate) and its
//! velocity (VelocityUpdate), with the merged lateral cells of a polar mesh.
//!
//!  called from: rad_vet_rhs.cpp, rad_vet_update.cpp, rad_vet_passes.cpp,
//!  rad_vet_solver.cpp and others
//!  calls into: rad_vet_init.cpp (DevArgs), rad_vet_bvals.cpp (GhostFill),
//!  rad_vet_flux.cpp (HrCellFlux), rad_vet_passes.cpp (AdvectiveCoefficients) and
//!  others

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <string>
#include <utility>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "bvals/bvals.hpp"
#include "eos/eos.hpp"
#include "hydro/hydro.hpp"
#include "hydro/hydro_mergelat.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_opacity.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/rad_vet_phase.hpp"

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void ReduceMax
//! \brief the maxima of a, b, c over all ranks, one reduction (GlobalReduce)

static void ReduceMax(Real &a, Real &b, Real &c) {
  Real v[3] = {a, b, c};
  MaxOverRanks(v, 3);
  a = v[0];
  b = v[1];
  c = v[2];
}

//----------------------------------------------------------------------------------------
//! \fn Real NanInf
//! \brief a pass's change term c for the max reductions: +inf where the iterate (a, b) or
//! c is not finite, since fmax drops a NaN (a diverged iterate must not read as settled)

KOKKOS_INLINE_FUNCTION
static Real NanInf(const Real c, const Real a, const Real b) {
  return (Kokkos::isfinite(c) && Kokkos::isfinite(a) && Kokkos::isfinite(b)) ? c
         : INFINITY;
}

//----------------------------------------------------------------------------------------
//! \fn Real RadiationVet::NewtonUpdate
//! \brief new iterate E_k = X and the gas temperature in exchange equilibrium with it
//! (absorption of max(X, 0)).
//! Returns max |dE|/E, |dT|/T.

Real RadiationVet::NewtonUpdate() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, js = indcs.js, ks = indcs.ks;
  int nx1 = indcs.nx1, nx2 = indcs.nx2, nx3 = indcs.nx3;
  int nmb = pmy_pack->nmb_thispack;
  const int nkji = nx3*nx2*nx1, nji = nx2*nx1;
  const Real hc = dt_sub*c_light, arad_ = arad;
  FluidRef fl = FluidRef::Get(pmy_pack);
  auto uh = fl.u0;
  auto eos = fl.eos;
  auto op = opac;
  auto w = cln_w;
  const bool gfd = cln_feedback;
  const bool tfix = cln_tfix;
  const bool gpic = cln_gpic && gfd && !tfix;   // (this pass's rows: no gas slope)
  const bool hld = GasHeld();   // (icr_hold: cells whose gas keeps its T)
  auto hd = icr_hold;
  // the budget: changes over the rows' gross terms, and the time error
  // h/2 |f(Y) - f(U^n)| of the iterate (Heun against Euler, K1 = f(U^n))
  const bool bud = cln_bon;
  const bool net = bud && cln_acc > 0.0;   // (newton_acc: over E and T themselves)
  const bool kok = bud && !net && (t2_ok || cln_k1ok) && t2_solve != VET_T2S_NONE &&
                   !cln_vzero && t2k1.extent_int(0) >= nmb;
  const Real h = dt_sub, rtol = cln_trtol;
  auto k1 = t2k1;

  // (merged groups: one T root per group, of the group's mean eint + kick heat; the other
  // terms of its row are group values already, RightHandSide)
  const bool ml = MlatSolve() && gfd && !tfix;
  DvceArray5D<Real> mq;
  if (ml) {
    mq = ScratchView<DvceArray5D<Real>>("cln_mlt", nmb, 1, uh.extent_int(2),
                                        uh.extent_int(3), uh.extent_int(4));
    SolveFor("cln_newton_ml", nmb - 1, ks, ks+nx3-1, js, js+nx2-1, is, is+nx1-1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      Real hf = 0.0;
      for (int c = 0; c < 3; ++c) hf += 0.5*SQR(w(m,CLW_DM+c,k,j,i))/uh(m,IDN,k,j,i);
      mq(m,0,k,j,i) = w(m,CLW_EI,k,j,i) + hf;
    });
    MlatMean(mq, 0);
  }
  // relative floors (NORMAUDIT A3/A4, as the budget's SE/SG floors in rhs.cpp): the
  // per-cell |dE|/|E|, |dT|/T and the round-off level over 1e-12 x the global max |E|
  // and T of the iterate, so faint cells (shadows, the outer atmosphere) neither stall
  // the strict test nor inflate cln_fe
  {
    Real emx = 0.0, tmx = 0.0;
    Kokkos::parallel_reduce("cln_newton_ref", SolveRp256(DevExeSpace(), 0, nmb*nkji),
    KOKKOS_LAMBDA(const int idx, Real &ea, Real &ta) {
      const int m = idx/nkji, k = ks + (idx%nkji)/nji, j = js + (idx%nji)/nx1;
      const int i = is + idx%nx1;
      ea = fmax(ea, fabs(w(m,CLW_EK,k,j,i)));
      ta = fmax(ta, w(m,CLW_T,k,j,i));
    }, Kokkos::Max<Real>(emx), Kokkos::Max<Real>(tmx));
    Real v[2] = {emx, tmx};
    MaxOverRanks(v, 2);
    cln_efl = fmax(1.0e-12*v[0], 1.0e-300);
    cln_tfl = fmax(1.0e-12*v[1], 1.0e-300);
  }
  const Real efl = cln_efl, tfl = cln_tfl;
  Real change = 0.0, femax = 0.0, ermax = 0.0, gasmax = 0.0, more = 0.0;
  const Real tgas = fmax(cln_dvtol, cln_tolb);   // (what p.dv is tested with)
  // CUDA: 4 blocks of 256 per SM; the reduction keeps its blocks and grid (bitwise)
  using NewtonRp =
      Kokkos::RangePolicy<DevExeSpace, Kokkos::LaunchBounds<256, SolveLbMb(4)>>;
  AthReduce("cln_newton", NewtonRp(DevExeSpace(), 0, nmb*nkji),
  KOKKOS_LAMBDA(const int idx, Real &dmax, Real &fe_max, Real &er_max, Real &dg_max,
                Real &pmore) {
    int m = idx/nkji;
    int k = (idx - m*nkji)/nji;
    int j = (idx - m*nkji - k*nji)/nx1;
    int i = idx - m*nkji - k*nji - j*nx1;
    k += ks;
    j += js;
    i += is;
    const Real e_old = w(m,CLW_EK,k,j,i);
    const Real t_old = w(m,CLW_T,k,j,i);
    // (the iterate unclipped: a clip re-opens a floor cell's whole row residual every
    // pass, and Eisenstat-Walker's forcing stays at 0.1)
    const Real e = w(m,CLW_X,k,j,i), ex = fmax(e, 0.0), g = w(m,CLW_GM,k,j,i);
    // the gas takes the Doppler part hc kE dop E of sb at X, as the E row in r
    // (lagged at E_k, T and E drifted apart pass by pass in moving opaque cells)
    if (gfd) w(m,CLW_EP,k,j,i) -= w(m,CLW_JV+1,k,j,i)*(e - e_old);
    const Real hcke = hc*op(m,VET_OP_E,k,j,i);
    // (the gas also takes the kick's heat dm.dm/(2 rho), as the write-back's root)
    Real hf = 0.0;
    for (int c = 0; gfd && c < 3; ++c) hf += 0.5*SQR(w(m,CLW_DM+c,k,j,i))/uh(m,IDN,k,j,i);
    const bool keep = tfix || (hld && hd(m,k,j,i) > 0.0);
    const Real t = keep ? t_old : ExchangeTemperature(eos, uh(m,IDN,k,j,i),
        hc*op(m,VET_OP_P,k,j,i)*g*arad_,
        (ml ? mq(m,0,k,j,i) : w(m,CLW_EI,k,j,i) + hf) + hcke*ex + w(m,CLW_EP,k,j,i),
        t_old, rtol);
    w(m,CLW_EK,k,j,i) = e;
    w(m,CLW_T,k,j,i) = t;
    // (without the gas Newton slope a pass leaves r = s/(cg + s) of the way to the root,
    // s and cg the slopes of the exchange and of the gas energy: the change over 1 - r is
    // what the slope would take.  In opaque gas 1 - r ~ 1e-7: a stalled solve's change
    // was nothing there, and it read as settled far from its root)
    Real rem = 1.0;
    if (gpic && !keep) {
      const Real d = uh(m,IDN,k,j,i);
      Real e1, p, chi_rho, chi_t, cv;
      eos.ThermoAt(d, t, e1, p, chi_rho, chi_t, cv);
      rem += 4.0*hc*op(m,VET_OP_P,k,j,i)*g*arad_*t*t*t/(d*cv);
    }
    const Real de = rem*fabs(e - e_old)/fmax(fmax(fabs(e), fabs(e_old)), efl);
    const Real dt = rem*fabs(t - t_old)/fmax(fmax(t, t_old), tfl);
    if (gpic) {
      const Real way = NanInf(fmax(de, dt), e, t);
      dg_max = fmax(dg_max, way);
      if (way > tgas) pmore = fmax(pmore, rem*log(way/tgas));   // (passes at 1 - 1/rem)
    }
    if (bud && !net) {
      const Real d = uh(m,IDN,k,j,i), se = w(m,CLW_SE,k,j,i);
      Real e1, e0, p, chi_rho, chi_t, cv;
      eos.ThermoAt(d, t, e1, p, chi_rho, chi_t, cv);
      eos.ThermoAt(d, t_old, e0, p, chi_rho, chi_t, cv);
      dmax = fmax(dmax, NanInf(rem*fmax(fabs(e - e_old)/se,
                                        fabs(e1 - e0)/w(m,CLW_SG,k,j,i)), e, t));
      if (kok) er_max = fmax(er_max, 0.5*fabs(e - w(m,CLW_EO,k,j,i) -
                                              h*k1(m,VET_T2_E,k,j,i))/se);
    } else {
      dmax = fmax(dmax, NanInf(fmax(de, dt), e, t));
    }
    // round-off level of E (its terms over E)
    fe_max = fmax(fe_max, (fabs(e)*(1.0 + hc*op(m,VET_OP_E,k,j,i)) +
        fabs(w(m,CLW_EO,k,j,i)) + hc*op(m,VET_OP_P,k,j,i)*arad_*SQR(SQR(t)))/
        fmax(fabs(e), efl));
  }, Kokkos::Max<Real>(change), Kokkos::Max<Real>(femax), Kokkos::Max<Real>(ermax),
     Kokkos::Max<Real>(gasmax), Kokkos::Max<Real>(more));
  // one reduction over the ranks
  Real mx[5] = {change, femax, ermax, gasmax, more};
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, mx, 5, MPI_ATHENA_REAL, MPI_MAX, MPI_COMM_WORLD);
#endif
  change = mx[0]; femax = mx[1]; ermax = mx[2];
  cln_dgas = mx[3];
  cln_pmore = mx[4];
  cln_fe = std::numeric_limits<Real>::epsilon()*femax;
  if (net) {
    cln_tolb = cln_acc;
  } else if (bud) {   // (the tolerance of the next test and solve; for settled, the level
                      // of a
    // change the linear solve fixes at the floor, its 0.1 tfl in the budget's norm)
    // (a step dt_retry redoes keeps it: a cut dt need not lower the change; the time
    // error goes down to newton_tol)
    const Real tfl = fmax(cln_tol_nl, 10.0*cln_tol);
    cln_tolb = kok ? fmin(fmax(ermax, cln_tol_nl), cln_bmax) : tfl;
    cln_fe = 0.1*tfl;
  }
  // the ghosts of the new E_k, for the velocity update, the next RHS and the write-back's
  // cross flux (without feedback too: a stage's passes change E_k)
  GhostFill(cln_w, CLW_EK, 1, 0, cln_edep);
  return change;
}

//----------------------------------------------------------------------------------------
//! \fn void VelocityCell
//! \brief VelocityUpdate's cell (k,j,i): the momentum change (CLW_DM) and the maxima of
//! |dv|, |v| and the force scale

template <typename SA, typename SH>
KOKKOS_INLINE_FUNCTION
static void VelocityCell(const SA &x, const SH &xh,
                         const DvceArray5D<Real> &uh,
                         const int fref, const DvceArray5D<Real> &fr,
                         const DvceArray4D<Real> &aref, const bool cap,
                         const DvceArray5D<Real> &op, const Real arad_, const Real efl,
                         const int m, const int k, const int j, const int i,
                         Real &dv_max, Real &v_max, Real &fv_max) {
  const Real d = uh(m,IDN,k,j,i);
  Real v2 = 0.0, dmv[3], mg[3], pg[3], rf[3];
  CellMomentumChange(xh, CLW_EK, m, k, j, i, dmv, mg);
  FaceFrameGasMomentum(x, uh, m, k, j, i, pg);
  RefForce(x, fref, fr, aref, d, m, k, j, i, rf);
  // every component: the write-back gives the gas all three of the cell F rows' dm
  Real dn[3];
  for (int dir = 0; dir < 3; ++dir) {
    const Real mag = mg[dir];
    Real dm = dmv[dir];
    v_max = fmax(v_max, mag/d);   // |v| floor: size of the stage's force terms
    // force_reference = clean: the first coupled solve's force is the reference,
    // withheld from the gas (as wb_arad's)
    if (cap) fr(m,dir,k,j,i) = dm/x.h;
    if (fref != VET_FREF_NONE) dm -= cap ? dm : x.h*rf[dir];
    if (x.vzero) dm = 0.0;
    dn[dir] = dm;
    // force scale relative to E in the stress (E floored at 1e-12 x the global max E:
    // a cell with E << E_old or << kP a T^4 must not set the round-off level)
    const Real e = fmax(fabs(x.w(m,CLW_EK,k,j,i)), efl), hc = x.h*x.c;
    fv_max = fmax(fv_max, mag/d*(2.0 + (e*hc*op(m,VET_OP_E,k,j,i) + fabs(x.w(m,
             CLW_EO,k,j,i)) + hc*op(m,VET_OP_P,k,j,i)*arad_*SQR(SQR(x.w(m,CLW_T,k,j,
             i))))/e));
  }
  // the gas velocity eliminated from the cell F rows exactly: the
  // rows' dm(v) = dmv - G P A (v - v_k), A = da/dv ~ 1 + D (cs: P CsDragDir), so
  // rho v = p + dm(v) is the 3x3 local solve (d + G P A) dv = dm - dm_k; the stiff drag
  // at any R in one pass
  const Real gs = (cap || x.vzero) ? 0.0 : DragSlope(xh, CLW_EK, m, k, j, i);
  if (gs > 0.0) {
    Real a[3][3], r[3], u[3], y = 1.0;   // (A = da/dv of AdvectCoeff, to beta^2)
    for (int b = 0; b < 3; ++b) {
      u[b] = x.w(m,CLW_BT+b,k,j,i);
      y -= u[b]*x.w(m,CLW_A1+b,k,j,i)/x.c;
    }
    for (int c = 0; c < 3; ++c) {   // (column c: G P A e_c + d e_c)
      Real pa[3];
      const Real uc = 2.0*x.w(m,CLW_A1+c,k,j,i)/x.c;
      for (int b = 0; b < 3; ++b) {
        pa[b] = ((b == c) ? y : 0.0) + DiagD(xh, b, c, m, k, j, i) - u[b]*uc;
      }
      if (xh.cub) CsDragDir(xh, m, k, j, i, pa);
      for (int b = 0; b < 3; ++b) a[b][c] = gs*pa[b] + ((b == c) ? d : 0.0);
      r[c] = dn[c] - x.w(m,CLW_DM+c,k,j,i);
    }
    const Real c0 = a[1][1]*a[2][2] - a[1][2]*a[2][1], c1 = a[1][2]*a[2][0] -
                    a[1][0]*a[2][2], c2 = a[1][0]*a[2][1] - a[1][1]*a[2][0];
    const Real id = d/(a[0][0]*c0 + a[0][1]*c1 + a[0][2]*c2);   // (d det^-1, Cramer)
    const Real s[3] = {
        id*(r[0]*c0 + r[1]*(a[0][2]*a[2][1] - a[0][1]*a[2][2]) +
            r[2]*(a[0][1]*a[1][2] - a[0][2]*a[1][1])),
        id*(r[0]*c1 + r[1]*(a[0][0]*a[2][2] - a[0][2]*a[2][0]) +
            r[2]*(a[0][2]*a[1][0] - a[0][0]*a[1][2])),
        id*(r[0]*c2 + r[1]*(a[0][1]*a[2][0] - a[0][0]*a[2][1]) +
            r[2]*(a[0][0]*a[1][1] - a[0][1]*a[1][0]))};
    for (int b = 0; b < 3; ++b) dn[b] = x.w(m,CLW_DM+b,k,j,i) + s[b];
  }
  for (int dir = 0; dir < 3; ++dir) {
    const Real dm = dn[dir];
    dv_max = fmax(dv_max, NanInf(fabs(dm - x.w(m,CLW_DM+dir,k,j,i))/d, dm, 0.0));
    x.w(m,CLW_DM+dir,k,j,i) = dm;
    v2 += SQR((pg[dir] + dm)/d);
  }
  v_max = fmax(v_max, std::sqrt(v2));
}

//----------------------------------------------------------------------------------------
//! \fn void VelocityCells
//! \brief VelocityUpdate's reduction over the cells, the args' type a template argument
//! (CaseArgs' one case or the general one); q: the maxima of the star's cells and of the
//! floor gas (rho < frho)

template <typename SA, typename SH>
static void VelocityCells(const SA *px, const SH *pxh, const DvceArray5D<Real> &uh,
                          const int fref, const DvceArray5D<Real> &fr,
                          const DvceArray4D<Real> &aref, const bool cap,
                          const DvceArray5D<Real> &op, const Real arad_, const Real efl,
                          const Real frho, const bool ml, const DvceArray2D<int> &mfi,
                          const int nmb, const int nx1, const int nji, const int nkji,
                          Real q[6]) {
  auto u = uh, f = fr, o = op;   // (the lambda's own views)
  auto ar = aref;
  auto mf = mfi;
  AthReduce("cln_velocity", SolveRpLb2(DevExeSpace(), 0, nmb*nkji),
  KOKKOS_LAMBDA(const int idx, Real &dv_max, Real &v_max, Real &fv_max, Real &dv_f,
                Real &v_f, Real &fv_f) {
    const SA &x = *px;   // device memory
    const SH &xh = *pxh;
    const int m = idx/nkji, k = (idx%nkji)/nji + x.ks, j = (idx%nji)/nx1 + x.js;
    const int i = idx%nx1 + x.is;
    const bool fc = u(m,IDN,k,j,i) < frho;
    Real dz = 0.0;
    const bool mg = ml && mf(m,i) > 1;
    VelocityCell(x, xh, u, fref, f, ar, cap, o, arad_, efl, m, k, j, i,
                 mg ? dz : (fc ? dv_f : dv_max), fc ? v_f : v_max, fc ? fv_f : fv_max);
  }, Kokkos::Max<Real>(q[0]), Kokkos::Max<Real>(q[1]), Kokkos::Max<Real>(q[2]),
     Kokkos::Max<Real>(q[3]), Kokkos::Max<Real>(q[4]), Kokkos::Max<Real>(q[5]));
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::MlatSolve
//! \brief true where the solve takes each merged lateral group (<hydro>/merge_lat) as ONE
//! cell: with P the volume mean over a group it solves P A P E = P B (MlatMean of B, of
//! A x and of M^-1 x, so E is uniform in a group: nothing crosses its inner faces and the
//! outer ones are summed), and the gas rows of a group get one heating, one
//! T and one momentum change (the hydro's group value).  The average after the solve then
//! finds round-off only, and the stage's slopes are the merged system's.

bool RadiationVet::MlatSolve() const {
  hydro::Hydro *ph = pmy_pack->phydro;
  if (ph == nullptr || ph->pmlat == nullptr || !ph->pmlat->on || !ph->pmlat->one) {
    return false;
  }
  ph->pmlat->Build();
  return ph->pmlat->imax_loc >= 0;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::MlatMean
//! \brief a(m,n,k,j,i) of every merged group to its volume mean, in a fixed order

void RadiationVet::MlatMean(const DvceArray5D<Real> &a, const int n) {
  if (!MlatSolve()) return;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int js = id.js, ks = id.ks;
  auto fi = pmy_pack->phydro->pmlat->fi;
  auto vol = pmy_pack->pcoord->volume;
  auto q = a;
  par_for("cln_mlmean", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, ks, id.ke, js,
          id.je, id.is, pmy_pack->phydro->pmlat->imax_loc,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const int f = fi(m,i);
    if (f <= 1 || (j - js) % f != 0 || (k - ks) % f != 0) return;
    Real v = 0.0, s = 0.0;
    for (int kk = k; kk < k + f; ++kk) {
      for (int jj = j; jj < j + f; ++jj) {
        v += vol(m,kk,jj,i);
        s += vol(m,kk,jj,i)*q(m,n,kk,jj,i);
      }
    }
    s /= v;
    for (int kk = k; kk < k + f; ++kk) {
      for (int jj = j; jj < j + f; ++jj) q(m,n,kk,jj,i) = s;
    }
  });
}

void RadiationVet::MlatMean(const int slot) {
  if (MlatSolve()) MlatMean(cln_w.Arr(slot), cln_w.Idx(slot));
}

//----------------------------------------------------------------------------------------
//! \fn Real RadiationVet::MlatMomentum
//! \brief the iterate's momentum change (CLW_DM) of every merged group as the hydro
//! merges it (MergeLat::Average's velocity modes; rho is uniform in a group); returns its
//! largest change |dv| from old (this rank)

Real RadiationVet::MlatMomentum(const DvceArray5D<Real> &old) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, il = id.is;
  const int iu = pmy_pack->phydro->pmlat->imax_loc;
  auto uh = FluidRef::Get(pmy_pack).u0;
  auto q = ScratchView<DvceArray5D<Real>>("cln_mlq", nmb, 4, uh.extent_int(2),
                                          uh.extent_int(3), uh.extent_int(4));
  SolveArgs x = MakeArgs();
  const SolveArgs *px = DevArgs(x, 0);
  auto fi = pmy_pack->phydro->pmlat->fi;
  par_for("cln_mlm0", DevExeSpace(), 0, nmb - 1, id.ks, id.ke, id.js, id.je, il, iu,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SolveArgs &x = *px;
    Real dy[3], dh[3];
    for (int n = 0; n < 3; ++n) dy[n] = dh[n] = x.w(m,CLW_DM+n,k,j,i);
    if (x.cub) {
      ToHydroFrame(x, m, k, j, i, dy);
      GasChange(x, m, k, j, i, dy, dh);
    }
    q(m,IDN,k,j,i) = 1.0;
    for (int n = 0; n < 3; ++n) q(m,IM1+n,k,j,i) = dh[n];
  });
  DvceArray4D<Real> nophi;
  pmy_pack->phydro->pmlat->Average(q, VET_NVAR, VET_NVAR, 1, nophi, false);
  Real dv = 0.0;
  const int nj = id.nx2, nk = id.nx3, ni = iu - il + 1, js = id.js, ks = id.ks;
  Kokkos::parallel_reduce("cln_mlm1", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          nmb*nk*nj*ni),
  KOKKOS_LAMBDA(const int idx, Real &mx) {
    const SolveArgs &x = *px;
    const int m = idx/(nk*nj*ni), k = ks + (idx/(nj*ni)) % nk, j = js + (idx/ni) % nj;
    const int i = il + idx % ni;
    if (fi(m,i) <= 1) return;
    Real p[3];
    FaceFrameGasMomentum(x, q, m, k, j, i, p);
    for (int n = 0; n < 3; ++n) {
      x.w(m,CLW_DM+n,k,j,i) = p[n];
      mx = fmax(mx, fabs(p[n] - old(m,n,k,j,i))/uh(m,IDN,k,j,i));
    }
  }, Kokkos::Max<Real>(dv));
  return dv;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::MlatSlopes
//! \brief a stage's slopes (VET_T2_*: E, the gas's momenta and energy) of every merged
//! group as its group values: the next stage starts from the group's increments (the
//! solve's old gas, OldVector, is not averaged after they are added)

void RadiationVet::MlatSlopes(const DvceArray5D<Real> &sl) {
  if (!MlatSolve()) return;
  MlatMean(sl, VET_T2_E);
  MlatMean(sl, VET_T2_EN);
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, iu = pmy_pack->phydro->pmlat->imax_loc;
  auto q = ScratchView<DvceArray5D<Real>>("cln_mlq", nmb, 4, sl.extent_int(2),
                                          sl.extent_int(3), sl.extent_int(4));
  auto k1 = sl;
  par_for("cln_mls0", DevExeSpace(), 0, nmb - 1, id.ks, id.ke, id.js, id.je, id.is, iu,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    q(m,0,k,j,i) = 1.0;
    for (int n = 0; n < 3; ++n) q(m,1+n,k,j,i) = k1(m,VET_T2_M1+n,k,j,i);
  });
  DvceArray4D<Real> nophi;
  pmy_pack->phydro->pmlat->Average(q, VET_NVAR, VET_NVAR, 1, nophi, false);
  auto fi = pmy_pack->phydro->pmlat->fi;
  par_for("cln_mls1", DevExeSpace(), 0, nmb - 1, id.ks, id.ke, id.js, id.je, id.is, iu,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    if (fi(m,i) <= 1) return;
    for (int n = 0; n < 3; ++n) k1(m,VET_T2_M1+n,k,j,i) = q(m,1+n,k,j,i);
  });
}

//----------------------------------------------------------------------------------------
//! \fn Real RadiationVet::VelocityUpdate
//! \brief momentum change of the new iterate less force_reference's reference force, and
//! the new velocity's advective coefficients.  Returns max |dv| over max |v|.

Real RadiationVet::VelocityUpdate() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, js = indcs.js, ks = indcs.ks;
  int nx1 = indcs.nx1, nx2 = indcs.nx2, nx3 = indcs.nx3;
  int nmb = pmy_pack->nmb_thispack;
  const int nkji = nx3*nx2*nx1, nji = nx2*nx1;
  CsLateralStress(CLW_EK);   // E_k's ghosts: NewtonUpdate
  SolveArgs x = MakeArgs(), xh = x;
  xh.hi = true;
  // the cell F rows of E_k, so the gas momentum of the iterate takes their
  // h chi_T (F - a E_k)/c, not the last write-back's F
  HrCellFlux(CLW_EK, false);
  FluidRef fl = FluidRef::Get(pmy_pack);
  auto uh = fl.u0;
  auto op = opac;
  const Real arad_ = arad, efl = cln_efl;   // (this pass's NewtonUpdate)
  const int fref = FrefKind();
  const bool cap = (fref == VET_FREF_CLEAN) && !cln_fref_set && !cln_vzero;
  auto fr = cln_fref;
  auto aref = arad_ref;

  // floor gas (rho < floorcap_rho) against its own |v| max, the rest against theirs: the
  // floor's fast gas does not loosen the star's test (no floorcap: unchanged)
  Real dvmax = 0.0, vmax = 0.0, fvmax = 0.0, dvf = 0.0, vf = 0.0, fvf = 0.0;
  // (a merged group's change: of its group value, MlatMomentum)
  const bool ml = MlatSolve();
  auto mfi = ml ? pmy_pack->phydro->pmlat->fi : DvceArray2D<int>();
  DvceArray5D<Real> dmo;
  if (ml) {
    // (3 slots of the write-back's)
    dmo = ScratchView<DvceArray5D<Real>>("cln_mlb", nmb, 7, uh.extent_int(2),
                                         uh.extent_int(3), uh.extent_int(4));
    auto w = cln_w;
    SolveFor("cln_mldm0", nmb - 1, ks, ks+nx3-1, js, js+nx2-1, is, is+nx1-1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      for (int n = 0; n < 3; ++n) dmo(m,n,k,j,i) = w(m,CLW_DM+n,k,j,i);
    });
  }
  const Real frho = fcap_rho;
  const SolveArgs *px = DevArgs(x, 0), *pxh = DevArgs(xh, 1);
  Real q[6];
  auto cells = [&](const auto *pa, const auto *ph) {
    VelocityCells(pa, ph, uh, fref, fr, aref, cap, op, arad_, efl, frho, ml, mfi, nmb,
                  nx1, nji, nkji, q);
  };
  WithCase(x, [&](auto c) {cells(c.As(px), c.template As<4>(pxh));});
  dvmax = q[0], vmax = q[1], fvmax = q[2], dvf = q[3], vf = q[4], fvf = q[5];
  if (ml) dvmax = fmax(dvmax, MlatMomentum(dmo));
  ReduceMax(dvmax, vmax, fvmax);
  ReduceMax(dvf, vf, fvf);
  AdvectiveCoefficients();
  vmax = fmax(vmax, 1.0e-300);
  vf = fmax(vf, 1.0e-300);
  cln_fv = std::numeric_limits<Real>::epsilon()*fmax(fvmax/vmax, fvf/vf);
  return fmax(dvmax/vmax, dvf/vf);
}

}  // namespace radvet
