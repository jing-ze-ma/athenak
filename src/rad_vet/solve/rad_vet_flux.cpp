//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_flux.cpp
//! \brief the fluxes of a given E: the cell F rows (HrCellFlux), the face energy flux
//! (HrFaceF), the energy and momentum books (HrBooks).
//!
//!  called from: rad_vet_update.cpp, rad_vet_tasks.cpp (HrBooks), rad_vet_gas.cpp
//!  (FluxConeBook), rad_vet_newton.cpp (HrCellFlux)
//!  calls into: rad_vet_flux_rows.cpp, rad_vet_init.cpp (DevArgs),
//!  rad_vet_flux_faces.cpp (HrFaceFDir), rad_vet_bvals.cpp (GhostFill) and others

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <type_traits>
#include <utility>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/grid/rad_vet_reduce.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/solve/rad_vet_flux.hpp"
#include "rad_vet/solve/rad_vet_flux_rows.hpp"
#include "rad_vet/rad_vet_phase.hpp"
#include "utils/p_ledger.hpp"
#include "utils/repro_sum.hpp"
#include "utils/scratch_view.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void HrPiLayerFaces
//! \brief HrCellFlux's x1 face momentum fluxes of a layered mesh into pf (sph: slot 2
//! times sin(x2v), cs: slot 3 the torque), before FixFlux.  On CaseArgs where they apply:
//! with the args' switches at run time the kernel is 20 times slower

template <typename SA>
static void HrPiLayerFaces(const SA *px, const int e, const DvceArray5D<Real> &pf,
                           const HrFaceGrid &g) {
  auto pf_ = pf;
  const int nl = g.is + g.n1;
  SolveFor("cln_hrpf", g.nmb1, g.ks, g.ks+g.n3-1, g.js, g.js+g.n2-1, g.is, nl,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SA &x = *px;   // in device memory: no per-thread copy
    const int s = (i == nl) ? 1 : 0;   // (the last face from its own cell)
    Real p[3];
    HrPi3(x, e, 0, m, k, j, i - s, s, p);
    for (int c = 0; c < 3; ++c) pf_(m,c,k,j,i) = p[c];
    if (x.sph) pf_(m,2,k,j,i) *= x.tg(m,2,j);
    if (!x.cub) return;
    Real sv[3], sa;
    CsFaceS(x, 0, m, k, j, i - s, s, sv, sa);
    pf_(m,3,k,j,i) = x.x1f(m,i)*(sv[0]*pf_(m,1,k,j,i) - sv[1]*pf_(m,0,k,j,i))/sa;
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrCellFlux
//! \brief the qd LO: with E = work vector e, the cell F of
//! every cell from its backward-Euler row
//!   (F - F^n)/(c^2 h) + div Pi + chi_T (F - a E)/c = beta (kP a T^4 - kE E)
//! with the faces' momentum fluxes Pi (HrPi), so the momentum is exact; spherical polar:
//! the levers and curvature of HrLever, HrCurv.  sdirk2: F^n is the stage's old vector
//! (u0 + t2inc, channels VET_T2_F1 + c), the stage slope K = (F - F^n)/h.
//! The F_phi a cell takes off its row (cs: the thin share) moves L_z R V dF (1/c^2 +
//! h chi_T/c).  No L_z goes back to the gas or the rings: the L_z ledger (LzBook, the
//! write-back's dlz) holds the thin share's and flux_cone's; HRFLUX's "L_z to the rings"
//! (verbose) is the thin share's sum (measured). F_phi is bounded by flux_cone.
//! diag = false (VelocityUpdate's per-pass rows): the same rows without the printed
//! momentum sums (no reduction, no print)

void RadiationVet::HrCellFlux(const int e, const bool diag) {
  if (cln_loc == CLN_FLD) {   // (no flux equation)
    LimiterFlux(e);
    ConeCells(e, diag);
    return;
  }
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  SolveArgs x = MakeArgs();
  auto u0_ = u0;
  const Real q = 1.0/(c_light*c_light*dt_sub), h = dt_sub;
  const bool stg = (t2_solve == VET_T2S_STAGE1 || t2_solve == VET_T2S_STAGE2);
  const bool slopes = (t2_solve != VET_T2S_NONE);
  auto inc = t2inc;
  auto kk = (t2_solve == VET_T2S_STAGE1) ? t2k2 : t2k1;
  // (sph: the radial momentum the thin share adds, V dF (1/c^2 + h chi/c), signed and
  // absolute sums, and its L_z rate: printed with verbose > 0, else not summed)
  const int is = indcs.is, js = indcs.js, ks = indcs.ks, n1 = indcs.nx1, n2 = indcs.nx2;
  const int n3 = indcs.nx3;
  Real dp[3] = {0.0, 0.0, 0.0};
  const bool prt = diag && (x.sph || x.cub) && cln_verbose > 0;   // (dp: printed only)
  // (layered mesh: each x1 face's momentum flux once, a coarse interface face's the sum
  // of its fine sub-faces' (LayerBV::FixFlux, as LayerMatch the energy flux's), so the
  // rows' momentum telescopes across a 2:1 interface; L_z too: the torque is summed, with
  // the rows' own arms (sph: slot 2 times sin(x2v), cs: slot 3), not the hydro's)
  const bool lay = pmy_pack->pmesh->layered;
  auto pf = lay ? ScratchView<DvceArray5D<Real>>("cln_hrpf", nmb1 + 1, 3 + x.cub,
                              u0.extent_int(2), u0.extent_int(3), u0.extent_int(4))
                        : DvceArray5D<Real>();
  const SolveArgs *px = DevArgs(x, 0);
  if (lay) {
    const HrFaceGrid g{nmb1, is, js, ks, n1, n2, n3};
    WithCase(x, [&](auto c) {HrPiLayerFaces(c.As(px), e, pf, g);});
    pmy_pack->pmesh->play->FixFlux(pf);
  }
  // (each face's three HrPi once, in a kernel per direction, read by the rows of both its
  // cells: with six faces inline the rows' kernel would be too large to run fast)
  const int sx = 3*x.nf, npq = sx + x.bkff;   // (sx: FaceFlux of x1 faces)
  auto pq = (npq > 0) ? ScratchView<DvceArray5D<Real>>("cln_hrpq", nmb1 + 1, npq,
                              u0.extent_int(2), u0.extent_int(3), u0.extent_int(4))
                      : DvceArray5D<Real>();
  if (x.bkff) {
    const HrFaceGrid g{nmb1, is, js, ks, n1, n2, n3};
    WithCase(x, [&](auto c) {HrFluxX1Faces(c.As(px), e, pq, sx, g);});
  }
  {   // (one kernel per direction, n a template argument: HrPiFacesDir)
    const HrFaceGrid g{nmb1, is, js, ks, n1, n2, n3};
    WithCase(x, [&](auto c) {
      if (!lay) HrPiFacesDir<0>(c.As(px), e, pq, g);
      if (x.nf > 1) HrPiFacesDir<1>(c.As(px), e, pq, g);
      if (x.nf > 2) HrPiFacesDir<2>(c.As(px), e, pq, g);
    });
  }
  const int nt = (nmb1 + 1)*n3*n2*n1;
  auto rows = [&](const auto &xa) {
    using SA = std::decay_t<decltype(xa)>;
    HrRow<SA> row{xa, e, is, js, ks, n1, n2, n3, q, h, stg, slopes, u0_, inc,
                  kk, pf, pq};
    row.fx = sx;
    HrRowRun(row, nt, prt, dp);
  };
  WithCase(x, [&](auto c) {rows(*c.As(&x));});
  ConeCells(e, diag);
  if (!prt) return;
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, dp, 3, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
  if (global_variable::my_rank == 0) {
    std::printf("HRFLUX thin share cycle %d radial momentum added %.6e |.| %.6e (h %.6e)"
                " L_z to the rings %.6e\n",
                pmy_pack->pmesh->ncycle, dp[0], dp[1], h, dp[2]);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ConeCells
//! \brief HrCellFlux's last step: flux_cone on its cell F of E = work vector e

void RadiationVet::ConeCells(const int e, const bool diag) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  const int is = indcs.is, js = indcs.js, ks = indcs.ks, n1 = indcs.nx1, n2 = indcs.nx2;
  const int n3 = indcs.nx3;
  const SolveArgs x = MakeArgs();
  const Real q = 1.0/(c_light*c_light*dt_sub), h = dt_sub;
  const bool slopes = (t2_solve != VET_T2S_NONE);
  auto kk = (t2_solve == VET_T2S_STAGE1) ? t2k2 : t2k1;
  // flux_cone: |F| <= c E (E of work vector e), F scaled towards 0 as the old trunk's
  // faces were, so the gas's drag is that of a realisable flux.  The momentum cut, V
  // dF/c^2 and the gas's drag by dF (CellDrag), is booked (FluxConeBook); its L_z (sph,
  // cs) by the write-back's L_z ledger (dlz: the cell's F_phi after the cut)
  auto fx = diag ? ScratchView<DvceArray5D<Real>>("cln_fcx", nmb1 + 1, 3, n3, n2, n1)
                 : DvceArray5D<Real>();
  par_for("cln_fcone", DevExeSpace(), 0, nmb1, ks, ks + n3 - 1, js, js + n2 - 1, is,
          is + n1 - 1, KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    Real d[3];
    const bool cut = FluxConeCut(x.c*x.w(m,e,k,j,i), x.fcell(m,0,k,j,i),
                                 x.fcell(m,1,k,j,i), x.fcell(m,2,k,j,i), d);
    Real dg[3] = {0.0, 0.0, 0.0};   // (the gas's share of the cut, CellDrag)
    if (diag && cut) CellDrag(x, m, k, j, i, d, dg);
    const Real v = CellVolume(x, m, k, j, i);
    for (int c = 0; c < 3; ++c) {
      if (diag) fx(m,c,k-ks,j-js,i-is) = v*(h*q*d[c] + dg[c]);
      if (cut) x.fcell(m,c,k,j,i) -= d[c];
    }
    if (!cut) return;
    ToHydroFrame(x, m, k, j, i, d);
    for (int c = 0; c < 3 && slopes; ++c) kk(m,VET_T2_F1+c,k,j,i) -= d[c]/h;
  });
  if (diag) FluxConeBook(fx, true);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::SlipOwnTime
//! \brief the step's F with the mass flux's slip of its own time.  sdirk2's stage 2 holds
//! the slip s1 + (s2 - s1)/(2 g) (FaceSlip): with stage 1's s1 the step's E and gas then
//! see (s1 + s2)/2, but it is the slip of t^n + 1.71 dt.  Where a cell's thin share takes
//! its F from its faces' energy fluxes (HrRow: x1 faces under x.bkff, MeanOfFaces),
//! F(t^{n+1}) had the light carried by it: first order in time.  After the write-back
//! (the gas has its force): F less the thin share's part of what the stage's slip beyond
//! s2 carries, E (CarryShare) and P v (FaceCross's slip part; no seam: x1 faces on cs),
//! of the lines' share the light emitted in the half cells, S/3 (LcFaceLevel's slip). 0
//! < w < 1: the row is an equation in time, F' = -L F + l T, and the stages' held slips
//! are right in its sum.  For T linear in time F is ahead by dt g (.5-g) y/(1+g^2 y),
//! y = L dt, times T': per step, T's part of stage 2 times g y/(1 + g y) removes it.
//! Without that second factor the change would add up over the steps through F^n (first
//! order in time); w = 1: both are 1

void RadiationVet::SlipOwnTime() {
  const SolveArgs x = MakeArgs();
  if (t2_solve != VET_T2S_STAGE2 || !x.slp || cln_loc) return;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nc = (x.cub || !x.rfl) ? 1 : x.nf;
  const Real q = 1.0/(c_light*c_light*dt_sub);
  const bool lvl = lc_lvl > 0;
  auto o = ScratchView<DvceArray5D<Real>>("cln_slipo", cln_slip.extent_int(0),
               3, cln_slip.extent_int(2), cln_slip.extent_int(3),
               cln_slip.extent_int(4));
  auto u0_ = u0;
  const SolveArgs *px = DevArgs(x, 0);
  SolveFor("cln_slipown", pmy_pack->nmb_thispack - 1, id.ks, id.ke, id.js, id.je, id.is,
  id.ie, KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SolveArgs &x = *px;
    Real sx, d[3] = {0.0, 0.0, 0.0}, kr[3] = {1.0, 1.0, 1.0};
    const Real w = CellThinW(x, m, k, j, i, sx);
    if (w == 0.0) return;
    const bool kd = KdRow(x, m, k, j, i, kr);
    for (int c = 0; c < nc; ++c) {
      bool r[2];
      const bool wall = MeanOfFaces(x, c, m, k, j, i, r[0], r[1]);
      if (!wall && !(x.bkff && c == 0)) continue;
      Real a[2] = {0.5, 0.5}, f[2] = {0.0, 0.0};
      for (int s = 0; s < 2; ++s) {
        const int kf = k + s*(c == 2), jf = j + s*(c == 1), l = i + s*(c == 0);
        if (!wall) a[s] = x.cub ? x.ae0(m,k,j,l) : x.area[0](m,k,j,l);
        if (IsBoundaryFace(x, c, m, kf, jf, l)) continue;   // (carries no slip)
        auto e = [&](const int b) {
          return x.w(m,CLW_EK,kf+b*(c == 2),jf+b*(c == 1),l+b*(c == 0));
        };
        Real ul, ur, gl;
        FaceAdvect(x, c, m, kf, jf, l, ul, ur, gl);
        const Real em = gl*e(-1) + (1.0 - gl)*e(0), wf = FaceW(x, c, m, kf, jf, l);
        const Real ee = CarriedE(x, c, m, kf, jf, l, gl*ul + (1.0 - gl)*ur, em, e);
        Real n[3] = {0.0, 0.0, 0.0}, sa = 0.0;   // (the face normal)
        n[c] = 1.0;
        if (x.cub) {
          CsFaceS(x, c, m, kf, jf, l - 1, 1, n, sa);
          const Real sn = sqrt(n[0]*n[0] + n[1]*n[1] + n[2]*n[2]);
          for (int b = 0; b < 3; ++b) n[b] = (sn > 0.0) ? n[b]/sn : 0.0;
        }
        Real pl = 0.0, pr = 0.0;   // (the two sides' stress along it, per E)
        for (int b = 0; b < 3; ++b) {
          pl += x.fc[c](m,CLF_SG+b,kf,jf,l)*n[b];
          pr += x.fc[c](m,CLF_SG+3+b,kf,jf,l)*n[b];
        }
        const Real pf = pl*e(-1) + pr*e(0);
        f[s] = (CarryShare(x, c, m, kf, jf, l, wf)*ee +
                CarryShare(x, c, m, kf, jf, l, wf, true)*pf)*o(m,c,kf,jf,l);
        if (lvl && wf > 0.0) {   // (LcFaceLevel's S per J, here per the E that took it)
          const Real sl = x.cs(m,x.sfs,kf-(c == 2),jf-(c == 1),l-(c == 0));
          const Real sm = fmax(sl, 0.0)*e(-1) + fmax(x.cs(m,x.sfs,kf,jf,l), 0.0)*e(0);
          f[s] += wf*x.fc[c](m,CLF_GC,kf,jf,l)*sm/6.0*o(m,c,kf,jf,l);
        }
      }
      d[c] = (a[0]*f[0] + a[1]*f[1])/(a[0] + a[1]);
      if (w < 1.0) {   // (T's weight in HrRow's blend times the row's own rate's)
        const Real ct = x.op(m,VET_OP_T,k,j,i)/x.c*(kd ? kr[c] : 1.0);
        const Real dd = (1.0 - w)*(q + ct) + w*sx;
        d[c] *= w*sx/dd*((1.0 - w)*ct + w*sx)/dd;
      }
    }
    if (x.cub) {
      Real r[3][3];
      CsFrame(x, m, k, j, i, r);
      for (int c = 2; c >= 0; --c) d[c] = d[0]*r[0][c];
      ToHydroFrame(x, m, k, j, i, d);
    }
    for (int c = 0; c < 3; ++c) u0_(m,VET_F1+c,k,j,i) -= d[c];
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FluxConeBook
//! \brief flux_cone's cut momentum fx (cells from 0; Cartesian on cs, else the rows'
//! components): cln_fcb its sums as HrBooks' components (wb: a write-back's), cln_fcn the
//! run's cells cut and signed sums (ImplicitReport), p_ledger's class cut; nothing to sum
//! where no cell is cut

void RadiationVet::FluxConeBook(const DvceArray5D<Real> &fx, const bool wb) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, js = id.js, ks = id.ks;
  const int nc = pmy_pack->nmb_thispack*id.nx3*id.nx2*id.nx1;
  const int n1 = id.nx1, n2 = id.nx2, n3 = id.nx3;
  Real n = 0.0;
  Kokkos::parallel_reduce("cln_fconn", Kokkos::RangePolicy<>(DevExeSpace(), 0, nc),
  KOKKOS_LAMBDA(const int t, Real &a) {
    const int i = t % n1, j = (t/n1) % n2, k = (t/(n1*n2)) % n3, m = t/(n1*n2*n3);
    if (fx(m,0,k,j,i) != 0.0 || fx(m,1,k,j,i) != 0.0 || fx(m,2,k,j,i) != 0.0) a += 1.0;
  }, n);
  n = GlobalReduce(n, false);
  for (int c = 0; c < 3 && wb; ++c) cln_fcb[c] = 0.0;
  if (cln_insteady) return;   // (the steady start: no step, not counted)
  if (!(n > 0.0)) {   // (the ledger's slope of this stage: 0, not the last cut's)
    if (wb && cln_feedback) {
      p_ledger::Withheld(0, cln_fcb, PSlope(t2_solve), dt_sub, true);
    }
    return;
  }
  SolveArgs x = MakeArgs();
  Real p[4];   // (1: r V F_theta on sph, HrBooks'; 3: V F_theta, p_ledger's)
  for (int b = 0; b < 2; ++b) {
    const auto s = GlobalSums(pmy_pack, "cln_fconb", 2,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &s0,
                  Real &s1) {
      const int kr = k - ks, jr = j - js, ir = i - is;
      s0 += fx(m,2*b,kr,jr,ir);
      s1 += fx(m,1,kr,jr,ir)*((b == 0 && x.sph) ? x.x1v(m,i) : 1.0);
    });
    p[2*b] = s[0];
    p[2*b+1] = s[1];
  }
  for (int c = 0; c < 3 && wb; ++c) cln_fcb[c] = p[c];
  cln_fcn[0] += n;
  for (int c = 0; c < 3; ++c) cln_fcn[1+c] += p[c];
  if (p_ledger::on && cln_feedback) {
    Real a[3] = {p[0], p[3], p[2]};
    if (x.cub) {   // (P_r only)
      a[0] = GlobalSums(pmy_pack, "cln_fconr", 1,
      KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &s, Real &) {
        for (int c = 0; c < 3; ++c) s += x.g.At<CLG_R>(m,c,k,j,i)*fx(m,c,k-ks,j-js,i-is);
      })[0];
      a[1] = a[2] = 0.0;
    }
    if (wb) {
      p_ledger::Withheld(0, a, PSlope(t2_solve), dt_sub, true);
    } else {
      p_ledger::ConeState(a, t2_solve == VET_T2S_STAGE1);
    }
  }
  if (cln_verbose > 0 && global_variable::my_rank == 0) {
    std::printf("CLEAN FCONE cycle %d t2s %d%s cells %.0f momentum cut %.6e %.6e %.6e\n",
                pmy_pack->pmesh->ncycle, t2_solve, wb ? "" : " state", n, p[0], p[1],
                p[2]);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrFaceF
//! \brief at WriteBack: each face's F (CLF_N, WriteBack's f0x) is the energy flux Phi
//! that moved E (CLF_PT; FaceFlux on physical faces), so the energy flux is the momentum
//! F exactly; inner faces keep the telegraph branch's flux (HrBranch) as the next step's
//! memory F_v (CLF_N + 3), a converged solve's only; a sdirk2 stage's also its slope
//! (CLF_KD, CLF_KD + 1), both tied across MeshBlock faces (CsFaceTie).
//! The gas's drag is HrCellFlux's (called before): the rows' with the thin share

void RadiationVet::HrFaceF() {
  // (the memory's donor E_k at a MeshBlock face: its ghosts, as the face tie's owner
  // reads them; an sdirk2 stage's last E_k has none yet)
  GhostFill(cln_w, CLW_EK, 1, 0, cln_edep);
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  SolveArgs x = MakeArgs();
  const SolveArgs xs = x;
  x.xq = -1;   // (the central cross flux, as WriteBack's xc; else F_v has none)
  SolveArgs xz = x;
  xz.wz = true;   // (the telegraph branch, FaceFlux at w = 0)
  const bool dok = cln_dok;
  const int kd = (t2_solve == VET_T2S_NONE) ? 0 :
                 ((t2_solve == VET_T2S_STAGE1) ? CLF_KD + 1 : CLF_KD);
  const SolveArgs *px = DevArgs(x, 0), *pz = DevArgs(xz, 1);
  const HrFaceGrid g{nmb1, id.is, id.js, id.ks, id.nx1, id.nx2, id.nx3};
  hostpump::Poke(30.0);   // (the launches of HrFaceFDir)
  WithCase(xs, [&](auto c) {   // (xs: the solve's args)
    const auto *p = c.template As<2>(px);
    const auto *z = c.template As<3>(pz);
    HrFaceFDir<0>(p, z, g, dok, kd, cln_phir);
    if (x.nf > 1) HrFaceFDir<1>(p, z, g, dok, kd, cln_phir);
    if (x.nf > 2) HrFaceFDir<2>(p, z, g, dok, kd, cln_phir);
  });
  CsFaceTie((kd > 0) ? 2 : 1, CLF_N + 3, kd);
  // (verbose > 0: the force the gas takes this solve, sum V chi_T cln_fcell/c, printed)
  if (cln_verbose == 0) return;
  const int n1 = id.nx1, n2 = id.nx2, n3 = id.nx3, is = id.is, js = id.js, ks = id.ks;
  Real fg[3];
  for (int c = 0; c < 3; ++c) {
    Kokkos::parallel_reduce("cln_hrffg", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            (nmb1 + 1)*n3*n2*n1),
    KOKKOS_LAMBDA(const int t, Real &a) {
      const int i = is + t % n1, j = js + (t/n1) % n2, k = ks + (t/(n1*n2)) % n3;
      const int m = t/(n1*n2*n3);
      a += CellVolume(x, m, k, j, i)*x.op(m,VET_OP_T,k,j,i)*x.fcell(m,c,k,j,i)/x.c;
    }, fg[c]);
  }
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, fg, 3, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
  if (global_variable::my_rank == 0) {
    std::printf("HRFLUX face_f cycle %d gas force %.10e %.10e %.10e\n",
                pmy_pack->pmesh->ncycle, fg[0], fg[1], fg[2]);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrBooks
//! \brief the solve's energy and momentum books (phase 0 before it, 1 after):
//!   res_E = d sum V (E + gas total energy) + h sum_bnd A Phi_out,
//!   res_p = d sum V F/c^2 + sum V dm_gas + h sum_bnd A Pi_out (each component; dm_gas
//!   the gas's share as CellMomentumChange gives it, h chi_T F/c, also for frozen gas;
//!   sph: less h sum V HrCurv, theta as r p_theta and phi as L_z with HrLever's levers;
//!   cs: x, y and L_z),
//! relative to the sums of their magnitudes; printed once per solve (rank 0)

void RadiationVet::HrBooks(const int phase) {
  const radvet::PhaseMark ph_mark("ph:mom_books");
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, nx1 = id.nx1, nx2 = id.nx2, nx3 = id.nx3;
  const int is = id.is, js = id.js, ks = id.ks, nkji = nx3*nx2*nx1;
  SolveArgs x = MakeArgs();
  FluidRef fl = FluidRef::Get(pmy_pack);
  auto uh = fl.u0;
  const bool gas = fl.on;
  auto u0_ = u0;
  const Real ic2 = 1.0/(c_light*c_light), h = dt_sub;
  const bool bnd = (phase == 1);
  const bool stg = (t2_solve == VET_T2S_STAGE1 || t2_solve == VET_T2S_STAGE2);
  auto inc = t2inc;
  // q: 0..3 the state's E and momenta; 4..7 the boundary outflows; 8..11 magnitudes
  // (summed for the printed books only: verbose > 0, every books_every cycles)
  const bool sums = cln_verbose > 0 && pmy_pack->pmesh->ncycle % cln_bookn == 0;
  Real q[12] = {0.0};
  // (one launch: the twelve sums of one pass over the cells, each in its own reducer; a
  // cell's vectors, F and the gas's share, once for all the sums that hold them)
  if (sums) {
    Kokkos::parallel_reduce("cln_hrbooks", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            nmb*nkji),
    KOKKOS_LAMBDA(const int idx, Real &s0, Real &s1, Real &s2, Real &s3, Real &s4,
                  Real &s5, Real &s6, Real &s7, Real &s8, Real &s9, Real &s10,
                  Real &s11) {
      Real *sm[12] = {&s0, &s1, &s2, &s3, &s4, &s5, &s6, &s7, &s8, &s9, &s10, &s11};
      int t = idx;
      const int i = t % nx1 + is;
      t /= nx1;
      const int j = t % nx2 + js;
      t /= nx2;
      const int k = t % nx3 + ks;
      const int m = t/nx3;
      const Real vc = CellVolume(x, m, k, j, i);
      // (a sdirk2 stage's phase 0: its old vector, with the increments t2inc, in 0..3)
      const bool ad = stg && !bnd;
      // (cs: F Cartesian, u0's in the frame of y)
      Real f0[3], f1[3];   // (F of the sums 0..3, of the magnitudes 8..11)
      for (int b = 0; b < 3; ++b) f1[b] = u0_(m,VET_F1+b,k,j,i);
      if (ad) {
        for (int b = 0; b < 3; ++b) {
          f0[b] = u0_(m,VET_F1+b,k,j,i) + inc(m,VET_T2_F1+b,k,j,i);
        }
        ToHydroFrame(x, m, k, j, i, f0, true);
      }
      ToHydroFrame(x, m, k, j, i, f1, true);
      if (!ad) {
        for (int b = 0; b < 3; ++b) f0[b] = f1[b];
      }
      // (cs, c = 3: L_z, (X x F)_z with X the cell centre)
      auto fy = [&](const Real f[3], const int c) {
        return (x.cub && c == 3) ?
               x.x1v(m,i)*(x.g.At<CLG_R>(m,0,k,j,i)*f[1] -
                           x.g.At<CLG_R>(m,1,k,j,i)*f[0]) : f[c-1];
      };
      Real dm[3] = {0.0, 0.0, 0.0}, mg[3];
      // (the gas's share as it takes it: CellMomentumChange)
      if (bnd) CellMomentumChange(x, CLW_X, m, k, j, i, dm, mg);
      for (int c = 0; c < 4; ++c) {
        // (sph: theta as r V F_theta and phi as L_z, r sin(theta) V F_phi: what the rows
        // conserve with HrLever's r-face levers)
        const Real v = vc*((x.sph && c == 3) ? x.x1v(m,i)*x.tg(m,2,j)
                                             : ((x.sph && c == 2) ? x.x1v(m,i) : 1.0));
        const Real ie = ad ? inc(m,VET_T2_E,k,j,i) + inc(m,VET_T2_EN,k,j,i) : 0.0;
        const Real eg = u0_(m,VET_E,k,j,i) + (gas ? uh(m,IEN,k,j,i) : 0.0);
        *sm[c] += v*((c == 0) ? eg + ie : fy(f0, c)*ic2);
        *sm[8+c] += v*fabs((c == 0) ? eg : fy(f1, c)*ic2);
        if (!bnd) continue;   // (phase 0: no outflows)
        if (c > 0) {
          const Real g = (x.cub && c == 3) ?
              x.x1v(m,i)*(x.g.At<CLG_R>(m,0,k,j,i)*dm[1] -
                          x.g.At<CLG_R>(m,1,k,j,i)*dm[0]) : dm[c-1];
          *sm[4+c] += v*g - h*v*HrCurv(x, CLW_X, c - 1, m, k, j, i);
        }
        for (int dir = 0; dir < x.nf; ++dir) {
          const int dk = (dir == 2), dj = (dir == 1), di = (dir == 0);
          for (int s = 0; s < 2; ++s) {
            if (!IsBoundaryFace(x, dir, m, k+s*dk, j+s*dj, i+s*di)) continue;
            // (cs, c = 3: an x1 boundary face's torque per area, r_f (S/|S| x Pi)_z, as
            // HrCellFlux's lever)
            Real sv[3] = {0.0, 0.0, 1.0}, sa = 1.0;
            if (x.cub && c == 3) CsFaceS(x, dir, m, k, j, i, s, sv, sa);
            const Real f = (c == 0) ?
                FaceFlux(x, CLW_X, dir, m, k+s*dk, j+s*dj, i+s*di, true) :
                ((x.cub && c == 3) ? x.x1f(m,i+s)/sa*
                 (sv[0]*HrPi(x, CLW_X, dir, 1, m, k, j, i, s) -
                  sv[1]*HrPi(x, CLW_X, dir, 0, m, k, j, i, s)) :
                 HrPi(x, CLW_X, dir, c - 1, m, k, j, i, s)*
                 HrLever(x, dir, c - 1, m, j, i, s));
            *sm[4+c] += (s ? 1.0 : -1.0)*h*v*DivW(x, dir, m, k, j, i, s)*f;
          }
        }
      }
    }, Kokkos::Sum<Real>(q[0]), Kokkos::Sum<Real>(q[1]), Kokkos::Sum<Real>(q[2]),
       Kokkos::Sum<Real>(q[3]), Kokkos::Sum<Real>(q[4]), Kokkos::Sum<Real>(q[5]),
       Kokkos::Sum<Real>(q[6]), Kokkos::Sum<Real>(q[7]), Kokkos::Sum<Real>(q[8]),
       Kokkos::Sum<Real>(q[9]), Kokkos::Sum<Real>(q[10]), Kokkos::Sum<Real>(q[11]));
  }
  // (flux_cone's cut, rank 0 alone: the gas's share besides CellMomentumChange; sph, cs:
  // its L_z in the L_z ledger)
  for (int c = 0; c < 3 && bnd && global_variable::my_rank == 0; ++c) {
    if (c < 2 || !(x.sph || x.cub)) q[5+c] += cln_fcb[c];
  }
#if MPI_PARALLEL_ENABLED
  if (sums) MPI_Allreduce(MPI_IN_PLACE, q, 12, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
  if (phase == 0) {
    for (int n = 0; n < 4; ++n) {cln_books0[n] = q[n]; cln_books0[4+n] = q[8+n];}
    // (the cell F rows' F, which the passes' gas momentum reads: F^n until HrCellFlux,
    // a restart's and a dt_retry's alike)
    if (cln_fcell.extent_int(0) != nmb) {
      RV_REALLOC(cln_fcell, nmb, 3, u0.extent_int(2), u0.extent_int(3),
                      u0.extent_int(4));
    }
    Kokkos::deep_copy(cln_fcell, Kokkos::subview(u0, Kokkos::ALL,
                                            std::make_pair(VET_F1, VET_F1 + 3),
                                            Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
    if (x.cub) {   // (cs: cln_fcell Cartesian)
      auto hf = cln_fcell;
      par_for("cln_hrf_cs", DevExeSpace(), 0, nmb - 1, ks, id.ke, js, id.je, is, id.ie,
      KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
        Real f[3] = {hf(m,0,k,j,i), hf(m,1,k,j,i), hf(m,2,k,j,i)};
        ToHydroFrame(x, m, k, j, i, f, true);
        for (int b = 0; b < 3; ++b) hf(m,b,k,j,i) = f[b];
      });
    }
    return;
  }
  // ray_fvc: the step's energy against U^n (u1, the gas's u1; t2s 2 or a backward-Euler
  // solve: the step's own change, a closed box's whole books), all ranks
  Real st[3] = {0.0, 0.0, 0.0};
  if (sums) {
    auto u1_ = u1;
    auto g1 = fl.u1;
    const bool fon = fl.on;
    Kokkos::parallel_reduce("cln_hrstep", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            nmb*nkji),
    KOKKOS_LAMBDA(const int idx, Real &a, Real &b, Real &c) {
      int t = idx;
      const int i = t % nx1 + is;
      t /= nx1;
      const int j = t % nx2 + js;
      t /= nx2;
      const int k = t % nx3 + ks;
      const int m = t/nx3;
      const Real v = CellVolume(x, m, k, j, i);
      const Real en = u0_(m,VET_E,k,j,i) + (fon ? uh(m,IEN,k,j,i) : 0.0);
      const Real eo = u1_(m,VET_E,k,j,i) + (fon ? g1(m,IEN,k,j,i) : 0.0);
      a += v*en;
      b += v*eo;
      c += v*(fabs(en) + fabs(eo));
    }, Kokkos::Sum<Real>(st[0]), Kokkos::Sum<Real>(st[1]), Kokkos::Sum<Real>(st[2]));
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, st, 3, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
  }
  if (!sums || global_variable::my_rank != 0) return;
  Real r[4];
  Real sc0 = 1.0;
  for (int c = 0; c < 4; ++c) {
    const Real sc = cln_books0[4+c] + q[8+c] + fabs(q[4+c]);
    r[c] = (q[c] - cln_books0[c] + q[4+c])/((sc > 0.0) ? sc : 1.0);
    if (c == 0) sc0 = (sc > 0.0) ? sc : 1.0;
  }
  std::printf("HRFLUX books cycle %d res_E %.3e res_p %.3e %.3e %.3e\n",
              pmy_pack->pmesh->ncycle, r[0], r[1], r[2], r[3]);
  {
    std::printf("HRFLUX step cycle %d t2s %d step_E %.6e (of sum %.6e)\n",
                pmy_pack->pmesh->ncycle, t2_solve,
                (st[0] - st[1])/((st[2] > 0.0) ? st[2] : 1.0), sc0);
  }
}

}  // namespace radvet
