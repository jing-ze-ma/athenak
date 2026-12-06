//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_flux.cpp
//! \brief the face fluxes F of a given E: one line system per x1 line.
//!
//!  called from: rad_vet_newton.cpp, rad_vet_update.cpp
//!  calls into: rad_vet_bvals.cpp, rad_vet_flux_bounds.cpp, rad_vet_flux_schur.cpp,
//!    rad_vet_flux_seam.cpp, rad_vet_init.cpp

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <type_traits>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/solve/rad_vet_flux.hpp"
#include "utils/p_ledger.hpp"
#include "utils/repro_sum.hpp"
#include "utils/scratch_view.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FluxSolve
//! \brief clean_stag_fsolve: with E of the solution, the face momentum F alone, one
//! unknown per face:
//!   (F - G)/h + c^2 [P_R - P_L]/dx_f = -c chi_f (F - A) (+ beta terms),
//!   P_i = (D E)_i - al_i [F]_i/(2c),  [F]_i the jump of cell i's two faces,
//! al_i = max(A(tau_i)^2, w of its faces) (1 where |F^H| > c E_donor, not with fkin); al
//! = 0 gives F^H.  Lines are tridiagonal (Thomas per MeshBlock line, ends lagged and
//! iterated with the ghost exchange).  CLF_N holds F, CLF_N + 1 the dissipation term
//! (al_R [F]_R - al_L [F]_L)/(2 c dx_f) the gas takes.
//! clean_stag_fkin: the streaming share w_i takes the rays' kinetic upwind flux,
//!   P_i = (1 - w_i) [(D E)_i - al_i [F]_i/(2c)] + w_i (h+_i F_lo + h-_i F_hi)/c,
//! in area form on spherical polar (F r^2 of a beam steady); telescoping, M-matrix
//! (h+ >= 0 >= h-).  Cubed sphere: a line's cell terms are the face family's (FluxLine,
//! CsFamily), area form (A_R P_R - A_L P_L)/V_f; seams iterate (up to 64 sweeps,
//! 1e-14), a shared face takes the lower gid's F (bitwise); lateral stress stays D E.

void RadiationVet::FluxSolve(const int e, const bool tie_now, const bool lat) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  // lat false: the caller's lateral sums are those of e
  if (lat) CsLateralStress(e);
  SolveArgs x = MakeArgs(), xh = x;
  xh.hi = true;
  auto op = opac;
  const FluxLine ln{cln_vf, x.cub};
  const bool fk = cln_fkin, dok = cln_dok, cub = x.cub;
  const bool nd = fk || cscz_on;   // (csc_zones: no dissipation, F = F^H per face)
  const bool nd0 = cscz_on;        // (csc_zones: no streaming share, w = 0)
  const bool rms = cln_rstold && !cln_rmdone && fk && e == CLW_X && dok;
  DvceArray1D<Real> rmc("cln_rmc", 1);
  // (csc_rezone: a face beside a cell that switched at this step's start, the same)
  const Real rzc = (cscz_rz && fk && e == CLW_X && dok) ? pmy_pack->pmesh->ncycle : 0.0;
  const bool fwb = cln_fwb;
  // (fwb off the cubed sphere: F_ray goes out with the line solves' F, one exchange; its
  // own two fills become local copies)
  const bool fwe = fwb && !cub;
  DvceArray5D<Real> fry, fys;
  if (fwe) {
    auto &a = cln_w.s;
    fry = ScratchView<DvceArray5D<Real>>("cln_fwry", nmb1 + 1, x.nf, a.extent_int(2),
                                         a.extent_int(3), a.extent_int(4));
    fys = ScratchView<DvceArray5D<Real>>("cln_fwys", nmb1 + 1, x.nf, a.extent_int(2),
                                         a.extent_int(3), a.extent_int(4));
  }
  // (F slot of direction d, all cells: the lines' F (FluxLine::Cy) or F_ray)
  auto cy = [&](const int d) {
    const int c = FluxLine::Cy(d);
    return Kokkos::subview(cln_w.Arr(c), Kokkos::ALL, cln_w.Idx(c), Kokkos::ALL,
                           Kokkos::ALL, Kokkos::ALL);
  };
  auto slot = [](DvceArray5D<Real> &a, const int d) {
    return Kokkos::subview(a, Kokkos::ALL, d, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL);
  };
  if (fwb && cln_fwbc.extent_int(0) != 6) Kokkos::realloc(cln_fwbc, 6);
  if (fwb) Kokkos::deep_copy(DevExeSpace(), cln_fwbc, 0.0);
  auto fwc = cln_fwbc;
  const bool wbc = e == CLW_X;
  const int kd = (t2_solve == VET_T2S_NONE) ? 0 :
                 ((t2_solve == VET_T2S_STAGE1) ? CLF_KD + 1 : CLF_KD);
  const Real c1lo = cln_c0, c1hi = cln_c1;
  // the x1 lines by PCR on a GPU; on the cubed sphere with fschur, in panel;
  // layout_tile_x1: the Thomas lines of x1 tiles (FluxSchurTile)
  const bool fpcr = (!cub || cln_fschur) && repro::tile_n1 == 0 &&
      !std::is_same_v<DevExeSpace, Kokkos::DefaultHostExecutionSpace>;
  // the F of every direction (CLW_Y, CLW_Z, CLW_S or cln_vf) in one exchange, started
  // after the last direction.  Cubed sphere, one MeshBlock along x1: the x1 family's
  // slots (0..2, 9, 10, 15) have no line across a MeshBlock face: not exchanged
  const int f0 = (cub && pmy_pack->pmesh->nmb_rootx1 == 1 && !pmy_pack->pmesh->multilevel)
                 ? 2 : 0;
  auto yfill = [&](const int part) {
    if (cub) {   // FluxLine reads the faces' own cells, of the face's family (fm)
      GhostFill(cln_vf, 9 + f0, 6 - f0, true, 0, 1, FluxMask(f0));
      return;
    }
    if (x.nf == 3) GhostDefer(cln_w, CLW_S, 1);
    GhostFill(cln_w, CLW_Y, std::min(x.nf, 2), part);
  };
  // three phases (F^H and al; line solves; F), each direction with its own al and F, so
  // each exchange serves all.  clean_stag_fsweeps N: up to N line solves, each with the
  // line ends' F of the last (converging across MeshBlock faces and the periodic wrap);
  // the cubed sphere without clean_stag_fschur iterates its seams (64 by default)
  const int nsw = std::max(cln_fsweeps, 1);
  const bool tie = !cub || cln_fschur;
  const bool fov = !cub && nsw == 1;
  Real fsd = 0.0, fsf = 0.0;
  for (int q = 0; q < (2 + nsw)*x.nf; ++q) {
    const int dir = q%x.nf, ph = std::min(q/x.nf, 1) + (q >= (1 + nsw)*x.nf);
    const int di = (dir == 0), dj = (dir == 1), dk = (dir == 2);
    auto fc = x.fc[dir];
    if (ph == 0) {
      // F^H of every face (CLF_N) and the cell terms of every cell (FluxLine)
      const SolveArgs *px = DevArgs(x, 0), *pxh = DevArgs(xh, 1);
      SolveFor<4, ATHENA_LB_FS0>("cln_fs0", nmb1, ks, ke+dk, js, je+dj, is, ie+di,
      KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
        const SolveArgs &x = *px, &xh = *pxh;   // in device memory: no per-thread copy
        DirCase(dir, [&](auto d) {
          constexpr int n = decltype(d)::value;
          fc(m,CLF_N,k,j,i) = FaceFlux<n>(xh, e, n, m, k, j, i, true);
        });
        fc(m,CLF_PT,k,j,i) = fc(m,CLF_N,k,j,i);   // F^H for FaceDrag (QL is free)
        fc(m,CLF_N+1,k,j,i) = 0.0;
        if (!fk || nd0 || !x.sph || dir == 2 || IsBoundaryFace(x, dir, m, k, j, i)) {
          return;
        }
        // spherical polar: the w share's transverse pressures (but not the normal
        // stress's, q = 4) are the rays' own (CLN_G) where the cell holds their J
        const Real q1 = SphFaceFactor(x, 1, dir, m, k, j, i);
        const Real qn = 2.0*SphFaceFactor(x, 4, dir, m, k, j, i)/q1;
        auto wq = [&](const int q, const int kk, const int jj, const int ii) {
          const Real ec = x.w(m,e,kk,jj,ii);
          const Real rs = SmoothStep(2.5*fmax(ec, 0.0)/
                                     fmax(x.cs(m,CLN_J,kk,jj,ii), 1.0e-300) - 0.25);
          return SmoothStep((x.cs(m,CLN_C1,kk,jj,ii) - c1lo)/(c1hi - c1lo))*rs*
                 (q1*(SphFaceFactor(x, q, dir, m, k, j, i) -
                      qn*x.cs(m,CLN_D11+dir,kk,jj,ii))*ec -
                  x.cs(m,CLN_G+dir,kk,jj,ii)/x.vol(m,kk,jj,ii));
        };
        fc(m,CLF_N+1,k,j,i) += 0.5*(wq(2, k-dk, j-dj, i-di) + wq(3, k, j, i));
      });
      auto v = cln_vf;
      auto f1 = KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
        Real rc;
        const Real tau = op(m,VET_OP_T,k,j,i)*CellFaceDistance(x, dir, m, k, j, i);
        // fkin: the streaming share is kinetic, without dissipation
        Real a = nd ? 0.0 : DissipationWeight(CLA_TAU, tau, 0.0, 0.0, rc);
        for (int s = 0; s < 2; ++s) {
          const int kf = k + s*dk, jf = j + s*dj, iff = i + s*di;
          if (!nd) a = fmax(a, fc(m,CLF_W,kf,jf,iff));
          const Real f = fc(m,CLF_N,kf,jf,iff);
          const Real ed = (f > 0.0) ? x.w(m,e,kf-dk,jf-dj,iff-di) : x.w(m,e,kf,jf,iff);
          if (!nd && !IsBoundaryFace(x, dir, m, kf, jf, iff) &&
              !(fabs(f) <= (1.0 + 1.0e-12)*x.c*fmax(ed, 0.0))) a = 1.0;
          // cubed sphere faces: the last F solve's
          if (cub) v(m,9+2*dir+s,k,j,i) = fc(m,CLF_N+2,kf,jf,iff);
        }
        // fkin: w of the cell; the part of P - D E without F, -w D E, and the stress the
        // kinetic form misses for the rays' own state, (D - s^2) J (0 for a beam, J/3
        // isotropic), lagged; cubed sphere: D about the family's mean normal, area form
        const Real wc = (fk && !nd0) ?
            SmoothStep((x.cs(m,CLN_C1,k,j,i) - c1lo)/(c1hi - c1lo)) : 0.0;
        const Real ec = x.w(m,e,k,j,i);
        const Real sr = x.cs(m,CLN_HP+dir,k,j,i) + x.cs(m,CLN_HM+dir,k,j,i);
        const Real jc = fmin(x.cs(m,CLN_J,k,j,i), fmax(ec, 0.0));
        if (!cub) {
          const Real dd = x.cs(m,CLN_D11+dir,k,j,i);
          x.w(m,CLW_L+3*dir,k,j,i) = (1.0 - wc)*a;
          x.w(m,CLW_L+3*dir+1,k,j,i) = wc*((dd - sr*sr)*jc - dd*ec);
          x.w(m,CLW_L+3*dir+2,k,j,i) = wc;
          // F of the low face, for the exchange (multi-D: the last F solve's)
          x.w(m,FluxLine::Cy(dir),k,j,i) = fc(m,(fk && x.multi_d) ? CLF_N+2 : CLF_N,k,
                                              j,i);
          return;
        }
        Real nd[3][3], dd = 0.0;
        CsFamily(x, m, k, j, i, nd);
        for (int b = 0; b < 3; ++b) {
          for (int c = 0; c < 3; ++c) {
            dd += nd[dir][b]*nd[dir][c]*x.cs(m,CLN_D11+((b == c) ? b : 2 + b + c),k,j,i);
          }
        }
        const Real ac = 0.5*(x.area[dir](m,k,j,i) + x.area[dir](m,k+dk,j+dj,i+di));
        v(m,3*dir,k,j,i) = (1.0 - wc)*a;
        v(m,3*dir+1,k,j,i) = wc*dd*(jc - ec);
        v(m,3*dir+2,k,j,i) = ac*wc;
        v(m,15+dir,k,j,i) = -ac*wc*sr*sr*jc;
      };
      // cubed sphere, one MeshBlock along x1: one depth-1 exchange of the family terms
      // (fm), started once the last direction's sent cells are done
      const bool pv = cub && f0 > 0 && dir == x.nf - 1;
      const std::function<void()> post = [&]() {
        GhostDefer(cln_vf, 3, 6, 1);
        cln_hpend.back().fm = {0, 7, 070, 0};
        GhostDefer(cln_vf, 11, 4, 1);
        cln_hpend.back().fm = {0, 3, 014, 0};
        GhostFill(cln_vf, 16, 2, true, 1, 1, {0, 1, 2, 0});
      };
      const std::function<void()> fin = [&]() {GhostFill(cln_vf, 16, 2, true, 2, 1);};
      if (pv) {
        OverlapFor("cln_fs1", pmy_pack, true, f1, fin, -1, post);
      } else {
        SolveFor("cln_fs1", nmb1, ks, ke, js, je, is, ie, f1);
      }
      if (dir == x.nf - 1 && !pv) {
        if (cub) {
          GhostFill(cln_vf, 0, 18, true, 0, 1);
        } else {
          if (fwe) {   // F_ray of every low face (a physical face: its F^H), as pass 0 below
            const SolveArgs *pw = DevArgs(x, 0);
            auto fr = fry;
            SolveFor("cln_fwbs", nmb1, ks, ke, js, je, is, ie,
            KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
              const SolveArgs &x = *pw;
              for (int d = 0; d < x.nf; ++d) {
                fr(m,d,k,j,i) = IsBoundaryFace(x, d, m, k, j, i)
                    ? x.fc[d](m,(fk && x.multi_d) ? CLF_N+2 : CLF_N,k,j,i)
                    : FluxRay(x, e, d, m, k, j, i);
              }
            });
            GhostDefer(fry, 0, x.nf);
          }
          GhostDefer(cln_w, CLW_L, 3*x.nf);
          yfill(0);
        }
      }
    }
    // clean_stag_fschur: the faces beyond the line ends exact, not lagged.
    // clean_stag_fwb: each row less its streaming share w of its residual at the rays'
    // own state F_ray, so F_ray is the thin rows' exact steady state.  F_ray (lab frame):
    // the rays' flux factor times the donor's old E (no advective a E, as Phi's thin
    // share); a physical face its F^H; also the memory G.  The thick share keeps its
    // row, s takes 1/(1 + tau_f), tau_f = chi_f dx_f.  The residual s enters CLF_N + 1:
    // the gas takes the absorption of F, not s, whose s V/c^2 is booked as the
    // radiation's (L_z: dlz).
    // E and the energy flux memory G + d are unchanged.
    if (fwb && q == x.nf) {
      const SolveArgs *pw = DevArgs(x, 0);
      // clean_stag_fwb_ring: s and its weight of the projected faces
      // (FluxBalanceProject)
      DvceArray4D<Real> rs, rw;
      if (cln_fwbring) {
        rs = ScratchView<DvceArray4D<Real>>("cln_fwrs", nmb1 + 1, u0.extent_int(2),
                                            u0.extent_int(3), u0.extent_int(4));
        rw = ScratchView<DvceArray4D<Real>>("cln_fwrw", nmb1 + 1, u0.extent_int(2),
                                            u0.extent_int(3), u0.extent_int(4));
      }
      auto sl = wbc ? SlotScratch("cln_csl", 6) : SlotView();
      // the F slots of the lines (FluxLine) hold F_ray, then the solve's start again
      for (int pass = 0; pass < 2; ++pass) {
        for (int d = 0; d < x.nf && fwe; ++d) {   // (pass 1: the saved start, as refilled)
          if (pass == 0) Kokkos::deep_copy(DevExeSpace(), slot(fys, d), cy(d));
          Kokkos::deep_copy(DevExeSpace(), cy(d), slot(pass ? fys : fry, d));
        }
        for (int d = 0; d < x.nf && !fwe; ++d) {
          const int ek = (d == 2), ej = (d == 1), ei = (d == 0);
          auto fd = x.fc[d];
          SolveFor("cln_fwbs", nmb1, ks, ke, js, je, is, ie,
          KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
            const SolveArgs &x = *pw;
            for (int s = 0; s < (cub ? 2 : 1); ++s) {
              const int kf = k + s*ek, jf = j + s*ej, iff = i + s*ei;
              Real f = cub ? fd(m,CLF_N+2,kf,jf,iff)
                           : fd(m,(fk && x.multi_d) ? CLF_N+2 : CLF_N,k,j,i);
              if (pass == 0 && !IsBoundaryFace(x, d, m, kf, jf, iff)) {
                f = FluxRay(x, e, d, m, kf, jf, iff);
              }
              if (cub) {
                ln.v(m,9+2*d+s,k,j,i) = f;
              } else {
                x.w(m,FluxLine::Cy(d),k,j,i) = f;
              }
            }
          });
        }
        if (!fwe) yfill(0);
        if (pass == 1) break;
        for (int d = 0; d < x.nf; ++d) {
          const int ek = (d == 2), ej = (d == 1), ei = (d == 0);
          auto fd = x.fc[d];
          const bool pj = cln_fwbring && d == 2;
          if (pj) {
            Kokkos::deep_copy(DevExeSpace(), rs, 0.0);
            Kokkos::deep_copy(DevExeSpace(), rw, 0.0);
          }
          SolveFor("cln_fwb", nmb1, ks, ke+ek, js, je+ej, is, ie+ei,
          KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
            const SolveArgs &x = *pw;
            Real lo, hi, dg, r;
            if (IsBoundaryFace(x, d, m, k, j, i)) return;
            if (!FluxRow(x, ln, fd, d, m, k, j, i, lo, hi, dg, r)) return;
            const Real f0 = FluxRay(x, e, d, m, k, j, i);
            const Real fm = ln.Far(x, d, m, k, j, i, k-ek, j-ej, i-ei);
            const Real fp = ln.Far(x, d, m, k, j, i, k, j, i);
            const Real qd = x.drag ? fd(m,CLF_DB,k,j,i) : 0.0;
            const Real tau = 0.5*(x.op(m,VET_OP_T,k,j,i) +
                                  x.op(m,VET_OP_T,k-ek,j-ej,i-ei))*
                             CellFaceDistance(x, d, m, k, j, i);
            const Real s = fd(m,CLF_W,k,j,i)/(1.0 + tau)*
                (lo*fm + dg*f0 + hi*fp - r - (1.0 - qd)*(f0 - fd(m,CLF_G,k,j,i)));
            if (pj) {
              rs(m,k,j,i) = s;
              rw(m,k,j,i) = fd(m,CLF_W,k,j,i)/(1.0 + tau);
              return;
            }
            fd(m,CLF_N+1,k,j,i) += s/(x.h*x.c*x.c);
            const Real p = fd(m,CLF_TH,k,j,i)*s*0.5*(CellVolume(x, m, k, j, i) +
                           CellVolume(x, m, k-ek, j-ej, i-ei))/(x.c*x.c);
            if (!wbc) return;   // counters: the printed s, the write-back's
            SlotAdd(sl, 0, m, k, j, i, 1.0);
            SlotAdd(sl, 1, m, k, j, i, fabs(p));
            if (d == 0) SlotAdd(sl, 2, m, k, j, i, p);
            // (p_ledger: the gas's s V/c^2 withheld, its own cells' halves)
            SlotAdd(sl, 3 + d, m, k, j, i, -0.5*s/(x.c*x.c)*
                    ((((d == 0) ? i <= ie : ((d == 1) ? j <= je : k <= ke)) ?
                      CellVolume(x, m, k, j, i) : 0.0) +
                     (((d == 0) ? i > is : ((d == 1) ? j > js : k > ks)) ?
                      CellVolume(x, m, k-ek, j-ej, i-ei) : 0.0)));
          });
          if (pj) FluxBalanceProject(d, CLF_N + 1, rs, rw, sl);
        }
      }
      if (wbc) SlotSum(sl, fwc, 6);
    }
    if (cln_fschur && q == x.nf) FluxSchur();
    const int n = (dir == 0) ? ie - is + 1 : ((dir == 1) ? je - js + 1 : ke - ks + 1);
    const int na = (dir == 0) ? je - js + 1 : ie - is + 1;
    const int nb = (dir == 2) ? je - js + 1 : ke - ks + 1;
    Real dmax = 0.0, fmx = 0.0;
    // the x1 Thomas lines (one thread per line): their rows and sweep in line order
    // (m, slot, k, face, j), so a warp's reads are coalesced; slots AM AP A0 R0 P CP R
    const bool xt = ph == 1 && dir == 0 && !fpcr && !cub;
    const auto tr = xt ? ScratchView<DvceArray5D<Real>>("cln_fstr", nmb1 + 1, 7, nb,
                                                        n + 1, na)
                       : DvceArray5D<Real>();
    if (ph == 1) {
      // per face (coalesced): lo (CLW_AM), hi (CLW_AP), dg (CLW_A0, then the Thomas den),
      // r (CLW_R0), faces with an equation (CLW_P), and in the sweep c' (CLW_CP); E-solve
      // scratch slots shared by the directions (the x1 PCR reads them too)
      SolveFor("cln_fs2f", nmb1, ks, ke+dk, js, je+dj, is, ie+di,
      KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
        const int t = (dir == 0) ? i - is : ((dir == 1) ? j - js : k - ks);
        // face tie: a line's high face shared with another MeshBlock or the periodic
        // wrap is its owner's (whose low face it is): an identity row (FluxTie)
        const bool own = ln.Own(x, dir, m, k, j, i, t, n, tie);
        Real lo, hi, dg, r;
        const bool eq = FluxRow(x, ln, fc, dir, m, k, j, i, lo, hi, dg, r, own);
        auto wv = [&](const int s, const int c) -> Real & {
          return xt ? tr(m,c,k-ks,i-is,j-js) : x.w(m,s,k,j,i);
        };
        wv(CLW_AM, 0) = lo;
        wv(CLW_AP, 1) = hi;
        wv(CLW_A0, 2) = dg;
        wv(CLW_R0, 3) = r;
        wv(CLW_P, 4) = !own ? -1.0 : (eq ? 1.0 : 0.0);
      });
    }
    if (ph == 1 && dir == 0 && fpcr) {
      // clean_stag_fs_pcr: on a GPU the x1 lines by parallel cyclic reduction, one team
      // per line (as LineSolve); F to round-off of the Thomas solve
      const int nx = n + 1;
      int nround = 0;
      while ((1 << nround) < nx) ++nround;
      const size_t scr = ScrArray1D<Real>::shmem_size(8*nx);
      Kokkos::TeamPolicy<DevExeSpace> pol(DevExeSpace(), (nmb1 + 1)*na*nb, 256);
      const int lv0 = TeamScratchLevel(scr, 0, pol.team_size());
      AthFor("cln_fs2p", pol.set_scratch_size(lv0, Kokkos::PerTeam(scr)),
      KOKKOS_LAMBDA(TeamMember_t tm) {
        const int m = tm.league_rank()/(na*nb), a = tm.league_rank()%na;
        const int k = ks + (tm.league_rank()/na)%nb, j = js + a;
        ScrArray1D<Real> sw(tm.team_scratch(lv0), 8*nx);
        Kokkos::parallel_for(Kokkos::TeamVectorRange(tm, nx), [&](const int t) {
          const int i = is + t;
          // rows of cln_fs2f; faces beyond a MeshBlock line end: the neighbours', lagged;
          // ftie: a shared high face its owner's, the identity row
          const Real lo = x.w(m,CLW_AM,k,j,i), hi = x.w(m,CLW_AP,k,j,i);
          const Real dg = x.w(m,CLW_A0,k,j,i), p = x.w(m,CLW_P,k,j,i);
          Real r = x.w(m,CLW_R0,k,j,i);
          if (p > 0.0) {
            if (t == 0) r -= lo*ln.Far(x, dir, m, k, j, i, k, j, i-1);
            if (t == n) r -= hi*ln.Far(x, dir, m, k, j, i, k, j, i);
          }
          if (p < 0.0) r = ln.Near(x, dir, m, k, j, i, k, j, i-(t == 0));
          sw(t) = (t > 0) ? lo : 0.0;
          sw(nx + t) = dg;
          sw(2*nx + t) = (t < n) ? hi : 0.0;
          sw(3*nx + t) = r;
        });
        tm.team_barrier();
        int o = 0;
        for (int rd = 0, s = 1; rd < nround; ++rd, s *= 2) {
          const int d = 4*nx - o;
          Kokkos::parallel_for(Kokkos::TeamVectorRange(tm, nx), [&](const int q) {
            Real a = 0.0, b = sw(o + nx + q), c = 0.0, r = sw(o + 3*nx + q);
            if (q >= s) {
              const Real f = -sw(o + q)/sw(o + nx + q - s);
              a = f*sw(o + q - s);
              b += f*sw(o + 2*nx + q - s);
              r += f*sw(o + 3*nx + q - s);
            }
            if (q + s < nx) {
              const Real g = -sw(o + 2*nx + q)/sw(o + nx + q + s);
              c = g*sw(o + 2*nx + q + s);
              b += g*sw(o + q + s);
              r += g*sw(o + 3*nx + q + s);
            }
            sw(d + q) = a;
            sw(d + nx + q) = b;
            sw(d + 2*nx + q) = c;
            sw(d + 3*nx + q) = r;
          });
          tm.team_barrier();
          o = d;
        }
        Kokkos::parallel_for(Kokkos::TeamVectorRange(tm, nx), [&](const int t) {
          ln.Put(x, dir, m, k, j, is+t, t, n, sw(o + 3*nx + t)/sw(o + nx + t));
        });
      });
    } else if (ph == 1) {
      // one exact Thomas solve per line, the faces beyond a MeshBlock line end or
      // periodic wrap the last F solve's (lagged); cubed sphere: also the largest face
      // change and largest F.  layout_invariant_mode = tile: each tile of a lateral line
      // solved as a MeshBlock line, its inner ends from cln_fsjt, joined
      // (FluxSchurTile) or the last sweep's; a face two tiles share is its
      // non-owner's identity row
      const int tnd = (dir > 0) ? repro::tile_n : repro::tile_n1;   // (x1: tile_x1)
      const int nk = (tnd > 0) ? n/tnd : 1, nt = n/nk;
      if (nk > 1) FluxTileArray(cln_fsjt[dir], nmb1 + 1, na*nb, nk);
      auto jt = cln_fsjt[dir];
      const bool fsc = cln_fschur, olo = !(cub && tie), ohi = cub || !tie;
      auto line = KOKKOS_LAMBDA(const int idx, Real &d_max, Real &f_max) {
        const int m = idx/(na*nb), a = idx%na, b = (idx/na)%nb, l = idx%(na*nb);
        auto wv = [&](const int s, const int c, const int k, const int j,
                      const int i) -> Real & {
          return xt ? tr(m,c,k-ks,i-is,j-js) : x.w(m,s,k,j,i);
        };
        auto face = [&](const int t, int &k, int &j, int &i) {
          if (dir == 0) {i = is + t; j = js + a; k = ks + b;}
          if (dir == 1) {j = js + t; i = is + a; k = ks + b;}
          if (dir == 2) {k = ks + t; i = is + a; j = js + b;}
        };
        for (int u = 1; u < nk && !fsc; ++u) {
          int k, j, i;
          face(u*nt, k, j, i);
          jt(m,l,25*nk+u-1) = ohi ? ln.Far(x, dir, m, k, j, i, k, j, i)
                                  : ln.Near(x, dir, m, k, j, i, k, j, i);
          jt(m,l,24*nk+u) = olo ? ln.Far(x, dir, m, k, j, i, k-dk, j-dj, i-di)
                                : ln.Near(x, dir, m, k, j, i, k-dk, j-dj, i-di);
        }
        for (int u = 0; u < nk; ++u) {
          const int o = u*nt;
          const bool il = u > 0, ih = u < nk - 1;
          Real dp = 0.0, cp = 0.0;
          for (int t = 0; t <= nt; ++t) {
            int k, j, i;
            face(o + t, k, j, i);
            const bool ie = (il && t == 0) || (ih && t == nt);
            const bool io = ie && !((t == 0) ? olo : ohi);
            const Real ee = ie ? jt(m,l,((t == 0) ? 24*nk : 25*nk)+u) : 0.0;
            const Real am = io ? 0.0 : wv(CLW_AM, 0, k, j, i);
            const Real ap = io ? 0.0 : wv(CLW_AP, 1, k, j, i);
            const Real pp = io ? -1.0 : wv(CLW_P, 4, k, j, i);
            Real den = io ? 1.0 : wv(CLW_A0, 2, k, j, i);   // dg
            // faces beyond a MeshBlock line end: the neighbours', lagged
            const bool eq = pp > 0.0;
            den -= ((eq && t == 0) ? 0.0 : am)*cp;
            cp = ((eq && t == nt) ? 0.0 : ap)/den;
            wv(CLW_CP, 5, k, j, i) = cp;
            const int t0 = (t == 0) ? 1 : 0;
            Real r = (pp < 0.0) ? (ie ? ee : ln.Near(x, dir, m, k, j, i, k-t0*dk, j-t0*dj,
                                                     i-t0*di)) :
                wv(CLW_R0, 3, k, j, i);
            if (pp > 0.0) {
              if (t == 0) {
                r -= am*(il ? ee : ln.Far(x, dir, m, k, j, i, k-dk, j-dj, i-di));
              }
              if (t == nt) r -= ap*(ih ? ee : ln.Far(x, dir, m, k, j, i, k, j, i));
            }
            dp = (r - ((t == 0) ? 0.0 : am)*dp)/den;
            wv(CLW_R, 6, k, j, i) = dp;
          }
          Real fn = 0.0;
          // the last face's slot is a ghost: the neighbour's or a physical face
          for (int t = nt; t >= 0; --t) {
            int k, j, i;
            face(o + t, k, j, i);
            fn = wv(CLW_R, 6, k, j, i) - ((t < nt) ? wv(CLW_CP, 5, k, j, i)*fn : 0.0);
            if (cub) {
              d_max = fmax(d_max, fabs(fn - ln.Get(x, dir, m, k, j, i, t)));
              f_max = fmax(f_max, fmax(fabs(fn), 1.0e-8*x.c*fabs(x.w(m,e,k,j,i))));
            }
            ln.Put(x, dir, m, k, j, i, t, nt, fn);
          }
        }
      };
      // one warp or wavefront per block: few x1 lines, one thread each, latency bound
#if defined(KOKKOS_ENABLE_HIP)
      using LineBounds = Kokkos::LaunchBounds<64,1>;
#else
      using LineBounds = Kokkos::LaunchBounds<32,1>;
#endif
      const auto pol = Kokkos::RangePolicy<DevExeSpace, LineBounds>(DevExeSpace(), 0,
                                                                    (nmb1 + 1)*na*nb);
      if (cub && nsw > 1) {
        AthReduce("cln_fs2", pol, line, Kokkos::Max<Real>(dmax), Kokkos::Max<Real>(fmx));
      } else {
        AthFor("cln_fs2", pol, KOKKOS_LAMBDA(const int idx) {
          Real d_max = 0.0, f_max = 0.0;
          line(idx, d_max, f_max);
        });
      }
    }
    if (ph == 1) {
      fsd = (dir == 0) ? dmax : fmax(fsd, dmax);
      fsf = (dir == 0) ? fmx : fmax(fsf, fmx);
    }
    if (ph == 1 && dir == x.nf - 1) {
      yfill(fov ? 1 : 0);
      // sweeps: the cubed sphere until no face changes by 1e-14 of the largest F, else
      // until the owners' high-face F changes by < 1e-12 of itself
      const bool done = nsw > 1 &&
          (cub ? GlobalReduce(fsd, true) <= 1.0e-14*GlobalReduce(fsf, true)
               : (FluxSweepChange() < 1.0e-12 && q >= 2*x.nf));
      if (done) q = (1 + nsw)*x.nf - 1;
    }
    // cubed sphere: a face shared with another MeshBlock takes the lower gid's F, and the
    // cells' slots of it
    if (cub && q == (1 + nsw)*x.nf) FluxCsShared();
    if (ph == 2) {
      // F and the dissipation term of every face
      const SolveArgs *px = DevArgs(x, 0);
      auto f3 = KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
        const SolveArgs &x = *px;   // in device memory: no per-thread copy
        const Real f = cub ? fc(m,CLF_N+2,k,j,i) : x.w(m,FluxLine::Cy(dir),k,j,i);
        fc(m,CLF_N+2,k,j,i) = fc(m,CLF_N,k,j,i);   // F^H: the boundary's, kept
        if (IsBoundaryFace(x, dir, m, k, j, i)) return;
        // fkin, the solution's F solve: d = Phi^H - F, Phi^H = F^H + theta d the energy
        // flux's high-order part, memory G + d (FaceSource): its own history, so its
        // steady state does not depend on h
        if (fk && e == CLW_X && dok) {   // and its slope (FluxMemoryInc)
          const Real th = fc(m,CLF_TH,k,j,i);
          const Real dd = fc(m,CLF_N,k,j,i) - f - (1.0 - th)*fc(m,CLF_N+3,k,j,i);
          fc(m,CLF_N+3,k,j,i) += dd;
          if (kd > 0) fc(m,kd,k,j,i) = dd/x.h;
          // clean_rst_mshare, the first solution after a restart from an old scheme's
          // file: the memory G + d at the fixed point of Phi^H = theta (G + d) + B of
          // this E, the VET share's steady flux B/(1 - theta) (above c E of its donor:
          // counted), so the restart has no relaxation transient
          if ((rms || (rzc > 0.0 && (x.cz(m,8,k,j,i) == rzc ||
                                     x.cz(m,8,k-dk,j-dj,i-di) == rzc))) && th < 1.0) {
            const Real ms = (fc(m,CLF_N,k,j,i) - th*fc(m,CLF_G,k,j,i))/(1.0 - th);
            if (fabs(ms) > x.c*fmax(x.w(m,e,k,j,i), x.w(m,e,k-dk,j-dj,i-di))) {
              Kokkos::atomic_add(&rmc(0), 1.0);
            }
            fc(m,CLF_N+3,k,j,i) = ms - f;
          }
        }
        fc(m,CLF_N,k,j,i) = f;
        fc(m,CLF_N+2,k,j,i) = f;
        Real tl[6], tr[6];
        ln.Cell(x, dir, m, k, j, i, k-dk, j-dj, i-di, tl);
        ln.Cell(x, dir, m, k, j, i, k, j, i, tr);
        if (!(tl[0] > 0.0 || tr[0] > 0.0 || tl[2] > 0.0 || tr[2] > 0.0)) return;
        // a physical high face keeps F^H; the ghost fill replaced its slot
        const Real fm = ln.Far(x, dir, m, k, j, i, k-dk, j-dj, i-di);
        const Real fp = ln.Far(x, dir, m, k, j, i, k, j, i);
        auto pk = [&](const Real t[6], const Real l, const Real h) {
          return t[2]*(t[3]*l + t[4]*h)/x.c + (cub ? t[5] : t[1]);
        };
        const Real pl = pk(tl, fm, f), pr = pk(tr, f, fp);
        // the kinetic stress: the cubed sphere's area form over V_f, else the F row's
        Real dp, ds = 0.0;
        if (cub) {
          dp = (pr - pl + CsNormA(x, dir, m, k, j, i)*(tr[1] - tl[1]))/
               (0.5*(x.g(m,CLG_F+3,k,j,i) + x.g(m,CLG_F+3,k-dk,j-dj,i-di)));
        } else {
          dp = (x.sph ? SphFaceFactor(x, 0, dir, m, k, j, i) :
                (x.str1 ? 1.0/x.dxf[dir](m,k,j,i) : InvDx(x, dir, m)))*(pr - pl);
          ds = x.sph ? SphFaceFactor(x, 4, dir, m, k, j, i)*(pr + pl) : 0.0;
        }
        const Real dc = 2.0*x.c*CellFaceDistance(x, dir, m, k, j, i);
        fc(m,CLF_N+1,k,j,i) += (tr[0]*(fp - f) - tl[0]*(f - fm))/dc - dp - ds;
      };
      // x1: the faces that read no ghost while the exchange of F finishes
      const bool ov = fov && dir == 0;
      const std::function<void()> fin = [&]() {
        if (ov) GhostFill(cln_w, CLW_Y, 1, 2);
      };
      OverlapFor("cln_fs3", pmy_pack, ov, f3, fin, dir);
    }
  }
  if (cln_fcone) FluxCone(e, kd);
  if (tie_now) FluxTie(e, kd);
  if (fwb && e == CLW_X) {   // clean_stag_fwb: radiation momentum of the residuals
    auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), cln_fwbc);
    const Real n = GlobalReduce(h(0), false), p = GlobalReduce(h(1), false);
    const Real p1 = GlobalReduce(h(2), false);
    if (global_variable::my_rank == 0 && (cln_verbose > 0 || !std::isfinite(p + p1))) {
      std::printf("CLEAN %sFWB cycle %d t2s %d faces %.0f radiation momentum sum |dp| "
                  "%.6e x1 faces sum dp %.6e\n", std::isfinite(p + p1) ? "" : "WARNING ",
                  pmy_pack->pmesh->ncycle, t2_solve, n, p, p1);
    }
    if (p_ledger::on && cln_feedback && !cln_vzero) {   // (the gas's s, unprojected)
      const Real a[3] = {GlobalReduce(h(3), false), GlobalReduce(h(4), false),
                         GlobalReduce(h(5), false)};
      p_ledger::Withheld(1, a, PSlope(t2_solve), dt_sub, true);
      for (int q = 0; q < 3; ++q) cln_fwba[q] += a[q];   // (rad_geo's N1 holds it)
    }
  }
  if (cscz_on) CscZFaceJ(e);   // (csc_zones: an interface face's F is its J+)
  if (rms) {   // clean_rst_mshare: once, at the old file's first solution
    cln_rmdone = true;
    auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), rmc);
    const Real n = GlobalReduce(h(0), false);
    if (global_variable::my_rank == 0) {
      std::printf(
          "<rad_vet> clean_rst_mshare RESTART CONVERSION (one time): the VET share's "
          "memory at its steady flux (faces above c E of the donor: %.0f)\n", n);
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void HrRingPut
//! \brief HrCellFlux's ring channels of cell (k,j,i): N = R V kq dF, D = R V kq w R and
//! w R (kq = 1/(c^2 h) + chi_T/c)

KOKKOS_INLINE_FUNCTION
static void HrRingPut(const SolveArgs &x, const DvceArray5D<Real> &rg, const Real q,
                      const int m, const int k, const int j, const int i, const Real w,
                      const Real r, const Real df) {
  const Real a = r*CellVolume(x, m, k, j, i)*(q + x.op(m,VET_OP_T,k,j,i)/x.c);
  const int kr = k - x.ks, jr = j - x.js, ir = i - x.is;
  rg(m,0,kr,jr,ir) = a*df;
  rg(m,1,kr,jr,ir) = a*w*r;
  rg(m,2,kr,jr,ir) = w*r;
}

//----------------------------------------------------------------------------------------
//! \fn void HrRingSums
//! \brief hrflux: per ring of the root grid (the cells of one global (x1, x2) index along
//! x3; shell: of one global x1 index), the sums of a(m,c,k,j,i) (active cells from 0),
//! c = 0, 1, into b(m,c,j,i) (shell: j = 0), every cell term deposited exactly
//! (repro::ReproSum, merged over the ranks): the same bits for every MeshBlock layout
//! and rank count; tq: the rings' sum of a0.  Uniform root grid (hrflux: no SMR/layers).

static void HrRingSums(MeshBlockPack *pp, const bool shell, const DvceArray5D<Real> &a,
                       DvceArray4D<Real> &b, Real &tq, const bool dev = false) {
  using RS = repro::ReproSum;
  Mesh *pm = pp->pmesh;
  auto &id = pm->mb_indcs;
  const int nmb = pp->nmb_thispack, n1 = id.nx1, n2 = shell ? 1 : id.nx2;
  const int nk = id.nx3, nj = shell ? id.nx2 : 1;   // (a: active cells from 0)
  const int g1 = pm->nmb_rootx1*n1, ng = g1*(shell ? 1 : pm->nmb_rootx2*n2);
  auto ring = [&](const int t) {
    const LogicalLocation &ll = pm->lloc_eachmb[pp->gids + t/(n1*n2)];
    return (shell ? 0 : ll.lx2*n2 + (t/n1) % n2)*g1 + ll.lx1*n1 + t % n1;
  };
  // dev: each ring's terms of this rank into one accumulator on the device; one rank:
  // its value scattered there, no host round trip; several: only the rings' partials go
  // to the host for the merge over the ranks and their values come back.  The same
  // bits (ReproSum: any order and merge of the terms).  Rings as lists of (MeshBlock,
  // x2, x1) columns, cached per layout; tq not formed
  if (dev) {
    struct RingCsr {
      std::vector<int> key;
      Kokkos::View<int*, DevMemSpace> s0, l;
      std::vector<int> id;   // (each listed ring's global index)
      std::vector<int> pos;  // (its slot among the rings several ranks hold, else -1)
      int n = 0, ns = 0;
    };
    static RingCsr *cc = nullptr;   // (released at Kokkos::finalize, as ScratchMap)
    if (cc == nullptr) {
      cc = new RingCsr();
      Kokkos::push_finalize_hook([]() {delete cc; cc = nullptr;});
    }
    std::vector<int> kn = {nmb, n1, n2, shell ? 1 : 0, g1, ng, pp->gids};
    for (int m = 0; m < nmb; ++m) {
      const LogicalLocation &ll = pm->lloc_eachmb[pp->gids + m];
      kn.push_back(ll.lx1);
      kn.push_back(ll.lx2);
    }
    if (kn != cc->key) {   // (CSR: the columns of each ring in ascending t)
      const int nt = nmb*n2*n1;
      std::vector<int> st(ng + 1, 0), fill(ng, 0), lst(nt);
      for (int t = 0; t < nt; ++t) ++st[ring(t) + 1];
      for (int r = 0; r < ng; ++r) st[r + 1] += st[r];
      for (int t = 0; t < nt; ++t) {
        const int r = ring(t);
        lst[st[r] + fill[r]++] = t;
      }
      std::vector<int> s0;   // (the occupied rings only)
      cc->id.clear();
      for (int r = 0; r < ng; ++r) {
        if (st[r + 1] > st[r]) {s0.push_back(st[r]); cc->id.push_back(r);}
      }
      s0.push_back(nt);
      cc->n = static_cast<int>(s0.size()) - 1;
      // the rings held by several ranks (the only ones to merge), in ring order
      std::vector<int> occ(ng, 0);
      for (int r : cc->id) occ[r] = 1;
#if MPI_PARALLEL_ENABLED
      MPI_Allreduce(MPI_IN_PLACE, occ.data(), ng, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
#endif
      cc->ns = 0;
      for (int r = 0; r < ng; ++r) occ[r] = (occ[r] > 1) ? cc->ns++ : -1;
      cc->pos.clear();
      for (int r : cc->id) cc->pos.push_back(occ[r]);
      cc->s0 = Kokkos::View<int*, DevMemSpace>("cln_hrr0", s0.size());
      cc->l = Kokkos::View<int*, DevMemSpace>("cln_hrrl", lst.size());
      auto h0 = Kokkos::create_mirror_view(cc->s0);
      auto hl = Kokkos::create_mirror_view(cc->l);
      for (size_t q = 0; q < s0.size(); ++q) h0(q) = s0[q];
      for (size_t q = 0; q < lst.size(); ++q) hl(q) = lst[q];
      Kokkos::deep_copy(cc->s0, h0);
      Kokkos::deep_copy(cc->l, hl);
      cc->key = kn;
    }
    b = ScratchView<DvceArray4D<Real>>("cln_hrrb", nmb, 2, n2, n1);
    auto r0 = cc->s0;
    auto rl = cc->l;
    auto bb = b;
    const int nr = cc->n;
    const bool one = (global_variable::nranks == 1);
    auto rp = ScratchView<Kokkos::View<RS**, DevMemSpace>>("cln_hrrp", nr, 2);
    auto rv = ScratchView<DvceArray2D<Real>>("cln_hrrv", nr, 2);
    Kokkos::parallel_for("cln_hrrs", Kokkos::RangePolicy<DevExeSpace>(DevExeSpace(), 0,
                         nr), KOKKOS_LAMBDA(const int r) {
      RS s[2];
      s[0].Init();
      s[1].Init();
      for (int q = r0(r); q < r0(r + 1); ++q) {
        const int t = rl(q), i = t % n1, j0 = (t/n1) % n2, m = t/(n1*n2);
        for (int c = 0; c < 2; ++c) {
          for (int k = 0; k < nk; ++k) {
            for (int j = j0; j < j0 + nj; ++j) s[c].Add(a(m,c,k,j,i));
          }
        }
      }
      for (int c = 0; c < 2; ++c) {
        if (one) {rv(r,c) = s[c].Value();} else {rp(r,c) = s[c];}
      }
    });
    if (!one) {   // (the rings' partials merged over the ranks: AllMerge, as below)
      auto hp = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), rp);
      std::vector<RS> g(2*cc->ns);
      for (auto &s : g) s.Init();
      for (int r = 0; r < nr; ++r) {
        for (int c = 0; c < 2 && cc->pos[r] >= 0; ++c) g[2*cc->pos[r] + c].Join(hp(r,c));
      }
      repro::AllMerge(g.data(), 2*cc->ns);
      auto hv = Kokkos::create_mirror_view(rv);
      for (int r = 0; r < nr; ++r) {
        for (int c = 0; c < 2; ++c) {
          hv(r,c) = (cc->pos[r] >= 0) ? g[2*cc->pos[r] + c].Value() : hp(r,c).Value();
        }
      }
      Kokkos::deep_copy(rv, hv);
    }
    Kokkos::parallel_for("cln_hrrv", Kokkos::RangePolicy<DevExeSpace>(DevExeSpace(), 0,
                         nr), KOKKOS_LAMBDA(const int r) {
      for (int q = r0(r); q < r0(r + 1); ++q) {
        const int t = rl(q), i = t % n1, j0 = (t/n1) % n2, m = t/(n1*n2);
        bb(m,0,j0,i) = rv(r,0);
        bb(m,1,j0,i) = rv(r,1);
      }
    });
    tq = 0.0;
    return;
  }
  auto rs = ScratchView<Kokkos::View<RS**, DevMemSpace>>("cln_hrrs", nmb*n2*n1, 2);
  Kokkos::parallel_for("cln_hrrs", Kokkos::RangePolicy<DevExeSpace>(DevExeSpace(), 0,
                       nmb*n2*n1), KOKKOS_LAMBDA(const int t) {
    const int i = t % n1, j0 = (t/n1) % n2, m = t/(n1*n2);
    for (int c = 0; c < 2; ++c) {
      RS s;
      s.Init();
      for (int k = 0; k < nk; ++k) {
        for (int j = j0; j < j0 + nj; ++j) s.Add(a(m,c,k,j,i));
      }
      rs(t,c) = s;
    }
  });
  auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), rs);
  std::vector<RS> g(2*ng);
  for (auto &s : g) s.Init();
  for (int t = 0; t < nmb*n2*n1; ++t) {
    for (int c = 0; c < 2; ++c) g[2*ring(t) + c].Join(h(t,c));
  }
  repro::AllMerge(g.data(), 2*ng);
  b = ScratchView<DvceArray4D<Real>>("cln_hrrb", nmb, 2, n2, n1);
  auto hb = Kokkos::create_mirror_view(b);
  for (int t = 0; t < nmb*n2*n1; ++t) {
    for (int c = 0; c < 2; ++c) {
      hb(t/(n1*n2),c,(t/n1) % n2,t % n1) = g[2*ring(t) + c].Value();
    }
  }
  Kokkos::deep_copy(b, hb);
  tq = 0.0;
  for (int r = 0; r < ng; ++r) tq += g[2*r].Value();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrCellFlux
//! \brief hrflux (the qd LO, tdholo/QD_RECIPE.md): with E = work vector e, the cell F of
//! every cell from its backward-Euler row
//!   (F - F^n)/(c^2 h) + div Pi + chi_T (F - a E)/c = beta (kP a T^4 - kE E)
//! with the faces' momentum fluxes Pi (HrPi), so the momentum is exact; spherical polar:
//! the levers and curvature of HrLever, HrCurv.  sdirk2: F^n is the stage's old vector
//! (u0 + t2inc, channels VET_T2_F1 + c), the stage slope K = (F - F^n)/h.
//! The F_phi a cell takes off its row (cs: the thin share) moves L_z R V dF (1/c^2 +
//! h chi_T/c); each x1 shell ring gets its sum back as the w-weighted rigid rotation
//! dF = -w R d (HrRingSums, exact and layout-invariant), so L_z is exact with no ledger
//! and F_phi stays bounded.  diag = false (VelocityUpdate's per-pass rows): the same
//! rows without the printed momentum sums (no reduction, no print)

void RadiationVet::HrCellFlux(const int e, const bool diag) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  SolveArgs x = MakeArgs();
  auto u0_ = u0;
  const Real q0 = 1.0/(c_light*c_light*dt_sub), h = dt_sub;
  const bool stg = (t2_solve == VET_T2S_STAGE1 || t2_solve == VET_T2S_STAGE2);
  const bool slopes = (t2_solve != VET_T2S_NONE);
  auto inc = t2inc;
  auto kk = (t2_solve == VET_T2S_STAGE1) ? t2k2 : t2k1;
  // (sph: the radial momentum the thin share adds, V dF (1/c^2 + h chi/c), signed and
  // absolute sums, printed)
  const int is = indcs.is, js = indcs.js, ks = indcs.ks, n1 = indcs.nx1, n2 = indcs.nx2;
  const int n3 = indcs.nx3;
  Real dp[2] = {0.0, 0.0};
  const bool rng = x.cub || x.sph;   // (the ring channels N, D, w R)
  auto rg = rng ? ScratchView<DvceArray5D<Real>>("cln_hrrg", nmb1 + 1, 3, n3, n2, n1)
                : DvceArray5D<Real>();
  auto row = KOKKOS_LAMBDA(const int t, Real &ps, Real &pa) {
    const int i = is + t % n1, j = js + (t/n1) % n2, k = ks + (t/(n1*n2)) % n3;
    const int m = t/(n1*n2*n3);
    // (F^n: u0's, the stage's old vector; cs: Cartesian from the frame of y)
    Real fn[3];
    for (int c = 0; c < 3; ++c) {
      fn[c] = u0_(m,VET_F1+c,k,j,i) + (stg ? inc(m,VET_T2_F1+c,k,j,i) : 0.0);
    }
    ToHydroFrame(x, m, k, j, i, fn, true);
    for (int c = 0; c < 3 && x.hex; ++c) x.hrf(m,3+c,k,j,i) = fn[c];   // (hrflux_expo)
    // (the thin share, 0 < w < 1, relaxes F to c E g at the cell's light crossing,
    // sx = 1/(c dl), dl its x1 width, alongside chi_T/c:
    //  F (q + chi_T/c + w sx) = q F^n - (1-w) div Pi + chi_T a E/c + w (chi_T/c + sx) T,
    // T = c E g: a static state's F at any dt (WB); w = 1: F = T)
    // (hrflux_expo: q y/(e^y - 1), y = h c chi_T, HrQ; the gas's h (q - q0)(F - F^n),
    // CellMomentumChange)
    const Real ct = x.op(m,VET_OP_T,k,j,i)/x.c, q = HrQ(x, q0, ct/q0), dd = q + ct;
    const Real sx = 1.0/(x.c*(x.geo ? x.x1f(m,i+1) - x.x1f(m,i) : 1.0/InvDx(x, 0, m)));
    Real ae[3];
    for (int c = 0; c < 3; ++c) {
      ae[c] = x.feedback ? ct*x.w(m,CLW_A1+c,k,j,i)*x.w(m,e,k,j,i) +
                           HrBeta(x, e, c, m, k, j, i) : 0.0;
    }
    for (int c = 0; c < 3; ++c) {
      Real dv = 0.0;
      for (int dir = 0; dir < x.nf; ++dir) {
        const Real ph = HrPi(x, e, dir, c, m, k, j, i, 1);
        const Real pl = HrPi(x, e, dir, c, m, k, j, i, 0);
        dv += x.geo ? DivW(x, dir, m, k, j, i, 1)*HrLever(x, dir, c, m, j, i, 1)*ph -
                      DivW(x, dir, m, k, j, i, 0)*HrLever(x, dir, c, m, j, i, 0)*pl
                    : (ph - pl)*InvDx(x, dir, m);
      }
      dv -= HrCurv(x, e, c, m, k, j, i);
      const Real fo = fn[c];
      // (the comoving source chi_T (F - a E)/c, a = v + D v (AdvectiveCoefficients), and
      // the beta term HrBeta, as the trunk's face rows: a moving opaque cell carries a E)
      x.hrf(m,c,k,j,i) = (q*fo - dv + ae[c])/dd;
      // (sph, slab: the thin share w of the rays' own flux factor times c E, the x1
      // faces' mean w; its momentum is not exact, the USER's thin-share exception;
      // sph phi's L_z: ring, as cs)
      if (!x.cub) {   // (sph and the slab, csc and gd rays)
        const Real w = 0.5*(x.fc[0](m,CLF_W,k,j,i) + x.fc[0](m,CLF_W,k,j,i+1));
        Real tg = x.c*x.w(m,e,k,j,i)*x.hrg(m,c,k,j,i);
        // (a reflecting face (FaceSource's F = 0): the trunk's cell F, CellVector's mean of
        // its faces, the other face's energy flux; not c E g of a lagged g)
        const int p = c ? (c == 1 ? j : k) : i, d3[3] = {c == 0, c == 1, c == 2};
        const bool rl = c < x.nf && p == (c ? (c == 1 ? x.js : x.ks) : x.is) &&
                        FaceBc(x, m, 2*c) == VET_IBC_REFLECT;
        const bool rh = c < x.nf && p == (c ? (c == 1 ? x.je : x.ke) : x.ie) &&
                        FaceBc(x, m, 2*c + 1) == VET_IBC_REFLECT;
        if (rl || rh) {
          tg = 0.5*(rl ? 0.0 : FaceFlux(x, e, c, m, k, j, i, true)) + 0.5*(rh ? 0.0 :
               FaceFlux(x, e, c, m, k + d3[2], j + d3[1], i + d3[0], true));
        }
        // (the rate sx/(1 - w): continuous into w = 1's F = T, as the trunk's blend of
        // its faces; a jump there loses the sdirk2 order where w reaches 1, order_time)
        const Real sw = (w < 1.0) ? sx/(1.0 - w) : 0.0;
        const Real df = (w < 1.0) ?
            w*(q*fo + ae[c] + (ct + sw)*tg - (dd + sw)*x.hrf(m,c,k,j,i))/(dd + w*sw) :
            tg - x.hrf(m,c,k,j,i);
        x.hrf(m,c,k,j,i) += df;
        const Real a = (c == 0) ? CellVolume(x, m, k, j, i)*df*h*
                                  (q + x.op(m,VET_OP_T,k,j,i)/x.c) : 0.0;
        ps += a;
        pa += fabs(a);
        if (c == 2 && x.sph) {
          HrRingPut(x, rg, q, m, k, j, i, w, x.x1v(m,i)*x.tg(m,2,j), df);
        }
      }
      if (slopes && !x.cub) kk(m,VET_T2_F1+c,k,j,i) = (x.hrf(m,c,k,j,i) - fo)/h;
    }
    if (!x.cub) return;
    // (cs: the thin share of all three components, the rays' g in the frame of y
    // (CsFrame): no phi symmetry holds a vacuum cell's F_phi; phi's L_z: ring)
    Real qf[3][3], rh[3];
    const Real rc = CsFrame(x, m, k, j, i, qf);
    for (int c = 0; c < 3; ++c) rh[c] = qf[0][c];
    // (cs, L_z: each face's torque with its own lever (M_f x Pi_f)_z, single valued, in
    // place of the rows' (A_f X_c x Pi_f)_z: the difference goes into F_phi, so L_z
    // telescopes; radial momentum unchanged; M_f: CLG_M, an x1 face r_f A_f S/|S|)
    Real dl = 0.0;
    const Real v = CellVolume(x, m, k, j, i);
    const Real xc = x.x1v(m,i)*rh[0], yc = x.x1v(m,i)*rh[1];
    for (int dir = 0; dir < x.nf; ++dir) {
      for (int s = 0; s < 2; ++s) {
        const int kf = k + s*(dir == 2), jf = j + s*(dir == 1), iff = i + s*(dir == 0);
        const Real af = v*DivW(x, dir, m, k, j, i, s);
        Real sv[3], sa;   // (x1: the lever r_f S/|S|, along S: no isotropic torque)
        CsFaceS(x, dir, m, k, j, i, s, sv, sa);
        const Real mx = dir ? x.g.At<CLG_M>(m,3*(dir-1),kf,jf,iff)
                            : x.x1f(m,iff)*af*sv[0]/sa;
        const Real my = dir ? x.g.At<CLG_M>(m,3*(dir-1)+1,kf,jf,iff)
                            : x.x1f(m,iff)*af*sv[1]/sa;
        dl += (s ? 1.0 : -1.0)*((mx - af*xc)*HrPi(x, e, dir, 1, m, k, j, i, s) -
                                (my - af*yc)*HrPi(x, e, dir, 0, m, k, j, i, s));
      }
    }
    // (as a force density in the rows, before the thin share: the gas's absorption of it
    // included)
    const Real dq = dl/(v*rc*dd);
    for (int c = 0; c < 3; ++c) x.hrf(m,c,k,j,i) -= dq*qf[2][c];
    const Real w = 0.5*(x.fc[0](m,CLF_W,k,j,i) + x.fc[0](m,CLF_W,k,j,i+1));
    for (int b = 0; b < 3; ++b) {
      Real fb = 0.0, nb = 0.0;
      for (int c = 0; c < 3; ++c) {
        fb += qf[b][c]*x.hrf(m,c,k,j,i);
        nb += qf[b][c]*(q*fn[c] + ae[c]);
      }
      const Real tg = x.c*x.w(m,e,k,j,i)*x.hrg(m,b,k,j,i);
      const Real sw = (w < 1.0) ? sx/(1.0 - w) : 0.0;   // (as above)
      const Real df = (w < 1.0) ? w*(nb + (ct + sw)*tg - (dd + sw)*fb)/(dd + w*sw) :
                                  tg - fb;
      for (int c = 0; c < 3; ++c) x.hrf(m,c,k,j,i) += df*qf[b][c];
      const Real a = CellVolume(x, m, k, j, i)*df*h*(q + x.op(m,VET_OP_T,k,j,i)/x.c);
      if (b == 0) {ps += a; pa += fabs(a);}
      if (b == 2) HrRingPut(x, rg, q, m, k, j, i, w, rc, df);
    }
    Real sl[3];   // (the slopes in the frame of y, as u0's F)
    for (int c = 0; c < 3; ++c) {
      sl[c] = (x.hrf(m,c,k,j,i) - fn[c])/h;
    }
    ToHydroFrame(x, m, k, j, i, sl);
    for (int c = 0; c < 3 && slopes; ++c) kk(m,VET_T2_F1+c,k,j,i) = sl[c];
  };
  const int nt = (nmb1 + 1)*n3*n2*n1;
  if (diag) {
    Kokkos::parallel_reduce("cln_hrcf", Kokkos::RangePolicy<>(DevExeSpace(), 0, nt), row,
                            dp[0], dp[1]);
  } else {
    Kokkos::parallel_for("cln_hrcf", Kokkos::RangePolicy<>(DevExeSpace(), 0, nt),
    KOKKOS_LAMBDA(const int t) {Real ps = 0.0, pa = 0.0; row(t, ps, pa);});
  }
  Real tq = 0.0;
  if (rng) {   // (each ring's F_phi torque back as -w R d, d = sum N/sum D)
    DvceArray4D<Real> rb;
    HrRingSums(pmy_pack, x.cub, rg, rb, tq, !diag);
    par_for("cln_hrrc", DevExeSpace(), 0, nmb1, 0, n3 - 1, 0, n2 - 1, 0, n1 - 1,
    KOKKOS_LAMBDA(const int m, const int kr, const int jr, const int ir) {
      const int k = ks + kr, j = js + jr, i = is + ir, jb = x.cub ? 0 : jr;
      const Real s1 = rb(m,1,jb,ir);
      const Real d = (s1 > 0.0) ? rg(m,2,kr,jr,ir)*rb(m,0,jb,ir)/s1 : 0.0;
      Real qf[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}, sl[3];
      if (x.cub) CsFrame(x, m, k, j, i, qf);
      for (int c = 0; c < 3; ++c) {
        x.hrf(m,c,k,j,i) -= d*qf[2][c];
        sl[c] = -d*qf[2][c]/h;
      }
      ToHydroFrame(x, m, k, j, i, sl);
      for (int c = 0; c < 3 && slopes; ++c) kk(m,VET_T2_F1+c,k,j,i) += sl[c];
    });
  }
  if ((!x.sph && !x.cub) || !diag) return;
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, dp, 2, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
  if (global_variable::my_rank == 0) {
    std::printf("HRFLUX thin share cycle %d radial momentum added %.6e |.| %.6e (h %.6e)",
                pmy_pack->pmesh->ncycle, dp[0], dp[1], h);
    if (rng) std::printf(" L_z to the rings %.6e", tq);
    std::printf("\n");
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrFaceF
//! \brief hrflux_face_f (TDHOLO6 c3, tdholo/HANDBACK6.md ROUND 2), at WriteBack: each
//! face's F (CLF_N, WriteBack's f0x) is the energy flux Phi that moved E (CLF_PT;
//! FaceFlux on physical faces), so the energy flux is the momentum F exactly; inner faces
//! keep the telegraph branch's flux (HrBranch) as the next step's memory F_v (CLF_N + 3),
//! a converged solve's only; a sdirk2 stage's also its slope (CLF_KD, CLF_KD + 1), as
//! clean_stag_fkin's d (FluxMemoryInc), and both tied across MeshBlock faces (CsFaceTie).
//! The gas's drag is HrCellFlux's (called before): the rows' with the thin share

void RadiationVet::HrFaceF() {
  // (the memory's donor E_k at a MeshBlock face: its ghosts, as the face tie's owner reads
  // them; an sdirk2 stage's last E_k has none yet)
  GhostFill(cln_w, CLW_EK, 1, 0, 1);
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  SolveArgs x = MakeArgs();
  x.xq = -1;   // (xdonor: the central cross flux, as WriteBack's xc; else F_v has none)
  SolveArgs xz = x;
  xz.wz = true;   // (hrflux_trunk_telegraph: the telegraph branch, FaceFlux at w = 0)
  const bool dok = cln_dok, ff = hr_ff, tt = hr_tt;
  const int kd = (t2_solve == VET_T2S_NONE) ? 0 :
                 ((t2_solve == VET_T2S_STAGE1) ? CLF_KD + 1 : CLF_KD);
  for (int dir = 0; dir < x.nf; ++dir) {
    auto fc = (dir == 0) ? cln_fc1 : ((dir == 1) ? cln_fc2 : cln_fc3);
    const int di = (dir == 0), dj = (dir == 1), dk = (dir == 2);
    par_for("cln_hrff", DevExeSpace(), 0, nmb1, id.ks, id.ke+dk, id.js, id.je+dj, id.is,
            id.ie+di,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const bool b = IsBoundaryFace(x, dir, m, k, j, i);
      const Real f = b ? FaceFlux(x, CLW_X, dir, m, k, j, i, true) : fc(m,CLF_PT,k,j,i);
      // (hrflux_trunk_telegraph: the trunk's memory G, its face flux, of the (1 - w) branch)
      const Real v = b ? 0.0 : (tt ? FaceFlux(xz, CLW_X, dir, m, k, j, i, true)
                                   : HrBranch(x, CLW_X, dir, m, k, j, i));
      if (dok && kd > 0) fc(m,kd,k,j,i) = (v - fc(m,CLF_N+3,k,j,i))/x.h;
      if (dok) fc(m,CLF_N+3,k,j,i) = v;
      if (ff) fc(m,CLF_N,k,j,i) = f;
    });
  }
  CsFaceTie((kd > 0) ? 2 : 1, CLF_N + 3, kd);
  // (the force the gas takes this solve, sum V chi_T hr_f/c, printed)
  const int n1 = id.nx1, n2 = id.nx2, n3 = id.nx3, is = id.is, js = id.js, ks = id.ks;
  Real fg[3];
  for (int c = 0; c < 3; ++c) {
    Kokkos::parallel_reduce("cln_hrffg", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            (nmb1 + 1)*n3*n2*n1),
    KOKKOS_LAMBDA(const int t, Real &a) {
      const int i = is + t % n1, j = js + (t/n1) % n2, k = ks + (t/(n1*n2)) % n3;
      const int m = t/(n1*n2*n3);
      a += CellVolume(x, m, k, j, i)*x.op(m,VET_OP_T,k,j,i)*x.hrf(m,c,k,j,i)/x.c;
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
//! \brief hrflux: the solve's energy and momentum books (phase 0 before it, 1 after):
//!   res_E = d sum V (E + gas total energy) + h sum_bnd A Phi_out,
//!   res_p = d sum V F/c^2 + sum V dm_gas + h sum_bnd A Pi_out (each component: dm_gas
//!   the gas's share as CellMomentumChange gives it (h chi_T F/c), also where the gas is
//!   frozen;
//!   sph: less h sum V HrCurv, phi as L_z with HrLever's levers; cs: x, y and L_z),
//! relative to the sums of their magnitudes; printed once per solve (rank 0)

void RadiationVet::HrBooks(const int phase) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, nx1 = id.nx1, nx2 = id.nx2, nx3 = id.nx3;
  const int is = id.is, js = id.js, ks = id.ks, nkji = nx3*nx2*nx1;
  SolveArgs x = MakeArgs();
  FluidRef fl = FluidRef::Get(pmy_pack);
  auto uh = fl.u0;
  auto u0_ = u0;
  const Real ic2 = 1.0/(c_light*c_light), h = dt_sub;
  const bool bnd = (phase == 1);
  const bool stg = (t2_solve == VET_T2S_STAGE1 || t2_solve == VET_T2S_STAGE2);
  auto inc = t2inc;
  // q: 0..3 the state's E and momenta; 4..7 the boundary outflows; 8..11 magnitudes
  Real q[12];
  for (int n = 0; n < 12; ++n) {
    Real a = 0.0;
    if (!bnd && n >= 4 && n < 8) {q[n] = 0.0; continue;}   // (phase 0: no outflows)
    Kokkos::parallel_reduce("cln_hrbooks", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            nmb*nkji),
    KOKKOS_LAMBDA(const int idx, Real &sum) {
      int t = idx;
      const int i = t % nx1 + is;
      t /= nx1;
      const int j = t % nx2 + js;
      t /= nx2;
      const int k = t % nx3 + ks;
      const int m = t/nx3;
      const int c = n % 4;
      // (sph: L_z for phi, r sin(theta) V F_phi; HrLever)
      const Real v = CellVolume(x, m, k, j, i)*((x.sph && c == 3) ? x.x1v(m,i)*x.tg(m,2,j)
                                                                   : 1.0);
      // (cs: F Cartesian, u0's in the frame of y)
      auto fy = [&](const bool ad) {
        Real f[3];
        for (int b = 0; b < 3; ++b) {
          f[b] = u0_(m,VET_F1+b,k,j,i) + (ad ? inc(m,VET_T2_F1+b,k,j,i) : 0.0);
        }
        ToHydroFrame(x, m, k, j, i, f, true);
        // (cs, c = 3: L_z, (X x F)_z with X the cell centre)
        if (x.cub && c == 3) {
          return x.x1v(m,i)*(x.g.At<CLG_R>(m,0,k,j,i)*f[1] -
                             x.g.At<CLG_R>(m,1,k,j,i)*f[0]);
        }
        return f[c-1];
      };
      if (n < 4 || n >= 8) {
        // (a sdirk2 stage's phase 0: its old vector, with the increments t2inc)
        const bool ad = stg && !bnd && n < 4;
        const Real ie = ad ? inc(m,VET_T2_E,k,j,i) + inc(m,VET_T2_EN,k,j,i) : 0.0;
        const Real s = (c == 0) ? u0_(m,VET_E,k,j,i) + uh(m,IEN,k,j,i) + ie
                                : fy(ad)*ic2;
        sum += v*((n < 4) ? s : fabs(s));
        return;
      }
      if (!bnd) return;
      if (c > 0) {   // (the gas's share as it takes it: CellMomentumChange, callers' frame)
        Real dm[3], mg[3];
        CellMomentumChange(x, CLW_X, m, k, j, i, dm, mg);
        const Real g = (x.cub && c == 3) ? x.x1v(m,i)*(x.g.At<CLG_R>(m,0,k,j,i)*dm[1] -
                                                       x.g.At<CLG_R>(m,1,k,j,i)*dm[0])
                                         : dm[c-1];
        sum += v*g - h*v*HrCurv(x, CLW_X, c - 1, m, k, j, i);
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
          sum += (s ? 1.0 : -1.0)*h*v*DivW(x, dir, m, k, j, i, s)*f;
        }
      }
    }, Kokkos::Sum<Real>(a));
    q[n] = a;
  }
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, q, 12, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
  if (phase == 0) {
    for (int n = 0; n < 4; ++n) {hr_b0[n] = q[n]; hr_b0[4+n] = q[8+n];}
    // (the cell F rows' F, which the passes' gas momentum reads: F^n until HrCellFlux,
    // a restart's and a dt_retry's alike)
    if (hr_f.extent_int(0) != nmb) {
      Kokkos::realloc(hr_f, nmb, hr_ex ? 6 : 3, u0.extent_int(2), u0.extent_int(3),
                      u0.extent_int(4));   // (hrflux_expo: and F^n, HrCellFlux)
    }
    Kokkos::deep_copy(Kokkos::subview(hr_f, Kokkos::ALL, std::make_pair(0, 3), Kokkos::ALL,
                                      Kokkos::ALL, Kokkos::ALL),
                      Kokkos::subview(u0, Kokkos::ALL,
                                            std::make_pair(VET_F1, VET_F1 + 3),
                                            Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
    if (x.cub) {   // (cs: hr_f Cartesian)
      auto hf = hr_f;
      par_for("cln_hrf_cs", DevExeSpace(), 0, nmb - 1, ks, id.ke, js, id.je, is, id.ie,
      KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
        Real f[3] = {hf(m,0,k,j,i), hf(m,1,k,j,i), hf(m,2,k,j,i)};
        ToHydroFrame(x, m, k, j, i, f, true);
        for (int b = 0; b < 3; ++b) hf(m,b,k,j,i) = f[b];
      });
    }
    if (hr_ex) {
      Kokkos::deep_copy(Kokkos::subview(hr_f, Kokkos::ALL, std::make_pair(3, 6), Kokkos::ALL,
                                        Kokkos::ALL, Kokkos::ALL),
                        Kokkos::subview(hr_f, Kokkos::ALL, std::make_pair(0, 3), Kokkos::ALL,
                                        Kokkos::ALL, Kokkos::ALL));
    }
    return;
  }
  if (global_variable::my_rank != 0) return;
  Real r[4];
  for (int c = 0; c < 4; ++c) {
    const Real sc = hr_b0[4+c] + q[8+c] + fabs(q[4+c]);
    r[c] = (q[c] - hr_b0[c] + q[4+c])/((sc > 0.0) ? sc : 1.0);
  }
  std::printf("HRFLUX books cycle %d res_E %.3e res_p %.3e %.3e %.3e\n",
              pmy_pack->pmesh->ncycle, r[0], r[1], r[2], r[3]);
}

}  // namespace radvet
