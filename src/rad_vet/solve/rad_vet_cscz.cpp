//========================================================================================
// AthenaK astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_cscz.cpp
//! \brief <rad_vet>/csc_zones (FELIM3 stage C2, read only when named; needs csc): the
//! mesh is split once, at the first solve, into the DOM zone, whose state is C1's
//! intensities (rays/sc_csc.cpp), and the MOM zone, the staggered E rows with no thin
//! share (w = 0) and F = F^H per face (the F solve without dissipation).  DOM where the
//! rays' cell measure g exceeds closure_w_c0 (w_c > 0) and tau_c = chi_T V/A_x1 <
//! csc_tau_s.
//!  - Interface face (MOM cell m, DOM cell q): one-sided, J+ = c h+-_f E_m + max(a_nu,
//!    0) E_m out of m (the rays' half range, w = 1 with q's share 0, and the advected
//!    a E), no momentum state (its F^H share of m undone); m's gas takes the half-cell
//!    force h A/V (D_nn E_m nu - T_face.nu).
//!  - J+ enters m's DOM readers as m's value P_d (C1's csc_ps), a lagged P1 shape
//!    scaled so that they gain exactly what m's row lost (the adjoint loss csc_lz).
//!  - G: the DOM outflow into m of the last step (C1's csc_gm, exact buffer), m's esrc.
//!  - DOM: C1's step, O(v/c) mixed frame (felim3/DESIGN.md 9): the gas's beta (csc_bv),
//!    the lagged comoving source kappa_P a T^4 + chi_s J0 (csc_sr); with csc_dom_gas its
//!    gas takes the step's exchange csc_xe (energy, momentum; explicit: eint <= 0
//!    counted, no clip; unstable for light gas until C3), else it stays frozen (booked).
//!  - MOM rows: closure_consistency's F solve with memory d_f and work (fkin, fwork), the
//!    carriers of the steady state (WB); not fwb and its flux cone (booked momentum).
//! Per step: energy and momentum ledgers (CSCZ budget): residual of the MOM radiation
//! (E, face momenta of MOM-MOM faces) + gas against esrc (G in), J+ out and its momentum,
//! and the physical faces; the DOM's is C1's CSC budget line (its "from MOM" = J+ out).
//!
//!  called from: rad_vet_tasks.cpp (StageSolve), solve/rad_vet_solver.cpp
//!  calls into: grid/rad_vet_bvals.cpp

#include <cstdio>
#include <string>
#include <utility>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/grid/rad_vet_reduce.hpp"
#include "utils/p_ledger.hpp"
#include "utils/repro_sum.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscZones
//! \brief once per run: what C2 covers (named FATAL otherwise); the fixed zones from
//! the first closure (a restart: the file's)

void RadiationVet::CscZones() {
  // (the rays' geometry and exchanges first, as CscStep: a restart's first solve builds
  // the zones before any sweep, and a ghost fill before VetRayInit breaks its exchange)
  if (!vgd_on && vgd_slab < 0) ScSlabSelect();
  if (!vray_ready) VetRayInit();
  std::string lack;
  if (esrc_on && !csc_zm.is_allocated()) lack += " a problem's esrc (it carries G);";
  if (force_ref != VET_FREF_NONE && force_ref != VET_FREF_CLEAN) {
    lack += " force_reference other than clean;";
  }
  if (!lack.empty()) RadVetFatal("<rad_vet>/csc_zones: C2 does not cover" + lack);
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack;
  const int c3 = u0.extent_int(2), c2 = u0.extent_int(3), c1 = u0.extent_int(4);
  Kokkos::realloc(esrc, nmb, c3, c2, c1);
  esrc_on = true;
  auto z = cscz_z;
  const Real c0 = cln_c0, ts = cscz_taus;
  if (cscz_z.extent_int(0) != nmb) {
    Kokkos::realloc(cscz_z, nmb, kCsczN, c3, c2, c1);
    z = cscz_z;
    const SolveArgs *px = DevArgs(MakeArgs(), 0);
    SolveFor("cscz_zone", nmb - 1, id.ks, id.ke, id.js, id.je, id.is, id.ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const SolveArgs &x = *px;
      const Real tau = x.op(m,VET_OP_T,k,j,i)/DivW(x, 0, m, k, j, i, 0);
      z(m,0,k,j,i) = (ThinG(x, 0, m, k, j, i, k, j, i) > c0 && tau < ts) ? 1.0 : 0.0;
    });
  }
  GhostFill(cscz_z, 0, 1);
  if (cscz_rz) GhostFill(cscz_z, 8, 1);   // (C4's stamps: rad_vet_flux.cpp)
  // C1's zone map, the MOM cells' values P, the DOM source (rays/sc_csc.cpp)
  Kokkos::realloc(csc_zm, nmb, c3, c2, c1);
  Kokkos::realloc(csc_sr, nmb, c3, c2, c1);
  auto zm = csc_zm;
  par_for("cscz_zm", DevExeSpace(), 0, nmb - 1, 0, c3 - 1, 0, c2 - 1, 0, c1 - 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    zm(m,k,j,i) = (z(m,0,k,j,i) > 0.0) ? 1 : 0;
  });
  // (P on C1's st slots: CscPack, also when CscInit came before the zones)
  if (!csc_lt.is_allocated()) CscInit();
  if (!csc_ps.is_allocated()) CscPack();
  const int nf = MakeArgs().nf;
  const auto n = GlobalSums(pmy_pack, "cscz_count", 2,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &s0, Real &s1) {
    s0 += z(m,0,k,j,i);
    for (int d = 0; d < nf; ++d) {
      s1 += (z(m,0,k,j,i) != z(m,0,k-(d == 2),j-(d == 1),i-(d == 0))) ? 1.0 : 0.0;
    }
  });
  auto &mi = pmy_pack->pmesh->mesh_indcs;
  cscz_all = (n[0] == static_cast<Real>(mi.nx1)*mi.nx2*mi.nx3);
  if (global_variable::my_rank == 0) {
    std::printf("<rad_vet> csc_zones: %.0f DOM cells (g > %.3g, tau_c < %.3g), %.0f "
                "interface faces (lower faces)\n", n[0], c0, ts, n[1]);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscZFaceJ
//! \brief after an F solve: an interface face's stored F (CLF_N, F^H CLF_N + 2) is its
//! J+, the flux the E rows and CscZAfter use, so the write-back's face terms (momentum,
//! work) are of the same flux (the F solve runs it as a MOM face)

void RadiationVet::CscZFaceJ(const int e) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const SolveArgs *px = DevArgs(MakeArgs(), 0);
  auto z = cscz_z;
  for (int dir = 0; dir < MakeArgs().nf; ++dir) {
    auto fc = (dir == 0) ? cln_fc1 : ((dir == 1) ? cln_fc2 : cln_fc3);
    const int di = (dir == 0), dj = (dir == 1), dk = (dir == 2);
    SolveFor("cscz_facej", pmy_pack->nmb_thispack - 1, id.ks, id.ke+dk, id.js, id.je+dj,
             id.is, id.ie+di,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const SolveArgs &x = *px;
      if (z(m,0,k-dk,j-dj,i-di) == z(m,0,k,j,i) || IsBoundaryFace(x, dir, m, k, j, i)) {
        return;
      }
      fc(m,CLF_N,k,j,i) = FaceFlux(x, e, dir, m, k, j, i, true);
      fc(m,CLF_N+2,k,j,i) = fc(m,CLF_N,k,j,i);
    });
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscZFaces
//! \brief end of FaceCoefficients: w = 0 (MOM), an interface face w = 1 with the DOM
//! side's half range 0: its energy flux is c h+- E_m of the MOM cell alone, h+- the MOM
//! cell's own (no reconstruction toward the DOM cell, whose closure is not the MOM's)

void RadiationVet::CscZFaces() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nf = MakeArgs().nf;
  auto z = cscz_z;
  auto cs = cln_s;
  const SolveArgs *px = DevArgs(MakeArgs(), 0);
  for (int dir = 0; dir < nf; ++dir) {
    auto fc = (dir == 0) ? cln_fc1 : ((dir == 1) ? cln_fc2 : cln_fc3);
    const int di = (dir == 0), dj = (dir == 1), dk = (dir == 2);
    SolveFor("cscz_faces", pmy_pack->nmb_thispack - 1, id.ks, id.ke+dk, id.js, id.je+dj,
             id.is, id.ie+di,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const Real zl = z(m,0,k-dk,j-dj,i-di), zr = z(m,0,k,j,i);
      fc(m,CLF_W,k,j,i) = (zl != zr) ? 1.0 : 0.0;
      // (a physical face's ghost carries no closure: its half ranges stay)
      const bool bf = IsBoundaryFace(*px, dir, m, k, j, i);
      if (zl > zr) {
        fc(m,CLF_HP,k,j,i) = 0.0;
        if (!bf) fc(m,CLF_HM,k,j,i) = cs(m,CLN_HM+dir,k,j,i);
      }
      if (zr > zl) {
        fc(m,CLF_HM,k,j,i) = 0.0;
        if (!bf) fc(m,CLF_HP,k,j,i) = cs(m,CLN_HP+dir,k-dk,j-dj,i-di);
      }
    });
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscZBefore
//! \brief after the stage closure: the zones (first solve of a run); the G buffer (the
//! last DOM step's outflow into each MOM cell, an amount: dt_retry restores it) as esrc
//! over this step; the gas, radiation and face momenta at the solve start (ledger, DOM
//! gas)

void RadiationVet::CscZBefore() {
  // (also after a dt_retry of the run's first step: its checkpoint had no zone, G, esrc)
  if (!csc_zm.is_allocated() || !cscz_z.is_allocated() || !esrc.is_allocated()) {
    CscZones();
  }
  auto &id = pmy_pack->pmesh->mb_indcs;
  auto z = cscz_z;
  auto es = esrc;
  // (steady_init's last pass made the amounts in transit for cscz_gdt: a dt_retry
  // restores it with the G buffer)
  if (cscz_gdt > 0.0 && !cln_insteady) CscZSteadyDt(dt_sub/cscz_gdt);
  cscz_gdt = 0.0;
  const Real cl = c_light/dt_sub;
  par_for("cscz_esrc", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke, id.js,
          id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    es(m,k,j,i) = (z(m,0,k,j,i) > 0.0) ? 0.0 : cl*z(m,1,k,j,i);
  });
  cscz_cap = (force_ref == VET_FREF_CLEAN) && !cln_fref_set && !cln_vzero;
  // a DOM cell's row is inert in the staggered solve: no exchange with its gas (its
  // kappa_P, kappa_E rho back in CscZAfter), so no verdict of the solve comes from it
  if (!cscz_o.is_allocated()) {
    Kokkos::realloc(cscz_o, pmy_pack->nmb_thispack, 2, u0.extent_int(2), u0.extent_int(3),
                    u0.extent_int(4));
  }
  auto op = opac;
  auto so = cscz_o;
  par_for("cscz_inert", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke,
          id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    if (!(z(m,0,k,j,i) > 0.0)) return;
    for (int n = 0; n < 2; ++n) {
      so(m,n,k,j,i) = op(m,VET_OP_P+n,k,j,i);
      op(m,VET_OP_P+n,k,j,i) = 0.0;
    }
  });
  FluidRef fl = FluidRef::Get(pmy_pack);
  for (auto &a : {std::make_pair(&cscz_u, fl.u0), std::make_pair(&cscz_r, u0)}) {
    if (!a.first->is_allocated()) {
      Kokkos::realloc(*a.first, a.second.extent_int(0), a.second.extent_int(1),
                      a.second.extent_int(2), a.second.extent_int(3),
                      a.second.extent_int(4));
    }
    Kokkos::deep_copy(DevExeSpace(), *a.first, a.second);
  }
  const DvceArray4D<Real> f0[3] = {f0x1, f0x2, f0x3};
  for (int d = 0; d < MakeArgs().nf; ++d) {
    if (!cscz_f[d].is_allocated()) {
      Kokkos::realloc(cscz_f[d], f0[d].extent_int(0), f0[d].extent_int(1),
                      f0[d].extent_int(2), f0[d].extent_int(3));
    }
    Kokkos::deep_copy(DevExeSpace(), cscz_f[d], f0[d]);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscZSteadyDt
//! \brief a step change after a steady_init pass (dt -> r dt: in its passes, at the
//! run's first step): the amounts in transit of that pass x r, the G buffer and, unless
//! swept since (a dt_retry of the first step), the mirror walls' channels n .. 2n - 1;
//! the next step reads that pass's state as I^n (its swap fires)

void RadiationVet::CscZSteadyDt(const Real r) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  auto z = cscz_z;
  auto nx_ = csc_nx;
  auto st_ = csc_k.st;
  if (cln_insteady) csc_t = -1.0e300;
  const int n = vgd_n, nw = (csc_mir && csc_t < -1.0e299) ? n : 0;
  par_for("cscz_steady_end", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke,
          id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    for (int c = 1; c < 5; ++c) z(m,c,k,j,i) *= r;
    const int sl = st_(m,k,j,i);
    for (int d = n; d < ((sl < 0) ? n : n + nw); ++d) nx_(sl,d) *= r;
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscZPledger
//! \brief p_ledger's P (Sums): the radiation momentum r (P components) less the faces
//! with a DOM side, plus each DOM cell's state V F/c^2 and the G buffer in transit,
//! V z(2..4) (with its MOM cell)

void RadiationVet::CscZPledger(Real r[3]) {
  // (a restart's first mark comes before the first solve: the zones and C1's tables
  // first, as that solve would build them)
  if (!csc_zm.is_allocated()) CscZones();
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, js = id.js, ks = id.ks;
  const int nx1 = id.nx1, nx2 = id.nx2, nx3 = id.nx3, nkji = nx3*nx2*nx1;
  const bool sph = pmy_pack->pmesh->use_spherical_polar;
  const int nc = sph ? 1 : MakeArgs().nf;
  auto z = cscz_z;
  auto u0_ = u0;
  auto vol = pmy_pack->pcoord->volume;
  auto &sz = pmy_pack->pmb->mb_size;
  const DvceArray4D<Real> fn[3] = {f0x1, f0x2, f0x3};
  const CscGeo g = csc_k.g;
  auto o_ = vgd_lg.o;
  const Real ci2 = 1.0/(c_light*c_light);
  repro::ReproVal<3> v;
  Kokkos::parallel_reduce("cscz_pledger", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          pmy_pack->nmb_thispack*nkji),
  KOKKOS_LAMBDA(const int idx, repro::ReproVal<3> &a) {
    const int i = idx % nx1 + is, j = (idx/nx1) % nx2 + js;
    const int k = (idx/(nx1*nx2)) % nx3 + ks, m = idx/nkji;
    const auto &d = sz.d_view(m);
    const Real w = sph ? vol(m,k,j,i) : d.dx1*d.dx2*d.dx3;   // (Sums' V)
    const bool dom = z(m,0,k,j,i) > 0.0;
    Real q[3][3];
    g.Frame(o_(m,0) + j - js, o_(m,1) + k - ks, q);
    for (int c = 0; c < nc; ++c) {
      const int dk = (c == 2), dj = (c == 1), di = (c == 0);
      Real s = (dom ? w*ci2*u0_(m,VET_F1+c,k,j,i) : 0.0) +
               w*(q[c][0]*z(m,2,k,j,i) + q[c][1]*z(m,3,k,j,i) + q[c][2]*z(m,4,k,j,i));
      for (int e = 0; e < 2; ++e) {
        const bool zo = z(m,0,k+(2*e-1)*dk,j+(2*e-1)*dj,i+(2*e-1)*di) > 0.0;
        if (dom || zo) s -= 0.5*w*ci2*fn[c](m,k+e*dk,j+e*dj,i+e*di);
      }
      a.s[c].Add(s);
    }
  }, repro::ReproRed<3, Kokkos::HostSpace>(v));
  repro::AllMerge(v.s, 3);
  for (int c = 0; c < nc; ++c) r[c] += v.s[c].Value();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscZRezone
//! \brief C4, the MOM side (felim3/DESIGN.md 11; csc_rezone, read only when named):
//! at the end of an accepted step, every csc_rz_every steps, the field moves the zones.
//! f = |F|/(cE) and d = max |eig(D - I/3)| (DOM: its rays; MOM: E, the cell F and the
//! closure's D): DOM -> MOM where f < f_lo and d < d_lo, MOM -> DOM where f > f_hi or
//! d > d_hi (ties stay), at most once per csc_rz_dwell steps (stamp z 8) and only beside
//! a face neighbour of the target zone; a DOM cell with tau_c > csc_rz_tau_max and an
//! isotropic field goes MOM without those two (counted).
//!  - MOM -> DOM (m): V E + its G, and the momentum of its MOM-MOM faces (all of a face
//!    whose other cell stays MOM, half of one whose other cell turns DOM too) to C1's
//!    CscToDom; what the rays do not hold waits in z 1..4 for m's gas (CscZAfter); the
//!    half-cell reference z 5..7 joins the gas's reference.
//!  - DOM -> MOM (q): C1's CscFromDom; V E to E, the momentum along each axis onto q's
//!    faces that turn MOM-MOM (split by V_f), the rest to q's G buffer (its gas, next
//!    step); such a face's memory d restarts at its steady value at the next solution
//!    (rad_vet_flux.cpp).
//! Then the map (csc_zm) and C1's tables, rebuilt and rebalanced as a restart does; the
//! faces, P and G follow at the next solve

void RadiationVet::CscZRezone() {
  Mesh *pm = pmy_pack->pmesh;
  const int nc1 = pm->ncycle + 1;
  if (!cscz_z.is_allocated() || nc1 % static_cast<int>(cscz_rzk[5]) != 0) return;
  auto &id = pm->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, js = id.js, ks = id.ks, nd = vgd_n;
  const int c3 = u0.extent_int(2), c2 = u0.extent_int(3), c1 = u0.extent_int(4);
  const SolveArgs x0 = MakeArgs();
  const SolveArgs *px = DevArgs(x0, 0);
  const int nf = x0.nf;
  auto z = cscz_z, u0_ = u0, cs = cln_s;
  auto nx_ = csc_nx;
  auto st_ = csc_k.st;   // (a DOM cell has a slot)
  auto dir_ = vgd_dir;
  auto o_ = vgd_lg.o;
  const CscGeo g = csc_k.g;
  const Real cl = c_light, flo = cscz_rzk[0], fhi = cscz_rzk[1], dlo = cscz_rzk[2];
  const Real dhi = cscz_rzk[3], dw = cscz_rzk[4], tmx = cscz_rzk[6];
  // s(m, 0..3): 0 the switch (+1 to DOM, -1 to MOM), 1..3 a DOM -> MOM cell's dF on each
  // of its faces along that axis that turns MOM-MOM (ghosts: a face reads both cells')
  DvceArray5D<Real> s("cscz_rz", nmb, 4, c3, c2, c1);
  DvceArray4D<int> sw("cscz_rz_sw", nmb, c3, c2, c1);
  const auto pol = Kokkos::MDRangePolicy<Kokkos::Rank<4>>(DevExeSpace(),
                   {0, id.ks, id.js, id.is}, {nmb, id.ke + 1, id.je + 1, id.ie + 1});
  int nc[3] = {0, 0, 0};   // to DOM, to MOM, of them by the tau guard
  Kokkos::parallel_reduce("cscz_rz_crit", pol,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, int &a0, int &a1,
                int &a2) {
    const SolveArgs &x = *px;
    const bool dom = z(m,0,k,j,i) > 0.0;
    // E, |F|/c and D (11 22 33 12 13 23)
    Real e = 0.0, f[3] = {0.0, 0.0, 0.0}, a[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    if (dom) {
      for (int d = 0; d < nd; ++d) {
        const Real w = dir_(d,3)*nx_(st_(m,k,j,i),d);
        const Real o[3] = {dir_(d,0), dir_(d,1), dir_(d,2)};
        e += w;
        for (int c = 0; c < 3; ++c) {f[c] += w*o[c]; a[c] += w*o[c]*o[c];}
        a[3] += w*o[0]*o[1];
        a[4] += w*o[0]*o[2];
        a[5] += w*o[1]*o[2];
      }
      for (int c = 0; c < 6; ++c) {a[c] = (e > 0.0) ? a[c]/e : 0.0;}
    } else {
      e = u0_(m,VET_E,k,j,i);
      for (int c = 0; c < 3; ++c) {f[c] = u0_(m,VET_F1+c,k,j,i)/cl;}
      for (int c = 0; c < 6; ++c) {a[c] = cs(m,CLN_D11+c,k,j,i);}
    }
    const Real ff = (e > 0.0) ? sqrt(SQR(f[0]) + SQR(f[1]) + SQR(f[2]))/e : 0.0;
    // max |eigenvalue| of D - I/3: its mean p, the rest's r cos(t - 2 pi l/3)
    const Real p = (a[0] + a[1] + a[2])/3.0, b0 = a[0] - p, b1 = a[1] - p, b2 = a[2] - p;
    const Real j2 = 0.5*(SQR(b0) + SQR(b1) + SQR(b2)) + SQR(a[3]) + SQR(a[4]) + SQR(a[5]);
    const Real j3 = b0*b1*b2 + 2.0*a[3]*a[4]*a[5] - b0*SQR(a[5]) - b1*SQR(a[4]) -
                    b2*SQR(a[3]);
    const Real r = 2.0*sqrt(j2/3.0);
    const Real t = (j2 > 0.0) ? acos(fmin(fmax(0.5*j3*pow(3.0/j2, 1.5), -1.0), 1.0))/3.0
                              : 0.0;
    Real dd = 0.0;
    for (int l = 0; l < 3; ++l) {
      dd = fmax(dd, fabs(p - 1.0/3.0 + r*cos(t - 2.0943951023931953*l)));
    }
    const bool iso = ff < flo && dd < dlo;
    const bool frc = dom && iso && x.op(m,VET_OP_T,k,j,i)/DivW(x, 0, m, k, j, i, 0) > tmx;
    bool nb = false;   // a face neighbour in the other zone
    for (int n = 0; n < nf; ++n) {
      const int dk = (n == 2), dj = (n == 1), di = (n == 0);
      nb = nb || (z(m,0,k-dk,j-dj,i-di) > 0.0) != dom ||
           (z(m,0,k+dk,j+dj,i+di) > 0.0) != dom;
    }
    const bool ok = nb && (z(m,8,k,j,i) <= 0.0 || nc1 - z(m,8,k,j,i) >= dw);
    const int w = (dom && iso && (ok || frc)) ? -1 : ((!dom && !iso &&
                  (ff > fhi || dd > dhi) && ok) ? 1 : 0);
    sw(m,k,j,i) = w;
    s(m,0,k,j,i) = w;
    a0 += (w == 1);
    a1 += (w == -1);
    a2 += (w == -1 && !ok);
  }, nc[0], nc[1], nc[2]);
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, nc, 3, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
#endif
  // no swap: a cell does not switch beside a face neighbour switching the other way
  // (their interface face would change sides); both stay this time, counted
  GhostFill(s, 0, 1, false);
  int nv[2] = {0, 0};
  Kokkos::parallel_reduce("cscz_rz_noswap", pol,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, int &a0, int &a1) {
    const int w = sw(m,k,j,i);
    bool sp = false;
    for (int n = 0; n < nf && w != 0; ++n) {
      const int dk = (n == 2), dj = (n == 1), di = (n == 0);
      sp = sp || s(m,0,k-dk,j-dj,i-di) == -w || s(m,0,k+dk,j+dj,i+di) == -w;
    }
    if (!sp) return;
    sw(m,k,j,i) = 0;
    a0 += (w > 0);
    a1 += (w < 0);
  }, nv[0], nv[1]);
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, nv, 2, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
#endif
  // no MOM island: a switch that would leave a MOM cell with no MOM face neighbour is
  // held (the DOM -> MOM cell itself, or the MOM -> DOM cells around it), counted
  auto copy = [&]() {
    par_for("cscz_rz_sw", DevExeSpace(), 0, nmb - 1, id.ks, id.ke, id.js, id.je, id.is,
            id.ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      s(m,0,k,j,i) = sw(m,k,j,i);
    });
    GhostFill(s, 0, 1, false);
  };
  copy();
  int ni[2] = {0, 0};
  Kokkos::parallel_reduce("cscz_rz_noisle", pol,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, int &a0, int &a1) {
    const int w = sw(m,k,j,i);
    auto dom = [&](const int kk, const int jj, const int ii) {   // (after the switch)
      return (s(m,0,kk,jj,ii) != 0.0) ? s(m,0,kk,jj,ii) > 0.0 : z(m,0,kk,jj,ii) > 0.0;
    };
    auto isle = [&](const int kk, const int jj, const int ii) {
      bool q = !dom(kk, jj, ii);
      for (int n = 0; n < nf && q; ++n) {
        const int dk = (n == 2), dj = (n == 1), di = (n == 0);
        q = dom(kk-dk, jj-dj, ii-di) && dom(kk+dk, jj+dj, ii+di);
      }
      return q;
    };
    bool hd = (w < 0) && isle(k, j, i);
    for (int n = 0; n < nf && w > 0 && !hd; ++n) {
      const int dk = (n == 2), dj = (n == 1), di = (n == 0);
      hd = isle(k-dk, j-dj, i-di) || isle(k+dk, j+dj, i+di);
    }
    if (!hd) return;
    sw(m,k,j,i) = 0;
    a0 += (w > 0);
    a1 += (w < 0);
  }, ni[0], ni[1]);
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, ni, 2, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
#endif
  nc[0] -= nv[0] + ni[0];
  nc[1] -= nv[1] + ni[1];
  nv[0] += ni[0];
  nv[1] += ni[1];
  if (nc[0] + nc[1] == 0) {
    if (global_variable::my_rank == 0) {
      std::printf("CSCZ rezone cycle %d: no switch (held %d)\n", nc1, nv[0] + nv[1]);
    }
    return;
  }
  if (ni[0] + ni[1] > 0) copy();
  // MOM -> DOM: the amounts V E + G and V F/c of its faces (m's frame -> Cartesian)
  DvceArray5D<Real> em("cscz_rz_em", nmb, 4, c3, c2, c1), rm("cscz_rz_rem", nmb, 4, c3,
                                                                c2, c1);
  const DvceArray4D<Real> fn[3] = {f0x1, f0x2, f0x3};
  auto cx1f = (vgd_slab == 1) ? vgd_sx1f : pmy_pack->pcoord->xx1f;   // (C1's V: g.Vol)
  auto fr = cln_fref;
  const bool fra = (force_ref == VET_FREF_CLEAN) && cln_fref.extent_int(0) > 0;
  par_for("cscz_rz_tod", DevExeSpace(), 0, nmb - 1, id.ks, id.ke, id.js, id.je, id.is,
          id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    if (sw(m,k,j,i) != 1) return;
    const SolveArgs &x = *px;
    const Real vol = CellVolume(x, m, k, j, i);
    Real p[3] = {0.0, 0.0, 0.0}, q[3][3];
    for (int n = 0; n < nf; ++n) {
      const int dk = (n == 2), dj = (n == 1), di = (n == 0);
      for (int t = 0; t < 2; ++t) {
        const int kn = k + (2*t - 1)*dk, jn = j + (2*t - 1)*dj, in = i + (2*t - 1)*di;
        if (IsBoundaryFace(x, n, m, k + t*dk, j + t*dj, i + t*di) ||
            z(m,0,kn,jn,in) > 0.0) continue;
        p[n] += ((s(m,0,kn,jn,in) > 0.0) ? 0.25 : 0.5)*
                (vol + CellVolume(x, m, kn, jn, in))*
                fn[n](m,k+t*dk,j+t*dj,i+t*di)/(cl*cl);
      }
    }
    g.Frame(o_(m,0) + j - js, o_(m,1) + k - ks, q);
    const Real gv = g.Vol(cx1f, m, i, o_(m,0) + j - js), rv = gv/vol;
    em(m,0,k,j,i) = gv*(u0_(m,VET_E,k,j,i) + cl*z(m,1,k,j,i));
    for (int c = 0; c < 3; ++c) {
      em(m,1+c,k,j,i) = cl*(rv*(q[0][c]*p[0] + q[1][c]*p[1] + q[2][c]*p[2]) +
                            gv*z(m,2+c,k,j,i));
      if (fra) fr(m,c,k,j,i) += z(m,5+c,k,j,i);
      z(m,5+c,k,j,i) = 0.0;
    }
  });
  CscToDom(sw, em, rm);
  CscFromDom(sw, em);
  // the new states; a DOM -> MOM cell's momentum along each axis: dF = c^2 p_n/sum V_f
  // on its faces that turn MOM-MOM, the rest (no such face) to its G buffer
  Real cv[3] = {0.0, 0.0, 0.0};   // E to DOM, to MOM, |p| to the gas
  Kokkos::parallel_reduce("cscz_rz_conv", pol,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &a0, Real &a1,
                Real &a2) {
    const int w = sw(m,k,j,i);
    if (w == 0) return;
    const SolveArgs &x = *px;
    const Real vol = CellVolume(x, m, k, j, i);
    const Real gv = g.Vol(cx1f, m, i, o_(m,0) + j - js), rv = gv/vol;
    Real q[3][3], r[3] = {0.0, 0.0, 0.0};
    g.Frame(o_(m,0) + j - js, o_(m,1) + k - ks, q);
    if (w == 1) {
      a0 += em(m,0,k,j,i)/rv;
      a2 += sqrt(SQR(rm(m,1,k,j,i)) + SQR(rm(m,2,k,j,i)) + SQR(rm(m,3,k,j,i)))/(cl*rv);
      u0_(m,VET_E,k,j,i) = (em(m,0,k,j,i) - rm(m,0,k,j,i))/gv;
      for (int n = 0; n < 3; ++n) {
        Real h = 0.0;
        for (int c = 0; c < 3; ++c) {h += q[n][c]*(em(m,1+c,k,j,i) - rm(m,1+c,k,j,i));}
        u0_(m,VET_F1+n,k,j,i) = cl*h/gv;
      }
      for (int c = 0; c < 4; ++c) {z(m,1+c,k,j,i) = rm(m,c,k,j,i)/(cl*gv);}
      return;
    }
    a1 += em(m,0,k,j,i)/rv;
    u0_(m,VET_E,k,j,i) = em(m,0,k,j,i)/gv;
    for (int n = 0; n < 3; ++n) {
      const Real pn = (q[n][0]*em(m,1,k,j,i) + q[n][1]*em(m,2,k,j,i) +
                       q[n][2]*em(m,3,k,j,i))/(cl*rv);
      const int dk = (n == 2), dj = (n == 1), di = (n == 0);
      Real vs = 0.0;
      for (int t = 0; t < 2 && n < nf; ++t) {
        const int kn = k + (2*t - 1)*dk, jn = j + (2*t - 1)*dj, in = i + (2*t - 1)*di;
        const Real sn = s(m,0,kn,jn,in);
        if ((sn < 0.0 || (sn == 0.0 && !(z(m,0,kn,jn,in) > 0.0))) &&
            !IsBoundaryFace(x, n, m, k + t*dk, j + t*dj, i + t*di)) {
          vs += 0.5*(vol + CellVolume(x, m, kn, jn, in));
        }
      }
      u0_(m,VET_F1+n,k,j,i) = cl*cl*pn/vol;
      s(m,1+n,k,j,i) = (vs > 0.0) ? cl*cl*pn/vs : 0.0;
      for (int c = 0; c < 3 && !(vs > 0.0); ++c) {r[c] += q[n][c]*pn;}
    }
    for (int c = 0; c < 3; ++c) {z(m,2+c,k,j,i) = r[c]/vol;}
    for (int c = 0; c < 3; ++c) {z(m,5+c,k,j,i) = 0.0;}
    a2 += sqrt(SQR(r[0]) + SQR(r[1]) + SQR(r[2]));
  }, cv[0], cv[1], cv[2]);
  GhostFill(s, 1, 3, false);
  // faces beside a switched cell: one that turns MOM-MOM takes its cells' dF, memory d 0
  // until the next solution; the others hold no momentum state (taken above): F 0
  const bool fk = cln_fkin;
  int nfm = 0;
  for (int dir = 0; dir < nf; ++dir) {
    auto fc = (dir == 0) ? cln_fc1 : ((dir == 1) ? cln_fc2 : cln_fc3);
    auto ff = fn[dir];
    const int di = (dir == 0), dj = (dir == 1), dk = (dir == 2);
    int nm = 0;
    Kokkos::parallel_reduce("cscz_rz_faces", Kokkos::MDRangePolicy<Kokkos::Rank<4>>(
                            DevExeSpace(), {0, id.ks, id.js, id.is},
                            {nmb, id.ke + 1 + dk, id.je + 1 + dj, id.ie + 1 + di}),
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, int &a) {
      const SolveArgs &x = *px;
      if (IsBoundaryFace(x, dir, m, k, j, i)) return;
      auto nz = [&](const int kk, const int jj, const int ii) {   // (DOM after)
        return (s(m,0,kk,jj,ii) != 0.0) ? s(m,0,kk,jj,ii) > 0.0 : z(m,0,kk,jj,ii) > 0.0;
      };
      if (s(m,0,k-dk,j-dj,i-di) == 0.0 && s(m,0,k,j,i) == 0.0) return;
      const bool nw = !nz(k-dk, j-dj, i-di) && !nz(k, j, i);
      ff(m,k,j,i) = nw ? s(m,1+dir,k-dk,j-dj,i-di) + s(m,1+dir,k,j,i) : 0.0;
      for (int c = 0; c < 3 && fk; ++c) {
        fc(m,(c == 0) ? CLF_N + 3 : CLF_KD + c - 1,k,j,i) = 0.0;
      }
      a += nw;
    }, nm);
    nfm += nm;
  }
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, cv, 3, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, &nfm, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
#endif
  // the map, the stamps; C1's tables
  par_for("cscz_rz_map", DevExeSpace(), 0, nmb - 1, id.ks, id.ke, id.js, id.je, id.is,
          id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    if (sw(m,k,j,i) == 0) return;
    z(m,0,k,j,i) = (sw(m,k,j,i) > 0) ? 1.0 : 0.0;
    z(m,8,k,j,i) = nc1;
  });
  GhostFill(cscz_z, 0, 1);
  GhostFill(cscz_z, 8, 1);
  GhostFill(u0, VET_E, 4, false);
  auto zm = csc_zm;
  par_for("cscz_rz_zm", DevExeSpace(), 0, nmb - 1, 0, c3 - 1, 0, c2 - 1, 0, c1 - 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    zm(m,k,j,i) = (z(m,0,k,j,i) > 0.0) ? 1 : 0;
  });
  // (the full tables and, at the next DOM step, the balance phi: phi depends on the map
  // (a MOM donor gives 1), so this is what a restart from here builds)
  csc_bal = false;
  CscZoneMap();
  CscBuild();
  const auto n = GlobalSums(pmy_pack, "cscz_rz_n", 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &s0, Real &) {
    s0 += z(m,0,k,j,i);
  });
  auto &mi = pm->mesh_indcs;
  cscz_all = (n[0] == static_cast<Real>(mi.nx1)*mi.nx2*mi.nx3);
  if (global_variable::my_rank == 0) {
    std::printf("CSCZ rezone cycle %d: to DOM %d (V E %.6e), to MOM %d (V E %.6e; tau "
                "guard %d), |p| to the gas %.3e, new MOM-MOM faces %d, DOM cells %.0f, "
                "held (swaps, islands) %d\n", nc1, nc[0], cv[0], nc[1], cv[1], nc[2],
                cv[2], nfm, n[0], nv[0] + nv[1]);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscZAfter
//! \brief after the write-back: a DOM cell's gas and radiation back to the solve start,
//! its source; a MOM cell's interface faces: m's share of their F^H term undone, its
//! value P for the DOM readers, the half-cell force h A/V D_nn E_m nu - (momentum of J+
//! out - of G in)/V (its work paid by E_m); the DOM step (CscStep), the next G, the DOM
//! gas's exchange; the ledger

void RadiationVet::CscZAfter() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, js = id.js, ks = id.ks;
  const int nx1 = id.nx1, nx2 = id.nx2, nx3 = id.nx3, nkji = nx3*nx2*nx1;
  SolveArgs x = MakeArgs(), xh = x;
  xh.hi = cln_split;   // (the write-back's face terms: stored F^H and CLF_PT)
  xh.fs = true;
  xh.fa = true;
  const SolveArgs *px = DevArgs(x, 0), *pxh = DevArgs(xh, 1);
  FluidRef fl = FluidRef::Get(pmy_pack);
  auto uh = fl.u0, ug = cscz_u, ur = cscz_r, u0_ = u0, z = cscz_z;
  auto es = esrc;
  auto fr = cln_fref;
  auto ps = csc_ps, lz_ = csc_lz;
  auto iw_ = iw, so = cscz_o;
  auto st_ = csc_k.st;   // (ps, lz, I on C1's st slots: none, no DOM reader or donor)
  auto dir_ = vgd_dir;
  auto sr = csc_sr;
  // the DOM's I^n: the last sweep at a new step start, else (a retry at the same start)
  // the one before (CscStep's swap); a steady_init pass is a step although the time does
  // not advance
  if (cln_insteady) csc_t = -1.0e300;
  auto nx_ = (pmy_pack->pmesh->time > csc_t) ? csc_nx : csc_in;
  auto o_ = vgd_lg.o;
  // the gas velocity of the solve start, beta Cartesian (cells with ghosts; static gas
  // without feedback: none, csc_bv unallocated) for the DOM step's Doppler factors
  const bool mv = cln_feedback;
  const bool em = cscz_emit;   // (C3 emits at T^{n+1})
  if (mv && !csc_bv.is_allocated()) {
    Kokkos::realloc(csc_bv, pmy_pack->nmb_thispack, 3, u0.extent_int(2),
                    u0.extent_int(3), u0.extent_int(4));
  }
  auto bv = csc_bv;
  if (mv) {
    const CscGeo g0 = csc_k.g;
    auto o0 = vgd_lg.o;
    auto ug0 = cscz_u;
    const Real ic = 1.0/c_light;
    par_for("cscz_beta", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0,
            u0.extent_int(2) - 1, 0, u0.extent_int(3) - 1, 0, u0.extent_int(4) - 1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      Real q[3][3];
      g0.Frame(o0(m,0) + j - js, o0(m,1) + k - ks, q);
      for (int c = 0; c < 3; ++c) {
        Real b = 0.0;
        for (int r = 0; r < 3; ++r) b += q[r][c]*ug0(m,IM1+r,k,j,i);
        bv(m,c,k,j,i) = ic*b/ug0(m,IDN,k,j,i);
      }
    });
  }
  const CscGeo g = csc_k.g;
  const int nd = vgd_n;
  const Real cl = c_light, arad_ = arad;
  const bool fcl = (force_ref == VET_FREF_CLEAN), cap = cscz_cap && cln_fref_set;
  const DvceArray4D<Real> fn[3] = {f0x1, f0x2, f0x3};
  const DvceArray4D<Real> fo[3] = {cscz_f[0], cscz_f[1], cscz_f[2]};
  const int nu = uh.extent_int(1), nr = u0.extent_int(1);
  const Real h = dt_sub, ci2 = 1.0/(c_light*c_light);
  // (clean_wb_fct's R in iw, WriteBack; a steady_init pass is no time step: as before)
  const bool wbf = cln_feedback && !x.vzero && !cln_insteady;
  const int wfr = Time2FctSlot(0);
  // s: 0 energy residual, 1..3 momentum residuals, 4 J+ out, 5 G in, 6 the scale
  // sum V (E + IEN), 7 sum V |p| (gas + MOM faces), 8 the half-cell work, 9 cells where
  // E was short of it, 10 MOM cells with J+ but no DOM reader; p_ledger (hydro frame):
  // 11..13 the interface's half-cell stress the gas took, 14..16 the half-cell
  // reference withheld, 17..19 the J+ momentum to the DOM
  constexpr int NS = 20;
  repro::ReproVal<NS> v;
  Kokkos::parallel_reduce("cscz_after", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          pmy_pack->nmb_thispack*nkji),
  KOKKOS_LAMBDA(const int idx, repro::ReproVal<NS> &a) {
    const SolveArgs &x = *px, &xh = *pxh;
    int t = idx;
    const int i = t % nx1 + is;
    t /= nx1;
    const int j = t % nx2 + js;
    t /= nx2;
    const int k = t % nx3 + ks;
    const int m = t/nx3;
    if (z(m,0,k,j,i) > 0.0) {   // DOM: back to the solve start
      for (int n = 0; n < nu; ++n) uh(m,n,k,j,i) = ug(m,n,k,j,i);
      for (int n = 0; n < nr; ++n) u0_(m,n,k,j,i) = ur(m,n,k,j,i);
      for (int n = 0; n < 2; ++n) x.op(m,VET_OP_P+n,k,j,i) = so(m,n,k,j,i);
      // (and what a MOM -> DOM switch left for its gas, z 1..4: CscZRezone)
      Real q[3][3];
      g.Frame(o_(m,0) + j - js, o_(m,1) + k - ks, q);
      uh(m,IEN,k,j,i) += cl*z(m,1,k,j,i);
      for (int n = 0; n < 3 && x.drag && !x.vzero; ++n) {
        uh(m,IM1+n,k,j,i) += q[n][0]*z(m,2,k,j,i) + q[n][1]*z(m,3,k,j,i) +
                             q[n][2]*z(m,4,k,j,i);
      }
      return;
    }
    const Real vol = CellVolume(x, m, k, j, i), e = x.w(m,CLW_X,k,j,i);
    Real re = -h*vol*es(m,k,j,i);
    Real dp[3] = {0.0, 0.0, 0.0}, rp[3] = {0.0, 0.0, 0.0}, jo = 0.0;
    for (int n = 0; n < x.nf; ++n) {
      const int dk = (n == 2), dj = (n == 1), di = (n == 0);
      Real cf[2], wf[2];
      FaceMomentumChange<true>(xh, CLW_X, n, m, k, j, i, nullptr, cf, wf);
      for (int s = 0; s < 2; ++s) {
        const int kf = k + s*dk, jf = j + s*dj, iff = i + s*di;
        const Real nu_ = s ? 1.0 : -1.0, aw = DivW(x, n, m, k, j, i, s);
        const bool bf = IsBoundaryFace(x, n, m, kf, jf, iff);
        const bool itf = !bf && z(m,0,k+(2*s-1)*dk,j+(2*s-1)*dj,i+(2*s-1)*di) > 0.0;
        if (!bf && !itf) continue;
        // energy out of m through the face (physical: the boundary's net flux), as the
        // write-back moved it: an outflow scaled by m's clean_wb_fct R (WbFct)
        const Real ff = FaceFlux(x, CLW_X, n, m, kf, jf, iff, true);
        const Real o = h*aw*nu_*ff*vol*((wbf && nu_*ff > 0.0) ? fabs(iw_(m,wfr,k,j,i)) :
                                                                1.0);
        re += o;
        const Real st = h*aw*nu_*FaceDnn(x, n, m, kf, jf, iff, k, j, i)*e;
        if (itf) {   // no momentum state: m's F^H share undone, the half-cell force
          jo += o;
          dp[n] += st - cf[s];
          a.s[11+n].Add(vol*st);   // (- cf undoes the write-back's share)
          // m's own shear traction D_bn E_m, and minus m's lateral sum of this face
          // (clean_stag_lat_sums): the share the face, no state, does not take
          // (FaceStress gives a face -h Y of each cell); with the MOM stencil mirrored
          // at a zone change (P' = P, CsLateralStress) the rest telescopes in the MOM
          for (int b = 0; b < 3; ++b) {
            const Real sb = (b == n) ? (x.ys ? -h*CsLat(x, n, m, kf, jf, iff, k, j, i)*
                                                (x.sph ? 1.0/vol : 1.0) : 0.0) :
                            h*aw*nu_*x.cs(m,CLN_D11+2+b+n,k,j,i)*e;
            dp[b] += sb;
            a.s[11+b].Add(vol*sb);
          }
          // (m's cell flux, the P1 shape's: the face's F is no state, its dt-dependent
          // value out; the opposite face's along n, 0 where that is one too)
          const int q = 1 - s, kq = k + (1 - 2*s)*dk, jq = j + (1 - 2*s)*dj;
          u0_(m,VET_F1+n,k,j,i) = (z(m,0,kq,jq,i + (1 - 2*s)*di) > 0.0) ? 0.0 :
                                  fn[n](m,k+q*dk,j+q*dj,i+q*di);
        } else {     // a wall's book: its stress and the boundary flux's absorption
          rp[n] -= vol*(cf[s] - st);
          // (and the shear the lateral sums, one sided there, send out through it:
          // Cartesian, h A (3 P_m - P_in)/2 of m and the cell inward)
          const int ki = k - (2*s-1)*dk, ji = j - (2*s-1)*dj, ii = i - (2*s-1)*di;
          const bool os = x.ys && !x.sph && !TransSide(x, n, m, k, j, i, s);
          for (int b = 0; b < 3 && os; ++b) {
            if (b == n) continue;
            const int c = CLN_D11 + 2 + b + n;
            rp[b] += vol*nu_*h*aw*(1.5*x.cs(m,c,k,j,i)*e -
                                   0.5*x.cs(m,c,ki,ji,ii)*x.w(m,CLW_X,ki,ji,ii));
          }
        }
      }
      // the lower face's momentum, MOM-MOM faces only (each inner face once)
      if (!IsBoundaryFace(x, n, m, k, j, i) && !(z(m,0,k-dk,j-dj,i-di) > 0.0)) {
        const Real vf = 0.5*(vol + CellVolume(x, m, k-dk, j-dj, i-di));
        // (and the face-flux cone cut that neither keeps, N1: p_ledger's cut, booked)
        rp[n] += vf*((fn[n](m,k,j,i) - fo[n](m,k,j,i))*ci2 - h*xh.fc[n](m,CLF_N+1,k,j,i));
        a.s[7].Add(vf*fabs(fn[n](m,k,j,i))*ci2);
      }
    }
    // J+ to m's DOM readers as P_d = s_d J+/(c h V sum_d w_d lz_d s_d), s_d = max(1 + 3
    // f.n_d, 0) with f = F/(cE) of the solution (P1, lagged; isotropic where it reaches
    // no reader; no reader at all: counted); the momentum J+ takes and the step's G
    // brings
    // (DOM side of T_face) go to m's gas
    Real q[3][3];
    g.Frame(o_(m,0) + j - js, o_(m,1) + k - ks, q);
    Real fc_[3] = {0.0, 0.0, 0.0}, ks_ = 0.0, ki = 0.0;
    for (int c = 0; c < 3; ++c) {
      for (int r = 0; r < 3; ++r) fc_[c] += q[r][c]*u0_(m,VET_F1+r,k,j,i);
      fc_[c] /= fmax(cl*u0_(m,VET_E,k,j,i), 1.0e-300);
    }
    auto shape = [&](const int d) {
      return fmax(1.0 + 3.0*(fc_[0]*dir_(d,0) + fc_[1]*dir_(d,1) + fc_[2]*dir_(d,2)),
                  0.0);
    };
    const int sl = st_(m,k,j,i);
    for (int d = 0; d < ((sl < 0) ? 0 : nd); ++d) {
      ks_ += dir_(d,3)*lz_(sl,d)*shape(d);
      ki += dir_(d,3)*lz_(sl,d);
    }
    const bool iso = !(ks_ > 0.0);
    const Real kk = iso ? ki : ks_;
    if (jo != 0.0 && !(kk > 0.0)) a.s[10].Add(1.0);
    const Real sc = (kk > 0.0) ? jo/(cl*h*vol*kk) : 0.0;
    Real pc[3] = {-vol*z(m,2,k,j,i), -vol*z(m,3,k,j,i), -vol*z(m,4,k,j,i)};
    for (int d = 0; d < ((sl < 0) ? 0 : nd); ++d) {
      const Real p = sc*(iso ? 1.0 : shape(d));
      ps(sl,d) = p;
      const Real wl = h*vol*dir_(d,3)*lz_(sl,d)*p;
      for (int c = 0; c < 3; ++c) pc[c] += wl*dir_(d,c);
    }
    for (int n = 0; n < 3; ++n) {
      const Real dl = q[n][0]*pc[0] + q[n][1]*pc[1] + q[n][2]*pc[2];
      dp[n] -= dl/vol;
      rp[n] += dl;
      a.s[17+n].Add(dl + vol*(q[n][0]*z(m,2,k,j,i) + q[n][1]*z(m,3,k,j,i) +
                              q[n][2]*z(m,4,k,j,i)));
    }
    // the half-cell force on the gas (force_reference = clean: less its own reference,
    // captured at the first coupled solve, apart from the solve's: the solve's gas does
    // not feel it); its work paid by m's E (by the gas eint where E is short: counted)
    Real wk = 0.0;
    for (int n = 0; n < 3; ++n) {
      if (x.vzero || !x.drag) dp[n] = 0.0;   // (frozen gas momentum, no feedback)
      if (fcl && cap) z(m,5+n,k,j,i) = dp[n]/h;
      if (fcl) dp[n] -= h*z(m,5+n,k,j,i);
      if (fcl) a.s[14+n].Add(vol*h*z(m,5+n,k,j,i));
      wk += (uh(m,IM1+n,k,j,i) + 0.5*dp[n])*dp[n]/uh(m,IDN,k,j,i);
      uh(m,IM1+n,k,j,i) += dp[n];
      rp[n] += vol*(uh(m,IM1+n,k,j,i) - ug(m,IM1+n,k,j,i) +
                    (fcl ? h*(fr(m,n,k,j,i) + z(m,5+n,k,j,i)) : 0.0));
      a.s[7].Add(vol*fabs(uh(m,IM1+n,k,j,i)));
    }
    if (wk <= u0_(m,VET_E,k,j,i)) {
      u0_(m,VET_E,k,j,i) -= wk;
      uh(m,IEN,k,j,i) += wk;
    } else {
      a.s[9].Add(1.0);
    }
    re += vol*(uh(m,IEN,k,j,i) - ug(m,IEN,k,j,i) + u0_(m,VET_E,k,j,i) -
               ur(m,VET_E,k,j,i));
    a.s[0].Add(re);
    for (int n = 0; n < 3; ++n) a.s[1+n].Add(rp[n]);
    a.s[4].Add(jo);
    a.s[5].Add(h*vol*es(m,k,j,i));
    a.s[6].Add(vol*(ur(m,VET_E,k,j,i) + fabs(ug(m,IEN,k,j,i))));
    a.s[8].Add(vol*wk);
  }, repro::ReproRed<NS, Kokkos::HostSpace>(v));
  repro::AllMerge(v.s, NS);
  // the DOM's lagged source kappa_P a T^4 + chi_s J0, the comoving J0 = sum_d w_d (1 -
  // n_d.beta)^4 (1 + n_d.beta)^2 I_d of I^n (DESIGN 9.1)
  auto op = opac;
  auto source = [&](const DvceArray2D<Real> &in) {
    par_for("cscz_sr", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke, id.js,
            id.je, id.is, id.ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      if (!(z(m,0,k,j,i) > 0.0)) return;
      Real j0 = 0.0;
      for (int d = 0; d < nd; ++d) {
        const Real nb = mv ? dir_(d,0)*bv(m,0,k,j,i) + dir_(d,1)*bv(m,1,k,j,i) +
                             dir_(d,2)*bv(m,2,k,j,i) : 0.0;
        j0 += dir_(d,3)*SQR(SQR(1.0 - nb))*SQR(1.0 + nb)*in(st_(m,k,j,i),d);
      }
      const Real b = em ? 0.0 : arad_*SQR(SQR(iw_(m,VET_IW_TP,k,j,i)));
      sr(m,k,j,i) = op(m,VET_OP_P,k,j,i)*b +
                    fmax(op(m,VET_OP_T,k,j,i) - op(m,VET_OP_E,k,j,i), 0.0)*j0;
    });
  };
  // the DOM step (rays/sc_csc.cpp), then its outflow into the MOM cells: next step's G;
  // a steady_init pass sweeps csc_steady_sweeps times, each with the last one's source
  // (the lagged scattering is a Lambda iteration over the passes)
  // (csc_dom_gas, force_reference = clean: the DOM gas's reference is captured before the
  // DOM step, so C3's (T, beta) row and the write below withhold the same force: the
  // exchange rate of the last DOM step, steady_init's last pass, else this step's below)
  const bool xcap = cscz_gas && fcl && cap && csc_xe.is_allocated() && cscz_xdt > 0.0;
  if (xcap) {
    auto xe0 = csc_xe;
    const Real r = 1.0/(c_light*cscz_xdt);
    par_for("cscz_fref", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke,
            id.js, id.je, id.is, id.ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      if (!(z(m,0,k,j,i) > 0.0)) return;
      Real q[3][3];
      g.Frame(o_(m,0) + j - js, o_(m,1) + k - ks, q);
      for (int n = 0; n < 3; ++n) {
        fr(m,n,k,j,i) = r*(q[n][0]*xe0(m,1,k,j,i) + q[n][1]*xe0(m,2,k,j,i) +
                           q[n][2]*xe0(m,3,k,j,i));
      }
    });
  }
  source(nx_);
  CscStep();
  for (int r = 1; cln_insteady && r < cscz_ssw; ++r) {
    csc_t = -1.0e300;
    source(csc_nx);
    CscStep();
  }
  // the interface both ways, as the DOM sees it: q 0 its gain from the MOM values P
  // (= J+ out), 1 its loss lz I to MOM readers (= the MOM cells' new G, 2)
  auto gm = csc_gm;
  auto nn = csc_nx;   // (the new state: CscStep swapped the handles)
  const Real dt = pmy_pack->pmesh->dt;
  cscz_xdt = dt;   // (csc_xe's step)
  auto xe = csc_xe;
  // (else the DOM gas stays frozen: C1's CscBudget books it; also in a steady_init pass,
  // whose step is no time step)
  const bool dg = cscz_gas && !cln_insteady;
  // (5..7 the DOM's change V dF/c^2, 8..10 the G it sends (MOM frame), 11..13 the
  // momentum its gas exchange takes from it, 14..16 the DOM gas's reference withheld)
  repro::ReproVal<17> w;
  Kokkos::parallel_reduce("cscz_g", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          pmy_pack->nmb_thispack*nkji),
  KOKKOS_LAMBDA(const int idx, repro::ReproVal<17> &a) {
    const SolveArgs &x = *px;
    int t = idx;
    const int i = t % nx1 + is;
    t /= nx1;
    const int j = t % nx2 + js;
    t /= nx2;
    const int k = t % nx3 + ks;
    const int m = t/nx3;
    const bool dom = z(m,0,k,j,i) > 0.0;
    const Real cv = cl*dt*CellVolume(x, m, k, j, i);
    for (int n = 0; n < 4; ++n) z(m,1+n,k,j,i) = dom ? 0.0 : dt*gm(m,n,k,j,i);
    Real q[3][3], p[3];
    g.Frame(o_(m,0) + j - js, o_(m,1) + k - ks, q);
    const Real vol = CellVolume(x, m, k, j, i);
    for (int n = 0; n < 3; ++n) {
      const Real gp = q[n][0]*xe(m,1,k,j,i) + q[n][1]*xe(m,2,k,j,i) +
                      q[n][2]*xe(m,3,k,j,i);
      const Real gz = q[n][0]*z(m,2,k,j,i) + q[n][1]*z(m,3,k,j,i) + q[n][2]*z(m,4,k,j,i);
      a.s[5+n].Add(dom ? vol*(u0_(m,VET_F1+n,k,j,i) - ur(m,VET_F1+n,k,j,i))*ci2 : 0.0);
      a.s[8+n].Add(dom ? 0.0 : vol*gz);
      a.s[11+n].Add(dom ? vol*gp/cl : 0.0);
    }
    if (dom && dg) {   // the DOM gas takes the step's exchange (csc_xe, DESIGN 9.2)
      uh(m,IEN,k,j,i) += xe(m,0,k,j,i);
      Real ke = 0.0;
      for (int n = 0; n < 3; ++n) {
        p[n] = (q[n][0]*xe(m,1,k,j,i) + q[n][1]*xe(m,2,k,j,i) + q[n][2]*xe(m,3,k,j,i))/cl;
        if (fcl && cap && !xcap) fr(m,n,k,j,i) = p[n]/h;   // (no earlier exchange)
        if (fcl) p[n] -= h*fr(m,n,k,j,i);
        if (fcl) a.s[14+n].Add(vol*h*fr(m,n,k,j,i));
        if (x.vzero || !x.drag) p[n] = 0.0;
        uh(m,IM1+n,k,j,i) += p[n];
        ke += SQR(uh(m,IM1+n,k,j,i));
      }
      a.s[3].Add(vol*xe(m,0,k,j,i));
      if (!(uh(m,IEN,k,j,i) - 0.5*ke/uh(m,IDN,k,j,i) > 0.0)) a.s[4].Add(1.0);
    }
    const int sl = st_(m,k,j,i);
    for (int d = 0; d < ((sl < 0) ? 0 : nd); ++d) {
      const Real l = cv*dir_(d,3)*lz_(sl,d);
      a.s[dom ? 1 : 0].Add(l*(dom ? nn(sl,d) : ps(sl,d)));
    }
    if (!dom) a.s[2].Add(cv*gm(m,0,k,j,i));
  }, repro::ReproRed<17, Kokkos::HostSpace>(w));
  repro::AllMerge(w.s, 17);
  // p_ledger: the interface stress the MOM gas took (rad_bnd), the references withheld
  // (fref), the exchange a frozen DOM gas does not take (cut), and the DOM's transport,
  // its change less J+ in, G out and the exchange (rad_geo: on sp the geometry, also the
  // DOM's boundaries and mirror walls); J+ and G move momentum inside P
  if (p_ledger::on && x.drag && !x.vzero) {
    Real b[5][3];
    for (int n = 0; n < 3; ++n) {
      b[0][n] = -v.s[11+n].Value();
      b[1][n] = v.s[14+n].Value() + (dg ? w.s[14+n].Value() : 0.0);
      b[2][n] = dg ? 0.0 : w.s[11+n].Value();
      b[3][n] = -(w.s[5+n].Value() - v.s[17+n].Value() + w.s[8+n].Value() +
                  w.s[11+n].Value());
    }
    p_ledger::Withheld(4, b[0], -1, h, true);
    p_ledger::Withheld(2, b[1], -1, h, true);
    p_ledger::Withheld(0, b[2], -1, h, true);
    p_ledger::Withheld(5, b[3], -1, h, true);
  }
  Real s[NS];
  for (int n = 0; n < NS; ++n) s[n] = v.s[n].Value();
  const Real q[3] = {w.s[0].Value(), w.s[1].Value(), w.s[2].Value()};
  const Real rj = (q[0] - s[4])/fmax(fabs(s[4]), 1.0e-300);
  const Real rg = (q[1] - q[2])/fmax(fabs(q[2]), 1.0e-300);
  const Real re = s[0]/fmax(s[6], 1.0e-300);
  Real rp = 0.0;
  for (int n = 0; n < 3; ++n) rp = fmax(rp, fabs(s[1+n])/fmax(s[7], 1.0e-300));
  cscz_res[0] = fmax(cscz_res[0], fabs(re));
  cscz_res[1] = fmax(cscz_res[1], rp);
  if (global_variable::my_rank == 0) {
    std::printf("CSCZ budget cycle %d: J+ out %.6e G in %.6e work %.3e (E short %g, J+ "
                "without reader %g) res_E %.3e res_p (%.3e %.3e %.3e) (max %.3e %.3e); "
                "DOM: from MOM - J+ %.3e, to MOM - next G %.3e; DOM gas took %.6e (eint "
                "<= 0 in %g)\n", pmy_pack->pmesh->ncycle, s[4], s[5], s[8], s[9], s[10],
                re, s[1], s[2], s[3], cscz_res[0], cscz_res[1], rj, rg, w.s[3].Value(),
                w.s[4].Value());
  }
}

}  // namespace radvet
