//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_steady.cpp
//! \brief the steady start (steady_init = steady) and the first face fluxes of a run.
//!
//!  called from: rad_vet_tasks.cpp, driver/driver.cpp
//!  calls into: rad_vet.cpp, rad_vet_bvals.cpp, rad_vet_gas.cpp, rad_vet_geometry.cpp,
//!    rad_vet_init.cpp, rad_vet_reference.cpp, rad_vet_tasks.cpp

#include <math.h>

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <iostream>
#include <limits>
#include <string>

#include "athena.hpp"
#include "globals.hpp"
#include "tasklist/task_list.hpp"
#include "mesh/mesh.hpp"
#include "bvals/bvals.hpp"
#include "coordinates/coordinates.hpp"
#include "driver/driver.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"

namespace radvet {
void S1Write(MeshBlockPack *pk);   // (TEST, sc_source.cpp)

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::SteadyStart
//! \brief <rad_vet>/steady_init = steady (fresh start, at the first dt): relaxes the
//! initial radiation to the initial matter and sources.
//! The gas is frozen (no hydro, no feedback) and backward-Euler radiation steps of
//! f t_lc (t_lc the light-crossing time of the domain, f = 1e6 or
//! problem/star_ic_equil_dtfac; 10x more after each pass that halves the change less) are
//! taken until max(|dE|, |dF|/c) < steady_tol max E; as the step -> infinity the fixed
//! point is the scheme's own steady solution (closure included).  No pass is made at the
//! run's dt: runs of any dt start from one state, to steady_tol (test steady_dt).  A
//! failed pass (or E < 0) is undone and the step shrinks by 1000, down to dt.
//! With smaller ray storage the change ends in the stored rays' rounding (kRayRound,
//! 2^-32 of a ray; 0 in a double build): a change below it that a pass no longer halves
//! is converged too.  Tracks: so is one below 2^-24 that every second pass repeats.
//! Only E and F change, except the gas internal energy with force_reference = clean or
//! icr_fmeas; the closure history is dropped afterwards.

void RadiationVet::SteadyStart(Driver *pdrive) {
  if (!cln_steady) return;
  if (fref_lvl && !fref_lvl_set) FrefLevelMode();   // (phi: this start records f)
  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke, nmb1 = pmy_pack->nmb_thispack - 1;
  const Real dt0 = pm->dt, cl = c_light;
  // the pseudo step's unit: the light-crossing time of the domain (sp, cs: of its radii)
  const auto &ms = pm->mesh_size;
  const bool rad = pm->use_spherical_polar || pm->use_cubed_sphere;
  const Real tlc = fmax(ms.x1max - ms.x1min, rad ? 0.0 :
                        fmax(pm->multi_d ? ms.x2max - ms.x2min : 0.0,
                             pm->three_d ? ms.x3max - ms.x3min : 0.0))/cl;
  const bool sfb = gas_feedback;
  const int st2 = t2_solve;
  const Real nc0 = vet_ncall;
  const bool qt = cln_frs != nullptr && cln_frs->quiet;   // (FrefSetSolve: no log)
  // gas frozen, backward-Euler steps without substeps; big: the large step.  With
  // force_reference = clean or icr_fmeas the gas internal energy relaxes with E (rho,
  // momentum frozen) to radiative equilibrium; icr_fmeas also keeps each pass's x1 force
  // less the reference, dm - h rho a_ref, in icr_dm (icr_dm_dt = h, WriteBack)
  FluidRef fl = FluidRef::Get(pmy_pack);
  const bool relax = (force_ref == VET_FREF_CLEAN || icr_fmeas) && sfb && fl.on;
  if (relax && icr_fmeas) {
    RV_REALLOC(icr_dm, nmb1 + 1, u0.extent(2), u0.extent(3), u0.extent(4));
  }
  auto uh = fl.u0;
  gas_feedback = relax;
  cln_vzero = relax;
  t2_solve = VET_T2S_NONE;
  nsub = 1;
  bool ok = false;
  // icr_fmeas: reach the full step by x10 per pass from dt (the gas solves fail when
  // started at the top)
  const bool lad = relax && icr_fmeas;
  Real dp = 0.0, fac = lad ? dt0/tlc : cln_steady_dtfac, emax = 0.0;
  cln_insteady = true;
  auto u0_ = u0;
  DvceArray5D<Real> uo("cln_steady_u", nmb1 + 1, 4, u0.extent(2), u0.extent(3),
                       u0.extent(4));
  DvceArray5D<Real> ug("cln_steady_g", relax ? nmb1 + 1 : 1, 4, u0.extent(2),
                       u0.extent(3), u0.extent(4));
  const int ni = ie - is + 1, nj = je - js + 1, nk = ke - ks + 1;
  const int ntot = (nmb1 + 1)*nk*nj*ni;
  const Real dv = MeshBlock0Dx(0)*MeshBlock0Dx(1)*MeshBlock0Dx(2);
  const bool sph = pm->use_spherical_polar || pm->use_cubed_sphere || pm->cart_str1;  // V
  auto vol = pmy_pack->pcoord->volume;
  const bool lay = pm->layered;
  auto li = MakeArgs().lidx;   // (a layered mesh: each row's dv, InvDx)
  // totals of E and F (code units x volume)
  auto sums = [&](Real t[4]) {
    for (int c = 0; c < 4; ++c) {
      Real a = 0.0;
      Kokkos::parallel_reduce("cln_steady_sum", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                              ntot),
      KOKKOS_LAMBDA(const int q, Real &sl) {
        const int m = q/(ni*nj*nk), k = ks + (q/(ni*nj))%nk;
        const int j = js + (q/ni)%nj, i = is + q%ni;
        sl += (sph ? vol(m,k,j,i) : (lay ? 1.0/(li(m,0)*li(m,1)*li(m,2)) : dv))*
              u0_(m,VET_E+c,k,j,i);
      }, Kokkos::Sum<Real>(a));
      t[c] = GlobalReduce(a, false);
    }
  };
  // u0 <-> uo with ghosts, plus face F and the write-back capture icr_dm
  DvceArray4D<Real> fo[4];
  auto copy = [&](const bool save) {
    DvceArray4D<Real> fv[4] = {f0x1, f0x2, f0x3, icr_dm};
    for (int d = 0; d < 4; ++d) {
      if (fo[d].size() != fv[d].size()) fo[d] = DvceArray4D<Real>("cln_steady_f",
                                                                  fv[d].layout());
      if (save) Kokkos::deep_copy(fo[d], fv[d]);
      if (!save) Kokkos::deep_copy(fv[d], fo[d]);
    }
    Kokkos::parallel_for("cln_steady_copy", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                         uo.size()),
    KOKKOS_LAMBDA(const int q) {
      const int n4 = uo.extent(4), n3 = uo.extent(3), n2 = uo.extent(2);
      const int i = q%n4, j = (q/n4)%n3, k = (q/(n4*n3))%n2, c = (q/(n4*n3*n2))%4;
      const int m = q/(n4*n3*n2*4);
      const int g = (c == 0) ? IEN : IM1 + c - 1;
      if (save) {
        uo(m,c,k,j,i) = u0_(m,VET_E+c,k,j,i);
        if (relax) ug(m,c,k,j,i) = uh(m,g,k,j,i);
      } else {
        u0_(m,VET_E+c,k,j,i) = uo(m,c,k,j,i);
        if (relax) uh(m,g,k,j,i) = ug(m,c,k,j,i);
      }
    });
    if (relax && !save) FluidRefresh(pdrive);
  };
  // icr_hold (pgen, star_ic_equil with mlt_flux_frozen): the held cells' gas energy of the
  // start is restored after every pass (their T stays the IC's), and the pseudo step
  // stays at its cap (problem/star_ic_equil_dtfac): within one pass the held gas moves by
  // its exchange over that step only
  const bool hld = relax && icr_hold.extent_int(0) == nmb1 + 1;
  DvceArray4D<Real> eh0("cln_steady_hold", hld ? nmb1 + 1 : 1, u0.extent(2),
                        u0.extent(3), u0.extent(4));
  auto hmask = icr_hold;
  auto hold = [&](const bool save) {
    Kokkos::parallel_for("cln_steady_hold", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                         eh0.size()),
    KOKKOS_LAMBDA(const int q) {
      const int n3 = eh0.extent(3), n2 = eh0.extent(2), n1 = eh0.extent(1);
      const int i = q%n3, j = (q/n3)%n2, k = (q/(n3*n2))%n1, m = q/(n3*n2*n1);
      if (save) {
        eh0(m,k,j,i) = uh(m,IEN,k,j,i);
      } else if (hmask(m,k,j,i) > 0.0) {
        uh(m,IEN,k,j,i) = eh0(m,k,j,i);
      }
    });
    if (!save) FluidRefresh(pdrive);
  };
  if (hld) hold(true);
  Real t0[4], t1[4];
  sums(t0);
  int n = 0;
  Real d = 0.0;
  DvceArray5D<Real> up;   // (tracks: the state after pass nup)
  int nup = -9;
  DvceArray4D<Real> chg;   // (TEST, S1DUMP: |dE|/E of the last pass)
  for (; n < cln_steady_n; ++n) {
    const Real dtn = fac*tlc;
    pm->dt = dtn;
    dt_sub = pm->dt;
    if (icr_fmeas) icr_dm_dt = pm->dt;
    copy(true);
    cln_tc = -1.0e300;   // predict this pass's closure, not the last dt's
    const Real nf = cln_nfail + cln_nneg;
    // one radiation step: the ordinary m1 task lists (closure, solve, ghost exchange)
    for (int stage = 1; stage <= nstage; ++stage) {
      RunStage(pdrive, stage);
    }
    (void) StageTimers(pdrive, 1);
    if (cln_nfail + cln_nneg > nf) {
      copy(false);
      dtr_fail = cln_raybad = false;
      cln_have_n = cln_have_c = false;
      if (!qt && global_variable::my_rank == 0) {
        std::printf("<rad_vet> clean_init steady pass %d: solve failed or E < 0 at %.0e "
                    "dt, undone\n", n, fac*tlc/dt0);
      }
      if (fac <= dt0/tlc) break;
      fac = fmax(1.0e-3*fac, dt0/tlc);
      continue;
    }
    if (hld) hold(false);
    // its largest change of E and F/c over max E
    Real dm = 0.0, em = 0.0;
    Kokkos::parallel_reduce("cln_steady_chg", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            ntot),
    KOKKOS_LAMBDA(const int q, Real &dl, Real &el) {
      const int m = q/(ni*nj*nk), k = ks + (q/(ni*nj))%nk;
      const int j = js + (q/ni)%nj, i = is + q%ni;
      Real x = fabs(u0_(m,VET_E,k,j,i) - uo(m,0,k,j,i));
      for (int c = 1; c < 4; ++c) {
        x = fmax(x, fabs(u0_(m,VET_E+c,k,j,i) - uo(m,c,k,j,i))/cl);
      }
      dl = fmax(dl, x);
      el = fmax(el, fmax(u0_(m,VET_E,k,j,i), uo(m,0,k,j,i)));
    }, Kokkos::Max<Real>(dm), Kokkos::Max<Real>(em));
    emax = fmax(emax, GlobalReduce(em, true));
    d = GlobalReduce(dm, true)/fmax(emax, 1.0e-300);
    if (!qt && global_variable::my_rank == 0) {
      std::printf("<rad_vet> clean_init steady pass %d: max(|dE|, |dF|/c)/max E = %.3e\n",
                  n, d);
    }
    // (icr_hold: the released cells' gas must be steady too, its largest relative change
    // of the pass below steady_tol: at the capped step the gas of opaque released cells
    // relaxes over many passes while E barely changes in one)
    Real dg = 0.0;
    if (hld) {
      Real gl = 0.0;
      Kokkos::parallel_reduce("cln_steady_gchg", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                              ntot),
      KOKKOS_LAMBDA(const int q, Real &g) {
        const int m = q/(ni*nj*nk), k = ks + (q/(ni*nj))%nk;
        const int j = js + (q/ni)%nj, i = is + q%ni;
        if (hmask(m,k,j,i) > 0.0) return;
        const Real e0 = ug(m,0,k,j,i);
        g = fmax(g, fabs(uh(m,IEN,k,j,i) - e0)/fmax(fabs(e0), 1.0e-300));
      }, Kokkos::Max<Real>(gl));
      dg = fmax(GlobalReduce(gl, true), 0.0);   // (none released: 0)
      if (!qt && global_variable::my_rank == 0) {
        std::printf("<rad_vet> clean_init steady pass %d: released gas max |de|/e = "
                    "%.3e\n", n, dg);
      }
    }
    // (or it no longer halves below the stored rays' rounding: what is left is theirs)
    // (tracks: the values of S that cells share are floats.  Below their rounding, 2^-24, the
    // passes can step to and fro between two roundings for ever: this pass's E and F are
    // those of two passes before, to the tolerance)
    const Real fr = 0.5*std::numeric_limits<float>::epsilon();
    bool two = false;
    if (up.extent_int(0) == nmb1 + 1 && n == nup + 2 && d < fr) {
      Real y = 0.0;
      Kokkos::parallel_reduce("cln_steady_two", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                              ntot),
      KOKKOS_LAMBDA(const int q, Real &dl) {
        const int m = q/(ni*nj*nk), k = ks + (q/(ni*nj))%nk;
        const int j = js + (q/ni)%nj, i = is + q%ni;
        for (int c = 0; c < 4; ++c) {
          dl = fmax(dl, fabs(u0_(m,VET_E+c,k,j,i) - up(m,c,k,j,i))/((c == 0) ? 1.0 : cl));
        }
      }, Kokkos::Max<Real>(y));
      two = GlobalReduce(y, true) < cln_steady_tol*emax;
      if (two && d >= cln_steady_tol && !(dg > cln_steady_tol) &&
          global_variable::my_rank == 0) {
        std::printf("<rad_vet> NOTE clean_init steady: settled at pass %d to a cycle of two "
                    "passes, change %.3e: the rounding of the tracks' shared source values "
                    "(2^-24)\n", n, d);
      }
    }
    if (vgd_trk && d < fr) {   // (uo: the state after pass n - 1)
      if (up.extent_int(0) != nmb1 + 1) up = DvceArray5D<Real>("cln_steady_p", uo.layout());
      Kokkos::deep_copy(up, uo);
      nup = n - 1;
    }
    const bool cv = (d < cln_steady_tol || (n > 0 && d < kRayRound && d > 0.5*dp) || two) &&
                    !(dg > cln_steady_tol);
    if (cv && (!lad || fac >= cln_steady_dtfac)) {
      ok = true;
      break;
    }
    // (TEST, S1DUMP: the next pass starts from the old state + S1W (0.5) x the change.  The
    // same fixed point; with the last state alone the closure, one pass behind E, flipped a
    // few cells at steep edges between two states for ever)
    if (std::getenv("S1DUMP") != nullptr) {
      if (chg.extent_int(0) != nmb1 + 1) Kokkos::realloc(chg, nmb1 + 1, nk, nj, ni);
      auto ch = chg;
      const char *sw = std::getenv("S1W");   // the new state's share
      const Real wn = (sw != nullptr) ? std::atof(sw) : 0.5;
      Real n3 = 0.0, n2 = 0.0, big = 0.0, etop = 0.0, otop = 0.0;
      Kokkos::parallel_reduce("cln_steady_own", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                              ntot),
      KOKKOS_LAMBDA(const int q, Real &a, Real &b, Real &x) {
        const int m = q/(ni*nj*nk), k = (q/(ni*nj))%nk, j = (q/ni)%nj, i = q%ni;
        const Real r = u0_(m,VET_E,k+ks,j+js,i+is)/uo(m,0,k+ks,j+js,i+is) - 1.0;
        const Real y = fabs(r);
        ch(m,k,j,i) = r;
        if (!(y <= 1.0e-3)) a += 1.0;
        if (!(y <= 1.0e-2)) b += 1.0;
        x = fmax(x, y);
      }, Kokkos::Sum<Real>(n3), Kokkos::Sum<Real>(n2), Kokkos::Max<Real>(big));
      Kokkos::parallel_reduce("cln_steady_top", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                              ntot/ni),
      KOKKOS_LAMBDA(const int q, Real &a, Real &b) {
        const int m = q/(nj*nk), k = (q/nj)%nk + ks, j = q%nj + js;
        a += vol(m,k,j,ie)*u0_(m,VET_E,k,j,ie);
        b += vol(m,k,j,ie)*uo(m,0,k,j,ie);
      }, Kokkos::Sum<Real>(etop), Kokkos::Sum<Real>(otop));
      etop = GlobalReduce(etop, false);
      otop = GlobalReduce(otop, false);
      n3 = GlobalReduce(n3, false);
      n2 = GlobalReduce(n2, false);
      big = GlobalReduce(big, true);
      if (global_variable::my_rank == 0) {
        std::printf("S1 pass %d: cells whose E changed by > 1e-3 of itself %.0f, > 1e-2 "
                    "%.0f, largest %.3e; top shell E %.6e, change %.3e\n", n, n3, n2, big,
                    etop, etop/otop - 1.0);
      }
      Kokkos::parallel_for("cln_steady_mean", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                           uo.size()),
      KOKKOS_LAMBDA(const int q) {
        const int n4 = uo.extent(4), n3 = uo.extent(3), n2 = uo.extent(2);
        const int i = q%n4, j = (q/n4)%n3, k = (q/(n4*n3))%n2, c = (q/(n4*n3*n2))%4;
        const int m = q/(n4*n3*n2*4);
        u0_(m,VET_E+c,k,j,i) = uo(m,c,k,j,i) +
                               wn*(u0_(m,VET_E+c,k,j,i) - uo(m,c,k,j,i));
      });
    }
    // the icr_fmeas ladder up to its cap; past it (and without it) a pass halving the
    // change less grows the pseudo step 10x: it is short of the slowest relaxation
    // (opaque columns; dt -> infinity is the fixed point)
    if (lad && fac < cln_steady_dtfac) fac = fmin(10.0*fac, cln_steady_dtfac);
    else if (n > 0 && d > 0.5*dp && !hld) fac = fmin(10.0*fac, 1.0e30);
    dp = d;
  }
  // (TEST, S1DUMP with S1W = 0: E is the start's again; the rays once more, of that E, so
  // that every ray method is scored on one source)
  const char *s1w = (std::getenv("S1DUMP") != nullptr) ? std::getenv("S1W") : nullptr;
  if (s1w != nullptr && std::atof(s1w) == 0.0) {
    cln_havec = false;
    BuildClosure();
  }
  cln_insteady = false;
  S1Write(pmy_pack);
  if (chg.extent_int(0) == nmb1 + 1) {   // $S1DUMP.chg.RANK: as S1Write, one field
    auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), chg);
    const std::string fn = std::string(std::getenv("S1DUMP")) + ".chg." +
                           std::to_string(global_variable::my_rank);
    FILE *f = std::fopen(fn.c_str(), "wb");
    if (f == nullptr) RadVetFatal("S1DUMP: cannot write");
    const int32_t hd[4] = {nmb1 + 1, ni, nj, nk};
    std::fwrite(hd, 4, 4, f);
    std::vector<double> b(static_cast<size_t>(ni)*nj*nk);
    for (int m = 0; m <= nmb1; ++m) {
      const auto &l = pm->lloc_eachmb[pmy_pack->gids + m];
      const int32_t w[4] = {static_cast<int32_t>(l.lx1), static_cast<int32_t>(l.lx2),
                            static_cast<int32_t>(l.lx3), pm->use_cubed_sphere ?
                            static_cast<int32_t>(l.panel) : 0};
      std::fwrite(w, 4, 4, f);
      size_t q = 0;
      for (int k = 0; k < nk; ++k) {
        for (int j = 0; j < nj; ++j) {
          for (int i = 0; i < ni; ++i) b[q++] = h(m,k,j,i);
        }
      }
      std::fwrite(b.data(), 8, b.size(), f);
    }
    std::fclose(f);
  }
  // restore the run's setup; the first step starts from this state without history
  sums(t1);
  // wb_level: the first reference, from the last pass (x1 shells: unless the pgen's
  // a_ref0 is in Phi_wb, which then holds until the first step's)
  if (fref_lvl_phi || (fref_lvl && !fl.use_phi_wb)) {
    fref_lvl_meas = true;
    FrefLevel(true);
  }
  gas_feedback = sfb;
  cln_vzero = false;
  t2_solve = st2;
  t2_ok = false;
  dtr_fail = false;
  cln_have_n = cln_have_c = false;
  cln_tc = -1.0e300;
  pm->dt = dt0;
  (void) SetSubsteps(dt0);
  if (!qt && global_variable::my_rank == 0) {
    std::printf("<rad_vet> clean_init steady: %s after %d passes, last change %.3e (tol "
                "%.1e; %.0f formal solutions); radiation E %.10e -> %.10e, F/c "
                "%.4e %.4e %.4e -> %.4e %.4e %.4e (volume sums)\n",
                ok ? "converged" : "NOT converged",
                std::min(n + 1, cln_steady_n), d, cln_steady_tol,
                vet_ncall - nc0, t0[0],
                t1[0], t0[1]/cl, t0[2]/cl, t0[3]/cl, t1[1]/cl, t1[2]/cl, t1[3]/cl);
    if (!ok) std::printf("CLEAN WARNING clean_init steady: not converged (residual %.3e, "
                         "tol %.1e)\n", d, cln_steady_tol);
  }
  // a last change that is not small is a diverged start, not an unconverged one
  if (!(d < 1.0e-2)) {
    RadVetFatal("clean_init steady: the last pass changed E or F/c by " +
                std::to_string(d) + " of max E (diverged: steady_n, "
                "problem/star_ic_equil_dtfac)");
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::InitFaceFluxes
//! \brief face fluxes as the mean of the two adjacent cell fluxes

void RadiationVet::InitFaceFluxes() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  auto u0_ = u0;
  for (int dir = 0; dir < 3; ++dir) {
    if (dir == 1 && !pmy_pack->pmesh->multi_d) continue;
    if (dir == 2 && !pmy_pack->pmesh->three_d) continue;
    auto f0 = (dir == 0) ? f0x1 : ((dir == 1) ? f0x2 : f0x3);
    auto fc = (dir == 0) ? cln_fc1 : ((dir == 1) ? cln_fc2 : cln_fc3);
    const int di = (dir == 0), dj = (dir == 1), dk = (dir == 2);
    SolveArgs x = MakeArgs();
    SolveFor("cln_f0", nmb1, ks, ke+dk, js, je+dj, is, ie+di,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      // (cubed sphere: the cells' F in the frame of y (WriteBack), along the normal)
      auto fn = [&](const int kk, const int jj, const int ii) {
        if (!x.cub) return u0_(m,VET_F1+dir,kk,jj,ii);
        Real q[3][3], d = 0.0;
        CsFrame(x, m, kk, jj, ii, q);
        for (int b = 0; b < 3; ++b) {
          for (int a = 0; a < 3; ++a) {
            d += x.g.At<CLG_N>(m,3*dir+b,k,j,i)*q[a][b]*u0_(m,VET_F1+a,kk,jj,ii);
          }
        }
        return d;
      };
      f0(m,k,j,i) = 0.5*(fn(k, j, i) + fn(k-dk, j-dj, i-di));
      fc(m,CLF_N+3,k,j,i) = f0(m,k,j,i);   // (telegraph: F_v^0 is this face F)
    });
  }
}

}  // namespace radvet
