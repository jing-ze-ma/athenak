//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_reference.cpp
//! \brief the well-balanced force reference: force_reference = wb_arad
//! (SetForceReference), wb_level (FrefLevel*) and the split reference work's
//! accumulator (FrefWacc*).

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "coordinates/cubed_sphere.hpp"
#include "driver/driver.hpp"
#include "driver/dt_retry.hpp"
#include "mhd/mhd.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "utils/repro_sum.hpp"
#include "utils/x1_rows.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::SetForceReference
//! \brief the reference acceleration of force_reference = wb_arad; resolves
//! force_reference_work = auto

void RadiationVet::SetForceReference(const DvceArray4D<Real> &a) {
  arad_ref = a;
  // force_reference_work = auto: split only if the pgen gives the reference work
  if (fref_wsplit_auto) {
    fref_wsplit = fref_wsplit_ok;
    fref_wsplit_auto = false;
    if (fref_wnsplit && !fref_wsplit) {
      RadVetFatal("<rad_vet>/force_reference_work = split, but this pgen gives no "
                  "reference work (auto resolves to full): remove the key");
    }
    if (global_variable::my_rank == 0) {
      std::cout << "<rad_vet> force_reference_work = auto -> "
                << (fref_wsplit ? "split" : "full") << std::endl;
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FrefLevel
//! \brief force_reference = wb_level: one reference per step (the work split and the
//! ledger stay exact), the radiation acceleration at the middle of that step.
//! end = true, after an accepted step: fref_te, its table at t^n+1 (FrefMeasure), and
//! fref_ts, its rate of change since the step before; then the next step's reference
//! te + dt/2 ts (FrefApply).  The gas gets the reference in the well-balanced pressure
//! and gives it back in the radiation solves; the two differ by the space error, so a
//! reference off by O(dt) is first order in time.  The rate is that of two steps: the
//! force of an sdirk2 step's first solve, on the line of the closures of the steps
//! before, is not on the second's line by more than O(dt^2).  The first rate after a
//! fresh start is not used (one step, O(dt^2)): the first step changes the force of thin
//! gas that the start leaves out of balance by more than itself, and the line through it
//! would give a reference of the wrong sign
//! end = false, cycle start: installs a restart's reference, once; a step of another dt
//! than the reference was made for (a retry, a restart with another dt) takes its own

void RadiationVet::FrefLevel(const bool end) {
  if (!fref_lvl) return;
  if (!fref_lvl_set) FrefLevelMode();
  const Real dt = pmy_pack->pmesh->dt;
  if (end) {
    if (!fref_lvl_meas) {   // no solve with feedback this step: the reference stays
      fref_te.clear();
      fref_rate = false;
      return;
    }
    fref_lvl_meas = false;
    std::vector<Real> te;
    if (fref_lvl_phi) {
      FrefLevelPhi(1, te);
    } else {
      FrefMeasure(te);
    }
    fref_ts.assign(te.size(), 0.0);
    if (fref_te.size() == te.size() && fref_tdt > 0.0 && !fref_try) {
      for (size_t n = 0; fref_rate && n < te.size(); ++n) {
        fref_ts[n] = (te[n] - fref_te[n])/fref_tdt;
      }
      fref_rate = true;   // (from the next step on)
    }
    fref_te = te;
    fref_try = false;
    FrefApply(dt);
    return;
  }
  if (fref_lvl_phi) {
    FrefLevelPhi(0, fref_te);
  } else if (cln_fref_set && !fref_lvl_live) {   // a restart's, read with cln_fref, once
    if (!cln_init) InitArrays();
    auto fr = cln_fref;
    auto a = arad_ref;
    auto &ix = pmy_pack->pmesh->mb_indcs;
    par_for("vet_frefl_rst", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, ix.ks,
            ix.ke, ix.js, ix.je, ix.is, ix.ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      a(m,k,j,i) = fr(m,0,k,j,i);
    });
    GhostFill(cln_fref, 3, 2, true, 0);
    fref_lvl_live = true;
  }
  if (!fref_te.empty() && dt != fref_tda) FrefApply(dt);
  fref_tdt = dt;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FrefMeasure
//! \brief x1 shells: te = <f_x1>/<rho> over each global x1 shell (row of blocks nx1 +
//! cell; exact repro::ShellSums), f the radiation force density of the step's last solve

void RadiationVet::FrefMeasure(std::vector<Real> &te) {
  auto fr = cln_fref;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1, nr = x1rows::Rows(pmy_pack->pmesh);
  const int is = id.is, nx1 = id.nx1, c1 = id.nx1 + 2*id.ng;
  auto uh = FluidRef::Get(pmy_pack).u0;
  auto vol = pmy_pack->pcoord->volume;
  auto row = x1rows::Of(pmy_pack);
  std::vector<Real> rs;   // q = n nr + row: n 0 rho a, 1 rho; per cell i
  repro::ShellSums("vet_frefl", 2*nr, c1, nmb1 + 1, id.ks, id.ke, id.js, id.je, is, id.ie,
                   KOKKOS_LAMBDA(const int q, const int m, const int k, const int j,
                                 const int i) {
    if (row(m) != q % nr) return 0.0;
    // (rho a: the step's radiation force, WriteBack)
    return vol(m,k,j,i)*((q >= nr) ? uh(m,IDN,k,j,i) : fr(m,1,k,j,i));
  }, rs);
  te.resize(nr*nx1);
  for (int r = 0; r < nr; ++r) {
    for (int i = 0; i < nx1; ++i) {
      te[r*nx1 + i] = rs[r*c1 + is + i]/rs[(nr + r)*c1 + is + i];
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FrefApply
//! \brief the reference te + dt/2 ts of a step dt, inside the pgen's WB window (else
//! a_ref0, cln_fref 2); cln_fref 3, 4: a_ref - a_ref0 as half-cell potentials (WbRadPhi)

void RadiationVet::FrefApply(const Real dt) {
  fref_tda = dt;
  std::vector<Real> t(fref_te);
  for (size_t n = 0; n < t.size(); ++n) t[n] += 0.5*dt*fref_ts[n];
  if (fref_lvl_phi) {
    FrefLevelPhi(2, t);
    return;
  }
  auto fr = cln_fref;
  auto a = arad_ref;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1, is = id.is, nx1 = id.nx1;
  auto x1v = pmy_pack->pcoord->x1v, x1f = pmy_pack->pcoord->xx1f;
  auto row = x1rows::Of(pmy_pack);
  FluidRef fl = FluidRef::Get(pmy_pack);
  // the pgen's a_ref, kept as the WB window's outside value and the base of the
  // potentials: once (the first step's redos restore cln_fref_set, not the arrays)
  if (!cln_fref_set && !fref_a0) {
    fref_a0 = true;
    par_for("vet_frefl0", DevExeSpace(), 0, nmb1, id.ks, id.ke, id.js, id.je, is,
            id.ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      fr(m,2,k,j,i) = a(m,k,j,i);
    });
  }
  DvceArray1D<Real> ab("vet_frefla", t.size());
  auto hb = Kokkos::create_mirror_view(ab);
  for (size_t n = 0; n < t.size(); ++n) hb(n) = t[n];
  Kokkos::deep_copy(ab, hb);
  const Real phx = fl.ph ? fl.ph->wb_phimax : (fl.pm ? fl.pm->wb_phimax : 1.0e300);
  const Real rmx = fl.ph ? fl.ph->wb_rmax : (fl.pm ? fl.pm->wb_rmax : 0.0);
  // the wall shell and the outer BC shell keep a_ref0 where it is in the x1 WB pair's
  // Phi_wb (use_phi_wb: the stars); else no a_ref0 balances there (rhse): measured
  const bool bck = fl.use_phi_wb;
  const Real x1w = pmy_pack->pmesh->x1min_phys*(1.0 + 1.0e-12);
  const Real x1o = pmy_pack->pmesh->mesh_size.x1max*(1.0 - 1.0e-12);
  auto phc = fl.phicc_wb;
  par_for("vet_frefl", DevExeSpace(), 0, nmb1, id.ks, id.ke, id.js, id.je, is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    // out of the window, and the BC shells, keep a_ref0
    const bool out = (phc(m,k,j,i) > phx) || (rmx > 0.0 && x1v(m,i) > rmx) ||
                     (bck && (x1f(m,i) <= x1w || x1f(m,i+1) >= x1o));
    a(m,k,j,i) = out ? fr(m,2,k,j,i) : ab(i - is + nx1*row(m));
    const Real d = a(m,k,j,i) - fr(m,2,k,j,i);
    fr(m,0,k,j,i) = a(m,k,j,i);
    fr(m,3,k,j,i) = d*(x1v(m,i) - x1f(m,i));
    fr(m,4,k,j,i) = d*(x1f(m,i+1) - x1v(m,i));
  });
  GhostFill(cln_fref, 3, 2, true, 0);
  cln_fref_set = true;
  fref_lvl_live = true;
}

//----------------------------------------------------------------------------------------
//! \fn int RadiationVet::FrefSlots
//! \brief the slots of cln_fref: wb_level on a shell geometry without lateral well
//! balancing reads 0..4 only (the x1 half-cell potentials; never the bins in Phi)

int RadiationVet::FrefSlots() const {
  if (force_ref == VET_FREF_CLEAN) return 3;
  FluidRef fl = FluidRef::Get(pmy_pack);
  const bool wba = fl.ph ? fl.ph->wb_all : (fl.pm ? fl.pm->wb_all : false);
  const bool sph = pmy_pack->pmesh->use_spherical_polar ||
                   pmy_pack->pmesh->use_cubed_sphere;
  return (sph && !wba) ? 5 : 9;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FrefLevelMode
//! \brief wb_level_bins, once, from phicc0: auto = phi on Cartesian and where a sp/cs
//! phicc0 is not spherical (wb_dirs = all), else the x1 shells (bitwise the shell path)

void RadiationVet::FrefLevelMode() {
  fref_lvl_set = true;
  Mesh *pm = pmy_pack->pmesh;
  FluidRef fl = FluidRef::Get(pmy_pack);
  const bool wba = fl.ph ? fl.ph->wb_all : (fl.pm ? fl.pm->wb_all : false);
  const bool sph = pm->use_spherical_polar || pm->use_cubed_sphere;
  fref_lvl_phi = !sph;   // the bins: Phi's level sets off a shell geometry
  if (sph && wba) {   // count cells off their (ks, js) cell's Phi
    auto pc = fl.phicc0;
    auto &id = pm->mb_indcs;
    const int ks = id.ks, js = id.js;
    Real nd = 0.0;
    Kokkos::parallel_reduce("vet_frefl_sph", Kokkos::MDRangePolicy<Kokkos::Rank<4>>(
        DevExeSpace(), {0, id.ks, id.js, id.is},
        {pmy_pack->nmb_thispack, id.ke + 1, id.je + 1, id.ie + 1}),
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &n) {
      if (fabs(pc(m,k,j,i) - pc(m,ks,js,i)) > 1.0e-12*fabs(pc(m,k,j,i))) n += 1.0;
    }, Kokkos::Sum<Real>(nd));
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, &nd, 1, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
    fref_lvl_phi = (nd > 0.0);
  }
  if (fref_lvl_phi ? (!wba || (fref_wsplit && !fref_wvec_ok)) : !sph) {
    RadVetFatal("<rad_vet>/force_reference = wb_level: Phi's level-set bins need "
                "wb_dirs = all and, with split work, a pgen giving the vector work "
                "(fref_wvec_ok)");
  }
  if (fref_lvl_phi) {
    RV_REALLOC(fref_lvl_f, pmy_pack->nmb_thispack, 3, u0.extent(2), u0.extent(3),
                    u0.extent(4));
  }
  if (global_variable::my_rank == 0) {
    std::cout << "<rad_vet> wb_level bins: " << (fref_lvl_phi ? "phi (level sets of "
              "Phi_eff, " + std::to_string(fref_lvl_nb) + " bins)" : std::string("x1 "
              "shells")) << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FrefLevelPhi
//! \brief FrefLevel of wb_level_bins = phi: bins uniform in Phi = phicc0 over the
//! window's range; exact per-bin sums (SlotAdd) of rho V, V f.n, rho V |grad Phi|
//! (f = fref_lvl_f); Gamma = S_a/S_g, psi = -int Gamma dPhi (LvlPsi). The reference in
//! the vector layout on every cell and ghost from Phi alone: 3 + 2 d + s the half-cell
//! psi differences (x1 less a_ref0's), 0..2 -grad psi (cs: Cartesian). Out of the window
//! (a_ref0, counted): Phi > wb_phimax, sp/cs wb_rmax, |grad Phi| < 1e-8 max.
//! mode 0: before the first reference, a_ref0; 1: the Gamma of each bin, measured, into
//! t; 2: the reference from t

void RadiationVet::FrefLevelPhi(const int mode, std::vector<Real> &tb) {
  auto fr = cln_fref;
  auto a0 = arad_ref;   // phi mode never writes arad_ref
  if (mode == 0) {
    if (fref_lvl_live) return;
    if (!cln_init) InitArrays();
    fref_lvl_live = cln_fref_set;
    if (cln_fref_set) return;
    par_for("vet_freflp0", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0,
            fr.extent_int(2) - 1, 0, fr.extent_int(3) - 1, 0, fr.extent_int(4) - 1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      fr(m,0,k,j,i) = a0(m,k,j,i);
    });
    return;
  }
  Mesh *pm = pmy_pack->pmesh;
  auto &id = pm->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, nb = fref_lvl_nb;
  FluidRef fl = FluidRef::Get(pmy_pack);
  auto uh = fl.u0;
  auto pc = fl.phicc0;
  auto p1 = fl.phi0->x1f, p2 = fl.phi0->x2f, p3 = fl.phi0->x3f;
  auto lf = fref_lvl_f;
  auto x1v = pmy_pack->pcoord->x1v, x1f = pmy_pack->pcoord->xx1f;
  auto x2v = pmy_pack->pcoord->x2v, x2f = pmy_pack->pcoord->xx2f;
  auto x3v = pmy_pack->pcoord->x3v, x3f = pmy_pack->pcoord->xx3f;
  auto vol = pmy_pack->pcoord->volume;
  auto &size = pmy_pack->pmb->mb_size;
  auto pnl = pmy_pack->pmb->mb_panel.d_view;
  const bool sph = pm->use_spherical_polar, cub = pm->use_cubed_sphere;
  const bool geo = sph || cub || pm->cart_str1, rad = sph || cub;
  const int nd = pm->three_d ? 3 : (pm->multi_d ? 2 : 1);
  const Real phx = fl.ph ? fl.ph->wb_phimax : (fl.pm ? fl.pm->wb_phimax : 1.0e300);
  const Real rmx = fl.ph ? fl.ph->wb_rmax : (fl.pm ? fl.pm->wb_rmax : 0.0);
  // Phi on a cell's faces along d (s 0 lower, 1 upper); the window (no x1 BC-shell cut:
  // not a level surface, a curl); g with g.(X_f+ - X_f-) = D_d (cs: Cramer on the
  // face-point differences)
  auto pf = KOKKOS_LAMBDA(const int d, const int s, const int m, const int k,
                          const int j, const int i) {
    return (d == 0) ? p1(m,k,j,i+s) : ((d == 1) ? p2(m,k,j+s,i) : p3(m,k+s,j,i));
  };
  auto win = KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    return !(pc(m,k,j,i) > phx) && !(rad && rmx > 0.0 && x1v(m,i) > rmx);
  };
  auto grad = KOKKOS_LAMBDA(const int m, const int k, const int j, const int i,
                            const Real D[3], Real g[3]) {
    const auto &z = size.d_view(m);
    if (!cub) {
      const Real l[3] = {geo ? x1f(m,i+1) - x1f(m,i) : z.dx1,
                         sph ? x1v(m,i)*fabs(x2f(m,j+1) - x2f(m,j)) : z.dx2,
                         sph ? x1v(m,i)*fabs(sin(x2v(m,j))*(x3f(m,k+1) - x3f(m,k))) :
                               z.dx3};
      for (int d = 0; d < 3; ++d) g[d] = (d < nd) ? D[d]/l[d] : 0.0;
      return;
    }
    const Real q = 0.25*M_PI, r = x1v(m,i);
    Real a[3][3], e[3], f[3], c[3][3], det = 0.0;
    cubed_sphere::PanelToCart(pnl(m), q*x2v(m,j), q*x3v(m,k), a[0]);
    for (int b = 0; b < 3; ++b) a[0][b] *= x1f(m,i+1) - x1f(m,i);
    for (int d = 1; d < 3; ++d) {
      cubed_sphere::PanelToCart(pnl(m), q*((d == 1) ? x2f(m,j) : x2v(m,j)),
                                q*((d == 1) ? x3v(m,k) : x3f(m,k)), e);
      cubed_sphere::PanelToCart(pnl(m), q*((d == 1) ? x2f(m,j+1) : x2v(m,j)),
                                q*((d == 1) ? x3v(m,k) : x3f(m,k+1)), f);
      for (int b = 0; b < 3; ++b) a[d][b] = r*(f[b] - e[b]);
    }
    for (int d = 0; d < 3; ++d) {   // c[d] = a[d+1] x a[d+2]
      const int p = (d + 1)%3, n = (d + 2)%3;
      for (int b = 0; b < 3; ++b) {
        c[d][b] = a[p][(b + 1)%3]*a[n][(b + 2)%3] - a[p][(b + 2)%3]*a[n][(b + 1)%3];
      }
    }
    for (int b = 0; b < 3; ++b) det += a[0][b]*c[0][b];
    for (int b = 0; b < 3; ++b) g[b] = (D[0]*c[0][b] + D[1]*c[1][b] + D[2]*c[2][b])/det;
  };
  auto gphi = KOKKOS_LAMBDA(const int m, const int k, const int j, const int i,
                            Real g[3]) {
    Real D[3] = {0.0, 0.0, 0.0};
    for (int d = 0; d < nd; ++d) D[d] = pf(d,1,m,k,j,i) - pf(d,0,m,k,j,i);
    grad(m, k, j, i, D, g);
    return sqrt(g[0]*g[0] + g[1]*g[1] + g[2]*g[2]);
  };
  // the range (-lo, hi, max |grad Phi|): one Allreduce(MAX), the same bits on every rank
  const int nx1 = id.nx1, nx2 = id.nx2, nkji = id.nx3*nx2*nx1;
  const int is = id.is, js = id.js, ks = id.ks;
  Real r3[3] = {-1.0e300, -1.0e300, 0.0};
  for (int q = 0; q < 3; ++q) {
    Kokkos::parallel_reduce("vet_freflp_rng", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            nmb*nkji),
    KOKKOS_LAMBDA(const int n, Real &v) {
      const int m = n/nkji, k = ks + (n%nkji)/(nx2*nx1), j = js + (n%(nx2*nx1))/nx1;
      const int i = is + n%nx1;
      Real g[3];
      if (win(m,k,j,i)) v = fmax(v, (q == 0) ? -pc(m,k,j,i) : ((q == 1) ? pc(m,k,j,i) :
                                                                gphi(m,k,j,i,g)));
    }, Kokkos::Max<Real>(r3[q]));
  }
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, r3, 3, MPI_ATHENA_REAL, MPI_MAX, MPI_COMM_WORLD);
#endif
  const Real lo = -r3[0], dp = (r3[1] > lo) ? (r3[1] - lo)/nb : 1.0, gfl = 1.0e-8*r3[2];
  if (mode == 1) {
    // sums q nb + b (rho V, V f.n, rho V |grad Phi|); 3 nb, 3 nb + 1: window, gflat cuts
    const int nc = 3*nb + 2;
    auto sl = repro::SlotScratch("vet_freflp", nc);
    par_for("vet_freflp_sum", DevExeSpace(), 0, nmb - 1, id.ks, id.ke, id.js, id.je, is,
            id.ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      Real g[3];
      if (!win(m,k,j,i)) {repro::SlotAdd(sl, 3*nb, m, k, j, i, 1.0); return;}
      const Real gn = gphi(m,k,j,i,g), d = uh(m,IDN,k,j,i);
      if (!(gn > gfl)) {repro::SlotAdd(sl, 3*nb + 1, m, k, j, i, 1.0); return;}
      const int b = Kokkos::min(Kokkos::max(static_cast<int>(Kokkos::floor((pc(m,k,j,i) -
                                                                           lo)/dp)), 0),
                                nb - 1);
      const Real v = geo ? vol(m,k,j,i) : size.d_view(m).dx1*size.d_view(m).dx2*
                                           size.d_view(m).dx3;
      Real fg = 0.0;
      for (int n = 0; n < 3; ++n) fg += lf(m,n,k,j,i)*g[n];
      repro::SlotAdd(sl, b, m, k, j, i, d*v);
      repro::SlotAdd(sl, nb + b, m, k, j, i, v*fg/gn);
      repro::SlotAdd(sl, 2*nb + b, m, k, j, i, d*v*gn);
    });
    DvceArray1D<Real> sd("vet_freflp_s", nc);
    repro::SlotSum(sl, sd, nc);
    auto hs = Kokkos::create_mirror_view_and_copy(HostMemSpace(), sd);
#if MPI_PARALLEL_ENABLED   // (rank 0 holds the sums, the others 0: exact)
    MPI_Allreduce(MPI_IN_PLACE, hs.data(), nc, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
    // Gamma_b, an empty bin linear in b between its non-empty neighbours, constant beyond
    // the ends
    int64_t *cnt = fref_lvl_cnt;
    const int64_t old[3] = {cnt[0], cnt[1], cnt[2]};
    std::vector<int> nz;
    for (int b = 0; b < nb; ++b) {
      if (hs(b) > 0.0 && hs(2*nb + b) > 0.0) nz.push_back(b);
    }
    cnt[0] = std::llround(hs(3*nb));
    cnt[1] = std::llround(hs(3*nb + 1));
    cnt[2] = nb - static_cast<int64_t>(nz.size());
    auto gam = [&](const int c) {return hs(nb + c)/hs(2*nb + c);};
    int ng1 = 0;
    tb.resize(nb);
    for (int b = 0, n = 0, nn = static_cast<int>(nz.size()); b < nb; ++b) {
      while (n + 1 < nn && nz[n + 1] <= b) ++n;
      const int b0 = nn ? nz[n] : 0, b1 = (n + 1 < nn) ? nz[n + 1] : b0;
      tb[b] = !nn ? 0.0 : ((b <= b0 || b1 == b0) ? gam(b0) :
              gam(b0) + (gam(b1) - gam(b0))*static_cast<Real>(b - b0)/(b1 - b0));
      ng1 += (tb[b] >= 1.0) ? 1 : 0;
    }
    const bool chg = cnt[0] != old[0] || cnt[1] != old[1] || cnt[2] != old[2] ||
                     cnt[3] != ng1;
    cnt[3] = ng1;
    if (chg && global_variable::my_rank == 0) {
      std::printf("<rad_vet> wb_level bins: cycle %d, %d bins on Phi [%.6e, %.6e]; out "
                  "of the window (lobe / wb_rmax) %lld cells, gflat %lld cells; empty "
                  "%lld bins, Gamma >= 1 %lld bins\n", pm->ncycle, nb, lo, lo + nb*dp,
                  // NOLINTNEXTLINE(runtime/int)
                  static_cast<long long>(cnt[0]), static_cast<long long>(cnt[1]),
                  // NOLINTNEXTLINE(runtime/int)
                  static_cast<long long>(cnt[2]), static_cast<long long>(cnt[3]));
    }
    return;
  }
  // the table: edge Gamma the neighbours' mean, psi integrated exactly
  auto &t = fref_lvl_psi.t;
  if (t.extent_int(0) != 3*nb + 2) t = DvceArray1D<Real>("vet_freflp_t", 3*nb + 2);
  auto ht = Kokkos::create_mirror_view(t);
  for (int b = 0; b < nb; ++b) ht(2*nb + 2 + b) = tb[b];
  for (int e = 0; e <= nb; ++e) {
    ht(nb + 1 + e) = 0.5*(ht(2*nb + 2 + std::max(e - 1, 0)) +
                          ht(2*nb + 2 + std::min(e, nb - 1)));
  }
  ht(0) = 0.0;
  for (int b = 0; b < nb; ++b) {
    ht(b + 1) = ht(b) - 0.25*dp*(ht(nb + 1 + b) + 2.0*ht(2*nb + 2 + b) + ht(nb + 2 + b));
  }
  Kokkos::deep_copy(t, ht);
  fref_lvl_psi.p0 = lo;
  fref_lvl_psi.dp = dp;
  fref_lvl_psi.nb = nb;
  auto psi = fref_lvl_psi;
  par_for("vet_freflp", DevExeSpace(), 0, nmb - 1, 0, fr.extent_int(2) - 1, 0,
          fr.extent_int(3) - 1, 0, fr.extent_int(4) - 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real a = a0(m,k,j,i), sc = psi(pc(m,k,j,i));
    Real g[3], u[3] = {1.0, 0.0, 0.0}, D[3] = {0.0, 0.0, 0.0};
    const bool in = win(m,k,j,i) && gphi(m,k,j,i,g) > gfl;
    const Real h[2] = {geo ? x1v(m,i) - x1f(m,i) : 0.5*size.d_view(m).dx1,
                       geo ? x1f(m,i+1) - x1v(m,i) : 0.5*size.d_view(m).dx1};
    for (int d = 0; d < 3; ++d) {
      const bool on = in && d < nd;
      const Real p[2] = {on ? psi(pf(d,0,m,k,j,i)) - sc : 0.0,
                         on ? sc - psi(pf(d,1,m,k,j,i)) : 0.0};
      D[d] = on ? p[0] + p[1] : 0.0;
      for (int s = 0; s < 2; ++s) {
        fr(m,3+2*d+s,k,j,i) = p[s] - ((in && d == 0) ? a*h[s] : 0.0);
      }
    }
    grad(m, k, j, i, D, g);
    if (cub)
      cubed_sphere::PanelToCart(pnl(m), 0.25*M_PI*x2v(m,j), 0.25*M_PI*x3v(m,k), u);
    for (int b = 0; b < 3; ++b) fr(m,b,k,j,i) = in ? g[b] : a*u[b];   // psi: all of f
  });
  cln_fref_set = true;
  fref_lvl_live = true;
}

//----------------------------------------------------------------------------------------
//! \fn RadiationVet::FrefWaccOn, FrefWaccStage, FrefWaccNow, FrefWaccShare,
//!     FrefWaccGam0, FrefWacc
//! \brief force_reference_work = split: the accumulator of the reference work the gas
//! receives in the hydro stages (fref_wacc).  sdirk2 with fref_wstage (FrefWaccNow):
//! stage 1's E pays w = h rho a_ref.v at the solve's own velocity, its write-back leaves
//! (W1 - w)/2 in fref_wacc, and stage 2 pays that and the hydro's W2/2: with Y2's weight
//! 1/2 the step's sum is the gas's (W1 + W2)/2, exactly.  An E that follows its sources
//! within dt then sees the force at t^n + g dt and, (1/2 - (1 - g) g)/g = 1, at t^n + dt:
//! second order.  (W1 whole in stage 1: a force 1/g too strong; g W1 there: one at
//! t^n + dt/(2 g) at the end of the step; both first order.)

bool RadiationVet::FrefWaccOn() const {
  // also the backward-Euler steps of an sdirk2 run (first step, a redo)
  return fref_wsplit && (!t2_ok || FrefWaccStage());
}

bool RadiationVet::FrefWaccStage() const {
  return t2_ok;
}

bool RadiationVet::FrefWaccNow() const {
  return fref_wstage && FrefWaccStage() && t2_solve == VET_T2S_STAGE1;
}

Real RadiationVet::FrefWaccShare() const {
  return FrefWaccStage() ? 1.0 : dt_sub/pmy_pack->pmesh->dt;
}

Real RadiationVet::FrefWaccGam0(Real bdt, Real dt_mesh) const {
  // sdirk2: each stage solve pays its hydro stage's work; fref_wstage: stage 2 also what
  // stage 1's write-back left there
  if (FrefWaccStage() && !fref_wstage) return 0.0;
  for (int s = 0; s < fref_hnst; ++s) {
    if (std::abs(bdt - fref_hbeta[s]*dt_mesh) <= 1.0e-12*fref_hbeta[s]*dt_mesh) {
      return (FrefWaccStage() && s > 0) ? 1.0 : fref_hgam0[s];
    }
  }
  std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
            << "<rad_vet>/force_reference_work = split with time_scheme = be: no hydro "
            << "stage has beta dt = " << bdt << " (dt = " << dt_mesh << "; integrators "
            << "rk1, rk2, rk3 supported)"
            << std::endl;
  std::exit(EXIT_FAILURE);
  return 0.0;
}

DvceArray4D<Real> RadiationVet::FrefWacc() {
  const int n0 = arad_ref.extent_int(0), n1 = arad_ref.extent_int(1);
  const int n2 = arad_ref.extent_int(2), n3 = arad_ref.extent_int(3);
  if (fref_wacc.extent_int(0) != n0 || fref_wacc.extent_int(1) != n1 ||
      fref_wacc.extent_int(2) != n2 || fref_wacc.extent_int(3) != n3) {
    RV_REALLOC(fref_wacc, n0, n1, n2, n3);
    Kokkos::deep_copy(fref_wacc, 0.0);
  }
  return fref_wacc;
}

//----------------------------------------------------------------------------------------
//! \fn int RadiationVet::FrefBgNch
//! \brief restart channels of the rotating set's background (cln_frs): the fluid's
//! conserved variables, E and F, MHD bcc, then one channel of (dt, key, have) at
//! i = 0, 1, 2; none without force_reference = clean or without a rotating set

int RadiationVet::FrefBgNch() const {
  if (force_ref != VET_FREF_CLEAN || !ScRotOn()) return 0;
  FluidRef fl = FluidRef::Get(pmy_pack);
  if (!fl.on) return 0;
  return fl.u0.extent_int(1) + 4 + (fl.mhd ? 3 : 0) + 1;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FrefSetsStep
//! \brief the top of a cycle (Driver, before the dt_retry checkpoint; not on a retry):
//! force_reference = clean with a rotating set.  Before the first reference is measured
//! (its coupled solve is this step's) the step's start state is the background; once it
//! is set, a step whose set is not the reference's takes the new set's reference
//! (FrefSetSolve).  Never measured on the current state: always on the background.

void RadiationVet::FrefSetsStep(Driver *pdrive) {
  // wb_level: the arrays before the checkpoint of the step, else the redo of a first step
  // without a steady start gets cln_fref (and the pgen's a_ref0 in it) back empty
  if (fref_lvl && !cln_init) InitArrays();
  if (force_ref != VET_FREF_CLEAN || !ScRotOn() || FrefBgNch() == 0) return;
  Mesh *pm = pmy_pack->pmesh;
  if (cln_frs == nullptr) cln_frs = std::make_unique<FrefSets>();
  FrefSets &S = *cln_frs;
  const Real key = (vgd_slab == 1) ? ScSlabKey(RotBlock(pm->ncycle)) :
                                     RotAngle(pm->ncycle);
  if (!cln_fref_set) {
    FluidRef fl = FluidRef::Get(pmy_pack);
    const int nf = fl.u0.extent_int(1), nb = FrefBgNch() - 1;
    if (S.bg.extent_int(0) != fl.u0.extent_int(0) || S.bg.extent_int(1) != nb) {
      S.bg = DvceArray5D<Real>("vet_fref_bg", fl.u0.extent(0), nb, fl.u0.extent(2),
                               fl.u0.extent(3), fl.u0.extent(4));
    }
    auto AL = Kokkos::ALL;
    auto bg = S.bg;
    Kokkos::deep_copy(Kokkos::subview(bg, AL, std::make_pair(0, nf), AL, AL, AL), fl.u0);
    Kokkos::deep_copy(Kokkos::subview(bg, AL, std::make_pair(nf, nf + 4), AL, AL, AL),
                      Kokkos::subview(u0, AL, std::make_pair(VET_E, VET_E + 4), AL, AL,
                                      AL));
    if (fl.mhd) {
      Kokkos::deep_copy(Kokkos::subview(bg, AL, std::make_pair(nf + 4, nf + 7), AL, AL,
                                        AL), fl.pm->bcc0);
    }
    S.dt = pm->dt;
    S.key = key;
    S.have = true;
    return;
  }
  if (!S.have) {
    RadVetFatal("force_reference = clean with a rotating set: no background of the "
                "reference (a restart file of another layout)");
  }
  if (key == S.key) return;
  FrefSetSolve(pdrive, key);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FrefSetSolve
//! \brief the reference force of set key on the background: the whole state is copied
//! (dtretry::Snapshot, plus the members the checkpoint skips: the rays' I^n and the
//! closure redo's), the background is loaded with the rays' memory dropped (a fresh
//! start's), the steady start (steady_init = steady) and then one coupled backward-Euler
//! radiation step of the background's dt measure the force exactly as at t = 0
//! (cln_fref_set false: the gas momentum frozen, cln_fref captured), the state is put
//! back and cln_fref takes the new force.  Every rank, deterministic: a restart redoes
//! it bitwise (the background is in the file, FrefBgNch).

void RadiationVet::FrefSetSolve(Driver *pdrive, const Real key) {
  Mesh *pm = pmy_pack->pmesh;
  FrefSets &S = *cln_frs;
  Kokkos::Timer tm;
  dtretry::Snapshot snap;
  snap.Take(pm);
  // members the checkpoint does not visit: kept by handle (the side solve allocates its
  // own I^n) or by copy
  auto clone5 = [](const auto &a) {
    using V = std::decay_t<decltype(a)>;
    V c;
    if (a.is_allocated() && a.span() > 0) {
      c = V(Kokkos::view_alloc("vet_frs_c", Kokkos::WithoutInitializing),
            a.layout());
      Kokkos::deep_copy(c, a);
    }
    return c;
  };
  auto tds = vgd_tds, tdp = vgd_tdp;   // (RayArr5D)
  auto trk0 = trk;   // (their lines; the side solve makes its own)
  if (vgd_trk) {trk = nullptr; trk_cur = RayArr5D();}
  auto tdr = vgd_tdr, tdrtop = vgd_tdrtop;
  auto tdm = vgd_tdm;
  auto tdmh = vgd_tdmh;
  const int tdb0 = vgd_tdb0, tdrcyc = vgd_tdrcyc, redon = cln_redo_n;
  const Real tdrta = vgd_tdrta, pud = pos_un_drop;
  auto wci = clone5(cln_wci), vbf = clone5(vray_bf);
  auto redoc = clone5(cln_redo_c);   // (HistArr5D)
  vgd_tds = RayArr5D();
  vgd_tdp = RayArr5D();
  vgd_tdr = DvceArray5D<Real>();
  vgd_tdx = RayArr5D();
  vgd_tdrcyc = -1;
  cln_redo_n = -1;
  // the background
  FluidRef fl = FluidRef::Get(pmy_pack);
  const int nf = fl.u0.extent_int(1);
  auto AL = Kokkos::ALL;
  Kokkos::deep_copy(fl.u0, Kokkos::subview(S.bg, AL, std::make_pair(0, nf), AL, AL, AL));
  Kokkos::deep_copy(Kokkos::subview(u0, AL, std::make_pair(VET_E, VET_E + 4), AL, AL, AL),
                    Kokkos::subview(S.bg, AL, std::make_pair(nf, nf + 4), AL, AL, AL));
  if (fl.mhd) {
    Kokkos::deep_copy(fl.pm->bcc0, Kokkos::subview(S.bg, AL, std::make_pair(nf + 4,
                                                                           nf + 7),
                                                   AL, AL, AL));
  }
  FluidRefresh(pdrive);
  InitFaceFluxes();
  const Real dt0 = pm->dt;
  pm->dt = S.dt;
  dt_sub = pm->dt;
  (void) SetSubsteps(pm->dt);
  cln_fref_set = false;
  cln_have_n = cln_have_c = false;
  cln_tc = -1.0e300;
  dtr_fail = false;
  S.quiet = true;
  const Real nc0 = vet_ncall;
  if (cln_steady) SteadyStart(pdrive);
  // the first coupled solve: backward Euler at the background's dt, gas momentum frozen
  const int st2 = t2_solve;
  t2_solve = VET_T2S_NONE;
  for (int stage = 1; stage <= nstage; ++stage) {RunStage(pdrive, stage);}
  (void) StageTimers(pdrive, 1);
  t2_solve = st2;
  S.quiet = false;
  const bool ok = cln_fref_set;
  // how far the new set's equilibrium of the background moved the gas energy and E
  // (largest change over each one's largest value; reported)
  Real de = 0.0, dr = 0.0, me = 0.0, mr = 0.0;
  {
    auto &id = pm->mb_indcs;
    const int is = id.is, js = id.js, ks = id.ks, ni = id.nx1, nj = id.nx2, nk = id.nx3;
    auto bg = S.bg;
    auto uf = fl.u0;
    auto ur = u0;
    const int ie = IEN;
    Kokkos::parallel_reduce("vet_frs_chg", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            pmy_pack->nmb_thispack*ni*nj*nk),
    KOKKOS_LAMBDA(const int q, Real &a, Real &b, Real &c, Real &d) {
      const int m = q/(ni*nj*nk), k = ks + (q/(ni*nj))%nk;
      const int j = js + (q/ni)%nj, i = is + q%ni;
      a = fmax(a, fabs(uf(m,ie,k,j,i) - bg(m,ie,k,j,i)));
      b = fmax(b, fabs(ur(m,VET_E,k,j,i) - bg(m,nf,k,j,i)));
      c = fmax(c, fabs(bg(m,ie,k,j,i)));
      d = fmax(d, fabs(bg(m,nf,k,j,i)));
    }, Kokkos::Max<Real>(de), Kokkos::Max<Real>(dr), Kokkos::Max<Real>(me),
       Kokkos::Max<Real>(mr));
    de = GlobalReduce(de, true)/fmax(GlobalReduce(me, true), 1.0e-300);
    dr = GlobalReduce(dr, true)/fmax(GlobalReduce(mr, true), 1.0e-300);
  }
  const double ncall = vet_ncall - nc0;
  DvceArray5D<Real> fnew = clone5(cln_fref);
  // the state back
  pm->dt = dt0;
  vgd_tds = tds;
  vgd_tdp = tdp;
  if (vgd_trk) {trk = trk0; trk_cur = RayArr5D();}
  vgd_tdr = tdr;
  vgd_tdrtop = tdrtop;
  vgd_tdm = tdm;
  vgd_tdmh = tdmh;
  vgd_tdb0 = tdb0;
  vgd_tdrcyc = tdrcyc;
  vgd_tdrta = tdrta;
  cln_redo_n = redon;
  pos_un_drop = pud;
  if (wci.is_allocated()) Kokkos::deep_copy(cln_wci, wci);
  if (redoc.is_allocated()) Kokkos::deep_copy(cln_redo_c, redoc);
  if (vbf.is_allocated()) Kokkos::deep_copy(vray_bf, vbf);
  snap.PutBack(pm);
  if (!ok) {
    RadVetFatal("force_reference = clean, rotating set: the reference solve of set " +
                std::to_string(key) + " on the background failed");
  }
  Kokkos::deep_copy(cln_fref, fnew);
  S.key = key;
  S.nsolve += 1;
  S.npass += static_cast<int>(ncall);
  const double w = tm.seconds();
  S.wall += w;
  if (global_variable::my_rank == 0) {
    std::printf("<rad_vet> rotating set: reference force of set %.17g on the background "
                "(cycle %d, %.0f formal solutions, %.3f s; its equilibrium moved the gas "
                "energy by %.3e, E by %.3e of their max)\n", key, pm->ncycle, ncall, w,
                de, dr);
  }
}

}  // namespace radvet
