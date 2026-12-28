//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_tests.cpp
//! \brief test problems for the grey photon VET module, selected by <problem>/vet_test.
//!
//!   pulse1d (convergence check): 1-D periodic Gaussian in E with f = |F|/(cE) = 1
//!           EXACTLY.  At f = 1 the M1 closure gives chi = 1, P = E, the two
//!           eigenvalues merge at +c, and the system reduces to dE/dt + c dE/dx = 0:
//!           the pulse translates rigidly at c, so the exact solution after one box
//!           crossing is the initial condition.  That is the only free-streaming case
//!           that is exactly solvable under M1 (with f < 1 the profile spreads), which
//!           is why f = 1 is used here rather than 0.9.
//!
//! Static media (T3/T3c/T5).  All three carry a <hydro> block, which
//! is where rho -- and so rho*kappa -- comes from; the two static ones run with
//! <rad_vet>/gas_feedback = false, which is what "static gas" means here: the radiation
//! feels the opacity, the gas is not pushed or heated by it.
//!
//!   thick_pulse (T3)  1-D Gaussian in E in a scattering-dominated static medium.  The
//!                     variance must grow at 2D, D = c/(3 rho kappa), at every
//!                     tau_cell = rho kappa dx.  `nyquist_amp` seeds the odd-even mode
//!                     on top, whose decay rate is the second half of the gate.
//!   tophat      (T3c) top-hat in E at tau_cell = 1e4: the limiter-clipped extremum at
//!                     which the uncorrected HLL flux is ~tau_cell times too diffusive.
//!   equil       (T5)  uniform single-zone equilibration, HERACLES/Turner & Stone
//!                     numbers, code units = cgs.
//!
//! Moving or heated media (T4/T4b/T6).  These three carry a MOVING or a HEATING
//! medium, so hydro is evolved for real and gas_feedback is on.
//!
//!   advect_pulse   (T4)  Krumholz et al. (2007) / QUOKKA advecting radiation pulse: a
//!                        Gaussian temperature pulse in radiative equilibrium whose
//!                        density is set by UNIFORM TOTAL (gas + radiation) pressure,
//!                        advected at a uniform v.  Tests the enthalpy-flux split.
//!   advect_uniform (T4b) uniform medium at v, initialised at the EXACT fixed point of
//!                        the sect. 1 sources (F0 = 0, E0 = arad T^4): the gas
//!                        temperature must not move.  Tests the SOURCE form.
//!   marshak        (T6)  cold slab heated by a radiation bath at x1min (the <rad_vet>
//!                        x1 boundary); CONSTANT c_v, not Su-Olson (see the input file).

#include <math.h>

#include <algorithm>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "athena.hpp"
#include "parameter_input.hpp"
#include "coordinates/cell_locations.hpp"
#include "mesh/mesh.hpp"
#include "eos/eos.hpp"
#include "hydro/hydro.hpp"
#include "mhd/mhd.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "globals.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rad_vet_closure.hpp"
#include "rad_vet/closure/rad_vet_closure_local.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/closure/rays/lc_along.hpp"
#include "pgen/pgen.hpp"
#include "utils/repro_sum.hpp"

namespace {
// a UNIFORM field problem/vet_b0_1..3 under <mhd> (force free, div B = 0), so
// that the uniform-gas tests (equil, marshak, thick_pulse/tophat, advect_uniform) run the
// |B|^2/2 bookkeeping of every VET temperature; 0 under <hydro> (never read)
Real vet_emag = 0.0;
// marshak with problem/b_x1max: arad T^4 linear in x1 (the diffusion slab), DiffSlabHist
Real vet_ds_x0 = 0.0, vet_ds_x1 = 1.0, vet_ds_b0 = 0.0, vet_ds_b1 = 0.0;
// problem/b_hrho > 0 (line-3u): the exponential slab, rho = gas_rho r^i per cell (global
// x1 index i, r = e^-dx/H, cell-constant chi = chi0 r^i) and arad T^4 linear in the
// cells' optical depth tau from x1min (B = b0 + bs tau, tau at a centre = chi0 dx
// ((1 - r^i)/(1 - r) + r^i/2), at a face chi0 dx (1 - r^i)/(1 - r)): the transport
// solution is I = B - mu dB/dtau wherever both baths are optically far, F/c = -bs/3
Real vet_ds_h = 0.0, vet_ds_dx = 1.0, vet_ds_c0 = 0.0, vet_ds_bs = 0.0, vet_ds_tt = 0.0;
} // namespace

// (the exponential slab: tau from x1min at cell i's lower face (c = 0) or centre (c = 1))
KOKKOS_INLINE_FUNCTION
Real DiffSlabTau(const int i, const int c, const Real r, const Real c0dx) {
  const Real ri = pow(r, static_cast<Real>(i));
  return c0dx*((1.0 - ri)/(1.0 - r) + 0.5*c*ri);
}

//----------------------------------------------------------------------------------------
//! \fn void DiffSlabHist
//! \brief (marshak, problem/b_x1max) sums over the middle half of x1,
//! x1min + L/4 <= x1 <= x1max - L/4 (cells by centre, x1 faces by position): nc cells,
//! sx, sxx, sE, sxE (the least-squares dE/dx), sEB = sum (E/B - 1)^2 (B = arad T^4 of the
//! linear profile), sEJ = sum (E/J - 1)^2 (J = CLN_JR, the rays'), nf faces, sH = sum
//! of the rays' booked x1 face sums (CLN_FX, sum_d w_d mu_d I_d = F/c), sF = sum F1/c of
//! the cells (the F rows)

//! The exponential slab (problem/b_hrho) adds, over the x1 faces at least tau_v = 13
//! optical depths from both baths (their isotropic inflow's flux error 3 E_4(tau) <
//! 3 e^-tau < 7e-6): nv faces, sv = sum (F_booked/F_exact - 1), sv2 its squares,
//! st = sum of the faces' upper-cell tau_cell, svm = sum |F/F_ex - 1|^8 (a max proxy)

void DiffSlabHist(HistoryData *pdata, Mesh *pm) {
  pdata->nhist = 15;
  const char *lab[15] = {"nc", "sx", "sxx", "sE", "sxE", "sEB", "sEJ", "nf", "sH", "sF",
                         "nv", "sv", "sv2", "st", "svm"};
  for (int n = 0; n < pdata->nhist; ++n) {pdata->label[n] = lab[n];}
  MeshBlockPack *pmbp = pm->pmb_pack;
  radvet::RadiationVet *pr = pmbp->pradvet;
  auto u0 = pr->u0;
  auto cs = pr->cln_s;
  const bool hc = cs.extent_int(0) >= pmbp->nmb_thispack &&
                  cs.extent_int(1) > radvet::CLN_JR;
  auto &size = pmbp->pmb->mb_size;
  auto &indcs = pm->mb_indcs;
  const int is = indcs.is, js = indcs.js, ks = indcs.ks;
  const int nx1 = indcs.nx1, nx2 = indcs.nx2, nx3 = indcs.nx3;
  const Real x0 = vet_ds_x0, x1 = vet_ds_x1, b0 = vet_ds_b0, b1 = vet_ds_b1;
  const Real ql = x0 + 0.25*(x1 - x0), qh = x1 - 0.25*(x1 - x0);
  const Real ic = 1.0/pr->c_light;
  const bool ex = vet_ds_h > 0.0;
  const Real er = ex ? exp(-vet_ds_dx/vet_ds_h) : 1.0, c0dx = vet_ds_c0*vet_ds_dx;
  const Real bs = vet_ds_bs, tt = vet_ds_tt, dxc = vet_ds_dx;
  const int nkji = nx3*nx2*nx1, nji = nx2*nx1;
  array_sum::GlobalSum sum_this_mb;
  repro::HistSums("VetDiffSlabHist", pmbp->nmb_thispack, nkji, nx1,
  KOKKOS_LAMBDA(const int &idx, array_sum::GlobalSum &mb_sum) {
    int m = idx/nkji;
    int k = (idx - m*nkji)/nji;
    int j = (idx - m*nkji - k*nji)/nx1;
    int i = idx - m*nkji - k*nji - j*nx1;
    k += ks; j += js; i += is;
    array_sum::GlobalSum hv;
    for (int n = 0; n < NHISTORY_VARIABLES; ++n) {hv.the_array[n] = 0.0;}
    const Real xm = size.d_view(m).x1min, xp = size.d_view(m).x1max;
    const Real x = CellCenterX(i-is, nx1, xm, xp);
    const Real xf = LeftEdgeX(i-is, nx1, xm, xp);
    const int ig = static_cast<int>(floor((x - x0)/dxc));   // (global x1 index)
    if (x >= ql && x <= qh) {
      const Real e = u0(m,radvet::VET_E,k,j,i);
      const Real b = ex ? b0 + bs*DiffSlabTau(ig, 1, er, c0dx)
                        : b0 + (b1 - b0)*(x - x0)/(x1 - x0);
      hv.the_array[0] = 1.0;
      hv.the_array[1] = x;
      hv.the_array[2] = x*x;
      hv.the_array[3] = e;
      hv.the_array[4] = x*e;
      hv.the_array[5] = SQR(e/b - 1.0);
      const Real jr = hc ? cs(m,radvet::CLN_JR,k,j,i) : 0.0;
      hv.the_array[6] = (jr > 0.0) ? SQR(e/jr - 1.0) : 1.0;
      hv.the_array[9] = u0(m,radvet::VET_F1,k,j,i)*ic;
    }
    if (xf >= ql && xf <= qh) {
      hv.the_array[7] = 1.0;
      hv.the_array[8] = hc ? cs(m,radvet::CLN_FX,k,j,i) : 0.0;
    }
    if (ex && ig > 0) {
      const Real tf = DiffSlabTau(ig, 0, er, c0dx);
      if (tf >= 13.0 && tt - tf >= 13.0) {
        const Real d = (hc ? cs(m,radvet::CLN_FX,k,j,i) : 0.0)/(-bs/3.0) - 1.0;
        hv.the_array[10] = 1.0;
        hv.the_array[11] = d;
        hv.the_array[12] = d*d;
        hv.the_array[13] = c0dx*pow(er, static_cast<Real>(ig));
        hv.the_array[14] = SQR(SQR(SQR(d)));
      }
    }
    mb_sum += hv;
  }, sum_this_mb);
  for (int n = 0; n < 15; ++n) {pdata->hdata[n] = sum_this_mb.the_array[n];}
}

namespace {
} // namespace

namespace {
// problem/lc_numbers: the time term of the lines' walk (LcCrossTime, LcOldMix) for light
// and depths of every size, 0 and numbers below the floats' smallest full one too: how many
// combinations give no number, on the device (its approximate reciprocals are its own)
void LcNumbers() {
  const float x[16] = {0.0f, 6.0e-42f, 1.0e-39f, 1.17549435e-38f, 2.0e-38f, 1.0e-37f, 1.0e-36f,
                       1.0e-34f, 1.0e-28f, 1.0e-19f, 1.0e-9f, 1.0e-3f, 1.0f, 30.0f, 1.0e6f,
                       1.0e13f};
  Kokkos::Array<float, 16> v;
  for (int i = 0; i < 16; ++i) {v[i] = x[i];}
  int64_t bt = 0, bm = 0;
  Kokkos::parallel_reduce("lc_numbers", Kokkos::RangePolicy<DevExeSpace>(0, 1 << 20),
  KOKKOS_LAMBDA(const int t, int64_t &nt, int64_t &nm) {
    const float M0 = v[t & 15], o0 = v[(t >> 4) & 15], io = v[(t >> 8) & 15];
    const int id = (t >> 12) & 15, iq = (t >> 16) & 15;
    // (depths of 1e-12 to 1e3)
    const float d = Kokkos::exp(2.3f*(id - 12)), ql = Kokkos::exp(2.3f*(iq - 12));
    const float p = (d < 0.01f) ? 1.0f - 0.5f*d : -Kokkos::expm1(-d)/d;
    const float h = (d < 0.01f) ? 0.5f - d/6 : (1.0f - p)/d;
    float dm, dx;
    radvet::LcCrossTime(d, ql, p, h, M0, o0, ql*(M0 - io), dm, dx);
    nt += !(Kokkos::isfinite(dm) && Kokkos::isfinite(dx));
    float y, q = ql;
    radvet::LcOldMix(M0, o0, -0.5f, 1.5f, 2.0f/3, d, y, q);
    nm += !(Kokkos::isfinite(y) && Kokkos::isfinite(q) && y >= 0);
  }, bt, bm);
  std::cout << "LCNUMBERS LcCrossTime " << bt << " LcOldMix " << bm << std::endl;
}

// problem/local_numbers: closure = m1 | fld on 2^18 lights f, face normals n and gas
// velocities b < .9 c in all directions, |f| from 1e-12 to 1 - 1e-12.  The largest misses
// of: m1's h+ + h- = f.n; k+ + k- = D.n; its D seen from the gas = m1's D of the f_0 seen
// there (one frame's relation is every frame's); fld's H+(R) - H+(-R) = L(R)
void LocalNumbers() {
  Real eh = 0.0, ek = 0.0, eb = 0.0, el = 0.0;
  Kokkos::parallel_reduce("local_numbers", Kokkos::RangePolicy<DevExeSpace>(0, 1 << 18),
  KOKKOS_LAMBDA(const int t, Real &xh, Real &xk, Real &xb, Real &xl) {
    // (evenly spread numbers: multiples of the roots of the primes)
    auto un = [&](const Real r) {return r*(t + 1) - floor(r*(t + 1));};
    auto dir = [&](const Real r, const Real q, Real v[3]) {
      const Real mu = 2.0*un(r) - 1.0, ph = 2.0*M_PI*un(q), sn = sqrt(1.0 - mu*mu);
      v[0] = sn*cos(ph);
      v[1] = sn*sin(ph);
      v[2] = mu;
    };
    auto at = [](const int i, const int j) {return (i == j) ? i : 2 + i + j;};
    auto chi = [](const Real a) {
      return (3.0 + 4.0*a*a)/(5.0 + 2.0*sqrt(4.0 - 3.0*a*a));
    };
    Real n[3], y[3], b[3], f[3], d[6], u[3], bb, hp, hm, kp[3], km[3], fo[3], dt[6], dm[6];
    dir(1.4142135623730951, 1.7320508075688772, n);
    dir(2.23606797749979, 2.6457513110645907, y);
    dir(3.3166247903554, 3.605551275463989, b);
    const Real v = un(4.123105625617661), fa = (t % 3 == 0) ? v :
                   ((t % 3 == 1) ? pow(10.0, -12.0*v) : 1.0 - pow(10.0, -12.0*v));
    const Real be = pow(10.0, -4.0 + 3.95*un(4.358898943540674));
    Real fn = 0.0;
    for (int c = 0; c < 3; ++c) {
      f[c] = fa*n[c];
      b[c] *= be;
      fn += f[c]*y[c];
    }
    radvet::PressureTensor(chi(fa), n, d);
    radvet::M1Frame(f, u, bb);
    const Real r[3] = {-y[0], -y[1], -y[2]};
    radvet::M1Half(u, y, hp, kp);
    radvet::M1Half(u, r, hm, km);
    xh = fmax(xh, fabs(hp - hm - fn));
    for (int c = 0; c < 3; ++c) {
      const Real dn = d[at(c,0)]*y[0] + d[at(c,1)]*y[1] + d[at(c,2)]*y[2];
      xk = fmax(xk, fabs(kp[c] - km[c] - dn));
    }
    radvet::BoostMoments(b, f, d, fo, dt);
    const Real f0 = sqrt(fo[0]*fo[0] + fo[1]*fo[1] + fo[2]*fo[2]);
    if (f0 > 1.0e-9 && f0 < 1.0) {
      for (int c = 0; c < 3; ++c) fo[c] /= f0;
      radvet::PressureTensor(chi(f0), fo, dm);
      for (int c = 0; c < 6; ++c) xb = fmax(xb, fabs(dt[c] - dm[c]));
    }
    const Real q = pow(10.0, -6.0 + 12.0*v);
    xl = fmax(xl, fabs(radvet::LimiterH(q) - radvet::LimiterH(-q) - radvet::LimiterL(q)));
  }, Kokkos::Max<Real>(eh), Kokkos::Max<Real>(ek), Kokkos::Max<Real>(eb),
     Kokkos::Max<Real>(el));
  std::cout << "LOCALNUMBERS h " << eh << " k " << ek << " boost " << eb << " limiter "
            << el << std::endl;
}
}  // namespace

namespace {
//----------------------------------------------------------------------------------------
//! \fn VetSetUniformGas
//! \brief fill hydro's conserved u0 with a gas at rest of density d and internal energy
//! density e.  The VET tests never evolve a velocity, so the conserved state is just
//! (d, 0, 0, 0, e); it is written directly rather than through PrimToCons so that the
//! ghost zones are filled too (the opacity kernel reads them).

void VetSetUniformGas(MeshBlockPack *pmbp, Real d, Real e) {
  // <hydro> or <mhd>; under <mhd> IEN also carries the uniform |B|^2/2
  radvet::FluidRef flr = radvet::FluidRef::Get(pmbp);
  if (!flr.on) return;
  const Real eb = flr.mhd ? vet_emag : 0.0;
  auto &indcs = pmbp->pmesh->mb_indcs;
  int &ng = indcs.ng;
  int n1 = indcs.nx1 + 2*ng;
  int n2 = (indcs.nx2 > 1) ? (indcs.nx2 + 2*ng) : 1;
  int n3 = (indcs.nx3 > 1) ? (indcs.nx3 + 2*ng) : 1;
  int nmb1 = (pmbp->nmb_thispack - 1);
  auto uh = flr.u0;
  const bool mhdg = flr.mhd;
  par_for("vet_gas_ic", DevExeSpace(), 0,nmb1,0,(n3-1),0,(n2-1),0,(n1-1),
  KOKKOS_LAMBDA(int m, int k, int j, int i) {
    uh(m,IDN,k,j,i) = d;
    uh(m,IM1,k,j,i) = 0.0;
    uh(m,IM2,k,j,i) = 0.0;
    uh(m,IM3,k,j,i) = 0.0;
    uh(m,IEN,k,j,i) = mhdg ? (e + eb) : e;
  });
}
} // namespace

//----------------------------------------------------------------------------------------
//! \fn void ProblemGenerator::RadiationVetTests()

void ProblemGenerator::RadiationVetTests(ParameterInput *pin, const bool restart) {
  // NOTE on RESTARTS (milestone 1c-B).  The evolved fields come back from the restart
  // file, but the function POINTERS do not: a test with user boundary conditions or a
  // user source term has to re-enrol them, and the namespace constants those hooks read
  // have to be recomputed, or the run dies in pgen.cpp's "not enrolled during restart"
  // check.  So this function is NOT skipped on a restart; each branch runs its
  // parameter reads and its enrolment and then returns just before writing the arrays.
  MeshBlockPack *pmbp = pmy_mesh_->pmb_pack;
  if (pmbp->pradvet == nullptr) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
      << std::endl << "pgen_name = rad_vet_beam requires a <rad_vet> block" << std::endl;
    std::exit(EXIT_FAILURE);
  }

  std::string test = pin->GetString("problem","vet_test");
  if (pin->DoesParameterExist("problem", "lc_numbers")) {LcNumbers();}
  if (pin->DoesParameterExist("problem", "local_numbers")) {LocalNumbers();}
  // removed test modes and options stop the run when named
  for (const char *k : {"gas_hold", "gas_hold_v", "gas_hold_rho", "core_r", "clump_a",
                        "screen_r0", "clump_tmod_period", "flux_mod_period",
                        "shell_report", "cell_dump", "rw_hist", "beam_angle", "beam_e",
                        "beam_f", "beam_packet", "packet_x0", "packet_y0", "packet_w",
                        "packet_l", "blob_rho", "blob_temp", "bg_rho", "bg_temp",
                        "blob_edge", "blob_x1", "blob_x2", "blob_x3", "blob_a1",
                        "blob_a2", "blob_a3", "atm_rho0", "atm_rho_n", "atm_aref",
                        "atm_init", "atm_seed", "atm_seed_k", "e_in", "rho_lat_sp",
                        "rho_rad_h", "am_hist_ebnd", "gas_rho_alt", "radwave_v0",
                        "radwave_cs_l", "radwave_cs_axis"}) {
    if (pin->DoesParameterExist("problem", k)) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
        << std::endl << "<problem>/" << k << " was removed" << std::endl;
      std::exit(EXIT_FAILURE);
    }
  }
  x1_stretch_ok = test == "rhse" || test == "thick_pulse" || test == "tophat" ||
                  test == "radwave" || test == "shadow" || test == "marshak";
  // the uniform-gas tests below and radwave have an <mhd> mode (FluidRef,
  // optional uniform field problem/vet_b0_1..3).  The others (advect_pulse and the rest
  // of rad_vet_tests2.cpp) read phydro directly.
  const bool mhd_ok = (test.compare("pulse1d") == 0 ||
                       test.compare("equil") == 0 ||
                       test.compare("marshak") == 0 || test.compare("thick_pulse") == 0 ||
                       test.compare("tophat") == 0 || test.compare("radwave") == 0 ||
                       test.compare("advect_uniform") == 0 ||
                       test.compare("sph_shell") == 0 || test.compare("rhse") == 0);
  if (pmbp->pmhd != nullptr && !mhd_ok) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
      << std::endl << "<problem>/vet_test = '" << test << "' is hydro only; with <mhd> "
      << "only pulse1d, equil, marshak, thick_pulse, tophat, "
      << "radwave, advect_uniform, sph_shell and rhse (and the box_convection pgen) are "
      << "supported"
      << std::endl;
    std::exit(EXIT_FAILURE);
  }
  // the uniform field, read only under <mhd> (a hydro run's parameter dump is
  // unchanged); set on every face incl. the ghosts, so it is exactly force free
  if (pmbp->pmhd == nullptr && (pin->DoesParameterExist("problem", "vet_b0_1") ||
                                pin->DoesParameterExist("problem", "vet_b0_2") ||
                                pin->DoesParameterExist("problem", "vet_b0_3"))) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
      << std::endl << "problem/vet_b0_* needs an <mhd> block" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  if (pmbp->pmhd != nullptr) {
    const Real bx = pin->GetOrAddReal("problem", "vet_b0_1", 0.0);
    const Real by = pin->GetOrAddReal("problem", "vet_b0_2", 0.0);
    const Real bz = pin->GetOrAddReal("problem", "vet_b0_3", 0.0);
    vet_emag = 0.5*(bx*bx + by*by + bz*bz);
    if (!restart) {
      auto b = pmbp->pmhd->b0;
      Kokkos::deep_copy(b.x1f, bx);
      Kokkos::deep_copy(b.x2f, by);
      Kokkos::deep_copy(b.x3f, bz);
    }
  }
  if (test.compare("pulse1d") != 0 &&
      pmbp->phydro == nullptr && pmbp->pmhd == nullptr) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
      << std::endl << "<problem>/vet_test = '" << test << "' needs a <hydro> block"
      << std::endl;
    std::exit(EXIT_FAILURE);
  }
  Real cl = pmbp->pradvet->c_light;
  Real efl = pmbp->pradvet->e_floor;

  auto &indcs = pmy_mesh_->mb_indcs;
  int &ng = indcs.ng;
  int n1 = indcs.nx1 + 2*ng;
  int n2 = (indcs.nx2 > 1) ? (indcs.nx2 + 2*ng) : 1;
  int n3 = (indcs.nx3 > 1) ? (indcs.nx3 + 2*ng) : 1;
  int &is = indcs.is;
  int js = indcs.js, ks = indcs.ks;
  int nx1 = indcs.nx1;
  int nmb1 = (pmbp->nmb_thispack - 1);
  auto &size = pmbp->pmb->mb_size;
  auto u0 = pmbp->pradvet->u0;

  if (test.compare("pulse1d") == 0) {
    Real amp = pin->GetOrAddReal("problem","pulse_amp",1.0);
    Real wid = pin->GetOrAddReal("problem","pulse_width",0.1);
    Real x0 = pin->GetOrAddReal("problem","pulse_x0",0.5);
    Real bg = pin->GetOrAddReal("problem","pulse_bg",1.0e-4);

    if (restart) return;
    par_for("vet_pulse_ic", DevExeSpace(), 0,nmb1,0,(n3-1),0,(n2-1),0,(n1-1),
    KOKKOS_LAMBDA(int m, int k, int j, int i) {
      Real &x1min = size.d_view(m).x1min;
      Real &x1max = size.d_view(m).x1max;
      Real x1v = CellCenterX(i-is, nx1, x1min, x1max);
      Real e = bg + amp*exp(-SQR((x1v - x0)/wid));
      u0(m,radvet::VET_E,k,j,i) = e;
      u0(m,radvet::VET_F1,k,j,i) = cl*e;   // f = 1 exactly: rigid translation at +c
      u0(m,radvet::VET_F2,k,j,i) = 0.0;
      u0(m,radvet::VET_F3,k,j,i) = 0.0;
    });
  } else if (test.compare("thick_pulse") == 0 || test.compare("tophat") == 0) {
    // T3 / T3c.  Static uniform gas; the opacity is whatever <rad_vet> says, and with
    // kappa_s only the gas neither emits nor absorbs.
    bool tophat = (test.compare("tophat") == 0);
    Real amp = pin->GetOrAddReal("problem","pulse_amp",1.0);
    Real wid = pin->GetOrAddReal("problem","pulse_width",0.05);
    Real x0 = pin->GetOrAddReal("problem","pulse_x0",0.5);
    Real bg = pin->GetOrAddReal("problem","pulse_bg",1.0e-3);
    Real nyq = pin->GetOrAddReal("problem","nyquist_amp",0.0);
    Real dgas = pin->GetOrAddReal("problem","gas_rho",1.0);
    Real egas = pin->GetOrAddReal("problem","gas_eint",1.0);
    // the same pulse in 2-D / 3-D.  The Gaussian becomes
    // ISOTROPIC in whichever directions the mesh has, exp(-r^2/wid^2) with r the
    // distance from (pulse_x0, pulse_y0, pulse_z0), so that the variance of E must grow
    // at 2 D in EVERY direction (gate G1).  A 1-D mesh is bitwise what it was.
    Real y0 = pin->GetOrAddReal("problem","pulse_y0",0.0);
    Real z0 = pin->GetOrAddReal("problem","pulse_z0",0.0);
    // problem/pulse_1d keeps the Gaussian a function of x1 ALONE on a multi-D mesh:
    // gate G3 of 3b phase B, where transport = implicit must reproduce implicit_x1.
    bool p1d = pin->GetOrAddBoolean("problem","pulse_1d",false);
    bool md = pmy_mesh_->multi_d && !p1d;
    bool td = pmy_mesh_->three_d && !p1d;
    int nx2 = indcs.nx2, nx3 = indcs.nx3;
    // gas_vx: a uniform x1 velocity of the (evolved, still uniform) gas, for
    // the dynamic-diffusion test (Jiang 2021 Sect. 4.4 / Ma et al. 2025 Sect. 4.2.1)
    Real gvx = pin->GetOrAddReal("problem","gas_vx",0.0);
    if (restart) return;
    VetSetUniformGas(pmbp, dgas, egas);
    if (gvx != 0.0) {
      auto uhv = pmbp->phydro->u0;
      par_for("vet_thickpulse_v", DevExeSpace(), 0,nmb1,0,(n3-1),0,(n2-1),0,(n1-1),
      KOKKOS_LAMBDA(int m, int k, int j, int i) {
        uhv(m,IM1,k,j,i) = uhv(m,IDN,k,j,i)*gvx;
        uhv(m,IEN,k,j,i) += 0.5*uhv(m,IDN,k,j,i)*gvx*gvx;
      });
    }
    // gas_vy (read only when named): a uniform x2 velocity too (test moving_drag)
    if (pin->DoesParameterExist("problem","gas_vy")) {
      const Real gvy = pin->GetReal("problem","gas_vy");
      auto uhv = pmbp->phydro->u0;
      par_for("vet_thickpulse_vy", DevExeSpace(), 0,nmb1,0,(n3-1),0,(n2-1),0,(n1-1),
      KOKKOS_LAMBDA(int m, int k, int j, int i) {
        uhv(m,IM2,k,j,i) = uhv(m,IDN,k,j,i)*gvy;
        uhv(m,IEN,k,j,i) += 0.5*uhv(m,IDN,k,j,i)*gvy*gvy;
      });
    }
    // gas_lat = a (read only when named): rho and v_1 times 1 + a sin(2 pi (x2 - x2min)
    // /L2) at the same pressure, uniform along x1 (test layer_face)
    if (pin->DoesParameterExist("problem","gas_lat")) {
      const Real al = pin->GetReal("problem","gas_lat"), ya = pmy_mesh_->mesh_size.x2min;
      const Real ly = pmy_mesh_->mesh_size.x2max - ya;
      auto uhv = pmbp->phydro->u0;
      par_for("vet_thickpulse_l", DevExeSpace(), 0,nmb1,0,(n3-1),0,(n2-1),0,(n1-1),
      KOKKOS_LAMBDA(int m, int k, int j, int i) {
        const Real y = CellCenterX(j-js, nx2, size.d_view(m).x2min, size.d_view(m).x2max);
        const Real f = 1.0 + al*sin(2.0*M_PI*(y - ya)/ly);
        uhv(m,IDN,k,j,i) = dgas*f;
        uhv(m,IM1,k,j,i) = dgas*f*gvx*f;
        uhv(m,IEN,k,j,i) = egas + 0.5*dgas*f*SQR(gvx*f);
      });
    }

    // the Nyquist seed is (-1)^(global cell index), so it must not restart at each
    // MeshBlock: the index is rebuilt from the block's own x1min
    Real mx1min = pmy_mesh_->mesh_size.x1min;
    Real dxm = (pmy_mesh_->mesh_size.x1max - mx1min)/
               static_cast<Real>(pmy_mesh_->mesh_indcs.nx1);
    auto cx1v = pmbp->pcoord->x1v;   // (a stretched Cartesian x1: its centres)
    const bool str1 = pmy_mesh_->cart_str1;
    par_for("vet_thickpulse_ic", DevExeSpace(), 0,nmb1,0,(n3-1),0,(n2-1),0,(n1-1),
    KOKKOS_LAMBDA(int m, int k, int j, int i) {
      Real &x1min = size.d_view(m).x1min;
      Real &x1max = size.d_view(m).x1max;
      Real x1v = str1 ? cx1v(m,i) : CellCenterX(i-is, nx1, x1min, x1max);
      Real r2 = SQR(x1v - x0);
      Real rmx = fabs(x1v - x0);
      if (md) {
        Real &x2min = size.d_view(m).x2min;
        Real &x2max = size.d_view(m).x2max;
        Real x2v = CellCenterX(j-js, nx2, x2min, x2max);
        r2 += SQR(x2v - y0);
        rmx = fmax(rmx, fabs(x2v - y0));
      }
      if (td) {
        Real &x3min = size.d_view(m).x3min;
        Real &x3max = size.d_view(m).x3max;
        Real x3v = CellCenterX(k-ks, nx3, x3min, x3max);
        r2 += SQR(x3v - z0);
        rmx = fmax(rmx, fabs(x3v - z0));
      }
      Real e = bg;
      if (tophat) {
        e += (rmx < wid) ? amp : 0.0;
      } else {
        e += amp*exp(-r2/SQR(wid));
      }
      if (nyq != 0.0) {
        int ig = static_cast<int>(floor((x1v - mx1min)/dxm));
        e += ((ig % 2) == 0) ? nyq : -nyq;
      }
      u0(m,radvet::VET_E,k,j,i) = fmax(e, efl);
      u0(m,radvet::VET_F1,k,j,i) = 0.0;
      u0(m,radvet::VET_F2,k,j,i) = 0.0;
      u0(m,radvet::VET_F3,k,j,i) = 0.0;
    });
  } else if (test.compare("advect_pulse") == 0) {
    // T4.  Krumholz, Klein & McKee (2007) Sect. 4.3 / QUOKKA AP paper (2404.08247)
    // Sect. 5 advecting radiation pulse, in code units with T = P/rho (so the cgs
    // temperature is T_K = T_code mu m_H/k and arad must be given in the same units).
    //
    //   T(x)   = T0 + (T1 - T0) exp(-(x - x0)^2/(2 w^2))
    //   rho(x) = [P_tot - arad T^4/3]/T,   P_tot = rho0 T0 + arad T0^4/3
    //
    // i.e. the density is adjusted so that the TOTAL (gas + radiation) pressure is
    // uniform, which is what Krumholz et al. prescribe; a temperature pulse at uniform
    // GAS pressure alone would be pushed apart by the radiation pressure gradient.
    // The gas is in radiative equilibrium with the pulse, E = arad T^4, and the flux is
    // the dynamic-diffusion one, F = (4/3) v E - (c/(3 rho kappa)) dE/dx, evaluated
    // analytically.  v is UNIFORM and the gas really is advected by hydro.
    Real t0 = pin->GetReal("problem","pulse_t0");
    Real t1 = pin->GetReal("problem","pulse_t1");
    Real d0 = pin->GetReal("problem","gas_rho");
    Real wid = pin->GetReal("problem","pulse_width");
    Real x0 = pin->GetOrAddReal("problem","pulse_x0",0.0);
    Real vx = pin->GetOrAddReal("problem","pulse_v",0.0);
    Real ar = pmbp->pradvet->arad;
    Real kap = pmbp->pradvet->kappa_f + pmbp->pradvet->kappa_s;
    Real gm1 = pmbp->phydro->peos->eos_data.gamma - 1.0;
    Real ptot = d0*t0 + ar*t0*t0*t0*t0/3.0;
    // (read only when named) pulse_hat = true: T1 for |x - x0| < w, T0 outside: two contacts
    const bool hat = pin->DoesParameterExist("problem","pulse_hat") &&
                     pin->GetBoolean("problem","pulse_hat");
    if (restart) return;
    auto uh = pmbp->phydro->u0;
    par_for("vet_advpulse_ic", DevExeSpace(), 0,nmb1,0,(n3-1),0,(n2-1),0,(n1-1),
    KOKKOS_LAMBDA(int m, int k, int j, int i) {
      Real &x1min = size.d_view(m).x1min;
      Real &x1max = size.d_view(m).x1max;
      Real x1v = CellCenterX(i-is, nx1, x1min, x1max);
      Real s = (x1v - x0)/wid;
      Real g = hat ? ((fabs(s) < 1.0) ? 1.0 : 0.0) : exp(-0.5*s*s);
      Real tt = t0 + (t1 - t0)*g;
      Real t4 = tt*tt*tt*tt;
      Real d = (ptot - ar*t4/3.0)/tt;
      Real e = ar*t4;
      // dE/dx = 4 arad T^3 dT/dx, dT/dx = (T1 - T0) g (-(x-x0)/w^2)
      Real dtdx = hat ? 0.0 : -(t1 - t0)*g*(x1v - x0)/(wid*wid);
      Real dedx = 4.0*ar*tt*tt*tt*dtdx;
      Real ff = (4.0/3.0)*vx*e - cl*dedx/(3.0*d*kap);
      uh(m,IDN,k,j,i) = d;
      uh(m,IM1,k,j,i) = d*vx;
      uh(m,IM2,k,j,i) = 0.0;
      uh(m,IM3,k,j,i) = 0.0;
      uh(m,IEN,k,j,i) = d*tt/gm1 + 0.5*d*vx*vx;
      u0(m,radvet::VET_E,k,j,i) = fmax(e, efl);
      u0(m,radvet::VET_F1,k,j,i) = ff;
      u0(m,radvet::VET_F2,k,j,i) = 0.0;
      u0(m,radvet::VET_F3,k,j,i) = 0.0;
    });
  } else if (test.compare("advect_uniform") == 0) {
    // T4b (QUOKKA AP paper Sect. 5.5).  Uniform medium moving at v, initialised at the
    // EXACT fixed point of the design sect. 1 source terms, so that a correct scheme
    // moves nothing at all: F0_i = 0 and E0 = arad T^4.  In 1-D, with f = F/(cE),
    //   F0/c = 0  <=>  f (1 + beta^2) = beta (1 + chi(f))   (f -> (4/3) beta as chi -> 1/3)
    //   E0     = gamma^2 E [1 - 2 beta f + beta^2 chi] = arad T^4
    // so E = arad T^4/[...] = arad T^4 (1 + (4/3) beta^2 + ...) and F = c E f.  Setting
    // E = arad T^4 instead (the naive reading of "F = (4/3) v E") leaves a REAL O(beta^2)
    // relaxation that has nothing to do with the scheme, which is why the fixed point is
    // solved for here.  The gas temperature must then not move at all.
    Real tg = pin->GetReal("problem","gas_temp");
    Real d0 = pin->GetReal("problem","gas_rho");
    Real vx = pin->GetOrAddReal("problem","pulse_v",0.0);
    // (read only when named) pulse_n1, n2, n3: the direction of v, else x1
    Real n1v = 1.0, n2v = 0.0, n3v = 0.0;
    if (pin->DoesParameterExist("problem","pulse_n1")) {
      n1v = pin->GetReal("problem","pulse_n1");
      n2v = pin->GetReal("problem","pulse_n2");
      n3v = pin->GetReal("problem","pulse_n3");
      const Real nn = sqrt(n1v*n1v + n2v*n2v + n3v*n3v);
      n1v /= nn;
      n2v /= nn;
      n3v /= nn;
    }
    Real ar = pmbp->pradvet->arad;
    radvet::FluidRef flr = radvet::FluidRef::Get(pmbp);
    Real gm1 = flr.eos.gamma - 1.0;
    const Real eb = flr.mhd ? vet_emag : 0.0;
    Real bb = vx/cl;
    // fixed point of f = beta (1 + chi(f)), a handful of Picard steps (contraction
    // factor ~ beta)
    Real ff = (4.0/3.0)*bb;
    Real chi = 1.0/3.0;
    for (int it=0; it<50; ++it) {
      chi = radvet::VetChi(fabs(ff));
      ff = bb*(1.0 + chi)/(1.0 + bb*bb);
    }
    Real erad = ar*tg*tg*tg*tg*(1.0 - bb*bb)/(1.0 - 2.0*bb*ff + bb*bb*chi);
    Real frad = cl*erad*ff;
    if (global_variable::my_rank == 0) {
      std::cout << "  vet_test = advect_uniform: beta=" << bb << " f=" << ff
                << " E=" << erad << " F=" << frad << " F/((4/3)vE)="
                << frad/((4.0/3.0)*vx*erad) << std::endl;
    }
    if (restart) return;
    auto uh = flr.u0;
    const bool mhdu = flr.mhd;
    par_for("vet_advunif_ic", DevExeSpace(), 0,nmb1,0,(n3-1),0,(n2-1),0,(n1-1),
    KOKKOS_LAMBDA(int m, int k, int j, int i) {
      const Real d1 = d0;
      uh(m,IDN,k,j,i) = d1;
      uh(m,IM1,k,j,i) = d1*vx*n1v;
      uh(m,IM2,k,j,i) = d1*vx*n2v;
      uh(m,IM3,k,j,i) = d1*vx*n3v;
      uh(m,IEN,k,j,i) = d1*tg/gm1 + 0.5*d1*vx*vx;
      if (mhdu) uh(m,IEN,k,j,i) += eb;
      u0(m,radvet::VET_E,k,j,i) = erad;
      u0(m,radvet::VET_F1,k,j,i) = frad*n1v;
      u0(m,radvet::VET_F2,k,j,i) = frad*n2v;
      u0(m,radvet::VET_F3,k,j,i) = frad*n3v;
    });
  } else if (test.compare("marshak") == 0) {
    // T6.  Non-equilibrium Marshak wave: a cold, static, uniform slab of constant
    // opacity heated from x1min by an incident radiation bath.  The material heat
    // capacity is the code's CONSTANT c_v, not the Su-Olson alpha T^3 (which the EOS
    // cannot represent); tests_m1/t6_marshak.py's own S_N reference is run with the same
    // constant c_v (--cv), so the comparison is like for like.  The gas does not move
    // (gas_feedback still writes the energy exchange; the momentum exchange is left in,
    // and stays ~1e-10 of the pressure over the run).
    Real dgas = pin->GetOrAddReal("problem","gas_rho",1.0);
    Real tini = pin->GetReal("problem","gas_temp");
    Real ar = pmbp->pradvet->arad;
    Real gm1 = radvet::FluidRef::Get(pmbp).eos.gamma - 1.0;
    Real e_ini = fmax(ar*tini*tini*tini*tini, efl);
    // (read only when named) b_x1max: the diffusion slab, arad T^4 linear in x1 from
    // arad gas_temp^4 at x1min to b_x1max at x1max, rho uniform (the gas held by
    // time/evolution = kinematic); its history DiffSlabHist (problem/user_hist)
    const bool dsl = pin->DoesParameterExist("problem","b_x1max");
    if (dsl) {
      vet_ds_x0 = pmy_mesh_->mesh_size.x1min;
      vet_ds_x1 = pmy_mesh_->mesh_size.x1max;
      vet_ds_b0 = ar*SQR(SQR(tini));
      vet_ds_b1 = pin->GetReal("problem","b_x1max");
      vet_ds_h = pin->GetOrAddReal("problem","b_hrho",0.0);
      vet_ds_dx = (vet_ds_x1 - vet_ds_x0)/pmy_mesh_->mesh_indcs.nx1;
      vet_ds_c0 = dgas*(pmbp->pradvet->kappa_f + pmbp->pradvet->kappa_s);
      if (vet_ds_h > 0.0) {
        const Real r = exp(-vet_ds_dx/vet_ds_h);
        vet_ds_tt = DiffSlabTau(pmy_mesh_->mesh_indcs.nx1, 0, r, vet_ds_c0*vet_ds_dx);
        vet_ds_bs = (vet_ds_b1 - vet_ds_b0)/vet_ds_tt;
      }
      if (!(vet_ds_b1 > 0.0) || !(ar > 0.0)) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
          << std::endl << "problem/b_x1max and arad must be positive" << std::endl;
        std::exit(EXIT_FAILURE);
      }
      user_hist_func = DiffSlabHist;
    }
    if (restart) return;
    VetSetUniformGas(pmbp, dgas, dgas*tini/gm1);
    if (dsl) {
      auto uh = radvet::FluidRef::Get(pmbp).u0;
      const Real x0 = vet_ds_x0, x1 = vet_ds_x1, b0 = vet_ds_b0, b1 = vet_ds_b1;
      const bool ex = vet_ds_h > 0.0;
      const Real er = ex ? exp(-vet_ds_dx/vet_ds_h) : 1.0, c0dx = vet_ds_c0*vet_ds_dx;
      const Real bs = vet_ds_bs, dxc = vet_ds_dx;
      par_for("vet_dslab_ic", DevExeSpace(), 0,nmb1,0,(n3-1),0,(n2-1),0,(n1-1),
      KOKKOS_LAMBDA(int m, int k, int j, int i) {
        const Real x = CellCenterX(i-is, nx1, size.d_view(m).x1min, size.d_view(m).x1max);
        const int ig = static_cast<int>(floor((x - x0)/dxc));
        const Real b = ex ? b0 + bs*DiffSlabTau(ig, 1, er, c0dx)
                          : fmax(b0 + (b1 - b0)*(x - x0)/(x1 - x0), 0.0);
        const Real rh = ex ? dgas*pow(er, static_cast<Real>(ig)) : dgas;
        uh(m,IDN,k,j,i) = rh;
        uh(m,IEN,k,j,i) = rh*sqrt(sqrt(b/ar))/gm1;
      });
    }
    // problem/gas_file (TEST): rho and T of every cell of the mesh, 3 int64 (nx1, nx2, nx3), then
    // doubles rho(k,j,i), T(k,j,i) (nx2 = nx3 = 1: along x1 alone); radiation starts at a T^4
    HostArray4D<Real> gfl("gas_file", 1, 1, 1, 1);
    const bool gff = pin->DoesParameterExist("problem","gas_file");
    if (gff) {
      const auto &gi = pmy_mesh_->mesh_indcs;
      const auto &gs = pmy_mesh_->mesh_size;
      const int g1 = gi.nx1, g2 = gi.nx2, g3 = gi.nx3;
      Kokkos::realloc(gfl, 2, g3, g2, g1);
      std::ifstream fi(pin->GetString("problem","gas_file"), std::ios::binary);
      int64_t hd[3] = {0, 0, 0};
      fi.read(reinterpret_cast<char *>(hd), sizeof(hd));
      const bool ray1 = (hd[1] == 1 && hd[2] == 1);
      const size_t nv = static_cast<size_t>(g1)*(ray1 ? 1 : static_cast<size_t>(g2)*g3);
      std::vector<double> bf(2*nv);
      fi.read(reinterpret_cast<char *>(bf.data()), bf.size()*sizeof(double));
      if (!fi || hd[0] != g1 || (!ray1 && (hd[1] != g2 || hd[2] != g3))) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
          << std::endl << "problem/gas_file is not this mesh's" << std::endl;
        std::exit(EXIT_FAILURE);
      }
      const Real gv = pin->GetOrAddReal("problem","gas_vx",0.0);   // (the whole column moves)
      auto uhg = radvet::FluidRef::Get(pmbp).u0;
      auto uhh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), uhg);
      auto urh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), u0);
      for (int m = 0; m <= nmb1; ++m) {
        const auto &z = size.h_view(m);
        const int o1 = static_cast<int>(std::lround((z.x1min - gs.x1min)/z.dx1));
        const int o2 = static_cast<int>(std::lround((z.x2min - gs.x2min)/z.dx2));
        const int o3 = static_cast<int>(std::lround((z.x3min - gs.x3min)/z.dx3));
        for (int k = 0; k < n3; ++k) {
          for (int j = 0; j < n2; ++j) {
            for (int i = 0; i < n1; ++i) {
              const int a = ((o1 + i - is) % g1 + g1) % g1, b = ((o2 + j - js) % g2 + g2) % g2;
              const int c = ((o3 + k - ks) % g3 + g3) % g3;
              const size_t q = ray1 ? a : (static_cast<size_t>(c)*g2 + b)*g1 + a;
              const Real r = bf[q], t = bf[nv + q];
              uhh(m,IDN,k,j,i) = r;
              uhh(m,IEN,k,j,i) = r*t/gm1 + 0.5*r*gv*gv;
              uhh(m,IM1,k,j,i) = r*gv;
              urh(m,radvet::VET_E,k,j,i) = ar*SQR(SQR(t));
              urh(m,radvet::VET_F1,k,j,i) = 0.0;
              urh(m,radvet::VET_F2,k,j,i) = 0.0;
              urh(m,radvet::VET_F3,k,j,i) = 0.0;
            }
          }
        }
      }
      Kokkos::deep_copy(uhg, uhh);
      Kokkos::deep_copy(u0, urh);
      return;
    }
    // (the diffusion slab starts at its exact state, E = B, F = -c dB/dx/(3 chi))
    const Real dx0 = vet_ds_x0, dx1 = vet_ds_x1, db0 = vet_ds_b0, db1 = vet_ds_b1;
    const Real chf = dgas*(pmbp->pradvet->kappa_f + pmbp->pradvet->kappa_s);
    const bool dex = dsl && vet_ds_h > 0.0;
    const Real fds = dex ? -cl*vet_ds_bs/3.0
                   : ((dsl && chf > 0.0) ? -cl*(db1 - db0)/((dx1 - dx0)*3.0*chf) : 0.0);
    const Real der = dex ? exp(-vet_ds_dx/vet_ds_h) : 1.0, dc0 = vet_ds_c0*vet_ds_dx;
    const Real dbs = vet_ds_bs, ddx = vet_ds_dx;
    par_for("vet_marshak_ic", DevExeSpace(), 0,nmb1,0,(n3-1),0,(n2-1),0,(n1-1),
    KOKKOS_LAMBDA(int m, int k, int j, int i) {
      const Real x = CellCenterX(i-is, nx1, size.d_view(m).x1min, size.d_view(m).x1max);
      const Real bl = dex ? db0 + dbs*DiffSlabTau(static_cast<int>(floor((x - dx0)/ddx)), 1,
                                                  der, dc0)
                          : db0 + (db1 - db0)*(x - dx0)/(dx1 - dx0);
      u0(m,radvet::VET_E,k,j,i) = dsl ? fmax(bl, efl) : e_ini;
      u0(m,radvet::VET_F1,k,j,i) = fds;
      u0(m,radvet::VET_F2,k,j,i) = 0.0;
      u0(m,radvet::VET_F3,k,j,i) = 0.0;
    });
  } else if (test.compare("equil") == 0) {
    // T5.  Uniform single zone: nothing has a gradient, so the transport is exactly
    // zero and what is exercised is the implicit solve alone.
    Real dgas = pin->GetOrAddReal("problem","gas_rho",1.0e-7);
    Real egas = pin->GetReal("problem","gas_eint");
    Real erad = pin->GetReal("problem","e_rad");
    Real gvx = pin->GetOrAddReal("problem","gas_vx",0.0);   // (J21 4.1)
    if (restart) return;
    VetSetUniformGas(pmbp, dgas, egas);
    if (gvx != 0.0) {
      auto uhv = pmbp->phydro->u0;
      par_for("vet_equil_v", DevExeSpace(), 0,nmb1,0,(n3-1),0,(n2-1),0,(n1-1),
      KOKKOS_LAMBDA(int m, int k, int j, int i) {
        uhv(m,IM1,k,j,i) = uhv(m,IDN,k,j,i)*gvx;
        uhv(m,IEN,k,j,i) += 0.5*uhv(m,IDN,k,j,i)*gvx*gvx;
      });
    }
    par_for("vet_equil_ic", DevExeSpace(), 0,nmb1,0,(n3-1),0,(n2-1),0,(n1-1),
    KOKKOS_LAMBDA(int m, int k, int j, int i) {
      u0(m,radvet::VET_E,k,j,i) = erad;
      u0(m,radvet::VET_F1,k,j,i) = 0.0;
      u0(m,radvet::VET_F2,k,j,i) = 0.0;
      u0(m,radvet::VET_F3,k,j,i) = 0.0;
    });
  } else {
    // milestone 1d (shadow, radshock): src/pgen/tests/rad_vet_tests2.cpp, which also
    // owns the "not implemented" fatal
    RadiationVetTests2(pin, restart);
  }
  return;
}
