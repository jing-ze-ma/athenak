//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file lc_lag.cpp
//! \brief the light in flight: what a line's light lags behind the steady light, one
//! array with each past state of the cells, and those states themselves
//!
//!  called from: rays/lc_pass.cpp, rad_vet_closure_td.cpp, rays/lc_restart.cpp,
//!  rays/lc_stretch.cpp (LcLagMem) and others
//!  calls into: rays/lc_restart.cpp, rays/lc_ends.cpp (LcEnds), rays/lc_batches.cpp
//!  (LcCut), rays/lc_setup.cpp (LcSetup) and others

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "driver/dt_retry.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/closure/rays/lc_data.hpp"
#include "utils/deep_copy_across.hpp"
#include "utils/imex_sdirk2.hpp"

namespace radvet {

// the numbers held of the MeshBlocks' cells (LcNpast)
RayArr5D RadiationVet::LcMake(const char *n) const {
  auto &id = pmy_pack->pmesh->mb_indcs;
  return RayArr5D(Kokkos::view_alloc(std::string(n), Kokkos::WithoutInitializing),
                  pmy_pack->nmb_thispack, id.nx1, id.nx2, id.nx3, LcNpast());
}

// memory for n numbers of a lag; none left: the run ends and says what to do
DvceArray1D<float> RadiationVet::LcLagMem(const size_t n) const {
  try {
    return DvceArray1D<float>("lc_lag", n);
  } catch (const std::exception &) {
    char b[480];
    std::snprintf(
        b, sizeof(b),
        "no memory left on the GPU of rank %d for the light of a past "
        "state: %.2f GiB at the time step %.4g, held on stretches of the lines at most "
        "<rad_vet>/ray_lc_hold = %g c dt long (the shorter the step, the more).  "
        "Restart from the last file on more GPUs",
        lcs->me, n*sizeof(float)/1073741824.0, pmy_pack->pmesh->dt, lc_hold);
    LcFatal(b);
  }
}

// the lag held with the state x of the cells (none: a settled light); make: x's own, 0
DvceArray1D<float> RadiationVet::LcLag(const RayArr5D &x, const bool make) {
  const LcPts &P = lcs->pt;
  const size_t n = P.up.empty() ? 0 : P.Row()*static_cast<size_t>(P.Up(lcs->ic))*lcs->nh;
  std::vector<LcLagOf> k;
  DvceArray1D<float> o;
  if (!x.is_allocated()) {return o;}
  for (auto &p : lc_lags) {
    const bool own = SameLight(p.first, x);
    // (of a light no build reads any more: its memory, if it is the right size)
    // (D.one: that before I^n is held with I^n's)
    if (!own && (lcs->one || !SameLight(p.first, vgd_tds)) &&
        !SameLight(p.first, vgd_tdp) && (lcs->one || !SameLight(p.first, vgd_tdo))) {
      if (make && p.second.size() == n) {o = p.second;}
      continue;
    }
    if (own && (p.m != P.m || (make && p.second.size() != n))) {continue;}
    if (own) {o = p.second;}
    k.push_back(p);
    if (own && !make) {return o;}
  }
  if (!make) {return DvceArray1D<float>();}
  bool in = false;
  for (auto &p : k) {in = in || SameLight(p.first, x);}
  if (in) {
    for (auto &p : k) {if (SameLight(p.first, x)) {o = p.second;}}
    lc_lags = k;
    Kokkos::deep_copy(o, 0.0f);
    return o;
  }
  lc_lags = k;
  if (o.size() == n && n > 0) {
    Kokkos::deep_copy(o, 0.0f);
  } else {
    o = LcLagMem(n);
  }
  lc_lags.push_back({x, o, P.m});
  return o;
}

// the lag of the stage 1 light (vgd_tds in a step of two builds, the only one that reads
// it), as that of the light being made (lc_cur): written over it, a stretch once it is
// walked.  None if there is none of this size (a settled light; the ray cut has moved)
DvceArray1D<float> RadiationVet::LcLagOver() {
  const LcPts &P = lcs->pt;
  const size_t n = P.Row()*static_cast<size_t>(P.Up(lcs->ic))*lcs->nh;
  std::vector<LcLagOf> k;
  DvceArray1D<float> o;
  for (auto &p : lc_lags) {
    if (SameLight(p.first, vgd_tds) && p.m == P.m && p.second.size() == n) {o = p.second;}
  }
  if (o.size() == 0) {return o;}
  for (auto &p : lc_lags) {
    if (SameLight(p.first, lc_cur) || SameLight(p.first, vgd_tds)) {continue;}
    k.push_back(p);
  }
  k.push_back({lc_cur, o, P.m});
  lc_lags = k;
  return o;
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::LcLagNew
//! \brief the past states' lags on new lines, from the cells alone: the lag that rests,
//! de/ds = -chi e - R with the rates between the two states.  What it leaves out is the
//! lag's own change while light crosses its path; the old lines' is not carried over

bool RadiationVet::LcLagNew() {
  LcData &D = *lcs;
  const Real t0 = pmy_pack->pmesh->time;
  // (I^n; I^{n-1}, or else the step's stage 1 light; a stage's vector has its own time)
  const RayArr5D a = lc_s2 ? vgd_tdp : vgd_tds;
  std::vector<std::pair<RayArr5D, Real>> b;
  if (vgd_tdook && vgd_tdo.is_allocated() && vgd_tdot < t0) {
    b.push_back({vgd_tdo, vgd_tdot});
  }
  if (lc_s2 && (b.empty() || !SameLight(vgd_tds, vgd_tdo))) {
    b.push_back({vgd_tds, t0 + imex_sdirk2::Gamma()*pmy_pack->pmesh->dt});
  }
  if (b.empty() || !a.is_allocated()) {return false;}
  auto make = [&](const RayArr5D &x, const RayArr5D &y, const Real dt, const bool was) {
    const LcPast p = {x, y, 1.0/(c_light*dt)};
    LcLoad(&p);
    // (y's own, for LcPts::k)
    const auto z = was ? LcLag(y, false) : DvceArray1D<float>();
    D.xa = D.xb = LcEnds(y, false);
    D.xc = LcEnds(x, true);
    LcWalkRest(z, LcLag(x, true), false);
  };
  const bool was = (D.pt.k > 0);
  if (!was) {make(a, b[0].first, t0 - b[0].second, false);}
  for (auto &x : b) {make(x.first, a, x.second - t0, false);}
  if (was) {make(a, b[0].first, t0 - b[0].second, true);}
  return true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcTdInit
//! \brief the old light (one value per held crossing, way and lane) made at the
//! first build: the cells' E (rays_td_init = local), else the first build's static light

void RadiationVet::LcTdInit() {
  if (t2_beonly) {vgd_tds2 = false;}
  if (lcs == nullptr) {   // (a redo of the start makes I^0 again)
    // (in a build: the uniform light is walked in the shared scratch, not in another one)
    const bool in = lc_inb;
    lc_inb = true;
    LcSetup();
    lc_inb = in;
  }
  LcData &D = *lcs;
  const LcCells ce = D.ce;
  const bool rf = HrTdFileFits();
  // (in a step RayCompute makes and names the steady light it starts from)
  if (pmy_pack->pmesh->ncycle > 0 && !rf && lc_old != 0 && !(vgd_tdq > 0.0) &&
      D.me == 0) {
    std::printf(
        "<rad_vet> NOTE ray_lc: no stored light at this step's start: the restart file "
        "has no I^n of these lines, they start from the restart state\n");
  }
  if (lc_old == 0) {   // (static lines: none held)
    vgd_tds = RayArr5D("lc_old", 1, 1, 1, 1, 1);
    lc_cur = RayArr5D("lc_cur", 1, 1, 1, 1, 1);
  } else {
    vgd_tds = LcMake("lc_old");
  }
  if (cln_poisonon && lc_old != 0) {Kokkos::deep_copy(vgd_tds, RayReal(cln_poison));}
  // (static lines need no first light: every build is made from its state alone)
  vgd_tdf = !rf && lc_old != 0;   // (I^0: the first build, static or local, LcPass)
  vgd_tdook = false;
  if (rf) {   // the file's light and its cut, as after the build that made them
    auto &id = pmy_pack->pmesh->mb_indcs;
    if (lc_old != 0) {LcRstLoad(vgd_tds, 0);}
    LcCut(D, std::max((cln_rcut_on ? cln_rcut : 0) - D.i0, 0));
    const Real lt = vgd_tdrh(0, 2*HrTdNd(), id.ks, id.js, id.is);
    if (lt > -1.0e299) {
      vgd_tdo = LcMake("lc_tdo");
      if (lc_old != 0) {LcRstLoad(vgd_tdo, 1);}
      vgd_tdot = lt;
      vgd_tdook = true;
    }
    if (lc_old != 0) {LcLagRead();}
    vgd_tdrcyc = pmy_pack->pmesh->ncycle;   // (a redo of this step: HrTdRedo)
    vgd_tdrok = vgd_tdook;
    vgd_tdrot = vgd_tdot;
  } else if (lc_old != 0 && !cln_insteady) {
    // (I^0 made in a step, of a file without light or a start that is given: a redo makes
    // it again, HrTdRedo.  Kept, the redo's first build walked it as an old light, with
    // floats for S and its lag, and the closure moved by their rounding.  ClosureRedo
    // keeps it: from the accepted try on, HrTdAccept)
    vgd_tdrcyc = -2 - pmy_pack->pmesh->ncycle;
  }
  vgd_tdr = DvceArray5D<Real>();
  vgd_tdrh = HostArray5D<Real>();
}

void RadiationVet::LcTdVec(const bool bdf, const Real b0, const Real b1) {
  if (lc_old == 0) {vgd_tdp = vgd_tds; return;}   // (nothing to combine)
  if (bdf) {
    lc_cur = RayArr5D();
    vgd_tdp = vgd_tdo;
  } else {
    vgd_tdp = lc_cur;
    lc_cur = RayArr5D();
  }
  lc_b[0] = b0;
  lc_b[1] = b1;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcTdCopy, LcTdSpare, LcTdVec
//! \brief the held states of the cells, of I^n (vgd_tds), one more, x, and the one a
//! build writes (chi and S: LcMake). LcTdVec: x (vgd_tdp) beside I^n for the
//! second-order build, whose old light V = b0 x + b1 I^n gives the rates (LcLoad): x =
//! I^{n-1} (BDF2) or the stage 1 light (SDIRK2).  LcTdSpare: where a build writes, never
//! over I^n, x or I^{n-1}: a step tried again takes the same light.  LcTdCopy: the last
//! build's light is I^{n+1}

void RadiationVet::LcTdCopy() {
  if (lc_old == 0) {return;}   // (static lines: vgd_tds is one empty handle)
  std::swap(vgd_tds, lc_cur);
  if (SameLight(vgd_tds, lc_cur)) {lc_cur = RayArr5D();}
}

void RadiationVet::LcTdSpare() {
  // (x: ClosureIterate and HrTdAccept swap it into vgd_tds for the build)
  if (!lc_s2) {vgd_tdp = vgd_tdo = RayArr5D();}
  lc_cur = RayArr5D();
  for (const RayArr5D &a : lc_free) {
    if (!SameLight(a, vgd_tds) && !SameLight(a, vgd_tdp) && !SameLight(a, vgd_tdo)) {
      lc_cur = a;
    }
  }
  if (lc_cur.is_allocated()) {return;}
  lc_cur = LcMake("lc_cur");
  // (the ones in use and this)
  std::vector<RayArr5D> f = {lc_cur};
  for (const RayArr5D &a : {vgd_tds, vgd_tdp, vgd_tdo}) {
    bool in = !a.is_allocated();
    for (const RayArr5D &b : f) {in = in || SameLight(a, b);}
    if (!in) {f.push_back(a);}
  }
  lc_free = f;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcTdPoison
//! \brief dbg_poison: a discarded attempt's light, which no redo may read

void RadiationVet::LcTdPoison() {
  for (const RayArr5D &a : {vgd_tdp, lc_cur}) {
    if (!a.is_allocated() || SameLight(a, vgd_tds) || SameLight(a, vgd_tdo)) {continue;}
    Kokkos::deep_copy(a, RayReal(cln_poison));
    for (auto &p : lc_lags) {
      if (SameLight(p.first, a)) {
        Kokkos::deep_copy(p.second, static_cast<float>(cln_poison));
      }
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcDelay
//! \brief static lines drop (1/c) dI/dt: the next term is the change of the light while
//! it crosses its path, |dJ/dt|/(c J) min(1/chi, r), from the ray sets of t^n and
//! t^{n+1}, of the shells' means (a cell's own flicker cancels along a ray; cell by cell
//! this is some 50 times the true error). The worst shell goes to the log, with a
//! warning where it passes the lines' own error (their worst volume error, LcSetup)

void RadiationVet::LcDelay() {
  if (lc_old != 0 || lcs == nullptr || !cln_have_n || !(cln_tn < cln_tm)) {
    return;
  }
  const LcData &D = *lcs;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, js = id.js, ks = id.ks, nx1 = id.nx1, nx2 = id.nx2, nx3 = id.nx3;
  const int ic = D.ic, n1 = D.n1, nji = nx3*nx2;
  const Real q = 1.0/(c_light*(cln_tm - cln_tn));
  std::vector<double> rm(n1);
  for (int i = 0; i < n1; ++i) {rm[i] = 0.5*(D.rf[i] + D.rf[i+1]);}
  DvceArray1D<Real> r("lc_dr", n1), s("lc_ds", 4*n1);
  auto rh = Kokkos::create_mirror_view(r);
  const bool box = (D.ce.g == LC_CART);   // (its height for the radius)
  for (int i = 0; i < n1; ++i) {rh(i) = box ? D.rf[n1] - D.rf[0] : rm[i];}
  Kokkos::deep_copy(r, rh);
  auto org = D.org;
  auto a = cln_mn, b = cln_mc;
  auto op = opac;
  Kokkos::parallel_for("lc_delay", Kokkos::TeamPolicy<DevExeSpace>(
                       pmy_pack->nmb_thispack*nx1, Kokkos::AUTO),
  KOKKOS_LAMBDA(const Kokkos::TeamPolicy<DevExeSpace>::member_type &t) {
    const int m = t.league_rank()/nx1, i = t.league_rank() % nx1, g = org(m,0) + i;
    if (g < ic || g >= n1) {return;}
    for (int l = 0; l < 4; ++l) {
      Real v = 0.0;
      Kokkos::parallel_reduce(Kokkos::TeamThreadRange(t, nji),
      [&](const int c, Real &v_) {
        const int k = c/nx2, j = c % nx2;
        const Real ja = a(m,CLN_J,k,j,i), jb = b(m,CLN_J,k,j,i);
        if (!(ja > 0.0 && jb > 0.0)) {return;}
        const Real x = op(m,VET_OP_T,k+ks,j+js,i+is);
        v_ += (l == 0) ? jb - ja : (l == 1) ? jb : (l == 2) ? 1.0 :
              (x*r(g) > 1.0) ? 1.0/x : r(g);
      }, v);
      Kokkos::atomic_add(&s(4*g+l), v);
    }
  });
  auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), s);
#if MPI_PARALLEL_ENABLED
  if (D.nr > 1) {
    MPI_Allreduce(MPI_IN_PLACE, h.data(), 4*n1, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  double w = 0.0;
  int at = ic;
  for (int i = ic; i < n1; ++i) {
    const double e = (h(4*i+2) > 0.0) ?
                     q*std::abs(h(4*i))/h(4*i+1)*h(4*i+3)/h(4*i+2) : 0.0;
    if (e > w) {w = e; at = i;}
  }
  const bool up = w > D.ev;
  if (D.me == 0 && (cln_verbose > 0 || (up && !lc_dl))) {
    std::printf("<rad_vet> ray_lc static, cycle %d: light changes by %.2e over its path "
                "(shell %d, r %.4e; the lines' own error %.2e)%s\n",
                pmy_pack->pmesh->ncycle, w, at + D.i0, rm[at], D.ev,
                !up ? "" : " WARNING: the delay of light matters more than the lines: "
                "ray_lc_old = 3 keeps it");
  }
  lc_dl = up;
}

}  // namespace radvet
