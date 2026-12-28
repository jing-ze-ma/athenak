//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file star_vet_column.cpp
//! \brief star_vet (piece): the initial column: the file, the sph1d radiation, the
//! star_ic_profile table.
//!
//!  called from: star_vet.cpp, star_vet_ic.cpp

#include <algorithm>
#include <cstdio>
#include <iostream>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "pgen/star_vet.hpp"

namespace star {

//----------------------------------------------------------------------------------------
//! \fn void StarReadColumn()
//! \brief the column file fn (r rho eint F_r [E T fmlt], ascending r) resampled in log on
//! the fine grid

void StarReadColumn(ParameterInput *pin, Mesh *pm, const std::string &fn,
                    const int ncols, StarColumn &col) {
  auto &eos = col.eos;
  const Real star_tk = col.star_tk;
  const int nf = star_nf_;
  const bool eft = col.eft;
  bool &tcol_read = col.tcol_read;
  auto &hr = col.hr, &hd = col.hd, &he = col.he, &hF = col.hF, &hE = col.hE,
       &hM = col.hM, &hTcol = col.hTcol, &hfr_keep = col.hfr_keep,
       &hfM_keep = col.hfM_keep;
  std::ifstream f(fn);
  if (!f.good()) StarFatal("cannot open problem/star_ic_file '" + fn + "'",
                           __FILE__, __LINE__);
  std::vector<Real> fr, fd, fe, fF, fE, fM, fT;
  std::string line;
  while (std::getline(f, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream ss(line);
    Real a, b, c, d, e = -1.0;
    if (!(ss >> a >> b >> c >> d)) continue;
    if (ncols == 5 && !(ss >> e)) continue;
    Real tcol = 0.0, fm = 0.0;
    if ((star_mlt_ || eft) && !(ss >> tcol >> fm)) {
      StarFatal("problem/mlt_flux_frozen / star_ic_eint_from_t: star_ic_file line "
                "without columns 6-7 (T, fmlt)", __FILE__, __LINE__);
    }
    fM.push_back(fm);
    fT.push_back(tcol);
    fr.push_back(a); fd.push_back(b); fe.push_back(c); fF.push_back(d);
    fE.push_back(e);
  }
  if (fr.size() < 2 || fr.front() > hr.front() || fr.back() < hr.back()) {
    std::ostringstream os;
    os << "problem/star_ic_file '" << fn << "' must cover r = " << hr.front() << " .. "
       << hr.back() << " (the mesh plus the ghost margin), it has "
       << (fr.empty() ? 0.0 : fr.front()) << " .. " << (fr.empty() ? 0.0 : fr.back());
    StarFatal(os.str(), __FILE__, __LINE__);
  }
  std::size_t kk = 0;
  for (int n=0; n<nf; ++n) {
    const Real r = hr[n];
    while (kk + 2 < fr.size() && fr[kk+1] < r) ++kk;
    const Real w = (r - fr[kk])/(fr[kk+1] - fr[kk]);
    hd[n] = exp((1.0 - w)*log(fd[kk]) + w*log(fd[kk+1]));
    he[n] = exp((1.0 - w)*log(fe[kk]) + w*log(fe[kk+1]));
    hF[n] = StarFluxInterp(fF[kk], fF[kk+1], w);   // F_r = 0 rows in the files
    if (ncols == 5) hE[n] = exp((1.0 - w)*log(fE[kk]) + w*log(fE[kk+1]));
    if (star_mlt_) hM[n] = (1.0 - w)*fM[kk] + w*fM[kk+1];
    if (star_mlt_ || eft) hTcol[n] = exp((1.0 - w)*log(fT[kk]) + w*log(fT[kk+1]));
    if (!std::isfinite(hF[n])) {
      StarFatal("problem/star_ic_file: F_r is not finite on the fine grid", __FILE__,
                __LINE__);
    }
  }
  tcol_read = (star_mlt_ || eft);
  hfr_keep = fr;
  hfM_keep = fM;
  if (eft) {
    for (int n=0; n<nf; ++n) {
      Real ee, pp, cr, ct, cv;
      eos.ThermoAt(hd[n], hTcol[n]/star_tk, ee, pp, cr, ct, cv);
      he[n] = ee;
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void StarSph1dColumn()
//! \brief problem/star_ic_rad = sph1d: above the depth tau_R = star_ic_rad_taub (from the
//! mesh top, the run's own kappa_t) the column's E is the solution of the 1-D spherical
//! grey transfer problem in radiative equilibrium (S = J = E) with the column's own F_r:
//! a VET iteration of a p-z formal solution (f = K/J, g_top = H/J) and the radial moment
//! equation (StarSph1dPass).  E = w E_sph1d + (1 - w) E_col, w a smoothstep linear in
//! tau, 1 at star_ic_rad_taua, 0 at star_ic_rad_taub.
//!
//! star_ic_rad_gas = column: T of the column; re: T^4 = E at fixed rho (the same w; eint
//! from the code's EOS); re_atm: as re, but gas at the column's floor density keeps the
//! column's T, hence the file's a_ref = kt F/c.
//! star_ic_rad_hse (re, re_atm): rho re-integrated outward from r_b at fixed T (the
//! balance of the WB pair, dP_gas/dr = -rho (g - kt F/c)), floored at the column's floor,
//! iterated with the E solve.
//! star_ic_rad_dump = <file>: rank 0 writes the new column in the IC file's format.
//!
//! F_r and the MLT fraction stay.  Deterministic (host solve, per-point device opacities)
//! and rebuilt on every start, as the column itself.

void StarSph1dColumn(ParameterInput *pin, Mesh *pm, const std::string &fn,
                     const std::string &icr, StarColumn &col) {
  MeshBlockPack *pmbp = pm->pmb_pack;
  auto *pvet = pmbp->pradvet;
  const Real cl = pvet->c_light, ar = pvet->arad;
  const Real rtop = pm->mesh_size.x1max;
  auto &eos = col.eos;
  const Real star_tk = col.star_tk;
  const int nf = star_nf_;
  const int cn1 = col.cn1, cie = col.cie;
  const bool eft = col.eft;
  bool &hatm_on = col.hatm_on;
  auto &hr = col.hr, &hd = col.hd, &he = col.he, &hF = col.hF, &hE = col.hE,
       &hTcol = col.hTcol, &hfr_keep = col.hfr_keep, &hfM_keep = col.hfM_keep,
       &hatm_c = col.hatm_c, &hatm_f = col.hatm_f, &gx1f = col.gx1f, &gx1v = col.gx1v;
  if (icr != "sph1d") StarFatal("problem/star_ic_rad must be file | sph1d",
                                __FILE__, __LINE__);
  Kokkos::Timer tw0;
  const Real taua = pin->GetOrAddReal("problem","star_ic_rad_taua",30.0);
  const Real taub = pin->GetOrAddReal("problem","star_ic_rad_taub",3000.0);
  const Real dtau0 = pin->GetOrAddReal("problem","star_ic_rad_dtau",0.05);
  const Real dlnr = pin->GetOrAddReal("problem","star_ic_rad_dlnr",2.0e-3);
  const int ncore = pin->GetOrAddInteger("problem","star_ic_rad_ncore",64);
  // fresh-start defaults re_atm + hse; a restart whose file lacks the keys: column, false
  const bool icgdef = !global_variable::restart_run;
  const std::string gasm = pin->GetOrAddString("problem","star_ic_rad_gas",
                                               icgdef ? "re_atm" : "column");
  const bool hse = pin->GetOrAddBoolean("problem","star_ic_rad_hse",icgdef);
  constexpr int maxit = 60;
  const Real tol = pin->GetOrAddReal("problem","star_ic_rad_tol",1.0e-8);
  const Real htol = pin->GetOrAddReal("problem","star_ic_rad_hse_tol",1.0e-6);
  // HSE outer loop on a near-Eddington column:
  // (1) Gamma = kt F/(c g) of the HSE march is clamped at star_ic_rad_hse_gmax (as
  //     the hse top's Gamma ceiling 0.9).  Where Gamma > 1 the fixed-T march makes rho
  //     grow outward, kappa_t(rho) grows with it and the E-solve <-> HSE loop runs
  //     away.  Clamped
  //     cells keep a net outward force (Gamma - gmax) g.
  // (2) At the first rise of the outer residual max |dln rho| the update is damped,
  //     ln rho <- (1 - w) ln rho + w ln rho_HSE, w = star_ic_rad_hse_damp, from then
  // on. (3) The outer loop has its own limit star_ic_rad_hse_maxit and warns when it
  //     does not converge.
  // A column with Gamma <= gmax and a monotone residual is not affected.
  const Real hgmax = pin->GetOrAddReal("problem","star_ic_rad_hse_gmax",0.9);
  const Real hsdamp = pin->GetOrAddReal("problem","star_ic_rad_hse_damp",0.5);
  const int hsmaxo = pin->GetOrAddInteger("problem","star_ic_rad_hse_maxit",400);
  if (!(taua > 0.0 && taub > taua && dtau0 > 0.0 && dlnr > 0.0 && ncore >= 4 &&
        tol > 0.0 && htol > 0.0 && hgmax > 0.0 && hgmax < 1.0 &&
        hsdamp > 0.0 && hsdamp <= 1.0 && hsmaxo >= 1)) {
    StarFatal("problem/star_ic_rad: needs 0 < taua < taub, dtau, dlnr, tol > 0, ncore "
              ">= 4, 0 < hse_gmax < 1, 0 < hse_damp <= 1, hse_maxit >= 1",
              __FILE__, __LINE__);
  }
  if (gasm != "column" && gasm != "re" && gasm != "re_atm") {
    StarFatal("problem/star_ic_rad_gas must be column | re | re_atm",
              __FILE__, __LINE__);
  }
  // re_atm: radiative equilibrium only where rho is above the column's floor (the floor
  // gas keeps the column's T, hence its a_ref = kt F/c, as with star_ic_rad = file)
  const bool gre = (gasm == "re" || gasm == "re_atm");
  const bool gatm = (gasm == "re_atm");
  if (hse && !gre) {
    StarFatal("problem/star_ic_rad_hse = true needs star_ic_rad_gas = re | re_atm",
              __FILE__, __LINE__);
  }
  // the column as read: T [code] (the file's T with star_ic_eint_from_t, else the
  // code's T(rho, eint)), E (the file's, else a T^4), rho
  std::vector<Real> d0(hd), t0(nf), e0(nf);
  for (int n=0; n<nf; ++n) {
    t0[n] = eft ? hTcol[n]/star_tk : eos.Temperature(hd[n], he[n]);
    e0[n] = (hE[n] > 0.0) ? hE[n] : ar*SQR(SQR(t0[n]));
  }
  std::vector<Real> tcur(t0), ef(e0), kt, tauf(nf, 0.0);
  radvet::VetOpacTab otr = pvet->otab;
  auto ftau = [&]() {   // kappa_t and tau from the mesh top (as the pgen's tau below)
    StarKtEval(otr, hd, tcur, kt);
    tauf[nf-1] = 0.0;
    for (int n=nf-2; n>=0; --n) {
      const Real a0 = (hr[n] < rtop) ? hd[n]*kt[n] : 0.0;
      const Real a1 = (hr[n+1] < rtop) ? hd[n+1]*kt[n+1] : 0.0;
      tauf[n] = tauf[n+1] + 0.5*star_dr_*(a0 + a1);
    }
  };
  auto frph = [&]() {   // tau_R = 2/3
    for (int n=nf-2; n>=0; --n) {
      if (tauf[n] >= 2.0/3.0 && tauf[n+1] < 2.0/3.0) {
        return hr[n] + star_dr_*(tauf[n] - 2.0/3.0)/(tauf[n] - tauf[n+1]);
      }
    }
    return -1.0;
  };
  auto flog = [&](const std::vector<Real> &a, const Real r) {   // fine grid, log-linear
    int i; Real w;
    StarProfIdx(r, star_rlo_, star_dr_, nf, i, w);
    return exp((1.0 - w)*log(a[i]) + w*log(a[i+1]));
  };
  auto flin = [&](const std::vector<Real> &a, const Real r) {   // fine grid, F (may be 0)
    int i; Real w;
    StarProfIdx(r, star_rlo_, star_dr_, nf, i, w);
    return StarFluxInterp(a[i], a[i+1], w);
  };
  auto glog = [](const std::vector<Real> &x, const std::vector<Real> &y, const Real r) {
    const int n = static_cast<int>(x.size());
    int i = static_cast<int>(std::upper_bound(x.begin(), x.end(), r) - x.begin()) - 1;
    i = (i < 0) ? 0 : ((i > n - 2) ? (n - 2) : i);
    Real w = (r - x[i])/(x[i+1] - x[i]);
    w = (w < 0.0) ? 0.0 : ((w > 1.0) ? 1.0 : w);
    return exp((1.0 - w)*log(y[i]) + w*log(y[i+1]));
  };
  ftau();
  const Real rph0 = frph();
  int nb = 0;
  for (int n=nf-1; n>=0; --n) {
    if (tauf[n] >= taub) {
      nb = n;
      break;
    }
  }
  if (tauf[0] < taub && global_variable::my_rank == 0) {
    std::cout << "star_vet: star_ic_rad = sph1d: WARNING the column's bottom tau ("
              << tauf[0] << ") is below star_ic_rad_taub; r_b = the fine-grid bottom"
              << std::endl;
  }
  Real dfl = 1.0e300;   // the column's floor: its minimum density at and above r_b
  for (int n=nb; n<nf; ++n) dfl = std::min(dfl, d0[n]);
  // gravity of the HSE march: the point mass, or (star_gm_column) the static monopole
  // of the current column, as built below
  Real gcode = 0.0;
  if (star_gmc_) {
    if (pmbp->punit == nullptr) StarFatal("problem/star_gm_column needs <units>",
                                          __FILE__, __LINE__);
    const Real lu = pmbp->punit->length_cgs(), tu = pmbp->punit->time_cgs();
    gcode = units::Units::grav_constant_cgs*pmbp->punit->mass_cgs()*tu*tu/(lu*lu*lu);
  }
  std::vector<Real> rg, dg, tg, fg, eg, cg, jg, kg;
  Real gtop = 0.0, ftop = 0.0, dlr = 0.0, rmx = 0.0;
  int nit = 0, nout = 0, nflo = -1, ncl = 0, ngcl = -1;
  Real hsom = 1.0, dlrp = 1.0e300;
  int hsodmp = -1;
  for (int outer=0; outer<(hse ? hsmaxo : 1); ++outer) {
    ++nout;
    // the solve grid: uniform in s = int dr/(dlnr r) + dtau/(dtau0 max(1, tau)^0.7)
    std::vector<Real> sm(nf, 0.0);
    for (int n=nb+1; n<nf; ++n) {
      const Real a0 = (hr[n-1] < rtop) ? hd[n-1]*kt[n-1] : 0.0;
      const Real a1 = (hr[n] < rtop) ? hd[n]*kt[n] : 0.0;
      sm[n] = sm[n-1] + star_dr_*(1.0/(dlnr*hr[n]) +
                           0.5*(a0 + a1)/(dtau0*pow(std::max(1.0, tauf[n]), 0.7)));
    }
    const int ngr = std::min(std::max(16, static_cast<int>(ceil(sm[nf-1])) + 1), 50000);
    rg.assign(ngr, 0.0);
    {
      int n = nb + 1;
      for (int g=0; g<ngr; ++g) {
        const Real s = sm[nf-1]*g/(ngr - 1);
        while (n < nf - 1 && sm[n] < s) ++n;
        rg[g] = hr[n-1] + star_dr_*(s - sm[n-1])/(sm[n] - sm[n-1]);
      }
      rg[0] = hr[nb];
      rg[ngr-1] = hr[nf-1];
    }
    dg.resize(ngr); tg.resize(ngr); fg.resize(ngr); eg.resize(ngr); cg.resize(ngr);
    for (int g=0; g<ngr; ++g) {
      dg[g] = flog(hd, rg[g]);
      tg[g] = flog(tcur, rg[g]);
      fg[g] = flin(hF, rg[g]);
      eg[g] = flog(ef, rg[g]);
    }
    for (int it=0; it<maxit; ++it) {
      if (gre) {
        for (int g=0; g<ngr; ++g) {
          tg[g] = (gatm && dg[g] <= dfl*(1.0 + 1.0e-6)) ? flog(t0, rg[g])
                                                       : pow(eg[g]/ar, 0.25);
        }
      }
      StarKtEval(otr, dg, tg, kg);
      for (int g=0; g<ngr; ++g) cg[g] = (rg[g] < rtop) ? dg[g]*kg[g] : 0.0;
      const std::vector<Real> ep(eg);
      StarSph1dPass(rg, cg, fg, ncore, cl, eg, jg, gtop, ftop);
      ++nit;
      Real de = 0.0;
      for (int g=0; g<ngr; ++g) de = std::max(de, std::fabs(eg[g]/ep[g] - 1.0));
      if (!(eg[0] > 0.0) || !std::isfinite(de)) {
        StarFatal("problem/star_ic_rad = sph1d: the VET iteration failed",
                  __FILE__, __LINE__);
      }
      if (de < tol) break;
    }
    // the blended column on the fine grid
    for (int n=nb; n<nf; ++n) {
      const Real x = (taub - tauf[n])/(taub - taua);
      const Real w = (x >= 1.0) ? 1.0 : ((x <= 0.0) ? 0.0 : x*x*(3.0 - 2.0*x));
      ef[n] = w*glog(rg, eg, hr[n]) + (1.0 - w)*e0[n];
      if (gre) tcur[n] = w*pow(ef[n]/ar, 0.25) + (1.0 - w)*t0[n];
      if (gatm && hd[n] <= dfl*(1.0 + 1.0e-9)) tcur[n] = t0[n];
    }
    if (!hse) {
      if (gre) ftau();
      break;
    }
    // hydrostatic balance at fixed T, outward from r_b (kappa_t at the previous rho)
    StarKtEval(otr, hd, tcur, kt);
    std::vector<Real> gm(nf, star_gm_);
    if (star_gmc_) {
      std::vector<Real> cm(nf, 0.0);
      for (int n=1; n<nf; ++n) {
        cm[n] = cm[n-1] + 0.5*star_dr_*4.0*M_PI*(hr[n-1]*hr[n-1]*hd[n-1] +
                                                 hr[n]*hr[n]*hd[n]);
      }
      const Real x = (star_rin_ - star_rlo_)/star_dr_;
      const int i0 = std::min(std::max(static_cast<int>(floor(x)), 0), nf - 2);
      const Real cm0 = (1.0 - (x - i0))*cm[i0] + (x - i0)*cm[i0+1];
      for (int n=0; n<nf; ++n) gm[n] = star_gm_ + gcode*(cm[n] - cm0);
    }
    std::vector<Real> dn(hd);
    ncl = 0;
    ngcl = -1;
    auto gnet = [&](const int n) {   // (Gamma clamped, star_ic_rad_hse_gmax)
      if (!(kt[n]*hF[n]/cl > hgmax*gm[n]/SQR(hr[n]))) {
        return gm[n]/SQR(hr[n]) - kt[n]*hF[n]/cl;
      }
      if (n > nb) {
        ngcl = n;
        ++ncl;
      }
      return (1.0 - hgmax)*gm[n]/SQR(hr[n]);
    };
    const auto hm = StarHseMarch(eos, nb, dfl, tcur, gnet, [&](const int n) {
      return log(dn[n]) + log(hd[n+1]/hd[n]);}, dn);
    nflo = hm.first;
    rmx = hm.second;
    dlr = 0.0;
    for (int n=nb; n<nf; ++n) dlr = std::max(dlr, std::fabs(log(dn[n]/hd[n])));
    // the outer loop oscillates (the first rise of the residual): damp from now on
    if (outer > 0 && dlr > dlrp && hsom == 1.0) {
      hsom = hsdamp;
      hsodmp = outer;
    }
    dlrp = dlr;
    if (hsom < 1.0) {
      for (int n=nb; n<nf; ++n) {
        dn[n] = exp((1.0 - hsom)*log(hd[n]) + hsom*log(dn[n]));
      }
    }
    hd = dn;
    ftau();
    if (dlr < htol) break;
  }
  // problem/star_ic_rad_atm_force = module | continuum (module needs hse and gas =
  // re_atm).  <rad_vet> gives cell i the force [(rho k)_{i-1/2} F_{i-1/2} + (rho
  // k)_{i+1/2} F_{i+1/2}]/(2c), (rho k)_face the distance-weighted mean of the two
  // cells, not rho_i kt_i F/c: with few cells per density scale height H the face means
  // exceed the cell value by phi = (1 + cosh(dln(rho k)))/2, an outward acceleration
  // (phi - 1) Gamma g that the continuum balance leaves uncompensated in the thin
  // atmosphere.  module: after the HSE loop rho is re-marched outward from the lower
  // face of the first mesh cell above R_ph (tau_R 2/3 of the converged column) with the
  // acceleration phi(r) kt F/c, phi from the code's own mesh cells (piecewise linear
  // between their centres) at the current rho, T held at the column's, iterated to a
  // fixed point; a_ref of those cells and Phi_eff above that face take the same phi, so
  // the WB pair and the module's force agree.  E, F and everything at and below that
  // face stay.
  // star_ic_rad_atm_relax w (fresh-start default 0.5; a restart whose file lacks the
  // key: 1): log phi under-relaxed by w.  With w < 1 every face solve starts
  // from the node below (the last pass's rho at the node may sit on the floor, where the
  // secant misses the root), and no convergence in star_ic_rad_atm_maxit passes is fatal.
  {
    const std::string afm = pin->GetOrAddString("problem","star_ic_rad_atm_force",
                                                 "continuum");
    if (afm != "module" && afm != "continuum") {
      StarFatal("problem/star_ic_rad_atm_force must be module | continuum",
                __FILE__, __LINE__);
    }
    if (afm == "module" && !(hse && gatm)) {
      StarFatal("problem/star_ic_rad_atm_force = module needs star_ic_rad_hse = true "
                "and star_ic_rad_gas = re_atm", __FILE__, __LINE__);
    }
    if (afm == "module") {
      const bool rst = global_variable::restart_run;
      const int amaxit = pin->GetOrAddInteger("problem","star_ic_rad_atm_maxit",
                                              rst ? 200 : 1000);
      const Real arel = pin->GetOrAddReal("problem","star_ic_rad_atm_relax",
                                          rst ? 1.0 : 0.5);
      if (amaxit < 1 || !(arel > 0.0 && arel <= 1.0)) {
        StarFatal("problem/star_ic_rad_atm_maxit >= 1 and 0 < star_ic_rad_atm_relax <= "
                  "1", __FILE__, __LINE__);
      }
      const Real atol = pin->GetOrAddReal("problem","star_ic_rad_atm_tol",1.0e-12);
      const int n1 = cn1, aie = cie;
      const Real rpa = frph();
      int ia = -1;
      for (int i=0; i<n1; ++i) {
        if (gx1v[i] >= rpa) {
          ia = i;
          break;
        }
      }
      if (!(rpa > 0.0) || ia < 1 || ia > aie) {
        StarFatal("problem/star_ic_rad_atm_force = module: R_ph not inside the mesh",
                  __FILE__, __LINE__);
      }
      const int n0 = static_cast<int>(floor((gx1f[ia] - star_rlo_)/star_dr_));
      auto lin = [&](const std::vector<Real> &a, const Real r) {   // as StarLinInterp
        int n; Real w;
        StarProfIdx(r, star_rlo_, star_dr_, nf, n, w);
        return (1.0 - w)*a[n] + w*a[n+1];
      };
      std::vector<Real> cf(n1 + 1), cd(n1), ctt(n1), ckk, cdx(n1), ph0(n1, 1.0);
      for (int i=0; i<=n1; ++i) cf[i] = lin(hF, gx1f[i]);
      for (int i=0; i<n1; ++i) cdx[i] = gx1f[i+1] - gx1f[i];
      hatm_c.assign(n1, 1.0);
      hatm_f.assign(nf, 1.0);
      int ait = 0, natm = 0;
      Real dph = 0.0, rmxa = 0.0, gpre = 0.0, rgpre = 0.0, gpost = 0.0;
      for (int it=0; it<amaxit; ++it) {
        ++ait;
        for (int i=0; i<n1; ++i) {
          cd[i] = flog(hd, gx1v[i]);
          ctt[i] = flog(tcur, gx1v[i]);
        }
        StarKtEval(otr, cd, ctt, ckk);
        dph = 0.0;
        natm = 0;
        for (int i=ia; i<=aie; ++i) {
          Real ph = 1.0;
          if (cd[i] > dfl*(1.0 + 1.0e-6)) {
            const Real rkc = cd[i]*ckk[i];
            const Real rkl = (cdx[i]*cd[i-1]*ckk[i-1] + cdx[i-1]*rkc)
                             /(cdx[i-1] + cdx[i]);
            const Real rkr = (i == aie) ? rkc
                : (cdx[i+1]*rkc + cdx[i]*cd[i+1]*ckk[i+1])/(cdx[i] + cdx[i+1]);
            const Real csum = cf[i] + cf[i+1];   // F may be 0 (file rows): 0/0
            if (csum > 0.0) ph = (rkl*cf[i] + rkr*cf[i+1])/(rkc*csum);
            ++natm;
          }
          if (it > 0 && arel < 1.0) {
            ph = exp((1.0 - arel)*log(hatm_c[i]) + arel*log(ph));
          }
          dph = std::max(dph, std::fabs(ph/hatm_c[i] - 1.0));
          hatm_c[i] = ph;
        }
        if (it == 0) {   // uncompensated in the continuum balance: (phi - 1) Gamma
          ph0 = hatm_c;
          for (int i=ia; i<=aie; ++i) {
            const Real gg = (hatm_c[i] - 1.0)*ckk[i]*0.5*(cf[i] + cf[i+1])/cl
                            /(star_gm_/SQR(gx1v[i]));
            if (gg > gpre) {
              gpre = gg;
              rgpre = gx1v[i];
            }
          }
        }
        if (it > 0 && dph < atol) break;
        // phi on the fine grid above the face x1f(ia): constant up to x1v(ia), then
        // linear between the cell centres (1 above the last active cell)
        for (int n=n0+1; n<nf; ++n) {
          const Real r = hr[n];
          Real p = 1.0;
          if (r <= gx1v[ia]) {
            p = hatm_c[ia];
          } else if (r < gx1v[aie]) {
            int i = ia;
            while (i < aie && gx1v[i+1] <= r) ++i;
            const Real w = (r - gx1v[i])/(gx1v[i+1] - gx1v[i]);
            p = (1.0 - w)*hatm_c[i] + w*hatm_c[i+1];
          } else {
            p = hatm_c[aie];
          }
          hatm_f[n] = p;
        }
        // the outward march at fixed T from fine node n0 (as the HSE loop's, the
        // radiative acceleration times phi; the same Gamma clamp)
        StarKtEval(otr, hd, tcur, kt);
        auto gnet = [&](const int n) {
          const Real gg = star_gm_/SQR(hr[n]), ga = hatm_f[n]*kt[n]*hF[n]/cl;
          return (ga > hgmax*gg) ? (1.0 - hgmax)*gg : (gg - ga);
        };
        rmxa = StarHseMarch(eos, n0, dfl, tcur, gnet, [&](const int n) {
          const Real x0 = log(hd[n]);
          return (arel == 1.0) ? x0 + log(std::max(hd[n+1], dfl)/hd[n]) : x0;
        }, hd).second;
        // T as re_atm: the RE T (the blend weight is 1 this far out) above the floor,
        // the column's in it
        for (int n=n0+1; n<nf; ++n) {
          const Real x = (taub - tauf[n])/(taub - taua);
          const Real w = (x >= 1.0) ? 1.0 : ((x <= 0.0) ? 0.0 : x*x*(3.0 - 2.0*x));
          tcur[n] = (hd[n] <= dfl*(1.0 + 1.0e-9)) ? t0[n]
                    : (w*pow(ef[n]/ar, 0.25) + (1.0 - w)*t0[n]);
        }
      }
      // the converged cells: the remaining uncompensated acceleration (0 by
      // construction up to the fixed-point tolerance; printed)
      for (int i=ia; i<=aie; ++i) {
        const Real gg = (hatm_c[i] - 1.0)*ckk[i]*0.5*(cf[i] + cf[i+1])/cl
                        /(star_gm_/SQR(gx1v[i]));
        gpost = std::max(gpost, gg);
      }
      ftau();
      hatm_on = true;
      star_atp_ia_ = ia;
      star_atp_dfl_ = dfl;
      if (global_variable::my_rank == 0) {
        Real pmx = 1.0, pmx0 = 1.0;
        for (int i=ia; i<=aie; ++i) {
          pmx = std::max(pmx, hatm_c[i]);
          pmx0 = std::max(pmx0, ph0[i]);
        }
        std::cout << "star_vet: star_ic_rad_atm_force = module: atmosphere from cell "
                  << ia << " (lower face " << gx1f[ia] << ", R_ph " << rpa << " -> "
                  << frph() << "), " << natm << " cells above the floor, " << ait
                  << " passes (last max |dphi| " << dph << ", march residual " << rmxa
                  << "); phi max " << pmx0 << " (old IC) -> " << pmx
                  << "; the old IC's (phi - 1) Gamma max " << gpre << " at r/R_ph "
                  << rgpre/rpa << "; floor from r = ";
        Real rfl = -1.0;
        for (int n=n0; n<nf; ++n) {
          if (hd[n] <= dfl*(1.0 + 1.0e-9)) {
            rfl = hr[n];
            break;
          }
        }
        std::cout << rfl << " (" << rfl/rpa << " R_ph)" << std::endl;
        if (!(dph < atol) && arel == 1.0) {
          std::cout << "star_vet: star_ic_rad_atm_force: WARNING not converged in "
                    << amaxit << " iterations" << std::endl;
        }
        for (int i=ia; i<=aie; ++i) {
          if (!(cd[i] > dfl*(1.0 + 1.0e-6))) break;
          std::cout << "star_vet:   atm cell " << i << " r/R_ph " << gx1v[i]/rpa
                    << " rho " << cd[i] << " T [K] " << ctt[i]*star_tk << " phi "
                    << ph0[i] << " -> " << hatm_c[i] << ", Gamma "
                    << ckk[i]*0.5*(cf[i] + cf[i+1])/cl/(star_gm_/SQR(gx1v[i]))
                    << std::endl;
        }
      }
      (void) gpost;
      if (arel < 1.0 && !(dph < atol && rmxa < 1.0e-10)) {
        StarFatal("problem/star_ic_rad_atm_force = module: the atmosphere march did "
                  "not converge (star_ic_rad_atm_maxit, star_ic_rad_atm_relax)",
                  __FILE__, __LINE__);
      }
    }
  }
  // write back: E, and with gas = re the T (file column) and eint of the code's EOS
  for (int n=nb; n<nf; ++n) {
    hE[n] = ef[n];
    if (gre) {
      hTcol[n] = tcur[n]*star_tk;
      Real ee, pp, cr, ct, cv;
      eos.ThermoAt(hd[n], tcur[n], ee, pp, cr, ct, cv);
      he[n] = ee;
    }
  }
  const Real rph1 = frph();
  const double wsec = tw0.seconds();
  if (global_variable::my_rank == 0) {
    const Real x1a = pm->x1min_phys;
    Real emx = 0.0, tmx = 0.0, dmx = 0.0, rem = 0.0, rtm = 0.0, rdm = 0.0;
    for (int n=nb; n<nf; ++n) {
      if (hr[n] < x1a || hr[n] > rtop) continue;
      if (fabs(ef[n]/e0[n] - 1.0) > emx) {
        emx = fabs(ef[n]/e0[n] - 1.0);
        rem = hr[n];
      }
      if (fabs(tcur[n]/t0[n] - 1.0) > tmx) {
        tmx = fabs(tcur[n]/t0[n] - 1.0);
        rtm = hr[n];
      }
      if (fabs(hd[n]/d0[n] - 1.0) > dmx) {
        dmx = fabs(hd[n]/d0[n] - 1.0);
        rdm = hr[n];
      }
    }
    std::cout << "star_vet: star_ic_rad = sph1d (gas " << gasm << ", hse "
              << (hse ? "on" : "off") << "): r_b = " << hr[nb] << " (tau "
              << tauf[nb] << "), blend tau " << taua << " .. " << taub << ", "
              << rg.size() << " solve points + " << ncore << " core rays, " << nit
              << " VET passes, " << nout << " outer, g_top = H/J " << gtop
              << ", f_top = K/J " << ftop << ", " << wsec << " s" << std::endl;
    std::cout << "star_vet: star_ic_rad = sph1d: R_ph (tau_R 2/3, run kappa) "
              << rph0 << " -> " << rph1 << "; max |E/E_col - 1| " << emx << " at r = "
              << rem << ", |T/T_col - 1| " << tmx << " at " << rtm << ", |rho/rho_col"
              << " - 1| " << dmx << " at " << rdm;
    if (hse) {
      std::cout << "; HSE last max |dln rho| " << dlr << ", residual " << rmx
                << ", floor " << dfl << " from r = "
                << ((nflo >= 0) ? hr[nflo] : -1.0) << ", Gamma > " << hgmax
                << " (clamped) in " << ncl << " fine cells"
                << ((ncl > 0) ? ", outermost r = " + std::to_string(hr[ngcl]) : "")
                << ", damped (" << hsdamp << ") from outer "
                << ((hsodmp >= 0) ? std::to_string(hsodmp) : std::string("none"));
      if (!(dlr < htol)) {
        std::cout << std::endl << "star_vet: star_ic_rad = sph1d: WARNING the HSE "
                  << "outer loop did NOT converge in star_ic_rad_hse_maxit = " << hsmaxo
                  << " (max |dln rho| " << dlr << " > star_ic_rad_hse_tol " << htol
                  << ")";
      }
    }
    std::cout << std::endl;
    const Real xs[] = {0.9, 0.95, 0.98, 0.99, 0.995, 1.0, 1.003, 1.006, 1.01, 1.02,
                       1.05, 1.1, 1.2, 1.5, 2.0, 2.5, 2.9};
    for (const Real xx : xs) {
      const Real r = xx*rph0;
      if (r < hr[nb] || r > rtop) continue;
      std::cout << "star_vet:   r/R_ph " << xx << ": E/E_col "
                << flog(ef, r)/flog(e0, r)
                << ", T [K] " << flog(tcur, r)*star_tk << " (/T_col " << flog(tcur, r)/
                flog(t0, r) << "), rho/rho_col " << flog(hd, r)/flog(d0, r)
                << ", F/(cE) " << flin(hF, r)/(cl*flog(ef, r)) << std::endl;
    }
  }
  // star_ic_rad_dump: the new column on the union of the file radii and the solve grid
  if (pin->DoesParameterExist("problem","star_ic_rad_dump") &&
      pin->GetString("problem","star_ic_rad_dump") != "none" &&
      global_variable::my_rank == 0) {
    const std::string dfn = pin->GetString("problem","star_ic_rad_dump");
    // (the fine grid's span: this mesh plus its ghost margin, ends included)
    std::vector<Real> ru = {hr[0], hr[nf-1]};
    for (const Real r : hfr_keep) if (r > hr[0] && r < hr[nf-1]) ru.push_back(r);
    for (const Real r : rg) ru.push_back(r);
    std::sort(ru.begin(), ru.end());
    ru.erase(std::unique(ru.begin(), ru.end()), ru.end());
    std::vector<Real> tk(nf);
    for (int n=0; n<nf; ++n) tk[n] = tcur[n]*star_tk;
    FILE *fp = fopen(dfn.c_str(), "w");
    if (fp == nullptr) StarFatal("cannot write problem/star_ic_rad_dump",
                                 __FILE__, __LINE__);
    {
      std::ifstream f0(fn);
      std::string l0;
      while (std::getline(f0, l0)) {
        if (!l0.empty() && l0[0] == '#') fprintf(fp, "%s\n", l0.c_str());
      }
    }
    fprintf(fp, "# star_ic_rad = sph1d (star_vet): E (and with gas = re T, "
            "eint; with hse rho) above tau_R %g replaced; gas %s hse %d taua %g dtau "
            "%g dlnr %g ncore %d; R_ph %.10e -> %.10e; resampled from the fine grid\n",
            taub, gasm.c_str(), hse ? 1 : 0, taua, dtau0, dlnr, ncore, rph0, rph1);
    for (const Real r : ru) {
      Real fm = 0.0;
      if (hfr_keep.size() > 1) {
        const int nk = static_cast<int>(hfr_keep.size());
        int i = static_cast<int>(std::upper_bound(hfr_keep.begin(), hfr_keep.end(), r) -
                                 hfr_keep.begin()) - 1;
        i = (i < 0) ? 0 : ((i > nk - 2) ? (nk - 2) : i);
        Real w = (r - hfr_keep[i])/(hfr_keep[i+1] - hfr_keep[i]);
        w = (w < 0.0) ? 0.0 : ((w > 1.0) ? 1.0 : w);
        fm = (1.0 - w)*hfM_keep[i] + w*hfM_keep[i+1];
      }
      fprintf(fp, "%.10e %.10e %.10e %.10e %.10e %.10e %.6e\n", r, flog(hd, r),
              flog(he, r), flin(hF, r), flog(ef, r), flog(tk, r), fm);
    }
    fclose(fp);
    std::cout << "star_vet: star_ic_rad = sph1d: column written to " << dfn << " ("
              << ru.size() << " lines)" << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void StarProfile::Read()
//! \brief the star_ic_profile table and its values at the last row

void StarProfile::Read(ParameterInput *pin) {
  lfn = pin->GetString("problem","star_ic_profile_file");
  // Athena++ Constants::grav_const_cgs (bsg_star.cpp's grav_rmax: G, the file's M)
  const Real lG = pin->GetOrAddReal("problem","star_ic_profile_gconst",6.67408e-8);
  // star_ic_profile_gext = r2 (default, bsg_star.cpp:429 g = g(rmax)
  // (r/rmax)^+2, as coded) | invsq (the run's point mass GM/r^2, hydrostatic; see
  // below)
  const std::string gxs = pin->GetOrAddString("problem","star_ic_profile_gext","r2");
  if (gxs != "r2" && gxs != "invsq") {
    StarFatal("problem/star_ic_profile_gext must be r2 or invsq", __FILE__, __LINE__);
  }
  gxi = (gxs == "invsq");
  if (gxi && star_gmc_) {
    StarFatal("problem/star_ic_profile_gext = invsq needs the point-mass gravity",
              __FILE__, __LINE__);
  }
  {
    std::ifstream f(lfn);
    if (!f.good()) StarFatal("cannot open problem/star_ic_profile_file '" + lfn + "'",
                             __FILE__, __LINE__);
    std::string line;
    while (std::getline(f, line)) {
      if (line.empty() || line[0] == '#') continue;
      std::istringstream ss(line);
      Real a, b, c, d, e, g;
      if (!(ss >> a >> b >> c >> d >> e >> g)) continue;
      pr.push_back(a); pT.push_back(b); pd.push_back(c); pM.push_back(d);
      pF.push_back(g);
    }
  }
  if (pr.size() < 2) StarFatal("problem/star_ic_profile_file: fewer than 2 rows",
                               __FILE__, __LINE__);
  lrmax = pr.back(); ltmax = pT.back(); ldmax = pd.back();
  lgmax = lG*pM.back()/(lrmax*lrmax);
}

//----------------------------------------------------------------------------------------
//! \fn void StarProfile::At()
//! \brief the profile at x1: r <= rmax rho, T [K], F_r LINEAR in r between the bracketing
//! rows (bsg_star.cpp ProblemGenerator's lleft/lright search, verbatim); r > rmax
//! the atmosphere (see StarProfileState), F_r = 0

void StarProfile::At(const Real x1, const EOS_Data &eos, const Real star_tk, Real &rho,
                     Real &tem, Real &flx) const {
  const int np = static_cast<int>(pr.size());
  flx = 0.0;
  if (x1 > lrmax) {
    tem = ltmax;
    const Real tc = tem/star_tk;   // P/rho of this EOS at T(rmax)
    if (gxi) {
      // star_ic_profile_gext = invsq: the isothermal hydrostatic atmosphere of the
      // run's own point mass, g = GM/r^2 (= g(rmax) (rmax/r)^2 with g(rmax) =
      // GM/rmax^2): rho = rho(rmax) exp(-(GM/(P/rho)) (1/rmax - 1/r))
      rho = ldmax*std::exp(-(star_gm_/tc)*(1.0/lrmax - 1.0/x1));
    } else {
      const Real gl = lgmax*std::pow(x1/lrmax, 2.0);
      rho = ldmax*std::exp(-gl*(x1 - lrmax)/tc);
    }
    rho = std::max(rho, eos.dfloor);
    return;
  }
  int lleft = 0, lright = 1;
  while ((x1 > pr[lright]) && (lright < np - 1)) lright = lright + 1;
  if (lright - lleft > 1) lleft = lright - 1;
  rho = pd[lleft]
        + (x1 - pr[lleft])*(pd[lright] - pd[lleft])/(pr[lright] - pr[lleft]);
  tem = pT[lleft]
        + (x1 - pr[lleft])*(pT[lright] - pT[lleft])/(pr[lright] - pr[lleft]);
  flx = pF[lleft]
        + (x1 - pr[lleft])*(pF[lright] - pF[lleft])/(pr[lright] - pr[lleft]);
}

}  // namespace star
