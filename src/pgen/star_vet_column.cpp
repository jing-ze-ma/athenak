//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file star_vet_column.cpp
//! \brief star_vet (piece): the initial column -- the file, the sph1d radiation, the
//! star_ic_profile table and the discrete balance.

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
//! the fine grid, and the star_wind_ic wind above it

void StarReadColumn(ParameterInput *pin, Mesh *pm, const std::string &fn,
                    const int ncols, StarColumn &col) {
  MeshBlockPack *pmbp = pm->pmb_pack;
  auto *pvet = pmbp->pradvet;
  const Real cl = pvet->c_light, ar = pvet->arad;
  auto &eos = col.eos;
  const Real star_tk = col.star_tk;
  const int nf = star_nf_;
  const bool wic = col.wic, eft = col.eft;
  bool &tcol_read = col.tcol_read;
  Real &wrc = col.wrc;
  auto &hr = col.hr, &hd = col.hd, &he = col.he, &hF = col.hF, &hE = col.hE,
       &hM = col.hM, &hV = col.hV, &hdc = col.hdc, &hec = col.hec, &hTcol = col.hTcol,
       &hfr_keep = col.hfr_keep, &hfM_keep = col.hfM_keep;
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
  if (fr.size() < 2 || fr.front() > hr.front() || (!wic && fr.back() < hr.back())) {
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
  if (wic) {
    const Real mdot = pin->GetReal("problem","star_wind_mdot");
    const Real vinf = pin->GetReal("problem","star_wind_vinf");
    const Real wbeta = pin->GetOrAddReal("problem","star_wind_beta",1.0);
    const Real wv0 = pin->GetOrAddReal("problem","star_wind_v0",1.0e6);
    const Real wr0 = pin->GetReal("problem","star_wind_r0");
    auto vw = [&](const Real r) {
      const Real v = (r > wr0) ? vinf*pow(1.0 - wr0/r, wbeta) : 0.0;
      return std::max(v, wv0);
    };
    int nc = -1;
    for (int n=0; n<nf; ++n) {
      if (hr[n] >= wr0 && hd[n] <= mdot/(4.0*M_PI*SQR(hr[n])*vw(hr[n]))) {
        nc = n;
        break;
      }
    }
    if (nc < 1 || hr[nc] > fr.back()) {
      StarFatal("problem/star_wind_ic: the wind density never exceeds the column's "
                "inside the file's range above star_wind_r0", __FILE__, __LINE__);
    }
    wrc = hr[nc];
    hdc = hd;   // the column itself (extrapolated), for the balance anchor
    hec = he;
    const Real tc = eos.Temperature(hd[nc], he[nc]);
    const Real ec = (hE[nc] > 0.0) ? hE[nc] : ar*SQR(SQR(tc));
    const Real fc = hF[nc];
    for (int n=nc; n<nf; ++n) {
      const Real r = hr[n], x2 = SQR(wrc/r);
      const Real v = vw(r);
      const Real d = mdot/(4.0*M_PI*SQR(r)*v);
      const Real fr_ = fc*x2;
      const Real er = (fr_/cl)*(1.0 + (cl*ec/fc - 1.0)*x2);
      const Real t = tc*pow(er/ec, 0.25);
      Real e, p, cr, ct, cv;
      eos.ThermoAt(d, t, e, p, cr, ct, cv);
      hd[n] = d;
      he[n] = e;
      hF[n] = fr_;
      hE[n] = er;
      hM[n] = 0.0;
      hV[n] = v;
    }
    if (global_variable::my_rank == 0) {
      std::cout << "star_vet: star_wind_ic: Mdot = " << mdot << " g/s, vinf = " << vinf
                << ", beta = " << wbeta << ", r0 = " << wr0 << "; the wind starts at "
                << "r_c = " << wrc << " (rho " << hd[nc] << ", T [K] "
                << tc*star_tk << ", v "
                << hV[nc] << ")" << std::endl;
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
  const bool wic = col.wic, eft = col.eft;
  bool &hatm_on = col.hatm_on;
  auto &hr = col.hr, &hd = col.hd, &he = col.he, &hF = col.hF, &hE = col.hE,
       &hTcol = col.hTcol, &hfr_keep = col.hfr_keep, &hfM_keep = col.hfM_keep,
       &hatm_c = col.hatm_c, &hatm_f = col.hatm_f, &gx1f = col.gx1f, &gx1v = col.gx1v;
  if (icr != "sph1d") StarFatal("problem/star_ic_rad must be file | sph1d",
                                __FILE__, __LINE__);
  if (wic) {
    StarFatal("problem/star_ic_rad = sph1d does not combine with star_wind_ic",
              __FILE__, __LINE__);
  }
  if (pin->DoesParameterExist("problem","star_ic_rad_thin") &&
      pin->GetBoolean("problem","star_ic_rad_thin")) {
    StarFatal("problem/star_ic_rad = sph1d replaces star_ic_rad_thin (set one)",
              __FILE__, __LINE__);
  }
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
  //     star_bc_hse_gmax).  Where Gamma > 1 the fixed-T march makes rho grow outward,
  //     kappa_t(rho) grows with it and the E-solve <-> HSE loop runs away.  Clamped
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
    const Real x1a = pm->mesh_size.x1min;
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
  lfn = pin->GetString("problem",StarIcKey(pin,"star_ic_profile_file"));
  // Athena++ Constants::grav_const_cgs (bsg_star.cpp's grav_rmax: G, the file's M)
  const Real lG = pin->GetOrAddReal("problem",StarIcKey(pin,"star_ic_profile_gconst"),
                                    6.67408e-8);
  // star_ic_profile_gext = r2 (default, bsg_star.cpp:429 g = g(rmax)
  // (r/rmax)^+2, as coded) | invsq (the run's point mass GM/r^2, hydrostatic; see
  // below)
  const std::string gxs = pin->GetOrAddString("problem",
                                            StarIcKey(pin,"star_ic_profile_gext"),"r2");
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

//----------------------------------------------------------------------------------------
//! \fn void StarBalance()
//! \brief DISCRETE hydrostatic balance of the initial cells (problem/star_ic_balance,
//! default false).  The x1 well-balanced scheme is exactly static when, at every
//! interior face, the pressure of the local background of the cell on the left
//! (walked from its centre to the face along Phi_eff, WBBackgroundStencil) equals that
//! of the cell on the right: the Riemann states are then the backgrounds themselves
//! (the deviations vanish) and the WB source cancels the flux divergence.  For
//! wb_option = polytropic the walk of cell i depends only on (d_i, T_i) and on the
//! stencil's dT/dPhi, i.e. on T_{i-1}, T_{i+1}: with T FIXED (the column's, set by the
//! radiation) each face condition PR_i(d_i) = PL_{i+1}(d_{i+1}) is one equation for d_i.
//! It is solved from the first outer ghost (anchor: the column) inward to the first
//! active cell, with the code's own EOS and walk (host), so it is exact to round-off.
//! The inner ghosts are the column scaled to the edge cell, as StarBC makes them;
//! their T enters the stencil of the edge cell, which is iterated.  The inner wall face
//! (wall_closed_ix1, mirror state) is then balanced by construction.  E and F_r keep the
//! column's values.  Rebuilt on a restart (the BCs read the balanced ghost profiles).
//! With star_ic_profile the column is the profile file's (rho, T, F_r incl. the inner
//! ghosts); its seed then multiplies the balanced rho (isobaric, StarProfileState).

void StarBalance(ParameterInput *pin, Mesh *pm, const bool hlin, const StarProfile &prof,
                 StarColumn &col) {
  MeshBlockPack *pmbp = pm->pmb_pack;
  auto *pvet = pmbp->pradvet;
  const Real cl = pvet->c_light, ar = pvet->arad;
  radvet::FluidRef fl = radvet::FluidRef::Get(pmbp);
  auto *ph = &fl;
  auto &indcs = pm->mb_indcs;
  const int n1m1 = indcs.nx1 + 2*indcs.ng - 1;
  const int n2m1 = (indcs.nx2 > 1) ? (indcs.nx2 + 2*indcs.ng - 1) : 0;
  const int n3m1 = (indcs.nx3 > 1) ? (indcs.nx3 + 2*indcs.ng - 1) : 0;
  const int nmb1 = pmbp->nmb_thispack - 1;
  const int nx1b = indcs.nx1;
  auto &eos = col.eos;
  const Real star_tk = col.star_tk;
  const int nf = star_nf_;
  const int cn1 = col.cn1, cie = col.cie;
  const bool wic = col.wic;
  bool &tcol_read = col.tcol_read;
  Real &wrc = col.wrc;
  auto &hd = col.hd, &he = col.he, &hF = col.hF, &hdc = col.hdc, &hec = col.hec,
       &hTcol = col.hTcol, &hphig = col.hphig, &gx1f = col.gx1f, &gx1v = col.gx1v;
  if (ph->wb_option != WBOption::polytropic) {
    StarFatal("problem/star_ic_balance = true needs <hydro>/wb_option = polytropic",
              __FILE__, __LINE__);
  }
  // (the global column: cpc, cpf, car of Phi_eff and a_ref, written back by scat)
  const int n1 = cn1;
  const int is = indcs.is, ie = cie, k0 = indcs.ks, j0 = indcs.js;
  auto hpc = Kokkos::create_mirror_view_and_copy(HostMemSpace(), ph->phicc_wb);
  auto hpf = Kokkos::create_mirror_view_and_copy(HostMemSpace(), ph->phi_wb_x1f);
  auto har = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pvet->arad_ref);
  std::vector<Real> cpc = x1rows::Column(pmbp, n1m1 + 1, [&](const int m, const int i) {
    return hpc(m,k0,j0,i);});
  std::vector<Real> cpf = x1rows::Column(pmbp, n1m1 + 2, [&](const int m, const int i) {
    return hpf(m,k0,j0,i);});
  std::vector<Real> car(n1, 0.0);
  // the column's indices g0 <= g < g1 into every block (cells, or faces: nb = n1m1 + 2)
  auto scat = [&](decltype(hpc) &h, const std::vector<Real> &c, const int nb,
                  const int g0, const int g1) {
    for (int m=0; m<=nmb1; ++m) {
      const int o = nx1b*pm->lloc_eachmb[pmbp->gids + m].lx1;
      for (int k=0; k<=n3m1; ++k) {
        for (int j=0; j<=n2m1; ++j) {
          for (int i=std::max(0, g0 - o); i<std::min(nb, g1 - o); ++i) {
            h(m,k,j,i) = c[i + o];
          }
        }
      }
    }
  };
  std::vector<Real> dc(n1), ec(n1), tc(n1), bd(n1), be(n1);
  auto logint = [&](const std::vector<Real> &a, const Real r) {
    int i; Real w;
    StarProfIdx(r, star_rlo_, star_dr_, nf, i, w);
    return exp((1.0 - w)*log(a[i]) + w*log(a[i+1]));
  };
  for (int i=0; i<n1; ++i) {
    dc[i] = logint(hd, gx1v[i]);
    ec[i] = logint(he, gx1v[i]);
    if (hlin) {   // star_ic_profile: the profile (rho, T) is the column
      Real tl, fl, p, cr, ct, cv;
      prof.At(gx1v[i], eos, star_tk, dc[i], tl, fl);
      eos.ThermoAt(dc[i], tl/star_tk, ec[i], p, cr, ct, cv);
    }
    tc[i] = eos.Temperature(dc[i], ec[i]);
    bd[i] = dc[i];
    be[i] = ec[i];
  }
  const WBOption wbo = ph->wb_option;
  auto walk = [&](const int i, const Real di, Real &pimh, Real &piph) {
    StarWalkFaceP(eos, wbo, bd, be, tc, cpc, cpf, i, di, pimh, piph);
  };
  Real rmax = 0.0;
  auto solve = [&](const int i, const Real target) {  // PR_i(d_i) = target
    const auto r = StarSecant(log(bd[i]), [&](const Real lx) {
      Real pl, pr;
      walk(i, exp(lx), pl, pr);
      return pr/target - 1.0;
    });
    rmax = std::max(rmax, fabs(r.second));
    bd[i] = exp(r.first);
    Real p, cr, ct, cv;
    eos.ThermoAt(bd[i], tc[i], be[i], p, cr, ct, cv);
  };
  // THE WALL CELL IN THE MODULE'S OWN DISCRETE FORM.  In the IC state <rad_vet> gives
  // cell i the radiative force [(rho k)_{i-1/2} F_{i-1/2} + (rho k)_{i+1/2} F_{i+1/2}]
  // /(2c), (rho k)_face = the mean of the two cells but, at a PHYSICAL x1 face, the
  // cell's own value (implicit_bmom_half).  Inside, this equals the continuum
  // reference kt F/c of the column to O(dx^2) (~1e-4 rho g, measured); in the two
  // edge cells it differs by -(rho k)' dx/4: -6.6e-3 rho g in the wall cell of the
  // mlt column (predicted -6.59e-3).  So in the WALL cells a_ref is
  // set to the module's value and Phi_eff is rebuilt across them with that
  // acceleration (the ghosts' Phi_eff shifted with the wall face), so that the WB
  // pair and the module's force agree there too.  NOT done: (a) EVERY cell (in the
  // Gamma ~ 1 layers the balance then depends on a_ref to 1e-3 and the rho <-> kappa
  // fixed point diverges); (b) the TOP cell: the march is anchored at the top ghost
  // and, at fixed T, hydrostatic balance is homogeneous in rho, so a change there
  // rescales rho of the WHOLE column (-1.2 %) against the reference.
  auto linF = [&](const Real r) {
    int n; Real w;
    StarProfIdx(r, star_rlo_, star_dr_, nf, n, w);
    return (1.0 - w)*hF[n] + w*hF[n+1];
  };
  auto phig = [&](const Real r) {   // star_gm_column: the column's Phi, linear
    int n; Real w;
    StarProfIdx(r, star_rlo_, star_dr_, nf, n, w);
    return (1.0 - w)*hphig[n] + w*hphig[n+1];
  };
  auto seg = [&](const Real a_, const Real ra, const Real rb) {   // Phi_eff(rb) - (ra)
    if (star_gmc_) return phig(rb) - phig(ra) - a_*(rb - ra);
    return star_gm_*(1.0/ra - 1.0/rb) - a_*(rb - ra);
  };
  // star_wind_ic: the march starts below r_c (the wind cells keep their IC)
  int ianc = ie;
  if (wic) {
    while (ianc > is && !(gx1v[ianc] < wrc)) --ianc;
  }
  // problem/star_ic_balance_rmax [cm] (default none = the top ghost): the march starts
  // below this radius and the cells above keep the column state.  For a column that
  // ends in a constant density floor (make_ic_mlt_star.py --atm iso): the floor is not
  // hydrostatic, and anchored there the march would rescale the whole column
  if (pin->DoesParameterExist("problem","star_ic_balance_rmax")) {
    const Real rbm = pin->GetReal("problem","star_ic_balance_rmax");
    while (ianc > is && !(gx1v[ianc] < rbm)) --ianc;
  }
  // the anchor cell ianc+1 takes the COLUMN's own state for the march (the wind
  // there is not hydrostatic; its density would rescale the whole column)
  if (wic && ianc < ie) {
    const int ia = ianc + 1;
    dc[ia] = logint(hdc, gx1v[ia]);
    ec[ia] = logint(hec, gx1v[ia]);
    tc[ia] = eos.Temperature(dc[ia], ec[ia]);
    bd[ia] = dc[ia];
    be[ia] = ec[ia];
  }
  auto march = [&]() {
    for (int i=ianc; i>=is; --i) {
      Real pl, pr;
      walk(i+1, bd[i+1], pl, pr);
      solve(i, pl);
    }
    for (int it=0; it<8; ++it) {
      for (int g=0; g<is; ++g) {
        bd[g] = dc[g]*bd[is]/dc[is];
        be[g] = ec[g]*be[is]/ec[is];
        tc[g] = eos.Temperature(bd[g], be[g]);
      }
      Real pl, pr;
      walk(is+1, bd[is+1], pl, pr);
      solve(is, pl);
    }
  };
  // the wall cell AND the next NW-1 cells take the module form: moving rho of the wall
  // cell moves (rho k) of the face above it, i.e. the force of cell is+1 (+6.3e-4
  // rho g with the wall cell alone); the kink dies out within a few cells.
  // Iterated with the balance (a depends on rho); the face x1f(is+NW) keeps its
  // continuum Phi_eff, the cells below are rebuilt downward from it.
  // problem/star_ic_balance_aref = file (default) | dpr (implied
  // by star_ic_profile): a_ref = -(dPr/dr)/rho of the column (Pr = a T^4/3 at the
  // faces, the column's rho in the cell), the discrete force of the steady start at the
  // column's T, in every cell (no module form in the wall cells); Phi_eff rebuilt
  // upward from the first face with it.  file = kt F_file/c (above)
  const bool adpr = hlin ||
                    (pin->DoesParameterExist("problem","star_ic_balance_aref") &&
                     pin->GetString("problem","star_ic_balance_aref") == "dpr");
  auto tfc = [&](const Real r) {   // the column's code T at a face
    Real dl, tl, fl;
    if (hlin) {prof.At(r, eos, star_tk, dl, tl, fl); return tl/star_tk;}
    return eos.Temperature(logint(hd, r), logint(he, r));
  };
  if (adpr) {
    std::vector<Real> af(n1);
    Real prl = ar*SQR(SQR(tfc(gx1f[0])))/3.0;
    for (int i=0; i<n1; ++i) {
      const Real prr = ar*SQR(SQR(tfc(gx1f[i+1])))/3.0;
      af[i] = -(prr - prl)/(dc[i]*(gx1f[i+1] - gx1f[i]));
      prl = prr;
    }
    for (int i=0; i<n1; ++i) {
      cpc[i] = cpf[i] + seg(af[i], gx1f[i], gx1v[i]);
      cpf[i+1] = cpf[i] + seg(af[i], gx1f[i], gx1f[i+1]);
    }
    scat(hpc, cpc, n1m1 + 1, 0, n1);
    scat(hpf, cpf, n1m1 + 2, 1, n1 + 1);
    scat(har, af, n1m1 + 1, 0, n1);
    Kokkos::deep_copy(pvet->arad_ref, har);
  }
  // problem/star_ic_balance_t = column (default: T of the column) | diffusion: the
  // column is re-marched INWARD from the cell where its Rosseland depth from the top
  // reaches star_ic_balance_tau (default 3; that cell and those above keep the column),
  // T and rho TOGETHER, shell by shell, in the module's thick discrete forms: the face
  // flux c (E_i - E_{i+1})/(3 chi_f dl) = F_r(face) of the column (radiative part; with
  // an MLT column F_r = F - F_MLT), chi_f = FaceChi's distance-weighted harmonic mean,
  // and a_ref of every cell the mean of its two faces' chi_f F_r/(c rho) (the gradient
  // form -dP_r/dr of that E), Phi_eff rebuilt downward from the anchor, rho from the WB
  // face condition.  Sweeps repeat until rho, T change < 1e-12.  The wall ghosts follow
  // the marched edge cell (StarBC reads star_bd_/star_be_).  RE + HSE of the scheme
  // in the thick part; the thin layer is StarIcEquil's.
  const std::string sbt = pin->GetOrAddString("problem","star_ic_balance_t","column");
  if (sbt == "diffusion" || sbt == "newton") {
    const Real tau0 = pin->GetOrAddReal("problem","star_ic_balance_tau",3.0);
    const Real dfl_x = 1.0;   // (opac_floor_taper's x_t: no taper on this branch)
    DvceArray1D<Real> qd("star_qd", n1), qt("star_qt", n1), qk("star_qk", n1);
    auto hqd = Kokkos::create_mirror_view(qd);
    auto hqt = Kokkos::create_mirror_view(qt);
    radvet::VetOpacTab otk = pvet->otab;
    auto kap = [&](const int i0, const int i1) {   // kappa_t of cells i0..i1 (host)
      for (int i=i0; i<=i1; ++i) {hqd(i) = bd[i]; hqt(i) = tc[i];}
      Kokkos::deep_copy(qd, hqd);
      Kokkos::deep_copy(qt, hqt);
      par_for("star_kapq", DevExeSpace(), i0, i1, KOKKOS_LAMBDA(const int i) {
        Real op, oe, of, os;
        radvet::VetTableOpacities(otk, qd(i), qt(i), op, oe, of, os);
        qk(i) = of + os;
      });
      return Kokkos::create_mirror_view_and_copy(HostMemSpace(), qk);
    };
    {   // the anchor: Rosseland depth of the column from the top face
      auto hk = kap(is, ie);
      Real tau = 0.0;
      int ia = ie;
      for (int i=ie; i>=is; --i) {
        tau += bd[i]*hk(i)*(gx1f[i+1] - gx1f[i]);
        ia = i;
        if (tau >= tau0) break;
      }
      ianc = std::min(ianc, ia - 1);
    }
    // face x1f(i+1): the run's chi of an inner x1 face (rad_vet FaceChi; face_average =
    // depth: the half-cell depths' sum over the centre distance, HcTauW)
    const bool foar = true;   // (only the depth form of the x1 face chi on this branch)
    auto chif = [&](const int i, const Real ki, const Real ku) {
      if (foar) {
        const Real dl = gx1f[i+1] - gx1v[i], dr = gx1v[i+1] - gx1f[i+1];
        return (bd[i]*ki*dl + bd[i+1]*ku*dr)/(dl + dr);
      }
      const Real hl = gx1f[i+1] - gx1f[i], hr = gx1f[i+2] - gx1f[i+1];
      return (hl + hr)/(hl/(bd[i]*ki) + hr/(bd[i+1]*ku));
    };
    std::vector<Real> d0(bd), t0(tc), af(n1 + 1, 0.0);
    Real chg = 1.0, cbest = 1.0e300;
    int sw = 0, nstag = 0;
    // star_ic_balance_t = newton: the same RE + HSE face rows for ALL cells below the
    // anchor at once (damped Newton, finite-difference Jacobian), the wall cell's rho
    // pinned to the column's and the anchor's T free (L stays the column's): a two-point
    // problem, so no growing mode of the inward march.  FATAL if not converged or
    // |dT_anchor/T| > 5 %; the cells above the anchor take the anchor's T factor
    const bool newt = (sbt == "newton");
    if (newt) {
      // problem/star_ic_balance_pin = rho (default: the wall's rho, the anchor's T
      // free) | T (the wall's T, the anchor's T free) | wall (the wall's rho AND T, the
      // anchor's rho and T free: the outward problem, measured not to converge) | anchor
      // (the anchor is the column's, the wall free)
      const std::string bpin = pin->GetOrAddString("problem","star_ic_balance_pin","rho");
      const bool wpt = (bpin == "T"), wfr = (bpin == "anchor"), wal = (bpin == "wall");
      const int ia = ianc + 1, nc = ianc - is + 1, N = 2*nc + (wfr ? 0 : (wal ? 2 : 1));
      const Real ta0 = tc[ia], tw0 = tc[is];
      const std::vector<Real> dcol(bd), tcol(tc);
      // problem/star_ic_flux_cap (default false; radiation-only columns, IC only, the run
      // stays uncapped): F_r = min(F, (1 - beta) c g/kappa) on the faces, 1 - beta =
      // P_rad/P_tot and kappa (the module's flux-mean) of the column, the face value the
      // mean of its two cells'
      std::vector<Real> ffc(n1 + 1, 0.0), ff0(n1 + 1, 0.0), ffk(n1 + 1, 0.0);
      const bool fcap = pin->GetOrAddBoolean("problem","star_ic_flux_cap",false);
      {
        auto hk = kap(is, ia);
        std::vector<Real> fc(n1, 0.0);
        for (int i=is; i<=ia; ++i) {
          Real p, cr, ct, cv, e;
          eos.ThermoAt(bd[i], tc[i], e, p, cr, ct, cv);
          const Real pr = ar*SQR(SQR(tc[i]))/3.0;
          fc[i] = pr/(p + pr)*cl*star_gm_/SQR(gx1v[i])/hk(i);
        }
        int nk = 0;
        Real rk0 = 0.0, rk1 = 0.0, fk = 0.0;
        for (int i=is; i<=ia; ++i) {
          ffc[i] = ff0[i] = ffk[i] = linF(gx1f[i]);
          const Real fm = (i > is) ? 0.5*(fc[i-1] + fc[i]) : fc[i];
          if (fcap && fm < ffc[i]) {
            fk = std::max(fk, 1.0 - fm/ffc[i]);
            rk0 = (nk++ == 0) ? gx1f[i] : rk0;
            rk1 = gx1f[i];
            ffk[i] = fm;
          }
        }
        if (fcap && global_variable::my_rank == 0) {
          std::cout << "star_vet: star_ic_flux_cap: " << nk << " faces capped below the "
                    << "anchor, r " << rk0 << " .. " << rk1 << ", max flux removed "
                    << fk << " of F_r" << std::endl;
        }
      }
      auto thermo = [&](const int i) {
        Real p, cr, ct, cv;
        eos.ThermoAt(bd[i], tc[i], be[i], p, cr, ct, cv);
      };
      auto resid = [&](const std::vector<Real> &x, std::vector<Real> &R) {
        for (int i=is; i<=ia; ++i) {
          if (i < ia || wal) bd[i] = exp(x[(i < ia) ? 2*(i-is) : N - 2]);
          tc[i] = (i < ia) ? exp(x[2*(i-is) + 1]) : (wfr ? ta0 : exp(x[N-1]));
          thermo(i);
        }
        auto hk = kap(is, ia);
        for (int i=is; i<=ianc; ++i) af[i+1] = chif(i, hk(i), hk(i+1))*ffc[i+1]/cl;
        af[is] = bd[is]*hk(is)*ffc[is]/cl;
        for (int i=ianc; i>=is; --i) {
          car[i] = 0.5*(af[i] + af[i+1])/bd[i];
          cpf[i] = cpf[i+1] - seg(car[i], gx1f[i], gx1f[i+1]);
          cpc[i] = cpf[i] + seg(car[i], gx1f[i], gx1v[i]);
        }
        for (int i=is; i<=ianc; ++i) {
          Real pl, pr, ql, qr;
          walk(i, bd[i], pl, pr);
          walk(i+1, bd[i+1], ql, qr);
          // (c dE/(3 chi_f dl) = F_r, with af = chi_f F_r/c)
          R[2*(i-is)] = ar*(SQR(SQR(tc[i])) - SQR(SQR(tc[i+1])))/(3.0*af[i+1]
                        *(gx1v[i+1] - gx1v[i])) - 1.0;
          R[2*(i-is) + 1] = pr/ql - 1.0;
        }
        if (!wfr) R[N-1] = wpt ? x[1] - log(tw0) : x[0] - log(dc[is]);
        if (wal) R[N-2] = x[1] - log(tw0);
      };
      std::vector<Real> x(N), R(N), Rp(N), xt(N), dx(N), J(N*N);
      for (int i=is; i<=ianc; ++i) {
        x[2*(i-is)] = log(bd[i]);
        x[2*(i-is) + 1] = log(tc[i]);
      }
      if (!wfr) x[N-1] = log(ta0);
      if (wal) x[N-2] = log(bd[ia]);
      auto nrm = [&](const std::vector<Real> &v) {
        Real q = 0.0;
        for (Real e : v) q = std::isfinite(e) ? q + e*e : 1.0e300;
        return q;
      };
      resid(x, R);
      // the column's own rows (how far from the scheme)
      if (global_variable::my_rank == 0) {
        int ir = 0, ih = 1;
        for (int q=0; q<N-1; q+=2) {
          if (fabs(R[q]) > fabs(R[ir])) ir = q;
          if (fabs(R[q+1]) > fabs(R[ih])) ih = q + 1;
        }
        std::cout << "star_vet: star_ic_balance_t = newton: the column's rows: max |RE| "
                  << R[ir] << " (r " << gx1v[is + ir/2] << "), max |HSE| " << R[ih]
                  << " (r " << gx1v[is + ih/2] << ")" << std::endl;
      }
      // the cap by continuation: F_r = F - s (F - F_cap), s = 0.1 .. 1, each Newton
      // warm-started from the last (one step without the cap)
      const int ncs = fcap ? 10 : 1;
      int swt = 0;
      for (int cs=1; cs<=ncs; ++cs) {
      for (int i=is; i<=ia; ++i) ffc[i] = ff0[i] - Real(cs)/ncs*(ff0[i] - ffk[i]);
      resid(x, R);
      auto absmax = [](Real u, Real w) {return fabs(u) < fabs(w);};
      for (sw=0; sw<100 && (chg = *std::max_element(R.begin(), R.end(), absmax),
                            fabs(chg) > 1.0e-11); ++sw) {
        for (int q=0; q<N; ++q) {   // the Jacobian, one column per unknown
          xt = x;
          xt[q] += 1.0e-7;
          resid(xt, Rp);
          for (int r=0; r<N; ++r) J[r*N + q] = (Rp[r] - R[r])/1.0e-7;
        }
        for (int r=0; r<N; ++r) dx[r] = -R[r];
        for (int c=0; c<N; ++c) {   // Gaussian elimination, partial pivoting
          int pv = c;
          for (int r=c+1; r<N; ++r) {
            if (fabs(J[r*N + c]) > fabs(J[pv*N + c])) pv = r;
          }
          if (pv != c) {
            for (int q=0; q<N; ++q) std::swap(J[c*N + q], J[pv*N + q]);
            std::swap(dx[c], dx[pv]);
          }
          for (int r=c+1; r<N; ++r) {
            const Real f = J[r*N + c]/J[c*N + c];
            for (int q=c; q<N; ++q) J[r*N + q] -= f*J[c*N + q];
            dx[r] -= f*dx[c];
          }
        }
        for (int c=N-1; c>=0; --c) {
          for (int q=c+1; q<N; ++q) dx[c] -= J[c*N + q]*dx[q];
          dx[c] /= J[c*N + c];
        }
        Real t = 1.0;
        for (Real e : dx) t = std::min(t, 0.3/std::max(fabs(e), 1.0e-300));
        const Real n0 = nrm(R);
        int nb = 0;
        for (; nb<30; ++nb, t*=0.5) {   // backtracking on |R|
          for (int q=0; q<N; ++q) xt[q] = x[q] + t*dx[q];
          resid(xt, Rp);
          if (nrm(Rp) < n0) break;
        }
        if (nb == 30) break;
        x = xt;
        R = Rp;
      }
      swt += sw;
      if (!(fabs(chg) <= 1.0e-11)) break;   // (the continuation stops at this s)
      }
      sw = swt;
      resid(x, R);
      int iw = 0;
      for (int q=0; q<N; ++q) {
        if (!(fabs(R[q]) <= fabs(R[iw]))) iw = q;
      }
      chg = fabs(R[iw]);
      const Real dta = tc[ia]/ta0 - 1.0;
      if (global_variable::my_rank == 0) {
        std::cout << "star_vet: star_ic_balance_t = newton: " << sw
                  << " iterations, max |R| "
                  << chg << " (" << ((iw == N-1) ? "wall pin" : ((iw % 2) ? "HSE" : "RE"))
                  << " row, cell " << iw/2 << "); anchor T x " << 1.0 + dta << " rho x "
                  << bd[ia]/dcol[ia] << ", wall rho x "
                  << bd[is]/dc[is] << " T x " << tc[is]/tw0 << std::endl;
      }
      if (!(chg <= 1.0e-11)) {
        std::ostringstream os;
        os << "problem/star_ic_balance_t = newton: not converged after " << sw
           << " iterations: max |R| " << chg << " in the " << ((iw % 2) ? "HSE" : "RE")
           << " row of cell " << iw/2 << " (r " << gx1v[is + iw/2] << "): no static RE + "
           "HSE state of the scheme's forms with the anchor T free";
        StarFatal(os.str(), __FILE__, __LINE__);
      }
      // the state's deviation from the column below the anchor
      Real mdt = 0.0, mdd = 0.0;
      for (int i=is; i<=ia; ++i) {
        mdt = std::max(mdt, fabs(log(tc[i]/tcol[i])));
        mdd = std::max(mdd, fabs(log(bd[i]/dcol[i])));
      }
      if (global_variable::my_rank == 0) {
        std::cout << "star_vet: star_ic_balance_t = newton (pin " << bpin
                  << "): max |dln T| "
                  << mdt << ", max |dln rho| " << mdd << " below the anchor" << std::endl;
      }
      if (fabs(dta) > 0.05 && global_variable::my_rank == 0) {   // (reported; USER item)
        std::cout << "### WARNING star_vet: star_ic_balance_t = newton: anchor T shift "
                  << dta << " > 5 %" << std::endl;
      }
      for (int i=ia+1; i<n1; ++i) {tc[i] *= tc[ia]/ta0; thermo(i);}
      for (int g=0; g<is; ++g) {
        bd[g] = dc[g]*bd[is]/dc[is];
        be[g] = ec[g]*be[is]/ec[is];
        tc[g] = eos.Temperature(bd[g], be[g]);
      }
      for (int g=is-1; g>=0; --g) {
        cpf[g] = cpf[g+1] - seg(car[is], gx1f[g], gx1f[g+1]);
        cpc[g] = cpf[g] + seg(car[is], gx1f[g], gx1v[g]);
      }
    }
    // (stop on stagnation)
    for (; !newt && sw<2000 && chg > 1.0e-12 && nstag < 50; ++sw) {
      if (chg < 0.5*cbest) {cbest = chg; nstag = 0;} else {++nstag;}
      chg = 0.0;
      auto hk = kap(0, std::min(ianc + 2, n1 - 1));
      for (int i=ianc; i>=is; --i) {
        const Real ff = linF(gx1f[i+1]), dl = gx1v[i+1] - gx1v[i];
        const Real e1 = ar*SQR(SQR(tc[i+1]));
        // g(T) = T - T_new(T): rho of the cell at fixed T (the face force iterated with
        // the WB face solve), then the T the face flux F_r demands; the root is bracketed
        // (Illinois): near an opacity peak the plain iteration T <- T_new(T) diverges
        const Real dst = bd[i];   // (every trial starts from the same rho)
        auto gofT = [&](const Real T) {
          tc[i] = T;
          bd[i] = dst;
          for (int jt=0; jt<60; ++jt) {
            const Real dp = bd[i];
            const Real ki = kap(i, i)(i);
            af[i+1] = chif(i, ki, hk(i+1))*ff/cl;   // the face's -dP_r/dr
            // the lower face with the cell below as it stands (the next sweep updates it)
            af[i] = ((i > is) ? chif(i-1, hk(i-1), ki) : bd[i]*ki)*linF(gx1f[i])/cl;
            const Real ai = 0.5*(af[i] + af[i+1])/bd[i];
            cpf[i] = cpf[i+1] - seg(ai, gx1f[i], gx1f[i+1]);
            cpc[i] = cpf[i] + seg(ai, gx1f[i], gx1v[i]);
            car[i] = ai;
            Real pl, pr;
            walk(i+1, bd[i+1], pl, pr);
            solve(i, pl);
            if (fabs(bd[i]/dp - 1.0) < 1.0e-14) break;
          }
          if (!std::isfinite(bd[i]) || !(bd[i] > 0.0)) {   // (no rho root at this T)
            bd[i] = dst;
            return std::numeric_limits<Real>::quiet_NaN();
          }
          const Real cf = chif(i, kap(i, i)(i), hk(i+1));
          return T - pow((e1 + 3.0*ff*cf*dl/cl)/ar, 0.25);
        };
        // the bracket: the lower end is T_{i+1} (the face flux F_r >= 0 makes T_new >=
        // T_{i+1}, so g < 0 there); the upper end steps up by x1.02 from the current T
        // until g > 0
        // (if the WB face condition has no rho root at T_{i+1}, as near Gamma_rad ~ 1
        // where the face force grows with rho, the lower end moves up by x1.02 until it
        // has one)
        Real ta = tc[i+1]*(1.0 + 1.0e-9), ga = gofT(ta);
        int ng = 0;
        while (!std::isfinite(ga) && ng < 400) {ta *= 1.02; ga = gofT(ta); ++ng;}
        Real tb = std::max(tc[i], ta*1.02), gb = gofT(tb);
        Real kl0 = kap(i, i)(i), kl1 = kl0;
        while (std::isfinite(gb) && !(gb > 0.0) && ng < 400) {
          ta = tb; ga = gb;
          tb *= 1.02; gb = gofT(tb);
          kl0 = kl1; kl1 = kap(i, i)(i);
          ++ng;
        }
        if (!(ga < 0.0) || !(gb > 0.0)) {
          std::ostringstream os;
          os << "problem/star_ic_balance_t = diffusion: no root for T in cell " << i - is
             << " (r " << gx1v[i] << "): g(T_lo = " << ta << ") = " << ga << ", g(T_hi = "
             << tb << ") = " << gb << " after " << ng
             << " x1.02 steps (code units; T_{i+1} " << tc[i+1] << ")"
             << (std::isfinite(gb) ? ""
                                   : ": no rho root of the WB face condition at T_hi")
             << "; dln kappa/dln T over the last step "
             << log(kl1/kl0)/log(1.02) << ": no static RE + HSE solution of the scheme's "
             "forms in this shell";
          StarFatal(os.str(), __FILE__, __LINE__);
        }
        int side = 0;
        for (int it=0; it<200 && fabs(tb/ta - 1.0) > 1.0e-14; ++it) {   // Illinois
          const Real tm = (ta*gb - tb*ga)/(gb - ga);
          const Real gm = gofT(tm);
          if (gm > 0.0) {
            tb = tm; gb = gm;
            if (side == -1) ga *= 0.5;
            side = -1;
          } else {
            ta = tm; ga = gm;
            if (side == 1) gb *= 0.5;
            side = 1;
          }
          if (gm == 0.0) {ta = tb = tm; break;}
        }
        gofT((fabs(ga) < fabs(gb)) ? ta : tb);
        hk(i) = kap(i, i)(i);
        chg = std::max(chg, std::max(fabs(bd[i]/d0[i] - 1.0), fabs(tc[i]/t0[i] - 1.0)));
        d0[i] = bd[i];
        t0[i] = tc[i];
      }
      // the inner ghosts: the column scaled to the edge cell (as StarBC), Phi_eff shifted
      for (int g=0; g<is; ++g) {
        bd[g] = dc[g]*bd[is]/dc[is];
        be[g] = ec[g]*be[is]/ec[is];
        tc[g] = eos.Temperature(bd[g], be[g]);
      }
      for (int g=is-1; g>=0; --g) {   // their Phi_eff below the wall face, a of the edge
        cpf[g] = cpf[g+1] - seg(car[is], gx1f[g], gx1f[g+1]);
        cpc[g] = cpf[g] + seg(car[is], gx1f[g], gx1v[g]);
      }
    }
    scat(hpc, cpc, n1m1 + 1, 0, ianc + 1);
    scat(hpf, cpf, n1m1 + 2, 0, ianc + 2);
    scat(har, car, n1m1 + 1, is, ianc + 1);
    Kokkos::deep_copy(ph->phicc_wb, hpc);
    Kokkos::deep_copy(ph->phi_wb_x1f, hpf);
    Kokkos::deep_copy(pvet->arad_ref, har);
    Real dm = 0.0, tm = 0.0, rd = 0.0, rt = 0.0;
    for (int i=is; i<=ianc; ++i) {
      if (fabs(bd[i]/dc[i] - 1.0) > dm) {dm = fabs(bd[i]/dc[i] - 1.0); rd = gx1v[i];}
      if (fabs(tc[i]/eos.Temperature(dc[i], ec[i]) - 1.0) > tm) {
        tm = fabs(tc[i]/eos.Temperature(dc[i], ec[i]) - 1.0);
        rt = gx1v[i];
      }
    }
    int nthin = 0;   // the column's cells above the anchor down to x_t dfloor
    for (int i=ianc+2; i<=ie; ++i) {
      if (bd[i] > dfl_x*pvet->otab.dfl) ++nthin;
    }
    if (!newt && chg > 1.0e-12 && global_variable::my_rank == 0) {
      std::cout << "### WARNING star_vet: star_ic_balance_t = diffusion: the sweeps "
                << "stopped at change " << chg << " > 1e-12 after " << sw << " sweeps ("
                << (nstag >= 50 ? "stagnation" : "cap") << ")" << std::endl;
    }
    if (global_variable::my_rank == 0) {
      std::cout << "star_vet: star_ic_balance_t = diffusion: " << nthin << " cells above "
                << "the anchor to the taper top; anchor cell " << ianc + 1 - is
                << " (r " << gx1v[ianc+1] << ", tau_R from the top " << tau0 << "), "
                << sw << " sweeps (last change " << chg << "); max |rho/rho_col - 1| "
                << dm << " at r " << rd << ", max |T/T_col - 1| " << tm << " at r " << rt
                << "; wall rho " << bd[is]/dc[is] << " T "
                << tc[is]/eos.Temperature(dc[is], ec[is]) << " x the column's"
                << std::endl;
    }
    StarSetColumn(bd, be);
    star_bal_anc_ = ianc + 1;
    return;
  }
  const int NW = adpr ? 0 : std::min(4, ie - is);
  DvceArray1D<Real> kd_d("star_kd", NW + 1), kt_d("star_kt", NW + 1);
  DvceArray1D<Real> kk_d("star_kk", NW + 1);
  auto hkd = Kokkos::create_mirror_view(kd_d);
  auto hkt = Kokkos::create_mirror_view(kt_d);
  radvet::VetOpacTab ot1 = pvet->otab;
  std::vector<Real> aw(NW, 0.0);
  const Real pf_top = cpf[is+NW];
  const Real pf_old = cpf[is];
  std::vector<Real> gpc(is), gpf(is);
  for (int i=0; i<is; ++i) {
    gpc[i] = cpc[i] - pf_old;
    gpf[i] = cpf[i] - pf_old;
  }
  Real wchg = 0.0;
  for (int outer=0; outer<8; ++outer) {
    for (int n=0; n<=NW; ++n) {
      hkd(n) = bd[is+n];
      hkt(n) = tc[is+n];
    }
    Kokkos::deep_copy(kd_d, hkd);
    Kokkos::deep_copy(kt_d, hkt);
    par_for("star_kap1", DevExeSpace(), 0, NW, KOKKOS_LAMBDA(const int n) {
      Real op, oe, of, os;
      radvet::VetTableOpacities(ot1, kd_d(n), kt_d(n), op, oe, of, os);
      kk_d(n) = of + os;
    });
    auto hkk = Kokkos::create_mirror_view_and_copy(HostMemSpace(), kk_d);
    wchg = 0.0;
    for (int n=0; n<NW; ++n) {
      const int i = is + n;
      const Real rkc = bd[i]*hkk(n), rku = bd[i+1]*hkk(n+1);
      const Real rkl = (n == 0) ? rkc : 0.5*(rkc + bd[i-1]*hkk(n-1));
      const Real anew = 0.5*(rkl*linF(gx1f[i]) + 0.5*(rkc + rku)*linF(gx1f[i+1]))
                        /(cl*bd[i]);
      if (outer > 0) wchg = std::max(wchg, fabs(anew/aw[n] - 1.0));
      aw[n] = anew;
    }
    // Phi_eff of the wall cells, downward from the face x1f(is+NW); ghosts follow
    std::vector<Real> pf(NW + 1), pc(NW);
    pf[NW] = pf_top;
    for (int n=NW-1; n>=0; --n) {
      const int i = is + n;
      pf[n] = pf[n+1] - seg(aw[n], gx1f[i], gx1f[i+1]);
      pc[n] = pf[n] + seg(aw[n], gx1f[i], gx1v[i]);
    }
    for (int i=0; i<is; ++i) {
      cpc[i] = gpc[i] + pf[0];
      cpf[i] = gpf[i] + pf[0];
    }
    for (int n=0; n<NW; ++n) {
      cpf[is+n] = pf[n];
      cpc[is+n] = pc[n];
    }
    rmax = 0.0;
    march();
    if (outer > 0 && wchg < 1.0e-13) break;
  }
  {
    Kokkos::deep_copy(har, pvet->arad_ref);
    for (int n=0; n<NW; ++n) car[is+n] = aw[n];
    scat(har, car, n1m1 + 1, is, is + NW);
    scat(hpc, cpc, n1m1 + 1, 0, is + NW);
    scat(hpf, cpf, n1m1 + 2, 0, is + NW);
    Kokkos::deep_copy(ph->phicc_wb, hpc);
    Kokkos::deep_copy(ph->phi_wb_x1f, hpf);
    Kokkos::deep_copy(pvet->arad_ref, har);
  }
  Real dmax = 0.0;
  int imax = is;
  for (int i=is; i<=ie; ++i) {
    if (fabs(bd[i]/dc[i] - 1.0) > dmax) {
      dmax = fabs(bd[i]/dc[i] - 1.0);
      imax = i;
    }
  }
  if ((tcol_read || hlin) && !wic && global_variable::my_rank == 0) {   // diagnostic
    Real tdm = 0.0, rdm = 0.0;
    for (int i=is; i<=ie; ++i) {
      Real tr = 0.0, dl, fl;
      if (hlin) prof.At(gx1v[i], eos, star_tk, dl, tr, fl);
      const Real dv = fabs(eos.Temperature(bd[i], be[i])*star_tk
                           /(hlin ? tr : logint(hTcol, gx1v[i])) - 1.0);
      if (dv > tdm) {
        tdm = dv;
        rdm = gx1v[i];
      }
    }
    std::cout << "star_vet: star_ic_balance cells: max |T/T_col - 1| = " << tdm
              << " at r = " << rdm << std::endl;
  }
  if (wic && ianc < ie) {   // the anchor cell is a wind cell again
    bd[ianc+1] = logint(hd, gx1v[ianc+1]);
    be[ianc+1] = logint(he, gx1v[ianc+1]);
  }
  StarSetColumn(bd, be);
  if (global_variable::my_rank == 0) {
    std::cout << "star_vet: star_ic_balance: max |rho/rho_col - 1| = " << dmax
              << " at r = " << gx1v[imax] << ", max face residual |PR/PL - 1| = "
              << rmax << ", wall cells a_ref (module form), last change " << wchg
              << "; wall ghost/edge rho " << bd[is-1]/bd[is] << " T " << tc[is-1]/tc[is]
              << std::endl;
  }
}

}  // namespace star
