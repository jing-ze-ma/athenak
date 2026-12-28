//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file star_vet_seed.cpp
//! \brief star_vet (piece): the seeds: the weak magnetic field, and the N^2 band where
//! the star is convective.
//!
//!  called from: star_vet_ic.cpp, star_vet.cpp

#include <algorithm>
#include <cstdio>
#include <functional>
#include <iostream>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "pgen/star_vet.hpp"
#include "hydro/hydro_wball.hpp"   // (WbRadRef: the wb_level rr potentials)

namespace star {

//----------------------------------------------------------------------------------------
//! \fn void StarSeedField()
//! \brief <mhd>, fresh start: the weak seed field B = curl A,
//! A = a r sqrt(2 P(r)) (-y, x, 0)/2 (Cartesian, unit radius: the axial field's
//! potential, A_phi = a r sin(theta) sqrt(2 P)/2), P of the initial column at the edge
//! radius: about an axial field of a plasma beta that falls with the column's pressure.
//! The faces are the circulation of A around their edges (dxedge, area: the CT of
//! MHD::CT; spherical polar the x3 edges only, the cubed sphere both tangential edges,
//! A on each edge's unit tangent), so div B = 0 to round-off; the amplitude a is set so
//! that the SMALLEST beta of the active cells (all ranks) is 1e5.  |B|^2/2 is added to
//! the total energy of every cell.

void StarSeedField(ParameterInput *pin, Mesh *pm) {
  MeshBlockPack *pmbp = pm->pmb_pack;
  mhd::MHD *pmh = pmbp->pmhd;
  const Real beta = 1.0e5;   // the smallest beta of the active cells
  auto &indcs = pm->mb_indcs;
  const int n1 = indcs.nx1 + 2*indcs.ng;
  const int n2 = (indcs.nx2 > 1) ? (indcs.nx2 + 2*indcs.ng) : 1;
  const int n3 = (indcs.nx3 > 1) ? (indcs.nx3 + 2*indcs.ng) : 1;
  const int nmb1 = pmbp->nmb_thispack - 1;
  const bool cs = pm->use_cubed_sphere;
  auto crho = star_rho_, ceint = star_eint_;
  const Real rlo = star_rlo_, dr = star_dr_;
  const int nf = star_nf_;
  auto eos = pmh->peos->eos_data;
  auto &x1f = pmbp->pcoord->xx1f;
  auto &x2f = pmbp->pcoord->xx2f;
  auto &x1v = pmbp->pcoord->x1v;
  auto &x2v = pmbp->pcoord->x2v;
  auto &x3v = pmbp->pcoord->x3v;
  auto &x3f = pmbp->pcoord->xx3f;
  auto cc = pmbp->pcoord->cos_cell, sn = pmbp->pcoord->sin_cell;
  auto a1 = pmbp->pcoord->area.x1f, a2 = pmbp->pcoord->area.x2f;
  auto a3 = pmbp->pcoord->area.x3f;
  auto dxe2 = pmbp->pcoord->dxedge.x2e, dxe3 = pmbp->pcoord->dxedge.x3e;
  auto &size = pmbp->pmb->mb_size;
  auto pnl = pmbp->pmb->mb_panel.d_view;
  const int is = indcs.is, js = indcs.js, ks = indcs.ks;
  const int nx1 = indcs.nx1, nx2 = indcs.nx2, nx3 = indcs.nx3;
  auto b1 = pmh->b0.x1f, b2 = pmh->b0.x2f, b3 = pmh->b0.x3f;
  auto u0 = pmh->u0;
  auto phi = pmh->phicc0;
  const bool etg = pmh->use_etotgrav;
  DvceArray1D<Real> bt("star_beta", (nmb1 + 1)*nx3*nx2*nx1);
  // the field of amplitude 1/sqrt(beta), then scaled by sqrt(beta_min/beta) (beta goes
  // as 1/B^2): the smallest beta of the active cells is beta.  beta of a cell: the gas
  // energy without |B|^2/2 (added below)
  const Real a = 1.0/sqrt(beta);
  // dxedge x A on the x2 (along = 2) or x3 (along = 3) edge at x1 face i, x2 index j,
  // x3 index k (the face of the other tangential direction, the centre of its own)
  auto aedge = KOKKOS_LAMBDA(const int along, const int m, const int k, const int j,
                             const int i) {
    const Real r = x1f(m,i);
    const Real p = eos.Pressure(StarLogInterp(crho, rlo, dr, nf, r),
                                StarLogInterp(ceint, rlo, dr, nf, r));
    const Real w = 0.5*a*r*sqrt(2.0*p);
    if (!cs) {   // A_phi on the x3 edges at theta = x2f
      return (along == 3) ? dxe3(m,k,j,i)*w*sin(x2f(m,j)) : 0.0;
    }
    const auto &sz = size.d_view(m);
    const bool a2e = (along == 2);
    const Real xi = 0.25*M_PI*(a2e ? CellCenterX(j - js, nx2, sz.x2min, sz.x2max)
                                   : LeftEdgeX(j - js, nx2, sz.x2min, sz.x2max));
    const Real et = 0.25*M_PI*(a2e ? LeftEdgeX(k - ks, nx3, sz.x3min, sz.x3max)
                                   : CellCenterX(k - ks, nx3, sz.x3min, sz.x3max));
    Real q[3], e1[3], e2[3];
    cubed_sphere::PanelToCart(pnl(m), xi, et, q);
    cubed_sphere::PanelTangents(pnl(m), xi, et, e1, e2);
    const Real *t = (along == 2) ? e1 : e2;
    const Real tn = sqrt(t[0]*t[0] + t[1]*t[1] + t[2]*t[2]);
    return ((along == 2) ? dxe2(m,k,j,i) : dxe3(m,k,j,i))*w*(t[1]*q[0] - t[0]*q[1])/tn;
  };
  par_for("star_bfaces", DevExeSpace(), 0, nmb1, 0, n3, 0, n2, 0, n1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    if (k < n3 && j < n2) {
      b1(m,k,j,i) = (aedge(3, m, k, j+1, i) - aedge(3, m, k, j, i) -
                     aedge(2, m, k+1, j, i) + aedge(2, m, k, j, i))/a1(m,k,j,i);
    }
    if (k < n3 && i < n1) {
      const Real ar = a2(m,k,j,i);
      b2(m,k,j,i) = (ar > 0.0) ? -(aedge(3, m, k, j, i+1) - aedge(3, m, k, j, i))/ar
                               : 0.0;
    }
    if (j < n2 && i < n1) {
      b3(m,k,j,i) = (aedge(2, m, k, j, i+1) - aedge(2, m, k, j, i))/a3(m,k,j,i);
    }
  });
  Real bmin = 1.0e300;
  for (int pass = 0; pass < 2; ++pass) {
    bmin = 1.0e300;
    Kokkos::parallel_reduce("star_beta", Kokkos::MDRangePolicy<Kokkos::Rank<4>>(
                            DevExeSpace(), {0, 0, 0, 0}, {nmb1 + 1, nx3, nx2, nx1}),
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &mn) {
      const int kk = k + ks, jj = j + js, ii = i + is;
      const Real em = StarEmagCell(b1, b2, b3, cs, cc, sn, x1v, x1f, x2v, x2f, x3v, x3f,
                                   m, kk, jj, ii);
      const Real d = u0(m,IDN,kk,jj,ii);
      const Real ke = cs ? StarKeCs(u0(m,IM1,kk,jj,ii), u0(m,IM2,kk,jj,ii),
                                    u0(m,IM3,kk,jj,ii), d, cc(m,kk,jj))
                         : 0.5*(SQR(u0(m,IM1,kk,jj,ii)) + SQR(u0(m,IM2,kk,jj,ii)) +
                                SQR(u0(m,IM3,kk,jj,ii)))/d;
      const Real e = u0(m,IEN,kk,jj,ii) - ke - (etg ? d*phi(m,kk,jj,ii) : 0.0);
      const Real b = (em > 0.0) ? eos.Pressure(d, e)/em : 1.0e300;
      bt(((m*nx3 + k)*nx2 + j)*nx1 + i) = b;
      mn = fmin(mn, b);
    }, Kokkos::Min<Real>(bmin));
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, &bmin, 1, MPI_ATHENA_REAL, MPI_MIN, MPI_COMM_WORLD);
#endif
    if (pass == 1 || !(bmin < 1.0e300)) break;
    const Real sc = sqrt(bmin/beta);
    par_for("star_bsc", DevExeSpace(), 0, nmb1, 0, n3, 0, n2, 0, n1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      if (k < n3 && j < n2) b1(m,k,j,i) *= sc;
      if (k < n3 && i < n1) b2(m,k,j,i) *= sc;
      if (j < n2 && i < n1) b3(m,k,j,i) *= sc;
    });
  }
  par_for("star_bemag", DevExeSpace(), 0, nmb1, 0, n3-1, 0, n2-1, 0, n1-1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    u0(m,IEN,k,j,i) += StarEmagCell(b1, b2, b3, cs, cc, sn, x1v, x1f, x2v, x2f, x3v, x3f,
                                    m, k, j, i);
  });
  auto hb = Kokkos::create_mirror_view_and_copy(HostMemSpace(), bt);
  std::vector<Real> v(hb.data(), hb.data() + hb.extent(0));
  std::sort(v.begin(), v.end());
  if (global_variable::my_rank == 0 && !v.empty()) {
    std::cout << "star_vet: <mhd> seed field, smallest beta " << beta << ": beta of the "
              << "active cells min " << bmin << ", median (rank 0) " << v[v.size()/2]
              << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void StarN2Compute
//! \brief the IC column's convective growth rate on the radial cells of the
//! (single, full-length) x1 MeshBlock column, from the initial column as the IC kernel
//! lays it down (the cells star_bd_, star_be_ of star_ic_balance or of a seeded
//! star_ic_profile, else the fine column), once (star_n2_):
//!   T from the code EOS; P = p_gas + a T^4/3; Gamma_1 of gas + radiation from the first
//!   law, chi_rho = p_g chi_rho,g/P, chi_T = (p_g chi_T,g + 4 p_r)/P, rho T c_v = rho T
//!   c_v,g + 4 a T^4, Gamma_1 = chi_rho + P chi_T^2/(rho T c_v);  g = G m(r)/r^2 (the
//!   star_gm_column mass, else star_gm);  N^2 = g (dlnP/dr/Gamma_1 - dln rho/dr) by
//!   centred differences;  growth rate sigma = sqrt(max(-N^2, 0)), H_p = P/(rho g).
//! Domain: active cells with r <= r_int (tau = star_tau_int, the code's photosphere).
void StarN2Compute(MeshBlockPack *pmbp, const EOS_Data &eos, const Real ar) {
  StarN2Col &c2 = star_n2_;
  if (c2.done) return;
  Mesh *pm = pmbp->pmesh;
  auto &indcs = pm->mb_indcs;
  // (the global column, x1rows::Grid)
  const int is = indcs.is, ie = x1rows::Ie(pm);
  std::vector<Real> gf, gv;
  x1rows::Grid(pmbp, &gf, &gv);
  auto hrho = Kokkos::create_mirror_view_and_copy(HostMemSpace(), star_rho_);
  auto hein = Kokkos::create_mirror_view_and_copy(HostMemSpace(), star_eint_);
  const int nf = star_nf_;
  auto lint = [&](const decltype(hrho) &a, const Real r, const bool lg) {
    int i; Real w;
    StarProfIdx(r, star_rlo_, star_dr_, nf, i, w);
    return lg ? exp((1.0 - w)*log(a(i)) + w*log(a(i+1))) : (1.0 - w)*a(i) + w*a(i+1);
  };
  decltype(hrho) hbd, hbe, hgm;
  const bool cel = star_bd_.extent_int(0) > 0;
  if (cel) {
    hbd = Kokkos::create_mirror_view_and_copy(HostMemSpace(), star_bd_);
    hbe = Kokkos::create_mirror_view_and_copy(HostMemSpace(), star_be_);
  }
  if (star_gmc_) hgm = Kokkos::create_mirror_view_and_copy(HostMemSpace(), star_gmr_);
  const int n1 = ie + 2;
  std::vector<Real> &r = c2.r, &g1 = c2.g1, &gg = c2.gg, &pt = c2.pt, &dd = c2.dd,
                    &tt = c2.tt, &sg = c2.sg, &dm = c2.dm;
  r.assign(n1, 0.0); g1.assign(n1, 0.0); gg.assign(n1, 0.0); pt.assign(n1, 0.0);
  dd.assign(n1, 0.0); tt.assign(n1, 0.0); sg.assign(n1, 0.0); dm.assign(n1, 0.0);
  std::vector<Real> lp(n1), ld(n1);
  for (int i = is - 1; i <= ie + 1; ++i) {
    r[i] = gv[i];
    const Real d = cel ? hbd(i) : lint(hrho, r[i], true);
    const Real e = cel ? hbe(i) : lint(hein, r[i], true);
    const Real t = eos.Temperature(d, e);
    Real eg, pg, crg, ctg, cvg;
    eos.ThermoAt(d, t, eg, pg, crg, ctg, cvg);
    const Real pr = ar*SQR(SQR(t))/3.0, p = pg + pr;
    const Real chr = pg*crg/p, cht = (pg*ctg + 4.0*pr)/p;
    g1[i] = chr + p*cht*cht/(d*t*cvg + 12.0*pr);
    gg[i] = (star_gmc_ ? lint(hgm, r[i], false) : star_gm_)/SQR(r[i]);
    lp[i] = log(p);
    ld[i] = log(d);
    pt[i] = p;
    dd[i] = d;
    tt[i] = t;
    dm[i] = d*SQR(r[i])*(gf[i+1] - gf[i]);
  }
  c2.is = is;
  c2.iex = is - 1;   // last active cell inside r_int
  c2.smax = 0.0;
  c2.nu = 0;
  for (int i = is; i <= ie; ++i) {
    if (r[i] > star_rint_) break;
    c2.iex = i;
    const Real h = r[i+1] - r[i-1];
    const Real n2 = gg[i]*((lp[i+1] - lp[i-1])/h/g1[i] - (ld[i+1] - ld[i-1])/h);
    sg[i] = (n2 < 0.0) ? sqrt(-n2) : 0.0;
    if (sg[i] > c2.smax) {
      c2.smax = sg[i];
      c2.ipk = i;
    }
    if (sg[i] > 0.0) {
      if (c2.nu == 0) c2.iu0 = i;
      c2.iu1 = i;
      ++c2.nu;
    }
  }
  c2.done = true;
}

//----------------------------------------------------------------------------------------
//! \fn Real StarN2Median
//! \brief the mass-weighted (rho r^2 dr) median of 1/sigma over the cells
//! below r_int with N^2 < 0 (star_n2_), for mlt_ramp_time = auto.
Real StarN2Median(MeshBlockPack *pmbp, const EOS_Data &eos, const Real ar) {
  StarN2Compute(pmbp, eos, ar);
  StarN2Col &c2 = star_n2_;
  std::vector<std::pair<Real, Real>> q;
  Real mt = 0.0;
  for (int i = c2.is; i <= c2.iex; ++i) {
    if (c2.sg[i] > 0.0) {
      q.emplace_back(1.0/c2.sg[i], c2.dm[i]);
      mt += c2.dm[i];
    }
  }
  if (q.empty()) return 0.0;
  std::sort(q.begin(), q.end());
  Real acc = 0.0;
  c2.med = q.back().first;
  for (auto &p : q) {
    acc += p.second;
    if (acc >= 0.5*mt) {
      c2.med = p.first;
      break;
    }
  }
  return c2.med;
}

//----------------------------------------------------------------------------------------
//! \fn const StarSeed &StarSeedKeys
//! \brief the seed of a fresh start, read once (star_seed_): what the initial state lays
//! down is what the ramp of the frozen flux reckons with.
//! problem/star_seed_band = old: the seed exactly as the keys name it (star_seed default
//! 0 = no seed).  n2 (default; star_seed default 1e-3): every unstable layer of the
//! initial column with the waves that grow fastest in it (StarSeedLayers; nothing grows:
//! no seed); star_seed_rlo/rhi are then ignored, a named _lmin/_lmax overrides those of
//! all layers, star_seed_rad/_rng are used as named.  own: puts the cells the
//! band is taken from in the column's place first (a profile's).
const StarSeed &StarSeedKeys(ParameterInput *pin, Mesh *pm, const StarColumn &col,
                             const std::function<void()> &own) {
  StarSeed &s = star_seed_;
  if (s.done && !own) return s;
  s = StarSeed();
  s.done = true;
  MeshBlockPack *pmbp = pm->pmb_pack;
  const std::string sband = pin->GetOrAddString("problem","star_seed_band","n2");
  if (sband != "n2" && sband != "old") {
    StarFatal("star_seed_band must be n2 or old", __FILE__, __LINE__);
  }
  s.n2 = (sband == "n2");
  s.amp = pin->GetOrAddReal("problem","star_seed",s.n2 ? 1.0e-3 : 0.0);
  StarSeedBand bd;
  bd.rlo = pin->GetOrAddReal("problem","star_seed_rlo",star_rin_);
  bd.rhi = pin->GetOrAddReal("problem","star_seed_rhi",star_rint_);
  s.lay.assign(1, bd);
  if (s.n2 && s.amp != 0.0) {
    const Real n2pw = pin->GetOrAddReal("problem","star_seed_n2_ppw",8.0);
    if (!(n2pw >= 2.0)) StarFatal("star_seed_n2_ppw >= 2", __FILE__, __LINE__);
    if (own) own();
    s.lay = StarSeedLayers(pm, col, n2pw);
    if (s.lay.empty()) s.amp = 0.0;   // (said in the log)
  }
  s.nk = pin->GetOrAddInteger("problem","star_seed_nk",0);
  s.rad = pin->GetOrAddBoolean("problem","star_seed_rad",false);
  for (auto &b : s.lay) {
    if (s.n2 && pin->DoesParameterExist("problem","star_seed_lmin")) {
      b.lmin = pin->GetInteger("problem","star_seed_lmin");
    }
    if (s.n2 && pin->DoesParameterExist("problem","star_seed_lmax")) {
      b.lmax = pin->GetInteger("problem","star_seed_lmax");
    }
    if (s.n2 && s.amp != 0.0 && (b.lmin < 1 || b.lmax < b.lmin || !(b.rhi > b.rlo))) {
      StarFatal("star_seed_band = n2 needs 1 <= star_seed_lmin <= star_seed_lmax",
                __FILE__, __LINE__);
    }
  }
  return s;
}

}  // namespace star
