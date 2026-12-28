//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file star_vet_balance.cpp
//! \brief star_vet (piece): the discrete hydrostatic balance of the initial column.
//!
//!  called from: star_vet.cpp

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
  bool &tcol_read = col.tcol_read;
  auto &hd = col.hd, &he = col.he, &hF = col.hF,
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
  auto hp0 = Kokkos::create_mirror_view_and_copy(HostMemSpace(), ph->phi0->x1f);
  const std::vector<Real> cp0 = x1rows::Column(pmbp, n1m1 + 2,
      [&](const int m, const int i) {return hp0(m,k0,j0,i);});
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
  std::vector<Real> ps;   // (StarPushSlope of cpf: anew whenever a whole cpf is new)
  auto slopes = [&]() { ps = StarPushSlope(cp0, cpf, gx1f, gx1v); };
  auto walk = [&](const int i, const Real di, Real &pimh, Real &piph) {
    StarWalkFaceP(eos, wbo, bd, be, tc, cpc, cpf, gx1f, gx1v, ps, i, di, pimh, piph);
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
  // reference kt F/c of the column to O(dx^2) (~1e-4 rho g); in the two
  // edge cells it differs by -(rho k)' dx/4, some 7e-3 rho g in the wall cell.  So in the
  // WALL cells a_ref is set to the module's value and Phi_eff is rebuilt across them with
  // that acceleration (the ghosts' Phi_eff shifted with the wall face), so that the WB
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
  int ianc = ie;
  // problem/star_ic_balance_rmax [cm] (default none = the top ghost): the march starts
  // below this radius and the cells above keep the column state.  For a column that
  // ends in a constant density floor (make_ic_mlt_star.py --atm iso): the floor is not
  // hydrostatic, and anchored there the march would rescale the whole column
  if (pin->DoesParameterExist("problem","star_ic_balance_rmax")) {
    const Real rbm = pin->GetReal("problem","star_ic_balance_rmax");
    while (ianc > is && !(gx1v[ianc] < rbm)) --ianc;
  }
  // the inner ghosts: the column scaled to the edge cell (as StarBC), and (ghost) their
  // Phi_eff below the wall face with the edge cell's a_ref
  auto scaled = [&]() {
    for (int g=0; g<is; ++g) {
      bd[g] = dc[g]*bd[is]/dc[is];
      be[g] = ec[g]*be[is]/ec[is];
      tc[g] = eos.Temperature(bd[g], be[g]);
    }
  };
  auto ghost = [&]() {
    scaled();
    for (int g=is-1; g>=0; --g) {
      cpf[g] = cpf[g+1] - seg(car[is], gx1f[g], gx1f[g+1]);
      cpc[g] = cpf[g] + seg(car[is], gx1f[g], gx1v[g]);
    }
  };
  Real chw = 0.0;   // the last round's change of rho
  auto march = [&]() {
    // (repeated: the p/rho of a cell, which its neighbours' profiles take their slope
    // from, moves a little with its rho at fixed T where the gas ionises)
    Real ch = 1.0;
    slopes();
    for (int it=0; it<40 && ch > kStarWalkEnd; ++it) {
      ch = 0.0;
      rmax = 0.0;
      for (int i=ianc; i>=is; --i) {
        Real pl, pr;
        const Real d0 = bd[i];
        walk(i+1, bd[i+1], pl, pr);
        solve(i, pl);
        ch = std::max(ch, fabs(bd[i]/d0 - 1.0));
      }
      if (it == 0) scaled();
    }
    chw = ch;
    for (int it=0; it<8; ++it) {
      scaled();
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
  // problem/star_ic_aref_share = true: a_ref of cell i is the force the run's
  // write-back gives the balanced state (CellMomentumChange, h chi_c F_cell/c from
  // the cell F row; at steady state chi_c [A+ h+ F+ + A- h- F-]/(c V), h+- the
  // centroid-to-face widths), so the WB reference equals the applied radiation
  // force. false (default): the plain mean 1/2 (af_i + af_i+1), off by ~dln(chi)/4
  // per cell and, on the stretched x1 head, -3 % of the force (head gas falls in)
  const bool ash = pin->DoesParameterExist("problem","star_ic_aref_share") &&
      pin->GetBoolean("problem","star_ic_aref_share");
  auto vsh = [&](const int i) {   // (sp cell volume per unit solid angle)
    return (gx1f[i+1]*gx1f[i+1]*gx1f[i+1] - gx1f[i]*gx1f[i]*gx1f[i])/3.0;
  };
  if (sbt == "diffusion" || sbt == "newton") {
    const Real tau0 = pin->GetOrAddReal("problem","star_ic_balance_tau",3.0);
    DvceArray1D<Real> qd("star_qd", n1), qt("star_qt", n1), qk("star_qk", n1);
    auto hqd = Kokkos::create_mirror_view(qd);
    auto hqt = Kokkos::create_mirror_view(qt);
    radvet::VetOpacTab otk = pvet->otab;
    // (the run's faces hold the depth between the two centres (VetKirch) and
    // its cell row the mean of its two faces' factors (KdRow); the balance is that of
    // the same rows, or the star starts with a net push: fkd the x1 faces' factors, 1 at
    // the wall)
    std::vector<Real> fkd(n1 + 1, 1.0);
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
    // face x1f(i+1): the run's chi of an inner x1 face (rad_vet FaceChi: the half-cell
    // depths' sum over the centre distance, HcTauW) (one: with the face's factor of the
    // state as it is now; else fkd is, of many at once)
    auto chif = [&](const int i, const Real ki, const Real ku, const bool one = true) {
      const Real dl = gx1f[i+1] - gx1v[i], dr = gx1v[i+1] - gx1f[i+1];
      if (one) {StarKirch(pvet, eos, bd, tc, gx1f, gx1v, i + 1, i + 1, fkd);}
      return (bd[i]*ki*dl + bd[i+1]*ku*dr)/(dl + dr)*fkd[i+1];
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
      // anchor's rho and T free: the outward problem, which does not converge) | anchor
      // (the anchor is the column's, the wall free)
      const std::string bpin = pin->GetOrAddString("problem","star_ic_balance_pin","rho");
      const bool wpt = (bpin == "T"), wfr = (bpin == "anchor"), wal = (bpin == "wall");
      const int ia = ianc + 1, nc = ianc - is + 1, N = 2*nc + (wfr ? 0 : (wal ? 2 : 1));
      const Real ta0 = tc[ia], tw0 = tc[is];
      const std::vector<Real> dcol(bd), tcol(tc);
      // the face fluxes F_r of the column
      std::vector<Real> ffc(n1 + 1, 0.0);
      for (int i=is; i<=ia; ++i) ffc[i] = linF(gx1f[i]);
      auto thermo = [&](const int i) {
        Real p, cr, ct, cv;
        eos.ThermoAt(bd[i], tc[i], be[i], p, cr, ct, cv);
      };
      // problem/star_ic_balance_ghost = true (read only when named): the inner ghosts
      // (the column scaled to the edge cell, Phi_eff with the edge cell's a_ref) follow
      // every iterate: the wall cell's walk takes its dT/dPhi from the ghost, which, set
      // only after convergence, left the first face above the wall out of balance (1e-5
      // to 1e-4 g on the stretched head, 1e-9 at the other faces)
      const bool bgh = pin->DoesParameterExist("problem","star_ic_balance_ghost") &&
                       pin->GetBoolean("problem","star_ic_balance_ghost");
      auto resid = [&](const std::vector<Real> &x, std::vector<Real> &R) {
        for (int i=is; i<=ia; ++i) {
          if (i < ia || wal) bd[i] = exp(x[(i < ia) ? 2*(i-is) : N - 2]);
          tc[i] = (i < ia) ? exp(x[2*(i-is) + 1]) : (wfr ? ta0 : exp(x[N-1]));
          thermo(i);
        }
        auto hk = kap(is, ia);
        StarKirch(pvet, eos, bd, tc, gx1f, gx1v, is + 1, ianc + 1, fkd);
        for (int i=is; i<=ianc; ++i) af[i+1] = chif(i, hk(i), hk(i+1), false)*ffc[i+1]/cl;
        af[is] = bd[is]*hk(is)*ffc[is]/cl;
        for (int i=ianc; i>=is; --i) {
          if (ash) {
            const Real ap = gx1f[i+1]*gx1f[i+1], am = gx1f[i]*gx1f[i];
            car[i] = hk(i)*(ap*(gx1f[i+1] - gx1v[i])*ffc[i+1] +
                            am*(gx1v[i] - gx1f[i])*ffc[i])/(cl*vsh(i));
            car[i] *= 0.5*(fkd[i] + fkd[i+1]);
          } else {
            car[i] = 0.5*(af[i] + af[i+1])/bd[i];
          }
          cpf[i] = cpf[i+1] - seg(car[i], gx1f[i], gx1f[i+1]);
          cpc[i] = cpf[i] + seg(car[i], gx1f[i], gx1v[i]);
        }
        if (bgh) ghost();
        slopes();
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
      if (fabs(dta) > 0.05 && global_variable::my_rank == 0) {
        std::cout << "### WARNING star_vet: star_ic_balance_t = newton: anchor T shift "
                  << dta << " > 5 %" << std::endl;
      }
      for (int i=ia+1; i<n1; ++i) {tc[i] *= tc[ia]/ta0; thermo(i);}
      ghost();
    }
    // (stop on stagnation)
    for (; !newt && sw<2000 && chg > 1.0e-12 && nstag < 50; ++sw) {
      if (chg < 0.5*cbest) {cbest = chg; nstag = 0;} else {++nstag;}
      chg = 0.0;
      slopes();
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
            Real ai = ash ? ki*(gx1f[i+1]*gx1f[i+1]*(gx1f[i+1] - gx1v[i])*ff +
                                gx1f[i]*gx1f[i]*(gx1v[i] - gx1f[i])*linF(gx1f[i]))/
                           (cl*vsh(i)) : 0.5*(af[i] + af[i+1])/bd[i];
            if (ash) ai *= 0.5*(fkd[i] + fkd[i+1]);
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
      ghost();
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
      if (bd[i] > pvet->otab.dfl) ++nthin;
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
    std::vector<Real> fw(NW + 1, 1.0);   // (the faces' factors, 1 at the wall)
    if (NW > 0) {
      std::vector<Real> g(is + NW + 1, 1.0);
      StarKirch(pvet, eos, bd, tc, gx1f, gx1v, is + 1, is + NW, g);
      std::copy(g.begin() + is + 1, g.end(), fw.begin() + 1);
    }
    wchg = 0.0;
    for (int n=0; n<NW; ++n) {
      const int i = is + n;
      const Real rkc = bd[i]*hkk(n), rku = bd[i+1]*hkk(n+1);
      const Real rkl = (n == 0) ? rkc : 0.5*(rkc + bd[i-1]*hkk(n-1));
      const Real anew = ash ? hkk(n)*(gx1f[i+1]*gx1f[i+1]*(gx1f[i+1] - gx1v[i])*
                                      linF(gx1f[i+1]) + gx1f[i]*gx1f[i]*
                                      (gx1v[i] - gx1f[i])*linF(gx1f[i]))/(cl*vsh(i))*
                              0.5*(fw[n] + fw[n+1]) :
                        0.5*(rkl*fw[n]*linF(gx1f[i]) +
                             0.5*(rkc + rku)*fw[n+1]*linF(gx1f[i+1]))/(cl*bd[i]);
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
  StarWalkSettled("star_ic_balance", chw);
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
  if ((tcol_read || hlin) && global_variable::my_rank == 0) {   // diagnostic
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
