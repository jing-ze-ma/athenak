//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file star_vet_bc.cpp
//! \brief star_vet (piece): the x1 boundaries -- keys, wall fluxes, ghosts.

#include "pgen/star_vet.hpp"

namespace star {

//----------------------------------------------------------------------------------------
//! \fn void StarBcKeys()
//! \brief problem/star_bc_inner: wall (default: closed, star_wall_closed) | inflow:
//! the ghosts hold the (balanced) initial column at fixed rho and eint, UNSCALED, with
//! v_r copied from the first active cell (zero gradient), so mass may enter or leave;
//! no wall-face correction.  problem/star_bc_outer: outflow (default on a fresh start
//! with <rad_vet>, PgenEarlyDefaults; star_vet.hpp star_bout_) | noinflow (the code
//! default; a restart file without the key keeps it) | hse: the ghosts are the edge
//! cell walked outward in hydrostatic balance with the effective gravity of the code's
//! own forces (see StarBC), T held (or continued along the interior's dT/dPhi_eff with
//! star_bc_hse_tgrad), v_r copied where it points out and zero where it points in, v_t
//! copied (box_convection bc_mode_top 4).

void StarBcKeys(ParameterInput *pin, Mesh *pm, const bool restart, StarColumn &col) {
  MeshBlockPack *pmbp = pm->pmb_pack;
  const bool smhd = (pmbp->pmhd != nullptr);
  auto &indcs = pm->mb_indcs;
  const int ng = indcs.ng;
  auto &eos = col.eos;
  const std::string bi = pin->GetOrAddString("problem","star_bc_inner","wall");
  // problem/star_bc_names = 2 (recorded): the names above.  A restart file without it
  // holds the old names: its stored copy is today's outflow (NOTE); its stored outflow
  // was the removed rho ~ r^-2 wind ghosts (FATAL unless a value is named)
  const bool oldn = global_variable::restart_run &&
                    !pin->DoesParameterExist("problem","star_bc_names");
  pin->GetOrAddInteger("problem","star_bc_names",2);
  std::string bo = pin->GetOrAddString("problem","star_bc_outer","noinflow");
  bool stored = false;
  for (auto &b : pin->block) {
    if (b.block_name == "problem") stored = (b.GetPtrToLine("star_bc_outer")->origin ==
                                             ParameterInput::kOriginRestart);
  }
  if (bo == "copy") {   // (named, aliased or stored: the old name)
    bo = pin->SetString("problem","star_bc_outer","outflow");
    if (global_variable::my_rank == 0) {
      std::cout << "### NOTE: <problem>/star_bc_outer = copy is the old name of outflow: "
                << "runs outflow" << std::endl;
    }
  } else if (oldn && stored && bo == "outflow") {
    StarFatal("problem/star_bc_outer = outflow in this restart file is the old wind "
              "boundary (rho ~ r^-2 ghosts), which was removed: name problem/"
              "star_bc_outer = outflow on the command line to continue with the "
              "outflow (edge-copy) boundary", __FILE__, __LINE__);
  }
  if ((bi != "wall" && bi != "inflow" && bi != "zerocontact") ||
      (bo != "noinflow" && bo != "outflow" && bo != "hse")) {
    StarFatal("problem/star_bc_inner must be wall|inflow|zerocontact, star_bc_outer "
              "noinflow|outflow|hse (copy = outflow; the wind form was "
              "removed)", __FILE__, __LINE__);
  }
  star_binf_ = (bi == "inflow");
  star_bzc_ = (bi == "zerocontact");
  star_bhse_ = (bo == "hse");
  star_bout_ = (bo == "outflow");
  if (pin->DoesParameterExist("problem","star_bc_outer_r2")) {
    star_bcr2_ = pin->GetBoolean("problem","star_bc_outer_r2");
    if (star_bcr2_ && !star_bout_) {
      StarFatal("problem/star_bc_outer_r2 = true needs star_bc_outer = outflow",
                __FILE__, __LINE__);
    }
  }
  if (star_bzc_) {
    // the root find replays the plain (non-WB) spherical-polar
    // PLM (Hydro::PLM_nonuniform) and the ideal-gas HLLC contact speed
    auto *phy = pmbp->phydro;
    if (smhd || phy->use_wellbalance_dynamic ||
        phy->rsolver_method != Hydro_RSolver::hllc ||
        !pm->use_spherical_polar || eos.IsGeneral() || star_bal_ ||
        indcs.nx1 < 2 || ng < 2) {
      StarFatal("problem/star_bc_inner = zerocontact needs spherical polar, an ideal "
                "gas, <hydro>/rsolver = hllc, no well-balanced scheme, "
                "star_ic_balance = false, nx1 >= 2 and nghost >= 2",
                __FILE__, __LINE__);
    }
  }
  if (pin->DoesParameterExist("problem","star_bc_linhao") &&
      pin->GetBoolean("problem","star_bc_linhao")) {
    StarFatal("problem/star_bc_linhao was removed with the old solver",
              __FILE__, __LINE__);
  }
  if (star_bhse_) {
    star_bhse_gmax_ = pin->GetOrAddReal("problem","star_bc_hse_gmax",0.9);
    star_bhse_tg_ = pin->GetOrAddBoolean("problem","star_bc_hse_tgrad",false);
    std::string hf;
    if (restart && !pin->DoesParameterExist("problem","star_bc_hse_flux")) {
      hf = "cell";
      pin->SetString("problem","star_bc_hse_flux",hf);
      if (global_variable::my_rank == 0) {
        std::cout << "### star_vet: restart input has no problem/star_bc_hse_flux; "
                  << "keeping the old cell-flux Gamma (star_bc_hse_flux = cell)"
                  << std::endl;
      }
    } else {
      hf = pin->GetOrAddString("problem","star_bc_hse_flux","face");
    }
    if (hf != "face" && hf != "cell") {
      StarFatal("problem/star_bc_hse_flux must be face|cell", __FILE__, __LINE__);
    }
    star_bhse_face_ = (hf == "face");
    if (star_bhse_face_ && (pmbp->pradvet == nullptr ||
                            pmbp->pradvet->f0x1.extent_int(0) == 0)) {
      StarFatal("problem/star_bc_hse_flux = face needs the implicit rad_vet transport "
                "(face fluxes f0x1); use cell", __FILE__, __LINE__);
    }
    if (!(star_bhse_gmax_ >= 0.0 && star_bhse_gmax_ < 1.0)) {
      StarFatal("problem/star_bc_hse_gmax must be in [0,1)", __FILE__, __LINE__);
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void StarWallFlux()
//! \brief star_wall_zero_flux (user_hydro_flux_func): the scaled-profile ghosts are not a
//! mirror image of the edge cell, so the Riemann flux through a "closed" x1 wall carries
//! mass.  The inner wall's fluxes are set to 0, the pressure (IM1) flux stays; the outer
//! face keeps OUTFLOW and is closed only where its mass flux is inflow or exactly 0 here.
//! Before the update: the source terms and am_transport see that flux (L_z exact), as do
//! the scalars.  dfloor_flux_limit runs later (Hydro::RKUpdate): a top face that it makes
//! massless (th = 0) it closes by the same rule (DflFace: all but IM1 set to 0).

void StarWallFlux(Mesh *pm) {
  MeshBlockPack *pmbp = pm->pmb_pack;
  auto &indcs = pm->mb_indcs;
  const int is = indcs.is, ie = indcs.ie;
  auto flx1 = radvet::FluidRef::Get(pmbp).uflx->x1f;
  auto w0 = radvet::FluidRef::Get(pmbp).w0;
  const int nv = flx1.extent_int(1);
  auto &mbbcs = pmbp->pmb->mb_bcs;
  const bool binf = star_binf_;
  auto mn = star_min_;
  par_for("star_wallflux", DevExeSpace(), 0, pmbp->nmb_thispack - 1, indcs.ks, indcs.ke,
          indcs.js, indcs.je,
  KOKKOS_LAMBDA(const int m, const int k, const int j) {
    const bool z[2] = {
      !binf && mbbcs.d_view(m, BoundaryFace::inner_x1) == BoundaryFlag::user,
      mbbcs.d_view(m, BoundaryFace::outer_x1) == BoundaryFlag::user &&
      !(flx1(m,IDN,k,j,ie+1) > 0.0)};
    mn(m,k,j) = z[1] ? flx1(m,IDN,k,j,ie+1) : 0.0;   // (Min_top)
    for (int s = 0; s < 2; ++s) {   // (IM1 keeps the pressure: less F_rho u_f, u_f =
      const int f = s ? ie + 1 : is;   // F_rho/rho_d of the donor, as DflFace closes one)
      const Real q = flx1(m,IDN,k,j,f);
      if (z[s] && q != 0.0) flx1(m,IM1,k,j,f) -= q*q/w0(m,IDN,k,j,(q > 0.0) ? f - 1 : f);
    }
    for (int n = 0; n < nv; ++n) {
      if (n == IM1) continue;
      if (z[0]) flx1(m,n,k,j,is) = 0.0;
      if (z[1]) flx1(m,n,k,j,ie+1) = 0.0;
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn Real StarZcAm()
//! \brief star_bc_inner = zerocontact: the HLLC contact speed S_M at the inner wall face
//! for a trial v_r = vg of the first ghost (index is-1), exactly as the x1 sweep forms
//! it: the plain spherical-polar PLM (Hydro::PLM_nonuniform, Mignone 2014) of the left
//! state from cells (is-2, is-1, is) and of the right state from (is-1, is, is+1), then
//! hllc_hyd.hpp steps 2-5 (ideal gas).  dl/el, dr/er: the reconstructed density and
//! internal energy (independent of vg); v2g: v_r of the second ghost (0); va, vb: v_r of
//! the cells is, is+1; cl* / cr*: the PLM grid factors (dxL, dxR, dxLh, dxRh) of the
//! cells is-1 and is.

KOKKOS_INLINE_FUNCTION
Real StarZcAm(const EOS_Data &eos, const Real vg, const Real v2g, const Real va,
              const Real vb, const Real dl, const Real el, const Real dr, const Real er,
              const Real *cl4, const Real *cr4) {
  Real vl, vr, dum;
  hydro::Hydro::PLM_nonuniform(v2g, vg, va, cl4[0], cl4[1], cl4[2], cl4[3], vl, dum);
  hydro::Hydro::PLM_nonuniform(vg, va, vb, cr4[0], cr4[1], cr4[2], cr4[3], dum, vr);
  const Real g = eos.gamma, alpha = (g + 1.0)/(2.0*g);
  const Real pl = eos.IdealGasPressure(el), pr = eos.IdealGasPressure(er);
  const Real qa = eos.SoundSpeedFromP(dl, pl, g);
  const Real qb = eos.SoundSpeedFromP(dr, pr, g);
  const Real qc = 0.25*(dl + dr)*(qa + qb);
  const Real pm = 0.5*(pl + pr + (vl - vr)*qc);
  const Real ql = (pm <= pl) ? 1.0 : sqrt(1.0 + alpha*((pm/pl) - 1.0));
  const Real qr = (pm <= pr) ? 1.0 : sqrt(1.0 + alpha*((pm/pr) - 1.0));
  const Real al = vl - qa*ql;
  const Real ar = vr + qb*qr;
  const Real vxl = vl - al, vxr = vr - ar;
  const Real tl = pl + vxl*dl*vl, tr = pr + vxr*dr*vr;
  const Real ml = dl*vxl, mr = -(dr*vxr);
  return (tl - tr)/(ml + mr);
}

//----------------------------------------------------------------------------------------
//! \fn void StarBC()
//! \brief x1 ghosts carrying the scaled initial profile (rho and eint scaled by the ratio
//! of the adjacent active cell to its own initial value), the radial velocity mirrored
//! (wall) or, at the outer edge where it points outward, copied (noinflow).  VET ghosts
//! by VetFillGhost (the implicit solve imposes its own face BCs).

void StarBC(Mesh *pm) {
  MeshBlockPack *pmbp = pm->pmb_pack;
  auto &indcs = pm->mb_indcs;
  const int ng = indcs.ng;
  const int is = indcs.is, ie = indcs.ie;
  const int n2m1 = (indcs.nx2 > 1) ? (indcs.nx2 + 2*ng - 1) : 0;
  const int n3m1 = (indcs.nx3 > 1) ? (indcs.nx3 + 2*ng - 1) : 0;
  const int nmb1 = pmbp->nmb_thispack - 1;
  auto &mbbcs = pmbp->pmb->mb_bcs;
  auto &x1v = pmbp->pcoord->x1v;
  radvet::FluidRef fl = radvet::FluidRef::Get(pmbp);
  auto *ph = &fl;
  auto uh = ph->u0;
  auto phicc = ph->phicc0;
  auto crho = star_rho_, ceint = star_eint_;
  const Real rlo = star_rlo_, dr = star_dr_;
  const int nf = star_nf_;
  const bool bal = star_bal_;
  auto cbd = star_bd_, cbe = star_be_;
  auto x1r = star_x1r_;
  const int nx1b = indcs.nx1;
  const bool binf = star_binf_;
  const bool bhse = star_bhse_, bhtg = star_bhse_tg_;
  auto ur = pmbp->pradvet->u0;
  const Real cl = pmbp->pradvet->c_light;
  const Real efl = pmbp->pradvet->e_floor;
  // star_bc_outer = hse
  auto eos = ph->peos->eos_data;
  auto pwc = ph->phicc_wb;
  auto aref = pmbp->pradvet->arad_ref;
  auto opac = pmbp->pradvet->opac;
  const bool haveop = (opac.extent_int(0) > 0);
  const Real gm = star_gm_, gmax = star_bhse_gmax_;
  const bool gmc = star_gmc_;
  auto cgm = star_gmr_;
  const Real dfl = eos.dfloor;
  const bool bhfc = bhse && star_bhse_face_;
  auto ff1 = pmbp->pradvet->f0x1;
  // star_bc_inner = zerocontact, star_bc_outer = outflow
  const bool bzc = star_bzc_, bout = star_bout_;
  const bool bcr2 = star_bcr2_;
  auto &x1fb = pmbp->pcoord->xx1f;
  const bool hcsb = pm->use_cubed_sphere;   // metric KE (StarKeCs)
  auto hcclb = pmbp->pcoord->cos_cell;
  auto hsnb = pmbp->pcoord->sin_cell;
  // problem/star_bc_inner_table (star_bc_inner = inflow): the table's rho,
  // T (code units) and v_r at r_in at the BC time
  const bool itab = stardrive::InflowOn();
  Real tbd = 0.0, tbt = 0.0, tbv = 0.0;
  if (itab) {stardrive::InflowAt(pm, &tbd, &tbt, &tbv);}
  const Real tbd0 = star_drv_d0_, tbe0 = star_drv_e0_, tbr2 = SQR(star_rin_);
  // <mhd>: the x1 ghost faces of B at the user faces, before the ghost energies (which
  // carry their |B|^2/2): B_r r^2 and the tangential faces continued from the edge
  mhd::MHD *pmh = pmbp->pmhd;
  const bool mh = (pmh != nullptr);
  auto bb1 = mh ? pmh->b0.x1f : phicc, bb2 = mh ? pmh->b0.x2f : phicc;
  auto bb3 = mh ? pmh->b0.x3f : phicc;
  auto &x2v = pmbp->pcoord->x2v, &x3v = pmbp->pcoord->x3v;
  auto &x2fb = pmbp->pcoord->xx2f, &x3fb = pmbp->pcoord->xx3f;
  if (mh) {
    par_for("star_bc_b", DevExeSpace(), 0, nmb1, 0, n3m1 + 1, 0, n2m1 + 1,
    KOKKOS_LAMBDA(const int m, const int k, const int j) {
      const bool kc = (k <= n3m1), jc = (j <= n2m1);
      if (mbbcs.d_view(m, BoundaryFace::inner_x1) == BoundaryFlag::user) {
        for (int g=1; g<=ng; ++g) {
          const int i = is - g;
          if (kc && jc) bb1(m,k,j,i) = bb1(m,k,j,is)*SQR(x1fb(m,is)/x1fb(m,i));
          if (kc) bb2(m,k,j,i) = bb2(m,k,j,is);
          if (jc) bb3(m,k,j,i) = bb3(m,k,j,is);
        }
      }
      if (mbbcs.d_view(m, BoundaryFace::outer_x1) == BoundaryFlag::user) {
        for (int g=1; g<=ng; ++g) {
          const int i = ie + g;
          if (kc && jc) bb1(m,k,j,i+1) = bb1(m,k,j,ie+1)*SQR(x1fb(m,ie+1)/x1fb(m,i+1));
          if (kc) bb2(m,k,j,i) = bb2(m,k,j,ie);
          if (jc) bb3(m,k,j,i) = bb3(m,k,j,ie);
        }
      }
    });
  }
  par_for("star_bc", DevExeSpace(), 0, nmb1, 0, n3m1, 0, n2m1,
  KOKKOS_LAMBDA(const int m, const int k, const int j) {
    auto emc = [&](const int ii) {
      return mh ? StarEmagCell(bb1, bb2, bb3, hcsb, hcclb, hsnb, x1v, x1fb, x2v, x2fb,
                               x3v, x3fb, m, k, j, ii) : 0.0;
    };
    // a ghost's kinetic energy (cubed sphere: v2, v3 = m/rho are covariant, StarKeCs)
    auto keg = [&](const Real dg, const Real v1, const Real v2, const Real v3) {
      return hcsb ? StarKeCs(dg*v1, dg*v2, dg*v3, dg, hcclb(m,k,j))
                  : 0.5*dg*(v1*v1 + v2*v2 + v3*v3);
    };
    for (int side=0; side<2; ++side) {
      const bool lo = (side == 0);
      if (mbbcs.d_view(m, lo ? BoundaryFace::inner_x1 : BoundaryFace::outer_x1)
          != BoundaryFlag::user) continue;
      const int ia = lo ? is : ie, o = nx1b*x1r(m);   // (o: the global column)
      const Real da = uh(m,IDN,k,j,ia);
      const Real kea = hcsb ? StarKeCs(uh(m,IM1,k,j,ia), uh(m,IM2,k,j,ia),
                                       uh(m,IM3,k,j,ia), da, hcclb(m,k,j))
                            : 0.5*(SQR(uh(m,IM1,k,j,ia)) + SQR(uh(m,IM2,k,j,ia))
                            + SQR(uh(m,IM3,k,j,ia)))/da;
      const Real ea = uh(m,IEN,k,j,ia) - kea - da*phicc(m,k,j,ia) - emc(ia);
      const bool inflo = lo && binf;
      if (lo && bzc) {
        // ZERO-CONTACT INNER WALL (Ma, Bildsten & Jiang 2026, sect. 2.2.3).  All inner
        // ghosts hold the UNSCALED initial column (rho, eint at their radii) and v = 0,
        // except the first ghost (is-1): its v_r is the root vg of the HLLC contact speed
        // S_M(vg) = 0 at the wall face, with the left/right states the x1 sweep will
        // reconstruct (plain PLM, StarZcAm), v_t = 0 there.  S_M = 0 makes the HLLC mass,
        // transverse-momentum and energy fluxes vanish; the momentum flux is p*.
        // S_M increases with vg; bracketed Illinois iteration; no bracket -> mirror v.
        const int g0 = is - 1, g1 = is - 2, ib = is + 1;
        const Real d0 = StarLogInterp(crho, rlo, dr, nf, x1v(m,g0));
        const Real e0 = StarLogInterp(ceint, rlo, dr, nf, x1v(m,g0));
        const Real d1 = StarLogInterp(crho, rlo, dr, nf, x1v(m,g1));
        const Real e1 = StarLogInterp(ceint, rlo, dr, nf, x1v(m,g1));
        const Real db = uh(m,IDN,k,j,ib);
        const Real vb = uh(m,IM1,k,j,ib)/db;
        const Real eb = uh(m,IEN,k,j,ib) - 0.5*(SQR(uh(m,IM1,k,j,ib))
                        + SQR(uh(m,IM2,k,j,ib)) + SQR(uh(m,IM3,k,j,ib)))/db
                        - db*phicc(m,k,j,ib);
        const Real va = uh(m,IM1,k,j,is)/da;
        Real cl4[4], cr4[4];
        cl4[0] = x1v(m,g0) - x1v(m,g1);
        cl4[1] = x1v(m,is) - x1v(m,g0);
        cl4[2] = x1v(m,g0) - x1fb(m,g0);
        cl4[3] = x1fb(m,is) - x1v(m,g0);
        cr4[0] = x1v(m,is) - x1v(m,g0);
        cr4[1] = x1v(m,ib) - x1v(m,is);
        cr4[2] = x1v(m,is) - x1fb(m,is);
        cr4[3] = x1fb(m,ib) - x1v(m,is);
        Real dlf, elf, drf, erf, dum;
        hydro::Hydro::PLM_nonuniform(d1, d0, da, cl4[0], cl4[1], cl4[2], cl4[3],
                                     dlf, dum);
        hydro::Hydro::PLM_nonuniform(e1, e0, ea, cl4[0], cl4[1], cl4[2], cl4[3],
                                     elf, dum);
        hydro::Hydro::PLM_nonuniform(d0, da, db, cr4[0], cr4[1], cr4[2], cr4[3],
                                     dum, drf);
        hydro::Hydro::PLM_nonuniform(e0, ea, eb, cr4[0], cr4[1], cr4[2], cr4[3],
                                     dum, erf);
        const Real csa = sqrt(eos.gamma*eos.IdealGasPressure(ea)/da);
        Real w = 2.0*(csa + fabs(va) + fabs(vb));
        Real xa = -w, xb = w;
        Real fa = StarZcAm(eos, xa, 0.0, va, vb, dlf, elf, drf, erf, cl4, cr4);
        Real fb = StarZcAm(eos, xb, 0.0, va, vb, dlf, elf, drf, erf, cl4, cr4);
        for (int it=0; it<30 && !(fa < 0.0 && fb > 0.0); ++it) {
          w *= 2.0;
          if (!(fa < 0.0)) {
            xa = -w;
            fa = StarZcAm(eos, xa, 0.0, va, vb, dlf, elf, drf, erf, cl4, cr4);
          }
          if (!(fb > 0.0)) {
            xb = w;
            fb = StarZcAm(eos, xb, 0.0, va, vb, dlf, elf, drf, erf, cl4, cr4);
          }
        }
        Real vg = -va;
        if (fa < 0.0 && fb > 0.0) {
          // Illinois (modified regula falsi), stopped at |S_M| <= 1e-14 c_s
          const Real ftol = 1.0e-14*csa;
          int side = 0;
          Real xc = xa, fc = fa;
          for (int it=0; it<100; ++it) {
            xc = (xa*fb - xb*fa)/(fb - fa);
            fc = StarZcAm(eos, xc, 0.0, va, vb, dlf, elf, drf, erf, cl4, cr4);
            if (fabs(fc) <= ftol || !(xb - xa > 1.0e-15*w)) break;
            if (fc < 0.0) {
              xa = xc;
              fa = fc;
              if (side == -1) fb *= 0.5;
              side = -1;
            } else {
              xb = xc;
              fb = fc;
              if (side == 1) fa *= 0.5;
              side = 1;
            }
          }
          vg = xc;
        }
        for (int g=0; g<ng; ++g) {
          const int ig = is - 1 - g;
          const Real rg = x1v(m,ig);
          const Real dg = (g == 0) ? d0 : ((g == 1) ? d1 :
                                           StarLogInterp(crho, rlo, dr, nf, rg));
          const Real eg = (g == 0) ? e0 : ((g == 1) ? e1 :
                                           StarLogInterp(ceint, rlo, dr, nf, rg));
          const Real v1 = (g == 0) ? vg : 0.0;
          uh(m,IDN,k,j,ig) = dg;
          uh(m,IM1,k,j,ig) = dg*v1;
          uh(m,IM2,k,j,ig) = 0.0;
          uh(m,IM3,k,j,ig) = 0.0;
          uh(m,IEN,k,j,ig) = eg + 0.5*dg*v1*v1 + dg*phicc(m,k,j,ig) + emc(ig);
          radvet::VetFillGhost(ur, m, k, j, ig, k, j, ia, 1, 0, -1.0, cl, efl);
        }
        continue;
      }
      if (!lo && bout) {
        // Ma+2026 OUTFLOW TOP: rho, eint and v_t of the edge cell copied into every
        // ghost, v_r copied where it points out and 0 where it points in
        const Real v1e = uh(m,IM1,k,j,ia)/da;
        Real v1 = (v1e > 0.0) ? v1e : 0.0;
        const Real v2 = uh(m,IM2,k,j,ia)/da;
        const Real v3 = uh(m,IM3,k,j,ia)/da;
        // star_bc_outer_r2: its branch test is v_r < 0 (v_r = 0 -> outflow)
        const bool r2o = bcr2 && !(v1e < 0.0);
        if (bcr2) v1 = r2o ? v1e : 0.0;
        Real dg = da;
        for (int g=0; g<ng; ++g) {
          const int ig = ie + 1 + g;
          if (r2o) dg *= SQR(x1v(m,ig-1)/x1v(m,ig));
          uh(m,IDN,k,j,ig) = dg;
          uh(m,IM1,k,j,ig) = dg*v1;
          uh(m,IM2,k,j,ig) = dg*v2;
          uh(m,IM3,k,j,ig) = dg*v3;
          uh(m,IEN,k,j,ig) = ea + keg(dg, v1, v2, v3) + dg*phicc(m,k,j,ig) +
                             emc(ig);
          radvet::VetFillGhost(ur, m, k, j, ig, k, j, ia, 1, 2, 1.0, cl, efl);
        }
        continue;
      }
      if (!lo && bhse) {
        // THE HYDROSTATIC TOP (star_bc_outer = hse).  Every ghost layer continues the
        // LAST ACTIVE cell a = ie (box_convection bc_mode_top 4, ported): with the WB
        // pair's effective potential Phi_eff (gravity minus the reference radiation force
        // a_ref of the column, what the x1 well-balanced stencil walks along) plus the
        // RESIDUAL radiation force the VET module applies on top of it,
        //   a_rad = opac_T F_1/(c rho) of cell a  (the code's own force; the reference
        //           a_ref when the opacity is not yet filled, i.e. on the first step),
        //           F_1 per star_bc_hse_flux: face (default) = 0.5 (f0x1(ie) +
        //           f0x1(ie+1)), the comoving flux the transport carries and the gas
        //           force uses; cell = the clipped lab-frame cell F1 (old; noisy, ~0.76
        //           of the face flux in the 3-D BSG top where |F| = cE clips)
        //   Gamma = a_rad/g(r_a) clamped to [0, star_bc_hse_gmax], scaled ~ r^-2,
        // the ghost is the cell walked by dPhi = Phi_eff(r_g) - Phi_eff(r_a)
        //   - (Gamma g_a - a_ref(a)) r_a^2 (1/r_a - 1/r_g)
        // with the WB closure (utils/wb_background.hpp WBAdvance): ISOTHERMAL (T_g = T_a,
        // exact for the ideal gas: rho_g = rho_a exp(-dPhi rho_a/p_a)) or, with
        // star_bc_hse_tgrad, polytropic along the interior's one-sided dT/dPhi_eff.  So
        // the total effective gravity over the ghosts is g (1 - Gamma), and with
        // a_rad = a_ref the ghost IS the WB background of the edge cell: the top-face
        // Riemann problem then carries no hydrostatic residual (no one-signed mass flux).
        // Not finite / not positive -> copy of the edge cell; floors after.
        const int ia1 = ie - 1;
        const Real ta = eos.Temperature(da, ea);
        const Real ra = x1v(m,ia);
        const Real ga = gmc ? StarLinInterp(cgm, rlo, dr, nf, ra)/SQR(ra) : gm/SQR(ra);
        const Real ar0 = aref(m,k,j,ia);
        Real arad = ar0;
        if (haveop && opac(m,radvet::VET_OP_T,k,j,ia) > 0.0) {
          // face (star_bc_hse_flux): the comoving radial flux the transport carries, the
          // mean of the cell's two x1 faces = the unclipped cell F1 minus its lab-frame
          // (v + v.D) E; cell: the clipped lab-frame cell F1 (old)
          const Real f1 = bhfc ? 0.5*(ff1(m,k,j,ia) + ff1(m,k,j,ia+1))
                               : ur(m,radvet::VET_F1,k,j,ia);
          arad = opac(m,radvet::VET_OP_T,k,j,ia)*f1/(cl*da);
        }
        Real gam = arad/ga;
        gam = (gam < 0.0) ? 0.0 : ((gam > gmax) ? gmax : gam);
        const Real dres = gam*ga - ar0;
        Real dltdphi = 0.0;
        if (bhtg) {
          const Real d1 = uh(m,IDN,k,j,ia1);
          const Real e1 = uh(m,IEN,k,j,ia1) - (hcsb ? StarKeCs(uh(m,IM1,k,j,ia1),
                          uh(m,IM2,k,j,ia1), uh(m,IM3,k,j,ia1), d1, hcclb(m,k,j))
                          : 0.5*(SQR(uh(m,IM1,k,j,ia1))
                          + SQR(uh(m,IM2,k,j,ia1)) + SQR(uh(m,IM3,k,j,ia1)))/d1)
                          - d1*phicc(m,k,j,ia1) - emc(ia1);
          const Real dph1 = pwc(m,k,j,ia) - pwc(m,k,j,ia1);
          if (dph1 != 0.0) dltdphi = (ta - eos.Temperature(d1, e1, ta))/dph1;
        }
        const Real v1e = uh(m,IM1,k,j,ia)/da;
        const Real v1 = (v1e > 0.0) ? v1e : 0.0;
        const Real v2 = uh(m,IM2,k,j,ia)/da;
        const Real v3 = uh(m,IM3,k,j,ia)/da;
        for (int g=0; g<ng; ++g) {
          const int ig = ie + 1 + g;
          const Real rg = x1v(m,ig);
          const Real dphi = (pwc(m,k,j,ig) - pwc(m,k,j,ia))
                            - dres*SQR(ra)*(1.0/ra - 1.0/rg);
          Real dg = da, eg = ea, tg = ta;
          WBAdvance(eos, bhtg ? 3 : 1, da, ea, dphi, dg, eg, tg, ta, dltdphi, ta, ta);
          if (!(Kokkos::isfinite(dg) && (dg > 0.0) && Kokkos::isfinite(eg)
                && (eg > 0.0))) {
            dg = da;
            eg = ea;
          }
          if (dg < dfl) {
            eg *= dfl/dg;
            dg = dfl;
          }
          uh(m,IDN,k,j,ig) = dg;
          uh(m,IM1,k,j,ig) = dg*v1;
          uh(m,IM2,k,j,ig) = dg*v2;
          uh(m,IM3,k,j,ig) = dg*v3;
          uh(m,IEN,k,j,ig) = eg + keg(dg, v1, v2, v3) + dg*phicc(m,k,j,ig) +
                             emc(ig);
          radvet::VetFillGhost(ur, m, k, j, ig, k, j, ia, 1, 2, 1.0, cl, efl);
        }
        continue;
      }
      if (inflo && itab) {
        // the initial column's shape scaled to the table's (rho,
        // e(rho, T)) at r_in; v_r carries the table's mass flux rho v r^2 through every
        // ghost; v_t = 0 (non-rotating interior)
        Real tbe, tbp, tcr, tct, tcv;
        eos.ThermoAt(tbd, tbt, tbe, tbp, tcr, tct, tcv);
        const Real sdt = tbd/tbd0, set = tbe/tbe0;
        for (int g=0; g<ng; ++g) {
          const int ig = is - 1 - g;
          const Real rg = x1v(m,ig);
          const Real dg = sdt*StarLogInterp(crho, rlo, dr, nf, rg);
          const Real eg = set*StarLogInterp(ceint, rlo, dr, nf, rg);
          const Real v1 = tbv*tbr2*tbd/(SQR(rg)*dg);
          uh(m,IDN,k,j,ig) = dg;
          uh(m,IM1,k,j,ig) = dg*v1;
          uh(m,IM2,k,j,ig) = 0.0;
          uh(m,IM3,k,j,ig) = 0.0;
          uh(m,IEN,k,j,ig) = eg + 0.5*dg*v1*v1 + dg*phicc(m,k,j,ig) + emc(ig);
          radvet::VetFillGhost(ur, m, k, j, ig, k, j, ia, 1, 0, -1.0, cl, efl);
        }
        continue;
      }
      const Real sd = inflo ? 1.0 :
        da/(bal ? cbd(ia + o) : StarLogInterp(crho, rlo, dr, nf, x1v(m,ia)));
      const Real se = inflo ? 1.0 :
        ea/(bal ? cbe(ia + o) : StarLogInterp(ceint, rlo, dr, nf, x1v(m,ia)));
      for (int g=0; g<ng; ++g) {
        const int ig = lo ? (is - 1 - g) : (ie + 1 + g);
        const int im = lo ? (is + g) : (ie - g);        // the mirror cell
        const Real rg = x1v(m,ig);
        const Real dg = sd*(bal ? cbd(ig + o) : StarLogInterp(crho, rlo, dr, nf, rg));
        const Real eg = se*(bal ? cbe(ig + o) : StarLogInterp(ceint, rlo, dr, nf, rg));
        const Real dm = uh(m,IDN,k,j,im);
        // wall: v1 mirrored; outer edge: v1 of the edge cell where it flows out
        const Real v1e = uh(m,IM1,k,j,ia)/da;
        const Real v1 = inflo ? v1e : ((!lo && v1e > 0.0) ? v1e : -uh(m,IM1,k,j,im)/dm);
        const Real v2 = uh(m,IM2,k,j,im)/dm;
        const Real v3 = uh(m,IM3,k,j,im)/dm;
        uh(m,IDN,k,j,ig) = dg;
        uh(m,IM1,k,j,ig) = dg*v1;
        uh(m,IM2,k,j,ig) = dg*v2;
        uh(m,IM3,k,j,ig) = dg*v3;
        uh(m,IEN,k,j,ig) = eg + keg(dg, v1, v2, v3) + dg*phicc(m,k,j,ig) +
                           emc(ig);
        radvet::VetFillGhost(ur, m, k, j, ig, k, j, ia, 1, lo ? 0 : 2,
                            lo ? -1.0 : 1.0, cl, efl);
      }
    }
  });
}

}  // namespace star
