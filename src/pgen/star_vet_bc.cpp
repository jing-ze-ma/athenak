//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file star_vet_bc.cpp
//! \brief star_vet (piece): the x1 boundaries -- keys, wall fluxes, ghosts.

#include <iostream>
#include <string>

#include "pgen/star_vet.hpp"

namespace star {

//----------------------------------------------------------------------------------------
//! \fn void StarBcKeys()
//! \brief the inner x1 boundary is a closed wall.  problem/star_bc_outer: outflow
//! (default on a fresh start with <rad_vet>, PgenEarlyDefaults; star_vet.hpp star_bout_)
//! | noinflow (the code default; a restart file without the key keeps it) | hse: the
//! ghosts are the edge cell walked outward in hydrostatic balance with the effective
//! gravity of the code's own forces (see StarBC), T held, v_r copied where it points out
//! and zero where it points in, v_t copied (box_convection bc_mode_top 4).

void StarBcKeys(ParameterInput *pin, Mesh *pm, const bool restart, StarColumn &col) {
  MeshBlockPack *pmbp = pm->pmb_pack;
  // problem/star_bc_names = 2 (recorded): today's names.  A restart file without it holds
  // the old ones (its outflow was the removed rho ~ r^-2 wind ghosts)
  if (restart && !pin->DoesParameterExist("problem","star_bc_names")) {
    StarFatal("this restart file has the old boundary names (no problem/star_bc_names): "
              "name star_bc_outer and star_bc_names = 2 to continue", __FILE__, __LINE__);
  }
  pin->GetOrAddInteger("problem","star_bc_names",2);
  // problem/star_bc_inner: wall (default; not recorded, so the key-off input is the old
  // one) | transmit (star_btr_; hydro only)
  star_hdiag_ = pin->DoesParameterExist("problem","star_head_diag") &&
                pin->GetBoolean("problem","star_head_diag");
  if (pin->DoesParameterExist("problem","star_bc_inner")) {
    const std::string bi = pin->GetString("problem","star_bc_inner");
    if (bi != "wall" && bi != "transmit" && bi != "characteristic") {
      StarFatal("problem/star_bc_inner must be wall|transmit|characteristic", __FILE__,
                __LINE__);
    }
    star_bch_ = (bi == "characteristic");
    if (star_bch_) {
      star_chdiag_ = pin->GetOrAddBoolean("problem","star_bc_char_diag",false);
      star_chfm_ = pin->GetOrAddBoolean("problem","star_bc_char_fluxmean",false);
      const std::string ca = pin->GetOrAddString("problem","star_bc_char_advect","jm");
      const std::string cg = pin->GetOrAddString("problem","star_bc_char_ghost","mean");
      if ((ca != "jm" && ca != "hydro" && ca != "none") ||
          (cg != "mean" && cg != "column")) {
        StarFatal("problem/star_bc_char_advect must be jm|hydro|none, "
                  "star_bc_char_ghost mean|column", __FILE__, __LINE__);
      }
      star_chadv_ = (ca == "jm") ? 0 : ((ca == "hydro") ? 1 : 2);
      star_chgc_ = (cg == "column");
    }
    star_btr_ = (bi == "transmit") || star_bch_;
    if (star_bch_) {
      // the radiation's x1min face carries L/(4 pi r_in^2) + (4/3) E v_f per column
      // (StarBC fills it; RadiationVet::ifx1_lo, FaceSource), from L alone at the start
      auto *pv = pmbp->pradvet;
      if (pv == nullptr || pv->ibc_x1min != radvet::VET_IBC_FLUX) {
        StarFatal("problem/star_bc_inner = characteristic needs <rad_vet> with "
                  "implicit_bc_x1min = flux", __FILE__, __LINE__);
      }
      auto &ind = pm->mb_indcs;
      Kokkos::realloc(pv->ifx1_lo, pmbp->nmb_thispack, ind.nx3 + 2*ind.ng,
                      ind.nx2 + 2*ind.ng);
      Kokkos::deep_copy(pv->ifx1_lo, star_fin_);
      pv->ifx1_on = true;
      dtretry::RegisterView("star_ifx1", &(pv->ifx1_lo));
    }
    if (star_btr_ || pin->DoesParameterExist("problem","star_bc_transmit_mean")) {
      const std::string bm = pin->GetOrAddString("problem","star_bc_transmit_mean",
                                                 "wall");
      if (bm != "wall" && bm != "open") {
        StarFatal("problem/star_bc_transmit_mean must be wall|open", __FILE__,
                  __LINE__);
      }
      star_btm_ = (bm == "open");
      if (star_bch_ && star_btm_) {
        StarFatal("problem/star_bc_inner = characteristic needs star_bc_transmit_mean = "
                  "wall (its background is the shell mean)", __FILE__, __LINE__);
      }
    }
    if (star_btr_ && pmbp->pmhd != nullptr) {
      StarFatal("problem/star_bc_inner = transmit needs <hydro> (not <mhd>)", __FILE__,
                __LINE__);
    }
  }
  const std::string bo = pin->GetOrAddString("problem","star_bc_outer","noinflow");
  if (bo != "noinflow" && bo != "outflow" && bo != "hse") {
    StarFatal("problem/star_bc_outer must be noinflow|outflow|hse", __FILE__, __LINE__);
  }
  star_bhse_ = (bo == "hse");
  star_bout_ = (bo == "outflow");
  if (pin->DoesParameterExist("problem","star_bc_outer_r2")) {
    star_bcr2_ = pin->GetBoolean("problem","star_bc_outer_r2");
    if (star_bcr2_ && !star_bout_) {
      StarFatal("problem/star_bc_outer_r2 = true needs star_bc_outer = outflow",
                __FILE__, __LINE__);
    }
  }
  if (star_bhse_) {
    if (pmbp->pradvet == nullptr || pmbp->pradvet->f0x1.extent_int(0) == 0) {
      StarFatal("problem/star_bc_outer = hse needs the implicit rad_vet transport "
                "(face fluxes f0x1)", __FILE__, __LINE__);
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void StarWallFlux()
//! \brief the wall fluxes (user_hydro_flux_func): the scaled-profile ghosts are not a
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
  auto mn = star_min_;
  const bool btr = star_btr_;
  par_for("star_wallflux", DevExeSpace(), 0, pmbp->nmb_thispack - 1, indcs.ks, indcs.ke,
          indcs.js, indcs.je,
  KOKKOS_LAMBDA(const int m, const int k, const int j) {
    const bool z[2] = {
      mbbcs.d_view(m, BoundaryFace::inner_x1) == BoundaryFlag::user && !btr,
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
  if (!btr || star_btm_) return;
  // star_bc_inner = transmit: the inner face keeps its Riemann fluxes less the shell
  // mean of the mass flux, <F_rho> = sum A F_rho / sum A over every inner face of the
  // mesh (all ranks), so that the net mass through it is zero to round-off; the removed
  // mass flux takes the upwind cell's specific momenta, energy (IEN, incl. the potential
  // under etotgrav) and scalars with it (the ghost where <F_rho> > 0 is inflow, else the
  // edge cell)
  auto u0 = radvet::FluidRef::Get(pmbp).u0;
  auto &area1 = pmbp->pcoord->area.x1f;
  const int js = indcs.js, ks = indcs.ks;
  const int nj = indcs.je - js + 1, nkj = (indcs.ke - ks + 1)*nj;
  Real sa[2] = {0.0, 0.0};
  Kokkos::parallel_reduce("star_tr_mean", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          pmbp->nmb_thispack*nkj),
  KOKKOS_LAMBDA(const int idx, Real &s0, Real &s1) {
    const int m = idx/nkj, k = ks + (idx - m*nkj)/nj, j = js + idx%nj;
    if (mbbcs.d_view(m, BoundaryFace::inner_x1) == BoundaryFlag::user) {
      s0 += area1(m,k,j,is)*flx1(m,IDN,k,j,is);
      s1 += area1(m,k,j,is);
    }
  }, Kokkos::Sum<Real>(sa[0]), Kokkos::Sum<Real>(sa[1]));
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, sa, 2, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
  const Real fm = (sa[1] > 0.0) ? sa[0]/sa[1] : 0.0;
  if (star_chfm_) {
    // star_bc_char_fluxmean: the shell mean of EVERY hydro flux but IM1 sees the wall
    // (its mean is removed, the deviation passes): no net mass, energy (incl. the
    // Riemann dissipation of the ghost / edge jump of the mean state) or momentum
    // through the face; IM1 keeps its pressure as the wall's does
    for (int n = 0; n < nv; ++n) {
      if (n == IM1) continue;
      Real sn = 0.0;
      Kokkos::parallel_reduce("star_ch_fmean", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                              pmbp->nmb_thispack*nkj),
      KOKKOS_LAMBDA(const int idx, Real &s0) {
        const int m = idx/nkj, k = ks + (idx - m*nkj)/nj, j = js + idx%nj;
        if (mbbcs.d_view(m, BoundaryFace::inner_x1) == BoundaryFlag::user) {
          s0 += area1(m,k,j,is)*flx1(m,n,k,j,is);
        }
      }, Kokkos::Sum<Real>(sn));
#if MPI_PARALLEL_ENABLED
      MPI_Allreduce(MPI_IN_PLACE, &sn, 1, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
      const Real fn = (sa[1] > 0.0) ? sn/sa[1] : 0.0;
      par_for("star_ch_fsub", DevExeSpace(), 0, pmbp->nmb_thispack - 1, ks, indcs.ke,
              js, indcs.je,
      KOKKOS_LAMBDA(const int m, const int k, const int j) {
        if (mbbcs.d_view(m, BoundaryFace::inner_x1) != BoundaryFlag::user) return;
        flx1(m,n,k,j,is) -= fn;
      });
    }
  } else if (fm != 0.0) {
    const int iu = (fm > 0.0) ? is - 1 : is;
    par_for("star_tr_flux", DevExeSpace(), 0, pmbp->nmb_thispack - 1, ks, indcs.ke, js,
            indcs.je,
    KOKKOS_LAMBDA(const int m, const int k, const int j) {
      if (mbbcs.d_view(m, BoundaryFace::inner_x1) != BoundaryFlag::user) return;
      const Real q = fm/u0(m,IDN,k,j,iu);
      flx1(m,IDN,k,j,is) -= fm;
      for (int n = IM1; n < nv; ++n) flx1(m,n,k,j,is) -= q*u0(m,n,k,j,iu);
    });
  }
  if (star_bch_ && star_chadv_ == 1) {
    // star_bc_char_advect = hydro: the face's radiation advection moves E with the gas's
    // mass through the face, as rad_vet's interior advect_face = hydro does: velocity
    // F_rho / rho of the upwind cell (the final, mean-removed mass flux), E the face
    // mean of the edge cell and its ghost; L/(4 pi r^2) + (4/3) E_f v_f
    auto ur = pmbp->pradvet->u0;
    auto ifx = pmbp->pradvet->ifx1_lo;
    const Real fin = star_fin_;
    par_for("star_ch_adv", DevExeSpace(), 0, pmbp->nmb_thispack - 1, ks, indcs.ke, js,
            indcs.je,
    KOKKOS_LAMBDA(const int m, const int k, const int j) {
      if (mbbcs.d_view(m, BoundaryFace::inner_x1) != BoundaryFlag::user) return;
      const Real fr = flx1(m,IDN,k,j,is);
      const Real vf = fr/u0(m,IDN,k,j,(fr > 0.0) ? is - 1 : is);
      const Real ef = 0.5*(ur(m,radvet::VET_E,k,j,is) + ur(m,radvet::VET_E,k,j,is-1));
      ifx(m,k,j) = fin + (4.0/3.0)*ef*vf;
    });
  }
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
  const bool bhse = star_bhse_;
  auto ur = pmbp->pradvet->u0;
  const Real cl = pmbp->pradvet->c_light;
  const Real efl = pmbp->pradvet->e_floor;
  // star_bc_outer = hse
  auto eos = ph->peos->eos_data;
  auto pwc = ph->phicc_wb;
  auto aref = pmbp->pradvet->arad_ref;
  auto opac = pmbp->pradvet->opac;
  const bool haveop = (opac.extent_int(0) > 0);
  const Real gm = star_gm_, gmax = 0.9;   // (the hse top's Gamma ceiling)
  const bool gmc = star_gmc_;
  auto cgm = star_gmr_;
  const Real dfl = eos.dfloor;
  auto ff1 = pmbp->pradvet->f0x1;
  const bool bout = star_bout_;
  const bool btr = star_btr_;
  const bool bch = star_bch_;
  const bool chgc = star_chgc_;
  const int chadv = star_chadv_;
  const Real arv = pmbp->pradvet->arad, fin = star_fin_;
  auto ifx = pmbp->pradvet->ifx1_lo;
  auto cce = star_ce_;
  const bool tbp = star_tbp_;
  auto tbg = star_tbg_;
  const bool bcr2 = star_bcr2_;
  auto &x1fb = pmbp->pcoord->xx1f;
  const bool hcsb = pm->use_cubed_sphere;   // metric KE (StarKeCs)
  auto hcclb = pmbp->pcoord->cos_cell;
  auto hsnb = pmbp->pcoord->sin_cell;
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
  // star_bc_inner = transmit, star_bc_transmit_mean = wall: the area-weighted shell means
  // over every inner face of the mesh (all ranks) of the edge cells' v_r and pressure
  // deviation from the background, vbar and pbar; characteristic also the shell means of
  // the edge cells' rho, eint and E (its background, tsm[3..5])
  Real tsm[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  if (btr && !star_btm_) {
    auto &area1 = pmbp->pcoord->area.x1f;
    const int js = indcs.js, ks = indcs.ks;
    const int nj = indcs.je - js + 1, nkj = (indcs.ke - ks + 1)*nj;
    Kokkos::parallel_reduce("star_tr_bcmean", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            (nmb1 + 1)*nkj),
    KOKKOS_LAMBDA(const int idx, Real &s0, Real &s1, Real &s2, Real &s3, Real &s4,
                  Real &s5) {
      const int m = idx/nkj, k = ks + (idx - m*nkj)/nj, j = js + idx%nj;
      if (mbbcs.d_view(m, BoundaryFace::inner_x1) != BoundaryFlag::user) return;
      const int o = nx1b*x1r(m);
      const Real da = uh(m,IDN,k,j,is);
      const Real kea = hcsb ? StarKeCs(uh(m,IM1,k,j,is), uh(m,IM2,k,j,is),
                                       uh(m,IM3,k,j,is), da, hcclb(m,k,j))
                            : 0.5*(SQR(uh(m,IM1,k,j,is)) + SQR(uh(m,IM2,k,j,is))
                            + SQR(uh(m,IM3,k,j,is)))/da;
      const Real ea = uh(m,IEN,k,j,is) - kea - da*phicc(m,k,j,is);
      const Real ra = x1v(m,is);
      const Real dba = tbp ? tbg(m,is,0) : (bal ? cbd(is + o)
                       : StarLogInterp(crho, rlo, dr, nf, ra));
      const Real eba = tbp ? tbg(m,is,1) : (bal ? cbe(is + o)
                       : StarLogInterp(ceint, rlo, dr, nf, ra));
      const Real a = area1(m,k,j,is);
      s0 += a*uh(m,IM1,k,j,is)/da;
      Real dpe = eos.Pressure(da, ea) - eos.Pressure(dba, eba);
      if (bch) {
        const Real eb4 = tbp ? arv*SQR(SQR(eos.Temperature(dba, eba)))
                             : StarLogInterp(cce, rlo, dr, nf, ra);
        dpe += (ur(m,radvet::VET_E,k,j,is) - eb4)/3.0;
      }
      s1 += a*dpe;
      s2 += a;
      s3 += a*da;
      s4 += a*ea;
      s5 += bch ? a*ur(m,radvet::VET_E,k,j,is) : 0.0;
    }, Kokkos::Sum<Real>(tsm[0]), Kokkos::Sum<Real>(tsm[1]), Kokkos::Sum<Real>(tsm[2]),
       Kokkos::Sum<Real>(tsm[3]), Kokkos::Sum<Real>(tsm[4]), Kokkos::Sum<Real>(tsm[5]));
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, tsm, 6, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
    if (tsm[2] > 0.0) {
      for (int n = 0; n < 6; ++n) {
        if (n != 2) tsm[n] /= tsm[2];
      }
    }
  }
  const Real vbar = tsm[0], pbar = tsm[1];
  const Real dbm = tsm[3], ebm = tsm[4], ebm4 = tsm[5];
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
        //           F_1 = 0.5 (f0x1(ie) + f0x1(ie+1)), the comoving flux the transport
        //           carries and the gas force uses
        //   Gamma = a_rad/g(r_a) clamped to [0, 0.9], scaled ~ r^-2,
        // the ghost is the cell walked by dPhi = Phi_eff(r_g) - Phi_eff(r_a)
        //   - (Gamma g_a - a_ref(a)) r_a^2 (1/r_a - 1/r_g)
        // with the WB closure (utils/wb_background.hpp WBAdvance): ISOTHERMAL (T_g = T_a,
        // exact for the ideal gas: rho_g = rho_a exp(-dPhi rho_a/p_a)).  So
        // the total effective gravity over the ghosts is g (1 - Gamma), and with
        // a_rad = a_ref the ghost IS the WB background of the edge cell: the top-face
        // Riemann problem then carries no hydrostatic residual (no one-signed mass flux).
        // Not finite / not positive -> copy of the edge cell; floors after.
        const Real ta = eos.Temperature(da, ea);
        const Real ra = x1v(m,ia);
        const Real ga = gmc ? StarLinInterp(cgm, rlo, dr, nf, ra)/SQR(ra) : gm/SQR(ra);
        const Real ar0 = aref(m,k,j,ia);
        Real arad = ar0;
        if (haveop && opac(m,radvet::VET_OP_T,k,j,ia) > 0.0) {
          // the comoving radial flux the transport carries, the mean of the cell's two x1
          // faces = the unclipped cell F1 minus its lab-frame (v + v.D) E
          const Real f1 = 0.5*(ff1(m,k,j,ia) + ff1(m,k,j,ia+1));
          arad = opac(m,radvet::VET_OP_T,k,j,ia)*f1/(cl*da);
        }
        Real gam = arad/ga;
        gam = (gam < 0.0) ? 0.0 : ((gam > gmax) ? gmax : gam);
        const Real dres = gam*ga - ar0;
        const Real dltdphi = 0.0;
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
          WBAdvance(eos, 1, da, ea, dphi, dg, eg, tg, ta, dltdphi, ta, ta);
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
      if (lo && btr) {
        // star_bc_inner = transmit: NON-REFLECTING characteristic ghosts.  The background
        // is the initial state itself (unscaled: the interior below r_in stays as it
        // started): the column, or star_tbg_ on a profile start.  The edge cell's
        // deviation from it gives the outgoing (inward) invariant
        // J- = v_r - dp/(rho c), the incoming one is set to 0 (J+ = 0), so
        // every ghost carries dv = J-/2, dp = -rho c J-/2, d rho = dp/c_b^2 (adiabatic)
        // on its own background (rho_b, p_b); v_t copied from the edge cell.
        const Real va = uh(m,IM1,k,j,ia)/da;
        const Real ra = x1v(m,ia);
        const Real dba = tbp ? tbg(m,ia,0) : (bal ? cbd(ia + o)
                         : StarLogInterp(crho, rlo, dr, nf, ra));
        const Real eba = tbp ? tbg(m,ia,1) : (bal ? cbe(ia + o)
                         : StarLogInterp(ceint, rlo, dr, nf, ra));
        const Real za = da*eos.SoundSpeed(da, ea);
        const Real pga = eos.Pressure(da, ea);
        // (transmit_mean = wall: the deviation from the shell means vbar, pbar passes,
        // the means see the wall: v_r -vbar, pressure deviation pbar; open: both 0)
        Real jm = (va - vbar) - (pga - eos.Pressure(dba, eba) - pbar)/za;
        Real v1 = 0.5*jm - vbar, dpg = pbar - 0.5*za*jm, rpg = 1.0;
        Real ea4 = 0.0, sdm = 1.0, sem = 1.0;
        if (bch) {
          // star_bc_inner = characteristic: the invariants of the gas + radiation wave
          // (diffusion limit, LTE): total pressure p_t = p + E/3, Z = rho c_eff with
          // c_eff^2 = Gamma_1 p_t/rho of the mixture (gas gamma from the EOS), the
          // ghost's total deviation split adiabatically: d rho = dp_t/c_eff^2,
          // dT/T = (Gamma_3 - 1) d rho/rho, dp = p (1 + Gamma_3 - 1) d rho/rho
          // The background is the SHELL MEAN of the edge cells (rho, eint, E: dbm, ebm,
          // ebm4), not the initial column: only the deviation from the shell mean is a
          // wave, so the l = 0 state (and any column vs grid mismatch, the 3af9e6f30
          // runaway) sees the wall, and the ghosts' background is the column scaled to
          // the shell mean at the edge cell (as the wall scales it per column)
          ea4 = ur(m,radvet::VET_E,k,j,ia);
          sdm = chgc ? da/dba : dbm/dba;   // (char_ghost = column: per column)
          sem = chgc ? ea/eba : ebm/eba;
          const Real pt = pga + ea4/3.0, bt = pga/pt;
          const Real gg = SQR(za/da)*da/pga;
          const Real g3 = (4.0 - 3.0*bt)*(gg - 1.0)/(bt + 12.0*(gg - 1.0)*(1.0 - bt));
          const Real ce2 = (bt + (4.0 - 3.0*bt)*g3)*pt/da;
          const Real ze = da*sqrt(ce2);
          jm = (va - vbar) - (pga - eos.Pressure(dbm, ebm) + (ea4 - ebm4)/3.0)/ze;
          v1 = 0.5*jm - vbar;
          const Real dpt = -0.5*ze*jm;
          dpg = pga*(1.0 + g3)*dpt/(ce2*da);
          rpg = (1.0 + g3)*pga/(da*ce2);   // (d rho = dp/(rpg c_b^2) below)
        }
        const Real v2 = uh(m,IM2,k,j,ia)/da;
        const Real v3 = uh(m,IM3,k,j,ia)/da;
        for (int g=0; g<ng; ++g) {
          const int ig = is - 1 - g;
          const Real rg = x1v(m,ig);
          const Real db = sdm*(tbp ? tbg(m,ig,0) : (bal ? cbd(ig + o)
                          : StarLogInterp(crho, rlo, dr, nf, rg)));
          const Real eb = sem*(tbp ? tbg(m,ig,1) : (bal ? cbe(ig + o)
                          : StarLogInterp(ceint, rlo, dr, nf, rg)));
          const Real cb = eos.SoundSpeed(db, eb);
          Real dg = db + dpg/(rpg*cb*cb);
          Real eg = eos.EnergyFromPressure(dg, eos.Pressure(db, eb) + dpg);
          if (!(Kokkos::isfinite(dg) && (dg > 0.0) && Kokkos::isfinite(eg)
                && (eg > 0.0))) {
            dg = db;
            eg = eb;
          }
          if (bch && g == 0) {
            // the radiation's x1min flux of this column: L/(4 pi r_in^2) plus the
            // advection (4/3) E v_f at the face velocity of the outgoing wave, J-/2 (the
            // shell mean sees the wall: 0; lab frame; used by the next implicit solve,
            // RadiationVet::ifx1_lo)
            if (chadv == 0) ifx(m,k,j) = fin + (4.0/3.0)*ea4*0.5*jm;
            if (chadv == 2) ifx(m,k,j) = fin;   // (none; hydro: StarWallFlux)
          }
          uh(m,IDN,k,j,ig) = dg;
          uh(m,IM1,k,j,ig) = dg*v1;
          uh(m,IM2,k,j,ig) = dg*v2;
          uh(m,IM3,k,j,ig) = dg*v3;
          uh(m,IEN,k,j,ig) = eg + keg(dg, v1, v2, v3) + dg*phicc(m,k,j,ig);
          radvet::VetFillGhost(ur, m, k, j, ig, k, j, ia, 1, 0, -1.0, cl, efl);
          if (bch && chgc) {   // (char_ghost = column: the ghost E in LTE with its gas)
            ur(m,radvet::VET_E,k,j,ig) = arv*SQR(SQR(eos.Temperature(dg, eg)));
          }
        }
        continue;
      }
      const Real ra = x1v(m,ia);
      const Real sd = da/(bal ? cbd(ia + o) : StarLogInterp(crho, rlo, dr, nf, ra));
      const Real se = ea/(bal ? cbe(ia + o) : StarLogInterp(ceint, rlo, dr, nf, ra));
      for (int g=0; g<ng; ++g) {
        const int ig = lo ? (is - 1 - g) : (ie + 1 + g);
        const int im = lo ? (is + g) : (ie - g);        // the mirror cell
        const Real rg = x1v(m,ig);
        const Real dg = sd*(bal ? cbd(ig + o) : StarLogInterp(crho, rlo, dr, nf, rg));
        const Real eg = se*(bal ? cbe(ig + o) : StarLogInterp(ceint, rlo, dr, nf, rg));
        const Real dm = uh(m,IDN,k,j,im);
        // wall: v1 mirrored; outer edge: v1 of the edge cell where it flows out
        const Real v1e = uh(m,IM1,k,j,ia)/da;
        const Real v1 = (!lo && v1e > 0.0) ? v1e : -uh(m,IM1,k,j,im)/dm;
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
  if (star_hdiag_ && pm->use_x1_head && pm->ncycle <= 5) {
    // problem/star_head_diag: one inner column (the first local block on the inner
    // face, k = ks, j = js) across the x1 head and the 3 cells above it, cycles 0-5.
    // Per face: L/L_in of the face flux F_0 (f0x1) and of the stage t2pf1, the HSE
    // residual (P_i - P_i-1)/(-rho_f (phi_i - phi_i-1)) - 1 (P = p + E/3). Per cell, the
    // radial accelerations / g in the sp face-sum form, face values linear in r between
    // the centres: a_P = [-(A+ p+ - A- p-) + p_c (A+ - A-)]/(rho V) (gas), a_rad the same
    // with E/3 (thick isotropic radiation force), a_g = -dPhi/dr (true Phi), a_ref =
    // -d(Phi_wb - Phi)/dr (the wb_arad reference force inside the WB gravity), their sum
    // a_P + a_g + a_rad, and v_r (the measured acceleration: dv_r/dt between cycles)
    auto hb = Kokkos::create_mirror_view_and_copy(HostMemSpace(), mbbcs.d_view);
    int mh = -1;
    for (int m = 0; m <= nmb1 && mh < 0; ++m) {
      if (hb(m, BoundaryFace::inner_x1) == BoundaryFlag::user) mh = m;
    }
    if (mh >= 0) {
      const int nh = static_cast<int>(pm->fStretchRPoly[NSTRETCH_R_XHEAD_OFF]);
      const int i1 = std::min(is + nh + 3, indcs.ie);
      auto *pv = pmbp->pradvet;
      const bool hpf = pv->t2pf1_ok && pv->t2pf1.extent_int(0) > 0;
      auto pf1 = pv->t2pf1;
      auto f0 = pv->f0x1;
      const bool hf0 = (f0.extent_int(0) > 0);
      const bool hwb = (pwc.extent_int(0) > 0);
      const Real icc = pv->c_light/pv->chat;
      const int ks0 = indcs.ks, js0 = indcs.js, mm = mh, i0 = is - 1;
      auto ar1 = pmbp->pcoord->area.x1f;
      auto vlm = pmbp->pcoord->volume;
      DvceArray2D<Real> dh("star_hdq", i1 - i0 + 2, 12);
      par_for("star_hdiag", DevExeSpace(), i0, i1 + 1, KOKKOS_LAMBDA(const int i) {
        const Real d = uh(mm,IDN,ks0,js0,i);
        const Real ke = 0.5*(SQR(uh(mm,IM1,ks0,js0,i)) + SQR(uh(mm,IM2,ks0,js0,i))
                        + SQR(uh(mm,IM3,ks0,js0,i)))/d;
        const Real e = uh(mm,IEN,ks0,js0,i) - ke - d*phicc(mm,ks0,js0,i);
        dh(i-i0,0) = x1fb(mm,i);
        dh(i-i0,1) = eos.Pressure(d, e);
        dh(i-i0,2) = d;
        dh(i-i0,3) = phicc(mm,ks0,js0,i);
        dh(i-i0,4) = hpf ? icc*pf1(mm,0,ks0,js0,i) : 0.0;
        dh(i-i0,5) = ur(mm,radvet::VET_E,ks0,js0,i);
        dh(i-i0,6) = hf0 ? f0(mm,ks0,js0,i) : 0.0;
        dh(i-i0,7) = hwb ? pwc(mm,ks0,js0,i) : phicc(mm,ks0,js0,i);
        dh(i-i0,8) = x1v(mm,i);
        dh(i-i0,9) = ar1(mm,ks0,js0,i);
        dh(i-i0,10) = vlm(mm,ks0,js0,i);
        dh(i-i0,11) = uh(mm,IM1,ks0,js0,i)/d;
      });
      auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), dh);
      const int rb0 = 1;   // (row of cell is, face is)
      auto qf = [&](const int c, const int r) {   // value at face r, linear in r
        const Real w = (h(r,0) - h(r-1,8))/(h(r,8) - h(r-1,8));
        return h(r-1,c) + w*(h(r,c) - h(r-1,c));
      };
      const Real rb = h(rb0,0);
      for (int r = rb0; r <= i1 - i0; ++r) {
        const int i = r - rb0;
        const Real lf = SQR(h(r,0))*h(r,6)/(SQR(rb)*fin);
        const Real lp = SQR(h(r,0))*h(r,4)/(SQR(rb)*fin);
        Real hr = 0.0;
        if (r > rb0) {
          const Real gp = -0.5*(h(r,2) + h(r-1,2))*(h(r,3) - h(r-1,3));
          const Real dp = h(r,1) + h(r,5)/3.0 - h(r-1,1) - h(r-1,5)/3.0;
          hr = (gp != 0.0) ? dp/gp - 1.0 : 0.0;
        }
        const Real ap_ = h(r+1,9), am_ = h(r,9), iv = 1.0/(h(r,10)*h(r,2));
        const Real dr = h(r+1,0) - h(r,0);
        const Real aP = (-(ap_*qf(1,r+1) - am_*qf(1,r)) + h(r,1)*(ap_ - am_))*iv;
        const Real aR = (-(ap_*qf(5,r+1) - am_*qf(5,r)) + h(r,5)*(ap_ - am_))*iv/3.0;
        const Real aG = -(qf(3,r+1) - qf(3,r))/dr;
        const Real aF = -((qf(7,r+1) - qf(3,r+1)) - (qf(7,r) - qf(3,r)))/dr;
        const Real g = fabs(aG);
        std::printf("HDIAG cycle %d t %.10e i %d %s r_f %.6e L_F0/L_in %.6e "
                    "L_pf1/L_in %.6e HSE %.4e | cell rho %.4e v_r %.6e a/g: P %.6e "
                    "rad %.6e grav %.6e ref %.6e sum %.6e g %.6e\n", pm->ncycle,
                    pm->time, i, (i == nh) ? "r_in" : "    ", h(r,0), lf, lp, hr,
                    h(r,2), h(r,11), aP/g, aR/g, aG/g, aF/g, (aP + aR + aG)/g, g);
      }
    }
  }
  if (!(bch && star_chdiag_)) return;
  // problem/star_bc_char_diag (test key): the inner face terms of the column whose edge
  // cell is the hottest (this rank): edge and first ghost rho, T, E, a T^4, kappa_P,
  // the shell means, the imposed radiation flux and its parts, the hydro face fluxes
  const int js = indcs.js, ks = indcs.ks;
  const int nj = indcs.je - js + 1, nkj = (indcs.ke - ks + 1)*nj;
  Kokkos::MaxLoc<Real, int>::value_type mx;
  Kokkos::parallel_reduce("star_ch_diag", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          (nmb1 + 1)*nkj),
  KOKKOS_LAMBDA(const int idx, Kokkos::MaxLoc<Real, int>::value_type &v) {
    const int m = idx/nkj, k = ks + (idx - m*nkj)/nj, j = js + idx%nj;
    if (mbbcs.d_view(m, BoundaryFace::inner_x1) != BoundaryFlag::user) return;
    const Real da = uh(m,IDN,k,j,is);
    const Real ke = 0.5*(SQR(uh(m,IM1,k,j,is)) + SQR(uh(m,IM2,k,j,is))
                    + SQR(uh(m,IM3,k,j,is)))/da;
    const Real t = eos.Temperature(da, uh(m,IEN,k,j,is) - ke - da*phicc(m,k,j,is));
    if (t > v.val) {v.val = t; v.loc = idx;}
  }, Kokkos::MaxLoc<Real, int>(mx));
  if (mx.loc < 0 || mx.loc >= (nmb1 + 1)*nkj) return;
  DvceArray1D<Real> dq("star_chdq", 20);
  auto otk = pmbp->pradvet->otab;
  auto flx1 = fl.uflx->x1f;
  const int id = mx.loc;
  par_for("star_ch_diag2", DevExeSpace(), 0, 0, KOKKOS_LAMBDA(const int) {
    const int m = id/nkj, k = ks + (id - m*nkj)/nj, j = js + id%nj;
    for (int g = 0; g < 2; ++g) {   // edge cell, first ghost
      const int i = is - g;
      const Real d = uh(m,IDN,k,j,i);
      const Real ke = 0.5*(SQR(uh(m,IM1,k,j,i)) + SQR(uh(m,IM2,k,j,i))
                      + SQR(uh(m,IM3,k,j,i)))/d;
      const Real t = eos.Temperature(d, uh(m,IEN,k,j,i) - ke - d*phicc(m,k,j,i));
      Real op, oe, of, os;
      radvet::VetTableOpacities(otk, d, t, op, oe, of, os);
      dq(6*g + 0) = d;
      dq(6*g + 1) = t;
      dq(6*g + 2) = ur(m,radvet::VET_E,k,j,i);
      dq(6*g + 3) = arv*SQR(SQR(t));
      dq(6*g + 4) = op*d;
      dq(6*g + 5) = uh(m,IM1,k,j,i)/d;
    }
    dq(12) = ifx(m,k,j);
    dq(13) = flx1(m,IDN,k,j,is);
    dq(14) = flx1(m,IEN,k,j,is);
    dq(15) = static_cast<Real>(m);
    dq(16) = static_cast<Real>(k);
    dq(17) = static_cast<Real>(j);
  });
  auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), dq);
  std::printf("CHDIAG cycle %d m %d k %d j %d | edge rho %.4e T %.4e E %.4e aT4 %.4e "
              "rho_kP %.4e v_r %.4e | ghost rho %.4e T %.4e E %.4e aT4 %.4e v_r %.4e | "
              "means rho %.4e eint %.4e E %.4e vbar %.4e | F_face %.4e = L %.4e + "
              "(4/3)E v_f %.4e | hydro F_rho %.4e F_E %.4e\n", pm->ncycle,
              static_cast<int>(h(15)), static_cast<int>(h(16)), static_cast<int>(h(17)),
              h(0), h(1), h(2), h(3), h(4), h(5), h(6), h(7), h(8), h(9), h(11),
              dbm, ebm, ebm4, vbar, h(12), fin, h(12) - fin, h(13), h(14));
}

}  // namespace star
