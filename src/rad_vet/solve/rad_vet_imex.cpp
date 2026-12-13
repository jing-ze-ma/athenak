//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_imex.cpp
//! \brief time_scheme = sdirk2: the IMEX stages (Heun hydro, SDIRK2 implicit
//! radiation, utils/imex_sdirk2.hpp), their state and its restart channels.
//! A stage is the backward-Euler ImplicitSolve with dt -> g dt, g = 1 - 1/sqrt 2, and the
//! old vector rhs = (stage start) + t2inc, t2inc = 0 (stage 1, the gas at t^n + g dt:
//! Time2GasTime) or dt c32 K2 (stage 2, from the Heun average); its slope is K = (Y -
//! rhs)/(g dt).  Without a valid K1 (first step, restart without the slope, failed stage)
//! the step is backward Euler and stores K1 = (Y - rhs)/dt.
//!
//!  called from: rad_vet_gas.cpp, rays/sc_directions.cpp, rays/sc_source.cpp,
//!    driver/driver.cpp
//!  calls into: rad_vet_fct.cpp, rad_vet_gas.cpp, rad_vet_ledger.cpp, rad_vet_opacity.cpp

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <type_traits>

#include "athena.hpp"
#include "globals.hpp"
#include "tasklist/task_list.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "bvals/bvals.hpp"
#include "coordinates/coordinates.hpp"
#include "driver/driver.hpp"
#include "eos/eos.hpp"
#include "hydro/hydro.hpp"
#include "hydro/hydro_am.hpp"
#include "mhd/mhd.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/solve/rad_vet_faces.hpp"
#include "utils/deep_copy_across.hpp"
#include "utils/eint_from_cons.hpp"
#include "utils/imex_sdirk2.hpp"
#include "utils/p_ledger.hpp"
#include "utils/scratch_view.hpp"

namespace radvet {

using deep_copy_across::DeepCopyAcross;

namespace {

const Real kT2G = imex_sdirk2::Gamma();   // shared tableau

}  // namespace

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::Time2Active
//! \brief true when the next step runs the two stage solves

bool RadiationVet::Time2Active() {
  if (static_cast<int>(t2k1.extent(0)) < pmy_pack->nmb_thispack) {t2_ok = false;}
  return t2_ok;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::Time2GasTime
//! \brief one time per stage for gas and radiation, which keeps the IMEX coupling
//! conditions b_E.c_I = b_I.c_E = 1/2 with the Heun hydro.
//!   which = 1 (before the stage-1 solve): keep the Heun-stage-1 gas U* in t2hs; the
//!     solve takes S = U^n + g (U* - U^n), the gas at t^n + g dt.
//!   which = 2 (first in GasUpdate, gas Y = S + d): the gas becomes U* + d.
//!   which = 3 (after the stage tasks): w0 from the hydro's stage-2 flux state
//!     U* + f d (momentum f = 1/g), then u0 is U* + d again.
//! The flux state's eint increment (hs_ IEN) is (1-g) dt K2, K2 = d/(g dt) (the
//! momentum's f = 1/g), added in the Patankar form where negative; its floors act on
//! the primitives only (u0 restored: no energy created).
//! <mhd>: the solve takes B^n + g (B* - B^n) through |B|^2/2 (emag0); d of B is 0, so
//! the gas and the flux state have B* and the stage-2 CT takes its EMFs from the flux
//! state (Heun weights).  b0 is not touched.

void RadiationVet::Time2GasTime(Driver *pdrive, int which) {
  if (!coupling || !fl_on || (which > 1 && t2_gt != which - 1)) return;
  t2_gt = (which == 3) ? 0 : which;
  FluidRef fl = FluidRef::Get(pmy_pack);
  auto u0_ = fl.u0;
  auto u1_ = fl.u1;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb = u0_.extent_int(0), nv = u0_.extent_int(1);
  const int n3 = u0_.extent_int(2), n2 = u0_.extent_int(3), n1 = u0_.extent_int(4);
  const bool all = (which == 1);
  const int il = all ? 0 : id.is, iu = all ? n1-1 : id.ie, jl = all ? 0 : id.js;
  const int ju = all ? n2-1 : id.je, kl = all ? 0 : id.ks, ku = all ? n3-1 : id.ke;
  if (t2hs.extent_int(0) != nmb || t2hs.extent_int(1) != nv) {
    Kokkos::realloc(t2hs, nmb, nv, n3, n2, n1);
  }
  auto hs_ = t2hs;
  auto phc = fl.phicc0;
  auto em_ = emag0;
  auto ccl = pmy_pack->pcoord->cos_cell;
  const bool etg = fl.use_etotgrav, csk = cs_geom, mh = fl.mhd;
  const Real g = kT2G;
  if (which == 1 && mh) {
    EmagBuild(g);   // the solve's field: S's
    emag_hold = true;
  }
  par_for("vet_t2_gtime", DevExeSpace(), 0, nmb-1, kl, ku, jl, ju, il, iu,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    Real xs = 0.0;
    if (which == 2) {
      const Real dd = u0_(m,IDN,k,j,i);
      const Real eg = u0_(m,IEN,k,j,i) - CsKeMom(u0_(m,IM1,k,j,i), u0_(m,IM2,k,j,i),
                      u0_(m,IM3,k,j,i), csk ? ccl(m,k,j) : 0.0)/dd -
                      (etg ? dd*phc(m,k,j,i) : 0.0) - (mh ? em_(m,k,j,i) : 0.0);
      const Real cc = csk ? ccl(m,k,j) : 0.0;
      Real s[3];   // momenta of S
      for (int n = 0; n < 3; ++n) {
        s[n] = u1_(m,IM1+n,k,j,i) + g*(hs_(m,IM1+n,k,j,i) - u1_(m,IM1+n,k,j,i));
      }
      // the eint change g dt K2 = d
      const Real es = u1_(m,IEN,k,j,i) + g*(hs_(m,IEN,k,j,i) - u1_(m,IEN,k,j,i)) -
                      CsKeMom(s[0], s[1], s[2], cc)/dd -
                      (etg ? dd*phc(m,k,j,i) : 0.0) - (mh ? em_(m,k,j,i) : 0.0);
      xs = (1.0/g - 1.0)*(eg - es);
    }
    if (which == 3) {
      const Real c = csk ? ccl(m,k,j) : 0.0, r = u0_(m,IDN,k,j,i);
      const Real k0 = CsKeMom(u0_(m,IM1,k,j,i), u0_(m,IM2,k,j,i), u0_(m,IM3,k,j,i), c)/r;
      const Real k1 = CsKeMom(u0_(m,IM1,k,j,i) + hs_(m,IM1,k,j,i), u0_(m,IM2,k,j,i) +
                              hs_(m,IM2,k,j,i), u0_(m,IM3,k,j,i) + hs_(m,IM3,k,j,i), c)/r;
      const Real eb = u0_(m,IEN,k,j,i) - k0 - (etg ? r*phc(m,k,j,i) : 0.0) -
                      (mh ? em_(m,k,j,i) : 0.0);
      xs = hs_(m,IEN,k,j,i);
      hs_(m,IEN,k,j,i) = k1 - k0 + ((eb > 0.0) ? ((xs < 0.0) ? xs*eb/(eb - xs) : xs) :
                                    0.0);
    }
    for (int n = 0; n < nv; ++n) {
      const Real un = u1_(m,n,k,j,i), us = hs_(m,n,k,j,i), u = u0_(m,n,k,j,i);
      if (which == 1) {
        hs_(m,n,k,j,i) = u;
        u0_(m,n,k,j,i) = un + g*(u - un);
      } else if (which == 2) {
        const Real d = u - (un + g*(us - un));   // (0 where the solve left it)
        u0_(m,n,k,j,i) = us + d;
        hs_(m,n,k,j,i) = ((n >= IM1 && n <= IM3) ? 1.0/g - 1.0 : 0.0)*d;
      } else {
        u0_(m,n,k,j,i) = u + us;
        hs_(m,n,k,j,i) = u;   // (the register to restore)
      }
    }
    if (which == 2) {hs_(m,IEN,k,j,i) = xs;}
  });
  if (which == 2 && mh) {
    emag_hold = false;
    EmagBuild(1.0);   // B* (U* + d)
  }
  if (which != 3) return;
  fluid::DualEnergy &du = mh ? fl.pm->dual : fl.ph->dual;
  MeshBoundaryValuesCC *pbu = mh ? fl.pm->pbval_u : fl.ph->pbval_u;
  auto cu0 = mh ? fl.pm->coarse_u0 : fl.ph->coarse_u0;
  const bool dpay = du.pay;
  du.pay = du.book = false;
  FluidRefresh(pdrive, false);   // ghosts + w0 of the flux state
  du.pay = dpay;
  du.book = true;
  // u0 back to U* + d, in the ghosts the neighbour's (exchanged; the flux state at the
  // physical boundaries): a ghost is then its neighbour's cell bitwise, so the stage-2
  // dfloor_flux_limit takes the same donor state on both sides of a MeshBlock face (the
  // face flux does not depend on the MeshBlock layout)
  par_for("vet_t2_gtime3g", DevExeSpace(), 0, nmb-1, 0, n3-1, 0, n2-1, 0, n1-1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    if (k >= kl && k <= ku && j >= jl && j <= ju && i >= il && i <= iu) return;
    for (int n = 0; n < nv; ++n) {hs_(m,n,k,j,i) = u0_(m,n,k,j,i);}
  });
  (void) pbu->InitRecv(nv);
  (void) pbu->PackAndSendCC(hs_, cu0);
  (void) pbu->ClearSend();
  (void) pbu->ClearRecv();
  (void) pbu->RecvAndUnpackCC(hs_, cu0);
  par_for("vet_t2_gtime3", DevExeSpace(), 0, nmb-1, 0, n3-1, 0, n2-1, 0, n1-1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    for (int n = 0; n < nv; ++n) {u0_(m,n,k,j,i) = hs_(m,n,k,j,i);}
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FaceSlip
//! \brief advect_face = hydro, called by the gas's update with the fluxes that move the
//! mass: s = F_rho/rho_f - n.(the cells' mean v) of hydro stage `stage` (its w0; rho_f the
//! donor's face density, Hydro::rhof), into cln_slip for the next implicit solve.  sdirk2:
//! s1 in stage 1 and (s2/2 - (1/2 - g) s1)/g in stage 2, whose weights 1 - g and g then
//! add up to the Heun step's (s1 + s2)/2; a backward-Euler step takes the sum of the
//! integrator's stages itself.  Cubed sphere: the cells' v is Cartesian and exchanged as
//! the advective coefficients are (the hydro's seam ghosts are interpolated); a seam
//! face's rho_f is the two panels' mean (CsFaceTie), as its flux is without the shared
//! seam flux (two solves, RecvFlux)

void RadiationVet::FaceSlip(Driver *pdrive, const int stage) {
  const FluidRef fl = FluidRef::Get(pmy_pack);
  auto &id = pmy_pack->pmesh->mb_indcs;
  auto s_ = cln_slip;
  auto r_ = fl.rhof;
  auto w_ = fl.w0;
  const Real g = kT2G;
  const bool t2 = Time2Active();
  // the step's sum of the stages' s with their weights in U^{n+1}: the stage update's
  // own (its gam1 part, U^n, carries no flux; stage 1 has none of the last step's, also
  // where gam0 = 1, imex2*); rk4's register u1 += delta u0 carries flux: the final
  // weights b_s; sdirk2 as above
  Real c2 = pdrive->beta[stage-1], c1 = (stage == 1) ? 0.0 : pdrive->gam0[stage-1];
  if (pdrive->integrator == "rk4") {
    Real w0[4] = {0.0, 0.0, 0.0, 0.0}, w1[4] = {0.0, 0.0, 0.0, 0.0};
    for (int s = 0; s < pdrive->nexp_stages; ++s) {
      for (int q = 0; q < 4; ++q) {
        if (s > 0) w1[q] += pdrive->delta[s]*w0[q];
        w0[q] = pdrive->gam0[s]*w0[q] + pdrive->gam1[s]*w1[q] + ((q == s) ? pdrive->beta[s]
                                                                          : 0.0);
      }
    }
    c2 = w0[stage-1];
    c1 = (stage == 1) ? 0.0 : 1.0;
  }
  if (t2 && stage == 2) {c2 = 0.5/g; c1 = 1.0 - 0.5/g;}
  const int nd = pmy_pack->pmesh->three_d ? 3 : (pmy_pack->pmesh->multi_d ? 2 : 1);
  const bool cub = pmy_pack->pmesh->use_cubed_sphere;
  if (cub && !cln_init) InitArrays();   // (its basis, before the first solve)
  auto gn = cln_gn;
  // the cells' v_1 across a layer interface, and on the cubed sphere all of v (Cartesian),
  // from the ghosts the solve's velocities have: w0's there are those of m over rho
  const bool lay = pmy_pack->pmesh->layered && !cub;
  const int n3 = s_.extent_int(2), n2 = s_.extent_int(3), n1 = s_.extent_int(4);
  DvceArray5D<Real> vc;
  if (cub) {
    CsFaceTie(1, 0, 0, 0, r_);   // (FOFC may mark a seam face on one panel only)
    vc = ScratchView<DvceArray5D<Real>>("cln_slipv", s_.extent_int(0), 3, n3, n2, n1);
    par_for("vet_slipv", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0, 2, id.ks, id.ke,
            id.js, id.je, id.is, id.ie,
    KOKKOS_LAMBDA(const int m, const int b, const int k, const int j, const int i) {
      vc(m,b,k,j,i) = w_(m,IVX,k,j,i)*gn.At<CLG_R>(m,b,k,j,i) +
                      w_(m,IVY,k,j,i)*gn.At<CLG_E>(m,b,k,j,i) +
                      w_(m,IVZ,k,j,i)*gn.At<CLG_E>(m,3+b,k,j,i);
    });
    GhostFill(vc, 0, 3, true, 0, 1);
  } else if (lay) {
    vc = ScratchView<DvceArray5D<Real>>("cln_slipv", s_.extent_int(0), 1, n3, n2, n1);
    par_for("vet_slipl", DevExeSpace(), 0, s_.extent_int(0)-1, 0, n3-1, 0, n2-1, 0, n1-1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      vc(m,0,k,j,i) = w_(m,IVX,k,j,i);
    });
    pmy_pack->pmesh->play->FillCC(vc, nullptr, -1, nullptr, 0, 1, true, -1, true, -1, 1);
  }
  for (int d = 0; d < nd; ++d) {
    auto v_ = (lay && d == 0) ? vc : w_;
    const int iv = (lay && d == 0) ? 0 : IVX + d;
    auto f_ = (d == 0) ? fl.uflx->x1f : ((d == 1) ? fl.uflx->x2f : fl.uflx->x3f);
    const int dk = (d == 2), dj = (d == 1), di = (d == 0);
    auto xf = dj ? pmy_pack->pcoord->xx2f : pmy_pack->pcoord->xx1f;
    const bool un = di ? pmy_pack->pmesh->X1Uneven() :
                         (dj && pmy_pack->pmesh->use_grid_stretch_theta);
    par_for("vet_slip", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke + dk,
            id.js, id.je + dj, id.is, id.ie + di,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const Real r = r_(m,d,k,j,i);
      const Real gl = FaceMeanL(xf, un, m, dj ? j : i);
      Real v = 0.0;   // n.(the two cells' mean v)
      if (cub) {
        for (int b = 0; b < 3; ++b) {
          v += gn.At<CLG_N>(m,3*d+b,k,j,i)*(gl*vc(m,b,k-dk,j-dj,i-di) +
                                            (1.0 - gl)*vc(m,b,k,j,i));
        }
      } else {
        v = gl*v_(m,iv,k-dk,j-dj,i-di) + (1.0 - gl)*v_(m,iv,k,j,i);
      }
      const Real s = (r != 0.0) ? f_(m,IDN,k,j,i)/r - v : 0.0;
      s_(m,d,k,j,i) = c2*s + OldPart(c1, s_(m,d,k,j,i));
    });
  }
  // (layered mesh: a coarse interface face has the fine sub-faces' mass flux, so their s)
  if (pmy_pack->pmesh->layered) pmy_pack->pmesh->play->FixFlux(cln_slip, 0, 1);
}

//----------------------------------------------------------------------------------------
//! \fn DvceArray5D<Real> RadiationVet::PdvFaces
//! \brief pdv_implicit: the gas pressure face flux P = p_f v_f of every inner face (m, dir,
//! k, j, i), p_f and v_f the two cells' means (FaceMeanL), p in q's slot 0 (with ghosts);
//! v: hyd, q's slots 1-3 (the face frame); else the iterate's c beta (CLW_BT).  0 on
//! physical boundary faces (the hydro's flux keeps their P: its books unchanged); one
//! value per face (the cubed sphere's tie, the layers' coarse faces)

DvceArray5D<Real> RadiationVet::PdvFaces(const DvceArray5D<Real> &q, const bool hyd) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  auto pf = ScratchView<DvceArray5D<Real>>("cln_pdvf", nmb1 + 1, 3, q.extent_int(2),
                                           q.extent_int(3), q.extent_int(4));
  SolveArgs x = MakeArgs();
  const SolveArgs *px = DevArgs(x, 0);
  for (int d = 0; d < x.nf; ++d) {
    const int dk = (d == 2), dj = (d == 1), di = (d == 0);
    SolveFor("cln_pdvf", nmb1, id.ks, id.ke + dk, id.js, id.je + dj, id.is, id.ie + di,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const SolveArgs &x = *px;
      Real v[2];   // n.v of the low and the high cell
      for (int s = 0; s < 2; ++s) {
        const int kc = k - (1 - s)*dk, jc = j - (1 - s)*dj, ic = i - (1 - s)*di;
        v[s] = hyd ? 0.0 : x.c*FaceNormalPart(x, CLW_BT, d, m, k, j, i, kc, jc, ic);
        for (int b = 0; b < 3 && hyd; ++b) {
          v[s] += (x.cub ? x.g.At<CLG_N>(m,3*d+b,k,j,i) : (b == d))*q(m,1+b,kc,jc,ic);
        }
      }
      const Real gl = (d == 1) ? FaceMeanL(x.x2f, x.x2w, m, j) :
                                 FaceMeanL(x.x1f, x.x1w && d == 0, m, i);
      pf(m,d,k,j,i) = IsBoundaryFace(x, d, m, k, j, i) ? 0.0 :
          (gl*q(m,0,k-dk,j-dj,i-di) + (1.0 - gl)*q(m,0,k,j,i))*(gl*v[0] + (1.0 - gl)*v[1]);
    });
  }
  if (x.cub) CsFaceTie(1, 0, 0, 0, pf, true);
  if (pmy_pack->pmesh->layered) pmy_pack->pmesh->play->FixFlux(pf, 0, 1);
  return pf;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::PdvHydro
//! \brief pdv_implicit, after the hydro's stage update: its energy gets back beta dt div P
//! of its own flux state (w0), so the explicit stages leave the pressure work to the
//! stage solves (uflx keeps the full flux, as the diagnostics read it)

void RadiationVet::PdvHydro(Driver *pdrive, const int stage) {
  if (!cln_pdv) return;
  FluidRef fl = FluidRef::Get(pmy_pack);
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  if (pmy_pack->pmesh->use_cubed_sphere && !cln_init) InitArrays();   // (its basis)
  auto w_ = fl.w0;
  auto u_ = fl.u0;
  auto eos = fl.eos;
  auto wt = fl.wtemp;   // (the ConsToPrim's T, where the EOS keeps it)
  const bool tw = wt.extent_int(0) > nmb1;
  const int n3 = w_.extent_int(2), n2 = w_.extent_int(3), n1 = w_.extent_int(4);
  auto q = ScratchView<DvceArray5D<Real>>("cln_pdvq", nmb1 + 1, 4, n3, n2, n1);
  SolveArgs x = MakeArgs();
  const SolveArgs *px = DevArgs(x, 0);
  SolveFor("cln_pdvh", nmb1, id.ks, id.ke, id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SolveArgs &x = *px;
    const Real d = w_(m,IDN,k,j,i), e = w_(m,IEN,k,j,i);
    q(m,0,k,j,i) = eos.Pressure(d, e, tw ? wt(m,k,j,i) : eos.Temperature(d, e));
    for (int b = 0; b < 3; ++b) {   // (cubed sphere: Cartesian, as FaceSlip's)
      q(m,1+b,k,j,i) = !x.cub ? w_(m,IVX+b,k,j,i) :
          w_(m,IVX,k,j,i)*x.g.At<CLG_R>(m,b,k,j,i) +
          w_(m,IVY,k,j,i)*x.g.At<CLG_E>(m,b,k,j,i) +
          w_(m,IVZ,k,j,i)*x.g.At<CLG_E>(m,3+b,k,j,i);
    }
  });
  GhostFill(q, 0, 4, true, 0, 1);
  auto pf = PdvFaces(q, true);
  const Real bdt = pdrive->beta[stage-1]*pmy_pack->pmesh->dt;
  SolveFor("cln_pdvu", nmb1, id.ks, id.ke, id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SolveArgs &x = *px;
    Real dv = 0.0;
    for (int d = 0; d < x.nf; ++d) {
      dv += DivF(x, d, m, k, j, i, pf(m,d,k,j,i),
                 pf(m,d,k+(d == 2),j+(d == 1),i+(d == 0)));
    }
    u_(m,IEN,k,j,i) += bdt*dv;
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::PdvStage
//! \brief pdv_implicit, each right-hand side of a stage solve: the gas row's old eint
//! (CLW_EI) takes -h div P of the iterate's T and v (Picard in the passes, as sb); the
//! write-back gives the gas exactly that (cln_pdq).  first: the solve's first iterate

void RadiationVet::PdvStage(const bool first) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  FluidRef fl = FluidRef::Get(pmy_pack);
  auto uh = fl.u0;
  auto eos = fl.eos;
  const int n3 = uh.extent_int(2), n2 = uh.extent_int(3), n1 = uh.extent_int(4);
  auto q = ScratchView<DvceArray5D<Real>>("cln_pdvq", nmb1 + 1, 4, n3, n2, n1);
  if (cln_pdq.extent_int(0) != nmb1 + 1) Kokkos::realloc(cln_pdq, nmb1 + 1, n3, n2, n1);
  auto pq = cln_pdq;
  SolveArgs x = MakeArgs();
  const SolveArgs *px = DevArgs(x, 0);
  SolveFor("cln_pdvp", nmb1, id.ks, id.ke, id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    Real e, chi_rho, chi_t, cv;
    eos.ThermoAt(uh(m,IDN,k,j,i), px->w(m,CLW_T,k,j,i), e, q(m,0,k,j,i), chi_rho, chi_t,
                 cv);
  });
  GhostFill(q, 0, 1, true, 0, 1);
  auto pf = PdvFaces(q, false);
  SolveFor("cln_pdvs", nmb1, id.ks, id.ke, id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SolveArgs &x = *px;
    Real dv = 0.0;
    for (int d = 0; d < x.nf; ++d) {
      dv += DivF(x, d, m, k, j, i, pf(m,d,k,j,i),
                 pf(m,d,k+(d == 2),j+(d == 1),i+(d == 0)));
    }
    const Real qp = -x.h*dv;
    x.w(m,CLW_EI,k,j,i) += qp - (first ? 0.0 : pq(m,k,j,i));
    pq(m,k,j,i) = qp;
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::Time2FormStage
//! \brief after the hydro's stage `stage`: the radiation stage start (stage 1 U^n, stage
//! 2 the Heun average of U^n and Y2) and t2inc, which ImplicitSolve adds to form the old
//! vector of the stage solve

void RadiationVet::Time2FormStage(int stage, Real dt) {
  const Real g = kT2G;
  Real c1, c2;
  auto u0_ = u0;
  auto u1_ = u1;
  const int nf1 = static_cast<int>(f0x1.extent(3));
  if (stage == 1) {
    Kokkos::deep_copy(DevExeSpace(), u1, u0);
    Kokkos::deep_copy(DevExeSpace(), t2f1, f0x1);
    if (trans_on) {
      Kokkos::deep_copy(DevExeSpace(), t2f2, f0x2);
      if (trans_x3) {Kokkos::deep_copy(DevExeSpace(), t2f3, f0x3);}
    }
    c1 = t2_a21*dt;
    c2 = 0.0;
  } else {
    int nmb1 = static_cast<int>(u0.extent(0)) - 1;
    int n3 = static_cast<int>(u0.extent(2)), n2 = static_cast<int>(u0.extent(3));
    int n1 = static_cast<int>(u0.extent(4));
    par_for("vet_t2_avg", DevExeSpace(), 0, nmb1, 0, VET_NVAR-1, 0, n3-1, 0, n2-1,
            0, n1-1,
    KOKKOS_LAMBDA(const int m, const int n, const int k, const int j, const int i) {
      u0_(m,n,k,j,i) = 0.5*(u1_(m,n,k,j,i) + u0_(m,n,k,j,i));
    });
    auto avgf = [&](DvceArray4D<Real> &a, DvceArray4D<Real> &b) {
      auto a_ = a;
      auto b_ = b;
      par_for("vet_t2_avgf", DevExeSpace(), 0, static_cast<int>(a.extent(0))-1,
              0, static_cast<int>(a.extent(1))-1, 0, static_cast<int>(a.extent(2))-1,
              0, static_cast<int>(a.extent(3))-1,
      KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
        a_(m,k,j,i) = 0.5*(b_(m,k,j,i) + a_(m,k,j,i));
      });
    };
    avgf(f0x1, t2f1);
    if (trans_on) {
      avgf(f0x2, t2f2);
      if (trans_x3) {avgf(f0x3, t2f3);}
    }
    c1 = t2_c31*dt;
    c2 = t2_c32*dt;
  }
  (void) nf1;
  auto k1_ = t2k1;
  auto k2_ = t2k2;
  auto in_ = t2inc;
  int nmb1 = static_cast<int>(t2inc.extent(0)) - 1;
  int n3 = static_cast<int>(t2inc.extent(2)), n2 = static_cast<int>(t2inc.extent(3));
  int n1 = static_cast<int>(t2inc.extent(4));
  const bool two = (stage != 1);
  par_for("vet_t2_inc", DevExeSpace(), 0, nmb1, 0, VET_T2_NK-1, 0, n3-1, 0, n2-1, 0, n1-1,
  KOKKOS_LAMBDA(const int m, const int n, const int k, const int j, const int i) {
    Real v = c1*k1_(m,n,k,j,i);
    if (two) {v += c2*k2_(m,n,k,j,i);}
    in_(m,n,k,j,i) = v;
  });
  cln_lzc = c1*cln_lzs1 + (two ? c2*cln_lzs2 : 0.0);
  cln_lzr[3] = c1*cln_lzr[1] + (two ? c2*cln_lzr[2] : 0.0);
  cln_lzi[3] = c1*cln_lzi[1] + (two ? c2*cln_lzi[2] : 0.0);
  p_ledger::Inc(c1, two ? c2 : 0.0);
  FluxMemoryInc(two, c1, c2, 0.5, 0.5);
  Time2FaceFct(stage, c1, c2);
  if (stage != 1) Time2StagePos();
  BoundaryEnergyAcc(stage, c1, c2, (stage == 1) ? 0.0 : 0.5, dt);
  t2_solve = (stage == 1) ? VET_T2S_STAGE1 : VET_T2S_STAGE2;
  t2_fail = false;
  nsub = 1;
  dt_sub = g*dt;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::Time2Stash
//! \brief stage-loop start (before Heun stage 1): checkpoints the clean energy-flux
//! memory and ray history

void RadiationVet::Time2Stash() {
  marena_k2live = false;   // (a retried cycle)
  FluxMemoryKeep(true);
  RayHistory(true);
  cln_rk.frs = cln_fref_set;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RayHistory
//! \brief save: keep the rays' history (RayKeep), without dt_retry also opac and K1 (with
//! it: DtRetry::PutBack); else restore it (a stage failed)

void RadiationVet::RayHistory(const bool save) {
  DvceArray5D<Real> *a[7] = {&cln_fvi, &cln_fh, &cln_top, &cln_rr, &cln_rpd, &opac,
                             &t2k1};
  auto &k = cln_rk;
  auto cp = [](auto &d, const auto &s) {
    if (s.size() == 0) {
      d = std::remove_reference_t<decltype(d)>();
      return;
    }
    bool same = d.size() == s.size();
    for (unsigned r = 0; r < s.rank(); ++r) same = same && d.extent(r) == s.extent(r);
    if (!same) {
      d = std::remove_reference_t<decltype(d)>(
          Kokkos::view_alloc(std::string("cln_rk"), Kokkos::WithoutInitializing),
          s.layout());
    }
    Kokkos::deep_copy(d, s);
  };
  // (cln_rfix: no build of the cycle shifts the ring, and each writes the pending Delta
  // before it reads it, so neither is needed back: as the dt_retry checkpoint)
  const bool fix = save ? cln_rfix : k.rfix;
  // (off the cubed sphere, without the reflecting top's memory, cln_fvi is each build's
  // copy of vgd_i, written before it is read: RayFaceSums; as the dt_retry checkpoint)
  const bool fvs = !cln_scmem && !cln_cssc;
  for (int q = 0; q < 7; ++q) {
    if ((fvs && a[q] == &cln_fvi) || (q > 4 && dtr_on) ||
        (fix && (a[q] == &cln_rr || a[q] == &cln_rpd))) {
      k.v[q] = DvceArray5D<Real>();
    } else {
      save ? cp(k.v[q], *a[q]) : cp(*a[q], k.v[q]);
    }
  }
  save ? cp(k.fvd, cln_fvd) : cp(cln_fvd, k.fvd);
  save ? k.fvdm.resize(cln_fvdm.size()) : cln_fvdm.resize(k.fvdm.size());
  for (std::size_t q = 0; q < k.fvdm.size(); ++q) {
    save ? cp(k.fvdm[q], cln_fvdm[q]) : cp(cln_fvdm[q], k.fvdm[q]);
  }
  auto sw = [&](auto &x, auto &y) {if (save) {y = x;} else {x = y;}};
  sw(cln_fvblk, k.fvblk); sw(cln_rb, k.rb); sw(cln_rpb, k.rpb); sw(cln_rbld, k.rbld);
  sw(cln_rpt, k.rpt); sw(cln_rs, k.rs); sw(cln_rguard_sum, k.rg); sw(cln_roff_sum, k.ro);
  sw(cln_rns, k.rns); sw(cln_rok, k.rok); sw(cln_rfix, k.rfix); sw(cln_fvn, k.fvn);
  sw(cln_fvkey, k.fvkey); sw(cln_rcut, k.rcut); sw(cln_rcut_n, k.rcut_n);
  sw(cln_rhist, k.rhist); sw(cln_k1ok, k.k1ok);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::Time2Restore
//! \brief a stage failed: put U^n back (radiation, faces, gas, B, spin) and refresh the
//! hydro; the Driver reruns the Heun stages and takes the step with backward Euler.  The
//! redo reads nothing of the discarded attempt: opac (the pgen's stiff work), K1 (the
//! first iterate, the tolerance) and the rays' beta are U^n's or made again

void RadiationVet::Time2Restore(Driver *pdrive) {
  t2_gt = 0;   // (Time2GasTime)
  marena_k2live = false;   // (the stages' K2 is discarded)
  emag_hold = false;
  Kokkos::deep_copy(DevExeSpace(), u0, u1);
  Kokkos::deep_copy(DevExeSpace(), f0x1, t2f1);
  if (trans_on) {
    Kokkos::deep_copy(DevExeSpace(), f0x2, t2f2);
    if (trans_x3) {Kokkos::deep_copy(DevExeSpace(), f0x3, t2f3);}
  }
  FluidRef fl = FluidRef::Get(pmy_pack);
  if (fl.on) {
    Kokkos::deep_copy(DevExeSpace(), fl.u0, fl.u1);
    // mhd: the field back to U^n (b1 is the stage-1 copy of b0 incl. ghosts)
    if (fl.mhd) {
      mhd::MHD *pm = pmy_pack->pmhd;
      Kokkos::deep_copy(DevExeSpace(), pm->b0.x1f, pm->b1.x1f);
      Kokkos::deep_copy(DevExeSpace(), pm->b0.x2f, pm->b1.x2f);
      Kokkos::deep_copy(DevExeSpace(), pm->b0.x3f, pm->b1.x3f);
    }
    FluidRefresh(pdrive, false);   // (w0; u0 stays U^n's: no second average, no floor)
    Kokkos::deep_copy(DevExeSpace(), fl.u0, fl.u1);
    if (fl.mhd) EmagBuild(1.0);
  }
  // am_vector: the spin reservoir back to U^n (am_spin1)
  if (am_vec) {
    hydro::AmModule *pam = hydro::AmModuleOf(pmy_pack);
    Kokkos::deep_copy(DevExeSpace(), pam->am_spin, pam->am_spin1);
  }
  FluxMemoryKeep(false);
  RayHistory(false);
  // force_reference = clean: a reference the discarded stage 1 set is taken again
  if (force_ref == VET_FREF_CLEAN) cln_fref_set = cln_rk.frs;
  HrTdRedo();
  vgd_tds2ok = false;   // (the discarded stage 2 and its sweep's I^{n+1})
  vgd_td2st[0] = vgd_td2st[1] = -1.0;
  vray_bft = -1.0;   // (VetRayBeta again, of the redo's gas)
  cln_lzp = cln_lzr[4] = cln_lzi[4] = 0.0;   // (the failed stages' pending, LzBook)
  t2_fail = false;
  t2_ok = false;
  t2_nfall += 1.0;
  // the backward-Euler redo is reported, never silent
  if (global_variable::my_rank == 0) {
    std::printf("CLEAN WARNING cycle %d t2s %d: stage solve failed, the step is redone "
                "with backward Euler (stage fallback %.0f)\n", pmy_pack->pmesh->ncycle,
                t2_solve, t2_nfall);
    if (cln_flrun > 0.0 && cln_flrid == 4*pmy_pack->pmesh->ncycle + t2_solve) {
      std::printf("CLEAN WARNING cycle %d t2s %d: the implicit_pos_floor creation %.6e "
                  "of the failed attempt is discarded with it\n", pmy_pack->pmesh->ncycle,
                  t2_solve, cln_flrun);
    }
  }
  cln_flrun = 0.0;
  // the predictor increments were stored by the failed solve: the redo starts cold from
  // U^n (extrapolating them again can grow without bound)
  pred_ok = false;
  pred2_ok = false;
  t2_solve = VET_T2S_NONE;
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::Time2AutoBeBegin
//! \brief time2_auto_be: called by the Driver at the cycle start (after RotNewBlock).
//! A skip step is put in the state the stage fallback leaves (Time2Restore): no valid
//! slope (Heun hydro, then a backward-Euler solve storing K1), cold predictor.  A
//! retried cycle calls it again with the same state.

bool RadiationVet::Time2AutoBeBegin() {
  t2_abe_now = false;
  // t2_beonly: every step (the first too) is a skip step
  const bool bo = t2_beonly;
  if (!bo && (t2_abe <= 0 || t2_abe_left <= 0)) {
    return false;
  }
  if (!bo && !Time2Active()) return false;   // no slope anyway (the BE path follows)
  t2_abe_now = true;
  t2_ok = false;
  t2_fail = false;
  t2_solve = VET_T2S_NONE;
  pred_ok = false;
  pred2_ok = false;
  return true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::Time2AutoBeEnd
//! \brief an accepted cycle of a sdirk2 run.  kind 0 stage step, 1 stage fallback +
//! BE redo, 2 time2_auto_be step, 3 other BE step, 4 discarded dt_retry attempt (timing
//! only); tw_a / tw_b: fenced wall seconds of the attempt or step, and of the redo

void RadiationVet::Time2AutoBeEnd(int kind, Real tw_a, Real tw_b) {
  if (kind == 0) {t2w_clean += tw_a;}
  if (kind == 1) {t2w_fail += tw_a; t2w_redo += tw_b;}
  if (kind == 2) {t2w_abe += tw_a;}
  if (kind == 3) {t2w_be += tw_a;}
  if (kind == 4) {t2w_retry += tw_a; return;}
  const bool was_skip = t2_abe_now;
  t2_abe_now = false;
  if (t2_abe <= 0) return;
  if (kind == 0) {
    if (t2_abe_len > 0) {t2_abe_ntry += 1.0; t2_abe_nok += 1.0;}
    t2_abe_len = 0;
    t2_abe_left = 0;
  } else if (kind == 1) {
    if (t2_abe_len > 0) {t2_abe_ntry += 1.0;}
    t2_abe_len = (t2_abe_len == 0) ? 1 : std::min(2*t2_abe_len, t2_abe);
    t2_abe_left = t2_abe_len;
  } else if (kind == 2 && was_skip) {
    t2_abe_n += 1.0;
    t2_abe_left -= 1;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::RunStage
//! \brief one implicit stage: the vet_* task lists (rad_vet_tasks.cpp)

void RadiationVet::RunStage(Driver *pdrive, const int stage) {
  Mesh *pm = pmy_pack->pmesh;
  pdrive->ExecuteTaskList(pm, "vet_before_stagen", stage);
  pdrive->ExecuteTaskList(pm, "vet_stagen", stage);
  pdrive->ExecuteTaskList(pm, "vet_after_stagen", stage);
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::Time2Stage
//! \brief after the hydro's stage `stage`: the implicit radiation solve of the stage;
//! false: it failed (the step goes back to U^n and through BackwardEuler)

bool RadiationVet::Time2Stage(Driver *pdrive, const int stage) {
  if (stage == 1) {Time2GasTime(pdrive, 1);}   // (sdirk2 only)
  Time2FormStage(stage, pmy_pack->pmesh->dt);
  RunStage(pdrive, 1);
  if (t2_fail) return false;
  if (stage == 1) {
    Time2GasTime(pdrive, 3);
    EbndStage1();
  }
  return true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::Time2Accept
//! \brief both stages accepted: the end of the step's radiation

void RadiationVet::Time2Accept(Driver *pdrive) {
  // sdirk2: U^{n+1} = Y3 is in place and K1 is stored by the stage-2 solve
  t2_solve = radvet::VET_T2S_NONE;
  t2_nstep += 1.0;
  (void) StageTimers(pdrive, 1);
  (void) NewTimeStep(pdrive, 1);
  t2_dtprev = pmy_pack->pmesh->dt;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::BackwardEuler
//! \brief the step's radiation by backward Euler after the hydro stages: no valid slope
//! (first step), a failed stage, or no sdirk2; under sdirk2 it stores K1

void RadiationVet::BackwardEuler(Driver *pdrive) {
  // no valid slope: backward Euler, which stores K1
  t2_solve = VET_T2S_BESTORE;
  int nsub = SetSubsteps(pmy_pack->pmesh->dt);
  // (history: boundary energy)
  BoundaryEnergyAcc(0, 0.0, 0.0, 0.0, pmy_pack->pmesh->dt);
  for (int nst=0; nst<nsub; ++nst) {
    for (int stage=1; stage<=(nstage); ++stage) {
      RunStage(pdrive, stage);
    }
    (void) StageTimers(pdrive, 1);
  }
  (void) NewTimeStep(pdrive, 1);
  t2_solve = VET_T2S_NONE;
  t2_ok = true;
  t2_nbe += 1.0;
  t2_dtprev = pmy_pack->pmesh->dt;
}

}  // namespace radvet
