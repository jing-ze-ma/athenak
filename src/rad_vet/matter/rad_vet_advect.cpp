//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_advect.cpp
//! \brief the gas velocity on the faces that carries E (advect_face = hydro: FaceSlip,
//! from the hydro's mass fluxes) and the implicit pdV work (PdvFaces, PdvHydro,
//! PdvStage).
//!
//!  called from: hydro/hydro_update.cpp, mhd/mhd_update.cpp, rad_vet_imex.cpp,
//!    rad_vet_rhs.cpp

#include <algorithm>
#include <cmath>
#include <string>

#include "athena.hpp"
#include "globals.hpp"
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
#include "utils/imex_sdirk2.hpp"
#include "utils/scratch_view.hpp"

namespace radvet {

namespace {

const Real kT2G = imex_sdirk2::Gamma();   // shared tableau

}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FaceSlip
//! \brief advect_face = hydro, called by the gas's update with the fluxes that move the
//! mass: s = F_rho/rho_f - n.(the cells' mean v) of hydro stage `stage` (its w0; rho_f
//! the donor's face density, Hydro::rhof), into cln_slip for the next implicit solve.
//! sdirk2: s1 in stage 1 and (s2/2 - (1/2 - g) s1)/g in stage 2, whose weights 1 - g and
//! g then add up to the Heun step's (s1 + s2)/2; a backward-Euler step takes the sum of
//! the integrator's stages itself.  Cubed sphere: the cells' v is Cartesian and exchanged
//! as the advective coefficients are (the hydro's seam ghosts are interpolated); a seam
//! face's rho_f is the two panels' mean (CsFaceTie), as its flux is without the shared
//! seam flux (two solves, RecvFlux)

void RadiationVet::FaceSlip(Driver *pdrive, const int stage) {
  const FluidRef fl = FluidRef::Get(pmy_pack);
  auto &id = pmy_pack->pmesh->mb_indcs;
  auto s_ = cln_slip;
  auto fo_ = cln_sfo;
  const bool sfo = fo_.size() > 0;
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
        w0[q] = pdrive->gam0[s]*w0[q] + pdrive->gam1[s]*w1[q] +
                ((q == s) ? pdrive->beta[s] : 0.0);
      }
    }
    c2 = w0[stage-1];
    c1 = (stage == 1) ? 0.0 : 1.0;
  }
  if (t2 && stage == 2) {c2 = 0.5/g; c1 = 1.0 - 0.5/g;}
  // (stage 2: what it holds beyond the slip s2 of its own time: SlipOwnTime)
  const bool own = t2 && stage == 2;
  auto o_ = own ? ScratchView<DvceArray5D<Real>>("cln_slipo", s_.extent_int(0),
                      s_.extent_int(1), s_.extent_int(2), s_.extent_int(3),
                      s_.extent_int(4))
                : DvceArray5D<Real>();
  const int nd = pmy_pack->pmesh->three_d ? 3 : (pmy_pack->pmesh->multi_d ? 2 : 1);
  const bool cub = pmy_pack->pmesh->use_cubed_sphere;
  if (cub && !cln_init) InitArrays();   // (its basis, before the first solve)
  auto gn = cln_gn;
  // the cells' v_1 across a layer interface, and on the cubed sphere all of v
  // (Cartesian), from the ghosts the solve's velocities have: w0's there are those of m
  // over rho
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
      if (own) o_(m,d,k,j,i) = c1*(s_(m,d,k,j,i) - s);   // (c1 + c2 = 1)
      s_(m,d,k,j,i) = c2*s + OldPart(c1, s_(m,d,k,j,i));
      if (sfo) {   // (AdvectLight: a first-order face of either stage)
        const int b = 1 << d, o = fo_(m,k,j,i);
        fo_(m,k,j,i) = (r == 0.0 || (c1 != 0.0 && (o & b))) ? (o | b) : (o & ~b);
      }
    });
  }
  // (layered mesh: a coarse interface face has the fine sub-faces' mass flux, so their s)
  if (pmy_pack->pmesh->layered) {
    pmy_pack->pmesh->play->FixFlux(cln_slip, 0, 1);
    if (own) pmy_pack->pmesh->play->FixFlux(o_, 0, 1);
  }
}

//----------------------------------------------------------------------------------------
//! \fn DvceArray5D<Real> RadiationVet::PdvFaces
//! \brief implicit pdv: the gas pressure face flux P = p_f v_f of every inner face (m,
//! dir, k, j, i), p_f and v_f the two cells' means (FaceMeanL), p in q's slot 0 (with
//! ghosts); v: hyd, q's slots 1-3 (the face frame); else the iterate's c beta (CLW_BT).
//! 0 on physical boundary faces (the hydro's flux keeps their P: its books unchanged);
//! one value per face (the cubed sphere's tie, the layers' coarse faces)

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
          (gl*q(m,0,k-dk,j-dj,i-di) + (1.0 - gl)*q(m,0,k,j,i))*
          (gl*v[0] + (1.0 - gl)*v[1]);
    });
  }
  if (x.cub) CsFaceTie(1, 0, 0, 0, pf, true);
  if (pmy_pack->pmesh->layered) pmy_pack->pmesh->play->FixFlux(pf, 0, 1);
  return pf;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::PdvHydro
//! \brief implicit pdv, after the hydro's stage update: its energy gets back beta dt div
//! P of its own flux state (w0), so the explicit stages leave the pressure work to the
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
//! \brief implicit pdv, each right-hand side of a stage solve: the gas row's old eint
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
  if (cln_pdq.extent_int(0) != nmb1 + 1) RV_REALLOC(cln_pdq, nmb1 + 1, n3, n2, n1);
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
    q(m,0,k,j,i) = -x.h*dv;
  });
  MlatMean(q, 0);
  SolveFor("cln_pdve", nmb1, id.ks, id.ke, id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real qp = q(m,0,k,j,i);
    px->w(m,CLW_EI,k,j,i) += qp - (first ? 0.0 : pq(m,k,j,i));
    pq(m,k,j,i) = qp;
  });
}

}  // namespace radvet
