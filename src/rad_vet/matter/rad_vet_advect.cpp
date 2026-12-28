//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_advect.cpp
//! \brief the gas velocity on the faces that carries E (advect_face = hydro: FaceSlip,
//! from the hydro's mass fluxes).
//!
//!  called from: hydro/hydro_update.cpp, mhd/mhd_update.cpp
//!  calls into: rad_vet_init.cpp, rad_vet_bvals.cpp (GhostFill), rad_vet_seam.cpp
//!  (CsFaceTie), rad_vet_imex.cpp (Time2Active) and others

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
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/solve/rad_vet_face_flux.hpp"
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
//! sdirk2: each stage the slip of its own time, S1 = s1 + g d at t^n + g dt, d = (s2 - s1)
//! of the last step times dt over its dt (kept in 2 bytes), S2 = ((s1 + s2)/2 -
//! (1 - g) S1)/g: with the weights 1 - g and g the Heun step's sum for any d, and S2 = s2
//! where d is this step's.  (With s1 itself in stage 1, S2 was the slip of t^n + 1.71 dt
//! and F first order in time.)  A backward-Euler step takes the sum of the integrator's
//! stages itself.  Cubed sphere: the cells' v is Cartesian and exchanged as the advective
//! coefficients are (the hydro's seam ghosts are interpolated); a seam face's rho_f is the
//! two panels' mean (CsFaceTie), as its flux is without the shared seam flux (two solves,
//! RecvFlux).  A physical face with an imposed flux: s is the mass flux's velocity itself
//! (HrPi: 0 at a closed wall, whatever its cell does)

void RadiationVet::FaceSlip(Driver *pdrive, const int stage) {
  const FluidRef fl = FluidRef::Get(pmy_pack);
  auto &id = pmy_pack->pmesh->mb_indcs;
  auto s_ = cln_slip;
  auto d_ = cln_slipd;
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
  const Real dt = pmy_pack->pmesh->dt;
  const Real rd = (t2 && stage == 1 && cln_slipdt > 0.0) ? dt/cln_slipdt : 1.0;
  if (t2 || stage == 2) {cln_slipdt = dt;}
  // (what it holds beyond the slip s of this hydro stage: SlipOwnTime)
  const bool own = t2 && stage == 2;
  auto o_ = own ? ScratchView<DvceArray5D<Real>>("cln_slipo", s_.extent_int(0),
                      3, s_.extent_int(2), s_.extent_int(3),
                      s_.extent_int(4))
                : DvceArray5D<Real>();
  const int nd = pmy_pack->pmesh->three_d ? 3 : (pmy_pack->pmesh->multi_d ? 2 : 1);
  const bool cub = pmy_pack->pmesh->use_cubed_sphere;
  if (cub && !cln_init) InitArrays();   // (its basis, before the first solve)
  const EndBcs eb = EndBcs::Of(MakeArgs());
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
    vc = ScratchView<DvceArray5D<Real>>("cln_slipv", s_.extent_int(0), 3, n3, n2, n1);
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
    const int lo = dk ? id.ks : (dj ? id.js : id.is);
    const int hi = 1 + (dk ? id.ke : (dj ? id.je : id.ie));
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
      Real s = (r != 0.0) ? f_(m,IDN,k,j,i)/r - v : 0.0;
      const int n = dk ? k : (dj ? j : i);
      if ((n == lo && FaceBc(eb, m, 2*d) == VET_IBC_FLUX) ||
          (n == hi && FaceBc(eb, m, 2*d+1) == VET_IBC_FLUX)) {
        s = f_(m,IDN,k,j,i)/((r != 0.0) ? r : gl*w_(m,IDN,k-dk,j-dj,i-di) +
                                              (1.0 - gl)*w_(m,IDN,k,j,i));
      }
      if (t2 && stage == 1) {
        const Real h = rd*d_(m,d,k,j,i);
        d_(m,d,k,j,i) = h;
        s_(m,d,k,j,i) = s + g*d_(m,d,k,j,i);
      } else if (t2) {
        const Real h = s_(m,d,k,j,i), s1 = h - g*d_(m,d,k,j,i);
        const Real x = (0.5*(s1 + s) - (1.0 - g)*h)/g;
        s_(m,d,k,j,i) = x;
        d_(m,d,k,j,i) = s - s1;
      } else {
        if (stage == 2) {d_(m,d,k,j,i) = s - s_(m,d,k,j,i);}   // (rk2's)
        s_(m,d,k,j,i) = c2*s + OldPart(c1, s_(m,d,k,j,i));
      }
      if (own) o_(m,d,k,j,i) = s_(m,d,k,j,i) - s;
      if (sfo) {   // (AdvectLight: a first-order face of either stage)
        const int b = 1 << d, o = fo_(m,k,j,i);
        fo_(m,k,j,i) = (r == 0.0 || (c1 != 0.0 && (o & b))) ? (o | b) : (o & ~b);
      }
    });
  }
  // (layered mesh: a coarse interface face has the fine sub-faces' mass flux, so their s)
  if (pmy_pack->pmesh->layered) {
    // (S and d of x1 as numbers; the copy lies over the velocities, which are read)
    auto t = ScratchView<DvceArray5D<Real>>("cln_slipv", s_.extent_int(0), 3, n3, n2, n1);
    par_for("vet_slipt", DevExeSpace(), 0, s_.extent_int(0)-1, 0, n3-1, 0, n2-1, 0, n1-1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      t(m,0,k,j,i) = s_(m,0,k,j,i);
      t(m,1,k,j,i) = d_(m,0,k,j,i);
    });
    pmy_pack->pmesh->play->FixFlux(t, 0, 2);
    par_for("vet_slipu", DevExeSpace(), 0, s_.extent_int(0)-1, 0, n3-1, 0, n2-1, 0, n1-1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      s_(m,0,k,j,i) = t(m,0,k,j,i);
      d_(m,0,k,j,i) = t(m,1,k,j,i);
    });
    if (own) pmy_pack->pmesh->play->FixFlux(o_, 0, 1);
  }
}

//----------------------------------------------------------------------------------------
//! \fn bool ClosedEnd
//! \brief no gas crosses this end of the mesh: a mirror, or the user's inner wall if the
//! hydro closes it (cl: wall_closed_ix1)

KOKKOS_INLINE_FUNCTION
bool ClosedEnd(const BoundaryFlag b, const bool cl) {
  return b == BoundaryFlag::reflect || (cl && b == BoundaryFlag::user);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::StageWork
//! \brief sdirk2's stage 1: the compression of the solve's own velocity change.  The gas
//! that enters stage 1 was compressed at v^n, yet its slope K1 is the exchange's at t^n +
//! g dt: with T held by the exchange, K1 took the missing -h p div (v - v^n) for a
//! heating and E was first order in time.  The gas row's old eint (CLW_EI) takes it, p
//! and v of the iterate (Picard in the passes, as sb); it is no energy: the gas gets only
//! what the light gives (WriteBack), the pressure's work and force are the hydro's, one
//! flux.  The flux state of the hydro's stage 2 takes it over the whole step
//! (Time2GasTime). v - v^n is no velocity: the same in every frame.  first: the solve's
//! first iterate.
//! Its divergence takes the change of the faces' velocity as the hydro has it, HLLC's
//! contact speed of the limited states: any other mean of the cells leaves a share of the
//! error (.19 on 16 cells a wave with the plain mean) that no smaller step takes away.
//! Limit: beside the pole of a full sphere the slope in theta is 0 (the ghost is the
//! cell itself, not the one across the pole)

bool RadiationVet::StageWorkOn() const {
  return cln_stnok && !cln_vzero && t2_solve == VET_T2S_STAGE1;
}

void RadiationVet::StageWork(const bool first) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  FluidRef fl = FluidRef::Get(pmy_pack);
  auto uh = fl.u0;
  auto un = fl.u1;   // (U^n: w0 is the hydro's stage state here)
  auto fx1 = fl.uflx->x1f;
  auto eos = fl.eos;
  auto &bcs = pmy_pack->pmb->mb_bcs;
  const int n3 = uh.extent_int(2), n2 = uh.extent_int(3), n1 = uh.extent_int(4);
  auto q = ScratchView<DvceArray5D<Real>>("cln_stwq", nmb1 + 1, 10, n3, n2, n1);
  if (cln_stw.extent_int(0) != nmb1 + 1) RV_REALLOC(cln_stw, nmb1 + 1, n3, n2, n1);
  auto pq = cln_stw, pn = cln_stn;
  SolveArgs x = MakeArgs();
  const SolveArgs *px = DevArgs(x, 0);
  SolveFor("cln_stwq", nmb1, id.ks, id.ke, id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SolveArgs &x = *px;
    Real p[3];   // (the face frame, as CLW_BT's)
    FaceFrameGasMomentum(x, un, m, k, j, i, p);
    for (int b = 0; b < 3; ++b) {
      q(m,b,k,j,i) = x.c*x.w(m,CLW_BT+b,k,j,i);
      q(m,3+b,k,j,i) = p[b]/un(m,IDN,k,j,i);
    }
    const Real d = uh(m,IDN,k,j,i), t = x.w(m,CLW_T,k,j,i);
    const Real em = x.mhd ? x.emag(m,k,j,i) : 0.0;
    Real e, pg, chi_rho, chi_t, cv;
    eos.ThermoAt(d, t, e, pg, chi_rho, chi_t, cv);
    q(m,6,k,j,i) = pg + em;
    q(m,7,k,j,i) = pn(m,k,j,i);
    q(m,8,k,j,i) = sqrt(d*(pg*(chi_rho + SQR(chi_t)*pg/(d*cv*t)) + 2.0*em));
  });
  GhostFill(q, 0, 9, true, 0, 2);
  // a closed wall's ghost: v normal to it odd, as the hydro's mirror state (cs: v is
  // Cartesian)
  const bool cl1 = fl.mhd ? pmy_pack->pmhd->wall_closed_ix1 :
                            pmy_pack->phydro->wall_closed_ix1;
  SolveFor("cln_stwg", nmb1, id.ks, id.ke, id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SolveArgs &x = *px;
    for (int d = 0; d < x.nf; ++d) {
      const int c = (d == 0) ? i : (d == 1) ? j : k;
      for (int s = 0; s < 2; ++s) {
        const int e = (d == 0) ? (s ? x.ie : x.is) : (d == 1) ? (s ? x.je : x.js) :
                                 (s ? x.ke : x.ks), o = 2*s - 1;
        if (c != e || !ClosedEnd(bcs.d_view(m,2*d+s), cl1 && d + s == 0)) continue;
        for (int a = 0; a < 6; a += 3) {   // v - 2 n (n.v)
          Real n[3], vn = 0.0;
          for (int b = 0; b < 3; ++b) {
            n[b] = NumFaceDirs(x, b, d, m, k + s*(d == 2), j + s*(d == 1),
                               i + s*(d == 0));
            vn += n[b]*q(m,a+b,k,j,i);
          }
          for (int b = 0; b < 3; ++b) {
            q(m,a+b,k + o*(d == 2),j + o*(d == 1),i + o*(d == 0)) =
                q(m,a+b,k,j,i) - 2.0*n[b]*vn;
          }
        }
      }
    }
  });
  DvceArray3D<Real> snx, sny;   // (cs: the sine of the panel's angle at the faces)
  if (cs_geom) {
    snx = pmy_pack->pcoord->GnomonicTrigFaceXi().sn;
    sny = pmy_pack->pcoord->GnomonicTrigFaceEta().sn;
  }
  SolveFor("cln_stws", nmb1, id.ks, id.ke, id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SolveArgs &x = *px;
    Real dv = 0.0;
    for (int d = 0; d < x.nf; ++d) {
      const int dk = (d == 2), dj = (d == 1), di = (d == 0);
      Real vf[2];
      for (int s = 0; s < 2; ++s) {   // the low and the high face
        const int kf = k + s*dk, jf = j + s*dj, f = i + s*di;
        auto dot = [&](const int c0, const int o) {   // (along the face's normal)
          const int kc = kf + o*dk, jc = jf + o*dj, ic = f + o*di;
          if (!x.cub) return q(m,c0+d,kc,jc,ic);
          // the hydro's own: the cell's component on the panel's tangent, by the face's
          // sine
          Real r = 0.0, p = 0.0, c = 0.0;
          for (int b = 0; b < 3; ++b) {
            const Real v = q(m,c0+b,kc,jc,ic);
            if (d == 0) {
              r += NumFaceDirs(x, b, 0, m, kf, jf, f)*v;
            } else {
              const Real e = x.g(m,CLG_E+3*(d-1)+b,kc,jc,ic);
              const Real g = x.g(m,CLG_E+3*(2-d)+b,kc,jc,ic);
              r += e*v;
              p += g*v;
              c += e*g;
            }
          }
          return (d == 0) ? r : (r - c*p)/(1.0 - c*c)*((d == 1) ? snx : sny)(m,kf,jf);
        };
        if (IsBoundaryFace(x, d, m, kf, jf, f)) {   // an open end moves with its cell
          // (an open end that the hydro shuts against inflow: moving gas, no mass flux)
          const Real v0 = dot(3, -s);
          const bool shut = ClosedEnd(bcs.d_view(m,2*d+s), cl1 && d + s == 0) ||
                            (d == 0 && v0 != 0.0 && fx1(m,IDN,kf,jf,f) == 0.0);
          vf[s] = shut ? 0.0 : dot(0, -s) - v0;
          continue;
        }
        // the change of the hydro's own face velocity, HLLC's contact speed (rho c: z)
        //   (z_L v_L + z_R v_R - (p_R - p_L))/(z_L + z_R)
        // of its limited face states
        const int ng = (x.mg && d > 0) ? x.mf(m,i) : 1;
        const bool don = ng > 1 || (x.sfo.size() > 0 && ((x.sfo(m,kf,jf,f) >> d) & 1));
        Real nu = 0.0, z = 0.0;
        for (int a = 0; a < 2; ++a) {   // (the cell below the face, the cell above it)
          auto side = [&](const auto &e) {
            return don ? e(a - 1) : LimitedFace(x, d, m, jf, f, a == 0, 1, e);
          };
          auto vn = [&](const int o) {return dot(0, o);};
          auto v0 = [&](const int o) {return dot(3, o);};
          auto pn = [&](const int o) {return q(m,6,kf+o*dk,jf+o*dj,f+o*di);};
          auto p0 = [&](const int o) {return q(m,7,kf+o*dk,jf+o*dj,f+o*di);};
          const Real za = q(m,8,kf+(a-1)*dk,jf+(a-1)*dj,f+(a-1)*di);
          nu += za*(side(vn) - side(v0)) + (a ? -1.0 : 1.0)*(side(pn) - side(p0));
          z += za;
        }
        vf[s] = nu/z;
      }
      dv += DivF(x, d, m, k, j, i, vf[0], vf[1]);
    }
    Real e, p, chi_rho, chi_t, cv;
    eos.ThermoAt(uh(m,IDN,k,j,i), x.w(m,CLW_T,k,j,i), e, p, chi_rho, chi_t, cv);
    q(m,9,k,j,i) = -x.h*p*dv;
  });
  MlatMean(q, 9);   // (merged groups: one gas row)
  SolveFor("cln_stwe", nmb1, id.ks, id.ke, id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real qp = q(m,9,k,j,i);
    px->w(m,CLW_EI,k,j,i) += qp - (first ? 0.0 : pq(m,k,j,i));
    pq(m,k,j,i) = qp;
  });
  cln_stwok = true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::StageWorkStart
//! \brief StageWork's pressure at t^n (gas and field), before the stage has its own B.
//! (A restart's first step comes here before SolveBegin: no SolveArgs, no cln_feedback.)
//! None with an advect solver: there is no pressure's work

void RadiationVet::StageWorkStart() {
  auto *ph = pmy_pack->phydro;
  auto *pm = pmy_pack->pmhd;
  const bool adv = (pm != nullptr) ? pm->rsolver_method == MHD_RSolver::advect :
                                     ph->rsolver_method == Hydro_RSolver::advect;
  cln_stnok = gas_feedback && !cln_vzero && !adv;
  if (!cln_stnok) return;
  auto &id = pmy_pack->pmesh->mb_indcs;
  FluidRef fl = FluidRef::Get(pmy_pack);
  auto un = fl.u1;
  auto eos = fl.eos;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  if (cln_stn.extent_int(0) != nmb1 + 1) {
    RV_REALLOC(cln_stn, nmb1 + 1, un.extent_int(2), un.extent_int(3), un.extent_int(4));
  }
  const bool etg = fl.use_etotgrav, mh = fl.mhd, csk = cs_geom;
  if (mh) EmagBuild(0.0);   // (of B^n)
  auto pn = cln_stn;
  auto phc = fl.phicc0;
  auto em_ = emag0;
  auto ccl = pmy_pack->pcoord->cos_cell;
  par_for("vet_stn", DevExeSpace(), 0, nmb1, id.ks, id.ke, id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real d = un(m,IDN,k,j,i), em = mh ? em_(m,k,j,i) : 0.0;
    const Real eint = un(m,IEN,k,j,i) - CsKeMom(un(m,IM1,k,j,i), un(m,IM2,k,j,i),
                      un(m,IM3,k,j,i), csk ? ccl(m,k,j) : 0.0)/d -
                      (etg ? d*phc(m,k,j,i) : 0.0) - em;
    Real e, pg, chi_rho, chi_t, cv;
    eos.ThermoAt(d, eos.Temperature(d, fmax(eint, 0.0)), e, pg, chi_rho, chi_t, cv);
    pn(m,k,j,i) = pg + em;
  });
}

}  // namespace radvet
