//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file general_hyd_floors.cpp
//! \brief ConsToPrimFloors() of GeneralHydro and GeneralMHD, the inversion used when a
//! floor switch of EOS_Data (dfloor_keep_velocity, vceil, floor_from_ekin,
//! efloor_from_ekin, efloor_as_tfloor) is on: one kernel, templated over the fluid, and
//! compiled apart from general_hyd.cpp so that the default kernel keeps its arithmetic
//! bitwise (EOS_Data::floors_legacy); changes meant for the default path go into both.
//! Under <mhd> it sees E - |B|^2/2: a floor may take kinetic energy, never the field's,
//! which only the EMFs may change (div B = 0).

#include <float.h>

#include <iostream>
#include <string>

#include "athena.hpp"
#include "coordinates/cell_locations.hpp"
#include "mesh/mesh.hpp"
#include "hydro/hydro.hpp"
#include "mhd/mhd.hpp"
#include "coordinates/coordinates.hpp"
#include "units/units.hpp"
#include "eos/eos.hpp"
#include "eos/general_c2p_hyd.hpp"
#include "eos/general_c2p_mhd.hpp"
#include "eos/ideal_c2p_hyd.hpp"

namespace {

//! the hydro's cell field: none (CellField's interface)
struct NoField {
  static constexpr bool on = false;
  KOKKOS_INLINE_FUNCTION
  void Get(const int, const int, const int, const int, Real &, Real &, Real &) const {}
  template <class U>
  KOKKOS_INLINE_FUNCTION
  bool AlfvenFloor(U &, const EOS_Data &, const int, const int, const int, const Real,
                   const Real, const Real, bool &) const {return false;}
};

//----------------------------------------------------------------------------------------
//! \fn void C2PFloors()
//! \brief Converts conserved into primitive variables with the floor switches active;
//! same contract as ConsToPrim().  flu: Hydro or MHD, nfl its fluid variables, bcc the
//! cell-centered field written (MHD)

template <class F, class B>
void C2PFloors(F &flu, EquationOfState *peos, const int nfl, const char *name,
               DvceArray5D<Real> &cons, DvceArray5D<Real> &prim, const B &fld,
               const DvceArray5D<Real> &bcc, const bool only_testfloors,
               const int il, const int iu, const int jl, const int ju,
               const int kl, const int ku) {
  MeshBlockPack *pmy_pack = peos->pmy_pack;
  const int nhyd  = nfl;
  int &nscal = flu.nscalars;
  int &nmb = pmy_pack->nmb_thispack;
  auto &eos = peos->eos_data;
  auto &fofc_ = flu.fofc;
  auto &wder_ = flu.wder;
  auto &wtemp_ = flu.wtemp;
  const bool keepv_defer_ = eos.dfloor_keep_velocity && eos.defer_cons_floors;
  auto dfl_fv_ = flu.dfl_fv;

  const int ni   = (iu - il + 1);
  const int nji  = (ju - jl + 1)*ni;
  const int nkji = (ku - kl + 1)*nji;
  const int nmkji = nmb*nkji;

  int nfloord_=0, nfloore_=0, nfloort_=0, nceilv_=0, ntclamp_=0, ntset_=0;
  Real efloor_de_=0.0;
  Real vceil_de_=0.0;
  Real dfloor_ke_=0.0;
  const bool kvtally = eos.dfloor_keep_velocity && !eos.defer_cons_floors;
  // floor_from_ekin on Cartesian: phi_hat = (-y, x)/R of the cell, whose momentum (L_z
  // about z) EkinScaleTo keeps
  const bool fphi_ = eos.ekin_heat && !eos.ekin_keep_x3 && !eos.defer_cons_floors;
  auto mbs_ = pmy_pack->pmb->mb_size;
  auto &ind_ = pmy_pack->pmesh->mb_indcs;
  const int is_ = ind_.is, js_ = ind_.js, nx1_ = ind_.nx1, nx2_ = ind_.nx2;
  auto &mbc_ = pmy_pack->pmesh->mesh_bcs;
  const bool per1_ = fphi_ && mbc_[BoundaryFace::inner_x1] == BoundaryFlag::periodic;
  const bool per2_ = fphi_ && mbc_[BoundaryFace::inner_x2] == BoundaryFlag::periodic;
  const RegionSize ms_ = pmy_pack->pmesh->mesh_size;
  const Real lx1_ = ms_.x1max - ms_.x1min, lx2_ = ms_.x2max - ms_.x2min;
  Real fdm_ = 0.0, fde_ = 0.0;   // mass and energy created by the floors
  int fdn_ = 0;   // active cells the density floor raised
  const auto fvw_ = peos->FloorVol();
  // LaunchBounds<256, 2> on CUDA as in general_hyd.cpp; HIP keeps the default policy,
  // since there the sums depend on the block size
#if defined(KOKKOS_ENABLE_CUDA)
  using C2pPol = Kokkos::RangePolicy<DevExeSpace, Kokkos::LaunchBounds<256, 2>>;
#else
  using C2pPol = Kokkos::RangePolicy<>;
#endif
  Kokkos::parallel_reduce(name, C2pPol(DevExeSpace(), 0, nmkji),
  KOKKOS_LAMBDA(const int &idx, int &sumd, int &sume, int &sumt, int &sumv,
                int &sumc, int &sumts, Real &sumde, Real &sumvde, Real &sumdke,
                Real &sdm_, Real &sde_, int &sdn_) {
    int m = (idx)/nkji;
    int k = (idx - m*nkji)/nji;
    int j = (idx - m*nkji - k*nji)/ni;
    int i = (idx - m*nkji - k*nji - j*ni) + il;
    j += jl;
    k += kl;

    // load single state conserved variables
    HydCons1D u;
    u.d  = cons(m,IDN,k,j,i);
    u.mx = cons(m,IM1,k,j,i);
    u.my = cons(m,IM2,k,j,i);
    u.mz = cons(m,IM3,k,j,i);
    u.e  = cons(m,IEN,k,j,i);
    const Real d0_ = u.d, e0_ = u.e;

    // the gas's energy: E less the field's (none: 0)
    Real bx = 0.0, by = 0.0, bz = 0.0;
    fld.Get(m, k, j, i, bx, by, bz);
    const Real e_m = 0.5*(SQR(bx) + SQR(by) + SQR(bz));
    u.e -= e_m;
    const Real eg0 = u.e;
    bool vanoin_used = false;
    const bool vafloor_used = fld.AlfvenFloor(u, eos, m, k, j, bx, by, bz, vanoin_used);

    // call c2p function, which also returns the derived quantities (general_c2p_hyd.hpp)
    HydPrim1D w;
    Real pgas, g1;
    Real temp;
    bool dfloor_used=false, efloor_used=false, tfloor_used=false, mom_scaled=false;
    bool vceil_used=false, vceil_test=false, tclamp_used=false, tset_used=false;
    Real efloor_de=0.0;
    Real vceil_de=0.0;
    Real dfloor_fv=1.0;
    // floor-test pass (FOFC): a non-finite or non-positive trial state has no
    // temperature; flag the cell and skip the solve
    if (only_testfloors) {
      if (!Kokkos::isfinite(u.d) || !Kokkos::isfinite(u.mx) ||
          !Kokkos::isfinite(u.my) || !Kokkos::isfinite(u.mz) ||
          !Kokkos::isfinite(u.e) || (u.d <= 0.0) || (u.e <= 0.0)) {
        fofc_(m,k,j,i) = true;
        sumd++;
        return;
      }
    }
    // kinetic energy removed by dfloor_keep_velocity (output only)
    const Real ke_in = (kvtally && u.d > 0.0)
        ? 0.5*(SQR(u.mx) + SQR(u.my) + SQR(u.mz))/u.d : 0.0;
    // the cached temperature in this cell warm starts the T(d,e) root find
    Real phx = 0.0, phy = 0.0;
    if (fphi_) {
      auto &sz = mbs_.d_view(m);
      Real x = CellCenterX(i - is_, nx1_, sz.x1min, sz.x1max);
      Real y = CellCenterX(j - js_, nx2_, sz.x2min, sz.x2max);
      // (a ghost across a periodic wrap is its owner: the owner's position)
      if (per1_) x += (x < ms_.x1min) ? lx1_ : ((x > ms_.x1max) ? -lx1_ : 0.0);
      if (per2_) y += (y < ms_.x2min) ? lx2_ : ((y > ms_.x2max) ? -lx2_ : 0.0);
      const Real r = sqrt(x*x + y*y);
      if (r > 0.0) {
        phx = -y/r;
        phy = x/r;
      }
    }
    SingleC2P_GeneralHyd(u, eos, w, wtemp_(m,k,j,i), temp, pgas, g1,
                         dfloor_used, efloor_used, tfloor_used, efloor_de, mom_scaled,
                         dfloor_fv, vceil_used, vceil_test, tclamp_used, tset_used,
                         vceil_de, phx, phy);
    dfloor_used = dfloor_used || vafloor_used;
    mom_scaled = mom_scaled || vanoin_used;
    // (E with the field's; a gas energy that no floor moved keeps E's bits)
    const Real et = (u.e == eg0) ? e0_ : u.e + e_m;
    // dfloor_keep_velocity on the cubed sphere: GnomonicEquiangleRaiseVel applies the
    // metric part of the correction with fv per cell (not on the floor-test pass, which
    // is followed by no RaiseVel)
    if (keepv_defer_ && !only_testfloors) dfl_fv_(m,k,j,i) = dfloor_fv;
    sumde += efloor_de;
    // the energy the velocity ceiling clipped: see EventCounters::vceil_de
    sumvde += vceil_de;
    if (kvtally && !only_testfloors && dfloor_fv < 1.0) {
      // (floor_from_ekin: pf phi_hat kept, (1 - fv^2) pf^2/(2 dfloor) of KE not removed)
      const Real pf = (eos.ekin_heat && dfloor_fv > 0.0) ? cons(m,IM1,k,j,i)*phx +
          cons(m,IM2,k,j,i)*phy + (eos.ekin_keep_x3 ? cons(m,IM3,k,j,i) : 0.0) : 0.0;
      sumdke += (1.0 - dfloor_fv*dfloor_fv*dfloor_fv)*ke_in -
                0.5*(1.0 - dfloor_fv*dfloor_fv)*pf*pf/eos.dfloor;
    }

    // set FOFC flag and quit loop if this function called only to check floors
    if (only_testfloors) {
      // the velocity ceiling counts as a floor event for FOFC (see ideal_hyd_floors.cpp)
      // (cubed sphere: the deferred floors and the ceiling are tested on the metric
      // state by Hydro/MHD::FOFC after this pass; here e_k is Cartesian)
      if (dfloor_used || (!eos.defer_cons_floors &&
                            (efloor_used || tfloor_used || vceil_test))) {
        fofc_(m,k,j,i) = true;
        sumd++;  // use dfloor as counter for when either is true
      }
    } else {
      // update counter, reset conserved if floor was hit
      if (dfloor_used) {
        // <hydro>/floor_tracer: the floor's mass joins the floor-mass scalar
        if (eos.ifltr >= 0) cons(m,eos.ifltr,k,j,i) += u.d - cons(m,IDN,k,j,i);
        cons(m,IDN,k,j,i) = u.d;
        // <mhd>/xe_tracer: keep the specific y of the cell (an empty cell keeps s)
        if (B::on && eos.ixe >= 0 && d0_ > 0.0) cons(m,eos.ixe,k,j,i) *= u.d/d0_;
        sumd++;
        if (fvw_(m,k,j,i) > 0.0) sdn_++;   // (an active cell)
      }
      if (efloor_used) {
        cons(m,IEN,k,j,i) = et;
        sume++;
      }
      // efloor_from_ekin (and dfloor_keep_velocity) rescaled the momentum: write it back
      if (mom_scaled) {
        cons(m,IM1,k,j,i) = u.mx;
        cons(m,IM2,k,j,i) = u.my;
        cons(m,IM3,k,j,i) = u.mz;
      }
      // dfloor_keep_velocity off the cubed sphere: write back the energy the c2p removed
      // with the kinetic energy
      if (((dfloor_fv < 1.0 || vceil_used) && !eos.defer_cons_floors) || vanoin_used) {
        cons(m,IEN,k,j,i) = et;
      }
      if (vceil_used) {
        sumv++;
      }
      if (tfloor_used) {
        cons(m,IEN,k,j,i) = et;
        sumt++;
      }
      // the inversion was clamped to the table's temperature range
      if (tclamp_used) {
        sumc++;
      }
      // efloor_as_tfloor rebuilt e from the temperature: the conserved energy follows
      // (off the cubed sphere; there GnomonicEquiangleRaiseVel writes it)
      if (tset_used) {
        if (!eos.defer_cons_floors) cons(m,IEN,k,j,i) = et;
        sumts++;
      }
      // store primitive state in 3D array
      prim(m,IDN,k,j,i) = w.d;
      prim(m,IVX,k,j,i) = w.vx;
      prim(m,IVY,k,j,i) = w.vy;
      prim(m,IVZ,k,j,i) = w.vz;
      prim(m,IEN,k,j,i) = w.e;
      if (B::on) {
        bcc(m,IBX,k,j,i) = bx;
        bcc(m,IBY,k,j,i) = by;
        bcc(m,IBZ,k,j,i) = bz;
      }
      // store derived thermodynamic variables for reconstruction
      wder_(m,IDPR,k,j,i) = pgas;
      wder_(m,IDG1,k,j,i) = g1;
      // cache the temperature for other modules and as next stage's warm start
      wtemp_(m,k,j,i) = temp;
      // convert scalars (if any)
      for (int n=nhyd; n<(nhyd+nscal); ++n) {
        // apply scalar floor
        if (cons(m,n,k,j,i) < 0.0) {
          cons(m,n,k,j,i) = 0.0;
        }
        // the floor mass cannot exceed the cell mass
        if (n == eos.ifltr && cons(m,n,k,j,i) > u.d) {
          cons(m,n,k,j,i) = u.d;
        }
        prim(m,n,k,j,i) = cons(m,n,k,j,i)/u.d;
      }
    }
    if (!only_testfloors) {
      const Real fw = fvw_(m,k,j,i);
      sdm_ += fw*(cons(m,IDN,k,j,i) - d0_);
      sde_ += fw*(cons(m,IEN,k,j,i) - e0_);
    }
  }, Kokkos::Sum<int>(nfloord_), Kokkos::Sum<int>(nfloore_), Kokkos::Sum<int>(nfloort_),
     Kokkos::Sum<int>(nceilv_), Kokkos::Sum<int>(ntclamp_), Kokkos::Sum<int>(ntset_),
     Kokkos::Sum<Real>(efloor_de_), Kokkos::Sum<Real>(vceil_de_),
     Kokkos::Sum<Real>(dfloor_ke_),
     Kokkos::Sum<Real>(fdm_), Kokkos::Sum<Real>(fde_), Kokkos::Sum<int>(fdn_));

  // store appropriate counters
  if (only_testfloors) {
    pmy_pack->pmesh->ecounter.nfofc += nfloord_;
  } else {
    pmy_pack->pmesh->ecounter.neos_dfloor += nfloord_;
    peos->FloorBook(fdm_, fde_, fdn_);
    pmy_pack->pmesh->ecounter.neos_efloor += nfloore_;
    pmy_pack->pmesh->ecounter.neos_tfloor += nfloort_;
    pmy_pack->pmesh->ecounter.neos_vceil  += nceilv_;
    pmy_pack->pmesh->ecounter.neos_tclamp += ntclamp_;
    pmy_pack->pmesh->ecounter.neos_tset += ntset_;
    pmy_pack->pmesh->ecounter.efloor_de += efloor_de_;
    pmy_pack->pmesh->ecounter.vceil_de += vceil_de_;
    pmy_pack->pmesh->ecounter.dfloor_ke += dfloor_ke_;
  }
}
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void ConsToPrimFloors()

void GeneralHydro::ConsToPrimFloors(DvceArray5D<Real> &cons, DvceArray5D<Real> &prim,
                                    const bool only_testfloors,
                                    const int il, const int iu, const int jl,
                                    const int ju, const int kl, const int ku) {
  auto &h = *pmy_pack->phydro;
  C2PFloors(h, this, h.nhydro, "hyd_c2p_gen", cons, prim, NoField(), prim,
            only_testfloors, il, iu, jl, ju, kl, ku);
}

void GeneralMHD::ConsToPrimFloors(DvceArray5D<Real> &cons, const DvceFaceFld4D<Real> &b,
                                  DvceArray5D<Real> &prim, DvceArray5D<Real> &bcc,
                                  const bool only_testfloors,
                                  const int il, const int iu, const int jl,
                                  const int ju, const int kl, const int ku) {
  auto &h = *pmy_pack->pmhd;
  C2PFloors(h, this, h.nmhd, "mhd_c2p_genf", cons, prim,
            CellField(pmy_pack, b, bcc, only_testfloors), bcc, only_testfloors, il, iu,
            jl, ju, kl, ku);
}
