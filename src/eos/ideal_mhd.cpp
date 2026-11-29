//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file ideal_mhd.cpp
//! \brief derived class that implements ideal gas EOS in nonrelativistic mhd

#include "athena.hpp"
#include "coordinates/cell_locations.hpp"
#include "mhd/mhd.hpp"
#include "eos.hpp"
#include "eos/ideal_c2p_mhd.hpp"

//----------------------------------------------------------------------------------------
// ctor: also calls EOS base class constructor

IdealMHD::IdealMHD(MeshBlockPack *pp, ParameterInput *pin) :
    EquationOfState("mhd", pp, pin) {
  eos_data.is_ideal = true;
  eos_data.gamma = pin->GetReal("mhd","gamma");
  eos_data.iso_cs = 0.0;
  // composition table for ohmic_resistivity = eos only (thermodynamics stay ideal)
  BuildElectronFractionTable("mhd", pin);
}

//----------------------------------------------------------------------------------------
//! \!fn void ConsToPrim()
//! \brief Converts conserved into primitive variables.  Operates over range of cells
//! given in argument list.

void IdealMHD::ConsToPrim(DvceArray5D<Real> &cons, const DvceFaceFld4D<Real> &b,
                          DvceArray5D<Real> &prim, DvceArray5D<Real> &bcc,
                          const bool only_testfloors,
                          const int il, const int iu, const int jl, const int ju,
                          const int kl, const int ku) {
  int &nmhd  = pmy_pack->pmhd->nmhd;
  int &nscal = pmy_pack->pmhd->nscalars;
  int &nmb = pmy_pack->nmb_thispack;
  auto &eos = eos_data;
  auto &fofc_ = pmy_pack->pmhd->fofc;

  auto &use_spherical_polar = pmy_pack->pmesh->use_spherical_polar;
  // cubed sphere AND a stretched radial grid: the one case where the plain face
  // average is not the field at the cell centre.  See CellCenteredRadialFld.
  const bool cs_str_x1_ = pmy_pack->pmesh->use_cubed_sphere;
  auto &ccl_ = pmy_pack->pcoord->cos_cell;   // (the Alfven floor's |B|^2 on it)   // x1v is the centroid
  // ghosts behind a REFLECTING radial wall take mirror-consistent radial weights; see
  // CellCenteredRadialFldWall
  auto &wbc_ = pmy_pack->pmb->mb_bcs;
  const int wis_ = pmy_pack->pmesh->mb_indcs.is, wie_ = pmy_pack->pmesh->mb_indcs.ie;
  auto &x1v_ = pmy_pack->pcoord->x1v;
  auto &x1f_ = pmy_pack->pcoord->xx1f;
  auto &x2v_ = pmy_pack->pcoord->x2v;
  auto &x2f_ = pmy_pack->pcoord->xx2f;
  auto &x3v_ = pmy_pack->pcoord->x3v;
  auto &x3f_ = pmy_pack->pcoord->xx3f;

  const int ni   = (iu - il + 1);
  const int nji  = (ju - jl + 1)*ni;
  const int nkji = (ku - kl + 1)*nji;
  const int nmkji = nmb*nkji;

  int nfloord_=0, nfloore_=0, nfloort_=0, nceilv_=0;
  Real fdm_ = 0.0, fde_ = 0.0;   // mass and energy created by the floors (FloorBook)
  int fdn_ = 0;   // active cells the density floor raised
  const auto fvw_ = FloorVol();
  Kokkos::parallel_reduce("mhd_c2p",Kokkos::RangePolicy<>(DevExeSpace(), 0, nmkji),
  KOKKOS_LAMBDA(const int &idx, int &sumd, int &sume, int &sumt, int &sumv,
                Real &sdm_, Real &sde_, int &sdn_) {
    int m = (idx)/nkji;
    int k = (idx - m*nkji)/nji;
    int j = (idx - m*nkji - k*nji)/ni;
    int i = (idx - m*nkji - k*nji - j*ni) + il;
    j += jl;
    k += kl;

    // load single state conserved variables
    MHDCons1D u;
    u.d  = cons(m,IDN,k,j,i);
    u.mx = cons(m,IM1,k,j,i);
    u.my = cons(m,IM2,k,j,i);
    u.mz = cons(m,IM3,k,j,i);
    u.e  = cons(m,IEN,k,j,i);
    const Real d0_ = u.d, e0_ = u.e;

    // load cell-centered fields into conserved state
    // use input CC fields if only testing floors with FOFC
    if (only_testfloors) {
      u.bx = bcc(m,IBX,k,j,i);
      u.by = bcc(m,IBY,k,j,i);
      u.bz = bcc(m,IBZ,k,j,i);
    // else use simple linear average of face-centered fields
    } else {
      if (use_spherical_polar) {
        Real lw, rw;
        const bool rin_ = wbc_.d_view(m,BoundaryFace::inner_x1) == BoundaryFlag::reflect;
        const bool rout_ = wbc_.d_view(m,BoundaryFace::outer_x1) == BoundaryFlag::reflect;
        if ((rin_ && i < wis_) || (rout_ && i > wie_)) {
          u.bx = CellCenteredRadialFldWall(b.x1f, x1f_, x1v_, m, k, j, i, wis_, wie_,
                                           rin_, rout_);
        } else {
          lw = (x1f_(m,i+1)-x1v_(m,i))/(x1f_(m,i+1)-x1f_(m,i));
          rw = (x1v_(m,i)-x1f_(m,i))/(x1f_(m,i+1)-x1f_(m,i));
          u.bx = lw*b.x1f(m,k,j,i) + rw*b.x1f(m,k,j,i+1);
        }
        lw = (x2f_(m,j+1)-x2v_(m,j))/(x2f_(m,j+1)-x2f_(m,j));
        rw = (x2v_(m,j)-x2f_(m,j))/(x2f_(m,j+1)-x2f_(m,j));
        u.by = lw*b.x2f(m,k,j,i) + rw*b.x2f(m,k,j+1,i);
        lw = (x3f_(m,k+1)-x3v_(m,k))/(x3f_(m,k+1)-x3f_(m,k));
        rw = (x3v_(m,k)-x3f_(m,k))/(x3f_(m,k+1)-x3f_(m,k));
        u.bz = lw*b.x3f(m,k,j,i) + rw*b.x3f(m,k+1,j,i);
      } else {
      // cubed sphere: the stretched radial centre is not the face midpoint
      // (CellCenteredRadialFld), as in GnomonicEquiangleRaiseVelMHD
      const bool rin_ = wbc_.d_view(m,BoundaryFace::inner_x1) == BoundaryFlag::reflect;
      const bool rout_ = wbc_.d_view(m,BoundaryFace::outer_x1) == BoundaryFlag::reflect;
      u.bx = cs_str_x1_ ?
          CellCenteredRadialFldWall(b.x1f, x1f_, x1v_, m, k, j, i, wis_, wie_,
                                    rin_, rout_) :
          0.5*(b.x1f(m,k,j,i) + b.x1f(m,k,j,i+1));
      u.by = 0.5*(b.x2f(m,k,j,i) + b.x2f(m,k,j+1,i));
      u.bz = 0.5*(b.x3f(m,k,j,i) + b.x3f(m,k+1,j,i));
      }
    }

    // call c2p function
    // (inline function in ideal_c2p_mhd.hpp file)
    HydPrim1D w;
    bool dfloor_used=false, efloor_used=false, tfloor_used=false;
    bool vceil_used=false, vceil_test=false;
    // <mhd>/valfven_max_cgs: Alfven-speed density floor (EOS_Data::va2max_inv), applied
    // like dfloor and written back below through dfloor_used
    bool vafloor_used = false;
    const Real d_in = u.d;   // the density before any floor
    bool vanoin_used = false;
    if (eos.va2max_inv > 0.0) {
      // (cubed sphere: u.by, u.bz are the face-normal B.nhat_xi, B.nhat_eta, so |B|^2
      // takes the metric, (b2^2 + 2 c b2 b3 + b3^2)/s^2; FOFC's bcc is orthonormal)
      const Real cva = cs_str_x1_ ? ccl_(m,k,j) : 0.0;
      const Real dva = ((cs_str_x1_ && !only_testfloors) ? SQR(u.bx) + (SQR(u.by) +
                        2.0*cva*u.by*u.bz + SQR(u.bz))/(1.0 - cva*cva)
                        : SQR(u.bx) + SQR(u.by) + SQR(u.bz))*eos.va2max_inv;
      if (u.d < dva) {
        u.d = dva;
        vafloor_used = true;
      }
      // <mhd>/valfven_noinfall_fac (EOS_Data::va_noinfall_fac): no inward radial
      // momentum in floor-dominated cells, its kinetic energy removed with it
      if (eos.va_noinfall_fac > 0.0 && u.mx < 0.0 && u.d <= eos.va_noinfall_fac*dva) {
        u.e -= 0.5*SQR(u.mx)/u.d;
        u.mx = 0.0;
        vanoin_used = true;
      }
    }
    SingleC2P_IdealMHD(u, eos, w, dfloor_used, efloor_used, tfloor_used,
                       vceil_used, vceil_test);
    dfloor_used = dfloor_used || vafloor_used;
    // the floor-test pass (FOFC) works on scratch data: no momentum write-back
    if (!only_testfloors && (vceil_used || vanoin_used)) {
      cons(m,IM1,k,j,i) = u.mx;
      cons(m,IM2,k,j,i) = u.my;
      cons(m,IM3,k,j,i) = u.mz;
      cons(m,IEN,k,j,i) = u.e;
    }

    // set FOFC flag and quit loop if this function called only to check floors
    if (only_testfloors) {
      // the velocity ceiling counts as a floor event for FOFC (vceil_test is the decision
      // alone)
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
        cons(m,IDN,k,j,i) = u.d;
        // <mhd>/floor_tracer: the floor's mass joins the floor-mass scalar
        if (eos.ifltr >= 0) cons(m,eos.ifltr,k,j,i) += u.d - d_in;
        // <mhd>/xe_tracer: keep the specific y of the cell (an empty cell keeps s)
        if (eos.ixe >= 0 && d_in > 0.0) cons(m,eos.ixe,k,j,i) *= u.d/d_in;
        sumd++;
        if (fvw_(m,k,j,i) > 0.0) sdn_++;   // (an active cell)
      }
      if (efloor_used) {
        cons(m,IEN,k,j,i) = u.e;
        sume++;
      }
      if (tfloor_used) {
        cons(m,IEN,k,j,i) = u.e;
        sumt++;
      }
      if (vceil_used) {
        sumv++;
      }
      // store primitive state in 3D array
      prim(m,IDN,k,j,i) = w.d;
      prim(m,IVX,k,j,i) = w.vx;
      prim(m,IVY,k,j,i) = w.vy;
      prim(m,IVZ,k,j,i) = w.vz;
      prim(m,IEN,k,j,i) = w.e;
      // store cell-centered fields in 3D array
      bcc(m,IBX,k,j,i) = u.bx;
      bcc(m,IBY,k,j,i) = u.by;
      bcc(m,IBZ,k,j,i) = u.bz;
      // convert scalars (if any), always stored at end of cons and prim arrays.
      for (int n=nmhd; n<(nmhd+nscal); ++n) {
        // apply scalar floor
        if (cons(m,n,k,j,i) < 0.0) {
          cons(m,n,k,j,i) = 0.0;
        }
        // <mhd>/floor_tracer: the floor mass cannot exceed the cell mass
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
  }, Kokkos::Sum<int>(nfloord_), Kokkos::Sum<int>(nfloore_),
     Kokkos::Sum<int>(nfloort_), Kokkos::Sum<int>(nceilv_),
     Kokkos::Sum<Real>(fdm_), Kokkos::Sum<Real>(fde_), Kokkos::Sum<int>(fdn_));

  // store appropriate counters
  if (only_testfloors) {
    pmy_pack->pmesh->ecounter.nfofc += nfloord_;
  } else {
    pmy_pack->pmesh->ecounter.neos_dfloor += nfloord_;
    FloorBook(fdm_, fde_, fdn_);
    pmy_pack->pmesh->ecounter.neos_efloor += nfloore_;
    pmy_pack->pmesh->ecounter.neos_tfloor += nfloort_;
    pmy_pack->pmesh->ecounter.neos_vceil  += nceilv_;
  }

  return;
}

//----------------------------------------------------------------------------------------
//! \!fn void PrimToCons()
//! \brief Converts conserved into primitive variables.  Operates over range of cells
//! given in argument list.  Does not change cell- or face-centered magnetic fields.

void IdealMHD::PrimToCons(const DvceArray5D<Real> &prim, const DvceArray5D<Real> &bcc,
                          DvceArray5D<Real> &cons, const int il, const int iu,
                          const int jl, const int ju, const int kl, const int ku) {
  int &nmhd  = pmy_pack->pmhd->nmhd;
  int &nscal = pmy_pack->pmhd->nscalars;
  int &nmb = pmy_pack->nmb_thispack;

  par_for("mhd_p2c", DevExeSpace(), 0, (nmb-1), kl, ku, jl, ju, il, iu,
  KOKKOS_LAMBDA(int m, int k, int j, int i) {
    // load single state primitive variables
    MHDPrim1D w;
    w.d  = prim(m,IDN,k,j,i);
    w.vx = prim(m,IVX,k,j,i);
    w.vy = prim(m,IVY,k,j,i);
    w.vz = prim(m,IVZ,k,j,i);
    w.e  = prim(m,IEN,k,j,i);

    // load cell-centered fields into primitive state
    w.bx = bcc(m,IBX,k,j,i);
    w.by = bcc(m,IBY,k,j,i);
    w.bz = bcc(m,IBZ,k,j,i);

    // call p2c function
    HydCons1D u;
    SingleP2C_IdealMHD(w, u);

    // store conserved state in 3D array
    cons(m,IDN,k,j,i) = u.d;
    cons(m,IM1,k,j,i) = u.mx;
    cons(m,IM2,k,j,i) = u.my;
    cons(m,IM3,k,j,i) = u.mz;
    cons(m,IEN,k,j,i) = u.e;

    // convert scalars (if any), always stored at end of cons and prim arrays.
    for (int n=nmhd; n<(nmhd+nscal); ++n) {
      cons(m,n,k,j,i) = u.d*prim(m,n,k,j,i);
    }
  });

  return;
}
