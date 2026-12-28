#ifndef RAD_VET_MATTER_RAD_VET_SIGNAL_HPP_
#define RAD_VET_MATTER_RAD_VET_SIGNAL_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_signal.hpp
//! \brief the radiation signal speed of <hydro|mhd>/rad_signal_speed and the floor gas
//! density of <hydro|mhd>/dt_floor_courant, shared by hydro_newdt.cpp and mhd_newdt.cpp
//! (the formulas are derived in hydro_newdt.cpp)

#include <cstdlib>
#include <iostream>
#include <string>
#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "eos/eos.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/solve/rad_vet_faces.hpp"

namespace radvet {

// what the signal speed reads: the VET state of the last radiation step
struct RssArgs {
  bool on = false, diff = false, phase = false;
  int mode = 0;              // 0 isotropic E/3, 4 vet_cart, 5 clean
  bool vz = false;           // mode 4, vet_cell unmade (vet_cellz): its zeros, D = 0
  Real ch = 1.0;             // c_hat
  DvceArray5D<Real> erad, kopc, vcel;
  CsGeoArrays gn;
};

//! \fn RssSetup
//! \brief RssArgs of <blk>/rad_signal_speed = on (FATAL without a <rad_vet> block)
inline RssArgs RssSetup(MeshBlockPack *pp, const std::string &blk, const bool on,
                        const bool diff, const bool phase) {
  RssArgs r;
  r.on = on; r.diff = diff; r.phase = phase;
  if (!on) {return r;}
  auto *prm = pp->pradvet;
  if (prm == nullptr) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "<" << blk << ">/rad_signal_speed = true needs a <rad_vet> "
              << "block" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  r.erad = prm->u0;
  r.kopc = prm->opac;
  r.ch = prm->chat;
  // the same selection decides what a restart file carries (RadiationVet::RssPrime)
  r.mode = prm->RssMode();
  if (r.mode >= 4) r.vcel = (r.mode == 5) ? prm->cln_s : prm->vet_cell;
  r.vz = (r.mode == 4 && r.vcel.extent(0) == 0);
  if (r.mode == 5) r.gn = prm->cln_gn;   // (cubed sphere: D Cartesian)
  return r;
}

//! \fn FloorCourantRho
//! \brief <rad_vet>/floorcap_rho for <blk>/dt_floor_courant (dfc > 0), else 0
inline Real FloorCourantRho(MeshBlockPack *pp, const std::string &blk, const Real dfc) {
  if (dfc <= 0.0) {return 0.0;}
  if (pp->pradvet == nullptr || pp->pradvet->fcap_rho <= 0.0) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "<" << blk << ">/dt_floor_courant needs "
              << "<rad_vet>/floorcap_rho > 0" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  return pp->pradvet->fcap_rho;
}

//----------------------------------------------------------------------------------------
//! \fn void RssSpeed2
//! \brief the tapered radiation-modified sound speeds squared c2[a] = c_g^2 + taper
//! (c_eq,a^2 - c_g^2) of cell (m,k,j,i) at gas sound speed squared cg2 and widths h, with
//! the D_dd, E and kappa_T they use

KOKKOS_INLINE_FUNCTION
void RssSpeed2(const RssArgs &r, const EOS_Data &eos, const bool cub,
               const DvceArray5D<Real> &w0, const int m, const int k, const int j,
               const int i, const Real cg2, const Real h[3], Real c2[3], Real dd[3],
               Real &er, Real &kt) {
  const Real d = w0(m,IDN,k,j,i);
  for (int a = 0; a < 3; ++a) dd[a] = 1.0/3.0;
  er = fmax(r.erad(m,VET_E,k,j,i), 0.0);
  // diagonal of the Eddington tensor, D_dd = P_dd/E
  if (r.mode >= 4) {   // (5: cln_s, 0 before its first closure: 1/3)
    const int d0 = (r.mode == 5) ? CLN_D11 : VETRAY_D11;
    if (r.vz) {
      for (int a = 0; a < 3; ++a) dd[a] = 0.0;
    } else if (r.mode == 4 || r.vcel(m,d0,k,j,i) > 0.0) {
      for (int a = 0; a < 3; ++a) {
        dd[a] = (r.mode == 5 && cub) ?
                ((a == 0) ? DirDuu(r.vcel, r.gn, CLG_R, m, k, j, i)
                          : DirDuuNormal(r.vcel, r.gn, a, m, k, j, i)) :
                r.vcel(m,d0+a,k,j,i);
      }
    }
  }
  kt = fmax(r.kopc(m,VET_OP_T,k,j,i), 0.0);
  Real pg = 0.0, gm1 = 0.0;
  const bool ideal = (eos.is_ideal && !eos.IsGeneral());
  if (ideal) {
    pg = eos.IdealGasPressure(w0(m,IEN,k,j,i));
    gm1 = eos.gamma - 1.0;
  }
  for (int a = 0; a < 3; ++a) {
    const Real pr = fmax(dd[a], 0.0)*er;
    Real ceq2;
    if (ideal) {
      const Real ptot = pg + pr;
      const Real beta = pg/ptot;
      const Real gam1 = beta + SQR(4.0 - 3.0*beta)*gm1
                               /(beta + 12.0*gm1*(1.0 - beta));
      ceq2 = gam1*ptot/d;
    } else {
      ceq2 = cg2 + (4.0/3.0)*pr/d;
    }
    const Real dc2 = fmax(ceq2 - cg2, 0.0);
    const Real tw = r.diff ? kt*h[a]*sqrt(ceq2)/r.ch : kt*h[a];
    c2[a] = cg2 + dc2*(1.0 - exp(-(r.phase ? tw*tw : tw)));
  }
}

} // namespace radvet

#endif // RAD_VET_MATTER_RAD_VET_SIGNAL_HPP_
