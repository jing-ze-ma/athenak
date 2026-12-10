#ifndef MHD_RSOLVERS_LLF_MHD_HPP_
#define MHD_RSOLVERS_LLF_MHD_HPP_
//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file llf_mhd.hpp
//! \brief Local Lax Friedrichs (LLF) Riemann solver for non-relativistic MHD.

#include "hydro/face_density.hpp"
#include "llf_mhd_singlestate.hpp"

namespace mhd {
//----------------------------------------------------------------------------------------
//! \fn void LLF
//! \brief The LLF Riemann solver for MHD (both ideal gas and isothermal)

KOKKOS_INLINE_FUNCTION
void LLF(TeamMember_t const &member, const EOS_Data &eos,
     const RegionIndcs &indcs,const DualArray1D<RegionSize> &size,const CoordData &coord,
     const int m, const int k, const int j, const int il, const int iu, const int ivx,
     const ScrArray2D<Real> &wl, const ScrArray2D<Real> &wr,
     const ScrArray2D<Real> &bl, const ScrArray2D<Real> &br,
     const ScrArray2D<Real> &dl, const ScrArray2D<Real> &dr, const DvceArray4D<Real> &bx,
     DvceArray5D<Real> flx, DvceArray4D<Real> ey, DvceArray4D<Real> ez,
     const DvceArray5D<Real> &rhof) {
  int ivy = IVX + ((ivx-IVX) + 1)%3;
  int ivz = IVX + ((ivx-IVX) + 2)%3;
  int iby = ((ivx-IVX) + 1)%3;
  int ibz = ((ivx-IVX) + 2)%3;

  par_for_inner(member, il, iu, [&](const int i) {
    // Extract left/right primitives
    MHDPrim1D wli, wri;
    wli.d  = wl(IDN,i);
    wli.vx = wl(ivx,i);
    wli.vy = wl(ivy,i);
    wli.vz = wl(ivz,i);
    wli.by = bl(iby,i);
    wli.bz = bl(ibz,i);

    wri.d  = wr(IDN,i);
    wri.vx = wr(ivx,i);
    wri.vy = wr(ivy,i);
    wri.vz = wr(ivz,i);
    wri.by = br(iby,i);
    wri.bz = br(ibz,i);

    if (eos.is_ideal) {
      wli.e = wl(IEN,i);
      wri.e = wr(IEN,i);
    }

    // Extract normal magnetic field
    Real &bxi = bx(m,k,j,i);

    // Call LLF solver on single interface state. For a general EOS the pressure and
    // Gamma_1 come from the reconstructed derived variables rather than from the EOS.
    MHDCons1D flux;
    if (eos.IsGeneral()) {
      SingleStateLLF_GenMHD(wli, wri, bxi, dl(IDPR,i), dr(IDPR,i),
                            dl(IDG1,i), dr(IDG1,i), flux);
    } else {
      SingleStateLLF_MHD(wli,wri,bxi,eos,flux);
    }

    // Store results in 3D array of fluxes
    flx(m,IDN,k,j,i) = flux.d;
    flx(m,ivx,k,j,i) = flux.mx;
    flx(m,ivy,k,j,i) = flux.my;
    flx(m,ivz,k,j,i) = flux.mz;
    if (eos.is_ideal) {flx(m,IEN,k,j,i) = flux.e;}
    ey(m,k,j,i) = flux.by;
    ez(m,k,j,i) = flux.bz;
    if (rhof.size() > 0) {
      rhof(m,ivx-IVX,k,j,i) = hydro::HllDensity(flux.d, 0.5*(wli.vx + wri.vx),
                                                wli.d, wri.d);
    }
  });

  return;
}
} // namespace mhd
#endif // MHD_RSOLVERS_LLF_MHD_HPP_
