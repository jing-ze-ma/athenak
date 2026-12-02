#ifndef UTILS_C2P_TRACK_HPP_
#define UTILS_C2P_TRACK_HPP_
//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file c2p_track.hpp
//! \brief floor bookkeeping shared by Hydro::C2PTrack and MHD::C2PTrack: the energy and
//! mass a ConToPrim call adds to the ACTIVE cells, volume integrated (repro::HistSums:
//! the same for every MeshBlock layout and rank count).
//!
//! ConToPrim resets the conserved density and energy of a cell whose inversion hit a
//! floor.  Nothing books that change: it is neither a flux nor a source term, so an
//! energy budget built from the fluxes and sources misses it.  The owner (Hydro or MHD)
//! calls C2PTrackBefore just before the conversion and C2PTrackAfter just after it;
//! only the IDN and IEN differences of the active cells are summed.  Rows 0/1 (energy,
//! mass) take the conversions inside the RK stages, i.e. what the HYDRO update left
//! below a floor; rows 2/3 the operator-split conversion that follows the split
//! radiation (RTOpSplitBvals / Hydro::ConToPrimSplit), i.e. what the RADIATION step
//! left below a floor.  Off by default and
//! diagnostic only (the state is never written), so a run that does not enable it is
//! bitwise unchanged.

#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "driver/driver.hpp"

namespace c2p_track {

// allocate the accumulator (4, 1) and the pre-conversion copies of the active cells
inline void Enable(MeshBlockPack *pmbp, DvceArray2D<Real> &acc, DvceArray4D<Real> &re,
                   DvceArray4D<Real> &rd) {
  auto &indcs = pmbp->pmesh->mb_indcs;
  const int nmb = pmbp->nmb_thispack;
  const int n3 = indcs.nx3, n2 = indcs.nx2, n1 = indcs.nx1;
  if (acc.extent(1) != 1) {
    Kokkos::realloc(acc, 4, 1);
    Kokkos::deep_copy(acc, 0.0);
  }
  Kokkos::realloc(re, nmb, n3, n2, n1);
  Kokkos::realloc(rd, nmb, n3, n2, n1);
}

// weight of a change made now in the value the step ends with: inside RK stage s the
// later stages keep gam0 of u0 each; outside the stages (pdrive null, stage 0, or the
// operator-split conversion) the change is carried in full
inline Real Weight(Driver *pdrive, const int stage, const bool split) {
  if (pdrive == nullptr || split || stage < 1 || stage > pdrive->nexp_stages) return 1.0;
  Real w = 1.0;
  for (int s = stage + 1; s <= pdrive->nexp_stages; ++s) w *= pdrive->gam0[s-1];
  return w;
}

// Before / After run a device kernel (KOKKOS_LAMBDA); they are defined ONCE, in
// c2p_track.cpp.  As inline header functions they were compiled into both
// hydro_tasks.cpp and mhd_tasks.cpp; the linker kept one copy, and under CUDA (nvcc
// extended host-device lambdas) the MHD call then jumped through a null pointer
// (segfault in MHD::ConToPrim at startup on DeltaAI GH200; HIP was unaffected).
void Before(MeshBlockPack *pmbp, const DvceArray5D<Real> &u0,
            DvceArray4D<Real> re, DvceArray4D<Real> rd);
void After(MeshBlockPack *pmbp, const DvceArray5D<Real> &u0,
           DvceArray4D<Real> re, DvceArray4D<Real> rd, DvceArray2D<Real> acc,
           const Real w, const bool split, const Real wmass = -1.0);

}  // namespace c2p_track

#endif  // UTILS_C2P_TRACK_HPP_
