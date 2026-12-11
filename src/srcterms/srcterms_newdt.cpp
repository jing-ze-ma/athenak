//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file srcterms_newdt.cpp
//! \brief function to compute timestep for source terms across all MeshBlock(s) in a
//! MeshBlockPack

#include <float.h>

#include <limits>

#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "hydro/hydro.hpp"
#include "mhd/mhd.hpp"
#include "eos/eos.hpp"
#include "ismcooling.hpp"
#include "srcterms.hpp"
#include "units/units.hpp"

//----------------------------------------------------------------------------------------
//! \fn void SourceTerms::NewTimeStep()
//! \brief Compute new timestep for source terms.

void SourceTerms::NewTimeStep(const DvceArray5D<Real> &w0, const EOS_Data &eos_data) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, nx1 = indcs.nx1;
  int js = indcs.js, nx2 = indcs.nx2;
  int ks = indcs.ks, nx3 = indcs.nx3;
  const int nmkji = (pmy_pack->nmb_thispack)*nx3*nx2*nx1;
  const int nkji = nx3*nx2*nx1;
  const int nji  = nx2*nx1;
  dtnew = static_cast<Real>(std::numeric_limits<float>::max());

  if (ism_cooling) {
    Real gamma = eos_data.gamma;
    Real gm1 = gamma - 1.0;
    Real heating_rate = hrate;
    // see the matching comment in SourceTerms::ISMCooling: for a general EOS take the
    // temperature ConsToPrim already computed, and convert to Kelvin with the EOS's own
    // factor rather than the unit system's, which folds in the fixed <units>/mu
    const bool gen = eos_data.IsGeneral();
    auto &wtemp_ = (my_block.compare("mhd_srcterms") == 0) ? pmy_pack->pmhd->wtemp
                                                           : pmy_pack->phydro->wtemp;
    Real temp_unit = gen ? eos_data.temp_cgs : pmy_pack->punit->temperature_cgs();
    Real n_unit = pmy_pack->punit->density_cgs()/pmy_pack->punit->mu()
                  / pmy_pack->punit->atomic_mass_unit_cgs;
    Real cooling_unit = pmy_pack->punit->pressure_cgs()/pmy_pack->punit->time_cgs()
                        / n_unit/n_unit;
    Real heating_unit = pmy_pack->punit->pressure_cgs()/pmy_pack->punit->time_cgs()
                        / n_unit;
    // the number density must be formed exactly as ISMCooling forms it, or the timestep
    // would be limited by a different rate than the one actually applied
    auto eos_ = eos_data;
    Real dens_cgs = pmy_pack->punit->density_cgs();
    Real amu_cgs = pmy_pack->punit->atomic_mass_unit_cgs*
                   (eos_data.tbl.active ? 1.0 : pmy_pack->punit->mu());
    Real erate_unit = pmy_pack->punit->pressure_cgs()/pmy_pack->punit->time_cgs();

    // find smallest (e/cooling_rate) in each cell
    Kokkos::parallel_reduce("srcterms_cooling_newdt",
                            Kokkos::RangePolicy<>(DevExeSpace(), 0, nmkji),
    KOKKOS_LAMBDA(const int &idx, Real &min_dt) {
      // compute m,k,j,i indices of thread and call function
      int m = (idx)/nkji;
      int k = (idx - m*nkji)/nji;
      int j = (idx - m*nkji - k*nji)/nx1;
      int i = (idx - m*nkji - k*nji - j*nx1) + is;
      k += ks;
      j += js;

      // temperature in cgs unit
      Real temp = temp_unit*(gen ? wtemp_(m,k,j,i)
                                 : w0(m,IEN,k,j,i)/w0(m,IDN,k,j,i)*gm1);
      Real &eint = w0(m,IEN,k,j,i);

      Real cooling_heating;
      if (gen) {
        // as in srcterms.cpp: reuse the cached temperature instead of re-solving for it
        Real mu = eos_.MeanMolecularWeight(w0(m,IDN,k,j,i), w0(m,IEN,k,j,i),
                                           wtemp_(m,k,j,i));
        Real nden = w0(m,IDN,k,j,i)*dens_cgs/(mu*amu_cgs);
        // add a tiny number
        cooling_heating = FLT_MIN +
            fabs((nden*nden*ISMCoolFn(temp) - nden*heating_rate)/erate_unit);
      } else {
        Real lambda_cooling = ISMCoolFn(temp)/cooling_unit;
        Real gamma_heating = heating_rate/heating_unit;

        // add a tiny number
        cooling_heating = FLT_MIN + fabs(w0(m,IDN,k,j,i) *
                          (w0(m,IDN,k,j,i) * lambda_cooling - gamma_heating));
      }

      min_dt = fmin((eint/cooling_heating), min_dt);
    }, Kokkos::Min<Real>(dtnew));
  }

  if (rel_cooling) {
    auto eos_ = eos_data;
    Real cooling_rate = crate_rel;
    Real cooling_power = cpower_rel;

    // find smallest (e/cooling_rate) in each cell
    Kokkos::parallel_reduce("srcterms_cooling_newdt",
                            Kokkos::RangePolicy<>(DevExeSpace(), 0, nmkji),
    KOKKOS_LAMBDA(const int &idx, Real &min_dt) {
      // compute m,k,j,i indices of thread and call function
      int m = (idx)/nkji;
      int k = (idx - m*nkji)/nji;
      int j = (idx - m*nkji - k*nji)/nx1;
      int i = (idx - m*nkji - k*nji - j*nx1) + is;
      k += ks;
      j += js;

      // temperature in cgs unit
      Real temp = eos_.Temperature(w0(m,IDN,k,j,i), w0(m,IEN,k,j,i));
      Real &eint = w0(m,IEN,k,j,i);

      auto &ux = w0(m, IVX, k, j, i);
      auto &uy = w0(m, IVY, k, j, i);
      auto &uz = w0(m, IVZ, k, j, i);
      Real ut = sqrt(1.0 + ux * ux + uy * uy + uz * uz);

      // The following should be approximately correct
      // add a tiny number
      Real cooling_heating = FLT_MIN + fabs(w0(m,IDN,k,j,i) * ut *
                             pow(temp*cooling_rate, cooling_power));

      min_dt = fmin((eint/cooling_heating), min_dt);
    }, Kokkos::Min<Real>(dtnew));
  }

  return;
}
