//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file pgen.cpp
//! \brief Implementation of constructors and functions in class ProblemGenerator.
//! Default constructor calls problem generator function, while  constructor for restarts
//! reads data from restart file, as well as re-initializing problem-specific data.

#include <cmath>
#include <iostream>
#include <string>
#include <utility>
#include <algorithm>
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <vector>

#include "athena.hpp"
#include "problem_config.hpp"
#include "geodesic-grid/geodesic_grid.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"
#include "mesh/mesh.hpp"
#include "units/units.hpp"
#include "eos/eos.hpp"
#include "hydro/hydro.hpp"
#include "hydro/hydro_am.hpp"
#include "mhd/mhd.hpp"
#include "coordinates/adm.hpp"
#include "z4c/compact_object_tracker.hpp"
#include "z4c/z4c.hpp"
#include "radiation/radiation.hpp"
#include "rad_vet/rad_vet.hpp"
#include "srcterms/turb_driver.hpp"
#include "utils/two_stream_warm_rst.hpp"
#include "utils/two_stream_ck_rst.hpp"
#include "utils/deep_copy_across.hpp"
#include "pgen.hpp"


using deep_copy_across::DeepCopyAcross;

namespace radvet {
extern int g_rst_frame;   // (rays/sc_setup.cpp: the restart file's rays' frame tag)
}  // namespace radvet

namespace {
//----------------------------------------------------------------------------------------
//! \fn void CheckSplitHookCalled
//! \brief a pgen that enrolled user_split_func needs a task list that calls it.  Only the
//! pure-hydro (AssembleHydroTasks) and pure-MHD (AssembleMHDTasks) lists do; every other
//! physics combination (ion-neutral, radiation, NR, ...) would skip the source silently.

void CheckSplitHookCalled(ProblemGenerator *ppgen, Mesh *pm) {
  if (ppgen->user_split_func == nullptr) return;
  if (pm->pmb_pack != nullptr && pm->pmb_pack->split_hook_tasks) return;
  std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
            << "The problem generator enrolled user_split_func (an operator-split source "
            << "such as problem/ck_impl_once), but no task list for this physics "
            << "combination calls it (only pure <hydro> or pure <mhd> do)." << std::endl;
  exit(EXIT_FAILURE);
}

//----------------------------------------------------------------------------------------
//! \fn Real ReadHotJupiterBbot
//! \brief the hot-Jupiter base field, from either of its two keys.
//!
//! problem/bbot is in CODE units. AthenaK's MHD is Heaviside-Lorentz (p_mag = B^2/2, no
//! 4 pi), so with <units> = cgs a code field b is b*sqrt(4 pi) = 3.545 b GAUSS: bbot = 3
//! is 10.6 G, and 3 G is bbot = 0.846. problem/bbot_gauss states the same field in Gauss
//! and is converted here: b = B_G/sqrt(4 pi p_unit), p_unit = <units> pressure in cgs
//! (1 without a <units> block). Setting both is an error. The value, in both units, is
//! printed at startup either way.

Real ReadHotJupiterBbot(ParameterInput *pin, Mesh *pm) {
  const bool has_code = pin->DoesParameterExist("problem", "bbot");
  const bool has_g = pin->DoesParameterExist("problem", "bbot_gauss");
  if (has_code && has_g) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "<problem> sets both bbot (code units, Heaviside-Lorentz) and "
              << "bbot_gauss (Gauss); they are the same field. Set one." << std::endl;
    std::exit(EXIT_FAILURE);
  }
  Real punit = 1.0;
  if (pm->pmb_pack != nullptr && pm->pmb_pack->punit != nullptr) {
    punit = pm->pmb_pack->punit->pressure_cgs();
  }
  const Real gauss_per_code = std::sqrt(4.0*M_PI*punit);
  Real bbot;
  if (has_g) {
    bbot = pin->GetReal("problem", "bbot_gauss")/gauss_per_code;
  } else {
    bbot = pin->GetOrAddReal("problem", "bbot", 0.0);
  }
  if (global_variable::my_rank == 0) {
    std::cout << "problem/" << (has_g ? "bbot_gauss" : "bbot") << ": bbot = " << bbot
              << " [code, Heaviside-Lorentz] = " << bbot*gauss_per_code << " [G]"
              << std::endl;
  }
  return bbot;
}
}  // namespace

//----------------------------------------------------------------------------------------
// default constructor, calls pgen function.

ProblemGenerator::ProblemGenerator(ParameterInput *pin, Mesh *pm) :
    hot_jupiter(false),
    user_bcs(false),
    user_srcs(false),
    user_hist(false),
    pmy_mesh_(pm) {
  hot_jupiter = pin->GetOrAddBoolean("problem","hot_jupiter",false);
  if (hot_jupiter) {
      hot_jupiter_param.Teq = pin->GetReal("problem","Teq");
      hot_jupiter_param.omega = pin->GetReal("problem","omega");
      hot_jupiter_param.grav = pin->GetReal("problem","grav");
      hot_jupiter_param.ap = pin->GetReal("problem","ap");
      hot_jupiter_param.Rgas = pin->GetReal("problem","Rgas");
      hot_jupiter_param.met = pin->GetReal("problem","met");
      hot_jupiter_param.bbot = ReadHotJupiterBbot(pin, pm);
      hot_jupiter_param.grav_point_mass =
          pin->GetOrAddBoolean("problem","grav_point_mass",false);
      hot_jupiter_param.stellar_tide =
          pin->GetOrAddBoolean("problem","stellar_tide",false);
      hot_jupiter_param.rot_potential =
          pin->GetOrAddBoolean("problem","rot_potential",false);
      // read only when named (deep_hot_jupiter_rt.cpp validates them)
      if (pin->DoesParameterExist("problem","roche")) {
        hot_jupiter_param.roche = pin->GetBoolean("problem","roche");
      }
      hot_jupiter_param.sponge_top =
          pin->GetOrAddBoolean("problem","sponge_top",true);
      hot_jupiter_param.sponge_bottom =
          pin->GetOrAddBoolean("problem","sponge_bottom",false);
  }
  // check for user-defined boundary conditions
  for (int dir=0; dir<6; ++dir) {
    if (pm->mesh_bcs[dir] == BoundaryFlag::user) {
      user_bcs = true;
    }
  }

  user_srcs = pin->GetOrAddBoolean("problem","user_srcs",false);
  user_hist = pin->GetOrAddBoolean("problem","user_hist",false);

  // second argument false since this IS NOT a restart
  CallProblemGenerator(pin, false);

  // Check that user defined BCs were enrolled if needed
  if (user_bcs) {
    if (user_bcs_func == nullptr) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "User BCs specified in <mesh> block, but not enrolled "
                << "by SetProblemData()." << std::endl;
      exit(EXIT_FAILURE);
    }
  }
  // Check that user defined srcterms were enrolled if needed
  if (user_srcs) {
    if (user_srcs_func == nullptr) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "User SRCs specified in <problem> block, but not "
                << "enrolled by UserProblem()." << std::endl;
      exit(EXIT_FAILURE);
    }
  }
  // Check that user defined history outputs were enrolled if needed
  if (user_hist) {
    if (user_hist_func == nullptr) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "User history output specified in <problem> block, but "
                << "not enrolled by UserProblem()." << std::endl;
      exit(EXIT_FAILURE);
    }
  }
  CheckSplitHookCalled(this, pm);
}

//----------------------------------------------------------------------------------------
// constructor for restarts
// When called, data needed to rebuild mesh has been read from restart file by
// Mesh::BuildTreeFromRestart() function. This constructor reads from the restart file and
// initializes all the dependent variables (u0,b0,etc) stored in each Physics class. It
// also calls ProblemGenerator::SetProblemData() function to set any user-defined BCs,
// and any data necessary for restart runs to continue correctly.

ProblemGenerator::ProblemGenerator(ParameterInput *pin, Mesh *pm, IOWrapper resfile,
                                   bool single_file_per_rank) :
    hot_jupiter(false),
    user_bcs(false),
    user_srcs(false),
    user_hist(false),
    pmy_mesh_(pm) {
  hot_jupiter = pin->GetOrAddBoolean("problem","hot_jupiter",false);
  if (hot_jupiter) {
    hot_jupiter_param.Teq = pin->GetReal("problem","Teq");
    hot_jupiter_param.omega = pin->GetReal("problem","omega");
    hot_jupiter_param.grav = pin->GetReal("problem","grav");
    hot_jupiter_param.ap = pin->GetReal("problem","ap");
    hot_jupiter_param.Rgas = pin->GetReal("problem","Rgas");
    hot_jupiter_param.met = pin->GetReal("problem","met");
    hot_jupiter_param.bbot = ReadHotJupiterBbot(pin, pm);
    hot_jupiter_param.grav_point_mass =
        pin->GetOrAddBoolean("problem","grav_point_mass",false);
    hot_jupiter_param.stellar_tide =
        pin->GetOrAddBoolean("problem","stellar_tide",false);
    hot_jupiter_param.rot_potential =
        pin->GetOrAddBoolean("problem","rot_potential",false);
    // read only when named (deep_hot_jupiter_rt.cpp validates them)
    if (pin->DoesParameterExist("problem","roche")) {
      hot_jupiter_param.roche = pin->GetBoolean("problem","roche");
    }
    hot_jupiter_param.sponge_top =
        pin->GetOrAddBoolean("problem","sponge_top",true);
    hot_jupiter_param.sponge_bottom =
        pin->GetOrAddBoolean("problem","sponge_bottom",false);
  }

  // check for user-defined boundary conditions
  for (int dir=0; dir<6; ++dir) {
    if (pm->mesh_bcs[dir] == BoundaryFlag::user) {
      user_bcs = true;
    }
  }
  user_srcs = pin->GetOrAddBoolean("problem","user_srcs",false);
  user_hist = pin->GetOrAddBoolean("problem","user_hist",false);

  // get spatial dimensions of arrays, including ghost zones
  auto &indcs = pm->pmb_pack->pmesh->mb_indcs;
  int nout1 = indcs.nx1 + 2*(indcs.ng);
  int nout2 = (indcs.nx2 > 1)? (indcs.nx2 + 2*(indcs.ng)) : 1;
  int nout3 = (indcs.nx3 > 1)? (indcs.nx3 + 2*(indcs.ng)) : 1;
  int nmb = pm->pmb_pack->nmb_thispack;
  // calculate total number of CC variables
  hydro::Hydro* phydro = pm->pmb_pack->phydro;
  mhd::MHD* pmhd = pm->pmb_pack->pmhd;
  adm::ADM* padm = pm->pmb_pack->padm;
  z4c::Z4c* pz4c = pm->pmb_pack->pz4c;
  radiation::Radiation* prad=pm->pmb_pack->prad;
  TurbulenceDriver* pturb=pm->pmb_pack->pturb;
  // <rad_vet>: the four evolved moments, read back in the SAME order in which
  // restart.cpp writes them (after the <radiation> intensities, before the turbulence
  // forcing).  Guarded by the pointer, so a file from a run without <rad_vet> is
  // unchanged and still readable.
  radvet::RadiationVet* pradvet = pm->pmb_pack->pradvet;
  int nrad = 0, nm1 = 0, nhydro = 0, nmhd = 0, nforce = 3, nadm = 0, nz4c = 0;
  if (pradvet != nullptr) {
    nm1 = radvet::VET_NVAR;
  }
  if (phydro != nullptr) {
    nhydro = phydro->nhydro + phydro->nscalars;
  }
  if (pmhd != nullptr) {
    nmhd = pmhd->nmhd + pmhd->nscalars;
  }
  if (prad != nullptr) {
    nrad = prad->prgeo->nangles;
  }
  if (pz4c != nullptr) {
    nz4c = pz4c->nz4c;
  } else if (padm != nullptr) {
    nadm = padm->nadm;
  }
  // hydro variables PER RECORD OF THE FILE.  Equal to nhydro (nothing changes)
  // unless the run's <hydro>/nscalars differs from the one the file was written with (its
  // own embedded input, global_variable::rst_hydro_nscalars, main.cpp).  Opt-in switch-on
  // of tracers at a restart: <hydro>/scalars_rst_missing = zero lets a run with
  // nscalars > 0 read a file written with nscalars = 0 -- the hydro variables are read,
  // the scalars stay zero (u0 is zero-initialised).  Any other mismatch is fatal (the
  // record would be read at the wrong offsets; for a general EOS a 2-scalar difference is
  // exactly the size of the derived (p, Gamma_1) tail and would pass the size check).
  int nhydro_file = nhydro;
  // P4 <hydro>/floor_tracer (the last scalar slot): a run that has it reading
  // a file without it (same user scalars) reads the file's variables and starts the
  // floor tracer from zero; the user-scalar rules below are unchanged (with the floor
  // tracer on both sides, or on neither).  Switching it OFF at a restart is refused.
  const bool fl_run = (phydro != nullptr) && phydro->floor_tracer;
  const bool fl_file = (global_variable::rst_hydro_tracers & 2) != 0;
  // <hydro>/dual_energy (two slots after every other scalar, resynced by the
  // first ConToPrim, so never needed from the file): switching it on or off at a restart
  // reads the file's other variables and drops / zero-starts the two slots.  Only with
  // the other scalar layout unchanged.
  const bool du_run = (phydro != nullptr) && phydro->tracers.du;
  const bool du_file = (global_variable::rst_hydro_tracers & 4) != 0;
  if (phydro != nullptr && global_variable::rst_hydro_nscalars >= 0 &&
      du_run != du_file) {
    if (fl_run != fl_file ||
        global_variable::rst_hydro_nscalars != phydro->tracers.nuser) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "<hydro>/dual_energy switched at a restart together with "
                << "another scalar-layout change (nscalars / floor_tracer): not supported"
                << std::endl;
      exit(EXIT_FAILURE);
    }
    nhydro_file = nhydro + (du_file ? 2 : 0) - (du_run ? 2 : 0);
    if (global_variable::my_rank == 0) {
      std::cout << "hydro: <hydro>/dual_energy " << (du_run ? "on" : "off")
                << " at a restart written with it " << (du_file ? "on" : "off")
                << ": the two dual-energy slots are " << (du_run ? "zero-started" :
                "skipped") << " (resynced by the first ConToPrim)" << std::endl;
    }
  } else if (phydro != nullptr && global_variable::rst_hydro_nscalars >= 0 &&
             fl_run != fl_file) {
    const int nu_run = phydro->tracers.nuser;
    const std::string smode = pin->DoesParameterExist("hydro", "scalars_rst_missing") ?
                              pin->GetString("hydro", "scalars_rst_missing") : "";
    if (fl_run && global_variable::rst_hydro_nscalars == nu_run) {
      nhydro_file = nhydro - 1;
    } else if (fl_run && global_variable::rst_hydro_nscalars == 0 &&
               smode.compare("zero") == 0) {
      nhydro_file = phydro->nhydro;
    } else {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "<hydro>/floor_tracer = " << (fl_run ? "true" : "false")
                << " (user nscalars " << nu_run << ") but the restart file was written "
                << "with floor_tracer = " << (fl_file ? "true" : "false") << " and "
                << "nscalars = " << global_variable::rst_hydro_nscalars << "; switching "
                << "the floor tracer off at a restart is not supported" << std::endl;
      exit(EXIT_FAILURE);
    }
    if (global_variable::my_rank == 0) {
      std::cout << "hydro: restart file has no floor tracer; <hydro>/floor_tracer starts "
                << "from zero" << std::endl;
    }
  } else if (phydro != nullptr && global_variable::rst_hydro_nscalars >= 0 &&
      global_variable::rst_hydro_nscalars != phydro->tracers.nuser) {
    const std::string smode = pin->DoesParameterExist("hydro", "scalars_rst_missing") ?
                              pin->GetString("hydro", "scalars_rst_missing") : "";
    if (global_variable::rst_hydro_nscalars == 0 && !fl_file &&
        smode.compare("zero") == 0) {
      nhydro_file = phydro->nhydro;
      if (global_variable::my_rank == 0) {
        std::cout << "hydro: restart file has no passive scalars; <hydro>/nscalars = "
                  << phydro->nscalars << " start at zero (<hydro>/scalars_rst_missing = "
                  << "zero)" << std::endl;
      }
    } else {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "<hydro>/nscalars = " << phydro->nscalars << " but the "
                << "restart file was written with nscalars = "
                << global_variable::rst_hydro_nscalars << "; set <hydro>/"
                << "scalars_rst_missing = zero to start new scalars from a file without "
                << "any" << std::endl;
      exit(EXIT_FAILURE);
    }
  }

  // the MHD analogue for the passive tracers (x_e, floor mass; slot
  // layout in mhd/mhd_tracers.hpp).  The file's layout (main.cpp: its user scalars and
  // its tracers) is mapped slot by slot onto the run's: a tracer the file has and the
  // run has is read; one the run has and the file lacks starts from zero (the floor
  // tracer stays zero, x_e is set to local Saha by the first ConToPrim through
  // xe_init_pending); one the file has and the run lacks is skipped.  Any subset works.
  // The user scalar count has to match.
  int nmhd_file = nmhd;
  mhd::TracerLayout mtl_run, mtl_file;
  if (pmhd != nullptr) {
    mtl_run = pmhd->tracers;
    mtl_file = mtl_run;
  }
  if (pmhd != nullptr && global_variable::rst_mhd_nscalars >= 0) {
    mtl_file.nuser = global_variable::rst_mhd_nscalars;
    mtl_file.xe = (global_variable::rst_mhd_tracers & 1) != 0;
    mtl_file.fl = (global_variable::rst_mhd_tracers & 2) != 0;
    mtl_file.du = (global_variable::rst_mhd_tracers & 4) != 0;
    if (mtl_file.nuser != mtl_run.nuser) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "<mhd>/nscalars = " << mtl_run.nuser << " but the restart"
                << " file was written with " << mtl_file.nuser << std::endl;
      exit(EXIT_FAILURE);
    }
    nmhd_file = pmhd->nmhd + mtl_file.Total();
    if (mtl_file.xe) pmhd->xe_init_pending = false;
    if (global_variable::my_rank == 0) {
      if (mtl_run.xe && !mtl_file.xe) {
        std::cout << "mhd: restart file has no x_e tracer; <mhd>/xe_tracer starts from "
                  << "local Saha" << std::endl;
      }
      if (mtl_run.fl && !mtl_file.fl) {
        std::cout << "mhd: restart file has no floor tracer; <mhd>/floor_tracer starts "
                  << "from zero" << std::endl;
      }
      if (mtl_file.xe && !mtl_run.xe) {
        std::cout << "mhd: the restart file's x_e tracer is not read (xe_tracer off)"
                  << std::endl;
      }
      if (mtl_file.fl && !mtl_run.fl) {
        std::cout << "mhd: the restart file's floor tracer is not read (floor_tracer "
                  << "off)" << std::endl;
      }
    }
  }

  // root process reads z4c last_output_time and tracker data
  if (pz4c != nullptr) {
    Real last_output_time;
    if (global_variable::my_rank == 0 || single_file_per_rank) {
      if (resfile.Read_Reals(&last_output_time, 1,single_file_per_rank) != 1) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "z4c::last_output_time data size read from restart "
                  << "file is incorrect, restart file is broken." << std::endl;
        exit(EXIT_FAILURE);
      }
    }
#if MPI_PARALLEL_ENABLED
    if (!single_file_per_rank) {
      MPI_Bcast(&last_output_time, sizeof(Real), MPI_CHAR, 0, MPI_COMM_WORLD);
    }
#endif
    pz4c->last_output_time = last_output_time;

    for (auto &pt : pz4c->ptracker) {
      Real pos[3];
      if (global_variable::my_rank == 0 || single_file_per_rank) {
        if (resfile.Read_Reals(&pos[0], 3, single_file_per_rank) != 3) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "compact object tracker data size read from restart "
                    << "file is incorrect, restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
      }
#if MPI_PARALLEL_ENABLED
      if (!single_file_per_rank) {
        MPI_Bcast(&pos[0], 3*sizeof(Real), MPI_CHAR, 0, MPI_COMM_WORLD);
      }
#endif
      pt->SetPos(&pos[0]);
    }
  }

  if (pturb != nullptr) {
    // root process reads size the random seed
    char *rng_data = new char[sizeof(RNG_State)];
    // the master process reads the variables data
    if (global_variable::my_rank == 0 || single_file_per_rank) {
      if (resfile.Read_bytes(rng_data, 1, sizeof(RNG_State), single_file_per_rank)
          != sizeof(RNG_State)) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "RNG data size read from restart file is incorrect, "
                  << "restart file is broken." << std::endl;
        exit(EXIT_FAILURE);
      }
    }
#if MPI_PARALLEL_ENABLED
    if (!single_file_per_rank) {
      // then broadcast the RNG information
      MPI_Bcast(rng_data, sizeof(RNG_State), MPI_CHAR, 0, MPI_COMM_WORLD);
    }
#endif
    std::memcpy(&(pturb->rstate), &(rng_data[0]), sizeof(RNG_State));
  }

  // --- THE OPTIONAL PGEN STATE BLOCK (see kPgenRstMagic in pgen.hpp).  It is marked, so
  // the eight bytes read here decide: the marker means a block follows and the variable
  // data size comes after it, anything else IS the variable data size of the old layout
  // and has already been read.  That is why the read is unconditional and needs no switch
  // from the input file -- a file written without the block, which is every file every
  // other problem generator writes and every file written before this existed, takes the
  // second branch and sees exactly the bytes it always did.
  IOWrapperSizeT variablesize = sizeof(IOWrapperSizeT);
  char *variabledata = new char[variablesize];
  static_assert(sizeof(kPgenRstMagic) == sizeof(IOWrapperSizeT),
                "the pgen state marker must be exactly as long as the data size it "
                "stands in front of, or the peek below cannot fall back");
  if (global_variable::my_rank == 0 || single_file_per_rank) {
    if (resfile.Read_bytes(variabledata, 1, variablesize, single_file_per_rank)
        != variablesize) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "Variable data size read from restart file is incorrect, "
                << "restart file is broken." << std::endl;
      exit(EXIT_FAILURE);
    }
  }
#if MPI_PARALLEL_ENABLED
  // then broadcast the datasize information
  if (!single_file_per_rank) {
    MPI_Bcast(variabledata, variablesize, MPI_CHAR, 0, MPI_COMM_WORLD);
  }
#endif
  if (std::memcmp(variabledata, &(kPgenRstMagic[0]), sizeof(kPgenRstMagic)) == 0) {
    // the marker: read the length, then the payload, then the real data size
    IOWrapperSizeT nb = 0;
    if (global_variable::my_rank == 0 || single_file_per_rank) {
      if (resfile.Read_bytes(&nb, 1, sizeof(IOWrapperSizeT), single_file_per_rank)
          != sizeof(IOWrapperSizeT)) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "the problem generator state block of this restart "
                  << "file has no length, restart file is broken." << std::endl;
        exit(EXIT_FAILURE);
      }
    }
#if MPI_PARALLEL_ENABLED
    if (!single_file_per_rank) {
      MPI_Bcast(&nb, sizeof(IOWrapperSizeT), MPI_CHAR, 0, MPI_COMM_WORLD);
    }
#endif
    pgen_rststate.resize(nb);
    if (nb > 0) {
      if (global_variable::my_rank == 0 || single_file_per_rank) {
        if (resfile.Read_bytes(pgen_rststate.data(), 1, nb, single_file_per_rank) != nb) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "the problem generator state block of this restart "
                    << "file is short, restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
      }
#if MPI_PARALLEL_ENABLED
      if (!single_file_per_rank) {
        MPI_Bcast(pgen_rststate.data(), nb, MPI_CHAR, 0, MPI_COMM_WORLD);
      }
#endif
    }
    if (global_variable::my_rank == 0 || single_file_per_rank) {
      if (resfile.Read_bytes(variabledata, 1, variablesize, single_file_per_rank)
          != variablesize) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "Variable data size read from restart file is "
                  << "incorrect, restart file is broken." << std::endl;
        exit(EXIT_FAILURE);
      }
    }
#if MPI_PARALLEL_ENABLED
    if (!single_file_per_rank) {
      MPI_Bcast(variabledata, variablesize, MPI_CHAR, 0, MPI_COMM_WORLD);
    }
#endif
  }

  // --- THE MODE-3 WARM-START HEADER (kRtWarmRstMagic, utils/two_stream_warm_rst.hpp).
  // The same eight-byte peek once more, immediately behind the pgen state block: the
  // marker means the little header follows and the variable data size comes after it,
  // anything else IS the variable data size and has already been read.  The header says
  // how many per-cell history levels the tail carries -- which the tail's LENGTH cannot,
  // since one extra slab is also what an mhd wtemp looks like and two are what the hydro
  // derived cache looks like -- and carries the previous call's bdt with them.
  int nwarm_file = 0;
  Real warm_bdt_prev = 0.0;
  if (std::memcmp(variabledata, &(two_stream_rt::kRtWarmRstMagic[0]),
                  sizeof(two_stream_rt::kRtWarmRstMagic)) == 0) {
    char warm_hdr[2*sizeof(std::int32_t) + sizeof(Real)];
    IOWrapperSizeT nb = 0;
    if (global_variable::my_rank == 0 || single_file_per_rank) {
      if (resfile.Read_bytes(&nb, 1, sizeof(IOWrapperSizeT), single_file_per_rank)
          != sizeof(IOWrapperSizeT)) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "the warm-start header of this restart file has no "
                  << "length, restart file is broken." << std::endl;
        exit(EXIT_FAILURE);
      }
    }
#if MPI_PARALLEL_ENABLED
    if (!single_file_per_rank) {
      MPI_Bcast(&nb, sizeof(IOWrapperSizeT), MPI_CHAR, 0, MPI_COMM_WORLD);
    }
#endif
    if (nb != sizeof(warm_hdr)) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "the warm-start header of this restart file is "
                << nb << " bytes, not " << sizeof(warm_hdr) << ", restart file is "
                << "broken." << std::endl;
      exit(EXIT_FAILURE);
    }
    if (global_variable::my_rank == 0 || single_file_per_rank) {
      if (resfile.Read_bytes(&(warm_hdr[0]), 1, nb, single_file_per_rank) != nb) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "the warm-start header of this restart file is short, "
                  << "restart file is broken." << std::endl;
        exit(EXIT_FAILURE);
      }
      if (resfile.Read_bytes(variabledata, 1, variablesize, single_file_per_rank)
          != variablesize) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "Variable data size read from restart file is "
                  << "incorrect, restart file is broken." << std::endl;
        exit(EXIT_FAILURE);
      }
    }
#if MPI_PARALLEL_ENABLED
    if (!single_file_per_rank) {
      MPI_Bcast(&(warm_hdr[0]), nb, MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(variabledata, variablesize, MPI_CHAR, 0, MPI_COMM_WORLD);
    }
#endif
    std::int32_t hdr[2];
    std::memcpy(&(hdr[0]), &(warm_hdr[0]), sizeof(hdr));
    std::memcpy(&warm_bdt_prev, &(warm_hdr[0]) + sizeof(hdr), sizeof(warm_bdt_prev));
    nwarm_file = static_cast<int>(hdr[0]);
    if (nwarm_file < 0 || nwarm_file > 2) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "the warm-start header of this restart file claims "
                << nwarm_file << " history levels, restart file is broken." << std::endl;
      exit(EXIT_FAILURE);
    }
  }

  // --- THE <rad_vet> implicit_predictor HEADER (radvet::kVetPredRstMagic): the same peek
  // once more, behind the warm-start header.  It says how many ipred channels the tail
  // carries behind the warm-start slabs and the dt of the step they were stored on.
  int npred_file = 0;
  if (std::memcmp(variabledata, &(radvet::kVetPredRstMagic[0]),
                  sizeof(radvet::kVetPredRstMagic)) == 0) {
    char pred_hdr[2*sizeof(std::int32_t) + sizeof(Real)];
    IOWrapperSizeT nb = 0;
    bool ok = true;
    if (global_variable::my_rank == 0 || single_file_per_rank) {
      ok = (resfile.Read_bytes(&nb, 1, sizeof(IOWrapperSizeT), single_file_per_rank)
            == sizeof(IOWrapperSizeT)) && (nb == sizeof(pred_hdr));
      ok = ok && (resfile.Read_bytes(&(pred_hdr[0]), 1, nb, single_file_per_rank) == nb);
      ok = ok && (resfile.Read_bytes(variabledata, 1, variablesize, single_file_per_rank)
                  == variablesize);
    }
#if MPI_PARALLEL_ENABLED
    if (!single_file_per_rank) {
      MPI_Bcast(&ok, sizeof(bool), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(&(pred_hdr[0]), sizeof(pred_hdr), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(variabledata, variablesize, MPI_CHAR, 0, MPI_COMM_WORLD);
    }
#endif
    std::int32_t hdr[2] = {0, 0};
    if (ok) {
      std::memcpy(&(hdr[0]), &(pred_hdr[0]), sizeof(hdr));
    }
    if (!ok || hdr[0] != 1 || hdr[1] < 1 || hdr[1] > 5) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "the <rad_vet> predictor header of this restart file is "
                << "broken." << std::endl;
      exit(EXIT_FAILURE);
    }
    npred_file = static_cast<int>(hdr[1]);
  }

  // --- THE <rad_vet> time_scheme = sdirk2 HEADER (radvet::kVetTime2RstMagic), behind
  // the predictor one: nch slabs of the stored FSAL slope follow the predictor slabs.
  // (independent I/O: then the channels' boxes, radvet::RstBox; nt2_disk: the slabs the
  // record holds)
  int nt2_file = 0, nt2_ver = 1, nt2_disk = 0;
  Real t2_hv[3] = {0.0, 0.0, 0.0};
  std::vector<radvet::RstBox> t2bx;
  std::vector<std::int32_t> t2f;   // 1: the channel is stored as float, 5: as Rst40
  if (std::memcmp(variabledata, &(radvet::kVetTime2RstMagic[0]),
                  sizeof(radvet::kVetTime2RstMagic)) == 0) {
    char t2_hdr[2*sizeof(std::int32_t) + 3*sizeof(Real)];
    IOWrapperSizeT nb = 0;
    bool ok = true;
    if (global_variable::my_rank == 0 || single_file_per_rank) {
      ok = (resfile.Read_bytes(&nb, 1, sizeof(IOWrapperSizeT), single_file_per_rank)
            == sizeof(IOWrapperSizeT)) && (nb >= sizeof(t2_hdr));
      ok = ok && (resfile.Read_bytes(&(t2_hdr[0]), 1, sizeof(t2_hdr),
                                     single_file_per_rank) == sizeof(t2_hdr));
      std::int32_t v = 0;
      std::memcpy(&v, &(t2_hdr[0]), sizeof(v));
      const std::size_t szb = sizeof(radvet::RstBox);
      const std::size_t szf = (v & radvet::kRstFltBit) ? sizeof(std::int32_t) : 0;
      const std::size_t nbx = (nb - sizeof(t2_hdr))/(szb + szf);
      ok = ok && (nbx*(szb + szf) == nb - sizeof(t2_hdr));
      if (ok) {
        t2bx.resize(nbx);
        t2f.resize((szf > 0) ? nbx : 0);
      }
      ok = ok && (resfile.Read_bytes(t2bx.data(), 1, nbx*szb, single_file_per_rank)
                  == nbx*szb);
      ok = ok && (resfile.Read_bytes(t2f.data(), 1, nbx*szf, single_file_per_rank)
                  == nbx*szf);
      ok = ok && (resfile.Read_bytes(variabledata, 1, variablesize, single_file_per_rank)
                  == variablesize);
    }
#if MPI_PARALLEL_ENABLED
    if (!single_file_per_rank) {
      MPI_Bcast(&ok, sizeof(bool), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(&(t2_hdr[0]), sizeof(t2_hdr), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(variabledata, variablesize, MPI_CHAR, 0, MPI_COMM_WORLD);
      int nbx = static_cast<int>(t2bx.size());
      MPI_Bcast(&nbx, 1, MPI_INT, 0, MPI_COMM_WORLD);
      t2bx.resize(nbx);
      MPI_Bcast(t2bx.data(), nbx*sizeof(radvet::RstBox), MPI_CHAR, 0, MPI_COMM_WORLD);
      int nbf = static_cast<int>(t2f.size());
      MPI_Bcast(&nbf, 1, MPI_INT, 0, MPI_COMM_WORLD);
      t2f.resize(nbf);
      MPI_Bcast(t2f.data(), nbf, MPI_INT, 0, MPI_COMM_WORLD);
    }
#endif
    std::int32_t hdr[2] = {0, 0};
    if (ok) {
      std::memcpy(&(hdr[0]), &(t2_hdr[0]), sizeof(hdr));
      std::memcpy(&(t2_hv[0]), &(t2_hdr[0]) + sizeof(hdr), sizeof(t2_hv));
      hdr[0] &= ~(radvet::kRstFltBit | radvet::kRst40Bit | radvet::kRstPackBit);
    }
    if (!ok || hdr[0] < 1 || hdr[0] > 11 || hdr[1] < 1 || hdr[1] > 65536) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "the <rad_vet> sdirk2 header of this restart file is "
                << "broken." << std::endl;
      exit(EXIT_FAILURE);
    }
    nt2_disk = static_cast<int>(hdr[1]);
    nt2_file = t2bx.empty() ? nt2_disk : static_cast<int>(t2bx.size());
    nt2_ver = static_cast<int>(hdr[0]);
  }

  // --- THE <rad_vet> implicit_one_pass HEADER (radvet::kVetOnePassRstMagic) of older
  // files, behind the sdirk2 one: 9 Reals (18 with implicit_one_pass_auto), read and
  // ignored (the solve keeps no one-pass state)
  Real onep_hv[18];
  if (std::memcmp(variabledata, &(radvet::kVetOnePassRstMagic[0]),
                  sizeof(radvet::kVetOnePassRstMagic)) == 0) {
    IOWrapperSizeT nb = 0;
    bool ok = true;
    if (global_variable::my_rank == 0 || single_file_per_rank) {
      ok = (resfile.Read_bytes(&nb, 1, sizeof(IOWrapperSizeT), single_file_per_rank)
            == sizeof(IOWrapperSizeT)) &&
           (nb == 9*sizeof(Real) || nb == 18*sizeof(Real));
      ok = ok && (resfile.Read_bytes(&(onep_hv[0]), 1, nb, single_file_per_rank) == nb);
      ok = ok && (resfile.Read_bytes(variabledata, 1, variablesize, single_file_per_rank)
                  == variablesize);
    }
#if MPI_PARALLEL_ENABLED
    if (!single_file_per_rank) {
      MPI_Bcast(&ok, sizeof(bool), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(&nb, sizeof(IOWrapperSizeT), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(&(onep_hv[0]), sizeof(onep_hv), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(variabledata, variablesize, MPI_CHAR, 0, MPI_COMM_WORLD);
    }
#endif
    if (!ok) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "the <rad_vet> one-pass header of this restart file is "
                << "broken." << std::endl;
      exit(EXIT_FAILURE);
    }
  }

  // --- THE <rad_vet> implicit_mr_every / vet_sc_every HEADER (radvet::kVetMRRstMagic),
  // behind the one-pass one: 10 Reals, no slabs (both removed: read past)
  Real mr_hv[10];
  if (std::memcmp(variabledata, &(radvet::kVetMRRstMagic[0]),
                  sizeof(radvet::kVetMRRstMagic)) == 0) {
    IOWrapperSizeT nb = 0;
    bool ok = true;
    if (global_variable::my_rank == 0 || single_file_per_rank) {
      ok = (resfile.Read_bytes(&nb, 1, sizeof(IOWrapperSizeT), single_file_per_rank)
            == sizeof(IOWrapperSizeT)) && (nb == sizeof(mr_hv));
      ok = ok && (resfile.Read_bytes(&(mr_hv[0]), 1, nb, single_file_per_rank) == nb);
      ok = ok && (resfile.Read_bytes(variabledata, 1, variablesize, single_file_per_rank)
                  == variablesize);
    }
#if MPI_PARALLEL_ENABLED
    if (!single_file_per_rank) {
      MPI_Bcast(&ok, sizeof(bool), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(&(mr_hv[0]), sizeof(mr_hv), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(variabledata, variablesize, MPI_CHAR, 0, MPI_COMM_WORLD);
    }
#endif
    if (!ok) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "the <rad_vet> multi-rate header of this restart file is "
                << "broken." << std::endl;
      exit(EXIT_FAILURE);
    }
  }

  // --- THE <rad_vet> time2_auto_be HEADER (radvet::kVetAutoBeRstMagic), behind
  // the multi-rate one: int32 len, int32 left, no slabs (absent: stage mode, as before)
  bool abe_file = false;
  std::int32_t abe_hv[2] = {0, 0};
  if (std::memcmp(variabledata, &(radvet::kVetAutoBeRstMagic[0]),
                  sizeof(radvet::kVetAutoBeRstMagic)) == 0) {
    IOWrapperSizeT nb = 0;
    bool ok = true;
    if (global_variable::my_rank == 0 || single_file_per_rank) {
      ok = (resfile.Read_bytes(&nb, 1, sizeof(IOWrapperSizeT), single_file_per_rank)
            == sizeof(IOWrapperSizeT)) && (nb == sizeof(abe_hv));
      ok = ok && (resfile.Read_bytes(&(abe_hv[0]), 1, nb, single_file_per_rank) == nb);
      ok = ok && (resfile.Read_bytes(variabledata, 1, variablesize, single_file_per_rank)
                  == variablesize);
    }
#if MPI_PARALLEL_ENABLED
    if (!single_file_per_rank) {
      MPI_Bcast(&ok, sizeof(bool), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(&(abe_hv[0]), sizeof(abe_hv), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(variabledata, variablesize, MPI_CHAR, 0, MPI_COMM_WORLD);
    }
#endif
    if (!ok || abe_hv[0] < 0 || abe_hv[1] < 0) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "the <rad_vet> time2_auto_be header of this restart file "
                << "is broken." << std::endl;
      exit(EXIT_FAILURE);
    }
    abe_file = true;
  }

  // --- THE GENERAL-EOS INTERNAL ENERGY HEADER (kEintRstMagic, pgen.hpp), behind all the
  // others: neint_file slabs of w0(IEN), hydro then mhd, are the LAST slabs of the tail.
  int neint_file = 0, nwpv_file = 0;   // (w0(IEN) slabs; hydro w0 IDN, IVX..IVZ slabs)
  if (std::memcmp(variabledata, &(kEintRstMagic[0]), sizeof(kEintRstMagic)) == 0) {
    char eint_hdr[2*sizeof(std::int32_t)];
    IOWrapperSizeT nb = 0;
    bool ok = true;
    if (global_variable::my_rank == 0 || single_file_per_rank) {
      ok = (resfile.Read_bytes(&nb, 1, sizeof(IOWrapperSizeT), single_file_per_rank)
            == sizeof(IOWrapperSizeT)) && (nb == sizeof(eint_hdr));
      ok = ok && (resfile.Read_bytes(&(eint_hdr[0]), 1, nb, single_file_per_rank) == nb);
      ok = ok && (resfile.Read_bytes(variabledata, 1, variablesize, single_file_per_rank)
                  == variablesize);
    }
#if MPI_PARALLEL_ENABLED
    if (!single_file_per_rank) {
      MPI_Bcast(&ok, sizeof(bool), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(&(eint_hdr[0]), sizeof(eint_hdr), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(variabledata, variablesize, MPI_CHAR, 0, MPI_COMM_WORLD);
    }
#endif
    std::int32_t hdr[2] = {0, 0};
    if (ok) { std::memcpy(&(hdr[0]), &(eint_hdr[0]), sizeof(hdr)); }
    if (!ok || hdr[0] < 1 || hdr[0] > 2 || (hdr[1] != 0 && hdr[1] != 4)) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "the internal energy header of this restart file is "
                << "broken." << std::endl;
      exit(EXIT_FAILURE);
    }
    neint_file = static_cast<int>(hdr[0]);
    nwpv_file = static_cast<int>(hdr[1]);
  }

  // --- THE IMPLICIT-CK STATE HEADER (kCkRstMagic, utils/two_stream_ck_rst.hpp), behind
  // every other one: nck_file slabs, the LAST ones of each MeshBlock record.
  int nck_file = 0;
  two_stream_rt::ck_rst_restarted = true;
  if (std::memcmp(variabledata, &(two_stream_rt::kCkRstMagic[0]),
                  sizeof(two_stream_rt::kCkRstMagic)) == 0) {
    two_stream_rt::CkRstHdr ckh;
    std::memset(&ckh, 0, sizeof(ckh));
    IOWrapperSizeT nb = 0;
    bool ok = true;
    if (global_variable::my_rank == 0 || single_file_per_rank) {
      ok = (resfile.Read_bytes(&nb, 1, sizeof(IOWrapperSizeT), single_file_per_rank)
            == sizeof(IOWrapperSizeT)) && (nb == sizeof(ckh));
      ok = ok && (resfile.Read_bytes(reinterpret_cast<char *>(&ckh), 1, nb,
                                     single_file_per_rank) == nb);
      ok = ok && (resfile.Read_bytes(variabledata, 1, variablesize, single_file_per_rank)
                  == variablesize);
    }
#if MPI_PARALLEL_ENABLED
    if (!single_file_per_rank) {
      MPI_Bcast(&ok, sizeof(bool), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(&ckh, sizeof(ckh), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(variabledata, variablesize, MPI_CHAR, 0, MPI_COMM_WORLD);
    }
#endif
    if (!ok || ckh.version != 1 || ckh.nslab < 1 ||
        ckh.nslab > two_stream_rt::kCkRstMaxSlab) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "the implicit-ck state header of this restart file is "
                << "broken." << std::endl;
      exit(EXIT_FAILURE);
    }
    two_stream_rt::ck_rst_hdr = ckh;
    nck_file = ckh.nslab;
  }

  // --- THE <rad_vet> implicit_closure_thin_relax HEADER (radvet::kVetCtrRstMagic),
  // behind the implicit-ck one: nctr_file (4) slabs, the LAST of each record (read past).
  int nctr_file = 0;
  if (std::memcmp(variabledata, &(radvet::kVetCtrRstMagic[0]),
                  sizeof(radvet::kVetCtrRstMagic)) == 0) {
    char ctr_hdr[2*sizeof(std::int32_t)];
    IOWrapperSizeT nb = 0;
    bool ok = true;
    if (global_variable::my_rank == 0 || single_file_per_rank) {
      ok = (resfile.Read_bytes(&nb, 1, sizeof(IOWrapperSizeT), single_file_per_rank)
            == sizeof(IOWrapperSizeT)) && (nb == sizeof(ctr_hdr));
      ok = ok && (resfile.Read_bytes(&(ctr_hdr[0]), 1, nb, single_file_per_rank) == nb);
      ok = ok && (resfile.Read_bytes(variabledata, 1, variablesize, single_file_per_rank)
                  == variablesize);
    }
#if MPI_PARALLEL_ENABLED
    if (!single_file_per_rank) {
      MPI_Bcast(&ok, sizeof(bool), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(&(ctr_hdr[0]), sizeof(ctr_hdr), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(variabledata, variablesize, MPI_CHAR, 0, MPI_COMM_WORLD);
    }
#endif
    std::int32_t hdr[2] = {0, 0};
    if (ok) {std::memcpy(&(hdr[0]), &(ctr_hdr[0]), sizeof(hdr));}
    if (!ok || hdr[0] != 1 || hdr[1] != 4) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "the <rad_vet> thin_relax header of this restart file is "
                << "broken." << std::endl;
      exit(EXIT_FAILURE);
    }
    nctr_file = static_cast<int>(hdr[1]);
  }

  // --- THE <hydro>/rad_signal_speed HEADER (radvet::kVetRssRstMagic), behind the
  // thin_relax one: nrss_file slabs (RadiationVet::RssSlot of mode rss_mode_file), the
  // LAST of each record.
  int nrss_file = 0, rss_mode_file = -1;
  if (std::memcmp(variabledata, &(radvet::kVetRssRstMagic[0]),
                  sizeof(radvet::kVetRssRstMagic)) == 0) {
    char rss_hdr[4*sizeof(std::int32_t)];
    IOWrapperSizeT nb = 0;
    bool ok = true;
    if (global_variable::my_rank == 0 || single_file_per_rank) {
      ok = (resfile.Read_bytes(&nb, 1, sizeof(IOWrapperSizeT), single_file_per_rank)
            == sizeof(IOWrapperSizeT)) && (nb == sizeof(rss_hdr));
      ok = ok && (resfile.Read_bytes(&(rss_hdr[0]), 1, nb, single_file_per_rank) == nb);
      ok = ok && (resfile.Read_bytes(variabledata, 1, variablesize, single_file_per_rank)
                  == variablesize);
    }
#if MPI_PARALLEL_ENABLED
    if (!single_file_per_rank) {
      MPI_Bcast(&ok, sizeof(bool), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(&(rss_hdr[0]), sizeof(rss_hdr), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(variabledata, variablesize, MPI_CHAR, 0, MPI_COMM_WORLD);
    }
#endif
    std::int32_t hdr[4] = {0, 0, 0, 0};
    if (ok) {std::memcpy(&(hdr[0]), &(rss_hdr[0]), sizeof(hdr));}
    if (!ok || hdr[0] != 1 || hdr[1] < 1 || hdr[1] > 64 || hdr[2] < 0 ||
        (hdr[2] > 5 && (hdr[2] < 16 || hdr[2] > 21))) {   // mode + 16
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "the <hydro>/rad_signal_speed header of this restart "
                << "file is broken." << std::endl;
      exit(EXIT_FAILURE);
    }
    nrss_file = static_cast<int>(hdr[1]);
    rss_mode_file = static_cast<int>(hdr[2]);
  }

  // --- THE <rad_vet>/vet_gd_async HEADER (radvet::kVetVgdRstMagic), behind the
  // signal-speed one: nvgd_file (2) slabs of the pending gd build's source, the LAST of
  // each record, and the build's ncycle.
  int nvgd_file = 0, vgd_cyc_file = -1;
  if (std::memcmp(variabledata, &(radvet::kVetVgdRstMagic[0]),
                  sizeof(radvet::kVetVgdRstMagic)) == 0) {
    char vgd_hdr[4*sizeof(std::int32_t)];
    IOWrapperSizeT nb = 0;
    bool ok = true;
    if (global_variable::my_rank == 0 || single_file_per_rank) {
      ok = (resfile.Read_bytes(&nb, 1, sizeof(IOWrapperSizeT), single_file_per_rank)
            == sizeof(IOWrapperSizeT)) && (nb == sizeof(vgd_hdr));
      ok = ok && (resfile.Read_bytes(&(vgd_hdr[0]), 1, nb, single_file_per_rank) == nb);
      ok = ok && (resfile.Read_bytes(variabledata, 1, variablesize, single_file_per_rank)
                  == variablesize);
    }
#if MPI_PARALLEL_ENABLED
    if (!single_file_per_rank) {
      MPI_Bcast(&ok, sizeof(bool), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(&(vgd_hdr[0]), sizeof(vgd_hdr), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(variabledata, variablesize, MPI_CHAR, 0, MPI_COMM_WORLD);
    }
#endif
    std::int32_t hdr[4] = {0, 0, 0, 0};
    if (ok) {std::memcpy(&(hdr[0]), &(vgd_hdr[0]), sizeof(hdr));}
    if (!ok || hdr[0] != 1 || hdr[1] != 2 || hdr[2] < 0) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "the <rad_vet>/vet_gd_async header of this restart "
                << "file is broken." << std::endl;
      exit(EXIT_FAILURE);
    }
    nvgd_file = static_cast<int>(hdr[1]);
    vgd_cyc_file = static_cast<int>(hdr[2]);
  }

  // --- THE <rad_vet>/implicit_gas_src = conservative(2) HEADER
  // (radvet::kVetCskRstMagic), behind the vet_gd_async one: ncsk_file (3 or 0) slabs of
  // csk1 and the flags (skipped: the clean solve does not read them)
  int ncsk_file = 0;
  bool csk_have = false;
  if (std::memcmp(variabledata, &(radvet::kVetCskRstMagic[0]),
                  sizeof(radvet::kVetCskRstMagic)) == 0) {
    char csk_hdr[4*sizeof(std::int32_t)];
    IOWrapperSizeT nb = 0;
    bool ok = true;
    if (global_variable::my_rank == 0 || single_file_per_rank) {
      ok = (resfile.Read_bytes(&nb, 1, sizeof(IOWrapperSizeT), single_file_per_rank)
            == sizeof(IOWrapperSizeT)) && (nb == sizeof(csk_hdr));
      ok = ok && (resfile.Read_bytes(&(csk_hdr[0]), 1, nb, single_file_per_rank) == nb);
      ok = ok && (resfile.Read_bytes(variabledata, 1, variablesize, single_file_per_rank)
                  == variablesize);
    }
#if MPI_PARALLEL_ENABLED
    if (!single_file_per_rank) {
      MPI_Bcast(&ok, sizeof(bool), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(&(csk_hdr[0]), sizeof(csk_hdr), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(variabledata, variablesize, MPI_CHAR, 0, MPI_COMM_WORLD);
    }
#endif
    std::int32_t hdr[4] = {0, 0, 0, 0};
    if (ok) {std::memcpy(&(hdr[0]), &(csk_hdr[0]), sizeof(hdr));}
    if (!ok || hdr[0] != 1 || (hdr[1] != 0 && hdr[1] != 3)) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "the <rad_vet> conservative cell-F slope header of this "
                << "restart file is broken." << std::endl;
      exit(EXIT_FAILURE);
    }
    csk_have = true;
    ncsk_file = static_cast<int>(hdr[1]);
  }

  // --- THE <rad_vet>/vet_rotate_avg HEADER (radvet::kVetRaRstMagic),
  // behind the vet_gd_async one: nra_file slabs of the averaging history (densely
  // packed), the LAST of each record (skipped: no averaging is left)
  int nra_file = 0;
  std::int64_t ra_hdr[radvet::RadiationVet::VET_RA_RST_NH] = {0};
  if (std::memcmp(variabledata, &(radvet::kVetRaRstMagic[0]),
                  sizeof(radvet::kVetRaRstMagic)) == 0) {
    IOWrapperSizeT nb = 0;
    bool ok = true;
    if (global_variable::my_rank == 0 || single_file_per_rank) {
      ok = (resfile.Read_bytes(&nb, 1, sizeof(IOWrapperSizeT), single_file_per_rank)
            == sizeof(IOWrapperSizeT)) &&
           // 11 entries (+ i0); files: 10 (i0 = 0)
           (nb == sizeof(ra_hdr) || nb == sizeof(ra_hdr) - sizeof(std::int64_t));
      ok = ok && (resfile.Read_bytes(reinterpret_cast<char*>(&(ra_hdr[0])), 1, nb,
                                     single_file_per_rank) == nb);
      ok = ok && (resfile.Read_bytes(variabledata, 1, variablesize, single_file_per_rank)
                  == variablesize);
    }
#if MPI_PARALLEL_ENABLED
    if (!single_file_per_rank) {
      MPI_Bcast(&ok, sizeof(bool), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(&(ra_hdr[0]), sizeof(ra_hdr), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(variabledata, variablesize, MPI_CHAR, 0, MPI_COMM_WORLD);
    }
#endif
    if (!ok || ra_hdr[0] != 1 || ra_hdr[1] < 1) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "the <rad_vet>/vet_rotate_avg header of this restart "
                << "file is broken." << std::endl;
      exit(EXIT_FAILURE);
    }
    nra_file = static_cast<int>(ra_hdr[1]);
  }

  // --- THE <hydro|mhd>/am_vector SPIN HEADER (hydro::kAmSpinRstMagic),
  // behind the vet_rotate_avg one: nams_file slabs (am_spin, + the radiation's sdirk2
  // spin slope amk1), the last of each record
  int nams_file = 0;
  if (std::memcmp(variabledata, &(hydro::kAmSpinRstMagic[0]),
                  sizeof(hydro::kAmSpinRstMagic)) == 0) {
    char ams_hdr[4*sizeof(std::int32_t)];
    IOWrapperSizeT nb = 0;
    bool ok = true;
    if (global_variable::my_rank == 0 || single_file_per_rank) {
      ok = (resfile.Read_bytes(&nb, 1, sizeof(IOWrapperSizeT), single_file_per_rank)
            == sizeof(IOWrapperSizeT)) && (nb == sizeof(ams_hdr));
      ok = ok && (resfile.Read_bytes(&(ams_hdr[0]), 1, nb, single_file_per_rank) == nb);
      ok = ok && (resfile.Read_bytes(variabledata, 1, variablesize, single_file_per_rank)
                  == variablesize);
    }
#if MPI_PARALLEL_ENABLED
    if (!single_file_per_rank) {
      MPI_Bcast(&ok, sizeof(bool), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(&(ams_hdr[0]), sizeof(ams_hdr), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(variabledata, variablesize, MPI_CHAR, 0, MPI_COMM_WORLD);
    }
#endif
    std::int32_t hdr[4] = {0, 0, 0, 0};
    if (ok) {std::memcpy(&(hdr[0]), &(ams_hdr[0]), sizeof(hdr));}
    if (!ok || hdr[0] != 1 || hdr[1] < 1 || hdr[1] > 2) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "the am_vector spin header of this restart file is "
                << "broken." << std::endl;
      exit(EXIT_FAILURE);
    }
    nams_file = static_cast<int>(hdr[1]);
  }

  // --- THE PER-CELL PGEN SLAB HEADER (kPgenSlabRstMagic), behind the
  // spin one: npgs_file slabs, the last of each record
  int npgs_file = 0;
  if (std::memcmp(variabledata, &(kPgenSlabRstMagic[0]),
                  sizeof(kPgenSlabRstMagic)) == 0) {
    char pgs_hdr[4*sizeof(std::int32_t)];
    IOWrapperSizeT nb = 0;
    bool ok = true;
    if (global_variable::my_rank == 0 || single_file_per_rank) {
      ok = (resfile.Read_bytes(&nb, 1, sizeof(IOWrapperSizeT), single_file_per_rank)
            == sizeof(IOWrapperSizeT)) && (nb == sizeof(pgs_hdr));
      ok = ok && (resfile.Read_bytes(&(pgs_hdr[0]), 1, nb, single_file_per_rank) == nb);
      ok = ok && (resfile.Read_bytes(variabledata, 1, variablesize, single_file_per_rank)
                  == variablesize);
    }
#if MPI_PARALLEL_ENABLED
    if (!single_file_per_rank) {
      MPI_Bcast(&ok, sizeof(bool), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(&(pgs_hdr[0]), sizeof(pgs_hdr), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(variabledata, variablesize, MPI_CHAR, 0, MPI_COMM_WORLD);
    }
#endif
    std::int32_t hdr[4] = {0, 0, 0, 0};
    if (ok) {std::memcpy(&(hdr[0]), &(pgs_hdr[0]), sizeof(hdr));}
    if (!ok || hdr[0] != 1 || hdr[1] < 1 || hdr[1] > 64) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "the per-cell pgen slab header of this restart file is "
                << "broken." << std::endl;
      exit(EXIT_FAILURE);
    }
    npgs_file = static_cast<int>(hdr[1]);
  }

  // --- THE rad_vet APPLIED FACE FLUX HEADER (radvet::kVetFaxRstMagic), behind
  // the pgen slab one: nfax_file slabs, the last of each record
  int nfax_file = 0;
  if (std::memcmp(variabledata, &(radvet::kVetFaxRstMagic[0]),
                  sizeof(radvet::kVetFaxRstMagic)) == 0) {
    char fax_hdr[4*sizeof(std::int32_t)];
    IOWrapperSizeT nb = 0;
    bool ok = true;
    if (global_variable::my_rank == 0 || single_file_per_rank) {
      ok = (resfile.Read_bytes(&nb, 1, sizeof(IOWrapperSizeT), single_file_per_rank)
            == sizeof(IOWrapperSizeT)) && (nb == sizeof(fax_hdr));
      ok = ok && (resfile.Read_bytes(&(fax_hdr[0]), 1, nb, single_file_per_rank) == nb);
      ok = ok && (resfile.Read_bytes(variabledata, 1, variablesize, single_file_per_rank)
                  == variablesize);
    }
#if MPI_PARALLEL_ENABLED
    if (!single_file_per_rank) {
      MPI_Bcast(&ok, sizeof(bool), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(&(fax_hdr[0]), sizeof(fax_hdr), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(variabledata, variablesize, MPI_CHAR, 0, MPI_COMM_WORLD);
    }
#endif
    std::int32_t hdr[4] = {0, 0, 0, 0};
    if (ok) {std::memcpy(&(hdr[0]), &(fax_hdr[0]), sizeof(hdr));}
    if (!ok || hdr[0] != 1 || hdr[1] < 1 || hdr[1] > 6) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "the rad_vet applied face flux header of this restart "
                << "file is broken." << std::endl;
      exit(EXIT_FAILURE);
    }
    nfax_file = static_cast<int>(hdr[1]);
  }

  // --- THE time2_stage_local_be CARRY HEADER (radvet::kVetThcRstMagic),
  // behind the fax one: nthc_file slabs, the last of each record
  int nthc_file = 0;
  if (std::memcmp(variabledata, &(radvet::kVetThcRstMagic[0]),
                  sizeof(radvet::kVetThcRstMagic)) == 0) {
    char thc_hdr[4*sizeof(std::int32_t)];
    IOWrapperSizeT nb = 0;
    bool ok = true;
    if (global_variable::my_rank == 0 || single_file_per_rank) {
      ok = (resfile.Read_bytes(&nb, 1, sizeof(IOWrapperSizeT), single_file_per_rank)
            == sizeof(IOWrapperSizeT)) && (nb == sizeof(thc_hdr));
      ok = ok && (resfile.Read_bytes(&(thc_hdr[0]), 1, nb, single_file_per_rank) == nb);
      ok = ok && (resfile.Read_bytes(variabledata, 1, variablesize, single_file_per_rank)
                  == variablesize);
    }
#if MPI_PARALLEL_ENABLED
    if (!single_file_per_rank) {
      MPI_Bcast(&ok, sizeof(bool), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(&(thc_hdr[0]), sizeof(thc_hdr), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(variabledata, variablesize, MPI_CHAR, 0, MPI_COMM_WORLD);
    }
#endif
    std::int32_t hdr[4] = {0, 0, 0, 0};
    if (ok) {std::memcpy(&(hdr[0]), &(thc_hdr[0]), sizeof(hdr));}
    if (!ok || hdr[0] != 1 || hdr[1] < 1 || hdr[1] > 16) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "the rad_vet local_be carry header of this restart "
                << "file is broken." << std::endl;
      exit(EXIT_FAILURE);
    }
    nthc_file = static_cast<int>(hdr[1]);
  }
  // --- THE vet_gd_rotate_xfade HEADER (radvet::kVetXfdRstMagic), behind the
  // thc one: nxfd_file slabs, the last of each record
  int nxfd_file = 0;
  std::int64_t xfd_hi[radvet::kVetXfdRstNi] = {};
  Real xfd_hr[radvet::kVetXfdRstNr] = {};
  if (std::memcmp(variabledata, &(radvet::kVetXfdRstMagic[0]),
                  sizeof(radvet::kVetXfdRstMagic)) == 0) {
    char xfd_hdr[sizeof(xfd_hi) + sizeof(xfd_hr)];
    IOWrapperSizeT nb = 0;
    bool ok = true;
    if (global_variable::my_rank == 0 || single_file_per_rank) {
      ok = (resfile.Read_bytes(&nb, 1, sizeof(IOWrapperSizeT), single_file_per_rank)
            == sizeof(IOWrapperSizeT)) && (nb == sizeof(xfd_hdr));
      ok = ok && (resfile.Read_bytes(&(xfd_hdr[0]), 1, nb, single_file_per_rank) == nb);
      ok = ok && (resfile.Read_bytes(variabledata, 1, variablesize, single_file_per_rank)
                  == variablesize);
    }
#if MPI_PARALLEL_ENABLED
    if (!single_file_per_rank) {
      MPI_Bcast(&ok, sizeof(bool), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(&(xfd_hdr[0]), sizeof(xfd_hdr), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(variabledata, variablesize, MPI_CHAR, 0, MPI_COMM_WORLD);
    }
#endif
    if (ok) {
      std::memcpy(&(xfd_hi[0]), &(xfd_hdr[0]), sizeof(xfd_hi));
      std::memcpy(&(xfd_hr[0]), &(xfd_hdr[0]) + sizeof(xfd_hi), sizeof(xfd_hr));
    }
    if (!ok || xfd_hi[0] != 1 || xfd_hi[1] < 1 || xfd_hi[1] > 4096) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "the rad_vet xfade header of this restart file is broken."
                << std::endl;
      exit(EXIT_FAILURE);
    }
    nxfd_file = static_cast<int>(xfd_hi[1]);
  }
  // --- THE vet_x1_periodic WARM-START HEADER (radvet::kVetX1eRstMagic), behind the
  // fax one (an old file: behind its xfade one): nx1e_file slabs, the last of each record
  int nx1e_file = 0;
  if (std::memcmp(variabledata, &(radvet::kVetX1eRstMagic[0]),
                  sizeof(radvet::kVetX1eRstMagic)) == 0) {
    std::int32_t hdr[4] = {0, 0, 0, 0};
    IOWrapperSizeT nb = 0;
    bool ok = true;
    if (global_variable::my_rank == 0 || single_file_per_rank) {
      ok = (resfile.Read_bytes(&nb, 1, sizeof(IOWrapperSizeT), single_file_per_rank)
            == sizeof(IOWrapperSizeT)) && (nb == sizeof(hdr));
      ok = ok && (resfile.Read_bytes(&(hdr[0]), 1, nb, single_file_per_rank) == nb);
      ok = ok && (resfile.Read_bytes(variabledata, 1, variablesize, single_file_per_rank)
                  == variablesize);
    }
#if MPI_PARALLEL_ENABLED
    if (!single_file_per_rank) {
      MPI_Bcast(&ok, sizeof(bool), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(&(hdr[0]), sizeof(hdr), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(variabledata, variablesize, MPI_CHAR, 0, MPI_COMM_WORLD);
    }
#endif
    if (!ok || hdr[0] != 1 || hdr[1] < 1 || hdr[1] > 4096) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "the rad_vet vet_x1 warm-start header of this restart "
                << "file is broken." << std::endl;
      exit(EXIT_FAILURE);
    }
    nx1e_file = static_cast<int>(hdr[1]);
  }
  // --- THE ray_fvc PLANES HEADER (radvet::kVetFvcRstMagic), behind the vet_x1 one:
  // nfvc_file slabs, the last of each record
  int nfvc_file = 0;
  std::int32_t fvc_hdr[4] = {0, 0, 0, 0};
  if (std::memcmp(variabledata, &(radvet::kVetFvcRstMagic[0]),
                  sizeof(radvet::kVetFvcRstMagic)) == 0) {
    IOWrapperSizeT nb = 0;
    bool ok = true;
    if (global_variable::my_rank == 0 || single_file_per_rank) {
      ok = (resfile.Read_bytes(&nb, 1, sizeof(IOWrapperSizeT), single_file_per_rank)
            == sizeof(IOWrapperSizeT)) && (nb == sizeof(fvc_hdr));
      ok = ok && (resfile.Read_bytes(&(fvc_hdr[0]), 1, nb, single_file_per_rank) == nb);
      ok = ok && (resfile.Read_bytes(variabledata, 1, variablesize, single_file_per_rank)
                  == variablesize);
    }
#if MPI_PARALLEL_ENABLED
    if (!single_file_per_rank) {
      MPI_Bcast(&ok, sizeof(bool), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(&(fvc_hdr[0]), sizeof(fvc_hdr), MPI_CHAR, 0, MPI_COMM_WORLD);
      MPI_Bcast(variabledata, variablesize, MPI_CHAR, 0, MPI_COMM_WORLD);
    }
#endif
    if (!ok || fvc_hdr[0] != 1 || fvc_hdr[1] < 1 || fvc_hdr[1] > 4096) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "the rad_vet ray_fvc planes header of this restart "
                << "file is broken." << std::endl;
      exit(EXIT_FAILURE);
    }
    nfvc_file = static_cast<int>(fvc_hdr[1]);
  }

  IOWrapperSizeT data_size;
  std::memcpy(&data_size, &(variabledata[0]), sizeof(IOWrapperSizeT));

  // calculate total number of CC variables
  IOWrapperSizeT headeroffset;
  // master process gets file offset
  if (global_variable::my_rank == 0 || single_file_per_rank) {
    headeroffset = resfile.GetPosition(single_file_per_rank);
  }
#if MPI_PARALLEL_ENABLED
  // then broadcasts it
  if (!single_file_per_rank) {
    MPI_Bcast(&headeroffset, sizeof(IOWrapperSizeT), MPI_CHAR, 0, MPI_COMM_WORLD);
  }
#endif
  // behind all records: the lag of the light on its lines, read at the first ray build
  if (pradvet != nullptr) {
    pradvet->trk_rstf = resfile.Name();
    pradvet->trk_rsta = headeroffset + data_size*(single_file_per_rank ?
                        pm->nmb_thisrank : pm->nmb_total);
    pradvet->trk_rst1 = single_file_per_rank;
  }

  IOWrapperSizeT data_size_ = 0;
  if (phydro != nullptr) {
    data_size_ += nout1*nout2*nout3*nhydro_file*sizeof(Real); // hydro u0
  }
  if (pmhd != nullptr) {
    data_size_ += nout1*nout2*nout3*nmhd_file*sizeof(Real);   // mhd u0
    data_size_ += (nout1+1)*nout2*nout3*sizeof(Real);    // mhd b0.x1f
    data_size_ += nout1*(nout2+1)*nout3*sizeof(Real);    // mhd b0.x2f
    data_size_ += nout1*nout2*(nout3+1)*sizeof(Real);    // mhd b0.x3f
  }
  if (prad != nullptr) {
    data_size_ += nout1*nout2*nout3*nrad*sizeof(Real);   // rad i0
  }
  if (pradvet != nullptr) {
    data_size_ += nout1*nout2*nout3*nm1*sizeof(Real);    // rad_vet u0
    {
      data_size_ += (nout1+1)*nout2*nout3*sizeof(Real);  // rad_vet f0x1 (milestone 3a)
    }
  }
  // milestone 3b phase B: the x2/x3 face-normal fluxes of transport = implicit.  A file
  // written before they existed (or by an implicit_x1 run) simply does not have them:
  // that length is accepted below, with one warning, and the arrays stay zero.
  IOWrapperSizeT vetf23_size = 0;
  if (pradvet != nullptr && pradvet->trans_on) {
    vetf23_size += nout1*(nout2+1)*nout3*sizeof(Real);
    if (pradvet->trans_x3) {vetf23_size += nout1*nout2*(nout3+1)*sizeof(Real);}
  }
  bool vet_have_f23 = (vetf23_size > 0);
  data_size_ += vetf23_size;
  if (pturb != nullptr) {
    data_size_ += nout1*nout2*nout3*nforce*sizeof(Real); // forcing
  }
  if (pz4c != nullptr) {
    data_size_ += nout1*nout2*nout3*nz4c*sizeof(Real);   // z4c u0
  } else if (padm != nullptr) {
    data_size_ += nout1*nout2*nout3*nadm*sizeof(Real);   // adm u_adm
  }

  // The general-EOS temperature cache (Hydro/MHD::wtemp) is appended to the END of each
  // MeshBlock record, because it is the warm start of the c2p temperature root find and
  // a cold start lands on a different temperature in the last digits -- a restart is then
  // not a bitwise continuation.  A file written before this was added (or by a run whose
  // EOS is ideal) simply does not have the tail: accept that size too, and leave wtemp
  // as it is, which costs one cold start on the first conversion and nothing after.
  //
  // THE DERIVED CACHE (Hydro::wder and MHD::wder, p and Gamma_1) follows it, for
  // the reason spelled out on outarray_wdp in outputs.hpp: restoring wtemp alone is not
  // enough, because the first Fluxes call of the restarted cycle reconstructs p and
  // Gamma_1 that no ConsToPrim of the restarted run has produced yet, and re-deriving
  // them from the restored temperature moves them by an ULP (the log10/Pow10 round trip
  // of T is not the identity).  The hydro derived cache comes first, the MHD one behind
  // it.  Four tail lengths are therefore accepted -- both caches; the hydro derived
  // cache but not the MHD one (a file written after the hydro feature and before the MHD
  // one, which only a hydro+MHD ion-neutral run can see); wtemp only (a file written
  // before either derived cache existed, which is what every general-EOS MHD file up to
  // now is); and neither -- and only the first makes the restart a bitwise continuation.
  bool wt_hyd = (phydro != nullptr) && phydro->peos->eos_data.IsGeneral();
  bool wt_mhd = (pmhd != nullptr) && pmhd->peos->eos_data.IsGeneral();
  bool wd_hyd = wt_hyd;
  bool wd_mhd = wt_mhd;
  IOWrapperSizeT wt_size = 0;
  if (wt_hyd) { wt_size += nout1*nout2*nout3*sizeof(Real); }
  if (wt_mhd) { wt_size += nout1*nout2*nout3*sizeof(Real); }
  IOWrapperSizeT wd_size = 0;
  if (wd_hyd) { wd_size += 2*nout1*nout2*nout3*sizeof(Real); }
  if (wd_mhd) { wd_size += 2*nout1*nout2*nout3*sizeof(Real); }
  // and behind both of them, the mode-3 warm-start history: nwarm_file slabs, a number
  // the marked header above gave us rather than something inferred from the length
  // (and behind those the npred_file <rad_vet> predictor slabs, also header-declared)
  IOWrapperSizeT wm_size = static_cast<IOWrapperSizeT>(nwarm_file + npred_file + nt2_disk
                            + neint_file + nwpv_file + nck_file + nctr_file + nrss_file
                            + nvgd_file
                            + ncsk_file + nra_file + nams_file + npgs_file + nfax_file
                            + nthc_file + nxfd_file + nx1e_file + nfvc_file)
                           *nout1*nout2*nout3
                           *sizeof(Real);
  if ((data_size_ + wt_size + wd_size + wm_size) == data_size) {
    data_size_ += wt_size + wd_size + wm_size;
  } else if (wd_hyd && wd_mhd &&
             (data_size_ + wt_size + wd_size/2 + wm_size) == data_size) {
    // a run with BOTH a general-EOS hydro and a general-EOS MHD module (ion-neutral)
    // reading a file written while only the hydro derived cache existed: the hydro half
    // of the tail is there, the MHD half is not
    data_size_ += wt_size + wd_size/2 + wm_size;
    wd_mhd = false;
    if (global_variable::my_rank == 0) {
      std::cout << "### WARNING: restart file has no general-EOS MHD derived "
                << "(p, Gamma_1) cache (written before it was added); the first flux "
                << "calculation re-derives it and this restart is not bitwise."
                << std::endl;
    }
  } else if (wd_size > 0 && (data_size_ + wt_size + wm_size) == data_size) {
    data_size_ += wt_size + wm_size;
    wd_hyd = false;
    wd_mhd = false;
    if (global_variable::my_rank == 0) {
      std::cout << "### WARNING: restart file has no general-EOS derived (p, Gamma_1) "
                << "cache (written before it was added); the first flux calculation "
                << "re-derives it and this restart is not bitwise." << std::endl;
    }
  } else {
    if (wt_size > 0 && (data_size_ + wm_size) == data_size) {
      if (global_variable::my_rank == 0) {
        std::cout << "### WARNING: restart file has no general-EOS temperature cache "
                  << "(written before it was added); the first conversion to primitives "
                  << "cold starts and this restart is not bitwise." << std::endl;
      }
    }
    wt_hyd = false;
    wt_mhd = false;
    wd_hyd = false;
    wd_mhd = false;
    data_size_ += wm_size;
  }

  // the file predates the transverse face fluxes (or was written by an implicit_x1 run)
  if (data_size_ != data_size && vetf23_size > 0 &&
      (data_size_ - vetf23_size) == data_size) {
    data_size_ -= vetf23_size;
    vet_have_f23 = false;
    if (global_variable::my_rank == 0) {
      std::cout << "### WARNING: restart file carries no <rad_vet> x2/x3 face fluxes "
                << "(written before transport = implicit existed); they are "
                << "zero-initialised and the first step rebuilds them." << std::endl;
    }
  }

  if (data_size_ != data_size) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "CC data size read from restart file not equal to size "
              << "of Hydro, MHD, Rad, and/or Z4c arrays, restart file is broken."
              << std::endl;
    exit(EXIT_FAILURE);
  }

  // read CC data into host array
  int mygids = pm->gids_eachrank[global_variable::my_rank];
  IOWrapperSizeT offset_myrank = headeroffset;
  if (!single_file_per_rank) {
    offset_myrank += data_size_ * pm->gids_eachrank[global_variable::my_rank];
  }
  IOWrapperSizeT myoffset = offset_myrank;
  const IOWrapperSizeT rec_end = offset_myrank + data_size;   // (of MeshBlock 0)

  HostArray5D<Real> ccin("rst-cc-in", 1, 1, 1, 1, 1);
  HostFaceFld4D<Real> fcin("rst-fc-in", 1, 1, 1, 1);

  // calculate max/min number of MeshBlocks across all ranks
  int noutmbs_max = pm->nmb_eachrank[0];
  int noutmbs_min = pm->nmb_eachrank[0];
  for (int i=0; i<(global_variable::nranks); ++i) {
    noutmbs_max = std::max(noutmbs_max,pm->nmb_eachrank[i]);
    noutmbs_min = std::min(noutmbs_min,pm->nmb_eachrank[i]);
  }

  if (phydro != nullptr) {
    Kokkos::realloc(ccin, nmb, nhydro_file, nout3, nout2, nout1);
    for (int m=0;  m<noutmbs_max; ++m) {
      // every rank has a MB to read, so read collectively
      if (m < noutmbs_min) {
        // get ptr to cell-centered MeshBlock data
        auto mbptr = Kokkos::subview(ccin, m, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL,
                                     Kokkos::ALL);
        int mbcnt = mbptr.size();
        if (resfile.Read_Reals_at_all(mbptr.data(), mbcnt, myoffset, single_file_per_rank)
            != mbcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "CC hydro data not read correctly from rst file, "
                    << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += data_size;

      // some ranks are finished writing, so use non-collective write
      } else if (m < pm->nmb_thisrank) {
        // get ptr to MeshBlock data
        auto mbptr = Kokkos::subview(ccin, m, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL,
                                     Kokkos::ALL);
        int mbcnt = mbptr.size();
        if (resfile.Read_Reals_at(mbptr.data(), mbcnt, myoffset, single_file_per_rank)
            != mbcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "CC hydro data not read correctly from rst file, "
                    << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += data_size;
      }
    }
    if (nhydro_file == nhydro) {
      Kokkos::deep_copy(Kokkos::subview(phydro->u0, std::make_pair(0,nmb), Kokkos::ALL,
                        Kokkos::ALL, Kokkos::ALL, Kokkos::ALL), ccin);
    } else if (nhydro_file > nhydro) {
      // the file's two dual-energy slots (last) are not read
      DeepCopyAcross(Kokkos::subview(phydro->u0, std::make_pair(0,nmb), Kokkos::ALL,
                     Kokkos::ALL, Kokkos::ALL, Kokkos::ALL),
                     Kokkos::subview(ccin, Kokkos::ALL, std::make_pair(0, nhydro),
                     Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
    } else {
      // (scalars_rst_missing = zero): the file's variables into the first
      // nhydro_file slots; the scalar slots are zeroed explicitly
      Kokkos::deep_copy(Kokkos::subview(phydro->u0, std::make_pair(0,nmb),
                        std::make_pair(nhydro_file, nhydro), Kokkos::ALL, Kokkos::ALL,
                        Kokkos::ALL), 0.0);
      DeepCopyAcross(Kokkos::subview(phydro->u0, std::make_pair(0,nmb),
                     std::make_pair(0, nhydro_file), Kokkos::ALL, Kokkos::ALL,
                     Kokkos::ALL), ccin);
    }
    offset_myrank += nout1*nout2*nout3*nhydro_file*sizeof(Real); // hydro u0
    myoffset = offset_myrank;
  }

  if (pmhd != nullptr) {
    Kokkos::realloc(ccin, nmb, nmhd_file, nout3, nout2, nout1);
    for (int m=0;  m<noutmbs_max; ++m) {
      // every rank has a MB to read, so read collectively
      if (m < noutmbs_min) {
        // get ptr to cell-centered MeshBlock data
        auto mbptr = Kokkos::subview(ccin, m, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL,
                                   Kokkos::ALL);
        int mbcnt = mbptr.size();
        if (resfile.Read_Reals_at_all(mbptr.data(), mbcnt, myoffset, single_file_per_rank)
            != mbcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "CC mhd data not read correctly from rst file, "
                    << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += data_size;
      // some ranks are finished writing, so use non-collective write
      } else if (m < pm->nmb_thisrank) {
        // get ptr to MeshBlock data
        auto mbptr = Kokkos::subview(ccin, m, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL,
                                     Kokkos::ALL);
        int mbcnt = mbptr.size();
        if (resfile.Read_Reals_at(mbptr.data(), mbcnt, myoffset, single_file_per_rank)
            != mbcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "CC mhd data not read correctly from rst file, "
                    << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += data_size;
      }
    }
    if (mtl_file.Mask() == mtl_run.Mask()) {
      Kokkos::deep_copy(Kokkos::subview(pmhd->u0, std::make_pair(0,nmb), Kokkos::ALL,
                        Kokkos::ALL, Kokkos::ALL, Kokkos::ALL), ccin);
    } else {
      // MHD variables + user scalars (a common prefix), then each tracer
      // present in both; the run's tracer slots start at zero
      const int npre = pmhd->nmhd + mtl_run.nuser;
      Kokkos::deep_copy(Kokkos::subview(pmhd->u0, std::make_pair(0,nmb),
                        std::make_pair(npre, nmhd), Kokkos::ALL, Kokkos::ALL,
                        Kokkos::ALL), 0.0);
      DeepCopyAcross(Kokkos::subview(pmhd->u0, std::make_pair(0,nmb),
                     std::make_pair(0, npre), Kokkos::ALL, Kokkos::ALL, Kokkos::ALL),
                     Kokkos::subview(ccin, Kokkos::ALL, std::make_pair(0, npre),
                     Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
      const int nm = pmhd->nmhd;
      const int run_off[2] = {mtl_run.XeOff(), mtl_run.FlOff()};
      const int file_off[2] = {mtl_file.XeOff(), mtl_file.FlOff()};
      for (int t=0; t<2; ++t) {
        if (run_off[t] < 0 || file_off[t] < 0) continue;
        const int nr = nm + run_off[t], nf = nm + file_off[t];
        DeepCopyAcross(Kokkos::subview(pmhd->u0, std::make_pair(0,nmb),
                       std::make_pair(nr, nr+1), Kokkos::ALL, Kokkos::ALL, Kokkos::ALL),
                       Kokkos::subview(ccin, Kokkos::ALL, std::make_pair(nf, nf+1),
                       Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
      }
    }
    offset_myrank += nout1*nout2*nout3*nmhd_file*sizeof(Real);   // mhd u0
    myoffset = offset_myrank;

    Kokkos::realloc(fcin.x1f, nmb, nout3, nout2, nout1+1);
    Kokkos::realloc(fcin.x2f, nmb, nout3, nout2+1, nout1);
    Kokkos::realloc(fcin.x3f, nmb, nout3+1, nout2, nout1);
    // read FC data into host array, again one MeshBlock at a time
    for (int m=0;  m<noutmbs_max; ++m) {
      // every rank has a MB to write, so write collectively
      if (m < noutmbs_min) {
        // get ptr to x1-face field
        auto x1fptr = Kokkos::subview(fcin.x1f, m, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL);
        int fldcnt = x1fptr.size();

        if (resfile.Read_Reals_at_all(x1fptr.data(), fldcnt, myoffset,
                                      single_file_per_rank) != fldcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "Input b0.x1f field not read correctly from rst file, "
                << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += fldcnt*sizeof(Real);

        // get ptr to x2-face field
        auto x2fptr = Kokkos::subview(fcin.x2f, m, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL);
        fldcnt = x2fptr.size();

        if (resfile.Read_Reals_at_all(x2fptr.data(), fldcnt, myoffset,
                                      single_file_per_rank) != fldcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "Input b0.x2f field not read correctly from rst file, "
                << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += fldcnt*sizeof(Real);

        // get ptr to x3-face field
        auto x3fptr = Kokkos::subview(fcin.x3f, m, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL);
        fldcnt = x3fptr.size();

        if (resfile.Read_Reals_at_all(x3fptr.data(), fldcnt, myoffset,
                                      single_file_per_rank) != fldcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "Input b0.x3f field not read correctly from rst file, "
                << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += fldcnt*sizeof(Real);

        myoffset += data_size-(x1fptr.size()+x2fptr.size()+x3fptr.size())*sizeof(Real);
      } else if (m < pm->nmb_thisrank) {
        // get ptr to x1-face field
        auto x1fptr = Kokkos::subview(fcin.x1f, m, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL);
        int fldcnt = x1fptr.size();

        if (resfile.Read_Reals_at(x1fptr.data(), fldcnt, myoffset,
                                      single_file_per_rank) != fldcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "Input b0.x1f field not read correctly from rst file, "
                << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += fldcnt*sizeof(Real);

        // get ptr to x2-face field
        auto x2fptr = Kokkos::subview(fcin.x2f, m, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL);
        fldcnt = x2fptr.size();

        if (resfile.Read_Reals_at(x2fptr.data(), fldcnt, myoffset,
                                      single_file_per_rank) != fldcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "Input b0.x2f field not read correctly from rst file, "
                << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += fldcnt*sizeof(Real);

        // get ptr to x3-face field
        auto x3fptr = Kokkos::subview(fcin.x3f, m, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL);
        fldcnt = x3fptr.size();

        if (resfile.Read_Reals_at(x3fptr.data(), fldcnt, myoffset,
                                      single_file_per_rank) != fldcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "Input b0.x3f field not read correctly from rst file, "
                << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += fldcnt*sizeof(Real);

        myoffset += data_size-(x1fptr.size()+x2fptr.size()+x3fptr.size())*sizeof(Real);
      }
    }
    Kokkos::deep_copy(Kokkos::subview(pmhd->b0.x1f, std::make_pair(0,nmb), Kokkos::ALL,
                      Kokkos::ALL, Kokkos::ALL), fcin.x1f);
    Kokkos::deep_copy(Kokkos::subview(pmhd->b0.x2f, std::make_pair(0,nmb), Kokkos::ALL,
                      Kokkos::ALL, Kokkos::ALL), fcin.x2f);
    Kokkos::deep_copy(Kokkos::subview(pmhd->b0.x3f, std::make_pair(0,nmb), Kokkos::ALL,
                      Kokkos::ALL, Kokkos::ALL), fcin.x3f);
    offset_myrank += (nout1+1)*nout2*nout3*sizeof(Real);    // mhd b0.x1f
    offset_myrank += nout1*(nout2+1)*nout3*sizeof(Real);    // mhd b0.x2f
    offset_myrank += nout1*nout2*(nout3+1)*sizeof(Real);    // mhd b0.x3f
    myoffset = offset_myrank;
  }

  if (prad != nullptr) {
    Kokkos::realloc(ccin, nmb, nrad, nout3, nout2, nout1);
    for (int m=0;  m<noutmbs_max; ++m) {
      // every rank has a MB to read, so read collectively
      if (m < noutmbs_min) {
        // get ptr to cell-centered MeshBlock data
        auto mbptr = Kokkos::subview(ccin, m, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL,
                                     Kokkos::ALL);
        int mbcnt = mbptr.size();
        if (resfile.Read_Reals_at_all(mbptr.data(), mbcnt, myoffset,
                                      single_file_per_rank) != mbcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "CC rad data not read correctly from rst file, "
                    << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += data_size;

      // some ranks are finished writing, so use non-collective write
      } else if (m < pm->nmb_thisrank) {
        // get ptr to MeshBlock data
        auto mbptr = Kokkos::subview(ccin, m, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL,
                                     Kokkos::ALL);
        int mbcnt = mbptr.size();
        if (resfile.Read_Reals_at(mbptr.data(), mbcnt, myoffset,
                                      single_file_per_rank) != mbcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "CC rad data not read correctly from rst file, "
                    << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += data_size;
      }
    }
    Kokkos::deep_copy(Kokkos::subview(prad->i0, std::make_pair(0,nmb), Kokkos::ALL,
                      Kokkos::ALL, Kokkos::ALL, Kokkos::ALL), ccin);
    offset_myrank += nout1*nout2*nout3*nrad*sizeof(Real);   // radiation i0
    myoffset = offset_myrank;
  }

  if (pradvet != nullptr) {
    Kokkos::realloc(ccin, nmb, nm1, nout3, nout2, nout1);
    for (int m=0;  m<noutmbs_max; ++m) {
      // every rank has a MB to read, so read collectively
      if (m < noutmbs_min) {
        auto mbptr = Kokkos::subview(ccin, m, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL,
                                     Kokkos::ALL);
        int mbcnt = mbptr.size();
        if (resfile.Read_Reals_at_all(mbptr.data(), mbcnt, myoffset,
                                      single_file_per_rank) != mbcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "CC rad_vet data not read correctly from rst file, "
                    << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += data_size;

      // some ranks are finished reading, so use non-collective read
      } else if (m < pm->nmb_thisrank) {
        auto mbptr = Kokkos::subview(ccin, m, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL,
                                     Kokkos::ALL);
        int mbcnt = mbptr.size();
        if (resfile.Read_Reals_at(mbptr.data(), mbcnt, myoffset,
                                  single_file_per_rank) != mbcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "CC rad_vet data not read correctly from rst file, "
                    << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += data_size;
      }
    }
    Kokkos::deep_copy(Kokkos::subview(pradvet->u0, std::make_pair(0,nmb), Kokkos::ALL,
                      Kokkos::ALL, Kokkos::ALL, Kokkos::ALL), ccin);
    offset_myrank += nout1*nout2*nout3*nm1*sizeof(Real);    // rad_vet u0
    myoffset = offset_myrank;

    // milestone 3a / 3b phase B: the persistent face fluxes, read back in the same order
    // the writer (src/outputs/restart.cpp) put them down: f0x1, then f0x2, then f0x3.
    auto rdface = [&](HostArray4D<Real> &arr) {
      for (int m=0;  m<noutmbs_max; ++m) {
        if (m < noutmbs_min) {
          auto mbptr = Kokkos::subview(arr, m, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL);
          int mbcnt = mbptr.size();
          if (resfile.Read_Reals_at_all(mbptr.data(), mbcnt, myoffset,
                                        single_file_per_rank) != mbcnt) {
            std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                      << std::endl << "rad_vet face data not read correctly from rst "
                      << "file, restart file is broken." << std::endl;
            exit(EXIT_FAILURE);
          }
          myoffset += data_size;
        } else if (m < pm->nmb_thisrank) {
          auto mbptr = Kokkos::subview(arr, m, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL);
          int mbcnt = mbptr.size();
          if (resfile.Read_Reals_at(mbptr.data(), mbcnt, myoffset,
                                    single_file_per_rank) != mbcnt) {
            std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                      << std::endl << "rad_vet face data not read correctly from rst "
                      << "file, restart file is broken." << std::endl;
            exit(EXIT_FAILURE);
          }
          myoffset += data_size;
        }
      }
    };
    {
      HostArray4D<Real> fcin("vetfcin", nmb, nout3, nout2, nout1+1);
      for (int m=0;  m<noutmbs_max; ++m) {
        if (m < noutmbs_min) {
          auto mbptr = Kokkos::subview(fcin, m, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL);
          int mbcnt = mbptr.size();
          if (resfile.Read_Reals_at_all(mbptr.data(), mbcnt, myoffset,
                                        single_file_per_rank) != mbcnt) {
            std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                      << std::endl << "rad_vet face data not read correctly from rst "
                      << "file, restart file is broken." << std::endl;
            exit(EXIT_FAILURE);
          }
          myoffset += data_size;
        } else if (m < pm->nmb_thisrank) {
          auto mbptr = Kokkos::subview(fcin, m, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL);
          int mbcnt = mbptr.size();
          if (resfile.Read_Reals_at(mbptr.data(), mbcnt, myoffset,
                                    single_file_per_rank) != mbcnt) {
            std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                      << std::endl << "rad_vet face data not read correctly from rst "
                      << "file, restart file is broken." << std::endl;
            exit(EXIT_FAILURE);
          }
          myoffset += data_size;
        }
      }
      Kokkos::deep_copy(Kokkos::subview(pradvet->f0x1, std::make_pair(0,nmb), Kokkos::ALL,
                        Kokkos::ALL, Kokkos::ALL), fcin);
      offset_myrank += (nout1+1)*nout2*nout3*sizeof(Real);   // rad_vet f0x1
      // (the file's faces, also from a cycle-0 file: no InitFaceFluxes in SolveBegin)
      pradvet->cln_faces_set = true;
      myoffset = offset_myrank;
    }
    if (vet_have_f23) {
      HostArray4D<Real> f2in("vetf2in", nmb, nout3, nout2+1, nout1);
      rdface(f2in);
      Kokkos::deep_copy(Kokkos::subview(pradvet->f0x2, std::make_pair(0,nmb), Kokkos::ALL,
                        Kokkos::ALL, Kokkos::ALL), f2in);
      offset_myrank += nout1*(nout2+1)*nout3*sizeof(Real);   // rad_vet f0x2
      myoffset = offset_myrank;
      if (pradvet->trans_x3) {
        HostArray4D<Real> f3in("vetf3in", nmb, nout3+1, nout2, nout1);
        rdface(f3in);
        Kokkos::deep_copy(Kokkos::subview(pradvet->f0x3, std::make_pair(0,nmb),
                          Kokkos::ALL, Kokkos::ALL, Kokkos::ALL), f3in);
        offset_myrank += nout1*nout2*(nout3+1)*sizeof(Real);   // rad_vet f0x3
        myoffset = offset_myrank;
      }
    }
  }

  if (pturb != nullptr) {
    Kokkos::realloc(ccin, nmb, nforce, nout3, nout2, nout1);
    for (int m=0;  m<noutmbs_max; ++m) {
      // every rank has a MB to read, so read collectively
      if (m < noutmbs_min) {
        // get ptr to cell-centered MeshBlock data
        auto mbptr = Kokkos::subview(ccin, m, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL,
                                     Kokkos::ALL);
        int mbcnt = mbptr.size();
        if (resfile.Read_Reals_at_all(mbptr.data(), mbcnt, myoffset,
                                      single_file_per_rank) != mbcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "CC turb data not read correctly from rst file, "
                    << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += data_size;

      // some ranks are finished writing, so use non-collective write
      } else if (m < pm->nmb_thisrank) {
        // get ptr to MeshBlock data
        auto mbptr = Kokkos::subview(ccin, m, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL,
                                     Kokkos::ALL);
        int mbcnt = mbptr.size();
        if (resfile.Read_Reals_at(mbptr.data(), mbcnt, myoffset,
                                      single_file_per_rank) != mbcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "CC turb data not read correctly from rst file, "
                    << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += data_size;
      }
    }
    Kokkos::deep_copy(Kokkos::subview(pturb->force, std::make_pair(0,nmb), Kokkos::ALL,
                      Kokkos::ALL, Kokkos::ALL, Kokkos::ALL), ccin);
    offset_myrank += nout1*nout2*nout3*nforce*sizeof(Real); // forcing
    myoffset = offset_myrank;
  }

  if (pz4c != nullptr) {
    Kokkos::realloc(ccin, nmb, nz4c, nout3, nout2, nout1);
    for (int m=0;  m<noutmbs_max; ++m) {
      // every rank has a MB to read, so read collectively
      if (m < noutmbs_min) {
        // get ptr to cell-centered MeshBlock data
        auto mbptr = Kokkos::subview(ccin, m, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL,
                                     Kokkos::ALL);
        int mbcnt = mbptr.size();
        if (resfile.Read_Reals_at_all(mbptr.data(), mbcnt, myoffset,
                                      single_file_per_rank) != mbcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "CC z4c data not read correctly from rst file, "
                    << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += data_size;

      // some ranks are finished writing, so use non-collective write
      } else if (m < pm->nmb_thisrank) {
        // get ptr to MeshBlock data
        auto mbptr = Kokkos::subview(ccin, m, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL,
                                     Kokkos::ALL);
        int mbcnt = mbptr.size();
        if (resfile.Read_Reals_at(mbptr.data(), mbcnt, myoffset,
                                      single_file_per_rank) != mbcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "CC z4c data not read correctly from rst file, "
                    << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += data_size;
      }
    }
    Kokkos::deep_copy(Kokkos::subview(pz4c->u0, std::make_pair(0,nmb), Kokkos::ALL,
                      Kokkos::ALL, Kokkos::ALL, Kokkos::ALL), ccin);
    offset_myrank += nout1*nout2*nout3*nz4c*sizeof(Real);   // z4c u0
    myoffset = offset_myrank;

    // We also need to reinitialize the ADM data.
    pz4c->Z4cToADM(pmy_mesh_->pmb_pack);
  } else if (padm != nullptr) {
    Kokkos::realloc(ccin, nmb, nadm, nout3, nout2, nout1);
    for (int m=0;  m<noutmbs_max; ++m) {
      // every rank has a MB to read, so read collectively
      if (m < noutmbs_min) {
        // get ptr to cell-centered MeshBlock data
        auto mbptr = Kokkos::subview(ccin, m, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL,
                                     Kokkos::ALL);
        int mbcnt = mbptr.size();
        if (resfile.Read_Reals_at_all(mbptr.data(), mbcnt, myoffset,
                                      single_file_per_rank) != mbcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "CC adm data not read correctly from rst file, "
                    << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += data_size;

      // some ranks are finished writing, so use non-collective write
      } else if (m < pm->nmb_thisrank) {
        // get ptr to MeshBlock data
        auto mbptr = Kokkos::subview(ccin, m, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL,
                                     Kokkos::ALL);
        int mbcnt = mbptr.size();
        if (resfile.Read_Reals_at(mbptr.data(), mbcnt, myoffset,
                                      single_file_per_rank) != mbcnt) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "CC adm data not read correctly from rst file, "
                    << "restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
        myoffset += data_size;
      }
    }
    Kokkos::deep_copy(Kokkos::subview(padm->u_adm, std::make_pair(0,nmb), Kokkos::ALL,
                      Kokkos::ALL, Kokkos::ALL, Kokkos::ALL), ccin);
    offset_myrank += nout1*nout2*nout3*nadm*sizeof(Real);   // adm u_adm
    myoffset = offset_myrank;
  }

  // read the general-EOS temperature cache, written last (see the size check above),
  // and the derived (p, Gamma_1) cache that follows it
  // THE WARM-START HISTORY comes behind them, and is wanted only by a run that will
  // actually keep one: problem/rt_impl_warm > 0 under the mode-3 column solve.  It is
  // read here but cannot be delivered here -- the Views it belongs in are allocated by
  // the first RT call, long after this -- so it is parked in the staging of
  // utils/two_stream_warm_rst.hpp and the lazy allocation consumes it.  Asking pin
  // rather than two_stream_rt::rt_impl_warm because the problem generator has not run
  // yet and has therefore not set it.
  int warm_want = 0;
  if (pin->DoesParameterExist("problem", "rt_impl_warm") &&
      pin->DoesParameterExist("problem", "rt_implicit_column")) {
    if (pin->GetInteger("problem", "rt_implicit_column") == 3) {
      warm_want = pin->GetInteger("problem", "rt_impl_warm");
    }
  }
  int nwarm_read = (warm_want > 0) ? nwarm_file : 0;
  if (warm_want > 0 && nwarm_file == 0 && global_variable::my_rank == 0) {
    std::cout << "### WARNING: restart file has no mode-3 warm-start history (written "
              << "before it was added, or by a run without one); the first column solve "
              << "cold starts and this restart is not bitwise." << std::endl;
  }
  if (warm_want > 1 && nwarm_file == 1 && global_variable::my_rank == 0) {
    std::cout << "### WARNING: restart file carries only one mode-3 warm-start history "
              << "level and problem/rt_impl_warm = 2 wants two; the first column solve "
              << "does not extrapolate and this restart is not bitwise." << std::endl;
  }
  // time_scheme = sdirk2: the stored slope, when this run wants one of that size.  A
  // file without it leaves t2_ok = false: the first step is backward Euler.
  // a be_only run never uses the slope (each step is backward Euler); the same block
  // carries the clean scheme's state, with any time scheme
  if (pradvet != nullptr && nt2_file == 0) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "the restart file has no <rad_vet> clean block: a file of "
              << "an older code (not supported: start fresh)" << std::endl;
    exit(EXIT_FAILURE);
  }
  const bool t2_h2 = (pradvet != nullptr);
  const bool t2_want = t2_h2 && !pradvet->t2_beonly;
  const bool t2_acc = (pradvet != nullptr) && (nt2_file > 0) &&
                      pradvet->Time2RstAccept(nt2_file, nt2_ver);
  const bool t2_read = t2_acc &&
                       (!t2_h2 || static_cast<int>(pradvet->t2k1.extent(0)) >= nmb);
  if (t2_want && !t2_read && global_variable::my_rank == 0) {
    std::cout << "### WARNING: restart file has no <rad_vet> sdirk2 slope; the first "
              << "step is backward Euler and this restart is not bitwise." << std::endl;
  }
  // the time2_auto_be back-off state of the dumping run (a skip run in
  // progress continues; the record is written only then)
  if (abe_file && pradvet != nullptr) {
    pradvet->t2_abe_len = static_cast<int>(abe_hv[0]);
    pradvet->t2_abe_left = static_cast<int>(abe_hv[1]);
    if (global_variable::my_rank == 0) {
      std::cout << "<rad_vet> time2_auto_be skip run restored (len "
                << abe_hv[0] << ", left " << abe_hv[1] << ")" << std::endl;
    }
  }
  // <hydro|mhd>/rad_signal_speed: the signal-speed inputs of the last VET step, staged
  // for RadiationVet::RssPrime (Driver::Initialize) when this run uses the signal speed
  const bool rss_read = (nrss_file > 0) && (pradvet != nullptr) &&
                        ((phydro != nullptr && phydro->rad_signal_speed) ||
                         (pmhd != nullptr && pmhd->rad_signal_speed));
  // (<rad_vet>/vet_rotate_avg history of older files: skipped, no averaging is left)
  // am_vector: the spin (+ amk1) when this run carries one too
  hydro::AmModule *pam_rst = hydro::AmModuleOf(pmy_mesh_->pmb_pack);
  const bool ams_read = (nams_file > 0) && (pam_rst != nullptr) && pam_rst->am_vector;
  if (pam_rst != nullptr && pam_rst->am_vector && nams_file == 0 &&
      global_variable::my_rank == 0) {
    std::cout << "### WARNING: restart file has no am_vector spin; it restarts from 0 "
              << "(the total L budget then jumps by the spin, and with am_spin_return "
                 "the "
              << "restart is not bitwise)." << std::endl;
  }
  if (wt_hyd || wt_mhd || nwarm_read > 0 || t2_read ||
      nck_file > 0 ||
      neint_file > 0 ||   // an ideal-gas eint slab alone
      rss_read || ams_read ||
      npgs_file > 0 || nfax_file > 0 || nthc_file > 0 || nxfd_file > 0 ||
      nx1e_file > 0 || nfvc_file > 0) {
    const IOWrapperSizeT tail0 = offset_myrank;
    HostArray4D<Real> wtin("rst-wt-in", 1, 1, 1, 1);
    Kokkos::realloc(wtin, nmb, nout3, nout2, nout1);
    // fills wtin with the next per-MeshBlock slab and advances the offsets; the caller
    // copies it where it belongs, which is a 4D array for wtemp and one channel of the
    // 5D wder for the derived cache
    // independent I/O: a MeshBlock's tail slabs are contiguous in its record, so they
    // are read ahead, up to 1 GiB per rank at a time (ROMIO fails a single request of
    // 2^31 bytes), with one read per MeshBlock
    // (one slab per MeshBlock from the start: a read-ahead of k = 1 slab keeps
    // this shape)
    HostArray5D<Real> rab("rst-tail-ahead", nmb, 1, nout3, nout2, nout1);
    const IOWrapperSizeT slab = nout1*nout2*nout3*sizeof(Real);
    IOWrapperSizeT rab0 = 0, rab1 = 0;   // the file range (of MeshBlock 0) rab holds
    auto read_slab = [&](const char *what) {
      if (!IOWrapper::collective) {
        if (offset_myrank < rab0 || offset_myrank >= rab1) {
          const IOWrapperSizeT k = std::max<IOWrapperSizeT>(1, std::min<IOWrapperSizeT>(
              (rec_end - offset_myrank)/slab, (IOWrapperSizeT{1} << 30)/(nmb*slab)));
          if (rab.extent(1) < k) Kokkos::realloc(rab, nmb, k, nout3, nout2, nout1);
          for (int m=0; m<nmb; ++m) {
            const IOWrapperSizeT nr = k*slab/sizeof(Real);
            if (resfile.Read_Reals_at(&rab(m,0,0,0,0), nr, offset_myrank + m*data_size,
                                      single_file_per_rank) != nr) {
              std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                        << std::endl << what << " cache not read correctly from rst "
                        << "file, restart file is broken." << std::endl;
              exit(EXIT_FAILURE);
            }
          }
          rab0 = offset_myrank;
          rab1 = offset_myrank + k*slab;
        }
        const int q = static_cast<int>((offset_myrank - rab0)/slab);
        Kokkos::deep_copy(wtin, Kokkos::subview(rab, Kokkos::ALL, q, Kokkos::ALL,
                                                Kokkos::ALL, Kokkos::ALL));
        offset_myrank += slab;
        myoffset = offset_myrank;
        return;
      }
      for (int m=0;  m<noutmbs_max; ++m) {
        if (m < noutmbs_min) {
          auto mbptr = Kokkos::subview(wtin, m, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL);
          int mbcnt = mbptr.size();
          if (resfile.Read_Reals_at_all(mbptr.data(), mbcnt, myoffset,
                                        single_file_per_rank) != mbcnt) {
            std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                      << std::endl << what << " cache not read correctly from rst file, "
                      << "restart file is broken." << std::endl;
            exit(EXIT_FAILURE);
          }
          myoffset += data_size;
        } else if (m < pm->nmb_thisrank) {
          auto mbptr = Kokkos::subview(wtin, m, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL);
          int mbcnt = mbptr.size();
          if (resfile.Read_Reals_at(mbptr.data(), mbcnt, myoffset,
                                    single_file_per_rank) != mbcnt) {
            std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                      << std::endl << what << " cache not read correctly from rst file, "
                      << "restart file is broken." << std::endl;
            exit(EXIT_FAILURE);
          }
          myoffset += data_size;
        }
      }
      offset_myrank += nout1*nout2*nout3*sizeof(Real);
      myoffset = offset_myrank;
    };
    if (wt_hyd) {
      read_slab("hydro");
      Kokkos::deep_copy(Kokkos::subview(phydro->wtemp, std::make_pair(0,nmb), Kokkos::ALL,
                        Kokkos::ALL, Kokkos::ALL), wtin);
    }
    if (wt_mhd) {
      read_slab("mhd");
      Kokkos::deep_copy(Kokkos::subview(pmhd->wtemp, std::make_pair(0,nmb), Kokkos::ALL,
                        Kokkos::ALL, Kokkos::ALL), wtin);
    }
    if (wd_hyd) {
      read_slab("hydro pressure");
      DeepCopyAcross(Kokkos::subview(phydro->wder, std::make_pair(0,nmb),
                     static_cast<int>(IDPR), Kokkos::ALL, Kokkos::ALL,
                     Kokkos::ALL), wtin);
      read_slab("hydro Gamma_1");
      DeepCopyAcross(Kokkos::subview(phydro->wder, std::make_pair(0,nmb),
                     static_cast<int>(IDG1), Kokkos::ALL, Kokkos::ALL,
                     Kokkos::ALL), wtin);
      // both caches are in place: the first conversion to primitives of this run must
      // not re-derive them, or the restart is not a bitwise continuation.  See
      // Hydro::c2p_freeze_derived.
      phydro->c2p_freeze_derived = true;
    }
    if (wd_mhd) {
      read_slab("mhd pressure");
      DeepCopyAcross(Kokkos::subview(pmhd->wder, std::make_pair(0,nmb),
                     static_cast<int>(IDPR), Kokkos::ALL, Kokkos::ALL,
                     Kokkos::ALL), wtin);
      read_slab("mhd Gamma_1");
      DeepCopyAcross(Kokkos::subview(pmhd->wder, std::make_pair(0,nmb),
                     static_cast<int>(IDG1), Kokkos::ALL, Kokkos::ALL,
                     Kokkos::ALL), wtin);
      // the MHD counterpart of the line above; see MHD::c2p_freeze_derived
      pmhd->c2p_freeze_derived = true;
    }
    if (nwarm_read > 0) {
      namespace ts = two_stream_rt;
      ts::rt_warm_stage_nmb = nmb;
      ts::rt_warm_stage_n3 = nout3;
      ts::rt_warm_stage_n2 = nout2;
      ts::rt_warm_stage_n1 = nout1;
      ts::rt_warm_stage_nlev = nwarm_read;
      ts::rt_c3_bdt_prev = warm_bdt_prev;
      const std::size_t nw = static_cast<std::size_t>(nmb)*nout3*nout2*nout1;
      read_slab("rt warm start");
      ts::rt_warm_stage.assign(wtin.data(), wtin.data() + nw);
      if (nwarm_read > 1) {
        read_slab("rt warm start 2");
        ts::rt_warm_stage2.assign(wtin.data(), wtin.data() + nw);
      }
    }
    if (t2_read) {
      // the slope slabs sit behind every other tail slab of the record
      int nprev = (wt_hyd ? 1 : 0) + (wt_mhd ? 1 : 0) + (wd_hyd ? 2 : 0)
                  + (wd_mhd ? 2 : 0)
                  + nwarm_file + npred_file;
      offset_myrank = tail0
          + static_cast<IOWrapperSizeT>(nprev)*nout1*nout2*nout3*sizeof(Real);
      myoffset = offset_myrank;
      // the channels' boxes: at[n], channel n's first byte in the record of MeshBlock 0
      // (whole Reals; t2f: its type)
      const int nbx = static_cast<int>(t2bx.size());
      auto kind = [&](const int n) {return t2f.empty() ? 0 : t2f[n];};
      auto nval = [&](const int n) {
        return static_cast<IOWrapperSizeT>((kind(n) == 5) ? 5 : (kind(n) != 0) ?
                                           sizeof(float) : sizeof(Real));
      };
      auto plane = [&](const radvet::RstBox &b) {   // (cells of one k)
        return (b.hi[0] < b.lo[0]) ? IOWrapperSizeT{0} :
            static_cast<IOWrapperSizeT>(b.hi[1] - b.lo[1] + 1)*(b.hi[2] - b.lo[2] + 1);
      };
      std::vector<IOWrapperSizeT> at(nbx + 1, offset_myrank);
      for (int n=0; n<nbx; ++n) {
        const IOWrapperSizeT nb = plane(t2bx[n])*(t2bx[n].hi[0] - t2bx[n].lo[0] + 1)*
                                  nval(n);
        at[n+1] = at[n] + (nb + sizeof(Real) - 1)/sizeof(Real)*sizeof(Real);
      }
      // channels na .. nb - 1 of every MeshBlock into dst (m, ds channels, k, j, i), the
      // cells outside a box its fill: a few k planes at a time, by the reading threads
      auto read_boxes = [&](const int na, const int nb, Real *const dst, const int ds) {
        struct Piece {int m, n, k0, k1;};
        std::vector<Piece> pc;
        for (int m=0; m<nmb; ++m) {
          for (int n=na; n<nb; ++n) {
            const IOWrapperSizeT pl = plane(t2bx[n])*nval(n);
            const int nk = (pl == 0 || !resfile.Threaded()) ? nout3 : static_cast<int>(
                std::clamp<IOWrapperSizeT>(IOWrapper::kReadPiece/pl, 1, nout3));
            for (int k=0; k<nout3; k+=nk) {
              pc.push_back({m, n, k, std::min(k + nk, nout3) - 1});
            }
          }
        }
        std::atomic<bool> ok(true);
        const bool thr = resfile.Threaded() &&
                         (at[nb] - at[na])*nmb > (IOWrapperSizeT{1} << 20);
        IOWrapper::ReadFor(pc.size(), thr, [&](const std::size_t q) {
          thread_local IOWrapper::ReadBuf rb;
          const Piece &p = pc[q];
          const radvet::RstBox &b = t2bx[p.n];
          const int kd = kind(p.n), n1 = b.hi[2] - b.lo[2] + 1;
          const IOWrapperSizeT pl = plane(b)*nval(p.n);
          const int ka = std::max(p.k0, b.lo[0]), kb = std::min(p.k1, b.hi[0]);
          const char *r = nullptr;
          if (pl > 0 && ka <= kb) {
            r = resfile.ReadPiece(rb, pl*(kb - ka + 1),
                                  at[p.n] + p.m*data_size + pl*(ka - b.lo[0]));
            if (r == nullptr) {
              ok = false;
              return;
            }
          }
          Real fill;
          std::memcpy(&fill, &b.f, sizeof(Real));
          Real *w = dst + ((static_cast<std::size_t>(p.m)*ds + (p.n - na))*nout3 + p.k0)*
                          nout2*nout1;
          for (int k = p.k0; k <= p.k1; ++k) {
            for (int j = 0; j < nout2; ++j, w += nout1) {
              if (r == nullptr || k < ka || k > kb || j < b.lo[1] || j > b.hi[1]) {
                std::fill(w, w + nout1, fill);
                continue;
              }
              std::fill(w, w + b.lo[2], fill);
              Real *v = w + b.lo[2];
              if (kd == 5) {
                const unsigned char *r5 = reinterpret_cast<const unsigned char *>(r);
                for (int i = 0; i < n1; ++i) v[i] = radvet::Rst40::Get(r5 + 5*i);
              } else if (kd != 0) {
                const float *rf = reinterpret_cast<const float *>(r);
                std::copy(rf, rf + n1, v);
              } else {
                std::memcpy(v, r, n1*sizeof(Real));
              }
              r += n1*nval(p.n);
              std::fill(v + n1, w + nout1, fill);
            }
          }
        });
        if (!ok) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "rad_vet sdirk2 slope not read correctly from "
                    << "rst file, restart file is broken." << std::endl;
          exit(EXIT_FAILURE);
        }
      };
      // (version 3: t2_ok and cln_k1ok as written, bits 2 and 4 of t2_hv[2]; before,
      // the slope was written only with t2_ok)
      const int fl = static_cast<int>(t2_hv[2] + 0.5);
      // (the rays' frame tag: -1 a file without it, 0 global, 1 local, + 2 told on a
      // Cartesian mesh too; ScInit checks it)
      radvet::g_rst_frame = (fl & 8) ? ((fl & 16) ? 1 : 0) + ((fl & 32) ? 2 : 0) : -1;
      // the rays' light, the last channels, goes into its host array as it is; not read
      // where ScInit will drop it
      const int nl = t2bx.empty() ? 0 : pradvet->t2_nfv + pradvet->t2_ntd -
                                        pradvet->Time2RstNfh();
      const bool rdl = !pradvet->RstLightDrop(radvet::g_rst_frame);
      for (int n=0; n<nt2_file - nl; ++n) {
        if (t2bx.empty()) {
          read_slab("rad_vet sdirk2 slope");
        } else {
          read_boxes(n, n + 1, wtin.data(), 1);
        }
        pradvet->Time2RstSet(n, wtin, nmb);
      }
      if (nl > 0 && rdl) {
        read_boxes(nt2_file - nl, nt2_file,
                   pradvet->Time2RstLight(nmb, nl, nout3, nout2, nout1), nl);
      }
      pradvet->t2_ok = t2_want && (nt2_ver < 3 || (fl & 2));
      pradvet->cln_k1ok = (nt2_ver < 3) ? pradvet->t2_ok : ((fl & 4) != 0);
      pradvet->pred2_ok = (t2_hv[0] > 0.0);
      pradvet->pred2_dt = t2_hv[0];
      pradvet->t2_dtprev = t2_hv[1];
      pradvet->t2_vprev = ((fl & 1) != 0);
    }
    // the internal energy (kEintRstMagic): only with the full general-EOS tail, which is
    // what makes the first conversion frozen; it goes into w0 in that conversion
    // an ideal-gas module carries it too (RstEint); it has no general tail
    const bool ei_hyd = wt_hyd || ((phydro != nullptr) && phydro->RstEint() &&
                                   !phydro->peos->eos_data.IsGeneral());
    const bool ei_mhd = wt_mhd || ((pmhd != nullptr) && pmhd->RstEint() &&
                                   !pmhd->peos->eos_data.IsGeneral());
    const int neint_want = (ei_hyd ? 1 : 0) + (ei_mhd ? 1 : 0);
    if (neint_file > 0 && neint_file == neint_want && wd_hyd == wt_hyd &&
        wd_mhd == wt_mhd) {
      int nprev = (wt_hyd ? 1 : 0) + (wt_mhd ? 1 : 0) + (wd_hyd ? 2 : 0)
                  + (wd_mhd ? 2 : 0) + nwarm_file + npred_file + nt2_disk;
      offset_myrank = tail0
          + static_cast<IOWrapperSizeT>(nprev)*nout1*nout2*nout3*sizeof(Real);
      myoffset = offset_myrank;
      if (ei_hyd) {
        read_slab("hydro internal energy");
        Kokkos::realloc(phydro->eint_rst, nmb, nout3, nout2, nout1);
        Kokkos::deep_copy(phydro->eint_rst, wtin);
        phydro->c2p_eint_rst = true;
        if (nwpv_file == 4) {
          Kokkos::realloc(phydro->w0v_rst, nmb, 4, nout3, nout2, nout1);
          for (int n=0; n<4; ++n) {
            read_slab("hydro w0 density and velocities");
            DeepCopyAcross(Kokkos::subview(phydro->w0v_rst, Kokkos::ALL, n, Kokkos::ALL,
                                           Kokkos::ALL, Kokkos::ALL), wtin);
          }
        }
      }
      if (ei_mhd) {
        read_slab("mhd internal energy");
        Kokkos::realloc(pmhd->eint_rst, nmb, nout3, nout2, nout1);
        Kokkos::deep_copy(pmhd->eint_rst, wtin);
        pmhd->c2p_eint_rst = true;
      }
    } else if (neint_want > 0 && (wd_hyd || wd_mhd) && global_variable::my_rank == 0) {
      std::cout << "### WARNING: restart file has no general-EOS internal energy "
                << "(written before it was added); with etotgrav the first conversion "
                << "re-derives it from (E - rho phi) + rho phi and this restart is not "
                << "bitwise." << std::endl;
    }
    // the implicit-ck state (kCkRstMagic): staged by slab id, consumed by the first RT
    // call(s) of the restarted run (utils/two_stream_ck_rst_state.hpp)
    if (nck_file > 0) {
      int nprev = (wt_hyd ? 1 : 0) + (wt_mhd ? 1 : 0) + (wd_hyd ? 2 : 0)
                  + (wd_mhd ? 2 : 0) + nwarm_file + npred_file + nt2_disk + neint_file
                  + nwpv_file;
      offset_myrank = tail0
          + static_cast<IOWrapperSizeT>(nprev)*nout1*nout2*nout3*sizeof(Real);
      myoffset = offset_myrank;
      two_stream_rt::ck_rst_stage.assign(two_stream_rt::kCkRstMaxSlab,
                                         std::vector<Real>());
      two_stream_rt::ck_rst_nmb = nmb;
      two_stream_rt::ck_rst_n3 = nout3;
      two_stream_rt::ck_rst_n2 = nout2;
      two_stream_rt::ck_rst_n1 = nout1;
      for (int n=0; n<nck_file; ++n) {
        read_slab("ck restart state");
        const int id = two_stream_rt::ck_rst_hdr.id[n];
        if (id < 0 || id >= two_stream_rt::kCkRstMaxSlab) continue;
        two_stream_rt::ck_rst_stage[id].assign(wtin.data(), wtin.data() + wtin.size());
      }
      two_stream_rt::ck_rst_have = true;
    }
    // the rad_signal_speed inputs (kVetRssRstMagic), the last slabs of the record
    if (rss_read) {
      int nprev = (wt_hyd ? 1 : 0) + (wt_mhd ? 1 : 0) + (wd_hyd ? 2 : 0)
                  + (wd_mhd ? 2 : 0) + nwarm_file + npred_file + nt2_disk + neint_file
                  + nwpv_file
                  + nck_file + nctr_file;
      offset_myrank = tail0
          + static_cast<IOWrapperSizeT>(nprev)*nout1*nout2*nout3*sizeof(Real);
      myoffset = offset_myrank;
      Kokkos::realloc(pradvet->rss_stage, nmb, nrss_file, nout3, nout2, nout1);
      for (int n=0; n<nrss_file; ++n) {
        read_slab("rad_signal_speed inputs");
        DeepCopyAcross(Kokkos::subview(pradvet->rss_stage, Kokkos::ALL, n,
                       Kokkos::ALL, Kokkos::ALL, Kokkos::ALL), wtin);
      }
      pradvet->rss_stage_mode = rss_mode_file;
    }
    // the am_vector spin (+ amk1), hydro::kAmSpinRstMagic, the last slabs of the record
    if (ams_read) {
      int nprev = (wt_hyd ? 1 : 0) + (wt_mhd ? 1 : 0) + (wd_hyd ? 2 : 0)
                  + (wd_mhd ? 2 : 0) + nwarm_file + npred_file + nt2_disk + neint_file
                  + nwpv_file
                  + nck_file + nctr_file + nrss_file + nvgd_file + ncsk_file + nra_file;
      offset_myrank = tail0
          + static_cast<IOWrapperSizeT>(nprev)*nout1*nout2*nout3*sizeof(Real);
      myoffset = offset_myrank;
      read_slab("am_vector spin");
      DeepCopyAcross(Kokkos::subview(pam_rst->am_spin, std::make_pair(0,nmb), Kokkos::ALL,
                     Kokkos::ALL, Kokkos::ALL), wtin);
      if (nams_file > 1) {
        read_slab("am_vector spin slope");
        if (pradvet != nullptr) {
          auto &sp = pam_rst->am_spin;
          if (pradvet->amk1.extent_int(0) == 0) {
            Kokkos::realloc(pradvet->amk1, sp.extent_int(0), sp.extent_int(1),
                            sp.extent_int(2), sp.extent_int(3));
            Kokkos::deep_copy(pradvet->amk1, 0.0);
          }
          DeepCopyAcross(Kokkos::subview(pradvet->amk1, std::make_pair(0,nmb),
                         Kokkos::ALL, Kokkos::ALL, Kokkos::ALL), wtin);
        }
      }
    }
    // the per-cell pgen slabs (kPgenSlabRstMagic), the last of the
    // record, into pgen_rst_slabs_in for the restart call of the problem generator
    if (npgs_file > 0) {
      int nprev = (wt_hyd ? 1 : 0) + (wt_mhd ? 1 : 0) + (wd_hyd ? 2 : 0)
                  + (wd_mhd ? 2 : 0) + nwarm_file + npred_file + nt2_disk + neint_file
                  + nwpv_file
                  + nck_file + nctr_file + nrss_file + nvgd_file + ncsk_file + nra_file
                  + nams_file;
      offset_myrank = tail0
          + static_cast<IOWrapperSizeT>(nprev)*nout1*nout2*nout3*sizeof(Real);
      myoffset = offset_myrank;
      pgen_rst_slabs_in = DvceArray5D<Real>("rst-pgs-in", nmb, npgs_file, nout3, nout2,
                                            nout1);
      for (int n=0; n<npgs_file; ++n) {
        read_slab("pgen slab");
        DeepCopyAcross(Kokkos::subview(pgen_rst_slabs_in, Kokkos::ALL, n, Kokkos::ALL,
                       Kokkos::ALL, Kokkos::ALL), wtin);
      }
    }
    // the rad_vet applied face fluxes (kVetFaxRstMagic), last of the record
    if (nfax_file == 0 && pradvet != nullptr && global_variable::my_rank == 0) {
      std::cout << "NOTE <rad_vet> restart: no time2_face_fct face fluxes in the file; "
                << "the first stage takes the stage-start face F" << std::endl;
    }
    if (nfax_file > 0) {
      int nprev = (wt_hyd ? 1 : 0) + (wt_mhd ? 1 : 0) + (wd_hyd ? 2 : 0)
                  + (wd_mhd ? 2 : 0) + nwarm_file + npred_file + nt2_disk + neint_file
                  + nwpv_file
                  + nck_file + nctr_file + nrss_file + nvgd_file + ncsk_file + nra_file
                  + nams_file + npgs_file;
      offset_myrank = tail0 + static_cast<IOWrapperSizeT>(nprev)*nout1*nout2*nout3
                              *sizeof(Real);
      myoffset = offset_myrank;
      DvceArray5D<Real> faxin("rst-fax-in", nmb, nfax_file, nout3, nout2, nout1);
      for (int n=0; n<nfax_file; ++n) {
        read_slab("rad_vet applied face flux");
        DeepCopyAcross(Kokkos::subview(faxin, Kokkos::ALL, n, Kokkos::ALL, Kokkos::ALL,
                       Kokkos::ALL), wtin);
      }
      const bool got = (pradvet != nullptr) && pradvet->FaxRstUnpack(faxin, nmb,
                                                                     nfax_file);
      if (global_variable::my_rank == 0) {
        std::cout << "<rad_vet> restart: applied face fluxes fax* (" << nfax_file
                  << " slabs) "
                  << (got ? "restored" : "IGNORED (no matching cmem arrays)")
                  << std::endl;
      }
    }
    // the time2_stage_local_be carry (kVetThcRstMagic) of an old file: not used
    if (nthc_file > 0 && global_variable::my_rank == 0) {
      std::cout << "<rad_vet> restart: time2_stage_local_be carry (" << nthc_file
                << " slabs) IGNORED (local_be is not in this build)" << std::endl;
    }
    // the old scheme's vet_gd_rotate_xfade state (kVetXfdRstMagic), last of the record:
    // not used (no cross-fade is left)
    if (nxfd_file > 0 && global_variable::my_rank == 0) {
      std::cout << "<rad_vet> restart: vet_gd_rotate_xfade state (" << nxfd_file
                << " slabs) IGNORED (the old scheme's cross-fade)" << std::endl;
    }
    // the vet_x1_periodic warm-start plane (kVetX1eRstMagic), last of the record
    if (nx1e_file > 0) {
      int nprev = (wt_hyd ? 1 : 0) + (wt_mhd ? 1 : 0) + (wd_hyd ? 2 : 0)
                  + (wd_mhd ? 2 : 0) + nwarm_file + npred_file + nt2_disk + neint_file
                  + nwpv_file
                  + nck_file + nctr_file + nrss_file + nvgd_file + ncsk_file + nra_file
                  + nams_file + npgs_file + nfax_file + nthc_file + nxfd_file;
      offset_myrank = tail0 + static_cast<IOWrapperSizeT>(nprev)*nout1*nout2*nout3
                              *sizeof(Real);
      myoffset = offset_myrank;
      DvceArray5D<Real> x1ein("rst-x1e-in", nmb, nx1e_file, nout3, nout2, nout1);
      for (int n=0; n<nx1e_file; ++n) {
        read_slab("rad_vet vet_x1 warm start");
        DeepCopyAcross(Kokkos::subview(x1ein, Kokkos::ALL, n, Kokkos::ALL, Kokkos::ALL,
                       Kokkos::ALL), wtin);
      }
      const bool got = (pradvet != nullptr) &&
                       pradvet->X1eRstUnpack(x1ein, nmb, nx1e_file);
      if (global_variable::my_rank == 0) {
        std::cout << "<rad_vet> restart: vet_x1_periodic warm-start plane (" << nx1e_file
                  << " slabs) " << (got ? "restored" : "IGNORED (no adaptive x1 sweep)")
                  << std::endl;
      }
    }
    // the ray_fvc planes (kVetFvcRstMagic), last of the record: held until ScFvcSetup
    if (nfvc_file > 0) {
      int nprev = (wt_hyd ? 1 : 0) + (wt_mhd ? 1 : 0) + (wd_hyd ? 2 : 0)
                  + (wd_mhd ? 2 : 0) + nwarm_file + npred_file + nt2_disk + neint_file
                  + nwpv_file
                  + nck_file + nctr_file + nrss_file + nvgd_file + ncsk_file + nra_file
                  + nams_file + npgs_file + nfax_file + nthc_file + nxfd_file
                  + nx1e_file;
      offset_myrank = tail0 + static_cast<IOWrapperSizeT>(nprev)*nout1*nout2*nout3
                              *sizeof(Real);
      myoffset = offset_myrank;
      DvceArray5D<Real> fvcin("rst-fvc-in", nmb, nfvc_file, nout3, nout2, nout1);
      for (int n=0; n<nfvc_file; ++n) {
        read_slab("rad_vet ray_fvc planes");
        DeepCopyAcross(Kokkos::subview(fvcin, Kokkos::ALL, n, Kokkos::ALL, Kokkos::ALL,
                       Kokkos::ALL), wtin);
      }
      if (pradvet != nullptr) pradvet->FvcRstStash(fvcin, &(fvc_hdr[0]));
      if (global_variable::my_rank == 0) {
        std::cout << "<rad_vet> restart: ray_fvc planes (" << nfvc_file << " slabs) "
                  << ((pradvet != nullptr) ? "held for the first pass" : "IGNORED")
                  << std::endl;
      }
    }
  }

  // call problem generator again to re-initialize data, fn ptrs, as needed
  // second argument true since this IS a restart
  CallProblemGenerator(pin, true);

  // Check that user defined BCs were enrolled if needed
  if (user_bcs) {
    if (user_bcs_func == nullptr) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "User BCs specified in <mesh> block, but not enrolled "
                << "during restart by SetProblemData()." << std::endl;
      exit(EXIT_FAILURE);
    }
  }
  // Check that user defined srcterms were enrolled if needed
  if (user_srcs) {
    if (user_srcs_func == nullptr) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "User SRCs specified in <problem> block, but not "
                << "enrolled by UserProblem()." << std::endl;
      exit(EXIT_FAILURE);
    }
  }
  // Check that user defined history outputs were enrolled if needed
  if (user_hist) {
    if (user_hist_func == nullptr) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "User history output specified in <problem> block, "
                << "but not enrolled by UserProblem()." << std::endl;
      exit(EXIT_FAILURE);
    }
  }
  CheckSplitHookCalled(this, pm);
}

//----------------------------------------------------------------------------------------
//! \fn void ProblemGenerator::OutputErrors()
//! \brief Generic function for computing the L1 and L-infty difference between solutions
//! stored in the u0 and u1 registers, and outputting them to an error file.  This is
//! used for linear wave convergence tests, for example.
//! Function requires appropriate solutions already stored in u0 and u1.

void ProblemGenerator::OutputErrors(ParameterInput *pin, Mesh *pm) {
  Real l1_err[16];
  Real linfty_err=0.0;
  int nvars=0,nprev=0;

  // capture class variables for kernel
  auto &indcs = pm->mb_indcs;
  int &nx1 = indcs.nx1;
  int &nx2 = indcs.nx2;
  int &nx3 = indcs.nx3;
  int &is = indcs.is;
  int &js = indcs.js;
  int &ks = indcs.ks;
  MeshBlockPack *pmbp = pm->pmb_pack;
  auto &size = pmbp->pmb->mb_size;

  // compute errors for Hydro  -----------------------------------------------------------
  if (pmbp->phydro != nullptr) {
    nvars = pmbp->phydro->nhydro;

    auto &is_ideal_ = pmbp->phydro->peos->eos_data.is_ideal;
    auto &u0_ = pmbp->phydro->u0;
    auto &u1_ = pmbp->phydro->u1;

    const int nmkji = (pmbp->nmb_thispack)*nx3*nx2*nx1;
    const int nkji = nx3*nx2*nx1;
    const int nji  = nx2*nx1;
    array_sum::GlobalSum sum_this_mb;
    Kokkos::parallel_reduce("L1-err",Kokkos::RangePolicy<>(DevExeSpace(), 0, nmkji),
    KOKKOS_LAMBDA(const int &idx, array_sum::GlobalSum &mb_sum, Real &max_err) {
      // compute n,k,j,i indices of thread
      int m = (idx)/nkji;
      int k = (idx - m*nkji)/nji;
      int j = (idx - m*nkji - k*nji)/nx1;
      int i = (idx - m*nkji - k*nji - j*nx1) + is;
      k += ks;
      j += js;

      Real vol = size.d_view(m).dx1*size.d_view(m).dx2*size.d_view(m).dx3;

      // conserved variables:
      array_sum::GlobalSum evars;
      evars.the_array[IDN] = vol*fabs(u0_(m,IDN,k,j,i) - u1_(m,IDN,k,j,i));
      max_err = fmax(max_err, evars.the_array[IDN]);
      evars.the_array[IM1] = vol*fabs(u0_(m,IM1,k,j,i) - u1_(m,IM1,k,j,i));
      max_err = fmax(max_err, evars.the_array[IM1]);
      evars.the_array[IM2] = vol*fabs(u0_(m,IM2,k,j,i) - u1_(m,IM2,k,j,i));
      max_err = fmax(max_err, evars.the_array[IM2]);
      evars.the_array[IM3] = vol*fabs(u0_(m,IM3,k,j,i) - u1_(m,IM3,k,j,i));
      max_err = fmax(max_err, evars.the_array[IM3]);
      if (is_ideal_) {
        evars.the_array[IEN] = vol*fabs(u0_(m,IEN,k,j,i) - u1_(m,IEN,k,j,i));
        max_err = fmax(max_err, evars.the_array[IEN]);
      }

      // fill rest of the_array with zeros, if narray < NREDUCTION_VARIABLES
      for (int n=nvars; n<NREDUCTION_VARIABLES; ++n) {
        evars.the_array[n] = 0.0;
      }

      // sum into parallel reduce
      mb_sum += evars;
    }, Kokkos::Sum<array_sum::GlobalSum>(sum_this_mb), Kokkos::Max<Real>(linfty_err));

    // store data into l1_err array
    for (int n=0; n<nvars; ++n) {
      l1_err[n] = sum_this_mb.the_array[n];
    }
    nprev += nvars;
  }

  // compute errors for MHD  -------------------------------------------------------------
  if (pmbp->pmhd != nullptr) {
    nvars = pmbp->pmhd->nmhd + 3;  // include 3-compts of cell-centered B in errors
    auto &is_ideal_ = pmbp->pmhd->peos->eos_data.is_ideal;

    int bindx;
    if (is_ideal_) {
      bindx = 5;
    } else {
      bindx = 4;
    }

    auto &u0_ = pmbp->pmhd->u0;
    auto &u1_ = pmbp->pmhd->u1;
    auto &b0_ = pmbp->pmhd->b0;
    auto &b1_ = pmbp->pmhd->b1;

    const int nmkji = (pmbp->nmb_thispack)*nx3*nx2*nx1;
    const int nkji = nx3*nx2*nx1;
    const int nji  = nx2*nx1;
    array_sum::GlobalSum sum_this_mb;
    Kokkos::parallel_reduce("L1-err-Sums",Kokkos::RangePolicy<>(DevExeSpace(), 0, nmkji),
    KOKKOS_LAMBDA(const int &idx, array_sum::GlobalSum &mb_sum, Real &max_err) {
      // compute n,k,j,i indices of thread
      int m = (idx)/nkji;
      int k = (idx - m*nkji)/nji;
      int j = (idx - m*nkji - k*nji)/nx1;
      int i = (idx - m*nkji - k*nji - j*nx1) + is;
      k += ks;
      j += js;

      Real vol = size.d_view(m).dx1*size.d_view(m).dx2*size.d_view(m).dx3;

      // conserved variables:
      array_sum::GlobalSum evars;
      evars.the_array[IDN] = vol*fabs(u0_(m,IDN,k,j,i) - u1_(m,IDN,k,j,i));
      max_err = fmax(max_err, evars.the_array[IDN]);
      evars.the_array[IM1] = vol*fabs(u0_(m,IM1,k,j,i) - u1_(m,IM1,k,j,i));
      max_err = fmax(max_err, evars.the_array[IM1]);
      evars.the_array[IM2] = vol*fabs(u0_(m,IM2,k,j,i) - u1_(m,IM2,k,j,i));
      max_err = fmax(max_err, evars.the_array[IM2]);
      evars.the_array[IM3] = vol*fabs(u0_(m,IM3,k,j,i) - u1_(m,IM3,k,j,i));
      max_err = fmax(max_err, evars.the_array[IM3]);
      if (is_ideal_) {
        evars.the_array[IEN] = vol*fabs(u0_(m,IEN,k,j,i) - u1_(m,IEN,k,j,i));
        max_err = fmax(max_err, evars.the_array[IEN]);
      }

      // cell-centered B
      Real bcc0 = 0.5*(b0_.x1f(m,k,j,i) + b0_.x1f(m,k,j,i+1));
      Real bcc1 = 0.5*(b1_.x1f(m,k,j,i) + b1_.x1f(m,k,j,i+1));
      evars.the_array[bindx] = vol*fabs(bcc0 - bcc1);
      max_err = fmax(max_err, evars.the_array[IEN+1]);

      bcc0 = 0.5*(b0_.x2f(m,k,j,i) + b0_.x2f(m,k,j+1,i));
      bcc1 = 0.5*(b1_.x2f(m,k,j,i) + b1_.x2f(m,k,j+1,i));
      evars.the_array[bindx+1] = vol*fabs(bcc0 - bcc1);
      max_err = fmax(max_err, evars.the_array[IEN+2]);

      bcc0 = 0.5*(b0_.x3f(m,k,j,i) + b0_.x3f(m,k+1,j,i));
      bcc1 = 0.5*(b1_.x3f(m,k,j,i) + b1_.x3f(m,k+1,j,i));
      evars.the_array[bindx+2] = vol*fabs(bcc0 - bcc1);
      max_err = fmax(max_err, evars.the_array[IEN+3]);

      // fill rest of the_array with zeros, if narray < NREDUCTION_VARIABLES
      for (int n=nvars; n<NREDUCTION_VARIABLES; ++n) {
        evars.the_array[n] = 0.0;
      }

      // sum into parallel reduce
      mb_sum += evars;
    }, Kokkos::Sum<array_sum::GlobalSum>(sum_this_mb), Kokkos::Max<Real>(linfty_err));

    // store data into l1_err array
    for (int n=0; n<nvars; ++n) {
      l1_err[n+nprev] = sum_this_mb.the_array[n];
    }
    nprev += nvars;
  }

#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, &l1_err, nprev, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, &linfty_err, 1, MPI_ATHENA_REAL, MPI_MAX, MPI_COMM_WORLD);
#endif

  // normalize errors by number of cells
  Real vol=  (pmbp->pmesh->mesh_size.x1max - pmbp->pmesh->mesh_size.x1min)
            *(pmbp->pmesh->mesh_size.x2max - pmbp->pmesh->mesh_size.x2min)
            *(pmbp->pmesh->mesh_size.x3max - pmbp->pmesh->mesh_size.x3min);
  for (int i=0; i<nprev; ++i) l1_err[i] = l1_err[i]/vol;
  linfty_err /= vol;

  // compute rms error
  Real rms_err = 0.0;
  for (int i=0; i<nprev; ++i) {
    rms_err += SQR(l1_err[i]);
  }
  rms_err = std::sqrt(rms_err);

  // root process opens output file and writes out errors
  if (global_variable::my_rank == 0) {
    std::string fname;
    fname.assign(pin->GetString("job","basename"));
    fname.append("-errs.dat");
    FILE *pfile;

    // The file exists -- reopen the file in append mode
    if ((pfile = std::fopen(fname.c_str(), "r")) != nullptr) {
      if ((pfile = std::freopen(fname.c_str(), "a", pfile)) == nullptr) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "Error output file could not be opened" <<std::endl;
        std::exit(EXIT_FAILURE);
      }

    // The file does not exist -- open the file in write mode and add headers
    } else {
      if ((pfile = std::fopen(fname.c_str(), "w")) == nullptr) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "Error output file could not be opened" <<std::endl;
        std::exit(EXIT_FAILURE);
      }
      std::fprintf(pfile, "# Nx1  Nx2  Nx3   Ncycle   RMS-L1       L-infty       ");
      if (pmbp->phydro != nullptr) {
        std::fprintf(pfile,"d_L1          M1_L1         M2_L1         M3_L1         ");
        if (pmbp->phydro->peos->eos_data.is_ideal) {
          std::fprintf(pfile,"E_L1          ");
        }
      }
      if (pmbp->pmhd != nullptr) {
        std::fprintf(pfile,"d_L1          M1_L1         M2_L1         M3_L1         ");
        if (pmbp->pmhd->peos->eos_data.is_ideal) {
          std::fprintf(pfile,"E_L1          ");
        }
        std::fprintf(pfile,"B1_L1         B2_L1         B3_L1");
      }
      std::fprintf(pfile, "\n");
    }

    // write errors
    std::fprintf(pfile, "%04d", pmbp->pmesh->mesh_indcs.nx1);
    std::fprintf(pfile, "  %04d", pmbp->pmesh->mesh_indcs.nx2);
    std::fprintf(pfile, "  %04d", pmbp->pmesh->mesh_indcs.nx3);
    std::fprintf(pfile, "  %05d  %e %e", pmbp->pmesh->ncycle, rms_err, linfty_err);
    for (int i=0; i<nprev; ++i) {
      std::fprintf(pfile, "  %e", l1_err[i]);
    }
    std::fprintf(pfile, "\n");
    std::fclose(pfile);
  }

  return;
}

//----------------------------------------------------------------------------------------
//! \fn ProblemGenerator::CallProblemGenerator()
//! \brief selects one of the default problem generators compiled automatically with
//! the source code depending on input string in <problem> block ELSE selects a
//! user-defined problem generator function compiled with the code.

void ProblemGenerator::CallProblemGenerator(ParameterInput *pin, bool is_restart) {
#if USER_PROBLEM_ENABLED
  // call user-defined problem generator (if USER_PROBLEM_ENABLED macro defined at build)
  UserProblem(pin, is_restart);
#else
  // else read name of built-in pgen from <problem> block in input file, and call
  std::string pgen_fun_name = pin->GetOrAddString("problem", "pgen_name", "none");

  if (pgen_fun_name.compare("advection") == 0) {
    Advection(pin, is_restart);
  } else if (pgen_fun_name.compare("cpaw") == 0) {
    AlfvenWave(pin, is_restart);
  } else if (pgen_fun_name.compare("gr_bondi") == 0) {
    BondiAccretion(pin, is_restart);
  } else if (pgen_fun_name.compare("cshock") == 0) {
    CShock(pin, is_restart);
  } else if (pgen_fun_name.compare("linear_wave") == 0) {
    LinearWave(pin, is_restart);
  } else if (pgen_fun_name.compare("implode") == 0) {
    LWImplode(pin, is_restart);
  } else if (pgen_fun_name.compare("gr_monopole") == 0) {
    Monopole(pin, is_restart);
  } else if (pgen_fun_name.compare("mri3d") == 0) {
    MRI3d(pin, is_restart);
  } else if (pgen_fun_name.compare("gresho_mhd") == 0) {
    GreshoMHD(pin, is_restart);
  } else if (pgen_fun_name.compare("balsara_vortex") == 0) {
    BalsaraVortex(pin, is_restart);
  } else if (pgen_fun_name.compare("orszag_tang") == 0) {
    OrszagTang(pin, is_restart);
  } else if (pgen_fun_name.compare("rad_linear_wave") == 0) {
    RadiationLinearWave(pin, is_restart);
  } else if (pgen_fun_name.compare("rad_beam") == 0) {
    RadiationBeam(pin, is_restart);
  } else if (pgen_fun_name.compare("rad_vet_beam") == 0) {
    RadiationVetTests(pin, is_restart);
  } else if (pgen_fun_name.compare("rad_diff2d") == 0) {
    RadDiff2D(pin, is_restart);
  } else if (pgen_fun_name.compare("shock_tube") == 0) {
    ShockTube(pin, is_restart);
  } else if (pgen_fun_name.compare("shwave") == 0) {
    Shwave(pin, is_restart);
  } else if (pgen_fun_name.compare("wb_atm") == 0) {
    WbAtmosphere(pin, is_restart);
  } else if (pgen_fun_name.compare("wb_all") == 0) {
    WbAll(pin, is_restart);
  } else if (pgen_fun_name.compare("am_wb") == 0) {
    AmWb(pin, is_restart);
  } else if (pgen_fun_name.compare("z4c_boosted_puncture") == 0) {
    Z4cBoostedPuncture(pin, is_restart);
  } else if (pgen_fun_name.compare("z4c_linear_wave") == 0) {
    Z4cLinearWave(pin, is_restart);
  } else if (pgen_fun_name.compare("spherical_collapse") == 0) {
    SphericalCollapse(pin, is_restart);
  } else if (pgen_fun_name.compare("diffusion") == 0) {
    Diffusion(pin, is_restart);
  } else if (pgen_fun_name.compare("gravity") == 0) {
    SelfGravity(pin, is_restart);
  } else if (pgen_fun_name.compare("binary_gravity") == 0) {
    BinaryGravity(pin, is_restart);
  } else if (pgen_fun_name.compare("be_collapse") == 0) {
    BECollapse(pin, is_restart);
  // else, name not set on command line or input file, print warning and quit
  } else {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
        << "Problem generator name could not be found in <problem> block in input file"
        << std::endl
        << "and it was not set by -D PROBLEM option on cmake command line during build"
        << std::endl
        << "Rerun cmake with -D PROBLEM=file to specify custom problem generator file"
        << std::endl;;
    std::exit(EXIT_FAILURE);
  }
#endif
  // a stretched Cartesian x1: only a generator that reads its x1 positions from the
  // Coordinates (x1_stretch_ok) may run, CellCenterX would set uniform ones (x1 layers
  // alone: uniform inside every MeshBlock, so only a generator that fills ghosts or
  // potentials there needs x1_stretch_ok)
  if (pmy_mesh_->cart_str1 && !x1_stretch_ok &&
      (pmy_mesh_->use_grid_stretch_r || pmy_mesh_->use_grid_stretch_r_poly)) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "this problem generator sets uniform x1 positions; "
              << "a stretched Cartesian x1 needs one that reads pcoord x1v / xx1f "
              << "(rad_vet_beam: vet_test = rhse, thick_pulse, tophat, radwave, shadow, "
              << "marshak)" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  return;
}
