#ifndef UTILS_RECIPE_HPP_
#define UTILS_RECIPE_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file recipe.hpp
//! \brief the default set of a run.
//!
//! An explicit key always wins.  Every key a default decides is logged (Log) and printed
//! in ONE block at start-up (PrintLog, rank 0, after the problem generator).

#include <string>

class ParameterInput;

namespace recipe {
bool NewDefaults(ParameterInput *pin);    // a fresh run (not a restart)
void CheckRemoved(ParameterInput *pin);   // FATAL if <job>/recipe is named
void Log(const std::string &line);        // one defaulted key (or why it stayed off)
// star_vet's mlt_src_time only (src/pgen/star_vet.cpp): true; a restart file without
// the key: NOTE; stored old value: NOTE
bool Fix(ParameterInput *pin, const std::string &block, const std::string &key,
         const std::string &value, const std::string &old);
void OldStored(ParameterInput *pin, const std::string &block, const std::string &key,
               const std::string &old, const std::string &value);
// a removed key whose value the code derives: FATAL if named, or stored in a restart
// file, with a value other than the rule's
void Rule(ParameterInput *pin, const std::string &block, const std::string &key,
          const std::string &value);
void PrintLog();                          // the start-up block (rank 0), then clears
// a problem generator's fresh-start defaults of keys read before the pgen
// exists (main.cpp, before the Mesh); pgen/<problem>_defaults.cpp or the no-op
// pgen/early_defaults_none.cpp
void PgenEarlyDefaults(ParameterInput *pin);
// a fresh VET run's defaults of keys read before <rad_vet> exists (main.cpp, after
// PgenEarlyDefaults): <time>/cfl_number = 0.3, evolution = dynamic, integrator = rk2,
// <mesh>/nghost = 3, <hydro>/rsolver = hllc (rad_vet.cpp holds the rest)
void CleanDefaults(ParameterInput *pin);
// star_vet sets it: the star defaults of PgenEarlyDefaults (star_wb_defaults.cpp)
inline bool star_pgen = false;
}  // namespace recipe

#endif  // UTILS_RECIPE_HPP_
