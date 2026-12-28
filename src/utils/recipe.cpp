//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file recipe.cpp
//! \brief the start-up defaults block (recipe.hpp)

#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"
#include "utils/recipe.hpp"

namespace recipe {
namespace {
std::vector<std::string> &Lines() {
  static std::vector<std::string> v;
  return v;
}
}  // namespace

bool NewDefaults(ParameterInput *pin) {return !global_variable::restart_run;}

void CheckRemoved(ParameterInput *pin) {
  // the operator ledger of the red-giant runs (utils/runaway_scan.hpp, removed)
  Rule(pin, "problem", "runaway_scan", "false");
  Rule(pin, "problem", "runaway_rmin", "3.3e12");
  Rule(pin, "problem", "runaway_ratio", "3.0");
  Rule(pin, "problem", "runaway_ratio_state", "10.0");
  if (!pin->DoesParameterExist("job", "recipe")) return;
  std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
            << "<job>/recipe was removed (it is named with value '"
            << pin->GetString("job", "recipe") << "'): delete it and name every key the "
            << "run needs" << std::endl;
  std::exit(EXIT_FAILURE);
}

void Log(const std::string &line) {Lines().push_back(line);}

void NoEffect(ParameterInput *pin, const std::string &block,
              const std::vector<std::string> &keys, const std::string &why) {
  for (const auto &k : keys) {
    if (pin->DoesParameterExist(block, k)) {
      Log("<" + block + ">/" + k + " has no effect " + why);
    }
  }
}

void Rule(ParameterInput *pin, const std::string &block, const std::string &key,
          const std::string &value) {
  if (!pin->DoesParameterExist(block, key) ||
      ParameterInput::SameValue(pin->GetString(block, key), value)) return;
  std::cout << "### FATAL ERROR <" << block << "/" << key << "> = "
            << pin->GetString(block, key) << ": the key was removed, the code runs "
            << value << " here (remove it from the input; restart files of older codes "
            << "are not supported)" << std::endl;
  std::exit(EXIT_FAILURE);
}

void ReadNamed(ParameterInput *pin, const std::string &block, const std::string &key,
               int &v) {
  if (pin->DoesParameterExist(block, key)) v = pin->GetInteger(block, key);
}

void ReadNamed(ParameterInput *pin, const std::string &block, const std::string &key,
               bool &v) {
  if (pin->DoesParameterExist(block, key)) v = pin->GetBoolean(block, key);
}

void ReadNamed(ParameterInput *pin, const std::string &block, const std::string &key,
               Real &v) {
  if (pin->DoesParameterExist(block, key)) v = pin->GetReal(block, key);
}

void CleanDefaults(ParameterInput *pin) {
  if (!pin->DoesBlockExist("rad_vet")) return;
  auto named = [&](const char *b, const char *k) {return pin->DoesParameterExist(b, k);};
  if (global_variable::restart_run) {   // the stored keys' defaults: a fresh run's values
    static const char *fresh[][3] = {{"time", "cfl_number", "0.3"},
        {"time", "evolution", "dynamic"}, {"time", "integrator", "rk2"},
        {"mesh", "nghost", "3"}, {"hydro", "rsolver", "hllc"} };
    for (auto &k : fresh) pin->FreshDefault(k[0], k[1], k[2]);
    return;
  }
  if (!named("time", "cfl_number")) {
    pin->GetOrAddReal("time", "cfl_number", 0.3);
    Log("<time>/cfl_number = 0.3 (the default of a fresh clean VET run)");
  }
  auto add = [&](const char *b, const char *k, const char *v) {
    if (named(b, k)) return;
    pin->GetOrAddString(b, k, v);
    Log(std::string("<") + b + ">/" + k + " = " + v +
        " (the default of a fresh clean VET run)");
  };
  add("time", "evolution", "dynamic");
  add("time", "integrator", "rk2");
  add("mesh", "nghost", "3");
  if (pin->DoesBlockExist("hydro") && pin->GetString("time", "evolution") == "dynamic") {
    add("hydro", "rsolver", "hllc");
  }
}

void PrintLog() {
  auto &v = Lines();
  if (global_variable::my_rank == 0 && !v.empty()) {
    std::cout
        << "--- defaults ---"
        << std::endl;
    for (const auto &s : v) {std::cout << "  " << s << std::endl;}
    std::cout << "--- end defaults ---" << std::endl;
  }
  v.clear();
}
}  // namespace recipe
