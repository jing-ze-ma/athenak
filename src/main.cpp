//========================================================================================
// Athena astrophysical MHD code (Kokkos version)
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//////////////////////////////////// Athena Main Program /////////////////////////////////
//! \file main.cpp
//! \brief Athena main program
//!
//! Based on the Athena (Cambridge version) and Athena++ MHD codes. Athena originally was
//! written in 2002-2005 by Jim Stone, Tom Gardiner, and Peter Teuben, with many important
//! contributions by many other developers after that, i.e. 2005-2014.
//!
//! Athena++ was started in Jan 2014, with the core design developed 4-7/2014 during an
//! extended visit to the KITP at UCSB by J. Stone. GR was implemented by Chris White and
//! AMR by Kengo Tomida 2014-2016, with contributions from many others (esp. K. Felker)
//! continuing after that.
//!
//! Athena (Kokkos version) is an outgrowth of the Athena-Parthenon collaboration, and is
//! a completely new implementation based on the Kokkos performance-portability library
//! (which is an external dependency required for this version). It was started 6/2020
//! during the pandemic. As part of the keep-it-simple design, only a fraction of the
//! features of the C++ version are implemented.
//========================================================================================

// C/C++ headers
#include <cstdlib>
#include <iostream>
#include <string>
#include <map>
#include <utility>
#include <vector>
#include <memory>
#include <cstdio> // sscanf
#include <fstream>  // Include this for std::ifstream

// Athena headers
#include "athena.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"
#include "utils/recipe.hpp"
#include "mesh/mesh.hpp"
#include "outputs/outputs.hpp"
#include "driver/driver.hpp"
#include "utils/utils.hpp"
#include "mhd/mhd_tracers.hpp"

// MPI/OpenMP headers
#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

#if OPENMP_PARALLEL_ENABLED
#include <omp.h>
#endif

#if defined(KOKKOS_ENABLE_HIP)
#include <hip/hip_runtime.h>
#endif

//----------------------------------------------------------------------------------------
//! \fn int main(int argc, char *argv[])
//! \brief Athena main program

namespace {
//----------------------------------------------------------------------------------------
//! RESTART CONSISTENCY OF THE GRAVITATIONAL POTENTIAL (<hydro|mhd>/etotgrav).
//!
//! With etotgrav the conserved energy carries rho*Phi, and a restart file stores that
//! energy but not Phi: every pgen rebuilds phicc0/phi0 from the CURRENT input keys.  A
//! key that defines Phi and is changed at restart (command line or -i file) therefore
//! shifts every cell's internal energy by rho*(Phi_old - Phi_new) without a word -- e.g.
//! omega with rot_potential, a ~70 % temperature shock at the dhj photosphere.  The
//! restart file embeds the input it was written with, so the keys below are compared
//! between that embedded copy and the effective input, and a change is FATAL unless
//! <problem>/allow_potential_change = true is given for THIS restart (it is reset to
//! false afterwards, so it is never inherited by the restarts this run writes).
//!
//! The list is the union over the pgens that fill phicc0 (dhj, box,
//! hse_atm, wb_atm): gravity and potential keys and the unit system they are converted
//! with.  problem/omega counts only when rot_potential is on.
//!
//! RESTART CONSISTENCY OF THE GRID (always, with or without etotgrav).  The restart file
//! stores the cell data block by block, but the cell POSITIONS are rebuilt from the
//! current input: the mesh extent, the radial/theta stretch, the coordinate system and
//! the cell counts.  Changing one of GridKeys() at restart would silently place the old
//! data on different cells, so a change is always FATAL (no override).

std::map<std::string, std::string> SnapshotPotentialKeys(ParameterInput *pin,
    const std::vector<std::pair<std::string, std::string>> &keys) {
  std::map<std::string, std::string> snap;
  for (const auto &bk : keys) {
    if (pin->DoesParameterExist(bk.first, bk.second)) {
      snap[bk.first + "/" + bk.second] = pin->GetString(bk.first, bk.second);
    }
  }
  return snap;
}

// the same value spelled differently ("true"/"1", "2.0e-5"/"2e-5") is not a change
bool SameParamValue(const std::string &a, const std::string &b) {
  if (a == b) return true;
  auto asbool = [](const std::string &v, int &out) -> bool {
    if (v == "true" || v == "True" || v == "TRUE") {
      out = 1;
      return true;
    }
    if (v == "false" || v == "False" || v == "FALSE") {
      out = 0;
      return true;
    }
    return false;
  };
  int ba, bb;
  const bool isa = asbool(a, ba), isb = asbool(b, bb);
  char *ea = nullptr, *eb = nullptr;
  const double da = std::strtod(a.c_str(), &ea);
  const double db = std::strtod(b.c_str(), &eb);
  const bool numa = (ea != a.c_str() && *ea == '\0');
  const bool numb = (eb != b.c_str() && *eb == '\0');
  if (isa || isb) {
    if (!isa) {
      if (!numa) return false;
      ba = (da != 0.0);
    }
    if (!isb) {
      if (!numb) return false;
      bb = (db != 0.0);
    }
    return ba == bb;
  }
  if (numa && numb) return da == db;
  return false;
}

bool ParamIsTrue(const std::map<std::string, std::string> &snap,
                 const std::string &key) {
  auto it = snap.find(key);
  return (it != snap.end()) && SameParamValue(it->second, "true");
}

const std::vector<std::pair<std::string, std::string>> &PotentialKeys() {
  static const std::vector<std::pair<std::string, std::string>> keys = {
    {"hydro", "etotgrav"}, {"mhd", "etotgrav"},
    {"problem", "grav"}, {"problem", "g0"}, {"problem", "ap"},
    {"problem", "grav_point_mass"}, {"problem", "rot_potential"}, {"problem", "omega"},
    {"problem", "mstar"}, {"problem", "rin"}, {"problem", "iprob"},
    {"hydro_srcterms", "const_accel_val"}, {"mhd_srcterms", "const_accel_val"},
    {"units", "length_cgs"}, {"units", "mass_cgs"}, {"units", "time_cgs"}
  };
  return keys;
}

// keys that place the cells (mesh.cpp Mesh ctor, grid_stretch.hpp): checked always
const std::vector<std::pair<std::string, std::string>> &GridKeys() {
  static const std::vector<std::pair<std::string, std::string>> keys = {
    {"mesh", "x1min"}, {"mesh", "x1max"}, {"mesh", "x2min"}, {"mesh", "x2max"},
    {"mesh", "x3min"}, {"mesh", "x3max"},
    {"mesh", "nx1"}, {"mesh", "nx2"}, {"mesh", "nx3"}, {"mesh", "nghost"},
    {"meshblock", "nx1"}, {"meshblock", "nx2"}, {"meshblock", "nx3"},
    {"mesh", "use_spherical_polar"}, {"mesh", "use_cubed_sphere"},
    {"mesh", "use_grid_stretch_r"}, {"mesh", "f_stretch_r"},
    {"mesh", "use_grid_stretch_r_poly"}, {"mesh", "f_stretch_r_c1"},
    {"mesh", "f_stretch_r_c2"}, {"mesh", "f_stretch_r_c3"}, {"mesh", "f_stretch_r_c4"},
    {"mesh", "f_stretch_r_c5"}, {"mesh", "f_stretch_r_c6"}, {"mesh", "f_stretch_r_c7"},
    {"mesh", "f_stretch_r_c8"},
    {"mesh", "f_stretch_r_b1_amp"}, {"mesh", "f_stretch_r_b1_x"},
    {"mesh", "f_stretch_r_b1_w"}, {"mesh", "f_stretch_r_b2_amp"},
    {"mesh", "f_stretch_r_b2_x"}, {"mesh", "f_stretch_r_b2_w"},
    {"mesh", "f_stretch_r_p_amp"}, {"mesh", "f_stretch_r_p_xa"},
    {"mesh", "f_stretch_r_p_xb"}, {"mesh", "f_stretch_r_p_w"},
    {"mesh", "f_stretch_r_p2_amp"}, {"mesh", "f_stretch_r_p2_xa"},
    {"mesh", "f_stretch_r_p2_xb"}, {"mesh", "f_stretch_r_p2_w"},
    {"mesh", "f_stretch_r_tail_nin"}, {"mesh", "f_stretch_r_tail_x1max"},
    {"mesh", "f_stretch_r_tail_ij"},
    {"mesh", "f_stretch_r_head_nin"}, {"mesh", "f_stretch_r_head_ij"},
    {"mesh", "use_grid_stretch_theta"}, {"mesh", "f_stretch_theta"},
    {"mesh", "theta_plateau"}, {"mesh", "theta_plateau_ncore"},
    {"mesh", "theta_plateau_dth"}, {"mesh", "theta_plateau_qmax"}
  };
  return keys;
}

// the value a grid key takes when it is absent from the input ("" = no default), so
// that an absent key and its default spelled out are not a change
std::string GridKeyDefault(const std::map<std::string, std::string> &snap,
                           const std::string &key) {
  if (key.rfind("mesh/use_", 0) == 0) return "false";
  if (key.rfind("mesh/f_stretch_r_c", 0) == 0) return "0";
  if (key.rfind("mesh/f_stretch_r_b", 0) == 0 && key.find("_amp") != std::string::npos)
    return "0";
  if (key == "mesh/f_stretch_r_p_amp" || key == "mesh/f_stretch_r_p2_amp") return "0";
  if (key == "mesh/f_stretch_r_tail_nin") return "0";
  if (key == "mesh/nghost") return "2";
  if (key == "mesh/theta_plateau") return "false";
  if (key.rfind("meshblock/nx", 0) == 0) {   // meshblock/nxN defaults to mesh/nxN
    auto it = snap.find("mesh/" + key.substr(10));
    if (it != snap.end()) return it->second;
  }
  return "";
}

void CheckRestartGridKeys(const std::map<std::string, std::string> &file,
                          const std::map<std::string, std::string> &now) {
  std::string changed;
  for (const auto &bk : GridKeys()) {
    const std::string key = bk.first + "/" + bk.second;
    auto f = file.find(key);
    auto n = now.find(key);
    const std::string fv = (f != file.end()) ? f->second : GridKeyDefault(file, key);
    const std::string nv = (n != now.end()) ? n->second : GridKeyDefault(now, key);
    if (fv.empty() && nv.empty()) continue;
    if (!fv.empty() && !nv.empty() && SameParamValue(fv, nv)) continue;
    changed += "    " + key + ": restart file " + (fv.empty() ? "(absent)" : fv)
               + " -> now " + (nv.empty() ? "(absent)" : nv) + "\n";
  }
  if (changed.empty()) return;
  if (global_variable::my_rank == 0) {
    std::cout << "### FATAL ERROR in " << __FILE__ << ": a key that places the cells "
              << "differs from the restart file,\n" << changed
              << "  The restart data would be put on different cells.  Restart with the "
              << "grid the file was\n  written with (remove the override), or start "
              << "a new run from a remapped initial state.\n" << std::flush;
  }
  Kokkos::finalize();
#if MPI_PARALLEL_ENABLED
  MPI_Finalize();
#endif
  std::exit(EXIT_FAILURE);
}

void CheckRestartPotentialKeys(ParameterInput *pin,
                               const std::map<std::string, std::string> &file) {
  CheckRestartGridKeys(file, SnapshotPotentialKeys(pin, GridKeys()));
  const auto now = SnapshotPotentialKeys(pin, PotentialKeys());
  const bool etg = ParamIsTrue(file, "hydro/etotgrav") ||
                   ParamIsTrue(file, "mhd/etotgrav") ||
                   ParamIsTrue(now, "hydro/etotgrav") || ParamIsTrue(now, "mhd/etotgrav");
  if (!etg) return;
  const bool rotpot = ParamIsTrue(file, "problem/rot_potential") ||
                      ParamIsTrue(now, "problem/rot_potential");
  std::string changed;
  for (const auto &bk : PotentialKeys()) {
    const std::string key = bk.first + "/" + bk.second;
    if (key == "problem/omega" && !rotpot) continue;
    auto f = file.find(key);
    auto n = now.find(key);
    const bool inf = (f != file.end()), inn = (n != now.end());
    if (!inf && !inn) continue;
    if (inf && inn && SameParamValue(f->second, n->second)) continue;
    changed += "    " + key + ": restart file " + (inf ? f->second : "(absent)")
               + " -> now " + (inn ? n->second : "(absent)") + "\n";
  }
  bool allow = false;
  if (pin->DoesParameterExist("problem", "allow_potential_change")) {
    allow = pin->GetBoolean("problem", "allow_potential_change");
    pin->SetBoolean("problem", "allow_potential_change", false);
  }
  if (changed.empty()) return;
  if (global_variable::my_rank == 0) {
    std::cout << (allow ? "### WARNING" : "### FATAL ERROR") << " in " << __FILE__
              << ": a key that defines the gravitational potential differs from the "
              << "restart file,\n" << changed
              << "  With <hydro|mhd>/etotgrav the stored energy holds rho*Phi of the OLD "
              << "potential, so every\n  cell's internal energy would jump by "
              << "rho*(Phi_old - Phi_new) at the restart.\n"
              << (allow ? "  Continuing: <problem>/allow_potential_change = true "
                          "(for this restart only).\n"
                        : "  Set <problem>/allow_potential_change = true to do it "
                          "anyway.\n") << std::flush;
  }
  if (!allow) {
    // every rank read the same restart header and command line, so every rank is here
    Kokkos::finalize();
#if MPI_PARALLEL_ENABLED
    MPI_Finalize();
#endif
    std::exit(EXIT_FAILURE);
  }
}
}  // namespace

//! every FATAL's std::exit while Kokkos runs (registered after Kokkos::initialize, so it
//! runs before the destructors of the namespace-scope Views, which would free them after
//! Kokkos' own state: a segfault after the message): output flushed, then MPI_Abort or
//! std::_Exit.  The normal exit finalizes Kokkos first: nothing to do.
static void FatalExit() {
  if (!Kokkos::is_initialized()) return;
  std::cout.flush();
  std::fflush(nullptr);
#if MPI_PARALLEL_ENABLED
  MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
#endif
  std::_Exit(EXIT_FAILURE);
}

int main(int argc, char *argv[]) {
  std::string input_file, restart_file, run_dir;
  bool iarg_flag = false;  // set to true if -i <file> argument is on cmdline
  bool marg_flag = false;  // set to true if -m        argument is on cmdline
  bool narg_flag = false;  // set to true if -n        argument is on cmdline
  bool  res_flag = false;  // set to true if -r <file> argument is on cmdline
  Real wtlim = 0;

  //--- Step 1. --------------------------------------------------------------------------
  // Initialize environment (must initialize MPI first, then Kokkos)

#if MPI_PARALLEL_ENABLED
#if defined(KOKKOS_ENABLE_HIP)
  // JMF: This is a bizarre workaround to avoid segmentation faults on Frontier.
  // See OLCFDEV-1655: Occasional seg-fault during MPI_Init inside the Frontier
  // documentation.
  (void) hipInit(0);
#endif
#if OPENMP_PARALLEL_ENABLED
  int mpiprv;
  if (MPI_SUCCESS != MPI_Init_thread(&argc, &argv, MPI_THREAD_MULTIPLE, &mpiprv)) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "MPI Initialization failed." << std::endl;
    return(0);
  }
  if (mpiprv != MPI_THREAD_MULTIPLE) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "MPI_THREAD_MULTIPLE must be supported for hybrid parallelzation. "
              << MPI_THREAD_MULTIPLE << " : " << mpiprv
              << std::endl;
    MPI_Finalize();
    return(0);
  }
#else  // no OpenMP
  if (MPI_SUCCESS != MPI_Init(&argc, &argv)) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "MPI Initialization failed." << std::endl;
    return(0);
  }
#endif  // OPENMP_PARALLEL_ENABLED
  // Get process id (rank) in MPI_COMM_WORLD
  if (MPI_SUCCESS != MPI_Comm_rank(MPI_COMM_WORLD, &(global_variable::my_rank))) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "MPI_Comm_rank failed." << std::endl;
    MPI_Finalize();
    return(0);
  }

  // Get total number of MPI processes (ranks)
  if (MPI_SUCCESS != MPI_Comm_size(MPI_COMM_WORLD, &global_variable::nranks)) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "MPI_Comm_size failed." << std::endl;
    MPI_Finalize();
    return(0);
  }
#else  // no MPI
  global_variable::my_rank = 0;
  global_variable::nranks  = 1;
#endif  // MPI_PARALLEL_ENABLED

  Kokkos::initialize(argc, argv);
  std::atexit(FatalExit);

  //--- Step 2. --------------------------------------------------------------------------
  // Check for command line options and respond.

  for (int i=1; i<argc; i++) {
    // If argv[i] is a 2 character string of the form "-?" then:
    if (*argv[i] == '-'  && *(argv[i]+1) != '\0' && *(argv[i]+2) == '\0') {
      // check that command line options that require arguments actually have them:
      char opt_letter = *(argv[i]+1);
      switch(opt_letter) {
        case 'c':
        case 'h':
        case 'm':
        case 'n':
          break;
        default:
          if ((i+1 >= argc) // no argument after option
              || (*argv[i+1] == '-') ) { // option is followed by another option
            if (global_variable::my_rank == 0) {
              std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                        << std::endl << "-" << opt_letter
                        << " must be followed by a valid argument" << std::endl;
              Kokkos::finalize();
#if MPI_PARALLEL_ENABLED
              MPI_Finalize();
#endif
              return(0);
            }
          }
      }

      // set arguments, flags, or execute tasks specified by options
      switch(*(argv[i]+1)) {
        case 'i':                      // -i <input_file>
          input_file.assign(argv[++i]);
          iarg_flag = true;
          break;
        case 'r':                      // -r <restart_file>
          restart_file.assign(argv[++i]);
          res_flag = true;
          break;
        case 'd':                      // -d <run_directory>
          run_dir.assign(argv[++i]);
          break;
        case 'n':
          narg_flag = true;
          break;
        case 'm':
          marg_flag = true;
          break;
        case 't':                      // -t <hh:mm:ss>
          int wth, wtm, wts;
          std::sscanf(argv[++i], "%d:%d:%d", &wth, &wtm, &wts);
          wtlim = static_cast<Real>(wth*3600 + wtm*60 + wts);
          break;
        case 'c':
          if (global_variable::my_rank == 0) ShowConfig();
          Kokkos::finalize();
#if MPI_PARALLEL_ENABLED
          MPI_Finalize();
#endif
          return(0);
          break;
        case 'h':
        default:
          if (global_variable::my_rank == 0) {
            std::cout << "Athena v" << ATHENA_VERSION_MAJOR << "."
                                    << ATHENA_VERSION_MINOR << std::endl;
            std::cout << "Usage: " << argv[0] << " [options] [block/par=value ...]\n";
            std::cout << "Options:" << std::endl;
            std::cout << "  -i <file>       specify input file [athinput]\n";
            std::cout << "  -r <file>       restart with this file\n";
            std::cout << "  -d <directory>  specify run dir [current dir]\n";
            std::cout << "  -n              parse input file and quit\n";
            std::cout << "  -c              show configuration and quit\n";
            std::cout << "  -m              output mesh structure and quit\n";
            std::cout << "  -t hh:mm:ss     wall time limit for final output\n";
            std::cout << "  -h              this help\n";
            ShowConfig();
          }
          Kokkos::finalize();
#if MPI_PARALLEL_ENABLED
          MPI_Finalize();
#endif
          return(0);
          break;
      }
    } // else if argv[i] not of form "-?" ignore it here (tested in ModifyFromCmdline)
  }

  // print error if input or restart file not given
  if (restart_file.empty() && input_file.empty()) {
    // no input file is given
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "Either an input or restart file must be specified." << std::endl
              << "See " << argv[0] << " -h for options and usage." << std::endl;
    Kokkos::finalize();
#if MPI_PARALLEL_ENABLED
    MPI_Finalize();
#endif
    return(0);
  }

  // Start the wall clock timer. This is done here rather than in the Driver to ensure
  // that the time taken in ProblemGenerator is also captured.
  Kokkos::Timer timer;

  //--- Step 3. --------------------------------------------------------------------------
  // Construct ParameterInput object and load data either from restart or input file.
  // With MPI, the input is read by every rank in parallel using MPI-IO.

  ParameterInput* pinput = new ParameterInput;
  IOWrapper infile, restartfile;
  std::map<std::string, std::string> rst_potential_keys;   // see PotentialKeys()
  // read parameters from restart file
  bool single_file_per_rank = false; // DBF: flag for single_file_per_rank for rst files
  if (res_flag) {
    global_variable::restart_run = true;
    // Check if the path contains "rank_" directory
    size_t rank_pos = restart_file.find("/rank_");
    single_file_per_rank = (rank_pos != std::string::npos);

    // If single_file_per_rank is true, modify the path for the current rank
    if (single_file_per_rank) {
        // Extract the base directory and file name
        size_t last_slash = restart_file.rfind('/');
        std::string base_dir = restart_file.substr(0, rank_pos);
        std::string file_name = restart_file.substr(last_slash + 1);

        // Construct the path for the current rank
        char rank_dir[20];
        std::snprintf(rank_dir, sizeof(rank_dir), "rank_%08d", global_variable::my_rank);
        restart_file = base_dir + "/" + rank_dir + "/" + file_name;
    }

    // Now use restart_file for opening the file
    std::ifstream file_check(restart_file);
    if (!file_check.good()) {
        std::cerr << "Error: Unable to open restart file: " << restart_file << std::endl;
        // Handle the error (e.g., exit the program or use a default configuration)
    }

    // read parameters from restart file
    restartfile.Open(restart_file.c_str(),IOWrapper::FileMode::read,single_file_per_rank);
    pinput->LoadFromFile(restartfile, single_file_per_rank);
    pinput->MarkAllAsRestart();   // not reported as unread input keys
    // the number of passive scalars the file's hydro u0 records carry (its own
    // embedded input, BEFORE a -i file can override <hydro>/nscalars): the restart reader
    // (pgen.cpp) compares it with the run's.  Read only (no key is added to the dump).
    if (pinput->DoesParameterExist("hydro", "nscalars")) {
      global_variable::rst_hydro_nscalars = pinput->GetInteger("hydro", "nscalars");
    } else if (pinput->DoesBlockExist("hydro")) {
      global_variable::rst_hydro_nscalars = 0;
    }
    // P4: and whether its hydro u0 records carry the floor tracer (last slot)
    if (pinput->DoesBlockExist("hydro")) {
      global_variable::rst_hydro_tracers = mhd::ReadTracerLayout(pinput, "hydro").Mask();
    }
    // the same for <mhd>: the file's user scalars and which passive
    // tracers (x_e, floor mass) its u0 records carry (mhd/mhd_tracers.hpp)
    if (pinput->DoesBlockExist("mhd")) {
      const mhd::TracerLayout ftl = mhd::ReadTracerLayout(pinput);
      global_variable::rst_mhd_nscalars = ftl.nuser;
      global_variable::rst_mhd_tracers = ftl.Mask();
    }
    rst_potential_keys = SnapshotPotentialKeys(pinput, PotentialKeys());
    for (const auto &kv : SnapshotPotentialKeys(pinput, GridKeys())) {
      rst_potential_keys.insert(kv);
    }
    IOWrapperSizeT headeroffset = restartfile.GetPosition(single_file_per_rank);
  }

  // read parameters from input file.  If both -r and -i are specified, this will
  // override parameters from the restart file
  if (iarg_flag) {
    infile.Open(input_file.c_str(), IOWrapper::FileMode::read);
    pinput->LoadFromFile(infile);
    infile.Close();
    pinput->CheckBlockNames();
  }
  // <problem>/allow_potential_change (and hydro/rad_signal_speed) given on the command
  // line of a restart: register the key first (ModifyFromCmdline only overrides EXISTING
  // keys).  Only then, so a restart without it writes the same parameter header as
  // before; see CheckRestartPotentialKeys
  if (res_flag) {
    for (int i = 1; i < argc; ++i) {
      if (std::string(argv[i]).find("problem/allow_potential_change") == 0) {
        pinput->GetOrAddBoolean("problem", "allow_potential_change", false);
      }
      // hydro/rad_signal_speed (hydro_newdt.cpp) on the command line of a restart whose
      // embedded input predates the key: register it so the override can switch it
      // (the value written here is replaced by ModifyFromCmdline right below)
      if (std::string(argv[i]).find("hydro/rad_signal_speed=") == 0 &&
          pinput->DoesBlockExist("hydro")) {
        pinput->GetOrAddBoolean("hydro", "rad_signal_speed", false);
      }
      // mhd/rad_signal_speed (mhd_newdt.cpp): the same
      if (std::string(argv[i]).find("mhd/rad_signal_speed=") == 0 &&
          pinput->DoesBlockExist("mhd")) {
        pinput->GetOrAddBoolean("mhd", "rad_signal_speed", false);
      }
    }
  }
  // a restart may ADD keys its embedded input predates (parameter_input.cpp)
  pinput->ModifyFromCmdline(argc, argv, res_flag);
  IOWrapper::collective = pinput->GetOrAddBoolean("job", "mpiio_collective", false);
  // -r with the -i deck of a star with a head (mesh/x1_head_n): the deck's nx1 is the
  // star's own grid, the file's holds the head's cells too (star_wb_defaults.cpp)
  if (res_flag && iarg_flag && pinput->DoesParameterExist("mesh", "x1_head_n")) {
    const int nh = pinput->GetInteger("mesh", "x1_head_n");
    const int n1 = pinput->GetInteger("mesh", "nx1");
    const std::string fn = rst_potential_keys["mesh/nx1"];
    if (nh > 0 && fn == std::to_string(n1 + nh) &&
        rst_potential_keys["meshblock/nx1"] == fn &&
        pinput->GetInteger("meshblock", "nx1") == n1) {
      pinput->SetInteger("mesh", "nx1", n1 + nh);
      pinput->SetInteger("meshblock", "nx1", n1 + nh);
    }
  }
  if (res_flag) CheckRestartPotentialKeys(pinput, rst_potential_keys);
  // the problem generator's pre-physics fresh-start defaults (recipe.hpp)
  recipe::CheckRemoved(pinput);
  recipe::PgenEarlyDefaults(pinput);
  recipe::CleanDefaults(pinput);

  // Dump input parameters and quit if code was run with -n option.
  if (narg_flag) {
    if (global_variable::my_rank == 0) pinput->ParameterDump(std::cout);
    if (res_flag) restartfile.Close(single_file_per_rank);
    delete pinput;
    Kokkos::finalize();
#if MPI_PARALLEL_ENABLED
    MPI_Finalize();
#endif
    return(0);
  }

  //--- Step 4. --------------------------------------------------------------------------
  // Construct Mesh.  Then build MeshBlockTree and add MeshBlockPack containing MeshBlocks
  // on this rank.  Latter cannot be performed in Mesh constructor since it requires
  // pointer to Mesh.

  Mesh* pmesh = new Mesh(pinput);
  if (!res_flag) {
    pmesh->BuildTreeFromScratch(pinput);
  } else {
    pmesh->BuildTreeFromRestart(pinput, restartfile, single_file_per_rank);
  }

  //  If code was run with -m option, write mesh structure to file and quit.
  if (marg_flag) {
    if (global_variable::my_rank == 0) {pmesh->WriteMeshStructure();}
    if (res_flag) {restartfile.Close(single_file_per_rank);}
    delete pmesh;
    delete pinput;
    Kokkos::finalize();
#if MPI_PARALLEL_ENABLED
    MPI_Finalize();
#endif
    return(0);
  }

  //--- Step 5. --------------------------------------------------------------------------
  // Add coordinates and physics modules to MeshBlockPack, and set initial conditions.
  // Note these steps must occur after Mesh (including MeshBlocks and MeshBlockPack)
  // is fully constructed.

  pmesh->AddCoordinatesAndPhysics(pinput);
  if (!res_flag) {
    // set ICs using ProblemGenerator constructor for new runs
    pmesh->pgen = std::make_unique<ProblemGenerator>(pinput, pmesh);
  } else {
    // read ICs from restart file using ProblemGenerator constructor for restarts
    pmesh->pgen = std::make_unique<ProblemGenerator>(pinput,
                                                     pmesh,
                                                     restartfile,
                                                     single_file_per_rank);
    restartfile.Close(single_file_per_rank);
  }
  //--- Step 6. --------------------------------------------------------------------------
  // Construct Driver and Outputs. Actual outputs (including initial conditions) are made
  // in Driver.Initialize(). Add wall clock timer to Driver if necessary.

  ChangeRunDir(run_dir);
  Driver* pdriver = new Driver(pinput, pmesh, wtlim, &timer);
  Outputs* pout = new Outputs(pinput, pmesh);
  // every key a default decided (utils/recipe.hpp), one block (rank 0)
  recipe::PrintLog();
  pinput->PrintNonDefault();



  //--- Step 7. --------------------------------------------------------------------------
  // Execute Driver.
  //    1. Initial conditions set in Driver::Initialize()
  //    2. TaskList(s) executed in Driver::Execute()
  //    3. Any final analysis or diagnostics run in Driver::Finalize()

  pdriver->Initialize(pmesh, pinput, pout, res_flag);
  pdriver->Execute(pmesh, pinput, pout);
  pdriver->Finalize(pmesh, pinput, pout);

  //--- Step 8. -------------------------------------------------------------------------
  // clean up, and terminate
  // Note anything containing a Kokkos::view must be deleted before Kokkos::finalize()

  delete pout;
  delete pdriver;
  delete pmesh;
  delete pinput;
  Kokkos::finalize();
#if MPI_PARALLEL_ENABLED
  MPI_Finalize();
#endif
  return(0);
}
