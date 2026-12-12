//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file parameter_input.cpp
//  \brief implementation of functions in class ParameterInput
//
// PURPOSE: Member functions of this class are used to read and parse the input file.
//   Functionality is loosely modeled after FORTRAN namelist.
//
// EXAMPLE of input file in 'Athena++' format:
//   <blockname1>      # block name; must be on a line by itself
//                     # everything after a hash symbol is a comment and is ignored
//   name1=value       # each parameter name must be on a line by itself
//   name2 = value1    # whitespace around the = is optional
//                     # blank lines are OK
//   # my comment here   comment lines are OK
//   # name3 = value3    values (and blocks) that are commented out are ignored
//
//   <blockname2>      # start new block
//   name1 = value1    # note that same parameter names can appear in different blocks
//   name2 = value2    # empty lines (like following) are OK
//
//   <blockname1>      # same blockname can re-appear, although NOT recommended
//   name3 = value3    # this would be the 3rd parameter name in blockname1
//   name1 = value4    # if parameter name is repeated, previous value is overwritten!
//
// LIMITATIONS:
//   - parameter specification (name=val #comment) must all be on a single line
//
// HISTORY:
//   - Nov 2002:  Created for Athena1.0/Cambridge release by Peter Teuben
//   - 2003-2008: Many improvements and extensions by T. Gardiner and J.M. Stone
//   - Jan 2014:  Rewritten in C++ for the Athena++ code by J.M. Stone
//========================================================================================

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"

#if OPENMP_PARALLEL_ENABLED
#include <omp.h>
#endif

//----------------------------------------------------------------------------------------
//! \fn std::string ParameterInput::RealToString(Real value)
//  \brief convert a Real to the SHORTEST decimal text that parses back (with atof(), the
//  converter used everywhere in this file) to bit-identical value.  Writing a Real with
//  the default ostream precision keeps only 6 significant digits; since the effective
//  input is embedded in restart files and re-parsed on restart, any value recorded that
//  way (a GetOrAddReal() default, or a SetReal() bookkeeping value such as an output
//  block's last_time) silently changed by ~1e-7 relative across a restart.

std::string ParameterInput::RealToString(Real value) {
  // max_digits10 round-trips exactly (17 for double, 9 for float); try shorter forms
  // first so that exactly-representable values stay readable ("0.3", not "0.29999...").
  constexpr int max_digits = std::numeric_limits<Real>::max_digits10;
  char buf[64];
  for (int prec = max_digits - 2; prec <= max_digits; ++prec) {
    std::snprintf(buf, sizeof(buf), "%.*g", prec, static_cast<double>(value));
    if (static_cast<Real>(std::atof(buf)) == value) {
      break;
    }
  }
  return std::string(buf);
}

//----------------------------------------------------------------------------------------
// ParameterInput constructor(s)

ParameterInput::ParameterInput() : last_filename{} {
#if OPENMP_PARALLEL_ENABLED
  omp_init_lock(&lock_);
#endif
}

// this constructor automatically loads data from input_filename in argument
ParameterInput::ParameterInput(std::string input_filename) : last_filename{} {
#ifdef OPENMP_PARALLEL
  omp_init_lock(&lock_);
#endif
  IOWrapper infile;
  infile.Open(input_filename.c_str(), IOWrapper::FileMode::read);
  LoadFromFile(infile);
  infile.Close();
  CheckBlockNames();
}

//----------------------------------------------------------------------------------------
// ParameterInput destructor

ParameterInput::~ParameterInput() {
#if OPENMP_PARALLEL_ENABLED
  omp_destroy_lock(&lock_);
#endif
}

//----------------------------------------------------------------------------------------
//! \fn InputLine* InputBlock::GetPtrToLine(std::string name)
//  \brief return pointer to InputLine containing specified parameter if it exists

InputLine* InputBlock::GetPtrToLine(std::string name) {
  for (auto it = line.begin(); it != line.end(); ++it) {
    if (name.compare(it->param_name) == 0) return &*it;
  }
  return nullptr;
}

//----------------------------------------------------------------------------------------
//! \fn void ParameterInput::CheckBlockNames()
//  \brief Checks that all <input_block> names in the input file are valid
//! To add new names, add more strings to the valid_name list

void ParameterInput::CheckBlockNames() {
  // Following are currently recognized <input_block> names. New ones can be added to end
  std::vector<std::string> valid_name = {
    "comment", "job",
    "mesh", "meshblock", "mesh_refinement", "refined_region", "amr_criterion",
    "coord", "adm", "shearing_box",
    "time", "problem", "output", "units",
    "hydro", "mhd", "ion-neutral", "radiation", "z4c", "z4c_amr", "cce",
    "rad_srcterms", "hydro_srcterms", "mhd_srcterms", "particles",
    "rad_vet", "gravity"
    };

  for (auto it1 = block.begin(); it1 != block.end(); ++it1) {
    bool found = false;
    for (auto it2 = valid_name.begin(); it2 != valid_name.end(); ++it2) {
      if (it1->block_name.compare(0, it2->length(), (*it2)) == 0) {
        found = true;
        break;
      }
    }
    if (!(found)) {
      if (global_variable::my_rank == 0) {
        std::cout<<"### FATAL ERROR in "<<__FILE__<<" at line "<<__LINE__<< std::endl;
        std::cout<<"Allowed <input_block> names in input file are:" << std::endl;
        for (auto it2 = valid_name.begin(); it2 != valid_name.end(); ++it2) {
          std::cout<< (*it2) << std::endl;
        }
      }
      Kokkos::abort("Invalid <block_name> in input file");
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn InputBlock* ParameterInput::GetPtrToBlock(std::string name)
//  \brief return pointer to specified InputBlock if it exists

InputBlock* ParameterInput::GetPtrToBlock(std::string name) {
  for (auto it = block.begin(); it != block.end(); ++it) {
    if (name.compare(it->block_name) == 0) return &*it;
  }
  return nullptr;
}

//----------------------------------------------------------------------------------------
//! \fn void VetAlias(std::string &block, std::string &name, std::string &value)
//! \brief the names of the radiation module before its m1 -> vet rename, read as the new
//! names: <rad_m1>, <problem>/m1_*, <problem>/pgen_name = rad_m1_*, <outputN>/variable =
//! m1 | m1_*.  The star keys before their rename: <problem>/he_* and hs_* are read as
//! star_*.  The <rad_vet> keys before their names lost "clean" (docs/vet_clean/KEYS.md).
//! Input files, command lines and restart files that use them run unchanged.

static void VetAlias(std::string &block, std::string &name, std::string &value) {
  static const std::map<std::string, std::string> vet_keys = {
    {"clean_bud_maxnorm", "newton_maxnorm"},
    {"clean_clos1_budget", "newton_closure_budget"}, {"clean_closure", "closure_form"},
    {"clean_consistency", "closure_consistency"}, {"clean_conv", "newton_conv"},
    {"clean_conv_kappa", "newton_conv_kappa"}, {"clean_conv_max", "newton_conv_max"},
    {"clean_cs_lat_wb", "flux_balance_lat"}, {"clean_cs_lz_k1", "lz_cs_k1"},
    {"clean_cs_lz_ledger", "lz_cs_ledger"}, {"clean_cs_lz_tel", "lz_telescope"},
    {"clean_dbg_inf", "dbg_inf"}, {"clean_init", "steady_init"},
    {"clean_init_dtfac", "steady_dtfac"}, {"clean_init_n", "steady_n"},
    {"clean_init_tol", "steady_tol"}, {"clean_lz_ledger", "lz_ledger"},
    {"clean_lz_ledger_k1", "lz_ledger_k1"}, {"clean_lz_spin", "lz_spin"},
    {"clean_maxit", "solver_maxit"}, {"clean_maxnl", "newton_maxit"},
    {"clean_pc_sweep", "solver_sweep"}, {"clean_ray_cut_count", "ray_cut_count"},
    {"clean_ray_cut_now", "ray_cut_now"}, {"clean_ray_cut_r", "ray_cut_r"},
    {"clean_ray_cut_wait", "ray_cut_wait"}, {"clean_ray_min", "closure_ray_min"},
    {"clean_rot_fuse", "ring_fuse"}, {"clean_rot_ring", "ring"},
    {"clean_sp_lz_bnd", "lz_sp_bnd"}, {"clean_sp_lz_bnd_k1", "lz_sp_bnd_k1"},
    {"clean_sphere_radius", "closure_sphere_radius"}, {"clean_stag_fcone", "flux_cone"},
    {"clean_stag_fcone_emax", "flux_cone_emax"}, {"clean_stag_fcone_gas", "flux_cone_gas"},
    {"clean_stag_fcone_lz", "flux_cone_lz"},
    {"clean_stag_fwb_line", "fwb_line"}, {"clean_stag_mg_levels", "solver_mg_levels"},
    {"clean_stag_opac_passes", "gas_opac_passes"}, {"clean_stag_thinf", "face_thin"},
    {"clean_stag_xdonor_freeze", "face_xdonor_freeze"}, {"clean_tol", "solver_tol"},
    {"clean_tol_nl", "newton_tol"}, {"clean_verbose", "verbose"},
    {"clean_w_c0", "closure_w_c0"}, {"clean_w_c1", "closure_w_c1"},
    {"clean_wb_exch_local", "update_exchange_local"},
    {"clean_wb_floor_diag", "update_floor_diag"}, {"clean_wb_mcap", "update_mcap"}};
  auto swap = [](std::string &s, const std::string &a, const std::string &b) {
    if (s.compare(0, a.size(), a) == 0) s = b + s.substr(a.size());
  };
  if (block == "rad_m1") block = "rad_vet";
  if (block == "rad_vet" && vet_keys.count(name)) name = vet_keys.at(name);
  if (block == "problem") {
    swap(name, "m1_", "vet_");
    swap(name, "he_", "star_");
    swap(name, "hs_", "star_");
    if (name == "pgen_name") swap(value, "rad_m1_", "rad_vet_");
  }
  if (block.compare(0, 6, "output") == 0 && name == "variable") {
    if (value == "m1") value = "vet";
    swap(value, "m1_", "vet_");
  }
}

//----------------------------------------------------------------------------------------
//! \fn void ParameterInput::CheckKeyAlias()
//! \brief the <problem> and <rad_vet> parameters of one source (file, restart header or
//! command line) as spelled there (block/name): FATAL if it names an old name (VetAlias)
//! and the new one with different values; records the old names for the NOTE of
//! ModifyFromCmdline

void ParameterInput::CheckKeyAlias(const std::map<std::string, std::string> &spelled) {
  for (const auto &kv : spelled) {
    std::string b = kv.first.substr(0, kv.first.find('/')), n = kv.first.substr(b.size() + 1);
    std::string v;
    VetAlias(b, n, v);
    if (b + "/" + n == kv.first) continue;
    key_renamed.insert(kv.first);
    auto it = spelled.find(b + "/" + n);
    if (it == spelled.end() || it->second == kv.second) continue;
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "<" << kv.first << "> = " << kv.second << " (old name) and <" << it->first
              << "> = " << it->second << " differ" << std::endl;
    std::exit(EXIT_FAILURE);
  }
}

//----------------------------------------------------------------------------------------
//! \fn  void ParameterInput::LoadFromStream(std::istream &is)
//  \brief Load input parameters from a stream

// Block names are allocated and stored in a linked list of InputBlocks. Within each
// InputBlock the names, values, and comments of each parameter are allocated and stored
// in a linked list of InputLines.

void ParameterInput::LoadFromStream(std::istream &is) {
  std::string line, block_name, param_name, param_value, param_comment;
  std::size_t first_char, last_char;
  InputBlock *pib{};
  int line_num{-1}, blocks_found{0};
  std::map<std::string, std::string> spelled;

  while (is.good()) {
    std::getline(is, line);
    line_num++;
    if (line.find('\t') != std::string::npos) {
      line.erase(std::remove(line.begin(), line.end(), '\t'), line.end());
    }
    if (line.empty()) continue;                             // skip blank line
    first_char = line.find_first_not_of(" ");               // skip white space
    if (first_char == std::string::npos) continue;          // line is all white space
    if (line.compare(first_char, 1, "#") == 0) continue;      // skip comments
    if (line.compare(first_char, 9, "<par_end>") == 0) break; // stop on <par_end>

    if (line.compare(first_char, 1, "<") == 0) {              // a new block
      first_char++;
      last_char = (line.find_first_of(">", first_char));
      block_name.assign(line, first_char, last_char-1);       // extract block name
      std::string nn, nv;
      VetAlias(block_name, nn, nv);

      if (last_char == std::string::npos) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "Block name '" << block_name
                  << "' not properly ended" << std::endl;
        std::exit(EXIT_FAILURE);
      }

      pib = FindOrAddBlock(block_name);  // find or add block to linked list

      if (pib == nullptr) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "Block name '" << block_name
                  << "' could not be found/added" << std::endl;
        std::exit(EXIT_FAILURE);
      }
      blocks_found++;
      continue;  // skip to next line if block name was found
    } // end "a new block was found"

    // if line does not contain a block name or skippable information (comments,
    // whitespace), it must contain a parameter value
    if (blocks_found == 0) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "Input must specify a block name before first "
                  << "param = value line" << std::endl;
        std::exit(EXIT_FAILURE);
    }
    // parse line and add name/value/comment strings (if found) to current block name
    ParseLine(line, param_name, param_value, param_comment);
    if (block_name == "problem" || block_name == "rad_vet") {
      spelled[block_name + "/" + param_name] = param_value;
    }
    VetAlias(block_name, param_name, param_value);
    AddParameter(pib, param_name, param_value, param_comment);
    pib->GetPtrToLine(param_name)->origin = kOriginFile;  // MarkAllAsRestart re-tags
  }
  CheckKeyAlias(spelled);
  return;
}

//----------------------------------------------------------------------------------------
//! \fn  void ParameterInput::LoadFromFile(IOWrapper &input)
//  \brief Read the parameters from an input or restart file.

void ParameterInput::LoadFromFile(IOWrapper &input, bool single_file_per_rank) {
  std::stringstream par;
  constexpr int kBufSize = 4096;
  char buf[kBufSize];
  IOWrapperSizeT header = 0, ret, loc;

  // search for <par_end> (reading from restart files) or EOF (reading from input file).
  do {
    if (global_variable::my_rank == 0 || single_file_per_rank) {
      ret = input.Read_bytes(buf, sizeof(char), kBufSize, single_file_per_rank);
    }
#if MPI_PARALLEL_ENABLED
    // then broadcasts it
  if (!single_file_per_rank) {
    MPI_Bcast(&ret, sizeof(IOWrapperSizeT), MPI_BYTE, 0, MPI_COMM_WORLD);
    if (ret == 0) {
      break;
    }
    MPI_Bcast(buf, ret, MPI_BYTE, 0, MPI_COMM_WORLD);
  }
#endif
    par.write(buf, ret); // add the buffer into the stream
    header += ret;
    std::string sbuf = par.str(); // create string for search
    loc = sbuf.find("<par_end>", 0); // search from the top of the stream
    if (loc != std::string::npos) { // found <par_end>
      header = loc + 10; // store the header length
      break;
    }
    // rst header limit raised 10 -> 256 buffers (~1 MB): commented decks + FIN5.1/ROL2U
    // keys reached 45 KB (a He giant LARGE restart FATAL); the search is
    // cheap and only runs once.
    if (header > kBufSize*256) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "<par_end> is not found in the first 1 MByte."
                << std::endl << "Probably the file is broken or the wrong file is "
                << "specified" << std::endl;
      std::exit(EXIT_FAILURE);
    }
  } while (ret == kBufSize); // till EOF (or par_end is found)

  // Now par contains the parameter inputs + some additional including <par_end>
  // Read the stream and load the parameters
  LoadFromStream(par);
  // Seek the file to the end of the header
  input.Seek(header, single_file_per_rank);

  return;
}

//----------------------------------------------------------------------------------------
//! \fn InputBlock* ParameterInput::FindOrAddBlock(std::string name)
//  \brief find or add specified InputBlock.  Returns pointer to block.

InputBlock* ParameterInput::FindOrAddBlock(std::string name) {
  // if block contains no elements, create the first one
  if (block.empty()) {
    block.emplace_front(name);
    return &block.front();

  // else search linked list of InputBlocks to see if name exists, return if found.
  } else {
    for (auto it = block.begin(); it != block.end(); ++it) {
      if (name.compare(it->block_name) == 0) return &*it;
    }

    // Create new block at end of list if not found above, and return pointer to it
    block.emplace_back(name);
    return &block.back();
  }
}

//----------------------------------------------------------------------------------------
//! \fn void ParameterInput::ParseLine(std::string line,
//           std::string& name, std::string& value, std::string& comment)
//  \brief parse "name = value # comment" format, return name/value/comment strings.

void ParameterInput::ParseLine(std::string line, std::string& name, std::string& value,
                               std::string& comment) {
  std::size_t first_char, last_char, equal_char, hash_char, len;
  first_char = line.find_first_not_of(" ");   // find first non-white space
  equal_char = line.find_first_of("=");       // find "=" char
  hash_char  = line.find_first_of("#");       // find "#" (optional)

  // copy substring into name, remove white space at end of name
  len = equal_char - first_char;
  name.assign(line, first_char, len);

  last_char = name.find_last_not_of(" ");
  name.erase(last_char+1, std::string::npos);

  // copy substring into value, remove white space at start and end
  len = hash_char - equal_char - 1;
  value.assign(line, equal_char+1, len);

  first_char = value.find_first_not_of(" ");
  value.erase(0, first_char);

  last_char = value.find_last_not_of(" ");
  value.erase(last_char+1, std::string::npos);

  // copy substring into comment, if present
  if (hash_char != std::string::npos) {
    comment = line.substr(hash_char);
  } else {
    comment = "";
  }
}

//----------------------------------------------------------------------------------------
//! \fn void ParameterInput::AddParameter(InputBlock *pb, std::string name,
//   std::string value, std::string comment)
//  \brief add name/value/comment tuple to the InputLine linked list in block *pb.
//  If a parameter with the same name already exists, the value and comment strings
//  are replaced (overwritten).

void ParameterInput::AddParameter(InputBlock *pb, std::string name, std::string value,
                                  std::string comment) {
  // if line contains no elements, create the first one
  if (pb->line.empty()) {
    pb->line.emplace_front(name,value,comment);
    pb->max_len_parname = name.length();
    pb->max_len_parvalue = value.length();
    return;

  // else search linked list of InputBlocks to see if name exists, replace contents
  // with new values if found and return.
  } else {
    for (auto it = pb->line.begin(); it != pb->line.end(); ++it) {
      if (name.compare(it->param_name) == 0) {   // param name already exists
        it->param_value.assign(value);           // replace existing param value
        it->param_comment.assign(comment);       // replace exisiting param comment
        if (value.length() > pb->max_len_parvalue) pb->max_len_parvalue = value.length();
        return;
      }
    }

  // Parameter not found, so create new node in linked list
    pb->line.emplace_back(name,value,comment);
    if (name.length() > pb->max_len_parname) pb->max_len_parname = name.length();
    if (value.length() > pb->max_len_parvalue) pb->max_len_parvalue = value.length();
  }

  return;
}

//----------------------------------------------------------------------------------------
//! void ParameterInput::ModifyFromCmdline(int argc, char *argv[], bool restart)
//  \brief parse commandline for changes to input parameters
// Note this function is very forgiving (no warnings!) if there is an error in format
// A block/name=value whose NAME is absent from an existing block is added, as if the
// input file had it, with a note on rank 0.  On a fresh start (restart = false) one that
// the code never reads is FATAL (typo guard, ReportUnreadParameters).  An unknown BLOCK
// is FATAL either way.  Keys that exist are replaced.

void ParameterInput::ModifyFromCmdline(int argc, char *argv[], bool restart) {
  std::string input_text, block,name, value;
  InputBlock *pb;
  InputLine *pl;
  std::map<std::string, std::string> spelled;

  for (int i=1; i<argc; i++) {
    input_text = argv[i];
    std::size_t slash_posn = input_text.find_first_of("/");   // find "/" character
    std::size_t equal_posn = input_text.find_first_of("=");   // find "=" character

    // skip if either "/" or "=" do not exist in input
    if ((slash_posn == std::string::npos) || (equal_posn == std::string::npos)) continue;

    // extract block/name/value strings
    block = input_text.substr(0, slash_posn);
    name  = input_text.substr(slash_posn+1, (equal_posn - slash_posn - 1));
    value = input_text.substr(equal_posn+1, std::string::npos);
    if (block == "problem" || block == "rad_vet") spelled[block + "/" + name] = value;
    VetAlias(block, name, value);

    // get pointer to node with same block name in linked list of InputBlocks
    pb = GetPtrToBlock(block);
    if (pb == nullptr) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "Block name '" << block << "' on command line not found"
                << std::endl;
      std::exit(EXIT_FAILURE);
    }

    // get pointer to node with same parameter name in linked list of InputLines
    pl = pb->GetPtrToLine(name);
    if (pl == nullptr) {
      AddParameter(pb, name, value, restart ? "# added on the command line of a restart"
                                            : "# added on the command line");
      pb->GetPtrToLine(name)->origin = restart ? kOriginCmdline : kOriginCmdlineNew;
      if (global_variable::my_rank == 0) {
        std::cout << "### NOTE: parameter '" << name << "' in block '" << block
                  << "' is absent from the " << (restart ? "restart's " : "") << "input: "
                  << "added from the command line (= " << value << ")" << std::endl;
      }
      continue;
    }
    pl->param_value.assign(value);   // replace existing value
    pl->origin = kOriginCmdline;

    if (value.length() > pb->max_len_parvalue) pb->max_len_parvalue = value.length();
  }
  CheckKeyAlias(spelled);
  if (global_variable::my_rank == 0 && !key_renamed.empty()) {
    std::cout << "### NOTE: old key names read by their new names (<problem>/he_*, hs_* "
              << "as star_*; <rad_vet> without clean, docs/vet_clean/KEYS.md):";
    for (const auto &k : key_renamed) std::cout << " " << k;
    std::cout << std::endl;
  }
}


//----------------------------------------------------------------------------------------
//! \fn bool ParameterInput::DoesBlockExist(std::string name)
//  \brief check whether block of given name exists

bool ParameterInput::DoesBlockExist(std::string name) {
  InputBlock *pb;
  pb = GetPtrToBlock(name);
  return (pb == nullptr ? false : true);
}

//----------------------------------------------------------------------------------------
//! \fn bool ParameterInput::DoesParameterExist(std::string block, std::string name)
//  \brief check whether parameter of given name in given block exists

bool ParameterInput::DoesParameterExist(std::string block, std::string name) {
  InputLine *pl;
  InputBlock *pb;
  pb = GetPtrToBlock(block);
  if (pb == nullptr) return 0;
  pl = pb->GetPtrToLine(name);
  if (pl != nullptr) pl->accessed = true;   // a probe counts as a read
  return (pl == nullptr ? false : true);
}

//----------------------------------------------------------------------------------------
//! \fn int ParameterInput::ParameterOrigin(std::string block, std::string name)
//  \brief where the current value came from (kOrigin*), -1 if the parameter is absent

int ParameterInput::ParameterOrigin(std::string block, std::string name) {
  InputBlock *pb = GetPtrToBlock(block);
  InputLine *pl = (pb == nullptr) ? nullptr : pb->GetPtrToLine(name);
  return (pl == nullptr) ? -1 : pl->origin;
}

//----------------------------------------------------------------------------------------
//! \fn bool ParameterInput::IsParameterDefaulted(std::string block, std::string name)
//  \brief true when the parameter is present ONLY because a GetOrAdd* call added its
//  default, rather than because the input file or the command line set it.
//
//  This matters on a RESTART. The restart file is a dump of the parameter list, defaults
//  included, so the second leg of a run cannot otherwise tell a value the user chose from
//  one the first leg invented. Comparing against the default value does not work either:
//  the dump keeps six significant digits, so the round trip is lossy.

bool ParameterInput::IsParameterDefaulted(std::string block, std::string name) {
  InputBlock *pb = GetPtrToBlock(block);
  if (pb == nullptr) return false;
  InputLine *pl = pb->GetPtrToLine(name);
  if (pl == nullptr) return false;
  pl->accessed = true;
  return (pl->param_comment.compare(default_comment) == 0);
}

//----------------------------------------------------------------------------------------
//! \fn int ParameterInput::GetInteger(std::string block, std::string name)
//  \brief returns integer value of string stored in block/name

int ParameterInput::GetInteger(std::string block, std::string name) {
  InputBlock* pb;
  InputLine* pl;

  Lock();

  // get pointer to node with same block name in linked list of InputBlocks
  pb = GetPtrToBlock(block);
  if (pb == nullptr) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "Block name '" << block << "' not found when trying to set value "
              << "for parameter '" << name << "'" << std::endl;
    std::exit(EXIT_FAILURE);
  }

  // get pointer to node with same parameter name in linked list of InputLines
  pl = pb->GetPtrToLine(name);
  if (pl == nullptr) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "Parameter name '" << name << "' not found in block '" << block
              << "'" <<std::endl;
    std::exit(EXIT_FAILURE);
  }

  pl->accessed = true;
  std::string val=pl->param_value;
  Unlock();

  // Convert string to integer and return value
  return atoi(val.c_str());
}

//----------------------------------------------------------------------------------------
//! \fn Real ParameterInput::GetReal(std::string block, std::string name)
//  \brief returns real value of string stored in block/name

Real ParameterInput::GetReal(std::string block, std::string name) {
  InputBlock* pb;
  InputLine* pl;

  Lock();

  // get pointer to node with same block name in linked list of InputBlocks
  pb = GetPtrToBlock(block);
  if (pb == nullptr) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "Block name '" << block << "' not found when trying to set value "
              << "for parameter '" << name << "'" << std::endl;
    std::exit(EXIT_FAILURE);
  }

  // get pointer to node with same parameter name in linked list of InputLines
  pl = pb->GetPtrToLine(name);
  if (pl == nullptr) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "Parameter name '" << name << "' not found in block '" << block
              << "'" <<std::endl;
    std::exit(EXIT_FAILURE);
  }

  pl->accessed = true;
  std::string val=pl->param_value;
  Unlock();

  // Convert string to real and return value
  return static_cast<Real>(atof(val.c_str()));
}

//----------------------------------------------------------------------------------------
//! \fn bool ParameterInput::GetBoolean(std::string block, std::string name)
//  \brief returns boolean value of string stored in block/name

bool ParameterInput::GetBoolean(std::string block, std::string name) {
  InputBlock* pb;
  InputLine* pl;

  Lock();

  // get pointer to node with same block name in linked list of InputBlocks
  pb = GetPtrToBlock(block);
  if (pb == nullptr) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "Block name '" << block << "' not found when trying to set value "
              << "for parameter '" << name << "'" << std::endl;
    std::exit(EXIT_FAILURE);
  }

  // get pointer to node with same parameter name in linked list of InputLines
  pl = pb->GetPtrToLine(name);
  if (pl == nullptr) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "Parameter name '" << name << "' not found in block '" << block
              << "'"<< std::endl;
    std::exit(EXIT_FAILURE);
  }

  pl->accessed = true;
  std::string val=pl->param_value;
  Unlock();

  // check is string contains integers 0 or 1 (instead of true or false) and return
  if (val.compare(0, 1, "0")==0 || val.compare(0, 1, "1")==0) {
    return static_cast<bool>(atoi(val.c_str()));
  }

  // convert string to all lower case
  std::transform(val.begin(), val.end(), val.begin(), ::tolower);
  // Convert string to bool and return value
  bool b;
  std::istringstream is(val);
  is >> std::boolalpha >> b;

  return (b);
}

//----------------------------------------------------------------------------------------
//! \fn std::string ParameterInput::GetString(std::string block, std::string name)
//  \brief returns string stored in block/name

std::string ParameterInput::GetString(std::string block, std::string name) {
  InputBlock* pb;
  InputLine* pl;

  Lock();

  // get pointer to node with same block name in linked list of InputBlocks
  pb = GetPtrToBlock(block);
  if (pb == nullptr) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "Block name '" << block << "' not found when trying to set value "
              << "for parameter '" << name << "'" << std::endl;
    std::exit(EXIT_FAILURE);
  }

  // get pointer to node with same parameter name in linked list of InputLines
  pl = pb->GetPtrToLine(name);
  if (pl == nullptr) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "Parameter name '" << name << "' not found in block '" << block
              << "'"<< std::endl;
    std::exit(EXIT_FAILURE);
  }

  pl->accessed = true;
  std::string val=pl->param_value;
  Unlock();

  // return value
  return val;
}

//----------------------------------------------------------------------------------------
//! \fn int ParameterInput::GetOrAddInteger(std::string block, std::string name,
//    int default_value)
//  \brief returns integer value stored in block/name if it exists, or creates and sets
//  value to def_value if it does not exist

int ParameterInput::GetOrAddInteger(std::string block, std::string name, int def_value) {
  InputBlock* pb;
  InputLine *pl;
  std::stringstream ss_value;
  int ret;

  Lock();
  if (DoesParameterExist(block, name)) {
    pb = GetPtrToBlock(block);
    pl = pb->GetPtrToLine(name);
    if (pl->def.empty()) pl->def = std::to_string(def_value);
    std::string val = pl->param_value;
    ret = atoi(val.c_str());
  } else {
    pb = FindOrAddBlock(block);
    ss_value << def_value;
    AddParameter(pb, name, ss_value.str(), default_comment);
    pb->GetPtrToLine(name)->accessed = true;
    ret = def_value;
  }
  Unlock();
  return ret;
}

//----------------------------------------------------------------------------------------
//! \fn Real ParameterInput::GetOrAddReal(std::string block, std::string name,
//    Real def_value)
//  \brief returns real value stored in block/name if it exists, or creates and sets
//  value to def_value if it does not exist

Real ParameterInput::GetOrAddReal(std::string block, std::string name, Real def_value) {
  InputBlock* pb;
  InputLine *pl;
  Real ret;

  Lock();
  if (DoesParameterExist(block, name)) {
    pb = GetPtrToBlock(block);
    pl = pb->GetPtrToLine(name);
    if (pl->def.empty()) pl->def = RealToString(def_value);
    std::string val = pl->param_value;
    ret = static_cast<Real>(atof(val.c_str()));
  } else {
    pb = FindOrAddBlock(block);
    // record with round-trip precision: this text is re-parsed after a restart
    AddParameter(pb, name, RealToString(def_value), default_comment);
    pb->GetPtrToLine(name)->accessed = true;
    ret = def_value;
  }
  Unlock();
  return ret;
}

//----------------------------------------------------------------------------------------
//! \fn bool ParameterInput::GetOrAddBoolean(std::string block, std::string name,
//    bool def_value)
//  \brief returns boolean value stored in block/name if it exists, or creates and sets
//  value to def_value if it does not exist

bool ParameterInput::GetOrAddBoolean(std::string block,std::string name, bool def_value) {
  InputBlock* pb;
  InputLine *pl;
  std::stringstream ss_value;
  bool ret;

  Lock();
  if (DoesParameterExist(block, name)) {
    pb = GetPtrToBlock(block);
    pl = pb->GetPtrToLine(name);
    if (pl->def.empty()) pl->def = def_value ? "true" : "false";
    std::string val = pl->param_value;
    if (val.compare(0, 1, "0")==0 || val.compare(0, 1, "1")==0) {
      ret = static_cast<bool>(atoi(val.c_str()));
    } else {
      std::transform(val.begin(), val.end(), val.begin(), ::tolower);
      std::istringstream is(val);
      is >> std::boolalpha >> ret;
    }
  } else {
    pb = FindOrAddBlock(block);
    ss_value << def_value;
    AddParameter(pb, name, ss_value.str(), default_comment);
    pb->GetPtrToLine(name)->accessed = true;
    ret = def_value;
  }
  Unlock();
  return ret;
}

//----------------------------------------------------------------------------------------
//! \fn std::string ParameterInput::GetOrAddString(std::string block, std::string name,
//                                                 std::string def_value)
//  \brief returns string value stored in block/name if it exists, or creates and sets
//  value to def_value if it does not exist

std::string ParameterInput::GetOrAddString(std::string block, std::string name,
                                           std::string def_value) {
  InputBlock* pb;
  InputLine *pl;
  std::stringstream ss_value;
  std::string ret;

  Lock();
  if (DoesParameterExist(block, name)) {
    pb = GetPtrToBlock(block);
    pl = pb->GetPtrToLine(name);
    if (pl->def.empty()) pl->def = def_value;
    ret = pl->param_value;
  } else {
    pb = FindOrAddBlock(block);
    AddParameter(pb, name, def_value, "# Default value added at run time");
    pb->GetPtrToLine(name)->accessed = true;
    ret = def_value;
  }
  Unlock();
  return ret;
}

//----------------------------------------------------------------------------------------
//! \fn int ParameterInput::SetInteger(std::string block, std::string name, int value)
//  \brief updates an integer parameter; creates it if it does not exist

int ParameterInput::SetInteger(std::string block, std::string name, int value) {
  InputBlock* pb;
  std::stringstream ss_value;

  Lock();
  pb = FindOrAddBlock(block);
  ss_value << value;
  AddParameter(pb, name, ss_value.str(), "# Updated during run time");
  pb->GetPtrToLine(name)->accessed = true;
  Unlock();
  return value;
}

//----------------------------------------------------------------------------------------
//! \fn Real ParameterInput::SetReal(std::string block, std::string name, Real value)
//  \brief updates a real parameter; creates it if it does not exist

Real ParameterInput::SetReal(std::string block, std::string name, Real value) {
  InputBlock* pb;

  Lock();
  pb = FindOrAddBlock(block);
  // record with round-trip precision: this text is re-parsed after a restart
  AddParameter(pb, name, RealToString(value), "# Updated during run time");
  pb->GetPtrToLine(name)->accessed = true;
  Unlock();
  return value;
}

//----------------------------------------------------------------------------------------
//! \fn bool ParameterInput::SetBoolean(std::string block, std::string name, bool value)
//  \brief updates a boolean parameter; creates it if it does not exist

bool ParameterInput::SetBoolean(std::string block, std::string name, bool value) {
  InputBlock* pb;
  std::stringstream ss_value;

  Lock();
  pb = FindOrAddBlock(block);
  ss_value << value;
  AddParameter(pb, name, ss_value.str(), "# Updated during run time");
  pb->GetPtrToLine(name)->accessed = true;
  Unlock();
  return value;
}

//----------------------------------------------------------------------------------------
//! \fn std::string ParameterInput::SetString(std::string block, std::string name,
//                                            std::string  value)
//  \brief updates a string parameter; creates it if it does not exist

std::string ParameterInput::SetString(std::string block, std::string name,
                                      std::string value) {
  InputBlock* pb;

  Lock();
  pb = FindOrAddBlock(block);
  AddParameter(pb, name, value, "# Updated during run time");
  pb->GetPtrToLine(name)->accessed = true;
  Unlock();
  return value;
}


//----------------------------------------------------------------------------------------
//! \fn void ParameterInput::ParameterDump(std::ostream& os)
//  \brief output entire InputBlock/InputLine hierarchy to specified stream

void ParameterInput::ParameterDump(std::ostream& os) {
  std::string param_name,param_value;
  std::size_t len;

  os<< "#------------------------- PAR_DUMP -------------------------" << std::endl;

  for (auto itb = block.begin(); itb != block.end(); ++itb) {     // loop over InputBlocks
    os<< "<" << itb->block_name << ">" << std::endl;              // write block name
    // (the widths of the values now: a value shortened during the run, e.g. last_time,
    // does not pad the dump, so that a dump depends on the state alone)
    std::size_t wn = 0, wv = 0;
    for (auto &l : itb->line) {
      wn = std::max(wn, l.param_name.length());
      wv = std::max(wv, l.param_value.length());
    }
    // loop over InputLines and write each parameter name/value
    for (auto itl = itb->line.begin(); itl != itb->line.end(); ++itl) {
      param_name.assign(itl->param_name);
      param_value.assign(itl->param_value);

      len = wn - param_name.length() + 1;
      param_name.append(len,' ');                         // pad name  to align vertically
      len = wv - param_value.length() + 1;
      param_value.append(len,' ');                        // pad value to align vertically

      os<< param_name << "= " << param_value << itl->param_comment <<  std::endl;
    }
  }

  os<< "#------------------------- PAR_DUMP -------------------------" << std::endl;
  os<< "<par_end>" << std::endl;    // finish with par-end (needed for restart files)
}

//----------------------------------------------------------------------------------------
//! \fn void ParameterInput::MarkAllAsRestart()
//  \brief tag every line loaded so far as coming from a restart file's parameter header
//  (main.cpp, right after the restart load).  An -i input file and command-line keys
//  loaded afterwards re-tag the lines they set.

void ParameterInput::MarkAllAsRestart() {
  for (auto &b : block) {
    for (auto &l : b.line) {l.origin = kOriginRestart; l.rst = l.param_value;}
  }
}

//----------------------------------------------------------------------------------------
//! \fn void ParameterInput::FreshDefault()
//! \brief the default of a stored line (only if no GetOrAdd* set one yet): a fresh run's
//! value of a key whose default depends on fresh vs restart (ReportUnreadParameters)

void ParameterInput::FreshDefault(std::string blk, std::string name, std::string value) {
  InputBlock *pb = GetPtrToBlock(blk);
  InputLine *pl = (pb == nullptr) ? nullptr : pb->GetPtrToLine(name);
  if (pl != nullptr && pl->def.empty()) pl->def = value;
}

//----------------------------------------------------------------------------------------
//! \fn bool ParameterInput::SameValue
//! \brief two values as text: numbers by value, true = 1, false = 0

bool ParameterInput::SameValue(std::string a, std::string b) {
  for (auto *s : {&a, &b}) {
    if (*s == "true") *s = "1";
    if (*s == "false") *s = "0";
  }
  char *ea, *eb;
  const double x = std::strtod(a.c_str(), &ea), y = std::strtod(b.c_str(), &eb);
  const bool num = !a.empty() && !b.empty() && *ea == 0 && *eb == 0;
  return num ? (x == y) : (a == b);
}

//----------------------------------------------------------------------------------------
//! \fn void ParameterInput::PrintNonDefault()
//  \brief the resolved scheme (rank 0, at start-up, runs with <rad_vet>): every
//  <rad_vet>, <hydro>, <mhd>, <time>, <mesh> key read with a default (GetOrAdd*)
//  whose value differs from it (on a restart the default of a file without the key), and where the
//  value came from.

void ParameterInput::PrintNonDefault() {
  if (global_variable::my_rank != 0 || !DoesBlockExist("rad_vet")) return;
  static const char *org[] = {"code", "file", "cmdline", "restart", "cmdline"};
  std::cout << "--- keys that differ from the default (file | cmdline | restart) ---"
            << std::endl;
  int n = 0;
  for (const char *bk : {"rad_vet", "hydro", "mhd", "time", "mesh"}) {
    InputBlock *pb = GetPtrToBlock(bk);
    if (pb == nullptr) continue;
    for (const auto &l : pb->line) {
      if (l.origin == kOriginCode || l.def.empty()) continue;
      if (SameValue(l.param_value, l.def)) continue;
      std::cout << "  " << bk << "/" << l.param_name << " = " << l.param_value
                << " (default " << l.def << ") " << org[l.origin] << std::endl;
      ++n;
    }
  }
  std::cout << "--- end (" << n << " keys) ---" << std::endl;
}

//----------------------------------------------------------------------------------------
//! \fn void ParameterInput::ReportUnreadParameters()
//  \brief WARNING (rank 0, once) listing every parameter given in the input
//  file or on the command line that the code never read or probed (Get*, GetOrAdd*,
//  DoesParameterExist, IsParameterDefaulted, Set*): typos and keys AthenaK does not have
//  (e.g. the Athena++ mesh/x2rat) are otherwise silently ignored.  Called by the Driver
//  after the FIRST cycle completes, because some modules read their keys lazily inside
//  the first step.  Lines that came only from a restart file's parameter header are not
//  reported (they include keys read only when setting initial conditions); keys of the
//  free-form <comment> block are never reported.  Collective with MPI: a key counts as
//  read if ANY rank read it.  The line order of file/command-line keys is the same on
//  every rank (keys added by the code are appended after them, and skipped here).
//  FATAL for a key that only the command line of a fresh start names; else diagnostic
//  only: no value, dump, or restart content is changed.

void ParameterInput::ReportUnreadParameters() {
  // a restart whose -i deck does not name a key runs with the value stored in the file:
  // one CLEAN WARNING per such key whose stored value differs from the code default
  // (not the run's state that Set* wrote: ledgers, output counters)
  bool deck = false;
  for (auto &b : block) {
    for (auto &l : b.line) {deck = deck || l.origin == kOriginFile;}
  }
  for (auto &b : block) {
    for (auto &l : b.line) {
      if (!deck || global_variable::my_rank != 0 || l.origin != kOriginRestart ||
          l.def.empty() || SameValue(l.param_value, l.def) ||
          l.param_comment == "# Updated during run time") continue;
      std::cout << "CLEAN WARNING restart: " << b.block_name << "/" << l.param_name
                << " = " << l.param_value << " from the restart file (code default "
                << l.def << "; the deck does not name it)" << std::endl;
    }
  }
  // a scheme key read only when named (or added with its default) that a restart's deck
  // or command line sets to another value than the restart file's run had (the stored
  // value, else the default before the C6 recipe defaults): one CLEAN WARNING each, the
  // scheme changes at the restart
  static const char *scheme[][3] = {{"rad_vet", "advect_face", "mean"},
      {"rad_vet", "lz_return", "ring"}, {"rad_vet", "ray_foot", "corners"},
      {"rad_vet", "face_surface", "false"}, {"rad_vet", "face_donor_both", "false"},
      {"rad_vet", "closure_c1_line", "true"}, {"rad_vet", "face_average", "split"},
      {"rad_vet", "face_closure", "trunk"}, {"rad_vet", "nda_wcone", "false"},
      {"rad_vet", "cone_residual", "false"},
      {"hydro", "wb_ext_ref", "false"}, {"mhd", "wb_ext_ref", "false"}};
  bool rst = false;
  for (auto &b : block) {
    for (auto &l : b.line) {rst = rst || !l.rst.empty();}
  }
  for (auto &k : scheme) {
    InputBlock *pb = GetPtrToBlock(k[0]);
    InputLine *pl = (pb == nullptr) ? nullptr : pb->GetPtrToLine(k[1]);
    if (!rst || global_variable::my_rank != 0 || pl == nullptr) continue;
    const std::string had = pl->rst.empty() ? k[2] : pl->rst;
    // (a stored value the restart keeps, unnamed: loud also without a deck)
    if (!deck && pl->origin == kOriginRestart && !pl->def.empty() &&
        !SameValue(pl->param_value, pl->def)) {
      std::cout << "CLEAN WARNING restart: " << k[0] << "/" << k[1] << " = "
                << pl->param_value << " from the restart file (code default " << pl->def
                << "; not named)" << std::endl;
    }
    if (SameValue(pl->param_value, had)) continue;
    std::cout << "CLEAN WARNING restart: " << k[0] << "/" << k[1] << " = "
              << pl->param_value << ", the restart file's run had " << had
              << (pl->rst.empty() ? " (default)" : "") << std::endl;
  }
  std::vector<int> unread;
  std::vector<std::string> names;
  std::vector<bool> added;   // fresh start: on the command line only
  for (auto &b : block) {
    if (b.block_name.compare("comment") == 0) continue;
    for (auto &l : b.line) {
      if (l.origin == kOriginCode || l.origin == kOriginRestart) continue;
      unread.push_back(l.accessed ? 0 : 1);
      names.push_back(b.block_name + "/" + l.param_name + " = " + l.param_value
                      + (l.origin == kOriginFile ? "" : "  (command line)"));
      added.push_back(l.origin == kOriginCmdlineNew);
    }
  }
#if MPI_PARALLEL_ENABLED
  int n = static_cast<int>(unread.size()), nmin = n, nmax = n;
  MPI_Allreduce(&n, &nmin, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  MPI_Allreduce(&n, &nmax, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  if (nmin != nmax) {   // should not happen; report this rank's view only
    if (global_variable::my_rank == 0) {
      std::cout << "### WARNING: unread-parameter check skipped (input key lists differ "
                << "between ranks)" << std::endl;
    }
    return;
  }
  if (n > 0) {
    MPI_Allreduce(MPI_IN_PLACE, unread.data(), n, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  }
#endif
  int nun = 0, nfatal = 0;
  for (std::size_t i = 0; i < unread.size(); ++i) {
    nun += unread[i];
    if (unread[i] && added[i]) nfatal += 1;
  }
  if (nun == 0) return;
  if (global_variable::my_rank == 0) {
    std::cout << "### " << (nfatal > 0 ? "FATAL ERROR" : "WARNING") << ": " << nun
              << " input parameter(s) were never read by the code (typo, or a key "
              << "AthenaK does not have?):" << std::endl;
    for (std::size_t i = 0; i < unread.size(); ++i) {
      if (unread[i]) std::cout << "###   " << names[i] << std::endl;
    }
    if (nfatal > 0) {
      std::cout << "### a key that only the command line names must be read" << std::endl;
    }
  }
  if (nfatal > 0) std::exit(EXIT_FAILURE);   // (main's FatalExit)
}
