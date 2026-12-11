#ifndef PARAMETER_INPUT_HPP_
#define PARAMETER_INPUT_HPP_
//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file parameter_input.hpp
//  \brief definition of class ParameterInput
// Contains data structures used to store, and functions used to access, parameters
// read from the input file.  See comments at start of parameter_input.cpp for more
// information on the Athena++ input file format.

#include <cstddef>  // std::size_t
#include <ostream>  // ostream
#include <string>   // string
#include <cstdlib>
#include <list>
#include <map>
#include <set>

#include "athena.hpp"
#include "outputs/io_wrapper.hpp"

#if OPENMP_PARALLEL_ENABLED
#include <omp.h>
#endif

//----------------------------------------------------------------------------------------
//! \struct InputLine
//  \brief  node in a std::list of parameters contained within 1x input block

struct InputLine {
 public:
  InputLine(std::string name, std::string value, std::string comment)
    : param_name{name}, param_value{value}, param_comment{comment} {};
  ~InputLine() {}

  std::string param_name;
  std::string param_value;   // value of the parameter is stored as a string!
  std::string param_comment;
  // (ReportUnreadParameters): never written to a dump or restart file
  bool accessed = false;  // read or probed by the code (Get*, GetOrAdd*, Does*, Set*)
  int origin = 0;         // ParameterInput::kOrigin*: where the current value came from
  std::string def;        // default of the first GetOrAdd* (PrintNonDefault)
  std::string rst;        // value the restart file stored (MarkAllAsRestart)
};

//----------------------------------------------------------------------------------------
//! \class InputBlock
//  \brief node in a std::list of all input blocks contained within input file

class InputBlock {
 public:
  explicit InputBlock(std::string name) : block_name{name} {};
  ~InputBlock() {}

  // data
  std::string block_name;
  std::size_t max_len_parname;  // length of longest param_name, for nice-looking output
  std::size_t max_len_parvalue; // length of longest param_value, to format outputs
  std::list<InputLine> line;    // singly linked list of input lines (in this block)

  // functions
  InputLine* GetPtrToLine(std::string name);
};

//----------------------------------------------------------------------------------------
//! \class ParameterInput
//  \brief data and definitions of functions used to store and access input parameters
//  Functions are implemented in parameter_input.cpp

class ParameterInput {
 public:
  // constructor(s)/destructor
  ParameterInput();
  explicit ParameterInput(std::string input_filename);
  ~ParameterInput();

  // data
  std::list<InputBlock> block;

  // functions
  void CheckBlockNames();
  void LoadFromStream(std::istream &is);
  void LoadFromFile(IOWrapper &input, bool single_file_per_rank=false);
  void ModifyFromCmdline(int argc, char *argv[], bool restart = false);
  void ParameterDump(std::ostream& os);
  // origin of a line's value, for ReportUnreadParameters()
  static constexpr int kOriginCode = 0;     // added by GetOrAdd*/Set* (always accessed)
  static constexpr int kOriginFile = 1;     // input file (-i)
  static constexpr int kOriginCmdline = 2;  // command line block/name=value
  static constexpr int kOriginRestart = 3;  // parameter header of a restart file (-r)
  static constexpr int kOriginCmdlineNew = 4;  // command line of a fresh start only
  void MarkAllAsRestart();
  // a restart: the value a fresh run would give a stored key (a default that depends on
  // fresh vs restart), set before its GetOrAdd* as the default the restart check compares
  void FreshDefault(std::string block, std::string name, std::string value);
  void PrintNonDefault();
  static bool SameValue(std::string a, std::string b);
  void ReportUnreadParameters();
  bool DoesBlockExist(std::string name);
  bool DoesParameterExist(std::string block, std::string name);
  bool IsParameterDefaulted(std::string block, std::string name);
  int ParameterOrigin(std::string block, std::string name);   // kOrigin*, -1 if absent
  //! comment stamped on parameters that a GetOrAdd* call added; the marker that lets
  //! IsParameterDefaulted() tell an invented value from a chosen one across a restart.
  static constexpr const char *default_comment = "# Default value added at run time";
  int  GetInteger(std::string block, std::string name);
  int  GetOrAddInteger(std::string block, std::string name, int value);
  int  SetInteger(std::string block, std::string name, int value);
  Real GetReal(std::string block, std::string name);
  Real GetOrAddReal(std::string block, std::string name, Real value);
  Real SetReal(std::string block, std::string name, Real value);
  bool GetBoolean(std::string block, std::string name);
  bool GetOrAddBoolean(std::string block, std::string name, bool value);
  bool SetBoolean(std::string block, std::string name, bool value);
  std::string GetString(std::string block, std::string name);
  //! shortest round-tripping decimal text for a Real (see parameter_input.cpp)
  static std::string RealToString(Real value);
  std::string GetOrAddString(std::string block, std::string name, std::string value);
  std::string SetString(std::string block, std::string name, std::string value);

 private:
  std::string last_filename;  // last input file opened, to prevent duplicate reads
  std::set<std::string> key_renamed;  // old names read as new ones (VetAlias)

  void CheckKeyAlias(const std::map<std::string, std::string> &spelled);

  InputBlock* FindOrAddBlock(std::string name);
  InputBlock* GetPtrToBlock(std::string name);
  void ParseLine(std::string line, std::string &name, std::string &val,
                 std::string &comment);
  void AddParameter(InputBlock *pib, std::string name, std::string val, std::string comm);

#if OPENMP_PARALLEL_ENABLED
  // lock to implement OpenMP thread safety
  omp_lock_t lock_;
#endif

  // functions to set/unset thread locks for reading and writing
  inline void Lock() {
#if OPENMP_PARALLEL_ENABLED
    omp_set_lock(&lock_);
#endif
    return;
  }
  inline void Unlock() {
#if OPENMP_PARALLEL_ENABLED
    omp_unset_lock(&lock_);
#endif
    return;
  }
};
#endif // PARAMETER_INPUT_HPP_
