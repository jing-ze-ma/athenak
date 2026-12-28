//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file io_wrapper.cpp
//! \brief functions that provide wrapper for MPI-IO versus serial input/output

#ifdef __linux__
#include <fcntl.h>   // open
#include <sched.h>   // sched_getaffinity
#include <unistd.h>  // pread
#endif

#include <algorithm>
#include <atomic>
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>  // NOLINT(build/c++11)
#include <utility>
#include <vector>

#include "athena.hpp"
#include "io_wrapper.hpp"
#include "utils/launch_check.hpp"
#include "outputs/slab_codec.hpp"

bool IOWrapper::collective = false;

//----------------------------------------------------------------------------------------
//! \fn int IOWrapper::Open(const char* fname, FileMode rw)
//! \brief wrapper for {MPI_File_open} versus {std::fopen} including error check
//! This function must not be called by multiple threads in shared memory parallel regions

int IOWrapper::Open(const char* fname, FileMode rw, bool single_file_per_rank) {
  name_ = fname;
  const char* mode;
  switch (rw) {
    case FileMode::read:
      mode = "rb";
      break;
    case FileMode::write:
      mode = "wb";
      break;
    case FileMode::append:
      mode = "ab";
      break;
    default:
      return false;
  }

#if MPI_PARALLEL_ENABLED
  if (!single_file_per_rank) {
    int mpi_mode;
    switch (rw) {
      case FileMode::read:
        mpi_mode = MPI_MODE_RDONLY;
        break;
      case FileMode::write:
        mpi_mode = MPI_MODE_WRONLY | MPI_MODE_CREATE;
        MPI_File_delete(fname, MPI_INFO_NULL); // truncation
        break;
      case FileMode::append:
        mpi_mode = MPI_MODE_WRONLY | MPI_MODE_APPEND;
        break;
      default:
        return false;
    }

    int errcode = MPI_File_open(comm_, fname, mpi_mode, MPI_INFO_NULL, &fh_);
    if (errcode != MPI_SUCCESS) {
      char msg[MPI_MAX_ERROR_STRING];
      int resultlen;
      MPI_Error_string(errcode, msg, &resultlen);
      Kokkos::printf("%.*s\n", resultlen, msg);
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "File '" << fname << "' could not be opened"
                << std::endl;   // (before the abort, which ends the process)
      DeviceIdle();
      MPI_Abort(MPI_COMM_WORLD, 1);
      std::exit(EXIT_FAILURE);
    }
  } else {
    FILE* local_fh;
    if ((local_fh = std::fopen(fname, mode)) == nullptr) {
      perror("Error opening file");
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "File '" << fname << "' could not be opened"
                << std::endl;
      std::exit(EXIT_FAILURE);
    }
    fh_ = reinterpret_cast<IOWrapperFile>(local_fh);
  }
#else
  FILE* local_fh;
  if ((local_fh = std::fopen(fname, mode)) == nullptr) {
    perror("Error opening file");
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "File '" << fname << "' could not be opened"
              << std::endl;
    std::exit(EXIT_FAILURE);
  }
  fh_ = local_fh;
#endif

  pk_on_ = false;
  pk_single_ = single_file_per_rank;
  rd_ = -1;
  if (rw == FileMode::read) {
    PackOpen();
    if (!pk_on_) {
      // (direct where the file system has it: a page read back as it should be)
#ifdef O_DIRECT
      ReadBuf b;
      rd_ = ::open(fname, O_RDONLY | O_DIRECT);
      if (rd_ >= 0 && ReadPiece(b, 1, 0) == nullptr) {
        ::close(rd_);
        rd_ = -1;
      }
#endif
      if (rd_ < 0) rd_ = ::open(fname, O_RDONLY);
    }
  }
  return true;
}

//----------------------------------------------------------------------------------------
//! \fn int IOWrapper::Read_bytes(void *buf, IOWrapperSizeT size, IOWrapperSizeT cnt
//!                                  , bool single_file_per_rank)
//! \brief wrapper for {MPI_File_read} versus {std::fread}.  Returns number of byte-blocks
//! of given "size" actually read.

std::size_t IOWrapper::Read_bytes(void *buf, IOWrapperSizeT size, IOWrapperSizeT cnt,
                                  bool single_file_per_rank) {
#if MPI_PARALLEL_ENABLED
  if (!single_file_per_rank) {
    MPI_Status status;
    int errcode = MPI_File_read(fh_, buf, cnt*size, MPI_BYTE, &status);
    if (errcode != MPI_SUCCESS) {
      char msg[MPI_MAX_ERROR_STRING];
      int resultlen;
      MPI_Error_string(errcode, msg, &resultlen);
      Kokkos::printf("%.*s\n", resultlen, msg);
      return 0;
    }
    int nread;
    if (MPI_Get_count(&status,MPI_BYTE,&nread) == MPI_UNDEFINED) {return 0;}
    return nread/size;
  } else {
    return std::fread(buf, size, cnt, reinterpret_cast<FILE*>(fh_));
  }
#else
  return std::fread(buf, size, cnt, fh_);
#endif
}

//----------------------------------------------------------------------------------------
//! \fn int IOWrapper::Read_bytes_at(void *buf, IOWrapperSizeT size,
//!                                  IOWrapperSizeT cnt, IOWrapperSizeT offset,
//!                                  bool single_file_per_rank)
//! \brief wrapper for {MPI_File_read_at} versus {std::fseek+std::fread}
//! Returns number of byte-blocks of given "size" actually read.

std::size_t IOWrapper::Read_bytes_at(void *buf, IOWrapperSizeT size,
                                     IOWrapperSizeT cnt, IOWrapperSizeT offset,
                                     bool single_file_per_rank) {
  if (pk_on_) return PackRead(buf, cnt*size, offset)/size;
#if MPI_PARALLEL_ENABLED
  if (!single_file_per_rank) {
    MPI_Status status;
    int errcode = MPI_File_read_at(fh_, offset, buf, cnt*size, MPI_BYTE, &status);
    if (errcode != MPI_SUCCESS) {
      char msg[MPI_MAX_ERROR_STRING];
      int resultlen;
      MPI_Error_string(errcode, msg, &resultlen);
      Kokkos::printf("%.*s\n", resultlen, msg);
      return 0;
    }
    int nread;
    if (MPI_Get_count(&status,MPI_BYTE,&nread) == MPI_UNDEFINED) {return 0;}
    return nread/size;
  } else {
    std::fseek(reinterpret_cast<FILE*>(fh_), offset, SEEK_SET);
    return std::fread(buf, size, cnt, reinterpret_cast<FILE*>(fh_));
  }
#else
  std::fseek(fh_, offset, SEEK_SET);
  return std::fread(buf, size, cnt, fh_);
#endif
}

//----------------------------------------------------------------------------------------
//! \fn int IOWrapper::Read_bytes_at_all(void *buf, IOWrapperSizeT size,
//!                                      IOWrapperSizeT cnt, IOWrapperSizeT offset,
//!                                      bool single_file_per_rank)
//! \brief wrapper for {MPI_File_read_at_all} versus {std::fseek+std::fread}
//! Returns number of byte-blocks of given "size" actually read.

std::size_t IOWrapper::Read_bytes_at_all(void *buf, IOWrapperSizeT size,
                                         IOWrapperSizeT cnt, IOWrapperSizeT offset,
                                         bool single_file_per_rank) {
  if (pk_on_) return PackRead(buf, cnt*size, offset)/size;
#if MPI_PARALLEL_ENABLED
  if (!single_file_per_rank) {
    MPI_Status status;
    int errcode = (collective ? MPI_File_read_at_all : MPI_File_read_at)(fh_, offset, buf,
                                  cnt*size, MPI_BYTE, &status);
    if (errcode != MPI_SUCCESS) {
      char msg[MPI_MAX_ERROR_STRING];
      int resultlen;
      MPI_Error_string(errcode, msg, &resultlen);
      Kokkos::printf("%.*s\n", resultlen, msg);
      return 0;
    }
    int nread;
    if (MPI_Get_count(&status,MPI_BYTE,&nread) == MPI_UNDEFINED) {return 0;}
    return nread/size;
  } else {
    std::fseek(reinterpret_cast<FILE*>(fh_), offset, SEEK_SET);
    return std::fread(buf, size, cnt, reinterpret_cast<FILE*>(fh_));
  }
#else
  std::fseek(fh_, offset, SEEK_SET);
  return std::fread(buf, size, cnt, fh_);
#endif
}

//----------------------------------------------------------------------------------------
//! \fn int IOWrapper::Read_Reals(void *buf, IOWrapperSizeT cnt,
//!                               bool single_file_per_rank)
//! \brief wrapper for {MPI_File_read} versus {std::fread} for reading Athena Reals.
//! Returns number of Reals actually read.

std::size_t IOWrapper::Read_Reals(void *buf, IOWrapperSizeT cnt,
                                  bool single_file_per_rank) {
#if MPI_PARALLEL_ENABLED
  if (!single_file_per_rank) {
    MPI_Status status;
    int errcode = MPI_File_read(fh_, buf, cnt, MPI_ATHENA_REAL, &status);
    if (errcode != MPI_SUCCESS) {
      char msg[MPI_MAX_ERROR_STRING];
      int resultlen;
      MPI_Error_string(errcode, msg, &resultlen);
      Kokkos::printf("%.*s\n", resultlen, msg);
      return 0;
    }
    int nread;
    if (MPI_Get_count(&status,MPI_ATHENA_REAL,&nread) == MPI_UNDEFINED) {return 0;}
    return nread;
  } else {
    return std::fread(buf, sizeof(Real), cnt, reinterpret_cast<FILE*>(fh_));
  }
#else
  return std::fread(buf, sizeof(Real), cnt, fh_);
#endif
}

//----------------------------------------------------------------------------------------
//! \fn int IOWrapper::Read_Reals_at(void *buf, IOWrapperSizeT cnt,
//!                                  IOWrapperSizeT offset, bool single_file_per_rank)
//! \brief wrapper for {MPI_File_read_at} versus {std::fseek+std::fread} for reading
//!  Athena Reals in parallel.  Returns number of Reals actually read.

std::size_t IOWrapper::Read_Reals_at(void *buf, IOWrapperSizeT cnt,
                                     IOWrapperSizeT offset, bool single_file_per_rank) {
  if (pk_on_) return PackRead(buf, cnt*sizeof(Real), offset)/sizeof(Real);
  if (rd_ >= 0 && cnt*sizeof(Real) > kReadPiece) {
    return ReadMany(buf, cnt*sizeof(Real), offset) ? cnt : 0;
  }
#if MPI_PARALLEL_ENABLED
  if (!single_file_per_rank) {
    MPI_Status status;
    int errcode = MPI_File_read_at(fh_, offset, buf, cnt, MPI_ATHENA_REAL, &status);
    if (errcode != MPI_SUCCESS) {
      char msg[MPI_MAX_ERROR_STRING];
      int resultlen;
      MPI_Error_string(errcode, msg, &resultlen);
      Kokkos::printf("%.*s\n", resultlen, msg);
      return 0;
    }
    int nread;
    if (MPI_Get_count(&status,MPI_ATHENA_REAL,&nread) == MPI_UNDEFINED) {return 0;}
    return nread;
  } else {
    std::fseek(reinterpret_cast<FILE*>(fh_), offset, SEEK_SET);
    return std::fread(buf, sizeof(Real), cnt, reinterpret_cast<FILE*>(fh_));
  }
#else
  std::fseek(fh_, offset, SEEK_SET);
  return std::fread(buf, sizeof(Real), cnt, fh_);
#endif
}

//----------------------------------------------------------------------------------------
//! \fn int IOWrapper::Read_Reals_at_all(void *buf, IOWrapperSizeT cnt,
//!                                      IOWrapperSizeT offset, bool single_file_per_rank)
//! \brief wrapper for {MPI_File_read_at_all} versus {std::fseek+std::fread} for reading
//!  Athena Reals in parallel.  Returns number of Reals actually read.

std::size_t IOWrapper::Read_Reals_at_all(void *buf, IOWrapperSizeT cnt,
                                         IOWrapperSizeT offset,
                                         bool single_file_per_rank) {
  if (pk_on_) return PackRead(buf, cnt*sizeof(Real), offset)/sizeof(Real);
  if (!collective && rd_ >= 0 && cnt*sizeof(Real) > kReadPiece) {
    return ReadMany(buf, cnt*sizeof(Real), offset) ? cnt : 0;
  }
#if MPI_PARALLEL_ENABLED
  if (!single_file_per_rank) {
    MPI_Status status;
    int errcode = (collective ? MPI_File_read_at_all : MPI_File_read_at)(fh_, offset, buf,
                                  cnt, MPI_ATHENA_REAL, &status);
    if (errcode != MPI_SUCCESS) {
      char msg[MPI_MAX_ERROR_STRING];
      int resultlen;
      MPI_Error_string(errcode, msg, &resultlen);
      Kokkos::printf("%.*s\n", resultlen, msg);
      return 0;
    }
    int nread;
    if (MPI_Get_count(&status,MPI_ATHENA_REAL,&nread) == MPI_UNDEFINED) {return 0;}
    return nread;
  } else {
    std::fseek(reinterpret_cast<FILE*>(fh_), offset, SEEK_SET);
    return std::fread(buf, sizeof(Real), cnt, reinterpret_cast<FILE*>(fh_));
  }
#else
  std::fseek(fh_, offset, SEEK_SET);
  return std::fread(buf, sizeof(Real), cnt, fh_);
#endif
}

// a failed write or close of an output file stops the run (rule 12: a run must not go
// on without the restart files it believes it wrote, e.g. at a full quota)
static void IoWriteFatal(const char *what) {
  std::cout << "### FATAL ERROR in " << __FILE__ << ": " << what << " failed (disk full "
            << "or quota?)" << std::endl;
  DeviceIdle();
#if MPI_PARALLEL_ENABLED
  MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
#endif
  std::exit(EXIT_FAILURE);
}

//----------------------------------------------------------------------------------------
//! \fn int IOWrapper::Write_any_type()
//! \brief wrapper for {MPI_File_write} versus {std::fwrite} for writing any type of
//! data, specified by the mpitype argument. Returns number of data elements of given
//! "type" actually written.

std::size_t IOWrapper::Write_any_type(const void *buf, IOWrapperSizeT cnt,
                                      std::string datatype, bool single_file_per_rank) {
#if MPI_PARALLEL_ENABLED
  if (single_file_per_rank) {
    // Use standard C file handling
    std::size_t datasize;
    if (datatype == "byte") {
      datasize = sizeof(char);
    } else if (datatype == "int") {
      datasize = sizeof(int);
    } else if (datatype == "float") {
      datasize = sizeof(float);
    } else if (datatype == "double") {
      datasize = sizeof(double);
    } else if (datatype == "Real") {
      datasize = sizeof(Real);
    } else {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "Unrecognized datatype '" << datatype << "'" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    std::size_t written = std::fwrite(buf, datasize, cnt, reinterpret_cast<FILE*>(fh_));
    if (written != cnt) {
      std::cerr << "Error writing data. Expected to write " << cnt
                << " elements, but wrote " << written << std::endl;
      IoWriteFatal("a short write");
    }
    return written;
  } else {
    // set appropriate MPI_Datatype
    MPI_Datatype mpitype;
    if (datatype.compare("byte") == 0) {
      mpitype = MPI_BYTE;
    } else if (datatype.compare("int") == 0) {
      mpitype = MPI_INT;
    } else if (datatype.compare("float") == 0) {
      mpitype = MPI_FLOAT;
    } else if (datatype.compare("double") == 0) {
      mpitype = MPI_DOUBLE;
    } else if (datatype.compare("Real") == 0) {
      mpitype = MPI_ATHENA_REAL;
    } else {
      DeviceIdle();
      MPI_Abort(MPI_COMM_WORLD, 1);
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "Unrecognized datatype '" << datatype << "'" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    // Now write data using MPI-IO
    MPI_Status status;
    int errcode = MPI_File_write(fh_, buf, cnt, mpitype, &status);
    if (errcode != MPI_SUCCESS) {
      char msg[MPI_MAX_ERROR_STRING];
      int resultlen;
      MPI_Error_string(errcode, msg, &resultlen);
      Kokkos::printf("%.*s\n", resultlen, msg);
      IoWriteFatal("MPI_File_write");
    }
    int nwrite;
    if (MPI_Get_count(&status, mpitype, &nwrite) == MPI_UNDEFINED) {return 0;}
    if (static_cast<IOWrapperSizeT>(nwrite) != cnt) IoWriteFatal("a short write");
    return nwrite;
  }
#else
  // set appropriate datasize
  std::size_t datasize;
  if (datatype.compare("byte") == 0) {
    datasize = sizeof(char);
  } else if (datatype.compare("int") == 0) {
    datasize = sizeof(int);
  } else if (datatype.compare("float") == 0) {
    datasize = sizeof(float);
  } else if (datatype.compare("double") == 0) {
    datasize = sizeof(double);
  } else if (datatype.compare("Real") == 0) {
    datasize = sizeof(Real);
  } else {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "Unrecognized datatype '" << datatype << "'" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  // Write data using standard C functions
  std::size_t written = std::fwrite(buf, datasize, cnt, fh_);
  if (written != cnt) {
    std::cerr << "Error writing data. Expected to write " << cnt
              << " elements, but wrote " << written << std::endl;
      IoWriteFatal("a short write");
  }
  return written;
#endif
}

//----------------------------------------------------------------------------------------
//! \fn int IOWrapper::Write_any_type_at()
//! \brief wrapper for {MPI_File_write_at} versus {std::fseek+std::fwrite} for writing any
//! type of data, specified by the datatype argument. Returns number of data elements of
//! given "type" actually written.

std::size_t IOWrapper::Write_any_type_at(const void *buf, IOWrapperSizeT cnt,
                                         IOWrapperSizeT offset, std::string datatype,
                                         bool single_file_per_rank) {
  if (pk_on_) return PackAddTyped(buf, cnt, offset, datatype);
#if MPI_PARALLEL_ENABLED
  if (single_file_per_rank) {
    // set appropriate datasize
    std::size_t datasize;
    if (datatype.compare("byte") == 0) {
      datasize = sizeof(char);
    } else if (datatype.compare("int") == 0) {
      datasize = sizeof(int);
    } else if (datatype.compare("float") == 0) {
      datasize = sizeof(float);
    } else if (datatype.compare("double") == 0) {
      datasize = sizeof(double);
    } else if (datatype.compare("Real") == 0) {
      datasize = sizeof(Real);
    } else {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "Unrecognized datatype '" << datatype << "'" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    // Write data using standard C functions
    std::fseek(reinterpret_cast<FILE*>(fh_), offset, SEEK_SET);
    std::size_t written = std::fwrite(buf, datasize, cnt, reinterpret_cast<FILE*>(fh_));
    if (written != cnt) {
      std::cerr << "Error writing data. Expected to write " << cnt
                << " elements, but wrote " << written << std::endl;
      IoWriteFatal("a short write");
    }
    return written;
  } else {
    // set appropriate MPI_Datatype
    MPI_Datatype mpitype;
    if (datatype.compare("byte") == 0) {
      mpitype = MPI_BYTE;
    } else if (datatype.compare("int") == 0) {
      mpitype = MPI_INT;
    } else if (datatype.compare("float") == 0) {
      mpitype = MPI_FLOAT;
    } else if (datatype.compare("double") == 0) {
      mpitype = MPI_DOUBLE;
    } else if (datatype.compare("Real") == 0) {
      mpitype = MPI_ATHENA_REAL;
    } else {
      DeviceIdle();
      MPI_Abort(MPI_COMM_WORLD, 1);
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "Unrecognized datatype '" << datatype << "'" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    // Now write data using MPI-IO
    MPI_Status status;
    int errcode = MPI_File_write_at(fh_, offset, buf, cnt, mpitype, &status);
    if (errcode != MPI_SUCCESS) {
      char msg[MPI_MAX_ERROR_STRING];
      int resultlen;
      MPI_Error_string(errcode, msg, &resultlen);
      Kokkos::printf("%.*s\n", resultlen, msg);
      IoWriteFatal("MPI_File_write");
    }
    int nwrite;
    if (MPI_Get_count(&status, mpitype, &nwrite) == MPI_UNDEFINED) {return 0;}
    if (static_cast<IOWrapperSizeT>(nwrite) != cnt) IoWriteFatal("a short write");
    return nwrite;
  }
#else
  // set appropriate datasize
  std::size_t datasize;
  if (datatype.compare("byte") == 0) {
    datasize = sizeof(char);
  } else if (datatype.compare("int") == 0) {
    datasize = sizeof(int);
  } else if (datatype.compare("float") == 0) {
    datasize = sizeof(float);
  } else if (datatype.compare("double") == 0) {
    datasize = sizeof(double);
  } else if (datatype.compare("Real") == 0) {
    datasize = sizeof(Real);
  } else {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "Unrecognized datatype '" << datatype << "'" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  // Write data using standard C functions
  std::fseek(fh_, offset, SEEK_SET);
  std::size_t written = std::fwrite(buf, datasize, cnt, fh_);
  if (written != cnt) {
    std::cerr << "Error writing data. Expected to write " << cnt
              << " elements, but wrote " << written << std::endl;
      IoWriteFatal("a short write");
  }
  return written;
#endif
}

//----------------------------------------------------------------------------------------
//! \fn int IOWrapper::Write_any_type_at_all()
//! \brief wrapper for {MPI_File_write_at_all} versus {std::fseek+std::fwrite} for writing
//! any type of data, specified by the datatype argument.
//! Returns number of data elements of given "type" actually written.

std::size_t IOWrapper::Write_any_type_at_all(const void *buf, IOWrapperSizeT cnt,
                                            IOWrapperSizeT offset, std::string datatype,
                                            bool single_file_per_rank) {
  if (pk_on_) return PackAddTyped(buf, cnt, offset, datatype);
#if MPI_PARALLEL_ENABLED
  if (single_file_per_rank) {
    // set appropriate datasize
    std::size_t datasize;
    if (datatype.compare("byte") == 0) {
      datasize = sizeof(char);
    } else if (datatype.compare("int") == 0) {
      datasize = sizeof(int);
    } else if (datatype.compare("float") == 0) {
      datasize = sizeof(float);
    } else if (datatype.compare("double") == 0) {
      datasize = sizeof(double);
    } else if (datatype.compare("Real") == 0) {
      datasize = sizeof(Real);
    } else {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "Unrecognized datatype '" << datatype << "'" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    // Write data using standard C functions
    std::fseek(reinterpret_cast<FILE*>(fh_), offset, SEEK_SET);
    std::size_t written = std::fwrite(buf, datasize, cnt, reinterpret_cast<FILE*>(fh_));
    if (written != cnt) {
      std::cerr << "Error writing data. Expected to write " << cnt
                << " elements, but wrote " << written << std::endl;
      IoWriteFatal("a short write");
    }
    return written;
  } else {
    // set appropriate MPI_Datatype
    MPI_Datatype mpitype;
    if (datatype.compare("byte") == 0) {
      mpitype = MPI_BYTE;
    } else if (datatype.compare("int") == 0) {
      mpitype = MPI_INT;
    } else if (datatype.compare("float") == 0) {
      mpitype = MPI_FLOAT;
    } else if (datatype.compare("double") == 0) {
      mpitype = MPI_DOUBLE;
    } else if (datatype.compare("Real") == 0) {
      mpitype = MPI_ATHENA_REAL;
    } else {
      DeviceIdle();
      MPI_Abort(MPI_COMM_WORLD, 1);
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "Unrecognized datatype '" << datatype << "'" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    // Now write data using MPI-IO
    MPI_Status status;
    int errcode = (collective ? MPI_File_write_at_all : MPI_File_write_at)(
                                  fh_, offset, buf, cnt, mpitype, &status);
    if (errcode != MPI_SUCCESS) {
      char msg[MPI_MAX_ERROR_STRING];
      int resultlen;
      MPI_Error_string(errcode, msg, &resultlen);
      Kokkos::printf("%.*s\n", resultlen, msg);
      IoWriteFatal("MPI_File_write");
    }
    int nwrite;
    if (MPI_Get_count(&status,mpitype,&nwrite) == MPI_UNDEFINED) {return 0;}
    if (static_cast<IOWrapperSizeT>(nwrite) != cnt) IoWriteFatal("a short write");
    return nwrite;
  }
#else
  // set appropriate datasize
  std::size_t datasize;
  if (datatype.compare("byte") == 0) {
    datasize = sizeof(char);
  } else if (datatype.compare("int") == 0) {
    datasize = sizeof(int);
  } else if (datatype.compare("float") == 0) {
    datasize = sizeof(float);
  } else if (datatype.compare("double") == 0) {
    datasize = sizeof(double);
  } else if (datatype.compare("Real") == 0) {
    datasize = sizeof(Real);
  } else {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "Unrecognized datatype '" << datatype << "'" << std::endl;
    std::exit(EXIT_FAILURE);
  }
  // Write data using standard C functions
  std::fseek(fh_, offset, SEEK_SET);
  std::size_t written = std::fwrite(buf, datasize, cnt, fh_);
  if (written != cnt) {
    std::cerr << "Error writing data. Expected to write " << cnt
              << " elements, but wrote " << written << std::endl;
      IoWriteFatal("a short write");
  }
  return written;
#endif
}

//----------------------------------------------------------------------------------------
//! \fn void IOWrapper::Close(bool single_file_per_rank)
//  \brief wrapper for {MPI_File_close} versus {std::fclose}

int IOWrapper::Close(bool single_file_per_rank) {
  if (pk_on_) PackClose();
  if (rd_ >= 0) ::close(rd_);
  rd_ = -1;
#if MPI_PARALLEL_ENABLED
  const int rc = !single_file_per_rank ? MPI_File_close(&fh_)
                 : std::fclose(reinterpret_cast<FILE*>(fh_));
#else
  const int rc = std::fclose(fh_);
#endif
  if (rc != 0) IoWriteFatal("closing a file");   // (MPI_SUCCESS = 0; fclose: EOF)
  return rc;
}

//----------------------------------------------------------------------------------------
//! \fn int IOWrapper::Seek(IOWrapperSizeT offset, bool single_file_per_rank)
//  \brief wrapper for {MPI_File_seek} versus {std::fseek}

int IOWrapper::Seek(IOWrapperSizeT offset, bool single_file_per_rank) {
#if MPI_PARALLEL_ENABLED
  if (!single_file_per_rank) {
    return MPI_File_seek(fh_, offset, MPI_SEEK_SET);
  } else {
    return std::fseek(reinterpret_cast<FILE*>(fh_), offset, SEEK_SET);
  }
#else
  return std::fseek(fh_, offset, SEEK_SET);
#endif
}

//----------------------------------------------------------------------------------------
//! \fn IOWrapperSizeT IOWrapper::GetPosition(bool single_file_per_rank)
//  \brief wrapper for {MPI_File_get_position} versus {ftell}

IOWrapperSizeT IOWrapper::GetPosition(bool single_file_per_rank) {
#if MPI_PARALLEL_ENABLED
  if (!single_file_per_rank) {
    MPI_Offset position;
    MPI_File_get_position(fh_, &position);
    return position;
  } else {
    int64_t pos = ftell(reinterpret_cast<FILE*>(fh_));
    return pos;
  }
#else
  int64_t pos = ftell(fh_);
  return pos;
#endif
}

//----------------------------------------------------------------------------------------
// packed files: see io_wrapper.hpp and slab_codec.hpp

namespace {
constexpr char kPackMagic[8] = {'A', 'K', 'P', 'A', 'C', 'K', '0', '1'};
struct PackTrailer {IOWrapperSizeT index, count, sum; char magic[8];};

void PackFatal(const char *what) {
  std::cout << "### FATAL ERROR in " << __FILE__ << ": packed file: " << what
            << std::endl;
  DeviceIdle();
#if MPI_PARALLEL_ENABLED
  MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
#endif
  std::exit(EXIT_FAILURE);
}

// the cores this rank may use for packing: its affinity mask, shared by the ranks of the
// node where it spans more than the rank's part
int PackThreads() {
  static int n = 0;
  if (n > 0) return n;
  int nc = std::max(1U, std::thread::hardware_concurrency()), nr = 1;
#ifdef __linux__
  cpu_set_t cs;
  if (sched_getaffinity(0, sizeof(cs), &cs) == 0) nc = std::max(CPU_COUNT(&cs), 1);
#endif
#if MPI_PARALLEL_ENABLED
  MPI_Comm c;
  MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &c);
  MPI_Comm_size(c, &nr);
  MPI_Comm_free(&c);
  const int nh = std::max(1U, std::thread::hardware_concurrency());
  nc = std::min(nc, std::max(nh/nr, 1));
#endif
  n = std::min(nc, 16);
  return n;
}

template <typename F> void PackFor(const std::size_t n, const int nth, const F &f) {
  std::atomic<std::size_t> next(0);
  auto run = [&]() {for (std::size_t q = next++; q < n; q = next++) f(q);};
  std::vector<std::thread> th;
  for (int t = 1; t < nth && t < static_cast<int>(n); ++t) th.emplace_back(run);
  run();
  for (auto &t : th) t.join();
}
}  // namespace

void IOWrapper::ReadFor(const std::size_t n, const bool thr,
                        const std::function<void(std::size_t)> &f) {
  PackFor(n, thr ? kReadThreads : 1, f);
}

const char *IOWrapper::ReadPiece(ReadBuf &b, const IOWrapperSizeT n,
                                 const IOWrapperSizeT offset) {
  // (a direct read's: its start, size and memory.  A node's own pages: 64 kB on some)
  static const IOWrapperSizeT al = std::max<IOWrapperSizeT>(4096, ::sysconf(_SC_PAGESIZE));
  const IOWrapperSizeT lo = pk_on_ ? offset : offset/al*al;
  const IOWrapperSizeT sz = (offset - lo + n + al - 1)/al*al;
  if (b.n < sz) {
    std::free(b.p);
    b.p = static_cast<char *>(std::aligned_alloc(al, sz));
    b.n = (b.p == nullptr) ? 0 : sz;
    if (b.p == nullptr) return nullptr;
  }
  if (pk_on_) return (PackRead(b.p, n, offset) == n) ? b.p : nullptr;
  for (IOWrapperSizeT got = 0; got < offset - lo + n;) {
    const ssize_t r = ::pread(rd_, b.p + got, sz - got, lo + got);
    if (r < 0 && errno == EINTR) continue;
    if (r <= 0) return nullptr;
    // (a short read goes on from a full page)
    const IOWrapperSizeT g = got + r;
    if (g >= offset - lo + n) break;
    if (g/al*al == got) return nullptr;
    got = g/al*al;
  }
  return b.p + (offset - lo);
}

// (requests of kReadPiece: far below the 2^31 bytes one read may ask for)
bool IOWrapper::ReadMany(void *buf, const IOWrapperSizeT n, const IOWrapperSizeT offset) {
  std::atomic<bool> ok(true);
  ReadFor((n + kReadPiece - 1)/kReadPiece, true, [&](const std::size_t q) {
    thread_local ReadBuf b;
    const IOWrapperSizeT a = q*kReadPiece, c = std::min(n - a, kReadPiece);
    const char *p = ReadPiece(b, c, offset + a);
    if (p == nullptr) {
      ok = false;
    } else {
      std::memcpy(static_cast<char *>(buf) + a, p, c);
    }
  });
  return ok;
}

void IOWrapper::PackBegin(IOWrapperSizeT header, bool single_file_per_rank) {
  pk_on_ = true;
  pk_single_ = single_file_per_rank;
  pk_pos_ = header;
  pk_job_.clear();
  pk_ent_.clear();
  pk_held_.clear();
  pk_heldn_ = 0;
  PackThreads();   // (its first call is collective)
}

// blocks of about 4 MiB: whole (n2, n1) planes
void IOWrapper::PackAdd(const void *buf, int esize, IOWrapperSizeT n1, IOWrapperSizeT n2,
                        IOWrapperSizeT n3, IOWrapperSizeT offset) {
  const IOWrapperSizeT pl = n1*n2*esize;
  if (pl*n3 == 0) return;
  const IOWrapperSizeT nk = std::max<IOWrapperSizeT>((IOWrapperSizeT{1} << 22)/pl, 1);
  for (IOWrapperSizeT k = 0; k < n3; k += nk) {
    pk_job_.push_back({static_cast<const char *>(buf) + k*pl, esize, n1, n2,
                       std::min(nk, n3 - k), offset + k*pl});
  }
}

std::size_t IOWrapper::PackAddTyped(const void *buf, IOWrapperSizeT cnt,
                                    IOWrapperSizeT offset, const std::string &datatype) {
  const int es = (datatype == "byte") ? 1 : (datatype == "double") ? sizeof(double) :
                 (datatype == "Real") ? sizeof(Real) : sizeof(float);
  IOWrapperSizeT n1 = pk_n_[0], n2 = pk_n_[1], n3 = pk_n_[2];
  if (es == 1 || n1*n2*n3 == 0 || cnt % (n1*n2*n3) != 0) {
    n1 = cnt;
    n2 = n3 = 1;
  }
  const IOWrapperSizeT nc = n1*n2*n3;
  for (IOWrapperSizeT q = 0; nc > 0 && q < cnt; q += nc) {
    PackAdd(static_cast<const char *>(buf) + q*es, es, n1, n2, n3, offset + q*es);
  }
  return cnt;
}

bool IOWrapper::PackRaw(char *p, IOWrapperSizeT n, IOWrapperSizeT offset,
                        const bool write) {
  for (IOWrapperSizeT q = 0; q < n; q += (IOWrapperSizeT{1} << 30)) {
    const IOWrapperSizeT c = std::min(n - q, IOWrapperSizeT{1} << 30);
#if MPI_PARALLEL_ENABLED
    if (!pk_single_) {
      MPI_Status st;
      int nb = 0;
      const int rc = write ? MPI_File_write_at(fh_, offset + q, p + q, c, MPI_BYTE, &st) :
                             MPI_File_read_at(fh_, offset + q, p + q, c, MPI_BYTE, &st);
      if (rc != MPI_SUCCESS || MPI_Get_count(&st, MPI_BYTE, &nb) != MPI_SUCCESS ||
          static_cast<IOWrapperSizeT>(nb) != c) return false;
      continue;
    }
#endif
    FILE *f = reinterpret_cast<FILE *>(fh_);
    if (std::fseek(f, offset + q, SEEK_SET) != 0 ||
        (write ? std::fwrite(p + q, 1, c, f) : std::fread(p + q, 1, c, f)) != c) {
      return false;
    }
  }
  return true;
}

void IOWrapper::PackWrite(const char *p, IOWrapperSizeT n, IOWrapperSizeT offset) {
  if (!PackRaw(const_cast<char *>(p), n, offset, true)) IoWriteFatal("a packed write");
}

void IOWrapper::PackFlush() {
  if (!pk_on_) return;
  const std::size_t nj = pk_job_.size();
  IOWrapperSizeT raw = 0;
  for (const auto &b : pk_job_) raw += b.es*b.n1*b.n2*b.n3;
  const int nth = (raw > (IOWrapperSizeT{1} << 20)) ? PackThreads() : 1;
  std::vector<std::vector<char>> o(nj);
  PackFor(nj, nth, [&](const std::size_t q) {
    const auto &b = pk_job_[q];
    slab_codec::Encode(b.p, b.es, b.n1, b.n2, b.n3, o[q]);
    o[q].shrink_to_fit();
  });
  for (std::size_t q = 0; q < nj; ++q) {   // (held: PackSpill gives the file offset)
    const auto &b = pk_job_[q];
    pk_ent_.push_back({b.at, b.es*b.n1*b.n2*b.n3, 0, o[q].size()});
    pk_heldn_ += o[q].size();
    pk_held_.push_back(std::move(o[q]));
  }
  pk_job_.clear();
  PackSpill(IOWrapperSizeT{1} << 29);
}

// the held blocks go out together, each rank's in one piece behind the last one's, once
// a rank holds more than `most` bytes: few large writes (many small ones by all ranks
// next to each other stall on file locks)
void IOWrapper::PackSpill(const IOWrapperSizeT most) {
  IOWrapperSizeT big = pk_heldn_, tot = pk_heldn_, at = pk_pos_;
#if MPI_PARALLEL_ENABLED
  if (!pk_single_) {
    MPI_Allreduce(MPI_IN_PLACE, &big, 1, MPI_UINT64_T, MPI_MAX, comm_);
  }
#endif
  if (big <= most) return;
#if MPI_PARALLEL_ENABLED
  if (!pk_single_) {
    int rank;
    MPI_Comm_rank(comm_, &rank);
    IOWrapperSizeT mine = pk_heldn_, before = 0;
    MPI_Exscan(&mine, &before, 1, MPI_UINT64_T, MPI_SUM, comm_);
    if (rank > 0) at += before;
    MPI_Allreduce(&mine, &tot, 1, MPI_UINT64_T, MPI_SUM, comm_);
  }
#endif
  const std::size_t nh = pk_held_.size(), e0 = pk_ent_.size() - nh;
  std::vector<IOWrapperSizeT> a(nh + 1, 0);
  for (std::size_t q = 0; q < nh; ++q) {
    a[q+1] = a[q] + pk_held_[q].size();
    pk_ent_[e0 + q].fat = at + a[q];
  }
  std::unique_ptr<char[]> buf(new char[a[nh] + 1]);
  PackFor(nh, (a[nh] > (IOWrapperSizeT{1} << 20)) ? PackThreads() : 1,
          [&](const std::size_t q) {
    std::memcpy(buf.get() + a[q], pk_held_[q].data(), pk_held_[q].size());
    std::vector<char>().swap(pk_held_[q]);
  });
  PackWrite(buf.get(), a[nh], at);
  pk_held_.clear();
  pk_heldn_ = 0;
  pk_pos_ += tot;
}

// (a writer's Close: the rest, the index, the trailer)
void IOWrapper::PackClose() {
  if (pk_n_[0] < 0) {   // (a reader's)
    pk_on_ = false;
    pk_n_[0] = 0;
    pk_ent_.clear();
    return;
  }
  PackFlush();
  PackSpill(0);
  std::vector<PackEnt> all = pk_ent_;
  int rank = 0;
#if MPI_PARALLEL_ENABLED
  if (!pk_single_) {
    int nr;
    MPI_Comm_rank(comm_, &rank);
    MPI_Comm_size(comm_, &nr);
    int mine = static_cast<int>(pk_ent_.size()*4);
    std::vector<int> c(nr), d(nr + 1, 0);
    MPI_Gather(&mine, 1, MPI_INT, c.data(), 1, MPI_INT, 0, comm_);
    for (int r = 0; r < nr; ++r) d[r+1] = d[r] + c[r];
    if (rank == 0) all.resize(d[nr]/4);
    MPI_Gatherv(pk_ent_.data(), mine, MPI_UINT64_T, all.data(), c.data(), d.data(),
                MPI_UINT64_T, 0, comm_);
  }
#endif
  if (rank == 0) {
    std::sort(all.begin(), all.end(),
              [](const PackEnt &a, const PackEnt &b) {return a.at < b.at;});
    const IOWrapperSizeT nb = all.size()*sizeof(PackEnt);
    const char *p = reinterpret_cast<const char *>(all.data());
    PackTrailer t = {pk_pos_, all.size(), slab_codec::Checksum(p, nb), {0} };
    std::memcpy(t.magic, kPackMagic, sizeof(kPackMagic));
    PackWrite(p, nb, pk_pos_);
    PackWrite(reinterpret_cast<const char *>(&t), sizeof(t), pk_pos_ + nb);
  }
  pk_on_ = false;
  pk_ent_.clear();
}

void IOWrapper::PackOpen() {
  PackTrailer t = {0, 0, 0, {0} };
  int rank = 0, ok = 0;
#if MPI_PARALLEL_ENABLED
  if (!pk_single_) MPI_Comm_rank(comm_, &rank);
#endif
  if (rank == 0) {
    IOWrapperSizeT fs = 0;
#if MPI_PARALLEL_ENABLED
    if (!pk_single_) {
      MPI_Offset s = 0;
      MPI_File_get_size(fh_, &s);
      fs = s;
    }
#endif
    if (fs == 0) {
      FILE *f = reinterpret_cast<FILE *>(fh_);
      bool sd = true;
#if MPI_PARALLEL_ENABLED
      sd = pk_single_;
#endif
      if (sd && std::fseek(f, 0, SEEK_END) == 0) fs = std::ftell(f);
    }
    if (fs > sizeof(t) && PackRaw(reinterpret_cast<char *>(&t), sizeof(t),
                                  fs - sizeof(t), false) &&
        std::memcmp(t.magic, kPackMagic, sizeof(kPackMagic)) == 0) {
      ok = 1;
      const IOWrapperSizeT nb = t.count*sizeof(PackEnt);
      if (t.index + nb + sizeof(t) != fs) PackFatal("the index is damaged");
      pk_ent_.resize(t.count);
      char *p = reinterpret_cast<char *>(pk_ent_.data());
      if (!PackRaw(p, nb, t.index, false) || slab_codec::Checksum(p, nb) != t.sum) {
        PackFatal("the index is damaged");
      }
    }
    bool sd = true;
#if MPI_PARALLEL_ENABLED
    sd = pk_single_;
#endif
    if (sd) std::fseek(reinterpret_cast<FILE *>(fh_), 0, SEEK_SET);
  }
#if MPI_PARALLEL_ENABLED
  if (!pk_single_) {
    MPI_Bcast(&ok, 1, MPI_INT, 0, comm_);
    if (ok == 1) {
      MPI_Bcast(&t, sizeof(t), MPI_BYTE, 0, comm_);
      pk_ent_.resize(t.count);
      MPI_Bcast(pk_ent_.data(), static_cast<int>(4*t.count), MPI_UINT64_T, 0, comm_);
    }
  }
#endif
  if (ok == 0) return;
  pk_on_ = true;
  pk_n_[0] = -1;   // (reading)
  PackThreads();   // (its first call is collective)
}

std::size_t IOWrapper::PackRead(void *buf, IOWrapperSizeT n, IOWrapperSizeT offset) {
  char *dst = static_cast<char *>(buf);
  if (n == 0) return 0;
  std::memset(dst, 0, n);
  auto it = std::upper_bound(pk_ent_.begin(), pk_ent_.end(), offset,
      [](const IOWrapperSizeT v, const PackEnt &e) {return v < e.at + e.n;});
  while (it != pk_ent_.end() && it->at < offset + n) {
    // a run of blocks one behind the other in the file, up to 256 MiB, in one read
    auto e = it;
    IOWrapperSizeT nb = 0;
    while (e != pk_ent_.end() && e->at < offset + n && e->fat == it->fat + nb &&
           (nb == 0 || nb + e->fn <= (IOWrapperSizeT{1} << 28))) {
      nb += e->fn;
      ++e;
    }
    std::unique_ptr<char[]> f(new char[nb]);
    if (!PackRaw(f.get(), nb, it->fat, false)) return 0;
    std::atomic<int> bad(0);
    const PackEnt *b = &(*it);
    PackFor(e - it, (nb > (IOWrapperSizeT{1} << 20)) ? PackThreads() : 1,
            [&](const std::size_t q) {
      const PackEnt &x = b[q];
      const char *p = f.get() + (x.fat - b[0].fat);
      if (x.at >= offset && x.at + x.n <= offset + n) {
        if (!slab_codec::Decode(p, x.fn, dst + (x.at - offset), x.n)) ++bad;
        return;
      }
      std::vector<char> t(x.n);
      if (!slab_codec::Decode(p, x.fn, t.data(), x.n)) {
        ++bad;
        return;
      }
      const IOWrapperSizeT lo = std::max(x.at, offset);
      const IOWrapperSizeT hi = std::min(x.at + x.n, offset + n);
      std::memcpy(dst + (lo - offset), t.data() + (lo - x.at), hi - lo);
    });
    if (bad > 0) PackFatal("a block is damaged (checksum)");
    it = e;
  }
  return n;
}
