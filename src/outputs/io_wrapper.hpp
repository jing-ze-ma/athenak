#ifndef OUTPUTS_IO_WRAPPER_HPP_
#define OUTPUTS_IO_WRAPPER_HPP_
//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file io_wrapper.hpp
//  \brief defines a set of small wrapper functions for MPI versus serial outputs.

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <string>
#include <vector>
#include "athena.hpp"

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
using  IOWrapperFile = MPI_File;
#else
using  IOWrapperFile = FILE*;
#endif

using IOWrapperSizeT = std::uint64_t;

class IOWrapper {
 public:
  // <job>/mpiio_collective: the *_at_all calls as MPI collectives (true) or as
  // independent MPI_File_*_at of the same bytes (false, default: each rank's range is
  // contiguous)
  static bool collective;
#if MPI_PARALLEL_ENABLED
  IOWrapper() : fh_(nullptr), comm_(MPI_COMM_WORLD) {}
  void SetCommunicator(MPI_Comm scomm) { comm_=scomm;}
#else
  IOWrapper() : fh_(nullptr) {}
#endif
  ~IOWrapper() {}
  // nested type definition of strongly typed/scoped enum in class definition
  enum class FileMode {read, write, append};

  // wrapper functions for basic I/O tasks
  int Open(const char* fname, FileMode rw, bool single_file_per_rank = false);
  std::size_t Read_bytes(void *buf, IOWrapperSizeT size, IOWrapperSizeT count,
                         bool single_file_per_rank = false);
  std::size_t Read_bytes_at(void *buf, IOWrapperSizeT size, IOWrapperSizeT count,
                            IOWrapperSizeT offset, bool single_file_per_rank = false);
  std::size_t Read_bytes_at_all(void *buf, IOWrapperSizeT size, IOWrapperSizeT count,
                                IOWrapperSizeT offset, bool single_file_per_rank = false);
  std::size_t Write_any_type(const void *buf, IOWrapperSizeT count, std::string type,
                             bool single_file_per_rank = false);
  std::size_t Write_any_type_at(const void *buf, IOWrapperSizeT cnt,IOWrapperSizeT offset,
                                std::string datatype, bool single_file_per_rank = false);
  std::size_t Write_any_type_at_all(const void *buf, IOWrapperSizeT cnt,
                                    IOWrapperSizeT offset, std::string datatype,
                                    bool single_file_per_rank = false);
  std::size_t Read_Reals(void *buf, IOWrapperSizeT count,
                         bool single_file_per_rank = false);
  std::size_t Read_Reals_at(void *buf, IOWrapperSizeT count, IOWrapperSizeT offset,
                            bool single_file_per_rank = false);
  std::size_t Read_Reals_at_all(void *buf, IOWrapperSizeT count, IOWrapperSizeT offset,
                                bool single_file_per_rank = false);
  // n bytes at the plain file's offset, for many threads at once: the pointer to them in
  // b (valid until b's next use), nullptr: not all there.  Of an open plain file
  // (Threaded) read past the host's page cache, whose copy costs more than the network
  struct ReadBuf {
    char *p = nullptr;
    std::size_t n = 0;
    ReadBuf() = default;
    ReadBuf(const ReadBuf &) = delete;
    ReadBuf &operator=(const ReadBuf &) = delete;
    ~ReadBuf() {std::free(p);}
  };
  const char *ReadPiece(ReadBuf &b, IOWrapperSizeT n, IOWrapperSizeT offset);
  bool Threaded() const {return rd_ >= 0;}
  // f(0) .. f(n - 1), each once, on kReadThreads threads (thr false: on this one)
  static constexpr int kReadThreads = 8;
  static constexpr IOWrapperSizeT kReadPiece = IOWrapperSizeT{1} << 23;
  static void ReadFor(std::size_t n, bool thr, const std::function<void(std::size_t)> &f);
  int Close(bool single_file_per_rank = false);
  int Seek(IOWrapperSizeT offset, bool single_file_per_rank = false);
  IOWrapperSizeT GetPosition(bool single_file_per_rank = false);

  // packed files (<output>/compress; slab_codec.hpp): the header as it is, then the
  // blocks of the Write_any_type_at* calls and PackAdd in any order, an index of them
  // (PackEnt, sorted by the offset in the plain file) and a 32-byte trailer.  Offsets
  // stay those of the plain file, for the writer and for the Read_*_at* calls, which see
  // a packed file by its trailer (Open).  Bytes never written read as 0.
  // PackBegin: after the header (its size), on every rank.  PackShape: n1, n2, n3 of the
  // arrays the next Write_any_type_at* calls hold.  Both and PackAdd only note the
  // pointers: the data must live until PackFlush (every rank; packs, and writes once a
  // rank holds 512 MiB, the rest at Close)
  void PackBegin(IOWrapperSizeT header, bool single_file_per_rank = false);
  void PackShape(int n1, int n2, int n3) {pk_n_[0] = n1; pk_n_[1] = n2; pk_n_[2] = n3;}
  void PackAdd(const void *buf, int esize, IOWrapperSizeT n1, IOWrapperSizeT n2,
               IOWrapperSizeT n3, IOWrapperSizeT offset);
  void PackFlush();
  bool Packed() const {return pk_on_;}
  const std::string &Name() const {return name_;}   // of the file opened last

 private:
  std::string name_;
  struct PackEnt {IOWrapperSizeT at, n, fat, fn;};   // plain file's offset, bytes; file's
  struct PackJob {const char *p; int es; IOWrapperSizeT n1, n2, n3, at;};
  bool pk_on_ = false, pk_single_ = false;
  int pk_n_[3] = {0, 0, 0};
  IOWrapperSizeT pk_pos_ = 0;         // end of the file so far; a reader's: the header's
  std::vector<PackJob> pk_job_;
  std::vector<PackEnt> pk_ent_;
  std::vector<std::vector<char>> pk_held_;   // packed blocks not written yet
  IOWrapperSizeT pk_heldn_ = 0;              // their bytes
  void PackSpill(IOWrapperSizeT most);
  std::size_t PackAddTyped(const void *buf, IOWrapperSizeT cnt, IOWrapperSizeT offset,
                           const std::string &datatype);
  void PackWrite(const char *p, IOWrapperSizeT n, IOWrapperSizeT offset);
  bool PackRaw(char *p, IOWrapperSizeT n, IOWrapperSizeT offset, const bool write);
  void PackOpen();                    // a file opened for reading: its index
  void PackClose();
  std::size_t PackRead(void *buf, IOWrapperSizeT n, IOWrapperSizeT offset);
  int rd_ = -1;                       // a plain file opened for reading: its descriptor
  bool ReadMany(void *buf, IOWrapperSizeT n, IOWrapperSizeT offset);
  IOWrapperFile fh_;
#if MPI_PARALLEL_ENABLED
  MPI_Comm comm_;
#endif
};
#endif // OUTPUTS_IO_WRAPPER_HPP_
