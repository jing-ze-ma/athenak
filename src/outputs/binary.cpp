//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file binary.cpp
//! \brief writes output data in binary format, which simply consists of each MeshBlock
//! written contiguously in order of "gid" in binary format.

#include <sys/stat.h>  // mkdir

#include <cstdint>
#include <cstdio>      // fwrite(), fclose(), fopen(), fnprintf(), snprintf()
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>
#include <algorithm> // min

#include "athena.hpp"
#include "globals.hpp"
#include "coordinates/cell_locations.hpp"
#include "coordinates/coordinates.hpp"
#include "mesh/mesh.hpp"
#include "outputs.hpp"

namespace {
// x to the nearest float with nb mantissa bits (relative error <= 2^-(nb+1)); the sign,
// zeros, NaN, Inf, denormal numbers and values that would round to Inf are kept
inline float RoundBits(const float x, const int nb) {
  std::uint32_t u;
  std::memcpy(&u, &x, 4);
  const std::uint32_t s = u & 0x80000000U, a = u & 0x7fffffffU, d = 1U << (23 - nb);
  if (a < 0x00800000U || a >= 0x7f800000U) return x;
  const std::uint32_t r = (a + d/2) & ~(d - 1U);
  if (r >= 0x7f800000U) return x;
  u = s | r;
  float y;
  std::memcpy(&y, &u, 4);
  return y;
}
}  // namespace

//----------------------------------------------------------------------------------------
// Constructor: also calls BaseTypeOutput base class constructor

MeshBinaryOutput::MeshBinaryOutput(ParameterInput *pin, Mesh *pm, OutputParameters op) :
  BaseTypeOutput(pin, pm, op) {
  // create directories for outputs
  // useful for mpiio-based outputs because on some supercomputers you may need to
  // set different stripe counts depending on whether mpiio is used in order to
  // achieve the best performance and not to crash the filesystem
  mkdir("bin",0775);
  bool single_file_per_rank = op.single_file_per_rank;
  if (single_file_per_rank) {
    char rank_dir[20];
    std::snprintf(rank_dir, sizeof(rank_dir), "bin/rank_%08d/", global_variable::my_rank);
    mkdir(rank_dir, 0775);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void MeshBinaryOutput:::WriteOutputFile(Mesh *pm)
//  \brief Cycles over all MeshBlocks and writes OutputData in binary format
//   All MeshBlocks are written to the same file.

void MeshBinaryOutput::WriteOutputFile(Mesh *pm, ParameterInput *pin) {
  // <outputN>/bin_double (TEST key, read only when named; default float):
  // write the variables in double precision ("size of variable=8", which
  // vis/python/bin_convert.py reads), for convergence tests below float round-off
  const bool bin_dbl = pin->DoesParameterExist(out_params.block_name, "bin_double") &&
                       pin->GetBoolean(out_params.block_name, "bin_double");
  const std::size_t vsz = bin_dbl ? sizeof(double) : sizeof(float);
  // <outputN>/round_bits, round_exact: which variables of this file are rounded
  const int nbit = out_params.round_bits;
  std::vector<char> rnd(outvars.size(), 0);
  std::string kept;   // the exact ones of this file
  if (nbit != 0) {
    bool ok = !bin_dbl && nbit >= 1 && nbit <= 22;
    std::string why = "round_bits = 1 .. 22 (0: off), for float files (no bin_double)";
    std::fill(rnd.begin(), rnd.end(), 1);
    std::stringstream ex(out_params.round_exact);
    std::string w;
    while (std::getline(ex, w, ',')) {
      w.erase(std::remove(w.begin(), w.end(), ' '), w.end());
      bool hit = false;
      for (std::size_t n=0; n<outvars.size(); ++n) {
        if (w.compare(outvars[n].label) == 0) {
          rnd[n] = 0;
          hit = true;
        }
      }
      if (hit) {
        kept += (kept.empty() ? "" : ",") + w;
      } else if (!w.empty() && out_params.round_exact.compare("dens,eint") != 0) {
        ok = false;   // (a misspelt name would be rounded silently)
        why = "round_exact: no variable '" + w + "' in this output";
      }
    }
    if (!ok) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "<" << out_params.block_name << ">/" << why << std::endl;
      std::exit(EXIT_FAILURE);
    }
  }
  // check if slicing
  // (the output holds a part of the MeshBlocks: each rank writes the ones it has)
  bool bin_slice = (out_params.slice1 || out_params.slice2 || out_params.slice3 ||
                    out_params.gid >= 0);

  // create filename: "bin/file_basename" + "." + "file_id" + "." + XXXXX + ".bin"
  // where XXXXX = 5-digit file_number

  bool single_file_per_rank = out_params.single_file_per_rank;
  std::string fname;
  if (single_file_per_rank) {
    // Generate a directory and filename for each rank
    char rank_dir[20];
    char number[7];
    std::snprintf(number, sizeof(number), ".%05d", out_params.file_number);
    std::snprintf(rank_dir, sizeof(rank_dir), "rank_%08d/", global_variable::my_rank);
    fname = std::string("bin/") + std::string(rank_dir) + out_params.file_basename
          + "." + out_params.file_id + number + ".bin";
  } else {
    // Existing behavior: single restart file
    char number[7];
    std::snprintf(number, sizeof(number), ".%05d", out_params.file_number);
    fname = std::string("bin/") + out_params.file_basename
          + "." + out_params.file_id + number + ".bin";
  }

  // STRETCHED GRIDS (mesh/use_grid_stretch_r, _r_poly, _theta on a spherical-polar or
  // cubed-sphere mesh): the per-MeshBlock x1min..x3max below are the LOGICAL (uniform)
  // extents, so a reader that rebuilds the cell positions from them (or from <mesh>
  // x1min/x1max/nx1) gets the wrong radii.  On those grids only, the file is written as
  // version 1.2: one extra preheader line "coordinate arrays=1" and, after the six
  // extents of every MeshBlock, the true face and centre positions of the OUTPUT range
  // taken from Coordinates (x1f[nout1+1], x1v[nout1], x2f[nout2+1], x2v[nout2],
  // x3f[nout3+1], x3v[nout3], all of size "size of location").  x?v are the code's own
  // cell centres (the radial VOLUME CENTROID on both spherical grids, not the midpoint).
  // Every other grid keeps version 1.1 byte for byte.
  const bool coord_arrays = (pm->use_spherical_polar || pm->use_cubed_sphere ||
                             pm->cart_str1) &&
      (pm->use_grid_stretch_r || pm->use_grid_stretch_r_poly ||
       pm->use_grid_stretch_theta);

  IOWrapper binfile;
  std::size_t header_offset=0;
  binfile.Open(fname.c_str(), IOWrapper::FileMode::write, single_file_per_rank);

  // Basic parts of the format:
  // 1. Size of the header
  // 2. Current time
  // 3. List of variables in the file
  // 4. Header (input file information)
  {
    std::stringstream msg;
    // (version 1.3: a packed file, <output>/compress, io_wrapper.hpp: unpacked by
    // vis/python/athpack.py into the 1.1 or 1.2 file of the same bytes)
    msg << "Athena binary output version="
        << (out_params.compress ? "1.3" : (coord_arrays ? "1.2" : "1.1")) << std::endl
        // preheader size includes "size of preheader" line up to "number of variables"
        << "  size of preheader=" << (coord_arrays ? 6 : 5) + (nbit != 0 ? 2 : 0)
        << std::endl
        << "  time=" << pm->time << std::endl
        << "  cycle=" << pm->ncycle << std::endl
        << "  size of location=" << sizeof(Real) << std::endl
        << "  size of variable=" << vsz << std::endl;
    if (coord_arrays) {
      msg << "  coordinate arrays=1" << std::endl;
    }
    if (nbit != 0) {
      msg << "  round bits=" << nbit << std::endl
          << "  exact variables=" << (kept.empty() ? "none" : kept) << std::endl;
    }
    msg << "  number of variables=" << outvars.size() << std::endl
        << "  variables:  ";
    for (int n=0; n<outvars.size(); n++) {
      msg << outvars[n].label.c_str() << "  ";
    }
    msg << std::endl;
    if (global_variable::my_rank == 0 || single_file_per_rank) {
      binfile.Write_any_type(msg.str().c_str(),msg.str().size(),"byte",
                             single_file_per_rank);
    }
    header_offset += msg.str().size();
  }
  {
    std::stringstream msg;
    // prepare the input parameters
    std::stringstream ost;
    pin->ParameterDump(ost);
    std::string sbuf=ost.str();
    msg << "  header offset=" << sbuf.size()*sizeof(char)  << std::endl;
    if (global_variable::my_rank == 0 || single_file_per_rank) {
      binfile.Write_any_type(msg.str().c_str(),msg.str().size(),"byte",
                             single_file_per_rank);
      binfile.Write_any_type(sbuf.c_str(),sbuf.size(),"byte", single_file_per_rank);
    }
    header_offset += sbuf.size()*sizeof(char);
    header_offset += msg.str().size();
  }

  //  5. Data.  An arbitrary number of scalars and vectors can be written (every element
  //  of the outvars vector), all in binary floats format

  int nout_vars = outvars.size();
  int nout_mbs = outmbs.size();
  int cells = 0;
  int ncoord = 0;  // number of Reals in the optional coordinate record (version 1.2)
  if (nout_mbs > 0) {
    int nout1 = outmbs[0].oie - outmbs[0].ois + 1;
    int nout2 = outmbs[0].oje - outmbs[0].ojs + 1;
    int nout3 = outmbs[0].oke - outmbs[0].oks + 1;
    cells = nout1*nout2*nout3;
    if (coord_arrays) {ncoord = (2*nout1 + 1) + (2*nout2 + 1) + (2*nout3 + 1);}
  }

  // ois, oie, ojs, oje, oks, oke + il1, il2, il3, level +
  // x1min, x1max, x2min, x2max, x3min, x3max + [coordinate arrays] + data
  std::size_t data_size = 10*sizeof(int32_t) + 6*sizeof(Real)
                        + ncoord*sizeof(Real) + (cells*nout_vars)*vsz;

  // host copies of the 1-D coordinate arrays (only on stretched grids)
  HostArray2D<Real> hx1v, hx1f, hx2v, hx2f, hx3v, hx3f;
  if (coord_arrays) {
    auto *pc = pm->pmb_pack->pcoord;
    hx1v = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pc->x1v);
    hx1f = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pc->xx1f);
    hx2v = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pc->x2v);
    hx2f = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pc->xx2f);
    hx3v = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pc->x3v);
    hx3f = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pc->xx3f);
  }

  int ns_mbs = pm->gids_eachrank[global_variable::my_rank];
  int nb_mbs = pm->nmb_eachrank[global_variable::my_rank];

  // allocate 1D vector of floats used to convert and output data
  char *data = new char[nb_mbs*data_size];
  float *single_data = new float[cells];
  double *double_data = bin_dbl ? new double[cells] : nullptr;

  // Loop over MeshBlocks
  for (int m=0; m<nout_mbs; ++m) {
    char *pdata=&(data[m*data_size]);
    LogicalLocation loc = pm->lloc_eachmb[outmbs[m].mb_gid];
    int &ois = outmbs[m].ois;
    int &oie = outmbs[m].oie;
    int &ojs = outmbs[m].ojs;
    int &oje = outmbs[m].oje;
    int &oks = outmbs[m].oks;
    int &oke = outmbs[m].oke;

    // output indexing for MB
    int32_t nx = (int32_t)(ois);
    memcpy(pdata,&(nx),sizeof(nx));
    pdata+=sizeof(nx);
    nx = (int32_t)(oie);
    memcpy(pdata,&(nx),sizeof(nx));
    pdata+=sizeof(nx);
    nx = (int32_t)(ojs);
    memcpy(pdata,&(nx),sizeof(nx));
    pdata+=sizeof(nx);
    nx = (int32_t)(oje);
    memcpy(pdata,&(nx),sizeof(nx));
    pdata+=sizeof(nx);
    nx = (int32_t)(oks);
    memcpy(pdata,&(nx),sizeof(nx));
    pdata+=sizeof(nx);
    nx = (int32_t)(oke);
    memcpy(pdata,&(nx),sizeof(nx));
    pdata+=sizeof(nx);

    // logical location lx1, lx2, lx3
    nx = (int32_t)(loc.lx1);
    memcpy(pdata,&(nx),sizeof(nx));
    pdata+=sizeof(nx);
    nx = (int32_t)(loc.lx2);
    memcpy(pdata,&(nx),sizeof(nx));
    pdata+=sizeof(nx);
    nx = (int32_t)(loc.lx3);
    memcpy(pdata,&(nx),sizeof(nx));
    pdata+=sizeof(nx);

    // physical refinement level
    nx = (int32_t)(loc.level-pm->root_level);
    memcpy(pdata,&(nx),sizeof(nx));
    pdata+=sizeof(nx);

    // coordinate location
    Real xv = outmbs[m].x1min;
    memcpy(pdata,&(xv),sizeof(xv));
    pdata+=sizeof(xv);
    xv = outmbs[m].x1max;
    memcpy(pdata,&(xv),sizeof(xv));
    pdata+=sizeof(xv);
    xv = outmbs[m].x2min;
    memcpy(pdata,&(xv),sizeof(xv));
    pdata+=sizeof(xv);
    xv = outmbs[m].x2max;
    memcpy(pdata,&(xv),sizeof(xv));
    pdata+=sizeof(xv);
    xv = outmbs[m].x3min;
    memcpy(pdata,&(xv),sizeof(xv));
    pdata+=sizeof(xv);
    xv = outmbs[m].x3max;
    memcpy(pdata,&(xv),sizeof(xv));
    pdata+=sizeof(xv);

    // version 1.2: true face and centre positions of the output range
    if (coord_arrays) {
      int lm = outmbs[m].mb_gid - pm->gids_eachrank[global_variable::my_rank];
      auto put = [&](const HostArray2D<Real> &f, const HostArray2D<Real> &v,
                     const int s, const int e) {
        for (int i=s; i<=e+1; ++i) {
          xv = f(lm,i);
          memcpy(pdata,&(xv),sizeof(xv));
          pdata+=sizeof(xv);
        }
        for (int i=s; i<=e; ++i) {
          xv = v(lm,i);
          memcpy(pdata,&(xv),sizeof(xv));
          pdata+=sizeof(xv);
        }
      };
      put(hx1f, hx1v, ois, oie);
      put(hx2f, hx2v, ojs, oje);
      put(hx3f, hx3v, oks, oke);
    }

    // output variables
    float tmp_data;
    for (int n=0; n<nout_vars; n++) {
      int cnt=0;
      for (int k=oks; k<=oke; k++) {
        for (int j=ojs; j<=oje; j++) {
          for (int i=ois; i<=oie; i++) {
            if (bin_dbl) {
              double_data[cnt] = static_cast<double>(outarray(n,m,k-oks,j-ojs,i-ois));
            } else {
              tmp_data = static_cast<float>(outarray(n,m,k-oks,j-ojs,i-ois));
              single_data[cnt] = rnd[n] ? RoundBits(tmp_data, nbit) : tmp_data;
            }
            cnt++;
          }
        }
      }
      if (bin_dbl) {
        memcpy(pdata,double_data,cells*sizeof(double));
      } else {
        memcpy(pdata,single_data,cells*sizeof(float));
      }
      pdata+=cells*vsz;
    }
  }

  // now write binary data
  if (out_params.compress) {
    // (per MeshBlock: the indices and positions, then each variable)
    IOWrapperSizeT at = header_offset;
    if (!single_file_per_rank) {
      at += data_size*(bin_slice ? std::accumulate(noutmbs.begin(), noutmbs.begin() +
                                                   global_variable::my_rank, 0) : ns_mbs);
    }
    binfile.PackBegin(header_offset, single_file_per_rank);
    for (int m=0; m<nout_mbs; ++m) {
      const std::size_t meta = data_size - cells*nout_vars*vsz;
      const char *p = data + m*data_size;
      const auto &b = outmbs[m];
      binfile.PackAdd(p, 1, meta, 1, 1, at + m*data_size);
      for (int n=0; n<nout_vars; ++n) {
        const std::size_t o = meta + n*cells*vsz;
        binfile.PackAdd(p + o, vsz, b.oie-b.ois+1, b.oje-b.ojs+1, b.oke-b.oks+1,
                        at + m*data_size + o);
      }
    }
    binfile.PackFlush();
  } else if (bin_slice) {
    std::vector<int> rank_offset(global_variable::nranks, 0);
    std::partial_sum(noutmbs.begin(),std::prev(noutmbs.end()),
                     std::next(rank_offset.begin()));
    std::size_t myoffset = header_offset+data_size*rank_offset[global_variable::my_rank];

    if (single_file_per_rank) {
      myoffset = header_offset;  // Reset offset for individual files
    }

    if (noutmbs_min > 0) {
      binfile.Write_any_type_at_all(data,(data_size*nout_mbs),myoffset,"byte",
                                    single_file_per_rank);
    } else {
      if (nout_mbs > 0) {
        binfile.Write_any_type_at(data,(data_size*nout_mbs),myoffset,"byte",
                                    single_file_per_rank);
      }
    }
  } else {
    // check if elements larger than 2^31
    if (data_size*nb_mbs<=2147483648) {
      // now write binary data in parallel
      std::size_t myoffset = header_offset;
      if (!single_file_per_rank) {
        myoffset += data_size*ns_mbs;
      }
      binfile.Write_any_type_at_all(data,(data_size*nb_mbs),myoffset,"byte",
                                    single_file_per_rank);
    } else {
      // write data over each MeshBlock sequentially and in parallel
      // calculate max/min number of MeshBlocks across all ranks
      noutmbs_max = pm->nmb_eachrank[0];
      noutmbs_min = pm->nmb_eachrank[0];
      for (int i=0; i<(global_variable::nranks); ++i) {
        noutmbs_max = std::max(noutmbs_max,pm->nmb_eachrank[i]);
        noutmbs_min = std::min(noutmbs_min,pm->nmb_eachrank[i]);
      }
      for (int m=0;  m<noutmbs_max; ++m) {
        char *pdata=&(data[m*data_size]);
        std::size_t myoffset = header_offset + data_size*m;
        if (!single_file_per_rank) {
          myoffset += data_size*ns_mbs;
        }
        // every rank has a MB to write, so write collectively
        if (m < noutmbs_min) {
          if (binfile.Write_any_type_at_all(pdata,(data_size),myoffset,"byte",
                                              single_file_per_rank) != data_size) {
            std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "binary data not written correctly to binary file, "
                << "binary file is broken." << std::endl;
            exit(EXIT_FAILURE);
          }
        // some ranks are finished writing, so use non-collective write
        } else if (m < pm->nmb_thisrank) {
          if (binfile.Write_any_type_at(pdata,(data_size),myoffset,"byte",
                                          single_file_per_rank) != data_size) {
            std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                 << std::endl << "binary data not written correctly to binary file, "
                 << "binary file is broken." << std::endl;
            exit(EXIT_FAILURE);
          }
        }
      }
    }
  }

  // close the output file and clean up ptrs to data
  delete [] data;
  binfile.Close(single_file_per_rank);
  delete [] single_data;
  if (double_data != nullptr) delete [] double_data;

  // increment counters
  out_params.file_number++;
  if (out_params.last_time < 0.0) {
    out_params.last_time = pm->time;
  } else {
    out_params.last_time += out_params.dt;
  }
  pin->SetInteger(out_params.block_name, "file_number", out_params.file_number);
  pin->SetReal(out_params.block_name, "last_time", out_params.last_time);

  return;
}
