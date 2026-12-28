#ifndef UTILS_LAUNCH_CHECK_HPP_
#define UTILS_LAUNCH_CHECK_HPP_
//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file launch_check.hpp
//! \brief Stops the run if the device refused a kernel.  Kokkos (4.6) reads the error of a
//! kernel's launch only in a build with debug bounds: on a nearly full card a launch that
//! finds no memory (its local memory) is dropped without a word, its output stays what it
//! was and the run goes on.  CUDA keeps the error until it is read, so one host call
//! after many launches finds it.

#include <cstdlib>
#include <iostream>
#include <string>

#include "athena.hpp"
#include "globals.hpp"
#if defined(KOKKOS_ENABLE_CUDA)
#include <cuda_runtime.h>
#elif defined(KOKKOS_ENABLE_HIP)
#include <hip/hip_runtime.h>
#endif

//----------------------------------------------------------------------------------------
//! \fn bool LaunchRefused
//! \brief true, with a message of this rank, if a kernel was refused since the start

inline bool LaunchRefused(const std::string &where) {
#if defined(KOKKOS_ENABLE_CUDA)
  const cudaError_t e = cudaPeekAtLastError();
  if (e == cudaSuccess) {return false;}
  size_t fr = 0, tot = 0;
  cudaMemGetInfo(&fr, &tot);
  std::cout << "### FATAL ERROR: the GPU refused a kernel (" << cudaGetErrorName(e) << ": "
            << cudaGetErrorString(e) << ") before " << where << ", rank "
            << global_variable::my_rank << "; free now " << fr/1048576 << " of "
            << tot/1048576 << " MiB" << std::endl
            << "The kernel did not run: every number since the last check may be wrong"
            << std::endl;
  return true;
#else
  return false;
#endif
}

//----------------------------------------------------------------------------------------
//! \fn void DeviceIdle
//! \brief waits for the kernels under way; before every hard stop.  Under the MPS server
//! a process that ends with kernels under way can end the others on its GPU with an
//! illegal memory access (NVIDIA: "may leave the MPS server in an undefined state").  The
//! error of a device that has failed is not looked at.

inline void DeviceIdle() {
  if (!Kokkos::is_initialized()) {return;}   // (no kernel yet)
#if defined(KOKKOS_ENABLE_CUDA)
  (void) cudaDeviceSynchronize();
#elif defined(KOKKOS_ENABLE_HIP)
  (void) hipDeviceSynchronize();
#endif
}

//----------------------------------------------------------------------------------------
//! \fn void LaunchCheck
//! \brief stops all ranks if a kernel of this one was refused

inline void LaunchCheck(const std::string &where) {
  if (!LaunchRefused(where)) {return;}
  DeviceIdle();
#if MPI_PARALLEL_ENABLED
  MPI_Abort(MPI_COMM_WORLD, 1);
#endif
  std::exit(EXIT_FAILURE);
}
#endif // UTILS_LAUNCH_CHECK_HPP_
