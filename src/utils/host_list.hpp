#ifndef UTILS_HOST_LIST_HPP_
#define UTILS_HOST_LIST_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file host_list.hpp
//! \brief a short list made on the host for every launch and kept on the device: Get
//! copies it only when it differs from the last one (a mesh or its neighbours changed),
//! so a loop can run over the blocks or buffers that have work instead of over all

#include <utility>
#include <vector>

#include "athena.hpp"

struct HostList {
  std::vector<int> h;
  DvceArray1D<int> d;
  const DvceArray1D<int> &Get(std::vector<int> &&v) {
    if (v != h || d.extent(0) == 0) {
      h = std::move(v);
      // (a new array: launched kernels may still read the old one)
      d = DvceArray1D<int>("host_list", h.size() + 1);
      auto m = Kokkos::create_mirror_view(d);
      for (size_t i = 0; i < h.size(); ++i) {m(i) = h[i];}
      Kokkos::deep_copy(d, m);
    }
    return d;
  }
};

#endif  // UTILS_HOST_LIST_HPP_
