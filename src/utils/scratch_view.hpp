#ifndef UTILS_SCRATCH_VIEW_HPP_
#define UTILS_SCRATCH_VIEW_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file scratch_view.hpp
//! \brief ScratchView<V>(key, extents...): a persistent scratch View per key, reallocated
//! only when its extents change, so that a per-step temporary costs no cudaMalloc /
//! cudaFree (each cudaFree synchronises the device).  A new allocation is
//! zero-initialised (as a fresh labelled View); a reused one keeps its last contents, so
//! a caller that relies on zeros in elements it does not write zeroes them itself.
//! The Views are released at Kokkos::finalize.

#include <functional>
#include <map>
#include <string>

#include <Kokkos_Core.hpp>

//! ScratchBind<V>(key, v): ScratchView's View of that key is v (caller-owned memory: its
//! uses write it before they read it)

template <class V>
std::map<std::string, V> &ScratchMap() {
  static std::map<std::string, V> *m = nullptr;
  if (m == nullptr) {
    m = new std::map<std::string, V>();
    Kokkos::push_finalize_hook([]() {delete m; m = nullptr;});
  }
  return *m;
}

//! ScratchHook(): memory for a new allocation of some keys from a provider (key, bytes;
//! nullptr: an own View); the provider zeroes it, but need not keep it between uses

inline std::function<void *(const std::string &, std::size_t)> &ScratchHook() {
  static std::function<void *(const std::string &, std::size_t)> h;
  return h;
}

template <class V>
void ScratchBind(const std::string &key, const V &v) {ScratchMap<V>()[key] = v;}

template <class V, class... I>
V ScratchView(const std::string &key, const I... ext) {
  V &v = ScratchMap<V>()[key];
  const std::size_t e[] = {static_cast<std::size_t>(ext)...};
  bool same = (v.data() != nullptr);
  for (std::size_t r = 0; r < sizeof...(I) && same; ++r) same = (v.extent(r) == e[r]);
  if (!same) {
    v = V();
    std::size_t b = sizeof(typename V::value_type);
    for (std::size_t r = 0; r < sizeof...(I); ++r) b *= e[r];
    void *p = ScratchHook() ? ScratchHook()(key, b) : nullptr;
    v = p ? V(static_cast<typename V::pointer_type>(p), ext...) : V(key, ext...);
  }
  return v;
}

#endif  // UTILS_SCRATCH_VIEW_HPP_
