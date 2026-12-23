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

#include <cstdlib>
#include <functional>
#include <iostream>
#include <map>
#include <string>
#include <typeindex>
#include <vector>

#include <Kokkos_Core.hpp>

//! ScratchBind<V>(key, v): ScratchView's View of that key is v (caller-owned memory: its
//! uses write it before they read it)

//! ScratchDrop(key): no View of that key any more, whatever its type (its memory goes)
inline std::vector<std::function<void(const std::string &)>> &ScratchDrops() {
  static std::vector<std::function<void(const std::string &)>> f;
  return f;
}
inline void ScratchDrop(const std::string &key) {
  for (auto &f : ScratchDrops()) {f(key);}
}

template <class V>
std::map<std::string, V> &ScratchMap() {
  static std::map<std::string, V> *m = nullptr;
  if (m == nullptr) {
    m = new std::map<std::string, V>();
    Kokkos::push_finalize_hook([]() {delete m; m = nullptr;});
    ScratchDrops().push_back([](const std::string &k) {if (m != nullptr) {m->erase(k);}});
  }
  return *m;
}

//! ScratchHook(): memory for a new allocation of some keys from a provider (key, bytes;
//! nullptr: an own View); the provider zeroes it, but need not keep it between uses

inline std::function<void *(const std::string &, std::size_t)> &ScratchHook() {
  static std::function<void *(const std::string &, std::size_t)> h;
  return h;
}

inline std::map<std::string, std::type_index> &ScratchOwners() {
  static std::map<std::string, std::type_index> o;
  return o;
}

//! a key names Views of one type: two arrays under one name would share what is kept for
//! the name (its place in ScratchHook's memory), so the second one stops the run
template <class V>
void ScratchOwn(const std::string &key) {
  auto &o = ScratchOwners();
  const auto q = o.emplace(key, std::type_index(typeid(V)));
  if (q.first->second == std::type_index(typeid(V))) {return;}
  std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
            << "ScratchView: two arrays of different type are named " << key << std::endl;
  std::exit(EXIT_FAILURE);
}

template <class V>
void ScratchBind(const std::string &key, const V &v) {
  ScratchOwn<V>(key);
  ScratchMap<V>()[key] = v;
}

template <class V, class... I>
V ScratchView(const std::string &key, const I... ext) {
  V &v = ScratchMap<V>()[key];
  if (v.data() == nullptr) {ScratchOwn<V>(key);}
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
