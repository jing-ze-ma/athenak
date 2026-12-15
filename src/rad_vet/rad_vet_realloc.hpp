#ifndef RAD_VET_RAD_VET_REALLOC_HPP_
#define RAD_VET_RAD_VET_REALLOC_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_realloc.hpp
//! \brief RV_REALLOC / RvRealloc: Kokkos::realloc that names a View made from an empty
//! handle, so the memory census (Kokkos tools, memlog) sees a label; the allocation is
//! unchanged

#include <cstddef>
#include <string>
#include <Kokkos_Core.hpp>

namespace radvet {

template <class V> inline void RvName(V &, const char *) {}   // (not a View: no name)

template <class T, class... P>
inline void RvName(Kokkos::View<T, P...> &v, const char *lab) {
  using V = Kokkos::View<T, P...>;
  if (v.data() != nullptr || !v.label().empty()) return;
  const std::string l(lab);
  const size_t z = 0;
  // (zero dynamic extents: Kokkos::realloc's size mismatch makes the new one, labelled)
  if constexpr (V::rank_dynamic == 1) {v = V(l, z);
  } else if constexpr (V::rank_dynamic == 2) {v = V(l, z, z);
  } else if constexpr (V::rank_dynamic == 3) {v = V(l, z, z, z);
  } else if constexpr (V::rank_dynamic == 4) {v = V(l, z, z, z, z);
  } else if constexpr (V::rank_dynamic == 5) {v = V(l, z, z, z, z, z);
  } else if constexpr (V::rank_dynamic == 6) {v = V(l, z, z, z, z, z, z);
  }
}

template <class V, class... A>
inline void RvRealloc(V &v, const char *lab, A... a) {
  RvName(v, lab);
  Kokkos::realloc(v, a...);
}

}  // namespace radvet

// RV_REALLOC(v, extents...): Kokkos::realloc(v, extents...) naming v by its expression
#define RV_REALLOC(v, ...) ::radvet::RvRealloc(v, #v, __VA_ARGS__)
#endif  // RAD_VET_RAD_VET_REALLOC_HPP_
