// host-only shim for tests/vet_clean/unit/fvc_geo.cpp: Real and KOKKOS_INLINE_FUNCTION
#ifndef FVC_SHIM_ATHENA_HPP_
#define FVC_SHIM_ATHENA_HPP_
using Real = double;
#define KOKKOS_INLINE_FUNCTION inline
#endif
