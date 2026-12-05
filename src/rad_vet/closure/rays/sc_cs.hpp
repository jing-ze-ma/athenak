#ifndef RAD_VET_RAYS_SC_CS_HPP_
#define RAD_VET_RAYS_SC_CS_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_cs.hpp
//! \brief cubed-sphere rays: the lateral stencil.

#include <math.h>

#include <string>

#include "athena.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"

namespace radvet {

// stream event on the sweep's stream: record after a kernel, query from the host
// without a full fence (no device backend: fence)
struct ScCsEv {
  ScCsEv() = default;
  ScCsEv(const ScCsEv &) = delete;
  ScCsEv &operator=(const ScCsEv &) = delete;
#if defined(KOKKOS_ENABLE_CUDA)
  cudaEvent_t e = nullptr;
  void Record(const DevExeSpace &ex = DevExeSpace()) {
    if (e == nullptr) {cudaEventCreateWithFlags(&e, cudaEventDisableTiming);}
    cudaEventRecord(e, ex.cuda_stream());
  }
  void StreamWait(const DevExeSpace &ex) const {
    cudaStreamWaitEvent(ex.cuda_stream(), e, 0);
  }
  bool Done() const {return e == nullptr || cudaEventQuery(e) != cudaErrorNotReady;}
  void Wait() const {
    if (e != nullptr) {cudaEventSynchronize(e);}
  }
  ~ScCsEv() {
    if (e != nullptr) {cudaEventDestroy(e);}
  }
#elif defined(KOKKOS_ENABLE_HIP)
  hipEvent_t e = nullptr;
  void Record(const DevExeSpace &ex = DevExeSpace()) {
    if (e == nullptr) {(void) hipEventCreateWithFlags(&e, hipEventDisableTiming);}
    (void) hipEventRecord(e, ex.hip_stream());
  }
  void StreamWait(const DevExeSpace &ex) const {
    (void) hipStreamWaitEvent(ex.hip_stream(), e, 0);
  }
  bool Done() const {return e == nullptr || hipEventQuery(e) != hipErrorNotReady;}
  void Wait() const {
    if (e != nullptr) {(void) hipEventSynchronize(e);}
  }
  ~ScCsEv() {
    if (e != nullptr) {(void) hipEventDestroy(e);}
  }
#else
  void Record(const DevExeSpace & = DevExeSpace()) {Kokkos::fence();}
  void StreamWait(const DevExeSpace &) const {}
  bool Done() const {return true;}
  void Wait() const {}
#endif
};

static inline void ScCsFatal(const std::string &msg) {
  ScFatalAt(__FILE__, "<rad_vet>/vet_gd (cubed sphere): ", msg);
}

// upwind stencil: up to 4 band positions (k, j) and their weights
struct ScCsSt {
  int n;
  int k[4], j[4];
  Real w[4];
};

// stencil accessor of the shared upwind core (rays/sc_ray.hpp): weighted sum
struct ScCsA {
  const ScCsSt &st;
  KOKKOS_INLINE_FUNCTION int N() const {return st.n;}
  KOKKOS_INLINE_FUNCTION int K(const int e) const {return st.k[e];}
  KOKKOS_INLINE_FUNCTION int J(const int e) const {return st.j[e];}
  KOKKOS_INLINE_FUNCTION Real W(const int e) const {return st.w[e];}
  template <typename F>
  KOKKOS_INLINE_FUNCTION Real Interp(const F &f) const {
    Real s = 0.0;
    for (int e = 0; e < st.n; ++e) {s += st.w[e]*f(st.k[e], st.j[e]);}
    return s;
  }
};

// stencil of unit vector x for a block on panel p with first interior cell (j0, k0):
// band index = unfolded index - (j0, k0) + wb, extents c2 x c3. false if a cell is not
// in the band (dropped, rest renormalised; the caller counts a clamped read).
template <class CM, class NB>
static KOKKOS_INLINE_FUNCTION
bool ScCsStencil(const Real x[3], const int p, const int j0, const int k0, const int wb,
                 const int c2, const int c3, const int nc, const Real h, const CM &cm,
                 const NB &nb, ScCsSt &st, const int lf = 0) {
  const int po = 6*lf;   // (the unfold table of N: a layered row, N 2^-lf of the mesh's)
  int qc[4] = {0, 0, 0, 0}, qa[4] = {0, 0, 0, 0}, qt[4] = {0, 0, 0, 0};
  Real qw[4] = {0.0, 0.0, 0.0, 0.0};
  const int nq = ScCsFoot(x, nc, h, nb, qc, qa, qt, qw);
  // global cells -> band positions of this block
  bool ok = true;
  Real ws = 0.0;
  st.n = 0;
  for (int q = 0; q < nq; ++q) {
    int jg, kg;
    const int cq = qc[q];
    if (cq == p) {
      jg = qa[q];
      kg = qt[q];
    } else if (cm(po+p,cq,0) == 0) {
      ok = false;
      continue;
    } else {
      jg = cm(po+p,cq,1)*qa[q] + cm(po+p,cq,2)*qt[q] + cm(po+p,cq,3);
      kg = cm(po+p,cq,4)*qa[q] + cm(po+p,cq,5)*qt[q] + cm(po+p,cq,6);
    }
    const int jj = jg - j0 + wb, kk = kg - k0 + wb;
    if (jj < 0 || jj >= c2 || kk < 0 || kk >= c3) {
      ok = false;
      continue;
    }
    st.k[st.n] = kk;
    st.j[st.n] = jj;
    st.w[st.n] = qw[q];
    ws += qw[q];
    ++st.n;
  }
  if (!ok && ws > 0.0) {
    for (int q = 0; q < st.n; ++q) {st.w[q] /= ws;}
  }
  return ok;
}

}  // namespace radvet

#endif  // RAD_VET_RAYS_SC_CS_HPP_
