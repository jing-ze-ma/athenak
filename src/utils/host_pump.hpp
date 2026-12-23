#ifndef UTILS_HOST_PUMP_HPP_
#define UTILS_HOST_PUMP_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file host_pump.hpp
//! \brief large device -> pinned-host copies behind the kernels of a step.
//!
//! Kokkos::fence(), and every View allocation, wait for the whole device, other streams
//! too: one asynchronous copy of several GB is waited for at the first of them, the GPU
//! idle meanwhile.  So a copy goes in pieces, each sent just before a long kernel (Poke,
//! with that kernel's time) and started with it on the device: a fence then waits for the
//! kernel anyway.  The owner calls Finish before the source is written, freed, or the
//! copy read.  Bytes only: no result depends on where the pieces go.  A host build copies
//! each piece at its Poke (the same order, so the same errors if an owner is late).

#include <algorithm>
#include <cstddef>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <vector>

#include "athena.hpp"

namespace hostpump {

// what the bus moves while a kernel runs (bytes per ms; H200: 55 GB/s measured)
constexpr double kBytesPerMs = 5.0e7;

class Pump {
 public:
  //! queue a contiguous copy; the source's writers are already launched on DevExeSpace()
  void Add(void *host, const void *dev, const std::size_t bytes) {
    if (bytes > 0) {
      q_.push_back({static_cast<char *>(host), static_cast<const char *>(dev), bytes});
    }
  }
  bool Waiting() const {return !q_.empty();}
  std::size_t Left() const {   // (bytes not sent yet)
    std::size_t n = 0;
    for (const Part &p : q_) {n += p.n;}
    return n;
  }
  //! the next pieces, at most `most` bytes, after the work launched so far; what is left
  //! of `most`
  std::size_t Send(std::size_t most) {
    if (q_.empty() || most == 0) {return most;}
    Order();
    while (!q_.empty() && most > 0) {
      Part &p = q_.front();
      const std::size_t n = std::min(most, p.n);
      Copy(p.h, p.d, n);
      p.h += n;
      p.d += n;
      p.n -= n;
      most -= n;
      if (p.n == 0) {q_.erase(q_.begin());}
    }
    return most;
  }
  //! everything queued is on the host
  void Finish() {
    while (!q_.empty()) {(void) Send(~static_cast<std::size_t>(0));}
    Wait();
  }

 private:
  struct Part {
    char *h;
    const char *d;
    std::size_t n;
  };
  std::vector<Part> q_;
  bool fly_ = false;   // pieces sent, not waited for
#if defined(KOKKOS_ENABLE_CUDA) || defined(KOKKOS_ENABLE_HIP)
#if defined(KOKKOS_ENABLE_CUDA)
#define HOSTPUMP_API(f) cuda##f
#define HOSTPUMP_MAIN cuda_stream
#else
#define HOSTPUMP_API(f) hip##f
#define HOSTPUMP_MAIN hip_stream
#endif
  HOSTPUMP_API(Stream_t) s_{};   // (a raw stream: nothing to destroy at Kokkos' end)
  bool made_ = false;
  static void Ok(const bool ok) {
    if (!ok) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "a device -> host copy failed" << std::endl;
      std::exit(EXIT_FAILURE);
    }
  }
  // the pieces wait on the device for DevExeSpace()'s work so far, not the host
  void Order() {
    if (!made_) {
      Ok(HOSTPUMP_API(StreamCreate)(&s_) == HOSTPUMP_API(Success));
      made_ = true;
    }
    HOSTPUMP_API(Event_t) ev;
    Ok(HOSTPUMP_API(EventCreateWithFlags)(&ev, HOSTPUMP_API(EventDisableTiming)) ==
       HOSTPUMP_API(Success));
    Ok(HOSTPUMP_API(EventRecord)(ev, DevExeSpace().HOSTPUMP_MAIN()) ==
       HOSTPUMP_API(Success));
    Ok(HOSTPUMP_API(StreamWaitEvent)(s_, ev, 0) == HOSTPUMP_API(Success));
    Ok(HOSTPUMP_API(EventDestroy)(ev) == HOSTPUMP_API(Success));
  }
  void Copy(char *h, const char *d, const std::size_t n) {
    Ok(HOSTPUMP_API(MemcpyAsync)(h, d, n, HOSTPUMP_API(MemcpyDeviceToHost), s_) ==
       HOSTPUMP_API(Success));
    fly_ = true;
  }
  void Wait() {
    if (fly_) {Ok(HOSTPUMP_API(StreamSynchronize)(s_) == HOSTPUMP_API(Success));}
    fly_ = false;
  }
#undef HOSTPUMP_API
#undef HOSTPUMP_MAIN
#else
  void Order() {DevExeSpace().fence();}
  void Copy(char *h, const char *d, const std::size_t n) {std::memcpy(h, d, n);}
  void Wait() {fly_ = false;}
#endif
};

// early: sources that the step's first hydro stage overwrites; late: those that stay to
// the second stage's solve
inline Pump early, late;

inline void Finish() {
  early.Finish();
  late.Finish();
}

//! before a kernel of about ms milliseconds
inline void Poke(const double ms) {
  if (!early.Waiting() && !late.Waiting()) {return;}
  (void) late.Send(early.Send(static_cast<std::size_t>(ms*kBytesPerMs)));
}

//! before a short kernel ahead of device-wide waits (hydro stage 1's fluxes: ~1.2 ms on
//! H200, then a cudaFree and scalar deep_copy fences): only the early copies, due there;
//! the late ones go at the radiation solve's Pokes, past stage 1's last device-wide wait
//! (their leftover budget here held the step 9 ms in a cudaFree, nsys L3O3gn_H2)
inline void PokeEarly(const double ms) {
  if (!early.Waiting()) {return;}
  (void) early.Send(static_cast<std::size_t>(ms*kBytesPerMs));
}

//! before a kernel that outlasts the copy of everything queued (the ray walk's pass:
//! its time and the ray copies both scale with the ray points, the pass by far more)
inline void Behind() {
  if (!early.Waiting() && !late.Waiting()) {return;}
  (void) late.Send(early.Send(~static_cast<std::size_t>(0)));
}

}  // namespace hostpump
#endif  // UTILS_HOST_PUMP_HPP_
