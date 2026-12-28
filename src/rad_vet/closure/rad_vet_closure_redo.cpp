//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_closure_redo.cpp
//! \brief the first step's closure, made again from the state at the step's end until it
//! no longer changes (ClosureRedo).
//!
//!  called from: driver/dt_retry.cpp (ClosureRedo), rad_vet_closure.cpp
//!  (ClosureRedoSet)
//!  calls into: rays/lc_pass.cpp, rad_vet_reference.cpp, rad_vet_closure_td.cpp
//!  (HrTdAccept)

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <utility>

#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "coordinates/coordinates.hpp"
#include "eos/eos.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rad_vet_closure.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_opacity.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "rad_vet/closure/rays/ray_segment.hpp"
#include "rad_vet/rad_vet_phase.hpp"
#include "utils/deep_copy_across.hpp"
#include "utils/repro_sum.hpp"

using deep_copy_across::DeepCopyAcross;

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn Real RadiationVet::RedoMix
//! \brief the share th of the last redo's end state in the next redo's closure (the
//! rest is this one's).  With the residuals r (end state's moments - closure) of the
//! two, th makes |(1 - th) r + th r_old| least: th = <r, r - r_old>/|r - r_old|^2
//! (Aitken's factor; two states of Anderson's mixing).  It is positive only where the
//! redo overshot; 0, the end state as it is, where the residual shrinks without turning
//! back, or grows along itself (th >= 1).  The moments count over the scales 1/sc of
//! ClosureRedo's test; exact sums: the same on every layout.  Both states must be of one
//! map: with wb_level the try and redo 1 take the pgen's reference, the later redos a
//! measured one (ClosureRedo), so the mix starts with redos 2 and 3

Real RadiationVet::RedoMix(const Real sc[]) {
  if (cln_redo_n < (fref_lvl ? 3 : 1)) return 0.0;
  auto a = cln_mc, b = cln_redo_c;
  const int n4 = b.extent(4), n3 = b.extent(3), n2 = b.extent(2);
  // (the last residual cln_redo_r on the host: one (m, slot) slab at a time through the
  // device; exact sums, so the slabs' order leaves the value as one pass made it)
  Kokkos::View<HistReal***, Kokkos::LayoutRight, DevMemSpace> o(
      Kokkos::view_alloc("cln_redo_sr", Kokkos::WithoutInitializing), n2, n3, n4);
  repro::ReproVal<2> v;
  for (int q = 0; q < 2; ++q) v.s[q].Init();
  v.mx = 0.0;
  for (int m = 0; m < static_cast<int>(b.extent(0)); ++m) {
    for (int n = CLN_D11; n <= CLN_J; ++n) {
      // (the (m, slot) slab is contiguous: a plain host view over it, as the device's)
      Kokkos::deep_copy(o, Kokkos::View<HistReal***, Kokkos::LayoutRight, HostMemSpace,
                                        Kokkos::MemoryUnmanaged>(&cln_redo_r(m,n,0,0,0),
                                                                 n2, n3, n4));
      const Real s = sc[n];
      repro::ReproVal<2> u;
      Kokkos::parallel_reduce("cln_redo_mix", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                              n2*n3*n4),
      KOKKOS_LAMBDA(const int q, repro::ReproVal<2> &t) {
        const int i = q%n4, j = (q/n4)%n3, k = (q/(n4*n3))%n2;
        const Real r = s*(Real(a(m,n,k,j,i)) - Real(b(m,n,k,j,i)));
        const Real dr = r - s*Real(o(k,j,i));
        t.s[0].Add(r*dr);
        t.s[1].Add(dr*dr);
      }, repro::ReproRed<2, Kokkos::HostSpace>(u));
      for (int q = 0; q < 2; ++q) v.s[q].Join(u.s[q]);
    }
  }
  repro::AllMerge(v.s, 2);
  const Real th = v.s[0].Value()/v.s[1].Value();
  return (th > 0.0 && th < 1.0) ? th : 0.0;   // (0 for a NaN: no difference at all)
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::ClosureRedo
//! \brief a fresh start's backward-Euler step took the closure of its start state; at
//! c dt/dx >> 1 its end state has other rays (large_step).  The end state's moments are
//! the accepted step's own sweep (HrTdAccept, not repeated); while its D, H+- or J differ
//! from those the step took by > 1e-3 (each over its max, at least 1e-8 of its tensor's
//! max: a component zero by symmetry was round-off over round-off; a difference the
//! stored rays do not resolve, kRayRound J of each side, counts 0: no redo removes it),
//! at most 20 times (a cap reached is a CLEAN WARNING), the step is redone (dt_retry,
//! same dt) with them: backward Euler's closure at t^n+1.  A redo starts the rays from
//! the same I^0 (the ray state is not in the dt_retry checkpoint: kept on the host
//! here).  Made again from the state it is another one after a steady start, whose passes
//! hold the gas at rest, or a restart at t = 0: the light's flux then jumps at t = 0
//! and E keeps an error of first order in dt.  A redo takes the end state's closure,
//! mixed with the last redo's where the redo map overshoots (RedoMix: else a period-2).
//! The first redo is always made (closure_redo_min): where the change (~ dt^2) falls
//! below 1e-3 from one step size to the next, the constant of the time error would jump
//! (not even where the change is 0, level light: with old light the redone step has
//! another E, by 1.5 % in a first step of 8 %, and 0 or 1e-11 is the digits' choice)

bool RadiationVet::ClosureRedo() {
  if (!cln_redo_c.is_allocated() || cln_redo_n < 0) {
    return false;
  }
  if (cln_redo_n == 0) {
    vgd_td0h = Kokkos::create_mirror(HostMemSpace(), vgd_tds);
    Kokkos::deep_copy(vgd_td0h, vgd_tds);
    LcRedo(true);
  }
  HrTdAccept();
  auto start = [&]() {   // I^0 back
    vgd_tdp = RayArr5D();
    vgd_tds = RayArr5D();
    vgd_tds = RayArr5D(Kokkos::view_alloc("vet_hr_tds", Kokkos::WithoutInitializing),
                       vgd_td0h.layout());
    Kokkos::deep_copy(vgd_tds, vgd_td0h);
    LcRedo(false);
  };
  if (LcLower() && cln_redo_n == 0) {   // (the first try once more, as the first)
    start();
    return true;
  }
  auto a = cln_mc, b = cln_redo_c;
  Real d = 0.0, rn[CLN_J + 1][2] = {}, sc[CLN_J + 1] = {};
  for (int n = CLN_D11; n <= CLN_J; ++n) {   // D, H+-, J: the closure's moments
    if (n == CLN_C1) continue;
    Real *r = rn[n];
    Kokkos::parallel_reduce("cln_c0d", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            b.extent(0)*b.extent(2)*b.extent(3)*b.extent(4)),
    KOKKOS_LAMBDA(const int q, Real &x, Real &y) {
      const int n4 = b.extent(4), n3 = b.extent(3), n2 = b.extent(2);
      const int i = q%n4, j = (q/n4)%n3, k = (q/(n4*n3))%n2, m = q/(n4*n3*n2);
      x = fmax(x, fabs(Real(a(m,n,k,j,i)) - Real(b(m,n,k,j,i))) -
                  kRayRound*(Real(a(m,CLN_J,k,j,i)) + Real(b(m,CLN_J,k,j,i))));
      y = fmax(y, fabs(Real(b(m,n,k,j,i))));
    }, Kokkos::Max<Real>(r[0]), Kokkos::Max<Real>(r[1]));
    r[0] = GlobalReduce(r[0], true);
    r[1] = GlobalReduce(r[1], true);
  }
  for (int n = CLN_D11; n <= CLN_J; ++n) {
    if (n == CLN_C1) continue;
    const int n0 = (n < CLN_HP) ? CLN_D11 : ((n < CLN_C1) ? CLN_HP : CLN_J);
    const int n1 = (n < CLN_HP) ? CLN_HP : ((n < CLN_C1) ? CLN_C1 : CLN_J + 1);
    Real s = 0.0;
    for (int t = n0; t < n1; ++t) s = fmax(s, rn[t][1]);
    // (one scale for K's components, one for H+-'s: over its own max one that is zero by
    // symmetry is its round-off over itself)
    if (s > 0.0) d = fmax(d, rn[n][0]/s);
    sc[n] = (s > 0.0) ? 1.0/s : 0.0;
  }
  // (wb_level: two redos, the last one with the reference the one before it measured)
  const bool lvl = fref_lvl && cln_redo_m > 0;
  const bool redo = (d > 1.0e-3 && cln_redo_n < 20) ||
                    (cln_redo_n < (lvl ? std::max(cln_redo_m, 2) : cln_redo_m));
  const Real th = redo ? RedoMix(sc) : 0.0;
  if (global_variable::my_rank == 0) {
    std::printf("%sHRFLUX first-step closure %d: end state's moments change %.3e%s",
                (!redo && d > 1.0e-3) ? "CLEAN WARNING " : "", cln_redo_n, d,
                redo ? ", redone with them" :
                ((d > 1.0e-3) ? " (NOT settled after 20 redos, kept)" : ""));
    if (th > 0.0) std::printf(", %.3f of the last ones", th);
    std::printf("\n");
  }
  if (!redo) {
    cln_redo_c = HistArr5D();
    cln_redo_o = cln_redo_r = decltype(cln_redo_r)();
    cln_redo_n = -2;   // HrTdAccept done
    vgd_td0h = RayArr5D::HostMirror();
    return false;
  }
  start();
  if (cln_redo_r.size() != b.size()) {
    cln_redo_o = decltype(cln_redo_o)(Kokkos::view_alloc("vet_hr_redo_o",
                                      Kokkos::WithoutInitializing), b.layout());
    cln_redo_r = decltype(cln_redo_r)(Kokkos::view_alloc("vet_hr_redo_r",
                                      Kokkos::WithoutInitializing), b.layout());
  }
  // force_reference = wb_level: a redo takes the reference the redo before it measured,
  // as every later step takes a measured one (the pgen's a_ref0 for one step of dt left
  // dt times the two references' difference in the well-balanced pressure: first order in
  // time).  Never the first try's: where gas is set moving at the start its force is off
  // by an amount that does not shrink with dt.
  // The table is not in the checkpoint: FrefLevel(false) applies it to the redone step
  if (fref_lvl && fref_lvl_meas && cln_redo_n > 0) {
    if (fref_lvl_phi) {
      FrefLevelPhi(1, fref_te);
    } else {
      FrefMeasure(fref_te);
    }
    fref_ts.assign(fref_te.size(), 0.0);
    fref_try = true;   // (at the redo's own end time: no rate from the two)
  }
  // (the last redo's closure and residual on the host, one (m, slot) slab at a time
  // through the device: the same arithmetic per value; read only where th > 0)
  const int e2 = b.extent_int(2), e3 = b.extent_int(3), e4 = b.extent_int(4);
  Kokkos::View<HistReal***, Kokkos::LayoutRight, DevMemSpace> so(
      Kokkos::view_alloc("cln_redo_so", Kokkos::WithoutInitializing), e2, e3, e4);
  Kokkos::View<HistReal***, Kokkos::LayoutRight, DevMemSpace> sr(
      Kokkos::view_alloc("cln_redo_sr", Kokkos::WithoutInitializing), e2, e3, e4);
  for (int m = 0; m < b.extent_int(0); ++m) {
    for (int n = 0; n < b.extent_int(1); ++n) {
      // (the (m, slot) slab is contiguous: plain host views over it, as the device's)
      using HSlab = Kokkos::View<HistReal***, Kokkos::LayoutRight, HostMemSpace,
                                 Kokkos::MemoryUnmanaged>;
      HSlab ho(&cln_redo_o(m,n,0,0,0), e2, e3, e4),
          hr(&cln_redo_r(m,n,0,0,0), e2, e3, e4);
      if (th > 0.0) {
        Kokkos::deep_copy(so, ho);
        Kokkos::deep_copy(sr, hr);
      }
      par_for("cln_redo_next", DevExeSpace(), 0, e2 - 1, 0, e3 - 1, 0, e4 - 1,
      KOKKOS_LAMBDA(const int k, const int j, const int i) {
        const Real g = a(m,n,k,j,i), c = b(m,n,k,j,i), r = g - c;
        Real x = g;
        if (th > 0.0) x += th*(Real(so(k,j,i)) + Real(sr(k,j,i)) - x);
        so(k,j,i) = c;
        sr(k,j,i) = r;
        b(m,n,k,j,i) = x;
      });
      Kokkos::deep_copy(ho, so);
      Kokkos::deep_copy(hr, sr);
    }
  }
  EdgeRedo(th);
  Kokkos::fence();
  cln_redo_n += 1;
  return true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ClosureRedoSet
//! \brief a closure redo's step (after its I^0 build): its closure is cln_redo_c, held
//! as the moments at t^n (ClosureExtrap at backward Euler takes them as they are)

void RadiationVet::ClosureRedoSet() {
  // (cln_redo_c over cln_mo: cln_mo takes cln_mn's buffer, the three stay distinct)
  if (cln_redo_c.data() == cln_mo.data()) cln_mo = cln_mn;
  cln_mn = cln_redo_c;   // cycle 0 has no t^n set; a put-back drops this handle again
  cln_tn = pmy_pack->pmesh->time;
  cln_have_n = true;
  cln_have_c = false;
}

}  // namespace radvet
