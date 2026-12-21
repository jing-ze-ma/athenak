//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_fvc_wire.cpp
//! \brief dbg_fvc_wire (TEST only, read only when named): the wiring check of ray_fvc.
//! The E and F rows must read the walk's own outputs (its booked face sums CLN_FX, F2,
//! F3, the cubed sphere's CLN_FH; fvc_dsb, fvc_xn; the cells' mean intensities in vgd_i,
//! ClosureFromSc's moments) and nothing of the path it replaces.  With the key:
//!  - every producer of that path makes NaN instead of its output, where it would make
//!    it: RayFaceSums (face slots of cln_s, cs also CLN_FH .. CLN_F1), FaceHalf (cln_fh),
//!    RayFaceIn (the face_in slots), ClosureFromSc's face slots left for RayFaceSums (and
//!    on the slab with ray_book the book sweep's cell moments), and after each walk the
//!    old sweeps' arrays (book-lite cln_fadd, vgd_bxr; the r-face sums vgd_rgs, vgd_cfs;
//!    the slab's warm exit plane vet_x1ent).  Poisoning arrays nobody reads changes no
//!    bit: the gate (tests/vet_clean geotests.fvc_wire) runs the key on and off, bitwise;
//!  - the rows count their reads: RayFace (the E rows' face sums), FaceRayPi (the F
//!    rows' momentum sums), OldVector's cells that took fvc_dsb and fvc_xn;
//!  - the books' checksum after the walk and as the rows read them (the last rows of the
//!    stage): interior faces (each cell's low faces, cs seam CLN_FH) and a MeshBlock's
//!    high faces in its ghost slots.
//! One line per stage on rank 0: FVCWIRE cycle c stage s builds b face_reads .. .
//!
//!  called from: rays/sc_sph_sweep.cpp (ScSweep), rad_vet_tasks.cpp (StageSolve),
//!    rad_vet_closure_faces.cpp

#include <algorithm>
#include <cstdio>
#include <limits>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"

namespace radvet {

namespace {
template <class V>
void WireNan(const V &v) {
  if (v.span() > 0) {
    Kokkos::deep_copy(DevExeSpace(), v, std::numeric_limits<Real>::quiet_NaN());
  }
}
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FvcWirePoisonSlots
//! \brief cln_s slots s0 .. s0 + ns - 1, every cell (ghosts too): NaN

void RadiationVet::FvcWirePoisonSlots(const int s0, const int ns) {
  auto cs = cln_s;
  const int s1 = std::min(s0 + ns, cs.extent_int(1));
  if (s1 <= s0) {return;}
  const Real pv = std::numeric_limits<Real>::quiet_NaN();
  par_for("vet_fvc_wire_slots", DevExeSpace(), 0, cs.extent_int(0) - 1, s0, s1 - 1, 0,
          cs.extent_int(2) - 1, 0, cs.extent_int(3) - 1, 0, cs.extent_int(4) - 1,
  KOKKOS_LAMBDA(const int m, const int n, const int k, const int j, const int i) {
    cs(m,n,k,j,i) = pv;
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FvcWirePoisonBuild
//! \brief after each walk: the old sweeps' outputs that persist across builds (the walk
//! makes none of them), NaN where allocated

void RadiationVet::FvcWirePoisonBuild() {
  WireNan(cln_fadd);    // book-lite: the x1 / lateral face terms (BookX1*, RayFaceSums)
  WireNan(vgd_bxr);     // book-lite: the shell ring's x1 crossings
  WireNan(vgd_rgs);     // the sweep's r-face scalars (VET_SP_FS, slab x1)
  WireNan(vgd_cfs);     // their Cartesian sums (RayFaceSums)
  WireNan(vet_x1ent);   // the slab's previous exit plane (adaptive sweep's warm start)
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FvcWireBooks
//! \brief checksums of the walk's face slots in cln_s: sum[0] interior cells (low faces
//! CLN_FX, F2, F3, 4 each; the cubed sphere's CLN_FH 8), sum[1] the high faces a
//! MeshBlock books in its ghost slots (i = ie + 1: CLN_FX; j = je + 1: CLN_F2; k = ke + 1:
//! CLN_F3), each value weighted by its place (a moved value shows)

void RadiationVet::FvcWireBooks(Real *sum) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack;
  const int is = id.is, js = id.js, ks = id.ks, n1 = id.nx1, n2 = id.nx2, n3 = id.nx3;
  const int a2 = (n2 > 1) ? 1 : 0, a3 = (n3 > 1) ? 1 : 0;
  const int c1 = n1 + 1, c2 = n2 + a2, c3 = n3 + a3, nt = nmb*c3*c2*c1;
  const bool cub = pmy_pack->pmesh->use_cubed_sphere && cln_s.extent_int(1) >= CLN_FH + 8;
  auto cs = cln_s;
  Real s0 = 0.0, s1 = 0.0;
  Kokkos::parallel_reduce("vet_fvc_wire_books", Kokkos::RangePolicy<>(DevExeSpace(), 0, nt),
  KOKKOS_LAMBDA(const int t, Real &a, Real &b) {
    const int i = t % c1, j = (t/c1) % c2, k = (t/(c1*c2)) % c3, m = t/(c1*c2*c3);
    const bool hi = (i == n1), hj = (j == n2), hk = (k == n3);
    auto wt = [&](const int s) {
      return 1.0 + 0.1*((s*31 + m*17 + k*7 + j*5 + i*3) % 11);
    };
    const int kk = ks + k, jj = js + j, ii = is + i;
    if (!hi && !hj && !hk) {
      for (int q = 0; q < 4; ++q) {
        a += wt(q)*cs(m,CLN_FX+q,kk,jj,ii) + wt(4+q)*cs(m,CLN_F2+q,kk,jj,ii) +
             wt(8+q)*cs(m,CLN_F3+q,kk,jj,ii);
      }
      for (int q = 0; q < 8 && cub; ++q) {a += wt(12+q)*cs(m,CLN_FH+q,kk,jj,ii);}
      return;
    }
    // (a high ghost slot holds one face: exactly one axis past the block)
    if (hi && !hj && !hk) {
      for (int q = 0; q < 4; ++q) {b += wt(q)*cs(m,CLN_FX+q,kk,jj,ii);}
    } else if (hj && !hi && !hk) {
      for (int q = 0; q < 4; ++q) {b += wt(4+q)*cs(m,CLN_F2+q,kk,jj,ii);}
    } else if (hk && !hi && !hj) {
      for (int q = 0; q < 4; ++q) {b += wt(8+q)*cs(m,CLN_F3+q,kk,jj,ii);}
    }
  }, Kokkos::Sum<Real>(s0), Kokkos::Sum<Real>(s1));
  sum[0] = s0;
  sum[1] = s1;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FvcWireReport
//! \brief one line per stage on rank 0 (all ranks' sums): rank 0's walk builds since the last line,
//! the rows' reads of the walk's books, OldVector's cells that took fvc_dsb, fvc_xn, the
//! books' checksums after the last walk and as the rows read them; counts reset

void RadiationVet::FvcWireReport(const int stage) {
  Real c[8] = {0.0, 0.0, fvc_wrh[0], fvc_wrh[1], 0.0, 0.0, 0.0, 0.0};
  if (fvc_wcnt.extent_int(0) >= 2) {
    auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), fvc_wcnt);
    c[0] = h(0);
    c[1] = h(1);
  }
  FvcWireBooks(fvc_wbr);
  c[4] = fvc_wbk[0];
  c[5] = fvc_wbk[1];
  c[6] = fvc_wbr[0];
  c[7] = fvc_wbr[1];
  SumOverRanks(c, 8);
  const Real nb = static_cast<Real>(fvc_wnb);   // (rank 0's walk builds)
  if (global_variable::my_rank == 0) {
    std::printf("FVCWIRE cycle %d stage %d builds %.0f face_reads %.0f mom_reads %.0f "
                "dsb_cells %.0f xn_cells %.0f books_walk %.17g %.17g books_rows %.17g "
                "%.17g\n", pmy_pack->pmesh->ncycle, stage, nb, c[0], c[1], c[2], c[3],
                c[4], c[5], c[6], c[7]);
  }
  if (fvc_wcnt.extent_int(0) >= 2) {Kokkos::deep_copy(fvc_wcnt, 0.0);}
  fvc_wrh[0] = fvc_wrh[1] = 0.0;
  fvc_wnb = 0;
}

}  // namespace radvet
