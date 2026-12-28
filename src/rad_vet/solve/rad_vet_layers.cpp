//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_layers.cpp
//! \brief the faces between layers (2:1 in theta and phi between shells): the coarser
//! cell's face is its finer sub-faces' sum in every flux of the solve, and the books that
//! check it
//!
//!  called from: rad_vet_update.cpp, rays/lc_closure.cpp, rad_vet_rhs.cpp,
//!  rad_vet_solver.cpp (LayerOperatorMatch)
//!  calls into: rad_vet_init.cpp (DevArgs)

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <functional>
#include <type_traits>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "coordinates/coordinates.hpp"
#include "eos/eos.hpp"
#include "hydro/hydro.hpp"
#include "hydro/hydro_mergelat.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_ekinpay.hpp"
#include "rad_vet/grid/rad_vet_reduce.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/solve/rad_vet_flux.hpp"
#include "rad_vet/rad_vet_phase.hpp"
#include "utils/imex_sdirk2.hpp"
#include "utils/p_ledger.hpp"
#include "utils/repro_sum.hpp"
#include "utils/scratch_view.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LayerMatch
//! \brief layered mesh: slot n of the x1 faces at a coarse layer interface := the mean
//! of the fine sub-faces' (spherical polar: area-weighted; mesh_layers.cpp); no-op
//! otherwise

void RadiationVet::LayerMatch(const FaceVars &f, const int n) {
  Mesh *pm = pmy_pack->pmesh;
  if (!pm->layered) return;
  if (n < CLF_NS) {
    pm->play->FixFlux(f.s, n, 1);
  } else {
    pm->play->FixFlux(f.o, n - CLF_NS, 1);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LayerOperatorMatch
//! \brief layered mesh: a coarse cell at a layer interface takes, in w(dst) = A w(src),
//! the mean of the fine sub-faces' flux of w(src) through the interface in place of its
//! own (the operator's form of LayerMatch), so A moves E across the interface by one
//! flux per fine sub-face; no-op otherwise

void RadiationVet::LayerOperatorMatch(const int src, const int dst) {
  Mesh *pm = pmy_pack->pmesh;
  if (!pm->layered) return;
  auto &id = pm->mb_indcs;
  const int is = id.is, ie = id.ie, js = id.js, je = id.je, ks = id.ks, ke = id.ke;
  const int nmb = pmy_pack->nmb_thispack;
  cln_lay = ScratchView<DvceArray5D<Real>>("cln_lay", nmb, 2,
                                            id.nx3 + 2*id.ng*pm->three_d,
                                            id.nx2 + 2*id.ng, id.nx1 + 2*id.ng + 1);
  SolveArgs x = MakeArgs();
  x.fwc = true;
  const SolveArgs *px = DevArgs(x, 0);
  auto lay = cln_lay;
  auto rl = pm->play->Roles();
  auto w = cln_w;
  par_for("cln_layf", DevExeSpace(), 0, nmb - 1, 0, 1, ks, ke, js, je,
  KOKKOS_LAMBDA(const int m, const int s, const int k, const int j) {
    if (rl(2*m + s, 0) == 0) return;
    const int i = s ? ie + 1 : is;
    const Real f = FaceFlux(*px, src, 0, m, k, j, i, false);
    lay(m,0,k,j,i) = f;
    lay(m,1,k,j,i) = f;
  });
  pm->play->FixFlux(cln_lay, 0, 1);   // the coarse faces: the fine sub-faces' mean
  const Real h = x.h;
  par_for("cln_layc", DevExeSpace(), 0, nmb - 1, 0, 1, ks, ke, js, je,
  KOKKOS_LAMBDA(const int m, const int s, const int k, const int j) {
    if (rl(2*m + s, 0) != 2) return;
    const int i = s ? ie : is, f = s ? ie + 1 : is;
    w(m,dst,k,j,i) += (s ? h : -h)*DivW(*px, 0, m, k, j, i, s)*
                      (lay(m,0,k,j,f) - lay(m,1,k,j,f));
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LayerSlopeRHS
//! \brief layered mesh: the right-hand side takes the coarse cells' limited slope.
//! The Krylov operator's ghosts across an interface are piecewise constant (a linear
//! M-matrix); the pass's E (CLW_EK) with the minmod slope of the coarse cells moves
//! each fine sub-face's flux by c (E sloped - E constant) of its ghost, the coarse row
//! the mean of its sub-faces' (as LayerOperatorMatch); no-op otherwise

void RadiationVet::LayerSlopeRHS() {
  Mesh *pm = pmy_pack->pmesh;
  if (!pm->layered) return;
  auto &id = pm->mb_indcs;
  const int is = id.is, ie = id.ie, js = id.js, je = id.je, ks = id.ks, ke = id.ke;
  const int nmb = pmy_pack->nmb_thispack;
  const int n3 = id.nx3 + 2*id.ng*pm->three_d, n2 = id.nx2 + 2*id.ng;
  const int n1 = id.nx1 + 2*id.ng;
  cln_lay = ScratchView<DvceArray5D<Real>>("cln_lay", nmb, 2, n3, n2, n1 + 1);
  cln_lays = ScratchView<DvceArray5D<Real>>("cln_lays", nmb, 2, n3, n2, n1);
  auto w = cln_w;
  auto es = cln_lays;
  par_for("cln_laysc", DevExeSpace(), 0, nmb - 1, 0, n3 - 1, 0, n2 - 1, 0, n1 - 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    es(m,0,k,j,i) = w(m,CLW_EK,k,j,i);
    es(m,1,k,j,i) = w(m,CLW_EK,k,j,i);
  });
  // (one exchange: component 0 sloped ghosts, 1 constant ghosts)
  pm->play->FillCC(cln_lays, nullptr, -1, nullptr, 0, 2, true, -1, true, 1);
  SolveArgs x = MakeArgs();
  const SolveArgs *px = DevArgs(x, 0);
  auto lay = cln_lay;
  auto rl = pm->play->Roles();
  Kokkos::deep_copy(DevExeSpace(), lay, 0.0);
  par_for("cln_laysf", DevExeSpace(), 0, nmb - 1, 0, 1, ks, ke, js, je,
  KOKKOS_LAMBDA(const int m, const int s, const int k, const int j) {
    if (rl(2*m + s, 0) != 1) return;
    const int f = s ? ie + 1 : is, g = s ? ie + 1 : is - 1;   // the face, its ghost cell
    Real al, ar;
    FaceWeights(*px, 0, m, k, j, f, al, ar);
    lay(m,0,k,j,f) = (s ? ar : al)*(es(m,0,k,j,g) - es(m,1,k,j,g));
  });
  pm->play->FixFlux(cln_lay, 0, 1);   // the coarse faces: their sub-faces' mean
  const Real h = x.h;
  par_for("cln_laysb", DevExeSpace(), 0, nmb - 1, 0, 1, ks, ke, js, je,
  KOKKOS_LAMBDA(const int m, const int s, const int k, const int j) {
    if (rl(2*m + s, 0) == 0) return;
    const int i = s ? ie : is, f = s ? ie + 1 : is;
    w(m,CLW_B,k,j,i) -= (s ? h : -h)*DivW(*px, 0, m, k, j, i, s)*lay(m,0,k,j,f);
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LayerShare
//! \brief layered mesh, after the F solve: a coarse interface face's momentum term
//! (CLF_PT) such that the coarse cell takes what its fine sub-faces leave: each
//! sub-face's T (V_f + V_g)/2 less the fine cell's share (FaceShare; V_g its ghost, the
//! coarse cell's part over it), summed by LayerBV::FixFlux as sum R/V_g (its weights are
//! the ghosts' volume fractions), so the radial momentum telescopes as p_ledger books it

void RadiationVet::LayerShare(const SolveArgs &x) {
  Mesh *pm = pmy_pack->pmesh;
  auto &id = pm->mb_indcs;
  const int is = id.is, ie = id.ie, js = id.js, je = id.je, ks = id.ks, ke = id.ke;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  auto ro = pm->play->Roles();
  auto &f = cln_fc1.s;
  auto r = ScratchView<DvceArray5D<Real>>("cln_lsh", nmb1 + 1, 1, f.extent_int(2),
                                          f.extent_int(3), f.extent_int(4));
  // every face's T = (F - G)/c^2 + h (div(D E) - N1) of the solution over its Phi, which
  // the write-back is done with (FaceMomentumChange's x.fa)
  for (int d = 0; d < x.nf; ++d) {
    const int dk = (d == 2), dj = (d == 1), di = (d == 0);
    auto ft = x.fc[d];
    par_for("cln_lsht", DevExeSpace(), 0, nmb1, ks, ke+dk, js, je+dj, is, ie+di,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      if (IsBoundaryFace(x, d, m, k, j, i)) return;
      ft(m,CLF_PT,k,j,i) = (ft(m,CLF_N,k,j,i) - ft(m,CLF_G,k,j,i))/(x.c*x.c) +
                           x.h*FaceStressCall(x, CLW_X, d, m, k, j, i, true) -
                           x.h*ft(m,CLF_N+1,k,j,i);
    });
  }
  auto fc = x.fc[0];
  for (int c = 1; c <= 2; ++c) {   // (1: the finer sides' remainders, 2: the coarser)
    par_for("cln_lsh", DevExeSpace(), 0, nmb1, 0, 1, ks, ke, js, je,
    KOKKOS_LAMBDA(const int m, const int s, const int k, const int j) {
      if (ro(2*m + s,0) != c) return;
      const int i = s ? ie + 1 : is, ic = s ? ie : is, ig = s ? ie + 1 : is - 1;
      const Real w = FaceShare(x, 0, m, k, j, ic, s), t = fc(m,CLF_PT,k,j,i);
      const Real v = CellVolume(x, m, k, j, ic), vg = CellVolume(x, m, k, j, ig);
      if (c == 1) {
        r(m,0,k,j,i) = t*(0.5*(v + vg) - w*v)/vg;
      } else {
        fc(m,CLF_PT,k,j,i) = (w > 0.0) ? r(m,0,k,j,i)/w : 0.0;
      }
    });
    if (c == 1) pm->play->FixFlux(r, 0, 1);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LayerBook
//! \brief dbg_lay_book: own(m,0,k,j,i) at i = is, ie + 1 the rays' energy flux through
//! the MeshBlock's end faces from its own side's sums; prints the largest difference
//! between a coarse interface face's and the area mean of its fine sub-faces', over the
//! largest flux.  A coarse face without an own sum (NaN: below the ray cut) is left out;
//! nothing printed if none has one

void RadiationVet::LayerBook(const DvceArray5D<Real> &own) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, ie = id.ie, js = id.js, ks = id.ks, n2 = id.nx2, n3 = id.nx3;
  const int nmb = pmy_pack->nmb_thispack;
  auto ro = pmy_pack->pmesh->play->Roles();
  DvceArray5D<Real> mean("lay_book", own.extent(0), 1, own.extent(2), own.extent(3),
                         own.extent(4));
  Kokkos::deep_copy(mean, own);
  pmy_pack->pmesh->play->FixFlux(mean, 0, 1);
  Real d = 0.0, f = 0.0, n = 0.0;
  Kokkos::parallel_reduce("lay_book_max", Kokkos::RangePolicy<DevExeSpace>(0,
                          2*nmb*n3*n2),
  KOKKOS_LAMBDA(const int t, Real &a, Real &b, Real &c) {
    const int s = t/(n3*n2), j = js + t % n2, k = ks + (t/n2) % n3, m = s/2;
    if (ro(s,0) != 2) {return;}
    const int i = (s % 2) ? ie + 1 : is;
    const Real u = own(m,0,k,j,i), v = mean(m,0,k,j,i);
    if (Kokkos::isnan(u)) {return;}
    a = fmax(a, Kokkos::isfinite(u - v) ? fabs(u - v) : INFINITY);
    b = fmax(b, fabs(v));
    c += 1.0;
  }, Kokkos::Max<Real>(d), Kokkos::Max<Real>(f), Kokkos::Sum<Real>(n));
  d = GlobalReduce(d, true);
  f = GlobalReduce(f, true);
  n = GlobalReduce(n, false);
  if (global_variable::my_rank == 0 && n > 0.0) {
    std::printf("LAYBOOK cycle %d coarse face's own sum vs fine mean, %.0f faces: max "
                "change %.6e max |FX| %.6e rel %.6e\n", pmy_pack->pmesh->ncycle, n, d, f,
                (f > 0.0) ? d/f : 0.0);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LayerRowBook
//! \brief dbg_lay_book: the solution's energy flux through the layer interfaces summed on
//! the coarse sides against the fine sides, each with its own face areas

void RadiationVet::LayerRowBook(const FaceVars &fc) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, ie = id.ie, js = id.js, ks = id.ks, n2 = id.nx2, n3 = id.nx3;
  const int nmb = pmy_pack->nmb_thispack;
  auto ro = pmy_pack->pmesh->play->Roles();
  auto a1 = pmy_pack->pcoord->area.x1f;
  auto s_ = fc.s;
  Real v[3] = {0.0, 0.0, 0.0};
  Kokkos::parallel_reduce("lay_rowbook", Kokkos::RangePolicy<DevExeSpace>(0, 2*nmb*n3*n2),
  KOKKOS_LAMBDA(const int t, Real &a, Real &b, Real &c) {
    const int s = t/(n3*n2), j = js + t % n2, k = ks + (t/n2) % n3, m = s/2;
    const int i = (s % 2) ? ie + 1 : is, r = ro(s,0);
    if (r == 0) {return;}
    const Real q = a1(m,k,j,i)*s_(m,CLF_N,k,j,i);
    if (r == 2) {a += q;} else {b += q;}
    c += fabs(q);
  }, Kokkos::Sum<Real>(v[0]), Kokkos::Sum<Real>(v[1]), Kokkos::Sum<Real>(v[2]));
  for (Real &q : v) {q = GlobalReduce(q, false);}
  if (global_variable::my_rank == 0 && v[2] > 0.0) {
    std::printf("LAYROW cycle %d the rows' energy flux, coarse sides %.12e fine sides "
                "%.12e rel %.3e\n", pmy_pack->pmesh->ncycle, v[0], v[1],
                fabs(v[0] - v[1])/(0.5*v[2]));
  }
}

}  // namespace radvet
