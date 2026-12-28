//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file lc_edges.cpp
//! \brief the shells that the lines hang on: the lowest one held, and those where a
//! family of tangents starts, which follow the edges of the light
//!
//!  called from: rays/lc_pass.cpp, rays/lc_setup.cpp
//!  calls into: rays/lc_setup.cpp (LcSetup)

#include <cmath>
#include <cstdio>
#include <algorithm>
#include <string>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rays/lc_data.hpp"
#include "rad_vet/closure/rays/lc_geo.hpp"
#include "utils/repro_sum.hpp"
#include "utils/x1_rows.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn int RadiationVet::LcBase
//! \brief the lines' first shell for the present cut

int RadiationVet::LcBase() const {
  const int c = cln_rcut_on ? cln_rcut : 0;
  // (even: a moved base passes whole pairs of shells)
  return std::max(0, c - 1 - std::max(cln_rcut_pad, 1)) & ~1;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcMove
//! \brief the lines anew, from shell i0 up: they cross the cells elsewhere.  Nothing they
//! need of the past lies on them (LcLoad)

void RadiationVet::LcMove(const int i0) {
  const int j0 = lcs->i0;
  lcs = nullptr;
  lc_lags.clear();   // (they lie on the old lines)
  lc_ends.clear();
  lc_np = nullptr;
  LcSetup(i0);
  if (global_variable::my_rank == 0 && cln_verbose > 0) {
    std::printf("CLEAN ray TD re-make cycle %d base %d -> %d (cut %d): new lines\n",
                pmy_pack->pmesh->ncycle, j0, i0, vray_icut);
  }
}

//----------------------------------------------------------------------------------------
//! \fn std::vector<Real> RadiationVet::LcEdgeLight
//! \brief the mean light of the lines tangent to each shell (1: opaque), 0 at the top.
//! The edge of an uneven star is wider than one column's, and its shells' mean opacity is
//! their clumps', whose edge lies further out: the light is averaged, not the opacity.  A
//! cell's line has the depth chi l, l the path that the typical column (the mean of ln
//! chi) gives a line tangent to that shell.  top: the face above which no cell has a
//! light of q

std::vector<Real> RadiationVet::LcEdgeLight(const Real q, int &top) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const std::vector<Real> &rf = lc_rfa;
  const int is = id.is, ie = id.ie, nx1 = id.nx1, nsh = rf.size() - 1;
  auto row = x1rows::Of(pmy_pack);
  auto v = vray_cs;
  auto vol = pmy_pack->pcoord->volume;
  DvceArray1D<Real> l("lc_edge_l", nsh);
  std::vector<Real> s, x(nsh);
  for (int n = 0; n < 2; ++n) {
    const bool lit = (n == 1);
    repro::ShellSums("lc_edge_sum", 2, is + nsh, pmy_pack->nmb_thispack, id.ks, id.ke,
                     id.js, id.je, is, is + nsh - 1,
                     KOKKOS_LAMBDA(const int q, const int m, const int k, const int j,
                                   const int g) {
      const int i = g - nx1*row(m);
      if (i < is || i > ie) {return 0.0;}
      const Real c = v(m,0,k,j,i);
      return vol(m,k,j,i)*((q == 1) ? 1.0 : lit ? 1.0 - exp(-exp(c)*l(g-is)) : c);
    }, s, true);
    if (lit) {break;}
    for (int i = 0; i < nsh; ++i) {x[i] = exp(s[is+i]/s[is+nsh+is+i]);}
    auto h = Kokkos::create_mirror_view(l);
    for (int i = 0; i < nsh; ++i) {
      const Real y = rf[i]*rf[i];
      Real d = 0.0;
      for (int q = i; q < nsh; ++q) {
        d += 2.0*x[q]*(sqrt(rf[q+1]*rf[q+1] - y) - sqrt(std::max(0.0, rf[q]*rf[q] - y)));
      }
      h(i) = d/x[i];
    }
    Kokkos::deep_copy(l, h);
  }
  std::vector<Real> I(nsh + 1, 0.0);
  for (int i = 0; i < nsh; ++i) {I[i] = s[is+i]/s[is+nsh+is+i];}
  Kokkos::parallel_reduce("lc_edge_top", Kokkos::MDRangePolicy<DevExeSpace,
                          Kokkos::Rank<4>>(DevExeSpace(), {0, id.ks, id.js, is},
                          {pmy_pack->nmb_thispack, id.ke + 1, id.je + 1, ie + 1}),
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, int &t) {
    const int g = i - is + nx1*row(m);
    if (1.0 - exp(-exp(v(m,0,k,j,i))*l(g)) >= q) {t = Kokkos::max(t, g + 1);}
  }, Kokkos::Max<int>(top));
  top = std::max(top, 0);   // (no such cell: the reducer's smallest int)
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, &top, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
#endif
  return I;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LcRimMove
//! \brief where families of tangents start at the star's edge for the next lines
//! (lc::Edges), from the opacity of the light now made.  Those held stay until the light
//! changes by twice the step over one of their families, or something shines or shades
//! beyond the narrow ones: a photosphere that breathes does not draw new lines at every
//! breath.  In the restart file: the held ones are not a function of the state

void RadiationVet::LcRimMove() {
  const std::vector<Real> &rf = lc_rfa;
  constexpr Real dI = 0.0125;   // (the error of J that a family may make)
  const Real fd = SQR(lc_ang)/8.0;
  int top = 0;
  const std::vector<double> I = LcEdgeLight(dI, top);
  const Real m = lc_rimk ? lc::EdgeStep(rf, I, lc_rim) : 1.0;
  if (lc_rimk && m <= 2.0*dI && lc::EdgeFine(rf, fd, top, lc_rim)) {
    LcRimTell();   // (a repeated step has its own back)
    return;
  }
  lc_rim = lc::Edges(rf, I, fd, dI, top);
  lc_rimk = true;
  LcRimTell();
  if (global_variable::my_rank == 0 && cln_verbose > 0) {
    std::printf(
        "CLEAN ray edge cycle %d (J of a family wrong by up to %.4f, light below face "
        "%d): starts%s\n",
        pmy_pack->pmesh->ncycle, m, top,
        pin_lc_->GetString("rad_vet", "ray_lc_rim_now").c_str());
    std::printf("CLEAN ray edge light, shells with .02 to .98:");
    for (size_t i = 0; i < I.size(); ++i) {
      if (I[i] > 0.02 && I[i] < 0.98) {
        std::printf(" %d:%.2f", static_cast<int>(i), I[i]);
      }
    }
    std::printf("\n");
  }
}

// the starts at the edge into the restart file
void RadiationVet::LcRimTell() {
  std::string s = "at";
  for (int i : lc_rim) {s += "_" + std::to_string(i);}
  pin_lc_->SetString("rad_vet", "ray_lc_rim_now", s);
}

}  // namespace radvet
