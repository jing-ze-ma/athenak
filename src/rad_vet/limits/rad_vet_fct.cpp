//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_fct.cpp
//! \brief Zalesak-limited face energy fluxes of the stage increment and the write-back
//! (Time2FaceFct, WbFct), and the face flux memory.
//!
//!  called from: rad_vet_imex.cpp, rad_vet_ledger.cpp (Time2FctSlot),
//!  rad_vet_restart.cpp (FluxMemoryRetry), rad_vet_update.cpp (WbFct)
//!  calls into: rad_vet_geometry.cpp (MeshBlock0Dx), rad_vet_init.cpp,
//!  rad_vet_bvals.cpp (GhostFill)

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <utility>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "utils/scratch_view.hpp"
#include "bvals/bvals.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "utils/par_for_lb.hpp"
#include "eos/eos.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FluxMemoryKeep
//! \brief the face flux memory d (CLF_N + 3) at the stage-loop start into CLF_DS (save)
//! or back (a rejected stage's write-backs are discarded)

void RadiationVet::FluxMemoryKeep(const bool save) {
  if (!cln_init) InitArrays();
  auto AL = Kokkos::ALL;
  for (auto fc : {cln_fc1, cln_fc2, cln_fc3}) {
    auto d = Kokkos::subview(fc.s, AL, CLF_N + 3, AL, AL, AL);
    auto s = Kokkos::subview(fc.s, AL, CLF_DS, AL, AL, AL);
    if (save) {Kokkos::deep_copy(s, d);} else {Kokkos::deep_copy(d, s);}
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FluxMemoryInc
//! \brief the memory d of a sdirk2 stage's old vector: the stage start state (stage 2:
//! w1 d^n + w0 Y1) plus c1 K1 + c2 K2 of d's own slopes (CLF_KD, CLF_KD + 1), as every
//! other component of the integrated state

void RadiationVet::FluxMemoryInc(const bool two, const Real c1, const Real c2,
                                 const Real w1, const Real w0) {
  for (auto fc : {cln_fc1, cln_fc2, cln_fc3}) {
    par_for("cln_dinc", DevExeSpace(), 0, fc.extent_int(0) - 1, 0, fc.extent_int(2) - 1,
            0, fc.extent_int(3) - 1, 0, fc.extent_int(4) - 1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      Real d = fc(m,CLF_N+3,k,j,i) + c1*fc(m,CLF_KD,k,j,i);
      if (two) d += w1*fc(m,CLF_DS,k,j,i) + (w0 - 1.0)*fc(m,CLF_N+3,k,j,i) +
                    c2*fc(m,CLF_KD+1,k,j,i);
      fc(m,CLF_N+3,k,j,i) = d;
    });
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FluxMemoryRetry
//! \brief dt_retry: the memory d and its slope K1 (CLF_N + 3, CLF_KD), the only face
//! values a cycle takes from the last one: d to / from CLF_DS (FluxMemoryKeep: d at the
//! stage-loop start, the cycle's), K1 to / from cln_rstd

void RadiationVet::FluxMemoryRetry(const bool save) {
  const int nmb = cln_fc1.extent_int(0);
  if (nmb == 0) return;
  auto AL = Kokkos::ALL;
  if (save && (cln_rstd.extent_int(0) != nmb || cln_rstd.extent_int(1) != 3)) {
    cln_rstd = DvceArray5D<Real>();   // (a restart's 6 slots: InitArrays has read them)
    RV_REALLOC(cln_rstd, nmb, 3, cln_fc1.extent_int(2), cln_fc1.extent_int(3),
                    cln_fc1.extent_int(4));
  }
  if (cln_rstd.extent_int(0) != nmb || cln_rstd.extent_int(1) != 3) return;
  FluxMemoryKeep(save);
  for (int e = 0; e < 3; ++e) {
    auto d = Kokkos::subview((e == 0) ? cln_fc1.s : ((e == 1) ? cln_fc2.s : cln_fc3.s),
                             AL, CLF_KD, AL, AL, AL);
    auto r = Kokkos::subview(cln_rstd, AL, e, AL, AL, AL);
    if (save) {Kokkos::deep_copy(r, d);} else {Kokkos::deep_copy(d, r);}
  }
}

//----------------------------------------------------------------------------------------
//! \fn void LayerSplit
//! \brief layered mesh, the limiters WbFct and Time2FaceFct: a fine sub-face of a 1:2 x1
//! interface (side s of its MeshBlock, flux f, r the fine cell's R) into lw: 0 what r
//! withholds of a flux into the coarse cell, 1 the flux out of it.  LayerBV::FixFlux sums
//! both to the coarse face, whose outflow is gross (the sub-faces' signs may differ) and
//! whose withheld flux is lw_0 + (1 - R_coarse) lw_1: the sub-faces' sum, so E telescopes

KOKKOS_INLINE_FUNCTION
void LayerSplit(const DvceArray5D<Real> &lw, const int m, const int k, const int j,
                const int i, const int s, const Real f, const Real r) {
  const Real fi = s ? fmax(f, 0.0) : fmin(f, 0.0);
  lw(m,0,k,j,i) = (1.0 - r)*fi;
  lw(m,1,k,j,i) = f - fi;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::WbFct
//! \brief Zalesak limit of the written faces' energy flux Phi (fp 0..2) so that
//! E > e_floor after the write-back by construction.  A cell's E is Q - P: Q its E
//! without face transport (fp 3, less e_floor and round-off) plus inflow, P its outflow.
//! A cell with Q - R P not > 0 takes R = min(1, (1 - 1e-12) Q/P) (0, counted 'left',
//! where Q <= 0); each face takes its donor's R; rounds until no R falls (a fallen R
//! carries its sign bit: the next round evaluates only its neighbours).  The limited
//! faces' (1 - s) Phi leave qf (CLW_Q), pf, the face F (that Phi) and the x1
//! boundary ledger.

void RadiationVet::WbFct(const SolveArgs &x, const SolveArgs *px,
                         const DvceArray5D<Real> &fp, const bool pfo,
                         const DvceArray5D<Real> &pf) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, ie = id.ie, js = id.js, je = id.je, ks = id.ks, ke = id.ke;
  const int nmb1 = pmy_pack->nmb_thispack - 1, nf = x.nf;
  if (iw.extent_int(1) <= Time2FctSlot(1)) {
    RadVetFatal("<rad_vet>/clean_wb_fct needs time2_face_fct's iw slots");
  }
  auto iw_ = iw;
  const int ca = Time2FctSlot(0), cb = Time2FctSlot(1);
  for (const int c : {ca, cb}) {   // R = 1, ghosts too: physical ones stay unlimited
    Kokkos::deep_copy(DevExeSpace(), Kokkos::subview(iw, Kokkos::ALL, c, Kokkos::ALL,
                      Kokkos::ALL, Kokkos::ALL), 1.0);
  }
  // layered mesh: a coarse x1 interface face takes its fine sub-faces' sums (LayerSplit)
  const bool lay = pmy_pack->pmesh->layered;
  const auto ro = lay ? pmy_pack->pmesh->play->Roles() : DvceArray2D<int>();
  const DvceArray5D<Real> lw = !lay ? DvceArray5D<Real>() :
      ScratchView<DvceArray5D<Real>>("cln_wbf_lw", nmb1 + 1, 2, fp.extent_int(2),
                                     fp.extent_int(3), fp.extent_int(4));
  auto lfix = [&](const int c) {   // (slot c's R)
    if (!lay) return;
    par_for("cln_wbf_lwf", DevExeSpace(), 0, nmb1, 0, 1, ks, ke, js, je,
    KOKKOS_LAMBDA(const int m, const int s, const int k, const int j) {
      if (ro(2*m + s,0) != 1) return;
      const int i = s ? ie + 1 : is;
      LayerSplit(lw, m, k, j, i, s, fp(m,0,k,j,i), fabs(iw_(m,c,k,j,i-s)));
    });
    pmy_pack->pmesh->play->FixFlux(lw);
  };
  // (the coarse side of a 1:2 x1 interface, lower / upper face of cell i)
  auto cif = KOKKOS_LAMBDA(const int n, const int m, const int i, const int s) {
    return lay && n == 0 && i == (s ? ie : is) && ro(2*m + s,0) == 2;
  };
  // a cell's Q and P at the donors' R in slot c; a face's scale, its donor's R in ca
  auto qp = KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, const int c,
                          Real &q, Real &po) {
    const SolveArgs &x = *px;
    q = fp(m,3,k,j,i);
    po = 0.0;
    for (int n = 0; n < nf; ++n) {
      const int dk = (n == 2), dj = (n == 1), di = (n == 0);
      const Real al = x.h*DivW(x, n, m, k, j, i, 0), ah = x.h*DivW(x, n, m, k, j, i, 1);
      const Real gl = al*fp(m,n,k,j,i);   // + = in
      const Real gh = ah*fp(m,n,k+dk,j+dj,i+di);
      if (cif(n, m, i, 0)) {   // (gross: the outflow o, the limited inflow)
        const Real o = -al*lw(m,1,k,j,i);
        po += o;
        q += gl + o - al*lw(m,0,k,j,i);
      } else if (gl > 0.0) {q += fabs(iw_(m,c,k-dk,j-dj,i-di))*gl;} else {po -= gl;}
      if (cif(n, m, i, 1)) {
        const Real o = ah*lw(m,1,k,j,i+1);
        po += o;
        q += o - gh + ah*lw(m,0,k,j,i+1);
      } else if (gh > 0.0) {po += gh;} else {q -= fabs(iw_(m,c,k+dk,j+dj,i+di))*gh;}
    }
  };
  auto sf = KOKKOS_LAMBDA(const int n, const int m, const int k, const int j,
                          const int i) {
    const Real f = fp(m,n,k,j,i);
    return (f > 0.0) ? iw_(m,ca,k-(n == 2),j-(n == 1),i-(n == 0)) :
                       ((f < 0.0) ? iw_(m,ca,k,j,i) : 1.0);
  };
  const int n1 = ie - is + 1, nji = (je - js + 1)*n1, nkji = (ke - ks + 1)*nji;
  // cell (m,k,j,i)'s new R from the R of slot c (rc: its own), < 0 (the sign bit) if it
  // fell, else rc
  auto fall = KOKKOS_LAMBDA(const int m, const int k, const int j, const int i,
                            const int c, const Real rc) {
    Real q, po;
    qp(m, k, j, i, c, q, po);
    const Real rq = (q > 0.0 && po > 0.0) ? fmin(1.0, (1.0 - 1.0e-12)*q/po) : 0.0;
    return (!(q - rc*po > 0.0) && rq < rc) ? -rq : rc;
  };
  // the cells whose R fell in a round, as a set: the next round evaluates their
  // neighbours and the cells at a ghost that fell (its sign bit).  Each round reads the R
  // of the last one only, so neither the list's order nor a cell met twice matters; more
  // than cap cells: the round goes over all cells (the same R)
  const int nc = (nmb1 + 1)*nkji, cap = nc/16;
  auto lst = ScratchView<DvceArray2D<int>>("cln_wbf_l", 2, std::max(cap, 1));
  auto cnt = ScratchView<DvceArray1D<int>>("cln_wbf_n", 1);
  const int n2 = je - js + 1, n3 = ke - ks + 1;
  const int sf1 = n3*n2, sf2 = (nf > 1) ? n3*n1 : 0, sf3 = (nf > 2) ? n2*n1 : 0;
  const int nsh = 2*(sf1 + sf2 + sf3);   // (a MeshBlock's cells at its faces)
  int nr = 0, sa = ca, sb = cb, nl = cap + 1, lo = 0;   // (nl: the cells of list lo)
  for (; nr < 4096; ++nr) {   // R only falls: until none newly limited
    lfix(sa);
    Real nv = 0.0;
    const bool all = (nr == 0), full = (nl > cap);
    const int ln = 1 - lo;
    Kokkos::deep_copy(DevExeSpace(), cnt, 0);
    if (full) {
      Kokkos::parallel_reduce("cln_wbfr", SolveRp256(DevExeSpace(), 0, nc),
      KOKKOS_LAMBDA(const int idx, Real &a) {
        const int m = idx/nkji, k = ks + (idx%nkji)/nji, j = js + (idx%nji)/n1;
        const int i = is + idx%n1;
        const Real rc = fabs(iw_(m,sa,k,j,i));
        // (a coarse interface cell always: its ghosts don't carry each fine cell's mark)
        bool act = all || cif(0, m, i, 0) || cif(0, m, i, 1);
        for (int n = 0; n < nf && !act; ++n) {
          const int dk = (n == 2), dj = (n == 1), di = (n == 0);
          act = Kokkos::signbit(iw_(m,sa,k-dk,j-dj,i-di)) ||
                Kokkos::signbit(iw_(m,sa,k+dk,j+dj,i+di));
        }
        const Real r = act ? fall(m, k, j, i, sa, rc) : rc;
        iw_(m,sb,k,j,i) = r;
        if (!Kokkos::signbit(r)) return;
        a += 1.0;
        const int l = Kokkos::atomic_fetch_add(&cnt(0), 1);
        if (l < cap) lst(ln,l) = idx;
      }, Kokkos::Sum<Real>(nv));
      Time2FctHalo(sb);
      std::swap(sa, sb);
    } else {
      // (the new R in slot sb first, whose old value of the cell is larger: the first of
      // a cell's visits finds it there and lists the cell)
      Kokkos::parallel_reduce("cln_wbfl_r", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                              2*nf*nl + (nmb1 + 1)*nsh),
      KOKKOS_LAMBDA(const int t, Real &a) {
        int m, k, j, i;
        if (t < 2*nf*nl) {   // (neighbour q of cell l of the list)
          const int l = t/(2*nf), q = t%(2*nf), n = q/2, s = 2*(q%2) - 1;
          const int idx = lst(lo,l);
          m = idx/nkji;
          k = ks + (idx%nkji)/nji + s*(n == 2);
          j = js + (idx%nji)/n1 + s*(n == 1);
          i = is + idx%n1 + s*(n == 0);
          if (k < ks || k > ke || j < js || j > je || i < is || i > ie) return;
        } else {             // (a cell at a MeshBlock's face, by its ghost)
          int r = t - 2*nf*nl;
          m = r/nsh;
          r -= m*nsh;
          const int s = (r >= nsh/2);
          r -= s*(nsh/2);
          int n = 0;
          if (r < sf1) {
            k = ks + r/n2, j = js + r%n2, i = s ? ie : is;
          } else if (r < sf1 + sf2) {
            r -= sf1, n = 1;
            k = ks + r/n1, j = s ? je : js, i = is + r%n1;
          } else {
            r -= sf1 + sf2, n = 2;
            k = s ? ke : ks, j = js + r/n1, i = is + r%n1;
          }
          const int d = 2*s - 1;
          if (!Kokkos::signbit(iw_(m,sa,k+d*(n == 2),j+d*(n == 1),i+d*(n == 0))) &&
              !cif(n, m, i, s)) return;
        }
        const Real r = fall(m, k, j, i, sa, fabs(iw_(m,sa,k,j,i)));
        if (!Kokkos::signbit(r)) return;
        if (Kokkos::atomic_exchange(&iw_(m,sb,k,j,i), r) == r) return;
        a += 1.0;
        const int l = Kokkos::atomic_fetch_add(&cnt(0), 1);
        if (l < cap) lst(ln,l) = (((m*n3 + k - ks)*n2) + j - js)*n1 + i - is;
      }, Kokkos::Sum<Real>(nv));
      const int nn = static_cast<int>(nv);
      par_for("cln_wbfl_s", DevExeSpace(), 0, nl - 1, KOKKOS_LAMBDA(const int l) {
        const int idx = lst(lo,l), m = idx/nkji, k = ks + (idx%nkji)/nji;
        const int j = js + (idx%nji)/n1, i = is + idx%n1;
        iw_(m,sa,k,j,i) = fabs(iw_(m,sa,k,j,i));
      });
      if (nn <= cap) {
        par_for("cln_wbfl_s", DevExeSpace(), 0, nn - 1, KOKKOS_LAMBDA(const int l) {
          const int idx = lst(ln,l), m = idx/nkji, k = ks + (idx%nkji)/nji;
          const int j = js + (idx%nji)/n1, i = is + idx%n1;
          iw_(m,sa,k,j,i) = iw_(m,sb,k,j,i);
        });
      } else {   // (a cell's sb below its sa: this round's)
        SolveFor("cln_wbfl_s", nmb1, ks, ke, js, je, is, ie,
        KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
          const Real r = iw_(m,sb,k,j,i);
          if (fabs(r) < fabs(iw_(m,sa,k,j,i))) iw_(m,sa,k,j,i) = r;
        });
      }
      Time2FctHalo(sa);
    }
    nl = static_cast<int>(nv);
    lo = ln;
    if (!(GlobalReduce(nv, false) > 0.0)) break;
  }
  if (nr == 4096) {
    ZalesakCapWarn("clean_wb_fct", pmy_pack->pmesh->ncycle, t2_solve);
  }
  if (sa != ca) {   // the last round's R, no sign bit set, ghosts too
    Kokkos::deep_copy(DevExeSpace(), Kokkos::subview(iw, Kokkos::ALL, ca, Kokkos::ALL,
                      Kokkos::ALL, Kokkos::ALL), Kokkos::subview(iw, Kokkos::ALL, sa,
                      Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
  }
  if (nr == 0) return;   // nothing limited: bitwise
  lfix(ca);
  // a face's withheld flux: (1 - its donor's R) Phi, at coarse interface faces from lw
  auto wh = KOKKOS_LAMBDA(const int n, const int m, const int k, const int j,
                          const int i) {
    const int s = (i > ie);
    return (cif(n, m, i - s, s)) ?
           lw(m,0,k,j,i) + (1.0 - iw_(m,ca,k,j,i-s))*lw(m,1,k,j,i) :
           (1.0 - sf(n, m, k, j, i))*fp(m,n,k,j,i);
  };
  Real lv[2] = {0.0, 0.0};   // 'left': not > 0 at R; the outflow the limit kept
  Kokkos::parallel_reduce("cln_wbfl", SolveRp256(DevExeSpace(), 0, (nmb1 + 1)*nkji),
  KOKKOS_LAMBDA(const int idx, Real &a, Real &b) {
    const SolveArgs &x = *px;
    const int m = idx/nkji, k = ks + (idx%nkji)/nji, j = js + (idx%nji)/n1;
    const int i = is + idx%n1;
    Real q, po;
    qp(m, k, j, i, ca, q, po);
    const Real rc = iw_(m,ca,k,j,i);
    if (!(q - rc*po > 0.0)) a += 1.0;
    b += (1.0 - rc)*po*CellVolume(x, m, k, j, i);
    Real dq = 0.0;   // qf less the limited faces' share
    for (int n = 0; n < nf; ++n) {
      const int dk = (n == 2), dj = (n == 1), di = (n == 0);
      dq += DivF(x, n, m, k, j, i, wh(n, m, k, j, i), wh(n, m, k+dk, j+dj, i+di));
    }
    x.w(m,CLW_Q,k,j,i) -= x.h*dq;
  }, Kokkos::Sum<Real>(lv[0]), Kokkos::Sum<Real>(lv[1]));
  lv[0] = GlobalReduce(lv[0], false);
  lv[1] = GlobalReduce(lv[1], false);
  cln_wbn += 1.0;
  cln_wbr += nr;
  cln_wbk += lv[1];
  if (global_variable::my_rank == 0 && (cln_verbose > 0 || !std::isfinite(lv[1]))) {
    std::printf("CLEAN %sWBFCT cycle %d t2s %d rounds %d left %.0f kept %.6e\n",
                std::isfinite(lv[1]) ? "" : "WARNING ", pmy_pack->pmesh->ncycle,
                t2_solve, nr, lv[0], lv[1]);
  }
  for (int n = 0; n < nf && pfo; ++n) {   // the stored Phi: what moved E
    SolveFor("cln_wbfs", nmb1, ks, ke+(n == 2), js, je+(n == 1), is, ie+(n == 0),
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      pf(m,n,k,j,i) -= wh(n, m, k, j, i);
    });
  }
  for (int n = 0; n < nf; ++n) {   // the face F is what moved E
    auto f0 = (n == 0) ? f0x1 : ((n == 1) ? f0x2 : f0x3);
    auto fc = (n == 0) ? cln_fc1 : ((n == 1) ? cln_fc2 : cln_fc3);
    SolveFor("cln_wbff", nmb1, ks, ke+(n == 2), js, je+(n == 1), is, ie+(n == 0),
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const Real d = wh(n, m, k, j, i);
      f0(m,k,j,i) -= d;
      fc(m,CLF_N,k,j,i) -= d;
    });
  }
  if (cln_lacc.extent_int(0) > nmb1) {   // the history's boundary energy (cln_wbbnd)
    auto la = cln_lacc;
    auto ar = pmy_pack->pcoord->area.x1f;
    const Real h = x.h;
    par_for("cln_wbfb", DevExeSpace(), 0, nmb1, 0, 1, ks, ke, js, je,
    KOKKOS_LAMBDA(const int m, const int s, const int k, const int j) {
      const int i = s ? ie + 1 : is;
      if (IsBoundaryFace(*px, 0, m, k, j, i)) {
        la(m,s,k,j) -= h*ar(m,k,j,i)*(1.0 - sf(0, m, k, j, i))*fp(m,0,k,j,i);
      }
    });
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::Time2FctHalo
//! \brief exchange of the limiter R (iw slot c): first ghost layer only, the direct
//! lists, without the deferred exchanges; a layered mesh's fine ghosts take the coarse
//! donor's R itself, sign bit too (cln_layc: constant)

void RadiationVet::Time2FctHalo(const int c) {
  std::vector<GSeg<Real>> hp;
  hp.swap(cln_hpend);
  cln_layc = true;
  GhostFill(iw, c, 1, false, 0, 1);
  cln_layc = false;
  cln_hpend.swap(hp);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::Time2FaceFct
//! \brief Zalesak positivity limiter on the face fluxes of the stage increment t2inc.
//! G_f = A_f (c1 t2pf1 + c2 t2pf2) is the energy the increment carries across face f;
//! only cells whose old vector E + dE is not > 0 are limited, R_i = (1 - 1e-12) Q_i/P_i,
//! a face takes its donor's R; rounds until no cell is newly limited (R only falls; cap
//! 4096).  Bitwise where no face is limited.

void RadiationVet::Time2FaceFct(int stage, Real c1, Real c2) {
  t2_lim = false;
  const bool two = (stage != 1);
  auto rhalo = [&](const int c) {Time2FctHalo(c);};
  // no stored face flux for K1 (first step, restart): K1 is the last stage-2 slope, whose
  // solution is U^n, so its face flux is the stage-start t2f* = f0x*
  if (!two && !t2pf1_ok && t2pf1.extent_int(0) >= pmy_pack->nmb_thispack &&
      t2f1.extent_int(0) >= pmy_pack->nmb_thispack) {
    auto pf_ = t2pf1;
    auto g1_ = t2f1, g2_ = t2f2, g3_ = t2f3;
    const bool q2 = trans_on && t2f2.extent_int(0) > 0;
    const bool q3 = trans_on && trans_x3 && t2f3.extent_int(0) > 0;
    const Real crp = chat/c_light;
    par_for("vet_t2_ffct_fill", DevExeSpace(), 0, pf_.extent_int(0) - 1,
            0, pf_.extent_int(2) - 1, 0, pf_.extent_int(3) - 1, 0, pf_.extent_int(4) - 1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      pf_(m,0,k,j,i) = crp*g1_(m,k,j,i);
      pf_(m,1,k,j,i) = q2 ? crp*g2_(m,k,j,i) : 0.0;
      pf_(m,2,k,j,i) = q3 ? crp*g3_(m,k,j,i) : 0.0;
    });
    t2pf1_ok = true;
    t2_ffct_fill += 1.0;
  }
  if (!t2pf1_ok || (two && !t2pf2_ok) || t2pf1.extent_int(0) < pmy_pack->nmb_thispack) {
    t2_ffct_nop += 1.0;  // no stored face flux for this slope
    return;
  }
  if (iw.extent_int(1) <= Time2FctSlot(0)) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "<rad_vet>/time2_face_fct needs the Krylov work slots"
              << std::endl;
    std::exit(EXIT_FAILURE);
  }
  t2_ffct_calls += 1.0;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, ie = id.ie, js = id.js, je = id.je, ks = id.ks, ke = id.ke;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  auto in_ = t2inc;
  auto u0_ = u0;
  auto p1_ = t2pf1;
  auto p2_ = t2pf2;
  auto iw_ = iw;
  const int ca = Time2FctSlot(0), cb = Time2FctSlot(1);
  const bool tr2 = trans_on, tr3 = trans_on && trans_x3;
  auto &mbsize = pmy_pack->pmb->mb_size;
  // (no layers: the mesh's cell widths, the same bits for every MeshBlock split,
  // NewTimeStep)
  const bool mw = !pmy_pack->pmesh->layered;
  const Real w1 = MeshBlock0Dx(0), w2 = MeshBlock0Dx(1), w3 = MeshBlock0Dx(2);
  // (the areas and volumes the write-back moved E with, DivW)
  const SolveArgs xg = MakeArgs();
  auto vol = xg.vol;
  auto ar1 = xg.cub ? xg.ae0 : xg.area[0];
  auto ar2 = xg.area[1];
  auto ar3 = xg.area[2];
  const bool curv = (cs_geom || sph_geom || pmy_pack->pmesh->cart_str1) &&
                    vol.extent_int(0) > nmb1 &&
                    vol.extent_int(3) > 1 && ar1.extent_int(0) > nmb1;
  const bool hoi = hold_m.extent_int(0) > nmb1;
  auto hm_ = hold_m;
  const Real cc1 = c1, cc2 = two ? c2 : 0.0;
  // energy across the lower face of cell (k,j,i) in direction d (+ = towards +x_d)
  auto fa = KOKKOS_LAMBDA(const int m, const int d, const int k, const int j,
                          const int i) {
    if (curv) return (d == 0) ? ar1(m,k,j,i) : ((d == 1) ? ar2(m,k,j,i) : ar3(m,k,j,i));
    const auto &s = mbsize.d_view(m);
    const Real x1 = mw ? w1 : s.dx1, x2 = mw ? w2 : s.dx2, x3 = mw ? w3 : s.dx3;
    return (d == 0) ? x2*x3 : ((d == 1) ? x1*x3 : x1*x2);
  };
  auto gf = KOKKOS_LAMBDA(const int m, const int d, const int k, const int j,
                          const int i) {
    return fa(m, d, k, j, i)*(cc1*p1_(m,d,k,j,i) + OldPart(cc2, p2_(m,d,k,j,i)));
  };
  auto cvol = KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const auto &s = mbsize.d_view(m);
    return curv ? vol(m,k,j,i) : (mw ? w1*w2*w3 : s.dx1*s.dx2*s.dx3);
  };
  // layered mesh: a coarse x1 interface face takes its fine sub-faces' sums (LayerSplit)
  const bool lay = pmy_pack->pmesh->layered;
  const auto ro = lay ? pmy_pack->pmesh->play->Roles() : DvceArray2D<int>();
  const DvceArray5D<Real> lw = !lay ? DvceArray5D<Real>() :
      ScratchView<DvceArray5D<Real>>("t2_ffct_lw", nmb1 + 1, 2, p1_.extent_int(2),
                                     p1_.extent_int(3), p1_.extent_int(4));
  auto lfix = [&](const int c) {   // (slot c's R)
    if (!lay) return;
    par_for("vet_t2_ffct_lw", DevExeSpace(), 0, nmb1, 0, 1, ks, ke, js, je,
    KOKKOS_LAMBDA(const int m, const int s, const int k, const int j) {
      if (ro(2*m + s,0) != 1) return;
      const int i = s ? ie + 1 : is;
      const Real phi = cc1*p1_(m,0,k,j,i) + OldPart(cc2, p2_(m,0,k,j,i));
      LayerSplit(lw, m, k, j, i, s, phi, fabs(iw_(m,c,k,j,i-s)));
    });
    pmy_pack->pmesh->play->FixFlux(lw);
  };
  auto un_ = u1;   // (E^n: the limiter keeps th V E^n in a limited cell)
  const Real eth = t2_ffct_emin;
  // w = V (E + dE) unlimited, outflow po, inflow pi, the inflow pl the donors' R let
  // through, the change dw of V E_new by R (slot sa); lim: an adjacent face is limited
  auto cell = KOKKOS_LAMBDA(const int m, const int k, const int j, const int i,
                            Real &w, Real &po, Real &pi, Real &pl, Real &dw,
                            bool &lim, const int sa) {
    const Real rc = fabs(iw_(m,sa,k,j,i));
    po = 0.0;
    pi = 0.0;
    pl = 0.0;
    dw = 0.0;
    lim = false;
    for (int d = 0; d < 3; ++d) {
      if ((d == 1 && !tr2) || (d == 2 && !tr3)) {continue;}
      const int dk = (d == 2) ? 1 : 0, dj = (d == 1) ? 1 : 0, di = (d == 0) ? 1 : 0;
      // lower face: + = inflow, donor the lower neighbour
      Real g = gf(m, d, k, j, i);
      const bool cl = lay && d == 0 && i == is && ro(2*m,0) == 2;
      const bool cu = lay && d == 0 && i == ie && ro(2*m + 1,0) == 2;
      if (cl) {   // (gross: the outflow o, the withheld inflow ti, all withheld t)
        const Real a = fa(m, 0, k, j, i), o = -a*lw(m,1,k,j,i), ti = a*lw(m,0,k,j,i);
        const Real t = ti - (1.0 - rc)*o;
        po += o;
        pi += g + o;
        pl += g + o - ti;
        dw -= t;
        lim = lim || (t != 0.0);
      } else if (g > 0.0) {
        pi += g;
        const Real rn = fabs(iw_(m,sa,k-dk,j-dj,i-di));
        pl += rn*g;
        if (rn < 1.0) {dw -= (1.0 - rn)*g; lim = true;}
      } else if (g < 0.0) {
        po -= g;
        if (rc < 1.0) {dw -= (1.0 - rc)*g; lim = true;}
      }
      // upper face: + = outflow, donor this cell
      g = gf(m, d, k+dk, j+dj, i+di);
      if (cu) {
        const Real a = fa(m, 0, k, j, i+1), o = a*lw(m,1,k,j,i+1), ti = a*lw(m,0,k,j,i+1);
        const Real t = ti + (1.0 - rc)*o;
        po += o;
        pi += o - g;
        pl += o - g + ti;
        dw += t;
        lim = lim || (t != 0.0);
      } else if (g > 0.0) {
        po += g;
        if (rc < 1.0) {dw += (1.0 - rc)*g; lim = true;}
      } else if (g < 0.0) {
        pi -= g;
        const Real rn = fabs(iw_(m,sa,k+dk,j+dj,i+di));
        pl -= rn*g;
        if (rn < 1.0) {dw += (1.0 - rn)*g; lim = true;}
      }
    }
    w = cvol(m,k,j,i)*(u0_(m,VET_E,k,j,i) + in_(m,VET_T2_E,k,j,i));
  };
  // R = 1 everywhere incl. ghosts (physical ghosts stay unlimited); rounds read slot sa
  // and write sb, then swap (both slots keep the same ghosts)
  for (const int c : {ca, cb}) {
    Kokkos::deep_copy(DevExeSpace(), Kokkos::subview(iw, Kokkos::ALL, c, Kokkos::ALL,
                      Kokkos::ALL, Kokkos::ALL), 1.0);
  }
  int sa = ca, sb = cb;
  Real ncell = 0.0;
  int nround = 0;
  // exchange R only after a round that changed a cell within 2 ng of a MeshBlock face;
  // the first exchange always runs
  const int zd = 2*id.ng;
  const bool zx2 = pmy_pack->pmesh->multi_d, zx3 = pmy_pack->pmesh->three_d;
  bool zfirst = true;
  // an R that fell is written with its sign bit set; the next round evaluates only cells
  // with such a face neighbour, the others keep |R|. fghost (no exchange): the face
  // ghosts of the slot read next are those of the other slot
  auto fghost = [&](const int c, const int cf) {
    const int n1 = ie - is + 1, n2 = je - js + 1, n3 = ke - ks + 1;
    const int f1 = n3*n2, f2 = tr2 ? n3*n1 : 0, f3 = tr3 ? n2*n1 : 0;
    const int nf = 2*(f1 + f2 + f3);
    Kokkos::parallel_for("vet_t2_ffct_fg", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                         (nmb1 + 1)*nf),
    KOKKOS_LAMBDA(const int t) {
      const int m = t/nf;
      int u = t - m*nf, k, j, i;
      if (u < 2*f1) {
        i = (u < f1) ? is - 1 : ie + 1;
        u %= f1;
        k = ks + u/n2;
        j = js + u % n2;
      } else if (u < 2*(f1 + f2)) {
        u -= 2*f1;
        j = (u < f2) ? js - 1 : je + 1;
        u %= f2;
        k = ks + u/n1;
        i = is + u % n1;
      } else {
        u -= 2*(f1 + f2);
        k = (u < f3) ? ks - 1 : ke + 1;
        u %= f3;
        j = js + u/n1;
        i = is + u % n1;
      }
      iw_(m,c,k,j,i) = fabs(iw_(m,cf,k,j,i));
    });
  };
  for (int r = 0; r < 4096; ++r) {   // until none newly limited
    lfix(sa);
    Real nv[2] = {0.0, 0.0};
    const bool zsel = r > 0;   // (every cell in round 0)
    const int s0 = sa, s1 = sb;
    auto rnd = KOKKOS_LAMBDA(const int m, const int k, const int j, const int i,
                             Real &a, Real &ab) {
      const Real rc = fabs(iw_(m,s0,k,j,i));
      Real rn = rc;
      // (a face neighbour's R fell; a coarse interface cell always, as WbFct's)
      bool act = !zsel || (lay && ((i == is && ro(2*m,0) == 2) ||
                                   (i == ie && ro(2*m + 1,0) == 2)));
      for (int d = 0; d < 3 && !act; ++d) {
        if ((d == 1 && !tr2) || (d == 2 && !tr3)) {continue;}
        const int dk = (d == 2), dj = (d == 1), di = (d == 0);
        act = Kokkos::signbit(iw_(m,s0,k-dk,j-dj,i-di)) ||
              Kokkos::signbit(iw_(m,s0,k+dk,j+dj,i+di));
      }
      if (act && !(hoi && hm_(m,k,j,i) > 0.0)) {
        Real w, po, pi, pl, dw;
        bool lim;
        cell(m, k, j, i, w, po, pi, pl, dw, lim, s0);
        const Real wf = eth*cvol(m,k,j,i)*un_(m,VET_E,k,j,i);
        if (!(w + dw > wf)) {
          // held without face transport + remaining inflow, above th V E^n
          const Real q = w + po - pi + pl - wf;
          const Real rq = (q > 0.0 && po > 0.0) ? fmin(1.0, (1.0 - 1.0e-12)*q/po) : 0.0;
          if (rq < rc) {
            rn = -rq;
            a += 1.0;
            if ((i < is + zd || i > ie - zd ||
                        (zx2 && (j < js + zd || j > je - zd)) ||
                        (zx3 && (k < ks + zd || k > ke - zd)))) {ab += 1.0;}
          }
        }
      }
      iw_(m,s1,k,j,i) = rn;
    };
    par_reduce_flat2("vet_t2_ffct_r", 0, nmb1, ks, ke, js, je, is, ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &a,
                  Real &ab) {
      rnd(m, k, j, i, a, ab);
    }, Kokkos::Sum<Real>(nv[0]), Kokkos::Sum<Real>(nv[1]));
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, nv, 2, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
    const Real nn = nv[0];
    if (!(nn > 0.0)) {break;}
    ncell += nn;
    nround = r + 1;
    std::swap(sa, sb);   // (the round's R is read next)
    if (zfirst || nv[1] > 0.0) {
      rhalo(sa);
      zl_halos += 1.0;
      zfirst = false;
    } else {
      fghost(sa, sb);
    }
  }
  {   // (the last round changed nothing: |R| of its read slot, ghosts too)
    auto r0 = Kokkos::subview(iw, Kokkos::ALL, sa, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL);
    auto r1 = Kokkos::subview(iw, Kokkos::ALL, ca, Kokkos::ALL, Kokkos::ALL, Kokkos::ALL);
    par_for("vet_t2_ffct_abs", DevExeSpace(), 0, nmb1, 0, r0.extent_int(1) - 1, 0,
            r0.extent_int(2) - 1, 0, r0.extent_int(3) - 1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      r1(m,k,j,i) = fabs(r0(m,k,j,i));
    });
  }
  if (nround >= 4096) {
    ZalesakCapWarn("time2_face_fct", pmy_pack->pmesh->ncycle, t2_solve);
  }
  zl_rounds += static_cast<Real>(nround);
  t2_ffct_cells += ncell;
  t2_ffct_rmax = std::max(t2_ffct_rmax, static_cast<Real>(nround));
  if (nround == 0) {return;}   // nothing limited: t2inc untouched (bitwise)
  t2_lim = true;
  // (the face F is no integrated state but each stage solve's Phi (HrFaceF), which this
  // limit of the old vector's E increment leaves: printed with verbose > 0)
  if (global_variable::my_rank == 0 && cln_verbose > 0) {
    std::printf("HRFLUX face_f cycle %d t2s %d time2_face_fct limited %.0f cells\n",
                pmy_pack->pmesh->ncycle, stage, ncell);
  }
  lfix(ca);
  // apply: the E channel of every cell next to a limited face, then the face F channels
  Real lv[3] = {0.0, 0.0, 0.0}, qmin = 1.0e300;
  // a flat range (faster than a 4-D MDRange reduction)
  const int n1 = ie - is + 1, nji = (je - js + 1)*n1, nkji = (ke - ks + 1)*nji;
  Kokkos::parallel_reduce("vet_t2_ffct_e", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          (nmb1 + 1)*nkji),
  KOKKOS_LAMBDA(const int idx, Real &sl, Real &sw, Real &se, Real &sq) {
    const int m = idx/nkji, k = ks + (idx%nkji)/nji, j = js + (idx%nji)/n1;
    const int i = is + idx%n1;
    Real w, po, pi, pl, dw;
    bool lim;
    cell(m, k, j, i, w, po, pi, pl, dw, lim, ca);
    const Real rc = iw_(m,ca,k,j,i);
    if (lim) {in_(m,VET_T2_E,k,j,i) += dw/cvol(m,k,j,i);}
    if (rc < 1.0) {sw += (1.0 - rc)*po;}
    if (!(hoi && hm_(m,k,j,i) > 0.0) && !(w + dw > 0.0)) {sl += 1.0;}
    if (lim) {   // (the limited old vector against E^n)
      const Real q = (u0_(m,VET_E,k,j,i) + in_(m,VET_T2_E,k,j,i))/un_(m,VET_E,k,j,i);
      if (q < eth) {se += 1.0;}
      sq = fmin(sq, q);
    }
  }, Kokkos::Sum<Real>(lv[0]), Kokkos::Sum<Real>(lv[1]), Kokkos::Sum<Real>(lv[2]),
     Kokkos::Min<Real>(qmin));
  // the face F channels are left alone by the limiter: momentum and L_z stay exact
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, lv, 3, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, &qmin, 1, MPI_ATHENA_REAL, MPI_MIN, MPI_COMM_WORLD);
#endif
  t2_ffct_qmin = std::min(t2_ffct_qmin, qmin);
  t2_ffct_nemp += lv[2];
  t2_ffct_left += lv[0];
  t2_ffct_de += lv[1];
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::Time2StagePos
//! \brief the sdirk2 stage-2 start U + t2inc
//! extrapolates stage 1's change by (1-g)/g = 2.41; a radiation-force kick then takes
//! E (its work) and eint (the kick's kinetic energy) below 0.  Per cell, the local pairs
//! of the increment (gas momentum <-> F/c^2, gas energy <-> E) take theta in [0, 1]: the
//! gas keeps te of its energy increment and tm of its momentum kick, radiation the rest
//! (the kick's kinetic energy withheld stays in the gas's EN as eint), so energy,
//! momentum and L_z are exact; te, tm the largest values with
//!   E_s + inc_E + (1 - te) inc_EN >= th E^n,  eint(te, tm) >= th eint_s  (eint_s > 0)
//! (eint quadratic in theta through the kinetic energy: closed form); an E still below
//! th E^n then takes the rest from the same cell's gas down to th eint_s.  Bitwise
//! sdirk2 where no bound binds.  Counted and printed: cells changed, cells still below
//! a bound.

void RadiationVet::Time2StagePos() {
  FluidRef fl = FluidRef::Get(pmy_pack);
  if (!fl.on || !cln_feedback) return;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, js = id.js, ks = id.ks, n1 = id.nx1, n2 = id.nx2, n3 = id.nx3;
  const int nmb = pmy_pack->nmb_thispack, nkji = n3*n2*n1, nji = n2*n1;
  auto uh = fl.u0;
  auto in_ = t2inc;
  auto u0_ = u0;
  auto un_ = u1;
  const Real th = t2_ffct_emin, c2 = c_light*c_light;
  const SolveArgs x = MakeArgs();
  const SolveArgs *px = DevArgs(x, 0);
  Real nn[3] = {0.0, 0.0, 1.0};
  Kokkos::parallel_reduce("vet_t2spl", Kokkos::RangePolicy<>(DevExeSpace(), 0, nmb*nkji),
  KOKKOS_LAMBDA(const int q, Real &sn, Real &sl, Real &tmin) {
    const SolveArgs &x = *px;
    const int m = q/nkji, k = ks + (q%nkji)/nji, j = js + (q%nji)/n1, i = is + q%n1;
    const Real d = uh(m,IDN,k,j,i);
    if (!(d > 0.0)) return;
    const Real es = u0_(m,VET_E,k,j,i), de = in_(m,VET_T2_E,k,j,i);
    const Real dn = in_(m,VET_T2_EN,k,j,i), eb = th*fmax(un_(m,VET_E,k,j,i), 0.0);
    Real p0[3], dp[3];
    const Real du[3] = {in_(m,VET_T2_M1,k,j,i), in_(m,VET_T2_M1+1,k,j,i),
                        in_(m,VET_T2_M1+2,k,j,i)};
    GasMomentum(x, uh, m, k, j, i, p0);
    GasVector(x, m, k, j, i, du, dp);
    Real ke0 = 0.0, aa = 0.0, ab = 0.0;   // KE(theta) = ke0 + theta ab + theta^2 aa
    for (int n = 0; n < 3; ++n) {
      ke0 += 0.5*p0[n]*p0[n]/d;
      ab += p0[n]*dp[n]/d;
      aa += 0.5*dp[n]*dp[n]/d;
    }
    const Real eh = GasEint(x, uh, ke0, m, k, j, i);
    // two pairs, each its own theta: te the energy pair (the gas keeps te dn, E gets
    // (1 - te) dn), tm the momentum pair (the gas keeps tm of its kick, F the rest; the
    // kick's kinetic energy stays in EN as eint: energy exact).  te only where E needs
    // the gas's gain back (dn > 0); then tm for eint(te, tm) = eh + te dn - tm ab -
    // tm^2 aa.  (The roots aim a round-off inside the bounds: their terms' 1e-12.)
    Real te = 1.0, tm = 1.0;
    const Real ebi = eb + 1.0e-12*(fabs(es) + fabs(de) + fabs(dn));
    if (!(es + de >= eb) && dn > 0.0) te = fmax((es + de + dn - ebi)/dn, 0.0);
    const Real en = eh + te*dn;   // eint at tm = 0
    if (eh > 0.0 && !(en - ab - aa >= th*eh)) {
      const Real bb = ab;   // tm^2 aa + tm bb <= cc
      const Real cc = en - th*eh - 1.0e-12*(eh + fabs(dn) + fabs(ab) + aa);
      Real r = 1.0e300;
      if (cc <= 0.0) {
        r = 0.0;
      } else if (aa > 0.0) {
        const Real sq = sqrt(bb*bb + 4.0*aa*cc);
        r = (bb >= 0.0) ? 2.0*cc/(bb + sq) : (-bb + sq)/(2.0*aa);
      } else if (bb > 0.0) {
        r = cc/bb;
      }
      tm = fmin(1.0, fmax(r, 0.0));
    }
    Real ei = en - tm*ab - tm*tm*aa, ef = es + de + (1.0 - te)*dn;
    // E still below its bound (no gas gain to give back: a face drain, or the gas row's
    // own loss): the same cell's gas pays the rest down to th eint_s, as STAGEPOS (energy
    // exact; the gas then holds eint >= th eint_s)
    Real dq = 0.0;
    if (!(ef >= eb) && eh > 0.0) {
      dq = fmax(fmin(ebi - ef, ei - th*eh - 1.0e-12*(eh + fabs(dn))), 0.0);
      ef += dq;
      ei -= dq;
    }
    const bool fe = !(ef >= eb), fg = (eh > 0.0 && !(ei >= th*eh)) || !(ei > 0.0);
    if (fe || fg) sl += 1.0;
    if (!(te < 1.0) && !(tm < 1.0) && !(dq > 0.0)) return;   // (NaN: untouched)
    if (tm < 1.0) {
      for (int n = 0; n < 3; ++n) {
        in_(m,VET_T2_M1+n,k,j,i) = tm*du[n];
        in_(m,VET_T2_F1+n,k,j,i) += (1.0 - tm)*c2*dp[n];   // (frame of y, as u0's F)
      }
    }
    if (te < 1.0 || dq > 0.0) {
      in_(m,VET_T2_EN,k,j,i) = te*dn - dq;
      in_(m,VET_T2_E,k,j,i) = de + (1.0 - te)*dn + dq;
    }
    sn += 1.0;
    tmin = fmin(tmin, fmin(te, tm));
  }, Kokkos::Sum<Real>(nn[0]), Kokkos::Sum<Real>(nn[1]), Kokkos::Min<Real>(nn[2]));
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, nn, 2, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, &nn[2], 1, MPI_ATHENA_REAL, MPI_MIN, MPI_COMM_WORLD);
#endif
  t2_spl_n += nn[0];
  t2_spl_left += nn[1];
  if ((nn[0] > 0.0 || nn[1] > 0.0) && global_variable::my_rank == 0) {
    std::printf("CLEAN T2POS cycle %d: stage-2 start's local pairs scaled in %.0f cells "
                "(min theta %.3e), %.0f still below a bound\n", pmy_pack->pmesh->ncycle,
                nn[0], nn[2], nn[1]);
  }
}

//----------------------------------------------------------------------------------------
//! \fn int RadiationVet::Time2FctSlot
//! \brief iw slot q (0, 1) of the limiter R

int RadiationVet::Time2FctSlot(const int q) const {
  return q ? VET_IW_S2 : VET_IW_S1;
}

}  // namespace radvet
