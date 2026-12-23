//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_flux.cpp
//! \brief the fluxes of a given E: the cell F rows (HrCellFlux), the face energy flux
//! (HrFaceF), the energy and momentum books (HrBooks) and the ring sums (HrRingSums).
//!
//!  called from: rad_vet_newton.cpp, rad_vet_update.cpp, rad_vet_tasks.cpp

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <type_traits>
#include <utility>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/grid/rad_vet_reduce.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/solve/rad_vet_flux.hpp"
#include "rad_vet/rad_vet_phase.hpp"
#include "utils/p_ledger.hpp"
#include "utils/repro_sum.hpp"
#include "utils/scratch_view.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void HrRingSums
//! \brief per ring of the root grid (the cells of one global (x1, x2) index along
//! x3; shell: of one global x1 index), the sums of a(m,c,k,j,i) (active cells from 0),
//! c = 0, 1, into b(m,c,j,i) (shell: j = 0), every cell term deposited exactly
//! (repro::ReproSum, merged over the ranks): the same bits for every MeshBlock layout
//! and rank count; tq: the rings' sum of a0.  Uniform root grid (no SMR/layers).

static void HrRingSums(MeshBlockPack *pp, const bool shell, const DvceArray5D<Real> &a,
                       DvceArray4D<Real> &b, Real &tq, const bool dev = false) {
  using RS = repro::ReproSum;
  Mesh *pm = pp->pmesh;
  auto &id = pm->mb_indcs;
  const int nmb = pp->nmb_thispack, n1 = id.nx1, n2 = shell ? 1 : id.nx2;
  const int nk = id.nx3, nj = shell ? id.nx2 : 1;   // (a: active cells from 0)
  const int g1 = pm->nmb_rootx1*n1, ng = g1*(shell ? 1 : pm->nmb_rootx2*n2);
  auto ring = [&](const int t) {
    const LogicalLocation &ll = pm->lloc_eachmb[pp->gids + t/(n1*n2)];
    return (shell ? 0 : ll.lx2*n2 + (t/n1) % n2)*g1 + ll.lx1*n1 + t % n1;
  };
  // dev: each ring's terms of this rank into one accumulator on the device; one rank:
  // its value scattered there, no host round trip; several: only the rings' partials go
  // to the host for the merge over the ranks and their values come back.  The same
  // bits (ReproSum: any order and merge of the terms).  Rings as lists of (MeshBlock,
  // x2, x1) columns, cached per layout; tq not formed
  if (dev) {
    struct RingCsr {
      std::vector<int> key;
      Kokkos::View<int*, DevMemSpace> s0, l;
      std::vector<int> id;   // (each listed ring's global index)
      std::vector<int> pos;  // (its slot among the rings several ranks hold, else -1)
      int n = 0, ns = 0;
    };
    static RingCsr *cc = nullptr;   // (released at Kokkos::finalize, as ScratchMap)
    if (cc == nullptr) {
      cc = new RingCsr();
      Kokkos::push_finalize_hook([]() {delete cc; cc = nullptr;});
    }
    std::vector<int> kn = {nmb, n1, n2, shell ? 1 : 0, g1, ng, pp->gids};
    for (int m = 0; m < nmb; ++m) {
      const LogicalLocation &ll = pm->lloc_eachmb[pp->gids + m];
      kn.push_back(ll.lx1);
      kn.push_back(ll.lx2);
    }
    if (kn != cc->key) {   // (CSR: the columns of each ring in ascending t)
      const int nt = nmb*n2*n1;
      std::vector<int> st(ng + 1, 0), fill(ng, 0), lst(nt);
      for (int t = 0; t < nt; ++t) ++st[ring(t) + 1];
      for (int r = 0; r < ng; ++r) st[r + 1] += st[r];
      for (int t = 0; t < nt; ++t) {
        const int r = ring(t);
        lst[st[r] + fill[r]++] = t;
      }
      std::vector<int> s0;   // (the occupied rings only)
      cc->id.clear();
      for (int r = 0; r < ng; ++r) {
        if (st[r + 1] > st[r]) {s0.push_back(st[r]); cc->id.push_back(r);}
      }
      s0.push_back(nt);
      cc->n = static_cast<int>(s0.size()) - 1;
      // the rings held by several ranks (the only ones to merge), in ring order
      std::vector<int> occ(ng, 0);
      for (int r : cc->id) occ[r] = 1;
#if MPI_PARALLEL_ENABLED
      MPI_Allreduce(MPI_IN_PLACE, occ.data(), ng, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
#endif
      cc->ns = 0;
      for (int r = 0; r < ng; ++r) occ[r] = (occ[r] > 1) ? cc->ns++ : -1;
      cc->pos.clear();
      for (int r : cc->id) cc->pos.push_back(occ[r]);
      cc->s0 = Kokkos::View<int*, DevMemSpace>("cln_hrr0", s0.size());
      cc->l = Kokkos::View<int*, DevMemSpace>("cln_hrrl", lst.size());
      auto h0 = Kokkos::create_mirror_view(cc->s0);
      auto hl = Kokkos::create_mirror_view(cc->l);
      for (size_t q = 0; q < s0.size(); ++q) h0(q) = s0[q];
      for (size_t q = 0; q < lst.size(); ++q) hl(q) = lst[q];
      Kokkos::deep_copy(cc->s0, h0);
      Kokkos::deep_copy(cc->l, hl);
      cc->key = kn;
    }
    b = ScratchView<DvceArray4D<Real>>("cln_hrrb", nmb, 2, n2, n1);
    auto r0 = cc->s0;
    auto rl = cc->l;
    auto bb = b;
    const int nr = cc->n;
    const bool one = (global_variable::nranks == 1);
    auto rp = ScratchView<Kokkos::View<RS**, DevMemSpace>>("cln_hrrp", nr, 2);
    auto rv = ScratchView<DvceArray2D<Real>>("cln_hrrv", nr, 2);
    Kokkos::parallel_for("cln_hrrs", Kokkos::RangePolicy<DevExeSpace>(DevExeSpace(), 0,
                         nr), KOKKOS_LAMBDA(const int r) {
      RS s[2];
      s[0].Init();
      s[1].Init();
      for (int q = r0(r); q < r0(r + 1); ++q) {
        const int t = rl(q), i = t % n1, j0 = (t/n1) % n2, m = t/(n1*n2);
        for (int c = 0; c < 2; ++c) {
          for (int k = 0; k < nk; ++k) {
            for (int j = j0; j < j0 + nj; ++j) s[c].Add(a(m,c,k,j,i));
          }
        }
      }
      for (int c = 0; c < 2; ++c) {
        if (one) {rv(r,c) = s[c].Value();} else {rp(r,c) = s[c];}
      }
    });
    if (!one) {   // (the rings' partials merged over the ranks: AllMerge, as below)
      auto hp = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), rp);
      std::vector<RS> g(2*cc->ns);
      for (auto &s : g) s.Init();
      for (int r = 0; r < nr; ++r) {
        for (int c = 0; c < 2 && cc->pos[r] >= 0; ++c) g[2*cc->pos[r] + c].Join(hp(r,c));
      }
      repro::AllMerge(g.data(), 2*cc->ns);
      auto hv = Kokkos::create_mirror_view(rv);
      for (int r = 0; r < nr; ++r) {
        for (int c = 0; c < 2; ++c) {
          hv(r,c) = (cc->pos[r] >= 0) ? g[2*cc->pos[r] + c].Value() : hp(r,c).Value();
        }
      }
      Kokkos::deep_copy(rv, hv);
    }
    Kokkos::parallel_for("cln_hrrv", Kokkos::RangePolicy<DevExeSpace>(DevExeSpace(), 0,
                         nr), KOKKOS_LAMBDA(const int r) {
      for (int q = r0(r); q < r0(r + 1); ++q) {
        const int t = rl(q), i = t % n1, j0 = (t/n1) % n2, m = t/(n1*n2);
        bb(m,0,j0,i) = rv(r,0);
        bb(m,1,j0,i) = rv(r,1);
      }
    });
    tq = 0.0;
    return;
  }
  auto rs = ScratchView<Kokkos::View<RS**, DevMemSpace>>("cln_hrrs", nmb*n2*n1, 2);
  Kokkos::parallel_for("cln_hrrs", Kokkos::RangePolicy<DevExeSpace>(DevExeSpace(), 0,
                       nmb*n2*n1), KOKKOS_LAMBDA(const int t) {
    const int i = t % n1, j0 = (t/n1) % n2, m = t/(n1*n2);
    for (int c = 0; c < 2; ++c) {
      RS s;
      s.Init();
      for (int k = 0; k < nk; ++k) {
        for (int j = j0; j < j0 + nj; ++j) s.Add(a(m,c,k,j,i));
      }
      rs(t,c) = s;
    }
  });
  auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), rs);
  std::vector<RS> g(2*ng);
  for (auto &s : g) s.Init();
  for (int t = 0; t < nmb*n2*n1; ++t) {
    for (int c = 0; c < 2; ++c) g[2*ring(t) + c].Join(h(t,c));
  }
  repro::AllMerge(g.data(), 2*ng);
  b = ScratchView<DvceArray4D<Real>>("cln_hrrb", nmb, 2, n2, n1);
  auto hb = Kokkos::create_mirror_view(b);
  for (int t = 0; t < nmb*n2*n1; ++t) {
    for (int c = 0; c < 2; ++c) {
      hb(t/(n1*n2),c,(t/n1) % n2,t % n1) = g[2*ring(t) + c].Value();
    }
  }
  Kokkos::deep_copy(b, hb);
  tq = 0.0;
  for (int r = 0; r < ng; ++r) tq += g[2*r].Value();
}

//----------------------------------------------------------------------------------------
//! \fn void HrPiFacesDir
//! \brief HrCellFlux's face momentum fluxes (no face_surface, sph and the slab): the
//! three HrPi of each face normal to n into pq, n a template argument (one face body per
//! kernel, as RhsFacesDir); the same operations in the same order

struct HrFaceGrid {int nmb1, is, js, ks, n1, n2, n3;};

template <int n, typename SA>
static void HrPiFacesDir(const SA *px, const int e, const DvceArray5D<Real> &pq,
                         const HrFaceGrid &g) {
  constexpr int di = (n == 0), dj = (n == 1), dk = (n == 2);
  const int nl = (n == 0) ? g.is + g.n1 : ((n == 1) ? g.js + g.n2 : g.ks + g.n3);
  auto pq_ = pq;
  SolveFor("cln_hrpq", g.nmb1, g.ks, g.ks+g.n3-1+dk, g.js, g.js+g.n2-1+dj, g.is,
           g.is+g.n1-1+di,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    // (face (k,j,i) along n: the low face of cell (k,j,i), the last from its cell)
    const int s = ((n == 0) ? i : ((n == 1) ? j : k)) == nl;
    Real p[3];
    HrPi3<false>(*px, e, n, m, k - s*dk, j - s*dj, i - s*di, s, p);
    for (int c = 0; c < 3; ++c) pq_(m,3*n+c,k,j,i) = p[c];
  });
}

//----------------------------------------------------------------------------------------
//! \fn void HrPiLayerFaces
//! \brief HrCellFlux's x1 face momentum fluxes of a layered mesh into pf (sph: slot 2
//! times sin(x2v), cs: slot 3 the torque), before FixFlux.  On SphArgs where they apply:
//! with the args' switches at run time this kernel took 5.5 ms a call against .25 of
//! HrPiFacesDir's

template <typename SA>
static void HrPiLayerFaces(const SA *px, const int e, const DvceArray5D<Real> &pf,
                           const HrFaceGrid &g) {
  auto pf_ = pf;
  const int nl = g.is + g.n1;
  SolveFor("cln_hrpf", g.nmb1, g.ks, g.ks+g.n3-1, g.js, g.js+g.n2-1, g.is, nl,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SA &x = *px;   // in device memory: no per-thread copy
    const int s = (i == nl) ? 1 : 0;   // (the last face from its own cell)
    Real p[3];
    HrPi3(x, e, 0, m, k, j, i - s, s, p);
    for (int c = 0; c < 3; ++c) pf_(m,c,k,j,i) = p[c];
    if (x.sph) pf_(m,2,k,j,i) *= x.tg(m,2,j);
    if (!x.cub) return;
    Real sv[3], sa;
    CsFaceS(x, 0, m, k, j, i - s, s, sv, sa);
    pf_(m,3,k,j,i) = x.x1f(m,i)*(sv[0]*pf_(m,1,k,j,i) - sv[1]*pf_(m,0,k,j,i))/sa;
  });
}

//----------------------------------------------------------------------------------------
//! \struct HrRow
//! \brief HrCellFlux's rows: the cell F of cell t of the pack, ps, pa the sums of the
//! radial momentum the thin share adds.  SA: SolveArgs, or SphArgs' one case

template <typename SA>
struct HrRow {
  SA x;
  int e, is, js, ks, n1, n2, n3;
  Real q, h;
  bool stg, slopes, rng;
  DvceArray5D<Real> u0_, inc, kk, pf, pq, rg;   // (pf, pq: the faces' momentum fluxes)
  // (x.bkff, CUDA: warps of 31 cells, lane 31 makes only the next cell's face i for
  // lane 30, so no lane makes a second FaceFlux; every cell still once: t of thread tt
  // is (tt/32) 31 + tt%32 for tt%32 < 31; nt the cells)
  int nt = 0;
  bool h31 = false;

  // a reflecting face along c (FaceSource's F = 0): the cell F target as CellVector's
  // mean of its faces, the wall side 0 and the other face's energy flux; not c E g of a
  // lagged g.  Every geometry (sp, the slab, the cubed sphere's radial axis)
  KOKKOS_INLINE_FUNCTION
  bool WallTarget(const int c, const int m, const int k, const int j, const int i,
                  Real &tg) const {
    if (!x.rfl || c >= x.nf) return false;
    const int p = c ? (c == 1 ? j : k) : i, d3[3] = {c == 0, c == 1, c == 2};
    const bool rl = p == (c ? (c == 1 ? x.js : x.ks) : x.is) &&
                    FaceBc(x, m, 2*c) == VET_IBC_REFLECT;
    const bool rh = p == (c ? (c == 1 ? x.je : x.ke) : x.ie) &&
                    FaceBc(x, m, 2*c + 1) == VET_IBC_REFLECT;
    if (!(rl || rh)) return false;
    tg = 0.5*(rl ? 0.0 : FaceFlux(x, e, c, m, k, j, i, true)) + 0.5*(rh ? 0.0 :
         FaceFlux(x, e, c, m, k + d3[2], j + d3[1], i + d3[0], true));
    return true;
  }

  KOKKOS_INLINE_FUNCTION
  void operator()(const int t) const {
    Real ps = 0.0, pa = 0.0;
    (*this)(t, ps, pa);
  }

  KOKKOS_INLINE_FUNCTION
  void operator()(const int tt, Real &ps, Real &pa) const {
    const bool hl = h31 && (tt & 31) == 31;   // (a helper lane: face i of cell t only)
    const int t = h31 ? ((tt >> 5)*31 + (tt & 31)) : tt;
    if (t >= nt) return;
    const bool lay = x.lay, sf = x.fsf;   // (as HrCellFlux's)
    const int i = is + t % n1, j = js + (t/n1) % n2, k = ks + (t/(n1*n2)) % n3;
    const int m = t/(n1*n2*n3);
    // (F^n: u0's, the stage's old vector; cs: Cartesian from the frame of y)
    Real fn[3];
    for (int c = 0; c < 3; ++c) {
      fn[c] = u0_(m,VET_F1+c,k,j,i) + (stg ? inc(m,VET_T2_F1+c,k,j,i) : 0.0);
    }
    ToHydroFrame(x, m, k, j, i, fn, true);
    // (the thin share, 0 < w < 1, relaxes F to c E g at the cell's light crossing,
    // sx = 1/(c dl) of all its faces (CellThinW), alongside chi_T/c:
    //  F (q + chi_T/c + w sx) = q F^n + (1-w) (ae - div Pi) + w (chi_T/c + sx) T,
    // T = c E g: a static state's F at any dt (WB); w = 1: F = T.  ae: chi_T a E/c and
    // the beta term, not in w's part: the rays' lab flux T holds them)
    const Real ct = x.op(m,VET_OP_T,k,j,i)/x.c, dd = q + ct;
    Real sx;
    const Real w = CellThinW(x, m, k, j, i, sx);
    // (ray_book_lite / ray_book_face_f, x.bkff: the target's x1 faces' energy fluxes
    // fl (face i), fh (face i + 1), read below only where w != 0 off a wall.  CUDA: the
    // next lane's cell (t + 1, the same row) made face i + 1 as its own face i: taken
    // from it (one NOINLINE FaceFlux, the same call: bitwise), else made here)
    Real fl = 0.0, fh = 0.0;
    const bool nfx = x.bkff && w != 0.0;
#if defined(__CUDA_ARCH__)
    if (x.bkff && (blockDim.y & 31) == 0) {
      // (face i made where this cell or the last lane's, cell t - 1 of the same row,
      // reads it; face i + 1 taken from the next lane where it made it)
      // (their mask: the lanes that come here, by count: the warp's cells t0 .. nt - 1, t0 =
      // (tt/32) 31, all 32 but in the last warp.  Not __activemask(): it names the lanes
      // that happen to run together, and a shuffle needs every lane of its mask to call it
      // with the same mask, else its result is undefined (it can wait for ever).  A warp's
      // lanes are tt = 32 a .. 32 a + 31: blocks of whole warps, ranges cut at 32)
      const int nl = nt - (tt >> 5)*31;
      const unsigned am = (nl >= 32) ? 0xffffffffu : (1u << nl) - 1u;
      unsigned ln;
      asm("mov.u32 %0, %%laneid;" : "=r"(ln));
      const int tm = __shfl_up_sync(am, t, 1);
      const int nm = __shfl_up_sync(am, static_cast<int>(nfx), 1);
      const bool lw = ln > 0 && ((am >> (ln - 1)) & 1u) && tm == t - 1 && i > is && nm != 0;
      const bool mk = nfx || lw;
      if (mk) fl = FaceFlux(x, e, 0, m, k, j, i, true);
      const Real vn = __shfl_down_sync(am, fl, 1);
      const int tn = __shfl_down_sync(am, t, 1);
      const int nn = __shfl_down_sync(am, static_cast<int>(mk), 1);
      const bool sh = ln < 31 && ((am >> (ln + 1)) & 1u) && tn == t + 1 && nn != 0 &&
                      i < is + n1 - 1;
      if (hl) return;
      if (nfx) fh = sh ? vn : FaceFlux(x, e, 0, m, k, j, i + 1, true);
    } else if (hl) {   // (blocks not of whole warps: every lane for itself)
      return;
    } else if (nfx) {
      fl = FaceFlux(x, e, 0, m, k, j, i, true);
      fh = FaceFlux(x, e, 0, m, k, j, i + 1, true);
    }
#else
    if (nfx) {
      fl = FaceFlux(x, e, 0, m, k, j, i, true);
      fh = FaceFlux(x, e, 0, m, k, j, i + 1, true);
    }
#endif
    // the L_z R V dF h dd that the thin share takes off a cell's F_phi, per ring (rg:
    // N = R V dd dF, D = R V dd w R, w R): measured (HRFLUX), not returned
    auto lz_back = [&](const Real w, const Real rc, const Real v, const Real df) {
      if (!rng) return;
      const Real a = rc*v*dd;
      rg(m,0,k-ks,j-js,i-is) = a*df;
      rg(m,1,k-ks,j-js,i-is) = a*w*rc;
      rg(m,2,k-ks,j-js,i-is) = w*rc;
    };
    Real ae[3];
    for (int c = 0; c < 3; ++c) {
      ae[c] = x.feedback ? ct*x.w(m,CLW_A1+c,k,j,i)*x.w(m,e,k,j,i) +
                           HrBeta(x, e, c, m, k, j, i) : 0.0;
    }
    Real pi[3][2][3];   // (cs: each face's momentum flux once; else from pf, pq below)
    Real dvc[3];
    for (int dir = 0; dir < x.nf && x.cub && !sf; ++dir) {
      for (int s = 0; s < 2; ++s) {
        if (lay && dir == 0) {
          for (int c = 0; c < 3; ++c) pi[0][s][c] = pf(m,c,k,j,i+s);
        } else {
          HrPi3<false>(x, e, dir, m, k, j, i, s, pi[dir][s]);
        }
      }
    }
    for (int c = 0; c < 3; ++c) {
      Real dv = sf ? x.fcell(m,c,k,j,i) : 0.0;
      for (int dir = 0; dir < x.nf && !sf; ++dir) {
        const int dk = (dir == 2), dj = (dir == 1), di = (dir == 0);
        Real ph, pl;
        if (x.cub) {
          ph = pi[dir][1][c];
          pl = pi[dir][0][c];
        } else if (lay && dir == 0) {   // (pf: slot 2 times sin on sph)
          const Real sn = (x.sph && c == 2) ? x.tg(m,2,j) : 1.0;
          ph = pf(m,c,k,j,i+1)/sn;
          pl = pf(m,c,k,j,i)/sn;
        } else {   // (the face kernels' HrPi)
          ph = pq(m,3*dir+c,k+dk,j+dj,i+di);
          pl = pq(m,3*dir+c,k,j,i);
        }
        dv += x.geo ? DivW(x, dir, m, k, j, i, 1)*HrLever(x, dir, c, m, j, i, 1)*ph -
                      DivW(x, dir, m, k, j, i, 0)*HrLever(x, dir, c, m, j, i, 0)*pl
                    : (ph - pl)*InvDx(x, dir, m);
      }
      dv -= HrCurv(x, e, c, m, k, j, i);
      dvc[c] = dv;
      const Real fo = fn[c];
      // (the comoving source chi_T (F - a E)/c, a = v + D v (AdvectiveCoefficients), and
      // the beta term HrBeta, as the face rows: a moving opaque cell carries a E)
      x.fcell(m,c,k,j,i) = (q*fo - dv + ae[c])/dd;
      // (sph, slab: the thin share w of the rays' own flux factor times c E, all
      // faces' w (CellThinW); its momentum is not exact (the thin-share exception);
      // sph phi's L_z: ring, as cs)
      if (!x.cub) {   // (sph and the slab)
        Real tg = x.c*x.w(m,e,k,j,i)*x.fray(m,c,k,j,i);
        const int d3[3] = {c == 0, c == 1, c == 2};
        // (tg is read only where w != 0: a thick cell (w = 0) skips the face fluxes, two
        // FaceFlux calls per cell under ray_fvc / ray_book_face_f; the same bits)
        if (w == 0.0 || WallTarget(c, m, k, j, i, tg)) {
        } else if (x.bkff && c == 0) {
          // (ray_book_face_f: the area mean of its x1 faces' energy fluxes; in vacuum
          // r^2 F is kept to second order across the cell)
          const Real al = x.area[0](m,k,j,i), ah = x.area[0](m,k,j,i+1);
          tg = (al*fl + ah*fh)/(al + ah);
        }
        // (the rate sx/(1 - w): continuous into w = 1's F = T; a jump there loses the
        // sdirk2 order where w reaches 1)
        const Real sw = (w < 1.0) ? sx/(1.0 - w) : 0.0;
        // (the blend as one quotient, F (dd + w sw) = (1 - w) dd F1 + w (q F^n + (ct + sw)
        // T), not F1 + dF: F1 = (q F^n - div Pi + ae)/dd is the telegraph row's alone,
        // huge where w = 1 makes it irrelevant (a dark cell: div Pi 1e8 x T), and F1 +
        // (T - F1) kept its round-off, eps |F1|, layout dependent (geo_bits_cart rayt
        // blocks_x2 7e-7); w = 1: F = T exactly, w = 0: F1 itself)
        const Real f1 = x.fcell(m,c,k,j,i);
        const Real fw = (w < 1.0) ?
            ((w > 0.0) ? ((1.0 - w)*dd*f1 + w*(q*fo + (ct + sw)*tg))/(dd + w*sw) : f1) :
            tg;
        const Real df = fw - f1;
        x.fcell(m,c,k,j,i) = fw;
        const Real v = CellVolume(x, m, k, j, i), a = (c == 0) ? v*df*h*dd : 0.0;
        ps += a;
        pa += fabs(a);
        if (c == 2 && x.sph) lz_back(w, x.x1v(m,i)*x.tg(m,2,j), v, df);
      }
      if (slopes && !x.cub) kk(m,VET_T2_F1+c,k,j,i) = (x.fcell(m,c,k,j,i) - fo)/h;
    }
    if (!x.cub) return;
    // (cs: the thin share of all three components, the rays' g in the frame of y
    // (CsFrame): no phi symmetry holds a vacuum cell's F_phi; phi's L_z: ring)
    Real qf[3][3], rh[3];
    const Real rc = CsFrame(x, m, k, j, i, qf);
    for (int c = 0; c < 3; ++c) rh[c] = qf[0][c];
    // (cs, L_z: each face's torque with its own lever in place of the rows', CsTorque:
    // the difference goes into F_phi, so L_z telescopes; radial momentum unchanged;
    // face_surface: in div Pi already)
    Real dl = 0.0;
    const Real v = CellVolume(x, m, k, j, i);
    const Real xc = x.x1v(m,i)*rh[0], yc = x.x1v(m,i)*rh[1];
    for (int dir = 0; dir < x.nf && !sf; ++dir) {
      for (int s = 0; s < 2; ++s) {
        const bool x1l = lay && dir == 0;
        dl += (s ? 1.0 : -1.0)*CsTorque(x, dir, m, k, j, i, s, v, xc, yc, pi[dir][s][0],
                                        pi[dir][s][1], x1l ? &pf(m,3,k,j,i+s) : nullptr);
      }
    }
    // (as a force density in the rows, before the thin share: the gas's absorption of it
    // included)
    const Real dq = dl/(v*rc*dd);
    for (int c = 0; c < 3; ++c) x.fcell(m,c,k,j,i) -= dq*qf[2][c];
    // (cs: the rows sum the faces' closed vector areas, so a force along r over the
    // cell's curved r faces comes out short by |S|/A = 1 - O(dxi^2); as a radial
    // component, the gas's, sph's and F's own meaning, its div Pi takes the whole area A.
    // Along r_hat: no torque, L_z unchanged)
    {
      Real sv[3], sa;
      const Real af = CsFaceS(x, 0, m, k, j, i, 0, sv, sa);
      const Real dr = (af/sa - 1.0)*(dvc[0]*rh[0] + dvc[1]*rh[1] + dvc[2]*rh[2])/dd;
      for (int c = 0; c < 3; ++c) x.fcell(m,c,k,j,i) -= dr*rh[c];
    }
    Real fwb[3];   // (each axis's blended F; F rebuilt from them below, not F1 + dF)
    for (int b = 0; b < 3; ++b) {
      Real fb = 0.0, nb = 0.0;
      for (int c = 0; c < 3; ++c) {
        fb += qf[b][c]*x.fcell(m,c,k,j,i);
        nb += qf[b][c]*q*fn[c];
      }
      Real tg = x.c*x.w(m,e,k,j,i)*x.fray(m,b,k,j,i);
      // (a reflecting x1 face: the radial axis's target as sp's and the slab's; the
      // frame's r_hat is the x1 faces' normal; no lateral walls on the cubed sphere)
      // (ray_book_lite: the radial axis's target the area mean of the cell's two x1
      // faces' energy fluxes, as sp's ray_book_face_f: the cell's mean F, not c E times the
      // centre rays' flux factor; in vacuum r^2 F is kept across the cell)
      // (tg read only where w != 0, as the sph / slab rows)
      if (b == 0 && w != 0.0 && !WallTarget(0, m, k, j, i, tg) && x.bkff) {
        const Real al = x.ae0(m,k,j,i), ah = x.ae0(m,k,j,i+1);
        tg = (al*fl + ah*fh)/(al + ah);
      }
      const Real sw = (w < 1.0) ? sx/(1.0 - w) : 0.0;   // (as above)
      // (as the sph / slab rows: one quotient; w = 1: T exactly, w = 0: fb itself)
      fwb[b] = (w < 1.0) ?
          ((w > 0.0) ? ((1.0 - w)*dd*fb + w*(nb + (ct + sw)*tg))/(dd + w*sw) : fb) : tg;
      const Real df = fwb[b] - fb;
      const Real a = v*df*h*dd;
      if (b == 0) {ps += a; pa += fabs(a);}
      if (b == 2) lz_back(w, rc, v, df);
    }
    for (int c = 0; c < 3; ++c) {   // (qf orthonormal: F = sum_b F_b qf_b)
      x.fcell(m,c,k,j,i) = fwb[0]*qf[0][c] + fwb[1]*qf[1][c] + fwb[2]*qf[2][c];
    }
    Real sl[3];   // (the slopes in the frame of y, as u0's F)
    for (int c = 0; c < 3; ++c) {
      sl[c] = (x.fcell(m,c,k,j,i) - fn[c])/h;
    }
    ToHydroFrame(x, m, k, j, i, sl);
    for (int c = 0; c < 3 && slopes; ++c) kk(m,VET_T2_F1+c,k,j,i) = sl[c];
  }
};

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrCellFlux
//! \brief the qd LO: with E = work vector e, the cell F of
//! every cell from its backward-Euler row
//!   (F - F^n)/(c^2 h) + div Pi + chi_T (F - a E)/c = beta (kP a T^4 - kE E)
//! with the faces' momentum fluxes Pi (HrPi), so the momentum is exact; spherical polar:
//! the levers and curvature of HrLever, HrCurv.  sdirk2: F^n is the stage's old vector
//! (u0 + t2inc, channels VET_T2_F1 + c), the stage slope K = (F - F^n)/h.
//! The F_phi a cell takes off its row (cs: the thin share) moves L_z R V dF (1/c^2 +
//! h chi_T/c).  No L_z goes back to the gas or the rings (USER 12-12, lz_return
//! removed): the L_z ledger (LzBook, the write-back's dlz) holds the thin share's and
//! flux_cone's; HRFLUX's "L_z to the rings" (verbose) is the thin share's sum (measured).
//! F_phi is bounded by flux_cone.
//! diag = false (VelocityUpdate's per-pass rows): the same rows without the printed
//! momentum sums (no reduction, no print)

void RadiationVet::HrCellFlux(const int e, const bool diag) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  SolveArgs x = MakeArgs();
  auto u0_ = u0;
  const Real q = 1.0/(c_light*c_light*dt_sub), h = dt_sub;
  const bool stg = (t2_solve == VET_T2S_STAGE1 || t2_solve == VET_T2S_STAGE2);
  const bool slopes = (t2_solve != VET_T2S_NONE);
  auto inc = t2inc;
  auto kk = (t2_solve == VET_T2S_STAGE1) ? t2k2 : t2k1;
  // (sph: the radial momentum the thin share adds, V dF (1/c^2 + h chi/c), signed and
  // absolute sums, printed)
  const int is = indcs.is, js = indcs.js, ks = indcs.ks, n1 = indcs.nx1, n2 = indcs.nx2;
  const int n3 = indcs.nx3;
  Real dp[2] = {0.0, 0.0};
  // (the ring channels N, D, w R: measured only, HRFLUX at verbose > 0)
  const bool rng = (x.cub || x.sph) && diag && cln_verbose > 0;
  auto rg = rng ? ScratchView<DvceArray5D<Real>>("cln_hrrg", nmb1 + 1, 3, n3, n2, n1)
                : DvceArray5D<Real>();
  // (layered mesh: each x1 face's momentum flux once, a coarse interface face's the sum
  // of its fine sub-faces' (LayerBV::FixFlux, as LayerMatch the energy flux's), so the
  // rows' momentum telescopes across a 2:1 interface; L_z too: the torque is summed, with
  // the rows' own arms (sph: slot 2 times sin(x2v), cs: slot 3), not the hydro's)
  const bool lay = pmy_pack->pmesh->layered;
  const bool sf = x.fsf;   // (face_surface: below, each face once, not per cell)
  auto pf = (lay || sf) ? ScratchView<DvceArray5D<Real>>("cln_hrpf", nmb1 + 1, 3 + x.cub,
                              u0.extent_int(2), u0.extent_int(3), u0.extent_int(4))
                        : DvceArray5D<Real>();
  const SolveArgs *px = (lay || sf || !x.cub) ? DevArgs(x, 0) : nullptr;
  if (lay) {
    const HrFaceGrid g{nmb1, is, js, ks, n1, n2, n3};
    if (UseSphArgs(x)) {
      HrPiLayerFaces(AsSph(px), e, pf, g);
    } else {
      HrPiLayerFaces(px, e, pf, g);
    }
    pmy_pack->pmesh->play->FixFlux(pf);
  }
  // (no face_surface, sph and the slab: each face's three HrPi once, in a kernel per
  // direction, read by the rows. HrPi is single valued (both cells evaluate it alike), so
  // these are the bits the rows made themselves; the rows' kernel stays small (with the
  // six faces inline it took 73 ms per call on an H200, c396). cs: the rows' own, as
  // before)
  const bool fo = !sf && !x.cub;
  auto pq = fo ? ScratchView<DvceArray5D<Real>>("cln_hrpq", nmb1 + 1, 3*x.nf,
                     u0.extent_int(2), u0.extent_int(3), u0.extent_int(4))
               : DvceArray5D<Real>();
  // (face_surface: div Pi summed in cln_fcell, one direction's faces after the other)
  if (fo) {   // (one kernel per direction, n a template argument: HrPiFacesDir)
    const HrFaceGrid g{nmb1, is, js, ks, n1, n2, n3};
    if (UseSphArgs(x)) {
      if (!lay) HrPiFacesDir<0>(AsSph(px), e, pq, g);
      HrPiFacesDir<1>(AsSph(px), e, pq, g);
      HrPiFacesDir<2>(AsSph(px), e, pq, g);
    } else {
      if (!lay) HrPiFacesDir<0>(px, e, pq, g);
      if (x.nf > 1) HrPiFacesDir<1>(px, e, pq, g);
      if (x.nf > 2) HrPiFacesDir<2>(px, e, pq, g);
    }
  }
  for (int dir = 0; sf && dir < x.nf; ++dir) {
    const int di = (dir == 0), dj = (dir == 1), dk = (dir == 2);
    const bool x1l = lay && dir == 0;
    const int nl = (dir == 0) ? is + n1 : ((dir == 1) ? js + n2 : ks + n3);
    if (!x1l) {
      SolveFor("cln_hrpd", nmb1, ks, ks+n3-1+dk, js, js+n2-1+dj, is, is+n1-1+di,
      KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
        const int s = ((dir == 0) ? i : ((dir == 1) ? j : k)) == nl;   // (as above)
        Real p[3];
        DirCase(dir, [&](auto d) {
          constexpr int n = decltype(d)::value;
          HrPi3(*px, e, n, m, k - s*(n == 2), j - s*(n == 1), i - s*(n == 0), s, p);
        });
        for (int c = 0; c < 3; ++c) pf(m,c,k,j,i) = p[c];
      });
    }
    SolveFor("cln_hrdv", nmb1, ks, ks + n3 - 1, js, js + n2 - 1, is, is + n1 - 1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const SolveArgs &x = *px;
      for (int c = 0; c < 3; ++c) {
        const Real sn = (x1l && x.sph && c == 2) ? x.tg(m,2,j) : 1.0;
        const Real ph = pf(m,c,k+dk,j+dj,i+di)/sn, pl = pf(m,c,k,j,i)/sn;
        x.fcell(m,c,k,j,i) = (dir ? x.fcell(m,c,k,j,i) : 0.0) + (x.geo ?
            DivW(x, dir, m, k, j, i, 1)*HrLever(x, dir, c, m, j, i, 1)*ph -
            DivW(x, dir, m, k, j, i, 0)*HrLever(x, dir, c, m, j, i, 0)*pl :
            (ph - pl)*InvDx(x, dir, m));
      }
      if (!x.cub) return;
      Real qf[3][3], dl = 0.0;   // (cs: L_z's torque, as below)
      const Real rc = CsFrame(x, m, k, j, i, qf), v = CellVolume(x, m, k, j, i);
      const Real xc = x.x1v(m,i)*qf[0][0], yc = x.x1v(m,i)*qf[0][1];
      for (int s = 0; s < 2; ++s) {
        const int kf = k + s*dk, jf = j + s*dj, iff = i + s*di;
        dl += (s ? 1.0 : -1.0)*CsTorque(x, dir, m, k, j, i, s, v, xc, yc,
                                        pf(m,0,kf,jf,iff), pf(m,1,kf,jf,iff),
                                        x1l ? &pf(m,3,kf,jf,iff) : nullptr);
      }
      for (int c = 0; c < 3; ++c) x.fcell(m,c,k,j,i) += dl/(v*rc)*qf[2][c];
    });
  }
  const int nt = (nmb1 + 1)*n3*n2*n1;
#ifndef ATHENA_LB_HRCF   // (build-time register cap of the rows)
#define ATHENA_LB_HRCF 2
#endif
  using HrPol = Kokkos::RangePolicy<DevExeSpace,
                                    Kokkos::LaunchBounds<256, ATHENA_LB_HRCF>>;
  auto rows = [&](const auto &xa) {
    using SA = std::decay_t<decltype(xa)>;
    HrRow<SA> row{xa, e, is, js, ks, n1, n2, n3, q, h, stg, slopes, rng, u0_, inc,
                  kk, pf, pq, rg};
    row.nt = nt;
#if defined(KOKKOS_ENABLE_CUDA)
    row.h31 = x.bkff;
#endif
    const int ntt = row.h31 ? ((nt + 30)/31)*32 : nt;
    if (diag) {
      // (the warps of 31 cells need each block's work to start on a multiple of 32: the
      // reduce's parts rounded to it; dp printed only)
      HrPol pol(DevExeSpace(), 0, ntt);
      if (row.h31) pol.set_chunk_size(32);
      Kokkos::parallel_reduce("cln_hrcf", pol, row, dp[0], dp[1]);
    } else {
      Kokkos::parallel_for("cln_hrcf", HrPol(DevExeSpace(), 0, ntt), row);
    }
  };
  if (UseSphArgs(x)) {
    rows(*AsSph(&x));
  } else {
    rows(x);
  }
  Real tq = 0.0;
  if (rng) {   // (the rings' thin-share torque sum tq, printed below)
    DvceArray4D<Real> rb;
    HrRingSums(pmy_pack, x.cub, rg, rb, tq, !diag);
  }
  // flux_cone: |F| <= c E (E of work vector e), F scaled towards 0 as the old trunk's
  // faces were, so the gas's drag is that of a realisable flux.  The momentum cut, V dF
  // (1/c^2 + h chi_T/c), is booked (FluxConeBook); its L_z (sph, cs) by the write-back's
  // L_z ledger (dlz: the cell's F_phi after the cut)
  auto fx = diag ? ScratchView<DvceArray5D<Real>>("cln_fcx", nmb1 + 1, 3, n3, n2, n1)
                 : DvceArray5D<Real>();
  par_for("cln_fcone", DevExeSpace(), 0, nmb1, ks, ks + n3 - 1, js, js + n2 - 1, is,
          is + n1 - 1, KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    Real d[3];
    const bool cut = FluxConeCut(x.c*x.w(m,e,k,j,i), x.fcell(m,0,k,j,i),
                                 x.fcell(m,1,k,j,i), x.fcell(m,2,k,j,i), d);
    const Real a = CellVolume(x, m, k, j, i)*h*(q + x.op(m,VET_OP_T,k,j,i)/x.c);
    for (int c = 0; c < 3; ++c) {
      if (diag) fx(m,c,k-ks,j-js,i-is) = a*d[c];
      if (cut) x.fcell(m,c,k,j,i) -= d[c];
    }
    if (!cut) return;
    ToHydroFrame(x, m, k, j, i, d);
    for (int c = 0; c < 3 && slopes; ++c) kk(m,VET_T2_F1+c,k,j,i) -= d[c]/h;
  });
  if (diag) FluxConeBook(fx, true);
  if ((!x.sph && !x.cub) || !diag || cln_verbose == 0) return;   // (dp: printed only)
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, dp, 2, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
  if (global_variable::my_rank == 0 && cln_verbose > 0) {
    std::printf("HRFLUX thin share cycle %d radial momentum added %.6e |.| %.6e (h %.6e)",
                pmy_pack->pmesh->ncycle, dp[0], dp[1], h);
    if (rng) std::printf(" L_z to the rings %.6e", tq);
    std::printf("\n");
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::FluxConeBook
//! \brief flux_cone's cut momentum fx (cells from 0; Cartesian on cs, else the rows'
//! components): cln_fcb its sums as HrBooks' components (wb: a write-back's), cln_fcn the
//! run's cells cut and signed sums (ImplicitReport), p_ledger's class cut; nothing to sum
//! where no cell is cut

void RadiationVet::FluxConeBook(const DvceArray5D<Real> &fx, const bool wb) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, js = id.js, ks = id.ks;
  const int nc = pmy_pack->nmb_thispack*id.nx3*id.nx2*id.nx1;
  const int n1 = id.nx1, n2 = id.nx2, n3 = id.nx3;
  Real n = 0.0;
  Kokkos::parallel_reduce("cln_fconn", Kokkos::RangePolicy<>(DevExeSpace(), 0, nc),
  KOKKOS_LAMBDA(const int t, Real &a) {
    const int i = t % n1, j = (t/n1) % n2, k = (t/(n1*n2)) % n3, m = t/(n1*n2*n3);
    if (fx(m,0,k,j,i) != 0.0 || fx(m,1,k,j,i) != 0.0 || fx(m,2,k,j,i) != 0.0) a += 1.0;
  }, n);
  n = GlobalReduce(n, false);
  for (int c = 0; c < 3 && wb; ++c) cln_fcb[c] = 0.0;
  if (cln_insteady) return;   // (the steady start: no step, not counted)
  if (!(n > 0.0)) {   // (the ledger's slope of this stage: 0, not the last cut's)
    if (wb && cln_feedback) {
      p_ledger::Withheld(0, cln_fcb, PSlope(t2_solve), dt_sub, true);
    }
    return;
  }
  SolveArgs x = MakeArgs();
  Real p[4];   // (1: r V F_theta on sph, HrBooks'; 3: V F_theta, p_ledger's)
  for (int b = 0; b < 2; ++b) {
    const auto s = GlobalSums(pmy_pack, "cln_fconb", 2,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &s0,
                  Real &s1) {
      const int kr = k - ks, jr = j - js, ir = i - is;
      s0 += fx(m,2*b,kr,jr,ir);
      s1 += fx(m,1,kr,jr,ir)*((b == 0 && x.sph) ? x.x1v(m,i) : 1.0);
    });
    p[2*b] = s[0];
    p[2*b+1] = s[1];
  }
  for (int c = 0; c < 3 && wb; ++c) cln_fcb[c] = p[c];
  cln_fcn[0] += n;
  for (int c = 0; c < 3; ++c) cln_fcn[1+c] += p[c];
  if (p_ledger::on && cln_feedback) {
    Real a[3] = {p[0], p[3], p[2]};
    if (x.cub) {   // (P_r only)
      a[0] = GlobalSums(pmy_pack, "cln_fconr", 1,
      KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &s, Real &) {
        for (int c = 0; c < 3; ++c) s += x.g.At<CLG_R>(m,c,k,j,i)*fx(m,c,k-ks,j-js,i-is);
      })[0];
      a[1] = a[2] = 0.0;
    }
    if (wb) {
      p_ledger::Withheld(0, a, PSlope(t2_solve), dt_sub, true);
    } else {
      p_ledger::ConeState(a, t2_solve == VET_T2S_STAGE1);
    }
  }
  if (cln_verbose > 0 && global_variable::my_rank == 0) {
    std::printf("CLEAN FCONE cycle %d t2s %d%s cells %.0f momentum cut %.6e %.6e %.6e\n",
                pmy_pack->pmesh->ncycle, t2_solve, wb ? "" : " state", n, p[0], p[1],
                p[2]);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void HrFaceFDir
//! \brief HrFaceF's faces normal to n, n and the args' type template arguments (as
//! RhsFacesDir): F = Phi, the memory F_v = the flux at w = 0 (args xz) and its slope

template <int n, typename SA, typename SZ>
static void HrFaceFDir(const SA *px, const SZ *pz, const HrFaceGrid &g, const bool dok,
                       const int kd, const bool phr) {
  constexpr int di = (n == 0), dj = (n == 1), dk = (n == 2);
  SolveFor("cln_hrff", g.nmb1, g.ks, g.ks+g.n3-1+dk, g.js, g.js+g.n2-1+dj, g.is,
           g.is+g.n1-1+di,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SA &x = *px;   // in device memory: no per-thread copy
    const auto &fc = x.fc[n];
    const bool b = IsBoundaryFace(x, n, m, k, j, i);
    const Real f = (b && !phr) ? FaceFlux<n>(x, CLW_X, n, m, k, j, i, true) :
                                 fc(m,CLF_PT,k,j,i);
    const Real v = b ? 0.0 : FaceFluxBody<n>(*pz, CLW_X, n, m, k, j, i, true);
    if (dok && kd > 0) fc(m,kd,k,j,i) = (v - fc(m,CLF_N+3,k,j,i))/x.h;
    if (dok) fc(m,CLF_N+3,k,j,i) = v;
    fc(m,CLF_N,k,j,i) = f;
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrFaceF
//! \brief at WriteBack: each face's F (CLF_N, WriteBack's f0x) is the energy flux Phi
//! that moved E (CLF_PT; FaceFlux on physical faces), so the energy flux is the momentum
//! F exactly; inner faces keep the telegraph branch's flux (HrBranch) as the next step's
//! memory F_v (CLF_N + 3), a converged solve's only; a sdirk2 stage's also its slope
//! (CLF_KD, CLF_KD + 1), both tied across MeshBlock faces (CsFaceTie).
//! The gas's drag is HrCellFlux's (called before): the rows' with the thin share

void RadiationVet::HrFaceF() {
  // (the memory's donor E_k at a MeshBlock face: its ghosts, as the face tie's owner
  // reads them; an sdirk2 stage's last E_k has none yet)
  GhostFill(cln_w, CLW_EK, 1, 0, 1);
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  SolveArgs x = MakeArgs();
  const bool sph = UseSphArgs(x);   // (of the solve's args)
  x.xq = -1;   // (the central cross flux, as WriteBack's xc; else F_v has none)
  SolveArgs xz = x;
  xz.wz = true;   // (the telegraph branch, FaceFlux at w = 0)
  const bool dok = cln_dok;
  const int kd = (t2_solve == VET_T2S_NONE) ? 0 :
                 ((t2_solve == VET_T2S_STAGE1) ? CLF_KD + 1 : CLF_KD);
  const SolveArgs *px = DevArgs(x, 0), *pz = DevArgs(xz, 1);
  const HrFaceGrid g{nmb1, id.is, id.js, id.ks, id.nx1, id.nx2, id.nx3};
  hostpump::Poke(30.0);   // (the launches of HrFaceFDir)
  if (sph) {
    HrFaceFDir<0>(AsSph<2>(px), AsSph<3>(pz), g, dok, kd, cln_phir);
    HrFaceFDir<1>(AsSph<2>(px), AsSph<3>(pz), g, dok, kd, cln_phir);
    HrFaceFDir<2>(AsSph<2>(px), AsSph<3>(pz), g, dok, kd, cln_phir);
  } else {
    HrFaceFDir<0>(px, pz, g, dok, kd, cln_phir);
    if (x.nf > 1) HrFaceFDir<1>(px, pz, g, dok, kd, cln_phir);
    if (x.nf > 2) HrFaceFDir<2>(px, pz, g, dok, kd, cln_phir);
  }
  CsFaceTie((kd > 0) ? 2 : 1, CLF_N + 3, kd);
  // (verbose > 0: the force the gas takes this solve, sum V chi_T cln_fcell/c, printed)
  if (cln_verbose == 0) return;
  const int n1 = id.nx1, n2 = id.nx2, n3 = id.nx3, is = id.is, js = id.js, ks = id.ks;
  Real fg[3];
  for (int c = 0; c < 3; ++c) {
    Kokkos::parallel_reduce("cln_hrffg", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            (nmb1 + 1)*n3*n2*n1),
    KOKKOS_LAMBDA(const int t, Real &a) {
      const int i = is + t % n1, j = js + (t/n1) % n2, k = ks + (t/(n1*n2)) % n3;
      const int m = t/(n1*n2*n3);
      a += CellVolume(x, m, k, j, i)*x.op(m,VET_OP_T,k,j,i)*x.fcell(m,c,k,j,i)/x.c;
    }, fg[c]);
  }
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, fg, 3, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
  if (global_variable::my_rank == 0) {
    std::printf("HRFLUX face_f cycle %d gas force %.10e %.10e %.10e\n",
                pmy_pack->pmesh->ncycle, fg[0], fg[1], fg[2]);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::HrBooks
//! \brief the solve's energy and momentum books (phase 0 before it, 1 after):
//!   res_E = d sum V (E + gas total energy) + h sum_bnd A Phi_out,
//!   res_p = d sum V F/c^2 + sum V dm_gas + h sum_bnd A Pi_out (each component; dm_gas
//!   the gas's share as CellMomentumChange gives it, h chi_T F/c, also for frozen gas;
//!   sph: less h sum V HrCurv, theta as r p_theta and phi as L_z with HrLever's levers;
//!   cs: x, y and L_z),
//! relative to the sums of their magnitudes; printed once per solve (rank 0)

void RadiationVet::HrBooks(const int phase) {
  const radvet::PhaseMark ph_mark("ph:mom_books");
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, nx1 = id.nx1, nx2 = id.nx2, nx3 = id.nx3;
  const int is = id.is, js = id.js, ks = id.ks, nkji = nx3*nx2*nx1;
  SolveArgs x = MakeArgs();
  FluidRef fl = FluidRef::Get(pmy_pack);
  auto uh = fl.u0;
  auto u0_ = u0;
  const Real ic2 = 1.0/(c_light*c_light), h = dt_sub;
  const bool bnd = (phase == 1);
  const bool stg = (t2_solve == VET_T2S_STAGE1 || t2_solve == VET_T2S_STAGE2);
  auto inc = t2inc;
  // q: 0..3 the state's E and momenta; 4..7 the boundary outflows; 8..11 magnitudes
  // (summed for the printed books only: verbose > 0, every books_every cycles)
  const bool sums = cln_verbose > 0 && pmy_pack->pmesh->ncycle % cln_bookn == 0;
  Real q[12] = {0.0};
  // (one launch: the twelve sums of one pass over the cells, each in its own reducer)
  auto one = KOKKOS_LAMBDA(const int idx, const int n, Real &sum) {
    int t = idx;
    const int i = t % nx1 + is;
    t /= nx1;
    const int j = t % nx2 + js;
    t /= nx2;
    const int k = t % nx3 + ks;
    const int m = t/nx3;
    const int c = n % 4;
    // (sph: theta as r V F_theta and phi as L_z, r sin(theta) V F_phi: what the rows
    // conserve with HrLever's r-face levers)
    const Real v = CellVolume(x, m, k, j, i)*((x.sph && c == 3) ? x.x1v(m,i)*x.tg(m,2,j)
                                              : ((x.sph && c == 2) ? x.x1v(m,i) : 1.0));
    // (cs: F Cartesian, u0's in the frame of y)
    auto fy = [&](const bool ad) {
      Real f[3];
      for (int b = 0; b < 3; ++b) {
        f[b] = u0_(m,VET_F1+b,k,j,i) + (ad ? inc(m,VET_T2_F1+b,k,j,i) : 0.0);
      }
      ToHydroFrame(x, m, k, j, i, f, true);
      // (cs, c = 3: L_z, (X x F)_z with X the cell centre)
      if (x.cub && c == 3) {
        return x.x1v(m,i)*(x.g.At<CLG_R>(m,0,k,j,i)*f[1] -
                           x.g.At<CLG_R>(m,1,k,j,i)*f[0]);
      }
      return f[c-1];
    };
    if (n < 4 || n >= 8) {
      // (a sdirk2 stage's phase 0: its old vector, with the increments t2inc)
      const bool ad = stg && !bnd && n < 4;
      const Real ie = ad ? inc(m,VET_T2_E,k,j,i) + inc(m,VET_T2_EN,k,j,i) : 0.0;
      const Real s = (c == 0) ? u0_(m,VET_E,k,j,i) + uh(m,IEN,k,j,i) + ie
                              : fy(ad)*ic2;
      sum += v*((n < 4) ? s : fabs(s));
      return;
    }
    if (!bnd) return;
    if (c > 0) {   // (the gas's share as it takes it: CellMomentumChange)
      Real dm[3], mg[3];
      CellMomentumChange(x, CLW_X, m, k, j, i, dm, mg);
      const Real g = (x.cub && c == 3) ? x.x1v(m,i)*(x.g.At<CLG_R>(m,0,k,j,i)*dm[1] -
                                                     x.g.At<CLG_R>(m,1,k,j,i)*dm[0])
                                       : dm[c-1];
      sum += v*g - h*v*HrCurv(x, CLW_X, c - 1, m, k, j, i);
    }
    for (int dir = 0; dir < x.nf; ++dir) {
      const int dk = (dir == 2), dj = (dir == 1), di = (dir == 0);
      for (int s = 0; s < 2; ++s) {
        if (!IsBoundaryFace(x, dir, m, k+s*dk, j+s*dj, i+s*di)) continue;
        // (cs, c = 3: an x1 boundary face's torque per area, r_f (S/|S| x Pi)_z, as
        // HrCellFlux's lever)
        Real sv[3] = {0.0, 0.0, 1.0}, sa = 1.0;
        if (x.cub && c == 3) CsFaceS(x, dir, m, k, j, i, s, sv, sa);
        const Real f = (c == 0) ?
            FaceFlux(x, CLW_X, dir, m, k+s*dk, j+s*dj, i+s*di, true) :
            ((x.cub && c == 3) ? x.x1f(m,i+s)/sa*
             (sv[0]*HrPi(x, CLW_X, dir, 1, m, k, j, i, s) -
              sv[1]*HrPi(x, CLW_X, dir, 0, m, k, j, i, s)) :
             HrPi(x, CLW_X, dir, c - 1, m, k, j, i, s)*
             HrLever(x, dir, c - 1, m, j, i, s));
        sum += (s ? 1.0 : -1.0)*h*v*DivW(x, dir, m, k, j, i, s)*f;
      }
    }
  };
  if (sums) {
    Kokkos::parallel_reduce("cln_hrbooks", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            nmb*nkji),
    KOKKOS_LAMBDA(const int idx, Real &s0, Real &s1, Real &s2, Real &s3, Real &s4,
                  Real &s5, Real &s6, Real &s7, Real &s8, Real &s9, Real &s10,
                  Real &s11) {
      Real *sm[12] = {&s0, &s1, &s2, &s3, &s4, &s5, &s6, &s7, &s8, &s9, &s10, &s11};
      for (int n = 0; n < 12; ++n) {
        if (bnd || n < 4 || n >= 8) one(idx, n, *sm[n]);   // (phase 0: no outflows)
      }
    }, Kokkos::Sum<Real>(q[0]), Kokkos::Sum<Real>(q[1]), Kokkos::Sum<Real>(q[2]),
       Kokkos::Sum<Real>(q[3]), Kokkos::Sum<Real>(q[4]), Kokkos::Sum<Real>(q[5]),
       Kokkos::Sum<Real>(q[6]), Kokkos::Sum<Real>(q[7]), Kokkos::Sum<Real>(q[8]),
       Kokkos::Sum<Real>(q[9]), Kokkos::Sum<Real>(q[10]), Kokkos::Sum<Real>(q[11]));
  }
  // (flux_cone's cut, rank 0 alone: the gas's share besides CellMomentumChange; sph, cs:
  // its L_z in the L_z ledger)
  for (int c = 0; c < 3 && bnd && global_variable::my_rank == 0; ++c) {
    if (c < 2 || !(x.sph || x.cub)) q[5+c] += cln_fcb[c];
  }
#if MPI_PARALLEL_ENABLED
  if (sums) MPI_Allreduce(MPI_IN_PLACE, q, 12, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
  if (phase == 0) {
    for (int n = 0; n < 4; ++n) {cln_books0[n] = q[n]; cln_books0[4+n] = q[8+n];}
    // (the cell F rows' F, which the passes' gas momentum reads: F^n until HrCellFlux,
    // a restart's and a dt_retry's alike)
    if (cln_fcell.extent_int(0) != nmb) {
      RV_REALLOC(cln_fcell, nmb, 3, u0.extent_int(2), u0.extent_int(3),
                      u0.extent_int(4));
    }
    Kokkos::deep_copy(cln_fcell, Kokkos::subview(u0, Kokkos::ALL,
                                            std::make_pair(VET_F1, VET_F1 + 3),
                                            Kokkos::ALL, Kokkos::ALL, Kokkos::ALL));
    if (x.cub) {   // (cs: cln_fcell Cartesian)
      auto hf = cln_fcell;
      par_for("cln_hrf_cs", DevExeSpace(), 0, nmb - 1, ks, id.ke, js, id.je, is, id.ie,
      KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
        Real f[3] = {hf(m,0,k,j,i), hf(m,1,k,j,i), hf(m,2,k,j,i)};
        ToHydroFrame(x, m, k, j, i, f, true);
        for (int b = 0; b < 3; ++b) hf(m,b,k,j,i) = f[b];
      });
    }
    return;
  }
  // ray_fvc: the step's energy against U^n (u1, the gas's u1; t2s 2 or a backward-Euler
  // solve: the step's own change, a closed box's whole books), all ranks
  Real st[3] = {0.0, 0.0, 0.0};
  if (sums && vgd_fvc) {
    auto u1_ = u1;
    auto g1 = fl.u1;
    const bool fon = fl.on;
    Kokkos::parallel_reduce("cln_hrstep", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            nmb*nkji),
    KOKKOS_LAMBDA(const int idx, Real &a, Real &b, Real &c) {
      int t = idx;
      const int i = t % nx1 + is;
      t /= nx1;
      const int j = t % nx2 + js;
      t /= nx2;
      const int k = t % nx3 + ks;
      const int m = t/nx3;
      const Real v = CellVolume(x, m, k, j, i);
      const Real en = u0_(m,VET_E,k,j,i) + (fon ? uh(m,IEN,k,j,i) : 0.0);
      const Real eo = u1_(m,VET_E,k,j,i) + (fon ? g1(m,IEN,k,j,i) : 0.0);
      a += v*en;
      b += v*eo;
      c += v*(fabs(en) + fabs(eo));
    }, Kokkos::Sum<Real>(st[0]), Kokkos::Sum<Real>(st[1]), Kokkos::Sum<Real>(st[2]));
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, st, 3, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
  }
  if (!sums || global_variable::my_rank != 0) return;
  Real r[4];
  Real sc0 = 1.0;
  for (int c = 0; c < 4; ++c) {
    const Real sc = cln_books0[4+c] + q[8+c] + fabs(q[4+c]);
    r[c] = (q[c] - cln_books0[c] + q[4+c])/((sc > 0.0) ? sc : 1.0);
    if (c == 0) sc0 = (sc > 0.0) ? sc : 1.0;
  }
  // the E rows' memory (ray_fvc, OldVector): sum V (J^n - E^n) is a source of this
  // solve's energy, booked as mem_E (res_E is net of it); gap_E the same sum where the
  // memory is E^n
  r[0] -= cln_fvc_dm/sc0;
  std::printf("HRFLUX books cycle %d res_E %.3e res_p %.3e %.3e %.3e\n",
              pmy_pack->pmesh->ncycle, r[0], r[1], r[2], r[3]);
  if (vgd_fvc) {
    std::printf("HRFLUX fvcmem cycle %d t2s %d mem_E %.6e gap_E %.6e step_E %.6e "
                "(of sum %.6e)\n", pmy_pack->pmesh->ncycle, t2_solve, cln_fvc_dm/sc0,
                cln_fvc_dg/sc0, (st[0] - st[1])/((st[2] > 0.0) ? st[2] : 1.0), sc0);
  }
}

}  // namespace radvet
