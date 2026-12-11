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
//! \fn void RadiationVet::HrCellFlux
//! \brief the qd LO: with E = work vector e, the cell F of
//! every cell from its backward-Euler row
//!   (F - F^n)/(c^2 h) + div Pi + chi_T (F - a E)/c = beta (kP a T^4 - kE E)
//! with the faces' momentum fluxes Pi (HrPi), so the momentum is exact; spherical polar:
//! the levers and curvature of HrLever, HrCurv.  sdirk2: F^n is the stage's old vector
//! (u0 + t2inc, channels VET_T2_F1 + c), the stage slope K = (F - F^n)/h.
//! The F_phi a cell takes off its row (cs: the thin share) moves L_z R V dF (1/c^2 +
//! h chi_T/c); each x1 shell ring gets its sum back as the w-weighted rigid rotation
//! dF = -w R d (HrRingSums, exact and layout-invariant), so L_z is exact with no ledger.
//! lz_return = star: only the cells of chi_T dx1 > 1 (their L_z is the gas's drag) give
//! to and take from their ring, the others' L_z is all gas's as one rigid rotation
//! (lz_spin).  lz_return = none: neither, nor flux_cone's L_z: the L_z ledger (LzBook)
//! holds it, and HRFLUX's "L_z to the rings" (verbose) the thin share's sum (measured).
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
  const bool str = cln_lzstar, non = cln_lznone;   // (lz_return = star, none)
  const bool rng = x.cub || x.sph;   // (the ring channels N, D, w R)
  auto rg = rng ? ScratchView<DvceArray5D<Real>>("cln_hrrg", nmb1 + 1, 3, n3, n2, n1)
                : DvceArray5D<Real>();
  const bool lzx = diag && rng;   // (lz_spin's L_z per cell)
  auto lx = lzx ? ScratchView<DvceArray4D<Real>>("cln_lxx", nmb1 + 1, u0.extent_int(2),
                                                 u0.extent_int(3), u0.extent_int(4))
                : DvceArray4D<Real>();
  if (lzx) Kokkos::deep_copy(DevExeSpace(), lx, 0.0);
  // (layered mesh: each x1 face's momentum flux once, a coarse interface face's the sum
  // of its fine sub-faces' (LayerBV::FixFlux, as LayerMatch the energy flux's), so the
  // rows' momentum telescopes across a 2:1 interface; L_z too: the torque is summed, with
  // the rows' own arms (sph: slot 2 times sin(x2v), cs: slot 3), not the hydro's)
  const bool lay = pmy_pack->pmesh->layered;
  const bool sf = x.fsf;   // (face_surface: below, each face once, not per cell)
  auto pf = (lay || sf) ? ScratchView<DvceArray5D<Real>>("cln_hrpf", nmb1 + 1, 3 + x.cub,
                              u0.extent_int(2), u0.extent_int(3), u0.extent_int(4))
                        : DvceArray5D<Real>();
  if (lay) {
    par_for("cln_hrpf", DevExeSpace(), 0, nmb1, ks, ks + n3 - 1, js, js + n2 - 1, is,
            is + n1, KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const int s = (i == is + n1) ? 1 : 0;   // (the last face from its own cell)
      Real p[3];
      HrPi3(x, e, 0, m, k, j, i - s, s, p);
      for (int c = 0; c < 3; ++c) pf(m,c,k,j,i) = p[c];
      if (x.sph) pf(m,2,k,j,i) *= x.tg(m,2,j);
      if (!x.cub) return;
      Real sv[3], sa;
      CsFaceS(x, 0, m, k, j, i - s, s, sv, sa);
      pf(m,3,k,j,i) = x.x1f(m,i)*(sv[0]*pf(m,1,k,j,i) - sv[1]*pf(m,0,k,j,i))/sa;
    });
    pmy_pack->pmesh->play->FixFlux(pf);
  }
  // (face_surface: div Pi summed in cln_fcell, one direction's faces after the other)
  const SolveArgs *px = sf ? DevArgs(x, 0) : nullptr;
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
  auto row = KOKKOS_LAMBDA(const int t, Real &ps, Real &pa) {
    const int i = is + t % n1, j = js + (t/n1) % n2, k = ks + (t/(n1*n2)) % n3;
    const int m = t/(n1*n2*n3);
    // (F^n: u0's, the stage's old vector; cs: Cartesian from the frame of y)
    Real fn[3];
    for (int c = 0; c < 3; ++c) {
      fn[c] = u0_(m,VET_F1+c,k,j,i) + (stg ? inc(m,VET_T2_F1+c,k,j,i) : 0.0);
    }
    ToHydroFrame(x, m, k, j, i, fn, true);
    // (the thin share, 0 < w < 1, relaxes F to c E g at the cell's light crossing,
    // sx = 1/(c dl), dl its x1 width, alongside chi_T/c:
    //  F (q + chi_T/c + w sx) = q F^n + (1-w) (ae - div Pi) + w (chi_T/c + sx) T,
    // T = c E g: a static state's F at any dt (WB); w = 1: F = T.  ae: chi_T a E/c and
    // the beta term, not in w's part: the rays' lab flux T holds them)
    const Real ct = x.op(m,VET_OP_T,k,j,i)/x.c, dd = q + ct;
    const Real sx = 1.0/(x.c*(x.geo ? x.x1f(m,i+1) - x.x1f(m,i) : 1.0/InvDx(x, 0, m)));
    // the L_z R V dF h dd that the thin share takes off a cell's F_phi goes to its ring
    // (rg: N = R V dd dF, D = R V dd w R, w R) or, lz_return = star and chi_T dx1 <= 1,
    // to all gas (lx); such a cell has w = dF = 0 in its ring
    const bool spin = str && ct <= sx;
    auto lz_back = [&](const Real w, const Real rc, const Real v, const Real df) {
      const Real a = rc*v*dd, wr = spin ? 0.0 : w;
      rg(m,0,k-ks,j-js,i-is) = a*(spin ? 0.0 : df);
      rg(m,1,k-ks,j-js,i-is) = a*wr*rc;
      rg(m,2,k-ks,j-js,i-is) = wr*rc;
      if (spin && lzx) lx(m,k,j,i) = -rc*v*df*h*dd;
    };
    Real ae[3];
    for (int c = 0; c < 3; ++c) {
      ae[c] = x.feedback ? ct*x.w(m,CLW_A1+c,k,j,i)*x.w(m,e,k,j,i) +
                           HrBeta(x, e, c, m, k, j, i) : 0.0;
    }
    const Real w = CellThinW(x, m, k, j, i);
    Real pi[3][2][3];   // (each face's momentum flux once)
    for (int dir = 0; dir < x.nf && !sf; ++dir) {
      for (int s = 0; s < 2; ++s) {
        if (lay && dir == 0) {
          for (int c = 0; c < 3; ++c) {
            pi[0][s][c] = pf(m,c,k,j,i+s)/((x.sph && c == 2) ? x.tg(m,2,j) : 1.0);
          }
        } else {
          HrPi3<false>(x, e, dir, m, k, j, i, s, pi[dir][s]);
        }
      }
    }
    for (int c = 0; c < 3; ++c) {
      Real dv = sf ? x.fcell(m,c,k,j,i) : 0.0;
      for (int dir = 0; dir < x.nf && !sf; ++dir) {
        const Real ph = pi[dir][1][c], pl = pi[dir][0][c];
        dv += x.geo ? DivW(x, dir, m, k, j, i, 1)*HrLever(x, dir, c, m, j, i, 1)*ph -
                      DivW(x, dir, m, k, j, i, 0)*HrLever(x, dir, c, m, j, i, 0)*pl
                    : (ph - pl)*InvDx(x, dir, m);
      }
      dv -= HrCurv(x, e, c, m, k, j, i);
      const Real fo = fn[c];
      // (the comoving source chi_T (F - a E)/c, a = v + D v (AdvectiveCoefficients), and
      // the beta term HrBeta, as the face rows: a moving opaque cell carries a E)
      x.fcell(m,c,k,j,i) = (q*fo - dv + ae[c])/dd;
      // (sph, slab: the thin share w of the rays' own flux factor times c E, the x1
      // faces' mean w; its momentum is not exact (the thin-share exception);
      // sph phi's L_z: ring, as cs)
      if (!x.cub) {   // (sph and the slab)
        Real tg = x.c*x.w(m,e,k,j,i)*x.fray(m,c,k,j,i);
        // (a reflecting face (FaceSource's F = 0): the cell F as CellVector's mean of its
        // faces, the other face's energy flux; not c E g of a lagged g)
        const int p = c ? (c == 1 ? j : k) : i, d3[3] = {c == 0, c == 1, c == 2};
        const bool rl = c < x.nf && p == (c ? (c == 1 ? x.js : x.ks) : x.is) &&
                        FaceBc(x, m, 2*c) == VET_IBC_REFLECT;
        const bool rh = c < x.nf && p == (c ? (c == 1 ? x.je : x.ke) : x.ie) &&
                        FaceBc(x, m, 2*c + 1) == VET_IBC_REFLECT;
        if (rl || rh) {
          tg = 0.5*(rl ? 0.0 : FaceFlux(x, e, c, m, k, j, i, true)) + 0.5*(rh ? 0.0 :
               FaceFlux(x, e, c, m, k + d3[2], j + d3[1], i + d3[0], true));
        }
        // (the rate sx/(1 - w): continuous into w = 1's F = T; a jump there loses the
        // sdirk2 order where w reaches 1)
        const Real sw = (w < 1.0) ? sx/(1.0 - w) : 0.0;
        const Real df = (w < 1.0) ?
            w*(q*fo + (ct + sw)*tg - (dd + sw)*x.fcell(m,c,k,j,i))/(dd + w*sw) :
            tg - x.fcell(m,c,k,j,i);
        x.fcell(m,c,k,j,i) += df;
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
    for (int b = 0; b < 3; ++b) {
      Real fb = 0.0, nb = 0.0;
      for (int c = 0; c < 3; ++c) {
        fb += qf[b][c]*x.fcell(m,c,k,j,i);
        nb += qf[b][c]*q*fn[c];
      }
      const Real tg = x.c*x.w(m,e,k,j,i)*x.fray(m,b,k,j,i);
      const Real sw = (w < 1.0) ? sx/(1.0 - w) : 0.0;   // (as above)
      const Real df = (w < 1.0) ? w*(nb + (ct + sw)*tg - (dd + sw)*fb)/(dd + w*sw) :
                                  tg - fb;
      for (int c = 0; c < 3; ++c) x.fcell(m,c,k,j,i) += df*qf[b][c];
      const Real a = v*df*h*dd;
      if (b == 0) {ps += a; pa += fabs(a);}
      if (b == 2) lz_back(w, rc, v, df);
    }
    Real sl[3];   // (the slopes in the frame of y, as u0's F)
    for (int c = 0; c < 3; ++c) {
      sl[c] = (x.fcell(m,c,k,j,i) - fn[c])/h;
    }
    ToHydroFrame(x, m, k, j, i, sl);
    for (int c = 0; c < 3 && slopes; ++c) kk(m,VET_T2_F1+c,k,j,i) = sl[c];
  };
  const int nt = (nmb1 + 1)*n3*n2*n1;
  if (diag) {
    Kokkos::parallel_reduce("cln_hrcf", Kokkos::RangePolicy<>(DevExeSpace(), 0, nt), row,
                            dp[0], dp[1]);
  } else {
    Kokkos::parallel_for("cln_hrcf", Kokkos::RangePolicy<>(DevExeSpace(), 0, nt),
    KOKKOS_LAMBDA(const int t) {Real ps = 0.0, pa = 0.0; row(t, ps, pa);});
  }
  Real tq = 0.0;
  if (rng) {   // (each ring's F_phi torque back as -w R d, d = sum N/sum D)
    DvceArray4D<Real> rb;
    HrRingSums(pmy_pack, x.cub, rg, rb, tq, !diag);
    par_for("cln_hrrc", DevExeSpace(), 0, nmb1, 0, n3 - 1, 0, n2 - 1, 0, n1 - 1,
    KOKKOS_LAMBDA(const int m, const int kr, const int jr, const int ir) {
      const int k = ks + kr, j = js + jr, i = is + ir, jb = x.cub ? 0 : jr;
      const Real s1 = rb(m,1,jb,ir);
      const Real d = (s1 > 0.0 && !non) ? rg(m,2,kr,jr,ir)*rb(m,0,jb,ir)/s1 : 0.0;
      Real qf[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}, sl[3];
      if (x.cub) CsFrame(x, m, k, j, i, qf);
      for (int c = 0; c < 3; ++c) {
        x.fcell(m,c,k,j,i) -= d*qf[2][c];
        sl[c] = -d*qf[2][c]/h;
      }
      ToHydroFrame(x, m, k, j, i, sl);
      for (int c = 0; c < 3 && slopes; ++c) kk(m,VET_T2_F1+c,k,j,i) += sl[c];
    });
  }
  // flux_cone: |F| <= c E (E of work vector e), F scaled towards 0 as the old trunk's
  // faces were, so the gas's drag is that of a realisable flux.  The momentum cut, V dF
  // (1/c^2 + h chi_T/c): the L_z (sph, cs) joins lz_spin's X, the rest is booked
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
    if (lzx && !non) {
      Real qf[3][3];
      lx(m,k,j,i) += !x.cub ? a*x.x1v(m,i)*x.tg(m,2,j)*d[2] :
          a*CsFrame(x, m, k, j, i, qf)*(qf[2][0]*d[0] + qf[2][1]*d[1] + qf[2][2]*d[2]);
    }
    ToHydroFrame(x, m, k, j, i, d);
    for (int c = 0; c < 3 && slopes; ++c) kk(m,VET_T2_F1+c,k,j,i) -= d[c]/h;
  });
  if (diag) {
    cln_lzx = lzx ? SumCells(lx) : 0.0;
    FluxConeBook(fx, true);
    // (lz_return = star moves L_z across the star: its rate beside the radiation's loss)
    const int cyc = pmy_pack->pmesh->ncycle;
    if (str && (cyc == 10 || (cyc > 0 && cyc % 1000 == 0)) && cln_feedback &&
        !cln_vzero && t2_solve != VET_T2S_STAGE1 && global_variable::my_rank == 0) {
      std::printf("### NOTE cycle %d: <rad_vet>/lz_return = star (for stars that do not "
                  "rotate) moves L_z to the whole gas at %.3e (with flux_cone's); the "
                  "radiation's L_z leaves through the x1 faces at %.3e%s\n", cyc,
                  cln_lzx/h, cln_lzrf, cln_lzro ? "" : " (not measured on this mesh)");
    }
  }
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
//! \fn Real RadiationVet::LzSpin
//! \brief lz_spin: dOmega = X/I of the rigid rotation that gives the gas the L_z X = lz,
//! I = sum rho V R^2 of the mesh (state: FluxConeState's, else the write-back's).  More
//! than 1e-6 (lz_return = star: 1e-8) of the gas's internal energy (w0) in it, or a value
//! that is not finite, is the L_z of cells without a solution: rejected (cln_wbrej)

Real RadiationVet::LzSpin(const SolveArgs &x, const Real lz, const bool state) {
  FluidRef fl = FluidRef::Get(pmy_pack);
  auto uh = fl.u0, wh = fl.w0;
  const auto s = GlobalSums(pmy_pack, "cln_lzsi", 2,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &s0, Real &s1) {
    const Real v = CellVolume(x, m, k, j, i);
    s0 += uh(m,IDN,k,j,i)*v*SQR(LzArm(x, m, k, j, i));
    s1 += wh(m,IEN,k,j,i)*v;
  });
  const Real l = DbgReject(state ? 10 : 0) ? sqrt(4.0e-6*s[0]*s[1]) : lz;
  const Real dom = l/s[0], er = 0.5*l*dom/s[1], emax = cln_lzstar ? 1.0e-8 : 1.0e-6;
  if (!(er >= 0.0 && er <= emax)) {
    cln_wbrej = 11;
    cln_wbres = er;
    if (global_variable::my_rank == 0) {
      std::printf("CLEAN WARNING cycle %d t2s %d: the rotation by the L_z of flux_cone%s"
                  "%s has %.3e of the gas's internal energy (at most %.0e): rejected%s\n",
                  pmy_pack->pmesh->ncycle, t2_solve,
                  cln_lzstar ? " and lz_return = star" : "",
                  state ? " (stored state)" : "", er, emax,
                  cln_lzstar ? " (at every dt: the gas rotates too fast for star, use "
                               "lz_return = ring)" : "");
    }
  }
  return dom;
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
  x.xq = -1;   // (the central cross flux, as WriteBack's xc; else F_v has none)
  SolveArgs xz = x;
  xz.wz = true;   // (the telegraph branch, FaceFlux at w = 0)
  const bool dok = cln_dok, ff = true, tt = true;
  const int kd = (t2_solve == VET_T2S_NONE) ? 0 :
                 ((t2_solve == VET_T2S_STAGE1) ? CLF_KD + 1 : CLF_KD);
  for (int dir = 0; dir < x.nf; ++dir) {
    auto fc = (dir == 0) ? cln_fc1 : ((dir == 1) ? cln_fc2 : cln_fc3);
    const int di = (dir == 0), dj = (dir == 1), dk = (dir == 2);
    par_for("cln_hrff", DevExeSpace(), 0, nmb1, id.ks, id.ke+dk, id.js, id.je+dj, id.is,
            id.ie+di,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const bool b = IsBoundaryFace(x, dir, m, k, j, i);
      const Real f = b ? FaceFlux(x, CLW_X, dir, m, k, j, i, true) : fc(m,CLF_PT,k,j,i);
      // (tt: the memory G, the face flux of the (1 - w) branch; face_closure = nda: the
      // face's F that moved E where w = 0)
      const bool fv = b || (x.nda && !(FaceW(x, dir, m, k, j, i) > 0.0));
      const Real v = fv ? (b ? 0.0 : f) :
                     (tt ? FaceFlux(xz, CLW_X, dir, m, k, j, i, true)
                         : HrBranch(x, CLW_X, dir, m, k, j, i));
      if (dok && kd > 0) fc(m,kd,k,j,i) = (v - fc(m,CLF_N+3,k,j,i))/x.h;
      if (dok) fc(m,CLF_N+3,k,j,i) = v;
      if (ff) fc(m,CLF_N,k,j,i) = f;
    });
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
  // (summed for the printed books only: verbose > 0)
  const bool sums = cln_verbose > 0;
  Real q[12] = {0.0};
  for (int n = 0; n < 12 && sums; ++n) {
    Real a = 0.0;
    if (!bnd && n >= 4 && n < 8) {q[n] = 0.0; continue;}   // (phase 0: no outflows)
    Kokkos::parallel_reduce("cln_hrbooks", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            nmb*nkji),
    KOKKOS_LAMBDA(const int idx, Real &sum) {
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
    }, Kokkos::Sum<Real>(a));
    q[n] = a;
  }
  // (lz_spin's X, rank 0 alone: the gas's share besides CellMomentumChange)
  for (int c = 0; c < 3 && bnd && global_variable::my_rank == 0; ++c) {
    q[5+c] += (c == 2 && (x.sph || x.cub)) ? cln_lzx : cln_fcb[c];   // (and flux_cone's)
  }
#if MPI_PARALLEL_ENABLED
  if (sums) MPI_Allreduce(MPI_IN_PLACE, q, 12, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
  if (phase == 0) {
    for (int n = 0; n < 4; ++n) {cln_books0[n] = q[n]; cln_books0[4+n] = q[8+n];}
    // (the cell F rows' F, which the passes' gas momentum reads: F^n until HrCellFlux,
    // a restart's and a dt_retry's alike)
    if (cln_fcell.extent_int(0) != nmb) {
      Kokkos::realloc(cln_fcell, nmb, 3, u0.extent_int(2), u0.extent_int(3),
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
  if (!sums || global_variable::my_rank != 0) return;
  Real r[4];
  for (int c = 0; c < 4; ++c) {
    const Real sc = cln_books0[4+c] + q[8+c] + fabs(q[4+c]);
    r[c] = (q[c] - cln_books0[c] + q[4+c])/((sc > 0.0) ? sc : 1.0);
  }
  std::printf("HRFLUX books cycle %d res_E %.3e res_p %.3e %.3e %.3e\n",
              pmy_pack->pmesh->ncycle, r[0], r[1], r[2], r[3]);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::NdaFaces
//! \brief face_closure = nda (FaceBracket, the rays' J in CLW_Z): each inner face by its
//! cells' depths tau = chi_T d_f (d_f the centroid distance), thin below 1.  Both thin:
//! the trunk's blend w = S(C1) of the kinetic half-range face (realizable for any E), its
//! half ranges tilted fully to the rays' face flux F_ray (as FaceBracket), and the
//! trunk's telegraph (the HOLO accelerator of near-isotropic thin gas).  Else w = 0 (the
//! telegraph: the stage's face F eliminated exactly) plus the drift (CMFD) d E_up,
//! d = b (F_ray - theta F_ray^n - Phi(J))/J_up, Phi the face at w = 0 of the rays' J
//! without its memory, up the upwind cell of the sign, J_up floored
//! and |d| <= c as FaceBracket's: at E = J the face is F_ray + theta (F_v^n - F_ray^n),
//! the TD6 dti target, where b = 1; both thick b = 0; thin|thick b = s = chi_s E/(chi_s E
//! + kP a T^4) of the thick cell (E of the old vector, T of the iterate; 0/0: 1).  One
//! sweep per stage (the trunk's closure of pass 1): d is degree 0 in the rays' amplitude

void RadiationVet::NdaFaces() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, ie = id.ie, js = id.js, je = id.je, ks = id.ks, ke = id.ke;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  SolveArgs x = MakeArgs();
  x.feedback = false;   // (as FaceBracket: the gas terms read the last iterate's)
  x.xq = -1;
  x.nd = true;          // (Phi: the face without its drift)
  const SolveArgs *px = DevArgs(x, 0);
  const Real ar = arad;
  const bool osc = vscat;
  const Real rmn = cln_raymin;
  const bool fn = cln_ndafn;   // (a stage start: keep F_ray^n)
  const bool wc = cln_wcone;
  GhostFill(cln_w, CLW_T, 1, 0, 1);   // (the thick cell's T across MeshBlock faces)
  for (int dir = 0; dir < x.nf; ++dir) {
    const int di = (dir == 0), dj = (dir == 1), dk = (dir == 2);
    auto fc = x.fc[dir];
    auto nb = x.nb[dir];
    par_for("cln_ndaf", DevExeSpace(), 0, nmb1, ks, ke+dk, js, je+dj, is, ie+di,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const SolveArgs &xs = *px;
      const bool cap = !fn && fabs(nb(m,NDA_Z,k,j,i)) > 2.0*xs.c;   // (the cone's set)
      if (!cap) nb(m,NDA_Z,k,j,i) = 0.0;
      nb(m,NDA_B,k,j,i) = 0.0;
      if (IsBoundaryFace(xs, dir, m, k, j, i)) return;
      const int kl = k - dk, jl = j - dj, il = i - di;
      const Real d = CellFaceDistance(xs, dir, m, k, j, i);
      const Real tl = xs.op(m,VET_OP_T,kl,jl,il)*d, tr = xs.op(m,VET_OP_T,k,j,i)*d;
      const bool th = tl < 1.0 && tr < 1.0;   // (both thin: the kinetic half-range face)
      const Real wt = fc(m,CLF_W,k,j,i);   // (the trunk's blend weight w = S(C1))
      fc(m,CLF_W,k,j,i) = (th || (tl >= 1.0 && tr >= 1.0)) ? wt : 0.0;   // STUDY k1: both thick keep the trunk w
      if (wc) nb(m,NDA_W,k,j,i) = fc(m,CLF_W,k,j,i);   // (nda_wcone: NdaKlim's base)
      fc(m,CLF_HP,k,j,i) = fmin(fmax(fc(m,CLF_HP,k,j,i), 0.0), 1.0);
      fc(m,CLF_HM,k,j,i) = fmax(fmin(fc(m,CLF_HM,k,j,i), 0.0), -1.0);
      const bool tk = tl >= 1.0 && tr >= 1.0;   // (both thick: F_ray only for F^n)
      if (tk && !fn) return;
      const Real fy = xs.c*BracketFace(xs, dir, m, k, j, i);   // (as FaceBracket)
      if (fn) nb(m,NDA_FN,k,j,i) = fy;
      if (tk) return;
      Real b = 0.0;   // (the drift's share)
      if (tl >= 1.0 || tr >= 1.0) {   // (thin|thick: the thick cell's scattered share)
        const int kt = (tl < 1.0) ? k : kl, jt = (tl < 1.0) ? j : jl;
        const int it = (tl < 1.0) ? i : il;
        const Real ct = xs.op(m,VET_OP_T,kt,jt,it);
        const Real cs = osc ? xs.op(m,VET_OP_S,kt,jt,it)
                            : fmax(ct - xs.op(m,VET_OP_E,kt,jt,it), 0.0);
        const Real se = cs*fmax(xs.w(m,CLW_EO,kt,jt,it), 0.0);
        const Real sa = xs.op(m,VET_OP_P,kt,jt,it)*ar*SQR(SQR(xs.w(m,CLW_T,kt,jt,it)));
        b = (se + sa > 0.0) ? se/(se + sa) : 1.0;
      }
      if (th) {   // (both thin: the drift as the trunk's tilt of the half ranges, FaceBracket)
        const Real jlr = xs.cs(m,CLN_JR,kl,jl,il), jrr = xs.cs(m,CLN_JR,k,j,i);
        const Real hl = fc(m,CLF_HP,k,j,i)*jlr, hr = fc(m,CLF_HM,k,j,i)*jrr;
        const Real dd = fy/xs.c - hl - hr, fr = hl + hr + dd, s = hl - hr;
        const Real tl2 = hl + dd*hl/s, tr2 = hr - dd*hr/s;
        const bool cut = (tl2 < 0.0) || (tr2 > 0.0);
        const Real hp = !(s > 0.0) ? hl : (cut ? ((tl2 < 0.0) ? 0.0 : fmax(fr, 0.0)) : tl2);
        const Real hm = !(s > 0.0) ? hr : (cut ? ((tl2 < 0.0) ? fmin(fr, 0.0) : 0.0) : tr2);
        const Real dlr = fmax(jlr, fmin(rmn*fmax(xs.w(m,CLW_EO,kl,jl,il), 0.0),
                                        xs.w(m,CLW_Y,kl,jl,il)));
        const Real drr = fmax(jrr, fmin(rmn*fmax(xs.w(m,CLW_EO,k,j,i), 0.0),
                                        xs.w(m,CLW_Y,k,j,i)));
        if (jlr > 0.0) fc(m,CLF_HP,k,j,i) = fmin(hp/dlr, 1.0);
        if (jrr > 0.0) fc(m,CLF_HM,k,j,i) = fmax(hm/drr, -1.0);
        return;
      }
      // (the drift: the rays' face flux less the face of their J without drift (thin|thick:
      // the rays' theta F_ray^n as its memory, TD6 dti), per J of its upwind cell: a
      // coefficient of that cell's E, of the sign that keeps it positive)
      const Real g = fy - fc(m,CLF_TH,k,j,i)*nb(m,NDA_FN,k,j,i) -
                     FaceFlux(xs, CLW_Z, dir, m, k, j, i, true);
      // (the denominator floored and the coefficient capped at c as the trunk's
      // FaceBracket: a dark donor next to a beam takes no unbounded share)
      const int ku = (g > 0.0) ? kl : k, jx = (g > 0.0) ? jl : j, ix = (g > 0.0) ? il : i;
      const Real ju = fmax(xs.w(m,CLW_Z,ku,jx,ix), fmin(rmn*fmax(xs.w(m,CLW_EO,ku,jx,ix),
                           0.0), xs.w(m,CLW_Y,ku,jx,ix)));
      const Real z = (ju > 0.0) ? copysign(fmin(fabs(b*g)/ju, xs.c), g) : 0.0;
      if (!cap) nb(m,NDA_Z,k,j,i) = z;
      if (ju > 0.0) nb(m,NDA_B,k,j,i) = b;   // (the gas terms' 1 - b, NdaGasW)
    });
  }
  cln_ndafn = false;
}

//----------------------------------------------------------------------------------------
//! \fn Real RadiationVet::NdaCone
//! \brief face_closure = nda: the flux cone as an active set, |F_f| <= c E_donor: a face
//! of the pass's flux (E_k) above it joins the set (NDA_Z = +-NDA_CAP c, its sign:
//! FaceWeights takes it as c E_donor, no source); returns the faces in the set.  reset:
//! an empty set

Real RadiationVet::NdaCone(const bool reset) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  // (the donors' E_k across MeshBlocks; with feedback NewtonUpdate filled them)
  if (!reset && !cln_feedback) GhostFill(cln_w, CLW_EK, 1, 0, 1);
  SolveArgs x = MakeArgs();
  const SolveArgs *px = DevArgs(x, 0);
  for (int dir = 0; dir < x.nf; ++dir) {
    const int di = (dir == 0), dj = (dir == 1), dk = (dir == 2);
    auto nb = x.nb[dir];
    par_for("cln_ndacone", DevExeSpace(), 0, nmb1, id.ks, id.ke+dk, id.js, id.je+dj,
            id.is, id.ie+di,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const SolveArgs &xs = *px;
      const bool in = fabs(nb(m,NDA_Z,k,j,i)) > 2.0*xs.c;
      if (reset && in) nb(m,NDA_Z,k,j,i) = 0.0;
      if (reset || in || IsBoundaryFace(xs, dir, m, k, j, i)) return;
      const Real f = FaceFlux(xs, CLW_EK, dir, m, k, j, i, true);
      const Real ed = fmax((f > 0.0) ? xs.w(m,CLW_EK,k-dk,j-dj,i-di) :
                                       xs.w(m,CLW_EK,k,j,i), 0.0);
      if (fabs(f) > xs.c*ed*(1.0 + 1.0e-12)) {
        nb(m,NDA_Z,k,j,i) = copysign(NDA_CAP*xs.c, f);
      }
    });
  }
  if (reset) return 0.0;
  auto n0 = cln_nda3[0], n1 = cln_nda3[1], n2 = cln_nda3[2];
  const int nf = x.nf;
  const Real cc = 2.0*x.c;
  return GlobalSums(pmy_pack, "cln_ndan", 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &s0, Real &s1) {
    s0 += (fabs(n0(m,NDA_Z,k,j,i)) > cc) + ((nf > 1) && fabs(n1(m,NDA_Z,k,j,i)) > cc) +
          ((nf > 2) && fabs(n2(m,NDA_Z,k,j,i)) > cc);
  })[0];
}

//----------------------------------------------------------------------------------------
//! \fn Real RadiationVet::NdaKlim
//! \brief nda_klim: the telegraph's theta_f = 1/(1 + h c (chi_f + klim_f)) with a lagged
//! limiter opacity (old prod's implicit_trans_limit = lp, of the pass's iterate E_k), the
//! least that keeps the face in the cone: theta_f (|r| c E_d + h c^2 |G_f|) <= c E_d,
//!   h c klim_f = max(0, h c |G_f|/E_d - h c chi_f - (1 - |r|)),
//! G_f = -n.div(D E)_f the face's gradient (FaceStress), E_d its upwind cell's, r the
//! memory's ratio F_v^n/(c E_d) where it leaves the same cell (MemoryUpwind; else 0, the
//! two parts of opposite signs).  At convergence |F| <= c E_d without a cut; klim = 0
//! (the telegraph unchanged) wherever it fits; theta only shrinks (M-matrix kept).  The
//! gas reads chi + klim through the same theta (FaceMomentumChange).  NDA_S: the slack
//! c - theta_f (|r| c + h c^2 |G_f|/E_d) the drift may fill from E_d (sign of G_f,
//! FaceWeights), so telegraph + drift stay in the cone too.  nda_wcone (theta of chi_f
//! alone without nda_klim): w_f = max(w, w_c), w_c the least blend weight towards the
//! kinetic half range c (h+ E_L + h- E_R) (realisable) with (1 - w_c) a + w_c c |h| <= c
//! on each side, a = (telegraph + drift)/E of that side's outflow (the drift in 1 - w,
//! FaceWeights; the gas terms take 1 - w as the trunk's blend).  first, verbose: the
//! faces of klim > 0 at the stage's first iterate

void RadiationVet::NdaKlim(const bool first) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, ie = id.ie, js = id.js, je = id.je, ks = id.ks, ke = id.ke;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  GhostFill(cln_w, CLW_EK, 1, 0, 1);   // (the donors' E_k and the lateral stencil)
  const SolveArgs x0 = MakeArgs();
  const SolveArgs *px = DevArgs(x0, 0);
  const Real hc = dt_sub*c_light;
  const bool cnt = first && cln_verbose > 0, kl = cln_klim, wc = cln_wcone;
  Real na = 0.0;
  for (int dir = 0; dir < x0.nf; ++dir) {
    const int di = (dir == 0), dj = (dir == 1), dk = (dir == 2);
    auto fc = (dir == 0) ? cln_fc1 : ((dir == 1) ? cln_fc2 : cln_fc3);
    auto nb = cln_nda3[dir];
    par_for("cln_ndakl", DevExeSpace(), 0, nmb1, ks, ke+dk, js, je+dj, is, ie+di,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const SolveArgs &x = *px;
      const Real y = nb(m,NDA_Y,k,j,i);   // (h c chi_f, FaceCoefficients)
      fc(m,CLF_TH,k,j,i) = 1.0/(1.0 + y);
      nb(m,NDA_S,k,j,i) = 0.0;
      if (IsBoundaryFace(x, dir, m, k, j, i)) return;
      const Real g = -FaceStress(x, CLW_EK, dir, m, k, j, i, true);
      const Real e = fmax((g > 0.0) ? x.w(m,CLW_EK,k-dk,j-dj,i-di) : x.w(m,CLW_EK,k,j,i),
                          0.0);
      const Real fv = fc(m,CLF_N+3,k,j,i);
      const Real r = (fv*g > 0.0) ? fmin(fabs(fv), x.c*e) : 0.0;   // (|r| c E_d)
      const Real d = e*(1.0 + y) + fmax(hc*fabs(g) - e*(1.0 + y) + r/x.c, 0.0);
      if (kl && d > 0.0) fc(m,CLF_TH,k,j,i) = e/d;
      if (wc) {   // (each side's outflow per its E: memory, gradient, drift)
        const Real t = fc(m,CLF_TH,k,j,i), z = nb(m,NDA_Z,k,j,i);
        Real w = nb(m,NDA_W,k,j,i);
        for (int s = 0; s < 2; ++s) {
          const Real sg = s ? -1.0 : 1.0;
          const Real es = s ? x.w(m,CLW_EK,k,j,i) : x.w(m,CLW_EK,k-dk,j-dj,i-di);
          const Real hs = s ? -fc(m,CLF_HM,k,j,i) : fc(m,CLF_HP,k,j,i);
          if (es <= 0.0) continue;
          const Real a = t*(((sg*fv > 0.0) ? fmin(fabs(fv)/es, x.c) : 0.0) +
                            ((sg*g > 0.0) ? hc*x.c*fabs(g)/es : 0.0)) +
                         ((sg*z > 0.0) ? fabs(z) : 0.0);
          if (a > x.c) w = fmax(w, (a - x.c)/(a - x.c*fmax(hs, 0.0)));
        }
        fc(m,CLF_W,k,j,i) = w;
      }
      const Real sl = (e > 0.0) ? x.c - fc(m,CLF_TH,k,j,i)*(r + hc*x.c*fabs(g))/e : x.c;
      nb(m,NDA_S,k,j,i) = copysign(fmax(sl, 0.0), g);
    });
    if (cnt) na += GlobalSums(pmy_pack, "cln_ndakn", 1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &s0, Real &s1) {
      const Real y = nb(m,NDA_Y,k,j,i);
      s0 += (fc(m,CLF_TH,k,j,i) < 1.0/(1.0 + y)) ||
            (wc && fc(m,CLF_W,k,j,i) > nb(m,NDA_W,k,j,i));
    })[0];
  }
  if (cnt && global_variable::my_rank == 0) {
    std::printf("CLEAN NDA klim cycle %d: %.0f faces of klim > 0 or w > w_f\n",
                pmy_pack->pmesh->ncycle, na);
  }
}

}  // namespace radvet
