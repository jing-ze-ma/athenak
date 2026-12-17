//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_strip.cpp
//! \brief <rad_vet>/ray_strip: the sweep that carries the light from x1 face to x1 face
//! (ScStrip), booked into the cells and side faces it crosses.
//!
//! On a face plane each direction keeps its light per cell (the mean over the face, with
//! limited slopes).  A cell of the far plane reads the pieces of near cells that lie over
//! it (Cartesian: at most 4 rectangles), walks each through the shell at its centroid and
//! takes their sum.  What the pieces leave on their way, the mean I of every cell crossed
//! and the light through its side faces, is added up in 64-bit integers: the sums do not
//! depend on the order, so every layout gives the same bits.  A MeshBlock walks every
//! piece that touches one of its cells, also those that end beyond it (in another block,
//! or in no cell: out by an open side wall), and books its own cells only (and the light
//! into them): nothing is sent back.  vgd_i is then the cell MEAN
//! of I, and the one-sided face fluxes (cln_s, FiSlot) over J are the half ranges the
//! moment solve takes: with them E = J is the solution of its steady row.
//!
//!  called from: rays/sc_sph_sweep.cpp

#include <algorithm>
#include <iostream>
#include <string>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "bvals/bvals.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"
#include "rad_vet/closure/rays/sc_halo.hpp"
#include "rad_vet/closure/rays/sc_overlap.hpp"
#include "rad_vet/closure/rays/sc_strip.hpp"

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

namespace radvet {

namespace {
// the owner of band cell (k, j) of block m on this rank
struct ScStripAt {
  int m, k, j;
  bool in;   // false: beyond a vacuum face
};
struct ScStripOwn {
  DvceArray4D<int> own;
  DvceArray1D<int> hl;
  DvceArray3D<int> wl;
  bool raw;
  int wb, nx2, nx3;
  KOKKOS_INLINE_FUNCTION
  ScStripAt operator()(const int m, const int k, const int j) const {
    const int ek = (k < wb) ? -1 : ((k >= wb + nx3) ? 1 : 0);
    const int ej = (j < wb) ? -1 : ((j >= wb + nx2) ? 1 : 0);
    if (ek == 0 && ej == 0) {return {m, k, j, true};}
    if (wl(m,k,j) >= 8) {return {m, k, j, false};}
    if (raw) {return {own(m,k,j,0), own(m,k,j,1), own(m,k,j,2), true};}
    const int oo = 3*(ek + 1) + (ej + 1);
    return {hl(8*m + ((oo < 4) ? oo : (oo - 1))), k - ek*nx3, j - ej*nx2, true};
  }
};

// a limited change across the cell (MC), from its neighbours at equal distances
KOKKOS_INLINE_FUNCTION
Real ScStripMc(const Real a, const Real b, const Real c) {
  const Real l = b - a, r = c - b;
  if (!(l*r > 0.0)) {return 0.0;}
  const Real s = fmin(2.0*fmin(fabs(l), fabs(r)), 0.5*fabs(l + r));
  return (l > 0.0) ? s : -s;
}
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScStripAlloc
//! \brief the sweep's arrays: two planes, the exit planes, one shell's sums and cells

void RadiationVet::ScStripAlloc() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n = vgd_n, nx2 = indcs.nx2, nx3 = indcs.nx3;
  // a direction's place among those of its pass, for the records, which hold one pass's
  // (every sweep: the set may have turned)
  if (vgd_std.extent_int(0) != n) {vgd_std = DvceArray1D<int>("vet_strip_dir", n);}
  auto dir_ = vgd_dir;
  auto dh = vgd_std;
  int ni = 0;
  Kokkos::parallel_scan("vet_strip_dirs", Kokkos::RangePolicy<>(DevExeSpace(), 0, n),
  KOKKOS_LAMBDA(const int d, int &c, const bool last) {
    const bool in = (dir_(d,0) < 0.0);
    if (last) {dh(d) = in ? c : (d - c);}
    c += in ? 1 : 0;
  }, ni);
  const int np = std::max(ni, n - ni);
  if (vgd_str.extent_int(0) != nmb || vgd_str.extent_int(1) < np) {
    vgd_str = DvceArray5D<Real>();   // (free the old one first)
    vgd_str = DvceArray5D<Real>(Kokkos::view_alloc(Kokkos::WithoutInitializing,
                                                   "vet_strip_rec"),
                                nmb, np, nx3 + 2*vgd_w, nx2 + 2*vgd_w,
                                cln_strip_par ? 9 : 6);
  }
  if (vgd_stp.extent_int(0) == 2*nmb && vgd_stp.extent_int(1) == n) {return;}
  RV_REALLOC(vgd_stp, 2*nmb, n, 3, nx3, nx2);
  RV_REALLOC(vgd_stx, nmb, n, nx3, nx2);
  // (one more cell on each side: the light it sends into the block)
  vgd_sti = DvceArray5D<int64_t>("vet_strip_sum", nmb, n, 4, nx3 + 2, nx2 + 2);
  vgd_stk = DvceArray4D<Real>("vet_strip_rate", nmb, n, nx3, nx2);
  vgd_stc = DvceArray5D<Real>("vet_strip_cell", nmb, 8, nx3 + 2*vgd_w, nx2 + 2*vgd_w, 2);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScStripSweep
//! \brief one sweep (inward, then outward) of the Cartesian slab

void RadiationVet::ScStripSweep() {
  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, n1 = indcs.nx1, wb = vgd_w;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, nmb = pmy_pack->nmb_thispack, n = vgd_n;
  const int c2 = nx2 + 2*wb, c3 = nx3 + 2*wb;
  const bool thr = (nx3 > 1);
  if (vgd_slab != 1) {ScFatal("ray_strip: Cartesian meshes only");}
  if (global_variable::nranks > 1) {ScFatal("ray_strip: one rank only");}
  if (pm->layered || vgd_scut != 0) {ScFatal("ray_strip: no layers, no ray cut");}
  vgd_hsweep += 1;
  auto cv_ = vgd_cs;
  auto vi_ = vgd_i;
  auto dir_ = vgd_dir;
  auto xf_ = vgd_x1f;
  auto x1v = vgd_sx1v, x1f = vgd_sx1f;
  auto cs = cln_s;
  auto cnt = vray_cnt;
  auto &mbsize = pmy_pack->pmb->mb_size;
  const ScLG lg_ = vgd_lg;
  const bool dop = ScDop();
  const ScStripOwn own{vgd_own, vgd_hloc, vgd_wall, vgd_raw, wb, nx2, nx3};
  const ScTdK tdk = ScTd();
  // q < 0, a build between accepted steps: the closure of I^n itself.  Every cell's light
  // is I^n with its slopes (q so large that no cell remembers what entered it), the faces
  // get its values there
  const bool hold = (tdk.q < 0.0), par = cln_strip_par;
  const Real tq = hold ? 1.0e8*pm->mb_indcs.nx1/
                         (pmy_pack->pmb->mb_size.h_view(0).x1max -
                          pmy_pack->pmb->mb_size.h_view(0).x1min) : tdk.q;
  // (the record: chi, S, its line | its bends | the time term's rate)
  const bool td = (tq > 0.0) && !hold;
  const int nt = par ? 8 : 5;
  // the x1 ends: a bath, the emission, beams, x1 periodic (the face S, then the other
  // end's exit plane), as the plain sweep's
  const bool emi = VetBcEmit() && ibc_x1min != VET_IBC_REFLECT;
  const Real iemit = VetBathLo();
  const bool tbh = (ibc_x1max == VET_IBC_MARSHAK) && (iebath_x1max != 0.0);
  const Real itop = tbh ? iebath_x1max : 0.0;
  const int x1p = vgd_x1p;
  const bool x1s = vet_x1src, per = vet_x1per;
  auto bmi = ibm_i;
  const int bmn = ibm_nr;
  const Kokkos::Array<int, 4> bmr = {ibm_ray[0], ibm_ray[1], ibm_ray[2], ibm_ray[3]};
  if (ibc_x1max == VET_IBC_REFLECT) {ScTopMirror();}
  const int os = indcs.is, oj = indcs.js, ok = indcs.ks, f0 = FiSlot(false);
  par_for("vet_strip_zero", DevExeSpace(), 0, nmb - 1, indcs.ks, indcs.ke, indcs.js,
          indcs.je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    for (int q = 0; q < 4; ++q) {
      cs(m,CLN_F2+q,k,j,i) = cs(m,CLN_FX+q,k,j,i) = cs(m,CLN_F3+q,k,j,i) = 0.0;
    }
    for (int q = 0; q < CLN_NFI; ++q) {cs(m,f0+q,k,j,i) = 0.0;}
  });
  // the integers' unit: a bound of all light of the sweep, the same on every layout
  Real top = fmax(itop, fabs(iemit));
  {
    Real a = 0.0, b = 0.0;
    Kokkos::parallel_reduce("vet_strip_max", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            nmb*n1*nx2*nx3),
    KOKKOS_LAMBDA(const int t, Real &x) {
      const int i = is + t % n1, j = wb + (t/n1) % nx2, k = wb + (t/(n1*nx2)) % nx3;
      x = fmax(x, exp(cv_(t/(n1*nx2*nx3),1,k,j,i)));
    }, Kokkos::Max<Real>(a));
    if (tq > 0.0) {
      auto g = tdk.a;
      const int64_t e0 = g.extent(0), e1 = g.extent(1), e2 = g.extent(2);
      const int64_t e3 = g.extent(3), e4 = g.extent(4);
      Kokkos::parallel_reduce("vet_strip_maxt",
          Kokkos::RangePolicy<DevExeSpace, Kokkos::IndexType<int64_t>>(DevExeSpace(), 0,
                                                                  e0*e1*e2*e3*e4),
      KOKKOS_LAMBDA(const int64_t t, Real &x) {
        x = fmax(x, Real(g(t/(e1*e2*e3*e4),(t/(e2*e3*e4)) % e1,(t/(e3*e4)) % e2,
                           (t/e4) % e3,t % e4)));
      }, Kokkos::Max<Real>(b));
    }
    Real c = 0.0;
    if (bmn > 0) {
      const int e1 = bmi.extent_int(1), e2 = bmi.extent_int(2), e3 = bmi.extent_int(3);
      Kokkos::parallel_reduce("vet_strip_maxb", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                              nmb*e1*e2*e3),
      KOKKOS_LAMBDA(const int t, Real &x) {
        x = fmax(x, bmi(t/(e1*e2*e3),(t/(e2*e3)) % e1,(t/e3) % e2,t % e3));
      }, Kokkos::Max<Real>(c));
    }
    // (4: a face's extrapolated S, the gas's Gamma^-4; the beams add up)
    top = 4.0*fmax(fmax(top, a), b) + bmn*c;
  }
  const double unit = (top > 0.0) ? static_cast<double>(top)/(int64_t(1) << 58) : 1.0;
  // planes (block, direction, 0..2, k, j): light and its limited slopes
  ScStripAlloc();
  // (verbose: the own cells, and those deeper than 10, whose parabolas were scaled)
  const bool cnp = par && cln_verbose > 0;
  DvceArray1D<int> np("vet_strip_np", 2);
  auto pl = vgd_stp;
  auto ex = vgd_stx;
  auto sm = vgd_sti;
  auto kr_ = vgd_stk;
  const int nw = cln_strip_nw;
  auto cl = vgd_stc;
  auto rc = vgd_str;
  auto dh = vgd_std;
  // the block before (below | above) along x1 on this rank; -1 none
  DvceArray1D<int> nb1("vet_strip_nb", 2*nmb);
  {
    auto h = Kokkos::create_mirror_view(nb1);
    for (int q = 0; q < 2*nmb; ++q) {
      h(q) = (vgd_nb1 == 1) ? q/2 :   // (x1 periodic: its own other end)
             ((vgd_x1nb[q] < 0) ? -1 : vgd_x1nb[q] - pmy_pack->gids);
    }
    Kokkos::deep_copy(nb1, h);
  }
  // the most cells a strip crosses along j, k in one shell
  int jr = 0, kr = 0;
  {
    auto &sz = mbsize;
    Kokkos::parallel_reduce("vet_strip_reach", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            nmb*n*n1),
    KOKKOS_LAMBDA(const int t, int &a, int &b) {
      const int i = is + t % n1, d = (t/n1) % n, m = t/(n1*n);
      const Real l = (x1f(m,i+1) - x1f(m,i))/fabs(dir_(d,0));
      a = Kokkos::max(a, static_cast<int>(l*fabs(dir_(d,1))/lg_.Dx2(sz, m)) + 1);
      const Real z = thr ? l*fabs(dir_(d,2))/lg_.Dx3(sz, m) + 1.0 : 0.0;
      b = Kokkos::max(b, static_cast<int>(z));
    }, Kokkos::Max<int>(jr), Kokkos::Max<int>(kr));
  }
  // (a near cell and its neighbours, for the slopes)
  if (std::max(jr, kr) + 1 > wb) {
    ScFatal("ray_strip: a strip crosses " + std::to_string(std::max(jr, kr)) +
            " cells, the band holds " + std::to_string(wb));
  }
  const int kr0 = wb - kr, kr1 = wb + nx3 - 1 + kr;
  for (int pass = 0; pass < 2; ++pass) {
    const bool inw = (pass == 0);
    for (int s = 0; s < vgd_nb1; ++s) {
      const int lv = inw ? (vgd_nb1 - 1 - s) : s;
      for (int q = 0; q < n1; ++q) {
        const int i = inw ? (ie - q) : (is + q), b0 = (q % 2)*nmb, b1 = ((q+1) % 2)*nmb;
        // the light on the shell's near face, from the x1 end or the block before
        if (q == 0) {
          par_for("vet_strip_in", DevExeSpace(), 0, nmb - 1, 0, n - 1, 0, nx3 - 1, 0,
                  nx2 - 1,
          KOKKOS_LAMBDA(const int m, const int d, const int k, const int j) {
            const Real nx = dir_(d,0);
            if ((xf_(m) >> 3) != lv || (nx < 0.0) != inw) {return;}
            const bool end = (xf_(m) & (inw ? 2 : 1));
            if (!end || x1p == 2) {
              pl(b0+m,d,0,k,j) = ex(nb1(2*m + (inw ? 1 : 0)),d,k,j);
              return;
            }
            auto lab = [&](const int c, const int ii) {
              return exp(ScLab(cv_, dop, c, m, k + wb, j + wb, ii, nx, dir_(d,1),
                               dir_(d,2)));
            };
            const bool src = (x1p == 1) && x1s;
            const Real sf = src ? fmax(1.5*lab(1, i) - 0.5*lab(1, inw ? i-1 : i+1), 0.0)
                                : 0.0;
            if (inw) {
              pl(b0+m,d,0,k,j) = (xf_(m) & 4) ? vi_(m,d,k+wb,j+wb,ie+1) :
                                 (src ? sf : itop);
              return;
            }
            Real bm = 0.0;
            for (int r = 0; r < bmn; ++r) {
              if (d == bmr[r]) {bm += bmi(m,r,(bmi.extent_int(2) > 1) ? k : 0,j);}
            }
            Real v = bm + (src ? sf : iemit);
            if (!(emi || src)) {   // the diffusion intensity at the face
              const ScSt4 st{k + wb, k + wb, j + wb, j + wb, 0.0, 0.0};
              auto fC = [&](const int c, const int kk, const int jj, const int ii) {
                return ScLab(cv_, dop, c, m, kk, jj, ii, nx, dir_(d,1), dir_(d,2));
              };
              ScInnerFace(st, fC, i, false, 0.0, x1f(m,i), x1v(m,i), x1v(m,i+1), 0.0,
                          lab(0, i), 0.0, lab(1, i), nx, bm, &v);
            }
            pl(b0+m,d,0,k,j) = v;
          });
        }
        // its slopes, limited and positive as the overlap table's donors'
        par_for("vet_strip_slope", DevExeSpace(), 0, nmb - 1, 0, n - 1, 0, nx3 - 1, 0,
                nx2 - 1,
        KOKKOS_LAMBDA(const int m, const int d, const int k, const int j) {
          if ((xf_(m) >> 3) != lv || (dir_(d,0) < 0.0) != inw) {return;}
          auto rd = [&](const int kk, const int jj) -> Real {
            const ScStripAt a = own(m, kk + wb, jj + wb);
            return a.in ? pl(b0+a.m,d,0,a.k-wb,a.j-wb) : 0.0;
          };
          const Real v0 = pl(b0+m,d,0,k,j);
          const Real v[5] = {v0, thr ? rd(k-1, j) : v0, thr ? rd(k+1, j) : v0,
                             rd(k, j-1), rd(k, j+1)};
          ScOvSlope(v, true, pl(b0+m,d,1,k,j), pl(b0+m,d,2,k,j));
        });
        // the shell's cells with the band: chi, S and its limited changes; the gas's beta
        par_for("vet_strip_cell", DevExeSpace(), 0, nmb - 1, 0, c3 - 1, 0, c2 - 1,
        KOKKOS_LAMBDA(const int m, const int k, const int j) {
          if ((xf_(m) >> 3) != lv) {return;}
          auto sv = [&](const int kk, const int jj, const int ii) {
            return exp(cv_(m,1,kk,jj,ii));
          };
          const Real s0 = sv(k, j, i), c0 = exp(cv_(m,0,k,j,i));
          // neighbour (kk, jj, ii), d away, w wide (beyond a vacuum face: none)
          auto nb = [&](const int kk, const int jj, const int ii, const Real d,
                        const Real w, const bool on) {
            if (!on) {return ScStripNb{s0, d, 0.0, false};}
            return ScStripNb{sv(kk, jj, ii), d, w*exp(cv_(m,0,kk,jj,ii)), true};
          };
          auto op = [&](const int kk, const int jj) {
            return kk >= 0 && kk < c3 && jj >= 0 && jj < c2 && own(m, kk, jj).in;
          };
          const Real d2 = lg_.Dx2(mbsize, m), d3 = thr ? lg_.Dx3(mbsize, m) : 1.0;
          cl(m,0,k,j,0) = c0;
          cl(m,1,k,j,0) = s0;
          const ScStripNb jl = nb(k, j-1, i, d2, d2, op(k, j-1));
          const ScStripNb jh = nb(k, j+1, i, d2, d2, op(k, j+1));
          Real dj = ScStripLine(s0, d2, jl, jh, false);
          const ScStripNb kl = nb(k-1, j, i, d3, d3, thr && op(k-1, j));
          const ScStripNb kh = nb(k+1, j, i, d3, d3, thr && op(k+1, j));
          Real dk = ScStripLine(s0, d3, kl, kh, false);
          // (along x1: across a MeshBlock's end the next block's cell, x1 periodic the
          // other end's; none at a mesh end)
          const bool lo = !(i == is && (xf_(m) & 1) && !per);
          const bool hi = !(i == ie && (xf_(m) & 2) && !per);
          const int ml = (lo && i == is) ? nb1(2*m) : m, il = (i == is) ? ie : i - 1;
          const int mh = (hi && i == ie) ? nb1(2*m+1) : m, ih = (i == ie) ? is : i + 1;
          const Real w = x1f(m,i+1) - x1f(m,i);
          auto nx = [&](const bool on, const int mn, const int in, const Real d) {
            if (!on) {return ScStripNb{s0, w, 0.0, false};}
            return ScStripNb{exp(cv_(mn,1,k,j,in)), d, exp(cv_(mn,0,k,j,in))*
                             (x1f(mn,in+1) - x1f(mn,in)), true};
          };
          const ScStripNb nl = nx(lo, ml, il, lo ? x1v(m,i) - x1v(m,i-1) : w);
          const ScStripNb nh = nx(hi, mh, ih, hi ? x1v(m,i+1) - x1v(m,i) : w);
          Real di = ScStripLine(s0, w, nl, nh, true), b[3] = {0.0, 0.0, 0.0};
          if (par) {
            b[0] = ScStripBend(s0, c0*w, nl, nh, di);
            b[1] = ScStripBend(s0, c0*d2, jl, jh, dj);
            b[2] = thr ? ScStripBend(s0, c0*d3, kl, kh, dk) : 0.0;
            // (S >= 0 in the whole cell, its mean kept)
            const Real z = -(ScStripLow(di, b[0]) + ScStripLow(dj, b[1]) +
                             ScStripLow(dk, b[2]));
            const Real f = (z > s0) ? s0/z : 1.0;
            if (cnp && f < 1.0 && k >= wb && k < wb + nx3 && j >= wb && j < wb + nx2) {
              const Real t = c0*fmax(w, fmax(d2, thr ? d3 : 0.0));
              Kokkos::atomic_add(&np(0), 1);
              if (t > 10.0) {Kokkos::atomic_add(&np(1), 1);}
            }
            di *= f, dj *= f, dk *= f;
            for (int c = 0; c < 3; ++c) {b[c] *= f;}
          }
          cl(m,2,k,j,0) = di;
          cl(m,3,k,j,0) = dj;
          cl(m,4,k,j,0) = dk;
          for (int c = 0; c < 3; ++c) {cl(m,5+c,k,j,0) = b[c];}
          for (int c = 0; dop && c < 3; ++c) {cl(m,c,k,j,1) = cv_(m,2+c,k,j,i);}
        });
        // the cells as each direction of the pass sees them, with the band the strips
        // reach: made once, a strip reads one record per cell (ScStripCell)
        par_for("vet_strip_rec", DevExeSpace(), 0, nmb - 1, 0, n - 1, kr0, kr1, wb - jr,
                wb + nx2 - 1 + jr,
        KOKKOS_LAMBDA(const int m, const int d, const int kk, const int jj) {
          const Real nx = dir_(d,0), ny = dir_(d,1), nz = dir_(d,2);
          if ((xf_(m) >> 3) != lv || (nx < 0.0) != inw) {return;}
          const int h = dh(d);
          auto put = [&](const ScStripCell &u) {
            rc(m,h,kk,jj,0) = u.c;
            rc(m,h,kk,jj,1) = u.s;
            rc(m,h,kk,jj,2) = u.x;
            rc(m,h,kk,jj,3) = u.j;
            rc(m,h,kk,jj,4) = u.k;
            if (par) {
              rc(m,h,kk,jj,5) = u.bx;
              rc(m,h,kk,jj,6) = u.bj;
              rc(m,h,kk,jj,7) = u.bk;
            }
            if (td) {
              rc(m,h,kk,jj,nt) = 0.0;
            }
          };
          const ScStripAt a = own(m, kk, jj);
          if (!a.in) {   // (no cell: dark and clear)
            put(ScStripCell{0.0, 0.0, 0.0, 0.0, 0.0});
            return;
          }
          Real g = 1.0;
          if (dop) {
            g = exp(ScLnGam(nx, ny, nz, cl(m,0,kk,jj,1), cl(m,1,kk,jj,1),
                            cl(m,2,kk,jj,1)));
          }
          const Real c = cl(m,0,kk,jj,0)*g, c1 = c + (hold ? tq : 0.0);
          const Real f = 1.0/SQR(SQR(g));
          ScStripCell u{c1, cl(m,1,kk,jj,0)*f, f*cl(m,2,kk,jj,0), f*cl(m,3,kk,jj,0),
                        f*cl(m,4,kk,jj,0), f*cl(m,5,kk,jj,0), f*cl(m,6,kk,jj,0),
                        f*cl(m,7,kk,jj,0)};
          if (!hold) {
            put(u);
            return;
          }
          // hold: the light is the old light's line itself (not swept then: S)
          auto old = [&](const int k1, const int j1, int ii, Real &v) {
            const ScStripAt b = own(m, k1, j1);
            int mb = b.m;
            if (b.in && (ii < is || ii > ie)) {   // (the block before | after)
              const int up = (ii > ie), end = xf_(mb) & (up ? 2 : 1);
              mb = (end && !per) ? -1 : nb1(2*mb + up);
              ii = up ? is : ie;
            }
            const int ms = (b.in && mb >= 0) ? tdk.s(mb) : -1, it = ii - tdk.b;
            if (ms < 0 || it < 0) {return false;}
            const Real u0 = tdk.a(ms,it,b.j - wb,b.k - wb,d);
            if (u0 < 0.0) {return false;}
            v = u0;
            return true;
          };
          Real g0 = u.s, l = 0.0, r = 0.0, gs[3] = {u.x, u.j, u.k};
          if (old(kk, jj, i, g0)) {
            auto mc = [&](const bool lo, const bool hi) {
              return (lo && hi) ? ScStripMc(l, g0, r) : 0.0;
            };
            bool lo = old(kk, jj, i-1, l), hi = old(kk, jj, i+1, r);
            gs[0] = mc(lo, hi);
            lo = old(kk, jj-1, i, l);
            hi = old(kk, jj+1, i, r);
            gs[1] = mc(lo, hi);
            lo = thr && old(kk-1, jj, i, l);
            hi = thr && old(kk+1, jj, i, r);
            gs[2] = mc(lo, hi);
          }
          const Real p = c/c1, qq = tq/c1;
          u.s = p*u.s + qq*g0;
          u.x = p*u.x + qq*gs[0], u.j = p*u.j + qq*gs[1], u.k = p*u.k + qq*gs[2];
          u.bx *= p, u.bj *= p, u.bk *= p;
          put(u);
        });
        // the time term of a cell is ONE rate for all its strips, k = q (G - M), G the
        // old light, M the cell's new mean: steady light stays exactly steady and the
        // scheme in time keeps its order (a term per strip pulls every strip towards the
        // cell's one stored mean: light mixes sideways in every step).  M is known after
        // the walk only: first a walk with k = 0, then k from the last walk's mean, the
        // cell's own response taken implicitly; the mean is at last the balance's, G less
        // what the rate gave.  What a rate does to the cells beside is late by a walk;
        // along x1 nothing is
        for (int it = 0; it < (td ? nw : 1); ++it) {
        const bool fin = !td || (it == nw - 1);
        Kokkos::deep_copy(DevExeSpace(), sm, 0);
        // the far face's cells, and those beyond the block that its strips reach: their
        // pieces of near cells through the shell
        par_for("vet_strip", DevExeSpace(), 0, nmb - 1, 0, n - 1, kr0, kr1, wb - jr,
                wb + nx2 - 1 + jr,
        KOKKOS_LAMBDA(const int m, const int d, const int k, const int j) {
          const Real nx = dir_(d,0), ny = dir_(d,1), nz = dir_(d,2), am = fabs(nx);
          const int h = dh(d);
          if ((xf_(m) >> 3) != lv || (nx < 0.0) != inw) {return;}
          const Real len = (x1f(m,i+1) - x1f(m,i))/am;
          const Real fj = len*ny/lg_.Dx2(mbsize, m);
          const Real fk = thr ? len*nz/lg_.Dx3(mbsize, m) : 0.0;
          const double un = unit*(1.0 + fabs(fj) + fabs(fk));
          // (no cell of this block on the way to (k, j))
          const bool me = (j >= wb && j < wb + nx2 && k >= wb && k < wb + nx3);
          if ((j < wb && !(j + 1 - fj > wb)) || (j >= wb + nx2 && !(j - fj < wb + nx2)) ||
              (k < wb && !(k + 1 - fk > wb)) || (k >= wb + nx3 && !(k - fk < wb + nx3))) {
            return;
          }
          const int sj = lg_.Sj(m, wb), sk = lg_.Sk(m, wb);
          const Real gj = (j + sj) - fj, gk = (k + sk) - fk;   // (its low edge's foot)
          const int j0 = static_cast<int>(floor(gj)) - sj;
          const int k0 = static_cast<int>(floor(gk)) - sk;
          const Real uj = gj - floor(gj), uk = thr ? (gk - floor(gk)) : 0.0;
          auto add = [&](const int e, const int kk, const int jj, const Real v) {
            if (!Kokkos::isfinite(v)) {   // (no integer for it: the run stops, ScPost)
              Kokkos::atomic_add(&cnt(2), 1.0);
              return;
            }
            Kokkos::atomic_add(&sm(m,d,e,kk-wb+1,jj-wb+1),
                               static_cast<int64_t>(Kokkos::round(v/un)));
          };
          ScStripRay a[4];
          int na = 0;
          for (int p = 0; p < (thr ? 4 : 2); ++p) {
            const bool hj = p % 2, hk = p/2;   // the near cell j0 + 1, k0 + 1
            const Real wj = hj ? uj : (1.0 - uj), wk = hk ? uk : (1.0 - uk), w = wj*wk;
            if (!(w > 0.0)) {continue;}
            const Real y = hj ? 0.5*uj : 0.5*(1.0 + uj);
            const Real z = hk ? 0.5*uk : 0.5*(1.0 + uk);
            const int jn = j0 + hj, kn = k0 + hk;
            const ScStripAt o = own(m, kn, jn);
            const Real v = o.in ? ScPos(pl(b0+o.m,d,0,o.k-wb,o.j-wb) +
                                       (y - 0.5)*pl(b0+o.m,d,1,o.k-wb,o.j-wb) +
                                       (z - 0.5)*pl(b0+o.m,d,2,o.k-wb,o.j-wb)) : 0.0;
            a[na++].Set(v, w, y, z, kn, jn, k - kn, j - jn);
          }
          auto in = [&](const int kk, const int jj) {
            return kk >= wb && kk < wb + nx3 && jj >= wb && jj < wb + nx2;
          };
          const ScStripPath path{len, fj, fk, inw ? 0.5 : -0.5, inw ? -1.0 : 1.0, 0.0};
          ScStripWalk(a, na, &path,
            [&](const int kk, const int jj) {
              ScStripCell u{rc(m,h,kk,jj,0), rc(m,h,kk,jj,1), rc(m,h,kk,jj,2),
                            rc(m,h,kk,jj,3), rc(m,h,kk,jj,4)};
              if (par) {
                u.bx = rc(m,h,kk,jj,5);
                u.bj = rc(m,h,kk,jj,6);
                u.bk = rc(m,h,kk,jj,7);
              }
              if (td) {u.r = rc(m,h,kk,jj,nt);}
              return u;
            },
            [&](const int kk, const int jj, const Real v, const Real, const Real ad,
                const Real rs) {
              if (!in(kk, jj)) {return;}
              add(0, kk, jj, (td && fin) ? ad/(len*tq) : v/len);
              if (!fin) {add(3, kk, jj, rs/(len*len)*top);}
            },
            // (own cells, and the light that enters one through a side)
            [&](const int e, const int g, const int kk, const int jj, const Real v) {
              if (in(kk, jj) || in(kk + (e ? g : 0), jj + (e ? 0 : g))) {
                add(1 + e, kk, jj, v);
              }
            },
            [&](const int e, const int g, const int kk, const int jj) {
              return e ? (g > 0 ? kk >= wb + nx3 : kk < wb)
                       : (g > 0 ? jj >= wb + nx2 : jj < wb);
            });
          if (me) {
            Real x = 0.0;
            for (int p = 0; p < na; ++p) {x += a[p].w*a[p].i;}
            pl(b1+m,d,0,k-wb,j-wb) = x;
          }
        });
        if (fin) {break;}
        par_for("vet_strip_rate", DevExeSpace(), 0, nmb - 1, 0, n - 1, 0, nx3 - 1, 0,
                nx2 - 1,
        KOKKOS_LAMBDA(const int m, const int d, const int k, const int j) {
          if ((xf_(m) >> 3) != lv || (dir_(d,0) < 0.0) != inw) {return;}
          const Real len = (x1f(m,i+1) - x1f(m,i))/fabs(dir_(d,0));
          const double un = unit*(1.0 + fabs(len*dir_(d,1)/lg_.Dx2(mbsize, m)) +
                                  (thr ? fabs(len*dir_(d,2)/lg_.Dx3(mbsize, m)) : 0.0));
          const Real mean = static_cast<Real>(un*sm(m,d,0,k+1,j+1));
          const Real b = static_cast<Real>(un*sm(m,d,3,k+1,j+1))*len/top;
          // (the mean without this cell's own last rate)
          const Real m0 = mean - b*kr_(m,d,k,j)*((it > 0) ? 1.0 : 0.0);
          const int ms = tdk.s(m), io = i - tdk.b;
          Real g = (ms >= 0 && io >= 0) ? Real(tdk.a(ms,io,j,k,d)) : -1.0;
          if (g < 0.0) {g = rc(m,dh(d),k+wb,j+wb,1);}   // (not swept then: S)
          kr_(m,d,k,j) = tq*(g - m0)/(1.0 + tq*b);
        });
        par_for("vet_strip_rband", DevExeSpace(), 0, nmb - 1, 0, n - 1, kr0, kr1, wb - jr,
                wb + nx2 - 1 + jr,
        KOKKOS_LAMBDA(const int m, const int d, const int kk, const int jj) {
          if ((xf_(m) >> 3) != lv || (dir_(d,0) < 0.0) != inw) {return;}
          const ScStripAt a = own(m, kk, jj);
          if (a.in) {rc(m,dh(d),kk,jj,nt) = kr_(a.m,d,a.k-wb,a.j-wb);}
        });
        }
        // the shell's cells: the mean I, the face sums (per area; momentum x c), the
        // one-sided ones too
        par_for("vet_strip_sum", DevExeSpace(), 0, nmb - 1, wb, wb + nx3 - 1, wb,
                wb + nx2 - 1,
        KOKKOS_LAMBDA(const int m, const int k, const int j) {
          if ((xf_(m) >> 3) != lv) {return;}
          const int kc = k - wb + ok, jc = j - wb + oj;
          const Real dx = x1f(m,i+1) - x1f(m,i);
          const Real d2 = lg_.Dx2(mbsize, m), d3 = thr ? lg_.Dx3(mbsize, m) : 1.0;
          Real q1[4] = {0.0}, q2[4] = {0.0}, q3[4] = {0.0}, hp[3] = {0.0}, hm[3] = {0.0};
          for (int d = 0; d < n; ++d) {
            const Real nv[3] = {dir_(d,0), dir_(d,1), dir_(d,2)}, w = dir_(d,3);
            if ((nv[0] < 0.0) != inw) {continue;}
            const Real am = fabs(nv[0]), len = dx/am;
            const double un = unit*(1.0 + fabs(len*nv[1]/d2) +
                                    (thr ? fabs(len*nv[2]/d3) : 0.0));
            auto get = [&](const int e, const int kk, const int jj) {
              return static_cast<Real>(un*sm(m,d,e,kk-wb+1,jj-wb+1));
            };
            vi_(m,d,k,j,i) = get(0, k, j);
            if (td) {   // (the balance's mean)
              const int ms = tdk.s(m), io = i - tdk.b;
              Real g = (ms >= 0 && io >= 0) ? Real(tdk.a(ms,io,j-wb,k-wb,d)) : -1.0;
              if (g < 0.0) {g = rc(m,dh(d),k,j,1);}
              vi_(m,d,k,j,i) = ScPos(g - vi_(m,d,k,j,i));
            }
            if (hold && tdk.s(m) >= 0 && i >= tdk.b) {
              const Real u0 = tdk.a(tdk.s(m),i - tdk.b,j - wb,k - wb,d);
              if (u0 >= 0.0) {vi_(m,d,k,j,i) = u0;}
            }
            auto put = [&](Real *q, const Real v) {
              q[0] += v;
              for (int c = 0; c < 3; ++c) {q[1+c] += v*nv[c];}
            };
            // x1: the near plane in, the far one out
            const Real vn = w*am*pl(b0+m,d,0,k-wb,j-wb), vf = w*am*pl(b1+m,d,0,k-wb,j-wb);
            put(q1, inw ? -vf : vn);
            if (inw) {hm[0] -= vf;} else {hp[0] += vf;}
            // the sides: the light that leaves by them, this cell's or the one's below
            for (int e = 0; e < (thr ? 2 : 1); ++e) {
              const Real g = w*am*((e == 0) ? d2 : d3)/dx, v = g*get(1 + e, k, j);
              if (nv[1+e] > 0.0) {
                hp[1+e] += v;
                put((e == 0) ? q2 : q3, g*get(1 + e, k - e, j - 1 + e));
              } else {
                hm[1+e] -= v;
                put((e == 0) ? q2 : q3, -v);
              }
            }
          }
          for (int c = 0; c < 4; ++c) {
            cs(m,CLN_FX+c,kc,jc,i) += q1[c];
            cs(m,CLN_F2+c,kc,jc,i) += q2[c];
            cs(m,CLN_F3+c,kc,jc,i) += q3[c];
          }
          for (int c = 0; c < 3; ++c) {
            cs(m,f0+2*c,kc,jc,i) += hm[c];
            cs(m,f0+2*c+1,kc,jc,i) += hp[c];
          }
        });
        if (q == n1 - 1) {   // the exit plane, for the next block or the other end
          par_for("vet_strip_ex", DevExeSpace(), 0, nmb - 1, 0, n - 1, 0, nx3 - 1, 0,
                  nx2 - 1,
          KOKKOS_LAMBDA(const int m, const int d, const int k, const int j) {
            if ((xf_(m) >> 3) != lv || (dir_(d,0) < 0.0) != inw) {return;}
            ex(m,d,k,j) = pl(b1+m,d,0,k,j);
          });
        }
      }
    }
  }
  if (cnp) {
    auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), np);
    if (h(0) > 0) {   // (both passes make every shell's cells once)
      std::cout << "<rad_vet> ray_strip cycle " << pm->ncycle << ": the source's "
                << "parabolas scaled to S >= 0 in " << h(0)/2 << " cells, " << h(1)/2
                << " of them deeper than 10" << std::endl;
    }
  }
}

}  // namespace radvet
