//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_book.cpp
//! \brief <rad_vet>/ray_book: the Cartesian slab's sweep with every ray's light booked in
//! the cells and through the faces it crosses (ScBookWay, sc_book.hpp).
//!
//! vgd_i holds the light at the cells' centres, as the plain sweep's.  Between the
//! centres of two shells (a box) one team per (MeshBlock, direction) walks all donors and
//! all readers, with the band it needs of both shells.  What stands in a cell (its mean
//! I of the direction) and what goes through its faces is summed over the directions
//! once both boxes that touch the cell are done: J, K, the half ranges and C1 from the
//! standing light, the one-sided face fluxes (FiSlot) from the crossing light, over J.
//! With these flux factors, not capped, E = J is the solution of the steady moment rows.
//!
//! The time term q (g - I), g the old light of a point: a donor gives its half with the
//! light it sends, at most that light, the reader takes the rest with its own half at
//! arrival (second order in space for moving light, positive at every step).
//!
//!  called from: rays/sc_sph_sweep.cpp

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "bvals/bvals.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"
#include "rad_vet/closure/rays/sc_foot.hpp"
#include "rad_vet/closure/rays/sc_halo.hpp"
#include "rad_vet/closure/rays/sc_book.hpp"

namespace radvet {

namespace {
// the cell that holds band cell (k, j) of block m on this rank (the slab's walls: no map)
struct ScBookAt {
  int m, k, j;
  bool in;   // false: beyond a vacuum face
};
struct ScBookOwn {
  DvceArray4D<int> own;
  DvceArray1D<int> hl;
  Kokkos::View<int ***, LayoutWrapper, DevMemSpace> wl;
  bool raw;
  int wb, nx2, nx3;
  KOKKOS_INLINE_FUNCTION
  ScBookAt operator()(const int m, const int k, const int j) const {
    const int ek = (k < wb) ? -1 : ((k >= wb + nx3) ? 1 : 0);
    const int ej = (j < wb) ? -1 : ((j >= wb + nx2) ? 1 : 0);
    if (ek == 0 && ej == 0) {return {m, k, j, true};}
    if (wl(m,k,j) >= 8) {return {m, k, j, false};}
    if (raw) {return {own(m,k,j,0), own(m,k,j,1), own(m,k,j,2), true};}
    const int oo = 3*(ek + 1) + (ej + 1);
    return {hl(8*m + ((oo < 4) ? oo : (oo - 1))), k - ek*nx3, j - ej*nx2, true};
  }
};
using ScBookScr = Kokkos::View<Real ***, LayoutWrapper, ScratchMemSpace,
                               Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
// the books of a shell, (parity x nmb + m, slot, k, j, direction): the standing light,
// the light in and out through its x2 | x3 faces, in the direction's sense
enum {BK_J, BK_I2, BK_O2, BK_I3, BK_O3, BK_N};
// the planes of a box's team
enum {BP_V, BP_Y, BP_Z, BP_D, BP_X, BP_T, BP_A, BP_IV, BP_LT, BP_JI, BP_I2, BP_I3, BP_JR,
      BP_R2, BP_R3, BP_JB, BP_F2 = BP_JB + 4, BP_F3 = BP_F2 + 2, BP_P = BP_F3 + 2,
      BP_M = BP_P + 16};   // (BP_P: light and left-over length of 8 parts)
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBookSweep
//! \brief one sweep (inward, then outward) of the Cartesian slab

void RadiationVet::ScBookSweep() {
  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, n1 = indcs.nx1, wb = vgd_w;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, nmb = pmy_pack->nmb_thispack, n = vgd_n;
  const int c2 = nx2 + 2*wb, c3 = nx3 + 2*wb;
  const bool two = (nx2 > 1), thr = (nx3 > 1);
  if (vgd_slab != 1) {ScFatal("ray_book: Cartesian meshes only");}
  if (global_variable::nranks > 1) {ScFatal("ray_book: one rank only");}
  if (pm->layered || vgd_scut != 0) {ScFatal("ray_book: no layers, no ray cut");}
  vgd_hsweep += 1;
  auto cv_ = vgd_cs;
  auto vi_ = vgd_i;
  auto dir_ = vgd_dir;
  auto xf_ = vgd_x1f;
  auto x1v = vgd_sx1v, x1f = vgd_sx1f;
  auto cs = cln_s;
  auto &mbsize = pmy_pack->pmb->mb_size;
  const ScLG lg_ = vgd_lg;
  const bool dop = ScDop();
  const ScBookOwn own{vgd_own, vgd_hloc, vgd_wall, vgd_raw, wb, nx2, nx3};
  const ScTdK tdk = ScTd();
  const bool hold = (tdk.q < 0.0);   // (a build between steps: the closure of I^n)
  const Real tq = fabs(tdk.q);
  const bool td = (tq > 0.0);
  // the x1 ends, as the plain sweep's
  const bool emi = VetBcEmit() && ibc_x1min != VET_IBC_REFLECT;
  const Real iemit = VetBathLo();
  const bool tbh = (ibc_x1max == VET_IBC_MARSHAK) && (iebath_x1max != 0.0);
  const Real itop = tbh ? iebath_x1max : 0.0;
  const bool img = (vgd_x1p == 2), x1s = vet_x1src && (vgd_x1p == 1);
  auto bmi = ibm_i;
  const int bmn = ibm_nr;
  const Kokkos::Array<int, 4> bmr = {ibm_ray[0], ibm_ray[1], ibm_ray[2], ibm_ray[3]};
  if (vgd_trig.extent_int(0) != nmb) {   // (ScTopMirror's cell frames: x1)
    Kokkos::realloc(vgd_trig, nmb, nx3, nx2, 4);
    auto tw = vgd_trig;
    par_for("vet_book_trig", DevExeSpace(), 0, nmb - 1, 0, nx3 - 1, 0, nx2 - 1, 0, 3,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int c) {
      tw(m,k,j,c) = (c % 3 == 0) ? 1.0 : 0.0;
    });
  }
  if (ibc_x1max == VET_IBC_REFLECT) {ScTopMirror();}
  const int oj = indcs.js, ok = indcs.ks, f0 = FiSlot(false), kb = KpSlot(false);
  const bool mom = !vgd_tdnm;   // (an accept's sweep: the closure in use is kept)
  auto bv_ = vray_bf;
  par_for("vet_book_zero", DevExeSpace(), 0, mom ? nmb - 1 : -1, indcs.ks, indcs.ke,
          indcs.js, indcs.je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    for (int q = 0; q < 4; ++q) {
      cs(m,CLN_F2+q,k,j,i) = cs(m,CLN_FX+q,k,j,i) = cs(m,CLN_F3+q,k,j,i) = 0.0;
    }
    for (int q = 0; q < f0 + CLN_NFI; ++q) {
      if (q >= f0 || CellMoment(q, kb)) {cs(m,q,k,j,i) = 0.0;}
    }
  });
  if (vgd_bkb.extent_int(0) != 2*nmb || vgd_bkb.extent_int(4) != n) {
    RV_REALLOC(vgd_bkb, 2*nmb, BK_N, nx3, nx2, n);
    RV_REALLOC(vgd_bkf, nmb, nx3, nx2, n);
    RV_REALLOC(vgd_bkc, 2*nmb, 2, c3, c2);
  }
  auto bk = vgd_bkb;
  auto bf = vgd_bkf;
  auto gc = vgd_bkc;
  // the block before (below | above) along x1 on this rank; -1 none
  DvceArray1D<int> nb1("vet_book_nb", 2*nmb);
  {
    auto h = Kokkos::create_mirror_view(nb1);
    for (int q = 0; q < 2*nmb; ++q) {
      h(q) = (vgd_nb1 == 1) ? q/2 :   // (x1 periodic: its own other end)
             ((vgd_x1nb[q] < 0) ? -1 : vgd_x1nb[q] - pmy_pack->gids);
    }
    Kokkos::deep_copy(nb1, h);
  }
  // the largest shift between two shells (cells): the band, the stems' lengths
  Real sm2 = 0.0, sm3 = 0.0;
  Kokkos::parallel_reduce("vet_book_reach", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          nmb*n*(n1 + 1)),
  KOKKOS_LAMBDA(const int t, Real &a, Real &b) {
    const int i = is + t % (n1 + 1), d = (t/(n1 + 1)) % n, m = t/(n*(n1 + 1));
    const int il = (i > is) ? i - 1 : i, ih = (i <= ie) ? i : ie;
    const Real l = 0.5*(x1f(m,il+1) - x1f(m,il) + x1f(m,ih+1) - x1f(m,ih))/
                   fabs(dir_(d,0));
    a = fmax(a, two ? l*fabs(dir_(d,1))/lg_.Dx2(mbsize, m) : 0.0);
    b = fmax(b, thr ? l*fabs(dir_(d,2))/lg_.Dx3(mbsize, m) : 0.0);
  }, Kokkos::Max<Real>(sm2), Kokkos::Max<Real>(sm3));
  const int mmx = static_cast<int>(fmax(sm2, sm3));
  const int nsm = static_cast<int>(0.5*sm2 + 0.5) +
                  static_cast<int>(0.5*sm3 + 0.5);   // (most moves)
  if (mmx + 2 > wb || nsm > 64) {
    ScFatal("ray_book: a ray crosses " + std::to_string(mmx) + " cells, the band holds " +
            std::to_string(wb));
  }
  const int npl = BP_M + 2*(nsm + 4);
  const size_t scr = ScBookScr::shmem_size(npl, c3, c2);

  // the gas of shell i (blocks of x1 level lv) with its band
  auto gas = [&](const int pr, const int i, const int lv) {
    par_for("vet_book_gas", DevExeSpace(), 0, nmb - 1, 0, c3 - 1, 0, c2 - 1,
    KOKKOS_LAMBDA(const int m, const int k, const int j) {
      if ((xf_(m) >> 3) != lv) {return;}
      const bool in = own(m, k, j).in;
      gc(pr*nmb+m,0,k,j) = in ? exp(cv_(m,0,k,j,i)) : 0.0;
      gc(pr*nmb+m,1,k,j) = in ? exp(cv_(m,1,k,j,i)) : 0.0;
    });
  };
  // the old light of a centre; false: none (then S, as the plain sweep's)
  auto old = KOKKOS_LAMBDA(const int m, const int k, const int j, const int i,
                           const int d, Real &g) -> bool {
    const int ms = tdk.s(m), it = i - tdk.b;
    if (ms < 0 || it < 0) {return false;}
    g = tdk.a(ms,it,j - wb,k - wb,d);
    return (g >= 0.0);
  };

  // what the blocks of level lv have in their books of shell i, into the cells' sums;
  // share: the part of the cell's chord they hold (C1)
  auto sum = [&](const int pr, const int i, const int lv, const bool inw,
                 const Real share) {
    if (!mom) {return;}
    par_for("vet_book_sum", DevExeSpace(), 0, nmb - 1, 0, nx3 - 1, 0, nx2 - 1,
    KOKKOS_LAMBDA(const int m, const int k, const int j) {
      if ((xf_(m) >> 3) != lv) {return;}
      const int kc = k + ok, jc = j + oj;
      const Real dx = x1f(m,i+1) - x1f(m,i);
      const Real r2 = two ? lg_.Dx2(mbsize, m)/dx : 0.0;
      const Real r3 = thr ? lg_.Dx3(mbsize, m)/dx : 0.0;
      const RayFrame fr;
      RaySums u;
      Real q2[4] = {0.0}, q3[4] = {0.0}, hp[3] = {0.0}, hm[3] = {0.0};
      const Real s0 = share*exp(cv_(m,1,k+wb,j+wb,i));
      for (int d = 0; d < n; ++d) {
        const Real nv[3] = {dir_(d,0), dir_(d,1), dir_(d,2)}, w = dir_(d,3);
        if ((nv[0] < 0.0) != inw) {continue;}
        const Real iv = bk(pr*nmb+m,BK_J,k,j,d);
        u.Add(fr, nv, w*iv, w*fabs(iv - s0*ScGam4(bv_, dop, m, kc, jc, i, nv[0], nv[1],
                                                  nv[2])), kb, true);
        for (int e = 0; e < 2; ++e) {
          const Real g = w*fabs(nv[0])*((e == 0) ? r2 : r3);
          const Real vi = g*bk(pr*nmb+m,(e ? BK_I3 : BK_I2),k,j,d);
          const Real vo = g*bk(pr*nmb+m,(e ? BK_O3 : BK_O2),k,j,d);
          Real *q = e ? q3 : q2;
          const bool up = (nv[1+e] > 0.0);
          const Real v = up ? vi : -vo;   // (through the low face)
          q[0] += v;
          for (int c = 0; c < 3; ++c) {q[1+c] += v*nv[c];}
          // (the remap may take light back: it leaves by the face it came in through)
          const Real vh = up ? vo : -vi, vl = up ? -vi : vo;
          hp[1+e] += fmax(vh, 0.0);
          hm[1+e] -= fmax(vl, 0.0);
        }
      }
      for (int c = 0; c < f0; ++c) {
        if (CellMoment(c, kb)) {cs(m,c,kc,jc,i) += u.q[c];}
      }
      for (int c = 0; c < 4; ++c) {
        cs(m,CLN_F2+c,kc,jc,i) += q2[c];
        cs(m,CLN_F3+c,kc,jc,i) += q3[c];
      }
      for (int c = 1; c < 3; ++c) {
        cs(m,f0+2*c,kc,jc,i) += hm[c];
        cs(m,f0+2*c+1,kc,jc,i) += hp[c];
      }
    });
  };
  // the light through an x1 face: out of cell io of the block it leaves, the low face
  // of cell il of block ml (-1: no such cell); ent: it enters the mesh there
  auto face = [&](const int lv, const bool inw, const int io, const int ir,
                  const bool oth, const bool ent, const bool end) {
    if (!mom) {return;}
    par_for("vet_book_face", DevExeSpace(), 0, nmb - 1, 0, nx3 - 1, 0, nx2 - 1,
    KOKKOS_LAMBDA(const int m, const int k, const int j) {
      if ((xf_(m) >> 3) != lv) {return;}
      const int mo = oth ? nb1(2*m + (inw ? 1 : 0)) : m;
      const int kc = k + ok, jc = j + oj;
      Real q[4] = {0.0};
      for (int d = 0; d < n; ++d) {
        if ((dir_(d,0) < 0.0) != inw) {continue;}
        const Real v = dir_(d,3)*dir_(d,0)*bf(m,k,j,d);
        q[0] += v;
        for (int c = 0; c < 3; ++c) {q[1+c] += v*dir_(d,c);}
      }
      if (!ent) {cs(mo,f0+(inw ? 0 : 1),kc,jc,io) += q[0];}
      if (inw ? ent : end) {return;}   // (the mesh's upper face: no cell holds it)
      for (int c = 0; c < 4; ++c) {
        cs(inw ? mo : m,CLN_FX+c,kc,jc,inw ? io : ir) += q[c];
      }
    });
  };

  for (int pass = 0; pass < 2; ++pass) {
    const bool inw = (pass == 0);
    int pr = 0;   // (the readers' books; the donors' : 1 - pr)
    for (int s = 0; s < vgd_nb1; ++s) {
      const int lv = inw ? (vgd_nb1 - 1 - s) : s;
      for (int q = 0; q < n1; ++q, pr = 1 - pr) {
        const int i = inw ? (ie - q) : (is + q);
        const int pb = pr*nmb, pd = (1 - pr)*nmb;
        const bool first = (s == 0 && q == 0), oth = (q == 0);   // (donors: next block)
        const int lo = oth ? (inw ? (lv + 1) % vgd_nb1 : (lv + vgd_nb1 - 1) % vgd_nb1)
                           : lv;
        const int io = oth ? (inw ? is : ie) : (inw ? i + 1 : i - 1);
        gas(pr, i, lv);
        if (first && !img) {
          // the light at the mesh's end, through the first half cell
          par_for("vet_book_in", DevExeSpace(), 0, nmb - 1, 0, nx3 - 1, 0, nx2 - 1, 0,
                  n - 1,
          KOKKOS_LAMBDA(const int m, const int kk, const int jj, const int d) {
            const Real nx = dir_(d,0), ny = dir_(d,1), nz = dir_(d,2);
            if ((xf_(m) >> 3) != lv || (nx < 0.0) != inw) {return;}
            const int k = kk + wb, j = jj + wb;
            auto lab = [&](const int c, const int ii) {
              return exp(ScLab(cv_, dop, c, m, k, j, ii, nx, ny, nz));
            };
            const Real c0 = lab(0, i), s0 = lab(1, i);
            const Real sf = x1s ? fmax(1.5*s0 - 0.5*lab(1, inw ? i-1 : i+1), 0.0) : 0.0;
            Real v;
            if (inw) {
              v = (xf_(m) & 4) ? static_cast<Real>(vi_(m,d,k,j,ie+1)) : (x1s ? sf : itop);
            } else {
              Real bm = 0.0;
              for (int r = 0; r < bmn; ++r) {
                if (d == bmr[r]) {bm += bmi(m,r,(bmi.extent_int(2) > 1) ? kk : 0,jj);}
              }
              v = bm + (x1s ? sf : iemit);
              if (!(emi || x1s)) {   // the diffusion intensity at the face
                const ScSt4 st{k, k, j, j, 0.0, 0.0};
                auto fC = [&](const int c, const int k1, const int j1, const int ii) {
                  return ScLab(cv_, dop, c, m, k1, j1, ii, nx, ny, nz);
                };
                ScInnerFace(st, fC, i, false, 0.0, x1f(m,i), x1v(m,i), x1v(m,i+1), 0.0,
                            c0, 0.0, s0, nx, bm, &v);
              }
            }
            bf(m,kk,jj,d) = v;
            const Real hl = fabs(x1f(m,inw ? i+1 : i) - x1v(m,i));
            const Real f = hl/(x1f(m,i+1) - x1f(m,i)), len = hl/fabs(nx);
            Real mean, phi, ex, g;
            ScBookCell(1.0, c0, s0, len, v, mean, phi, ex);
            Real in = v, lag = 1.0;
            if (td) {
              if (!old(m, k, j, i, d, g)) {g = s0;}
              const Real tl = tq*len*phi;
              in = hold ? g : (v + tl*g)/(1.0 + tl);
              lag = (v > in) ? in/v : 1.0;
            }
            bk(pb+m,BK_J,kk,jj,d) = f*(mean*lag + fmax(in - v, 0.0));
            for (int c = BK_I2; c < BK_N; ++c) {bk(pb+m,c,kk,jj,d) = 0.0;}
            vi_(m,d,k,j,i) = in;
          });
          face(lv, inw, 0, i, false, true, false);
          continue;
        }
        if (first) {   // (x1 periodic: the other end's shell, its donor half only)
          gas(1 - pr, io, lo);
          Kokkos::deep_copy(DevExeSpace(), bk, 0.0);
        }
        par_for_outer("vet_book_box", DevExeSpace(), scr, 1, 0, nmb - 1, 0, n - 1,
        KOKKOS_LAMBDA(TeamMember_t tm, const int m, const int d) {
          const Real nx = dir_(d,0), ny = dir_(d,1), nz = dir_(d,2), am = fabs(nx);
          if ((xf_(m) >> 3) != lv || (nx < 0.0) != inw) {return;}
          const int mo = oth ? nb1(2*m + (inw ? 1 : 0)) : m;
          // half chords of the donors' and the readers' shell; shares of their cells
          const Real hd = fabs(x1f(mo,inw ? io : io+1) - x1v(mo,io));
          const Real hr = fabs(x1f(m,inw ? i+1 : i) - x1v(m,i));
          const Real ld = hd/am, lr = hr/am;
          const Real fd = hd/(x1f(mo,io+1) - x1f(mo,io)), fr = hr/(x1f(m,i+1) - x1f(m,i));
          const Real s2 = two ? (ld + lr)*fabs(ny)/lg_.Dx2(mbsize, m) : 0.0;
          const Real s3 = thr ? (ld + lr)*fabs(nz)/lg_.Dx3(mbsize, m) : 0.0;
          const int g2 = (ny < 0.0) ? -1 : 1, g3 = (nz < 0.0) ? -1 : 1;
          const int nv = (s2 > 0.0 && fabs(s2 - s3) < 1.0e-9*(s2 + s3)) ? 2 : 1;
          ScBookScr P(tm.team_scratch(1), npl, c3, c2);
          const ScBookWay w0(s2, s3, 0);
          const int m2 = static_cast<int>(s2), m3 = static_cast<int>(s3);
          // the cells needed: all that can send light to the block's own, and the readers
          // beyond it whose light crosses them
          const int d2 = two ? w0.h2 + 2 : 0, d3 = thr ? w0.h3 + 2 : 0;
          const int u2 = two ? m2 + 2 : 0, u3 = thr ? m3 + 2 : 0;
          const bool p2 = (g2 > 0), p3 = (g3 > 0);
          const int jl = wb - (p2 ? u2 : d2), ju = wb + nx2 - 1 + (p2 ? d2 : u2);
          const int kl = wb - (p3 ? u3 : d3), ku = wb + nx3 - 1 + (p3 ? d3 : u3);
          const int nj = ju - jl + 1, nr = nj*(ku - kl + 1);
          auto inr = [&](const int k, const int j) {
            return k >= kl && k <= ku && j >= jl && j <= ju;
          };
          auto each = [&](auto &&f) {
            Kokkos::parallel_for(Kokkos::TeamVectorRange(tm, nr), [&](const int t) {
              f(kl + t/nj, jl + t % nj);
            });
            tm.team_barrier();
          };
          auto gasd = [&](const int b, const int k, const int j, Real &c, Real &s) {
            c = gc(b,0,k,j);
            s = gc(b,1,k,j);
            if (dop) {
              const int mg = (b >= nmb) ? b - nmb : b, ig = (b - mg == pb) ? i : io;
              const Real l = exp(ScLnGam(nx, ny, nz, cv_(mg,2,k,j,ig), cv_(mg,3,k,j,ig),
                                         cv_(mg,4,k,j,ig)));
              c *= l;
              s /= SQR(SQR(l));
            }
          };
          // the donors' light, the rate of their time term
          each([&](const int k, const int j) {
            for (int p = BP_IV; p < BP_JB; ++p) {P(p,k,j) = 0.0;}
            const ScBookAt a = own(mo, k, j);
            P(BP_V,k,j) = a.in ? static_cast<Real>(vi_(a.m,d,a.k,a.j,io)) : 0.0;
            P(BP_D,k,j) = 0.0;
            if (td && !hold && a.in) {
              Real g, c, s;
              if (!old(a.m, a.k, a.j, io, d, g)) {
                gasd(pd+mo, k, j, c, s);
                g = s;
              }
              P(BP_D,k,j) = tq*(P(BP_V,k,j) - g);
            }
          });
          // their slopes along the shift, limited and positive as the plain foot's
          each([&](const int k, const int j) {
            const Real u = P(BP_V,k,j);
            auto nb = [&](const int kk, const int jj) {
              return inr(kk, jj) ? P(BP_V,kk,jj) : u;
            };
            const Real y = two ? ScVlSlope(u - nb(k,j-g2), nb(k,j+g2) - u) : 0.0;
            const Real z = thr ? ScVlSlope(u - nb(k-g3,j), nb(k+g3,j) - u) : 0.0;
            const Real h = 0.5*(fabs(y) + fabs(z)), b = u*(1.0 - 8.9e-16);
            const Real l = (h > b) ? b/h : 1.0;
            P(BP_Y,k,j) = y*l;
            P(BP_Z,k,j) = z*l;
          });
          // (a plane p of donors (readers), o2, o3 moves off, added to the cells' c)
          auto shf = [&](const int c, const int p, const int o2, const int o3) {
            each([&](const int k, const int j) {
              const int kq = k - o3*g3, jq = j - o2*g2;
              if (inr(kq, jq)) {P(c,k,j) += P(p,kq,jq);}
            });
          };
          for (int v = 0; v < nv; ++v) {
            const ScBookWay wy(s2, s3, v);
            const Real wv = (nv == 2) ? 0.5 : 1.0;
            const int ns = wy.ns, np = wy.np, h2 = wy.h2, h3 = wy.h3;   // (lam 2 at ns = 0)
            each([&](const int k, const int j) {
              P(BP_X,k,j) = wv*P(BP_V,k,j);
              P(BP_T,k,j) = 1.0;
              P(BP_A,k,j) = 0.0;
            });
            // the donors' stem (by donor; the light is o2, o3 cells on)
            int o2 = 0, o3 = 0;
            for (int c = 0; c < ns; ++c) {
              const Real len = ld*wy.lam*((c == 0) ? 0.5 : 1.0);
              each([&](const int k, const int j) {
                const int kc = k + o3*g3, jc = j + o2*g2;
                P(BP_JB,k,j) = 0.0;
                if (!inr(kc, jc)) {return;}
                Real cc, sc, mean, phi, ex;
                gasd(pd+mo, kc, jc, cc, sc);
                ScBookCell(wv, cc, sc, len, P(BP_X,k,j), mean, phi, ex);
                P(BP_T,k,j) *= ex;
                P(BP_A,k,j) = P(BP_A,k,j)*ex + len*phi;
                P(BP_JB,k,j) = mean*len/ld;
              });
              shf(BP_JI, BP_JB, o2, o3);
              if ((wy.mv >> c) & 1) {++o3;} else {++o2;}
              shf(((wy.mv >> c) & 1) ? BP_I3 : BP_I2, BP_X, o2, o3);
            }
            // the stem's last cell, the donor's half of the time term (at most the light
            // it has here), the parts
            each([&](const int k, const int j) {
              const int kc = k + h3*g3, jc = j + h2*g2;
              Real cc = 0.0, sc = 0.0, mean, phi, ex;
              if (inr(kc, jc)) {gasd(pd+mo, kc, jc, cc, sc);}
              Real a = P(BP_X,k,j), al = P(BP_A,k,j);
              const Real len = ld*wy.lam*((ns == 0) ? 0.5 : 1.0);
              ScBookCell(wv, cc, sc, len, a, mean, phi, ex);
              al = al*ex + len*phi;
              P(BP_JB,k,j) = mean*len/ld;
              Real sl = wv*P(BP_T,k,j)*ex, lf = wv*al;
              if (td) {
                const Real dd = P(BP_D,k,j), x = lf*dd, y = (x > a) ? a : x;
                if (x > a) {lf -= a/dd;} else {lf = 0.0;}
                if (y > 0.0) {sl *= 1.0 - y/a;}
                a -= y;
              }
              P(BP_X,k,j) = a;
              for (int p = 0; p < np; ++p) {
                const ScBookPart &t = wy.p[p];
                P(BP_P+2*p,k,j) = t.w*(a + sl*(P(BP_Y,k,j)*t.y + P(BP_Z,k,j)*t.z));
                P(BP_P+2*p+1,k,j) = t.w*lf;
              }
            });
            shf(BP_JI, BP_JB, h2, h3);
            // the remap on the face: either axis first, half in either shell's books
            each([&](const int k, const int j) {
              Real q2 = 0.0, q3 = 0.0;
              auto from = [&](const int p, const int o2, const int o3) {
                const int kq = k - o3*g3, jq = j - o2*g2;
                return inr(kq, jq) ? 0.25*P(BP_P+2*p,kq,jq) : 0.0;
              };
              for (int p = 0; p < np; ++p) {
                const int e2 = wy.p[p].e2, e3 = wy.p[p].e3;
                if (e2 != 0) {
                  const int c = h2 + (e2 > 0);
                  q2 += e2*(from(p, c, h3) + from(p, c, h3 + e3));
                }
                if (e3 != 0) {
                  const int c = h3 + (e3 > 0);
                  q3 += e3*(from(p, h2, c) + from(p, h2 + e2, c));
                }
              }
              P(BP_I2,k,j) += q2;
              P(BP_R2,k,j) += q2;
              P(BP_I3,k,j) += q3;
              P(BP_R3,k,j) += q3;
            });
            // the light on the face (own cells), half of it before the remap
            each([&](const int k, const int j) {
              if (k < wb || k >= wb + nx3 || j < wb || j >= wb + nx2) {return;}
              Real a = P(BP_X,k-h3*g3,j-h2*g2);
              for (int p = 0; p < np; ++p) {
                a += P(BP_P+2*p,k-(h3+wy.p[p].e3)*g3,j-(h2+wy.p[p].e2)*g2);
              }
              a *= 0.5;
              bf(m,k-wb,j-wb,d) = (v == 0) ? a : bf(m,k-wb,j-wb,d) + a;
            });
            // the readers' side, by reader: the first cell of its stem
            each([&](const int k, const int j) {
              Real a = 0.0, l = 0.0, cc = 0.0, sc = 0.0, mean, phi, ex;
              for (int p = 0; p < np; ++p) {
                const int kq = k - wy.A3(p)*g3, jq = j - wy.A2(p)*g2;
                if (inr(kq, jq)) {
                  a += P(BP_P+2*p,kq,jq);
                  l += P(BP_P+2*p+1,kq,jq);
                }
              }
              const int kc = k - h3*g3, jc = j - h2*g2;
              if (inr(kc, jc)) {gasd(pb+m, kc, jc, cc, sc);}
              const Real len = lr*wy.lam*((ns == 0) ? 0.5 : 1.0);
              ScBookCell(wv, cc, sc, len, a, mean, phi, ex);
              P(BP_F2,k,j) = a;
              P(BP_F3,k,j) = l*ex + wv*len*phi;
              for (int b = 0; b < 4; ++b) {P(BP_M+v*(nsm+4)+b,k,j) = 0.0;}
              P(BP_M+v*(nsm+4),k,j) = mean*len/lr;
            });
            each([&](const int k, const int j) {
              P(BP_X,k,j) = P(BP_F2,k,j);
              P(BP_A,k,j) = P(BP_F3,k,j);
            });
            // the readers' stem, the donors' mirrored
            o2 = h2, o3 = h3;
            for (int c = 0; c < ns; ++c) {
              const bool x3 = (wy.mv >> (ns - 1 - c)) & 1;
              if (x3) {--o3;} else {--o2;}
              shf(x3 ? BP_R3 : BP_R2, BP_X, -o2, -o3);
              const Real len = lr*wy.lam*((c == ns - 1) ? 0.5 : 1.0);
              each([&](const int k, const int j) {
                const int kc = k - o3*g3, jc = j - o2*g2;
                P(BP_M+v*(nsm+4)+4+c,k,j) = 0.0;
                if (!inr(kc, jc)) {return;}
                Real cc, sc, mean, phi, ex;
                gasd(pb+m, kc, jc, cc, sc);
                ScBookCell(wv, cc, sc, len, P(BP_X,k,j), mean, phi, ex);
                P(BP_A,k,j) = P(BP_A,k,j)*ex + wv*len*phi;
                P(BP_M+v*(nsm+4)+4+c,k,j) = mean*len/lr;
              });
            }
            each([&](const int k, const int j) {
              P(BP_IV,k,j) += P(BP_X,k,j);
              P(BP_LT,k,j) += P(BP_A,k,j);
            });
          }
          // arrival: the rest of the time term; what stood on the readers' half of the
          // way is less (a light front) in the same ratio
          each([&](const int k, const int j) {
            const ScBookAt a = own(m, k, j);
            Real iv = P(BP_IV,k,j), in = iv, lag = 1.0;
            if (td && a.in) {
              Real g, c, s;
              if (!old(a.m, a.k, a.j, i, d, g)) {
                gasd(pb+m, k, j, c, s);
                g = s;
              }
              const Real tl = tq*P(BP_LT,k,j);
              in = hold ? g : (iv + tl*g)/(1.0 + tl);
              lag = (iv > in) ? in/iv : 1.0;
            }
            P(BP_JR,k,j) += fmax(in - iv, 0.0);
            P(BP_T,k,j) = lag;
            if (k >= wb && k < wb + nx3 && j >= wb && j < wb + nx2) {vi_(m,d,k,j,i) = in;}
          });
          for (int v = 0; v < nv; ++v) {
            const ScBookWay wy(s2, s3, v);
            int o2 = wy.h2, o3 = wy.h3;
            for (int b = 0; b < 4 + wy.ns; ++b) {
              int r2 = o2, r3 = o3;
              if (b < 4) {
                r2 += (b & 1), r3 += (b >> 1);
                if (((b & 1) && !two) || ((b >> 1) && !thr)) {continue;}
              } else {
                if ((wy.mv >> (wy.ns - 1 - (b - 4))) & 1) {--o3;} else {--o2;}
                r2 = o2, r3 = o3;
              }
              const int p = BP_M + v*(nsm + 4) + b;
              each([&](const int k, const int j) {P(p,k,j) *= P(BP_T,k,j);});
              shf(BP_JR, p, -r2, -r3);
            }
          }
          // the books
          each([&](const int k, const int j) {
            if (k < wb || k >= wb + nx3 || j < wb || j >= wb + nx2) {return;}
            const int kk = k - wb, jj = j - wb, k1 = k + (thr ? g3 : 0);
            const int j1 = j + (two ? g2 : 0);
            bk(pd+mo,BK_J,kk,jj,d) += fd*P(BP_JI,k,j);
            bk(pd+mo,BK_I2,kk,jj,d) += P(BP_I2,k,j);
            bk(pd+mo,BK_O2,kk,jj,d) += two ? P(BP_I2,k,j1) : 0.0;
            bk(pd+mo,BK_I3,kk,jj,d) += P(BP_I3,k,j);
            bk(pd+mo,BK_O3,kk,jj,d) += thr ? P(BP_I3,k1,j) : 0.0;
            bk(pb+m,BK_J,kk,jj,d) = fr*P(BP_JR,k,j);
            bk(pb+m,BK_I2,kk,jj,d) = P(BP_R2,k,j);
            bk(pb+m,BK_O2,kk,jj,d) = two ? P(BP_R2,k,j1) : 0.0;
            bk(pb+m,BK_I3,kk,jj,d) = P(BP_R3,k,j);
            bk(pb+m,BK_O3,kk,jj,d) = thr ? P(BP_R3,k1,j) : 0.0;
          });
        });
        face(lv, inw, io, i, oth, false, false);
        sum(1 - pr, io, lo, inw, first ? 0.5 : 1.0);
      }
    }
    // the last shell: its half cell to the mesh's end (x1 periodic: the box above)
    const int lv = inw ? 0 : vgd_nb1 - 1, i = inw ? is : ie, pb = (1 - pr)*nmb;
    if (!img) {
      par_for("vet_book_out", DevExeSpace(), 0, nmb - 1, 0, nx3 - 1, 0, nx2 - 1, 0, n - 1,
      KOKKOS_LAMBDA(const int m, const int kk, const int jj, const int d) {
        const Real nx = dir_(d,0), ny = dir_(d,1), nz = dir_(d,2);
        if ((xf_(m) >> 3) != lv || (nx < 0.0) != inw) {return;}
        const int k = kk + wb, j = jj + wb;
        const Real c0 = exp(ScLab(cv_, dop, 0, m, k, j, i, nx, ny, nz));
        const Real s0 = exp(ScLab(cv_, dop, 1, m, k, j, i, nx, ny, nz));
        const Real hl = fabs(x1f(m,inw ? i : i+1) - x1v(m,i)), len = hl/fabs(nx);
        const Real iv = vi_(m,d,k,j,i);
        Real v = iv, mean, phi, ex, g;
        ScBookCell(1.0, c0, s0, len, v, mean, phi, ex);
        if (td && !hold) {
          if (!old(m, k, j, i, d, g)) {g = s0;}
          v = fmax(v - tq*len*phi*(iv - g), 0.0);
        }
        bk(pb+m,BK_J,kk,jj,d) += hl/(x1f(m,i+1) - x1f(m,i))*mean;
        bf(m,kk,jj,d) = v;
      });
      face(lv, inw, i, i, false, false, true);
    }
    sum(1 - pr, i, lv, inw, img ? 0.5 : 1.0);
  }
}

}  // namespace radvet
