//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_strip_sph.cpp
//! \brief <rad_vet>/ray_strip on shells (spherical polar): sc_strip.cpp's sweep with the
//! pieces of near cells from the overlap tables between a shell's two x1 faces.
//!
//! vgd_i's slot s holds, while a pass runs, the light on shell s's far face, which the
//! next shell reads as its near one; the shell's cell means wait in a buffer until then
//! (ScOvStep).  Light that turns in a shell (in and out by its upper face) is walked in
//! the inward pass, where its near light is, and added to the outward readers later.  A
//! strip's light is booked times its area across the ray; its length is scaled, per cell
//! and direction, so that area x length sums up to the cell's volume: uniform light stays
//! exact and the books close with chi V (CONSIST).
//!
//!  called from: rays/sc_sph_sweep_shell.inc

#include <algorithm>
#include <cmath>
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
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"
#include "rad_vet/closure/rays/sc_halo.hpp"
#include "rad_vet/closure/rays/sc_overlap.hpp"
#include "rad_vet/closure/rays/sc_strip.hpp"

namespace radvet {

namespace {
// kinds of a shell's strips: the inward readers', the light that turns, the outward ones'
enum ScStripKind {SK_IN, SK_TURN, SK_OUT};
constexpr int kStripMax = 1;   // strips walked in step (GH200: one at a time is faster)
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScStripShells
//! \brief one sweep (inward, then outward); the lists of readers and the tables are made

void RadiationVet::ScStripShells() {
  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, n1 = indcs.nx1, wb = vgd_w;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, nmb = pmy_pack->nmb_thispack, n = vgd_n;
  const int c2 = nx2 + 2*wb, c3 = nx3 + 2*wb, nkj = nx3*nx2, nlv = vgd_nb1;
  if (global_variable::nranks > 1) {ScFatal("ray_strip on shells: one rank only");}
  if (vgd_pol || pm->layered || vgd_scut != 0) {
    ScFatal("ray_strip on shells: no poles, 2:1 layers or ray cut yet");
  }
  if (ibc_x1min == VET_IBC_REFLECT || ibc_x1max == VET_IBC_REFLECT || nx3 == 1) {
    ScFatal("ray_strip on shells: no reflecting x1 face, no axisymmetry yet");
  }
  ScOverlap &T = *vgd_ov;
  const int nk = static_cast<int>(T.lam.size()), nrim = T.nrim, nt0 = T.nd[1][0];
  auto cv_ = vgd_cs;
  auto vi_ = vgd_i;
  auto dir_ = vgd_dir;
  auto xf_ = vgd_x1f;
  auto wl_ = vgd_wall;
  auto mr_ = vgd_mrt;
  auto thn_ = vgd_thn;
  auto x1v = pmy_pack->pcoord->x1v, x1f = pmy_pack->pcoord->xx1f;
  auto cs = cln_s;
  auto cnt = vray_cnt;
  auto &mbsize = pmy_pack->pmb->mb_size;
  const ScLG lg_ = vgd_lg;
  const bool dop = ScDop(), par = cln_strip_par, sth = vgd_sth;
  const ScOvRd rd = ScOvReader();
  const ScTdK tdk = ScTd();
  const bool hold = (tdk.q < 0.0);   // (as ScStripSweep's: the closure of I^n itself)
  const Real tq = hold ? 1.0e8*n1*nlv/(pm->mesh_size.x1max - pm->mesh_size.x1min) : tdk.q;
  const SolveArgs x = MakeArgs();
  const int og = indcs.js - wb, ok = indcs.ks - wb, f0 = FiSlot(false);
  auto ar_ = T.ar;
  auto sh_ = T.sh;
  auto rim_ = T.rim;
  auto rb_ = T.rb;
  auto q_ = T.q;
  auto mc_ = T.mc;
  par_for("vet_stsh_zero", DevExeSpace(), 0, nmb - 1, indcs.ks, indcs.ke, indcs.js,
          indcs.je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    for (int q = 0; q < 4; ++q) {
      cs(m,CLN_F2+q,k,j,i) = cs(m,CLN_FX+q,k,j,i) = cs(m,CLN_F3+q,k,j,i) = 0.0;
    }
    for (int q = 0; q < CLN_NFI; ++q) {cs(m,f0+q,k,j,i) = 0.0;}
  });
  const bool emi = VetBcEmit();
  const Real iemit = VetBathLo();
  const Real itop = (ibc_x1max == VET_IBC_MARSHAK) ? iebath_x1max : 0.0;
  // a bound of all light of the sweep and the largest cell's solid angle
  Real top = fmax(itop, fabs(iemit)), om = 0.0;
  {
    Real a = 0.0, b = 0.0;
    Kokkos::parallel_reduce("vet_stsh_max", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            nmb*n1*nkj),
    KOKKOS_LAMBDA(const int t, Real &u, Real &v) {
      const int i = is + t % n1, j = wb + (t/n1) % nx2, k = wb + (t/(n1*nx2)) % nx3;
      const int m = t/(n1*nkj);
      u = fmax(u, exp(cv_(m,1,k,j,i)));
      v = fmax(v, x.area[0](m,k+ok,j+og,i)/SQR(x1f(m,i)));
    }, Kokkos::Max<Real>(a), Kokkos::Max<Real>(om));
    if (tq > 0.0 && tdk.a.size() > 0) {
      auto g = tdk.a;
      const int64_t e1 = g.extent(1), e2 = g.extent(2), e3 = g.extent(3);
      const int64_t e4 = g.extent(4), e0 = g.extent(0);
      Kokkos::parallel_reduce("vet_stsh_maxt",
          Kokkos::RangePolicy<DevExeSpace, Kokkos::IndexType<int64_t>>(DevExeSpace(), 0,
                                                                  e0*e1*e2*e3*e4),
      KOKKOS_LAMBDA(const int64_t t, Real &u) {
        u = fmax(u, Real(g(t/(e1*e2*e3*e4),(t/(e2*e3*e4)) % e1,(t/(e3*e4)) % e2,
                           (t/e4) % e3,t % e4)));
      }, Kokkos::Max<Real>(b));
    }
    top = 4.0*fmax(fmax(top, a), b);   // (4: as ScStripSweep's)
  }
  if (!(top > 0.0)) {top = 1.0;}
  // arrays of one shell: sums (0 length x I, 1 length, 2..5 light out by the side e in
  // the sense s at 2 + 2 e + (s > 0)), cell means, far light, the cells as a direction
  // sees them, the paths' scale; of all shells: the turned light per row of T's lists
  // (the record: chi, S, its line | its bends | q, G, its line)
  const bool td = (tq > 0.0) && !hold;
  const int nt = par ? 8 : 5, nr = nt + 5;
  if (vgd_shs.extent_int(0) != nmb || vgd_shs.extent_int(1) != n) {
    vgd_shs = DvceArray5D<int64_t>("vet_stsh_sum", nmb, n, 6, nx3 + 2, nx2 + 2);
    vgd_shm = DvceArray5D<Real>("vet_stsh_buf", nmb, n, 3, nx3, nx2);
    vgd_shr = DvceArray5D<Real>("vet_stsh_rec", nmb, n, c3, c2, nr);
    vgd_shc = DvceArray5D<Real>("vet_stsh_cell", nmb, 11, c3, c2, 1);
  }
  std::vector<int> tl(nlv*n1 + 1, 0);
  for (int g = 0; g < nlv*n1; ++g) {
    const int y = (g/n1)*nk + T.as[is+g];
    tl[g+1] = tl[g] + ((T.as[is+g] >= 0) ? T.to[y+1] - T.to[y] : 0);
  }
  if (vgd_sht.extent_int(0) < tl.back()) {
    vgd_sht = DvceArray1D<Real>("vet_stsh_turned", tl.back());
  }
  auto sm = vgd_shs;
  auto bf = vgd_shm;   // (0: the means that wait, 1: the shell's far light, 2: its means)
  auto rc = vgd_shr;
  const std::vector<double> rad = ScOvRadii();   // (the mesh's faces)
  if (T.zn.empty()) {   // (the shells' ratios, by the first one from the top that has it)
    std::vector<double> z;
    T.zn.assign(nlv*n1, 0);
    for (int g = nlv*n1 - 1; g >= 0; --g) {
      const double v = rad[g+1]/rad[g];
      auto f = std::find_if(z.begin(), z.end(), [&](const double u) {
        return std::fabs(u/v - 1.0) <= 1.0e-13;
      });
      T.zn[g] = static_cast<int>(f - z.begin());
      if (f == z.end()) {z.push_back(v);}
    }
    T.zd.assign(z.size()*nlv, false);
    T.zs = DvceArray4D<Real>(Kokkos::view_alloc(Kokkos::WithoutInitializing,
                                                "vet_stsh_scale"),
                             z.size()*nmb, n, nx3, nx2);
    if (global_variable::my_rank == 0 && cln_verbose > 0) {
      std::cout << "<rad_vet> ray_strip: the paths' scale for " << z.size()
                << " ratios of radii, " << T.zs.size()*sizeof(Real)/1048576.0
                << " MiB on rank 0" << std::endl;
    }
  }
  auto zs = T.zs;
  auto cl = vgd_shc;
  auto tu = vgd_sht;
  DvceArray1D<int> nb1("vet_stsh_nb", 2*nmb);
  {
    auto h = Kokkos::create_mirror_view(nb1);
    for (int q = 0; q < 2*nmb; ++q) {
      h(q) = (vgd_x1nb[q] < 0) ? -1 : vgd_x1nb[q] - pmy_pack->gids;
    }
    Kokkos::deep_copy(nb1, h);
  }
  Kokkos::deep_copy(DevExeSpace(), bf, 0.0);
  int wlv = -1, wi = -1;   // the shell whose means wait, its level
  auto flush = [&]() {     // the waiting means into their slot
    if (wi < 0) {return;}
    const int lw = wlv, iw = wi;
    par_for("vet_stsh_flush", DevExeSpace(), 0, nmb - 1, 0, n - 1, 0, nx3 - 1, 0, nx2 - 1,
    KOKKOS_LAMBDA(const int m, const int d, const int k, const int j) {
      if ((xf_(m) >> 3) == lw) {vi_(m,d,k+wb,j+wb,iw) = bf(m,d,0,k,j);}
    });
    wi = -1;
  };
  for (int pass = 0; pass < 2; ++pass) {
    const bool inw = (pass == 0);
    vgd_hinw = inw;
    for (int s = 0; s < nlv; ++s) {
      const int lv = inw ? (nlv - 1 - s) : s;
      vgd_hlv = lv;
      vgd_hnext[3] = lv;
      if (s > 0) {ScX1Hand(!inw);}   // (the level before's last far face to the ghost)
      // the light that enters by the mesh's end
      const int ig = inw ? (ie + 1) : (is - 1);
      if (s == 0) {
        par_for("vet_stsh_in", DevExeSpace(), 0, nmb - 1, 0, n - 1, wb, wb + nx3 - 1, wb,
                wb + nx2 - 1,
        KOKKOS_LAMBDA(const int m, const int d, const int k, const int j) {
          if ((xf_(m) >> 3) != lv) {return;}
          const Real mr = mr_.a(m,k-wb,j-wb,d);
          if (inw || emi || !(mr > 0.0)) {
            vi_(m,d,k,j,ig) = inw ? itop : iemit;
            return;
          }
          const Real nx = dir_(d,0), ny = dir_(d,1), nz = dir_(d,2);
          const ScSt4 st{k, k, j, j, 0.0, 0.0};
          auto fC = [&](const int c, const int kk, const int jj, const int ii) {
            return ScLab(cv_, dop, c, m, kk, jj, ii, nx, ny, nz);
          };
          Real v = 0.0;
          ScInnerFace(st, fC, is, false, 0.0, x1f(m,is), x1v(m,is), x1v(m,is+1), 0.0,
                      exp(fC(0, k, j, is)), 0.0, exp(fC(1, k, j, is)), mr, 0.0, &v);
          vi_(m,d,k,j,ig) = v;
        });
      }
      for (int q = 0; q < n1; ++q) {
        const int l = inw ? (n1 - 1 - q) : q, i = is + l, in = inw ? (i + 1) : (i - 1);
        const Real rlo = rad[lv*n1+l], rhi = rad[lv*n1+l+1];
        // the integers' units, one per shell: light x area, length x area (x light)
        const double ua = 4096.0*rhi*rhi*om/4.6e18, ul = 16.0*rhi*rhi*om*
                          2.0*std::sqrt(rhi*rhi - rlo*rlo)/4.6e18;
        const double ut = ul*top, us = ua*top;
        const Real rm2 = 0.5*(rhi*rhi + rlo*rlo), dr2 = rhi*rhi - rlo*rlo;
        // the strips of kind sk (geo: their lengths only).  Readers c < own: the list's,
        // else those beside the blocks
        auto walk = [&](const int sk, const bool geo) {
          const int p = (sk == SK_IN) ? 0 : 1, c0 = vgd_shlv[p][lv];
          const int own = vgd_shlv[p][lv+1] - c0, all = own + nmb*n*nrim;
          const int g = lv*n1 + l, y = (T.as[is+g] >= 0) ? lv*nk + T.as[is+g] : -1;
          const int t0 = (sk == SK_TURN && y >= 0) ? T.to[y] : 0, u0 = tl[g];
          const int nt = (sk == SK_TURN) ? tl[g+1] - tl[g] : all;
          const ScOvK ov = T.Get(p);
          auto L_ = vgd_shl[p];
          auto dp_ = T.dp[p];
          auto tc_ = T.tc;
          Kokkos::parallel_for("vet_stsh_walk", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                                                                      nt),
          KOKKOS_LAMBDA(const int c) {
            int d, m, k, j, code;
            bool me = true;
            if (sk == SK_TURN || c < own) {
              // (the turned rows' codes: the columns'; their block from the level's list)
              code = (sk == SK_TURN) ? tc_(t0 + c) : L_(c0 + c);
            } else {
              code = -1;
            }
            int col = -1, rt = -1;
            if (sk == SK_TURN) {
              const int ncl = rim_.extent_int(0);
              d = code % n;
              if (code < ncl*nkj*n) {
                col = code/(nkj*n);
              } else {
                const int e = code/n - ncl*nkj;
                col = e/nrim;
                rt = e % nrim;
              }
              m = mc_(lv,col);
              if (m < 0) {return;}
              const int e = (code/n) % nkj;
              if (rt < 0) {
                k = wb + e/nx2;
                j = wb + e % nx2;
              }
              code -= sh_(m);
            } else if (c < own) {
              ScShCode(code, n, nkj, nx2, wb, wb, d, m, k, j);
            } else {
              const int e = c - own;
              m = e/(n*nrim);
              d = (e/nrim) % n;
              rt = e % nrim;
              if ((xf_(m) >> 3) != lv) {return;}
              col = rb_(m,0);
              code = (rb_(m,1) + rt)*n + d;
            }
            if (rt >= 0) {
              const int cell = rim_(col,d,rt);
              if (cell < 0) {return;}
              k = cell/c2;
              j = cell % c2;
              me = false;
            }
            const Real nx = dir_(d,0), ny = dir_(d,1), nz = dir_(d,2);
            // the reader's centre on its far face, the two kinds' chords
            const Real th = sth ? thn_(m,j) : lg_.Th(mbsize, m, j, wb);
            const Real ph = lg_.Ph(mbsize, m, k, wb);
            const Real st = sin(th), ct = cos(th), sp = sin(ph), cp = cos(ph);
            const Real rf = (sk == SK_IN) ? rlo : rhi, rn = (sk == SK_OUT) ? rlo : rhi;
            const Real zf = rf*(nx*st*cp + ny*st*sp + nz*ct);
            const Real p2 = fmax(rf*rf - zf*zf, 0.0);
            const Real zn = sqrt(fmax(rn*rn - p2, 0.0));
            const Real z0 = (sk == SK_OUT) ? zn : -zn, len = fmax(zf - z0, 1.0e-12*rhi);
            ScStripPath path;
            path.len = len;
            path.xa = (p2 + z0*z0 - rm2)/dr2;
            path.xb = 2.0*z0*len/dr2;
            path.xc = len*len/dr2;
            {   // (the foot: its place in the band's indices)
              const Real xu = rf*st*cp - len*nx, yu = rf*st*sp - len*ny;
              const Real tu_ = atan2(sqrt(xu*xu + yu*yu), rf*ct - len*nz);
              Real dph = ph - atan2(yu, xu);
              dph -= 2.0*M_PI*floor((dph + M_PI)/(2.0*M_PI));
              path.fk = dph/lg_.Dx3(mbsize, m);
              path.fj = sth ? (j - ScThFj(thn_, m, j, tu_, c2))
                            : (th - tu_)/lg_.Dx2(mbsize, m);
            }
            const Real ap = rf*rf*ar_(code + sh_(m));   // (its area across the ray)
            auto in = [&](const int kk, const int jj) {
              return kk >= wb && kk < wb + nx3 && jj >= wb && jj < wb + nx2;
            };
            auto add = [&](const int e, const int kk, const int jj, const Real v,
                           const double un) {
              if (!Kokkos::isfinite(v)) {
                Kokkos::atomic_add(&cnt(2), 1.0);
                return;
              }
              Kokkos::atomic_add(&sm(m,d,e,kk-wb+1,jj-wb+1),
                                 static_cast<int64_t>(Kokkos::round(v/un)));
            };
            ScStripRay a[kStripMax];
            int na = 0;
            Real sum = 0.0;
            auto go = [&]() {
              ScStripWalk(a, na, &path,
                [&](const int kk, const int jj) {
                  ScStripCell u{0.0, 0.0, 0.0, 0.0, 0.0};
                  if (geo || kk < 0 || kk >= c3 || jj < 0 || jj >= c2) {return u;}
                  u = ScStripCell{rc(m,d,kk,jj,0), rc(m,d,kk,jj,1), rc(m,d,kk,jj,2),
                                  rc(m,d,kk,jj,3), rc(m,d,kk,jj,4)};
                  if (par) {
                    u.bx = rc(m,d,kk,jj,5);
                    u.bj = rc(m,d,kk,jj,6);
                    u.bk = rc(m,d,kk,jj,7);
                  }
                  if (td) {
                    u.q = rc(m,d,kk,jj,nt);
                    u.g = rc(m,d,kk,jj,nt+1);
                    u.gx = rc(m,d,kk,jj,nt+2);
                    u.gj = rc(m,d,kk,jj,nt+3);
                    u.gk = rc(m,d,kk,jj,nt+4);
                  }
                  return u;
                },
                [&](const int kk, const int jj, const Real v, const Real ln, const Real,
                    const Real) {
                  if (!in(kk, jj)) {return;}
                  if (geo) {add(1, kk, jj, ap*ln, ul);} else {add(0, kk, jj, ap*v, ut);}
                },
                [&](const int e, const int sg, const int kk, const int jj, const Real v) {
                  if (!geo && (in(kk, jj) || in(kk + (e ? sg : 0), jj + (e ? 0 : sg)))) {
                    add(2 + 2*e + (sg > 0), kk, jj, ap*v, us);
                  }
                },
                [&](const int, const int, const int, const int) {return false;});
              for (int t = 0; t < na; ++t) {sum += a[t].w*a[t].i;}
              na = 0;
            };
            ov.Each(code, m, i, [&](const int o, const Real w, const Real yy,
                                    const Real zz) {
              if ((o >= nt0 && p == 1) != (sk == SK_TURN)) {return;}
              const int64_t b = dp_(o);
              const int kd = (b >> 10) & 0x3fff, jd = (b >> 24) & 0x3fff;
              const Real v = geo ? 0.0 : ScPos(q_(o,0) + (yy - 0.5)*q_(o,1) +
                                               (zz - 0.5)*q_(o,2));
              a[na++].Set(v, w, yy, zz, kd, jd, k - kd, j - jd);
              if (na == kStripMax) {go();}
            });
            if (na > 0) {go();}
            if (geo) {return;}
            if (sk == SK_TURN) {
              tu(u0 + c) = sum;
            } else if (me) {
              Kokkos::atomic_add(&bf(m,d,1,k-wb,j-wb), sum);
            }
          });
        };
        vgd_cur = DevExeSpace();
        // the lengths of every strip that crosses a cell in either pass, then their scale
        // (geometry alone, the same for all shells of one ratio of radii: made once per set
        // and kept with its tables)
        const int z0 = T.zn[lv*n1+l]*nmb;
        if (!T.zd[T.zn[lv*n1+l]*nlv + lv]) {
          T.zd[T.zn[lv*n1+l]*nlv + lv] = true;
          Kokkos::deep_copy(DevExeSpace(), sm, 0);
          walk(SK_IN, true);
          walk(SK_TURN, true);
          walk(SK_OUT, true);
          par_for("vet_stsh_scale", DevExeSpace(), 0, nmb - 1, 0, n - 1, 0, nx3 - 1, 0,
                  nx2 - 1,
          KOKKOS_LAMBDA(const int m, const int d, const int k, const int j) {
            if ((xf_(m) >> 3) != lv) {return;}
            const double v = ul*sm(m,d,1,k+1,j+1);
            zs(z0+m,d,k,j) = (v > 0.0) ? x.vol(m,k+wb+ok,j+wb+og,i)/v : 1.0;
          });
        }
        // the shell's cells with the band: chi, S, its line | parabola; the gas's beta
        par_for("vet_stsh_cell", DevExeSpace(), 0, nmb - 1, 0, c3 - 1, 0, c2 - 1,
        KOKKOS_LAMBDA(const int m, const int k, const int j) {
          if ((xf_(m) >> 3) != lv) {return;}
          auto dark = [&](const int kk, const int jj) {
            const int w = wl_(m,kk,jj);
            return w == 3 || w >= 8;
          };
          if (dark(k, j)) {
            for (int c = 0; c < 11; ++c) {cl(m,c,k,j,0) = 0.0;}
            return;
          }
          const Real s0 = exp(cv_(m,1,k,j,i)), c0 = exp(cv_(m,0,k,j,i));
          const Real r = x1v(m,i), st = fabs(sin(sth ? thn_(m,j) :
                                                 lg_.Th(mbsize, m, j, wb)));
          auto wj = [&](const int jj) {   // (a cell's width along theta)
            if (!sth) {return r*lg_.Dx2(mbsize, m);}
            const int a = Kokkos::max(jj - 1, 0), b = Kokkos::min(jj + 1, c2 - 1);
            return r*(thn_(m,b) - thn_(m,a))/(b - a);
          };
          const Real d2 = wj(j), d3 = r*st*lg_.Dx3(mbsize, m);
          auto nb = [&](const int kk, const int jj, const Real d, const Real w) {
            const bool on = kk >= 0 && kk < c3 && jj >= 0 && jj < c2 && !dark(kk, jj);
            if (!on) {return ScStripNb{s0, d, 0.0, false};}
            return ScStripNb{exp(cv_(m,1,kk,jj,i)), d, w*exp(cv_(m,0,kk,jj,i)), true};
          };
          const ScStripNb jl = nb(k, j-1, d2, (j > 0) ? wj(j-1) : d2);
          const ScStripNb jh = nb(k, j+1, d2, (j < c2 - 1) ? wj(j+1) : d2);
          const ScStripNb kl = nb(k-1, j, d3, d3), kh = nb(k+1, j, d3, d3);
          const bool lo = !(i == is && (xf_(m) & 1)), hi = !(i == ie && (xf_(m) & 2));
          const Real w = x1f(m,i+1) - x1f(m,i);
          auto nx = [&](const bool on, const int ii) {
            if (!on) {return ScStripNb{s0, w, 0.0, false};}
            return ScStripNb{exp(cv_(m,1,k,j,ii)), fabs(x1v(m,i) - x1v(m,ii)),
                             exp(cv_(m,0,k,j,ii))*(x1f(m,ii+1) - x1f(m,ii)), true};
          };
          const ScStripNb nl = nx(lo, i - 1), nh = nx(hi, i + 1);
          Real g[3] = {ScStripLine(s0, w, nl, nh, true),
                       ScStripLine(s0, d2, jl, jh, false),
                       ScStripLine(s0, d3, kl, kh, false)}, b[3] = {0.0, 0.0, 0.0};
          if (par) {
            b[0] = ScStripBend(s0, c0*w, nl, nh, g[0]);
            b[1] = ScStripBend(s0, c0*d2, jl, jh, g[1]);
            b[2] = ScStripBend(s0, c0*d3, kl, kh, g[2]);
            const Real z = -(ScStripLow(g[0], b[0]) + ScStripLow(g[1], b[1]) +
                             ScStripLow(g[2], b[2]));
            const Real f = (z > s0) ? s0/z : 1.0;
            for (int c = 0; c < 3; ++c) {
              g[c] *= f;
              b[c] *= f;
            }
          }
          cl(m,0,k,j,0) = c0;
          cl(m,1,k,j,0) = s0;
          for (int c = 0; c < 3; ++c) {
            cl(m,2+c,k,j,0) = g[c];
            cl(m,5+c,k,j,0) = b[c];
            cl(m,8+c,k,j,0) = dop ? cv_(m,2+c,k,j,i) : 0.0;
          }
        });
        // the cells as each direction sees them (ScStripSweep's, over the walls' maps)
        par_for("vet_stsh_rec", DevExeSpace(), 0, nmb - 1, 0, n - 1, 0, c3 - 1, 0, c2 - 1,
        KOKKOS_LAMBDA(const int m, const int d, const int k, const int j) {
          if ((xf_(m) >> 3) != lv) {return;}
          Real g = 1.0;
          if (dop) {
            g = exp(ScLnGam(dir_(d,0), dir_(d,1), dir_(d,2), cl(m,8,k,j,0), cl(m,9,k,j,0),
                            cl(m,10,k,j,0)));
          }
          const Real c = cl(m,0,k,j,0)*g, c1 = c + ((hold && c > 0.0) ? tq : 0.0);
          const Real f = 1.0/SQR(SQR(g));
          Real u[13] = {0.0};
          u[0] = c1;
          for (int e = 1; e < 8; ++e) {u[e] = f*cl(m,e,k,j,0);}
          auto old = [&](const int kk, const int jj, int ii, Real &v) {
            if (kk < 0 || kk >= c3 || jj < 0 || jj >= c2 || wl_(m,kk,jj) == 3) {
              return false;
            }
            Real z = 0.0;
            bool is_on = true;
            rd.Reads(m, d, kk, jj, [&](const ScOvAt &a, const int e, const Real wt) {
              int mb = a.b, it = ii;
              if (it < is || it > ie) {
                mb = nb1(2*mb + (it > ie));
                it = (it > ie) ? is : ie;
              }
              const int ms = (mb >= 0) ? tdk.s(mb) : -1;
              const Real y = (ms >= 0 && it >= tdk.b) ?
                             Real(tdk.a(ms,it - tdk.b,a.j - wb,a.k - wb,e)) : -1.0;
              is_on = is_on && (y >= 0.0 || wt == 0.0);
              z += wt*y;
            });
            if (is_on) {v = z;}
            return is_on;
          };
          Real g0 = u[1], gs[3] = {u[2], u[3], u[4]}, a = 0.0, b = 0.0;
          if (tq > 0.0 && c1 > 0.0) {
            if (old(k, j, i, g0)) {
              const int dk[3] = {0, 0, 1}, dj[3] = {0, 1, 0}, di[3] = {1, 0, 0};
              for (int e = 0; e < 3; ++e) {
                const bool lo = old(k - dk[e], j - dj[e], i - di[e], a);
                const bool hi = old(k + dk[e], j + dj[e], i + di[e], b);
                gs[e] = (lo && hi) ? ScStripLine(g0, 1.0, ScStripNb{a, 1.0, 0.0, true},
                                                 ScStripNb{b, 1.0, 0.0, true}, false) : 0.0;
              }
            }
            if (td) {
              u[nt] = tq;
              u[nt+1] = g0;
              for (int e = 0; e < 3; ++e) {u[nt+2+e] = gs[e];}
            } else {
              const Real p = c/c1, qq = tq/c1;
              u[1] = p*u[1] + qq*g0;
              for (int e = 0; e < 3; ++e) {
                u[2+e] = p*u[2+e] + qq*gs[e];
                u[5+e] *= p;
              }
            }
          }
          // (chi times the paths' scale: the walk reads nothing else of the cell)
          Real z = 0.0;
          if (wl_(m,k,j) != 3) {
            rd.Reads(m, d, k, j, [&](const ScOvAt &a, const int e, const Real wt) {
              z += wt*zs(z0+a.b,e,a.k-wb,a.j-wb);
            });
          }
          if (z > 0.0) {
            u[0] *= z;
            u[nt] *= td ? z : 1.0;
          }
          for (int e = 0; e < nr; ++e) {rc(m,d,k,j,e) = u[e];}
        });
        Kokkos::deep_copy(DevExeSpace(), sm, 0);
        par_for("vet_stsh_far0", DevExeSpace(), 0, nmb - 1, 0, n - 1, 0, nx3 - 1, 0,
                nx2 - 1,
        KOKKOS_LAMBDA(const int m, const int d, const int k, const int j) {
          bf(m,d,1,k,j) = 0.0;
        });
        if (inw) {
          ScOvFoot(true, i, in);
          walk(SK_IN, false);
          ScOvFoot(false, i, in, true);
          walk(SK_TURN, false);
        } else {
          ScOvFoot(false, i, in);
          walk(SK_OUT, false);
          // the light that turned in the inward pass
          const int g = lv*n1 + l, y = (T.as[is+g] >= 0) ? lv*nk + T.as[is+g] : 0;
          const int t0 = T.to[y], u0 = tl[g], ncl = T.rim.extent_int(0);
          auto tc_ = T.tc;
          Kokkos::parallel_for("vet_stsh_turn", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                                                                tl[g+1] - tl[g]),
          KOKKOS_LAMBDA(const int c) {
            const int code = tc_(t0 + c), e = (code/n) % nkj;
            if (code >= ncl*nkj*n) {return;}
            const int m = mc_(lv,code/(nkj*n));
            if (m >= 0) {bf(m,code % n,1,e/nx2,e % nx2) += tu(u0 + c);}
          });
        }
        // the cells' means (the inward pass's part waits in slot i) and the face sums
        par_for("vet_stsh_sum", DevExeSpace(), 0, nmb - 1, 0, nx3 - 1, 0, nx2 - 1,
        KOKKOS_LAMBDA(const int m, const int k, const int j) {
          if ((xf_(m) >> 3) != lv) {return;}
          const int kc = k + wb + ok, jc = j + wb + og;
          const Real al = x.area[0](m,kc,jc,i), ah = x.area[0](m,kc,jc,i+1);
          Real q1[4] = {0.0}, q2[2][4] = {{0.0}, {0.0}}, hp[3] = {0.0}, hm[3] = {0.0};
          for (int d = 0; d < n; ++d) {
            const Real w = dir_(d,3);
            auto get = [&](const int e, const int kk, const int jj) {
              return static_cast<Real>(us*sm(m,d,e,kk+1,jj+1));
            };
            const Real mean = static_cast<Real>(ut*sm(m,d,0,k+1,j+1))*zs(z0+m,d,k,j)/
                              x.vol(m,kc,jc,i);
            bf(m,d,2,k,j) = mean + (inw ? 0.0 : vi_(m,d,k+wb,j+wb,i));
            auto put = [&](Real *v, const Real f) {
              v[0] += f;
              for (int c = 0; c < 3; ++c) {v[1+c] += f*dir_(d,c);}
            };
            for (int e = 0; e < 2; ++e) {
              const Real u = w*get(3 + 2*e, k, j), v = w*get(2 + 2*e, k, j);
              hp[1+e] += u/x.area[1+e](m,kc+e,jc+1-e,i);
              hm[1+e] -= v/x.area[1+e](m,kc,jc,i);
              put(q2[e], w*get(3 + 2*e, k - e, j - 1 + e) - v);
            }
            const bool ro = ScInward(mr_.a(m,k,j,d));   // (an inward reader)
            const Real a = ar_(((m*nkj + k*nx2 + j)*n + d) + sh_(m));
            if (ro == inw) {
              const Real f = w*a*((inw ? rlo*rlo : rhi*rhi))*bf(m,d,1,k,j);
              if (inw) {
                hm[0] -= f/al;
                put(q1, -f);
              } else {
                hp[0] += f/ah;
                put(q1, w*a*rlo*rlo*vi_(m,d,k+wb,j+wb,i-1));
              }
            }
          }
          const Real ph = x.sph ? lg_.Ph(mbsize, m, k + wb, wb) : 0.0;
          const Real tc = sth ? thn_(m,j+wb) : lg_.Th(mbsize, m, j + wb, wb);
          auto proj = [&](const Real t, const Real p, const Real ar, const Real *v,
                          const int f) {
            Real e[3][3];
            if (!(ar > 0.0)) {return;}
            LocalBasis(t, p, e);
            cs(m,f,kc,jc,i) += v[0]/ar;
            for (int b = 0; b < 3; ++b) {
              cs(m,f+1+b,kc,jc,i) += (e[b][0]*v[1] + e[b][1]*v[2] + e[b][2]*v[3])/ar;
            }
          };
          proj(tc, ph, al, q1, CLN_FX);
          proj(x.x2f(m,jc), ph, x.area[1](m,kc,jc,i), q2[0], CLN_F2);
          proj(tc, ph - 0.5*lg_.Dx3(mbsize, m), x.area[2](m,kc,jc,i), q2[1], CLN_F3);
          for (int c = 0; c < 3; ++c) {
            cs(m,f0+2*c,kc,jc,i) += hm[c];
            cs(m,f0+2*c+1,kc,jc,i) += hp[c];
          }
        });
        flush();   // (slot in is read: its shell's means go there)
        par_for("vet_stsh_far", DevExeSpace(), 0, nmb - 1, 0, n - 1, 0, nx3 - 1, 0,
                nx2 - 1,
        KOKKOS_LAMBDA(const int m, const int d, const int k, const int j) {
          if ((xf_(m) >> 3) != lv) {return;}
          bf(m,d,0,k,j) = bf(m,d,2,k,j);
          vi_(m,d,k+wb,j+wb,i) = bf(m,d,1,k,j);
        });
        wlv = lv;
        wi = i;
      }
    }
    // (the last level's last shell: no one reads its far light)
    flush();
  }
  if (hold) {   // the closure of I^n itself
    par_for("vet_stsh_hold", DevExeSpace(), 0, nmb - 1, 0, n - 1, 0, nx3 - 1, 0, nx2 - 1,
            is, ie,
    KOKKOS_LAMBDA(const int m, const int d, const int k, const int j, const int i) {
      if (tdk.s(m) < 0 || i < tdk.b) {return;}
      const Real u0 = tdk.a(tdk.s(m),i - tdk.b,j,k,d);
      if (u0 >= 0.0) {vi_(m,d,k+wb,j+wb,i) = u0;}
    });
  }
}

}  // namespace radvet
