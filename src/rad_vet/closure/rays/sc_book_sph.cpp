//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_book_sph.cpp
//! \brief <rad_vet>/ray_book on a spherical-polar wedge: the sweep's plain shells with
//! every ray's light booked in the cells and through the faces it crosses
//! (docs/vet_clean/RAY_BOOK.md).
//!
//! vgd_i keeps the light at the cells' centres.  Shell by shell: ScBkGive sends a shell's
//! light through its own cells to the end of its stems; ScBkFoot takes it there, with the
//! centres' limited slopes, as the donors of the overlap table; ScBkRead lets every ray of
//! the next shell take its share (the same amounts leave and arrive), carries it over the
//! rest of the shift on the face between the shells and through the cells of its own stem
//! to the centre.  ScBkClose brings the band's books to their cells and adds them up.
//!
//!  called from: rays/sc_sph_sweep_shell.inc

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"
#include "rad_vet/closure/rays/sc_halo.hpp"
#include "rad_vet/closure/rays/sc_overlap.hpp"
#include "rad_vet/closure/rays/sc_book_sph.hpp"
#include "rad_vet/closure/rays/sc_cs.hpp"

#include <Kokkos_Sort.hpp>

namespace radvet {

namespace {
ScBkGeo BkGeo(RadiationVet *pr, MeshBlockPack *pp) {
  Mesh *pm = pp->pmesh;
  auto &id = pm->mb_indcs;
  return {pp->pcoord->x1v, pp->pcoord->xx1f, pr->vgd_dir, pp->pmb->mb_size, pr->vgd_lg,
          pr->vgd_w, pm->mesh_indcs.nx2, pm->mesh_indcs.nx3, id.is, id.ie, pr->vgd_scut,
          pr->vgd_wf.on, pr->vgd_wf.on && pr->vgd_wf.ph};
}
//! the read of one intensity, a wall's directions as its table gives them (no factor)
ScOvRd BkReader(const RadiationVet *pr) {
  ScOvRd rd = pr->ScOvReader();
  rd.ws.on = false;
  return rd;
}
}  // namespace

namespace {
//! a book kernel with CUDA/HIP launch bounds: 4 blocks of 256 per SM, the registers capped
//! at 64 so that more warps run (H200 m35mms: -6.5 % a step, a few spills; the same
//! arithmetic)
template <class F>
void BkFor(const char *nm, const DevExeSpace &ex, const int n, const F &f) {
  Kokkos::parallel_for(nm, Kokkos::Experimental::require(
      Kokkos::RangePolicy<Kokkos::LaunchBounds<256, 4>>(ex, 0, n),
      Kokkos::Experimental::WorkItemProperty::HintLightWeight), f);
}
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkBegin
//! \brief before a sweep: the arrays, the volume factors of the set, the books' unit

void RadiationVet::ScBkBegin() {
  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, n1 = indcs.nx1, is = indcs.is, n = vgd_n;
  const int wb = vgd_w, nmb = pmy_pack->nmb_thispack, nkj = nx2*nx3;
  const int c2 = nx2 + 2*wb, c3 = nx3 + 2*wb, np = nmb*c3*c2, ntot = nmb*nkj*n;
  if (vgd_pol || vgd_sth || vgd_thmir || vgd_thvac || vgd_nb1 > 1 || nx3 == 1) {
    ScFatal("ray_book: 3-D wedges with periodic walls, uniform theta, one MeshBlock "
            "along x1");
  }
  if (vgd_bks == nullptr) {vgd_bks = new ScBkSph;}
  ScBkSph &B = *vgd_bks;
  ScOverlap &T = *vgd_ov;
  if (B.bad.is_allocated()) {   // (of the sweep before)
    int nb = 0;
    Kokkos::deep_copy(nb, B.bad);
    if (nb > 0) {ScFatal("ray_book: light booked beyond the band's lists");}
  }
  const bool gfm = (cln_bkgeo & 8);   // (ray_book_geo 8: the gas field-major)
  if (B.gas.extent_int(gfm ? 1 : 0) != 2*np || B.gas.extent_int(gfm ? 0 : 1) != 8) {
    if (gfm) {
      RV_REALLOC(B.gas, 8, 2*np);
    } else {
      RV_REALLOC(B.gas, 2*np, 8);
    }
    RV_REALLOC(B.ip, ntot);
    RV_REALLOC(B.tr, ntot);
    RV_REALLOC(B.hs, ntot);
    B.add.b = DvceArray2D<int64_t>("vet_bk_b", 2*np, BKS_N);
  }
  B.wall = vgd_wf.on;
  if (B.wall) {
    if (B.ac.extent_int(0) != nmb*nkj) {
      B.ac = DvceArray2D<int64_t>("vet_bk_ac", nmb*nkj, n1);
      B.fw = DvceArray1D<Real>("vet_bk_fw", np);
    }
    Kokkos::deep_copy(DevExeSpace(), B.ac, 0);
  }
  Kokkos::deep_copy(DevExeSpace(), B.add.b, 0);
  B.nsw += 1;
  if (cln_verbose > 0 && global_variable::my_rank == 0 && B.nsw % 20 == 0) {
    std::cout << "<rad_vet> ray_book: " << B.nsw << " sweeps, the books' messages "
              << B.tmpi << " s (rank 0, from the first send to the last arrival)"
              << std::endl;
  }
  B.add.on = !vgd_tdnm;   // (an accept's sweep: the closure in use is kept)
  auto cs = cln_s;
  const int f0 = FiSlot(false), kso = indcs.ks, jso = indcs.js;
  par_for("vet_bk_zero", DevExeSpace(), 0, B.add.on ? nmb - 1 : -1, kso, indcs.ke, jso,
          indcs.je, is, indcs.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    cs(m,CLN_JR,k,j,i) = 0.0;
    for (int c = 0; c < CLN_NFI + CLN_NBK; ++c) {cs(m,f0+c,k,j,i) = 0.0;}
  });
  const ScBkGeo geo = BkGeo(this, pmy_pack);
  if (B.alpha != g_vgd_tab_alpha || B.cut != vgd_scut) {
    B.alpha = g_vgd_tab_alpha;
    B.cut = vgd_scut;
    B.oal = -9.0;   // (ray_book_order -1: the lists made again)
    // the donors beyond a wall whose map turns the directions: one stem per direction
    B.nt = vgd_wint ? vgd_m3.nt : 1;
    int nw = 1;
    for (int p = 0; p < 2; ++p) {
      const int nd = T.nd[p][0] + T.nd[p][1];
      RV_REALLOC(B.wx[p], std::max(nd, 1));
      auto wx = B.wx[p];
      auto dp = T.dp[p];
      auto mc = T.mc;
      auto wl = vgd_wall;
      int c = 0;
      Kokkos::parallel_scan("vet_bk_wx", Kokkos::RangePolicy<>(DevExeSpace(), 0, nd),
      KOKKOS_LAMBDA(const int o, int &u, const bool fin) {
        const int64_t x = dp(o);
        const int m = mc(0,(x >> 38) & 0xffff);
        const bool on = (wl(m,(x >> 10) & 0x3fff,(x >> 24) & 0x3fff) != 0);
        if (fin) {wx(o) = on ? u : -1;}
        u += on;
      }, c);
      nw = std::max(nw, c);
      // the donors' global cells (no divisions in the sweep's loop over the entries)
      RV_REALLOC(B.dg[p], std::max(nd, 1));
      auto dg = B.dg[p];
      auto D_ = T.dl[p];
      const ScLG lg_ = vgd_lg;
      const int c2 = nx2 + 2*wb, c3 = nx3 + 2*wb;
      par_for("vet_bk_dg", DevExeSpace(), 0, nd - 1, KOKKOS_LAMBDA(const int o) {
        int dd, l, kk, jj;
        ScShCode(D_(o), n, c3*c2, c2, 0, 0, dd, l, kk, jj);
        const int ml = mc(0,l);
        dg(o) = ScBkPack(lg_.o(ml,0) + jj - wb, lg_.o(ml,1) + kk - wb);
      });
      if (cln_bkgeo & 1) {   // (ray_book_geo 1: the donors' records; ScBkFoot fills the rest)
        if (B.dr[p].extent_int(0) < std::max(nd, 1)) {
          B.dr[p] = Kokkos::View<ScBkDon*, DevMemSpace>("vet_bk_dr", std::max(nd, 1));
        }
        auto dr = B.dr[p];
        par_for("vet_bk_drg", DevExeSpace(), 0, nd - 1, KOKKOS_LAMBDA(const int o) {
          dr(o).g = dg(o) | ((wx(o) >= 0) ? (1 << 29) : 0);
        });
      } else {
        B.dr[p] = Kokkos::View<ScBkDon*, DevMemSpace>();
      }
    }
    RV_REALLOC(B.wh, nw, B.nt);
    RV_REALLOC(B.wp, nw, B.nt);
    RV_REALLOC(B.hq, std::max(T.nd[0][0] + T.nd[0][1], T.nd[1][0] + T.nd[1][1]));
    // the shells' kinds: their radii over the centre's alike
    auto rv = Kokkos::create_mirror_view_and_copy(HostMemSpace(), geo.x1v);
    auto rf = Kokkos::create_mirror_view_and_copy(HostMemSpace(), geo.x1f);
    std::vector<std::array<double, 6>> kd;
    std::vector<int> rep;
    RV_REALLOC(B.vk, n1 + 2*indcs.ng);
    auto vh = Kokkos::create_mirror_view(B.vk);
    for (int i = is + vgd_scut; i <= indcs.ie; ++i) {
      const bool lo = (i == is + vgd_scut), hi = (i == indcs.ie);
      const double r = rv(0,i);
      const std::array<double, 6> a = {lo ? 0.0 : rv(0,i-1)/r, rf(0,i)/r, rf(0,i+1)/r,
                                       hi ? 0.0 : rv(0,i+1)/r, 1.0*lo, 1.0*hi};
      size_t q = 0;
      for (; q < kd.size(); ++q) {
        bool eq = true;
        for (int e = 0; e < 6; ++e) {eq = eq && fabs(a[e] - kd[q][e]) < 1.0e-12;}
        if (eq) {break;}
      }
      if (q == kd.size()) {
        kd.push_back(a);
        rep.push_back(i);
      }
      vh(i) = static_cast<int>(q);
    }
    Kokkos::deep_copy(B.vk, vh);
    const int nk = static_cast<int>(kd.size());
    RV_REALLOC(B.vf, nk, nmb, c3*c2);
    B.vkh.assign(vh.data(), vh.data() + vh.extent(0));
    // the stems' table (when it is not too big): the same numbers for every reader of them
    const int64_t nst = static_cast<int64_t>(nk)*nmb*c3*c2*n;
    if (nst*(sizeof(int) + 5*sizeof(Real)) < (int64_t(1) << 31) && !(cln_bkgeo & 4)) {
      RV_REALLOC(B.sth, nst);
      RV_REALLOC(B.stv, nst, 5);
      auto sth = B.sth;
      auto stv = B.stv;
      auto rp = Kokkos::create_mirror_view_and_copy(DevMemSpace(),
                    Kokkos::View<int*, HostMemSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(
                        rep.data(), rep.size()));
      const int nc_ = c3*c2;
      Kokkos::parallel_for("vet_bk_stt", Kokkos::RangePolicy<>(DevExeSpace(), 0, nst),
      KOKKOS_LAMBDA(const int64_t e) {
        const int d = e % n;
        int64_t r = e/n;
        const int c = r % nc_;
        r /= nc_;
        const int m = r % nmb, q = r/nmb, k = c/c2, j = c % c2;
        Real th, ph;
        geo.Angles(m, k, j, th, ph);
        const ScBkStem g = geo(d, m, th, ph, rp(q), 1.0);
        sth(e) = ScBkPack(g.h2, g.h3) | (ScInward(geo.Mu(d, th, ph)) ? (1 << 29) : 0) |
                 (g.turned ? (1 << 30) : 0);
        stv(e,0) = g.s2, stv(e,1) = g.s3, stv(e,2) = g.len, stv(e,3) = g.ds;
        stv(e,4) = g.top;
      });
    } else {
      B.sth = DvceArray1D<int>();
      B.stv = DvceArray2D<Real>();
    }
    // uniform light in empty shells: its lengths times areas over the cells' volumes
    Kokkos::deep_copy(DevExeSpace(), B.gas, 0.0);
    const SolveArgs x = MakeArgs();
    auto vol = x.vol;
    DvceArray5D<Real> t5("vet_bk_v5", nmb, 2, c3, c2, is + nk);
    ScBkAdd add = B.add;
    add.on = true;
    add.sc = std::ldexp(1.0, 50);
    const ScBkGas gas{B.gas, vgd_dir, false, (cln_bkgeo & 8) != 0};
    auto ar = T.ar;
    auto sh = T.sh;
    const Real w0 = vgd_lg.dx2*vgd_lg.dx3;
    ScBkLists();
    const bool foot = cln_bkfoot, exa = cln_bkex;
    if (foot && cln_bkhy > 0.0) {
      ScFatal("ray_book_foot: not with ray_book_hybrid (the switch shell's donors walk)");
    }
    for (int q = 0; q < nk; ++q) {
      const int i = rep[q];
      for (int p = 0; p < 2; ++p) {
        auto L = vgd_shl[p];
        const bool inw = (p == 0);
        Kokkos::parallel_for("vet_bk_vol", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                                                                 vgd_shn[p]),
        KOKKOS_LAMBDA(const int u) {
          const int t = L(u);
          int d, m, k, j;
          ScShCode(t, n, nkj, nx2, wb, wb, d, m, k, j);
          Real th, ph;
          geo.Angles(m, k, j, th, ph);
          if (ScInward(geo.Mu(d, th, ph)) != inw) {return;}
          const Real ap = geo.dir(d,3)*ar(t + sh(m))/w0;
          const Real dr = (geo.x1f(m,i+1) - geo.x1f(m,i))/geo.x1v(m,i);
          for (int s = -1; s < 2; s += 2) {
            ScBkStem g = geo(d, m, th, ph, i, s);
            if (foot && s < 0) {ScBkFootStem(g);}
            Real a = 1.0, tr;
            if (foot && s > 0 && !g.last) {
              // (ray_book_foot: the upwind half of the downwind reader of this column,
              // ScBkRead; a turned donor's stem besides, ScBkGive)
              const int id = inw ? i - 1 : i + 1;
              ScBkStem r = geo(d, m, th, ph, id, -1.0);
              if (!r.turned) {
                ScBkFootStem(r);
                int kf, jf;
                Real au = 1.0;
                const Real ru = geo.x1v(m,id)/geo.x1v(m,i);
                if (!ScBkExLine(exa, geo, th, ph, d, r, add, gas, true, c2, k, j,
                                m*c3*c2, inw ? 2 : 3, ap*SQR(ru), ru, dr, m*c3*c2, 2, ap,
                                dr, au)) {
                  ScBkWalkUp(add, gas, m*c3*c2, m*c3*c2, c2, k, j, d, r, inw ? 2 : 3,
                             ap*SQR(ru), ru, dr, au, kf, jf);
                }
              }
              if (!g.turned) {continue;}
            }
            if (!(foot && s < 0 && !g.turned &&
                  ScBkExLine(exa, geo, th, ph, d, g, add, gas, false, c2, k, j, m*c3*c2,
                             2, ap, 1.0, dr, m*c3*c2, 2, ap, dr, a))) {
              ScBkWalk(add, gas, m*c3*c2, m*c3*c2, c2, k, j, d, g, 2, (s < 0), ap, dr, a,
                       tr);
            }
          }
        });
      }
      ScBkFold(0, 0, BKS_N, wb);
      auto b = add.b;
      const Real isc = w0/add.sc;
      par_for("vet_bk_vf", DevExeSpace(), 0, nmb - 1, 0, nx3 - 1, 0, nx2 - 1,
      KOKKOS_LAMBDA(const int m, const int k, const int j) {
        const Real r = geo.x1v(m,i);
        const Real v = isc*b((m*c3 + k + wb)*c2 + j + wb,BKS_J)*r*r*
                       (geo.x1f(m,i+1) - geo.x1f(m,i))/vol(m,k+kso,j+jso,i);
        t5(m,0,k+wb,j+wb,is+q) = t5(m,1,k+wb,j+wb,is+q) = v;
      });
      Kokkos::deep_copy(DevExeSpace(), b, 0);
    }
    vgd_cur = DevExeSpace();
    ScHaloCs(t5, is, is + nk - 1);
    auto vf = B.vf;
    Real lo = 1.0, hi = 1.0;
    Kokkos::parallel_reduce("vet_bk_vcp", Kokkos::RangePolicy<>(DevExeSpace(), 0, nk*np),
    KOKKOS_LAMBDA(const int t, Real &a, Real &z) {
      const int c = t % np, q = t/np, m = c/(c3*c2), k = (c/c2) % c3, j = c % c2;
      const Real v = t5(m,0,k,j,is+q);
      vf(q,m,k*c2+j) = v;
      a = fmin(a, v);
      z = fmax(z, v);
    }, Kokkos::Min<Real>(lo), Kokkos::Max<Real>(hi));
    if (!(lo > 0.3 && hi < 3.0)) {
      ScFatal("ray_book: the rays fill " + std::to_string(lo) + " to " +
              std::to_string(hi) + " of a cell's volume");
    }
    static bool said = false;
    if (global_variable::my_rank == 0 && !said) {
      std::cout << "<rad_vet> ray_book: " << nk << " kinds of shells, the rays fill "
                << lo << " to " << hi << " of a cell's volume" << std::endl;
      said = true;
    }
    // the ends (ray_book_vd 1; 2: every kind): each direction's own coverage v_d of a
    // cell (its stems' lengths times areas over the volume, per unit of its weight), and
    // J = sum over the covered directions of w_d <I>_d / W: a stem that ends short (at
    // an end, a turning point) does not weigh its direction's light by its length
    std::vector<int> sel;
    for (int q = 0; q < nk; ++q) {
      if (cln_bkjc == 2 || cln_bkvd == 2 || (cln_bkvd == 1 && (kd[q][4] > 0.5 || kd[q][5] > 0.5))) {
        sel.push_back(q);
      }
    }
    B.ve.assign(n1 + 2*indcs.ng, -1);
    for (int i = is + vgd_scut; i <= indcs.ie; ++i) {
      for (size_t e = 0; e < sel.size(); ++e) {
        if (sel[e] == vh(i)) {B.ve[i] = static_cast<int>(e);}
      }
    }
    // (the control variate takes the coverage of every kind; the books by direction only
    // where ray_book_vd asks)
    {
      RV_REALLOC(B.ved, n1 + 2*indcs.ng);
      auto vdh = Kokkos::create_mirror_view(B.ved);
      for (int i = 0; i < n1 + 2*indcs.ng; ++i) {vdh(i) = 0;}
      for (int i = is + vgd_scut; i <= indcs.ie; ++i) {
        const int q = vh(i);
        const bool on = cln_bkvd == 2 || (cln_bkvd == 1 && (kd[q][4] > 0.5 || kd[q][5] > 0.5));
        if (!on) {B.ve[i] = -1;}
        vdh(i) = on ? 1 : 0;
      }
      Kokkos::deep_copy(B.ved, vdh);
    }
    const int ne = static_cast<int>(sel.size());
    if (cln_bkjc == 2) {RV_REALLOC(B.cov, nk*n, std::max(np, 1));}
    auto cvv = B.cov;
    const bool cvon = (cln_bkjc == 2);
    std::vector<int> selq(sel);
    B.vd.n = n;
    const ScOvRd rdv = BkReader(this);
    // (a raw band beyond the turning walls: its tracks are the owner's mapped directions'
    // (ray_book_vd 2 and ray_book_jc 2 only, for now)
    const bool img = B.wall && (cln_bkvd == 2 || cln_bkjc == 2);
    B.vd.rd = rdv;
    B.vd.img = img;
    B.vd.nc = c3*c2;
    B.vd.c2 = c2;
    B.vd.wb = wb;
    B.vd.nx2 = nx2;
    B.vd.nx3 = nx3;
    B.vd.e = -1;
    if (ne > 0) {
      B.vd.dm = (cln_bkgeo & 2);
      if (B.vd.dm) {
        RV_REALLOC(B.vd.f, ne*n, std::max(np, 1));
      } else {
        RV_REALLOC(B.vd.f, std::max(np, 1), ne*n);
      }
      const bool vdm = B.vd.dm;
      DvceArray5D<Real> td("vet_bk_vd5", nmb, 2, c3, c2, is + n);
      auto fd = B.vd.f;
      for (int e = 0; e < ne; ++e) {
        const int i = rep[sel[e]];
        for (int d0 = 0; d0 < n; d0 += BKS_N) {
          for (int p = 0; p < 2; ++p) {
            auto L = vgd_shl[p];
            const bool inw = (p == 0);
            Kokkos::parallel_for("vet_bk_vold", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                                                                      vgd_shn[p]),
            KOKKOS_LAMBDA(const int u) {
              const int t = L(u);
              int d, m, k, j;
              ScShCode(t, n, nkj, nx2, wb, wb, d, m, k, j);
              Real th, ph;
              geo.Angles(m, k, j, th, ph);
              if (ScInward(geo.Mu(d, th, ph)) != inw) {return;}
              const Real ap = geo.dir(d,3)*ar(t + sh(m))/w0;
              const Real dr = (geo.x1f(m,i+1) - geo.x1f(m,i))/geo.x1v(m,i);
              const ScBkAddSlot ad{add.b, add.sc, d, d0, rdv, img, c3*c2, c2, wb, nx2, nx3};
              for (int s = -1; s < 2; s += 2) {
                ScBkStem g = geo(d, m, th, ph, i, s);
                if (foot && s < 0) {ScBkFootStem(g);}
                Real a = 1.0, tr;
                if (foot && s > 0 && !g.last) {   // (as vet_bk_vol)
                  const int id = inw ? i - 1 : i + 1;
                  ScBkStem r = geo(d, m, th, ph, id, -1.0);
                  if (!r.turned) {
                    ScBkFootStem(r);
                    int kf, jf;
                    Real au = 1.0;
                    const Real ru = geo.x1v(m,id)/geo.x1v(m,i);
                    if (!ScBkExLine(exa, geo, th, ph, d, r, ad, gas, true, c2, k, j,
                                    m*c3*c2, inw ? 2 : 3, ap*SQR(ru), ru, dr, m*c3*c2, 2,
                                    ap, dr, au)) {
                      ScBkWalkUp(ad, gas, m*c3*c2, m*c3*c2, c2, k, j, d, r, inw ? 2 : 3,
                                 ap*SQR(ru), ru, dr, au, kf, jf);
                    }
                  }
                  if (!g.turned) {continue;}
                }
                if (!(foot && s < 0 && !g.turned &&
                      ScBkExLine(exa, geo, th, ph, d, g, ad, gas, false, c2, k, j, m*c3*c2,
                                 2, ap, 1.0, dr, m*c3*c2, 2, ap, dr, a))) {
                  ScBkWalk(ad, gas, m*c3*c2, m*c3*c2, c2, k, j, d, g, 2, (s < 0), ap, dr, a,
                           tr);
                }
              }
            });
          }
          ScBkFold(0, 0, BKS_N, wb);
          auto b = add.b;
          const Real isc = w0/add.sc;
          par_for("vet_bk_vfd", DevExeSpace(), 0, nmb - 1, 0, nx3 - 1, 0, nx2 - 1,
          KOKKOS_LAMBDA(const int m, const int k, const int j) {
            const Real r = geo.x1v(m,i);
            const Real u = isc*r*r*(geo.x1f(m,i+1) - geo.x1f(m,i))/vol(m,k+kso,j+jso,i);
            for (int v = 0; v < BKS_N && d0 + v < n; ++v) {
              td(m,0,k+wb,j+wb,is+d0+v) = td(m,1,k+wb,j+wb,is+d0+v) =
                  u*b((m*c3 + k + wb)*c2 + j + wb,v)/geo.dir(d0+v,3);
            }
          });
          Kokkos::deep_copy(DevExeSpace(), b, 0);
        }
        vgd_cur = DevExeSpace();
        ScHaloCs(td, is, is + n - 1);
        if (cvon) {
          const int qk = selq[e];
          par_for("vet_bk_cov", DevExeSpace(), 0, nmb - 1, 0, c3 - 1, 0, c2 - 1,
          KOKKOS_LAMBDA(const int m, const int k, const int j) {
            for (int d = 0; d < n; ++d) {
              cvv(qk*n + d, m*c3*c2 + k*c2 + j) = td(m,0,k,j,is+d);
            }
          });
        }
        // (a direction that reaches a cell for less than 1e-3 of its volume: not
        // counted; the others' weights made whole)
        par_for("vet_bk_vdf", DevExeSpace(), 0, nmb - 1, 0, c3 - 1, 0, c2 - 1,
        KOKKOS_LAMBDA(const int m, const int k, const int j) {
          Real w = 0.0;
          for (int d = 0; d < n; ++d) {
            if (td(m,0,k,j,is+d) > 1.0e-3) {w += geo.dir(d,3);}
          }
          for (int d = 0; d < n; ++d) {
            const Real v = td(m,0,k,j,is+d);
            // (the booked light carries w_d already: 1/(W v_d) makes it w_d <I>_d / W)
            const Real fv = (v > 1.0e-3 && w > 0.0) ? 1.0/(w*v) : 0.0;
            if (vdm) {
              fd(e*n + d, m*c3*c2 + k*c2 + j) = fv;
            } else {
              fd(m*c3*c2 + k*c2 + j, e*n + d) = fv;
            }
          }
        });
      }
    }
    // the turning walls' shares balanced once (ray_book_wall 1)
    B.kq.assign(n1 + 2*indcs.ng, -1);
    for (int i = is + vgd_scut; i <= indcs.ie; ++i) {B.kq[i] = vh(i);}
    B.bal = B.wall && cln_bkwall == 1;
    if (B.bal) {ScBkBalance(rep, B.kq);}
  }
  ScBkPrep();
  ScBkSwitch();
  // the books' unit: a power of two, the sum of a cell's light far below 2^63
  Real mx = 0.0;
  auto cw = vgd_cs;
  auto iw_ = iw;
  const int icl = is + vgd_scut, ni = indcs.ie - icl + 1;
  Kokkos::parallel_reduce("vet_bk_max", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                                                              nmb*nkj*ni),
  KOKKOS_LAMBDA(const int t, Real &a) {
    const int i = icl + t % ni, j = (t/ni) % nx2, k = (t/(ni*nx2)) % nx3;
    const int m = t/(ni*nkj);
    a = fmax(a, fmax(exp(cw(m,1,k+wb,j+wb,i)), iw_(m,VET_IW_EN,k+kso,j+jso,i)));
  }, Kokkos::Max<Real>(mx));
  mx = std::max({mx, iebath_x1max, VetBathLo()});
  mx = GlobalReduce(mx, true);
  if (!(mx > 0.0) || !std::isfinite(mx)) {mx = 1.0;}
  int e;
  std::frexp(mx, &e);
  B.add.sc = std::ldexp(1.0, 56 - e);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkPrep
//! \brief each sweep (the lists and the band may have changed): the first place of each
//! cell's rays in the shell lists (ScBkGive's teams); the table's donors that take their
//! owner's stem's end as it is (ScBkFoot)

void RadiationVet::ScBkPrep() {
  ScBkSph &B = *vgd_bks;
  ScOverlap &T = *vgd_ov;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, nkj = nx2*nx3, n = vgd_n, wb = vgd_w;
  const int ncl = pmy_pack->nmb_thispack*nkj;
  const ScOvRd rd = BkReader(this);
  const ScBkGeo geo = BkGeo(this, pmy_pack);
  for (int p = 0; p < 2; ++p) {
    if (B.lo[p].extent_int(0) != ncl + 1) {RV_REALLOC(B.lo[p], ncl + 1);}
    auto lo = B.lo[p];
    auto L = vgd_shl[p];
    const int ns = vgd_shn[p];
    par_for("vet_bk_lo", DevExeSpace(), 0, ncl, KOKKOS_LAMBDA(const int c) {
      int a = 0, z = ns;   // (the first code >= c n)
      while (a < z) {
        const int h = (a + z)/2;
        if (L(h) < c*n) {a = h + 1;} else {z = h;}
      }
      lo(c) = a;
    });
    // ray_book_order Td: the list by (direction group, cell, direction in the group); a
    // flag per (cell, direction) at its place in that order, compacted by a scan
    if (cln_bkord > 0) {
      const int td = std::min(cln_bkord, n), nk = ncl*n;
      if (B.plk.extent_int(0) != nk) {RV_REALLOC(B.plk, nk);}
      if (B.pl[p].extent_int(0) != std::max(ns, 1)) {RV_REALLOC(B.pl[p], std::max(ns, 1));}
      auto fk = B.plk;
      auto pl = B.pl[p];
      Kokkos::deep_copy(DevExeSpace(), fk, -1);
      // (the last group may hold fewer directions: w)
      par_for("vet_bk_okey", DevExeSpace(), 0, ns - 1, KOKKOS_LAMBDA(const int u) {
        const int t = L(u), d = t % n, c = t/n, g = d/td, w = Kokkos::min(td, n - g*td);
        fk(g*ncl*td + c*w + d - g*td) = t;
      });
      int cnt = 0;
      Kokkos::parallel_scan("vet_bk_ord", Kokkos::RangePolicy<>(DevExeSpace(), 0, nk),
      KOKKOS_LAMBDA(const int e, int &u, const bool fin) {
        const int t = fk(e);
        if (fin && t >= 0) {pl(u) = t;}
        u += (t >= 0);
      }, cnt);
      if (cnt != ns) {ScFatal("ray_book_order: the ordered list lost rays");}
    }
    if (cln_bkord < 0) {ScBkOrder(p);}
    const int n0 = T.nd[p][0], nd = n0 + T.nd[p][1];
    if (B.ft[p].extent_int(0) < std::max(nd, 1)) {
      RV_REALLOC(B.ft[p], std::max(nd, 1));
      RV_REALLOC(B.fc[p], std::max(nd, 1));
    }
    auto ft = B.ft[p], fc = B.fc[p];
    auto dp = T.dp[p];
    auto mc = T.mc;
    auto wx = B.wx[p];
    // (turned donors on this rank: -2 - their place among the turned, the light kept by
    // the inward pass's ScBkGive)
    const bool kt = (p == 1);
    if (kt) {
      if (B.rv.extent_int(0) != ncl*n) {RV_REALLOC(B.rv, ncl*n);}
      Kokkos::deep_copy(DevExeSpace(), B.rv, kBkNone);
    }
    auto rv = B.rv;
    // (a ray may be the donor of several blocks' readers: its place is its first donor's)
    if (kt) {
      Kokkos::parallel_for("vet_bk_rv", Kokkos::RangePolicy<>(DevExeSpace(), n0, nd),
      KOKKOS_LAMBDA(const int c) {
        const int64_t x = dp(c);
        const int d = x & 0x3ff, k = (x >> 10) & 0x3fff, j = (x >> 24) & 0x3fff;
        const int m = mc(0,(x >> 38) & 0xffff);
        const ScOvAt a = rd.bd(m, k, j);
        if (wx(c) >= 0 || a.sent) {return;}
        Real th, ph;
        geo.Angles(a.b, a.k, a.j, th, ph);
        if (!ScInward(geo.Mu(d, th, ph))) {return;}
        Kokkos::atomic_min(&rv(((a.b*nx3 + a.k - wb)*nx2 + a.j - wb)*n + d), c - n0);
      });
    }
    int cnt = 0;
    Kokkos::parallel_scan("vet_bk_ft", Kokkos::RangePolicy<>(DevExeSpace(), 0, nd),
    KOKKOS_LAMBDA(const int c, int &u, const bool fin) {
      const int64_t x = dp(c);
      const int d = x & 0x3ff, k = (x >> 10) & 0x3fff, j = (x >> 24) & 0x3fff;
      const int m = mc(0,(x >> 38) & 0xffff);
      const ScOvAt a = rd.bd(m, k, j);
      bool tu = (c >= n0) && kt;
      const bool own = (wx(c) < 0) && !a.sent;
      if (tu && own) {   // (its ray must have been swept inward there)
        Real th, ph;
        geo.Angles(a.b, a.k, a.j, th, ph);
        tu = ScInward(geo.Mu(d, th, ph));
      }
      const int te = ((a.b*nx3 + a.k - wb)*nx2 + a.j - wb)*n + d;
      if (fin) {
        ft(c) = (own && c < n0) ? te : ((own && tu) ? (-2 - rv(te)) : -1);
        if (!own || (c >= n0 && !tu)) {fc(u) = c;}
      }
      u += (!own || (c >= n0 && !tu));
    }, cnt);
    B.fn[p] = cnt;
    if (kt) {
      const int n1t = indcs.nx1 + 2*indcs.ng, nt1 = std::max(nd - n0, 1);
      if (B.tsi.extent_int(0) != n1t || B.tsi.extent_int(1) != nt1) {
        RV_REALLOC(B.tsi, n1t, nt1);
        RV_REALLOC(B.tst, n1t, nt1);
        RV_REALLOC(B.tsh, n1t, nt1);
      }
      B.tsn = nd - n0;
    } else if (p == 1) {
      B.tsn = 0;
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkOrder
//! \brief ray_book_order -1: pass p's list, per kind of shell, by the work of each ray in
//! ScBkGive (its stem's cells, turned) and ScBkRead | First (its stem's cells, its overlap
//! entries, turned), then by direction, then by cell, so that a warp's rays take the same
//! branches and loops.  Made when the set of directions or the list changes.  Prints the
//! warps' efficiency (the rays' work over 32 x the warp's most) of the lists' order, of
//! direction-major and of this order

void RadiationVet::ScBkOrder(const int p) {
  ScBkSph &B = *vgd_bks;
  ScOverlap &T = *vgd_ov;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, nkj = nx2*nx3, n = vgd_n, wb = vgd_w;
  const int c2 = nx2 + 2*wb, nc = (nx3 + 2*wb)*c2, nmb_ = pmy_pack->nmb_thispack;
  const int ncl = nmb_*nkj, ns = vgd_shn[p], is = indcs.is, ie = indcs.ie;
  const int nk = B.vf.extent_int(0);
  if (B.oal == vgd_shl_alpha && B.ons[0] == vgd_shn[0] && B.ons[1] == vgd_shn[1] &&
      static_cast<int>(B.og.size()) == 2*nk) {return;}
  B.oal = -9.0;   // (made again: both passes)
  if (p == 0) {B.og.assign(2*nk, DvceArray1D<int>()); B.orl.assign(2*nk, DvceArray1D<int>());}
  auto L = vgd_shl[p];
  const bool inw = (p == 0);
  const ScBkGeo geo = BkGeo(this, pmy_pack);
  const bool tab = B.sth.extent_int(0) > 0;
  auto sth = B.sth;
  auto stv = B.stv;
  const ScOvK ov = T.Get(p);
  DvceArray1D<int> wg("vet_bk_owg", ncl*n), wr("vet_bk_owr", ncl*n);
  DvceArray1D<int64_t> kg("vet_bk_okg", std::max(ns, 1)), kr("vet_bk_okr", std::max(ns, 1));
  // (direction-major, for the print: the list's flags at (d, cell), compacted)
  DvceArray1D<int> dm("vet_bk_odm", std::max(ns, 1)), fk("vet_bk_ofk", ncl*n);
  Kokkos::deep_copy(DevExeSpace(), fk, -1);
  par_for("vet_bk_odk", DevExeSpace(), 0, ns - 1, KOKKOS_LAMBDA(const int u) {
    const int t = L(u);
    fk((t % n)*ncl + t/n) = t;
  });
  Kokkos::parallel_scan("vet_bk_odm", Kokkos::RangePolicy<>(DevExeSpace(), 0, ncl*n),
  KOKKOS_LAMBDA(const int e, int &u, const bool fin) {
    const int t = fk(e);
    if (fin && t >= 0) {dm(u) = t;}
    u += (t >= 0);
  });
  // warp efficiency of order X for work W
  auto eff = [&](const DvceArray1D<int> &X, const DvceArray1D<int> &W) -> double {
    double a = 0.0, z = 0.0;
    const int nw = (ns + 31)/32;
    Kokkos::parallel_reduce("vet_bk_oeff", Kokkos::RangePolicy<>(DevExeSpace(), 0, nw),
    KOKKOS_LAMBDA(const int w, double &s, double &m) {
      int mx = 0, sm = 0;
      for (int l = 32*w; l < Kokkos::min(32*w + 32, ns); ++l) {
        const int v = W(X(l));
        mx = Kokkos::max(mx, v);
        sm += v;
      }
      s += sm;
      m += 32.0*mx;
    }, a, z);
    return (z > 0.0) ? a/z : 1.0;
  };
  for (int q = 0; q < nk; ++q) {
    int rq = -1;   // (the kind's first shell)
    for (int i = is + vgd_scut; i <= ie; ++i) {
      if (B.vkh[i] == q) {rq = i; break;}
    }
    if (rq < 0) {rq = is + vgd_scut;}
    // (does pass p read a table in shell rq?  its first shell does not)
    const bool rd = inw ? (rq < ie) : (rq > is + vgd_scut);
    Kokkos::parallel_for("vet_bk_owk", Kokkos::RangePolicy<>(DevExeSpace(), 0, ns),
    KOKKOS_LAMBDA(const int u) {
      const int t = L(u);
      int d, m, k, j;
      ScShCode(t, n, nkj, nx2, wb, wb, d, m, k, j);
      Real th, ph;
      geo.Angles(m, k, j, th, ph);
      const bool on = (ScInward(geo.Mu(d, th, ph)) == inw);
      int cg = 0, cr = 0, xg = 0, xr = 0;
      if (on) {
        ScBkStem g;
        if (tab) {
          bool in;
          g = ScBkTab(sth, stv, ((q*nmb_ + m)*nc + k*c2 + j)*n + d, in);
        } else {
          g = geo(d, m, th, ph, rq, 1.0);
        }
        const int ng = Kokkos::min(abs(g.h2) + abs(g.h3), 60);
        cg = 1 + 2*ng + g.turned;
        xg = ng + 1;
        const ScBkStem r = geo(d, m, th, ph, rq, -1.0);
        const int nr = Kokkos::min(abs(r.h2) + abs(r.h3), 60);
        int ne = 0;
        if (rd) {
          for (int z = 0; z < ((ov.cf(m,rq,1) != 0.0) ? 2 : 1); ++z) {
            const int c = t + ov.na(m,rq,z);
            ne += ov.st(c+1) - ov.st(c);
          }
        }
        ne = Kokkos::min(ne, 255);
        cr = 1 + (nr*256 + ne)*2 + r.turned;
        xr = nr + 1 + ne;
      }
      wg(t) = xg;
      wr(t) = xr;
      // (out of the pass: last, they return at once)
      const int64_t big = int64_t(1) << 16;   // (> every class)
      kg(u) = ((on ? cg : big)*n + d)*int64_t(ncl) + t/n;
      kr(u) = ((on ? cr : big)*n + d)*int64_t(ncl) + t/n;
    });
    Kokkos::sort(DevExeSpace(), kg);
    Kokkos::sort(DevExeSpace(), kr);
    DvceArray1D<int> lg("vet_bk_og", std::max(ns, 1)), lr("vet_bk_orl", std::max(ns, 1));
    par_for("vet_bk_odc", DevExeSpace(), 0, ns - 1, KOKKOS_LAMBDA(const int u) {
      const int64_t a = kg(u), b = kr(u);
      lg(u) = static_cast<int>(a % ncl)*n + static_cast<int>((a/ncl) % n);
      lr(u) = static_cast<int>(b % ncl)*n + static_cast<int>((b/ncl) % n);
    });
    B.og[2*q + p] = lg;
    B.orl[2*q + p] = lr;
    const double e0 = eff(L, wg), e1 = eff(dm, wg), e2 = eff(lg, wg);
    const double r0 = eff(L, wr), r1 = eff(dm, wr), r2 = eff(lr, wr);
    if (global_variable::my_rank == 0) {
      std::cout << "<rad_vet> ray_book_order -1: kind " << q << " (shell " << rq - is
                << ") pass " << p << ": warp efficiency, list | direction-major | by work: "
                << "Give " << e0 << " | " << e1 << " | " << e2 << "; Read " << r0 << " | "
                << r1 << " | " << r2 << std::endl;
    }
  }
  B.ons[p] = ns;
  if (p == 1) {B.oal = vgd_shl_alpha;}
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkSwitch
//! \brief ray_book_hybrid: the switch shell ib.  Per shell the least radial optical depth
//! of its cells, chi dr (all ranks); ib = one above the highest shell whose least depth
//! is >= tau (every column of it opaque across r), today's sweep at and below it.  Off:
//! ib = the cut's shell (all shells booked)

void RadiationVet::ScBkSwitch() {
  ScBkSph &B = *vgd_bks;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, n1t = indcs.nx1 + 2*indcs.ng;
  B.ib = is + vgd_scut;
  vgd_bkib = B.ib;
  if (!(cln_bkhy > 0.0)) {return;}
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, nkj = nx2*nx3, wb = vgd_w;
  const int nmb = pmy_pack->nmb_thispack, ni = ie - is + 1;
  if (B.tmin.extent_int(0) != n1t) {RV_REALLOC(B.tmin, n1t);}
  auto tm = B.tmin;
  Kokkos::deep_copy(DevExeSpace(), tm, 1.0e300);
  // (the cells' chi from the step's opacities, TraceRays' iw KT: the band arrays hold only
  // the shells in work)
  auto iw_ = iw;
  auto x1f = pmy_pack->pcoord->xx1f;
  const int kso = indcs.ks, jso = indcs.js;
  (void) wb;
  Kokkos::parallel_for("vet_bk_tmin", Kokkos::RangePolicy<>(DevExeSpace(), 0, nmb*nkj*ni),
  KOKKOS_LAMBDA(const int t) {
    const int i = is + t % ni, j = (t/ni) % nx2, k = (t/(ni*nx2)) % nx3, m = t/(ni*nkj);
    Kokkos::atomic_min(&tm(i), iw_(m,VET_IW_KT,k+kso,j+jso,i)*(x1f(m,i+1) - x1f(m,i)));
  });
  auto th = Kokkos::create_mirror_view_and_copy(HostMemSpace(), tm);
  std::vector<double> v(n1t);
  for (int i = 0; i < n1t; ++i) {v[i] = th(i);}
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, v.data(), n1t, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
#endif
  int top = is + vgd_scut - 1;   // (the highest shell opaque in every column)
  for (int i = is + vgd_scut; i <= ie; ++i) {
    if (v[i] >= cln_bkhy) {top = i;}
  }
  // (no shell opaque in every column: books everywhere)
  B.ib = (top < is + vgd_scut) ? is + vgd_scut : std::min(top + 1, ie);
  vgd_bkib = B.ib;
  static int said = 0;
  static int iblast = -1;
  if (global_variable::my_rank == 0 && B.ib != iblast && said > 0 && cln_verbose > 0) {
    std::cout << "<rad_vet> ray_book_hybrid: switch shell " << B.ib - is << std::endl;
  }
  iblast = B.ib;
  if (global_variable::my_rank == 0 && (said < 1 || cln_verbose > 1)) {
    std::cout << "<rad_vet> ray_book_hybrid: books in shells " << B.ib - is << " .. " << ie - is
              << " (tau " << cln_bkhy << "); least chi dr by shell:";
    for (int i = is + vgd_scut; i <= ie; ++i) {
      if ((i - is) % 4 == 0 || std::abs(i - B.ib) < 3) {
        std::cout << " " << i - is << ":" << v[i];
      }
    }
    std::cout << std::endl;
    said += 1;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkShell
//! \brief shell i's gas with its band; its books empty (pl >= 0: into plane pl, as
//! ray_book_local's x1 ghost shells, plane 2)

void RadiationVet::ScBkShell(const int i, const int pl) {
  ScBkSph &B = *vgd_bks;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int wb = vgd_w, nmb = pmy_pack->nmb_thispack, is = indcs.is, ie = indcs.ie;
  const int c2 = indcs.nx2 + 2*wb, nc = (indcs.nx3 + 2*wb)*c2;
  const int o = ((pl >= 0) ? pl : i % 2)*nmb*nc;
  auto g = B.gas;
  auto b = B.add.b;
  auto cv = vgd_cs;
  auto vf = B.vf;
  auto vk = B.vk;
  auto xf = vgd_x1f;
  auto x1f = pmy_pack->pcoord->xx1f;
  auto x1v = pmy_pack->pcoord->x1v;
  const bool dop = ScDop(), sl = cln_rslope, gfm = (cln_bkgeo & 8);
  const ScBkIx ix = ScBkIxOf(B, c2, nc/c2);
  Kokkos::parallel_for("vet_bk_gas", ScLight(vgd_cur, 0, nmb*nc),
  KOKKOS_LAMBDA(const int c) {
    const int m = c/nc;
    int k, j;
    ix.KJ(c % nc, k, j);
    // (ray_book_geo 8: field-major, the fields np apart)
    Real *gp = gfm ? &g(0,o+c) : &g(o+c,0);
    const int64_t gs = gfm ? static_cast<int64_t>(g.extent(1)) : 1;
    const Real ch = exp(cv(m,0,k,j,i)), s0 = exp(cv(m,1,k,j,i));
    const Real h0 = ch*(x1f(m,i+1) - x1f(m,i));
    gp[(0)*gs] = ch*x1v(m,i)/vf(vk(i),m,ix(k, j));   // (per radius, as the stems)
    gp[(1)*gs] = s0;
    // (the mesh's ends: a block's own end only where it is the mesh's, xf; several
    // MeshBlocks along x1 read the x1 ghost shells' gas beyond the others)
    const int ql = (xf(m) & 1) ? is : is - 2, qh = (xf(m) & 2) ? ie : ie + 2;
    for (int e = 0; e < 2; ++e) {
      const int q = i - 1 + 2*e, u = 2*i - q;
      Real sf = s0;
      if (sl && q >= ql && q <= qh) {
        const Real hn = exp(cv(m,0,k,j,q))*(x1f(m,q+1) - x1f(m,q));
        sf = ScCellFaceS(s0, exp(cv(m,1,k,j,q)), h0, hn,
                         ScOwnD0(cv, x1f, xf(m), 1, m, k, j, i, u, is, ie, s0));
      } else if (sl && u >= ql && u <= qh) {   // (the mesh's end: the other side's step)
        sf = fmax(1.5*s0 - 0.5*exp(cv(m,1,k,j,u)), 0.0);
      }
      gp[(2+e)*gs] = sf;
    }
    for (int e = 0; dop && e < 3; ++e) {gp[(4+e)*gs] = cv(m,2+e,k,j,i);}
    gp[(7)*gs] = dop ? ScBetaS(gp[(4)*gs], gp[(5)*gs], gp[(6)*gs]) : 1.0;
    for (int v = 0; v < BKS_N; ++v) {b(o+c,v) = 0;}
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkGive
//! \brief this pass's light of shell i from the cells' centres to the end of its stems

void RadiationVet::ScBkGive(const bool inw, const int i) {
  ScBkSph &B = *vgd_bks;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, nkj = nx2*nx3, n = vgd_n, wb = vgd_w;
  const int c2 = nx2 + 2*wb, nc = (nx3 + 2*wb)*c2, o = (i % 2)*pmy_pack->nmb_thispack*nc;
  const int p = inw ? 0 : 1, face = inw ? 2 : 3;
  // (hybrid: the switch shell's inward light leaves through its low face here, as at the cut)
  const bool last = inw ? (i == B.ib) : (i == indcs.ie);
  const int cut = indcs.is + vgd_scut;
  auto L = (cln_bkord > 0) ? B.pl[p] : (cln_bkord < 0) ? B.og[2*B.vkh[i] + p] :
           vgd_shl[p];   // (ray_book_order)
  auto vi_ = vgd_i;
  auto ar = vgd_ov->ar;
  auto sh = vgd_ov->sh;
  auto ip = B.ip, tr_ = B.tr;
  auto hs = B.hs;
  const ScBkGeo geo = BkGeo(this, pmy_pack);
  const ScBkGas gas{B.gas, vgd_dir, ScDop(), (cln_bkgeo & 8) != 0};
  const ScBkAdd add = B.add;
  ScBkVd vd = B.vd;
  vd.e = B.ve.empty() ? -1 : B.ve[i];
  const Real iw0 = 1.0/(vgd_lg.dx2*vgd_lg.dx3);
  const bool led = B.wall && !last && !B.bal;
  auto ac = B.ac;
  const int l = i - indcs.is;
  const bool tab = B.sth.extent_int(0) > 0;
  const int qk = B.vkh[i], nmb_ = pmy_pack->nmb_thispack;
  auto sth = B.sth;
  auto stv = B.stv;
  // the inward light of turned donors' rays at their stem's end, kept for the outward
  // pass's ScBkFoot (the same numbers its walk would give)
  const bool keep = inw && B.tsn > 0;
  auto rv = B.rv;
  auto tsi = B.tsi, tst = B.tst;
  auto tsh = B.tsh;
  const bool foot = cln_bkfoot;
  BkFor("vet_bk_give", vgd_cur, vgd_shn[p],
  KOKKOS_LAMBDA(const int u) {
    const int t = L(u);
    int d, m, k, j;
    ScShCode(t, n, nkj, nx2, wb, wb, d, m, k, j);
    Real tr;
    ScBkStem q;
    if (tab) {
      bool in;
      q = ScBkTab(sth, stv, ((qk*nmb_ + m)*nc + k*c2 + j)*n + d, in);
      if (in != inw) {return;}
    } else {
      Real th, ph;
      geo.Angles(m, k, j, th, ph);
      if (ScInward(geo.Mu(d, th, ph)) != inw) {return;}
      q = geo(d, m, th, ph, i, 1.0);
    }
    const Real ap = geo.dir(d,3)*ar(t + sh(m))*iw0;
    const Real dr = (geo.x1f(m,i+1) - geo.x1f(m,i))/geo.x1v(m,i);
    Real a = vi_(m,d,k,j,i);
    if (foot && !last && !q.turned) {
      // (ray_book_foot: the readers walk this half of their lines; the donor gives its
      // centre's light, there)
      q.h2 = q.h3 = 0;
      tr = 1.0;
    } else {
      ScBkWalk(add, gas, o + m*nc, o + m*nc, c2, k, j, d, q, face, false, ap, dr, a, tr, vd,
               m*nc);
    }
    ip(t) = a;
    tr_(t) = tr;
    hs(t) = ScBkPack(q.h2, q.h3);
    if (keep && rv(t) != kBkNone) {
      tsi(i,rv(t)) = a, tst(i,rv(t)) = tr, tsh(i,rv(t)) = hs(t);
    }
    if (led && geo.NearWall(geo.lg.o(m,0) + j - wb, geo.lg.o(m,1) + k - wb, wb)) {
      Kokkos::atomic_add(&ac(t/n,l), static_cast<int64_t>(ap*a*add.sc));
    }
    // out through the last face.  Else the light ends its stem here and the readers
    // take it on (ScBkRead): what they take, less what it gave, is the light that the
    // remap and a wall's map make here (BKS_S); outward light crosses into the next
    // shell by what they take
    // (hybrid: the switch shell's turned light is read in the outward pass as above the
    // cut; at the cut ScBkFirst reads it)
    const int ce = o + m*nc + (k + q.h3)*c2 + j + q.h2;
    if (last && !q.turned) {
      add(ce, BKS_X1 + (inw ? 0 : 1), ap*a);
    } else if (!last || (inw && i > cut)) {
      add(ce, BKS_S, -ap*a);
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkBalance
//! \brief walls that turn the directions: the shares that a reader takes of its donors
//! (the table's areas, through the wall's map for donors beyond it) balanced once, on the
//! geometry alone: a factor r per reader and v per donor's ray, so that each reader's
//! shares add up to 1 (uniform light stays uniform) and each donor's ray is taken whole by
//! its readers (no light made or lost at the wall: E = J holds).  Sinkhorn's alternating
//! scaling; 1 away from the walls, where the table is whole both ways.  The donors' sums
//! in the books' integers and the factors through the band's exchange: the same on every
//! layout.  Turned light keeps its shares

void RadiationVet::ScBkBalance(const std::vector<int> &rep, const std::vector<int> &kind) {
  (void)kind;
  ScBkSph &B = *vgd_bks;
  ScOverlap &T = *vgd_ov;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, nkj = nx2*nx3, n = vgd_n, wb = vgd_w;
  const int nmb = pmy_pack->nmb_thispack, is = indcs.is, ie = indcs.ie;
  const int c2 = nx2 + 2*wb, c3 = nx3 + 2*wb, nc = c3*c2, np = nmb*nc, ntot = nmb*nkj*n;
  const int nk = static_cast<int>(rep.size());
  RV_REALLOC(B.sr, 2*nk, ntot);
  RV_REALLOC(B.sv, 2*nk*n, np);
  Kokkos::deep_copy(DevExeSpace(), B.sr, 1.0);
  Kokkos::deep_copy(DevExeSpace(), B.sv, 1.0);
  auto sr = B.sr, sv = B.sv;
  const ScOvRd rd = BkReader(this);
  const ScBkGeo geo = BkGeo(this, pmy_pack);
  auto ar = T.ar;
  auto sh = T.sh;
  auto mc = T.mc;
  const Real iw0 = 1.0/(vgd_lg.dx2*vgd_lg.dx3);
  ScBkAdd add = B.add;
  add.on = true;
  add.sc = std::ldexp(1.0, 50);
  auto b = add.b;
  const Real isc = 1.0/add.sc;
  DvceArray5D<Real> td("vet_bk_bal5", nmb, 2, c3, c2, is + n);
  double res[2] = {0.0, 0.0};
  constexpr int K = 60;
  for (int q = 0; q < nk; ++q) {
    for (int p = 0; p < 2; ++p) {
      const bool inw = (p == 0);
      const int i = rep[q], iu = inw ? i + 1 : i - 1;
      // (a pass's first shell reads no table)
      if (iu < is + vgd_scut || iu > ie || (inw && i == ie) ||
          (!inw && i == is + vgd_scut)) {continue;}
      const int qp = 2*q + p, n0 = T.nd[p][0];
      const ScOvK ov = T.Get(p);
      auto dp = T.dp[p];
      auto wx = B.wx[p];
      auto L = vgd_shl[p];
      const int nl = vgd_shn[p];
      for (int it = 0; it < K; ++it) {
        // the donors' rays: what their readers take, r x share x area, by direction
        Kokkos::deep_copy(DevExeSpace(), td, 0.0);
        for (int e0 = 0; e0 < n; e0 += BKS_N) {
          Kokkos::parallel_for("vet_bk_balc", Kokkos::RangePolicy<>(DevExeSpace(), 0, nl),
          KOKKOS_LAMBDA(const int u) {
            const int t = L(u);
            int d, m, k, j;
            ScShCode(t, n, nkj, nx2, wb, wb, d, m, k, j);
            Real th, ph;
            geo.Angles(m, k, j, th, ph);
            if (ScInward(geo.Mu(d, th, ph)) != inw) {return;}
            const Real ru = SQR(geo.x1v(m,i)/geo.x1v(m,iu));
            const Real ap = geo.dir(d,3)*ar(t + sh(m))*iw0*ru*sr(qp,t);
            for (int z = 0; z < ((ov.cf(m,i,1) != 0.0) ? 2 : 1); ++z) {
              const int c = t + ov.na(m,i,z);
              const Real cf = ov.cf(m,i,z);
              for (int e = ov.st(c); e < ov.st(c+1); ++e) {
                const int o = ov.of(e);
                if (o >= n0) {continue;}
                const Real x = cf*ov.w(e,0);
                const int64_t w64 = dp(o);
                const int kk = (w64 >> 10) & 0x3fff, jj = (w64 >> 24) & 0x3fff;
                const int mo = mc(0,(w64 >> 38) & 0xffff), cb = mo*nc + kk*c2 + jj;
                if (wx(o) < 0) {
                  if (d >= e0 && d < e0 + BKS_N) {add(cb, d - e0, ap*x);}
                } else {
                  rd.Reads(mo, d, kk, jj, [&](const ScOvAt &, const int ee, const Real y,
                                              const Real f) {
                    if (ee >= e0 && ee < e0 + BKS_N) {add(cb, ee - e0, ap*x*y*f);}
                  });
                }
              }
            }
          });
          ScBkFold(0, 0, BKS_N, wb);
          par_for("vet_bk_balt", DevExeSpace(), 0, nmb - 1, 0, nx3 - 1, 0, nx2 - 1,
          KOKKOS_LAMBDA(const int m, const int k, const int j) {
            for (int v = 0; v < BKS_N && e0 + v < n; ++v) {
              td(m,0,k+wb,j+wb,is+e0+v) = isc*b(m*nc + (k + wb)*c2 + j + wb,v);
            }
          });
          Kokkos::deep_copy(DevExeSpace(), b, 0);
        }
        // v: each donor's ray over what its readers take (its rays that reach the face;
        // none taken: 1)
        const int ld = vgd_shn[p];
        Kokkos::parallel_for("vet_bk_balv", Kokkos::RangePolicy<>(DevExeSpace(), 0, ld),
        KOKKOS_LAMBDA(const int u) {
          const int t = L(u);
          int d, m, k, j;
          ScShCode(t, n, nkj, nx2, wb, wb, d, m, k, j);
          const Real tk = td(m,0,k,j,is+d);
          Real val = 1.0;
          Real th, ph;
          geo.Angles(m, k, j, th, ph);
          if (ScInward(geo.Mu(d, th, ph)) == inw && tk > 0.0) {
            const ScBkStem g = geo(d, m, th, ph, iu, 1.0);
            if (!g.turned) {val = geo.dir(d,3)*ar(t + sh(m))*iw0/tk;}
          }
          td(m,1,k,j,is+d) = val;
        });
        // (to the band: the owners' factors cell by cell)
        par_for("vet_bk_balw", DevExeSpace(), 0, nmb - 1, 0, nx3 - 1, 0, nx2 - 1,
        KOKKOS_LAMBDA(const int m, const int k, const int j) {
          for (int d = 0; d < n; ++d) {
            td(m,0,k+wb,j+wb,is+d) = td(m,1,k+wb,j+wb,is+d);
          }
        });
        Kokkos::fence();
        vgd_cur = DevExeSpace();
        ScHaloCs(td, is, is + n - 1);
        Real dv = 0.0;
        Kokkos::parallel_reduce("vet_bk_balb", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                                                                     np*n),
        KOKKOS_LAMBDA(const int c, Real &a) {
          const int cb = c/n, d = c % n, m = cb/nc, k = (cb % nc)/c2, j = cb % c2;
          const Real v = td(m,0,k,j,is+d);
          a = fmax(a, fabs(v/sv(qp*n + d, cb) - 1.0));
          sv(qp*n + d, cb) = v;
        }, Kokkos::Max<Real>(dv));
        // r: each reader's shares, with the donors' factors, add up to 1
        Real dr = 0.0;
        Kokkos::parallel_reduce("vet_bk_balr", Kokkos::RangePolicy<>(DevExeSpace(), 0, nl),
        KOKKOS_LAMBDA(const int u, Real &a) {
          const int t = L(u);
          int d, m, k, j;
          ScShCode(t, n, nkj, nx2, wb, wb, d, m, k, j);
          Real th, ph;
          geo.Angles(m, k, j, th, ph);
          if (ScInward(geo.Mu(d, th, ph)) != inw) {return;}
          Real sum = 0.0, all = 0.0;
          for (int z = 0; z < ((ov.cf(m,i,1) != 0.0) ? 2 : 1); ++z) {
            const int c = t + ov.na(m,i,z);
            const Real cf = ov.cf(m,i,z);
            for (int e = ov.st(c); e < ov.st(c+1); ++e) {
              const int o = ov.of(e);
              const Real x = cf*ov.w(e,0);
              all += x;
              if (o >= n0) {continue;}
              const int64_t w64 = dp(o);
              const int kk = (w64 >> 10) & 0x3fff, jj = (w64 >> 24) & 0x3fff;
              const int mo = mc(0,(w64 >> 38) & 0xffff), cb = mo*nc + kk*c2 + jj;
              if (wx(o) < 0) {
                sum += x*sv(qp*n + d, cb);
              } else {
                rd.Reads(mo, d, kk, jj, [&](const ScOvAt &, const int ee, const Real y,
                                            const Real f) {
                  sum += x*y*f*sv(qp*n + ee, cb);
                });
              }
            }
          }
          // (turned light keeps its share: the rest of the row made whole)
          Real tu = 0.0;
          for (int z = 0; z < ((ov.cf(m,i,1) != 0.0) ? 2 : 1); ++z) {
            const int c = t + ov.na(m,i,z);
            const Real cf = ov.cf(m,i,z);
            for (int e = ov.st(c); e < ov.st(c+1); ++e) {
              if (ov.of(e) >= n0) {tu += cf*ov.w(e,0);}
            }
          }
          (void)all;
          const Real r = (sum > 0.0) ? (1.0 - tu)/sum : 1.0;
          a = fmax(a, fabs(r/sr(qp,t) - 1.0));
          sr(qp,t) = r;
        }, Kokkos::Max<Real>(dr));
        res[0] = dv;
        res[1] = dr;
        if (dv < 1.0e-13 && dr < 1.0e-13) {break;}
      }
      if (global_variable::my_rank == 0) {
        std::cout << "<rad_vet> ray_book: wall shares balanced, kind " << q << " pass "
                  << p << ": last change of the donors' factors " << res[0]
                  << ", of the readers' " << res[1] << std::endl;
      }
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkFoot
//! \brief the light of the table's donors at the end of their stems for the readers of
//! shell i from shell iu, with the limited slopes of the centres' light (ScOvFoot)

void RadiationVet::ScBkFoot(const bool inw, const int i, const int iu) {
  ScBkSph &B = *vgd_bks;
  ScOverlap &T = *vgd_ov;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, nkj = nx2*nx3, n = vgd_n, wb = vgd_w;
  const int c2 = nx2 + 2*wb, nc = (nx3 + 2*wb)*c2, np = pmy_pack->nmb_thispack*nc;
  const int p = inw ? 0 : 1, n0 = T.nd[p][0], nt = B.nt;
  auto q_ = T.q;
  auto dp_ = T.dp[p];
  auto mc_ = T.mc;
  auto wx = B.wx[p];
  auto ip = B.ip, tr_ = B.tr;
  auto hs = B.hs, hq = B.hq;
  auto wh = B.wh;
  auto wp = B.wp;
  const ScOvRd rd = BkReader(this);
  const ScBkGeo geo = BkGeo(this, pmy_pack);
  const ScBkGas gas{B.gas, vgd_dir, ScDop(), (cln_bkgeo & 8) != 0};
  const ScBkAdd none{B.add.b, 0.0, false};
  const bool tab = B.sth.extent_int(0) > 0;
  const int qi = B.vkh[i], qu = B.vkh[iu], nmb_ = pmy_pack->nmb_thispack;
  auto sth = B.sth;
  auto stv = B.stv;
  auto tsi = B.tsi, tst = B.tst;
  auto tsh = B.tsh;
  auto ft = B.ft[p], fc = B.fc[p];
  const bool bal = B.bal;
  auto sv = B.sv;
  const int qp = bal ? 2*B.kq[i] + p : 0;
  auto dr = B.dr[p];   // (ray_book_geo 1: the donors' records too)
  const bool drn = (cln_bkgeo & 1);
  {
    // the donors that take the owner's stem's end as it is: a light kernel of their own,
    // the others' walks (ScBkWalk, wall maps) after it
    Kokkos::parallel_for("vet_bk_foot", ScLight(vgd_cur, 0, n0 + T.nd[p][1]),
    KOKKOS_LAMBDA(const int c) {
      const int te = ft(c);
      if (te == -1) {return;}
      const int64_t x = dp_(c);
      const int d = x & 0x3ff, k = (x >> 10) & 0x3fff, j = (x >> 24) & 0x3fff;
      const int m = mc_(0,(x >> 38) & 0xffff);
      const bool sl = ((x >> 60) & 1);
      const int s = (te >= 0) ? iu : i;   // (turned: the inward light of shell i)
      Real v[5];
      for (int f = 0; f < (sl ? 5 : 1); ++f) {
        v[f] = rd(m, d, k + ((f == 1) ? -1 : (f == 2)), j + ((f == 3) ? -1 : (f == 4)), s);
      }
      Real s2, s3;
      if (sl) {ScOvOneSide(v, (x >> 54) & 0xf);}
      ScOvSlope(v, sl, s2, s3);
      Real tm, vs = 1.0;
      if (te >= 0) {
        // (the wall's balanced shares: the donor's factor on its light and slopes)
        if (bal) {vs = sv(qp*n + d, m*nc + k*c2 + j);}
        q_(c,0) = ip(te);
        q_(c,0) *= vs;
        tm = tr_(te);
        hq(c) = hs(te);
      } else {
        const int z = -2 - te;
        q_(c,0) = tsi(i,z);
        tm = tst(i,z);
        hq(c) = tsh(i,z);
      }
      q_(c,1) = vs*tm*s2;
      q_(c,2) = vs*tm*s3;
      if (drn) {
        dr(c).q0 = q_(c,0), dr(c).q1 = q_(c,1), dr(c).q2 = q_(c,2);
        dr(c).h = hq(c);
      }
    });
  }
  const bool foot = cln_bkfoot;
  Kokkos::parallel_for("vet_bk_foot_x", ScLight(vgd_cur, 0, B.fn[p]),
  KOKKOS_LAMBDA(const int u) {
    const int c = fc(u);
    const int64_t x = dp_(c);
    const int d = x & 0x3ff, k = (x >> 10) & 0x3fff, j = (x >> 24) & 0x3fff;
    const int m = mc_(0,(x >> 38) & 0xffff);
    const bool turn = (c >= n0);   // (inward light of the readers' own shell)
    const int s = turn ? i : iu, o = (s % 2)*np, face = (inw || turn) ? 2 : 3;
    const bool sl = ((x >> 60) & 1);
    Real v[5];   // the cell, k -+ 1, j -+ 1
    for (int f = 0; f < (sl ? 5 : 1); ++f) {
      v[f] = rd(m, d, k + ((f == 1) ? -1 : (f == 2)), j + ((f == 3) ? -1 : (f == 4)), s);
    }
    Real s2, s3;
    if (sl) {ScOvOneSide(v, (x >> 54) & 0xf);}
    ScOvSlope(v, sl, s2, s3);
    // the light of direction e at (a), val of it here: at its stem's end, its factor
    auto end = [&](const ScOvAt &a, const int e, Real val, Real &tr) -> int {
      const int b = a.sent ? m : a.b, kb = a.sent ? k : a.k, jb = a.sent ? j : a.j;
      ScBkStem q;
      bool in;
      if (tab) {
        q = ScBkTab(sth, stv, (((turn ? qi : qu)*nmb_ + b)*nc + kb*c2 + jb)*n + e, in);
      } else {
        Real th, ph;
        geo.Angles(b, kb, jb, th, ph);
        in = ScInward(geo.Mu(e, th, ph));
        if (in == (inw || turn)) {q = geo(e, b, th, ph, s, 1.0);}
      }
      if (in != (inw || turn)) {   // (not in this pass there)
        tr = 1.0;
        return ScBkPack(0, 0);
      }
      // (ray_book_foot: the centre's light, as ScBkGive keeps it; a turned reader's donor
      // too, when the donor's own stem does not turn: its owner keeps the centre's light)
      if (foot && !q.last && !q.turned) {
        tr = 1.0;
        q_(c,0) += val;
        return ScBkPack(0, 0) | (1 << 30);
      }
      ScBkWalk(none, gas, o + b*nc, 0, c2, kb, jb, e, q, face, false, 0.0, 1.0, val, tr);
      q_(c,0) += val;
      return ScBkPack(q.h2, q.h3) | (1 << 30);
    };
    q_(c,0) = 0.0;
    Real tm = 0.0, vb = 0.0, yb = 0.0;   // (vb, yb: the wall's balanced shares)
    const int w = wx(c);
    if (w < 0) {
      const ScOvAt a = rd.bd(m, k, j);
      if (!a.sent && !turn) {
        const int t = ((a.b*nx3 + a.k - wb)*nx2 + a.j - wb)*n + d;
        q_(c,0) = ip(t);
        tm = tr_(t);
        hq(c) = hs(t);
      } else {
        hq(c) = end(a, d, v[0], tm) & ~(1 << 30);
      }
    } else {   // beyond a wall: each direction that the map takes, by its own way
      hq(c) = ScBkPack(0, 0);
      Real sum = 0.0;
      int z = 0;
      rd.Reads(m, d, k, j, [&](const ScOvAt &a, const int e, const Real y, const Real f) {
        const Real val = y*(rd.vi(a.b,e,a.k,a.j,s)*f), was = q_(c,0);
        Real tr = 1.0;
        int h = ScBkPack(0, 0);
        if (y != 0.0 && z < nt) {
          // (the walk is not linear in the light: its own light first, then the share)
          const Real f0 = y*f;
          Real one = rd.vi(a.b,e,a.k,a.j,s);
          Real q0 = q_(c,0), got = one;
          if (!a.sent && !turn) {   // (an image on this rank: its owner's own walk)
            Real th, ph;
            geo.Angles(a.b, a.k, a.j, th, ph);
            if (ScInward(geo.Mu(e, th, ph)) == inw) {
              const int te = ((a.b*nx3 + a.k - wb)*nx2 + a.j - wb)*n + e;
              got = ip(te);
              tr = tr_(te);
              h = hs(te);
            }
          } else {
            q_(c,0) = 0.0;
            h = end(a, e, one, tr);
            if ((h >> 30) & 1) {got = q_(c,0);}
            h &= ~(1 << 30);
          }
          if (bal) {   // (the wall's balanced shares: the owner's ray's factor)
            const Real vv = sv(qp*n + e, m*nc + k*c2 + j);
            got *= vv;
            vb += y*f*vv;
            yb += y*f;
          }
          q_(c,0) = q0 + f0*got;
        }
        if (z < nt) {
          wh(w,z) = h;
          wp(w,z) = q_(c,0) - was;
        }
        tm += tr*val;
        sum += val;
        ++z;
      });
      tm = (sum > 0.0) ? fmin(tm/sum, 1.0) : 1.0;
      for (int e = 0; e < nt; ++e) {
        if (e >= z) {wh(w,e) = ScBkPack(0, 0);}
        wp(w,e) = (e < z && q_(c,0) > 0.0) ? wp(w,e)/q_(c,0) : ((e == 0 && z == 0) ||
                  (e == 0 && !(q_(c,0) > 0.0)) ? 1.0 : 0.0);
      }
    }
    // (the wall's balanced shares: a donor's factor on its slopes too; beyond a wall the
    // mean of its owners')
    Real vs = 1.0;
    if (bal && !turn) {
      if (w < 0) {
        vs = sv(qp*n + d, m*nc + k*c2 + j);
        q_(c,0) *= vs;
      } else {
        vs = (yb > 0.0) ? vb/yb : 1.0;
      }
    }
    q_(c,1) = vs*tm*s2;
    q_(c,2) = vs*tm*s3;
    if (drn) {
      dr(c).q0 = q_(c,0), dr(c).q1 = q_(c,1), dr(c).q2 = q_(c,2);
      dr(c).h = hq(c);
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkRead
//! \brief the rays of this pass in shell i: their share of the donors' light (shell iu;
//! turned rays: inward light of shell i), the rest of the way on the face, their stem to
//! the centre, the time step.  The rest of the way lies in the upper of the two shells in
//! both passes, half of it along either axis first, so that a ray and its reverse cross
//! the same faces and mirror images stay so

void RadiationVet::ScBkRead(const bool inw, const int i, const int iu) {
  ScBkSph &B = *vgd_bks;
  ScOverlap &T = *vgd_ov;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, nkj = nx2*nx3, n = vgd_n, wb = vgd_w;
  const int c2 = nx2 + 2*wb, c3 = nx3 + 2*wb, nc = c3*c2;
  const int np = pmy_pack->nmb_thispack*nc, p = inw ? 0 : 1, n0 = T.nd[p][0], nt = B.nt;
  const int oi = (i % 2)*np, ou = (iu % 2)*np, face = inw ? 3 : 2;
  auto L = (cln_bkord > 0) ? B.pl[p] : (cln_bkord < 0) ? B.orl[2*B.vkh[i] + p] :
           vgd_shl[p];   // (ray_book_order)
  auto vi_ = vgd_i;
  auto ar = T.ar;
  auto sh = T.sh;
  auto mc_ = T.mc;
  auto dg = B.dg[p];
  auto wx = B.wx[p];
  auto hq = B.hq;
  auto wh = B.wh;
  auto wp = B.wp;
  auto drc = B.dr[p];   // (ray_book_geo 1: a donor's numbers in one line)
  const bool drn = (cln_bkgeo & 1);
  const ScLG lg_ = vgd_lg;
  const ScOvK ov = T.Get(p);
  const ScTdK tdk = ScTd();
  const ScBkGeo geo = BkGeo(this, pmy_pack);
  const ScBkGas gas{B.gas, vgd_dir, ScDop(), (cln_bkgeo & 8) != 0};
  const ScBkAdd add = B.add;
  ScBkVd vd = B.vd;
  vd.e = B.ve.empty() ? -1 : B.ve[i];
  ScBkAdd led = B.add;   // (the walls' ledger: the light depends on it)
  led.on = B.wall && !B.bal;
  const bool fwo = B.wall && !inw && !B.bal;
  const bool bal = B.bal;
  auto sr = B.sr;
  const int qp = bal ? 2*B.kq[i] + p : 0;
  auto fw = B.fw;
  const Real iw0 = 1.0/(vgd_lg.dx2*vgd_lg.dx3);
  // (ray_book_foot: the upwind half of each reader's line walked here, in shell iu)
  const bool foot = cln_bkfoot, exa = cln_bkex, fsr = cln_bkfsrc, nt_ = cln_bknet;
  ScBkVd vdu = B.vd;
  vdu.e = B.ve.empty() ? -1 : B.ve[iu];
  BkFor("vet_bk_read", vgd_cur, vgd_shn[p],
  KOKKOS_LAMBDA(const int u) {
    const int t = L(u);
    int d, m, k, j;
    ScShCode(t, n, nkj, nx2, wb, wb, d, m, k, j);
    Real th, ph, tr;
    geo.Angles(m, k, j, th, ph);
    if (ScInward(geo.Mu(d, th, ph)) != inw) {return;}
    ScBkStem q = geo(d, m, th, ph, i, -1.0);
    if (foot) {ScBkFootStem(q);}
    const Real ap = geo.dir(d,3)*ar(t + sh(m))*iw0;
    const Real dr = (geo.x1f(m,i+1) - geo.x1f(m,i))/geo.x1v(m,i);
    const Real fu = SQR(geo.x1v(m,i)/geo.x1v(m,iu));   // (the books of shell iu's unit)
    const bool fw_ = foot && !q.turned;
    // (ray_book_exact: the line's own crossings, its face's and foot's cells)
    ScBkCross X;
    X.n = -1;
    const Real tfx = (q.ds > 0.0) ? fmin(fmax(q.len/q.ds, 0.0), 1.0) : 1.0;
    if (fw_ && exa) {
      ScBkCrossings(th, ph, geo.lg.dx2, geo.lg.dx3, -q.ds*geo.dir(d,0), -q.ds*geo.dir(d,1),
                    -q.ds*geo.dir(d,2), 1.0, X);
    }
    const bool xl = fw_ && exa && (X.n >= 0);
    if (xl) {
      q.h2 = q.h3 = 0;
      for (int c = 0; c < X.n && X.t[c] < tfx; ++c) {
        const int g = ((X.up >> c) & 1) ? 1 : -1;
        if ((X.ax >> c) & 1) {q.h3 += g;} else {q.h2 += g;}
      }
    }
    const int kb = k + q.h3, jb = j + q.h2;   // (where the light comes in)
    const int kb_ = kb, jb_ = jb;
    // the shares' rest of the way, all into the reader's plane z (ray_book_foot: the
    // upwind shell's, to the foot's cell kf, jf)
    int kf = kb, jf = jb;
    if (xl) {
      kf = k + X.o3, jf = j + X.o2;
    } else if (fw_) {
      const int n2 = static_cast<int>(floor(fabs(q.s2) + 0.5));
      const int n3 = static_cast<int>(floor(fabs(q.s3) + 0.5));
      kf = k + ((q.s3 < 0.0) ? -n3 : n3), jf = j + ((q.s2 < 0.0) ? -n2 : n2);
    }
    // from cell (k0, j0) to (kb, jb), half along either axis first where both differ (one
    // share at a time: on a GPU a reader's sum over its shares spills to local memory)
    // (ray_book_net: the line's crossings in the upwind shell, from the foot: the cell
    // the light leaves, the side (2 x3 + toward higher); ded, what the shares' ways take
    // back across the same side the other way: the side books the net once)
    constexpr int kNt = 8;
    int nu = 0, pk[kNt], pj[kNt], pa[kNt];
    Real ded[kNt];
    const bool nw = nt_ && xl;
    if (nw) {
      int nf = 0;
      while (nf < X.n && X.t[nf] < tfx) {++nf;}
      int kk = kf, jj = jf;
      for (int c = X.n - 1; c >= nf && nu < kNt; --c, ++nu) {
        const int g = ((X.up >> c) & 1) ? -1 : 1;
        const bool x3 = (X.ax >> c) & 1;
        pk[nu] = kk, pj[nu] = jj, pa[nu] = 2*x3 + (g > 0);
        ded[nu] = 0.0;
        if (x3) {kk += g;} else {jj += g;}
      }
    }
    // (a share's step out of cell (ka, ja) toward (kb2, jb2) on side v: false when the
    // line crosses the same side the other way, its amount then kept off the line's)
    auto net = [&](const int ka, const int ja, const int kb2, const int jb2, const int x3,
                   const Real h) -> bool {
      const int v = 2*x3 + ((kb2 - ka) + (jb2 - ja) < 0);
      for (int u = 0; u < nu; ++u) {
        if (pk[u] == kb2 && pj[u] == jb2 && pa[u] == v) {ded[u] += h; return false;}
      }
      return true;
    };
    auto rest = [&](const int k0, const int j0, const Real y, const bool tn) {
      const bool up_ = fw_ && !tn;
      const int zr = up_ ? (ou + m*nc) : ((inw ? ou : oi) + m*nc);
      const int kb = up_ ? kf : kb_, jb = up_ ? jf : jb_;
      const int dk = kb - k0, dj = jb - j0, gk = (dk > 0) ? 1 : -1, gj = (dj > 0) ? 1 : -1;
      const Real h = (dk != 0 && dj != 0) ? 0.5*y : y;
      const bool nn = nw && up_;
      for (int a = 0; a < 2; ++a) {
        const int kf = a ? kb : k0, jf = a ? j0 : jb;
        if (dj != 0 && (a == 0 || dk != 0)) {
          for (int q = j0; q != jb; q += gj) {
            if (!nn || net(kf, q, kf, q + gj, 0, h)) {
              add(zr + kf*c2 + q, BKS_X2 + (gj > 0), h);
            }
          }
        }
        if (dk != 0 && (a == 0 || dj != 0)) {
          for (int q = k0; q != kb; q += gk) {
            if (!nn || net(q, jf, q + gk, jf, 1, h)) {
              add(zr + q*c2 + jf, BKS_X3 + (gk > 0), h);
            }
          }
        }
      }
    };
    Real a = 0.0, up = 0.0, at = 0.0;   // (at: the turned shares)
    Real wsa = 0.0, wst = 0.0;   // (ray_book_foot: the shares' weights, all and turned)
    const int K0 = geo.lg.o(m,1) - wb, J0 = geo.lg.o(m,0) - wb;
    for (int z = 0; z < ((ov.cf(m,i,1) != 0.0) ? 2 : 1); ++z) {
      const int c = t + ov.na(m,i,z);
      const Real cf = ov.cf(m,i,z);
      const int e1 = ov.Ld(ov.st(c+1));
      for (int e = ov.Ld(ov.st(c)); e < e1; ++e) {
        const int o = ov.Ld(ov.of(e));
        ScBkDon dn;
        if (drn) {
          dn = drc(o);
        } else {
          dn.q0 = ov.q(o,0), dn.q1 = ov.q(o,1), dn.q2 = ov.q(o,2);
        }
        Real y = ov.Ld(ov.w(e,0))*dn.q0;
        y += ov.Ld(ov.w(e,1))*dn.q1 + ov.Ld(ov.w(e,2))*dn.q2;
        y *= cf;
        if (bal && o < n0) {y *= sr(qp,t);}   // (the wall's balanced shares)
        const bool turn = (o >= n0);
        if (fw_) {
          const Real w0 = ov.Ld(ov.w(e,0))*cf*((bal && o < n0) ? sr(qp,t) : 1.0);
          wsa += w0;
          if (turn) {wst += w0;}
        }
        if (!add.on && !led.on) {
          a += y;
          if (turn) {at += y;}
          continue;
        }
        const int g = drn ? (dn.g & ((1 << 28) - 1)) : dg(o), Jd = ScBkH2(g),
                  Kd = ScBkH3(g);
        const int kk = Kd - K0, jj = Jd - J0;
        const bool near = geo.NearWall(Jd, Kd, wb);
        const Real y0 = y;
        if (fwo && !turn && near && geo.Beyond(m, kk, jj)) {y *= fw(m*nc + kk*c2 + jj);}
        a += y;
        if (!turn) {up += y;} else {at += y;}
        if (near && (turn || inw)) {
          led((turn ? oi : ou) + m*nc + kk*c2 + jj, BKS_O, ap*y*(turn ? 1.0 : fu));
        }
        if (!add.on) {continue;}
        const int w = drn ? (((dn.g >> 29) & 1) ? wx(o) : -1) : wx(o);
        for (int b = 0; b < ((w < 0) ? 1 : nt); ++b) {
          const int h = (w < 0) ? (drn ? dn.h : hq(o)) : wh(w,b);
          const Real s = ap*((w < 0) ? 1.0 : wp(w,b));
          if (s*y0 == 0.0 && s*y == 0.0) {continue;}
          const int ke = kk + ScBkH3(h), je = jj + ScBkH2(h);
          // (the rest of the way in the upper shell: the reader's outward, the donors'
          // inward)
          // (ray_book_foot_source: no way from the donor to the foot; the share is taken at
          // the foot's cell, as the remap's source there)
          const bool fs_ = fsr && fw_ && !turn;
          if (fw_ && !turn) {
            if (!fs_ && (ke != kf || je != jf)) {rest(ke, je, s*y*fu, turn);}
          } else if (ke != kb || je != jb) {
            rest(ke, je, s*y*((turn || !inw) ? 1.0 : fu), turn);
          }
          // (what it took of the ray, at the ray's stem's end, ScBkGive: inward and
          // outward light in the shell before, turned light in its own; outward light
          // crosses into this shell there)
          add((turn ? oi : ou) + m*nc + (fs_ ? kf*c2 + jf : ke*c2 + je), BKS_S,
              s*y*(turn ? 1.0 : fu));
          if (!inw && !turn && !fw_) {add(ou + m*nc + ke*c2 + je, BKS_X1 + 1, s*y*fu);}
        }
      }
    }
    if (fw_) {
      // the upwind half of the reader's own line: from the foot through the upwind
      // shell's cells to the face, then across it at (kb, jb)
      // (light that the share's slopes take below 0, made up to 0: booked as the remap's,
      // at the foot)
      Real au = a - at;
      if (!(au >= 0.0)) {add(ou + m*nc + kf*c2 + jf, BKS_S, -ap*fu*au);}
      au = ScPos(au);
      // (a reader some of whose shares turn: its line through the upwind shell carries
      // the light of the whole ray, the unturned shares' light over their weight, so the
      // shell's emission is not counted again for the turned share; what the line brings
      // beyond its share at the face is the remap's, booked at the foot and the face)
      const Real gw = (wst > 0.0 && wsa > wst) ? (wsa - wst)/wsa : 1.0;
      const Real a0 = au;
      au /= gw;
      if (gw < 1.0) {add(ou + m*nc + kf*c2 + jf, BKS_S, ap*fu*(au - a0));}
      int kf2, jf2;
      const Real ru = geo.x1v(m,iu);
      if (xl) {
        Real tq;
        ScBkLine(add, add, gas, X, tfx, true, false, c2, k, j, d, q, ou + m*nc, ou + m*nc,
                 inw ? 2 : 3, ap*fu, geo.x1v(m,i)/ru, (geo.x1f(m,iu+1) - geo.x1f(m,iu))/ru,
                 vdu, m*nc, oi + m*nc, oi + m*nc, face, ap, dr, vd, m*nc, au, tq, kf2, jf2,
                 nw ? ded : nullptr, nu);
      } else {
        ScBkWalkUp(add, gas, ou + m*nc, ou + m*nc, c2, k, j, d, q, inw ? 2 : 3, ap*fu,
                   geo.x1v(m,i)/ru, (geo.x1f(m,iu+1) - geo.x1f(m,iu))/ru, au, kf2, jf2,
                   vdu, m*nc);
      }
      add(ou + m*nc + kb*c2 + jb, BKS_X1 + (inw ? 0 : 1), ap*au*fu);
      if (gw < 1.0) {add(oi + m*nc + kb*c2 + jb, BKS_S, -ap*(1.0 - gw)*au);}
      a = gw*au + at;
    }
    a = ScPos(a);
    // inward light crosses down at the reader's stem's start
    if (inw && !fw_) {add(ou + m*nc + kb*c2 + jb, BKS_X1, ap*up*fu);}
    if (xl) {
      int k2, j2;
      ScBkLine(add, add, gas, X, tfx, false, true, c2, k, j, d, q, ou + m*nc, ou + m*nc,
               inw ? 2 : 3, ap*fu, 1.0, 1.0, vdu, m*nc, oi + m*nc, oi + m*nc, face, ap, dr,
               vd, m*nc, a, tr, k2, j2);
    } else {
      ScBkWalk(add, gas, oi + m*nc, oi + m*nc, c2, k, j, d, q, face, true, ap, dr, a, tr, vd,
               m*nc);
    }
    Real ch0, s0, sf;
    gas(oi + m*nc + k*c2 + j, d, face, ch0, s0, sf);
    vi_(m,d,k,j,i) = tdk.Step(a, ch0/geo.x1v(m,i), q.ds*geo.x1v(m,i), s0, m, d, k, j, i);
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkFirst
//! \brief a pass's first shell (after the general kernel): the books of the half segments
//! from the mesh's (the cut's) face, with the light that the kernel's value at the centre
//! means there; the top's inflow itself

void RadiationVet::ScBkFirst(const bool inw, const int i) {
  ScBkSph &B = *vgd_bks;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, nkj = nx2*nx3, n = vgd_n, wb = vgd_w;
  const int c2 = nx2 + 2*wb, nc = (nx3 + 2*wb)*c2, o = (i % 2)*pmy_pack->nmb_thispack*nc;
  const int p = inw ? 0 : 1, face = inw ? 3 : 2;
  const bool top = inw && ibc_x1max != VET_IBC_REFLECT;
  const Real itop = ((ibc_x1max == VET_IBC_MARSHAK) ? iebath_x1max : 0.0);
  const bool emi = !inw && VetBcEmit() && ibc_x1min != VET_IBC_REFLECT;
  const Real iemit = VetBathLo();
  auto L = (cln_bkord > 0) ? B.pl[p] : (cln_bkord < 0) ? B.orl[2*B.vkh[i] + p] :
           vgd_shl[p];   // (ray_book_order)
  auto vi_ = vgd_i;
  auto ar = vgd_ov->ar;
  auto sh = vgd_ov->sh;
  const ScBkGeo geo = BkGeo(this, pmy_pack);
  const ScBkGas gas{B.gas, vgd_dir, ScDop(), (cln_bkgeo & 8) != 0};
  const ScBkAdd add = B.add;
  ScBkVd vd = B.vd;
  vd.e = B.ve.empty() ? -1 : B.ve[i];
  const ScTdK tdk = ScTd();
  const Real iw0 = 1.0/(vgd_lg.dx2*vgd_lg.dx3);
  const bool foot = cln_bkfoot, exa = cln_bkex;
  Kokkos::parallel_for("vet_bk_first", ScLight(vgd_cur, 0, vgd_shn[p]),
  KOKKOS_LAMBDA(const int u) {
    const int t = L(u);
    int d, m, k, j;
    ScShCode(t, n, nkj, nx2, wb, wb, d, m, k, j);
    Real th, ph, tr;
    geo.Angles(m, k, j, th, ph);
    if (ScInward(geo.Mu(d, th, ph)) != inw) {return;}
    ScBkStem q = geo(d, m, th, ph, i, -1.0);
    if (foot) {ScBkFootStem(q);}
    // (ray_book_exact: the line's own crossings to the mesh's face)
    ScBkCross X;
    X.n = -1;
    if (foot && exa && !q.turned && q.ds > 0.0) {
      ScBkCrossings(th, ph, geo.lg.dx2, geo.lg.dx3, -q.ds*geo.dir(d,0), -q.ds*geo.dir(d,1),
                    -q.ds*geo.dir(d,2), 1.0, X);
    }
    const bool xl = (X.n >= 0);
    if (xl) {q.h2 = X.o2, q.h3 = X.o3;}
    const Real ap = geo.dir(d,3)*ar(t + sh(m))*iw0;
    const Real dr = (geo.x1f(m,i+1) - geo.x1f(m,i))/geo.x1v(m,i);
    Real ch0, s0, sf, a = itop;
    if (!top) {
      gas(o + m*nc + k*c2 + j, d, face, ch0, s0, sf);
      // (an inner end that shines: its own light on every ray that starts on it; else
      // the centre's light back to the face or the turning point: I - S kept where the
      // half chord is thick, I itself where it is thin)
      const Real g = -expm1(-ch0*q.len);
      a = (emi && iemit >= 0.0 && !q.turned) ? iemit :
          fmax(vi_(m,d,k,j,i) + g*(sf - s0), 0.0);
    }
    // (a bath's ray: its weight through the end's face, where its stem starts)
    if (top || (emi && iemit >= 0.0 && !q.turned)) {
      add(o + m*nc + (k + q.h3)*c2 + j + q.h2, BKS_I, ap);
    }
    if (xl) {
      int k2, j2;
      ScBkLine(add, add, gas, X, 1.0, false, true, c2, k, j, d, q, o + m*nc, o + m*nc, face,
               ap, 1.0, 1.0, vd, m*nc, o + m*nc, o + m*nc, face, ap, dr, vd, m*nc, a, tr, k2,
               j2);
    } else {
      ScBkWalk(add, gas, o + m*nc, o + m*nc, c2, k, j, d, q, face, true, ap, dr, a, tr, vd,
               m*nc);
    }
    gas(o + m*nc + k*c2 + j, d, face, ch0, s0, sf);
    vi_(m,d,k,j,i) = top ? tdk.Step(a, ch0/geo.x1v(m,i), q.ds*geo.x1v(m,i), s0, m, d, k, j,
                                    i) : a;
  });
}

//----------------------------------------------------------------------------------------
//! \fn int RadiationVet::ScBkDepth
//! \brief how deep into the band the books of shell i reach: no deeper than the reads of
//! the shells around it (vgd_wsi, vgd_wso)

int RadiationVet::ScBkDepth(const int i) {
  // (ray_book_local: a walk goes where no read does, the last shells' light out through
  // the mesh's face, the top's inflow: the whole band)
  if (vgd_bkloc) {return vgd_w;}
  int d = 0;
  for (int q = i - 1; q <= i + 1; ++q) {
    if (q >= 0 && q < static_cast<int>(vgd_wsi.size())) {
      d = std::max(d, std::max(vgd_wsi[q], vgd_wso[q]));
    }
  }
  return std::min(d + 1, vgd_w);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkLists
//! \brief several ranks: which band cells go to which rank, and what comes

void RadiationVet::ScBkLists() {
  ScBkSph &B = *vgd_bks;
  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, wb = vgd_w, nmb = pmy_pack->nmb_thispack;
  const int c2 = nx2 + 2*wb, c3 = nx3 + 2*wb, np = nmb*c3*c2;
  const int N2 = pm->mesh_indcs.nx2, N3 = pm->mesh_indcs.nx3;
  const ScBkIx ix = ScBkIxOf(B, c2, c3);
  if (!B.bad.is_allocated()) {B.bad = Kokkos::View<int, DevMemSpace>("vet_bk_bad");}
  Kokkos::deep_copy(B.bad, 0);
  RV_REALLOC(B.li, np);
  Kokkos::deep_copy(B.li, -1);
  B.pr.clear();
  B.sd.clear();
  B.rd.clear();
  B.so.assign(1, 0);
  B.ro.assign(1, 0);
#if MPI_PARALLEL_ENABLED
  const int nr = global_variable::nranks;
  if (nr == 1) {return;}
  auto own = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_own);
  auto lih = Kokkos::create_mirror_view(B.li);
  Kokkos::deep_copy(lih, -1);
  // (by x1 row too: several MeshBlocks along x1, a band cell's owner is the block of the
  // reader's own row)
  const int nb2 = N2/nx2, nb3 = N3/nx3, nb1 = std::max(vgd_nb1, 1);
  std::vector<int> gid(nb1*nb3*nb2, -1);
  for (int g = 0; g < pm->nmb_total; ++g) {
    const auto &q = pm->lloc_eachmb[g];
    gid[(static_cast<int>(q.lx1)*nb3 + q.lx3)*nb2 + q.lx2] = g;
  }
  std::vector<std::vector<int>> cs(nr), ad(nr), dp(nr);   // (own address, the owner's, depth)
  for (int m = 0; m < nmb; ++m) {
    for (int k = wb - wb; k < wb + nx3 + wb; ++k) {
      for (int j = wb - wb; j < wb + nx2 + wb; ++j) {
        if (k >= wb && k < wb + nx3 && j >= wb && j < wb + nx2) {continue;}
        if (own(m,k,j,0) >= 0) {continue;}
        // (a layered mesh: the row's own lateral grid, N2/f x N3/f cells, f = LayF)
        const int lx1 = (nb1 > 1) ? static_cast<int>(pm->lloc_eachmb[pmy_pack->gids + m].lx1) : 0;
        const int f = pm->LayF(lx1), N2r = N2/f, N3r = pm->three_d ? N3/f : N3;
        const int J = ((vgd_lg.oh(m,0) + j - wb) % N2r + N2r) % N2r;
        const int K = ((vgd_lg.oh(m,1) + k - wb) % N3r + N3r) % N3r;
        const int g = gid[(lx1*nb3 + K/nx3)*nb2 + J/nx2];
        if (g < 0) {ScFatal("ScBkLists: a band cell without an owner");}
        const int r = pm->rank_eachmb[g];
        const int dep = std::max(std::max(wb - k, k - (wb + nx3 - 1)),
                                 std::max(wb - j, j - (wb + nx2 - 1)));
        dp[r].push_back(dep);
        cs[r].push_back(m*c3*c2 + ix(k, j));
        ad[r].push_back((g - pm->gids_eachrank[r])*c3*c2 +
                        ix(wb + K % nx3, wb + J % nx2));
      }
    }
  }
  // (each partner's cells by their depth in my band, so that a shell sends only what its
  // reads reach: the first sn(p, d) of them)
  std::vector<int> nd(nr*(wb + 1), 0), nvd(nr*(wb + 1), 0);
  for (int r = 0; r < nr; ++r) {
    std::vector<int> ix(cs[r].size());
    for (size_t q = 0; q < ix.size(); ++q) {ix[q] = static_cast<int>(q);}
    std::stable_sort(ix.begin(), ix.end(), [&](int a, int b) {return dp[r][a] < dp[r][b];});
    std::vector<int> c2v, a2v;
    for (int q : ix) {c2v.push_back(cs[r][q]); a2v.push_back(ad[r][q]); ++nd[r*(wb + 1) + dp[r][q]];}
    cs[r] = c2v;
    ad[r] = a2v;
    for (int d = 1; d <= wb; ++d) {nd[r*(wb + 1) + d] += nd[r*(wb + 1) + d - 1];}
  }
  MPI_Alltoall(nd.data(), wb + 1, MPI_INT, nvd.data(), wb + 1, MPI_INT, MPI_COMM_WORLD);
  std::vector<int> ns(nr), nv(nr);
  for (int r = 0; r < nr; ++r) {ns[r] = static_cast<int>(cs[r].size());}
  MPI_Alltoall(ns.data(), 1, MPI_INT, nv.data(), 1, MPI_INT, MPI_COMM_WORLD);
  for (int r = 0; r < nr; ++r) {
    if (ns[r] == 0 && nv[r] == 0) {continue;}
    B.pr.push_back(r);
    B.so.push_back(B.so.back() + ns[r]);
    B.ro.push_back(B.ro.back() + nv[r]);
    B.sd.insert(B.sd.end(), nd.begin() + r*(wb + 1), nd.begin() + (r + 1)*(wb + 1));
    B.rd.insert(B.rd.end(), nvd.begin() + r*(wb + 1), nvd.begin() + (r + 1)*(wb + 1));
  }
  const int npr = static_cast<int>(B.pr.size());
  RV_REALLOC(B.ls, std::max(B.so.back(), 1));
  RV_REALLOC(B.lr, std::max(B.ro.back(), 1));
  RV_REALLOC(B.sb, std::max(B.so.back(), 1)*BKS_N);
  RV_REALLOC(B.rb, std::max(B.ro.back(), 1)*BKS_N);
  RV_REALLOC(B.sf, std::max(B.ro.back(), 1));
  RV_REALLOC(B.rf, std::max(B.so.back(), 1));
  auto lsh = Kokkos::create_mirror_view(B.ls);
  auto lrh = Kokkos::create_mirror_view(B.lr);
  std::vector<MPI_Request> rq;
  for (int p = 0; p < npr; ++p) {
    const int r = B.pr[p];
    for (int q = 0; q < ns[r]; ++q) {
      lsh(B.so[p] + q) = cs[r][q];
      lih(cs[r][q]) = B.so[p] + q;
    }
    rq.emplace_back();
    MPI_Irecv(lrh.data() + B.ro[p], nv[r], MPI_INT, r, 7131, MPI_COMM_WORLD, &rq.back());
    rq.emplace_back();
    MPI_Isend(ad[r].data(), ns[r], MPI_INT, r, 7131, MPI_COMM_WORLD, &rq.back());
  }
  MPI_Waitall(static_cast<int>(rq.size()), rq.data(), MPI_STATUSES_IGNORE);
  Kokkos::deep_copy(B.ls, lsh);
  Kokkos::deep_copy(B.lr, lrh);
  B.rov = DvceArray1D<int>("vet_bk_rov", npr + 1);
  auto rvh = Kokkos::create_mirror_view(B.rov);
  for (int p = 0; p <= npr; ++p) {rvh(p) = B.ro[p];}
  Kokkos::deep_copy(B.rov, rvh);
  Kokkos::deep_copy(B.li, lih);
  // (depth, partner) the end of what comes from it, partner npr: 0 (ScBkFoldEnd)
  RV_REALLOC(B.lmd, (wb + 1)*(npr + 1));
  auto lmh = Kokkos::create_mirror_view(B.lmd);
  for (int dd = 0; dd <= wb; ++dd) {
    for (int p = 0; p < npr; ++p) {lmh(dd*(npr + 1) + p) = B.ro[p] + B.rd[p*(wb + 1) + dd];}
    lmh(dd*(npr + 1) + npr) = 0;
  }
  Kokkos::deep_copy(B.lmd, lmh);
#endif
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkFold
//! \brief the band's books v0 .. v1 - 1 of the shell in slot s to the cells they belong to

void RadiationVet::ScBkFold(const int s, const int v0, const int v1, const int dep) {
  ScBkFoldPost(s, v0, v1, dep);
  ScBkFoldEnd();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkFoldPost
//! \brief ScBkFold's kernels: the band's books on this rank, the pack of the others'

void RadiationVet::ScBkFoldPost(const int s, const int v0, const int v1, const int dep) {
  ScBkSph &B = *vgd_bks;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, wb = vgd_w, nmb = pmy_pack->nmb_thispack;
  const int c2 = nx2 + 2*wb, nc = (nx3 + 2*wb)*c2, o = s*nmb*nc;
  auto b = B.add.b;
  auto li = B.li;
  auto bad = B.bad;
  const int dd0 = (B.pr.empty()) ? wb : std::min(std::max(dep, 0), wb);
  const ScOvBand bd = ScOvReader().bd;
  const ScBkIx ix = ScBkIxOf(B, c2, nc/c2);
  Kokkos::parallel_for("vet_bk_fold", ScLight(vgd_cur, 0, nmb*nc),
  KOKKOS_LAMBDA(const int c) {
    const int m = c/nc;
    int k, j;
    ix.KJ(c % nc, k, j);
    if (k >= wb && k < wb + nx3 && j >= wb && j < wb + nx2) {return;}
    const ScOvAt a = bd(m, k, j);
    const int q = o + a.b*nc + ix(a.k, a.j);
    for (int v = v0; v < v1; ++v) {
      if (b(o+c,v) == 0) {continue;}
      if (!a.sent) {
        Kokkos::atomic_add(&b(q,v), b(o+c,v));
      } else if (li(c) < 0 || Kokkos::max(Kokkos::max(wb - k, k - (wb + nx3 - 1)),
                                          Kokkos::max(wb - j, j - (wb + nx2 - 1))) > dd0) {
        Kokkos::atomic_add(&bad(), 1);   // (no list, or deeper than this shell sends)
      }
    }
  });
#if MPI_PARALLEL_ENABLED
  if (B.pr.empty()) {return;}
  const int nv = v1 - v0;
  auto ls = B.ls, lr = B.lr;
  auto sb = B.sb, rb = B.rb;
  Kokkos::parallel_for("vet_bk_pack", ScLight(vgd_cur, 0, B.so.back()*nv),
  KOKKOS_LAMBDA(const int c) {sb(c) = b(o + ls(c/nv),v0 + c % nv);});
  // (the messages after the kernels queued behind the pack: ScBkFoldEnd)
  B.ev.Record(vgd_cur);
  B.fp = true;
  B.fs = s, B.fv0 = v0, B.fv1 = v1, B.fdep = dep;
#endif
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkFoldEnd
//! \brief the messages of the fold posted last (ScBkFoldPost), once its pack is done

void RadiationVet::ScBkFoldEnd() {
#if MPI_PARALLEL_ENABLED
  ScBkSph &B = *vgd_bks;
  if (!B.fp) {return;}
  B.fp = false;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int wb = vgd_w, nmb = pmy_pack->nmb_thispack;
  const int c2 = indcs.nx2 + 2*wb, nc = (indcs.nx3 + 2*wb)*c2, o = B.fs*nmb*nc;
  const int v0 = B.fv0, nv = B.fv1 - B.fv0, dep = B.fdep;
  auto b = B.add.b;
  auto lr = B.lr;
  auto sb = B.sb, rb = B.rb;
  B.ev.Wait();
  Kokkos::Timer tm;
  std::vector<MPI_Request> rq;
  for (size_t p = 0; p < B.pr.size(); ++p) {
    const int w = vgd_w + 1, d = std::min(std::max(dep, 0), vgd_w);
    const int ns = B.sd[p*w + d]*nv, nr = B.rd[p*w + d]*nv;
    if (nr > 0) {
      rq.emplace_back();
      MPI_Irecv(rb.data() + B.ro[p]*nv, nr, MPI_INT64_T, B.pr[p], 7132,
                MPI_COMM_WORLD, &rq.back());
    }
    if (ns > 0) {
      rq.emplace_back();
      MPI_Isend(sb.data() + B.so[p]*nv, ns, MPI_INT64_T, B.pr[p], 7132,
                MPI_COMM_WORLD, &rq.back());
    }
  }
  MPI_Waitall(static_cast<int>(rq.size()), rq.data(), MPI_STATUSES_IGNORE);
  B.tmpi += tm.seconds();
  // (what did not come is not added: the last values of a deeper shell)
  const int np = static_cast<int>(B.pr.size()), w1 = vgd_w + 1;
  const int dd = std::min(std::max(dep, 0), vgd_w);
  (void) w1;
  auto lm = Kokkos::subview(B.lmd, std::make_pair(dd*(np + 1), (dd + 1)*(np + 1)));
  auto ro0 = B.rov;
  Kokkos::parallel_for("vet_bk_take", ScLight(vgd_cur, 0, B.ro.back()*nv),
  KOKKOS_LAMBDA(const int c) {
    const int q = c/nv;
    int p = 0;
    while (p + 1 < np && ro0(p+1) <= q) {++p;}
    if (q >= lm(p)) {return;}
    if (rb(c) != 0) {Kokkos::atomic_add(&b(o + lr(c/nv),v0 + c % nv), rb(c));}
  });
#endif
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkWall
//! \brief walls whose image turns the directions: the map keeps the light at the wall, not
//! that of each cell by the areas of its readers.  So the outward light of a cell of shell
//! iu that the next shell (i) reads by such a wall takes the factor with which all that
//! the cell's rays gave is taken (inward light too, whose readers came before).  The sums
//! are the books' integers: the same factor on every layout

void RadiationVet::ScBkWall(const int i, const int iu) {
  ScBkSph &B = *vgd_bks;
  ScOverlap &T = *vgd_ov;
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, nx3 = indcs.nx3, nkj = nx2*nx3, n = vgd_n, wb = vgd_w;
  const int c2 = nx2 + 2*wb, nc = (nx3 + 2*wb)*c2, nmb = pmy_pack->nmb_thispack;
  const int ou = (iu % 2)*nmb*nc, l = iu - indcs.is;
  auto fw = B.fw;
  Kokkos::deep_copy(vgd_cur, fw, 1.0);
  if (B.bal) {return;}   // (the shares are balanced)
  // (ray_book_wall_scale false: no factor; what the wall's map makes or loses is the
  // cells' source BKS_S already, as the remap's)
  if (!cln_bkws) {return;}
  if (l == vgd_scut) {return;}   // (the cut's shell: its turned rays have no table)
  const int n0 = T.nd[1][0];
  auto L = vgd_shl[1];
  auto ar = T.ar;
  auto sh = T.sh;
  auto dg = B.dg[1];
  const ScOvK ov = T.Get(1);
  const ScBkGeo geo = BkGeo(this, pmy_pack);
  ScBkAdd led = B.add;
  led.on = true;
  const Real iw0 = 1.0/(vgd_lg.dx2*vgd_lg.dx3);
  Kokkos::parallel_for("vet_bk_wall", ScLight(vgd_cur, 0, vgd_shn[1]),
  KOKKOS_LAMBDA(const int u) {
    const int t = L(u);
    int d, m, k, j;
    ScShCode(t, n, nkj, nx2, wb, wb, d, m, k, j);
    Real th, ph;
    geo.Angles(m, k, j, th, ph);
    // (a reader of a cell near such a wall lies within the band of it)
    const int K0 = geo.lg.o(m,1) - wb, J0 = geo.lg.o(m,0) - wb;
    if (!geo.NearWall(J0 + j, K0 + k, 2*wb) || ScInward(geo.Mu(d, th, ph))) {return;}
    const Real ap = geo.dir(d,3)*ar(t + sh(m))*iw0*SQR(geo.x1v(m,i)/geo.x1v(m,iu));
    for (int z = 0; z < ((ov.cf(m,i,1) != 0.0) ? 2 : 1); ++z) {
      const int c = t + ov.na(m,i,z);
      const Real cf = ov.cf(m,i,z);
      for (int e = ov.st(c); e < ov.st(c+1); ++e) {
        const int o = ov.of(e);
        if (o >= n0) {continue;}
        Real y = ov.w(e,0)*ov.q(o,0);
        y += ov.w(e,1)*ov.q(o,1) + ov.w(e,2)*ov.q(o,2);
        y *= cf;
        const int g = dg(o), Jd = ScBkH2(g), Kd = ScBkH3(g);
        if (!geo.NearWall(Jd, Kd, wb)) {continue;}
        const int kk = Kd - K0, jj = Jd - J0;
        led(ou + m*nc + kk*c2 + jj, geo.Beyond(m, kk, jj) ? BKS_W : BKS_O, ap*y);
      }
    }
  });
  ScBkFold(iu % 2, BKS_W, BKS_I + 1, ScBkDepth(iu));   // (BKS_S: ScBkClose folds it)
  auto b = B.add.b;
  auto ac = B.ac;
  Kokkos::parallel_for("vet_bk_fw", ScLight(vgd_cur, 0, nmb*nkj),
  KOKKOS_LAMBDA(const int c) {
    const int m = c/nkj, k = (c % nkj)/nx2, j = (c % nkj) % nx2;
    const int q = m*nc + (k + wb)*c2 + j + wb;
    const int64_t w = b(ou+q,BKS_W), a = ac(c,l) - b(ou+q,BKS_O);
    // (what little goes through the wall can't make good much: at most its double)
    if (w > 0) {fw(q) = fmin(fmax(static_cast<Real>(a)/static_cast<Real>(w), 0.0), 2.0);}
    b(ou+q,BKS_W) = b(ou+q,BKS_O) = 0;
  });
  // to the band's copies
  const ScOvBand bd = ScOvReader().bd;
  Kokkos::parallel_for("vet_bk_fwb", ScLight(vgd_cur, 0, nmb*nc),
  KOKKOS_LAMBDA(const int c) {
    const int m = c/nc, k = (c % nc)/c2, j = (c % nc) % c2;
    if (k >= wb && k < wb + nx3 && j >= wb && j < wb + nx2) {return;}
    const ScOvAt a = bd(m, k, j);
    if (!a.sent) {fw(c) = fw(a.b*nc + a.k*c2 + a.j);}
  });
#if MPI_PARALLEL_ENABLED
  if (B.pr.empty()) {return;}
  auto ls = B.ls, lr = B.lr;
  auto sf = B.sf, rf = B.rf;
  Kokkos::parallel_for("vet_bk_fws", ScLight(vgd_cur, 0, B.ro.back()),
  KOKKOS_LAMBDA(const int c) {sf(c) = fw(lr(c));});
  vgd_cur.fence();
  Kokkos::Timer tm;
  std::vector<MPI_Request> rq;
  for (size_t p = 0; p < B.pr.size(); ++p) {
    const int ns = B.ro[p+1] - B.ro[p], nr = B.so[p+1] - B.so[p];
    if (nr > 0) {
      rq.emplace_back();
      MPI_Irecv(rf.data() + B.so[p], nr, MPI_ATHENA_REAL, B.pr[p], 7133, MPI_COMM_WORLD,
                &rq.back());
    }
    if (ns > 0) {
      rq.emplace_back();
      MPI_Isend(sf.data() + B.ro[p], ns, MPI_ATHENA_REAL, B.pr[p], 7133, MPI_COMM_WORLD,
                &rq.back());
    }
  }
  MPI_Waitall(static_cast<int>(rq.size()), rq.data(), MPI_STATUSES_IGNORE);
  B.tmpi += tm.seconds();
  Kokkos::parallel_for("vet_bk_fwr", ScLight(vgd_cur, 0, B.so.back()),
  KOKKOS_LAMBDA(const int c) {fw(ls(c)) = rf(c);});
#endif
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkClose
//! \brief the finished books of shell i, added to the cells' J (CLN_JR) and one-sided
//! face fluxes (FiSlot)

void RadiationVet::ScBkClose(const bool inw, const int i, const bool post) {
  ScBkSph &B = *vgd_bks;
  const bool lg0 = B.wall && !B.bal;   // (the ledger)
  if (!B.add.on && !(lg0 && inw)) {return;}
  ScBkFoldPost(i % 2, 0, BKS_N, ScBkDepth(i));
  B.cp = true;
  B.cinw = inw, B.ci = i;
  if (!post) {ScBkCloseEnd();}
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScBkCloseEnd
//! \brief the rest of the ScBkClose posted last: its messages (while the kernels queued
//! since run), the sums into the cells

void RadiationVet::ScBkCloseEnd() {
  ScBkSph &B = *vgd_bks;
  if (!B.cp) {return;}
  B.cp = false;
  const bool inw = B.cinw;
  const int i = B.ci;
  ScBkFoldEnd();
  const bool lg = B.wall && !B.bal;   // (the ledger)
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nx2 = indcs.nx2, wb = vgd_w, nmb = pmy_pack->nmb_thispack;
  const int c2 = nx2 + 2*wb, nc = (indcs.nx3 + 2*wb)*c2, o = (i % 2)*nmb*nc;
  const int ks = indcs.ks, js = indcs.js, f0 = FiSlot(false);
  auto b = B.add.b;
  const ScBkIx ix = ScBkIxOf(B, c2, nc/c2);
  if (lg && inw) {   // (what the shell below took of the inward light)
    auto ac = B.ac;
    const int l = i - indcs.is, nkj = nx2*indcs.nx3;
    Kokkos::parallel_for("vet_bk_took", ScLight(vgd_cur, 0, nmb*nkj),
    KOKKOS_LAMBDA(const int c) {
      const int m = c/nkj, k = (c % nkj)/nx2, j = (c % nkj) % nx2;
      ac(c,l) -= b(o + m*nc + ix(k + wb, j + wb),BKS_O);
    });
  }
  if (!B.add.on) {return;}
  auto cs = cln_s;
  auto vf = B.vf;
  auto vk = B.vk;
  const bool own = !B.ve.empty() && B.ve[i] >= 0;   // (by direction: J is whole)
  auto x1v = pmy_pack->pcoord->x1v, x1f = pmy_pack->pcoord->xx1f;
  const SolveArgs x = MakeArgs();
  auto vol = x.vol, a1 = x.area[0], a2 = x.area[1], a3 = x.area[2];
  const Real un = vgd_lg.dx2*vgd_lg.dx3/B.add.sc;
  par_for("vet_bk_sum", vgd_cur, 0, nmb - 1, ks, indcs.ke, js, indcs.je,
  KOKKOS_LAMBDA(const int m, const int k, const int j) {
    const int kb = k - ks + wb, jb = j - js + wb, c = o + m*nc + ix(kb, jb);
    const Real u2 = un*SQR(x1v(m,i));
    cs(m,CLN_JR,k,j,i) += u2*(x1f(m,i+1) - x1f(m,i))*b(c,BKS_J)/
                          (vol(m,k,j,i)*(own ? 1.0 : vf(vk(i),m,ix(kb, jb))));
    cs(m,f0,k,j,i) -= u2*b(c,BKS_X1)/a1(m,k,j,i);
    cs(m,f0+1,k,j,i) += u2*b(c,BKS_X1+1)/a1(m,k,j,i+1);
    cs(m,f0+2,k,j,i) -= u2*b(c,BKS_X2)/a2(m,k,j,i);
    cs(m,f0+3,k,j,i) += u2*b(c,BKS_X2+1)/a2(m,k,j+1,i);
    cs(m,f0+4,k,j,i) -= u2*b(c,BKS_X3)/a3(m,k,j,i);
    cs(m,f0+5,k,j,i) += u2*b(c,BKS_X3+1)/a3(m,k+1,j,i);
    cs(m,f0+CLN_NFI,k,j,i) += u2*b(c,BKS_S)/vol(m,k,j,i);
  });
  // a bath at a mesh end: its incoming flux over c E_bath in the books' measure, as their
  // outflow through that face (the set's half sum at the centre is not: E = 1 in a
  // uniform bath moved by the radii of centre and face)
  const bool bt = inw && i == indcs.ie && ibc_x1max == VET_IBC_MARSHAK;
  // (several MeshBlocks along x1: the innermost level's own cut)
  const bool c0 = (vgd_nb1 > 1) ? (!vgd_lcl.empty() && vgd_lcl[0] == 0) : (vgd_scut == 0);
  const bool bb = !inw && i == indcs.is && c0 && VetBcEmit() &&
                  ibc_x1min != VET_IBC_REFLECT && VetBathLo() >= 0.0;
  if (bt || bb) {
    auto hin = vgd_hin;
    auto xf = vgd_x1f;
    const int sl = bt ? 4 : 0, xe = bt ? 2 : 1;
    par_for("vet_bk_hin", vgd_cur, 0, nmb - 1, ks, indcs.ke, js, indcs.je,
    KOKKOS_LAMBDA(const int m, const int k, const int j) {
      if (!(xf(m) & xe)) {return;}   // (the mesh's end only: several MeshBlocks along x1)
      const int c = o + m*nc + ix(k - ks + wb, j - js + wb);
      hin(m,k,j,sl) = un*SQR(x1v(m,i))*b(c,BKS_I)/a1(m,k,j,bt ? i + 1 : i);
    });
  }
}

}  // namespace radvet
