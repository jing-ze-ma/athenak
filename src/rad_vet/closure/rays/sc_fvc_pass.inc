//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_fvc_pass.inc
//! \brief the body of one ray_fvc pass, ONE code path for every geometry: included by
//! RadiationVet::ScFvcOne (sc_fvc_cart.cpp, geo = FvcGeoCart) and ScFvcOneSp
//! (sc_fvc_sp.cpp, geo = FvcGeoSp), with `geo` (type G) declared before.  The geometry
//! enters only through G's hooks (FvcGeoCart in sc_fvc_cart.cpp, FvcGeoSp in sc_fvc_sp.cpp):
//!  - G::Cell, CellInit: the cell's per-cell data (cart: widths; sp: the k-invariant row
//!    cell in its local frame, FvcSpCellLocalRow, and its trig);
//!  - Hw: physical widths (S gradient), Cart / CartAt: the Doppler direction (E^T l);
//!  - Cls: entry (+1) / exit (-1) / none (0) per face (cart: the octant's signs; sp: the
//!    exact face projections, so a grazing direction can enter by both theta faces);
//!  - Mu: a face's booking normal component (flux per unit coordinate area along +axis);
//!    Mom: the direction's components in the face's frame (the momentum slots +1..3);
//!  - Pairs: the (entry, exit) sub-tubes (cart: the per-x1 table; sp: FvcCellPairs, once),
//!    walked twice: e1 (if first) for the pairs' sbar mean, mid, e2 the pieces;
//!  - Remap / Comp: the face-frame composite rows (sp lateral faces, sc_fvc_remap.hpp);
//!    CompLag: the row of a lagged against-order entry (all on X^n);
//! An entry through a face against the octant's order (sp, decision A of owner #3) takes
//! the neighbour's memory X^n through the same composite row (lagged); an exit against
//! the order is booked, not passed on.
//!  - kSeam (cs only; cart / sp: false and stubs): Seam(m, F) a block face on a panel
//!    seam; Nbc maps a band position across it to the neighbour's; SeamFn its face there;
//!    SeamIn the seam's composite row over the neighbour's exit plane (fre) and X^n (xne).
//! (no include guard: a function body)

  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n = vgd_n, wb = vgd_w;
  const int is = indcs.is, js = indcs.js, ks = indcs.ks;
  const int nx1 = indcs.nx1, nx2 = indcs.nx2, nx3 = indcs.nx3;
  const bool act2 = nx2 > 1, act3 = nx3 > 1;
  const int t1 = fvc_t[0], t2 = fvc_t[1], t3 = fvc_t[2];
  const int nt1 = fvc_nt[0], nt2 = fvc_nt[1], nt3 = fvc_nt[2];
  const int ntile = fvc_ntile, tf = fvc_tf, maxo = fvc_maxo, nlev = fvc_nlev;
  const int64_t npl = static_cast<int64_t>(nmb)*ntile*n*3*tf;
  const int pin = 0, pout = 0;   // (one plane buffer: the tiles run in two colours)
  auto fr_ = fvc_fr;
  auto rg_ = fvc_rg;
  auto od_ = fvc_od;
  auto odi_ = fvc_odi;
  auto oo_ = fvc_oo;
  auto lv_ = fvc_lv;
  auto lo_ = fvc_lo;
  auto nb_ = fvc_nb;
  auto tcl_ = fvc_tcl;
  const int ncol = fvc_ncol;
  auto sb_ = fvc_dsb;
  auto xn_ = fvc_xn;
  auto cs_ = vgd_cs;
  auto vi_ = vgd_i;
  auto dir_ = vgd_dir;
  auto cl_ = cln_s;
  auto bv_ = vray_bf;
  const bool dop_ = cln_feedback && vray_bf.extent_int(0) > 0;
  const int bko = ks - wb, bjo = js - wb;
  // (x1 faces / centres: the slab's own, sp the Coordinates')
  auto x1f_ = (fvc_geo == 0) ? vgd_sx1f : pmy_pack->pcoord->xx1f;
  auto x1v_ = (fvc_geo == 0) ? vgd_sx1v : pmy_pack->pcoord->x1v;
  ScTdK tdk_ = ScTd();
  if (fvc_dbg & 32) {tdk_.q = 0.0;}   // (diagnostic: no memory)
  const bool xns0 = (fvc_dbg & 64) != 0;   // (diagnostic: memory X^n = S)
  const bool dbgp = (fvc_dbg & 128) != 0;   // (diagnostic: print runaway pieces)
  // inner x1 face: emission (VetBcEmit) or the diffusion intensity; outer: the bath
  const bool emi = VetBcEmit();
  const Real iemit = VetBathLo();
  const bool tbh = (ibc_x1max == VET_IBC_MARSHAK) && (iebath_x1max != 0.0);
  const Real itop = tbh ? iebath_x1max : 0.0;
  auto bmi_ = ibm_i;
  const int bmn_ = ibm_nr;
  const Kokkos::Array<int, 4> bmr_ = {ibm_ray[0], ibm_ray[1], ibm_ray[2], ibm_ray[3]};
  const bool nosl = (fvc_dbg & 1) != 0, cons = (fvc_dbg & 2) != 0;
  const bool lmc = (fvc_dbg & 4) == 0, ustale = (fvc_dbg & 8) != 0;
  const Kokkos::Array<int, 3> tt = {t1, t2, t3};

  // the face sums and the sbar sum: zeroed, then added per octant in order
  // (and the high ghosts: a block's high faces, booked by its last cells)
  par_for("vet_fvc_zero", DevExeSpace(), 0, nmb - 1, ks, ks + nx3 - 1 + (act3 ? 1 : 0),
          js, js + nx2 - 1 + (act2 ? 1 : 0), is, is + nx1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    for (int q = 0; q < 4; ++q) {
      cl_(m,CLN_FX+q,k,j,i) = 0.0;
      cl_(m,CLN_F2+q,k,j,i) = 0.0;
      cl_(m,CLN_F3+q,k,j,i) = 0.0;
    }
    if (k < ks + nx3 && j < js + nx2 && i < is + nx1) {
      if (G::kSeam) {   // (cs: a panel seam's high faces, booked in the last cells)
        for (int q = 0; q < 8; ++q) {cl_(m,CLN_FH+q,k,j,i) = 0.0;}
      }
      sb_(m,k-ks,j-js,i-is) = 0.0;
      xn_(m,k-ks,j-js,i-is) = 0.0;
    }
  });

  const int nlg = nmb*ntile;
#if defined(KOKKOS_ENABLE_CUDA) || defined(KOKKOS_ENABLE_HIP)
  const int vl = (maxo <= 8) ? 8 : ((maxo <= 16) ? 16 : 32);
#else
  const int vl = 1;
#endif
  auto pol = Kokkos::TeamPolicy<>(DevExeSpace(), nlg, Kokkos::AUTO, vl);
  // the tile colours (fvc_tcl; cart / sp: two, the parity of the global tile index; cs:
  // more, its corner tiles touch in threes): a tile's face neighbours rest while it
  // runs, so it reads their exit planes and edge cells without a race (a colour reads
  // the lower colours' present pass, the higher ones' previous)
  for (int clr = 0; clr < ncol; ++clr) {
  Kokkos::parallel_for("vet_fvc_pass", pol,
  KOKKOS_LAMBDA(const Kokkos::TeamPolicy<>::member_type &tm) {
    const int lg = tm.league_rank();
    const int m = lg/ntile, T = lg % ntile;
    const int Tc[3] = {T % nt1, (T/nt1) % nt2, T/(nt1*nt2)};
    if (tcl_(lg) != clr) {return;}
    const int ntc[3] = {nt1, nt2, nt3};
    auto ridx = [&](const int dl, const int a, const int col, const int pos) -> int64_t {
      return (((static_cast<int64_t>(lg)*3 + a)*tf + col)*3 + (pos % 3))*maxo + dl;
    };
    auto fidx = [&](const int par, const int mm, const int TT, const int d, const int a,
                    const int col) -> int64_t {
      return par*npl + (((static_cast<int64_t>(mm)*ntile + TT)*3 + a)*tf + col)*n + d;
    };
    // column of axis a from tile-local (unmirrored) coordinates
    auto colof = [&](const int a, const int it, const int jt, const int kt) -> int {
      return (a == 0) ? (jt + tt[1]*kt) : ((a == 1) ? (it + tt[0]*kt) : (it + tt[0]*jt));
    };
    for (int o = 0; o < 8; ++o) {
      const int d0 = oo_(o), nd = oo_(o+1) - d0;
      if (nd == 0) {continue;}
      const int sg[3] = {(o & 1) ? -1 : 1, (o & 2) ? -1 : 1, (o & 4) ? -1 : 1};
      const bool act[3] = {true, act2, act3};
      // the in-order entry / exit face of each axis
      const int gin[3] = {(sg[0] > 0) ? 0 : 1, (sg[1] > 0) ? 2 : 3, (sg[2] > 0) ? 4 : 5};
      const int gou[3] = {gin[0] ^ 1, gin[1] ^ 1, gin[2] ^ 1};
      // (1) the ring's position 0: the tile's inflow planes
      Kokkos::parallel_for(Kokkos::TeamThreadRange(tm, 3*tf), [&](const int q) {
       Kokkos::parallel_for(Kokkos::ThreadVectorRange(tm, nd), [&](const int dl) {
        const int a = q/tf, col = q % tf;
        const int d = od_(d0 + dl);
        const Real nr[3] = {dir_(d,0), act2 ? dir_(d,1) : 0.0, act3 ? dir_(d,2) : 0.0};
        Real nc[3];
        FvcCleanDir(nr, nc);
        if (!act[a] || (!G::kAll && nc[a] == 0.0)) {return;}
        const int tb = (a == 0) ? tt[1] : tt[0];
        const int tc = (a == 2) ? tt[1] : tt[2];
        const int cb = col % tb, cc = col/tb;
        if (cc >= tc) {return;}
        Real v = 0.0;
        int Tu[3] = {Tc[0], Tc[1], Tc[2]};
        Tu[a] -= sg[a];
        int mu = m;
        bool phys = false;
        const bool xbl = (Tu[a] < 0 || Tu[a] >= ntc[a]);   // (across the block face)
        const int fb = 2*a + ((sg[a] > 0) ? 0 : 1);
        if (xbl) {
          const int f = fb;
          mu = nb_(m,f);
          if (mu < 0) {
            phys = true;
          } else {
            Tu[a] = (sg[a] > 0) ? ntc[a] - 1 : 0;
          }
        }
        // a cs panel seam: the neighbour's exit plane (its face fn, its axis, its
        // directions) through the seam's composite row, into this cell's frame
        const bool sea = G::kSeam && xbl && !phys && geo.Seam(m, fb);
        if (sea) {
          const int ut1[3] = {(a == 0) ? ((sg[0] > 0) ? 0 : tt[0] - 1) : cb,
                              (a == 1) ? ((sg[1] > 0) ? 0 : tt[1] - 1) : ((a == 0) ? cb : cc),
                              (a == 2) ? ((sg[2] > 0) ? 0 : tt[2] - 1) : cc};
          const int ib1 = Tc[0]*tt[0] + ut1[0];
          const int jb1 = wb + Tc[1]*tt[1] + ut1[1], kb1 = wb + Tc[2]*tt[2] + ut1[2];
          int mm = m, jj = jb1 - ((a == 1) ? sg[1] : 0), kk = kb1 - ((a == 2) ? sg[2] : 0);
          geo.Nbc(m, kk, jj, mm, kk, jj);
          const int an = geo.SeamFn(m, fb)/2;
          const int jt = (jj - wb) % tt[1], kt = (kk - wb) % tt[2], it = ib1 % tt[0];
          const int Tn = ib1/tt[0] + nt1*((jj - wb)/tt[1] + nt2*((kk - wb)/tt[2]));
          const int cn = colof(an, it, jt, kt);
          const int i1 = is + ib1;
          Real ncr[3];
          geo.CartAt(m, kb1, jb1, dir_(d,0), dir_(d,1), dir_(d,2), ncr);
          const Real g1 = ScGam(bv_, dop_, m, kb1 + bko, jb1 + bjo, i1, ncr[0], ncr[1],
                                ncr[2]);
          const Real gs1 = 1.0/SQR(SQR(g1));
          auto fre = [&](const int e) -> Real {return fr_(fidx(pin, mm, Tn, e, an, cn));};
          auto xne = [&](const int e) -> Real {   // (its X^n, else its S: lagged)
            Real g = -1.0;
            if (tdk_.q != 0.0 && !xns0) {
              const int ms = tdk_.s(mm);
              g = (ms >= 0) ? tdk_.a(ms, i1 - tdk_.b, jj - wb, kk - wb, e) : -1.0;
            }
            return (g >= 0.0) ? g : exp(cs_(mm,1,kk,jj,i1))*gs1;
          };
          v = geo.SeamIn(m, fb, jb1, kb1, d, fre, xne);
        } else if (!phys) {
          v = fr_(fidx(pin, mu, Tu[0] + nt1*(Tu[1] + nt2*Tu[2]), d, a, col));
        } else if (a == 0) {
          // the cell (k, j) of the boundary face
          const int jt = cb, kt = cc;
          const int j = wb + Tc[1]*tt[1] + jt, k = wb + Tc[2]*tt[2] + kt;
          if (sg[0] > 0) {
            if (emi) {
              Real b = 0.0;
              for (int qb = 0; qb < bmn_; ++qb) {
                const int kb = (bmi_.extent_int(2) > 1) ? k - wb : 0;
                if (d == bmr_[qb]) {b += bmi_(m,qb,kb,j - wb);}
              }
              v = FvcInnerEmit(iemit, b);
            } else {
              Real ncr[3];
              geo.CartAt(m, k, j, nr[0], dir_(d,1), dir_(d,2), ncr);
              const Real ga = ScGam(bv_, dop_, m, k + bko, j + bjo, is, ncr[0], ncr[1],
                                    ncr[2]);
              const Real gb = ScGam(bv_, dop_, m, k + bko, j + bjo, is + 1, ncr[0], ncr[1],
                                    ncr[2]);
              const Real sa = exp(cs_(m,1,k,j,is))/SQR(SQR(ga));
              const Real sbb = exp(cs_(m,1,k,j,is+1))/SQR(SQR(gb));
              const Real cha = exp(cs_(m,0,k,j,is))*ga;
              v = FvcInnerDiffusion(sa, sbb, cha, x1v_(m,is), x1v_(m,is+1),
                                    x1f_(m,is), dir_(d,0));
            }
          } else {
            v = FvcTopInflow(tbh, itop);
          }
        } else {
          v = FvcVacuum<Real>();
        }
        rg_(ridx(dl, a, col, 0)) = v;
       });
      });
      tm.team_barrier();
      // (2) the levels
      for (int L = 0; L < nlev; ++L) {
        const int c0 = lo_(L), nc = lo_(L+1) - c0;
        Kokkos::parallel_for(Kokkos::TeamThreadRange(tm, nc), [&](const int cq) {
          const int pm3[3] = {lv_(c0 + cq,0), lv_(c0 + cq,1), lv_(c0 + cq,2)};  // mirrored
          int ut[3];   // tile-local unmirrored
          for (int a = 0; a < 3; ++a) {
            ut[a] = (sg[a] > 0) ? pm3[a] : tt[a] - 1 - pm3[a];
          }
          const int ib = Tc[0]*tt[0] + ut[0];          // block-local x1
          const int i = is + ib;
          const int jb = wb + Tc[1]*tt[1] + ut[1];     // band
          const int kb = wb + Tc[2]*tt[2] + ut[2];
          const int jm = jb + bjo, km = kb + bko;      // mesh
          // the S gradient's neighbours: inside the block, or across a block face with a
          // neighbour (the band); a physical face: missing
          const bool hx[3][2] = {
            {ib > 0 || nb_(m,0) >= 0, ib < nx1 - 1 || nb_(m,1) >= 0},
            {act2 && (jb > wb || nb_(m,2) >= 0), act2 && (jb < wb + nx2 - 1 || nb_(m,3) >= 0)},
            {act3 && (kb > wb || nb_(m,4) >= 0), act3 && (kb < wb + nx3 - 1 || nb_(m,5) >= 0)}};
          const bool x1in[2] = {ib > 0, ib < nx1 - 1};   // (x1: inside the block only)
          const Real lsc = cs_(m,1,kb,jb,i);
          const Real lcc = cs_(m,0,kb,jb,i);
          // (the cell's comoving S and chi: once per cell, not per direction lane)
          const Real s0cc = exp(lsc), chcc = exp(lcc);
          // (lateral neighbours across a block face: the owner's interior, as the band
          // may be unfilled for on-rank owners (vgd_raw)); out: block, band j, k
          auto nbc = [&](const int dk, const int dj, int &mm, int &jj, int &kk) {
            mm = m; kk = kb + dk; jj = jb + dj;
            if (G::kSeam && geo.Nbc(m, kk, jj, mm, kk, jj)) {return;}   // (a cs seam)
            if (jj < wb) {mm = nb_(m,2); jj += nx2;}
            if (jj >= wb + nx2) {mm = nb_(m,3); jj -= nx2;}
            if (kk < wb) {mm = nb_(m,4); kk += nx3;}
            if (kk >= wb + nx3) {mm = nb_(m,5); kk -= nx3;}
          };
          Real dsl[3] = {0.0, 0.0, 0.0};   // comoving S per cell, minmod
          {
            const Real s0c = s0cc;
            Real sm[3], sp[3];
            bool hm[3], hp[3];
            hm[0] = x1in[0] && hx[0][0]; hp[0] = x1in[1] && hx[0][1];
            hm[1] = hx[1][0]; hp[1] = hx[1][1];
            hm[2] = hx[2][0]; hp[2] = hx[2][1];
            sm[0] = hm[0] ? exp(cs_(m,1,kb,jb,i-1)) : s0c;
            sp[0] = hp[0] ? exp(cs_(m,1,kb,jb,i+1)) : s0c;
            auto lsn = [&](const int dk, const int dj) -> Real {
              int mm, jj, kk;
              nbc(dk, dj, mm, jj, kk);
              return exp(cs_(mm,1,kk,jj,i));
            };
            sm[1] = hm[1] ? lsn(0, -1) : s0c;
            sp[1] = hp[1] ? lsn(0, 1) : s0c;
            sm[2] = hm[2] ? lsn(-1, 0) : s0c;
            sp[2] = hp[2] ? lsn(1, 0) : s0c;
            Real tot = 0.0;
            for (int a = 0; a < 3; ++a) {
              dsl[a] = (hm[a] && hp[a] && !cons) ? fvcd::FvcMinmod(sp[a] - s0c, s0c - sm[a]) : 0.0;
              tot += fabs(dsl[a]);
            }
            // (positivity: S >= 0 over the whole cell, |x| <= half a cell per axis)
            if (0.5*tot > s0c && tot > 0.0) {
              const Real f = s0c/(0.5*tot);
              for (int a = 0; a < 3; ++a) {dsl[a] *= f;}
            }
          }
          typename G::Cell gc_;
          geo.CellInit(m, i, ib, jb, kb, gc_);
          const bool hie[3] = {ib == nx1 - 1, act2 && jb == wb + nx2 - 1,
                               act3 && kb == wb + nx3 - 1};
          int coln[3];
          for (int a = 0; a < 3; ++a) {coln[a] = colof(a, ut[0], ut[1], ut[2]);}
          // the memory X^n of the lateral neighbour across face F (2..5) for direction e
          // (an against-order entry and the cross-octant remap part: lagged), else S;
          // a physical face: none (vacuum walls; the poles have no area)
          auto xnb = [&](const int F, const int e, const Real snb) -> Real {
            (void) snb;
            const int a = F/2, s = (F & 1) ? 1 : -1;
            if ((a == 1 && !hx[1][F & 1]) || (a == 2 && !hx[2][F & 1]) || a == 0) {
              return 0.0;
            }
            int mm, jj, kk;
            nbc((a == 2) ? s : 0, (a == 1) ? s : 0, mm, jj, kk);
            Real g = -1.0;
            if (tdk_.q != 0.0 && !xns0) {
              const int ms = tdk_.s(mm);
              g = (ms >= 0) ? tdk_.a(ms, i - tdk_.b, jj - wb, kk - wb, e) : -1.0;
            }
            return (g >= 0.0) ? g : exp(cs_(mm,1,kk,jj,i))*snb;
          };
          // (the octant's directions on the vector lanes; the cell's sums reduced over
          // them in a fixed tree)
          // (the sums: low faces 0..11, sbar 12, X^n 13, a block's high faces 14..25; a
          // cell without a high block face reduces only the first 14 over the lanes)
          auto lane = [&](const int dl, auto &ac) {
            const int d = od_(d0 + dl);
            const Real nv[3] = {dir_(d,0), dir_(d,1), dir_(d,2)};
            const Real wd = dir_(d,3);
            Real ncr[3];
            geo.Cart(gc_, nv, ncr);
            const Real gc = ScGam(bv_, dop_, m, km, jm, i, ncr[0], ncr[1], ncr[2]);
            const Real gs = 1.0/SQR(SQR(gc));
            const Real chi = chcc*gc;
            const Real s0 = s0cc*gs;
            Real gS[3];
            for (int a = 0; a < 3; ++a) {gS[a] = dsl[a]*gs/geo.Hw(gc_, a);}
            const Real nr[3] = {nv[0], act2 ? nv[1] : 0.0, act3 ? nv[2] : 0.0};
            Real nva[3];
            FvcCleanDir(nr, nva);   // (the shared rule: as the pairs and the octant)
            const Real sl = (chi > 0.0) ? (gS[0]*nva[0] + gS[1]*nva[1] + gS[2]*nva[2])/chi
                                        : 0.0;
            // the memory (ScTdK: q, the stored X^n, else S)
            Real q = tdk_.q, xn = s0;
            if (q != 0.0) {
              const int ms = tdk_.s(m);
              const Real g = (ms >= 0) ? tdk_.a(ms, i - tdk_.b, jb - wb, kb - wb, d) : -1.0;
              if (g >= 0.0 && !xns0) {xn = g;}
            }
            signed char cls[6];
            geo.Cls(gc_, nva, gin, cls);
            // the in-order entry faces: value and in-plane slopes (per cell, mirrored);
            // against-order entries (sp): the neighbour's X^n through the composite row
            Real i0[3] = {0.0, 0.0, 0.0}, slp[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0},
                                                      {0.0, 0.0, 0.0}};
            Real ilg[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
            for (int a = 0; a < 3; ++a) {
              if (!act[a]) {continue;}
              if (G::kAll && cls[gou[a]] == 1) {   // (lagged: never on cart)
                auto xl = [&](const int e) -> Real {return xnb(gou[a], e, gs);};
                ilg[gou[a]] = geo.Remap(a) ? geo.CompLag(gc_, gou[a], d, xl) : xl(d);
              }
              if (cls[gin[a]] != 1) {continue;}
              const int p = pm3[a];
              const Real raw = rg_(ridx(dl, a, coln[a], p));
              if (geo.Remap(a)) {
                auto rl = [&](const int e) -> Real {return rg_(ridx(odi_(e), a, coln[a], p));};
                auto xl = [&](const int e) -> Real {return xnb(gin[a], e, gs);};
                i0[a] = geo.Comp(gc_, gin[a], d, rl, xl);
              } else {
                i0[a] = raw;
              }
              for (int b = 0; b < 3; ++b) {
                if (b == a || !act[b]) {continue;}
                // in-plane neighbours along b, mirrored lower (upwind) and upper: the raw
                // (same index) values; the slope is scaled by i0/raw below (sp); across
                // a tile edge (the neighbour tile rests: two colours) the own face value
                // moved by the cell means' step (exact for a linear field); none at a
                // physical face
                const int pb = pm3[b];
                if (nosl) {continue;}
                const bool elo = (pb == 0), ehi = (pb == tt[b] - 1);
                const int sdl = (sg[b] > 0) ? 0 : 1;   // (the lower neighbour's side)
                if ((elo && !hx[b][sdl]) || (ehi && !hx[b][1 - sdl])) {continue;}
                if (G::kSeam && b > 0) {   // (cs: none across a panel seam, as above)
                  const int pb0 = (b == 1) ? jb : kb, nxb = (b == 1) ? nx2 : nx3;
                  const bool slo = elo && (sdl == 0 ? pb0 == wb : pb0 == wb + nxb - 1) &&
                                   geo.Seam(m, 2*b + sdl);
                  const bool shi = ehi && (sdl == 1 ? pb0 == wb : pb0 == wb + nxb - 1) &&
                                   geo.Seam(m, 2*b + 1 - sdl);
                  if (slo || shi) {continue;}
                }
                auto vstep = [&](const int sb) -> Real {   // I(cell + sb e_b) - I(cell)
                  int mm = m, ii = i, jj = jb, kk = kb;
                  if (b == 0) {ii += sb;} else if (b == 1) {jj += sb;} else {kk += sb;}
                  if (ii < is) {mm = nb_(m,0); ii += nx1;}
                  if (ii >= is + nx1) {mm = nb_(m,1); ii -= nx1;}
                  if (jj < wb) {mm = nb_(m,2); jj += nx2;}
                  if (jj >= wb + nx2) {mm = nb_(m,3); jj -= nx2;}
                  if (kk < wb) {mm = nb_(m,4); kk += nx3;}
                  if (kk >= wb + nx3) {mm = nb_(m,5); kk -= nx3;}
                  return vi_(mm,d,kk,jj,ii) - vi_(m,d,kb,jb,i);
                };
                int ul[3] = {ut[0], ut[1], ut[2]}, uu[3] = {ut[0], ut[1], ut[2]};
                ul[b] -= sg[b];
                uu[b] += sg[b];
                const Real vl = elo ? raw + vstep(-sg[b])
                    : rg_(ridx(dl, a, colof(a, ul[0], ul[1], ul[2]), p));
                const int cu = ehi ? 0 : colof(a, uu[0], uu[1], uu[2]);
                const Real vu = ehi ? raw + vstep(sg[b])
                    : ((p == 0) ? rg_(ridx(dl, a, cu, 0))
                    : rg_(ridx(dl, a, cu, p - 1)) +
                      (ustale ? 0.0 : (raw - rg_(ridx(dl, a, coln[a], p - 1)))));
                const Real dp = vu - raw, dm = raw - vl;
                slp[a][b] = lmc ? fvcd::FvcMinmod(fvcd::FvcMinmod(2.0*dp, 2.0*dm), 0.5*(dp + dm))
                                : fvcd::FvcMinmod(dp, dm);
              }
              if (geo.Remap(a)) {
                const Real f = (raw > 0.0) ? i0[a]/raw : 0.0;
                for (int b = 0; b < 3; ++b) {slp[a][b] *= f;}
              }
            }
            // the pairs
            Real ofs[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, oa[6] = {0.0, 0.0, 0.0, 0.0,
                                                                  0.0, 0.0};
            Real ibs = 0.0, sbv = 0.0, vt = 0.0, xbv = 0.0;
            // the memory's in-cell profile follows S's (pairs anchored as S) about the
            // pairs' own volume mean of sbar, so its cell mean is X^n exactly (the E rows'
            // memory sum_d w_d X^n_d is the rays' own; = the centre value for linear S)
            Real sbm = s0, sv = 0.0, vv = 0.0;
            geo.Pairs(gc_, m, ib, d, nva, q > 0.0, [&](const int, const int, const Real,
                                               const Real vp, const Real lp,
                                               const Real *, const Real *xe) {
              const Real so = s0 + gS[0]*xe[0] + gS[1]*xe[1] + gS[2]*xe[2];
              sv += vp*fvcd::sbr0(so, sl, chi, lp);
              vv += vp;
            }, [&]() {if (vv > 0.0) {sbm = sv/vv;}},
                                          [&](const int g, const int f, const Real ap,
                                               const Real vp, const Real lp,
                                               const Real *xi, const Real *xe) {
              const int ag = g/2;
              Real iin;
              if (g == gin[ag]) {
                iin = i0[ag];
                for (int b = 0; b < 3; ++b) {
                  if (b != ag) {iin += slp[ag][b]*sg[b]*xi[b];}
                }
              } else {
                iin = ilg[g];
              }
              const Real sout = s0 + gS[0]*xe[0] + gS[1]*xe[1] + gS[2]*xe[2];
              Real io, ibr, sbr;
              if (q < 0.0) {
                io = xn; ibr = xn; sbr = sout;
              } else {
                // (the memory as S: the cell's X^n plus S's linear field about the pairs'
                // mean sbm, so the pair's own memory mean is xn + (its sbar - sbm) and the
                // volume mean is xn; exact for a linear field, piece by piece)
                const Real xp = xn + (fvcd::sbr0(sout, sl, chi, lp) - sbm);
                xbv += vp*xp;
                FvcPieceLin(iin, chi, sout, sl, q, xp, lp, io, ibr, sbr, sl);
                if (dbgp && !(fabs(io) < 1.0e3)) {
                  printf("FVCPIECE i %d j %d k %d d %d g %d f %d iin %.6e chi %.6e sout %.6e "
                         "sl %.6e q %.3e xn %.6e l %.6e io %.6e ibar %.6e s0 %.6e\n", i, jb, kb,
                         d, g, f, iin, chi, sout, sl, q, xn, lp, io, ibr, s0);
                }
              }
              ofs[f] += ap*io;
              oa[f] += ap;
              ibs += vp*ibr;
              sbv += vp*sbr;
              vt += vp;
            });
            const Real ibar = (vt > 0.0) ? ibs/vt : i0[0];
            vi_(m,d,kb,jb,i) = ibar;
            ac.v[12] += wd*chi*((vt > 0.0) ? sbv/vt - s0 : 0.0);
            ac.v[13] += wd*((vt > 0.0) ? xbv/vt - xn : 0.0);
            // a face's value: an entry the value read, an exit the pairs' area mean
            auto fval = [&](const int F) -> Real {
              const int a = F/2;
              if (cls[F] == 1) {return (F == gin[a]) ? i0[a] : ilg[F];}
              return (oa[F] > 0.0) ? ofs[F]/oa[F] : i0[a];
            };
            // exits to the ring; the low faces' booking (and a block's high faces)
            for (int a = 0; a < 3; ++a) {
              if (!act[a]) {continue;}
              if (G::kAll || cls[gin[a]] != 0 || cls[gou[a]] != 0) {
                rg_(ridx(dl, a, coln[a], pm3[a] + 1)) =
                    (cls[gou[a]] == -1 || !G::kAll) ? fval(gou[a]) : 0.0;
              }
              if (cls[2*a] != 0) {
                Real mc[3];
                geo.Mom(gc_, 2*a, nv, mc);
                const Real w = wd*geo.Mu(gc_, 2*a, nv)*fval(2*a);
                ac.v[4*a] += w;
                ac.v[4*a+1] += w*mc[0];
                ac.v[4*a+2] += w*mc[1];
                ac.v[4*a+3] += w*mc[2];
              }
              if constexpr (std::remove_reference_t<decltype(ac)>::kN > 14) {
                if (hie[a] && cls[2*a+1] != 0) {
                  Real mc[3];
                  geo.Mom(gc_, 2*a+1, nv, mc);
                  const Real wh = wd*geo.Mu(gc_, 2*a+1, nv)*fval(2*a+1);
                  ac.v[14+4*a] += wh;
                  ac.v[15+4*a] += wh*mc[0];
                  ac.v[16+4*a] += wh*mc[1];
                  ac.v[17+4*a] += wh*mc[2];
                }
              }
            }
          };
          auto book = [&](const auto &acc) {
            Kokkos::single(Kokkos::PerThread(tm), [&]() {
              for (int c = 0; c < 4; ++c) {
                cl_(m,CLN_FX+c,km,jm,i) += acc.v[c];
                cl_(m,CLN_F2+c,km,jm,i) += acc.v[4+c];
                cl_(m,CLN_F3+c,km,jm,i) += acc.v[8+c];
                if constexpr (std::remove_reference_t<decltype(acc)>::kN > 14) {
                  if (hie[0]) {cl_(m,CLN_FX+c,km,jm,i+1) += acc.v[14+c];}
                  // (a cs panel seam's high face: the last cell's CLN_FH, RayFace)
                  if (hie[1]) {
                    if (G::kSeam && geo.Seam(m, 3)) {cl_(m,CLN_FH+c,km,jm,i) += acc.v[18+c];
                    } else {cl_(m,CLN_F2+c,km,jm+1,i) += acc.v[18+c];}
                  }
                  if (hie[2]) {
                    if (G::kSeam && geo.Seam(m, 5)) {cl_(m,CLN_FH+4+c,km,jm,i) += acc.v[22+c];
                    } else {cl_(m,CLN_F3+c,km+1,jm,i) += acc.v[22+c];}
                  }
                }
              }
              sb_(m,km-ks,jm-js,i-is) += acc.v[12];
              xn_(m,km-ks,jm-js,i-is) += acc.v[13];
            });
          };
          if (hie[0] || hie[1] || hie[2]) {
            fvcd::FvcAccT<26> acc;
            Kokkos::parallel_reduce(Kokkos::ThreadVectorRange(tm, nd), lane, acc);
            book(acc);
          } else {
            fvcd::FvcAccT<14> acc;
            Kokkos::parallel_reduce(Kokkos::ThreadVectorRange(tm, nd), lane, acc);
            book(acc);
          }
        });
        tm.team_barrier();
      }
      // (3) the tile's exit planes (position t_a) for the next pass
      Kokkos::parallel_for(Kokkos::TeamThreadRange(tm, 3*tf), [&](const int qq) {
       Kokkos::parallel_for(Kokkos::ThreadVectorRange(tm, nd), [&](const int dl) {
        const int a = qq/tf, col = qq % tf;
        const int d = od_(d0 + dl);
        const Real nr[3] = {dir_(d,0), act2 ? dir_(d,1) : 0.0, act3 ? dir_(d,2) : 0.0};
        Real nc[3];
        FvcCleanDir(nr, nc);
        if (!act[a] || (!G::kAll && nc[a] == 0.0)) {return;}
        const int tb = (a == 0) ? tt[1] : tt[0];
        const int tc = (a == 2) ? tt[1] : tt[2];
        if (col/tb >= tc) {return;}
        fr_(fidx(pout, m, T, d, a, col)) = rg_(ridx(dl, a, col, tt[a]));
       });
      });
      tm.team_barrier();
    }
  });
  }
  fvc_par = 0;
  (void) pin;
