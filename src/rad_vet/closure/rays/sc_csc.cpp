//========================================================================================
// AthenaK astrophysical fluid dynamics code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_csc.cpp
//! \brief <rad_vet>/csc (FELIM3 stage C1): the intensities of a fixed direction set are
//! the radiation state of the whole mesh, advanced per step by one conservative short-
//! characteristics sweep (rays/sc_csc.hpp) in the vet_gd shell sweep (sp, the Cartesian
//! slab): pure transport and extinction, the gas frozen (what it absorbs is booked, not
//! deposited).  The loss table L is the adjoint of the sweep's gather, made once by a
//! deterministic gather over the cells that read each cell (no atomics, no exchange);
//! the cells beyond the mesh that would read a cell give its outflow X.  Per step:
//!   E_new - E_old = c dt (In - Abs - Out)   (energy; and its n_d-weighted momentum)
//! to round-off, printed as "CSC budget".  E and the cell F of u0 are the moments.
//!
//!  called from: rad_vet_tasks.cpp (StageSolve)
//!  calls into: rays/sc_build.cpp, rays/sc_sph_sweep.cpp, rays/sc_sph_walls.cpp

#include <math.h>

#include <algorithm>
#include <cstdio>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "rad_vet/closure/rays/sc_csc.hpp"
#include "utils/repro_sum.hpp"
#include "eos/eos.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/solve/rad_vet_faces.hpp"

#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif

namespace radvet {

namespace {
[[noreturn]] void CscFatal(const std::string &msg) {
  ScFatalAt("rad_vet/closure/rays/sc_csc.cpp", "<rad_vet>/csc: ", msg);
}

// csc_emit (C3, DESIGN sect. 10.2): one DOM cell after the sweep.  At (T, beta) each
// direction holds I_d = N_d/D_d, N_d = (q + chi*_d) I^sw_d + S_d - S*_d, D_d = q +
// chi (1 - x), x = n_d.beta, S_d = (1 + x)^3 (cha (1 - x) a T^4 + sr) (* : the sweep's,
// at T^n, beta^n); l_d = chi (1 - x) I_d - S_d the local loss.  Eval: r = (e(T) - e^n +
// KE - KE^n - c h sum w l, rho c^2 (beta - beta^n) - c h sum w n l + c h f_ref) and its
// Jacobian (nv = 1: T alone), true when every N_d >= 0; wr: I_d into nx.  f_ref: the
// reference force of force_reference = clean, which the gas does not take (C2b)
struct CscLoc {
  CscK ck;
  DvceArray2D<Real> dir;
  DvceArray2D<Real> nx;
  EOS_Data eos;
  int m, k, j, i, n, s;   // (s: the cell's st slot)
  Real q, cdt, chi, cha, sr, ar, tl4, e0, d, cl2;
  Real b0[3];
  Real fc[3];   // c h f_ref (Cartesian): the reference force the gas does not take
  KOKKOS_INLINE_FUNCTION bool Eval(const Real *x, const int nv, Real *r, Real *jm,
                                   const bool wr) const {
    Real e, p, crh, cht, cv;
    eos.ThermoAt(d, x[0], e, p, crh, cht, cv);
    const Real t3 = x[0]*x[0]*x[0], at4 = ar*t3*x[0];
    for (int c = 0; c < 16; ++c) {jm[c] = 0.0;}
    r[0] = e - e0;
    jm[0] = d*cv;
    for (int a = 1; a < nv; ++a) {
      r[0] += 0.5*d*cl2*(SQR(x[a]) - SQR(b0[a-1]));
      r[a] = d*cl2*(x[a] - b0[a-1]) + fc[a-1];
      jm[a] = d*cl2*x[a];
      jm[5*a] = d*cl2;
    }
    bool pos = true;
    for (int dd = 0; dd < n; ++dd) {
      const Real nn[3] = {dir(dd,0), dir(dd,1), dir(dd,2)}, w = cdt*dir(dd,3);
      Real x0 = 0.0, xx = 0.0;
      for (int a = 1; a < nv; ++a) {
        x0 += nn[a-1]*b0[a-1];
        xx += nn[a-1]*x[a];
      }
      const Real s0 = (1.0 + x0)*(1.0 + x0)*(1.0 + x0), sx = (1.0 + xx)*(1.0 + xx)*(1.0 + xx);
      const Real ss = s0*(cha*(1.0 - x0)*ar*tl4 + sr), em = cha*(1.0 - xx)*at4;
      const Real sv = sx*(em + sr), dn = q + chi*(1.0 - xx);
      const Real nm = (q + chi*(1.0 - x0))*nx(s,dd) + sv - ss;
      pos = pos && nm >= 0.0;
      const Real in = nm/dn, l = chi*(1.0 - xx)*in - sv;
      const Real lt = -q*sx*cha*(1.0 - xx)*4.0*ar*t3/dn;
      const Real lx = -q*(3.0*(1.0 + xx)*(1.0 + xx)*(em + sr) - sx*cha*at4 + chi*in)/dn;
      if (wr) {nx(s,dd) = in;}
      r[0] -= w*l;
      jm[0] -= w*lt;
      for (int a = 1; a < nv; ++a) {
        r[a] -= w*nn[a-1]*l;
        jm[4*a] -= w*nn[a-1]*lt;
        jm[a] -= w*nn[a-1]*lx;
        for (int b = 1; b < nv; ++b) {jm[4*a+b] -= w*nn[a-1]*nn[b-1]*lx;}
      }
    }
    return pos;
  }
};

// the readers of donor u (shell i, global ju, ku) in direction d, by the one gather rule
// (CscVisit): f(ic, jc, kc, x, vsh, vl), x = the reader's volume x its weight on u, vsh
// a reader shell beyond the mesh, vl a reader beyond a theta wall.  An outward u feeds
// shell i + 1; an inward one shell i - 1, the turned rays of its own shell and (near the
// tangent) the outward rays of shell i + 1; every reader lies within the measured reach
// X of u's column.  A phi wedge: a reader s periods across the seam is the real cell kc
// in direction mu_s(d), whose gather reads u at K = ku - s n3.  The cubed sphere: on u's
// panel and its four neighbours, the cells near u in their unfolded lattices (Box)
template <class A, class TD, class F>
KOKKOS_INLINE_FUNCTION void CscReaders(const CscK &c, const TD &dir, const int d,
                                       const int m, const int i, const int ju,
                                       const int ku, const int is, const int ie,
                                       const bool fst, const bool tp, const int X,
                                       const A &cx1v, const A &cx1f, F &&f) {
  const int lu = c.g.Lv(m, i);
  const bool inw = c.g.Row(lu).Mr(dir(d,0), dir(d,1), dir(d,2), ju, ku) < 0.0;
  const int np = c.g.cs ? 6 : 1;
  for (int pq = 0; pq < 3*np; ++pq) {
    const int p = pq/np;
    if ((!inw || c.g.slab) && p > 0) {break;}
    const int ic = inw ? i - 1 + p : i + 1;
    const bool vsh = (fst && ic < is) || (tp && ic > ie);   // beyond the mesh
    // (a layered mesh, a reader row of the other level: u as the band cells v of the
    // reader's grid that hold it, ScX1Layer's P U: a coarser reader's v = u's parent, P =
    // u's volume share; a finer one's v = u's 2 x 2 children, P = 1)
    const int lc = c.g.Lv(m, ic), nv = (lc < lu) ? 4 : 1;
    const CscGeo g = c.g.Row(lc);
    Real pv = 1.0;
    if (lc > lu) {   // (sp: FillCC's volume mean, V_u over its 2 x 2 siblings')
      const CscGeo gu = c.g.Row(lu);
      Real vs = 0.0;
      for (int a = 0; a < 4; ++a) {
        vs += gu.Vol(cx1f, m, i, 2*(ju >> 1) + a % 2, 2*(ku >> 1) + a/2);
      }
      pv = gu.Vol(cx1f, m, i, ju, ku)/vs;
    }
    for (int v = 0; v < nv; ++v) {
    const int jv = (lc > lu) ? (ju >> 1) : ((lc < lu) ? 2*ju + v % 2 : ju);
    const int kv = (lc > lu) ? (ku >> 1) : ((lc < lu) ? 2*ku + v/2 : ku);
    int j0 = jv - X, k0 = kv - X;
    int nj = (g.p2 && !g.tg && 2*X + 2 > g.n2) ? g.n2 : (2*X + 2);
    int nk = (g.slab && !g.z3) ? 1 : ((g.p3 && !g.sm && 2*X + 2 > g.n3) ? g.n3
                                                                     : (2*X + 2));
    if (g.cs && !g.Box(pq % np, jv, kv, X, j0, nj, k0, nk)) {continue;}
    for (int kk = 0; kk < nk; ++kk) {
      for (int jj = 0; jj < nj; ++jj) {
        const int jw = j0 + jj, kw = (nk == 1 && !g.cs) ? kv : (k0 + kk);
        const bool vl = g.Out(jw, kw);
        const int jc = g.J(jw), kc = g.K(kw), ig = c.ox(m) - is + ic;
        // a real reader whose gather cannot reach u's column adds 0: skipped (rx is
        // measured on the real cells only)
        auto far = [&](const int e) {
          if (vsh || vl) {return false;}
          const int r = c.rx(ig, e);
          if (g.cs) {return g.Dist(jc, kc, jv, kv) > r;}
          return (nj == 2*X + 2 && (jw - jv > r || jv - jw > r)) ||
                 (nk == 2*X + 2 && (kw - kv > r || kv - kw > r));
        };
        Real x = 0.0;
        int jc0, kc0;
        // (the reader's block on this rank in m's x1 row, CscTrig's gm; else m)
        const int mr = c.Mb(m, jc, kc);
        // (the reader's S when it is a cell of such a block: CscTrig's table)
        auto sq = [&](const int e) {
          if (c.so.extent(0) == 0) {return 0;}
          return c.Sv(mr, kc - c.so(mr,1), jc - c.so(mr,0), ic - is, e,
                      !vsh && fst && ic == is, !vsh && tp && ic == ie);
        };
        // (and its sub-ray feet when held, CscFeet)
        auto sf = [&](const int e) -> const Real * {
          if (c.so.extent(0) == 0) {return nullptr;}
          return c.Feet(mr, kc - c.so(mr,1), jc - c.so(mr,0), ic - is, e, sq(e));
        };
        if (g.tg && jw != jc) {
          // across the theta seam: the readers e whose interpolated ghost (J, K) holds d
          const int J = jv + jc - jw, K = kv + kc - kw, n3t = c.g.n3 + 2*g.tg;
          const int T = (J < 0) ? J + g.tg : J - g.n2 + g.tg;
          if (T < 0 || T >= 2*g.tg || K < -g.tg || K >= g.n3 + g.tg) {continue;}
          const int64_t q = ((static_cast<int64_t>(g.lv)*2*g.tg + T)*n3t + K + g.tg)*c.n +
                            d;
          for (int a = c.ta(q); a < c.ta(q + 1); ++a) {
            const int e = c.te(a);
            const Real we = c.tw(a);
            // (x = 0 adds nothing: a reader whose gather's box misses (i, J, K): skipped,
            // before the costlier reach test)
            if (!vsh && c.so.extent(0) &&
                !c.Can(mr, kc - c.so(mr,1), jc - c.so(mr,0), ic - is, e, jc, kc, i - is, J,
                       K, false, false)) {continue;}
            if (far(e)) {continue;}
            CscVisitF(g, dir(e,0), dir(e,1), dir(e,2), m, ic, jc, kc,
                      !vsh && fst && ic == is, !vsh && tp && ic == ie, cx1v, cx1f,
                      sq(e), sf(e), nullptr, jc0, kc0,
                      [&](const int iu, const int JJ, const int KK, const Real w) {
              if (iu == i && JJ == J && KK == K) {x += we*w;}
            });
          }
        } else {
          const int e = g.sm ? c.mu(g.sm + (kw - kc)/g.n3, d) : d;
          // (f with x = 0 adds nothing either)
          if (!vsh && c.so.extent(0) &&
              !c.Can(mr, kc - c.so(mr,1), jc - c.so(mr,0), ic - is, e, jc, kc, i - is, jv,
                     g.sm ? kv + kc - kw : kv, !g.tg && g.p2, !g.sm && g.p3)) {continue;}
          if (far(e)) {continue;}
          CscVisitF(g, dir(e,0), dir(e,1), dir(e,2), m, ic, jc, kc,
                    !vsh && fst && ic == is, !vsh && tp && ic == ie, cx1v, cx1f, sq(e),
                    sf(e), nullptr, jc0, kc0,
                    [&](const int iu, const int J, const int K, const Real w) {
            if (iu == i && (g.tg ? J == jv : g.J(J) == jv) &&
                (g.sm ? K == kv + kc - kw : g.K(K) == kv)) {
              x += w;
            }
          });
        }
        f(ic, jc, kc, pv*x*g.Vol(cx1f, m, ic, jc, kc), vsh, vl);
      }
    }
    }
  }
}

// solve jm dx = r (nv x nv of the 4 x 4 row-major jm; partial pivoting)
KOKKOS_INLINE_FUNCTION void CscSolve(Real *jm, Real *r, Real *dx, const int nv) {
  for (int c = 0; c < nv; ++c) {
    int p = c;
    for (int a = c + 1; a < nv; ++a) {if (fabs(jm[4*a+c]) > fabs(jm[4*p+c])) {p = a;}}
    for (int b = 0; b < nv; ++b) {
      const Real t = jm[4*c+b];
      jm[4*c+b] = jm[4*p+b];
      jm[4*p+b] = t;
    }
    const Real t = r[c];
    r[c] = r[p];
    r[p] = t;
    for (int a = c + 1; a < nv; ++a) {
      const Real f = jm[4*a+c]/jm[4*c+c];
      for (int b = c; b < nv; ++b) {jm[4*a+b] -= f*jm[4*c+b];}
      r[a] -= f*r[c];
    }
  }
  for (int c = nv - 1; c >= 0; --c) {
    Real s = r[c];
    for (int b = c + 1; b < nv; ++b) {s -= jm[4*c+b]*dx[b];}
    dx[c] = s/jm[4*c+c];
  }
}
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscInit
//! \brief what C1 covers (named FATAL otherwise), the geometry, the arrays, the loss
//! table, and the first state: isotropic I = E of u0

void RadiationVet::CscInit() {
  Mesh *pm = pmy_pack->pmesh;
  // (the rays' geometry first, as CscStep: on a restart the zones build before any sweep,
  // and the slab choice and vgd_lg are set there)
  if (!vgd_on && vgd_slab < 0) ScSlabSelect();
  if (!vray_ready) VetRayInit();
  std::string lack;
  auto need = [&](const bool ok, const char *what) {if (!ok) {lack += what;}};
  // (hrflux: a rotating set jumps per block, CscStep; its rays are the closure only)
  need((csc_hr || !ScRotOn()) && cln_ring == 0 && !vgd_xf, " a rotating set (not hrflux) "
       "or the ring, the cross-fade (vet_gd_rotate_dt = 0 or hrflux; ring = off);");
  need(csc_hr || (!cln_rcut_on && vray_icut == 0), " the ray cut (ray_cut = false);");
  need(!pm->multilevel, " SMR/AMR;");
  // (layers: sp, the rows' own lateral grids, CscGeo Row)
  need(!pm->layered || (!vgd_csg && vgd_slab != 1 && !cscz_on && !csc_em && !vgd_thmir),
       " layers on the cubed sphere or the slab, or with csc_zones, csc_emit, mirror "
       "theta walls;");
  need(vgd_lg.on || vgd_csg, " <mesh>/layout_invariant_mode = tile (the global gather "
       "index);");
  need(!vgd_pol && !vgd_sth && !vgd_gband, " the full sphere, a theta stretch, "
       "vet_gd_band_global;");
  need(ibc_x1min != VET_IBC_REFLECT && ibc_x1max != VET_IBC_REFLECT,
       " reflecting x1 faces;");
  need(!(vgd_slab == 1) || (!vet_x1per && !vet_x2open && !vet_x3open),
       " a periodic x1 slab, open x2 / x3 slab faces;");
  // (hrflux: the rays are the closure only, swept per stage from the step's I^n)
  need(t2_beonly || csc_hr, " time_scheme other than be;");
  need(!vgd_csg || (!cscz_on && !csc_em), " csc_zones or csc_emit on the cubed sphere;");
  // (hrflux: the qd LO's cell F rows on the Cartesian slab, spherical polar or the cubed
  // sphere; no F of the face solve, no emission step)
  need(!csc_hr || ((vgd_slab == 1 || pm->use_spherical_polar || vgd_csg) && !cscz_on &&
                   !csc_em && !cln_fwb && !cln_fcone && !cln_fwork), " hrflux off the "
       "Cartesian slab, spherical polar and the cubed sphere, with csc_zones, csc_emit, "
       "clean_stag_fwb, flux_cone or "
       "clean_stag_fwork;");
  // (cs: L_z is the cell F rows' lever form, HrCellFlux; lz_telescope reads face momenta)
  need(!csc_hr || !vgd_csg || !cln_lzt, " hrflux on the cubed sphere with lz_telescope "
       "(name rad_vet/lz_telescope = false);");
  // (its lateral faces' streaming, HrStream: sph over the raw global band, cs over its
  // band, HrBand; the slab with one MeshBlock along x2, without x3)
  need(!csc_hr || !pm->multi_d || ((vgd_slab != 1) ? (vgd_raw || vgd_csg) :
       (!pm->three_d && pm->mesh_indcs.nx2 == pm->mb_indcs.nx2)), " a multi-d hrflux off "
       "the raw global "
       "band, or on a slab with several MeshBlocks along x2 or x3;");
  need(!csc_em || (pmy_pack->phydro != nullptr && pmy_pack->pmhd == nullptr),
       " csc_emit without <hydro> or with <mhd> (stage C3: hydro only);");
  auto &mi = pm->mesh_indcs;
  CscGeo g;
  g.slab = (vgd_slab == 1) ? 1 : 0;
  g.z3 = (mi.nx3 > 1) ? 1 : 0;
  g.n2 = mi.nx2;
  g.n3 = mi.nx3;
  // (the slab: periodic x2, x3; sp: vacuum / mirror theta walls or a theta seam of
  // interpolated ghosts, phi 2 pi or a wedge whose seams turn the directions, CscSeam)
  // (the cubed sphere, C5: global lateral (xi, p N + eta), vgd_lg.o from the cs band's
  // blocks; no edge)
  g.cs = vgd_csg ? 1 : 0;
  if (g.cs) {
    const int nc = vgd_csn;
    g.n3 = 6*nc;
    g.x2a = g.x3a = -0.25*M_PI;
    g.dx2 = g.dx3 = 0.5*M_PI/nc;
    g.nb = vgd_csnb;
    g.cm = vgd_cscm;   // (rows 0..5: the mesh's N)
    auto bh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_csblk);
    Kokkos::realloc(vgd_lg.o, bh.extent_int(0), 3);
    vgd_lg.oh = Kokkos::create_mirror_view(vgd_lg.o);
    for (int m = 0; m < bh.extent_int(0); ++m) {
      vgd_lg.oh(m,0) = bh(m,1);
      vgd_lg.oh(m,1) = bh(m,0)*nc + bh(m,2);
      vgd_lg.oh(m,2) = 1;
    }
    Kokkos::deep_copy(vgd_lg.o, vgd_lg.oh);
  }
  const bool thp = !g.slab && !g.cs &&
                   pm->mesh_bcs[BoundaryFace::inner_x2] == BoundaryFlag::periodic;
  g.p2 = (g.slab || thp || g.cs) ? 1 : 0;
  g.p3 = 1;
  g.tg = thp ? vgd_w : 0;
  g.sx = csc_sx;
  if (!g.cs) {
    g.x2a = vgd_lg.x2a; g.dx2 = vgd_lg.dx2; g.x3a = vgd_lg.x3a; g.dx3 = vgd_lg.dx3;
  }
  if (!g.slab && !g.cs) {
    need(mi.nx3 > 1, " 2-D sp (an x3 extent);");
    g.sm = (fabs(g.n3*g.dx3 - 2.0*M_PI) < 1.0e-9) ? 0 : 1;
    // wall ghosts: vacuum or mirror theta walls (3, 2); the phi seam (1) is CscBuild's
    auto wh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_wall);
    int wbad = 0;
    for (int m = 0; m < wh.extent_int(0); ++m) {
      for (int k = 0; k < wh.extent_int(1); ++k) {
        for (int j = 0; j < wh.extent_int(2); ++j) {
          const int f = wh(m,k,j);
          if (f != 0 && f != 1 && f != 3 && !(f == 2 && vgd_thmir)) {wbad = f;}
        }
      }
    }
    if (wbad != 0) {
      lack += " walls other than vacuum theta walls (wall flag " + std::to_string(wbad) +
              ");";
    }
  }
  // a layered mesh: each block's row levels below / of / above it (CscGeo lf; 1:2)
  auto &id = pm->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n = vgd_n;
  g.is = id.is;
  g.ie = id.ie;
  if (pm->layered) {
    Kokkos::realloc(g.lf, nmb, 3);
    auto lh = Kokkos::create_mirror_view(g.lf);
    bool bad = (id.nx1 < 2);
    for (int m = 0; m < nmb; ++m) {
      const int l1 = pm->lloc_eachmb[pmy_pack->gids + m].lx1;
      for (int q = 0; q < 3; ++q) {
        lh(m,q) = __builtin_ctz(pm->LayF(std::min(std::max(l1 + q - 1, 0), vgd_nb1 - 1)));
      }
      bad = bad || std::abs(lh(m,0) - lh(m,1)) > 1 || std::abs(lh(m,2) - lh(m,1)) > 1;
    }
    if (bad) {lack += " layers other than 1:2 x1 interfaces, MeshBlocks of nx1 < 2;";}
    Kokkos::deep_copy(g.lf, lh);
  }
  if (!lack.empty()) {CscFatal("C1 does not cover:" + lack);}
  csc_k.g = g;
  csc_k.x1f = vgd_x1f;   // (CscCand marks route C's reads in every sweep from now on)
  // mirror theta walls: the outflow through a wall comes back, one step later, in the
  // mirror direction (the wall share xw of X; the energy in transit rides in the state's
  // channels n .. 2n - 1, so the restart keeps it)
  csc_mir = vgd_thmir && !g.slab;
  csc_k.oo = (csc_mir ? 2 : 1)*vgd_n;
  if (csc_em) {
    Kokkos::realloc(csc_k.tl, nmb, id.nx3, id.nx2, id.nx1);
    Kokkos::realloc(csc_tn, nmb, id.nx3, id.nx2, id.nx1);
    Kokkos::realloc(csc_fl, 5);
  }
  // each block's first global shell, and the global zone map (C2's zm, every rank)
  Kokkos::realloc(csc_k.ox, nmb);
  auto oxh = Kokkos::create_mirror_view(csc_k.ox);
  for (int m = 0; m < nmb; ++m) {
    oxh(m) = pm->lloc_eachmb[pmy_pack->gids + m].lx1*id.nx1;
  }
  Kokkos::deep_copy(csc_k.ox, oxh);
  csc_k.n1g = mi.nx1;
  if (csc_zm.is_allocated()) {
    CscZoneMap();
    Kokkos::realloc(csc_gm, nmb, 4, u0.extent_int(2), u0.extent_int(3), u0.extent_int(4));
  }
  CscBuild();   // (the slot maps and the packed arrays, CscPack)
  // the state: from the restart file (cell-sized, csc_rv), else isotropic, I_d = E of u0
  const int nch = CscNch();
  const bool rst = (csc_rv.extent_int(0) == nmb && csc_rv.extent_int(1) == nch);
  auto nx_ = csc_nx;
  auto rv_ = csc_rv;
  auto st_ = csc_k.st;
  auto u0_ = u0;
  par_for("vet_csc_i0", DevExeSpace(), 0, nmb - 1, id.ks, id.ke, id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const int s = st_(m,k,j,i);
    for (int d = 0; d < ((s < 0) ? 0 : (rst ? nch : n)); ++d) {
      nx_(s,d) = rst ? rv_(m,d,k,j,i) : fmax(u0_(m,VET_E,k,j,i), 0.0);
    }
  });
  csc_nxv = true;
  csc_t = -1.0;
  if (global_variable::my_rank == 0) {
    std::cout << "<rad_vet> csc: " << n << " fixed directions, the whole mesh the thin "
              << "zone; state + tables " << 6*n*sizeof(Real) << " B per cell (I^n, I, "
              << "L, X, B, phi)" << (csc_mir ? " + the mirror walls' 2 arrays" : "")
              << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscSeam
//! \brief sp, the phi seam: mu_s(d), the set direction R_z(-s W) n_d (exact, or FATAL:
//! the set's azimuthal period must divide the phi range W), for the shifts s of the band
//! and the readers' window X.  Every seam ghost's direction map must be mu_s (2 pi: the
//! identity), so the seam is a periodic copy; a wedge keeps mu (CscK) for CscReaders

void RadiationVet::CscSeam(const int X, CscGeo &g) {
  // (a layered mesh: nlv row levels; the coarsest row's n3 sets the shifts)
  Mesh *pm = pmy_pack->pmesh;
  int nlv = 1;
  for (int r = 0; r < vgd_nb1 && pm->layered; ++r) {
    nlv = std::max(nlv, __builtin_ctz(pm->LayF(r)) + 1);
  }
  const int n = vgd_n, n3 = g.n3, n3c = n3 >> (nlv - 1);
  const int sm = (X + n3c)/n3c, sh = std::max(sm, (vgd_w + n3c)/n3c);
  const Real w = n3*g.dx3;
  auto dh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_dir);
  std::vector<int> mu((2*sh + 1)*n, -1);
  for (int s = -sh; s <= sh; ++s) {
    const Real c = cos(-s*w), sn = sin(-s*w);
    for (int d = 0; d < n; ++d) {
      const Real rx = c*dh(d,0) - sn*dh(d,1), ry = sn*dh(d,0) + c*dh(d,1);
      for (int e = 0; e < n; ++e) {
        if (rx*dh(e,0) + ry*dh(e,1) + dh(d,2)*dh(e,2) > 1.0 - 1.0e-12) {
          mu[(s + sh)*n + d] = e;
        }
      }
    }
  }
  auto wh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_wall);
  auto mh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_map);
  auto oh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_lg.o);
  // a theta seam: every theta ghost column's interpolation (vgd_m3, vgd_w3; -1: not on
  // this rank), on the global ghost columns (T, K + tg), then the max over the ranks
  // (a layered mesh: per row level lv, rows (lv 2 tg + T); CscGeo Row)
  auto lfh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), g.lf);
  const int tg = g.tg, n3t = n3 + 2*tg;
  const size_t nt = static_cast<size_t>(2*tg*nlv)*n3t*n*3;
  std::vector<int> tm(nt, -1);
  std::vector<Real> tv(nt, -1.0);
  // (the type of a HostMemSpace mirror: on a unified-memory HIP build create_mirror_view
  // keeps the device space)
  decltype(Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_m3.sl)) sl, sw;
  decltype(Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_m3.v)) m3;
  decltype(Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_w3.v)) w3;
  if (tg) {
    if (!vgd_wint) {CscFatal("a theta seam needs vet_gd_wall_interp = true");}
    sl = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_m3.sl);
    sw = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_w3.sl);
    m3 = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_m3.v);
    w3 = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_w3.v);
  }
  int bad = 0;
  for (int m = 0; m < wh.extent_int(0); ++m) {
    const int lv = lfh.extent(0) ? lfh(m,1) : 0, n2r = g.n2 >> lv, n3r = n3 >> lv;
    for (int k = 0; k < wh.extent_int(1); ++k) {
      const int kg = oh(m,1) + k - vgd_w, s = (kg - CscGeo::Wrap(kg, n3r))/n3r;
      for (int j = 0; j < wh.extent_int(2); ++j) {
        const int jg = oh(m,0) + j - vgd_w;
        if (wh(m,k,j) != 1) {continue;}
        if (tg && (jg < 0 || jg >= n2r)) {
          const int T = lv*2*tg + ((jg < 0) ? jg + tg : jg - n2r + tg);
          const size_t c = (static_cast<size_t>(T)*n3t + kg + tg)*n*3;
          for (int q = 0; q < 3*n; ++q) {
            tm[c + q] = m3(sl(m,k,j), q);
            tv[c + q] = w3(sw(m,k,j), q);
          }
          continue;
        }
        bool ok = (jg >= 0 && jg < n2r);   // (a theta-periodic image: never exact)
        for (int d = 0; d < n && ok; ++d) {ok = (mh(m,k,j,d) == mu[(s + sh)*n + d]);}
        bad += ok ? 0 : 1;
      }
    }
  }
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, &bad, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  if (tg) {
    MPI_Allreduce(MPI_IN_PLACE, tm.data(), static_cast<int>(nt), MPI_INT, MPI_MAX,
                  MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, tv.data(), static_cast<int>(nt), MPI_ATHENA_REAL,
                  MPI_MAX, MPI_COMM_WORLD);
  }
#endif
  if (bad != 0) {
    CscFatal("C1 does not cover: " + std::to_string(bad) + " seam ghost columns whose "
             "direction maps are not the exact turn of the set (a phi range the set's "
             "azimuthal period does not divide)");
  }
  csc_k.n = n;
  if (tg) {
    // the adjoint lists: per (column, d) the reader directions e and their weight on d
    // (summed over the 3 entries in t order) times w_e / w_d, the quadrature weights (the
    // energy e receives is d's loss); columns no block reads are empty
    std::vector<int> ta(nt/3 + 1, 0), te;
    std::vector<Real> tw;
    for (size_t c = 0; c < nt/(3*n); ++c) {
      std::vector<std::vector<std::pair<int, Real>>> ls(n);
      for (int e = 0; e < n; ++e) {
        for (int t = 0; t < 3; ++t) {
          const int d = tm[(c*n + e)*3 + t];
          const Real w = tv[(c*n + e)*3 + t];
          if (d < 0 || !(w > 0.0)) {continue;}
          if (!ls[d].empty() && ls[d].back().first == e) {
            ls[d].back().second += w;
          } else {
            ls[d].emplace_back(e, w);
          }
        }
      }
      for (int d = 0; d < n; ++d) {
        for (auto &p : ls[d]) {
          te.push_back(p.first);
          tw.push_back(p.second*dh(p.first,3)/dh(d,3));
        }
        ta[c*n + d + 1] = static_cast<int>(te.size());
      }
    }
    auto cp = [](auto &dv, const auto &v, const char *nm) {
      dv = std::decay_t<decltype(dv)>(std::string(nm), v.size());
      auto h = Kokkos::create_mirror_view(dv);
      for (size_t q = 0; q < v.size(); ++q) {h(q) = v[q];}
      Kokkos::deep_copy(dv, h);
    };
    cp(csc_k.ta, ta, "csc_ta");
    cp(csc_k.te, te, "csc_te");
    cp(csc_k.tw, tw, "csc_tw");
    cp(csc_k.tm, tm, "csc_tm");
    cp(csc_k.tv, tv, "csc_tv");
    if (global_variable::my_rank == 0) {
      std::printf("<rad_vet> csc theta seam: %zu interpolated reads (adjoint lists) "
                  "on %d ghost rows\n", te.size(), 2*tg*nlv);
    }
  }
  if (g.sm == 0) {return;}
  g.sm = csc_k.g.sm = sm;
  Kokkos::realloc(csc_k.mu, 2*sm + 1, n);
  auto uh = Kokkos::create_mirror_view(csc_k.mu);
  for (int s = -sm; s <= sm; ++s) {
    for (int d = 0; d < n; ++d) {uh(s + sm, d) = mu[(s + sh)*n + d];}
  }
  Kokkos::deep_copy(csc_k.mu, uh);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscTrig
//! \brief the gather's static tables (HRGATHER): sp, the sin / cos of the rows' and
//! columns' angles CscVisit forms (centre, corners, sub-rays), on every row and column
//! within X + 2 of the mesh (a phi wedge: of its sm images); and the sub-ray count S of
//! each active (cell, direction), by CscVisit's rule with the mesh's shell flags.  Same
//! expressions as inline, so every visit gives the same bits with or without them

void RadiationVet::CscTrig(const int X) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, ie = id.ie, nx1 = id.nx1, nx2 = id.nx2, nx3 = id.nx3, n = vgd_n;
  const int nmb = pmy_pack->nmb_thispack;
  CscGeo &g = csc_k.g;
  if (!g.slab && !g.cs) {
    const int M = X + 2 + g.tg, nt = 2*(CscGeo::To(8, 7) + 1);
    g.tj0 = -M;
    g.tk0 = -g.sm*g.n3 - M;
    Kokkos::realloc(g.tj, g.n2 + 2*M, nt);
    Kokkos::realloc(g.tk, (2*g.sm + 1)*g.n3 + 2*M, nt);
    const CscGeo h = g;
    for (int c = 0; c < 2; ++c) {
      auto t_ = c ? g.tk : g.tj;
      const int r0 = c ? g.tk0 : g.tj0;
      par_for("vet_csc_trig", DevExeSpace(), 0, t_.extent_int(0) - 1,
      KOKKOS_LAMBDA(const int r) {
        const Real th = c ? h.Ph(r + r0) : h.Th(r + r0), dx = c ? h.dx3 : h.dx2;
        t_(r,0) = sin(th);
        t_(r,1) = cos(th);
        const Real tl = th - 0.5*dx, th1 = th + 0.5*dx;
        t_(r,2) = sin(tl);
        t_(r,3) = cos(tl);
        t_(r,4) = sin(th1);
        t_(r,5) = cos(th1);
        for (int S = 2; S <= 8; ++S) {
          for (int sa = 0; sa < S; ++sa) {
            const Real a = (sa + 0.5)/S - 0.5;
            const Real tq = th + a*dx;
            t_(r,2*CscGeo::To(S, sa)) = sin(tq);
            t_(r,2*CscGeo::To(S, sa)+1) = cos(tq);
          }
        }
      });
    }
  }
  if (g.slab) return;
  if (g.cs) {
    Kokkos::realloc(g.rq, g.n2*g.n3, 3);
    auto rq_ = g.rq;
    const CscGeo h = g;
    par_for("vet_csc_rq", DevExeSpace(), 0, g.n3 - 1, 0, g.n2 - 1,
    KOKKOS_LAMBDA(const int kg, const int jg) {
      Real q[3];
      h.Rh(jg, kg, 0.0, 0.0, q);
      for (int c = 0; c < 3; ++c) {rq_(kg*h.n2 + jg, c) = q[c];}
    });
  }
  Kokkos::realloc(csc_k.sv, nmb, nx3, nx2, nx1, n);
  csc_k.so = vgd_lg.o;
  {   // (the blocks of each x1 row of this rank by their global lateral cells)
    auto oh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_lg.o);
    auto xh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), csc_k.ox);
    std::vector<int> rows;
    Kokkos::realloc(csc_k.gr, nmb);
    auto grh = Kokkos::create_mirror_view(csc_k.gr);
    for (int m = 0; m < nmb; ++m) {
      const auto it = std::find(rows.begin(), rows.end(), static_cast<int>(xh(m)));
      grh(m) = static_cast<int>(it - rows.begin());
      if (it == rows.end()) rows.push_back(xh(m));
    }
    Kokkos::deep_copy(csc_k.gr, grh);
    Kokkos::realloc(csc_k.gm, rows.size(), g.n3, g.n2);
    auto gmh = Kokkos::create_mirror_view(csc_k.gm);
    Kokkos::deep_copy(gmh, -1);
    for (int m = 0; m < nmb; ++m) {
      for (int k = 0; k < nx3; ++k) {
        for (int j = 0; j < nx2; ++j) {
          const int K = oh(m,1) + k, J = oh(m,0) + j;
          if (K >= 0 && K < g.n3 && J >= 0 && J < g.n2) gmh(grh(m),K,J) = m;
        }
      }
    }
    Kokkos::deep_copy(csc_k.gm, gmh);
  }
  auto sv_ = csc_k.sv;
  auto dir_ = vgd_dir;
  auto x1f_ = vgd_x1f;
  auto o_ = vgd_lg.o;
  auto cx1v = (vgd_slab == 1) ? vgd_sx1v : pmy_pack->pcoord->x1v;
  auto cx1f = (vgd_slab == 1) ? vgd_sx1f : pmy_pack->pcoord->xx1f;
  // (and the gathers' donor boxes for CscBuild's readers, freed after it)
  Kokkos::realloc(csc_k.rb, nmb, nx3, nx2, nx1, 5*n);
  auto rb_ = csc_k.rb;
  const CscGeo h = g;
  par_for("vet_csc_sv", DevExeSpace(), 0, nmb - 1, 0, nx3 - 1, 0, nx2 - 1, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const int jg = o_(m,0) + j, kg = o_(m,1) + k;
    for (int d = 0; d < n; ++d) {
      int jb, kb, jl = 1 << 20, jh = -(1 << 20), kl = 1 << 20, kh = -(1 << 20), sh = 0;
      sv_(m,k,j,i-is,d) = static_cast<uint8_t>(
          CscVisitS(h, dir_(d,0), dir_(d,1), dir_(d,2), m, i, jg, kg,
                    ((x1f_(m) & 1) != 0) && i == is, ((x1f_(m) & 2) != 0) && i == ie,
                    cx1v, cx1f, 0, jb, kb,
                    [&](const int iu, const int J, const int K, const Real) {
        if (iu < 0) return;
        jl = (J - jg < jl) ? J - jg : jl;
        jh = (J - jg > jh) ? J - jg : jh;
        kl = (K - kg < kl) ? K - kg : kl;
        kh = (K - kg > kh) ? K - kg : kh;
        if (iu - i + 1 >= 0 && iu - i + 1 <= 2) {
          sh |= 1 << (iu - i + 1);
        } else {
          sh = 64;
        }
      }));
      const int o = 5*d;
      const bool ok = (sh < 64) && (sh == 0 || (jl > -127 && jh < 127 && kl > -127 &&
                                                kh < 127));
      rb_(m,k,j,i-is,o) = ok ? static_cast<int8_t>(sh ? jl : 0) : -128;
      rb_(m,k,j,i-is,o+1) = static_cast<int8_t>(ok ? (sh ? jh : -1) : 0);
      rb_(m,k,j,i-is,o+2) = static_cast<int8_t>(ok ? (sh ? kl : 0) : 0);
      rb_(m,k,j,i-is,o+3) = static_cast<int8_t>(ok ? (sh ? kh : -1) : 0);
      rb_(m,k,j,i-is,o+4) = static_cast<int8_t>(ok ? sh : 0);
    }
  });
  // the S > 1 sub-rays' feet (CscFeet): shell l's in (m, k, j, d) order from fh(l), all
  // of them when within hrflux_table_mb (once), else a window of shells per use
  Kokkos::realloc(csc_k.fo, nmb, nx3, nx2, nx1, n);
  Kokkos::realloc(csc_k.fh, nx1 + 1);
  Kokkos::realloc(csc_k.fw, 2);
  auto fo_ = csc_k.fo;
  const int nsh = nmb*nx3*nx2*n;
  csc_fh.assign(nx1 + 1, 0);
  int64_t mx = 0;
  for (int l = 0; l < nx1; ++l) {
    int64_t c = 0;
    Kokkos::parallel_scan("vet_csc_fo", Kokkos::RangePolicy<>(DevExeSpace(), 0, nsh),
    KOKKOS_LAMBDA(const int x, int64_t &a, const bool fin) {
      int t = x;
      const int d = t % n;
      t /= n;
      const int j = t % nx2;
      t /= nx2;
      const int k = t % nx3, m = t/nx3;
      const int S = sv_(m,k,j,l,d);
      if (fin) {fo_(m,k,j,l,d) = (S > 1) ? static_cast<int>(a) : -1;}
      a += (S > 1) ? S*S : 0;
    }, c);
    csc_fh[l + 1] = csc_fh[l] + c;
    mx = std::max(mx, c);
  }
  auto fhh = Kokkos::create_mirror_view(csc_k.fh);
  for (int l = 0; l <= nx1; ++l) {fhh(l) = csc_fh[l];}
  Kokkos::deep_copy(csc_k.fh, fhh);
  const int64_t cap = std::max(mx, std::min(csc_fh[nx1],
                               static_cast<int64_t>(hr_tmb*1048576.0/(5*sizeof(Real)))));
  Kokkos::realloc(csc_k.ft, 5*cap);
  csc_fw0 = csc_fw1 = 0;
  Kokkos::deep_copy(csc_k.fw, 0);
  if (cap > 0 && csc_fh[nx1] <= cap) {CscFeet(0, nx1 - 1);}
  if (global_variable::my_rank == 0) {
    std::printf("<rad_vet> csc sub-ray feet (S > 1, rank 0): %lld, %s\n",
                static_cast<long long>(csc_fh[nx1]), (csc_fh[nx1] <= cap) ?
                "all held (once)" : "a window of shells (hrflux_table_mb)");
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscFeet
//! \brief the S > 1 sub-rays' feet of local shells l0 .. l1 into the window csc_k.ft
//! (CscTrig): kept when they are there, else the window refilled around them (fenced:
//! no kernel reads it meanwhile).  Every visit reads them or traces the same feet

void RadiationVet::CscFeet(const int l0, const int l1) {
  if (csc_k.ft.extent(0) == 0) return;
  const int nx1 = static_cast<int>(csc_fh.size()) - 1;
  const int a0 = std::max(l0, 0), b0 = std::min(l1, nx1 - 1);
  if (a0 > b0 || (csc_fh[a0] >= csc_fw0 && csc_fh[b0 + 1] <= csc_fw1)) return;
  const int64_t cap = static_cast<int64_t>(csc_k.ft.extent(0))/5;
  // (from a0 on, then outward both ways while it fits)
  int a = a0, b = a0;
  bool grow = true;
  while (grow) {
    grow = false;
    if (b + 1 < nx1 && csc_fh[b + 2] - csc_fh[a] <= cap) {++b; grow = true;}
    if (a > 0 && csc_fh[b + 1] - csc_fh[a - 1] <= cap) {--a; grow = true;}
  }
  Kokkos::fence();
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int is = id.is, ie = id.ie, nx2 = id.nx2, nx3 = id.nx3, n = vgd_n;
  const int nmb = pmy_pack->nmb_thispack;
  const int64_t base = csc_fh[a];
  auto sv_ = csc_k.sv;
  auto fo_ = csc_k.fo;
  auto fh_ = csc_k.fh;
  auto ft_ = csc_k.ft;
  auto dir_ = vgd_dir;
  auto x1f_ = vgd_x1f;
  auto o_ = vgd_lg.o;
  auto cx1v = (vgd_slab == 1) ? vgd_sx1v : pmy_pack->pcoord->x1v;
  auto cx1f = (vgd_slab == 1) ? vgd_sx1f : pmy_pack->pcoord->xx1f;
  const CscGeo h = csc_k.g;
  par_for("vet_csc_feet", DevExeSpace(), 0, nmb - 1, 0, nx3 - 1, 0, nx2 - 1, is + a,
          is + b, KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    for (int d = 0; d < n; ++d) {
      const int o = fo_(m,k,j,i-is,d);
      if (o < 0) continue;
      int jb, kb;
      CscVisitF(h, dir_(d,0), dir_(d,1), dir_(d,2), m, i, o_(m,0) + j, o_(m,1) + k,
                ((x1f_(m) & 1) != 0) && i == is, ((x1f_(m) & 2) != 0) && i == ie, cx1v,
                cx1f, sv_(m,k,j,i-is,d), nullptr, &ft_(5*(fh_(i-is) + o - base)), jb, kb,
                [&](const int, const int, const int, const Real) {});
    }
  });
  csc_fw0 = base;
  csc_fw1 = csc_fh[b + 1];
  auto fwh = Kokkos::create_mirror_view(csc_k.fw);
  fwh(0) = csc_fw0;
  fwh(1) = csc_fw1;
  Kokkos::deep_copy(csc_k.fw, fwh);
  Kokkos::fence();
}

//----------------------------------------------------------------------------------------
//! \fn int RadiationVet::CscBin
//! \brief the sp sweep's S > 1 items of local shell l among codes c0 .. c1 - 1 of a pass
//! list (CscTrig's sv), for their own launch on kCscLanes lanes each (CscLanes); built
//! once per list range for every inner shell.  -1: none binned (the first and the last
//! shell, whose shell flags the table may not share; no table; not CUDA)

int RadiationVet::CscBin(const DvceArray1D<int> &cl, const int c0, const int c1,
                         const int l, const int n1, const int ks, const int js,
                         const int nkj, const int nj) {
#if defined(KOKKOS_ENABLE_CUDA)
  if (!csc_k.on || csc_k.sv.extent(0) == 0 || l < 1 || l > n1 - 2) return -1;
  const std::array<int64_t, 3> key = {reinterpret_cast<int64_t>(cl.data()), c0, c1};
  auto it = csc_bin.find(key);
  if (it == csc_bin.end()) {
    std::vector<int> off(n1 + 1, 0);
    auto sv_ = csc_k.sv;
    const int n = vgd_n;
    auto pick = KOKKOS_LAMBDA(const int c, const int lq) {
      int t = cl(c);
      const int d = t % n;
      t /= n;
      const int m = t/nkj;
      t -= m*nkj;
      return sv_(m,t/nj,t % nj,lq,d) > 1;
    };
    for (int lq = 1; lq <= n1 - 2; ++lq) {
      int cnt = 0;
      Kokkos::parallel_reduce("vet_csc_binn",
                              Kokkos::RangePolicy<>(DevExeSpace(), c0, c1),
      KOKKOS_LAMBDA(const int c, int &a) {a += pick(c, lq) ? 1 : 0;}, cnt);
      off[lq + 1] = off[lq] + cnt;
    }
    off[n1] = off[n1 - 1];
    DvceArray1D<int> b("csc_bin", std::max(off[n1], 1));
    for (int lq = 1; lq <= n1 - 2; ++lq) {
      const int o = off[lq];
      int cnt = 0;
      Kokkos::parallel_scan("vet_csc_bins", Kokkos::RangePolicy<>(DevExeSpace(), c0, c1),
      KOKKOS_LAMBDA(const int c, int &a, const bool fin) {
        if (pick(c, lq)) {
          if (fin) {b(o + a) = cl(c);}
          a += 1;
        }
      }, cnt);
    }
    Kokkos::fence();
    it = csc_bin.emplace(key, std::make_pair(b, off)).first;
  }
  return it->second.second[l + 1] - it->second.second[l];
#else
  return -1;
#endif
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscBuild
//! \brief the loss table: for each (cell u, direction), the cells c whose upwind
//! stencil holds u lie near u's forward point on the downstream shell (or, for a turned
//! ray, its own); each candidate's gather is recomputed with the sweep's rule (CscVisit)
//! and V_c w_cu/ds_c summed in a fixed order.  Candidates beyond the mesh give the
//! outflow X.  The inflow source B of the inner (emit, beams) and top (bath) faces.  A
//! global check: sum_u V_u (L - X)_u = sum_c V_c sum_u w_cu/ds_c (FATAL if a reader
//! was missed)

void RadiationVet::CscBuild() {
  Mesh *pm = pmy_pack->pmesh;
  auto &id = pm->mb_indcs;
  const int is = id.is, ie = id.ie, js = id.js, ks = id.ks;
  const int nx1 = id.nx1, nx2 = id.nx2, nx3 = id.nx3, n = vgd_n;
  const int nmb = pmy_pack->nmb_thispack;
  CscGeo g = csc_k.g;
  auto dir_ = vgd_dir;
  auto x1f_ = vgd_x1f;
  auto o_ = vgd_lg.o;
  auto cx1v = (vgd_slab == 1) ? vgd_sx1v : pmy_pack->pcoord->x1v;
  if (g.cs) {   // (the cs sweep's pass lists come from vgd_mr: CscVisit's Mr must agree;
                // every set, CscRotate)
    auto mr_ = vgd_mr;
    const int w = vgd_w, nd = vgd_n;
    int bad = 0;
    Kokkos::parallel_reduce("vet_csc_csmr", Kokkos::MDRangePolicy<Kokkos::Rank<4>>(
        DevExeSpace(), {0, 0, 0, 0}, {nmb, nx3, nx2, nd}),
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int d, int &b) {
      const Real mg = g.Mr(dir_(d,0), dir_(d,1), dir_(d,2), o_(m,0) + j, o_(m,1) + k);
      if ((mg < 0.0) != (mr_(m,k+w,j+w,d) < 0.0)) {++b;}
    }, Kokkos::Sum<int>(bad));
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, &bad, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
#endif
    if (bad != 0) {
      CscFatal(std::to_string(bad) + " (cell, direction)s whose pass (n . r_hat < 0) "
               "differs between the cs sweep's table and the gather");
    }
  }
  auto cx1f = (vgd_slab == 1) ? vgd_sx1f : pmy_pack->pcoord->xx1f;
  const bool mir = csc_mir;
  // inflow: emit at the inner face (VetBathLo), the slab's boundary beams, the top bath
  const bool emi = VetBcEmit();
  // (hrflux at a flux inner face: unit shares, csc_bs; CscSource puts the diffusion
  // limit's half range in)
  const bool hfx = csc_hr && !emi && ibc_x1min == VET_IBC_FLUX;
  const Real iem = hfx ? 1.0 : (emi ? VetBathLo() : 0.0);
  const Real itop = (vgd_tbath && ibc_x1max == VET_IBC_MARSHAK) ? iebath_x1max : 0.0;
  auto bmi_ = ibm_i;
  const int bmn = (vgd_slab == 1) ? ibm_nr : 0;
  const Kokkos::Array<int, 4> bmr = {ibm_ray[0], ibm_ray[1], ibm_ray[2], ibm_ray[3]};
  const int nkji = nx3*nx2*nx1;
  // every donor within the band (its depth vgd_w, widened by vgd_xr = csc_xr) of the
  // reader's own column
  int need = 0;
  Kokkos::realloc(csc_k.rx, csc_k.n1g, n);
  auto rx_ = csc_k.rx;
  auto ox_ = csc_k.ox;
  Kokkos::parallel_reduce("vet_csc_xr", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          nmb*n*nkji),
  KOKKOS_LAMBDA(const int idx, int &mx) {
    int t = idx;
    const int i = t % nx1 + is;
    t /= nx1;
    const int j = t % nx2;
    t /= nx2;
    const int k = t % nx3;
    t /= nx3;
    const int d = t % n, m = t/n;
    int jb, kb, e = 0;
    CscVisit(g, dir_(d,0), dir_(d,1), dir_(d,2), m, i, o_(m,0) + j, o_(m,1) + k,
             ((x1f_(m) & 1) != 0) && i == is, ((x1f_(m) & 2) != 0) && i == ie, cx1v,
             cx1f, jb, kb, [&](const int iu, const int J, const int K, const Real) {
      if (iu < 0) {return;}
      const int x = g.Dist(o_(m,0) + j, o_(m,1) + k, J, K);
      e = (x > e) ? x : e;
    });
    mx = (e > mx) ? e : mx;
    Kokkos::atomic_max(&rx_(ox_(m) + i - is, d), e);
  }, Kokkos::Max<int>(need));
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, &need, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  {
    auto rh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), rx_);
    MPI_Allreduce(MPI_IN_PLACE, rh.data(), static_cast<int>(rh.size()), MPI_INT, MPI_MAX,
                  MPI_COMM_WORLD);
    Kokkos::deep_copy(rx_, rh);
  }
#endif
  if (global_variable::my_rank == 0) {
    std::printf("<rad_vet> csc footprints: donors up to %d cells from the reader's column "
                "(band %d, csc_xr %d)\n", need, vgd_w, vgd_xr);
  }
  if (need > vgd_w) {
    CscFatal("the footprints reach " + std::to_string(need) + " cells, beyond the band (" +
             std::to_string(vgd_w) + "); raise <rad_vet>/csc_xr by the difference");
  }
  const int X = need + csc_reach;   // (the candidate window)
  csc_rzx = X;
  if (!g.slab && !g.cs) {CscSeam(X, g);}
  CscTrig(X);
  g = csc_k.g;
  CscPack();
  auto lt_ = csc_lt, xt_ = csc_xt, bt_ = csc_bt, lz_ = csc_lz, xw_ = csc_xw, bw_ = csc_bw;
  auto lh_ = csc_lh;
  const bool hr = csc_hr;
  const CscK ck_ = csc_k;
  repro::ReproVal<4> v;
  Kokkos::parallel_reduce("vet_csc_loss", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          nmb*n*nkji),
  KOKKOS_LAMBDA(const int idx, repro::ReproVal<4> &a) {
    int t = idx;
    const int i = t % nx1 + is;
    t /= nx1;
    const int j = t % nx2;
    t /= nx2;
    const int k = t % nx3;
    t /= nx3;
    const int d = t % n, m = t/n;
    const Real nx = dir_(d,0), ny = dir_(d,1), nz = dir_(d,2);
    const int ju = o_(m,0) + j, ku = o_(m,1) + k;
    const bool fst = (x1f_(m) & 1) != 0, tp = (x1f_(m) & 2) != 0;
    const Real vu = g.Row(g.Lv(m, i)).Vol(cx1f, m, i, ju, ku);   // (the row's, CscGeo)
    const int sd = ck_.sd(m,k+ks,j+js,i), st = ck_.st(m,k+ks,j+js,i);
    // own gather: the inflow source B, the row sum ar, the share without a donor bu
    Real b = 0.0, ar = 0.0, bu = 0.0, bw = 0.0;
    int jb, kb;
    CscVisit(g, nx, ny, nz, m, i, ju, ku, fst && i == is, tp && i == ie, cx1v, cx1f, jb,
             kb, [&](const int iu, const int, const int, const Real w) {
      if (iu == -2) {
        Real e = iem;
        for (int q = 0; q < bmn; ++q) {
          if (d == bmr[q]) {e += bmi_(m,q,(bmi_.extent_int(2) > 1) ? k : 0,j);}
        }
        b += w*e;
      } else if (iu == -3) {
        b += w*itop;
      }
      if (iu < 0) {
        bu += w;
      } else {
        ar += w;
      }
      if (iu == -4) {bw += w;}
    });
    a.s[1].Add(vu*ar*dir_(d,3));   // (energy: the quadrature weight)
    if (mir && sd >= 0) {bw_(sd,d) = bw;}
    if (sd >= 0) {bt_(sd,d) = b;}
    Real cs = 0.0, xs = 0.0, zs = 0.0, ws = 0.0, ch = 0.0, cl = 0.0;
    const int ig0 = ck_.ox(m) - is;
    const bool udom = ck_.Dom(ig0 + i, ju, ku);
    CscReaders(ck_, dir_, d, m, i, ju, ku, is, ie, fst, tp, X, cx1v, cx1f,
               [&](const int ic, const int jc, const int kc, const Real x, const bool vsh,
                   const bool vl) {
      // (hrflux: the readers in the shell above, below, or beyond the mesh there; not
      // beyond a theta wall, whose share stays with u, HrShapesSph)
      if (ic > i && (vsh || !vl)) {ch += x;}
      if (ic < i && (vsh || !vl)) {cl += x;}
      if (vsh || vl) {
        xs += x;
        if (vl && !vsh) {ws += x;}   // (beyond a theta wall)
      } else {
        cs += x;
        if (ck_.Dom(ig0 + ic, jc, kc) != udom) {zs += x;}   // (the other zone)
      }
    });
    if (sd >= 0) {
      lt_(sd,d) = (cs + xs)/vu;
      xt_(sd,d) = xs/vu;
      if (mir) {xw_(sd,d) = ws/vu;}
      if (hr) {
        lh_(sd,d) = ch/vu;
        lh_(sd,n+d) = cl/vu;
      }
    }
    if (st >= 0 && lz_.extent(0)) {lz_(st,d) = zs/vu;}
    a.s[0].Add(cs*dir_(d,3));
    // well-balance of a uniform field: a steady I = 1 gives I_c = 1/(L_c ds_c) in a cell
    // with all corners inside and no outflow
    if (bu == 0.0 && ar > 0.0 && xs == 0.0) {
      const Real e = cs/vu/ar - 1.0;
      a.s[2].Add(e*e);
      a.s[3].Add(1.0);
      a.mx = fmax(a.mx, fabs(e));
    }
  }, repro::ReproRed<4, Kokkos::HostSpace>(v));
  csc_k.rb = decltype(csc_k.rb)();   // (CscTrig's boxes: this table's only)
  repro::AllMerge(v.s, 4, &v.mx);
  const Real col = v.s[0].Value(), gat = v.s[1].Value();
  if (global_variable::my_rank == 0) {
    std::printf("<rad_vet> csc loss table: sum w V L_interior %.17e, sum w V gather "
                "%.17e (rel %.3e); unbalanced column/row - 1 max %.3e rms %.3e over %.0f "
                "interior (cell, direction)\n", col, gat,
                fabs(col - gat)/fmax(gat, 1.0e-300), v.mx,
                sqrt(v.s[2].Value()/fmax(v.s[3].Value(), 1.0)), v.s[3].Value());
  }
  if (fabs(col - gat) > 1.0e-12*gat) {
    CscFatal("the loss table missed readers of some cells (the adjoint is not the "
             "gather's: energy would not be conserved); raise <rad_vet>/csc_reach");
  }
  if (!hfx) return;
  Kokkos::realloc(csc_bs, nmb, nx3, nx2, n);
  auto bs_ = csc_bs;
  par_for("vet_csc_bs", DevExeSpace(), 0, nmb - 1, 0, nx3 - 1, 0, nx2 - 1, 0, n - 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int d) {
    const int sd = ck_.sd(m,k+ks,j+js,is);
    bs_(m,k,j,d) = ((x1f_(m) & 1) != 0 && sd >= 0) ? bt_(sd,d) : 0.0;
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscZoneMap
//! \brief the global zone map csc_k.zg (int8 per global cell, 1 DOM) from csc_zm (C2)

void RadiationVet::CscZoneMap() {
  Mesh *pm = pmy_pack->pmesh;
  auto &id = pm->mb_indcs;
  auto &mi = pm->mesh_indcs;
  const int nmb = pmy_pack->nmb_thispack;
  auto oxh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), csc_k.ox);
  auto zh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), csc_zm);
  auto oh = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_lg.o);
  std::vector<int8_t> z(static_cast<size_t>(mi.nx1)*mi.nx2*mi.nx3, 0);
  for (int m = 0; m < nmb; ++m) {
    for (int k = 0; k < id.nx3; ++k) {
      for (int j = 0; j < id.nx2; ++j) {
        for (int i = 0; i < id.nx1; ++i) {
          const size_t c = (static_cast<size_t>(oh(m,1) + k)*mi.nx2 + oh(m,0) + j)*
                           mi.nx1 + oxh(m) + i;
          z[c] = (zh(m,k+id.ks,j+id.js,i+id.is) != 0) ? 1 : 0;
        }
      }
    }
  }
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, z.data(), static_cast<int>(z.size()), MPI_INT8_T, MPI_MAX,
                MPI_COMM_WORLD);
#endif
  Kokkos::realloc(csc_k.zg, z.size());
  auto zgh = Kokkos::create_mirror_view(csc_k.zg);
  for (size_t c = 0; c < z.size(); ++c) {zgh(c) = z[c];}
  Kokkos::deep_copy(csc_k.zg, zgh);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscPack
//! \brief the slot maps of csc_k.zg (felim3/DESIGN.md sect. 13): sd numbers the DOM
//! cells, st these and the MOM cells with a DOM cell among shells i -+ 1 and X + 1 rows
//! and columns either side (X = csc_rzx: every DOM reader of the cell and every DOM donor
//! of its gather G), per MeshBlock in (k, j, i) order, i fastest.  Every packed array is
//! made anew at its count and the surviving slots copied (the rest 0), so values never
//! depend on the history (CscRzFlip keeps the old handles); csc_ps with zones

void RadiationVet::CscPack() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n = vgd_n, nch = CscNch();
  const int is = id.is, js = id.js, ks = id.ks, nx1 = id.nx1, nx2 = id.nx2, nx3 = id.nx3;
  const int X = csc_rzx, n1g = csc_k.n1g;
  const CscK ck_ = csc_k;
  auto o_ = vgd_lg.o;
  DvceArray4D<int> mp[2] = {
      DvceArray4D<int>("csc_sd", nmb, u0.extent_int(2), u0.extent_int(3), u0.extent_int(4)),
      DvceArray4D<int>("csc_st", nmb, u0.extent_int(2), u0.extent_int(3), u0.extent_int(4))};
  auto sd = mp[0], st = mp[1];
  Kokkos::deep_copy(sd, -1);
  Kokkos::deep_copy(st, -1);
  par_for("vet_csc_slot", DevExeSpace(), 0, nmb - 1, id.ks, id.ke, id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const int ig = ck_.ox(m) + i - is, jg = o_(m,0) + j - js, kg = o_(m,1) + k - ks;
    bool t = ck_.Dom(ig, jg, kg);
    sd(m,k,j,i) = t ? 1 : 0;
    const int nk = (ck_.g.slab && !ck_.g.z3) ? 0 : X + 1;
    for (int ic = ig - 1; ic <= ig + 1 && !t; ++ic) {
      for (int kw = kg - nk; kw <= kg + nk && !t; ++kw) {
        for (int jw = jg - X - 1; jw <= jg + X + 1 && !t; ++jw) {
          t = ic >= 0 && ic < n1g && !ck_.g.Out(jw, kw) && ck_.Dom(ic, jw, kw);
        }
      }
    }
    st(m,k,j,i) = t ? 1 : 0;
  });
  // the slots: an exclusive scan of the flags in place
  int cnt[2] = {0, 0};
  for (int q = 0; q < 2; ++q) {
    auto a = mp[q];
    Kokkos::parallel_scan("vet_csc_scan", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          nmb*nx3*nx2*nx1),
    KOKKOS_LAMBDA(const int idx, int &u, const bool fin) {
      const int i = idx % nx1 + is, j = (idx/nx1) % nx2 + js;
      const int k = (idx/(nx1*nx2)) % nx3 + ks, m = idx/(nx1*nx2*nx3);
      const int f = a(m,k,j,i);
      if (fin) {a(m,k,j,i) = f ? u : -1;}
      u += f;
    }, cnt[q]);
  }
  // repack (q: 0 on sd, 1 on st; w channels)
  const bool zn = csc_zm.is_allocated();
  struct {DvceArray2D<Real> *a; int q, w; bool on;} pk[11] = {
      {&csc_in, 1, nch, true}, {&csc_nx, 1, nch, true}, {&csc_lz, 1, n, zn},
      {&csc_ps, 1, n, zn}, {&csc_lt, 0, n, true}, {&csc_xt, 0, n, true},
      {&csc_bt, 0, n, true}, {&csc_ph, 0, n, true}, {&csc_xw, 0, n, csc_mir},
      {&csc_bw, 0, n, csc_mir}, {&csc_lh, 0, 2*n, csc_hr}};
  for (auto &p : pk) {
    if (!p.on) continue;
    DvceArray2D<Real> b("csc_pk", cnt[p.q], p.w), a = *p.a;
    auto om = p.q ? ck_.st : ck_.sd, nm = mp[p.q];
    const int w = p.w;
    if (a.is_allocated() && om.is_allocated() && a.extent_int(1) == w) {
      par_for("vet_csc_repack", DevExeSpace(), 0, nmb - 1, id.ks, id.ke, id.js, id.je, id.is,
              id.ie,
      KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
        const int so = om(m,k,j,i), sn = nm(m,k,j,i);
        for (int c = 0; c < ((so < 0 || sn < 0) ? 0 : w); ++c) {b(sn,c) = a(so,c);}
      });
    }
    *p.a = b;
  }
  csc_k.sd = sd;
  csc_k.st = st;
  csc_nst = cnt[1];
  // the footprint: DOM cells, the packed arrays (C1's and csc_ps), the two maps
  double v[4] = {static_cast<double>(cnt[0]), static_cast<double>(nmb)*nx3*nx2*nx1,
                 8.0*(cnt[1]*(2.0*nch + n*(zn ? 2.0 : 0.0)) +
                      cnt[0]*n*((csc_mir ? 6.0 : 4.0) + (csc_hr ? 2.0 : 0.0))),
                 8.0*sd.size()};
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, v, 4, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
#endif
  if (global_variable::my_rank == 0) {
    std::printf("CSC memory: DOM cells %.0f (fraction %.4f), packed state+tables %.3f MB, "
                "maps %.3f MB\n", v[0], v[0]/v[1], v[2]/1048576.0, v[3]/1048576.0);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscUnpack
//! \brief the restart's cell-sized csc_nx: csc_rv(m, d, k, j, i) (0 without a slot and at
//! the ghosts, as the cell-sized state held); before CscInit (a restart's read) csc_rv
//! is the file's

void RadiationVet::CscUnpack() {
  if (!csc_k.st.is_allocated()) return;
  const int nmb = pmy_pack->nmb_thispack, nch = csc_nx.extent_int(1);
  const int c3 = u0.extent_int(2), c2 = u0.extent_int(3), c1 = u0.extent_int(4);
  if (csc_rv.extent_int(0) != nmb || csc_rv.extent_int(1) != nch) {
    Kokkos::realloc(csc_rv, nmb, nch, c3, c2, c1);
  }
  auto rv_ = csc_rv;
  auto nx_ = csc_nx;
  auto st_ = csc_k.st;
  par_for("vet_csc_unpack", DevExeSpace(), 0, nmb - 1, 0, nch - 1, 0, c3 - 1, 0, c2 - 1, 0,
          c1 - 1,
  KOKKOS_LAMBDA(const int m, const int d, const int k, const int j, const int i) {
    const int s = st_(m,k,j,i);
    rv_(m,d,k,j,i) = (s < 0) ? 0.0 : nx_(s,d);
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscRezone
//! \brief C4 (felim3/DESIGN.md sect. 11.5), after C2b changed csc_zm: the new global map,
//! the slots (CscPack), and the loss share to other-zone readers csc_lz (x phi; 1 at a
//! MOM cell) of every (cell, direction) whose reader window holds a cell that changed zone
//! (the build's reader search, the rest of the tables is geometric: a cell new to the DOM
//! zone has none here, CscBuild makes them)

void RadiationVet::CscRezone() {
  Mesh *pm = pmy_pack->pmesh;
  auto &id = pm->mb_indcs;
  const int is = id.is, ie = id.ie, nx1 = id.nx1, nx2 = id.nx2, nx3 = id.nx3, n = vgd_n;
  const int nmb = pmy_pack->nmb_thispack, js = id.js, ks = id.ks;
  Kokkos::View<int8_t*, DevMemSpace> zo("csc_zg_old", csc_k.zg.extent(0));
  Kokkos::deep_copy(zo, csc_k.zg);
  CscZoneMap();
  CscPack();
  const CscK ck_ = csc_k;
  const CscGeo g = csc_k.g;
  auto dir_ = vgd_dir;
  auto x1f_ = vgd_x1f;
  auto o_ = vgd_lg.o;
  auto cx1v = (vgd_slab == 1) ? vgd_sx1v : pmy_pack->pcoord->x1v;
  auto cx1f = (vgd_slab == 1) ? vgd_sx1f : pmy_pack->pcoord->xx1f;
  auto lz_ = csc_lz, ph_ = csc_ph;
  const int X = csc_rzx, n1g = csc_k.n1g;
  int nre = 0;
  Kokkos::parallel_reduce("vet_csc_rezone", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          nmb*n*nx3*nx2*nx1),
  KOKKOS_LAMBDA(const int idx, int &cnt) {
    int t = idx;
    const int i = t % nx1 + is;
    t /= nx1;
    const int j = t % nx2;
    t /= nx2;
    const int k = t % nx3;
    t /= nx3;
    const int d = t % n, m = t/n;
    const int ju = o_(m,0) + j, ku = o_(m,1) + k, ig0 = ck_.ox(m) - is;
    // (the prefilter: a changed cell among u and its candidate readers)
    auto ch = [&](const int ig, const int jg, const int kg) {
      if (ig < 0 || ig >= n1g || g.Out(jg, kg)) {return false;}
      const int64_t c = (static_cast<int64_t>(g.K(kg))*g.n2 + g.J(jg))*n1g + ig;
      return zo(c) != ck_.zg(c);
    };
    bool any = ch(ig0 + i, ju, ku);
    const int nk = (g.slab && !g.z3) ? 0 : X + 1;
    for (int ic = i - 1; ic <= i + 1 && !any; ++ic) {
      for (int kw = ku - nk; kw <= ku + nk && !any; ++kw) {
        for (int jw = ju - X; jw <= ju + X + 1 && !any; ++jw) {any = ch(ig0 + ic, jw, kw);}
      }
    }
    if (!any) {return;}
    ++cnt;
    const int st = ck_.st(m,k+ks,j+js,i), sd = ck_.sd(m,k+ks,j+js,i);
    if (st < 0) {return;}   // (no DOM cell within the reach: lz = 0)
    const bool udom = ck_.Dom(ig0 + i, ju, ku);
    Real zs = 0.0;
    CscReaders(ck_, dir_, d, m, i, ju, ku, is, ie,
               (x1f_(m) & 1) != 0, (x1f_(m) & 2) != 0, X, cx1v, cx1f,
               [&](const int ic, const int jc, const int kc, const Real x, const bool vsh,
                   const bool vl) {
      if (!vsh && !vl && ck_.Dom(ig0 + ic, jc, kc) != udom) {zs += x;}
    });
    lz_(st,d) = zs/g.Vol(cx1f, m, i, ju)*((sd >= 0) ? ph_(sd,d) : 1.0);   // (as the build)
  }, Kokkos::Sum<int>(nre));
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, &nre, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
#endif
  if (global_variable::my_rank == 0) {
    std::printf("CSC rezone: csc_lz rebuilt for %d (cell, direction)\n", nre);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscToDom
//! \brief C4 MOM -> DOM (sect. 11.3) for the cells with sw = +1: em(m, 0..3, k, j, i) the
//! cell's amounts V E and V F/c (Cartesian; C2b folds the G buffer and the faces' shares
//! in); I_d = E a_d into csc_nx, a_d = exp(b.n_d)/sum w exp(b.n) the max-entropy shape of
//! f = F/(cE), b by Newton on the convex dual log Z(b) - b.f (Hessian: the shape's
//! covariance) with backtracking; |f| beyond csc_rz_fmax times the set's reach along f
//! (the hull of its directions) is reduced along f (counted).  rem(m,
//! 0..3, k, j, i): the amounts V E, V F/c the rays do not hold (the gas takes them, C2b)

void RadiationVet::CscToDom(const DvceArray4D<int> &sw, const DvceArray5D<Real> &em,
                            const DvceArray5D<Real> &rem) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int js = id.js, ks = id.ks, n = vgd_n, nch = csc_nx.extent_int(1);
  const Real fmx = csc_rzfmax;
  const CscGeo g = csc_k.g;
  auto dir_ = vgd_dir;
  auto o_ = vgd_lg.o;
  auto cx1f = (vgd_slab == 1) ? vgd_sx1f : pmy_pack->pcoord->xx1f;
  auto nx_ = csc_nx;
  auto st_ = csc_k.st;
  int nc[3] = {0, 0, 0};   // (converted, clamped, no convergence or no slot)
  Kokkos::parallel_reduce("vet_csc_todom", Kokkos::MDRangePolicy<Kokkos::Rank<4>>(
                          DevExeSpace(), {0, id.ks, id.js, id.is},
                          {pmy_pack->nmb_thispack, id.ke + 1, id.je + 1, id.ie + 1}),
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, int &a0, int &a1,
                int &a2) {
    if (sw(m,k,j,i) != 1) {return;}
    for (int c = 0; c < 4; ++c) {rem(m,c,k,j,i) = 0.0;}
    ++a0;
    const int s = st_(m,k,j,i);
    if (s < 0) {++a2; return;}   // (no DOM face neighbour: not in st)
    const Real ve = em(m,0,k,j,i), vol = g.Vol(cx1f, m, i, o_(m,0) + j - js);
    Real f[3] = {0.0, 0.0, 0.0}, fm = 0.0;
    if (ve > 0.0) {
      for (int c = 0; c < 3; ++c) {f[c] = em(m,1+c,k,j,i)/ve;}
      fm = sqrt(SQR(f[0]) + SQR(f[1]) + SQR(f[2]));
    }
    // the cap: fmax of the set's own reach along f (its support function: a discrete set's
    // shapes cannot exceed the hull of its directions); beyond, reduced along f (the rest
    // to the gas)
    Real hs0 = 0.0;
    for (int d = 0; d < n && fm > 0.0; ++d) {
      hs0 = fmax(hs0, (f[0]*dir_(d,0) + f[1]*dir_(d,1) + f[2]*dir_(d,2))/fm);
    }
    if (fm > fmx*hs0) {
      for (int c = 0; c < 3; ++c) {f[c] *= fmx*hs0/fm;}
      ++a1;
    }
    // the dual: Phi(b) = log sum_d w_d exp(b.n_d) - b.f
    auto phi = [&](const Real *b, Real *gr, Real *hs) {
      Real mx = -1.0e300;
      for (int d = 0; d < n; ++d) {
        mx = fmax(mx, b[0]*dir_(d,0) + b[1]*dir_(d,1) + b[2]*dir_(d,2));
      }
      Real z = 0.0, m1[3] = {0.0, 0.0, 0.0}, m2[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
      for (int d = 0; d < n; ++d) {
        const Real o[3] = {dir_(d,0), dir_(d,1), dir_(d,2)};
        const Real e = dir_(d,3)*exp(b[0]*o[0] + b[1]*o[1] + b[2]*o[2] - mx);
        z += e;
        for (int a = 0; a < 3; ++a) {
          m1[a] += e*o[a];
          for (int c = 0; c < 3; ++c) {m2[3*a+c] += e*o[a]*o[c];}
        }
      }
      for (int a = 0; a < 3; ++a) {
        gr[a] = m1[a]/z - f[a];
        for (int c = 0; c < 3; ++c) {hs[4*a+c] = m2[3*a+c]/z - m1[a]*m1[c]/(z*z);}
      }
      return log(z) + mx - (b[0]*f[0] + b[1]*f[1] + b[2]*f[2]);
    };
    Real b[3], gr[3], hs[16];
    bool ok = false, cl = false;
    // (a target outside the set's reach has no shape: reduced along f until one exists,
    // counted with the clamps)
    for (int tr = 0; tr < 40 && !ok; ++tr) {
      if (tr > 0) {
        for (int c = 0; c < 3; ++c) {f[c] *= 0.97;}
        cl = true;
      }
      b[0] = b[1] = b[2] = 0.0;
      Real pv = phi(b, gr, hs);
      for (int it = 0; it < 100 && !ok; ++it) {
        if (sqrt(SQR(gr[0]) + SQR(gr[1]) + SQR(gr[2])) <= 1.0e-13) {ok = true; break;}
        Real dx[3], rr[3] = {gr[0], gr[1], gr[2]};
        CscSolve(hs, rr, dx, 3);
        const Real sl = -(gr[0]*dx[0] + gr[1]*dx[1] + gr[2]*dx[2]);
        Real lam = 1.0, bn[3], g2[3], h2[16], pn = pv;
        for (int ls = 0; ls < 60; ++ls, lam *= 0.5) {
          for (int c = 0; c < 3; ++c) {bn[c] = b[c] - lam*dx[c];}
          pn = phi(bn, g2, h2);
          // (Armijo, or a smaller gradient: near the root Phi's change is below its
          // round-off, and the gradient keeps the quadratic convergence)
          if (pn <= pv + 1.0e-4*lam*sl || lam < 1.0e-12 ||
              SQR(g2[0]) + SQR(g2[1]) + SQR(g2[2]) < SQR(gr[0]) + SQR(gr[1]) + SQR(gr[2])) {
            break;
          }
        }
        if (!(pn <= pv) && lam < 1.0e-12) {break;}   // (stalled at the round-off floor)
        for (int c = 0; c < 3; ++c) {b[c] = bn[c]; gr[c] = g2[c];}
        for (int c = 0; c < 16; ++c) {hs[c] = h2[c];}
        pv = pn;
      }
      ok = ok || sqrt(SQR(gr[0]) + SQR(gr[1]) + SQR(gr[2])) <= 1.0e-10;
    }
    if (cl && fm <= fmx*hs0) {++a1;}
    if (!ok) {++a2;}
    // I_d = E a_d, and what the rays hold
    Real mx = -1.0e300, z = 0.0;
    for (int d = 0; d < n; ++d) {
      mx = fmax(mx, b[0]*dir_(d,0) + b[1]*dir_(d,1) + b[2]*dir_(d,2));
    }
    for (int d = 0; d < n; ++d) {
      z += dir_(d,3)*exp(b[0]*dir_(d,0) + b[1]*dir_(d,1) + b[2]*dir_(d,2) - mx);
    }
    Real h[4] = {0.0, 0.0, 0.0, 0.0};
    for (int d = 0; d < n; ++d) {
      const Real v = (ve > 0.0 ? ve/vol : 0.0)*
                     exp(b[0]*dir_(d,0) + b[1]*dir_(d,1) + b[2]*dir_(d,2) - mx)/z;
      nx_(s,d) = v;
      h[0] += vol*dir_(d,3)*v;
      for (int c = 0; c < 3; ++c) {h[1+c] += vol*dir_(d,3)*dir_(d,c)*v;}
    }
    for (int d = n; d < nch; ++d) {nx_(s,d) = 0.0;}   // (mirror walls: none)
    for (int c = 0; c < 4; ++c) {rem(m,c,k,j,i) = em(m,c,k,j,i) - h[c];}
  }, nc[0], nc[1], nc[2]);
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, nc, 3, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
#endif
  csc_rzn[0] += nc[0];
  csc_rzn[1] += nc[1];
  if (nc[2] > 0) {CscFatal("CscToDom: the max-entropy shape did not converge (or the cell "
                           "has no st slot) in " + std::to_string(nc[2]) + " cells");}
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscFromDom
//! \brief C4 DOM -> MOM (sect. 11.4) for the cells with sw = -1: em(m, 0..3, k, j, i) =
//! the cell's amounts V sum w I (+ the mirror walls' energy in transit, channels
//! n..2n-1) and V sum w n I (= V F/c, Cartesian); the transit channels are zeroed

void RadiationVet::CscFromDom(const DvceArray4D<int> &sw, const DvceArray5D<Real> &em) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int js = id.js, n = vgd_n, nch = csc_nx.extent_int(1);
  const CscGeo g = csc_k.g;
  auto dir_ = vgd_dir;
  auto o_ = vgd_lg.o;
  auto cx1f = (vgd_slab == 1) ? vgd_sx1f : pmy_pack->pcoord->xx1f;
  auto nx_ = csc_nx;
  auto st_ = csc_k.st;
  par_for("vet_csc_fromdom", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke,
          id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    if (sw(m,k,j,i) != -1) {return;}
    const Real vol = g.Vol(cx1f, m, i, o_(m,0) + j - js);
    const int s = st_(m,k,j,i);   // (a DOM cell: s >= 0)
    Real h[4] = {0.0, 0.0, 0.0, 0.0};
    for (int d = 0; d < n; ++d) {
      const Real v = vol*dir_(d,3)*nx_(s,d);
      h[0] += v;
      for (int c = 0; c < 3; ++c) {h[1+c] += v*dir_(d,c);}
    }
    for (int d = n; d < nch; ++d) {
      h[0] += nx_(s,d);
      nx_(s,d) = 0.0;
    }
    for (int c = 0; c < 4; ++c) {em(m,c,k,j,i) = h[c];}
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscRzTest
//! \brief csc_rz_test (a gate, read only when named): at that cycle every DOM cell goes
//! DOM -> MOM -> DOM (CscFromDom, CscToDom) in place; prints what the rays do not hold
//! (relative to the cell's V E), the clamps and the least I

void RadiationVet::CscRzTest() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n = vgd_n;
  const int is = id.is, js = id.js, ks = id.ks;
  const CscK ck_ = csc_k;
  auto o_ = vgd_lg.o;
  DvceArray4D<int> sw("csc_rz_sw", nmb, u0.extent_int(2), u0.extent_int(3),
                      u0.extent_int(4));
  DvceArray5D<Real> em("csc_rz_em", nmb, 4, u0.extent_int(2), u0.extent_int(3),
                       u0.extent_int(4));
  DvceArray5D<Real> rm("csc_rz_rem", nmb, 4, u0.extent_int(2), u0.extent_int(3),
                       u0.extent_int(4));
  par_for("vet_csc_rzt", DevExeSpace(), 0, nmb - 1, id.ks, id.ke, id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    sw(m,k,j,i) = ck_.Dom(ck_.ox(m) + i - is, o_(m,0) + j - js, o_(m,1) + k - ks) ? -1 : 0;
  });
  CscFromDom(sw, em);
  Kokkos::deep_copy(sw, 0);
  par_for("vet_csc_rzt2", DevExeSpace(), 0, nmb - 1, id.ks, id.ke, id.js, id.je, id.is,
          id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    sw(m,k,j,i) = ck_.Dom(ck_.ox(m) + i - is, o_(m,0) + j - js, o_(m,1) + k - ks) ? 1 : 0;
  });
  const int c0 = csc_rzn[1];
  CscToDom(sw, em, rm);
  auto nx_ = csc_nx;
  auto st_ = csc_k.st;
  // (the cells with |f| <= 0.2, the range MOM -> DOM converts: F/c and the count of
  // remainders above round-off, i.e. clamps)
  Real r[4] = {0.0, 0.0, 0.0, 1.0e300};
  int nl = 0;
  Kokkos::parallel_reduce("vet_csc_rzt3", Kokkos::MDRangePolicy<Kokkos::Rank<4>>(
                          DevExeSpace(), {0, id.ks, id.js, id.is},
                          {nmb, id.ke + 1, id.je + 1, id.ie + 1}),
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &e, Real &f,
                Real &fl, Real &mn, int &cl) {
    if (sw(m,k,j,i) != 1 || !(em(m,0,k,j,i) > 0.0)) {return;}
    const Real ve = em(m,0,k,j,i);
    e = fmax(e, fabs(rm(m,0,k,j,i))/ve);
    const Real rf = sqrt(SQR(rm(m,1,k,j,i)) + SQR(rm(m,2,k,j,i)) + SQR(rm(m,3,k,j,i)))/ve;
    f = fmax(f, rf);
    if (SQR(em(m,1,k,j,i)) + SQR(em(m,2,k,j,i)) + SQR(em(m,3,k,j,i)) <= 0.04*ve*ve) {
      fl = fmax(fl, rf);
      if (rf > 1.0e-12) {++cl;}
    }
    for (int d = 0; d < n; ++d) {mn = fmin(mn, nx_(st_(m,k,j,i),d));}
  }, Kokkos::Max<Real>(r[0]), Kokkos::Max<Real>(r[1]), Kokkos::Max<Real>(r[2]),
     Kokkos::Min<Real>(r[3]), Kokkos::Sum<int>(nl));
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, r, 3, MPI_ATHENA_REAL, MPI_MAX, MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, &r[3], 1, MPI_ATHENA_REAL, MPI_MIN, MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, &nl, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
#endif
  if (global_variable::my_rank == 0) {
    std::printf("CSC rz_test cycle %d: round trip of %d cells, rem/VE max: E %.3e F/c %.3e;"
                " |f| <= 0.2: F/c %.3e, above 1e-12 in %d; clamped %d; min I %.3e\n",
                pmy_pack->pmesh->ncycle, csc_rzn[0], r[0], r[1], r[2], nl,
                csc_rzn[1] - c0, r[3]);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscRzFlip
//! \brief csc_rz_flip (a gate, read only when named, no zones): at that cycle the middle
//! global shell turns MOM; csc_lz by CscRezone (incremental) against a full CscBuild with
//! that map; then the map, the slots and every table are restored (the run continues
//! bitwise; CscPack makes new arrays, so the handles keep the old ones)

void RadiationVet::CscRzFlip() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n1g = csc_k.n1g, is = id.is;
  const CscK k0 = csc_k;
  const DvceArray2D<Real> a0[10] = {csc_in, csc_nx, csc_lt, csc_xt, csc_bt, csc_ph, csc_lz,
                                    csc_xw, csc_bw, csc_ps};
  // the all-DOM map, then the flip
  Kokkos::realloc(csc_zm, nmb, u0.extent_int(2), u0.extent_int(3), u0.extent_int(4));
  Kokkos::deep_copy(csc_zm, 1);
  CscZoneMap();
  auto zm = csc_zm;
  auto ox = csc_k.ox;
  par_for("vet_csc_rzf", DevExeSpace(), 0, nmb - 1, id.ks, id.ke, id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    if (ox(m) + i - is == n1g/2) {zm(m,k,j,i) = 0;}
  });
  CscRezone();
  auto li = csc_lz;
  CscBuild();   // (the full rebuild with the flipped map: raw tables, then x phi)
  auto lz_ = csc_lz, ph_ = csc_ph;
  auto sd_ = csc_k.sd, st_ = csc_k.st;   // (the same slots as CscRezone's)
  Real mx = 0.0, sc = 0.0;
  const int n = vgd_n;
  Kokkos::parallel_reduce("vet_csc_rzf2", Kokkos::MDRangePolicy<Kokkos::Rank<4>>(
                          DevExeSpace(), {0, id.ks, id.js, id.is},
                          {nmb, id.ke + 1, id.je + 1, id.ie + 1}),
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i, Real &a, Real &b) {
    const int s = st_(m,k,j,i), p = sd_(m,k,j,i);
    for (int d = 0; d < ((s < 0) ? 0 : n); ++d) {
      a = fmax(a, fabs(lz_(s,d)*((p >= 0) ? ph_(p,d) : 1.0) - li(s,d)));
      b = fmax(b, fabs(li(s,d)));
    }
  }, Kokkos::Max<Real>(mx), Kokkos::Max<Real>(sc));
#if MPI_PARALLEL_ENABLED
  Real r[2] = {mx, sc};
  MPI_Allreduce(MPI_IN_PLACE, r, 2, MPI_ATHENA_REAL, MPI_MAX, MPI_COMM_WORLD);
  mx = r[0];
  sc = r[1];
#endif
  if (global_variable::my_rank == 0) {
    std::printf("CSC rz_flip cycle %d: global shell %d to MOM; csc_lz incremental vs full "
                "rebuild max |diff| %.3e (max lz %.3e)\n", pmy_pack->pmesh->ncycle, n1g/2,
                mx, sc);
  }
  // restore: no zones, the slots and the arrays as they were
  csc_k = k0;
  DvceArray2D<Real> *a[10] = {&csc_in, &csc_nx, &csc_lt, &csc_xt, &csc_bt, &csc_ph,
                              &csc_lz, &csc_xw, &csc_bw, &csc_ps};
  for (int q = 0; q < 10; ++q) {*a[q] = a0[q];}
  csc_zm = DvceArray4D<int>();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscBalance
//! \brief the balanced gather (felim3/DESIGN.md sect. 8), once per set: phi, the steady
//! state of the unbalanced scheme with q = chi = 0 and a unit inflow on every boundary
//! (one sweep, mode 1); then L' = phi L, X' = phi X, and every reader takes P = phi I.
//! A uniform field is then steady per (cell, direction) and the transport still
//! telescopes.  Check (mode 2): the balanced steady state with a unit inflow is I = 1

void RadiationVet::CscBalance() {
  hr_have = false;
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1, n = vgd_n;
  const int is = id.is, js = id.js, ks = id.ks;
  const int nx1 = id.nx1, nx2 = id.nx2, nx3 = id.nx3;
  csc_k.on = true;
  csc_k.q = 0.0;
  csc_k.mode = 1;
  auto lt_ = csc_lt, xt_ = csc_xt, ph_ = csc_ph, lz_ = csc_lz, xw_ = csc_xw;
  auto lh_ = csc_lh;
  const bool mir = csc_mir, hr = csc_hr;
  // mirror theta walls: a cell's wall inflow is its wall outflow of the step before,
  // so in the balance it is rw (the ratio of the outflow sum_d w_d phi_d X_w,d to the
  // wall shares sum_d w_d B_w,d) times the unit inflow: a fixed point, iterated
  int nit = 0;
  Real drw = 0.0;
  if (mir) {
    Kokkos::realloc(csc_k.rw, nmb1 + 1, nx3, nx2, nx1);
    Kokkos::deep_copy(csc_k.rw, 1.0);
  }
  auto rw_ = csc_k.rw;
  auto bw_ = csc_bw;
  auto dir_ = vgd_dir;
  auto sd_ = csc_k.sd, st_ = csc_k.st;
  for (nit = 1; ; ++nit) {
    ScSweepX1();
    if (!mir) {break;}
    drw = 0.0;
    Kokkos::parallel_reduce("vet_csc_rw", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            (nmb1 + 1)*nx3*nx2*nx1),
    KOKKOS_LAMBDA(const int idx, Real &mx) {
      int t = idx;
      const int i = t % nx1;
      t /= nx1;
      const int j = t % nx2;
      t /= nx2;
      const int k = t % nx3;
      const int m = t/nx3;
      const int s = sd_(m,k+ks,j+js,i+is);   // (a MOM cell: no wall inflow read)
      Real o = 0.0, b = 0.0;
      for (int d = 0; d < ((s < 0) ? 0 : n); ++d) {
        o += dir_(d,3)*ph_(s,d)*xw_(s,d);
        b += dir_(d,3)*bw_(s,d);
      }
      const Real r = (b > 0.0) ? o/b : 1.0;
      mx = fmax(mx, fabs(r - rw_(m,k,j,i)));
      rw_(m,k,j,i) = r;
    }, Kokkos::Max<Real>(drw));
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, &drw, 1, MPI_ATHENA_REAL, MPI_MAX, MPI_COMM_WORLD);
#endif
    if (drw < 1.0e-14 || nit == 200) {break;}
  }
  if (mir && drw >= 1.0e-14) {
    CscFatal("the mirror walls' balance did not converge in 200 sweeps (change " +
             std::to_string(drw) + ")");
  }
  if (mir && global_variable::my_rank == 0) {
    std::printf("<rad_vet> csc mirror walls: balance converged in %d sweeps\n", nit);
  }
  // (phi = 1 at a MOM cell)
  par_for("vet_csc_bal", DevExeSpace(), 0, nmb1, 0, n - 1, id.ks, id.ke, id.js, id.je,
          id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int d, const int k, const int j, const int i) {
    const int s = sd_(m,k,j,i), z = st_(m,k,j,i);
    if (s < 0) {return;}
    lt_(s,d) *= ph_(s,d);
    xt_(s,d) *= ph_(s,d);
    if (lz_.extent(0)) {lz_(z,d) *= ph_(s,d);}
    if (mir) {xw_(s,d) *= ph_(s,d);}
    if (hr) {
      lh_(s,d) *= ph_(s,d);
      lh_(s,n+d) *= ph_(s,d);
    }
  });
  csc_k.mode = 2;
  ScSweepX1();
  csc_k.on = false;
  csc_k.mode = 0;
  // the check: |I - 1| over the (cell, direction) pairs that pass energy (L' > 0); the
  // ones without a reader (L = 0: phi is 0 only there) counted
  auto nx_ = csc_k.nx;   // (the swept array: csc_nx, or a restart's scratch)
  Real r[4] = {0.0, 0.0, 0.0, 0.0}, emax = 0.0, pmin = 1.0e300, pmax = 0.0;
  Kokkos::parallel_reduce("vet_csc_balchk", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          (nmb1 + 1)*n*nx3*nx2*nx1),
  KOKKOS_LAMBDA(const int idx, Real &a0, Real &a1, Real &a2, Real &a3, Real &e, Real &pl,
                Real &pu) {
    int t = idx;
    const int i = t % nx1;
    t /= nx1;
    const int j = t % nx2;
    t /= nx2;
    const int k = t % nx3;
    t /= nx3;
    const int d = t % n, m = t/n;
    const int s = sd_(m,k+ks,j+js,i+is), z = st_(m,k+ks,j+js,i+is);
    if (s < 0) {return;}   // (the DOM pairs)
    if (!(lt_(s,d) > 0.0)) {   // (phi = 0 only where L = 0: no reader)
      a3 += 1.0;
      return;
    }
    const Real x = fabs(nx_(z,d) - 1.0);
    a0 += 1.0;
    a1 += (x > 1.0e-10) ? 1.0 : 0.0;
    a2 += x*x;
    e = fmax(e, x);
    pl = fmin(pl, ph_(s,d));
    pu = fmax(pu, ph_(s,d));
  }, Kokkos::Sum<Real>(r[0]), Kokkos::Sum<Real>(r[1]), Kokkos::Sum<Real>(r[2]),
     Kokkos::Sum<Real>(r[3]), Kokkos::Max<Real>(emax), Kokkos::Min<Real>(pmin),
     Kokkos::Max<Real>(pmax));
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, r, 4, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, &emax, 1, MPI_ATHENA_REAL, MPI_MAX, MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, &pmin, 1, MPI_ATHENA_REAL, MPI_MIN, MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, &pmax, 1, MPI_ATHENA_REAL, MPI_MAX, MPI_COMM_WORLD);
#endif
  if (global_variable::my_rank == 0) {
    std::printf("<rad_vet> csc balance: phi in [%.4e, %.4e]; uniform-field check |I - 1| "
                "max %.3e rms %.3e, > 1e-10 in %.0f of %.0f (cell, direction); without a "
                "reader (L = 0) %.0f\n", pmin, pmax, emax, sqrt(r[2]/fmax(r[0], 1.0)), r[1],
                r[0], r[3]);
  }
  // the spread of phi: shares outside [1/2, 2], [1/10, 10], [1/100, 100], mean |phi - 1|;
  // those outside [1/2, 2] at |mu| < 0.1 (grazing), in the two rows next to a theta
  // wall, on the first or top shell, elsewhere; the largest |ln phi| and where
  const CscGeo g = csc_k.g;
  auto o_ = vgd_lg.o;
  const int ie = id.ie;
  repro::ReproVal<9> v;
  Kokkos::parallel_reduce("vet_csc_phi", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          (nmb1 + 1)*n*nx3*nx2*nx1),
  KOKKOS_LAMBDA(const int idx, repro::ReproVal<9> &a) {
    int t = idx;
    const int i = t % nx1;
    t /= nx1;
    const int j = t % nx2;
    t /= nx2;
    const int k = t % nx3;
    t /= nx3;
    const int d = t % n, m = t/n;
    const int s = sd_(m,k+ks,j+js,i+is);
    if (s < 0 || !(lt_(s,d) > 0.0)) {return;}
    const Real p = ph_(s,d);
    const Real lp = fabs(log(p));
    const int jg = o_(m,0) + j;
    a.s[0].Add(1.0);
    a.s[1].Add((lp > log(2.0)) ? 1.0 : 0.0);
    a.s[2].Add((lp > log(10.0)) ? 1.0 : 0.0);
    a.s[3].Add((lp > log(100.0)) ? 1.0 : 0.0);
    a.s[4].Add(fabs(p - 1.0));
    if (lp > log(2.0)) {
      const Real mu = g.Mr(dir_(d,0), dir_(d,1), dir_(d,2), jg, o_(m,1) + k);
      const bool wall = !g.p2 && (jg < 2 || jg >= g.n2 - 2);
      const bool edge = i + is == is || i + is == ie;
      a.s[(fabs(mu) < 0.1) ? 5 : (wall ? 6 : (edge ? 7 : 8))].Add(1.0);
    }
    a.mx = fmax(a.mx, lp);
  }, repro::ReproRed<9, Kokkos::HostSpace>(v));
  repro::AllMerge(v.s, 9, &v.mx);
  Real q[9];
  for (int c = 0; c < 9; ++c) {q[c] = v.s[c].Value();}
  if (global_variable::my_rank == 0) {
    const Real nt = fmax(q[0], 1.0);
    std::printf("<rad_vet> csc phi: outside [1/2,2] %.4f, [1/10,10] %.4f, [1/100,100] %.4f "
                "of the pairs; mean |phi - 1| %.4f; outside [1/2,2]: grazing |mu| < 0.1 "
                "%.4f, theta-wall rows %.4f, first/top shell %.4f, elsewhere %.4f; max "
                "|ln phi| %.3f\n", q[1]/nt, q[2]/nt, q[3]/nt, q[4]/nt, q[5]/nt, q[6]/nt,
                q[7]/nt, q[8]/nt, v.mx);
  }
  csc_bal = true;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscEmit
//! \brief csc_emit (C3, felim3/DESIGN.md sect. 10, 10.2, 10.6): emission and drag at n+1
//! in the DOM cells, one sweep.  phase 0 (before the sweep): T^n of the gas; the sweep
//! emits S*_d = (1 + x0)^3 (chi_P (1 - x0) a T^n^4 + sr) at beta^n (exact at a steady
//! state).  phase 1: the (T, beta) Newton of CscLoc, I^{n+1}_d = N_d/D_d with the loss kept
//! at L' I^sw (what the readers took), every iterate with all N_d >= 0; a root outside is
//! a named FATAL.  No gas write: C2's ledger books csc_xe at T^{n+1}, beta^{n+1} (csc_bn)

void RadiationVet::CscEmit(const int phase, const Real dt) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1, n = vgd_n, wb = vgd_w;
  const int is = id.is, js = id.js, ks = id.ks;
  const Real cdt = c_light*dt, q = 1.0/cdt, ar = arad;
  const CscK ck_ = csc_k;
  auto dir_ = vgd_dir;
  auto o_ = vgd_lg.o;
  auto cs_ = vgd_cs;
  auto nx_ = csc_nx;
  auto tn_ = csc_tn;
  auto tl_ = csc_k.tl;
  if (phase == 1) {
    Kokkos::deep_copy(csc_fl, 0);
    if (csc_bv.extent(0) && csc_bn.extent(0) != csc_bv.extent(0)) {
      Kokkos::realloc(csc_bn, csc_bv.extent(0), 3, csc_bv.extent(2), csc_bv.extent(3),
                      csc_bv.extent(4));
    }
  }
  auto bn_ = csc_bn;
  auto fl_ = csc_fl;
  const Real cl2 = SQR(c_light);
  const bool frz = cln_insteady;
  // the reference force of force_reference = clean (hydro components, cells with ghosts;
  // empty before its capture)
  DvceArray5D<Real> fr_;
  if (force_ref == VET_FREF_CLEAN && cln_fref_set && cln_fref.extent(0)) {fr_ = cln_fref;}   // (a pass's dt is not a time step: no gas exchange)
  FluidRef flr = FluidRef::Get(pmy_pack);
  auto u_ = flr.u0;
  auto eos = flr.eos;
  par_for("vet_csc_emit", DevExeSpace(), 0, nmb1, id.ks, id.ke, id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    if (!ck_.Dom(ck_.ox(m) + i - is, o_(m,0) + j - js, o_(m,1) + k - ks)) {return;}
    const int ck = k - ks, cj = j - js, ci = i - is, s = ck_.st(m,k,j,i);
    const Real d = u_(m,IDN,k,j,i);
    const Real e0 = u_(m,IEN,k,j,i) - 0.5*(SQR(u_(m,IM1,k,j,i)) + SQR(u_(m,IM2,k,j,i)) +
                                          SQR(u_(m,IM3,k,j,i)))/d;
    const Real chi = exp(cs_(m,0,ck+wb,cj+wb,i)), cha = ck_.op(m,VET_OP_P,k,j,i);
    const Real che = ck_.op(m,VET_OP_E,k,j,i);   // (absorption: the energy mean)
    const Real sr = ck_.sr.extent(0) ? ck_.sr(m,k,j,i) : 0.0;
    Real rhs = e0, a = 0.0;
    if (phase == 0) {   // (T^n: the root of e(T) = e^n, no guess: restart)
      tl_(m,ck,cj,ci) = ExchangeTemperature(eos, d, 0.0, e0, 0.0);
      return;
    }
    const Real tl = tl_(m,ck,cj,ci), tl4 = tl*tl*tl*tl;
    for (int dd = 0; dd < n; ++dd) {   // (the guess: T alone at beta^n, sect. 10)
      Real cb, sb;
      ck_.Beta(m, k, j, i, dir_(dd,0), dir_(dd,1), dir_(dd,2), cb, sb);
      const Real ca = cha*cb, ce = che*cb, bt = ca/(q + chi*cb);
      rhs += cdt*dir_(dd,3)*ce*(nx_(s,dd) - bt*sb*ar*tl4);
      a += cdt*dir_(dd,3)*(ca - ce*bt)*sb*ar;
    }
    // (T, beta) at n+1 (sect. 10.2): Newton on the gas energy and momentum against what
    // the radiation loses, every iterate with all numerators N_d >= 0 (I >= 0)
    const int nv = ck_.bv.extent(0) ? 4 : 1;
    Real b0[3] = {0.0, 0.0, 0.0};
    for (int c = 1; c < nv; ++c) {b0[c-1] = ck_.bv(m,c-1,k,j,i);}
    if (frz) {   // (steady_init passes: the gas stays at T^n, beta^n; I^{n+1} = I^sw)
      tn_(m,ck,cj,ci) = tl;
      for (int c = 1; c < nv; ++c) {bn_(m,c-1,k,j,i) = b0[c-1];}
      return;
    }
    Real x[4] = {ExchangeTemperature(eos, d, a, rhs, tl), b0[0], b0[1], b0[2]};
    Real r[4], jm[16];
    Real fc[3] = {0.0, 0.0, 0.0};   // (force_reference = clean, once captured)
    if (fr_.extent(0) && nv > 1) {
      Real qf[3][3];
      ck_.g.Frame(o_(m,0) + cj, o_(m,1) + ck, qf);
      for (int c = 0; c < 3; ++c) {
        for (int r = 0; r < 3; ++r) {fc[c] += cdt*qf[r][c]*fr_(m,r,k,j,i);}
      }
    }
    CscLoc lc{ck_, dir_, nx_, eos, m, k, j, i, n, s, q, cdt, chi, cha, sr, ar, tl4, e0, d, cl2,
              {b0[0], b0[1], b0[2]}, {fc[0], fc[1], fc[2]}};
    // (start: the guess, else T^n, beta^n, where every N_d = (q + chi*_d) I^sw_d >= 0)
    if (!lc.Eval(x, nv, r, jm, false)) {x[0] = tl;}
    int fl = lc.Eval(x, nv, r, jm, false) ? 0 : 1;
    Real pm = 1.0e300;
    for (int it = 0; fl == 0; ++it) {
      Real dx[4];
      CscSolve(jm, r, dx, nv);
      Real lam = 1.0, y[4];
      bool ok = false, bc = false;
      for (; lam > 1.0e-12 && !ok; lam *= (ok ? 1.0 : 0.5)) {
        for (int c = 0; c < 4; ++c) {y[c] = x[c] - ((c < nv) ? lam*dx[c] : 0.0);}
        bc = !(SQR(y[1]) + SQR(y[2]) + SQR(y[3]) < 0.25);
        ok = y[0] > 0.0 && !bc && lc.Eval(y, nv, r, jm, false);
      }
      if (!ok) {   // (the root leaves N >= 0 or |beta| < 1/2: FATAL on the host)
        fl = bc ? 4 : 2;
        break;
      }
      Real dm = fabs(y[0] - x[0])/y[0];
      for (int c = 1; c < nv; ++c) {dm = fmax(dm, fabs(y[c] - x[c]));}
      for (int c = 0; c < 4; ++c) {x[c] = y[c];}
      // (converged: a full step at 1e-14, or one at the round-off floor of a stiff cell,
      // c h chi up to 1e6 x the gas: below 1e-8 and no longer halving)
      if (lam == 1.0 && (dm <= 1.0e-14 || (dm <= 1.0e-8 && dm > 0.5*pm))) {break;}
      pm = dm;
      if (it == 60) {fl = 3; break;}
    }
    if (fl != 0) {
      Kokkos::atomic_add(&fl_(fl), 1);
      return;
    }
    lc.Eval(x, nv, r, jm, true);   // (I^{n+1} into nx)
    tn_(m,ck,cj,ci) = x[0];
    for (int c = 1; c < nv; ++c) {bn_(m,c-1,k,j,i) = x[c];}
  });
  // the gas takes csc_xe (C2's ledger), evaluated at T^{n+1}, beta^{n+1}
  if (phase == 1) {
    auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), csc_fl);
    int f[5] = {h(0), h(1), h(2), h(3), h(4)};
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, f, 5, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
#endif
    if (f[1] + f[2] + f[3] + f[4] > 0) {
      CscFatal("csc_emit: the local (T, beta) Newton failed in " + std::to_string(f[1]) +
               " (I < 0 at the start), " + std::to_string(f[2]) + " (the root leaves I >= "
               "0: a thick cell forced DOM or a one-step cooling beyond S* L'/D'; lower "
               "csc_tau_s or dt), " +
               std::to_string(f[3]) + " (60 iterations), " + std::to_string(f[4]) +
               " (|beta^{n+1}| >= 1/2: beyond the O(v/c) form) cells; lower dt");
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscReady
//! \brief the rays' geometry and route C's tables and state (a restart's: CscInit)

void RadiationVet::CscReady() {
  if (!vgd_on && vgd_slab < 0) ScSlabSelect();
  if (!vray_ready) VetRayInit();
  if (!csc_lt.is_allocated()) CscInit();
  // (hrflux, a rotating set, at a block's first csc use, before anything reads the tables
  // (a retry of that step remakes them): its tables, balance and a static sweep (q = 0)
  // of the state in it, whose shapes CscStep takes at E^n (csc_st0); csccov DESIGN b)
  if (csc_hr && ScRotOn() && !csc_q0 && csc_nxv) {
    const Mesh *pm = pmy_pack->pmesh;
    const Real al = (vgd_slab == 1) ? ScSlabKey(RotBlock(pm->ncycle))
                                    : RotAngle(pm->ncycle);
    if (al != vgd_alpha) {
      ScTables(al);
      CscBuild();
      csc_bal = false;
      csc_q0 = true;
      CscStep();
      csc_q0 = false;
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscSource
//! \brief the sweep's extinction and source of the state in iw: extinction of the step's
//! opacity (TraceRays), absorption at the energy mean plus the scattering chi_s =
//! max(OP_T - OP_E, 0) (C2's lagged source), i.e. max(OP_T, OP_E): a beam cannot lose
//! energy faster than momentum, so in the thin zone a transport mean below the absorption
//! mean (Rosseland < Planck) gives way to the absorption mean

void RadiationVet::CscSource() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  auto iw_ = iw;
  auto opac_ = opac;
  // hrflux: the isotropic source of the state, kappa_P a T^4 + chi_s E (csc_sr)
  const bool hr = csc_hr;
  if (hr && !csc_sr.is_allocated()) {
    Kokkos::realloc(csc_sr, pmy_pack->nmb_thispack, u0.extent_int(2), u0.extent_int(3),
                    u0.extent_int(4));
  }
  auto sr = csc_sr;
  const Real arad_ = arad;
  par_for("vet_csc_chi", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke,
          id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    // (hrflux: the rays are the closure only, extinction chi_T as the cell F rows'; the
    // emission capped at it, so a Planck mean above chi_T does not thermalise the shapes)
    const Real ct = opac_(m,VET_OP_T,k,j,i);
    iw_(m,VET_IW_KT,k,j,i) = hr ? ct : fmax(ct, opac_(m,VET_OP_E,k,j,i));
    if (!hr) return;
    sr(m,k,j,i) = fmin(opac_(m,VET_OP_P,k,j,i), ct)*arad_*SQR(SQR(iw_(m,VET_IW_TP,k,j,i))) +
                  fmax(ct - opac_(m,VET_OP_E,k,j,i), 0.0)*fmax(iw_(m,VET_IW_EN,k,j,i), 0.0);
  });
  // (hrflux, a flux inner face: the rays enter with the diffusion limit's half range of
  // the bottom cell, E + 3 mu F/c, times the face's share)
  if (hr && csc_bs.is_allocated()) {
    auto &mb = pmy_pack->pmesh->mb_indcs;
    auto bs_ = csc_bs;
    auto bt_ = csc_bt;
    auto dir_ = vgd_dir;
    auto o_ = vgd_lg.o;
    const CscK ck_ = csc_k;
    const Real f3 = 3.0*iflux_x1min/c_light;
    const int is = mb.is, js = mb.js, ks = mb.ks;
    par_for("vet_csc_bfx", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, 0, mb.nx3 - 1, 0,
            mb.nx2 - 1, 0, vgd_n - 1,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int d) {
      const int sd = ck_.sd(m,k+ks,j+js,is);
      if ((ck_.x1f(m) & 1) == 0 || sd < 0) return;
      const Real mu = ck_.g.Row(ck_.g.Lv(m, is)).Mr(dir_(d,0), dir_(d,1), dir_(d,2),
                                                    o_(m,0) + j, o_(m,1) + k);
      const Real eb = fmax(iw_(m,VET_IW_EN,k+ks,j+js,is), 0.0);
      bt_(sd,d) = bs_(m,k,j,d)*fmax(eb + f3*mu, 0.0);
    });
  }
  ScSource();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscKSet
//! \brief the sweep kernel's arrays and constants (CscStep; a restart's balance)

void RadiationVet::CscKSet() {
  auto &id = pmy_pack->pmesh->mb_indcs;
  csc_k.in = csc_in;
  csc_k.nx = csc_nx;
  csc_k.lt = csc_lt;
  csc_k.bt = csc_bt;
  csc_k.ph = csc_ph;
  csc_k.ps = csc_ps;
  csc_k.sr = csc_sr;
  csc_k.bv = csc_bv;
  csc_k.mir = csc_mir;
  csc_k.o2 = csc_hr;
  csc_k.k2 = csc_hrk;
  if (csc_hr && csc_k.o2n.extent_int(0) != 1) Kokkos::realloc(csc_k.o2n, 1);
  if (csc_hr) Kokkos::deep_copy(csc_k.o2n, 0.0);
  csc_k.n = vgd_n;
  csc_k.em = csc_em;
  csc_k.arad = arad;
  csc_k.op = opac;
  csc_k.ks = id.ks - vgd_w;
  csc_k.js = id.js - vgd_w;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscStep
//! \brief one backward-Euler step of the state: I^n is the last sweep of an earlier step
//! start (a retry at the same start keeps it), one sweep with q = 1/(c dt), the moments
//! into u0, the budget

void RadiationVet::CscStep() {
  Mesh *pm = pmy_pack->pmesh;
  CscReady();
  hr_have = false;
  csc_rv = DvceArray5D<Real>();   // (a restart dump's scratch)
  const Real t = pm->time, dt = pm->dt;
  if (csc_rztest > 0 && pm->ncycle == csc_rztest && csc_nxv) {CscRzTest();}
  if (csc_rzflip > 0 && pm->ncycle == csc_rzflip && csc_bal) {CscRzFlip();}
  if (csc_nxv && t > csc_t) {
    std::swap(csc_in, csc_nx);
    // (hrflux: I^n from a static sweep takes its shapes at the state's E^n, so its moments
    // are the state's, a non-steady start included)
    if (csc_hr && csc_st0) {
      auto in_ = csc_in;
      auto st_ = csc_k.st;
      auto u0_ = u0;
      auto dw_ = vgd_dir;
      const int n = vgd_n, nt = csc_mir ? 2*n : n;
      auto &mi = pm->mb_indcs;
      par_for("vet_csc_ins", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, mi.ks, mi.ke,
              mi.js, mi.je, mi.is, mi.ie,
      KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
        const int s = st_(m,k,j,i);
        if (s < 0) return;
        Real jt = 0.0;
        for (int d = 0; d < n; ++d) jt += dw_(d,3)*in_(s,d);
        const Real e = fmax(u0_(m,VET_E,k,j,i), 0.0);
        for (int d = 0; d < nt; ++d) in_(s,d) = (jt > 0.0) ? in_(s,d)*e/jt : e;
      });
    }
  }
  auto &id = pm->mb_indcs;
  const int nmb1 = pmy_pack->nmb_thispack - 1;
  CscSource();
  // (hrflux, several MeshBlocks along x1: the cut shell's donor shell in its block)
  if (csc_hr && vgd_nb1 > 1 && vray_icut > 0 && vray_icut % id.nx1 == 0) {--vray_icut;}
  ScCutSet();
  // (hrflux, a sdirk2 stage: the rays' step is the stage's, h = g dt, from its old vector:
  // stage 1 I^n, keeping its transport in (CscK gs); stage 2 I^n + a (I1 - I^n), a =
  // (1 - g)/g, limited to >= 0 by construction (mode 3 below)
  const bool stg = csc_hr && (t2_solve == VET_T2S_STAGE1 || t2_solve == VET_T2S_STAGE2);
  const bool s2 = stg && t2_solve == VET_T2S_STAGE2;
  // (csc_io: I^n's channels, not I_o's: no reader)
  const auto ich = std::make_pair(0, (csc_mir ? 2 : 1)*vgd_n);
  if (stg && (csc_io.extent(0) != csc_in.extent(0) ||
              csc_io.extent_int(1) != ich.second)) {
    csc_io = DvceArray2D<Real>("csc_io", csc_in.extent(0), ich.second);
    csc_k.gs = DvceArray2D<Real>("csc_gs", csc_in.extent(0), vgd_n);
  }
  if (s2 && !csc_s2) {Kokkos::deep_copy(csc_io, Kokkos::subview(csc_in, Kokkos::ALL, ich));}
  CscKSet();
  csc_k.in = s2 ? csc_io : csc_in;
  csc_k.sg = stg && !s2;
  if (!csc_bal) {   // (the balance sweeps the whole column: no ray cut)
    const int ic = vray_icut;
    vray_icut = 0;
    ScCutSet();
    CscBalance();
    vray_icut = ic;
    ScCutSet();
  }
  if (csc_hr && vray_icut > 0) {
    // (hrflux, the ray cut: below it the closure rays are the diffusion limit of the
    // state, ThickI; the cut shell's outward rays read it, ph I, in the shell below)
    SolveArgs x = MakeArgs();
    auto x3v = pmy_pack->pcoord->x3v;
    auto iw_ = iw;
    auto vi_ = vgd_i;
    auto dir_ = vgd_dir;
    auto lcv_ = vgd_lcv;
    const CscK ck = csc_k;
    const int icut = vray_icut, nd = vgd_n, isb = id.is;
    const int ok = vgd_w - id.ks, og = vgd_w - id.js;
    const Real icl = 1.0/c_light;
    par_for("vet_csc_thk", DevExeSpace(), 0, nmb1, id.ks, id.ke, id.js, id.je, id.is,
            id.ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const int st = ck.st(m,k,j,i), sd = ck.sd(m,k,j,i);
      if (ck.ox(m) + i - isb >= icut || st < 0) return;
      const bool dn = (i == isb + lcv_(m) - 1);
      Real e[3][3];
      ThickFrame(x, x3v, m, k, j, i, e);
      const Real f[3] = {iw_(m,VET_IW_F1,k,j,i), iw_(m,VET_IW_F2,k,j,i),
                         iw_(m,VET_IW_F3,k,j,i)};
      for (int d = 0; d < nd; ++d) {
        const Real nv[3] = {dir_(d,0), dir_(d,1), dir_(d,2)};
        const Real v = ThickI(e, f, iw_(m,VET_IW_EN,k,j,i), icl, nv);
        ck.nx(st,d) = v;
        ck.nx(st,ck.oo+d) = v;
        if (dn) {vi_(m,d,k+ok,j+og,i) = ck.ph(sd,d)*v;}
      }
    });
  }
  csc_k.on = true;
  csc_k.mode = 0;
  // (hrflux: BuildClosure's sweep and the steady_init passes sweep the steady closure,
  // q = 0; a step's sweeps are its backward-Euler steps from I^n)
  csc_k.q = (csc_q0 || (csc_hr && cln_insteady)) ? 0.0
                                                    : 1.0/(c_light*(stg ? dt_sub : dt));
  if (s2 && !csc_s2 && csc_k.q > 0.0) {
    // (stage 2's first sweep: Zalesak on stage 1's increment of each (cell, d), as
    // time2_face_fct limits E's.  Out P = a (L' I_o/q + max(-X, 0)), in Q = I^n + a (in/q
    // + max(X, 0)), X the local rest (extinction, source); R = min(1, (1 - 1e-12) Q/P)
    // scales P: its readers' gain through the gather of mode 3 in upwind order and its
    // mirror-wall share (vet_csc_mom), so I_old = Q - R P >= 0 and the rays' energy and
    // momentum stay exact.  Below the ray cut nothing is limited: its ThickI is the cut
    // shell's inflow)
    csc_k.t2a = (dt - dt_sub)/dt_sub;
    csc_k.icut = vray_icut;
    // (no (cell, d) limited with an empty gather: then no donor is, every gather is
    // empty and mode 3 is local; its writes without the sweep, the same bits)
    const CscK ck = csc_k;
    const int nd = vgd_n, n1 = id.nx1, n2 = id.nx2, n3 = id.nx3;
    const int i0 = id.is, j0 = id.js, k0 = id.ks, nc = (nmb1 + 1)*n3*n2*n1;
    auto m3 = KOKKOS_LAMBDA(const int t, const bool wr) {
      const int i = i0 + t % n1, j = j0 + (t/n1) % n2, k = k0 + (t/(n1*n2)) % n3;
      const int m = t/(n1*n2*n3), st = ck.st(m,k,j,i), sd = ck.sd(m,k,j,i);
      int nl = 0;
      if (ck.ox(m) + i - i0 < ck.icut || st < 0) return nl;
      for (int d = 0; d < nd; ++d) {
        const Real a = ck.t2a, q = ck.q, io = ck.nx(st,ck.oo+d), lc = ck.lt(sd,d);
        const Real x = ck.nx(st,d) - ck.in(st,d) + (lc*io - ck.gs(st,d))/q;
        const Real p = a*(lc*io/q + fmax(-x, 0.0));
        const Real qn = ck.in(st,d) + a*(ck.gs(st,d)/q + fmax(x, 0.0));
        const Real v = ck.in(st,d) + a*(ck.nx(st,d) - ck.in(st,d));
        if (p > qn) ++nl;
        if (wr) {
          ck.in(st,d) = (v < 0.0) ? qn - p : v;
          ck.gs(st,d) = io;
        }
      }
      return nl;
    };
    int nl = -1;   // (-1: not tested, a slab or zones)
    if (vgd_slab != 1 && ck.zg.extent(0) == 0) {
      Kokkos::parallel_reduce("vet_csc_m3c", Kokkos::RangePolicy<>(DevExeSpace(), 0, nc),
      KOKKOS_LAMBDA(const int t, int &c) {c += m3(t, false);}, nl);
#if MPI_PARALLEL_ENABLED
      MPI_Allreduce(MPI_IN_PLACE, &nl, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
#endif
    }
    if (nl == 0) {
      Kokkos::parallel_for("vet_csc_m3l", Kokkos::RangePolicy<>(DevExeSpace(), 0, nc),
                           KOKKOS_LAMBDA(const int t) {m3(t, true);});
    }
    if (cln_verbose > 1 && global_variable::my_rank == 0) {
      std::printf("CSC cycle %d stage-2 limited (cell, d) %d\n", pm->ncycle, nl);
    }
    csc_k.mode = 3;
    if (nl != 0) ScSweepX1();
    csc_k.mode = 0;
    auto io_ = csc_io;
    const int n = vgd_n;
    Real nneg = 0.0;
    Kokkos::parallel_reduce("vet_csc_io", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            csc_io.extent_int(0)*n),
    KOKKOS_LAMBDA(const int t, Real &ng) {
      if (io_(t/n, t % n) < 0.0) ng += 1.0;
    }, nneg);
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, &nneg, 1, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
    if (nneg > 0.0 && global_variable::my_rank == 0) {   // (round-off only)
      std::printf("CLEAN WARNING cycle %d: csc sdirk2 stage-2 old I < 0 in %.0f "
                  "(cell, direction)\n", pm->ncycle, nneg);
    }
  }
  csc_s2 = s2;
  if (csc_em) {CscEmit(0, dt);}   // (C3: the lower-bound temperature)
  Kokkos::fence();
  Kokkos::Timer tm;
  ScSweepX1();
  Kokkos::fence();
  const double tsw = tm.seconds();
  csc_k.on = false;
  ScPost();
  // every footprint read inside the stored band (ScRag::oos counts the others)
  Real oos = 0.0;
  Kokkos::deep_copy(oos, Kokkos::subview(vgd_i.oos, 0));
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, &oos, 1, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
  if (oos > 0.0) {CscFatal("footprint reads beyond the stored band; raise csc_xr");}
  if (csc_em) {   // (C3: the root, the increment; beta^{n+1} for csc_xe and the budget)
    CscEmit(1, dt);
    if (csc_bv.extent(0)) {csc_k.bv = csc_bn;}
  }
  // the moments (E, cell F) of the new state (written by the sweep) into u0
  const int js = id.js, ks = id.ks, n = vgd_n;
  const CscGeo g = csc_k.g;
  auto nx_ = csc_nx;
  auto dir_ = vgd_dir;
  auto o_ = vgd_lg.o;
  auto u0_ = u0;
  const Real cl = c_light;
  const CscK ck_ = csc_k;
  auto gm_ = csc_gm;
  const int is_ = id.is, wb = vgd_w;
  if (csc_xe.extent_int(0) != nmb1 + 1) {
    Kokkos::realloc(csc_xe, nmb1 + 1, 4, u0.extent_int(2), u0.extent_int(3),
                    u0.extent_int(4));
  }
  auto xe_ = csc_xe;
  auto tn_ = csc_tn;
  auto cs_ = vgd_cs;
  const Real cdt = c_light*dt;
  auto xw_ = csc_xw, bw_ = csc_bw;
  const bool mir = csc_mir;
  const bool hr = csc_hr, s2c = s2 && mir && csc_k.q > 0.0;
  const int ick = vray_icut;
  const Real dts = dt_sub;
  auto cx1f_ = (vgd_slab == 1) ? vgd_sx1f : pmy_pack->pcoord->xx1f;
  par_for("vet_csc_mom", DevExeSpace(), 0, nmb1, id.ks, id.ke, id.js, id.je, id.is, id.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const int s = ck_.st(m,k,j,i), sd = ck_.sd(m,k,j,i);
    Real e = 0.0, f[3] = {0.0, 0.0, 0.0};
    for (int d = 0; d < ((s < 0) ? 0 : n); ++d) {   // (no slot: G = 0)
      const Real w = dir_(d,3)*nx_(s,d);
      e += w;
      for (int c = 0; c < 3; ++c) {f[c] += w*dir_(d,c);}
    }
    if (!ck_.Dom(ck_.ox(m) + i - is_, o_(m,0) + j - js, o_(m,1) + k - ks)) {
      // a MOM cell: its back-flow gather G (energy, Cartesian momentum), for C2
      gm_(m,0,k,j,i) = e;
      for (int c = 0; c < 3; ++c) {gm_(m,1+c,k,j,i) = f[c];}
      return;
    }
    if (!hr) u0_(m,VET_E,k,j,i) = e;
    // the exchange with the gas, c dt sum_d w_d (1, n_d) (chi_d I_d - S_d)
    const Real chi = exp(cs_(m,0,k-ks+wb,j-js+wb,i));
    const Real sr = ck_.sr.extent(0) ? ck_.sr(m,k,j,i) : 0.0;
    const Real tn = ck_.em ? tn_(m,k-ks,j-js,i-is_) : 0.0, t4 = tn*tn*tn*tn;
    Real x[4] = {0.0, 0.0, 0.0, 0.0};
    for (int d = 0; d < n; ++d) {
      Real cb, sb;
      ck_.Beta(m, k, j, i, dir_(d,0), dir_(d,1), dir_(d,2), cb, sb);
      const Real em = ck_.em ? ck_.op(m,VET_OP_P,k,j,i)*cb*sb*ck_.arad*t4 : 0.0;
      const Real v = cdt*dir_(d,3)*(chi*cb*nx_(s,d) - sr*sb - em);
      x[0] += v;
      for (int c = 0; c < 3; ++c) {x[1+c] += v*dir_(d,c);}
    }
    for (int c = 0; c < 4; ++c) {xe_(m,c,k,j,i) = x[c];}
    if (mir) {
      // the energy through the theta walls this step, c dt V sum_d w_d X_w I_d, comes
      // back next step into the directions that enter through the wall, as their wall
      // shares of the gather ask (w_d B_w: a uniform field is then fed as by a unit
      // inflow; channels n + d hold the energy in transit)
      // (hrflux: as a rate, without c dt, so a static sweep, q = 0, gets it too and a dt
      // change keeps it)
      const int jg = o_(m,0) + j - js;
      // (sdirk2 stage 2: the step's rate, g x this stage's + (1 - g) x stage 1's limited,
      // R I_o in gs; hrflux: the walls take xw I_o)
      const Real vol = (hr ? 1.0 : cdt)*g.Vol(cx1f_, m, i, jg);
      Real ew = 0.0, nb = 0.0, e1 = 0.0;
      for (int d = 0; d < n; ++d) {
        ew += vol*dir_(d,3)*xw_(sd,d)*nx_(s,(hr ? ck_.oo : 0) + d);
        if (s2c && ck_.ox(m) + i - is_ >= ick) e1 += vol*dir_(d,3)*xw_(sd,d)*ck_.gs(s,d);
        nb += dir_(d,3)*bw_(sd,d);
      }
      if (s2c) {ew = (dts*ew + (dt - dts)*e1)/dt;}
      for (int d = 0; d < n; ++d) {
        // (no direction enters here through the wall: isotropic)
        nx_(s,n+d) = (nb > 0.0) ? ew*dir_(d,3)*bw_(sd,d)/nb : ew*dir_(d,3);
      }
    }
    if (hr) return;   // (hrflux: the rays are the closure's shapes only)
    auto put = [&](const int c, const Real v) {u0_(m,VET_F1+c,k,j,i) = v;};
    if (g.slab) {
      for (int c = 0; c < 3; ++c) {put(c, cl*f[c]);}
    } else {
      const CscGeo gr = g.Row(g.Lv(m, i));
      const Real th = gr.Th(o_(m,0) + j - js), ph = gr.Ph(o_(m,1) + k - ks);
      const Real st = sin(th), ct = cos(th), sp = sin(ph), cp = cos(ph);
      put(0, cl*(f[0]*st*cp + f[1]*st*sp + f[2]*ct));
      put(1, cl*(f[0]*ct*cp + f[1]*ct*sp - f[2]*st));
      put(2, cl*(-f[0]*sp + f[1]*cp));
    }
  });
  // (hrflux: a static sweep, q = 0, is no step start: the next step takes it as I^n)
  csc_st0 = csc_hr && csc_k.q == 0.0;
  if (!(csc_hr && csc_k.q == 0.0)) csc_t = t;
  csc_nxv = true;
  if (!csc_hr) CscBudget(dt);
  // (hrflux: the outflows whose kappa the I_o >= 0 limit lowered)
  Real o2n = 0.0;
  if (csc_hr) {
    Kokkos::deep_copy(o2n, Kokkos::subview(csc_k.o2n, 0));
#if MPI_PARALLEL_ENABLED
    MPI_Allreduce(MPI_IN_PLACE, &o2n, 1, MPI_ATHENA_REAL, MPI_SUM, MPI_COMM_WORLD);
#endif
  }
  if (global_variable::my_rank == 0) {
    std::printf("CSC cycle %d sweep %.4e s", pm->ncycle, tsw);
    if (csc_hr) std::printf(" limited outflows %.0f", o2n);
    std::printf("\n");
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CscBudget
//! \brief exact sums (ReproSum) over the DOM cells of the step's energy, Cartesian
//! momentum and L_z (in units of E: p c, L_z c) of the state: absorbed less emitted
//! (csc_emit: booked to the gas; else the gas is frozen), out (beyond the mesh X, and lz to MOM readers), in (the inflow B,
//! the source S, and P lz of the MOM cells to their DOM readers); residual new - old +
//! c dt (Abs + Out - In), relative to E_old + c dt In (L_z: to its sum of |x n_y - y n_x|
//! I).  Energy and momentum are exact (a phi wedge: p_z); the L_z residual is the
//! transport's torque (a stencil centroid off the ray line, TDRAYS 3.4), reported, not
//! booked.  The count of
//! I < 0.  The interface terms (energy) for C2's ledger: out to MOM, in from MOM

void RadiationVet::CscBudget(const Real dt) {
  Mesh *pm = pmy_pack->pmesh;
  auto &id = pm->mb_indcs;
  const int is = id.is, js = id.js, ks = id.ks;
  const int nx1 = id.nx1, nx2 = id.nx2, nx3 = id.nx3, n = vgd_n, wb = vgd_w;
  const int nkji = nx3*nx2*nx1;
  const CscK ck_ = csc_k;
  const CscGeo g = csc_k.g;
  auto dir_ = vgd_dir;
  auto o_ = vgd_lg.o;
  auto cx1v = (vgd_slab == 1) ? vgd_sx1v : pmy_pack->pcoord->x1v;
  auto cx1f = (vgd_slab == 1) ? vgd_sx1f : pmy_pack->pcoord->xx1f;
  auto in_ = csc_in, nx_ = csc_nx, xt_ = csc_xt, bt_ = csc_bt, lz_ = csc_lz;
  auto cs_ = vgd_cs;
  const bool mir = csc_mir, em = csc_em;
  auto op_ = opac;
  auto tn_ = csc_tn;
  auto bo_ = csc_bv;
  const Real arad_ = arad;
  const Real cdt = c_light*dt;
  // s[5 c + q]: c = 0 energy, 1..3 n_x, n_y, n_z, 4 x n_y - y n_x; q = new, old, abs, out,
  // in; s[25]: I < 0; s[26]: the L_z scale; s[27], s[28]: energy out to / in from MOM
  // one exact reduction per component c (a small reducer: GPU shared memory)
  constexpr int NS = 29;
  Real s[NS], mneg = 0.0;
  for (int c = 0; c < 5; ++c) {
    repro::ReproVal<8> v;
    Kokkos::parallel_reduce("vet_csc_budget", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                            pmy_pack->nmb_thispack*nkji),
    KOKKOS_LAMBDA(const int idx, repro::ReproVal<8> &a) {
      int t = idx;
      const int i = t % nx1;
      t /= nx1;
      const int j = t % nx2;
      t /= nx2;
      const int k = t % nx3;
      const int m = t/nx3;
      const int jg = o_(m,0) + j, kg = o_(m,1) + k;
      const bool dom = ck_.Dom(ck_.ox(m) + i, jg, kg);
      const CscGeo gr = g.Row(g.Lv(m, i + is));
      const Real vol = gr.Vol(cx1f, m, i + is, jg, kg);
      const int s = ck_.st(m,k+ks,j+js,i+is), sd = ck_.sd(m,k+ks,j+js,i+is);
      const Real chi = exp(cs_(m,0,k+wb,j+wb,i+is));
      const Real sr = (dom && ck_.sr.extent(0)) ? ck_.sr(m,k+ks,j+js,i+is) : 0.0;
      const Real tn = em ? tn_(m,k,j,i) : 0.0, tl = em ? ck_.tl(m,k,j,i) : 0.0;
      const Real t4 = tn*tn*tn*tn, tl4 = tl*tl*tl*tl;
      // the cell centre (x, y): sp from (r, theta, phi); the slab (x1, x2); cs Rh
      const Real r = cx1v(m,i+is);
      Real q[3] = {0.0, 0.0, 0.0};
      if (g.cs) g.Rh(jg, kg, 0.0, 0.0, q);
      const Real th = gr.Th(jg), ph = gr.Ph(kg);
      const Real x = g.slab ? r : (g.cs ? r*q[0] : r*sin(th)*cos(ph));
      const Real y = g.slab ? th : (g.cs ? r*q[1] : r*sin(th)*sin(ph));
      for (int d = 0; d < n; ++d) {
        const Real w = vol*dir_(d,3);
        const Real lz = x*dir_(d,1) - y*dir_(d,0);
        const Real nc = (c == 0) ? 1.0 : ((c == 4) ? lz : dir_(d,c-1));
        if (!dom) {   // (a MOM cell: its value to its DOM readers)
          const Real jp = (s < 0) ? 0.0 : cdt*w*lz_(s,d)*ck_.ps(s,d);
          a.s[4].Add(nc*jp);
          a.s[7].Add(jp);
          continue;
        }
        const Real in = nx_(s,d), io = in_(s,d);
        Real cb, sb;
        ck_.Beta(m, k + ks, j + js, i + is, dir_(d,0), dir_(d,1), dir_(d,2), cb, sb);
        // csc_emit: the emission at T^{n+1}, and the loss of what the readers took (the
        // sweep's I^sw, before the local increment)
        const Real ca = em ? op_(m,VET_OP_P,k+ks,j+js,i+is)*cb : 0.0, se = ca*sb*arad_*t4;
        Real c0 = cb, s0 = sb;   // (the sweep's Doppler factors, at beta^n)
        if (em && bo_.extent(0)) {
          const Real x0 = dir_(d,0)*bo_(m,0,k+ks,j+js,i+is) +
                          dir_(d,1)*bo_(m,1,k+ks,j+js,i+is) + dir_(d,2)*bo_(m,2,k+ks,j+js,i+is);
          c0 = 1.0 - x0;
          s0 = (1.0 + x0)*(1.0 + x0)*(1.0 + x0);
        }
        const Real ss = s0*(op_(m,VET_OP_P,k+ks,j+js,i+is)*c0*arad_*tl4 + sr);
        const Real isw = em ? ((1.0/cdt + chi*cb)*in - se - sr*sb + ss)/(1.0/cdt + chi*c0) : in;
        const Real oz = lz_.extent(0) ? cdt*w*lz_(s,d)*isw : 0.0;
        const Real rw = mir ? in_(s,n+d) : 0.0;   // (mirror walls)
        const Real q[5] = {w*in, w*io, cdt*w*(chi*cb*in - se), cdt*w*xt_(sd,d)*isw + oz,
                           cdt*w*(bt_(sd,d) + sr*sb) + rw};
        for (int p = 0; p < 5; ++p) {a.s[p].Add(nc*q[p]);}
        a.s[6].Add(oz);
        if (c == 4) {a.s[5].Add(fabs(lz)*(q[1] + q[4]));}
        if (c == 0 && in < 0.0) {
          a.s[5].Add(1.0);
          a.mx = fmax(a.mx, -in);
        }
      }
    }, repro::ReproRed<8, Kokkos::HostSpace>(v));
    repro::AllMerge(v.s, 8, (c == 0) ? &v.mx : nullptr);
    for (int p = 0; p < 5; ++p) {s[5*c+p] = v.s[p].Value();}
    if (c == 0) {
      s[25] = v.s[5].Value();
      mneg = v.mx;
      s[27] = v.s[6].Value();
      s[28] = v.s[7].Value();
    }
    if (c == 4) {s[26] = v.s[5].Value();}
  }
  const Real sc = fmax(s[1] + s[4], 1.0e-300);
  Real r[5];
  for (int c = 0; c < 5; ++c) {
    r[c] = (s[5*c] - s[5*c+1] + s[5*c+2] + s[5*c+3] - s[5*c+4])/
           ((c == 4) ? fmax(s[26], 1.0e-300) : sc);
  }
  // (a phi wedge: p_z; its seams turn p_x, p_y, which no periodic wedge conserves)
  const Real rp = g.sm ? fabs(r[3]) : fmax(fabs(r[1]), fmax(fabs(r[2]), fabs(r[3])));
  csc_res[0] = fmax(csc_res[0], fabs(r[0]));
  csc_res[1] = fmax(csc_res[1], rp);
  csc_res[2] = fmax(csc_res[2], fabs(r[4]));
  csc_nneg += s[25];
  if (global_variable::my_rank == 0) {
    std::printf("CSC budget cycle %d t %.6e: E %.10e dE %.4e abs %.10e out %.4e in %.4e "
                "p (%.6e %.6e %.6e) res_E %.3e res_p %.3e res_Lz %.3e (max %.3e %.3e "
                "%.3e) I<0 %g (min %.3e)%s", pm->ncycle, pm->time, s[0], s[0] - s[1],
                s[2], s[3], s[4], s[5], s[10], s[15], r[0], rp, r[4], csc_res[0],
                csc_res[1], csc_res[2], csc_nneg, -mneg, csc_zm.is_allocated() ? "" : "\n");
    if (csc_zm.is_allocated()) {
      std::printf(" to MOM %.6e from MOM %.6e\n", s[27], s[28]);
    }
  }
}

}  // namespace radvet
