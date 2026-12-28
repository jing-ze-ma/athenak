//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_precond.cpp
//! \brief the preconditioner of the linear solve: x1 lines solved exactly, and the
//! multigrid's coarse levels above them.
//!
//!  called from: rad_vet_passes.cpp (PreconditionerSetup), rad_vet_solver.cpp
//!  (Precondition)
//!  calls into: rad_vet_memory.cpp, rad_vet_init.cpp (DevArgs), rad_vet_bvals.cpp
//!  (GhostFill), rad_vet_newton.cpp (MlatMean)

#include <algorithm>
#include <cstdio>
#include <array>
#include <cmath>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <type_traits>
#include <utility>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "bvals/bvals.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "eos/eos.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_kirch.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "rad_vet/matter/rad_vet_opacity.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "rad_vet/grid/rad_vet_reduce.hpp"
#include "rad_vet/solve/rad_vet_flux.hpp"
#include "rad_vet/rad_vet_phase.hpp"
#include "utils/scratch_view.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void PcCells
//! \brief PreconditionerSetup's cells: the operator's rows st (ApplyOperator) and the
//! preconditioner's, one pass over the face weights

template <typename SA>
static void PcCells(const SA *px, const FaceGrid &g, const DvceArray5D<Real> &st_,
                    const int nst) {
  auto st = st_;
  SolveFor<0, 3>("cln_pcsetup", g.nmb1, g.ks, g.ke, g.js, g.je, g.is, g.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const SA &x = *px;   // (in device memory: no per-thread copy)
    {
      Real c[CLN_ST];
      StencilRow(x, m, k, j, i, c);
      for (int s = 0; s < nst; ++s) st(m,s,k-g.ks,j-g.js,i-g.is) = c[s];
    }
    Real al_p, ar_p, al_m, ar_m;
    // (the pass's face weights, CLF_QL: FaceWeights' x.fwc read, without its body)
    auto qw = [&](const int d, const int kf, const int jf, const int iff, Real &al,
                  Real &ar) {
      al = x.fc[d](m,CLF_QL,kf,jf,iff);
      ar = x.fc[d](m,CLF_QL+1,kf,jf,iff);
    };
    qw(0, k, j, i+1, al_p, ar_p);
    qw(0, k, j, i, al_m, ar_m);
    const Real qr = x.feedback ? x.w(m,CLW_RY,k,j,i) : 1.0;   // (1 - r)
    // (the work, RightHandSide; the books' source)
    const Real pd = x.w(m,CLW_PD,k,j,i);
    Real a0 = 1.0 + x.h*x.c*x.op(m,VET_OP_E,k,j,i)*qr + pd +
              x.h*InvDx(x, 0, m)*(al_p - ar_m);
    x.w(m,CLW_AM,k,j,i) = -x.h*InvDx(x, 0, m)*al_m;
    x.w(m,CLW_AP,k,j,i) = x.h*InvDx(x, 0, m)*ar_p;
    if (x.geo) {   // (A_f/V weights, DivW)
      const Real wp = DivW(x, 0, m, k, j, i, 1), wm = DivW(x, 0, m, k, j, i, 0);
      a0 = 1.0 + x.h*x.c*x.op(m,VET_OP_E,k,j,i)*qr + pd + x.h*(wp*al_p - wm*ar_m);
      x.w(m,CLW_AM,k,j,i) = -x.h*wm*al_m;
      x.w(m,CLW_AP,k,j,i) = x.h*wp*ar_p;
    }
    // (an open x1 face's second weight is the inner neighbour's, EndFace)
    const bool zl = EndFace(x, 0, m, k, j, i) > 0, zh = EndFace(x, 0, m, k, j, i+1) < 0;
    if (zl || zh) {
      Real &lo = x.w(m,CLW_AM,k,j,i), &hi = x.w(m,CLW_AP,k,j,i);
      const Real a = zl ? lo : 0.0, b = zh ? hi : 0.0;
      lo += b - a;
      hi += a - b;
    }
    if (x.multi_d) {
      qw(1, k, j+1, i, al_p, ar_p);
      qw(1, k, j, i, al_m, ar_m);
      a0 += x.geo ? x.h*(DivW(x, 1, m, k, j, i, 1)*al_p -
                         DivW(x, 1, m, k, j, i, 0)*ar_m)
                  : x.h*InvDx(x, 1, m)*(al_p - ar_m);
      const bool cv = x.geo;
      x.w(m,CLW_TM,k,j,i) = -x.h*al_m*(cv ? DivW(x, 1, m, k, j, i, 0) : InvDx(x, 1, m));
      x.w(m,CLW_TM+1,k,j,i) = x.h*ar_p*(cv ? DivW(x, 1, m, k, j, i, 1) : InvDx(x, 1, m));
    }
    if (x.three_d) {
      qw(2, k+1, j, i, al_p, ar_p);
      qw(2, k, j, i, al_m, ar_m);
      const bool cv = x.geo;
      a0 += cv ? x.h*(DivW(x, 2, m, k, j, i, 1)*al_p -
                      DivW(x, 2, m, k, j, i, 0)*ar_m)
               : x.h*InvDx(x, 2, m)*(al_p - ar_m);
      x.w(m,CLW_TM+2,k,j,i) = -x.h*al_m*(cv ? DivW(x, 2, m, k, j, i, 0) : InvDx(x, 2, m));
      x.w(m,CLW_TM+3,k,j,i) = x.h*ar_p*(cv ? DivW(x, 2, m, k, j, i, 1) : InvDx(x, 2, m));
    }
    x.w(m,CLW_A0,k,j,i) = a0;
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::PreconditionerSetup
//! \brief preconditioner coefficients: the x1-line tridiagonal part of A plus the
//! diagonal of its x2, x3 parts (cross terms left to Krylov); for the mg also the x2, x3
//! couplings and the coarse levels.  Also the face weights and the operator rows

void RadiationVet::PreconditionerSetup() {
  const radvet::PhaseMark ph_mark("ph:mom_setup");
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  int is = indcs.is, ie = indcs.ie;
  int js = indcs.js, je = indcs.je;
  int ks = indcs.ks, ke = indcs.ke;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  SolveArgs x = MakeArgs();
  auto op = opac;
  // the face weights of the pass, once per face for ApplyOperator (x.fwc): RhsFaces left
  // them (cln_fwq), else here
  CLEAN_HIPX(const SolveArgs *pxw = DevArgs(x, 0);)
  const bool fwq = cln_fwq && x.xq >= 0;
  cln_fwq = false;
  // (layered mesh: a coarse interface face takes its fine sub-faces' mean, LayerMatch in
  // WriteBack, as the rows do; X's ghosts there carry X's slope, the rows' E_k's.  The
  // faces' source stays in CLF_QL + 2, CLF_SR: RealFacesDir)
  cln_phir = cln_phirk && fwq;
  for (int dir = 0; !fwq && dir < x.nf; ++dir) {
    const int di = (dir == 0), dj = (dir == 1), dk = (dir == 2);
    auto fc = x.fc[dir];
    SolveFor<0, 3>("cln_fwc", nmb1, ks, ke+dk, js, je+dj, is, ie+di,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      CLEAN_HIPX(const SolveArgs &x = *pxw;)   // (in device memory: no per-thread copy)
      FaceWeights(x, dir, m, k, j, i, fc(m,CLF_QL,k,j,i), fc(m,CLF_QL+1,k,j,i));
      fc(m,CLF_QL+2,k,j,i) = (x.xq >= 0) ? 0.0 :   // (FaceCross)
          -(1.0 - fc(m,CLF_W,k,j,i))*HrDiffusion(x, dir, m, k, j, i);
    });
  }
  x.fwc = true;
  const SolveArgs *px = DevArgs(x, 0);
  auto st = cln_st;
  // (xq >= 0 off the cubed sphere: the rows' cross factor is 0, so the 7-point rows;
  // slots 7.. are not written and ApplyOperator does not read them.  Cubed sphere: no
  // cross terms in the rows, StFace)
  cln_st7 = x.xq >= 0 || x.cub;
  const int nst = cln_st7 ? 7 : CLN_ST;
  if (cln_st.extent_int(1) < nst) {RadVetFatal("the operator's rows: 7 slots held");}
  const FaceGrid g{nmb1, ks, ke, js, je, is, ie};
  x.fwc = false;   // (the case alone: the rows read the stored weights)
  WithCase(x, [&](auto c) {PcCells(c.As(px), g, st, nst);});
  CoarseSetup();
}

//----------------------------------------------------------------------------------------
//! \fn MgLevel RadiationVet::GetMgLevel
//! \brief level l of the mg: 0 the mesh (cln_w), l > 0 cln_mg[l-1]; scalar
//! rows in cln_w's slot order (AM, A0, AP, scratch) on every level

MgLevel RadiationVet::GetMgLevel(const int l) {
  MgLevel lv;
  lv.lev = l;
  if (l == 0) {
    auto &indcs = pmy_pack->pmesh->mb_indcs;
    lv.u = cln_w;
    lv.o[0] = indcs.is;
    lv.o[1] = indcs.js;
    lv.o[2] = indcs.ks;
    lv.n[0] = indcs.nx1;
    lv.n[1] = indcs.nx2;
    lv.n[2] = indcs.nx3;
    lv.a0 = CLW_A0;
  } else {
    lv.u = cln_mg[l-1];
    const int na[3] = {1, pmy_pack->pmesh->mb_indcs.nx2, pmy_pack->pmesh->mb_indcs.nx3};
    for (int d = 0; d < 3; ++d) {
      lv.o[d] = (na[d] > 1) ? 1 : 0;   // (the ghost lines, MgEdges)
      lv.n[d] = cln_mgn[l-1][d];
    }
    lv.a0 = CLS_A0;
  }
  const int nb[3] = {pmy_pack->pmesh->mb_indcs.nx1, pmy_pack->pmesh->mb_indcs.nx2,
                     pmy_pack->pmesh->mb_indcs.nx3};
  for (int d = 0; d < 3; ++d) {   // (layout_tile; default the MeshBlock)
    lv.t[d] = cln_mgt[0] ? cln_mgt[d]*lv.n[d]/nb[d] : lv.n[d];
  }
  const Mesh *pm = pmy_pack->pmesh;
  const int nm[3] = {0, pm->mesh_indcs.nx2, pm->mesh_indcs.nx3};
  for (int d = 0; d < 3; ++d) {
    lv.per[d] = d > 0 && !pm->use_cubed_sphere && lv.t[d] == lv.n[d] && nb[d] == nm[d] &&
                pm->mesh_bcs[2*d] == BoundaryFlag::periodic;
  }
  const int tm = (l == 0) ? CLW_TM : CLS_TM;
  lv.sm[0] = lv.a0 - 1;
  lv.sp[0] = lv.a0 + 1;
  for (int d = 1; d < 3; ++d) {
    lv.sm[d] = tm + 2*(d-1);
    lv.sp[d] = tm + 2*(d-1) + 1;
  }
  return lv;
}

//----------------------------------------------------------------------------------------
//! \fn void CoarseFace
//! \brief the flux a E_L - b E_R through a face between two aggregates, twice as far apart
//! as the cells whose fluxes were summed into it: (a + b)/2, which answers their
//! difference, halves with the gradient; (a - b)/2, the light that goes one way, stays.
//! a, b >= 0 as before (a beam: no change).  Summed alone the coarse level was too stiff
//! by 2 a level, and its correction of a wide mode as much too small

KOKKOS_INLINE_FUNCTION
void CoarseFace(const Real a, const Real b, Real &a2, Real &b2) {
  const Real d = 0.5*(a + b), v = 0.5*(a - b), q = fmin(fmax(0.5*d, fabs(v)), d);
  a2 = q + v;
  b2 = q - v;
}

//----------------------------------------------------------------------------------------
//! \fn Real MgShape
//! \brief P's entry of mesh cell (k,j,i): the lines' own J there (E^k where they have none,
//! e_floor at least).  The coarse unknown, on every level, is the factor on it.  The faces'
//! fluxes are the lines' per J, so light of this shape balances in every cell it crosses: a
//! correction leaves a residual only where it starts.  In another shape a cell that a line
//! only clips (J -> 0, its flux per J large) sends out light it never held, and with nothing
//! absorbed the correction grew the residual 50 times a cycle (beams, c dt = the mesh)

KOKKOS_INLINE_FUNCTION
Real MgShape(const WorkVec &u, const DvceArray5D<Real> &cs, const Real efl,
             const int m, const int k, const int j, const int i) {
  const Real q = cs(m,CLN_JR,k,j,i);
  return fmax((q > 0.0) ? q : fabs(u(m,CLW_EK,k,j,i)), efl);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CoarseSetup
//! \brief coarse rows of the mg, Galerkin R A P over 2 x 2 (x2,x3) aggregates at fixed
//! x1, R the aggregate's sum; in-aggregate couplings go onto the diagonal, those between
//! aggregates at their distance (CoarseFace), across the MeshBlocks' edges too (MgEdges).
//! Cut there, light that spreads sideways over several MeshBlocks was left to Krylov: 4 to
//! 6 times the iterations in the clear gas of an evolved star.  Curved meshes:
//! the mesh rows weighted by cell volume.  P from the first coarse level to the mesh has
//! the shape of the lines' J (MgShape), deeper ones constant

void RadiationVet::CoarseSetup() {
  int nmb1 = pmy_pack->nmb_thispack - 1;
  const int nlev = static_cast<int>(cln_mg.size()) + 1;
  const bool curv = pmy_pack->pmesh->use_spherical_polar ||
                    pmy_pack->pmesh->use_cubed_sphere;
  auto vol = pmy_pack->pcoord->volume;
  if (nlev > 1 && !mge_made) MgEdgesInit();
  auto wall = mge_wall;
  for (int lc = 1; lc < nlev; ++lc) {
    const MgLevel f = GetMgLevel(lc-1), c = GetMgLevel(lc);
    const int r[3] = {1, f.n[1]/c.n[1], f.n[2]/c.n[2]};
    const bool vw = (lc == 1) && curv;
    const bool sh = (lc == 1);   // (P of the mesh: J's shape, MgShape)
    const Real efl = e_floor;
    auto cs_ = cln_s;

    par_for("cls_galerkin", DevExeSpace(), 0, nmb1, 0, c.n[2]-1, 0, c.n[1]-1,
            0, c.n[0]-1,
    KOKKOS_LAMBDA(const int m, const int kc, const int jc, const int ic) {
      Real a0 = 0.0, am[3] = {0.0, 0.0, 0.0}, ap[3] = {0.0, 0.0, 0.0};
      for (int a2 = 0; a2 < r[2]; ++a2) {
        for (int a1 = 0; a1 < r[1]; ++a1) {
          const int k = f.o[2] + r[2]*kc + a2, j = f.o[1] + r[1]*jc + a1;
          const int i = f.o[0] + ic;
          const int a[3] = {0, a1, a2};
          const int pos[3] = {ic%f.t[0], 0, 0};
          const Real v = vw ? vol(m,k,j,i) : 1.0;
          // (A P: each coefficient times P's entry of its column's cell; a line's x1
          // segment ends: the coupling is not read, P 1)
          const Real p0 = sh ? MgShape(f.u, cs_, efl, m, k, j, i) : 1.0;
          a0 += v*f.u(m,f.a0,k,j,i)*p0;
          for (int d = 0; d < 3; ++d) {
            if (f.n[d] == 1 && f.o[d] == 0) continue;
            const int dk = (d == 2), dj = (d == 1), di = (d == 0);
            const int ul = (d > 0 || pos[0] > 0), uh = (d > 0 || pos[0] < f.t[0] - 1);
            const Real pl = (sh && ul != 0) ?
                            MgShape(f.u, cs_, efl, m, k-ul*dk, j-ul*dj, i-ul*di) : 1.0;
            const Real ph = (sh && uh != 0) ?
                            MgShape(f.u, cs_, efl, m, k+uh*dk, j+uh*dj, i+uh*di) : 1.0;
            const Real lo = v*f.u(m,f.sm[d],k,j,i)*pl, hi = v*f.u(m,f.sp[d],k,j,i)*ph;
            // (a wall's ghost is the edge cell's copy: its coupling is the cell's)
            const int q = (d == 2) ? k - f.o[2] : j - f.o[1];
            const bool wl = sh && d > 0 && q == 0 && wall(m,2*d-2) != 0;
            const bool wh = sh && d > 0 && q == f.n[d] - 1 && wall(m,2*d-1) != 0;
            if (a[d] > 0 || wl) {
              a0 += lo;
            } else {
              am[d] += lo;
            }
            if (a[d] < r[d] - 1 || wh) {
              a0 += hi;
            } else {
              ap[d] += hi;
            }
          }
        }
      }
      c.u(m,c.a0,c.o[2]+kc,c.o[1]+jc,ic) = a0;
      for (int d = 0; d < 3; ++d) {
        c.u(m,c.sm[d],c.o[2]+kc,c.o[1]+jc,ic) = am[d];
        c.u(m,c.sp[d],c.o[2]+kc,c.o[1]+jc,ic) = ap[d];
      }
    });
    MgEdges(lc, -1);   // (the neighbours' couplings to this MeshBlock)
    for (int d = 1; d < 3; ++d) {
      if (r[d] == 1) continue;
      const int dk = (d == 2), dj = (d == 1), lo = c.o[d], hi = c.o[d] + c.n[d] - 1;
      const bool one = c.per[d] && c.t[d] == 1;
      auto cu = c.u;
      const int a0 = c.a0, sm = c.sm[d], sp = c.sp[d], ek = c.o[2] + c.n[2] - 1;
      const int ej = c.o[1] + c.n[1] - 1;
      par_for("cls_dist_a0", DevExeSpace(), 0, nmb1, c.o[2], ek, c.o[1], ej, 0, c.n[0]-1,
      KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
        if (one) {   // (one aggregate all round: what leaves it comes back)
          cu(m,a0,k,j,i) += cu(m,sm,k,j,i) + cu(m,sp,k,j,i);
          cu(m,sm,k,j,i) = cu(m,sp,k,j,i) = 0.0;
          return;
        }
        Real a, b;
        const Real a1 = -cu(m,sm,k+dk,j+dj,i), b1 = -cu(m,sp,k-dk,j-dj,i);
        CoarseFace(a1, -cu(m,sp,k,j,i), a, b);
        cu(m,a0,k,j,i) -= a1 - a;
        CoarseFace(-cu(m,sm,k,j,i), b1, a, b);
        cu(m,a0,k,j,i) -= b1 - b;
      });
      if (one) continue;
      // (the face below each cell and the one above the last)
      par_for("cls_dist", DevExeSpace(), 0, nmb1, c.o[2], ek + dk, c.o[1], ej + dj,
              0, c.n[0]-1,
      KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
        const int q = dj ? j : k;
        Real &x = cu(m,sm,k,j,i), &y = cu(m,sp,k-dk,j-dj,i);
        Real a, b;
        CoarseFace(-x, -y, a, b);
        if (q <= hi) x = -a;
        if (q > lo) y = -b;
      });
    }
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::LineSolve
//! \brief u(dst) = L^{-1} u(src), L the x1-line tridiagonal part, on the lines of colour
//! col = (j + k) mod 2 (-1: all), with the neighbours of colour != col and <= lim on the
//! RHS.  j, k counted from the nearer edge, so the sweep is
//! mirror-symmetric about the x2, x3 midplanes.  GPU: parallel cyclic reduction, one team
//! per line; host: Thomas

void RadiationVet::LineSolve(const MgLevel &lv, const int src, const int dst,
                             const int col, const int lim) {
  int nmb1 = pmy_pack->nmb_thispack - 1;
  const MgLevel l = lv;
  const int is = l.o[0], ie = l.o[0] + l.n[0] - 1, cp = l.a0 + 2;
  auto w = l.u;
  const int n1 = l.t[1], n2 = l.t[2];   // (positions in the line's tile)
  const int t0 = l.t[0];   // (layout_tile_x1: the line's x1 segments, uncoupled)
  const int c0 = col;
  auto cl = KOKKOS_LAMBDA(int pj, int pk) {   // (the line's colour)
    pj %= n1;
    pk %= n2;
    return ((2*pj >= n1 ? n1 - 1 - pj : pj) + (2*pk >= n2 ? n2 - 1 - pk : pk)) % 2;
  };
  auto on = KOKKOS_LAMBDA(const int pj, const int pk) {   // (a neighbour on the rhs)
    const int c = cl(pj, pk);
    return c != c0 && c <= lim;
  };

  if (!std::is_same_v<DevExeSpace, Kokkos::DefaultHostExecutionSpace>) {
    // (n2 the lines along x2; t2 the tile's along x3, as the host's Thomas)
    const int nx = l.n[0], n2 = l.n[1], n32 = l.n[2]*l.n[1], t2 = l.t[2];
    int nround = 0;
    while ((1 << nround) < nx) ++nround;
    // (one row per lane: a team of nx rounded to a warp, double-buffered in scratch, one
    // barrier per round; the rows' arithmetic is that of the host's PCR, so bitwise)
    int ts = std::min(1024, (nx + 31)/32*32);
    // (a colour: one team per line of that colour, from a list built once per level)
    int nt = (nmb1 + 1)*n32;
    DvceArray1D<int> ll;
    if (col >= 0) {
      const std::array<int, 7> key = {nt, n2, n1, l.t[2], 2, c0, l.o[1]};
      auto it = cln_pcrl.find(key);
      if (it == cln_pcrl.end()) {
        std::vector<int> h;
        for (int q = 0; q < nt; ++q) {
          const int pk = (q % n32)/n2;
          if (cl(q % n32 - pk*n2, pk) == c0) h.push_back(q);
        }
        DvceArray1D<int> d("cln_pcrl", h.size());
        auto hm = Kokkos::create_mirror_view(d);
        for (size_t q = 0; q < h.size(); ++q) hm(q) = h[q];
        Kokkos::deep_copy(d, hm);
        it = cln_pcrl.emplace(key, d).first;
      }
      ll = it->second;
      nt = ll.extent_int(0);
      if (nt == 0) return;   // (tiles of one line: no line of the other colour)
    }
    const bool lst = (col >= 0);
    // the factorization of this level's lines (SolveBiCGStab: cln_pcrf_on): made with the
    // first solve of the colour (fst), read by the rest (fac); its rows' arithmetic is
    // that of the full PCR below, so both are bitwise the full PCR
    const int64_t nall = static_cast<int64_t>(nmb1 + 1)*n32;
    const int nlev = static_cast<int>(cln_mg.size()) + 1;
    bool fst = false, fac = false;
    Real *fb = nullptr;
    if (cln_pcrf_on && col >= 0) {
      if (static_cast<int>(cln_pcrf_ok.size()) != 2*nlev) cln_pcrf_ok.assign(2*nlev, 0);
      // (each level's part at its offset: the levels below it first)
      const auto &id = pmy_pack->pmesh->mb_indcs;
      int64_t off = 0;
      for (int q = 0; q < l.lev; ++q) {
        off += (q == 0) ? PcrFactorReals(id.nx1, static_cast<int64_t>(nmb1 + 1)*id.nx3*
                                                 id.nx2) + 64
                        : PcrFactorReals(cln_mgn[q-1][0], static_cast<int64_t>(nmb1 + 1)*
                                         cln_mgn[q-1][2]*cln_mgn[q-1][1]) + 64;
      }
      // (5-D as the other carves: an arena move drops and re-carves them all)
      auto all = ScratchView<DvceArray5D<Real>>("cln_pcrf", PcrFactorNeed(), 1, 1, 1, 1);
      fb = all.data() + off;
      fac = cln_pcrf_ok[2*l.lev + col] != 0;
      fst = !fac;
      cln_pcrf_ok[2*l.lev + col] = 1;
    }
    const int64_t fpl = static_cast<int64_t>(nround)*nx;   // (one line's per round)
    // multipliers f, g of row q, round rd, line ln; the final diagonal
    auto fi = KOKKOS_LAMBDA(const int64_t ln, const int rd, const int q) {
      return (ln*nround + rd)*nx + q;
    };
    const int64_t gof = nall*fpl, bof = 2*nall*fpl;
    if (fac) {
      // the cached solve: the right-hand side's rounds only (r double-buffered)
      const size_t scr2 = ScrArray1D<Real>::shmem_size(2*nx);
      static std::map<std::pair<size_t, int>, int> tcap2;
      int ts2 = ts;
      for (;;) {
        auto pol = Kokkos::Experimental::require(
            Kokkos::TeamPolicy<DevExeSpace>(DevExeSpace(), nt, ts2),
            Kokkos::Experimental::WorkItemProperty::HintLightWeight);
        const int lv0 = TeamScratchLevel(scr2, 0, pol.team_size());
        pol.set_scratch_size(lv0, Kokkos::PerTeam(scr2));
        auto body = KOKKOS_LAMBDA(TeamMember_t tm) {
          ScrArray1D<Real> sr(tm.team_scratch(lv0), 2*nx);
          const int ln = lst ? ll(tm.league_rank()) : tm.league_rank();
          const int m = ln/n32;
          const int pk = (ln - m*n32)/n2, pj = ln - m*n32 - pk*n2;
          const int k = l.o[2] + pk, j = l.o[1] + pj;
          if (col >= 0 && cl(pj, pk) != c0) return;   // (team-uniform)
          Kokkos::parallel_for(Kokkos::TeamVectorRange(tm, nx), [&](const int q) {
            const int i = is + q;
            Real r = w(m,src,k,j,i);
            if (lim >= 0) {
              if (pj%n1 > 0 && on(pj-1, pk)) r -= w(m,l.sm[1],k,j,i)*w(m,dst,k,j-1,i);
              if (pj%n1 < n1 - 1 && on(pj+1, pk))
                r -= w(m,l.sp[1],k,j,i)*w(m,dst,k,j+1,i);
              if (pk%t2 > 0 && on(pj, pk-1)) r -= w(m,l.sm[2],k,j,i)*w(m,dst,k-1,j,i);
              if (pk%t2 < t2 - 1 && on(pj, pk+1))
                r -= w(m,l.sp[2],k,j,i)*w(m,dst,k+1,j,i);
            }
            sr(q) = r;
          });
          tm.team_barrier();
          int o = 0;
          for (int rd = 0, s = 1; rd < nround; ++rd, s *= 2) {
            const int d = nx - o;
            Kokkos::parallel_for(Kokkos::TeamVectorRange(tm, nx), [&](const int q) {
              Real r = sr(o + q);
              if (q >= s) r += fb[fi(ln, rd, q)]*sr(o + q - s);
              if (q + s < nx) r += fb[gof + fi(ln, rd, q)]*sr(o + q + s);
              sr(d + q) = r;
            });
            tm.team_barrier();
            o = d;
          }
          Kokkos::parallel_for(Kokkos::TeamVectorRange(tm, nx), [&](const int q) {
            w(m,dst,k,j,is+q) = sr(o + q)/fb[bof + static_cast<int64_t>(ln)*nx + q];
          });
        };
        auto it = tcap2.find(std::make_pair(scr2, ts2));
        if (it == tcap2.end()) {
          it = tcap2.emplace(std::make_pair(scr2, ts2),
                             pol.team_size_max(body, Kokkos::ParallelForTag())).first;
        }
        if (ts2 > 32 && it->second < ts2) {
          ts2 = std::max(32, it->second/32*32);
          continue;
        }
        AthFor("cln_pcr2f", pol, body);
        break;
      }
      return;
    }
    const size_t scr = ScrArray1D<Real>::shmem_size(8*nx);
    // (the line of team r: m, j, k, and its rows loaded into the team's scratch sw)
    auto ld = KOKKOS_LAMBDA(const TeamMember_t &tm, const ScrArray1D<Real> &sw, int &m,
                            int &k, int &j) {
      const int q = lst ? ll(tm.league_rank()) : tm.league_rank();
      m = q/n32;
      const int pk = (q - m*n32)/n2, pj = q - m*n32 - pk*n2;
      k = l.o[2] + pk;
      j = l.o[1] + pj;
      if (col >= 0 && cl(pj, pk) != c0) return false;   // (team-uniform)
      Kokkos::parallel_for(Kokkos::TeamVectorRange(tm, nx), [&](const int q) {
        const int i = is + q;
        Real r = w(m,src,k,j,i);
        if (lim >= 0) {
          if (pj%n1 > 0 && on(pj-1, pk)) r -= w(m,l.sm[1],k,j,i)*w(m,dst,k,j-1,i);
          if (pj%n1 < n1 - 1 && on(pj+1, pk)) r -= w(m,l.sp[1],k,j,i)*w(m,dst,k,j+1,i);
          if (pk%t2 > 0 && on(pj, pk-1)) r -= w(m,l.sm[2],k,j,i)*w(m,dst,k-1,j,i);
          if (pk%t2 < t2 - 1 && on(pj, pk+1)) r -= w(m,l.sp[2],k,j,i)*w(m,dst,k+1,j,i);
        }
        sw(q) = (q%t0 > 0) ? w(m,l.sm[0],k,j,i) : 0.0;
        sw(nx + q) = w(m,l.a0,k,j,i);
        sw(2*nx + q) = (q%t0 < t0 - 1) ? w(m,l.sp[0],k,j,i) : 0.0;
        sw(3*nx + q) = r;
      });
      tm.team_barrier();
      return true;
    };
    // (a team no larger than this kernel launches with: sm_80 cannot take 1024 here,
    // its registers; each row's arithmetic is the same at any team size)
    static std::map<std::pair<size_t, int>, int> tcap;
    // (light-weight launch: the body as a kernel argument, not in constant memory,
    // whose reuse makes the host wait for the previous such kernel at every launch)
    for (;;) {
      auto pol = Kokkos::Experimental::require(
          Kokkos::TeamPolicy<DevExeSpace>(DevExeSpace(), nt, ts),
          Kokkos::Experimental::WorkItemProperty::HintLightWeight);
      const int lv0 = TeamScratchLevel(scr, 0, pol.team_size());
      pol.set_scratch_size(lv0, Kokkos::PerTeam(scr));
      auto body = KOKKOS_LAMBDA(TeamMember_t tm) {
        ScrArray1D<Real> sw(tm.team_scratch(lv0), 8*nx);
        int m, k, j;
        if (!ld(tm, sw, m, k, j)) return;
        const int64_t ln = lst ? ll(tm.league_rank()) : tm.league_rank();
        int o = 0;
        for (int rd = 0, s = 1; rd < nround; ++rd, s *= 2) {
          const int d = 4*nx - o;
          Kokkos::parallel_for(Kokkos::TeamVectorRange(tm, nx), [&](const int q) {
            Real a = 0.0, b = sw(o + nx + q), c = 0.0, r = sw(o + 3*nx + q);
            if (q >= s) {
              const Real f = -sw(o + q)/sw(o + nx + q - s);
              a = f*sw(o + q - s);
              b += f*sw(o + 2*nx + q - s);
              r += f*sw(o + 3*nx + q - s);
              if (fst) fb[fi(ln, rd, q)] = f;
            }
            if (q + s < nx) {
              const Real g = -sw(o + 2*nx + q)/sw(o + nx + q + s);
              c = g*sw(o + 2*nx + q + s);
              b += g*sw(o + q + s);
              r += g*sw(o + 3*nx + q + s);
              if (fst) fb[gof + fi(ln, rd, q)] = g;
            }
            sw(d + q) = a;
            sw(d + nx + q) = b;
            sw(d + 2*nx + q) = c;
            sw(d + 3*nx + q) = r;
          });
          tm.team_barrier();
          o = d;
        }
        Kokkos::parallel_for(Kokkos::TeamVectorRange(tm, nx), [&](const int q) {
          w(m,dst,k,j,is+q) = sw(o + 3*nx + q)/sw(o + nx + q);
          if (fst) fb[bof + static_cast<int64_t>(ln)*nx + q] = sw(o + nx + q);
        });
      };
      auto it = tcap.find(std::make_pair(scr, ts));
      if (it == tcap.end()) {
        it = tcap.emplace(std::make_pair(scr, ts),
                          pol.team_size_max(body, Kokkos::ParallelForTag())).first;
      }
      if (ts > 32 && it->second < ts) {
        ts = std::max(32, it->second/32*32);
        continue;
      }
#if defined(KOKKOS_ENABLE_CUDA)
      // (a team of <= 384: launch bounds of 3 teams per SM, <= 56 registers, where 61
      // left 2 (34 % occupancy); register allocation only: bitwise)
      if (ts <= 384) {
        auto pl = Kokkos::Experimental::require(
            Kokkos::TeamPolicy<DevExeSpace, Kokkos::LaunchBounds<384, 3>>(DevExeSpace(),
                                                                         nt, ts),
            Kokkos::Experimental::WorkItemProperty::HintLightWeight);
        pl.set_scratch_size(lv0, Kokkos::PerTeam(scr));
        AthFor("cln_pcr2", pl, body);
        break;
      }
#endif
      AthFor("cln_pcr2", pol, body);
      break;
    }
    return;
  }
  par_for("cln_thomas", DevExeSpace(), 0, nmb1, l.o[2], l.o[2]+l.n[2]-1,
          l.o[1], l.o[1]+l.n[1]-1,
  KOKKOS_LAMBDA(const int m, const int k, const int j) {
    const int pj = j - l.o[1], pk = k - l.o[2];
    if (col >= 0 && cl(pj, pk) != c0) return;
    Real cprev = 0.0, dprev = 0.0;
    for (int i = is; i <= ie; ++i) {
      const Real am = ((i - is)%t0 > 0) ? w(m,l.sm[0],k,j,i) : 0.0;
      const Real ap = ((i - is)%t0 < t0 - 1) ? w(m,l.sp[0],k,j,i) : 0.0;
      Real r = w(m,src,k,j,i);
      if (lim >= 0) {
        if (pj%n1 > 0 && on(pj-1, pk)) r -= w(m,l.sm[1],k,j,i)*w(m,dst,k,j-1,i);
        if (pj%n1 < n1 - 1 && on(pj+1, pk)) r -= w(m,l.sp[1],k,j,i)*w(m,dst,k,j+1,i);
        if (pk%n2 > 0 && on(pj, pk-1)) r -= w(m,l.sm[2],k,j,i)*w(m,dst,k-1,j,i);
        if (pk%n2 < n2 - 1 && on(pj, pk+1)) r -= w(m,l.sp[2],k,j,i)*w(m,dst,k+1,j,i);
      }
      const Real den = w(m,l.a0,k,j,i) - am*cprev;
      cprev = ap/den;
      dprev = (r - am*dprev)/den;
      w(m,cp,k,j,i) = cprev;
      w(m,dst,k,j,i) = dprev;
    }
    for (int i = ie-1; i >= is; --i) {
      w(m,dst,k,j,i) -= w(m,cp,k,j,i)*w(m,dst,k,j,i+1);
    }
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::VCycle
//! \brief u(dst) = M^{-1} u(src) on level l of the mg: z0 = red-black x1-line
//! sweep, r1 = R (r - A z0) (volume-weighted on curved meshes), z = z0 + P z1 with z1
//! from level l+1, then in a slow solve (cln_swp2) the sweeps in turn (odd, then even);
//! the coarsest level only sweeps

void RadiationVet::VCycle(const int l, const int src, const int dst) {
  const radvet::PhaseMark ph_mark("ph:mom_mg" + std::to_string(l));
  const MgLevel f = GetMgLevel(l);
  LineSolve(f, src, dst, 0, -1);
  LineSolve(f, src, dst, 1, 1);
  if (l == static_cast<int>(cln_mg.size())) return;
  int nmb1 = pmy_pack->nmb_thispack - 1;
  const MgLevel c = GetMgLevel(l+1);
  const int r[3] = {1, f.n[1]/c.n[1], f.n[2]/c.n[2]};
  const bool vw = (l == 0) && (pmy_pack->pmesh->use_spherical_polar ||
                                pmy_pack->pmesh->use_cubed_sphere);
  auto vol = pmy_pack->pcoord->volume;

  // (the mesh's residual with the operator's own rows, but for a
  // layer interface's flux match; a coarse level's across the MeshBlocks' edges too)
  const bool full = l == 0;
  if (full) {
    GhostFill(cln_w, dst, 1, 0, 1);
  } else {
    MgEdges(l, dst);
  }
  auto st = cln_st;
  const int ns = cln_st7 ? 7 : CLN_ST;
  const bool md = pmy_pack->pmesh->multi_d, td = pmy_pack->pmesh->three_d;
  const bool cub = pmy_pack->pmesh->use_cubed_sphere;
  par_for("cls_restrict", DevExeSpace(), 0, nmb1, 0, c.n[2]-1, 0, c.n[1]-1, 0, c.n[0]-1,
  KOKKOS_LAMBDA(const int m, const int kc, const int jc, const int ic) {
    Real s = 0.0;
    for (int a2 = 0; a2 < r[2]; ++a2) {
      for (int a1 = 0; a1 < r[1]; ++a1) {
        const int k = f.o[2] + r[2]*kc + a2, j = f.o[1] + r[1]*jc + a1;
        const int i = f.o[0] + ic;
        Real y = 0.0;
        for (int q = 0; q < ns && full; ++q) {   // (as ApplyOperator)
          int dk, dj, di;
          StOff(q, dk, dj, di);
          if (!StUsed(dk, dj, di, md, td, cub)) continue;
          y += st(m,q,k-f.o[2],j-f.o[1],ic)*f.u(m,dst,k+dk,j+dj,i+di);
        }
        const int pos[3] = {ic%f.t[0], 0, 0};   // (a line's x1 segments)
        if (!full) y = f.u(m,f.a0,k,j,i)*f.u(m,dst,k,j,i);
        for (int d = 0; d < 3 && !full; ++d) {
          if (f.n[d] == 1 && f.o[d] == 0) continue;
          const int dk = (d == 2), dj = (d == 1), di = (d == 0);
          if (d > 0 || pos[0] > 0) {
            y += f.u(m,f.sm[d],k,j,i)*f.u(m,dst,k-dk,j-dj,i-di);
          }
          if (d > 0 || pos[0] < f.t[0] - 1) {
            y += f.u(m,f.sp[d],k,j,i)*f.u(m,dst,k+dk,j+dj,i+di);
          }
        }
        s += (vw ? vol(m,k,j,i) : 1.0)*(f.u(m,src,k,j,i) - y);
      }
    }
    c.u(m,CLS_B,c.o[2]+kc,c.o[1]+jc,ic) = s;
  });
  VCycle(l+1, CLS_B, CLS_X);
  const bool sh = (l == 0);   // (CoarseSetup's P: J's shape on the mesh)
  const Real efl = e_floor;
  auto cs_ = cln_s;
  par_for("cls_prolong", DevExeSpace(), 0, nmb1, f.o[2], f.o[2]+f.n[2]-1,
          f.o[1], f.o[1]+f.n[1]-1, f.o[0], f.o[0]+f.n[0]-1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const Real p = sh ? MgShape(f.u, cs_, efl, m, k, j, i) : 1.0;
    f.u(m,dst,k,j,i) += p*c.u(m,CLS_X,c.o[2] + (k - f.o[2])/r[2],
                              c.o[1] + (j - f.o[1])/r[1],i - f.o[0]);
  });
  if (!cln_swp2) return;
  // (P's steps between the aggregates are error that the next cycle's sweeps start from:
  // the sweeps in turn, mirrored.  A coupling that no sweep reads, of two lines in one
  // colour (the two at a tile's middle) or in two tiles or MeshBlocks, goes in at the values
  // before them: the coarse levels act across all of these, and such a pair of lines kept
  // the step between them)
  if (full) {
    GhostFill(cln_w, dst, 1, 0, 1);
  } else {
    MgEdges(l, dst);
  }
  const int n1 = f.t[1], n2 = f.t[2];
  const bool d3 = f.o[2] > 0 || f.n[2] > 1;
  par_for("cls_pair", DevExeSpace(), 0, nmb1, 0, f.n[2] - 1, 0, f.n[1] - 1, 0, f.n[0] - 1,
  KOKKOS_LAMBDA(const int m, const int pk, const int pj, const int ic) {
    const int qj = pj%n1, qk = pk%n2;
    const int k = f.o[2] + pk, j = f.o[1] + pj, i = f.o[0] + ic;
    Real y = 0.0;   // (a line's colour is mirrored in its tile, LineSolve)
    if (qj == 0 || 2*qj == n1) y += f.u(m,f.sm[1],k,j,i)*f.u(m,dst,k,j-1,i);
    if (qj == n1 - 1 || 2*qj == n1 - 2) y += f.u(m,f.sp[1],k,j,i)*f.u(m,dst,k,j+1,i);
    if (d3 && (qk == 0 || 2*qk == n2)) y += f.u(m,f.sm[2],k,j,i)*f.u(m,dst,k-1,j,i);
    if (d3 && (qk == n2 - 1 || 2*qk == n2 - 2)) {
      y += f.u(m,f.sp[2],k,j,i)*f.u(m,dst,k+1,j,i);
    }
    if (y != 0.0) f.u(m,src,k,j,i) -= y;
  });
  LineSolve(f, src, dst, 1, 1);
  LineSolve(f, src, dst, 0, 1);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::Precondition
//! \brief w(dst) = M^{-1} w(src) (VCycle; it changes its right-hand side: CLW_PW)

void RadiationVet::Precondition(const int src, const int dst) {
  if (src != CLW_PW) {
    auto &id = pmy_pack->pmesh->mb_indcs;
    WorkVec w = cln_w;
    par_for("cln_pw", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, id.ks, id.ke,
            id.js, id.je, id.is, id.ie,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      w(m,CLW_PW,k,j,i) = w(m,src,k,j,i);
    });
  }
  VCycle(0, CLW_PW, dst);
  MlatMean(dst);
}

}  // namespace radvet
