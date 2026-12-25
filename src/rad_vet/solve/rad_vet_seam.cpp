//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_seam.cpp
//! \brief faces shared by MeshBlocks and panels: one value each; the cubed sphere's
//! lateral stress sums.
//!
//!  called from: rad_vet_flux.cpp, rad_vet_newton.cpp, rad_vet_rhs.cpp,
//!    rad_vet_solver.cpp, rad_vet_update.cpp
//!  calls into: rad_vet_bvals.cpp, rad_vet_init.cpp

#include <cstdlib>
#include <functional>

#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "bvals/bvals.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_fluid.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"
#include "utils/scratch_view.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CsFaceTie
//! \brief cubed sphere, the face tie: the nc face slots c0, c1, c2 of a face shared with
//! another MeshBlock take the lower gid's values in our axes (CsSlot), bitwise one
//! value on both sides.  Each cell puts its boundary faces' in CLW_AM + 3 n + q (nc <= 2:
//! the row and vectors of the linear solve, dead outside it), which the ghosts take.  Off
//! the cubed sphere (tie by gid) a periodic self-neighbour takes its low face's (the
//! owner's).
//! fa (nc = 1), in place of the slots: a face density (m, dir, k, j, i), whose two sides
//! may differ by more than round-off: their mean, or 0 (a first-order face) if either is
//! 0 or (an HLL face under <mhd>, HllDensity) their signs differ; flux: a normal flux,
//! the mean of both sides in our axes

void RadiationVet::CsFaceTie(const int nc, const int c0, const int c1, const int c2,
                             const DvceArray5D<Real> &fa, const bool flux) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int is = indcs.is, ie = indcs.ie, js = indcs.js, je = indcs.je;
  const int ks = indcs.ks, ke = indcs.ke, nmb1 = pmy_pack->nmb_thispack - 1;
  SolveArgs x = MakeArgs();
  const bool cub = x.cub, arr = fa.size() > 0;
  const int v0 = arr ? 0 : CLW_AM, nf = x.nf;
  DvceArray5D<Real> vf;
  if (arr) {   // (a hydro stage: its arrays, fa too, may lie over cln_w in the arena)
    vf = ScratchView<DvceArray5D<Real>>("cln_slipv", nmb1 + 1, 3, fa.extent_int(2),
                                        fa.extent_int(3), fa.extent_int(4));
  }
  const WorkVec v = arr ? WorkVec(vf) : cln_w;
  auto gid = pmy_pack->pmb->mb_gid.d_view;
  auto nb = pmy_pack->pmb->nghbr.d_view;
  // (layered mesh: an interface face is matched by LayerBV::FixFlux, not tied)
  Mesh *pm = pmy_pack->pmesh;
  auto rl = pm->layered ? pm->play->Roles() : DvceArray2D<int>("cln_norole", 1, 1);
  const bool lay = pm->layered;
  SolveFor("cln_cstie", nmb1, ks, ke, js, je, is, ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const int c[3] = {c0, c1, c2};
    for (int q = 0; q < nf; ++q) {
      const int u = (q == 0) ? (i == ie) : ((q == 1) ? (j == je) : (k == ke));
      for (int n = 0; n < nc; ++n) {
        const int kf = k + u*(q == 2), jf = j + u*(q == 1), iff = i + u*(q == 0);
        v(m,v0+3*n+q,k,j,i) = arr ? fa(m,q,kf,jf,iff) : x.fc[q](m,c[n],kf,jf,iff);
      }
    }
  });
  if (arr) {
    GhostFill(vf, 0, 3*nc, true, 0, 1);
  } else {
    GhostFill(cln_w, CLW_AM, 3*nc, 0, 1);
  }
  for (int dir = 0; dir < nf; ++dir) {
    const int di = (dir == 0), dj = (dir == 1), dk = (dir == 2);
    auto fc = x.fc[dir];
    SolveFor("cln_cstie2", nmb1, ks, ke+dk, js, je+dj, is, ie+di,
    KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      const bool lin = (dir == 0) ? (i > is) : ((dir == 1) ? (j > js) : (k > ks));
      const bool rin = (dir == 0) ? (i <= ie) : ((dir == 1) ? (j <= je) : (k <= ke));
      if ((lin && rin) || IsBoundaryFace(x, dir, m, k, j, i)) return;
      if (lay && dir == 0 && rl(2*m + (lin ? 1 : 0), 0) != 0) return;
      const int kg = lin ? k : k - dk, jg = lin ? j : j - dj, ig = lin ? i : i - di;
      const int ko = lin ? k - dk : k, jo = lin ? j - dj : j, io = lin ? i - di : i;
      // sp, C: NeighborIndex of the face, 0/4 x1, 8/12 x2, 24/28 x3
      const int gn = cub ? 0 : nb(m,((dir == 2) ? 24 : 8*dir) + 4*lin).gid;
      if (!arr && (cub ? !(x.g(m,CLG_F+7,kg,jg,ig) < x.g(m,CLG_F+7,ko,jo,io))
                       : !(gn < gid(m) || (gn == gid(m) && lin)))) return;
      const int c[3] = {c0, c1, c2};
      Real s = 1.0;
      const int q = cub ? CsSlot(x, dir, m, k, j, i, kg, jg, ig, false, s)/2 : dir;
      for (int n = 0; n < nc; ++n) {
        const Real vn = v(m,v0+3*n+q,kg,jg,ig);
        if (arr) {
          Real &r = fa(m,dir,k,j,i);
          r = flux ? 0.5*r + 0.5*s*vn
                   : (((r > 0.0 && vn > 0.0) || (r < 0.0 && vn < 0.0)) ?
                      0.5*r + 0.5*vn : 0.0);
        } else {
          fc(m,c[n],k,j,i) = s*vn;
        }
      }
    });
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::CsLateralStress
//! \brief cubed sphere: for E in work vector e, the lateral stress sums of
//! every cell and face family q, Y_q = 1/4 sum over its two faces of A n.(P' - P), P = D
//! E (Cartesian, n outward, P' of the cell across; one-sided where a side's ghosts do not
//! carry the field, TransSide).  A face's F_n changes by n.div P of its half cells:
//! A n.(P_R - P_L) plus the other families' Y (FaceStress), exact for uniform P.
//! The owner computes Y and the ghosts take it (a seam face sees the true geometry).

void RadiationVet::CsLateralStress(const int e) {
  if (!pmy_pack->pmesh->multi_d || cln_ysl == e) return;
  cln_ysl = e;
  SolveArgs x = MakeArgs();
  const bool ov = (cln_hmax >= 9);
  // (ray_trk_sf: P_f - P by what crosses the two half cells, PressShare.  Beside an opaque
  // wall a thin cell's face holds the thin side's light, not half of the wall's inner pressure)
  const bool yt = trk_sf;
  // (a cubed-sphere seam face from the light on both its sides; else extrapolated in panel)
  const bool sb = yt;
  if (!pmy_pack->pmesh->use_cubed_sphere) {
    // off the cubed sphere: the sums a face reads (LatSlots), n = e_q, no seams
    auto ya = cln_yl;
    const int nd = LatSlots(pmy_pack->pmesh)/2;
    auto f = KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
      Real y[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
      for (int q = 0; q < x.nf; ++q) {
        const int dk = (q == 2), dj = (q == 1), di = (q == 0);
        // (a side whose ghosts do not carry the field drops out, the other side's weight
        // doubled: one-sided, TransSide)
        const int vl = TransSide(x, q, m, k, j, i, 0);
        const int vh = TransSide(x, q, m, k, j, i, 1);
        const Real wq = (vl + vh == 2) ? 0.25 : 0.5;
        for (int s = -1; s <= 1; s += 2) {
          if (!(s > 0 ? vh : vl)) continue;
          // (every curvilinear mesh its face areas, a stretched x1 too; uniform Cartesian
          // 1/dx)
          const int kf = k + (s > 0)*dk, jf = j + (s > 0)*dj, iff = i + (s > 0)*di;
          Real a = wq*s*(x.geo ? x.area[q](m,kf,jf,iff) : InvDx(x, q, m));
          if (yt) {a *= 2.0*PressShare(x, q, m, kf, jf, iff, s > 0);}
          for (int b = 0; b < nd; ++b) {
            if (b == q) continue;
            const int n = CLN_D11 + 2 + b + q;
            y[2*b+(q > ((b == 0) ? 1 : 0))] += a*
                (x.cs(m,n,k+s*dk,j+s*dj,i+s*di)*x.w(m,e,k+s*dk,j+s*dj,i+s*di) -
                 x.cs(m,n,k,j,i)*x.w(m,e,k,j,i));
          }
        }
      }
      for (int n = 0; n < 2*nd; ++n) ya(m,n,k,j,i) = y[n];
    };
    // (a layered mesh: the ghosts across its x1 interfaces take the coarse cells' lateral
    // slope, so the x1 faces' sums need their lateral ghosts too)
    const uint32_t l = pmy_pack->pmesh->layered ? 03 : 0;
    const std::array<uint32_t, 4> fm = {03, 014 | l, (nd > 2 ? 060u : 0u) | l, 0};
    const std::function<void()> post = [&]() {
      GhostFill(ya, 0, 2*nd, true, ov ? 1 : 0, 1, fm);
    };
    const std::function<void()> fin = [&]() {
      if (ov) GhostFill(ya, 0, 2*nd, true, 2, 1, fm);
    };
    OverlapFor("cln_cslat", pmy_pack, ov, f, fin, -1, post);
    return;
  }
  // the sums' array and first slot
  const bool wl = (CLW_L < cln_w.ns);
  auto ya = wl ? cln_w.s : cln_w.o;
  const int y0 = wl ? CLW_L : CLW_L - cln_w.ns;
  auto f = KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    Real p0[6];   // the cell's own P, once
    for (int n = 0; n < 6; ++n) p0[n] = x.cs(m,CLN_D11+n,k,j,i)*x.w(m,e,k,j,i);
    for (int q = 0; q < 3; ++q) {
      const int dk = (q == 2), dj = (q == 1), di = (q == 0);
      Real y[3] = {0.0, 0.0, 0.0};
      // a side whose ghosts do not carry the field drops out, the other side's weight
      // doubled (one-sided, TransSide)
      const int vl = TransSide(x, q, m, k, j, i, 0);
      const int vh = TransSide(x, q, m, k, j, i, 1);
      // a seam side keeps its face: P from the cells on both sides of the edge (ray_trk_sf),
      // else the ghost's P extrapolated in panel, clamped (CsSeamCoef); an open boundary
      // drops its side, the other's weight doubled
      const bool o2 = (vl + vh == 1) && x.mbc(m,2*q+vl) == BoundaryFlag::panel;
      const Real wq = (vl + vh == 2 || o2) ? 0.25 : 0.5;
      // no family past the mesh's dimension
      for (int s = -1; s <= 1 && q < x.nf; s += 2) {
        const int kf = k + (s > 0)*dk, jf = j + (s > 0)*dj, iff = i + (s > 0)*di;
        const bool ex = o2 && !TransSide(x, q, m, k, j, i, s > 0);
        if (!ex && !TransSide(x, q, m, k, j, i, s > 0)) continue;
        Real a = wq*s*x.area[q](m,kf,jf,iff);
        if (yt && !ex) {a *= 2.0*PressShare(x, q, m, kf, jf, iff, s > 0);}
        if (!ex) {   // each component's P(s) - P(0) and the normal once
          Real dp[6], nf[3];
          for (int n = 0; n < 6; ++n) {
            dp[n] = x.cs(m,CLN_D11+n,k+s*dk,j+s*dj,i+s*di)*x.w(m,e,k+s*dk,j+s*dj,i+s*di) -
                    p0[n];
          }
          for (int c = 0; c < 3; ++c) nf[c] = NumFaceDirs(x, c, q, m, kf, jf, iff);
          for (int b = 0; b < 3; ++b) {
            for (int c = 0; c < 3; ++c) y[b] += a*nf[c]*dp[(b == c) ? b : 2 + b + c];
          }
          continue;
        }
        if (sb) {
          // a seam face: P between its two cells by the face's own PressShare, on the
          // cells' line and on the next one along the seam, lam between them (SeamShare:
          // the two centres lie off the face's centre along it).  Linear in E, no switch;
          // both panels form the same number.  The next line takes this face's share, not
          // its own: that line may lie in the halo, where cln_kd is not filled
          int tk = 0, tj = 0;
          const Real lam = SeamShare(x, q, m, kf, jf, iff, tk, tj);
          const Real w0 = yt ? PressShare(x, q, m, kf, jf, iff, s > 0) : 0.5;
          Real dp[6];
          for (int n = 0; n < 6; ++n) {
            auto line = [&](const int kk, const int jj) {
              const Real p = x.cs(m,CLN_D11+n,kk,jj,i)*x.w(m,e,kk,jj,i);
              return p + w0*(x.cs(m,CLN_D11+n,kk+s*dk,jj+s*dj,i)*
                             x.w(m,e,kk+s*dk,jj+s*dj,i) - p);
            };
            const Real f0 = line(k, j), f1 = (lam > 0.0) ? line(k + tk, j + tj) : f0;
            dp[n] = (1.0 - lam)*f0 + lam*f1 - p0[n];
          }
          for (int b = 0; b < 3; ++b) {
            for (int c = 0; c < 3; ++c) {
              y[b] += 2.0*a*x.g.At<CLG_N>(m,3*q+c,kf,jf,iff)*dp[(b == c) ? b : 2 + b + c];
            }
          }
          continue;
        }
        for (int b = 0; b < 3; ++b) {
          for (int c = 0; c < 3; ++c) {
            const int n = CLN_D11 + ((b == c) ? b : 2 + b + c);
            auto p = [&](const int o) {
              return x.cs(m,n,k+o*dk,j+o*dj,i+o*di)*x.w(m,e,k+o*dk,j+o*dj,i+o*di);
            };
            Real cf[3] = {0.0, 0.0, 0.0};
            if (ex) CsSeamCoef(x, n, q, m, k, j, i, -s, cf);
            y[b] += a*x.g.At<CLG_N>(m,3*q+c,kf,jf,iff)*(ex ? cf[0]*p(0) + cf[1]*p(-s) +
                                                         cf[2]*p(-2*s) : p(s) - p(0));
          }
        }
      }
      for (int b = 0; b < 3; ++b) ya(m,y0+3*q+b,k,j,i) = y[b];
    }
  };
  // the cells it sends first, its exchange in flight behind the inner ones; read by the
  // faces' own cells: depth 1, the two families other than the face's (CsLat)
  const std::function<void()> post = [&]() {
    GhostFill(ya, y0, 9, true, ov ? 1 : 0, 1, {0770, 0707, 0077, 0});
  };
  const std::function<void()> fin = [&]() {
    if (ov) GhostFill(ya, y0, 9, true, 2, 1);
  };
  OverlapFor("cln_cslat", pmy_pack, ov, f, fin, -1, post);
}

}  // namespace radvet
