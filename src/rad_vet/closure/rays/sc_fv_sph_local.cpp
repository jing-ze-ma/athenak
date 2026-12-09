//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_fv_sph_local.cpp
//! \brief <rad_vet>/ray_fv on sp, ray_fv_frame = local (frame A): finite-volume discrete
//! ordinates with directions fixed in the cell's frame, n = mu r + eta th + xi ph,
//! eta = s cos w, xi = s sin w, s = sqrt(1 - mu^2), on the (mu, w) product set (GL mu
//! ascending, w_k = (k + 1/2) 2 pi / nw); vgd_dir holds (mu, eta, xi, weight).
//!
//! Conservative streaming over the true curved cell (Liouville: the angular velocities
//! dmu/ds = (1 - mu^2)/r and dw/ds = -s sin w cot/r cancel div n at fixed (mu, w)):
//!   faces mu A_r, eta A_th, xi A_ph;
//!   mu edges (c_r / wt_m)(al_{m+1/2} I_m - al_{m-1/2} I_{m-1}), c_r = (A_r,hi - A_r,lo)/2,
//!     al_{m+1/2} - al_{m-1/2} = -2 wt_m mu_m (wt: the GL weight, sum 2);
//!   w edges v_e I_up(e), v_e = -s c_t b_e, c_t = A_th,hi - A_th,lo,
//!     b_{k+1/2} - b_{k-1/2} = cos w_k (b = 0 at w = 0, pi exactly).
//! A uniform isotropic field is exact per direction, and sum_d w_d T_d = 0 per cell, so
//! E = sum w I is the photon count of the faces alone.
//! Order: mu rings ascending; the w flow runs toward w = 0 where c_t > 0 (north rows) and
//! toward w = pi where c_t < 0 (south): the (cell, angle) graph has one 4-cycle across
//! the equator, broken by sweeping the north rows first: their eta < 0 inflow through the
//! equator (and a theta-periodic seam's inflow from a later row) is the previous build's.
//! Inside a phase four groups (sign mu, then the hemisphere's first / second eta sign)
//! share one r and theta order; one launch per level = r rank + theta rank + angle step,
//! one team per (shell, row, direction) solving its periodic phi ring exactly (cyclic
//! bidiagonal: a scan of the cells' affine maps in their upwind neighbour).
//! Space in deviation form: face = I_U + b (S_D - S_U) between swept cells (b = FvsB,
//! frame B's), cut in the sweep so a face keeps half its upwind I and a cell's outflow
//! corrections take at most half its inflow + source (FvCut, FvLow), ray_fv_nit ring
//! iterations; second order: rays/sc_fv_sph.hpp.
//! Doppler: chi Gamma, S Gamma^-4 (Gamma of the local n in the gas's local beta).
//! Lateral MeshBlocks: a block face is a lagged link (the neighbour's stored outflow of
//! the last sweep: Blk); the phi ring of a block that is not the whole ring is an open
//! march; across a block face the slopes take no U, UU, D (first order there; D's S is
//! the band's), so 1, 2, 4 ranks agree bitwise. Every lagged link (equator, seam, block
//! face) reads rows kept at the start of each later sweep and after the face sums, which
//! take the rows the last sweep read (single valued as the reader saw them);
//! ray_fv_tol > 0 sweeps until the rows change by at most tol (ray_fv_sweeps at most).
//! Several MeshBlocks along x1: per (phase, group) the levels in the group's mu order,
//! each from the r-face outflow of the level before (ScFvsX1Take, as frame B), so a
//! block's x1 face is exact (same sweep) and first order; each block from its own cut.
//! ray_fv_wrap (study): the ring of a block that is the whole ring is cut at its low phi
//! face, a lagged link as a block face (the block's own kept row). Without the loop the
//! cells are swept one by one: pass 1 mu <= 0, pass 2 mu > 0, level = shell offset + the
//! longest path over (phi rank, row, direction) (ScFvLocOrder), one flat launch per level.
//! Scope: ring off, open x1, periodic phi.
//!
//!  called from: rays/sc_sph_sweep.cpp (ScSweep)

#include <math.h>

#include <algorithm>
#include <cstdio>
#include <string>
#include <type_traits>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "rad_vet/closure/rays/sc_fv_sph.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"

namespace radvet {

namespace {

// angle table columns (vgd_fva_t): mu, eta, xi, al_hi/wt, al_lo/wt, -s b_lo, -s b_hi,
// the w neighbours below / above (as Real), the ring m, its GL weight wt, the mu edge
// e_{m+1} = -1 + sum of the weights up to m
constexpr int FA_NT = 12;
// cut (iii) re-solves before the one-shot floor (FvFloor)
constexpr int FV_FIX = 8;

// what the outflow corrections of one (cell, direction) read, by face f (ScFvLoc::Corr):
// c + s FvLim((p - pu)/du, dl, (pd - p)/dd) with p = x - z; s = 0: no slope
struct FvaNb {
  Real c[5], s[5], z[5], pu[5], pd[5], dl[5], du[5], dd[5];
  bool hu[5], hn[5];
  KOKKOS_INLINE_FUNCTION
  void Set(const int f, const Real sf, const Real u, const Real l, const bool h,
           const Real d, const bool n) {
    s[f] = sf; pu[f] = u; dl[f] = l; hu[f] = h; pd[f] = d; hn[f] = n;
  }
};

struct ScFvLoc {
  RadiationVet::ScIView vi;
  RadiationVet::ScTdK td;
  DvceArray5D<Real> cx, iw;   // the band's packed cells (vgd_fvs_cx, FVS_*)
  DvceArray2D<Real> at, x1f, x1v, x2f, x3f;
  DvceArray3D<Real> tj;   // (m, j, :) sin, cos of x2f
  DvceArray4D<Real> dxf[3];   // (SolveArgs dxf: the cell-centre distances across faces)
  RadiationVet::ScTdK tn;   // I^n (tna: made)
  FvStore st;   // the stored outflow values (Of) and the ring solve's beta codes (Ob)
  DvceArray4D<Real> lg;   // (3 m + slot, k, i - is, d): the rows lagged links read (Of 1)
  Kokkos::View<int **, LayoutWrapper, DevMemSpace> rows;   // (2 m + phase): count, rows
  // lateral MeshBlocks (mb): the block-face rows (m, slot, i, d) of the last sweep
  // (vgd_fvs_lg, slots as frame B's), a remote neighbour's (vgd_fvs_lr), the neighbours
  DvceArray4D<Real> bs, bsr;
  Kokkos::View<int **, LayoutWrapper, DevMemSpace> nf;   // vgd_fvs_nb
  DvceArray1D<int> hl;    // vgd_hloc
  DvceArray1D<int> xf;    // vgd_x1f (x1 level, ends)
  DvceArray3D<Real> xr;   // vgd_fvs_x1 (hi, m, d n2 n3 + ..): the x1 neighbour's r outflow
  // i0: the lowest swept shell (ranges); cg (st.c0): the cut of the mesh's x1 column of this
  // sweep and of the sweep that wrote of
  int is = 0, ie = 0, js = 0, je = 0, ks = 0, ke = 0, wb = 0, i0 = 0, n1 = 0, n2 = 0, n3 = 0;
  int n = 0, nw = 0, nit = 2, cg = 0;
  // per2: theta wraps inside the block (periodic, one block in theta); c3: the phi ring
  // is closed (one block in phi, c1, and not ray_fv_wrap, wv: cyclic, else an open march)
  bool emi = false, per2 = false, dop = false, tna = false, sw0 = false, o2s = false;
  bool o2a = false, mb = false, c3 = true, c1 = true, wv = false;
  Real iemit = 0.0, ihi = 0.0, ic = 1.0, tau0 = 0.0;

  KOKKOS_INLINE_FUNCTION
  Real &I(const int m, const int d, const int k, const int j, const int i) const {
    return vi(m,d,k - ks + wb,j - js + wb,i);
  }
  KOKKOS_INLINE_FUNCTION
  Real Cs(const int m, const int v, const int k, const int j, const int i) const {
    return cx(m,k - ks + wb,j - js + wb,i,v);
  }
  // Gamma of direction d in the gas of cell (k, j, i) (1 at rest)
  KOKKOS_INLINE_FUNCTION
  Real Gam(const int m, const int d, const int k, const int j, const int i) const {
    if (!dop) return 1.0;
    const Real nb = at(d,0)*Cs(m, FVS_B, k, j, i) + at(d,1)*Cs(m, FVS_B+1, k, j, i) +
                    at(d,2)*Cs(m, FVS_B+2, k, j, i);
    return (1.0 - nb)/sqrt(Cs(m, FVS_Q, k, j, i));
  }
  KOKKOS_INLINE_FUNCTION
  Real Sd(const int m, const int d, const int k, const int j, const int i) const {
    const Real g = Gam(m, d, k, j, i);
    return Cs(m, FVS_S, k, j, i)/SQR(SQR(g));
  }
  // 2 FvsB of the face (kf, jf, i_f) along a between a cell (chi c) and D (k, j, i)
  KOKKOS_INLINE_FUNCTION
  Real B2(const int m, const int d, const int a, const Real c, const int k, const int j,
          const int i, const int kf, const int jf, const int i_f) const {
    return 2.0*FvsB(c, Cs(m, FVS_CHI, k, j, i)*Gam(m, d, k, j, i), dxf[a](m,kf,jf,i_f));
  }
  // block m's x1 level and its first shell above the column cut c (local; n1: none)
  KOKKOS_INLINE_FUNCTION
  int Lx(const int m) const {return xf(m) >> 3;}
  KOKKOS_INLINE_FUNCTION
  int I0(const int m, const int c) const {
    const int l = c - Lx(m)*n1;
    return (l < 0) ? 0 : ((l > n1) ? n1 : l);
  }
  KOKKOS_INLINE_FUNCTION
  bool Swept(const int m, const int i) const {return i >= is + I0(m, cg) && i <= ie;}
  // of holds shell i (the last sweep's; an accept build or a lower cut since: I)
  KOKKOS_INLINE_FUNCTION
  bool Kept(const int m, const int i) const {return st.Kept(Lx(m)*n1, i) && i <= ie;}
  KOKKOS_INLINE_FUNCTION
  void Geo(const int m, const int k, const int j, const int i, Real &v, Real ar[2],
           Real ath[2], Real &aph) const {
    const Real r1 = x1f(m,i), r2 = x1f(m,i+1), t1 = x2f(m,j), t2 = x2f(m,j+1);
    const Real dp = x3f(m,k+1) - x3f(m,k), hr = 0.5*(r2*r2 - r1*r1);
    const Real dc = tj(m,j,1) - tj(m,j+1,1);
    Real s1 = tj(m,j,0), s2 = tj(m,j+1,0);
    if (fabs(s1) < 1.0e-15) s1 = 0.0;   // a pole
    if (fabs(s2) < 1.0e-15) s2 = 0.0;
    v = (r2*r2*r2 - r1*r1*r1)/3.0*dc*dp;
    ar[0] = r1*r1*dc*dp;
    ar[1] = r2*r2*dc*dp;
    ath[0] = s1*hr*dp;
    ath[1] = s2*hr*dp;
    aph = hr*(t2 - t1);
  }
  // the theta neighbour of row j (hi: across the high face); a periodic seam's image
  KOKKOS_INLINE_FUNCTION
  int Jn(const int j, const int hi) const {
    const int jn = j + (hi ? 1 : -1);
    if (jn < js) return per2 ? je : -1;
    if (jn > je) return per2 ? js : -1;
    return jn;
  }
  // the hemisphere phase of row j (0 north: swept first)
  KOKKOS_INLINE_FUNCTION
  int Ph(const int m, const int j) const {
    return (tj(m,j+1,0) - tj(m,j,0) > 0.0) ? 0 : 1;
  }
  // the block's first south row (-1 none)
  KOKKOS_INLINE_FUNCTION
  int J0s(const int m) const {return (rows(2*m + 1,0) > 0) ? rows(2*m + 1,1) : -1;}
  // the lag slot of row j (a seam row or the first south row), -1 none
  KOKKOS_INLINE_FUNCTION
  int Slot(const int m, const int j) const {
    return (j == js) ? 0 : ((j == je) ? 1 : ((j == J0s(m)) ? 2 : -1));
  }
  // row ju, read by row j along eta, is swept after j (the equator, a seam): the previous
  // build's I (vgd_i is the build's scratch in between, so the rows are kept in lg)
  KOKKOS_INLINE_FUNCTION
  bool Lagged(const int m, const int ju, const int j, const Real et) const {
    const int pu = Ph(m, ju), pj = Ph(m, j);
    return pu > pj || (pu == pj && ((et > 0.0) ? ju > j : ju < j));
  }
  // ring cell k + s (cyclic; an open ring: beyond the block, the band ghost)
  KOKKOS_INLINE_FUNCTION
  int Kn(const int k, const int s) const {
    return c1 ? ks + ((k - ks + s) % n3 + n3) % n3 : k + s;
  }
  KOKKOS_INLINE_FUNCTION
  bool Kin(const int k) const {return c3 || (k >= ks && k <= ke);}
  // face hi of (m, k, j) along a (1 theta, 2 phi) is a lateral MeshBlock face
  KOKKOS_INLINE_FUNCTION
  bool Bf(const int m, const int a, const int hi, const int k, const int j) const {
    if (a == 1) return mb && !per2 && j == (hi ? je : js) && nf(m,hi) != 0;
    return !c3 && k == (hi ? ke : ks);
  }
  // the inflow of d through block face hi of (m, k, j, i) along a: the neighbour's stored
  // outflow on its facing row, kept after the last sweep (on-rank: its bs, remote: bsr)
  KOKKOS_INLINE_FUNCTION
  Real Blk(const int m, const int a, const int hi, const int d, const int k, const int j,
           const int i) const {
    const int s = (a == 1) ? (1 - hi)*n3 + k - ks : 2*n3 + (1 - hi)*n2 + j - js;
    const int nl = hl(8*m + ((a == 1) ? 3 + hi : 1 + 5*hi));
    return (nl >= 0) ? bs(nl,s,i,d) : bsr(m,s,i,d);
  }
  // the stored outflow value of (cell, d), f = 0 r, 1 theta, 2 phi face, 3 mu edge
  // m + 1/2, 4 the w outflow edge: what the downstream side reads
  KOKKOS_INLINE_FUNCTION
  Real &Of(const int m, const int f, const int d, const int k, const int j,
           const int i) const {
    return st.V(m, f, d, k, j, i);
  }
  // h of f (FvBeta: the upwind branch's dc/dx; the mu edge's per-unit-mu slope)
  KOKKOS_INLINE_FUNCTION
  Real H(const int d, const int f, const int code) const {
    return (code == 1 && f == 3) ? (at(d,11) - at(d,0))/(at(d,0) - at(d - nw,0)) : 0.5;
  }
  // a cell not swept yet in this sweep: I in place; at a build's first sweep (vgd_i holds
  // no earlier build) I^n (S where unstored)
  KOKKOS_INLINE_FUNCTION
  Real Ip(const int m, const int d, const int k, const int j, const int i) const {
    if (!sw0) return I(m, d, k, j, i);
    const Real s0 = Sd(m, d, k, j, i);
    return tna ? tn.In(s0, m, d, k - ks + wb, j - js + wb, i) : s0;
  }
  // the parts of (m, k, j, i), d's balance that do not depend on its phi ring: rin
  // (source and the stored upwind values times their coefficients), base = V (chi + q),
  // the outflow coefficients a[f] (|n.A| of the faces, mu / w edge speeds), sc = S
  KOKKOS_INLINE_FUNCTION
  void Inflow(const int m, const int d, const int k, const int j, const int i, Real &rin,
              Real &base, Real a[5], Real &sc) const {
    const Real u = at(d,0), et = at(d,1), xs = at(d,2);
    Real v, ar[2], ath[2], aph;
    Geo(m, k, j, i, v, ar, ath, aph);
    const Real g = Gam(m, d, k, j, i), chi = Cs(m, FVS_CHI, k, j, i)*g;
    sc = Cs(m, FVS_S, k, j, i)/SQR(SQR(g));
    rin = v*(chi*sc + td.q*td.In(sc, m, d, k - ks + wb, j - js + wb, i));
    base = v*(td.q + chi);
    // r (the ray cut: the cell below's diffusion-limit intensity; a block's x1 face:
    // the x1 neighbour's outflow of this sweep)
    const int ou = (u > 0.0) ? 1 : 0, iu = ou ? i - 1 : i + 1;
    const int x1 = (d*n3 + k - ks)*n2 + j - js;
    Real fr = (xf(m) & 2) ? ihi : xr(1,m,x1);
    if (Swept(m, iu)) {
      fr = Of(m, 0, d, k, j, iu);
    } else if (ou && cg < Lx(m)*n1) {
      fr = xr(0,m,x1);
    } else if (ou && (I0(m, cg) > 0 || Lx(m) > 0)) {
      const Real fv[3] = {iw(m,VET_IW_F1,k,j,i-1), iw(m,VET_IW_F2,k,j,i-1),
                          iw(m,VET_IW_F3,k,j,i-1)};
      const Real e[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
      const Real nv[3] = {u, et, xs};
      fr = ThickI(e, fv, iw(m,VET_IW_EN,k,j,i-1), ic, nv);
    } else if (ou) {
      fr = emi ? iemit : sc;
    }
    rin += fabs(u)*ar[1 - ou]*fr;
    a[0] = fabs(u)*ar[ou];
    // theta (a pole has no area; a lagged link reads the kept row, a block face the
    // neighbour's)
    const int ot = (et > 0.0) ? 1 : 0, ju = Jn(j, 1 - ot);
    if (ju >= 0 && ath[1 - ot] != 0.0) {
      rin += fabs(et)*ath[1 - ot]*(Lagged(m, ju, j, et) ?
                                   lg(3*m + Slot(m, ju),k - ks,i - is,d) :
                                   Of(m, 1, d, k, ju, i));
    } else if (ath[1 - ot] != 0.0 && Bf(m, 1, 1 - ot, k, j)) {
      rin += fabs(et)*ath[1 - ot]*Blk(m, 1, 1 - ot, d, k, j, i);
    }
    a[1] = fabs(et)*ath[ot];
    a[2] = fabs(xs)*aph;   // (the phi inflow is the ring's)
    // mu edges: in from ring m - 1, out through m + 1/2
    const Real cr = 0.5*(ar[1] - ar[0]);
    if (at(d,4) != 0.0) rin += cr*at(d,4)*Of(m, 3, d - nw, k, j, i);
    a[3] = cr*at(d,3);
    // w edges: v_e = -s b_e c_t toward +w
    const Real ct = ath[1] - ath[0], vl = at(d,5)*ct, vh = at(d,6)*ct;
    a[4] = fmax(vh, 0.0) + fmax(-vl, 0.0);
    if (vh < 0.0) rin -= vh*Of(m, 4, static_cast<int>(at(d,8)), k, j, i);
    if (vl > 0.0) rin += vl*Of(m, 4, static_cast<int>(at(d,7)), k, j, i);
  }
  // the outflow corrections c[f] (face = x + c) of (m, k, j, i), d at the iterate x: b (S_D - S_c) + sig/2 on the faces (b = FvsB, 0 without a D; sig limited on
  // psi = I - 2 b S, ray_fv_o2s),
  // the limited per-unit-mu slope to the mu edge and sig/2 on I along w (ray_fv_o2a); br:
  // 1 where the limiter took the upwind branch (linear in x, Beta), else frozen at the
  // iterate. Across a block face U, UU and D are not available (D's S is the band's)
  // (Gather: all that does not depend on x, read once per cell)
  KOKKOS_INLINE_FUNCTION
  void Corr(const FvaNb &q, const Real x, Real c[5], int br[5]) const {
#pragma unroll
    for (int f = 0; f < 5; ++f) {
      const Real p = x - q.z[f];
      c[f] = q.c[f];
      br[f] = 0;
      if (q.s[f] != 0.0) {
        c[f] += q.s[f]*FvLim((p - q.pu[f])/q.du[f], q.dl[f], q.hu[f],
                             q.hn[f] ? (q.pd[f] - p)/q.dd[f] : 0.0, q.hn[f], br[f]);
      }
    }
  }
  KOKKOS_INLINE_FUNCTION
  void Gather(const int m, const int d, const int k, const int j, const int i,
              const Real sc, FvaNb &q) const {
    const Real u = at(d,0), et = at(d,1), xs = at(d,2);
    const Real ch = Cs(m, FVS_CHI, k, j, i)*Gam(m, d, k, j, i);
#pragma unroll
    for (int f = 0; f < 5; ++f) {
      q.c[f] = q.s[f] = q.z[f] = q.pu[f] = q.pd[f] = q.dl[f] = 0.0;
      q.du[f] = q.dd[f] = 1.0;
      q.hu[f] = q.hn[f] = false;
    }
    // r
    const int sr = (u > 0.0) ? 1 : -1, iu = i - sr, iuu = i - 2*sr, idn = i + sr;
    const bool hd = Swept(m, idn), ha = Swept(m, iuu);
    Real b2 = hd ? B2(m, d, 0, ch, k, j, idn, k, j, i + (sr > 0)) : 0.0;
    q.z[0] = b2*sc;
    if (hd) {
      const Real rf = x1f(m,i+(sr > 0)), cd = Cs(m, FVS_CHI, k, j, idn)*Gam(m, d, k, j, idn);
      q.c[0] = FvsTauShare(ch*fabs(rf - x1v(m,i)), cd*fabs(rf - x1v(m,idn)), tau0)*b2*
             (Sd(m, d, k, j, idn) - sc);
    }
    if (o2s && Swept(m, iu)) {
      const Real pu = I(m, d, k, j, iu) - b2*Sd(m, d, k, j, iu);
      const Real puu = ha ? I(m, d, k, j, iuu) - b2*Sd(m, d, k, j, iuu) : 0.0;
      const Real pd = hd ? Ip(m, d, k, j, idn) - b2*Sd(m, d, k, j, idn) : 0.0;
      q.Set(0, 0.5, pu, ha ? pu - puu : 0.0, ha, pd, hd);
    }
    // theta (a lagged upwind row: its previous I)
    const int ot = (et > 0.0) ? 1 : 0, ju = Jn(j, 1 - ot), jd = Jn(j, ot);
    const int jg = (jd < 0 && Bf(m, 1, ot, k, j)) ? j + 2*ot - 1 : jd;
    b2 = (jg >= 0) ? B2(m, d, 1, ch, k, jg, i, k, j + ot, i) : 0.0;
    q.z[1] = b2*sc;
    if (jg >= 0) q.c[1] = 0.5*b2*(Sd(m, d, k, jg, i) - sc);
    if (o2s && ju >= 0) {
      const int juu = Jn(ju, 1 - ot);
      const bool hu = juu >= 0;
      const Real pu = (Lagged(m, ju, j, et) ? Ip(m, d, k, ju, i) : I(m, d, k, ju, i)) -
                      b2*Sd(m, d, k, ju, i);
      const Real puu = hu ? (Lagged(m, juu, j, et) ? Ip(m, d, k, juu, i)
                                                   : I(m, d, k, juu, i)) -
                            b2*Sd(m, d, k, juu, i) : 0.0;
      q.Set(1, 0.5, pu, pu - puu, hu,
            (jd >= 0) ? Ip(m, d, k, jd, i) - b2*Sd(m, d, k, jd, i) : 0.0, jd >= 0);
    }
    // phi (the ring iterate)
    const int sx = (xs > 0.0) ? 1 : -1, ku = Kn(k, -sx), kuu = Kn(k, -2*sx), kd = Kn(k, sx);
    b2 = B2(m, d, 2, ch, kd, j, i, k + (sx > 0), j, i);
    q.z[2] = b2*sc;
    q.c[2] = 0.5*b2*(Sd(m, d, kd, j, i) - sc);
    if (o2s && (n3 > 2 || !c3) && Kin(k - sx)) {
      const bool hu = Kin(k - 2*sx), hn = Kin(k + sx);
      const Real pu = I(m, d, ku, j, i) - b2*Sd(m, d, ku, j, i);
      const Real puu = hu ? I(m, d, kuu, j, i) - b2*Sd(m, d, kuu, j, i) : 0.0;
      const Real pd = hn ? (wv ? Ip(m, d, kd, j, i) : I(m, d, kd, j, i)) -
                           b2*Sd(m, d, kd, j, i) : 0.0;
      q.Set(2, 0.5, pu, hu ? pu - puu : 0.0, hu, pd, hn);
    }
    // mu edge m + 1/2 (GL nodes: per unit mu; edge e_{m+1} = -1 + sum of the weights)
    const int mr = static_cast<int>(at(d,9));
    if (o2a && mr > 0 && at(d,3) > 0.0) {
      const bool hu = mr > 1, hn = (d + nw < n);
      const Real mm = at(d - nw,0), iu_ = I(m, d - nw, k, j, i);
      const Real dll = hu ? (iu_ - I(m, d - 2*nw, k, j, i))/(mm - at(d - 2*nw,0)) : 0.0;
      q.du[3] = u - mm;
      if (hn) q.dd[3] = at(d + nw,0) - u;
      q.Set(3, at(d,11) - u, iu_, dll, hu, hn ? Ip(m, d + nw, k, j, i) : 0.0, hn);
    }
    // w outflow edge, along the w flow (an inflow edge at w = 0, pi has no upstream)
    const Real ctn = tj(m,j+1,0) - tj(m,j,0), vl = at(d,5)*ctn, vh = at(d,6)*ctn;
    const Real vin = (vh > 0.0) ? vl : vh;
    if (o2a && (vh > 0.0 || vl < 0.0) && vin != 0.0) {
      const int up = (vh > 0.0) ? 7 : 8, dn = 15 - up;   // the w neighbour up / downstream
      const int du = static_cast<int>(at(d,up)), duu = static_cast<int>(at(du,up));
      const int dd = static_cast<int>(at(d,dn));
      const bool hu = at(du,(vh > 0.0) ? 5 : 6) != 0.0;
      const Real iu_ = I(m, du, k, j, i);
      q.Set(4, 0.5, iu_, iu_ - I(m, duu, k, j, i), hu, Ip(m, dd, k, j, i), true);
    }
  }
  // the phi ring of (m, j, i) in direction d, one team (lanes over the ring cells; t: the
  // position in sweep order): the inflow parts once, then nit iterations of (corrections
  // at the iterate, cuts (i)-(iii), exact solve), then the stored faces; the ring's
  // iterate lives in vi, each cell's alpha_f, beta_f in the team's scratch. Each cell is
  // affine in its upwind neighbour, x_t = Q_t + P_t x_{t-1}: a scan of the composed maps
  // (fixed tree order, in sweep order: a phi mirror maps it onto itself) gives x_t from
  // the closing value x_{n3-1}. Phi split into blocks: an open march from the upwind
  // neighbour's kept outflow (Blk, P_0 = 0)
  KOKKOS_INLINE_FUNCTION
  void Ring(const TeamMember_t &tm, const ScrArray2D<Real> &w, const int m, const int d,
            const int j, const int i) const {
    const Real xs = at(d,2);
    const int sx = (xs > 0.0) ? 1 : -1, k0 = (xs > 0.0) ? ks : ke;
    const Real fin = c3 ? 0.0 : Blk(m, 2, (xs > 0.0) ? 0 : 1, d, k0, j, i);
    // w rows: 0 rin, 1 base, 2 sc, 3-7 a, 8-11 the scan's (P, Q) ping-pong, 12-16 alpha,
    // 17-21 beta, 22 dk, 23 sum a alpha
    Kokkos::parallel_for(Kokkos::TeamThreadRange(tm, n3), [&](const int t) {
      const int k = Kn(k0, sx*t);
      if (sw0) I(m, d, k, j, i) = Ip(m, d, k, j, i);
      Real a[5];
      Inflow(m, d, k, j, i, w(0,t), w(1,t), a, w(2,t));
      for (int f = 0; f < 5; ++f) w(3+f,t) = a[f];
    });
    tm.team_barrier();
    for (int it = 0; it < nit; ++it) {
      // c = alpha + beta x: cuts (i)/(ii) at the iterate (FvCut)
      Kokkos::parallel_for(Kokkos::TeamThreadRange(tm, n3), [&](const int t) {
        const int k = Kn(k0, sx*t);
        Real a[5], c[5], h[5];
        int br[5];
        FvaNb q;
        Gather(m, d, k, j, i, w(2,t), q);
        Corr(q, I(m, d, k, j, i), c, br);
        for (int f = 0; f < 5; ++f) {
          h[f] = H(d, f, br[f]);
          a[f] = w(3+f,t);
        }
        FvCut(5, I(m, d, k, j, i), w(0,t), a, h, c, br);
        for (int f = 0; f < 5; ++f) {
          w(12+f,t) = c[f];
          w(17+f,t) = FvBeta(br[f], h[f]);
        }
      });
      tm.team_barrier();
      // the exact solve; (iii) a value below x/2 at the solution becomes a fraction face,
      // solved again; at pass FV_FIX the floor (FvFloor) instead, solved once: then every
      // value >= x/2 by construction, so the passes are bounded
      for (int fix = 0; fix <= FV_FIX; ++fix) {
        Kokkos::parallel_for(Kokkos::TeamThreadRange(tm, n3), [&](const int t) {
          Real dk = w(1,t), dw = 0.0;
          for (int f = 0; f < 5; ++f) dk += w(3+f,t)*(1.0 + w(17+f,t));
          if (fix == FV_FIX) {
            Real c[5], b[5];
            for (int f = 0; f < 5; ++f) {c[f] = w(12+f,t); b[f] = w(17+f,t);}
            FvFloor(5, 0.5*w(0,t)/dk, b, c);
            for (int f = 0; f < 5; ++f) w(12+f,t) = c[f];
          }
          for (int f = 0; f < 5; ++f) dw += w(3+f,t)*w(12+f,t);
          w(22,t) = dk;
          w(23,t) = dw;
        });
        tm.team_barrier();
        Kokkos::parallel_for(Kokkos::TeamThreadRange(tm, n3), [&](const int t) {
          const int tu = (t > 0) ? t - 1 : n3 - 1;
          const bool op = !c3 && t == 0;
          const Real a2 = w(5,t), dk = w(22,t);
          w(8,t) = op ? 0.0 : a2*(1.0 + w(19,tu))/dk;
          w(9,t) = (w(0,t) - w(23,t) + a2*(op ? fin : w(14,tu)))/dk;
        });
        tm.team_barrier();
        int src = 8;
        for (int s = 1; s < n3; s *= 2, src = 18 - src) {   // (P, Q)_t o (P, Q)_{t-s}
          Kokkos::parallel_for(Kokkos::TeamThreadRange(tm, n3), [&](const int t) {
            const Real p = w(src,t), q = w(src+1,t);
            w(18-src,t) = (t >= s) ? p*w(src,t-s) : p;
            w(19-src,t) = (t >= s) ? q + p*w(src+1,t-s) : q;
          });
          tm.team_barrier();
        }
        const Real pn = w(src,n3-1), qn = w(src+1,n3-1);
        const Real xl = (pn < 1.0) ? qn/(1.0 - pn) : qn;
        int bad = 0;
        Kokkos::parallel_reduce(Kokkos::TeamThreadRange(tm, n3), [&](const int t, int &nb) {
          const Real x = w(src+1,t) + w(src,t)*xl;
          I(m, d, Kn(k0, sx*t), j, i) = x;
          for (int f = 0; f < 5; ++f) {
            if (FvLow(x, w(17+f,t), w(12+f,t))) {
              w(12+f,t) = 0.0;
              w(17+f,t) = -0.5;
              ++nb;
            }
          }
        }, bad);
        tm.team_barrier();
        if (bad == 0) break;
      }
    }
    Kokkos::parallel_for(Kokkos::TeamThreadRange(tm, n3), [&](const int t) {
      const int k = Kn(k0, sx*t);
      const Real x = I(m, d, k, j, i);
      for (int f = 0; f < 5; ++f) Of(m, f, d, k, j, i) = w(12+f,t) + (1.0 + w(17+f,t))*x;
    });
  }
  // the phi inflow of (m, k, j, i), d: the upwind cell's stored outflow, across a block
  // face or the cut the kept row
  KOKKOS_INLINE_FUNCTION
  Real PhiIn(const int m, const int d, const int k, const int j, const int i) const {
    const int hi = (at(d,2) > 0.0) ? 0 : 1;
    return Bf(m, 2, hi, k, j) ? Blk(m, 2, hi, d, k, j, i)
                              : Of(m, 2, d, Kn(k, 2*hi - 1), j, i);
  }
  // ray_fv_wrap: one cell, every upwind value known (nit iterations of the corrections)
  KOKKOS_INLINE_FUNCTION
  void Cell(const int m, const int d, const int k, const int j, const int i) const {
    Real rin, base, a[5], sc, c[5], h[5], x = Ip(m, d, k, j, i);
    int br[5];
    Inflow(m, d, k, j, i, rin, base, a, sc);
    rin += a[2]*PhiIn(m, d, k, j, i);
    FvaNb q;
    Gather(m, d, k, j, i, sc, q);
    for (int it = 0; it < nit; ++it) {
      Corr(q, x, c, br);
      for (int f = 0; f < 5; ++f) h[f] = H(d, f, br[f]);
      FvCut(5, x, rin, a, h, c, br);
      x = FvSolve(5, rin, base, a, h, c, br);
    }
    I(m, d, k, j, i) = x;
    for (int f = 0; f < 5; ++f) Of(m, f, d, k, j, i) = c[f] + (1.0 + FvBeta(br[f], h[f]))*x;
  }
  // this block's kept outflow row on its face hi along a (what the neighbour read)
  KOKKOS_INLINE_FUNCTION
  Real Own(const int m, const int a, const int hi, const int d, const int k, const int j,
           const int i) const {
    return bs(m,(a == 1) ? hi*n3 + k - ks : 2*n3 + hi*n2 + j - js,i,d);
  }
  // the value on the low face of cell (m, k, j, i) along a (0 r, 1 theta, 2 phi) carried
  // by direction d, as the sweep read it: the reader's stored upwind outflow (unswept:
  // I); a lagged link (equator, seam, block face) on either side the kept row it read
  KOKKOS_INLINE_FUNCTION
  Real Face(const int m, const int d, const int a, const int k, const int j,
            const int i) const {
    const int kl = (a == 2) ? Kn(k, -1) : k;
    const int jl = (a == 1) ? Jn(j, 0) : j, il = i - (a == 0);
    const bool up = at(d,a) > 0.0, kp = Swept(m, i) && Kept(m, i);
    if (up && a > 0 && Bf(m, a, 0, k, j)) return Blk(m, a, 0, d, k, j, i);
    if (!up && a > 0 && kp && Bf(m, a, 0, k, j)) return Own(m, a, 0, d, k, j, i);
    if (jl < 0 && up) return 0.0;   // an open theta edge
    if (a == 1 && jl >= 0 && kp &&
        (up ? Lagged(m, jl, j, at(d,1)) : Lagged(m, j, jl, at(d,1)))) {
      return lg(3*m + Slot(m, up ? jl : j),k - ks,i - is,d);
    }
    if (a == 0 && i == is && up && st.c0 < Lx(m)*n1) {   // the level below's, as read
      return xr(0,m,(d*n3 + k - ks)*n2 + j - js);
    }
    if (a == 0 && i == is && up && (xf(m) & 1)) {   // inner face
      return emi ? iemit : Sd(m, d, k, j, i);
    }
    const int ku = up ? kl : k, ju = up ? jl : j, iu = up ? il : i;
    return (Swept(m, iu) && Kept(m, iu)) ? Of(m, a, d, ku, ju, iu) : I(m, d, ku, ju, iu);
  }
  // the rays' angle-edge Eddingtons of cell (m, k, j, i) from the stored edge values:
  // D_perp (mu edges) and D_phph (w edges), so that sum_d w n_d T_d = (-c_r J D_perp,
  // ..., -c_t J D_phph (w part), ..) exactly; -1 in a dark cell
  KOKKOS_INLINE_FUNCTION
  void EdgeD(const int m, const int k, const int j, const int i, const int n_,
             Real g[2]) const {
    Real e = 0.0, pp = 0.0, pw = 0.0;
    const Real ct = tj(m,j+1,0) - tj(m,j,0);
    const bool sw = Swept(m, i) && Kept(m, i);
    for (int d = 0; d < n_; ++d) {
      const Real wt = at(d,10), iv = I(m, d, k, j, i);
      e += 0.5*wt/nw*iv;
      if (at(d,9) > 0.0) {   // mu edge below ring m: ring m - 1's outflow
        const Real im = sw ? Of(m, 3, d - nw, k, j, i) : I(m, d - nw, k, j, i);
        pp += 0.5/nw*at(d,4)*wt*(at(d,0) - at(d - nw,0))*im;
      }
      const int dl = static_cast<int>(at(d,7));   // w edge below k: its upwind owner's outflow
      const bool fl = at(d,5)*ct > 0.0;
      const Real iu = sw ? Of(m, 4, fl ? dl : d, k, j, i) : (fl ? I(m, dl, k, j, i) : iv);
      pw += 0.5*wt/nw*(-at(d,5))*iu*(at(dl,1) - at(d,1));
    }
    g[0] = (e > 0.0) ? pp/e : -1.0;
    g[1] = (e > 0.0) ? pw/e : -1.0;
  }
  // the outflow face value of (cell, d) along a (1 theta, 2 phi) as the face sums take it
  KOKKOS_INLINE_FUNCTION
  Real Out(const int m, const int a, const int d, const int k, const int j,
           const int i) const {
    if (at(d,a) < 0.0) return Face(m, d, a, k, j, i);
    if (Bf(m, a, 1, k, j)) return Own(m, a, 1, d, k, j, i);
    if (a == 2) return Face(m, d, 2, Kn(k, 1), j, i);
    const int jn = Jn(j, 1);
    return (jn < 0) ? Of(m, 1, d, k, j, i) : Face(m, d, 1, k, jn, i);
  }
  // the photon balance residual of cell (m, k, j, i), direction d, with the stored values
  // (fs: the lateral outflows as the face sums take them; a lagged link: the row read)
  KOKKOS_INLINE_FUNCTION
  Real Res(const int m, const int d, const int k, const int j, const int i,
           const bool fs, Real &ab) const {
    Real rin, base, a[5], sc;
    Inflow(m, d, k, j, i, rin, base, a, sc);
    rin += a[2]*PhiIn(m, d, k, j, i);
    Real out = base*I(m, d, k, j, i);
    for (int f = 0; f < 5; ++f) {
      out += a[f]*((fs && (f == 1 || f == 2)) ? Out(m, f, d, k, j, i)
                                              : Of(m, f, d, k, j, i));
    }
    ab = fabs(rin) + fabs(out);
    return rin - out;
  }
};

// the lagged rows' theta outflow after a sweep, and the block-face rows' theta / phi
// outflow (mb), below the cut S (a later build of the kind may cut lower); n0: at a
// step's first sweep I^n's (S where not stored; tna: I^n made), a function of the
// restart state
void FvLocKeep(const ScFvLoc &f0, const bool n0, const int nmb) {
  ScFvLoc f = f0;
  f.sw0 = true;
  const int n = f.n;
  par_for("vet_fva_keep", DevExeSpace(), 0, nmb - 1, 0, 2, f.ks, f.ke, f.is, f.ie, 0,
          n - 1,
  KOKKOS_LAMBDA(const int m, const int t, const int k, const int i, const int d) {
    const int j = (t == 0) ? f.js : ((t == 1) ? f.je : f.J0s(m));
    if (j < f.js) return;
    Real &v = f.lg(3*m + t,k - f.ks,i - f.is,d);
    if (i < f.is + f.I0(m, f.cg)) {
      v = f.Sd(m, d, k, j, i);
    } else {
      v = n0 ? f.Ip(m, d, k, j, i) : f.Of(m, 1, d, k, j, i);
    }
  });
  if (!f.mb) return;
  par_for("vet_fva_keepb", DevExeSpace(), 0, nmb - 1, 0, 2*(f.n2 + f.n3) - 1, f.is, f.ie,
          0, n - 1,
  KOKKOS_LAMBDA(const int m, const int s, const int i, const int d) {
    int a, k, j;
    FvsSlotCell(s, f.n2, f.n3, f.ks, f.ke, f.js, f.je, a, k, j);
    f.bs(m,s,i,d) = (i < f.is + f.I0(m, f.cg)) ? f.Sd(m, d, k, j, i)
                             : (n0 ? f.Ip(m, d, k, j, i) : f.Of(m, a, d, k, j, i));
  });
}

// the lagged rows' change in the last sweep (FvsRowLag over the directions read across
// each link): the kept rows are the ones the sweep read (ray_fv_tol), this rank
Real FvLocLag(const ScFvLoc &f, const int nmb) {
  const int i0 = f.is + f.i0, n3 = f.n3;
  Real e = FvsRowLag(nmb, 3*n3, i0, f.ie, f.n,   // (seam rows js, je, first south row)
  KOKKOS_LAMBDA(const int m, const int s, const int i, const int d, Real &w, Real &v,
                Real &o) {
    const int t = s/n3, k = f.ks + s % n3;
    const int j = (t == 0) ? f.js : ((t == 1) ? f.je : f.J0s(m));
    if (j < f.js || (f.at(d,1) > 0.0) != (t == 1) || !f.Swept(m, i)) return;
    w = f.at(d,10);
    v = f.Of(m, 1, d, k, j, i);
    o = f.lg(3*m + t,k - f.ks,i - f.is,d);
  });
  if (!f.mb) return e;
  return fmax(e, FvsRowLag(nmb, 2*(f.n2 + n3), i0, f.ie, f.n,   // (block faces)
  KOKKOS_LAMBDA(const int m, const int s, const int i, const int d, Real &w, Real &v,
                Real &o) {
    int a, k, j;
    FvsSlotCell(s, f.n2, n3, f.ks, f.ke, f.js, f.je, a, k, j);
    const bool hi = (a == 1) ? s >= n3 : s >= 2*n3 + f.n2;
    if ((f.at(d,a) > 0.0) != hi || !f.Swept(m, i)) return;
    w = f.at(d,10);
    v = f.Of(m, a, d, k, j, i);
    o = f.bs(m,s,i,d);
  }));
}

// several x1 levels: level lp's r outflow (up: of its top shell) into x1b (ScFvsX1Take)
void FvLocX1Pack(const ScFvLoc &f, const DvceArray2D<Real> &x1b, const DevExeSpace &ex,
                 const bool up, const int lp, const int nmb) {
  const int isrc = up ? f.ie : f.is, nn = f.n2*f.n3;
  par_for("vet_fva_x1pack", ex, 0, nmb - 1, 0, f.n - 1, 0, nn - 1,
  KOKKOS_LAMBDA(const int m, const int d, const int t) {
    if (f.Lx(m) == lp) {
      x1b(m,d*nn + t) = f.Of(m, 0, d, f.ks + t/f.n2, f.js + t % f.n2, isrc);
    }
  });
}

}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvLocSetup
//! \brief frame A's direction set (local components in vgd_dir), angle table and the
//! per (phase, group) direction steps (host, once)

void RadiationVet::ScFvLocSetup() {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int nmu = vgd_gl_nmu, nw = vgd_gl_nphi, n = vgd_n;
  if (nmu < 2 || nw < 4 || nw % 2 != 0 || nmu*nw != n) {
    RadVetFatal("<rad_vet>/ray_fv_frame = local needs the product set: vet_gd_gl_nmu >= 2 "
                "and an even vet_gd_gl_nphi >= 4 (the set is rebuilt in the cell frame)");
  }
  // GL on [-1, 1], ascending
  std::vector<double> mu(nmu), wt(nmu);
  for (int q = 0; q < nmu; ++q) {
    double z = -std::cos(M_PI*(q + 0.75)/(nmu + 0.5)), pp = 1.0;
    for (int it = 0; it < 100; ++it) {
      double p1 = 1.0, p2 = 0.0;
      for (int l = 1; l <= nmu; ++l) {
        const double p3 = p2;
        p2 = p1;
        p1 = ((2.0*l - 1.0)*z*p2 - (l - 1.0)*p3)/l;
      }
      pp = nmu*(z*p1 - p2)/(z*z - 1.0);
      const double dz = p1/pp;
      z -= dz;
      if (std::fabs(dz) < 1.0e-15) break;
    }
    mu[q] = z;
    wt[q] = 2.0/((1.0 - z*z)*pp*pp);
  }
  std::vector<double> al(nmu + 1, 0.0), bw(nw + 1, 0.0);
  for (int m = 0; m < nmu; ++m) al[m + 1] = al[m] - 2.0*wt[m]*mu[m];
  al[nmu] = 0.0;
  for (int k = 0; k < nw; ++k) bw[k + 1] = bw[k] + std::cos((k + 0.5)*2.0*M_PI/nw);
  bw[0] = bw[nw/2] = bw[nw] = 0.0;
  Kokkos::realloc(vgd_fva_t, n, FA_NT);
  auto ht = Kokkos::create_mirror_view(vgd_fva_t);
  auto hd = Kokkos::create_mirror_view(vgd_dir);
  double em = -1.0;
  for (int m = 0; m < nmu; ++m) {
    const double s = std::sqrt(std::max(1.0 - mu[m]*mu[m], 0.0));
    em += wt[m];
    for (int k = 0; k < nw; ++k) {
      const int d = m*nw + k;
      const double w = (k + 0.5)*2.0*M_PI/nw;
      const double nv[3] = {mu[m], s*std::cos(w), s*std::sin(w)};
      for (int b = 0; b < 3; ++b) {hd(d,b) = nv[b]; ht(d,b) = nv[b];}
      hd(d,3) = 0.5*wt[m]/nw;
      ht(d,3) = al[m + 1]/wt[m];
      ht(d,4) = al[m]/wt[m];
      ht(d,5) = -s*bw[k];
      ht(d,6) = -s*bw[k + 1];
      ht(d,7) = m*nw + (k + nw - 1) % nw;
      ht(d,8) = m*nw + (k + 1) % nw;
      ht(d,9) = m;
      ht(d,10) = wt[m];
      ht(d,11) = (m == nmu - 1) ? 1.0 : em;
    }
  }
  Kokkos::deep_copy(vgd_fva_t, ht);
  Kokkos::deep_copy(vgd_dir, hd);
  // each block's rows by hemisphere (sign of sin(th_hi) - sin(th_lo)), ascending j
  const int nmb = pmy_pack->nmb_thispack;
  auto x2f = Kokkos::create_mirror_view_and_copy(HostMemSpace(), pmy_pack->pcoord->xx2f);
  std::vector<std::vector<int>> rows(2*nmb);
  for (int mb = 0; mb < nmb; ++mb) {
    for (int j = indcs.js; j <= indcs.je; ++j) {
      const double c = std::sin(x2f(mb,j+1)) - std::sin(x2f(mb,j));
      rows[2*mb + ((c > 0.0) ? 0 : 1)].push_back(j);
    }
  }
  // per phase p, group g (sign mu: -, +; then the phase's first, second eta sign) the
  // steps (t, branch) -> d, -1 none; north: w from pi to 0, south: from 0 to pi
  const int h = nw/2;
  std::vector<int> ko[2];
  for (int t = 0; t < h; ++t) {
    ko[0].push_back(h - 1 - t);
    ko[0].push_back(h + t);
    ko[1].push_back(t);
    ko[1].push_back(nw - 1 - t);
  }
  vgd_fva_ng.assign(8, 0);
  std::vector<std::vector<int>> gs(8);
  for (int p = 0; p < 2; ++p) {
    for (int g = 0; g < 4; ++g) {
      const bool up = (g >= 2), first = (g % 2 == 0);
      std::vector<int> &v = gs[4*p + g];
      for (int m = 0; m < nmu; ++m) {
        if ((mu[m] > 0.0) != up) continue;
        // each branch in its own w order (an eta = 0 direction, nw/2 odd, sits on one
        // branch only: pairing the filtered ring would put it beside its downwind one)
        std::vector<int> br[2];
        for (int kk = 0; kk < nw; ++kk) {
          const int k = ko[p][kk];
          const bool eneg = std::cos((k + 0.5)*2.0*M_PI/nw) < 0.0;
          // the phase's first eta sign: north eta < 0, south eta > 0
          if ((eneg == (p == 0)) == first) br[kk % 2].push_back(m*nw + k);
        }
        // step t: the t-th direction of each branch (both leave the start together)
        for (size_t c = 0; c < std::max(br[0].size(), br[1].size()); ++c) {
          for (int b = 0; b < 2; ++b) v.push_back((c < br[b].size()) ? br[b][c] : -1);
        }
      }
      vgd_fva_ng[4*p + g] = static_cast<int>(v.size()/2);
    }
  }
  int mx = 1;
  for (auto &v : gs) mx = std::max<int>(mx, v.size()/2);
  Kokkos::realloc(vgd_fva_gd, 8, mx, 2);
  auto hg = Kokkos::create_mirror_view(vgd_fva_gd);
  Kokkos::deep_copy(hg, -1);
  for (int c = 0; c < 8; ++c) {
    for (size_t q = 0; q < gs[c].size(); ++q) hg(c,q/2,q % 2) = gs[c][q];
  }
  Kokkos::deep_copy(vgd_fva_gd, hg);
  // (2 m + p, 0) the count, then the rows; vgd_fva_nr the most of any block
  vgd_fva_nr[0] = vgd_fva_nr[1] = 0;
  for (size_t c = 0; c < rows.size(); ++c) {
    vgd_fva_nr[c % 2] = std::max<int>(vgd_fva_nr[c % 2], rows[c].size());
  }
  Kokkos::realloc(vgd_fva_rows, 2*nmb, std::max(vgd_fva_nr[0], vgd_fva_nr[1]) + 1);
  auto hr = Kokkos::create_mirror_view(vgd_fva_rows);
  for (size_t c = 0; c < rows.size(); ++c) {
    hr(c,0) = static_cast<int>(rows[c].size());
    for (size_t q = 0; q < rows[c].size(); ++q) hr(c,q + 1) = rows[c][q];
  }
  Kokkos::deep_copy(vgd_fva_rows, hr);
  vgd_fva_ok = true;
  if (global_variable::my_rank == 0) {
    std::printf("<rad_vet> ray_fv frame local: %d x %d (mu, w) directions, rows north %d "
                "south %d, steps per group %d %d %d %d | %d %d %d %d\n", nmu, nw,
                vgd_fva_nr[0], vgd_fva_nr[1], vgd_fva_ng[0], vgd_fva_ng[1], vgd_fva_ng[2],
                vgd_fva_ng[3], vgd_fva_ng[4], vgd_fva_ng[5], vgd_fva_ng[6], vgd_fva_ng[7]);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvLocOrder
//! \brief ray_fv_wrap: the graph over (m, d, k, j) inside each block (host, once): the
//! flow through the theta, phi faces and the mu, w edges; a row read through a lagged link
//! (ScFvLoc::Lagged, as U or UU) comes after its reader

void RadiationVet::ScFvLocOrder(const bool per2) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int n2 = id.nx2, n3 = id.nx3, n = vgd_n, nw = vgd_gl_nphi, js = id.js;
  const int nmb = pmy_pack->nmb_thispack, nn = n2*n3;
  auto at = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_fva_t);
  auto tj = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_fva_tj);
  std::vector<std::vector<int>> out(nmb*n*nn);
  std::vector<int> pas(out.size());
  int oi = 0;
  auto jn = [&](const int j, const int s) {
    return (j + s >= 0 && j + s < n2) ? j + s : (per2 ? (j + s + n2) % n2 : -1);
  };
  for (int g = 0; g < static_cast<int>(out.size()); ++g) {
    pas[g] = (at((g/nn) % n,0) > 0.0) ? 1 : 0;
  }
  for (int g = 0; g < static_cast<int>(out.size()); ++g) {
    const int m = g/(nn*n), d = (g/nn) % n, k = (g % nn)/n2, j = g % n2;
    auto ct = [&](const int q) {return tj(m,js+q+1,0) - tj(m,js+q,0);};
    auto edge = [&](const int u, const int v) {
      if (pas[u] == 1 && pas[v] == 0) oi += 1;
      if (pas[u] == pas[v]) out[u].push_back(v);
    };
    const int s = (at(d,1) > 0.0) ? 1 : -1, kd = k + ((at(d,2) > 0.0) ? 1 : -1);
    auto lag = [&](const int ju) {
      const int pu = (ct(ju) > 0.0) ? 0 : 1, pj = (ct(j) > 0.0) ? 0 : 1;
      return pu > pj || (pu == pj && s*(ju - j) > 0);
    };
    const int ju = jn(j, -s), juu = (ju < 0) ? -1 : jn(ju, -s);
    if (ju >= 0) lag(ju) ? edge(g, g + ju - j) : edge(g + ju - j, g);
    if (juu >= 0 && juu != j && lag(juu)) edge(g, g + juu - j);
    if (kd >= 0 && kd < n3) edge(g, g + (kd - k)*n2);
    if (at(d,4) != 0.0) edge(g - nw*nn, g);
    if (at(d,6)*ct(j) < 0.0) edge(g + (static_cast<int>(at(d,8)) - d)*nn, g);
    if (at(d,5)*ct(j) > 0.0) edge(g + (static_cast<int>(at(d,7)) - d)*nn, g);
  }
  ScFvLevels(out, pas, oi);
  if (global_variable::my_rank == 0) {
    std::printf("<rad_vet> ray_fv_wrap order: levels %d + %d, nodes %d + %d (rank 0)\n",
                static_cast<int>(vgd_fvs_off[0].size()) - 1,
                static_cast<int>(vgd_fvs_off[1].size()) - 1, vgd_fvs_off[0].back(),
                vgd_fvs_off[1].back());
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvLocMake
//! \brief the frame-A rule struct (pf: a ScFvLoc) from the current state

void RadiationVet::ScFvLocMake(void *pf) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  if (!vgd_fva_ok) ScFvLocSetup();
  ScFvLoc &f = *static_cast<ScFvLoc *>(pf);
  f.vi = vgd_i;
  f.td = ScTd();
  // the band's packed cells (chi, S, a moving gas's beta in the cell's basis) once per
  // call, not per (cell, direction, ring pass); sin, cos of x2f once
  ScFvsCx(true);
  f.cx = vgd_fvs_cx;
  auto x2 = pmy_pack->pcoord->xx2f;
  if (vgd_fva_tj.extent_int(0) != x2.extent_int(0)) {
    Kokkos::realloc(vgd_fva_tj, x2.extent_int(0), x2.extent_int(1), 2);
    auto tj = vgd_fva_tj;
    par_for("vet_fva_tj", DevExeSpace(), 0, x2.extent_int(0) - 1, 0, x2.extent_int(1) - 1,
    KOKKOS_LAMBDA(const int m, const int j) {
      tj(m,j,0) = sin(x2(m,j));
      tj(m,j,1) = cos(x2(m,j));
    });
  }
  f.tj = vgd_fva_tj;
  f.iw = iw;
  f.dop = cln_feedback && vray_bf.extent_int(0) > 0;
  f.at = vgd_fva_t;
  f.x1f = pmy_pack->pcoord->xx1f;
  f.x2f = pmy_pack->pcoord->xx2f;
  f.x3f = pmy_pack->pcoord->xx3f;
  const SolveArgs xa = MakeArgs();
  f.x1v = xa.x1v;
  for (int a = 0; a < 3; ++a) f.dxf[a] = xa.dxf[a];
  f.is = indcs.is; f.ie = indcs.ie; f.js = indcs.js; f.je = indcs.je;
  f.ks = indcs.ks; f.ke = indcs.ke;
  f.n1 = indcs.nx1; f.n2 = indcs.nx2; f.n3 = indcs.nx3;
  f.wb = vgd_w;
  f.i0 = vgd_scut;
  f.cg = ScCutKey();
  f.xf = vgd_x1f;
  f.xr = ScFvsX1();
  f.nw = vgd_gl_nphi;
  f.nit = vgd_fv_nit;
  f.per2 = pmy_pack->pmesh->mesh_bcs[BoundaryFace::inner_x2] == BoundaryFlag::periodic &&
           vgd_nb2 == 1;
  f.wv = vgd_fv_wrap;
  f.c1 = vgd_nb3 == 1;
  f.c3 = f.c1 && !f.wv;
  f.mb = pmy_pack->pmesh->nmb_total > 1 || f.wv;
  f.emi = VetBcEmit();
  f.iemit = VetBathLo();
  f.ihi = (ibc_x1max == VET_IBC_MARSHAK) ? iebath_x1max : 0.0;
  f.ic = 1.0/c_light;
  f.n = vgd_n;
  f.tn = f.td;
  f.tn.q = 1.0;
  f.tna = vgd_tds.is_allocated();
  f.tau0 = vgd_fv_tau0;
  f.o2s = vgd_fv_o2s;
  f.o2a = vgd_fv_o2a;
  const int nmb = pmy_pack->nmb_thispack;
  ScFvStore(&f.st, 5, 0);
  if (vgd_fva_lg.extent_int(0) != 3*nmb || vgd_fva_lg.extent_int(3) != vgd_n) {
    Kokkos::realloc(vgd_fva_lg, 3*nmb, f.n3, indcs.nx1, vgd_n);
  }
  f.lg = vgd_fva_lg;
  f.rows = vgd_fva_rows;
  if (f.mb) {   // (frame B's neighbour table and row slots, ScFvSphRows)
    if (vgd_fvs_nb.extent_int(0) != nmb) ScFvSphNb();
    if (vgd_fvs_lg.extent_int(0) != nmb || vgd_fvs_lg.extent_int(3) != vgd_n) {
      const int ns = 2*(f.n2 + f.n3);
      Kokkos::realloc(vgd_fvs_lg, nmb, ns, f.ie + 1, vgd_n);
      Kokkos::realloc(vgd_fvs_lr, nmb, ns, f.ie + 1, vgd_n);
    }
    f.bs = vgd_fvs_lg;
    f.bsr = vgd_fvs_lr;
    f.nf = vgd_fvs_nb;
    f.hl = vgd_hloc;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScSweepFvSphLocal
//! \brief one frame-A sweep of every direction: north rows, then south rows; per phase
//! four groups, one launch per level over (block, step, theta rank, branch). Lateral
//! MeshBlocks sweep side by side: every block-face inflow is the neighbour's outflow of
//! the last sweep (kept with the lagged rows, remote ones by ScFvSphRows); ray_fv_tol
//! ends the sweeps once the rows change by at most tol (the same count on every rank)

void RadiationVet::ScSweepFvSphLocal() {
  if (vgd_xff_prep) return;
  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  std::string lack;
  auto need = [&](const bool ok, const char *what) {if (!ok) {lack += what;}};
  need(!vgd_x1lay, " no 1:2 x1 interfaces;");
  need(pm->nmb_total == 1 || (vgd_w >= 1 && !vgd_raw && !vgd_gband),
       " the exact-list lateral band;");
  need(!cln_ring, " ring = off;");
  need(ibc_x1min != VET_IBC_REFLECT && ibc_x1max != VET_IBC_REFLECT, " open x1 faces;");
  need(pm->mesh_bcs[BoundaryFace::inner_x3] == BoundaryFlag::periodic, " periodic phi;");
  need(ibm_nr == 0, " no x1 beams (lab directions);");
  if (!lack.empty()) RadVetFatal("<rad_vet>/ray_fv_frame = local (study) needs:" + lack);
  ScFvLoc f;
  ScFvLocMake(&f);
  const int n = vgd_n, nsh = f.ie - (f.is + f.i0) + 1, nmb = pmy_pack->nmb_thispack;
  if (f.td.q < 0.0) {   // an accept: I^n
    par_for("vet_fva_acc", vgd_cur, 0, nmb - 1, 0, n - 1, f.ks, f.ke, f.js, f.je,
            f.is + f.i0, f.ie,
    KOKKOS_LAMBDA(const int m, const int d, const int k, const int j, const int i) {
      if (!f.Swept(m, i)) return;
      f.I(m, d, k, j, i) = f.td.In(f.Sd(m, d, k, j, i), m, d, k - f.ks + f.wb,
                                   j - f.js + f.wb, i);
    });
    return;
  }
  // the lagged rows, kept at the start of every sweep: the last sweep's outflow (it
  // stays in the stores until the next sweep, so the face sums read the rows the sweep
  // read); at a step's first sweep (a new time; a dt retry restores vgd_fvs_t) remade
  // from I^n, so they are no restart state
  const bool n0 = vgd_fvs_n == 0 || (f.tna && pm->time != vgd_fvs_t);
  vgd_fvs_t = pm->time;
  vgd_hsweep += 1;
  vgd_fvs_n += 1;
  auto gd = vgd_fva_gd;
  auto rows = vgd_fva_rows;
  const int nst = vgd_nb1, nn = f.n2*f.n3, nnd = nn*n;
  if (f.wv && vgd_fvs_off[0].empty()) ScFvLocOrder(f.per2);
  // a ring per team: lanes over its cells (host: one)
  const bool hs = std::is_same_v<DevExeSpace, Kokkos::DefaultHostExecutionSpace>;
  const int ts = hs ? 1 : std::min(128, 32*((f.n3 + 31)/32));
  const size_t scr = ScrArray2D<Real>::shmem_size(24, f.n3);
  // ray_fv_tol > 0: sweeps until the lagged rows change by at most tol (ray_fv_sweeps
  // at most), the same count on every rank
  for (int sw = 0; sw < vgd_fv_nsw; ++sw) {
  f.sw0 = (sw == 0);
  if (sw > 0 || n0) {
    f.st.c0 = f.cg;
    FvLocKeep(f, n0 && sw == 0, nmb);
    if (f.mb && vgd_hmpi) ScFvSphRows();
  }
  // ray_fv_wrap: frame B's launches (the rule in device memory, a slice of the nodes)
  const ScFvLoc *fp = f.wv ? ScClosureToDevice(f, vgd_fvs_body) : nullptr;
  for (int p = 0; f.wv && p < 2; ++p) {
    auto nd = vgd_fvs_nd[p];
    const auto &off = vgd_fvs_off[p];
    const int lm = static_cast<int>(off.size()) - 2;
    for (int st = 0; st < nst; ++st) {
      const int lx = p ? st : nst - 1 - st;
      if (st > 0) {
        FvLocX1Pack(f, vgd_x1b, vgd_cur, p == 1, p ? lx - 1 : lx + 1, nmb);
        ScFvsX1Take(p == 1, lx, n);
      }
      for (int lv = 0; lv < nsh + lm; ++lv) {
        const int b = off[std::max(lv - nsh + 1, 0)], e = off[std::min(lv, lm) + 1];
        if (e <= b) continue;
        Kokkos::parallel_for("vet_fva_wave", ScLight(vgd_cur, b, e),
        KOKKOS_LAMBDA(const int c) {
          const ScFvLoc &f = *fp;
          const int code = nd(c,0), t = lv - nd(c,1), m = code/nnd, r = code % nn;
          const int i0 = f.is + f.I0(m, f.cg), i = p ? i0 + t : f.ie - t;
          if (f.Lx(m) != lx || i < i0 || i > f.ie) return;
          f.Cell(m, (code % nnd)/nn, f.ks + r/f.n2, f.js + r % f.n2, i);
        });
      }
    }
  }
  for (int p = 0; !f.wv && p < 2; ++p) {
    const int nh = vgd_fva_nr[p];
    if (nh == 0 && nst == 1) continue;   // (x1 levels: every rank hands on)
    for (int g = 0; g < 4; ++g) {
      const int c = 4*p + g, ng = vgd_fva_ng[c];
      if (ng == 0) continue;
      // x1 levels in the group's mu order, each from the r outflow of the one before
      for (int st = 0; st < nst; ++st) {
      const bool up = g >= 2;
      const int lx = up ? st : nst - 1 - st;
      if (st > 0) {
        FvLocX1Pack(f, vgd_x1b, vgd_cur, up, up ? lx - 1 : lx + 1, nmb);
        ScFvsX1Take(up, lx, n);
      }
      for (int lv = 0; nh > 0 && lv < nsh + nh + ng - 2; ++lv) {
        // one team per (block, step, theta rank, branch): its phi ring
        AthFor("vet_fva_sweep", Kokkos::TeamPolicy<>(vgd_cur, nmb*ng*nh*2, ts)
               .set_scratch_size(0, Kokkos::PerTeam(scr)),
        KOKKOS_LAMBDA(const TeamMember_t &tm) {
          const int l = tm.league_rank(), br = l % 2, jr = (l/2) % nh, t = (l/(2*nh)) % ng;
          const int m = l/(2*nh*ng), ir = lv - t - jr, nr = rows(2*m + p,0);
          const int d = gd(c,t,br);
          if (ir < 0 || ir >= nsh || d < 0 || jr >= nr || f.Lx(m) != lx) return;
          const int i0 = f.is + f.I0(m, f.cg);
          const int i = (f.at(d,0) > 0.0) ? i0 + ir : f.ie - ir;
          if (i < i0 || i > f.ie) return;
          const int j = rows(2*m + p,1 + ((f.at(d,1) > 0.0) ? jr : nr - 1 - jr));
          f.Ring(tm, ScrArray2D<Real>(tm.team_scratch(0), 24, f.n3), m, d, j, i);
        });
      }
      }
    }
  }
  const bool lag = vgd_fv_tol > 0.0 || vgd_fv_check;
  if (lag && ScFvLagEnd(FvLocLag(f, nmb), sw, vgd_fv_nsw)) break;
  }
  f.sw0 = false;
  f.st.c0 = vgd_fva_c0 = f.cg;
  if (vgd_fv_check) ScFvLocCheck(&f);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvLocFaceSums
//! \brief frame A's face sums (in place of RayFaceSums): CLN_FX, F2, F3 of the low faces
//! sum_d w (n . a) I_f per unit area and the stress columns in the cell frame (the face's
//! local basis), CLN_G the angle-edge Eddingtons for HrCurv

void RadiationVet::ScFvLocFaceSums() {
  ScFvLoc f;
  ScFvLocMake(&f);
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  const int n = vgd_n;
  auto cs = cln_s;
  auto dir = vgd_dir;
  cln_gdx = DevArgs(MakeArgs(), 3);
  par_for("vet_fva_fs", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, indcs.ks, indcs.ke,
          indcs.js, indcs.je, indcs.is, indcs.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    for (int a = 0; a < 3; ++a) {
      Real q[4] = {0.0, 0.0, 0.0, 0.0};
      for (int d = 0; d < n; ++d) {
        const Real w = dir(d,3)*f.at(d,a)*f.Face(m, d, a, k, j, i);
        q[0] += w;
        for (int b = 0; b < 3; ++b) q[1+b] += w*f.at(d,b);
      }
      const int s = (a == 0) ? CLN_FX : ((a == 1) ? CLN_F2 : CLN_F3);
      for (int c = 0; c < 4; ++c) cs(m,s+c,k,j,i) = q[c];
    }
    Real g[2];
    f.EdgeD(m, k, j, i, n, g);
    cs(m,CLN_G,k,j,i) = g[0];
    cs(m,CLN_G+1,k,j,i) = g[1];
  });
  GhostFill(cln_s, CLN_F2, 4);
  GhostFill(cln_s, CLN_F3, 4);
  // the next build of this kind reads this build's rows (the face sums read the ones its
  // last sweep read)
  FvLocKeep(f, false, pmy_pack->nmb_thispack);
  if (f.mb && vgd_hmpi) ScFvSphRows();
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvLocCheck
//! \brief <rad_vet>/ray_fv_check for frame A: per (shell, direction) photon balance with
//! the stored values and the rows the sweep read (round-off), the same with the lateral
//! outflows as the face sums take them (a lagged link: the row read, so its writer shows
//! the lag), max |I/S - 1|, the theta/phi spread of E per shell, I < 0, over rank 0's
//! blocks

void RadiationVet::ScFvLocCheck(const void *pf) {
  const ScFvLoc f = *static_cast<const ScFvLoc *>(pf);
  const int n = vgd_n, i0 = f.is + f.i0, nmb = pmy_pack->nmb_thispack;
  auto dir = vgd_dir;
  DvceArray2D<Real> sh("vet_fva_chk", f.ie + 1, 8);
  par_for("vet_fva_chk", vgd_cur, i0, f.ie, 0, 0,
  KOKKOS_LAMBDA(const int i, const int) {
    Real r = 0.0, a = 0.0, cm = 0.0, cf = 0.0, l = 0.0, ng = 0.0, emx = -1.0;
    Real emn = 1.0e300;
    Real smx = -1.0, smn = 1.0e300;
    for (int m = 0; m < nmb; ++m) {
      for (int k = f.ks; k <= f.ke && f.Swept(m, i); ++k) {
        for (int j = f.js; j <= f.je; ++j) {
          Real e = 0.0;
          for (int d = 0; d < n; ++d) {
            Real ab;
            const Real res = f.Res(m, d, k, j, i, false, ab);
            r += res;
            a += ab;
            cm = fmax(cm, fabs(res)/fmax(ab, 1.0e-300));
            const Real rf = f.Res(m, d, k, j, i, true, ab);
            cf = fmax(cf, fabs(rf)/fmax(ab, 1.0e-300));
            l = fmax(l, fabs(f.I(m, d, k, j, i)/f.Sd(m, d, k, j, i) - 1.0));
            ng += (f.I(m, d, k, j, i) < 0.0) ? 1.0 : 0.0;
            e += dir(d,3)*f.I(m, d, k, j, i);
          }
          emx = fmax(emx, e);
          emn = fmin(emn, e);
          smx = fmax(smx, f.Cs(m, FVS_S, k, j, i));
          smn = fmin(smn, f.Cs(m, FVS_S, k, j, i));
        }
      }
    }
    sh(i,0) = r;
    sh(i,1) = a;
    sh(i,2) = cm;
    sh(i,3) = l;
    sh(i,4) = ng;
    sh(i,5) = (emx - emn)/fmax(fabs(emx), 1.0e-300);
    sh(i,6) = (smx - smn)/fmax(fabs(smx), 1.0e-300);
    sh(i,7) = cf;
  });
  auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), sh);
  Real bal = 0.0, cell = 0.0, cfs = 0.0, lsum = 0.0, neg = 0.0, spr = 0.0, sps = 0.0;
  for (int i = i0; i <= f.ie; ++i) {
    bal = std::max(bal, std::fabs(h(i,0))/std::max(h(i,1), 1.0e-300));
    cell = std::max(cell, h(i,2));
    cfs = std::max(cfs, h(i,7));
    lsum = std::max(lsum, h(i,3));
    neg += h(i,4);
    spr = std::max(spr, h(i,5));
    sps = std::max(sps, h(i,6));
  }
  if (global_variable::my_rank == 0) {
    std::printf("<rad_vet> ray_fv local check (sweep %d): per shell balance max %.2e, per "
                "(cell, dir) max %.2e (face sums: %.2e), max |I/S - 1| %.2e, E spread per "
                "shell %.2e (S %.2e), I < 0: %.0f (q %.3e cut %d)\n", vgd_fvs_n, bal,
                cell, cfs, lsum, spr, sps, neg, f.td.q, f.i0);
  }
}

}  // namespace radvet
