#ifndef RAD_VET_CLOSURE_RAYS_SC_FV_SPH_HPP_
#define RAD_VET_CLOSURE_RAYS_SC_FV_SPH_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_fv_sph.hpp
//! \brief <rad_vet>/ray_fv on sp: the face value of the FV-DO sweep (rays/sc_fv_sph.cpp)
//! and RayFaceSums, one rule so the faces are single valued. Deviation form
//!   Phi = max(I_U + b (S_D - S_U), I_U/2),  b = (1 - w)/2,  w = 1/(1 + t + t^2),
//! t = 5 min(chi_U, chi_D) dx (FVHOLO sweep3: thin faces upwind, thick faces centred S);
//! S_D > S_U: b (S_D - S_U) <= g_U/2, g_U = V chi S / (sum_f |A_f|/2) of the upwind
//! cell, so its outflow corrections take at most half its emission: I >= 0 by
//! construction (with Phi >= I_U/2 on the faces where S falls). chi, S are direction
//! d's: chi Gamma_d, S Gamma_d^-4 of a moving gas (FvsChiS, as the SC sweeps' ScGam).
//! A periodic seam's or lateral block face's inflow is the neighbour row's intensities
//! of the last sweep (the boundary-row store lg(m, slot, i, d), FvsSeamIn, or a remote
//! block's in the band ghost) in the sweep and RayFaceSums alike.

#include <math.h>

#include "athena.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/closure/rays/sc_ray.hpp"

namespace radvet {

// the sum of cell (m, k, j, i)'s 6 face areas (FvsBudget's a; vgd_fvs_cx(m, 2), per sweep)
KOKKOS_INLINE_FUNCTION
Real FvsAreaSum(const SolveArgs &x, const int m, const int k, const int j, const int i) {
  return x.area[0](m,k,j,i) + x.area[0](m,k,j,i+1) + x.area[1](m,k,j,i) +
         x.area[1](m,k,j+1,i) + x.area[2](m,k,j,i) + x.area[2](m,k+1,j,i);
}

// vgd_fvs_cx(m, k, j, i, :), one cell's direction-independent values packed (ScFvsCx,
// per sweep): exp ln chi, exp ln S, face area sum, volume, the gas's beta (lab: frame B,
// the cell's basis: frame A) and 1 - beta^2
enum {FVS_CHI, FVS_S, FVS_A, FVS_V, FVS_B, FVS_Q = FVS_B + 3, FVS_NC};

// g of cell (m, k, j, i) (band indices) with opacity chi and source S
template <typename C>
KOKKOS_INLINE_FUNCTION
Real FvsBudget(const C &cx, const int m, const int k, const int j, const int i,
               const Real chi, const Real s) {
  return 2.0*cx(m,k,j,i,FVS_V)*chi*s/cx(m,k,j,i,FVS_A);
}

// b = (1 - w)/2 of a face (U upwind, D downwind): the thin share w = 1/(1 + t + t^2)
KOKKOS_INLINE_FUNCTION
Real FvsB(const Real chiu, const Real chid, const Real dx) {
  const Real t = 5.0*fmin(chiu, chid)*dx, t2 = t + t*t;
  return 0.5*t2/(1.0 + t2);
}

// ray_fv_tau0 = t0 > 0: the share of S_D in an r face's S, from 1/2 (centred, thin) to
// t_U/(t_U + t_D) (linear in optical depth, as the moments' HrPi) where both half cells are
// thick: t_U, t_D their depths, s = t^2/(t^2 + t0^2) of the smaller one; the same face S
// from either side
KOKKOS_INLINE_FUNCTION
Real FvsTauShare(const Real tu, const Real td, const Real t0) {
  if (!(t0 > 0.0)) return 0.5;
  const Real t2 = SQR(fmin(tu, td));
  return 0.5 + t2/(t2 + t0*t0)*(tu/(tu + td) - 0.5);
}

// first order: FvsB capped where S rises (ds = S_D - S_U, gu = FvsBudget of U)
KOKKOS_INLINE_FUNCTION
Real FvsShare(const Real chiu, const Real chid, const Real dx, const Real ds,
              const Real gu) {
  const Real b = FvsB(chiu, chid, dx);
  return (ds > 0.0) ? fmin(b, 0.5*gu/ds) : b;
}

// direction n's chi Gamma and S Gamma^-4 of cell (m, k, j, i) (band indices; ScGam,
// ScGam4 of a moving gas from the packed beta, same products)
template <typename C>
KOKKOS_INLINE_FUNCTION
void FvsChiS(const C &cx, const bool dop, const int m, const int k, const int j,
             const int i, const Real n[3], Real &chi, Real &s) {
  chi = cx(m,k,j,i,FVS_CHI);
  s = cx(m,k,j,i,FVS_S);
  if (!dop) return;
  const Real q = cx(m,k,j,i,FVS_Q);
  const Real g = 1.0 - (n[0]*cx(m,k,j,i,FVS_B) + n[1]*cx(m,k,j,i,FVS_B+1) +
                        n[2]*cx(m,k,j,i,FVS_B+2));
  chi *= g/sqrt(q);
  s *= SQR(q/(g*g));
}

// FaceVector's sp vector area (rad_vet_moments.hpp, same products) from the per-block
// angle tables gt (vgd_fvs_gt, ScFvSphOrder): gt(m, 0, j, :) row j's s2, sin^2 t2 -
// sin^2 t1, t2 - t1, sin t1, cos t1; gt(m, 1, k, :) sin p2 - sin p1, cos p1 - cos p2,
// p2 - p1, sin p1, cos p1 (t1, p1 the low edges)
template <typename G>
KOKKOS_INLINE_FUNCTION
void FvsArea(const SolveArgs &x, const G &gt, const int a, const int m, const int k,
             const int j, const int i, Real v[3]) {
  const Real r1 = x.x1f(m,i), r2 = x.x1f(m,i+1), hr = 0.5*(r2*r2 - r1*r1);
  if (a == 0) {
    const Real s2 = gt(m,0,j,0);
    v[0] = r1*r1*s2*gt(m,1,k,0);
    v[1] = r1*r1*s2*gt(m,1,k,1);
    v[2] = r1*r1*0.5*gt(m,0,j,1)*gt(m,1,k,2);
  } else if (a == 1) {
    const Real st = gt(m,0,j,3), ct = gt(m,0,j,4);
    v[0] = st*hr*ct*gt(m,1,k,0);
    v[1] = st*hr*ct*gt(m,1,k,1);
    v[2] = -st*hr*st*gt(m,1,k,2);
  } else {
    v[0] = -hr*gt(m,0,j,2)*gt(m,1,k,3);
    v[1] = hr*gt(m,0,j,2)*gt(m,1,k,4);
    v[2] = 0.0;
  }
}

// the inflow of direction d into block m through a lateral block face (or its own
// periodic seam): row slot s of on-rank block ms's store lg through the trunk's wall
// map at m's ghost (gk, gj) (band indices)
template <typename W, typename P, typename M3, typename W3, typename L>
KOKKOS_INLINE_FUNCTION
Real FvsSeamIn(const W &wl, const P &mp, const M3 &m3, const W3 &w3, const bool wint,
               const L &lg, const int ms, const int m, const int gk, const int gj,
               const int s, const int i, const int d) {
  if (wl(m,gk,gj) == 0) return lg(ms,s,i,d);
  if (!wint) return lg(ms,s,i,mp(m,gk,gj,d));
  Real v = 0.0;
  for (int t = 0; t < 3; ++t) v += w3(m,gk,gj,d,t)*lg(ms,s,i,m3(m,gk,gj,d,t));
  return v;
}

// the cell (k, j) of a block's lateral row slot s (vgd_fvs_lg: theta js, je rows by k,
// then phi ks, ke columns by j) and its axis a (1 theta, 2 phi)
KOKKOS_INLINE_FUNCTION
void FvsSlotCell(const int s, const int n2, const int n3, const int ks, const int ke,
                 const int js, const int je, int &a, int &k, int &j) {
  a = (s < 2*n3) ? 1 : 2;
  const int hi = (a == 1) ? (s >= n3) : (s >= 2*n3 + n2);
  const int t = (a == 1) ? s - hi*n3 : s - 2*n3 - hi*n2;
  k = (a == 1) ? ks + t : (hi ? ke : ks);
  j = (a == 1) ? (hi ? je : js) : js + t;
}

// the largest change of a kept row cell (m, s, i), i in [i0, ie], over its directions,
// sum_d w |v - o| / sum_d w (|v| + |o|); cur(m, s, i, d, w, v, o) gives the weight (0:
// not read across the link), the current value and the kept one (ray_fv_tol, both frames)
template <typename F>
Real FvsRowLag(const int nmb, const int ns, const int i0, const int ie, const int n,
               const F &cur) {
  const int n1 = ie - i0 + 1;
  Real e = 0.0;
  if (n1 <= 0 || ns <= 0) return e;
  Kokkos::parallel_reduce("vet_fvs_rowlag", Kokkos::RangePolicy<>(DevExeSpace(), 0,
                          nmb*ns*n1),
  KOKKOS_LAMBDA(const int q, Real &mx) {
    const int i = i0 + q % n1, s = (q/n1) % ns, m = q/(n1*ns);
    Real dv = 0.0, sv = 0.0;
    for (int d = 0; d < n; ++d) {
      Real w = 0.0, v = 0.0, o = 0.0;
      cur(m, s, i, d, w, v, o);
      dv += w*fabs(v - o);
      sv += w*(fabs(v) + fabs(o));
    }
    mx = fmax(mx, dv/fmax(sv, 1.0e-300));
  }, Kokkos::Max<Real>(e));
  return e;
}

KOKKOS_INLINE_FUNCTION
Real FvsFace(const Real iu, const Real b, const Real ds) {
  return fmax(iu + b*ds, 0.5*iu);
}

// Second order (ray_fv_o2s / o2a, stag2/fv2nd/RECIPE.md), both frames. A face's S term
// is b (S_D - S), b = FvsB (r faces: 2 FvsB FvsTauShare; 0 without a D: thin faces
// upwind, thick ones centred S, as first order), its slope sig/2 on psi = I - 2 b S, so face = (I + I_D)/2 + O(dx^2) for
// any b and psi is uniform in a uniform field. An outflow value
// of a cell is x + c, x its I, c = alpha + beta x: beta = h where the limiter took its
// upwind branch (code 1), -1/2 on a fraction face x/2 (code 2), else 0 (frozen at the
// iterate). FVCPP2's limiter: sig = minmod(dl, 2 m), m the larger available of dll (ha),
// dr (hb) in dl's direction (none: 0); br = 1 wherever the limiter is evaluated, whatever
// branch it returns: a branch picked by round-off (a phi- or theta-uniform slope) would
// put beta (x - x_it) into the face, an O(x - x_it) mirror break (FVSYM); with beta set by
// the topology alone the sweep is continuous in its input and the fixed point is the same
KOKKOS_INLINE_FUNCTION
Real FvLim(const Real dl, const Real dll, const bool ha, const Real dr, const bool hb,
           int &br) {
  const Real s = (dl > 0.0) ? 1.0 : -1.0;
  Real m = -1.0e300;
  if (ha) m = fmax(m, s*dll);
  if (hb) m = fmax(m, s*dr);
  br = 1;
  if (dl == 0.0 || m <= 0.0) return 0.0;
  return (s*dl <= 2.0*m) ? dl : 2.0*s*m;
}

KOKKOS_INLINE_FUNCTION
Real FvBeta(const int code, const Real h) {
  if (code != 1) return (code == 2) ? -0.5 : 0.0;
  return h;
}

// the cuts at the iterate x of a cell's nf outflow values (coefficients a, c in: the
// corrections at x, out: alpha; br: the codes): (i) a value below x/2 becomes a fraction
// face, (ii) sum a alpha^+ <= rin/2 (rin: source + inflow), so x >= rin/(2 den) >= 0
KOKKOS_INLINE_FUNCTION
void FvCut(const int nf, const Real x, const Real rin, const Real a[], const Real h[],
           Real c[], int br[]) {
  Real pos = 0.0;
  for (int f = 0; f < nf; ++f) {
    if (c[f] < -0.5*fmax(x, 0.0)) {
      c[f] = 0.0;
      br[f] = 2;
    } else {
      c[f] -= FvBeta(br[f], h[f])*x;
    }
    if (c[f] > 0.0) pos += a[f]*c[f];
  }
  const Real r = (pos > 0.5*rin) ? ((rin > 0.0) ? 0.5*rin/pos : 0.0) : 1.0;
  for (int f = 0; f < nf; ++f) {
    if (c[f] > 0.0) c[f] = r*c[f];
  }
}

// (iii) after the solve x: an outflow value below x/2 (re-solve with a fraction face)
KOKKOS_INLINE_FUNCTION
bool FvLow(const Real x, const Real beta, const Real alpha) {
  return (0.5 + beta)*x + alpha < 0.0;
}

// one cell's solve after FvCut (rin with every inflow): x = (rin - sum a alpha)/(base +
// sum a (1 + beta)), again with each value (iii) finds made a fraction face (at most nf)
KOKKOS_INLINE_FUNCTION
Real FvSolve(const int nf, const Real rin, const Real base, const Real a[], const Real h[],
             Real c[], int br[]) {
  Real x = 0.0;
  for (int it = 0; it <= nf; ++it) {
    Real nm = rin, dn = base;
    for (int q = 0; q < nf; ++q) {
      nm -= a[q]*c[q];
      dn += a[q]*(1.0 + FvBeta(br[q], h[q]));
    }
    x = nm/dn;
    bool bad = false;
    for (int q = 0; q < nf; ++q) {
      if (FvLow(x, FvBeta(br[q], h[q]), c[q])) {
        c[q] = 0.0;
        br[q] = 2;
        bad = true;
      }
    }
    if (!bad) break;
  }
  return x;
}

// the floor (one shot, no further (iii) re-solve): after FvCut a cell has x >= l =
// rin/(2 dk), dk = base + sum a (1 + beta), and every inflow value is >= 0, so alpha >=
// -(1/2 + beta) l keeps every outflow value (1 + beta) x + alpha >= x/2 for any ring
// order (induction around the ring); the floor is <= 0, so (ii) still holds
KOKKOS_INLINE_FUNCTION
void FvFloor(const int nf, const Real l, const Real beta[], Real c[]) {
  for (int f = 0; f < nf; ++f) c[f] = fmax(c[f], -(0.5 + beta[f])*l);
}

// the stored outflow values (vgd_fva_of, codes vgd_fva_ob), read by the downstream cells
// and the face sums: value f of (m, d) at (k, j, i), frame A the owner cell's (f: r,
// theta, phi face, mu, w edge), frame B axis f's low face of cell (k, j, i). Kept: shell
// i (mesh column offset lv n1 + i - is) was written by the last sweep (c0: its ray cut;
// an accept or a lower cut since: read I)
struct FvStore {
  DvceArray5D<Real> of;
  Kokkos::View<uint8_t *****, LayoutWrapper, DevMemSpace> ob;
  int n = 0, ks = 0, js = 0, is = 0, c0 = 0;
  KOKKOS_INLINE_FUNCTION
  Real &V(const int m, const int f, const int d, const int k, const int j,
          const int i) const {
    return of(f,m*n + d,k - ks,j - js,i - is);
  }
  KOKKOS_INLINE_FUNCTION
  uint8_t &C(const int m, const int f, const int d, const int k, const int j,
             const int i) const {
    return ob(f,m*n + d,k - ks,j - js,i - is);
  }
  KOKKOS_INLINE_FUNCTION
  bool Kept(const int lvn, const int i) const {return lvn + i >= is + c0;}
};

}  // namespace radvet

#endif  // RAD_VET_CLOSURE_RAYS_SC_FV_SPH_HPP_
