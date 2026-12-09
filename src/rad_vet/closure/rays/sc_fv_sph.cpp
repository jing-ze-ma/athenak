//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file sc_fv_sph.cpp
//! \brief <rad_vet>/ray_fv (study) on the spherical-polar mesh: the rays as first-order
//! upwind finite-volume discrete ordinates (FV-DO) in place of the short characteristics.
//!
//! Per direction n the cell average I solves
//!   (q + chi) V I + sum_f (n . A_f) Phi_f = V (chi S + q I^n),
//! A_f the outward exact vector area of the face (FaceVector, the moments' own), V the
//! cell volume: the faces close exactly (sum_f A_f = 0), so a uniform field is exact.
//! Phi_f between two swept cells is the deviation form FvsFace (rays/sc_fv_sph.hpp,
//! I >= 0 by construction), at the cut and the mesh's x1 faces the upwind value; the
//! same Phi_f is what RayFaceSums sums on every sp face.
//! Order: theta / phi faces have r-independent normals and the r faces of a column are
//! parallel, so a column's radial flow has one sign per direction; pass 1 sweeps the
//! inward columns top-down, pass 2 the outward ones bottom-up, level = shell offset +
//! the angular level La(j, k, d) inside the pass (longest path, host, once per set).
//! Inflow: the ray cut's face = ThickI of the cell below (as RayFaceSums reads it
//! there), the mesh's inner face = the emission or S, the top = the bath; a periodic
//! seam and every lateral MeshBlock face read the neighbour's boundary row lagged one
//! sweep: the rows' intensities at the end of the last sweep (vgd_fvs_lg (m, slot);
//! at a step's first sweep I^n's, the time-dependent rays' restart state, so a restart
//! or a dt retry sweeps as the run), so the order has no edge between directions or
//! blocks: an on-rank neighbour's rows are read directly, a remote one's from a copy
//! received once per sweep (vgd_fvs_lr, ScFvSphRows), both through the trunk's wall
//! map (FvsSeamIn); RayFaceSums takes the same lagged values on both sides.
//! A moving gas: chi Gamma_d, S Gamma_d^-4 per direction (FvsChiS).
//! Several MeshBlocks along x1: the levels in turn, a block's x1 face exact (the x1
//! neighbour's boundary shell of the same sweep, ScX1Pass) and first order.
//! Scope: ring off, open x1, periodic or polar theta, periodic phi.
//!
//!  called from: rays/sc_sph_sweep.cpp (ScSweep)

#include <math.h>

#include <algorithm>
#include <cstdio>
#include <string>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_layers.hpp"
#include "coordinates/coordinates.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/solve/rad_vet_args.hpp"
#include "rad_vet/solve/rad_vet_faces.hpp"
#include "rad_vet/closure/rad_vet_moments.hpp"
#include "rad_vet/closure/rays/sc_fv_sph.hpp"
#include "rad_vet/closure/rays/sc_segment.hpp"

namespace radvet {

namespace {

// n . a, 0 below round-off of |a| (a face parallel to n carries no flux, so its sign is
// the same on every shell: the order and the sweep agree)
KOKKOS_INLINE_FUNCTION
Real NdotA(const Real n0, const Real n1, const Real n2, const Real a[3]) {
  const Real f = n0*a[0] + n1*a[1] + n2*a[2];
  return (fabs(f) > 1.0e-12*(fabs(a[0]) + fabs(a[1]) + fabs(a[2]))) ? f : 0.0;
}

// second order (ray_fv_o2s): a cell's outflow faces (coefficient a, corrections c at the
// iterate x, h, codes br, the face fc = 2 axis + hi) for the shared cut and solve
struct FvsOut {
  int no = 0;
  Real x = 0.0, a[6], c[6], h[6];
  int br[6], fc[6];
};

// face hi along a of a cell: f = its outward n . A, where its inflow is read (src: Lat;
// -4 not used: no flux), the neighbour cell (ik, ij, inb), whether it is swept (sw) and
// its chi, S there; both faces of an axis are made first, so the slope's upwind cell
// takes them from the opposite face instead of reading them again
struct FvsSide {
  Real f = 0.0, chn = 0.0, sn = 0.0;
  int src = -4, ik = 0, ij = 0, gk = 0, gj = 0, sl = -1, inb = 0;
  bool sw = false;
};

// the FV-DO cell rule on sp (one MeshBlock, m = 0)
struct ScFvSph {
  RadiationVet::ScIView vi;
  RadiationVet::ScTdK td;
  DvceArray5D<Real> cx, iw;   // chi, S (band, vgd_fvs_cx); the rays' state E, F
  DvceArray4D<Real> gt;       // the face angle tables (FvsArea)
  DvceArray4D<Real> lg;       // (m, row slot, i, d): the boundary rows of the last sweep
  DvceArray4D<Real> lr;       // (m, row slot, i, d): a remote neighbour's (ScFvSphRows)
  RadiationVet::ScTdK tn;     // I^n (tna: made), the rows at a step's first sweep
  DvceArray2D<Real> dir, x3v;
  DvceArray4D<Real> bmi;
  Kokkos::View<int ***, LayoutWrapper, DevMemSpace> wl;
  Kokkos::View<int16_t ****, LayoutWrapper, DevMemSpace> mp;
  RadiationVet::ScWallTab<int16_t> m3;
  RadiationVet::ScWallTab<Real> w3;
  DvceArray1D<int> hl;        // vgd_hloc: the slot's on-rank neighbour, -1 remote
  DvceArray1D<int> lc, xf;    // vgd_lcv (the block's cut), vgd_x1f (its x1 level, ends)
  DvceArray3D<Real> xr;       // (hi, m, :): the x1 neighbour's boundary shell, each pass's
  Kokkos::View<int **, LayoutWrapper, DevMemSpace> nb;   // vgd_fvs_nb
  FvStore st;                 // o2: the stored face values (axis, low face (k, j, i))
  const SolveArgs *px = nullptr;
  Kokkos::Array<int, 4> bmr;
  int is = 0, ie = 0, js = 0, je = 0, ks = 0, ke = 0, wb = 0, bmn = 0;
  int n2 = 0, n3 = 0;
  bool emi = false, wint = false, dop = false, tna = false, o2 = false, sw0 = true;
  bool o2b = false, o2c = false;
  Real iemit = 0.0, ihi = 0.0, ic = 1.0, tau0 = 0.0;

  // the first swept shell of block m (local; n1: none)
  KOKKOS_INLINE_FUNCTION
  int I0(const int m) const {return (lc(m) > 0) ? lc(m) : 0;}
  KOKKOS_INLINE_FUNCTION
  Real I(const int m, const int d, const int k, const int j, const int i) const {
    return vi(m,d,k - ks + wb,j - js + wb,i);
  }
  // direction d's chi Gamma, S Gamma^-4 of cell (k, j, i)
  KOKKOS_INLINE_FUNCTION
  void ChiS(const int m, const Real nv[3], const int k, const int j, const int i,
            Real &chi, Real &s) const {
    FvsChiS(cx, dop, m, k - ks + wb, j - js + wb, i, nv, chi, s);
  }
  // the neighbour across the lateral face (a = 1 theta, 2 phi; hi: the cell's high
  // face) of cell (m, k, j): its cell (nk, nj) for chi, S and geometry (mesh indices;
  // the image row across the block's own periodic wrap, else the band ghost), the ghost
  // (gk, gj) (band indices) and the neighbour's row slot s (slots: theta js, je rows by
  // k, then phi ks, ke rows by j). Returns where the inflow is read: -1 vgd_i (inside
  // the block), >= 0 that on-rank block's lagged row in lg, -2 a remote block's (lr),
  // -3 no neighbour (a pole: no area)
  KOKKOS_INLINE_FUNCTION
  int Lat(const int m, const int a, const int hi, const int k, const int j, int &nk,
          int &nj, int &gk, int &gj, int &s) const {
    nk = k + (a == 2)*(2*hi - 1);
    nj = j + (a == 1)*(2*hi - 1);
    gk = nk - ks + wb;
    gj = nj - js + wb;
    if (a == 1 ? (j != (hi ? je : js)) : (k != (hi ? ke : ks))) return -1;
    const int q = 2*(a - 1) + hi;
    if (nb(m,q) == 0) return -3;
    s = (a == 1) ? (1 - hi)*n3 + k - ks : 2*n3 + (1 - hi)*n2 + j - js;
    const int nl = hl(8*m + ((a == 1) ? 3 + hi : 1 + 5*hi));
    if (nl == m) {   // the block's own wrap: the image row
      nk = (a == 2) ? (hi ? ks : ke) : k;
      nj = (a == 1) ? (hi ? js : je) : j;
    }
    return (nl >= 0) ? nl : -2;
  }
  // cell (m, k, j, i) is in the block and swept
  KOKKOS_INLINE_FUNCTION
  bool In(const int m, const int k, const int j, const int i) const {
    return k >= ks && k <= ke && j >= js && j <= je && i >= is + I0(m) && i <= ie;
  }
  // ray_fv_o2c: face hi along x1 of shell i is a MeshBlock face to a swept neighbour
  KOKKOS_INLINE_FUNCTION
  bool X1n(const int m, const int hi, const int i) const {
    return o2c && (hi ? (i == ie && !(xf(m) & 2)) : (i == is && lc(m) < 0));
  }
  // the share of D's S in r face i_f between U (cell iu, opacity cu) and D (id, cd)
  KOKKOS_INLINE_FUNCTION
  Real ShareR(const int m, const int i_f, const int iu, const Real cu, const int id,
              const Real cd) const {
    const Real r = px->x1f(m,i_f);
    return FvsTauShare(cu*fabs(r - px->x1v(m,iu)), cd*fabs(r - px->x1v(m,id)), tau0);
  }
  // the side of face hi along a of cell (m, k, j, i) (FvsSide)
  KOKKOS_INLINE_FUNCTION
  void Side(const int m, const Real nv[3], const int a, const int hi, const int k,
            const int j, const int i, FvsSide &e) const {
    Real fa[3];
    FvsArea(*px, gt, a, m, k + (a == 2)*hi, j + (a == 1)*hi, i + (a == 0)*hi, fa);
    e.f = (hi ? 1.0 : -1.0)*NdotA(nv[0], nv[1], nv[2], fa);
    if (e.f == 0.0 && !(o2 && hi)) return;   // (o2: its low cell stores x there)
    e.ik = k;
    e.ij = j;
    const int src = (a == 0) ? -1 : Lat(m, a, hi, k, j, e.ik, e.ij, e.gk, e.gj, e.sl);
    if (src == -3) return;
    e.src = src;
    e.inb = i + (a == 0)*(2*hi - 1);
    e.sw = (a != 0) || (e.inb >= is + I0(m) && e.inb <= ie) || X1n(m, hi, i);   // swept
    if (e.sw) ChiS(m, nv, e.ik, e.ij, e.inb, e.chn, e.sn);
  }
  // o2: the limited slope / 2 of psi = I - b2 S (b2 = 2 FvsB) on the outflow face hi along
  // a of cell (m, k, j, i) (ps: its psi at the iterate): U, UU upwind inside the block (UU
  // when U's far face also flows into U), D across the face at the iterate (Ip); none
  // across a seam, block or x1 face (u: the opposite face's side, U across it; sd: D's S).
  // ray_fv_o2b: at the mesh's x1 faces the inflow is the face's value, so U's psi is
  // 2 psi_f - psi (none at the ray cut: its inflow is a cell's, the cells there are thick);
  // ray_fv_o2c: so at a seam or MeshBlock face, psi_f with the S that face's value holds
  KOKKOS_INLINE_FUNCTION
  Real Slope(const int m, const int d, const Real nv[3], const int a, const int hi,
             const int k, const int j, const int i, const Real ps, const Real b2,
             const FvsSide &u, const Real sd, int &br) const {
    const int s = 2*hi - 1, dk = (a == 2)*s, dj = (a == 1)*s, di = (a == 0)*s;
    const int sk = (a == 2)*(s < 0), sj = (a == 1)*(s < 0), si = (a == 0)*(s < 0);
    br = 0;
    Real fa[3], chi, sc;
    const bool bf = o2b && a == 0 && (hi ? (i == is && lc(m) == 0 && (xf(m) & 1))
                                         : (i == ie && (xf(m) & 2)));
    const bool cf = o2c && ((a == 0) ? X1n(m, 1 - hi, i) : (u.src >= 0 || u.src == -2));
    if (!(u.f < 0.0) || !(bf || cf || In(m, k - dk, j - dj, i - di))) return 0.0;
    Real pu;
    if (cf) {
      ChiS(m, nv, k, j, i, chi, sc);
      const Real sh = (a == 0) ? ShareR(m, i + 1 - hi, u.inb, u.chn, i, chi) : 0.5;
      pu = 2.0*(FaceVal(m, d, nv, a, 1 - hi, k, j, i, u, sc) -
                b2*(u.sn + sh*(sc - u.sn))) - ps;
    } else if (bf) {
      ChiS(m, nv, k, j, i, chi, sc);
      pu = 2.0*(Up1(m, d, nv, 1 - hi, k, j, i, sc) - b2*sc) - ps;
    } else {
      pu = I(m, d, k - dk, j - dj, i - di) - b2*u.sn;
    }
    FvsArea(*px, gt, a, m, k - dk + sk, j - dj + sj, i - di + si, fa);
    const bool ha = In(m, k - 2*dk, j - 2*dj, i - 2*di) &&
                    s*NdotA(nv[0], nv[1], nv[2], fa) > 0.0;
    const bool hd = In(m, k + dk, j + dj, i + di);
    Real puu = 0.0, pd = 0.0;
    if (ha) {
      ChiS(m, nv, k - 2*dk, j - 2*dj, i - 2*di, chi, sc);
      puu = I(m, d, k - 2*dk, j - 2*dj, i - 2*di) - b2*sc;
    }
    if (hd) pd = Ip(m, d, k + dk, j + dj, i + di, sd) - b2*sd;
    return 0.5*FvLim(ps - pu, pu - puu, ha, pd - ps, hd, br);
  }
  // a cell not swept yet in this sweep: I in place; at a build's first sweep (vgd_i
  // holds no earlier build) I^n (S where unstored; before I^n exists S)
  KOKKOS_INLINE_FUNCTION
  Real Ip(const int m, const int d, const int k, const int j, const int i,
          const Real s0) const {
    if (!sw0) return I(m, d, k, j, i);
    return tna ? tn.In(s0, m, d, k - ks + wb, j - js + wb, i) : s0;
  }
  // num, den of cell (m, k, j, i), direction d: I = num/den; ab = sum of the terms. Faces
  // between swept cells take FvsFace (rays/sc_fv_sph.hpp), the cut and the mesh's x1
  // faces first order; an outflow face where S falls is max(I + b ds, I/2): solved by
  // switching those faces to I/2 while I < 2 b |ds| (I only falls, at most 6 switches).
  // o2 (second order, the shared cut and solve, Out): num = source + inflow (the upwind
  // stored face values), den = V (q + chi), the outflow faces in o: c = b (S_D - S) + the
  // limited slope / 2 (b = FvsB), face = x where no swept D (x1 faces, the cut, the top)
  KOKKOS_INLINE_FUNCTION
  void Cell(const int m, const int d, const int k, const int j, const int i, Real &num,
            Real &den, Real &ab, FvsOut *o = nullptr) const {
    const SolveArgs &x = *px;
    const Real nv[3] = {dir(d,0), dir(d,1), dir(d,2)};
    const Real vol = cx(m,k - ks + wb,j - js + wb,i,FVS_V);
    Real chi, s0;
    ChiS(m, nv, k, j, i, chi, s0);
    const Real g = td.In(s0, m, d, k - ks + wb, j - js + wb, i);
    const Real gc = o2 ? 0.0 : FvsBudget(cx, m, k - ks + wb, j - js + wb, i, chi, s0);
    num = vol*(chi*s0 + td.q*g);
    den = vol*(td.q + chi);
    ab = num;
    // fo, bo by face q = 2 a + hi (fo = 0: not such a face), the loops unrolled so they
    // stay in registers (a stack array would go to local memory)
    Real fo[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, bo[6];
    int no = 0;
    if (o2) o->x = Ip(m, d, k, j, i, s0);
#pragma unroll
    for (int a = 0; a < 3; ++a) {
    FvsSide sd[2];
    Side(m, nv, a, 0, k, j, i, sd[0]);
    Side(m, nv, a, 1, k, j, i, sd[1]);
#pragma unroll
    for (int hi = 0; hi < 2; ++hi) {
      const int q = 2*a + hi;
      const FvsSide &e = sd[hi];
      if (e.src == -4) continue;
      const int kf = k + (a == 2)*hi, jf = j + (a == 1)*hi, i_f = i + (a == 0)*hi;
      const int src = e.src, ik = e.ik, ij = e.ij, gk = e.gk, gj = e.gj, sl = e.sl;
      const int inb = e.inb;
      const bool sw = e.sw;
      const Real f = e.f, chn = e.chn, sn = e.sn;
      const Real dx = x.dxf[a](m,kf,jf,i_f);
      if (!(f < 0.0) && o2) {
        const Real b2 = (sw && f > 0.0) ? 2.0*FvsB(chi, chn, dx) : 0.0;
        const Real sh = (a == 0 && sw && f > 0.0) ? ShareR(m, i_f, i, chi, inb, chn) : 0.5;
        Real c = (sw && f > 0.0) ? sh*b2*(sn - s0) : 0.0;
        int br = 0;
        if (sw && f > 0.0) {
          c += Slope(m, d, nv, a, hi, k, j, i, o->x - b2*s0, b2, sd[1 - hi], sn, br);
        }
        o->a[o->no] = f;
        o->c[o->no] = c;
        o->h[o->no] = 0.5;
        o->br[o->no] = br;
        o->fc[o->no++] = 2*a + hi;
        continue;
      }
      if (f > 0.0) {   // outflow: FvsFace(I) with U = this cell
        const Real ds = sn - s0, b = sw ? FvsShare(chi, chn, dx, ds, gc) : 0.0;
        if (b*ds < 0.0) {
          fo[q] = f;
          bo[q] = -b*ds;
          ++no;
        } else {
          den += f;
          num -= f*b*ds;
        }
        continue;
      }
      Real u;
      if (o2) {
        u = FaceVal(m, d, nv, a, hi, k, j, i, e, s0);
      } else if (a == 0) {
        u = Up1(m, d, nv, hi, k, j, i, s0);
      } else if (src == -1) {
        u = I(m, d, ik, ij, i);
      } else {
        u = (src == -2) ? FvsSeamIn(wl, mp, m3, w3, wint, lr, m, m, gk, gj, sl, i, d)
                        : FvsSeamIn(wl, mp, m3, w3, wint, lg, src, m, gk, gj, sl, i, d);
      }
      Real v = u;
      if (sw && !o2) {
        const Real ds = s0 - sn,
                   gu = FvsBudget(cx, m, ik - ks + wb, ij - js + wb, inb, chn, sn);
        v = FvsFace(u, FvsShare(chn, chi, dx, ds, gu), ds);
      }
      num -= f*v;
      ab -= f*v;
    }
    }
    if (o2) return;
    // the faces where S falls: linear I - bo while I >= 2 bo, else I/2
    bool cut[6] = {false, false, false, false, false, false};
    for (int it = 0; it <= no; ++it) {
      Real nm = num, dn = den;
#pragma unroll
      for (int q = 0; q < 6; ++q) {
        if (fo[q] == 0.0) continue;
        dn += cut[q] ? 0.5*fo[q] : fo[q];
        nm += cut[q] ? 0.0 : fo[q]*bo[q];
      }
      bool more = false;
#pragma unroll
      for (int q = 0; q < 6; ++q) {
        if (fo[q] != 0.0 && !cut[q] && nm < 2.0*bo[q]*dn) {
          cut[q] = true;
          more = true;
        }
      }
      if (!more || it == no) {
        num = nm;
        den = dn;
        break;
      }
    }
  }
  // o2: the value of face hi along a (its side e) in the balance of cell (m, k, j, i): the
  // upwind cell's stored one, at a seam, block or mesh face the received inflow
  KOKKOS_INLINE_FUNCTION
  Real FaceVal(const int m, const int d, const Real nv[3], const int a, const int hi,
               const int k, const int j, const int i, const FvsSide &e,
               const Real s0) const {
    if (e.f > 0.0 || (e.sw && e.src == -1 && !(a == 0 && X1n(m, hi, i)))) {
      return st.V(m, a, d, k + (a == 2)*hi, j + (a == 1)*hi, i + (a == 0)*hi);
    }
    if (a == 0) return Up1(m, d, nv, hi, k, j, i, s0);
    return (e.src == -2) ? FvsSeamIn(wl, mp, m3, w3, wint, lr, m, m, e.gk, e.gj, e.sl, i, d)
                  : FvsSeamIn(wl, mp, m3, w3, wint, lg, e.src, m, e.gk, e.gj, e.sl, i, d);
  }
  // o2: the cuts (FvCut), the cell solve with (iii) (FvLow), I and the stored faces
  KOKKOS_INLINE_FUNCTION
  void Out(const int m, const int d, const int k, const int j, const int i, const Real rin,
           const Real base, FvsOut &o) const {
    FvCut(o.no, o.x, rin, o.a, o.h, o.c, o.br);
    Real x = 0.0;
    for (int it = 0; it <= o.no; ++it) {
      Real nm = rin, dn = base;
      for (int q = 0; q < o.no; ++q) {
        nm -= o.a[q]*o.c[q];
        dn += o.a[q]*(1.0 + FvBeta(o.br[q], o.h[q]));
      }
      x = nm/dn;
      bool bad = false;
      for (int q = 0; q < o.no; ++q) {
        if (FvLow(x, FvBeta(o.br[q], o.h[q]), o.c[q])) {
          o.c[q] = 0.0;
          o.br[q] = 2;
          bad = true;
        }
      }
      if (!bad) break;
    }
    vi(m,d,k - ks + wb,j - js + wb,i) = x;
    for (int q = 0; q < o.no; ++q) {
      const int a = o.fc[q]/2, hi = o.fc[q] % 2;
      st.V(m, a, d, k + (a == 2)*hi, j + (a == 1)*hi, i + (a == 0)*hi) =
          o.c[q] + (1.0 + FvBeta(o.br[q], o.h[q]))*x;
    }
  }
  // the inflow through the r face hi of cell (m, k, j, i): at a block's x1 face the x1
  // neighbour's boundary shell of this pass (exact, ScX1Pass), at the mesh's the bath
  // or the emission
  KOKKOS_INLINE_FUNCTION
  Real Up1(const int m, const int d, const Real nv[3], const int hi, const int k,
           const int j, const int i, const Real s0) const {
    const int x1 = d*n2*n3 + (k - ks)*n2 + j - js;
    if (hi) return (i < ie) ? I(m, d, k, j, i + 1) : ((xf(m) & 2) ? ihi : xr(1,m,x1));
    if (i > is + I0(m)) return I(m, d, k, j, i - 1);
    if (lc(m) < 0) return xr(0,m,x1);
    if (lc(m) > 0 || !(xf(m) & 1)) {   // the ray cut: the cell below's diffusion limit
      Real e[3][3];
      const int b = i - 1;
      ThickFrame(*px, x3v, m, k, j, b, e);
      const Real f[3] = {iw(m,VET_IW_F1,k,j,b), iw(m,VET_IW_F2,k,j,b),
                         iw(m,VET_IW_F3,k,j,b)};
      return ThickI(e, f, iw(m,VET_IW_EN,k,j,b), ic, nv);
    }
    Real v = emi ? iemit : s0;
    for (int q = 0; q < bmn; ++q) {
      if (d == bmr[q]) v += bmi(m,q,(bmi.extent_int(2) > 1) ? k - ks : 0,j - js);
    }
    return v;
  }
};

}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvSphOrder
//! \brief the per-direction angular levels of both passes (host, once per ray set):
//! vgd_fvs_nd[p] the level-sorted (m, d, k, j) codes of every block, vgd_fvs_off[p] the
//! level offsets; the face tables vgd_fvs_gt and the lateral neighbours vgd_fvs_nb

void RadiationVet::ScFvSphOrder() {
  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  const int n2 = indcs.nx2, n3 = indcs.nx3, n = vgd_n, is = indcs.is, js = indcs.js;
  const int ks = indcs.ks, nmb = pmy_pack->nmb_thispack;
  const SolveArgs *px = DevArgs(MakeArgs(), 3);
  auto x3f = pmy_pack->pcoord->xx3f;
  auto dir = vgd_dir;
  // FvsArea's angle tables (FaceVector's factors, mesh j, k up to the high faces; sin
  // of a pole's theta 0, so a pole face has no area in the order and the sweep)
  const int nt3 = std::max(indcs.je, indcs.ke) + 2;
  Kokkos::realloc(vgd_fvs_gt, nmb, 2, nt3, 5);
  auto gt = vgd_fvs_gt;
  auto x2f = MakeArgs().x2f;
  const int jt = indcs.je, kt = indcs.ke;
  par_for("vet_fvs_gt", DevExeSpace(), 0, nmb - 1, 0, nt3 - 1,
  KOKKOS_LAMBDA(const int m, const int c) {
    if (c >= js && c <= jt + 1) {
      const Real t1 = x2f(m,c), t2 = (c <= jt) ? x2f(m,c+1) : t1;
      gt(m,0,c,0) = 0.5*(t2 - t1) - 0.25*(sin(2.0*t2) - sin(2.0*t1));
      gt(m,0,c,1) = SQR(sin(t2)) - SQR(sin(t1));
      gt(m,0,c,2) = t2 - t1;
      gt(m,0,c,3) = (fabs(sin(t1)) < 1.0e-15) ? 0.0 : sin(t1);
      gt(m,0,c,4) = cos(t1);
    }
    if (c >= ks && c <= kt + 1) {
      const Real p1 = x3f(m,c), p2 = (c <= kt) ? x3f(m,c+1) : p1;
      gt(m,1,c,0) = sin(p2) - sin(p1);
      gt(m,1,c,1) = cos(p1) - cos(p2);
      gt(m,1,c,2) = p2 - p1;
      gt(m,1,c,3) = sin(p1);
      gt(m,1,c,4) = cos(p1);
    }
  });
  // n . A of each block's low faces at its first shell (the signs hold on every shell)
  DvceArray5D<Real> fl("vet_fvs_fl", nmb, 3, n3 + 1, n2 + 1, n);
  par_for("vet_fvs_fl", DevExeSpace(), 0, nmb - 1, 0, 2, 0, n3, 0, n2, 0, n - 1,
  KOKKOS_LAMBDA(const int m, const int a, const int k, const int j, const int d) {
    if ((a != 1 && j == n2) || (a != 2 && k == n3)) return;
    Real fa[3];
    FvsArea(*px, gt, a, m, ks + k, js + j, is + 1, fa);
    fl(m,a,k,j,d) = NdotA(dir(d,0), dir(d,1), dir(d,2), fa);
  });
  auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), fl);
  ScFvSphNb();
  auto hb = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_fvs_nb);
  // the graph over (m, d, k, j) inside each block; every block-face inflow (slot, d) is
  // lagged one sweep (vgd_fvs_lg): measured on star_small, lagging all of a periodic
  // seam's converges the closure faster (9 first-step redos) than lagging only the
  // cross-direction cycles (12) at equal accuracy, and the levels drop 34 -> 15
  const int nn = n2*n3, nt = nmb*nn*n;
  std::vector<std::vector<int>> out(nt);
  std::vector<int> lev(nt, 0), deg(nt, 0), q(nt), pas(nt);
  for (int g = 0; g < nt; ++g) {
    const int m = g/(nn*n), d = (g/nn) % n;
    pas[g] = (h(m,0,(g % nn)/n2,g % n2,d) > 0.0) ? 1 : 0;
  }
  const int ns = 2*(n2 + n3);
  int nlg = 0, oi = 0;
  auto edge = [&](const int u, const int v) {
    if (pas[u] == 1 && pas[v] == 0) oi += 1;
    if (pas[u] == pas[v]) out[u].push_back(v);
  };
  for (int m = 0; m < nmb; ++m) {
    for (int d = 0; d < n; ++d) {
      const int o = (m*n + d)*nn;
      // a block face is read only by its inflow side: the low face (f > 0) by row 0,
      // the high one (f < 0) by the last row
      for (int k = 0; k < n3; ++k) {
        for (int j = 0; j <= n2; ++j) {   // theta faces (low face of row j)
          const Real f = h(m,1,k,j,d);
          if (f == 0.0) continue;
          if (j > 0 && j < n2) {
            (f > 0.0) ? edge(o + k*n2 + j - 1, o + k*n2 + j)
                      : edge(o + k*n2 + j, o + k*n2 + j - 1);
          } else if (hb(m,(j == 0) ? 0 : 1) && (j == 0) == (f > 0.0)) {
            nlg += 1;
          }
        }
      }
      for (int k = 0; k <= n3; ++k) {
        for (int j = 0; j < n2; ++j) {   // phi faces
          const Real f = h(m,2,k,j,d);
          if (f == 0.0) continue;
          if (k > 0 && k < n3) {
            (f > 0.0) ? edge(o + (k - 1)*n2 + j, o + k*n2 + j)
                      : edge(o + k*n2 + j, o + (k - 1)*n2 + j);
          } else if (hb(m,(k == 0) ? 2 : 3) && (k == 0) == (f > 0.0)) {
            nlg += 1;
          }
        }
      }
    }
  }
  // Kahn: longest path inside each pass
  for (int u = 0; u < nt; ++u) for (int v : out[u]) deg[v] += 1;
  int t = 0, hd = 0;
  for (int u = 0; u < nt; ++u) if (deg[u] == 0) q[t++] = u;
  while (hd < t) {
    const int u = q[hd++];
    for (int v : out[u]) {
      lev[v] = std::max(lev[v], lev[u] + 1);
      if (--deg[v] == 0) q[t++] = v;
    }
  }
  const int cyc = nt - t;
  std::vector<std::vector<int>> cd(2), lv(2);
  for (int g = 0; g < nt; ++g) {
    cd[pas[g]].push_back(g);
    lv[pas[g]].push_back(lev[g]);
  }
  if (oi > 0 || cyc > 0) {
    RadVetFatal("<rad_vet>/ray_fv on sp: " + std::to_string(oi) + " outward -> inward "
                "faces, " + std::to_string(cyc) + " nodes on cycles (the two-pass order "
                "does not hold for this mesh and set)");
  }
  for (int p = 0; p < 2; ++p) {
    std::vector<int> o(cd[p].size());
    for (size_t c = 0; c < o.size(); ++c) o[c] = static_cast<int>(c);
    std::stable_sort(o.begin(), o.end(), [&](int a, int b) {return lv[p][a] < lv[p][b];});
    const int lm = lv[p].empty() ? -1 : lv[p][o.back()];
    vgd_fvs_off[p].assign(lm + 2, 0);
    Kokkos::realloc(vgd_fvs_nd[p], std::max<size_t>(o.size(), 1), 2);
    auto hn = Kokkos::create_mirror_view(vgd_fvs_nd[p]);
    for (size_t c = 0; c < o.size(); ++c) {
      hn(c,0) = cd[p][o[c]];
      hn(c,1) = lv[p][o[c]];
      vgd_fvs_off[p][lv[p][o[c]] + 1] = static_cast<int>(c) + 1;
    }
    for (int l = 1; l <= lm + 1; ++l) {
      vgd_fvs_off[p][l] = std::max(vgd_fvs_off[p][l], vgd_fvs_off[p][l - 1]);
    }
    Kokkos::deep_copy(vgd_fvs_nd[p], hn);
  }
  vgd_fvs_alpha = vgd_alpha;
  if (global_variable::my_rank == 0) {
    std::printf("<rad_vet> ray_fv sp order: %d dirs, pass 1 %zu nodes %d levels, pass 2 "
                "%zu nodes %d levels, lagged block-face inflows %d of %d (rank 0)\n", n,
                cd[0].size(), static_cast<int>(vgd_fvs_off[0].size()) - 1, cd[1].size(),
                static_cast<int>(vgd_fvs_off[1].size()) - 1, nlg, nmb*ns*n);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvSphNb
//! \brief the lateral neighbours vgd_fvs_nb (m, q): theta low, high, phi low, high face;
//! 0 at a pole or an open wall: every block face is a lagged link like a periodic seam

void RadiationVet::ScFvSphNb() {
  Mesh *pm = pmy_pack->pmesh;
  const int nmb = pmy_pack->nmb_thispack;
  int nb2 = 1, nb3 = 1;
  for (int g = 0; g < pm->nmb_total; ++g) {
    nb2 = std::max(nb2, pm->lloc_eachmb[g].lx2 + 1);
    nb3 = std::max(nb3, pm->lloc_eachmb[g].lx3 + 1);
  }
  Kokkos::realloc(vgd_fvs_nb, nmb, 4);
  auto hb = Kokkos::create_mirror_view(vgd_fvs_nb);
  const bool p2 = pm->mesh_bcs[BoundaryFace::inner_x2] == BoundaryFlag::periodic;
  const bool p3 = pm->mesh_bcs[BoundaryFace::inner_x3] == BoundaryFlag::periodic;
  for (int m = 0; m < nmb; ++m) {
    const LogicalLocation &l = pm->lloc_eachmb[pmy_pack->gids + m];
    hb(m,0) = (l.lx2 > 0 || p2) ? 1 : 0;
    hb(m,1) = (l.lx2 < nb2 - 1 || p2) ? 1 : 0;
    hb(m,2) = (l.lx3 > 0 || p3) ? 1 : 0;
    hb(m,3) = (l.lx3 < nb3 - 1 || p3) ? 1 : 0;
  }
  Kokkos::deep_copy(vgd_fvs_nb, hb);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvsCx
//! \brief vgd_fvs_cx once per sweep (both frames): chi, S of the band (the cells read
//! them for up to 6 neighbours and every direction) and each cell's face area sum

void RadiationVet::ScFvsCx(const bool loc) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  // at the arena's top where it fits above the intensities (dead across a build like
  // the build scratch below it, which MemArenaBuild keeps clear of it), else its own
  const int64_t ncx = static_cast<int64_t>(vgd_cs.extent(0))*vgd_cs.extent(2)*
                      vgd_cs.extent(3)*vgd_cs.extent(4)*FVS_NC;
  const int64_t top = static_cast<int64_t>(marena.extent(0)) - ncx;
  marena_top = 0;
  if (marena_on && top >= marena_sw) {
    marena_top = ncx;
    vgd_fvs_cx = DvceArray5D<Real>(marena.data() + top, vgd_cs.extent(0), vgd_cs.extent(2),
                                   vgd_cs.extent(3), vgd_cs.extent(4), FVS_NC);
  } else if (MemArenaIn(vgd_fvs_cx.data()) || vgd_fvs_cx.extent(4) != FVS_NC ||
             vgd_fvs_cx.extent(0) != vgd_cs.extent(0) ||
             vgd_fvs_cx.extent(1) != vgd_cs.extent(2) ||
             vgd_fvs_cx.extent(2) != vgd_cs.extent(3) ||
             vgd_fvs_cx.extent(3) != vgd_cs.extent(4)) {
    vgd_fvs_cx = DvceArray5D<Real>(Kokkos::view_alloc(Kokkos::WithoutInitializing,
                                   "vgd_fvs_cx"), vgd_cs.extent(0), vgd_cs.extent(2),
                                   vgd_cs.extent(3), vgd_cs.extent(4), FVS_NC);
  }
  auto cs = vgd_cs;
  auto cx = vgd_fvs_cx;
  auto bf = vray_bf;
  auto x2v = pmy_pack->pcoord->x2v, x3v = pmy_pack->pcoord->x3v;
  const SolveArgs *pa = DevArgs(MakeArgs(), 3);
  const int ok = indcs.ks - vgd_w, oj = indcs.js - vgd_w;
  const bool dop = cln_feedback && bf.extent_int(0) > 0;
  par_for("vet_fvs_cx", vgd_cur, 0, cx.extent_int(0) - 1, 0, cx.extent_int(1) - 1,
          0, cx.extent_int(2) - 1, 0, cx.extent_int(3) - 1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    const int km = k + ok, jm = j + oj;
    cx(m,k,j,i,FVS_CHI) = exp(cs(m,0,k,j,i));
    cx(m,k,j,i,FVS_S) = exp(cs(m,1,k,j,i));
    const bool in = km >= 0 && jm >= 0 && km + 1 < pa->area[2].extent_int(1) &&
                    jm + 1 < pa->area[1].extent_int(2) &&
                    i + 1 < pa->area[0].extent_int(3);
    cx(m,k,j,i,FVS_A) = in ? FvsAreaSum(*pa, m, km, jm, i) : 1.0;
    cx(m,k,j,i,FVS_V) = in ? pa->vol(m,km,jm,i) : 1.0;
    Real b[3] = {0.0, 0.0, 0.0}, b2 = 0.0;
    if (dop && in && km < bf.extent_int(2) && jm < bf.extent_int(3) &&
        i < bf.extent_int(4)) {
      for (int c = 0; c < 3; ++c) b[c] = bf(m,c,km,jm,i);
      if (loc) {   // ScFvLoc::Gam's sums, same order
        Real e[3][3];
        LocalBasis(x2v(m,jm), x3v(m,km), e);
        for (int c = 0; c < 3; ++c) {
          b[c] = e[c][0]*bf(m,0,km,jm,i) + e[c][1]*bf(m,1,km,jm,i) +
                 e[c][2]*bf(m,2,km,jm,i);
          b2 += b[c]*b[c];
        }
      } else {     // ScGam's
        b2 = b[0]*b[0] + b[1]*b[1] + b[2]*b[2];
      }
    }
    for (int c = 0; c < 3; ++c) cx(m,k,j,i,FVS_B+c) = b[c];
    cx(m,k,j,i,FVS_Q) = 1.0 - b2;
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScSweepFvSph
//! \brief one FV-DO sweep of every direction on sp: inward pass, outward pass, one
//! launch per level over a contiguous slice of the level-sorted nodes

void RadiationVet::ScSweepFvSph() {
  if (vgd_xff_prep) return;
  Mesh *pm = pmy_pack->pmesh;
  auto &indcs = pm->mb_indcs;
  std::string lack;
  auto need = [&](const bool ok, const char *what) {if (!ok) {lack += what;}};
  need(vgd_w >= 1 && !vgd_raw && !vgd_gband, " the exact-list lateral band;");
  need(!cln_ring, " ring = off;");
  need(ibc_x1min != VET_IBC_REFLECT && ibc_x1max != VET_IBC_REFLECT, " open x1 faces;");
  need(!vet_x3open, " periodic phi;");
  need(!vet_x2open || vgd_pol, " periodic or polar theta;");
  if (!lack.empty()) RadVetFatal("<rad_vet>/ray_fv on sp (study) needs:" + lack);
  if (vgd_fvs_alpha != vgd_alpha || vgd_fvs_off[0].empty()) ScFvSphOrder();
  ScFvSph f;
  f.dop = cln_feedback && vray_bf.extent_int(0) > 0;
  f.tn = ScTd();
  f.tn.q = 1.0;
  f.tna = vgd_tds.is_allocated();
  f.vi = vgd_i;
  f.td = ScTd();
  ScFvsCx();
  f.cx = vgd_fvs_cx;
  f.gt = vgd_fvs_gt;
  f.iw = iw;
  f.dir = vgd_dir;
  f.x3v = pmy_pack->pcoord->x3v;
  f.bmi = ibm_i;
  f.bmn = ibm_nr;
  for (int q = 0; q < 4; ++q) f.bmr[q] = ibm_ray[q];
  f.wl = vgd_wall;
  f.mp = vgd_map;
  f.m3 = vgd_m3;
  f.w3 = vgd_w3;
  f.wint = vgd_wint;
  f.hl = vgd_hloc;
  f.nb = vgd_fvs_nb;
  f.px = DevArgs(MakeArgs(), 3);
  f.is = indcs.is; f.ie = indcs.ie; f.js = indcs.js; f.je = indcs.je;
  f.ks = indcs.ks; f.ke = indcs.ke;
  f.n2 = indcs.nx2; f.n3 = indcs.nx3;
  f.wb = vgd_w;
  f.lc = vgd_lcv;
  f.xf = vgd_x1f;
  f.xr = ScFvsX1();
  f.emi = VetBcEmit();
  f.iemit = VetBathLo();
  f.ihi = (ibc_x1max == VET_IBC_MARSHAK) ? iebath_x1max : 0.0;
  f.ic = 1.0/c_light;
  f.tau0 = vgd_fv_tau0;
  f.o2 = vgd_fv_o2s;   // (no angle edges in the lab frame: ray_fv_o2a has nothing to do)
  f.o2b = vgd_fv_o2b;
  f.o2c = vgd_fv_o2c;
  if (f.o2) ScFvStore(&f.st, 3, 1);
  const int n = vgd_n, i0 = f.is + vgd_scut, nmb = pmy_pack->nmb_thispack;
  // the lagged block-face inflows read the boundary rows (vgd_i does not hold the rays
  // between builds): those of the last sweep, at a step's first sweep (a new time; a
  // dt retry restores vgd_fvs_t) I^n's (S where not stored; before I^n exists, S): a
  // function of the restart state
  const int ns = 2*(f.n2 + f.n3);
  bool first = (vgd_fvs_n == 0) || (f.tna && pm->time != vgd_fvs_t);
  // rows per build kind (a fresh start's closure redo alternates steady and accept
  // builds): a build reads its own kind's last rows of this step (else remade)
  const int kd = (f.td.q > 0.0) ? 1 : 0;
  if (kd != vgd_fvs_kd) std::swap(vgd_fvs_lg, vgd_fvs_lk);
  vgd_fvs_kd = kd;
  if (first) vgd_fvs_lk = DvceArray4D<Real>();
  if (vgd_fvs_lg.extent_int(0) != nmb || vgd_fvs_lg.extent_int(2) != f.ie + 1) {
    Kokkos::realloc(vgd_fvs_lg, nmb, ns, f.ie + 1, n);
    first = true;
  }
  // a step's first time-dependent build starts from the accepted step's rows
  const bool fromn = first && f.tna && kd == 1 && vgd_fvs_ln.extent_int(0) == nmb &&
                     vgd_fvs_ln.extent_int(2) == f.ie + 1;
  if (fromn) Kokkos::deep_copy(vgd_cur, vgd_fvs_lg, vgd_fvs_ln);
  vgd_fvs_t = pm->time;
  f.lg = vgd_fvs_lg;
  // every build: rows below the block's cut are marked -1 (unswept), so a shell the cut
  // uncovers later in the step takes I^n's row as at a first sweep (not a stale one)
  {
    par_for("vet_fvs_lag", vgd_cur, 0, nmb - 1, 0, ns - 1, f.is, f.ie, 0, n - 1,
    KOKKOS_LAMBDA(const int m, const int s, const int i, const int d) {
      if (i < f.is + f.I0(m)) {f.lg(m,s,i,d) = -1.0; return;}
      if (!(first && !fromn) && f.lg(m,s,i,d) != -1.0) return;
      int a, k, j;
      FvsSlotCell(s, f.n2, f.n3, f.ks, f.ke, f.js, f.je, a, k, j);
      const int kb = k - f.ks + f.wb, jb = j - f.js + f.wb;
      const Real nv[3] = {f.dir(d,0), f.dir(d,1), f.dir(d,2)};
      Real chi, s0;
      f.ChiS(m, nv, k, j, i, chi, s0);
      f.lg(m,s,i,d) = f.tna ? f.tn.In(s0, m, d, kb, jb, i) : s0;
    });
  }
  // remote neighbours' rows (vgd_fvs_lr, as lg's slots: on-rank ones are read from lg)
  if (vgd_hmpi) ScFvSphRows();
  f.lr = vgd_fvs_lr;
  vgd_hsweep += 1;
  vgd_fvs_n += 1;
  // several MeshBlocks along x1: the levels in the pass's order, each from the boundary
  // shell of the one before (ScX1Pass, as the trunk's ScX1Hand); a block's x1 faces are
  // exact, first order
  const int nst = vgd_nb1, nn = f.n2*f.n3, nnd = nn*n;
  const int nsh = f.ie - ((nst > 1) ? f.is : i0) + 1;
  auto x1b = vgd_x1b;
  // ray_fv_tol > 0: sweeps until the kept rows change by at most tol (ray_fv_sweeps at
  // most; each later sweep reads the last one's rows), else one
  const int nsw = (vgd_fv_tol > 0.0) ? vgd_fv_nsw : 1;
  for (int sw = 0; sw < nsw; ++sw) {
  f.sw0 = (sw == 0);
  if (sw > 0) {
    ScFvSphKeep();
    if (vgd_hmpi) ScFvSphRows();
  }
  // the cell rule in device memory, the level kernels get its address (the SC shell
  // kernels' launch: no constant-memory functor and its host wait per launch)
  const ScFvSph *fp = ScClosureToDevice(f, vgd_fvs_body);
  for (int p = 0; p < 2; ++p) {
    auto nd = vgd_fvs_nd[p];
    const auto &off = vgd_fvs_off[p];
    const int lm = static_cast<int>(off.size()) - 2;
    for (int st = 0; st < nst; ++st) {
    const int lx = p ? st : (nst - 1 - st);
    if (st > 0) {
      const int isrc = p ? f.ie : f.is, lp = p ? lx - 1 : lx + 1;
      par_for("vet_fvs_x1pack", vgd_cur, 0, nmb - 1, 0, n - 1, 0, nn - 1,
      KOKKOS_LAMBDA(const int m, const int d, const int t) {
        if ((f.xf(m) >> 3) == lp) {
          x1b(m,d*nn + t) = f.o2 ? f.st.V(m, 0, d, f.ks + t/f.n2, f.js + t % f.n2, isrc + p)
                                 : f.I(m, d, f.ks + t/f.n2, f.js + t % f.n2, isrc);
        }
      });
      ScFvsX1Take(p == 1, lx, n);
    }
    for (int lv = 0; lv < nsh + lm; ++lv) {
      const int b = off[std::max(lv - nsh + 1, 0)], e = off[std::min(lv, lm) + 1];
      if (e <= b) continue;
      Kokkos::parallel_for("vet_fvs_sweep", ScLight(vgd_cur, b, e),
      KOKKOS_LAMBDA(const int c) {
        const ScFvSph &f = *fp;
        const int code = nd(c,0), t = lv - nd(c,1), m = code/nnd;
        const int d = (code % nnd)/nn, r = code % nn;
        const int j = f.js + r % f.n2, k = f.ks + r/f.n2;
        const int i = p ? f.is + f.I0(m) + t : f.ie - t;
        if ((f.xf(m) >> 3) != lx || i < f.is + f.I0(m) || i > f.ie) return;
        const int kb = k - f.ks + f.wb, jb = j - f.js + f.wb;
        Real num, den, ab;
        if (f.td.q < 0.0) {
          const Real nv[3] = {f.dir(d,0), f.dir(d,1), f.dir(d,2)};
          Real chi, s0;
          f.ChiS(m, nv, k, j, i, chi, s0);
          f.vi(m,d,kb,jb,i) = f.td.In(s0, m, d, kb, jb, i);
          return;
        }
        if (f.o2) {
          FvsOut o;
          f.Cell(m, d, k, j, i, num, den, ab, &o);
          f.Out(m, d, k, j, i, num, den, o);
          return;
        }
        f.Cell(m, d, k, j, i, num, den, ab);
        f.vi(m,d,kb,jb,i) = num/den;
      });
    }
    }
  }
  if (f.o2 && !(f.td.q < 0.0)) vgd_fva_c0 = vray_icut;
  if (f.td.q < 0.0 || !(vgd_fv_tol > 0.0 || vgd_fv_check)) break;
  // the rows as they would be kept against the kept ones (ScFvSphKeep)
  Real lag = 0.0;
  ScFvSphKeep(&lag);
  if (ScFvLagEnd(lag, sw, nsw)) break;
  }
  if (vgd_fv_check && !(f.td.q < 0.0)) ScFvSphCheck(&f);
  if (rd_key && vgd_tdq > 0.0) ScFvDragSums(&f);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvDragSums
//! \brief ray_drag: per swept cell the sums RD_* of the last sweep, the stage-1 one into
//! slot 0, the accept one into slot 1, with the faces as the cell's balance reads them,
//!   D V + q V (H - H_in) + F = 0 at round-off.  The block's top face: its P at i = ie + 1

void RadiationVet::ScFvDragSums(const void *pf) {
  const ScFvSph f = *static_cast<const ScFvSph *>(pf);
  const int n = vgd_n;
  if (rd_r.extent_int(0) != pmy_pack->nmb_thispack) {
    Kokkos::realloc(rd_r, pmy_pack->nmb_thispack, 2*RD_NR, u0.extent_int(2),
                    u0.extent_int(3), u0.extent_int(4));
  }
  rd_s = vgd_tds1 ? 0 : 1;
  const int s = RD_NR*rd_s;
  auto r = rd_r;
  auto x2v = pmy_pack->pcoord->x2v;
  auto x3f = pmy_pack->pcoord->xx3f;
  par_for("vet_rd_sums", DevExeSpace(), 0, pmy_pack->nmb_thispack - 1, f.ks, f.ke, f.js,
          f.je, f.is, f.ie,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    for (int c = 0; c < RD_NR; ++c) r(m,s+c,k,j,i) = 0.0;
    for (int c = 0; c < 3 && i == f.ie; ++c) r(m,s+RD_P+c,k,j,i+1) = 0.0;
    if (i < f.is + f.I0(m)) return;
    const SolveArgs &x = *f.px;
    const Real st = sin(x2v(m,j)), ct = cos(x2v(m,j)), sp = sin(f.x3v(m,k));
    const Real cp = cos(f.x3v(m,k)), rc = x.x1v(m,i);
    const Real b[3][3] = {{st*cp, st*sp, ct}, {ct*cp, ct*sp, -st}, {-sp, cp, 0.0}};
    Real q[RD_NR] = {0.0}, pt[3] = {0.0, 0.0, 0.0};
    for (int d = 0; d < n; ++d) {
      const Real nv[3] = {f.dir(d,0), f.dir(d,1), f.dir(d,2)}, w = f.dir(d,3);
      Real mu[3], chi, s0;
      for (int c = 0; c < 3; ++c) mu[c] = nv[0]*b[c][0] + nv[1]*b[c][1] + nv[2]*b[c][2];
      f.ChiS(m, nv, k, j, i, chi, s0);
      const Real iv = f.I(m, d, k, j, i);
      for (int c = 0; c < 3; ++c) {
        q[RD_D+c] += w*mu[c]*chi*(iv - s0);
        q[RD_H+c] += w*mu[c]*iv*x.c;
      }
      for (int a = 0; a < 3; ++a) {
        for (int hi = 0; hi < 2; ++hi) {
          FvsSide e;
          f.Side(m, nv, a, hi, k, j, i, e);
          if (e.f == 0.0 || e.src == -4) continue;
          const Real fl = w*e.f*f.FaceVal(m, d, nv, a, hi, k, j, i, e, s0);
          for (int c = 0; c < 3; ++c) q[RD_F+c] += fl*mu[c];
          for (int c = 0; c < 3 && a == 0; ++c) (hi ? pt[c] : q[RD_P+c]) += (hi ? 1.0 : -1.0)*fl*mu[c];
          const Real rf = (a == 0) ? x.x1f(m,i+hi) : rc;
          const Real sf = (a == 1) ? f.gt(m,0,j+hi,3) : st;
          const Real ph = (a == 2) ? x3f(m,k+hi) : f.x3v(m,k);
          const Real lf = fl*rf*sf*(cos(ph)*nv[1] - sin(ph)*nv[0]);
          q[RD_L] += lf - fl*rc*st*mu[2];
          if (a == 0 && hi == 1 && i == f.ie && (f.xf(m) & 2)) q[RD_T] += lf;
          if (a > 0 && e.src != -1) q[RD_S] += lf;
        }
      }
    }
    for (int c = 0; c < 3; ++c) {
      q[RD_P+c] /= x.area[0](m,k,j,i);
      pt[c] /= x.area[0](m,k,j,i+1);
    }
    // the sums are lab vectors of a cell (an r face) over which the basis turns: a field of
    // components (f_r, f_theta) has the mean M f, M = <e_b> . e_c (weight sin theta dtheta
    // dphi, the same for both), so the gas's components are M^-1 of them (a radial field
    // has no theta force); e_phi only shrinks: left, with its L_z in RD_L
    const Real s1 = f.gt(m,0,j,3), c1 = f.gt(m,0,j,4), s2 = f.gt(m,0,j+1,3);
    const Real c2 = f.gt(m,0,j+1,4), dp = x3f(m,k+1) - x3f(m,k), dc = c1 - c2;
    const Real sc = 2.0*sin(0.5*dp)/dp, sa = f.gt(m,0,j,0)/dc, ca = 0.5*(s2*s2 - s1*s1)/dc;
    const Real m00 = sc*sa*st + ca*ct, m10 = sc*sa*ct - ca*st;
    const Real m01 = sc*ca*st - sa*ct, m11 = sc*ca*ct + sa*st, dt = m00*m11 - m01*m10;
    for (int c = 0; c <= RD_L; c += 3) {
      Real *z = (c < RD_L) ? &q[c] : pt;
      const Real v0 = z[0], v1 = z[1];
      z[0] = (m11*v0 - m01*v1)/dt;
      z[1] = (m00*v1 - m10*v0)/dt;
    }
    for (int c = 0; c < 3 && i == f.ie; ++c) r(m,s+RD_P+c,k,j,i+1) = pt[c];
    for (int c = 0; c < RD_NR; ++c) r(m,s+c,k,j,i) = q[c];
  });
  if (pmy_pack->pmesh->layered) pmy_pack->pmesh->play->FixFlux(rd_r, s + RD_P, 3, 0);
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvStore
//! \brief the stored outflow values of both frames (ps: a FvStore, rays/sc_fv_sph.hpp): nf
//! per (m, d) and cell, fx = 1 per face (frame B: up to the high faces)

void RadiationVet::ScFvStore(void *ps, const int nf, const int fx) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nd = pmy_pack->nmb_thispack*vgd_n;
  if (vgd_fva_of.extent_int(0) != nf || vgd_fva_of.extent_int(1) != nd ||
      vgd_fva_of.extent_int(4) != id.nx1 + fx) {
    Kokkos::realloc(vgd_fva_of, nf, nd, id.nx3 + fx, id.nx2 + fx, id.nx1 + fx);
    Kokkos::realloc(vgd_fva_ob, nf, nd, id.nx3 + fx, id.nx2 + fx, id.nx1 + fx);
  }
  FvStore &st = *static_cast<FvStore *>(ps);
  st.of = vgd_fva_of;
  st.ob = vgd_fva_ob;
  st.n = vgd_n;
  st.ks = id.ks;
  st.js = id.js;
  st.is = id.is;
  st.c0 = vgd_fva_c0;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvSphRows
//! \brief the lagged rows of remote lateral neighbours: per (block, face) with a remote
//! neighbour one message each way of the row group facing it (lg's slots, contiguous),
//! into vgd_fvs_lr at the neighbour's own slots (read like lg, FvsSeamIn)

void RadiationVet::ScFvSphRows() {
#if MPI_PARALLEL_ENABLED
  Mesh *pm = pmy_pack->pmesh;
  auto &id = pm->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n2 = id.nx2, n3 = id.nx3;
  if (vgd_fvs_lr.extent(0) != vgd_fvs_lg.extent(0) ||
      vgd_fvs_lr.extent(2) != vgd_fvs_lg.extent(2)) {
    vgd_fvs_lr = DvceArray4D<Real>("vet_fvs_lr", vgd_fvs_lg.extent(0),
                                   vgd_fvs_lg.extent(1), vgd_fvs_lg.extent(2),
                                   vgd_fvs_lg.extent(3));
  }
  auto hb = Kokkos::create_mirror_view_and_copy(HostMemSpace(), vgd_fvs_nb);
  const size_t row = vgd_fvs_lg.extent(2)*vgd_fvs_lg.extent(3);
  const int g0[4] = {0, n3, 2*n3, 2*n3 + n2}, gn[4] = {n3, n3, n2, n2};
  const int so[4] = {3, 4, 1, 6};   // (the halo slot of face q)
  std::vector<MPI_Request> req;
  vgd_cur.fence();   // (lg written on the sweep stream)
  for (int m = 0; m < nmb; ++m) {
    for (int q = 0; q < 4; ++q) {
      const int o = 8*m + so[q], rk = vgd_hrank[o];
      if (!hb(m,q) || vgd_hlid[o] < 0) continue;   // (on-rank or none)
      const int gn_ = pm->gids_eachrank[rk] + vgd_hlid[o];
      // mine across face q: its group q (my rows there); its across my face: its rows
      // on the opposite face (group q ^ 1), which it sends tagged with my face
      req.emplace_back();
      MPI_Isend(vgd_fvs_lg.data() + (m*vgd_fvs_lg.extent(1) + g0[q])*row, gn[q]*row,
                MPI_ATHENA_REAL, rk, 4*gn_ + (q ^ 1), vgd_comm, &req.back());
      req.emplace_back();
      MPI_Irecv(vgd_fvs_lr.data() + (m*vgd_fvs_lr.extent(1) + g0[q ^ 1])*row,
                gn[q ^ 1]*row, MPI_ATHENA_REAL, rk, 4*(pmy_pack->gids + m) + q, vgd_comm,
                &req.back());
    }
  }
  MPI_Waitall(static_cast<int>(req.size()), req.data(), MPI_STATUSES_IGNORE);
#endif
}

//----------------------------------------------------------------------------------------
//! \fn bool RadiationVet::ScFvLagEnd
//! \brief both frames, after sweep sw of nsw: the lagged rows' change lag (FvsRowLag) over
//! all ranks; true when ray_fv_tol > 0 is reached (the same on every rank), a WARNING
//! when the last sweep has not reached it

bool RadiationVet::ScFvLagEnd(Real lag, const int sw, const int nsw) {
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, &lag, 1, MPI_ATHENA_REAL, MPI_MAX, MPI_COMM_WORLD);
#endif
  const bool done = vgd_fv_tol > 0.0 && lag <= vgd_fv_tol;
  const bool r0 = global_variable::my_rank == 0;
  if (vgd_fv_check && r0) {
    std::printf("<rad_vet> ray_fv sweep %d: lagged rows changed by %.3e\n", sw, lag);
  }
  if (vgd_fv_tol > 0.0 && !done && sw + 1 == nsw && r0) {
    std::printf("<rad_vet> ray_fv: WARNING lagged rows changed by %.3e > ray_fv_tol after "
                "ray_fv_sweeps = %d (cycle %d)\n", lag, nsw, pmy_pack->pmesh->ncycle);
  }
  return done;
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvSphKeep
//! \brief after a build's face sums (TraceRays): the boundary rows of this sweep, the
//! next sweep's lagged block-face inflows (RayFaceSums read the rows this sweep read)

void RadiationVet::ScFvSphKeep(Real *lag) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int n2 = id.nx2, n3 = id.nx3, w = vgd_w, n = vgd_n, ns = 2*(n2 + n3);
  auto lg = vgd_fvs_lg;
  auto vi = vgd_i;
  auto lc = vgd_lcv;
  auto xf = vgd_x1f;
  // o2: a direction leaving the row through the block face keeps its stored face value
  // (what the neighbour and the face sums read), the others the row's I (read only
  // through a wall map's direction image)
  FvStore st;
  const bool o2 = vgd_fv_o2s;
  if (o2) ScFvStore(&st, 3, 1);
  const SolveArgs *px = DevArgs(MakeArgs(), 3);
  auto gt = vgd_fvs_gt;
  auto dir = vgd_dir;
  auto kept = KOKKOS_LAMBDA(const int m, const int s, const int i, const int d) {
    int a, kb, jb;
    FvsSlotCell(s, n2, n3, 0, n3 - 1, 0, n2 - 1, a, kb, jb);
    const int hi = (a == 1) ? (s >= n3) : (s >= 2*n3 + n2);
    const int kf = kb + (a == 2)*hi, jf = jb + (a == 1)*hi;
    bool out = o2 && st.Kept((xf(m) >> 3)*id.nx1, i);
    if (out) {
      Real fa[3];
      FvsArea(*px, gt, a, m, kf + id.ks, jf + id.js, i, fa);
      out = (2*hi - 1)*NdotA(dir(d,0), dir(d,1), dir(d,2), fa) > 0.0;
    }
    return out ? st.of(a,m*n + d,kf,jf,i - id.is) : vi(m,d,kb + w,jb + w,i);
  };
  const int nmb = pmy_pack->nmb_thispack, i0 = id.is + vgd_scut;
  if (lag) {   // ray_fv_tol: their change (FvsRowLag) from the kept rows, which stay
    *lag = FvsRowLag(nmb, ns, i0, id.ie, n,
    KOKKOS_LAMBDA(const int m, const int s, const int i, const int d, Real &wt, Real &v,
                  Real &o) {
      if (i < id.is + ((lc(m) > 0) ? lc(m) : 0)) return;
      wt = dir(d,3);
      v = kept(m, s, i, d);
      o = lg(m,s,i,d);
    });
    return;
  }
  par_for("vet_fvs_keep", DevExeSpace(), 0, nmb - 1, 0, ns - 1, i0, id.ie, 0, n - 1,
  KOKKOS_LAMBDA(const int m, const int s, const int i, const int d) {
    if (i >= id.is + lc(m)) lg(m,s,i,d) = kept(m, s, i, d);
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvSphRst
//! \brief the accepted step's rows vgd_fvs_ln in the restart file: slot s's row of
//! direction d in the lateral ghost cell across its face of I^n's channel d (vgd_tdr
//! layout, c0 the channel of direction 0; -1 where no row). put: into vgd_tdr (MeshBlock
//! mb >= 0 alone), else from it (all MeshBlocks; a file without rows: -1, remade from I^n)

void RadiationVet::ScFvSphRst(const int mb, const int c0, const bool put) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, n = vgd_n, n2 = id.nx2, n3 = id.nx3;
  const int ns = 2*(n2 + n3), ks = id.ks, ke = id.ke, js = id.js, je = id.je;
  const int m0 = (mb < 0) ? 0 : mb, is = id.is;
  if (!put) Kokkos::realloc(vgd_fvs_ln, nmb, ns, id.ie + 1, n);
  else if (vgd_fvs_ln.extent_int(0) != nmb) return;
  auto ln = vgd_fvs_ln;
  auto vr = vgd_tdr;
  const int nq = vr.extent_int(1);
  par_for("vet_fvs_rst", DevExeSpace(), 0, vr.extent_int(0) - 1, 0, ns - 1, 0, id.ie, 0,
          n - 1,
  KOKKOS_LAMBDA(const int m, const int s, const int i, const int d) {
    int a, k, j;
    FvsSlotCell(s, n2, n3, ks, ke, js, je, a, k, j);
    const int hi = (a == 1) ? (s >= n3) : (s >= 2*n3 + n2);
    if (a == 1) {j += 2*hi - 1;} else {k += 2*hi - 1;}
    const int q = c0 + d;
    if (put && q >= 0 && q < nq && i >= is) vr(m,q,k,j,i) = ln(m + m0,s,i,d);
    if (!put) ln(m,s,i,d) = (i >= is) ? vr(m,q,k,j,i) : -1.0;
  });
}

//----------------------------------------------------------------------------------------
//! \fn void RadiationVet::ScFvSphCheck
//! \brief <rad_vet>/ray_fv_check (study instrument): per (shell, direction) photon
//! balance of the stored intensities over rank 0's blocks (residual / sum of the terms,
//! round-off expected), and max |I/S - 1| (0 in a uniform field)

void RadiationVet::ScFvSphCheck(const void *pf) {
  const ScFvSph f = *static_cast<const ScFvSph *>(pf);
  const int n = vgd_n, i0 = f.is + vgd_scut, nmb = pmy_pack->nmb_thispack;
  DvceArray3D<Real> sh("vet_fvs_chk", f.ie + 1, n, 5);
  par_for("vet_fvs_chk", vgd_cur, i0, f.ie, 0, n - 1,
  KOKKOS_LAMBDA(const int i, const int d) {
    Real r = 0.0, a = 0.0, l = 0.0, cm = 0.0, ng = 0.0;
    for (int m = 0; m < nmb; ++m) {
      if (i < f.is + f.I0(m)) continue;
      for (int k = f.ks; k <= f.ke; ++k) {
        for (int j = f.js; j <= f.je; ++j) {
          Real num, den, ab;
          FvsOut o;
          f.Cell(m, d, k, j, i, num, den, ab, &o);
          Real res = num - den*f.I(m, d, k, j, i);
          for (int q = 0; q < (f.o2 ? o.no : 0); ++q) {
            const int a = o.fc[q]/2, hi = o.fc[q] % 2;
            res -= o.a[q]*f.st.V(m, a, d, k + (a == 2)*hi, j + (a == 1)*hi, i + (a == 0)*hi);
          }
          r += res;
          a += ab;
          const Real nv[3] = {f.dir(d,0), f.dir(d,1), f.dir(d,2)};
          Real chi, s0;
          f.ChiS(m, nv, k, j, i, chi, s0);
          l = fmax(l, fabs(f.I(m, d, k, j, i)/s0 - 1.0));
          cm = fmax(cm, fabs(res)/ab);
          ng += (f.I(m, d, k, j, i) < 0.0) ? 1.0 : 0.0;
        }
      }
    }
    sh(i,d,0) = r;
    sh(i,d,1) = a;
    sh(i,d,2) = l;
    sh(i,d,3) = cm;
    sh(i,d,4) = ng;
  });
  auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), sh);
  Real bal = 0.0, cell = 0.0, lsum = 0.0, neg = 0.0;
  for (int i = i0; i <= f.ie; ++i) {
    for (int d = 0; d < n; ++d) {
      bal = std::max(bal, std::fabs(h(i,d,0))/h(i,d,1));
      cell = std::max(cell, h(i,d,3));
      lsum = std::max(lsum, h(i,d,2));
      neg += h(i,d,4);
    }
  }
  if (global_variable::my_rank == 0) {
    std::printf("<rad_vet> ray_fv sp check (sweep %d): per (shell, dir) balance max %.2e, "
                "per cell max %.2e, max |I/S - 1| %.2e, I < 0: %.0f\n", vgd_fvs_n, bal, cell,
                lsum, neg);
  }
}

//----------------------------------------------------------------------------------------
//! \fn RadiationVet::ScFvsX1, ScFvsX1Take
//! \brief several MeshBlocks along x1 (both frames): vgd_fvs_x1 (hi, m, d n2 n3 + ..),
//! the x1 neighbours' boundary values of the current pass; ScFvsX1Take: level lx's blocks
//! take the shell packed in vgd_x1b by level lx -/+ 1 (ScX1Pass; up: into the bottom
//! face's slot 0, inward into the top face's 1)

DvceArray3D<Real> RadiationVet::ScFvsX1() {
  if (vgd_nb1 > 1 && vgd_fvs_x1.extent_int(2) != vgd_x1r.extent_int(1)) {
    vgd_fvs_x1 = DvceArray3D<Real>("vet_fvs_x1", 2, vgd_x1r.extent(0), vgd_x1r.extent(1));
  }
  return vgd_fvs_x1;
}

void RadiationVet::ScFvsX1Take(const bool up, const int lx, const int n) {
  auto &indcs = pmy_pack->pmesh->mb_indcs;
  ScX1Pass(up, n);
  auto x1r = vgd_x1r;
  auto xs = vgd_fvs_x1;
  auto xf = vgd_x1f;
  const int hs = up ? 0 : 1;
  par_for("vet_fvs_x1take", vgd_cur, 0, pmy_pack->nmb_thispack - 1, 0,
          n*indcs.nx2*indcs.nx3 - 1,
  KOKKOS_LAMBDA(const int m, const int t) {
    if ((xf(m) >> 3) == lx) xs(hs,m,t) = x1r(m,t);
  });
}

}  // namespace radvet
