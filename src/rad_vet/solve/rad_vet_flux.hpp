#ifndef RAD_VET_RAD_VET_FLUX_HPP_
#define RAD_VET_RAD_VET_FLUX_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_flux.hpp
//! \brief rows of the face flux solve, shared by the rad_vet_flux*.cpp files.

#include <array>
#include <cstdint>

#include "athena.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \struct FluxLine
//! \brief the F solve's lines on every mesh (FluxSolve): the cell terms t of cell
//! (k,j,i) at its face (kf,jf,iff) normal to dir (al, lagged pressure p, w, h+, h-, area
//! pressure pa) and the F of the line's faces.  Spherical polar, Cartesian: t in
//! CLW_L + 3 dir, F of each cell's low face in CLW_Y + dir (CLW_S).  Cubed sphere: cln_vf
//! in the owner's axes (an x2 line may continue as an x3 line across a seam, so a cell
//! keeps both faces of each family; family q: terms 3 q + 0..2, 15 + q, F 9 + 2 q + hi)

struct FluxLine {
  DvceArray5D<Real> v;
  bool cub;
  KOKKOS_INLINE_FUNCTION
  static int Cy(const int dir) {return (dir == 2) ? CLW_S : CLW_Y + dir;}
  KOKKOS_INLINE_FUNCTION
  void Cell(const SolveArgs &x, const int dir, const int m, const int kf, const int jf,
            const int iff, const int k, const int j, const int i, Real t[6]) const {
    if (!cub) {
      for (int n = 0; n < 3; ++n) t[n] = x.w(m,CLW_L+3*dir+n,k,j,i);
      t[3] = x.cs(m,CLN_HP+dir,k,j,i);
      t[4] = x.cs(m,CLN_HM+dir,k,j,i);
      t[5] = 0.0;
      return;
    }
    Real s;
    const int q = CsSlot(x, dir, m, kf, jf, iff, k, j, i, false, s)/2;
    for (int n = 0; n < 3; ++n) t[n] = v(m,3*q+n,k,j,i);
    const Real hp = x.cs(m,CLN_HP+q,k,j,i), hm = x.cs(m,CLN_HM+q,k,j,i);
    t[3] = (s > 0.0) ? hp : -hm;
    t[4] = (s > 0.0) ? hm : -hp;
    t[5] = v(m,15+q,k,j,i);
  }
  // slot of the F of face (kf,jf,iff) (far: of the family's other face of cell (k,j,i))
  // in that cell's storage, s its orientation along ours
  KOKKOS_INLINE_FUNCTION
  Real &Slot(const SolveArgs &x, const int dir, const int m, const int kf, const int jf,
             const int iff, const int k, const int j, const int i, const bool far,
             Real &s) const {
    s = 1.0;
    if (cub) return v(m,9+CsSlot(x, dir, m, kf, jf, iff, k, j, i, far, s),k,j,i);
    if (!far) return x.w(m,Cy(dir),kf,jf,iff);
    const int up = (k == kf && j == jf && i == iff) ? 1 : 0;
    return x.w(m,Cy(dir),k+up*(dir == 2),j+up*(dir == 1),i+up*(dir == 0));
  }
  // F of the family's other face of cell (k,j,i) along face (kf,jf,iff), in our axes
  // (sp, Cartesian: a physical face's F^H); Near: of that face
  KOKKOS_INLINE_FUNCTION
  Real Far(const SolveArgs &x, const int dir, const int m, const int kf, const int jf,
           const int iff, const int k, const int j, const int i) const {
    if (!cub) {
      const int up = (k == kf && j == jf && i == iff) ? 1 : 0;
      const int ko = k + up*(dir == 2), jo = j + up*(dir == 1), io = i + up*(dir == 0);
      if (IsBoundaryFace(x, dir, m, ko, jo, io)) return x.fc[dir](m,CLF_N,ko,jo,io);
    }
    Real s;
    const Real f = Slot(x, dir, m, kf, jf, iff, k, j, i, true, s);
    return s*f;
  }
  KOKKOS_INLINE_FUNCTION
  Real Near(const SolveArgs &x, const int dir, const int m, const int kf, const int jf,
            const int iff, const int k, const int j, const int i) const {
    Real s;
    const Real f = Slot(x, dir, m, kf, jf, iff, k, j, i, false, s);
    return s*f;
  }
  // whether the MeshBlock solves face (k,j,i), number t of the n + 1 of its line (tie:
  // the block whose low face it is; cubed sphere with clean_stag_fschur: the lower
  // gid's), else its identity row
  KOKKOS_INLINE_FUNCTION
  bool Own(const SolveArgs &x, const int dir, const int m, const int k, const int j,
           const int i, const int t, const int n, const bool tie) const {
    if (!cub) return !(tie && t == n && !IsBoundaryFace(x, dir, m, k, j, i));
    if (!tie || (t > 0 && t < n) || IsBoundaryFace(x, dir, m, k, j, i)) return true;
    const int dk = (dir == 2), dj = (dir == 1), di = (dir == 0), o = (t == 0) ? 1 : 0;
    const Real gc = x.g(m,CLG_F+7,k-(1-o)*dk,j-(1-o)*dj,i-(1-o)*di);
    const Real go = x.g(m,CLG_F+7,k-o*dk,j-o*dj,i-o*di);
    return gc < go || (gc == go && t == 0);
  }
  // F of face (k,j,i), number t of the n + 1 faces of its line along dir: get, put
  KOKKOS_INLINE_FUNCTION
  Real Get(const SolveArgs &x, const int dir, const int m, const int k, const int j,
           const int i, const int t) const {
    if (!cub) return x.w(m,Cy(dir),k,j,i);
    return (t > 0) ? v(m,9+2*dir+1,k-(dir == 2),j-(dir == 1),i-(dir == 0))
                 : v(m,9+2*dir,k,j,i);
  }
  KOKKOS_INLINE_FUNCTION
  void Put(const SolveArgs &x, const int dir, const int m, const int k, const int j,
           const int i, const int t, const int n, const Real f) const {
    if (!cub) {
      x.w(m,Cy(dir),k,j,i) = f;
      return;
    }
    if (t > 0) v(m,9+2*dir+1,k-(dir == 2),j-(dir == 1),i-(dir == 0)) = f;
    if (t < n) v(m,9+2*dir,k,j,i) = f;
  }
};

//----------------------------------------------------------------------------------------
//! \fn bool FluxRow
//! \brief the F solve's row lo F_{f-1} + dg F_f + hi F_{f+1} = r of face (k,j,i) normal
//! to dir; false where the face has no equation (F = F^H) or another block owns it (own
//! false): the identity row.  sm (clean_stag_fschur): the row sum, without cancellation.
//! The kinetic stress over h c is q (P_R - P_L) + qs (P_R + P_L): spherical polar's area
//! form (1/dx +- s), Cartesian 1/dx, cubed sphere (A_R P_R - A_L P_L)/V_f.

template <class FC>
KOKKOS_INLINE_FUNCTION
bool FluxRow(const SolveArgs &x, const FluxLine &ln, const FC &fc, const int dir,
             const int m, const int k, const int j, const int i, Real &lo, Real &hi,
             Real &dg, Real &r, const bool own = true, Real *sm = nullptr) {
  const int dk = (dir == 2), dj = (dir == 1), di = (dir == 0);
  lo = 0.0, hi = 0.0, dg = 1.0, r = fc(m,CLF_N,k,j,i);
  if (sm) *sm = 1.0;
  if (!own) return false;
  const bool bd = IsBoundaryFace(x, dir, m, k, j, i);
  Real tl[6], tr[6];
  ln.Cell(x, dir, m, k, j, i, k-dk, j-dj, i-di, tl);
  ln.Cell(x, dir, m, k, j, i, k, j, i, tr);
  const bool eq = !bd && (tl[0] > 0.0 || tr[0] > 0.0 || tl[2] > 0.0 || tr[2] > 0.0);
  if (eq) {
    const Real g = 0.5*x.h*x.c/CellFaceDistance(x, dir, m, k, j, i);
    const Real it_ = 1.0/fc(m,CLF_TH,k,j,i);
    // fkin: h c^2 [w P_kin]_L^R/dx, P_kin = (h+ F_lo + h- F_hi)/c of a cell; the cubed
    // sphere's cells carry their area pressures A P (FaceMet)
    const FaceMet fm = FaceMetric(x, dir, m, k, j, i);
    const Real q = x.h*x.c*(x.cub ? 1.0 : fm.a)/fm.v, qs = x.h*x.c*fm.s;
    const Real ag = x.cub ? fm.a : 1.0;
    lo = -g*tl[0] - q*tl[2]*tl[3] + qs*tl[2]*tl[3];
    hi = -g*tr[0] + q*tr[2]*tr[4] + qs*tr[2]*tr[4];
    const Real sq = q*(tr[2]*(tr[3] + tr[4]) - tl[2]*(tl[3] + tl[4]));
    const Real ss = qs*(tr[2]*(tr[3] + tr[4]) + tl[2]*(tl[3] + tl[4]));
    dg = it_ - lo - hi + sq + ss;
    if (sm) *sm = it_ + sq + ss;
    r = fc(m,CLF_N,k,j,i)*it_ + q*x.c*(ag*(tl[1] - tr[1]) + tl[5] - tr[5]) -
        qs*x.c*(tl[1] + tr[1]) + x.h*x.c*x.c*fc(m,CLF_N+1,k,j,i);
  }
  return eq;
}

//----------------------------------------------------------------------------------------
//! \fn Real CsFaceS
//! \brief hrflux, cubed sphere: the closed vector area S (|S| sa) of face s of cell
//! (k,j,i) along dir: lateral A n; x1 r_f^2 K, K = -(the column's lateral A n)/(r_+^2 -
//! r_-^2) at the first shell, so sum_f S_f = 0 per cell; returns DivW's area A

KOKKOS_INLINE_FUNCTION
Real CsFaceS(const SolveArgs &x, const int dir, const int m, const int k, const int j,
             const int i, const int s, Real sv[3], Real &sa) {
  const int kf = k + s*(dir == 2), jf = j + s*(dir == 1), iff = i + s*(dir == 0);
  const Real af = (dir == 0) ? x.ae0(m,kf,jf,iff) : x.area[dir](m,kf,jf,iff);
  const Real d2 = SQR(x.x1f(m,x.is+1)) - SQR(x.x1f(m,x.is));
  sa = 0.0;
  for (int b = 0; b < 3; ++b) {
    sv[b] = 0.0;
    if (dir) {
      sv[b] = af*x.g.At<CLG_N>(m,3*dir+b,kf,jf,iff);
    } else {
      for (int q = 1; q < 3; ++q) {
        sv[b] -= (x.area[q](m,k+(q == 2),j+(q == 1),x.is)*
                  x.g.At<CLG_N>(m,3*q+b,k+(q == 2),j+(q == 1),x.is) -
                  x.area[q](m,k,j,x.is)*x.g.At<CLG_N>(m,3*q+b,k,j,x.is))/d2;
      }
      sv[b] *= SQR(x.x1f(m,iff));
    }
    sa += sv[b]*sv[b];
  }
  sa = std::sqrt(sa);
  return af;
}

//----------------------------------------------------------------------------------------
//! \fn Real HrPi
//! \brief hrflux: the momentum flux (component c, along +dir) through face s (0 low, 1
//! high) of cell (k,j,i), E = work vector e:
//!   Pi_f = (1 - w_f) (D_L E_L + D_R E_R)/2 + w_f (k+_L E_L + k-_R E_R)
//! (x1, sph: all; x2: the rays' streaming, HrStream), single valued (both cells evaluate
//! it alike).  A physical face: its outgoing half plus
//! the known inflow's (the x1min beams' column, else a bath's E/6 normal) where open,
//! else D E of the cell (a flux face: extrapolated with its flux)

KOKKOS_INLINE_FUNCTION
Real HrPi(const SolveArgs &x, const int e, const int dir, const int c, const int m,
          const int k, const int j, const int i, const int s) {
  const int dk = (dir == 2), dj = (dir == 1), di = (dir == 0);
  const int dc = CLN_D11 + ((dir == c) ? c : 2 + dir + c);
  // (cs: the momentum through the face's closed vector area S (lateral: A n; x1: r_f^2 K,
  // K = -(the column's lateral A n)/(r_+^2 - r_-^2): sum_f S_f = 0 per cell, a uniform
  // isotropic E gives no force), per DivW's area A: D S/A and the half ranges' odd part
  // (k+ - k-)/2 about each cell's family normal (a seam neighbour's in its own axes,
  // CsSlot: its family q, the sign of its normal along ours) times |S|/A)
  const int kf = k + s*dk, jf = j + s*dj, iff = i + s*di;
  Real sv[3] = {0.0, 0.0, 0.0}, sa = 0.0;
  const Real af = x.cub ? CsFaceS(x, dir, m, k, j, i, s, sv, sa) : 1.0;
  auto hk = [&](const int o, const bool pl) {
    const int kc = k + o*dk, jc = j + o*dj, ic = i + o*di;
    Real sg = 1.0;
    const int q = dir ? CsSlot(x, dir, m, kf, jf, iff, kc, jc, ic, false, sg)/2 : 0;
    return sg*x.cs(m,((pl == (sg > 0.0)) ? CLN_KP : CLN_KMC) + 3*q + c,kc,jc,ic);
  };
  auto dns = [&](const int o) {   // (cs: (D S)_c/A)
    Real t = 0.0;
    for (int b = 0; b < 3; ++b) {
      t += x.cs(m,CLN_D11+((b == c) ? c : 2 + b + c),k+o*dk,j+o*dj,i+o*di)*sv[b];
    }
    return t/af;
  };
  auto odd = [&](const int o) {return 0.5*(hk(o, true) - hk(o, false))*sa/af;};
  auto dd = [&](const int o) {
    return x.cub ? dns(o) : x.cs(m,dc,k+o*dk,j+o*dj,i+o*di);
  };
  auto kp = [&](const int o) {
    return x.cub ? 0.5*dns(o) + odd(o) : x.cs(m,KpSlot(false)+3*dir+c,k+o*dk,j+o*dj,
                                                i+o*di);
  };
  auto ec = [&](const int o) {return x.w(m,e,k+o*dk,j+o*dj,i+o*di);};
  // (k- = D - k+; x1: the outflow's own, CLN_KMX)
  auto km = [&](const int o) {
    return x.cub ? 0.5*dns(o) - odd(o)
                 : ((dir == 0) ? x.cs(m,CLN_KMX+c,k,j,i+o) : dd(o) - kp(o));
  };
  if (!IsBoundaryFace(x, dir, m, kf, jf, iff)) {
    const Real w = x.fc[dir](m,CLF_W,kf,jf,iff);
    // (hrflux_pi_tau: D E at the face linear in optical depth, the trunk's HcTauW faces,
    // so a 2:1 cell or opacity jump keeps a diffusive cell F = -c grad P/chi)
    Real wl = 0.5, wr, tg[4];
    if (x.hpt && (dir == 0 || !(x.sph || x.cub))) {
      HcTauW(x, dir, m, kf, jf, iff, wl, wr, tg);
      wl = (tg[0] + tg[1] > 0.0) ? tg[1]/(tg[0] + tg[1]) : 0.5;
    }
    return (1.0 - w)*(wl*dd(s - 1)*ec(s - 1) + (1.0 - wl)*dd(s)*ec(s)) +
           ((dir == 0 || x.sph || x.cub || x.hgd) ? w*(kp(s - 1)*ec(s - 1) + km(s)*ec(s))
                       : HrStream(x, e, dir, c, m, kf, jf, iff));
  }
  // (a wall, D E; a flux face, D E extrapolated to it with its imposed flux phi, the
  // diffusion limit's d(D E)/dl = -chi phi/c)
  // (cs: the normal's component c, S_c/A)
  const Real nc = x.cub ? sv[c]/af : (dir == c);
  // (closure_form = eddington | sphere: an open face as a flux face with its boundary
  // flux, so the cell's F is the mean of its faces' fluxes, the trunk's CellVector; the
  // outflow's k+ E of an isotropic closure is no atmosphere's top)
  const bool opn = IsOpenFace(x, m, 2*dir + s);
  if (!opn || x.han) {
    // (a reflecting wall: its normal stress only, D's shear odd across it, so the wall
    // puts no torque on the radiation: n.D.n E n)
    if (FaceBc(x, m, 2*dir + s) == VET_IBC_REFLECT) {
      Real dn = 0.0;
      for (int a = 0; a < 3 && x.cub; ++a) {
        for (int b = 0; b < 3; ++b) {
          dn += sv[a]*sv[b]*x.cs(m,CLN_D11+((a == b) ? a : 2 + a + b),k,j,i)/(sa*sa);
        }
      }
      return nc*(x.cub ? dn : x.cs(m,CLN_D11+dir,k,j,i))*ec(0);
    }
    if (nc == 0.0 || (!opn && FaceBc(x, m, 2*dir + s) != VET_IBC_FLUX)) {
      return dd(0)*ec(0);
    }
    const Real dl = (dir == 0 && x.geo) ? fabs(x.x1f(m,i+s) - x.x1v(m,i))
                                        : 0.5/InvDx(x, dir, m);
    return dd(0)*ec(0) + (s ? -1.0 : 1.0)*nc*dl*x.op(m,VET_OP_T,k,j,i)/x.c*
           (opn ? FaceFlux(x, e, dir, m, kf, jf, iff, true)
                : FaceSource(x, dir, m, kf, jf, iff));
  }
  const bool bm = x.use_beam && dir == 0 && s == 0 && x.beam(m,k-x.ks,j-x.js) > 0.0;
  const Real pin = bm ? x.bstress(m,c,k-x.ks,j-x.js)/x.c :
                        nc*x.ebath[2*dir+s]/6.0;
  return (s ? kp(0) : km(0))*ec(0) + pin;
}

//----------------------------------------------------------------------------------------
//! \fn Real HrLever, HrCurv
//! \brief hrflux, spherical polar (orthonormal components c): HrLever, the lever of face s
//! of cell (j,i) along dir in row c over the centre's: the theta and phi rows take the r
//! faces in the form (1/r^3) d_r(r^3 Pi), the phi row the theta faces in (1/sin^2)
//! d_th(sin^2 Pi), so L_z telescopes (1 elsewhere).  HrCurv, the rest of the curvature
//! force, -(P_tt + P_pp)/r (r) and -cot P_pp/r (theta) in the hydro pressure's area
//! form dA_r/(2V), dA_th/V, so an isotropic uniform E keeps F = 0 (E = work vector e)

KOKKOS_INLINE_FUNCTION
Real HrLever(const SolveArgs &x, const int dir, const int c, const int m, const int j,
             const int i, const int s) {
  if (!x.sph || c == 0 || dir == 2 || (dir == 1 && c == 1)) return 1.0;
  return (dir == 0) ? x.x1f(m,i+s)/x.x1v(m,i) : x.tg(m,3,j+s)/x.tg(m,2,j);
}

KOKKOS_INLINE_FUNCTION
Real HrCurv(const SolveArgs &x, const int e, const int c, const int m, const int k,
            const int j, const int i) {
  if (!x.sph || c >= x.nf || c == 2) return 0.0;
  const Real p = x.w(m,e,k,j,i)*(c ? x.cs(m,CLN_D11+2,k,j,i) :
                 0.5*(x.cs(m,CLN_D11+1,k,j,i) + x.cs(m,CLN_D11+2,k,j,i)));
  return p*(DivW(x, c, m, k, j, i, 1) - DivW(x, c, m, k, j, i, 0));
}

//----------------------------------------------------------------------------------------
//! \fn Real FluxRay
//! \brief clean_stag_fwb: the rays' own lab-frame momentum of face (kf,jf,iff): their
//! flux factor (clamped to |g/J| <= 1) times the donor's E (work vector e), no advective
//! a E, as the energy flux's thin share.  Where the donor holds no rays (CLN_J = 0) the
//! thin share's own energy flux c (h+ E_L + h- E_R): a function of E on every face, never
//! the last F, so that the well-balanced rows of a line hold no lagged neighbour

KOKKOS_INLINE_FUNCTION
Real FluxRay(const SolveArgs &x, const int e, const int dir, const int m,
             const int kf, const int jf, const int iff) {
  const int ek = (dir == 2), ej = (dir == 1), ei = (dir == 0);
  const Real g = RayFace(x, dir, m, kf, jf, iff);
  auto ec = [&](const int l) {return fmax(x.w(m,e,kf-l*ek,jf-l*ej,iff-l*ei), 0.0);};
  const int u = (g > 0.0) ? 1 : 0;
  const Real jd = x.cs(m,CLN_J,kf-u*ek,jf-u*ej,iff-u*ei);
  return (jd > 0.0) ? x.c*fmin(fmax(g/jd, -1.0), 1.0)*ec(u) :
         x.c*(x.fc[dir](m,CLF_HP,kf,jf,iff)*ec(1) + x.fc[dir](m,CLF_HM,kf,jf,iff)*ec(0));
}

//----------------------------------------------------------------------------------------
//! \fn void FluxRowOwn
//! \brief clean_stag_fschur: a MeshBlock's line (m, a, b) along dir (n cells) as segment
//! s of the F line: first own face x = s0 + s1 yL + s2 xR, last own face y = s4 + s5 yL +
//! s6 xR (yL the face before, xR the face after), s3 = 1 - s1 - s2 and s7 = 1 - s5 - s6
//! from the row sums (no cancellation on nearly singular lines); Thomas sweeps up for y,
//! down for x.  layout_invariant_mode = tile: the tile of n cells from cell o, il / ih
//! its ends inside the MeshBlock, owned as between MeshBlocks.  rw (x1 lines): the rows
//! FluxRow gives, in line order (m, lo hi dg r sm, k, face, j)

template <class FC>
KOKKOS_INLINE_FUNCTION
void FluxRowOwn(const SolveArgs &x, const FluxLine &ln, const FC &fc, const int dir,
                const int m, const int a, const int b, const int n, Real s[8],
                const int o = 0, const bool il = false, const bool ih = false,
                const DvceArray5D<Real> &rw = DvceArray5D<Real>()) {
  auto face = [&](const int t, int &k, int &j, int &i) {
    k = (dir == 2) ? x.ks + o + t : x.ks + b;
    j = (dir == 1) ? x.js + o + t : ((dir == 2) ? x.js + b : x.js + a);
    i = (dir == 0) ? x.is + o + t : x.is + a;
  };
  int k, j, i;
  Real lo, hi, dg, r, sm;
  auto row = [&](const int t) {
    face(t, k, j, i);
    if (rw.data() == nullptr) {
      FluxRow(x, ln, fc, dir, m, k, j, i, lo, hi, dg, r, true, &sm);
      return;
    }
    const int kk = k - x.ks, jj = j - x.js;
    lo = rw(m,0,kk,o+t,jj), hi = rw(m,1,kk,o+t,jj), dg = rw(m,2,kk,o+t,jj);
    r = rw(m,3,kk,o+t,jj), sm = rw(m,4,kk,o+t,jj);
  };
  face(0, k, j, i);
  const int t0 = (il ? !x.cub : ln.Own(x, dir, m, k, j, i, 0, n, true)) ? 0 : 1;
  face(n, k, j, i);
  const bool bh = !ih && IsBoundaryFace(x, dir, m, k, j, i);   // F^H
  const int t1 = (x.cub && !bh && (ih || ln.Own(x, dir, m, k, j, i, n, n, true))) ? n
                                                                                : n - 1;
  const Real fh = bh ? fc(m,CLF_N,k,j,i) : 0.0, wh = bh ? 1.0 : 0.0;
  Real cp = 0.0, dc = 0.0, dl = 1.0, dw = 0.0;   // F_{-1} = yL
  for (int t = t0; t <= t1; ++t) {
    row(t);
    const Real den = dg - lo*cp;
    dc = (r - lo*dc)/den;
    dl = -lo*dl/den;
    dw = (sm - lo*dw)/den;
    cp = hi/den;
  }
  s[4] = dc - cp*fh, s[5] = dl, s[6] = bh ? 0.0 : -cp, s[7] = dw - cp*wh;
  Real cq = 0.0, ec = fh, er = 1.0 - wh, ew = wh;   // F_{t1+1} = xR or F^H
  for (int t = t1; t >= t0; --t) {
    row(t);
    const Real den = dg - hi*cq;
    ec = (r - hi*ec)/den;
    er = -hi*er/den;
    ew = (sm - hi*ew)/den;
    cq = lo/den;
  }
  s[0] = ec, s[1] = -cq, s[2] = er, s[3] = ew;
}

//----------------------------------------------------------------------------------------
//! \fn void FluxRowJoin
//! \brief clean_stag_fschur: the segment c of two adjacent ones p, q (FluxRowOwn), and
//! p's last face ya and q's first xb in terms of c's outer faces; s3, s7 as sums (no
//! cancellation)

KOKKOS_INLINE_FUNCTION
void FluxRowJoin(const Real p[8], const Real q[8], Real c[8], Real ya[3],
                 Real xb[3]) {
  const Real d = p[5] + p[7] + p[6]*(q[2] + q[3]);
  ya[0] = (p[4] + p[6]*q[0])/d, ya[1] = p[5]/d, ya[2] = p[6]*q[2]/d;
  xb[0] = (q[0] + q[1]*p[4])/d, xb[1] = q[1]*p[5]/d, xb[2] = q[2]/d;
  c[0] = p[0] + p[2]*xb[0], c[1] = p[1] + p[2]*xb[1], c[2] = p[2]*xb[2];
  c[3] = p[3] + p[2]*(q[3] + q[1]*p[7])/d;
  c[4] = q[4] + q[5]*ya[0], c[5] = q[5]*ya[1], c[6] = q[6] + q[5]*ya[2];
  c[7] = q[7] + q[5]*(p[7] + p[6]*q[3])/d;
}

// layout_invariant_mode = tile: per MeshBlock line of nk tiles, the tiles' segments, the
// folds from the left and right (8 nk each) and the tiles' ends (2 nk)
static void FluxTileArray(DvceArray3D<Real> &v, const int nmb, const int nl,
                          const int nk) {
  if (v.extent_int(0) == nmb && v.extent_int(1) == nl && v.extent_int(2) == 26*nk) return;
  v = DvceArray3D<Real>("cln_fsjt", nmb, nl, 26*nk);
}

// the F slots 9 + 2 q + hi of cln_vf the ghosts of a face of family q take
// (GSeg::fm): its own family's; f0 = 2: without the x1 family's
static std::array<uint32_t, 4> FluxMask(const int f0) {
  return (f0 > 0) ? std::array<uint32_t, 4>{0, 3, 014, 0}
                  : std::array<uint32_t, 4>{3, 014, 060, 0};
}

}  // namespace radvet

#endif  // RAD_VET_RAD_VET_FLUX_HPP_
