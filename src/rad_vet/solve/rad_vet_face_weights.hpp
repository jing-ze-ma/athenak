#ifndef RAD_VET_SOLVE_RAD_VET_FACE_WEIGHTS_HPP_
#define RAD_VET_SOLVE_RAD_VET_FACE_WEIGHTS_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_face_weights.hpp
//! \brief device functions on faces: theta, the thin share w, and the weights of the two
//! cells' E in a face's flux (FaceWeights)

#include "rad_vet/solve/rad_vet_face_geom.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn Real SmoothStep
//! \brief 3x^2 - 2x^3 on [0,1], 0 below and 1 above

KOKKOS_INLINE_FUNCTION
Real SmoothStep(Real x) {
  x = fmin(fmax(x, 0.0), 1.0);
  return x*x*(3.0 - 2.0*x);
}

//----------------------------------------------------------------------------------------
//! \fn Real ExchangeTemperature
//! \brief gas T after an implicit local exchange: the root of e(d,T) + A T^4 = rhs
//! (A = h c kP a/(1 + h c kE)); unique, below T(d, rhs); safeguarded Newton.
//! rtol > 0: stop at |g| <= rtol (e + A T^4 + rhs), the noise level of
//! a tabulated e(T); the bound T(d, rhs) is then computed only when a step leaves it

KOKKOS_INLINE_FUNCTION
Real ExchangeTemperature(const EOS_Data &eos, const Real d, const Real a,
                         const Real rhs, const Real tguess, const Real rtol = 0.0) {
  if (!(rhs > 0.0)) return 0.0;
  Real lo = 0.0, hi = (rtol > 0.0 && tguess > 0.0) ? -1.0 : eos.Temperature(d, rhs);
  Real t = (tguess > 0.0 && (hi < 0.0 || tguess < hi)) ? tguess : 0.5*hi;
  for (int n = 0; n < 100; ++n) {
    Real e, p, chi_rho, chi_t, cv;
    eos.ThermoAt(d, t, e, p, chi_rho, chi_t, cv);
    const Real t3 = t*t*t;
    const Real g = e + a*t3*t - rhs;
    if (rtol > 0.0 && fabs(g) <= rtol*(fabs(e) + a*t3*t + rhs)) {
      return t - g/(d*cv + 4.0*a*t3);
    }
    if (g > 0.0) {
      hi = t;
    } else {
      lo = t;
    }
    Real tn = t - g/(d*cv + 4.0*a*t3);
    if (!(tn > lo && (hi < 0.0 || tn < hi))) {
      if (hi < 0.0) hi = eos.Temperature(d, rhs);
      tn = 0.5*(lo + hi);
    }
    if (fabs(tn - t) <= 1.0e-15*t) return tn;
    t = tn;
  }
  return t;
}

//----------------------------------------------------------------------------------------
//! \fn Real FaceTheta
//! \brief theta of a face's telegraph branch, lowered where its flux would exceed c E
//! (FluxCeiling, which stores it with a minus sign there); gas: the opacity's own
//! 1/(1 + h c chi_f), for the gas's drag, force and the light it carries, which the
//! bound does not touch

template <typename SA>
KOKKOS_INLINE_FUNCTION
void HcTauW(const SA &x, const int dir, const int m, const int k, const int j,
            const int i, Real &wl, Real &wr, Real tg[4], Real *hw = nullptr);

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real FaceTheta(const SA &x, const int dir, const int m, const int k, const int j,
               const int i, const bool gas = false) {
  const Real th = x.fc[dir](m,CLF_TH,k,j,i);
  if (x.loc == CLN_FLD && gas) return 0.0;   // (fld: v E and P v whole, LimiterFaces)
  if (th >= 0.0 || !gas) return fabs(th);
  Real wl, wr, tg[4], hw[2];
  HcTauW(x, dir, m, k, j, i, wl, wr, tg, hw);
  return 1.0/(1.0 + x.h*x.c*(tg[0] + tg[1])/(hw[0] + hw[1]));
}

//----------------------------------------------------------------------------------------
//! \fn Real DonorSpeed
//! \brief a lagged flux f taken implicitly as q E_donor: q = |f|/E_donor at the iterate,
//! at most c.  A donor without light (E <= 0) gives none.  (With q = c there a source of
//! any size became c E of an empty cell, on or off with the source's explicit share, and
//! the passes flipped between two states for ever)

KOKKOS_INLINE_FUNCTION
Real DonorSpeed(const Real f, const Real ed, const Real c) {
  return (ed > 0.0) ? fmin(fabs(f)/ed, c) : 0.0;
}

//----------------------------------------------------------------------------------------
//! \fn Real MemoryUpwind
//! \brief the flux memory (1 - w) theta (G + d) taken implicitly upwind
//! as q E_donor, q = memory/E_donor, |q| <= theta c: it acts where E falls within the
//! step (F^n <= c E^n, FluxCeiling).  Returns q (> 0: from L, < 0: from R), else 0

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real FaceW(const SA &x, const int dir, const int m, const int k, const int j,
           const int i) {   // (the face's blend weight w; x.hi, x.wz: 0)
  return (x.hi || x.wz) ? 0.0 : x.fc[dir](m,CLF_W,k,j,i);
}

//----------------------------------------------------------------------------------------
//! \fn Real CarryShare
//! \brief the share of a face that carries E with the gas (its mass flux's velocity,
//! AdvectLight's face value): 1 - theta of the diffusion share; of the rays' share w the
//! part of the light emitted in the two half cells (slot CLF_GC): 1 where both
//! are opaque, 0 where they are clear; the lines' sum has given it up (FaceLight). cross:
//! of the P v part (FaceCross), which the rays' share keeps in the lines' own sum

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real CarryShare(const SA &x, const int dir, const int m, const int k, const int j,
                const int i, const Real w, const bool cross = false) {
  const Real s = (1.0 - w) - (1.0 - w)*FaceTheta(x, dir, m, k, j, i, true);
  return (w > 0.0 && !cross) ? s + w*x.fc[dir](m,CLF_GC,k,j,i) : s;
}

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real MemoryUpwind(const SA &x, const int dir, const int m, const int k,
                  const int j, const int i, const bool br = false) {
  const int kl = k - (dir == 2), jl = j - (dir == 1), il = i - (dir == 0);
  if (!x.hi && x.loc != CLN_FLD) {   // (fld: no memory)
    // (the telegraph branch's memory theta F_v^n, always implicit upwind,
    // kappa E_up with kappa = theta |F_v^n|/E^k_up <= theta c (|f^n| <= 1), E^k the
    // Newton iterate (the sdirk2 stages' predictor): kappa E_up = theta F_v^n to O(h^2),
    // second order (E^n: first); br: without its 1 - w, HrBranch)
    const Real fv = x.fc[dir](m,CLF_N+3,k,j,i);
    const Real eo = (fv > 0.0) ? x.w(m,CLW_EK,kl,jl,il) : x.w(m,CLW_EK,k,j,i);
    const Real q = (br ? 1.0 : 1.0 - FaceW(x, dir, m, k, j, i))*
                   FaceTheta(x, dir, m, k, j, i)*DonorSpeed(fv, eo, x.c);
    return (fv == 0.0) ? 0.0 : ((fv > 0.0) ? q : -q);
  }
  return 0.0;
}

//----------------------------------------------------------------------------------------
//! \fn Real CellHalf
//! \brief the rays' half range h+ (pl) or h- of cell (kc,jc,ic) along the normal of face
//! (k,j,i); cubed sphere: of its own family about the face, with the sign of its normal

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real CellHalf(const SA &x, const int dir, const int m, const int k, const int j,
              const int i, const int kc, const int jc, const int ic, const bool pl) {
  Real s = 1.0;
  const int q = x.cub ? CsSlot(x, dir, m, k, j, i, kc, jc, ic, false, s)/2 : dir;
  const Real h = x.cs(m,((pl == (s > 0.0)) ? CLN_HP : CLN_HM) + q,kc,jc,ic);
  return (s > 0.0) ? h : -h;
}

//----------------------------------------------------------------------------------------
//! \fn Real FaceMore
//! \brief m1: what the upwind light of cell (kc,jc,ic) at face (k,j,i), on its high (pl)
//! or low side, has beyond the cell's own half range, per E of the cell (M1FaceLight): of
//! h+- (c < 0) or of k+-, component c, with the signs of CellHalf; 0 with every other
//! closure

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real FaceMore(const SA &x, const int dir, const int c, const int m, const int k,
              const int j, const int i, const int kc, const int jc, const int ic,
              const bool pl) {
  if (x.loc != CLN_M1) return 0.0;
  Real s = 1.0;
  const int q = x.cub ? CsSlot(x, dir, m, k, j, i, kc, jc, ic, false, s)/2 : dir;
  return s*x.sl(m,8*q+4*(pl != (s > 0.0))+1+c,kc,jc,ic);
}

//----------------------------------------------------------------------------------------
//! \fn Real CellHalfK
//! \brief n.k+.n (pl) or n.k-.n, k- = D - k+, of cell (kc,jc,ic) about the normal n of
//! face (k,j,i); x1: the outflow's own k- (CLN_KMX); cubed sphere: as HrPi, half of n.D.n
//! and of its family's odd part

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real CellHalfK(const SA &x, const int dir, const int m, const int k, const int j,
               const int i, const int kc, const int jc, const int ic, const bool pl) {
  if (!x.cub) {
    const Real kp = x.cs(m,KpSlot(false)+4*dir,kc,jc,ic);
    return pl ? kp : ((dir == 0) ? x.cs(m,CLN_KMX,kc,jc,ic) :
                                   x.cs(m,CLN_D11+dir,kc,jc,ic) - kp);
  }
  Real s, o = 0.0;   // (s n: the family's normal; k+ - k- about it, times s twice)
  const int q = CsSlot(x, dir, m, k, j, i, kc, jc, ic, false, s)/2;
  for (int c = 0; c < 3; ++c) {
    o += CsG<CLG_N>(x, m,3*dir+c,k,j,i)*(x.cs(m,CLN_KP+3*q+c,kc,jc,ic) -
                                         x.cs(m,CLN_KMC+3*q+c,kc,jc,ic));
  }
  return 0.5*(FaceDnn(x, dir, m, k, j, i, kc, jc, ic) + (pl ? o : -o));
}

//----------------------------------------------------------------------------------------
//! \fn Real ThinG
//! \brief the rays' thin measure of cell (kk,jj,ii) seen from face (k,j,i) normal to dir:
//! g = max(hc, eps C1/1.5), hc = |H'|/J of the comoving ray flux (FaceCoefficients), eps
//! = 1 - (1 - kappa_P/chi)(1 - exp(-tau_d)), tau_d = chi V/A_f; the blend weight is w =
//! S((g - c0)/(c1 - c0))

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real ThinG(const SA &x, const int dir, const int m, const int k, const int j,
           const int i, const int kk, const int jj, const int ii, const Real hc) {
  const Real ct = x.op(m,VET_OP_T,kk,jj,ii);
  // (m1: e^-tau_d alone, CLN_C1 = 1.5.  In a thin cell the centred stress of a lagged
  // D(f) amplifies f from pass to pass by D'(f)/(2 tau_d))
  Real ep = (x.loc == CLN_M1) ? 0.0 :
            (ct > 0.0) ? fmin(x.op(m,VET_OP_P,kk,jj,ii)/ct, 1.0) : 1.0;
  if (ep < 1.0) {   // (tau_d = chi V/A_f, the faces' mean)
    Real td = 2.0*ct/(DivW(x, dir, m, kk, jj, ii, 0) + DivW(x, dir, m, kk, jj, ii, 1));
    if (x.cub && dir > 0) {   // (the cell's own family: one w at a seam)
      Real s;
      const int q = CsSlot(x, dir, m, k, j, i, kk, jj, ii, false, s)/2;
      td = ct*x.g(m,CLG_F+3,kk,jj,ii)/CsG<CLG_A>(x, m,q,kk,jj,ii);
    }
    ep += (1.0 - ep)*exp(-td);   // (= 1 - (1 - ep)(1 - e^-td), without the cancellation)
  }
  return fmax(hc, ep*x.cs(m,CLN_C1,kk,jj,ii)/1.5);
}

//----------------------------------------------------------------------------------------
//! \fn Real FaceMeanL
//! \brief cell L's share in the mean of two cells at a face, linear in distance (R: 1 -
//! it): d_R/(d_L + d_R), xf the faces, p the upper cell, where the mesh's d varies along
//! the face's direction (un: dr, dtheta), else 1/2

KOKKOS_INLINE_FUNCTION
Real FaceMeanL(const DvceArray2D<Real> &xf, const bool un, const int m, const int p) {
  return un ? (xf(m,p+1) - xf(m,p))/(xf(m,p+1) - xf(m,p-1)) : 0.5;
}

//----------------------------------------------------------------------------------------
//! \fn Real HrLever
//! \brief spherical polar: the lever of face s in row c (rad_vet_flux.hpp: HrCurv)

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real HrLever(const SA &x, const int dir, const int c, const int m, const int j,
             const int i, const int s) {
  if (!x.sph || c == 0 || dir == 2 || (dir == 1 && c == 1)) return 1.0;
  return (dir == 0) ? x.x1f(m,i+s)/x.x1v(m,i) : x.tg(m,3,j+s)/x.tg(m,2,j);
}

//----------------------------------------------------------------------------------------
//! \fn Real FaceChi
//! \brief chi of a face: mean of its two cells; an x1 face off physical boundaries takes
//! the distance-weighted harmonic mean

KOKKOS_INLINE_FUNCTION
Real FaceChi(const DvceArray5D<Real> &op, const DvceArray2D<Real> &x1f,
             const DvceArray2D<BoundaryFlag> &bc, const int dir,
             const int m, const int k, const int j, const int i, const int is,
             const int ie) {
  const Real cl = op(m,VET_OP_T,k-(dir == 2),j-(dir == 1),i-(dir == 0));
  const Real cr = op(m,VET_OP_T,k,j,i);
  auto phys = [&](const int s) {
    return bc(m,s) != BoundaryFlag::block && bc(m,s) != BoundaryFlag::periodic;
  };
  if (dir != 0 || (i == is && phys(0)) || (i == ie + 1 && phys(1)) ||
      !(cl > 0.0 && cr > 0.0)) {
    return 0.5*(cl + cr);
  }
  if (x1f.extent_int(1) <= i + 1) {   // (Cartesian: uniform)
    return 2.0*cl*cr/(cl + cr);
  }
  const Real hl = x1f(m,i) - x1f(m,i-1), hr = x1f(m,i+1) - x1f(m,i);
  return (hl + hr)/(hl/cl + hr/cr);
}

//----------------------------------------------------------------------------------------
//! \fn Real HrDiffusion
//! \brief the diffusion coefficient of the qd LO's (1 - w) share: the telegraph's
//! h c^2 theta = 1/(1/(c^2 h) + chi_f/c), theta = 1/(1 + h c chi_f) (its memory:
//! MemoryUpwind)

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real HrDiffusion(const SA &x, const int dir, const int m, const int k, const int j,
                 const int i) {
  return x.h*x.c*x.c*FaceTheta(x, dir, m, k, j, i);
}

// (rad_vet_momentum.hpp; HcTauW declared above FaceAdvect)
template <typename SA>
KOKKOS_INLINE_FUNCTION
Real HrBeta(const SA &x, const int e, const int d, const int m, const int k,
            const int j, const int i);

//----------------------------------------------------------------------------------------
//! \fn void GroupWidth
//! \brief merge_lat_one: E is one value per merged lateral group (f cells wide), so its
//! jump at the face between two groups is the drop over the group's width, not over one
//! cell: the jump's part (D_l + D_r)/2 (E_r - E_l) of D_r E_r - D_l E_l takes 1/f (the
//! mean over the f faces one group wide, whose inner ones see no jump), the part of D's
//! own change stays.  As new weights dl, dr of E_l, E_r, >= 0 (M-matrix).  The energy
//! flux only: the gas's force, a mean over the group's cells, is right as it is

template <typename SA>
KOKKOS_INLINE_FUNCTION
void GroupWidth(const SA &x, const int dir, const int m, const int i, Real &dl,
                Real &dr) {
  if (!x.mg || dir == 0 || x.mf(m,i) <= 1) return;
  const Real s = dl + dr;
  if (!(s > 0.0)) return;
  const Real q = fmin(0.5*(1.0 - 1.0/x.mf(m,i)), fmax(fmin(dl, dr), 0.0)/s);
  dl -= q*s;
  dr -= q*s;
}

// (rad_vet_momentum.hpp)
template <typename SA>
KOKKOS_INLINE_FUNCTION
void FaceCross(const SA &x, const int dir, const int m, const int k, const int j,
               const int i, Real &cl, Real &cr, Real *own = nullptr);

//----------------------------------------------------------------------------------------
//! \struct FacePre
//! \brief an inner face's terms that do not depend on the blend weight w or on the
//! args' variant (x.hi, x.xq, x.fs), computed once per face by FacePreFill and
//! shared by RhsFaces' FaceWeights / FaceSource / AdvectCorr / CrossCorr evaluations of
//! the source args (xr) and the face-momentum args (xh): the same expressions on the
//! same values, so bitwise.  on = false: not filled (every user computes its own).
//! ac, cc, ae: AdvectCorr, CrossCorr, AdvectLight, filled on first use (na, nc)

struct FacePre {
  bool on = false, na = true, nc = true, nl = true;
  Real ul, ur, gl;           // FaceAdvect
  Real bts;                  // FaceNormalPart CLW_BT, L + R
  Real sre, srk;             // FaceSource: CLW_RE L + R; GX kE E_k, L + R
  Real xl, xr;               // FaceCross
  Real hd;                   // DiffusionWeights: HrDiffusion
  Real ac, cc, ae;
};

//----------------------------------------------------------------------------------------
//! \fn void FaceAdvect
//! \brief the two cells' advective coefficients n.a at an inner face; advect_face =
//! hydro: plus (1 + n.D.n) x the face's slip, and one value for both cells, their mean,
//! so that E moves with the gas's mass: a jump of the cells' v in a gradient of E carries
//! no heat (gl: cell L's share in that mean, FaceMeanL)

template <typename SA>
KOKKOS_INLINE_FUNCTION
void FaceAdvect(const SA &x, const int dir, const int m, const int k, const int j,
                const int i, Real &ul, Real &ur, Real &gl) {
  gl = (dir == 1) ? FaceMeanL(x.x2f, x.x2w, m, j) :
                    FaceMeanL(x.x1f, x.x1w && dir == 0, m, i);
  const int kl = k - (dir == 2), jl = j - (dir == 1), il = i - (dir == 0);
  // the E part only (the cells' n.v, advect_face = hydro: plus the slip, one value); the
  // pressure part is FaceCross's, added by FaceWeights
  // (less v (v.a)/c^2, AdvectCoeff: both in the cell's own frame)
  auto rest = [&](const int kk, const int jj, const int ii) {
    Real s = 0.0;
    for (int n = 0; n < 3; ++n) s += x.w(m,CLW_BT+n,kk,jj,ii)*x.w(m,CLW_A1+n,kk,jj,ii);
    return x.c - s;
  };
  ul = rest(kl, jl, il)*FaceNormalPart(x, CLW_BT, dir, m, k, j, i, kl, jl, il);
  ur = rest(k, j, i)*FaceNormalPart(x, CLW_BT, dir, m, k, j, i, k, j, i);
  if (x.slp) {
    const Real s = x.slip(m,dir,k,j,i);
    ul = ur = gl*(ul + s) + (1.0 - gl)*(ur + s);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void DiffusionWeights
//! \brief al, ar of the (1 - w) share's diffusion at an inner face: the face-normal
//! momentum's stress a n.D.n E/v, curved: and its curvature terms (CLF_DW,
//! FaceStressTable)

template <typename SA>
KOKKOS_INLINE_FUNCTION
void DiffusionWeights(const SA &x, const int dir, const int m, const int k,
                      const int j, const int i, const Real w, Real &al, Real &ar,
                      const FacePre *pp = nullptr) {
  const Real gs = (1.0 - w)*((pp && pp->on) ? pp->hd : HrDiffusion(x, dir, m, k, j, i));
  al = gs*x.fc[dir](m,CLF_DW,k,j,i);
  ar = -gs*x.fc[dir](m,CLF_DW+1,k,j,i);
}

//----------------------------------------------------------------------------------------
//! \fn Real OwnerAV
//! \brief A/V of face (kf,jf,iff), s = 1 the upper one of cell (k,j,i); cubed sphere: V
//! the owner's, so the two panels of a seam face agree

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real OwnerAV(const SA &x, const int dir, const int m, const int kf, const int jf,
             const int iff, const int k, const int j, const int i, const int s) {
  if (!x.cub) return DivW(x, dir, m, k, j, i, s);
  return ((dir == 0) ? x.ae0 : x.area[dir])(m,kf,jf,iff)/x.g(m,CLG_F+3,k,j,i);
}

//----------------------------------------------------------------------------------------
//! \fn void FaceWeights
//! \brief coefficients al, ar of E_L, E_R in the face flux (all but the cross terms and
//! G); physical boundaries take their boundary form; up: the upwind share phi

template <typename SA>
KOKKOS_INLINE_FUNCTION
bool IsBoundaryFace(const SA &x, const int dir, const int m, const int k,
                    const int j, const int i);

//----------------------------------------------------------------------------------------
//! \fn void FacePreFill
//! \brief FacePre of face (k,j,i) normal to dir (x: any of RhsFaces' args, they share
//! every array); a boundary face is left unfilled

template <typename SA>
KOKKOS_INLINE_FUNCTION
void FacePreFill(const SA &x, const int dir, const int m, const int k,
                 const int j, const int i, FacePre &p) {
  p.on = false;
  p.na = p.nc = p.nl = true;
  if (x.fwc || IsBoundaryFace(x, dir, m, k, j, i)) return;
  const int kl = k - (dir == 2), jl = j - (dir == 1), il = i - (dir == 0);
  p.hd = HrDiffusion(x, dir, m, k, j, i);
  if (x.feedback) {
    FaceAdvect(x, dir, m, k, j, i, p.ul, p.ur, p.gl);
    p.bts = FaceNormalPart(x, CLW_BT, dir, m, k, j, i, kl, jl, il) +
            FaceNormalPart(x, CLW_BT, dir, m, k, j, i, k, j, i);
    p.sre = x.w(m,CLW_RE,kl,jl,il) + x.w(m,CLW_RE,k,j,i);
    auto rk = [&](const int kk, const int jj, const int ii) {
      return x.w(m,CLW_GX,kk,jj,ii)*x.op(m,VET_OP_E,kk,jj,ii)*x.w(m,CLW_EK,kk,jj,ii);
    };
    p.srk = rk(kl, jl, il) + rk(k, j, i);
    p.xl = 0.0;
    p.xr = 0.0;
    FaceCross(x, dir, m, k, j, i, p.xl, p.xr);
  }
  p.on = true;
}

//----------------------------------------------------------------------------------------
//! \struct EndLight
//! \brief closure = m1 | fld: the light at a physical face against its cell's mean E,
//!   E_f = b E - t F/c,  F the flux out through the face.
//! Half a cell of depth T = tau/D lies between them, crossed by the gas-frame flux F - a E
//! (a: what the gas carries out, v + D.v): d(D E)/dl = -chi (F/c - a E) at one F has an
//! exponential, with z = a T/c
//!   b = 2 z/(1 - e^(-2 z)),  t = T (b - 1)/z;  gas at rest: b = 1, t = T
//! (fld: D = lambda E_0/E).  At an open face F/c = h E_f - q, h the half range, q the
//! bath's: the outflow per E is h so, the bath's inflow q sq, and E_f = so E + eq q.
//! (The lines' light through a face holds the cell's depth itself: EndSlope)

struct EndLight {
  Real b, t, so, sq, eq, a = 0.0;

  template <typename SA>
  KOKKOS_INLINE_FUNCTION EndLight(const SA &x, const int dir, const int m, const int k,
                                  const int j, const int i, const int s) {
    const int kc = k - s*(dir == 2), jc = j - s*(dir == 1), ic = i - s*(dir == 0);
    Real wl, wr, tg[4], hw[2];
    HcTauW(x, dir, m, k, j, i, wl, wr, tg, hw);
    const Real dn = FaceDnn(x, dir, m, k, j, i, kc, jc, ic);
    const Real dd = (x.loc == CLN_FLD) ? x.cs(m,CLN_F2,kc,jc,ic) : dn;
    const Real tau = hw[1-s]*fmax(x.op(m,VET_OP_T,kc,jc,ic), 0.0)/fmax(dd, 1.0e-30);
    const bool open = IsOpenFace(x, m, 2*dir + s);
    if (x.feedback) {   // (a wall: the gas that crosses it, FaceSlip)
      a = FaceNormalPart(x, CLW_A1, dir, m, k, j, i, kc, jc, ic)/x.c;
      if (!open) {
        const Real v = (x.slp && FaceBc(x, m, 2*dir + s) == VET_IBC_FLUX) ?
                       x.slip(m,dir,k,j,i)/x.c : 0.0;
        a += (v - FaceNormalPart(x, CLW_BT, dir, m, k, j, i, kc, jc, ic))*(1.0 + dn);
      }
      if (s == 0) a = -a;
    }
    const Real z = a*tau;
    b = (fabs(z) < 1.0e-4) ? 1.0 + z : -2.0*z/expm1(-2.0*z);
    t = (fabs(z) < 1.0e-4) ? tau*(1.0 + z/3.0) : tau*(b - 1.0)/z;
    const Real h = open ? fabs(x.cs(m,(s ? CLN_HP : CLN_HM) + dir,kc,jc,ic)) : 0.0;
    sq = 1.0/(1.0 + h*t);
    so = b*sq;
    eq = t*sq;
  }
};

//----------------------------------------------------------------------------------------
//! \fn Real EndOut
//! \brief the light out through an open physical face over c, per E of the end cell
//! (kc,jc, ic) (signed: < 0 through a low face), from the closure of x: the end cell's
//! half range

template <typename SA>
KOKKOS_INLINE_FUNCTION Real EndOut(const SA &x, const int dir, const int m, const int k,
                                   const int j, const int i, const int s) {
  const int kc = k - s*(dir == 2), jc = j - s*(dir == 1), ic = i - s*(dir == 0);
  const Real h = x.c*x.cs(m,(s ? CLN_HP : CLN_HM) + dir,kc,jc,ic);
  return x.loc ? h*EndLight(x, dir, m, k, j, i, s).so : h;
}

//----------------------------------------------------------------------------------------
//! \fn Real EndGiven
//! \brief under a bath: the part of an open x1 face's flux that does not follow the end
//! cell's E, at its low (s = 0) or high end: the bath's light that went straight through,
//! as much of it as has arrived (BathRows); 0 without a bath

template <typename SA>
KOKKOS_INLINE_FUNCTION Real EndGiven(const SA &x, const int m, const int k, const int j,
                                     const int i, const int s) {
  return (x.bsl < 0) ? 0.0 : x.cs(m,x.bsl+1,k,j,i-s)*x.cs(m,CLN_J,k,j,i-s)*
                             fmin(fmax(x.cs(m,x.bsl+2,k,j,i-s), 0.0), 1.0);
}

//----------------------------------------------------------------------------------------
//! \fn Real EndOwn
//! \brief under a bath: an open x1 face's outflow per E of its end cell (m,k,j,i): what
//! the cells alone send, and of light above the lines' J the straight part's too
//! (BathRows); 0: not held apart, the one ratio

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real EndOwn(const SA &x, const int m, const int k, const int j, const int i) {
  return x.cs(m,x.bsl,k,j,i) + x.cs(m,x.bsl+1,k,j,i)*
                               fmin(fmax(x.cs(m,x.bsl+2,k,j,i) - 1.0, 0.0), 1.0);
}

//----------------------------------------------------------------------------------------
//! \fn void EndSlope
//! \brief ray_lc: the outflow c H of an open x1 face as the row of its end cell e and
//! the next one n, hp E_e - g E_n.  The lines' light out holds e's own S and S's slope
//! between e and n (LcRise).  All of it as a ratio to E_e, taken on in time, answers a
//! change of E_e a step late with the wrong sign: from 2.4 depths on it swings, more each
//! step (lcgeo/growth.py).  So h E_e + g (q E_e - E_n), g the lines' answer to the
//! slope, by the depths of the cells, q the rays' J_n/J_e of the same builds as h: at
//! that ratio the lines' own outflow whatever g is, for E and time to second order.  f
//! the face, s its side

template <typename SA>
KOKKOS_INLINE_FUNCTION void EndSlope(const SA &x, const int m, const int k, const int j,
                                     const int f, const int s, const Real h, Real &hp,
                                     Real &g) {
  const int e = s ? f - 1 : f, n = s ? f - 2 : f + 1;
  hp = h;
  g = 0.0;
  const Real je = x.cs(m,CLN_J,k,j,e), jn = x.cs(m,CLN_J,k,j,n);
  if (!(je > 0.0 && jn > 0.0)) {return;}
  Real wl, wr, tg[4];
  HcTauW(x, 0, m, k, j, s ? e : n, wl, wr, tg);   // (the half depths beside their face)
  const Real te = tg[s ? 1 : 0], tn = tg[s ? 0 : 1];
  if (!(te > 0.0 && tn > 0.0)) {return;}
  // the light out of a unit slope along each of four directions of the half range (Gauss)
  constexpr Real mu[4] = {0.06943184420297371, 0.33000947820757187, 0.6699905217924281,
                          0.9305681557970263};
  constexpr Real w[4] = {0.17392742256872692, 0.3260725774312731, 0.3260725774312731,
                         0.17392742256872692};
  Real a = 0.0;
  for (int b = 0; b < 4; ++b) {
    const Real d = 2.0*te/mu[b];
    a += 0.5*w[b]*mu[b]*((d > 1.0e-2) ? 1.0 + exp(-d) + 2.0*expm1(-d)/d : d*d/6.0);
  }
  g = a*te/(te + tn)*tn/fmax(te, tn);
  hp = h + g*jn/je;
}

//----------------------------------------------------------------------------------------
//! \fn int EndFace
//! \brief the second cell of an open x1 face's flux al E_l + ar E_r (ray_lc): the cell
//! beyond the face does not exist, its weight is that of the end cell's inner neighbour
//! (EndSlope); 0: the face's two cells are its neighbours, 1, -1 the low, high end

template <typename SA>
KOKKOS_FORCEINLINE_FUNCTION int EndFace(const SA &x, const int dir, const int m,
                                        const int k, const int j, const int i) {
  if (SA::inr || dir != 0 || (i != x.is && i != x.ie + 1)) {return 0;}
  return !IsBoundaryFace(x, 0, m, k, j, i) ? 0 : ((i == x.is) ? 1 : -1);
}

template <typename SA>
KOKKOS_INLINE_FUNCTION
void FaceWeights(const SA &x, const int dir, const int m, const int k,
                 const int j, const int i, Real &al, Real &ar, Real *up = nullptr,
                 const FacePre *pp = nullptr) {
  const bool pre = pp && pp->on;
  if (x.fwc) {
    al = x.fc[dir](m,CLF_QL,k,j,i);
    ar = x.fc[dir](m,CLF_QL+1,k,j,i);
    return;
  }
  const int kl = k - (dir == 2), jl = j - (dir == 1), il = i - (dir == 0);
  const int pos = (dir == 0) ? i : ((dir == 1) ? j : k);
  const int lo = (dir == 0) ? x.is : ((dir == 1) ? x.js : x.ks);
  const int hi = (dir == 0) ? x.ie + 1 : ((dir == 1) ? x.je + 1 : x.ke + 1);
  al = 0.0;
  ar = 0.0;
  if (!SA::inr && pos == lo && FaceBc(x, m, 2*dir) != VET_IBC_PERIODIC) {
    if (!IsOpenFace(x, m, 2*dir)) return;   // (a wall; an imposed flux is all source)
    // (ray_lc: FaceBracket's, so that the net flux at E = J is the lines' own.  What the
    // gas carries is in every closure's half range, the lab frame's: no a E beside it)
    const bool tf = dir == 0 && !x.loc;
    ar = tf ? x.c*x.fc[0](m,CLF_HM,k,j,i) : EndOut(x, dir, m, k, j, i, 0);
    if (tf) {al = x.c*x.fc[0](m,CLF_HP,k,j,i);}   // (EndFace)
    return;
  }
  if (!SA::inr && pos == hi && FaceBc(x, m, 2*dir+1) != VET_IBC_PERIODIC) {
    if (!IsOpenFace(x, m, 2*dir+1)) return;
    const bool tf = dir == 0 && !x.loc;
    al = tf ? x.c*x.fc[0](m,CLF_HP,k,j,i) : EndOut(x, dir, m, k, j, i, 1);
    if (tf) {ar = x.c*x.fc[0](m,CLF_HM,k,j,i);}   // (EndFace)
    return;
  }
  const Real w = FaceW(x, dir, m, k, j, i);
  const Real th = FaceTheta(x, dir, m, k, j, i);
  DiffusionWeights(x, dir, m, k, j, i, w, al, ar, pp);
  al += w*x.c*x.fc[dir](m,CLF_HP,k,j,i);
  ar += w*x.c*x.fc[dir](m,CLF_HM,k,j,i);
  const Real q = MemoryUpwind(x, dir, m, k, j, i);
  if (q > 0.0) al += q;
  if (q < 0.0) ar += q;
  if (x.feedback) {
    // (what the gas holds and carries, 1 - theta, by the gas's own theta)
    const Real s = CarryShare(x, dir, m, k, j, i, w);
    Real ul, ur, gl;
    if (pre) {
      ul = pp->ul;
      ur = pp->ur;
      gl = pp->gl;
    } else {
      FaceAdvect(x, dir, m, k, j, i, ul, ur, gl);
    }
    const Real gr = 1.0 - gl;
    const Real sl = gl*s*ul, sr = gr*s*ur;
    // the beta term th c beta_f (hc kP a T^4 - hc kE E)_f of eq. 57 (Ma et al. 2025)
    const Real bts = pre ? pp->bts :
                     (FaceNormalPart(x, CLW_BT, dir, m, k, j, i, kl, jl, il) +
                      FaceNormalPart(x, CLW_BT, dir, m, k, j, i, k, j, i));
    // (fld: the diffusive flux is the gas frame's, which has no such term)
    const Real b = (x.loc == CLN_FLD) ? 0.0 : -0.25*(1.0 - w)*th*x.c*bts*x.h*x.c;
    // of (1 - r) kE E: emission follows E through the gas T (r = s/(d cv + s)); the full
    // hc kE beta would break the M-matrix of an opaque moving cell
    const Real rl = 1.0 - x.w(m,CLW_GX,kl,jl,il);
    const Real rr = 1.0 - x.w(m,CLW_GX,k,j,i);
    const Real bl = b*x.op(m,VET_OP_E,kl,jl,il)*rl, br = b*x.op(m,VET_OP_E,k,j,i)*rr;
    al += sl;
    ar += sr;
    // (the stress's P v, FaceCross, in s as a E: the flux relaxes to it at the rate of
    // the branch's memory theta F_v^n, which holds the rest)
    const Real sc = CarryShare(x, dir, m, k, j, i, w, true);
    Real xl = 0.0, xr = 0.0;
    if (pre) {
      xl = pp->xl;
      xr = pp->xr;
    } else {
      FaceCross(x, dir, m, k, j, i, xl, xr);
    }
    xl *= sc;
    xr *= sc;
    al += xl;
    ar += xr;
    al += bl;
    ar += br;
    // (where al < 0 or ar > 0, the least donor-cell share phi that
    // restores the M-matrix, continuous; AdvectCorr adds phi x the rest, lagged)
    if (!(al >= 0.0 && ar <= 0.0)) {
      auto need = [](const Real c, const Real d) {   // least p >= 0 with c + p d >= 0
        return (c >= 0.0) ? 0.0 : ((d > 0.0) ? -c/d : 1.0);
      };
      // (the donor takes the other cell's share too: al = s ul, ar = 0 at phi = 1)
      const Real o = (gl*ul + gr*ur > 0.0) ? gr : -gl;
      // (cross: the donor takes the other cell's FaceCross part too, AdvectCorr)
      const Real xo = (o > 0.0) ? xr : -xl;
      const Real phi = fmin(fmax(need(al, o*s*ul + xo), need(-ar, o*s*ur + xo)), 1.0);
      if (up) *up = phi;
      al += phi*(o*s*ul + xo);
      ar -= phi*(o*s*ur + xo);
    }
  }
  // (the cross flux q E_donor, FaceDonor; keeps al >= 0 >= ar)
  if (x.xq >= 0 && !x.hi) {   // (the energy flux; F^H keeps the central form)
    al += x.fc[dir](m,x.xq,k,j,i);
    ar += x.fc[dir](m,x.xq+1,k,j,i);
  }
}

}  // namespace radvet
#endif  // RAD_VET_SOLVE_RAD_VET_FACE_WEIGHTS_HPP_
