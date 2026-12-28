#ifndef RAD_VET_SOLVE_RAD_VET_FACE_STRESS_HPP_
#define RAD_VET_SOLVE_RAD_VET_FACE_STRESS_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_face_stress.hpp
//! \brief device functions on faces: the radiation pressure through a face (FaceStress)
//! and the cross flux of its off-diagonal part (FaceCross)

#include "rad_vet/solve/rad_vet_face_weights.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn Real CsLat
//! \brief cubed sphere: n.(Y_p + Y_p') of cell (k,j,i), n the face's normal, p, p' the
//! other two face families (owner's axes).  Cubed sphere, a lateral face: n less its
//! part along the cell's radial (centroid) direction, unit: the radial sum of a
//! spherically symmetric P gives the face no force (the equiangular cells are not mirror
//! images about it); O(dtheta^2) for a smooth P

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real CsLat(const SA &x, const int dir, const int m, const int kf,
           const int jf, const int iff, const int k, const int j, const int i) {
  if (!x.cub) return x.yl(m,2*dir,k,j,i) + x.yl(m,2*dir+1,k,j,i);   // (LatSlots)
  Real s, d = 0.0, n[3];
  const int q = CsSlot(x, dir, m, kf, jf, iff, k, j, i, false, s)/2;
  const int p = (q == 0) ? 1 : 0, pp = (q == 2) ? 1 : 2;
  for (int c = 0; c < 3; ++c) n[c] = CsG<CLG_N>(x, m,3*dir+c,kf,jf,iff);
  if (dir > 0) {
    Real a[3], aa = 0.0, an = 0.0, nn = 0.0;
    for (int c = 0; c < 3; ++c) {
      a[c] = CsG<CLG_X>(x, m,c,k,j,i);
      aa += a[c]*a[c];
      an += a[c]*n[c];
    }
    for (int c = 0; c < 3; ++c) {
      n[c] -= an/aa*a[c];
      nn += n[c]*n[c];
    }
    for (int c = 0; c < 3; ++c) n[c] /= sqrt(nn);
  }
  for (int c = 0; c < 3; ++c) {
    d += n[c]*(x.w(m,CLW_L+3*p+c,k,j,i) + x.w(m,CLW_L+3*pp+c,k,j,i));
  }
  return d;
}

//----------------------------------------------------------------------------------------
//! \fn Real FaceStressW, FaceStressSide
//! \brief HrPi's (1 - w) part, the face stress wl D_L E_L + (1 - wl) D_R E_R:
//! FaceStressW its weight wl of D E (linear in optical depth, HcTauW; cs lateral 1/2);
//! FaceStressSide component c of cell (k,j,i)'s D at face along dir: cs (D S)_c/A with
//! the face's closed vector area S and DivW's area af (CsFaceS), else D_{dir,c}.  The
//! cross advective flux (FaceCross) takes the same pieces

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real FaceStressW(const SA &x, const int dir, const int m, const int kf,
                 const int jf, const int iff) {
  Real wl = 0.5, wr, tg[4];
  if (dir == 0 || !x.cub) {
    HcTauW(x, dir, m, kf, jf, iff, wl, wr, tg);
    wl = (tg[0] + tg[1] > 0.0) ? tg[1]/(tg[0] + tg[1]) : 0.5;
  }
  return wl;
}

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real FaceStressSide(const SA &x, const int dir, const int c, const int m,
                    const int k, const int j, const int i, const Real sv[3],
                    const Real af) {
  if (!x.cub) return x.cs(m,CLN_D11+((dir == c) ? c : 2 + dir + c),k,j,i);
  Real t = 0.0;
  for (int b = 0; b < 3; ++b) {
    t += x.cs(m,CLN_D11+((b == c) ? c : 2 + b + c),k,j,i)*sv[b];
  }
  return t/af;
}

//! \fn Real FaceHalfK
//! \brief HrPi's half-range stress k+ (pl) or k- of cell (kc,jc,ic) at face (kf,jf,iff),
//! component c: cs 1/2 (D S)_c/A plus or less the odd part (k+ - k-)/2 about the cell's
//! family normal (CsSlot) times |S|/A, the values of the cell next along a seam (tk, tj);
//! else k+ the cell's (KpSlot), k- D - k+ (x1: the outflow's own, CLN_KMX)

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real FaceHalfK(const SA &x, const int dir, const int c, const int m, const int kf,
               const int jf, const int iff, const int kc, const int jc, const int ic,
               const int tk, const int tj, const bool pl, const Real sv[3],
               const Real sa, const Real af) {
  if (x.cub) {
    auto hk = [&](const bool p) {
      Real sg = 1.0;
      const int q = dir ? CsSlot(x, dir, m, kf, jf, iff, kc, jc, ic, false, sg)/2 : 0;
      return sg*x.cs(m,((p == (sg > 0.0)) ? CLN_KP : CLN_KMC) + 3*q + c,kc+tk,jc+tj,ic);
    };
    const Real odd = 0.5*(hk(true) - hk(false))*sa/af;
    const Real d = FaceStressSide(x, dir, c, m, kc + tk, jc + tj, ic, sv, af);
    return (pl ? 0.5*d + odd : 0.5*d - odd) +
           FaceMore(x, dir, c, m, kf, jf, iff, kc, jc, ic, pl)*sa/af;
  }
  const Real kp = x.cs(m,KpSlot(false)+3*dir+c,kc,jc,ic);
  const Real k = pl ? kp
                    : ((dir == 0)
                           ? x.cs(m,CLN_KMX+c,kc,jc,ic)
                           : FaceStressSide(x, dir, c, m, kc, jc, ic, sv, af) - kp);
  return k + FaceMore(x, dir, c, m, kf, jf, iff, kc, jc, ic, pl);
}

//----------------------------------------------------------------------------------------
//! \fn Real RayFace
//! \brief the rays' flux through face (k,j,i) normal to dir: the upper cell's (across a
//! MeshBlock edge the neighbour's, one value per face); a panel seam's high face: its
//! last cell's (CLN_FH, as the ghost's x2 or x3 may be another axis)

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real RayFace(const SA &x, const int dir, const int m, const int k,
             const int j, const int i) {
  if (x.cub && dir > 0 && ((dir == 1) ? j > x.je : k > x.ke) &&
      x.mbc(m,2*dir+1) == BoundaryFlag::panel) {
    return x.cs(m,CLN_FH+4*(dir-1),k-(dir == 2),j-(dir == 1),i);
  }
  return x.cs(m,(dir == 0) ? CLN_FX : ((dir == 1) ? CLN_F2 : CLN_F3),k,j,i);
}

//----------------------------------------------------------------------------------------
//! \fn Real FaceRayPi
//! \brief the rays' momentum flux through face (k,j,i) normal to dir (component c, along
//! +dir), the sum beside RayFace's, per the area DivW uses

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real FaceRayPi(const SA &x, const int dir, const int c, const int m, const int k,
               const int j, const int i) {
  int f0 = (dir == 0) ? CLN_FX : ((dir == 1) ? CLN_F2 : CLN_F3), kc = k, jc = j;
  if (x.cub && dir > 0 && ((dir == 1) ? j > x.je : k > x.ke) &&
      x.mbc(m,2*dir+1) == BoundaryFlag::panel) {   // (as RayFace)
    f0 = CLN_FH + 4*(dir-1);
    kc -= (dir == 2);
    jc -= (dir == 1);
  }
  // the rays book the exact face's own momentum flux, per the area DivW uses (area x
  // value = the booking): on a sphere along its unit normal, components in the face's
  // (e_r, e_theta, e_phi); on the cubed sphere the Cartesian components through the exact
  // face vector a_F
  return x.cs(m,f0+1+c,kc,jc,i);
}

//----------------------------------------------------------------------------------------
//! \fn void FaceBetaJump
//! \brief the momentum flux u that the lines put through face (k,j,i) of moving
//! gas because each cell emits by its own constant beta, 4 beta.n S: between two opaque
//! cells u = S (d + N (N.d))/4, d = beta_l - beta_r, a stress of first order in the
//! cells' size that no opacity lowers (its work on the gas, u.v, a flux of E between the
//! cells of a star that turns), where one beta at the face, as S is one there, has none.
//! As the flux of E's own such part (LcFaceLevel), of the light emitted in the two half
//! cells (FaceLight's gc)

template <typename SA>
KOKKOS_INLINE_FUNCTION
void FaceBetaJump(const SA &x, const int dir, const int m, const int k, const int j,
                  const int i, Real u[3]) {
  u[0] = u[1] = u[2] = 0.0;
  const int kl = k - (dir == 2), jl = j - (dir == 1), il = i - (dir == 0), q = x.sfs;
  Real d[3], n[3] = {0.0, 0.0, 0.0}, nd = 0.0, nn = 0.0;
  n[dir] = 1.0;
  bool rest = true;
  for (int c = 0; c < 3; ++c) {
    d[c] = x.cs(m,q+2+c,kl,jl,il) - x.cs(m,q+2+c,k,j,i);
    rest = rest && d[c] == 0.0;
    if (x.cub) n[c] = CsG<CLG_N>(x, m,3*dir+c,k,j,i);
    nd += n[c]*d[c];
    nn += n[c]*n[c];
  }
  if (rest) return;
  const Real mu[4] = {0.06943184420297371, 0.33000947820757187, 0.6699905217924281,
                      0.9305681557970263};
  const Real wm[4] = {0.17392742256872692, 0.32607257743127307, 0.32607257743127307,
                      0.17392742256872692};
  Real wl, wr, tg[4], gl = 0.0, gr = 0.0;
  HcTauW(x, dir, m, k, j, i, wl, wr, tg);
  for (int a = 0; a < 4; ++a) {
    gl -= 3.0*wm[a]*SQR(mu[a])*expm1(-fmax(tg[0], 0.0)/mu[a]);
    gr -= 3.0*wm[a]*SQR(mu[a])*expm1(-fmax(tg[1], 0.0)/mu[a]);
  }
  const Real sl = fmax(x.cs(m,q+1,kl,jl,il), 0.0)*fmax(x.cs(m,CLN_JR,kl,jl,il), 0.0);
  const Real sr = fmax(x.cs(m,q+1,k,j,i), 0.0)*fmax(x.cs(m,CLN_JR,k,j,i), 0.0);
  const Real s = 0.125*fmin(fmin(gl, gr), 1.0)*(sl + sr);
  for (int c = 0; c < 3; ++c) u[c] = s*(d[c] + n[c]*nd/nn);
}

//----------------------------------------------------------------------------------------
//! \fn Real FaceRayK
//! \brief what the thin share k+ E_L + k- E_R of the momentum flux through face (k,j,i)
//! lacks to the rays' own (FaceRayPi), per E of each of its two cells: with it E = J
//! gives the rays' momentum flux, as FaceBracket's h+- give their energy flux.  The k+-
//! alone are the cells' centres': in a cell that is not thin their flux misses the force
//! by tens of per cent.  uj: what the rays' own is to lose first (FaceBetaJump).  One
//! value per face; 0 at a boundary, in a ray hole, and with face_force = cells

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real FaceRayK(const SA &x, const int dir, const int c, const int m, const int k,
              const int j, const int i, const Real sv[3], const Real sa, const Real af,
              const Real uj, Real *den = nullptr) {
  const int kl = k - (dir == 2), jl = j - (dir == 1), il = i - (dir == 0);
  const Real rl = x.cs(m,CLN_JR,kl,jl,il), rr = x.cs(m,CLN_JR,k,j,i);
  if (!(rl > 0.0 && rr > 0.0)) return 0.0;
  auto kj = [&](const int tk, const int tj) {
    return FaceHalfK(x, dir, c, m, k, j, i, kl, jl, il, tk, tj, true, sv, sa, af)*
           x.cs(m,CLN_JR,kl+tk,jl+tj,il) +
           FaceHalfK(x, dir, c, m, k, j, i, k, j, i, tk, tj, false, sv, sa, af)*
           x.cs(m,CLN_JR,k+tk,j+tj,i);
  };
  int tk, tj;
  const Real lam = SeamShare(x, dir, m, k, j, i, tk, tj);
  Real p = (1.0 - lam)*kj(0, 0);
  if (lam > 0.0) p += lam*kj(tk, tj);
  // (per the light the face itself carries, at least: its normal momentum flux bounds the
  // face's J from below, P_nn <= J, so lit faces keep rl + rr (P_nn <= (rl + rr)/2
  // there). Light that crosses a face but misses both centres (a beam's edge, a shadow's
  // corner: P_nn 1e-3, the centres' J 1e-14) made this ratio, and the thin stress w K
  // (E_L + E_R) of a dark cell, grow without bound as the centres darkened (div Pi 1e10 x
  // E)) (den: the face's denominator, one per face; HrPi3's three components share it)
  Real d;
  if (den != nullptr && *den >= 0.0) {
    d = *den;
  } else {
    d = fmax(rl + rr, fabs(FaceRayPi(x, dir, dir, m, k, j, i)));
    if (den != nullptr) *den = d;
  }
  return (FaceRayPi(x, dir, c, m, k, j, i) - uj - p)/d;
}

//----------------------------------------------------------------------------------------
//! \fn void FaceStressTable
//! \brief the stress of inner face (k,j,i) per E of its low (L) and high (R) cell, fixed
//! between two FaceCoefficients (closure, opacity, w), so HrPi and FaceCross read it
//! (CLF_SG): sigma_L = (1 - w) wl D_L + w k+_L + w FaceRayK, sigma_R = (1 - w)(1 - wl)
//! D_R
//! + w k-_R + w FaceRayK (FaceStressW, FaceStressSide, FaceHalfK; cs: components
//! Cartesian, a seam face's share 1 - lam of its own two cells, SeamShare: the cells next
//! along the seam and the lateral depth drop, HrDrop, are added where it is read).
//! CLF_DW: DiffusionWeights' a n.D.n/v and curvature terms of E_L, -E_R

template <typename SA>
KOKKOS_INLINE_FUNCTION
void FaceStressTable(const SA &x, const int dir, const int m, const int k, const int j,
                     const int i) {
  const int kl = k - (dir == 2), jl = j - (dir == 1), il = i - (dir == 0);
  Real sv[3] = {0.0, 0.0, 0.0}, sa = 0.0;
  const Real af = x.cub ? CsFaceS(x, dir, m, kl, jl, il, 1, sv, sa) : 1.0;
  const Real w = x.fc[dir](m,CLF_W,k,j,i), wl = FaceStressW(x, dir, m, k, j, i);
  int tk, tj;
  const Real l0 = 1.0 - SeamShare(x, dir, m, k, j, i, tk, tj);
  Real dn = -1.0, uj[3] = {0.0, 0.0, 0.0};   // (FaceRayK's denominator, once)
  if (w > 0.0) FaceBetaJump(x, dir, m, k, j, i, uj);
  for (int c = 0; c < 3; ++c) {
    Real sl = (1.0 - w)*wl*FaceStressSide(x, dir, c, m, kl, jl, il, sv, af);
    Real sr = (1.0 - w)*(1.0 - wl)*FaceStressSide(x, dir, c, m, k, j, i, sv, af);
    Real rk = 0.0;
    if (w > 0.0) {
      sl += w*FaceHalfK(x, dir, c, m, k, j, i, kl, jl, il, 0, 0, true, sv, sa, af);
      sr += w*FaceHalfK(x, dir, c, m, k, j, i, k, j, i, 0, 0, false, sv, sa, af);
      rk = w*FaceRayK(x, dir, c, m, k, j, i, sv, sa, af, uj[c], &dn);
    }
    x.fc[dir](m,CLF_SG+c,k,j,i) = l0*sl + rk;
    x.fc[dir](m,CLF_SG+3+c,k,j,i) = l0*sr + rk;
  }
  const FaceMet fm = FaceMetric(x, dir, m, k, j, i);
  Real dl = FaceDnn(x, dir, m, k, j, i, kl, jl, il);
  Real dr = FaceDnn(x, dir, m, k, j, i, k, j, i);
  GroupWidth(x, dir, m, i, dl, dr);
  if (x.sph) {
    dl = fm.a*dl - fm.hr*SphFaceFactor(x, 2, dir, m, k, j, i);
    dr = fm.a*dr + fm.hr*SphFaceFactor(x, 3, dir, m, k, j, i);
  } else {
    dl *= fm.a/fm.v;
    dr *= fm.a/fm.v;
  }
  x.fc[dir](m,CLF_DW,k,j,i) = dl;
  x.fc[dir](m,CLF_DW+1,k,j,i) = dr;
}

//----------------------------------------------------------------------------------------
//! \fn int TransSide
//! \brief 1 if cell (k,j,i)'s transverse stress terms reach across its side s along b
//! (interior, MeshBlock, periodic, reflecting); 0 at open, imposed-flux, pole and seam
//! faces, where the cell itself replaces the ghost (one sided)

template <typename SA>
KOKKOS_INLINE_FUNCTION
int TransSide(const SA &x, const int b, const int m, const int k, const int j,
              const int i, const int s) {
  const int pos = (b == 0) ? i : ((b == 1) ? j : k);
  const int end = s ? ((b == 0) ? x.ie : ((b == 1) ? x.je : x.ke))
                    : ((b == 0) ? x.is : ((b == 1) ? x.js : x.ks));
  const int t = FaceBc(x, m, 2*b + s);
  const BoundaryFlag f = x.mbc(m,2*b+s);
  return (pos != end || (f != BoundaryFlag::polar && f != BoundaryFlag::panel &&
                         (t == VET_IBC_PERIODIC || t == VET_IBC_REFLECT))) ? 1 : 0;
}

//----------------------------------------------------------------------------------------
//! \fn Real FaceFluxD
//! \brief what of a cell's E the diffusive energy flux takes the difference of at a face:
//! n.D.n; closure = fld: E_0/E, the gas frame's own (LimiterFaces)

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real FaceFluxD(const SA &x, const int dir, const int m, const int kf, const int jf,
               const int iff, const int k, const int j, const int i) {
  if (x.loc == CLN_FLD) return x.cs(m,CLN_C1,k,j,i);
  return FaceDnn(x, dir, m, kf, jf, iff, k, j, i);
}

//----------------------------------------------------------------------------------------
//! \fn Real FaceStress
//! \brief d_b(D_{dir,b} E) at a face (E = work vector e): the normal part from the two
//! cells (if normal), plus off physical boundaries the transverse part over four cells.
//! rb (spherical polar x3 faces): adds the torque form's terms at the physical x1 faces

template <typename SA>
CLEAN_HIP_INLINE KOKKOS_INLINE_FUNCTION
Real FaceStress(const SA &x, const int e, const int dir, const int m,
                const int k, const int j, const int i, const bool normal,
                Real *rb = nullptr) {
  const int kl = k - (dir == 2), jl = j - (dir == 1), il = i - (dir == 0);
  Real div = 0.0;
  const FaceMet fm = FaceMetric(x, dir, m, k, j, i);
  if (normal) {   // (the normal stress of the two (half) cells, FaceMet)
    div = fm.a*(FaceDnn(x, dir, m, k, j, i, k, j, i)*x.w(m,e,k,j,i) -
                FaceDnn(x, dir, m, k, j, i, kl, jl, il)*x.w(m,e,kl,jl,il));
    if (x.sph) {
      div += fm.hr*(SphFaceFactor(x, 2, dir, m, k, j, i)*x.w(m,e,kl,jl,il) +
                    SphFaceFactor(x, 3, dir, m, k, j, i)*x.w(m,e,k,j,i));
    }
  }
  if (x.cub) {   // (cubed sphere: lateral sums over V_f, on a panel seam's face too: the
    // stress along the seam and along r varies there as anywhere)
    if (IsBoundaryFace(x, dir, m, k, j, i)) return div/fm.v;
    div += CsLat(x, dir, m, k, j, i, kl, jl, il) + CsLat(x, dir, m, k, j, i, k, j, i);
    // (seam: the chord crosses the seam off the face's centre along it, CsSeamShift;
    // the two-point term moved there with the face next along the seam, lam (T' - T),
    // in the cross part: al, ar keep their M-matrix.  First order without it)
    int tk = 0, tj = 0;
    const Real lam = SeamShare(x, dir, m, k, j, i, tk, tj);
    if (lam > 0.0) {
      auto two = [&](const int kk, const int jj, const FaceMet &f) {
        Real dl = FaceFluxD(x, dir, m, kk, jj, i, kk-(dir == 2), jj-(dir == 1), i);
        Real dr = FaceFluxD(x, dir, m, kk, jj, i, kk, jj, i);
        if (!normal) GroupWidth(x, dir, m, i, dl, dr);   // (the energy flux)
        return f.a*(dr*x.w(m,e,kk,jj,i) -
                    dl*x.w(m,e,kk-(dir == 2),jj-(dir == 1),i))/f.v;
      };
      const FaceMet fn = FaceMetric(x, dir, m, k+tk, j+tj, i);
      return div/fm.v + lam*(two(k+tk, j+tj, fn) - two(k, j, fm));
    }
    return div/fm.v;
  }
  if (!x.multi_d || IsBoundaryFace(x, dir, m, k, j, i)) return div;
  // (lateral sums Y over V_f; sph phi faces keep the torque form)
  if (x.ys && !(x.sph && dir == 2)) {
    // (the lateral sums' A over V_f on every curvilinear mesh, a stretched x1 too, as
    // CsLateralStress weights them; uniform Cartesian 1/dx, V = 1)
    const Real vf = (x.sph || x.str1) ? 0.5*(x.vol(m,k,j,i) + x.vol(m,kl,jl,il)) : 1.0;
    return div + (CsLat(x, dir, m, k, j, i, kl, jl, il) +
                  CsLat(x, dir, m, k, j, i, k, j, i))/vf;
  }
  for (int b = 0; b < 3; ++b) {
    if (b == dir || (b == 1 && !x.multi_d) || (b == 2 && !x.three_d)) continue;
    const int ab = (dir + b == 1) ? 3 : ((dir + b == 2) ? 4 : 5);   // D12, D13, D23
    const int dk = (b == 2), dj = (b == 1), di = (b == 0);
    auto de = [&](const int kk, const int jj, const int ii) {
      return x.cs(m,ab,kk,jj,ii)*x.w(m,e,kk,jj,ii);
    };
    // (central; one sided where TransSide says the ghosts do not carry the field)
    const int up = TransSide(x, b, m, k, j, i, 1);
    const int dn = TransSide(x, b, m, k, j, i, 0);
    // (torque form: dual r faces i, i+1 and theta faces j, j+1)
    if (x.sph && dir == 2) {
      const Real vr = x.vol(m,k,j,i)*x.x1v(m,i)*x.tg(m,2,j);
      // (no ray cut, icd: D = I/3 at an inner x1 flux or wall face, as below a cut)
      auto pe = [&](const int jj, const int ii) {   // (D E)_{b,ph} at a dual face
        if (x.icd && b == 0 && ii == x.is && !dn && !IsOpenFace(x, m, 0)) return 0.0;
        const int jh = (jj > j && !up) ? j : jj, ih = (ii > i && !up) ? i : ii;
        const int jo = jj - (b == 1), io = ii - (b == 0);
        const int jw = (jo < j && !dn) ? j : jo, iw = (io < i && !dn) ? i : io;
        return 0.25*(de(k,jh,ih) + de(k-1,jh,ih) + de(k,jw,iw) + de(k-1,jw,iw));
      };
      if (b == 0) {
        div += (x.area[0](m,k,j,i+1)*x.x1f(m,i+1)*pe(j,i+1) -
                x.area[0](m,k,j,i)*x.x1f(m,i)*pe(j,i))*x.tg(m,2,j)/vr;
        auto ph = [&](const int s) {   // (a physical x1 face of the MeshBlock)
          return (s ? i == x.ie : i == x.is) && x.mbc(m,s) != BoundaryFlag::block &&
                 x.mbc(m,s) != BoundaryFlag::periodic;
        };
        if (rb) *rb += ((ph(1) ? x.area[0](m,k,j,i+1)*x.x1f(m,i+1)*pe(j,i+1) : 0.0) -
                        (ph(0) ? x.area[0](m,k,j,i)*x.x1f(m,i)*pe(j,i) : 0.0))*
                       x.tg(m,2,j)/vr;
      } else {
        div += (x.area[1](m,k,j+1,i)*x.tg(m,3,j+1)*pe(j+1,i) -
                x.area[1](m,k,j,i)*x.tg(m,3,j)*pe(j,i))*x.x1v(m,i)/vr;
      }
      continue;
    }
    if (up + dn == 0) continue;
    const Real rb = !x.sph ? 1.0 : ((dir == 0) ? x.x1f(m,i) : x.x1v(m,i));
    const Real w = (up + dn == 2) ? 1.0 : 2.0;   // (the span: two cells or one)
    const Real ib = (!x.sph && !(x.str1 && b == 0)) ? w*InvDx(x, b, m) :
                    ((b == 0) ? 2.0/(x.x1v(m,i+up) - x.x1v(m,i-dn)) :
                    ((b == 1) ? 2.0/(rb*(x.x2v(m,j+up) - x.x2v(m,j-dn))) :
                    w*InvDx(x, 2, m)/(rb*((dir == 1) ? x.tg(m,3,j) : x.tg(m,2,j)))));
    div += 0.25*ib*(de(k+up*dk,j+up*dj,i+up*di) + de(kl+up*dk,jl+up*dj,il+up*di)
                    - de(k-dn*dk,j-dn*dj,i-dn*di) - de(kl-dn*dk,jl-dn*dj,il-dn*di));
  }
  return div;
}

//----------------------------------------------------------------------------------------
//! \fn Real GroupStress
//! \brief what GroupWidth takes off the normal part of FaceStress (the energy flux's G)

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real GroupStress(const SA &x, const int e, const int dir, const int m, const int k,
                 const int j, const int i) {
  if (!x.mg || dir == 0 || x.mf(m,i) <= 1) return 0.0;
  const int kl = k - (dir == 2), jl = j - (dir == 1);
  const FaceMet fm = FaceMetric(x, dir, m, k, j, i);
  const Real d0 = FaceDnn(x, dir, m, k, j, i, kl, jl, i);
  Real dl = d0, dr = FaceDnn(x, dir, m, k, j, i, k, j, i);
  GroupWidth(x, dir, m, i, dl, dr);
  return fm.a*(d0 - dl)*(x.w(m,e,k,j,i) - x.w(m,e,kl,jl,i))/(x.cub ? fm.v : 1.0);
}

//----------------------------------------------------------------------------------------
//! \fn Real SideDrag
//! \brief g_n g_t.grad_t P/(1 + g_t^2) at a face, g_t and the gradient along it: the
//! gradient along the face drives light sideways through moving gas, whose drag chi (X +
//! g g.X) (DragAxes) turns it into the face's normal.  P = (1 - beta^2)/(3 + beta^2) E: of
//! light even in the gas, with the rate of its flux a E as the gas carries it (1/3 at
//! rest).  On the faces' four cells, one sided as FaceStress (TransSide)

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real SideDrag(const SA &x, const int e, const int dir, const int m, const int k,
              const int j, const int i) {
  const int kl = k - (dir == 2), jl = j - (dir == 1), il = i - (dir == 0);
  Real b[3], b2 = 0.0, n[3] = {0.0, 0.0, 0.0}, bn = 0.0;
  n[dir] = 1.0;
  for (int c = 0; c < 3; ++c) {
    b[c] = 0.5*(x.w(m,CLW_BT+c,kl,jl,il) + x.w(m,CLW_BT+c,k,j,i));
    if (x.cub) n[c] = CsG<CLG_N>(x, m,3*dir+c,k,j,i);
    b2 += b[c]*b[c];
    bn += b[c]*n[c];
  }
  if (bn == 0.0) return 0.0;
  // d E between the cells beside the face along each axis; cs: t the way between them
  Real de[3] = {0.0, 0.0, 0.0}, t[3][3], s = 0.0;
  for (int a = 0; a < x.nf; ++a) {
    if (a == dir) {
      if (!x.cub) continue;
      de[a] = x.w(m,e,k,j,i) - x.w(m,e,kl,jl,il);
      for (int c = 0; c < 3; ++c) {
        t[a][c] = CsG<CLG_X>(x, m,c,k,j,i) - CsG<CLG_X>(x, m,c,kl,jl,il);
      }
      continue;
    }
    int up = TransSide(x, a, m, k, j, i, 1), dn = TransSide(x, a, m, k, j, i, 0);
    if (x.cub && a == 0) {   // (one sided at a wall: its ghosts beyond a seam are not E's)
      if (i == x.ie && x.mbc(m,1) != BoundaryFlag::block) up = 0;
      if (i == x.is && x.mbc(m,0) != BoundaryFlag::block) dn = 0;
    }
    if (up + dn == 0) {
      if (x.cub) return 0.0;
      continue;
    }
    const int ku = up*(a == 2), ju = up*(a == 1), iu = up*(a == 0);
    const int kd = dn*(a == 2), jd = dn*(a == 1), id = dn*(a == 0);
    de[a] = 0.5*(x.w(m,e,k+ku,j+ju,i+iu) + x.w(m,e,kl+ku,jl+ju,il+iu) -
                 x.w(m,e,k-kd,j-jd,i-id) - x.w(m,e,kl-kd,jl-jd,il-id));
    if (x.cub) {
      for (int c = 0; c < 3; ++c) {
        t[a][c] = 0.5*(CsG<CLG_X>(x, m,c,k+ku,j+ju,i+iu) +
                       CsG<CLG_X>(x, m,c,kl+ku,jl+ju,il+iu) -
                       CsG<CLG_X>(x, m,c,k-kd,j-jd,i-id) -
                       CsG<CLG_X>(x, m,c,kl-kd,jl-jd,il-id));
      }
      continue;
    }
    const Real rb = !x.sph ? 1.0 : ((dir == 0) ? x.x1f(m,i) : x.x1v(m,i));
    const Real ds = (!x.sph && !(x.str1 && a == 0)) ? (up + dn)/InvDx(x, a, m) :
                    ((a == 0) ? x.x1v(m,i+up) - x.x1v(m,i-dn) :
                    ((a == 1) ? rb*(x.x2v(m,j+up) - x.x2v(m,j-dn)) :
                    rb*((dir == 1) ? x.tg(m,3,j) : x.tg(m,2,j))*(up + dn)/
                    InvDx(x, 2, m)));
    s += b[a]*de[a]/ds;
  }
  if (x.cub) {   // (grad E = sum de_a (t_b x t_c)/det, b along the face)
    Real r[3], det = 0.0;
    for (int c = 0; c < 3; ++c) r[c] = b[c] - bn*n[c];
    for (int a = 0; a < 3; ++a) {
      const Real *u = t[(a+1)%3], *v = t[(a+2)%3];
      const Real p[3] = {u[1]*v[2] - u[2]*v[1], u[2]*v[0] - u[0]*v[2],
                         u[0]*v[1] - u[1]*v[0]};
      if (a == 0) det = t[0][0]*p[0] + t[0][1]*p[1] + t[0][2]*p[2];
      s += de[a]*(r[0]*p[0] + r[1]*p[1] + r[2]*p[2]);
    }
    s /= det;
  }
  const Real g2 = 2.0/fmax(1.0 - b2, 0.25);
  return g2*bn*s/(1.0 + g2*(b2 - bn*bn))*(1.0 - b2)/(3.0 + b2);
}

//----------------------------------------------------------------------------------------
//! \fn Real CrossFactor
//! \brief the cross flux per stress, -(1-w) theta h c^2

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real CrossFactor(const SA &x, const int dir, const int m, const int k, const int j,
                 const int i) {
  return -(1.0 - FaceW(x, dir, m, k, j, i))*HrDiffusion(x, dir, m, k, j, i);
}

//----------------------------------------------------------------------------------------
//! \fn Real CrossFlux
//! \brief FaceCross of an inner face with its CrossFactor g; linear in E

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real CrossFlux(const SA &x, const int e, const int dir, const int m,
               const int k, const int j, const int i, const Real g) {
  const Real s = x.feedback ? SideDrag(x, e, dir, m, k, j, i) : 0.0;
  return g*(FaceStress(x, e, dir, m, k, j, i, false) - s);
}

//----------------------------------------------------------------------------------------
//! \fn Real FaceCross
//! \brief flux of the off-diagonal Eddington terms, -(1-w) theta h c^2 d_b(D_{dir,b} E)
//! for b != dir, less SideDrag in moving gas.  E is work vector e.

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real FaceCross(const SA &x, const int e, const int dir, const int m,
               const int k, const int j, const int i) {
  if (!x.multi_d || (x.xq >= 0 && !x.hi) || IsBoundaryFace(x, dir, m, k, j, i)) {
    return 0.0;
  }
  const Real g = x.fwc ? x.fc[dir](m,CLF_QL+2,k,j,i) : CrossFactor(x, dir, m, k, j, i);
  // (fld: g has the limiter, so SideDrag is of E_0 = 3 P there; E_0's gradient along the
  // normal is the two cells' where the mesh is orthogonal)
  if (x.loc == CLN_FLD) {
    const Real s = x.feedback ? SideDrag(x, e, dir, m, k, j, i) : 0.0;
    return g*((x.cub ? FaceStress(x, e, dir, m, k, j, i, false) : 0.0) - 3.0*s);
  }
  return CrossFlux(x, e, dir, m, k, j, i, g);
}

//----------------------------------------------------------------------------------------
//! \fn Real CrossRest
//! \brief t C(E) - q E_donor, what the donor form q = t C(E_k)/E_k,donor of a pass
//! (XSplit) leaves of the cross flux of work vector e; 0 at e = E_k.  xc: the args with
//! the central cross flux; t C(E_k) and t times C's factor: CLF_XC (XSplit; t = 1 but
//! past the limit)

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real CrossRest(const SA &xc, const int e, const int dir, const int m, const int k,
               const int j, const int i) {
  const auto &f = xc.fc[dir];
  const Real ck = f(m,CLF_XC,k,j,i), g = f(m,CLF_XC+1,k,j,i);
  if (g == 0.0 || ck == 0.0) return 0.0;
  const int kd = k - (dir == 2 && ck > 0.0), jd = j - (dir == 1 && ck > 0.0);
  const int id = i - (dir == 0 && ck > 0.0);
  return CrossFlux(xc, e, dir, m, k, j, i, g) -
         fabs(ck)/xc.w(m,CLW_EK,kd,jd,id)*xc.w(m,e,kd,jd,id)*((ck > 0.0) ? 1.0 : -1.0);
}

}  // namespace radvet
#endif  // RAD_VET_SOLVE_RAD_VET_FACE_STRESS_HPP_
