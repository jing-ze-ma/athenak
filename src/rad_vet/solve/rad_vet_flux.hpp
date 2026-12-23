#ifndef RAD_VET_SOLVE_RAD_VET_FLUX_HPP_
#define RAD_VET_SOLVE_RAD_VET_FLUX_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_flux.hpp
//! \brief C's face and cell flux helpers: the cubed sphere's closed face areas
//! (CsFaceS), the momentum flux of a face (HrPi), its lever (HrLever) and curvature
//! term (HrCurv).

#include "athena.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"

namespace radvet {

//----------------------------------------------------------------------------------------
//! \fn bool FluxConeCut
//! \brief flux_cone: d = (1 - ce/|F|) F, what a flux above ce = c E loses, else 0 (a
//! flux at ce to round-off is not cut again)

KOKKOS_INLINE_FUNCTION
bool FluxConeCut(const Real ce, const Real f1, const Real f2, const Real f3, Real d[3]) {
  const Real f = sqrt(f1*f1 + f2*f2 + f3*f3), l = fmax(ce, 0.0);
  const bool cut = f > l*(1.0 + 1.0e-13);
  const Real s = cut ? 1.0 - l/f : 0.0;
  d[0] = s*f1;
  d[1] = s*f2;
  d[2] = s*f3;
  return cut;
}

//----------------------------------------------------------------------------------------
//! \fn Real HrDrop
//! \brief cubed sphere, lateral faces: what weights by optical depth
//! add to the mean normal pressure at face s of cell (k,j,i).  Only the normal pressure's
//! drop between the cells, v/a n.div (D E) as in the face's energy flux (FaceStress),
//! goes by depth: D is Cartesian, the centres are skewed, so uneven weights on all of D.n
//! would push along r where nothing varies sideways, and along the layers' own gradient.
//! fp (face_surface): the opaque cell's E with its share l of E*

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real HrDrop(const SA &x, const int e, const int dir, const int m, const int k,
            const int j, const int i, const int s, const FaceSurf *fp = nullptr) {
  const int kf = k + s*(dir == 2), jf = j + s*(dir == 1);
  if (!(x.cub && dir > 0) || IsBoundaryFace(x, dir, m, kf, jf, i)) return 0.0;
  Real wl, wr, tg[4];
  HcTauW(x, dir, m, kf, jf, i, wl, wr, tg);
  wl = (tg[0] + tg[1] > 0.0) ? tg[1]/(tg[0] + tg[1]) : 0.5;
  const FaceMet fm = FaceMetric(x, dir, m, kf, jf, i);
  Real d = fm.v/fm.a*FaceStress(x, e, dir, m, kf, jf, i, true);
  if (fp && fp->l > 0.0) {
    const int t = fp->lt, kt = kf - t*(dir == 2), jt = jf - t*(dir == 1);
    d += (t ? -1.0 : 1.0)*FaceDnn(x, dir, m, kf, jf, i, kt, jt, i)*fp->l*
         (x.w(m,CLW_ES,kt,jt,i) - x.w(m,e,kt,jt,i));
  }
  return (0.5 - wl)*d;
}

//----------------------------------------------------------------------------------------
//! \fn Real HrSurfN
//! \brief cubed sphere, face_surface: HrPi's D and k+- are Cartesian, so no component is
//! the normal one; its thin share takes the sideways form for all three, and along the
//! normal what is missing to the normal pressure of spherical polar and Cartesian faces
//! (tk, tj: of the cells next along a seam, SeamShare)

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real HrSurfN(const SA &x, const FaceSurf &f, const int e, const int dir,
             const int m, const int kf, const int jf, const int i, const int tk,
             const int tj) {
  const int k = kf + tk, j = jf + tj;
  const int kl = k - (dir == 2), jl = j - (dir == 1), il = i - (dir == 0);
  const int kt = f.lt ? kl : k, jt = f.lt ? jl : j, it = f.lt ? il : i;
  const Real e0 = x.w(m,e,kl,jl,il), e1 = x.w(m,e,k,j,i);
  const Real et = (1.0 - f.l)*x.w(m,e,kt,jt,it) + f.l*x.w(m,CLW_ES,kt,jt,it);
  const Real el = f.lt ? et : e0, er = f.lt ? e1 : et;
  const Real kp = CellHalfK(x, dir, m, kf, jf, i, kl, jl, il, true);
  const Real km = CellHalfK(x, dir, m, kf, jf, i, k, j, i, false);
  const Real es = f.Es(el, er), pc = (1.0 - f.b)*(kp*e0 + km*e1);
  return fmax(pc + FaceDnn(x, dir, m, kf, jf, i, kt, jt, it)*(es - (1.0 - f.b)*et), 0.0) -
         (pc + f.b*(f.lt ? kp*es + km*e1 : kp*e0 + km*es));
}

//----------------------------------------------------------------------------------------
//! \fn Real HrPi
//! \brief the momentum flux (component c, along +dir) through face s (0 low, 1
//! high) of cell (k,j,i), E = work vector e:
//!   Pi_f = (1 - w_f) (D_L E_L + D_R E_R)/2 + w_f (k+_L E_L + k-_R E_R)
//! (x1, every Cartesian face, face_average = depth: the two D E by optical depth), plus
//! w_f (E_L + E_R) FaceRayK: the thin share carries the rays' momentum flux
//! (x1, sph: all; x2: the rays' streaming, HrStream), single valued (both cells evaluate
//! it alike).  A physical face: its outgoing half plus
//! the known inflow's (the x1min beams' column, else a bath's E/6 normal) where open,
//! else D E of the cell (a flux face: extrapolated with its flux).  fp: the face's
//! SurfaceFace, if the caller has it; drop: HrDrop's.  S = false: no face_surface (less
//! code)

template <bool S = true, typename SA>
KOKKOS_INLINE_FUNCTION
Real HrPi(const SA &x, const int e, const int dir, const int c, const int m,
          const int k, const int j, const int i, const int s,
          const FaceSurf *fp = nullptr, const Real drop = 0.0) {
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
  int tk = 0, tj = 0;   // (a seam face's cells next along the seam, CsSeamShift)
  auto dns = [&](const int o) {   // (cs: (D S)_c/A, FaceStressSide)
    return FaceStressSide(x, dir, c, m, k+o*dk+tk, j+o*dj+tj, i+o*di, sv, af);
  };
  auto dd = [&](const int o) {
    return x.cub ? dns(o) : x.cs(m,dc,k+o*dk,j+o*dj,i+o*di);
  };
  auto kp = [&](const int o) {   // (k+, k-: FaceHalfK)
    return FaceHalfK(x, dir, c, m, kf, jf, iff, k+o*dk, j+o*dj, i+o*di, tk, tj, true, sv,
                     sa, af);
  };
  auto ec = [&](const int o) {return x.w(m,e,k+o*dk+tk,j+o*dj+tj,i+o*di);};
  auto km = [&](const int o) {
    return FaceHalfK(x, dir, c, m, kf, jf, iff, k+o*dk, j+o*dj, i+o*di, tk, tj, false,
                     sv, sa, af);
  };
  if (!(S && x.fsf) && !IsBoundaryFace(x, dir, m, kf, jf, iff)) {
    // (both cells' stress, the rays' own part in it: FaceStressTable)
    const auto &f = x.fc[dir];
    Real p = f(m,CLF_SG+c,kf,jf,iff)*ec(s - 1) + f(m,CLF_SG+3+c,kf,jf,iff)*ec(s);
    if (!x.cub) return p;
    const Real w = f(m,CLF_W,kf,jf,iff);
    p += (1.0 - w)*(sv[c]/af*drop);
    const Real lam = SeamShare(x, dir, m, kf, jf, iff, tk, tj);
    if (lam > 0.0) {   // (the cells next along the seam)
      const Real wl = FaceStressW(x, dir, m, kf, jf, iff);
      p += lam*((1.0 - w)*(wl*dns(s - 1)*ec(s - 1) + (1.0 - wl)*dns(s)*ec(s)) +
                w*(kp(s - 1)*ec(s - 1) + km(s)*ec(s)));
    }
    return p;
  }
  if (S && x.fsf && !IsBoundaryFace(x, dir, m, kf, jf, iff)) {
    const Real w = FaceW(x, dir, m, kf, jf, iff);   // (as SurfaceFace)
    // (D E at the face linear in optical depth (HcTauW faces), so a 2:1 cell or
    // opacity jump keeps a diffusive cell F = -c grad P/chi)
    const Real wl = FaceStressW(x, dir, m, kf, jf, iff);
    const Real pn = sv[c]/af*drop;
    const FaceSurf f = fp ? *fp : SurfaceFace(x, dir, m, kf, jf, iff);
    const bool nm = !x.cub && dir == c;   // (the normal component; cs: HrSurfN)
    auto pf = [&]() {
      // (face_surface: T's E_c, and E_s for the light that leaves it; the
      // normal part from T's half cell, b P = D (E_s - (1 - b) E_c), so T's force is
      // chi F'/c)
      const int t = s - f.lt;
      const Real et = (1.0 - f.l)*ec(t) +
                      f.l*x.w(m,CLW_ES,k+t*dk+tk,j+t*dj+tj,i+t*di);
      const Real el = f.lt ? et : ec(s - 1), er = f.lt ? ec(s) : et;
      Real pt = 0.0;
      if (w > 0.0) {
        const Real es = f.Es(el, er);
        const Real pb = nm ? dd(t)*(es - (1.0 - f.b)*et) :
                        f.b*(f.lt ? kp(s - 1)*es + km(s)*ec(s)
                                  : kp(s - 1)*ec(s - 1) + km(s)*es);
        pt = (1.0 - f.b)*(kp(s - 1)*ec(s - 1) + km(s)*ec(s)) + pb;
      }
      return (1.0 - w)*(wl*dd(s - 1)*el + (1.0 - wl)*dd(s)*er + pn) +
             w*(nm ? fmax(pt, 0.0) : pt + sv[c]/af*f.pn);
    };
    // (face_surface: without FaceRayK, x.ffr)
    const Real p = pf(), lam = SeamShare(x, dir, m, kf, jf, iff, tk, tj);
    return (lam == 0.0) ? p : (1.0 - lam)*p + lam*pf();
  }
  // (a wall, D E; a flux face, D E extrapolated to it with its imposed flux phi, the
  // diffusion limit's d(D E)/dl = -chi phi/c)
  // (cs: the normal's component c, S_c/A)
  const Real nc = x.cub ? sv[c]/af : (dir == c);
  const bool opn = IsOpenFace(x, m, 2*dir + s);
  if (!opn) {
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
    // (no ray cut, icd: D = I/3 at the inner x1 face, as below a cut: no torque)
    const Real d0 = (x.icd && dir == 0 && s == 0) ? nc/3.0 : dd(0);
    if (nc == 0.0 || (!opn && FaceBc(x, m, 2*dir + s) != VET_IBC_FLUX)) {
      return d0*ec(0);
    }
    Real wl, wr, tg[4], hw[2];
    HcTauW(x, dir, m, kf, jf, iff, wl, wr, tg, hw);
    return d0*ec(0) + (s ? -1.0 : 1.0)*nc*hw[1-s]*x.op(m,VET_OP_T,k,j,i)/x.c*
           (opn ? FaceFlux(x, e, dir, m, kf, jf, iff, true)
                : FaceSource(x, dir, m, kf, jf, iff));
  }
  const bool bm = x.use_beam && dir == 0 && s == 0 && x.beam(m,k-x.ks,j-x.js) > 0.0;
  // (a bath: the set's own incoming half, nc/6 and the odd part, as the outgoing k+-)
  const Real pin = bm ? x.bstress(m,c,k-x.ks,j-x.js)/x.c :
      nc*x.ebath[2*dir+s]/6.0 + (s ? -1.0 : 1.0)*x.hin(m,k,j,1+c+4*s)*
      (x.cub ? sa/af : 1.0)*x.ebath[2*dir+s];
  return (s ? kp(0) : km(0))*ec(0) + pin;
}

//----------------------------------------------------------------------------------------
//! \fn void HrPi3
//! \brief HrPi's three components, the face's state once

template <bool S = true, typename SA>
KOKKOS_INLINE_FUNCTION
void HrPi3(const SA &x, const int e, const int dir, const int m, const int k,
           const int j, const int i, const int s, Real p[3]) {
  const int kf = k + s*(dir == 2), jf = j + s*(dir == 1), iff = i + s*(dir == 0);
  FaceSurf f;
  if (S && x.fsf && !IsBoundaryFace(x, dir, m, kf, jf, iff)) {
    f = SurfaceFace(x, dir, m, kf, jf, iff);
    if (x.cub && FaceW(x, dir, m, kf, jf, iff) > 0.0) {
      int tk, tj;
      const Real lam = SeamShare(x, dir, m, kf, jf, iff, tk, tj);
      f.pn = HrSurfN(x, f, e, dir, m, kf, jf, iff, 0, 0);
      if (lam > 0.0) {
        f.pn = (1.0 - lam)*f.pn + lam*HrSurfN(x, f, e, dir, m, kf, jf, iff, tk, tj);
      }
    }
  } else {
    f.l = 0.0;
  }
  const Real dp = HrDrop(x, e, dir, m, k, j, i, s, &f);
  for (int c = 0; c < 3; ++c) p[c] = HrPi<S>(x, e, dir, c, m, k, j, i, s, &f, dp);
}

//----------------------------------------------------------------------------------------
//! \fn Real CsTorque
//! \brief cubed sphere, L_z: the torque of face s of cell (k,j,i), momentum flux p, with
//! its own lever, (M_f x Pi_f)_z, single valued, less the rows' (A_f X_c x Pi_f)_z, X_c =
//! (xc, yc); M_f: CLG_M, an x1 face r_f A_f S/|S| (along S: no isotropic torque).  tz: an
//! x1 face's own (layered mesh, summed over its sub-faces)

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real CsTorque(const SA &x, const int dir, const int m, const int k, const int j,
              const int i, const int s, const Real v, const Real xc, const Real yc,
              const Real p0, const Real p1, const Real *tz) {
  const int kf = k + s*(dir == 2), jf = j + s*(dir == 1), iff = i + s*(dir == 0);
  const Real af = v*DivW(x, dir, m, k, j, i, s);
  if (tz) return af*(*tz - xc*p1 + yc*p0);
  Real sv[3], sa;
  CsFaceS(x, dir, m, k, j, i, s, sv, sa);
  const Real mx = dir ? CsG<CLG_M>(x, m,3*(dir-1),kf,jf,iff) : x.x1f(m,iff)*af*sv[0]/sa;
  const Real my = dir ? CsG<CLG_M>(x, m,3*(dir-1)+1,kf,jf,iff) : x.x1f(m,iff)*af*sv[1]/sa;
  return (mx - af*xc)*p1 - (my - af*yc)*p0;
}

//----------------------------------------------------------------------------------------
//! \fn Real HrCurv
//! \brief spherical polar (orthonormal components c): with HrLever (rad_vet_faces.hpp),
//! the lever of face s of cell (j,i) along dir in row c over the centre's (the theta and
//! phi rows take the r faces in the form (1/r^3) d_r(r^3 Pi), the phi row the theta faces
//! in (1/sin^2) d_th(sin^2 Pi), so L_z telescopes), the rest of the curvature force,
//! -(P_tt + P_pp)/r (r) and -cot P_pp/r (theta) in the hydro pressure's area form
//! dA_r/(2V), dA_th/V, so an isotropic uniform E keeps F = 0 (E = work vector e)

template <typename SA>
KOKKOS_INLINE_FUNCTION
Real HrCurv(const SA &x, const int e, const int c, const int m, const int k,
            const int j, const int i) {
  if (!x.sph || c >= x.nf || c == 2) return 0.0;
  const Real p = x.w(m,e,k,j,i)*(c ? x.cs(m,CLN_D11+2,k,j,i) :
                 0.5*(x.cs(m,CLN_D11+1,k,j,i) + x.cs(m,CLN_D11+2,k,j,i)));
  return p*(DivW(x, c, m, k, j, i, 1) - DivW(x, c, m, k, j, i, 0));
}

}  // namespace radvet

#endif  // RAD_VET_SOLVE_RAD_VET_FLUX_HPP_
