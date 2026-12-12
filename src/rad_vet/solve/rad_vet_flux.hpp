#ifndef RAD_VET_RAD_VET_FLUX_HPP_
#define RAD_VET_RAD_VET_FLUX_HPP_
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
//! \fn Real CsFaceS
//! \brief cubed sphere: the closed vector area S (|S| sa) of face s of cell
//! (k,j,i) along dir: lateral A n; x1 r_f^2 K, K = -(the column's lateral A n)/(r_+^2 -
//! r_-^2), so sum_f S_f = 0 per cell: the rays' r-face area over r_f^2 (vgd_cfa, from
//! the mesh's inner face: layout invariant along x1); returns DivW's area A

KOKKOS_INLINE_FUNCTION
Real CsFaceS(const SolveArgs &x, const int dir, const int m, const int k, const int j,
             const int i, const int s, Real sv[3], Real &sa) {
  const int kf = k + s*(dir == 2), jf = j + s*(dir == 1), iff = i + s*(dir == 0);
  const Real af = (dir == 0) ? x.ae0(m,kf,jf,iff) : x.area[dir](m,kf,jf,iff);
  sa = 0.0;
  for (int b = 0; b < 3; ++b) {
    sv[b] = dir ? af*x.g.At<CLG_N>(m,3*dir+b,kf,jf,iff)
                : SQR(x.x1f(m,iff))*x.cfa(m,b,k-x.ks,j-x.js);
    sa += sv[b]*sv[b];
  }
  sa = std::sqrt(sa);
  return af;
}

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
//! \fn Real ConeMargin
//! \brief cone_residual / cone_newton: the cone margin e - |F|/c (at least 1e-10 e) of a
//! cell near the cone (|F|/c > e/2), else -1 (no test); e and F of ONE state (E_k and
//! HrCellFlux's F of E_k)

KOKKOS_INLINE_FUNCTION
Real ConeMargin(const Real e, const Real f1, const Real f2, const Real f3, const Real c) {
  const Real f = sqrt(f1*f1 + f2*f2 + f3*f3)/c;
  return (f > 0.5*e) ? fmax(e - f, 1.0e-10*e) : -1.0;
}

//----------------------------------------------------------------------------------------
//! \fn Real HrDrop
//! \brief cubed sphere, lateral faces, face_average = depth: what weights by optical depth
//! add to the mean normal pressure at face s of cell (k,j,i).  Only the normal pressure's
//! drop between the cells, v/a n.div (D E) as in the face's energy flux (FaceStress), goes
//! by depth: D is Cartesian, the centres are skewed, so uneven weights on all of D.n would
//! push along r where nothing varies sideways, and along the layers' own gradient.
//! fp (face_surface): the opaque cell's E with its share l of E*

KOKKOS_INLINE_FUNCTION
Real HrDrop(const SolveArgs &x, const int e, const int dir, const int m, const int k,
            const int j, const int i, const int s, const FaceSurf *fp = nullptr) {
  const int kf = k + s*(dir == 2), jf = j + s*(dir == 1);
  if (!(x.cub && dir > 0 && x.pld) || IsBoundaryFace(x, dir, m, kf, jf, i)) return 0.0;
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
//! \fn Real SeamShare
//! \brief the share (CLG_L, CsSeamShift) of the cells next along the seam, (tk, tj), in
//! the stress of face (k,j,i): every product at a seam face's centre (0 elsewhere)

KOKKOS_INLINE_FUNCTION
Real SeamShare(const SolveArgs &x, const int dir, const int m, const int k, const int j,
               const int i, int &tk, int &tj) {
  const Real lam = (x.cub && dir > 0 && x.pld) ? x.g.At<CLG_L>(m,dir-1,k,j,i) : 0.0;
  tk = (dir == 1)*((lam > 0.0) ? 1 : -1);
  tj = (dir == 2)*((lam > 0.0) ? 1 : -1);
  return fabs(lam);
}

//----------------------------------------------------------------------------------------
//! \fn Real HrSurfN
//! \brief cubed sphere, face_surface: HrPi's D and k+- are Cartesian, so no component is
//! the normal one; its thin share takes the sideways form for all three, and along the
//! normal what is missing to the normal pressure of spherical polar and Cartesian faces
//! (tk, tj: of the cells next along a seam, SeamShare)

KOKKOS_INLINE_FUNCTION
Real HrSurfN(const SolveArgs &x, const FaceSurf &f, const int e, const int dir,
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
//! (x1, every Cartesian face, face_average = depth: the two D E by optical depth)
//! (x1, sph: all; x2: the rays' streaming, HrStream), single valued (both cells evaluate
//! it alike).  A physical face: its outgoing half plus
//! the known inflow's (the x1min beams' column, else a bath's E/6 normal) where open,
//! else D E of the cell (a flux face: extrapolated with its flux).  fp: the face's
//! SurfaceFace, if the caller has it; drop: HrDrop's.  S = false: no face_surface (less
//! code)

template <bool S = true>
KOKKOS_INLINE_FUNCTION
Real HrPi(const SolveArgs &x, const int e, const int dir, const int c, const int m,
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
  auto hk = [&](const int o, const bool pl) {
    const int kc = k + o*dk, jc = j + o*dj, ic = i + o*di;
    Real sg = 1.0;
    const int q = dir ? CsSlot(x, dir, m, kf, jf, iff, kc, jc, ic, false, sg)/2 : 0;
    return sg*x.cs(m,((pl == (sg > 0.0)) ? CLN_KP : CLN_KMC) + 3*q + c,kc+tk,jc+tj,ic);
  };
  auto dns = [&](const int o) {   // (cs: (D S)_c/A)
    Real t = 0.0;
    for (int b = 0; b < 3; ++b) {
      t += x.cs(m,CLN_D11+((b == c) ? c : 2 + b + c),k+o*dk+tk,j+o*dj+tj,i+o*di)*sv[b];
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
  auto ec = [&](const int o) {return x.w(m,e,k+o*dk+tk,j+o*dj+tj,i+o*di);};
  // (k- = D - k+; x1: the outflow's own, CLN_KMX)
  auto km = [&](const int o) {
    return x.cub ? 0.5*dns(o) - odd(o)
                 : ((dir == 0) ? x.cs(m,CLN_KMX+c,k,j,i+o) : dd(o) - kp(o));
  };
  if (!IsBoundaryFace(x, dir, m, kf, jf, iff)) {
    const Real w = (S && x.fsf) ? FaceW(x, dir, m, kf, jf, iff)   // (as SurfaceFace)
                                : x.fc[dir](m,CLF_W,kf,jf,iff);
    // (D E at the face linear in optical depth (HcTauW faces), so a 2:1 cell or
    // opacity jump keeps a diffusive cell F = -c grad P/chi)
    Real wl = 0.5, wr, tg[4];
    if (dir == 0 || (x.pld && !x.cub)) {
      HcTauW(x, dir, m, kf, jf, iff, wl, wr, tg);
      wl = (tg[0] + tg[1] > 0.0) ? tg[1]/(tg[0] + tg[1]) : 0.5;
    }
    const Real pn = sv[c]/af*drop;
    FaceSurf f;
    if (S && x.fsf) f = fp ? *fp : SurfaceFace(x, dir, m, kf, jf, iff);
    const bool nm = !x.cub && dir == c;   // (the normal component; cs: HrSurfN)
    auto pf = [&]() {
      if (!(S && x.fsf)) {
        return (1.0 - w)*(wl*dd(s - 1)*ec(s - 1) + (1.0 - wl)*dd(s)*ec(s) + pn) +
               w*(kp(s - 1)*ec(s - 1) + km(s)*ec(s));
      }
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
    const Real p = pf(), lam = SeamShare(x, dir, m, kf, jf, iff, tk, tj);
    if (lam == 0.0) return p;
    return (1.0 - lam)*p + lam*pf();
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
    const Real dl = (dir == 0 && x.geo) ? fabs(x.x1f(m,i+s) - x.x1v(m,i))
                                        : 0.5/InvDx(x, dir, m);
    return d0*ec(0) + (s ? -1.0 : 1.0)*nc*dl*x.op(m,VET_OP_T,k,j,i)/x.c*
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

template <bool S = true>
KOKKOS_INLINE_FUNCTION
void HrPi3(const SolveArgs &x, const int e, const int dir, const int m, const int k,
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

KOKKOS_INLINE_FUNCTION
Real CsTorque(const SolveArgs &x, const int dir, const int m, const int k, const int j,
              const int i, const int s, const Real v, const Real xc, const Real yc,
              const Real p0, const Real p1, const Real *tz) {
  const int kf = k + s*(dir == 2), jf = j + s*(dir == 1), iff = i + s*(dir == 0);
  const Real af = v*DivW(x, dir, m, k, j, i, s);
  if (tz) return af*(*tz - xc*p1 + yc*p0);
  Real sv[3], sa;
  CsFaceS(x, dir, m, k, j, i, s, sv, sa);
  const Real mx = dir ? x.g.At<CLG_M>(m,3*(dir-1),kf,jf,iff) : x.x1f(m,iff)*af*sv[0]/sa;
  const Real my = dir ? x.g.At<CLG_M>(m,3*(dir-1)+1,kf,jf,iff) : x.x1f(m,iff)*af*sv[1]/sa;
  return (mx - af*xc)*p1 - (my - af*yc)*p0;
}

//----------------------------------------------------------------------------------------
//! \fn Real HrLever, HrCurv
//! \brief spherical polar (orthonormal components c): HrLever, the lever of face s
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

}  // namespace radvet

#endif  // RAD_VET_RAD_VET_FLUX_HPP_
